#!/usr/bin/env python3
"""株の側にある挿入配列を手元で分類する（<db>.insann、2026-11-24）。

Linear の行（通過）で、参照に無い配列を持つ区間（挿入。参照の一部を置き換える区間も含む）と、
参照だけが持ち他の株のほとんどが持たない区間を、distill の配列で綴り、計算機の中で次の 2 つにかける。
外部のサービスには何も送らない。

  1. RepeatMasker（Dfam の公開ライブラリだけを使う。RepBase は使わない）で反復の種類を付ける
  2. minimap2 で参照（グラフの参照パスを綴ったもの、または --ref-fasta）に写し、「参照のどこの写しか」を付ける

使い方（段ごと。--step all で続けて全部）:
  insann_build.py --trav <db>.trav --distill <db>.distill --out <db>.insann --lib dfam.fa --lib-meta dfam.fa.json \
      [--ref-key GRCh38] [--min-bp 50] [--threads 8] [--work DIR] [--step detect|classify|finish|all]

  --lib は insann_lib.py で Dfam の curated 版（Dfam_curatedonly.embl.gz）から作った FASTA。--lib-meta はその出典（版・md5・系統の絞り込み）。
  RepeatMasker と minimap2 は PATH 上のもの（AMIPA_REPEATMASKER / AMIPA_MINIMAP2 で変えられる）。

挿入の決め方:
  - 参照以外のパス（除外コンティグは除く）: 参照パスが通らないノードの連なりのうち、両端が参照の通るノード（=前後が参照に揃う）で、
    長さ（bp）が --min-bp 以上のもの（side=alt）。参照側の区間（左右の端の間の参照の bp）も記録する（0 なら純粋な挿入、正なら置き換え）
  - 参照のパス: 参照以外のパスが通る回数が（参照以外の株の数 × --ref-minor）以下のノードの連なり（side=ref。参照だけの挿入）
  - 同じトークン列（向きを揃えたもの）は 1 つのアレルにまとめて 1 回だけ分類する

ファイル（SQLite）:
  meta(key, value)        format, ref_key, min_bp, trav_size（作った時の .trav の大きさ。閲覧側は合わなければ使わない）, built ほか
  sources(sid, kind, name, version, detail, date, license, url, citation)   使った道具・ライブラリ・参照（表示の出典欄）
  allele(aid, len, nnode, gc, n_carrier, kind, label, rm_name, rm_cls, rm_div, rm_cov, rm_n,
         map_chrom, map_s, map_e, map_strand, map_ident, map_cov, map_mapq, map_n, src, rep)   アレルごとの分類（src は sources の sid をカンマで、
         rep = 札を受け継いだ代表のアレル。同じ座位で長さが 1 割以内のアレルは代表 1 つだけを分類する）
  rmhit(aid, qs, qe, strand, name, cls, div, score)   RepeatMasker の当たり（アレルの 0 始まり半開区間）
  ins(id, x0, x1, hid, pid, i0, i1, cs, ce, aid, strand, side, ref_contig, ref_s, ref_e, bp, rdir)
        x0..x1 = 前後の端のノードの合意座標、i0..i1 = 挿入のトークン範囲（半開）、cs..ce = コンティグ上の位置（p_start 込み）、
        ref_* = 参照の 0 始まり半開区間（alt は端の間＝置き換えられた参照、ref はその区間そのもの）、strand = アレルの代表の向きに対する向き、
        rdir = この通過が参照を順向き（1）・逆向き（-1）にたどるか（配列を参照の向きにするときは strand × rdir）
  seq(aid, z)             アレルの配列（zlib）。閲覧側の FASTA の書き出しに使う
  refseq(ref_contig, ref_s, ref_e, seq)   置き換えられた参照の区間（1 万 bp まで）の配列（参照の向き）。閲覧側が VEP に REF/ALT で渡す
"""
import argparse, hashlib, json, os, re, shutil, sqlite3, subprocess, sys, time, zlib
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from trav_arrays import get_array, NpyRange
from pathnames import split_path

ap = argparse.ArgumentParser()
ap.add_argument("--trav", required=True); ap.add_argument("--distill", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--lib", help="RepeatMasker に渡す反復ライブラリ（FASTA、insann_lib.py で作る）"); ap.add_argument("--lib-meta", help="ライブラリの出典 JSON（既定 <lib>.json）")
ap.add_argument("--ref-key", default="", help="参照の sample（既定 .trav の seed_ref）")
ap.add_argument("--ref-fasta", default="", help="minimap2 の参照（既定はグラフの参照パスを綴る）。染色体名はパス名のコンティグと同じであること")
ap.add_argument("--min-bp", type=int, default=50); ap.add_argument("--ref-minor", type=float, default=0.1)
ap.add_argument("--max-classify-bp", type=int, default=2_000_000, help="これより長いアレルは minimap2 にもかけない（長さだけ記録）")
ap.add_argument("--max-rm-bp", type=int, default=200_000, help="これより長いアレルは RepeatMasker にかけない（minimap2 の写しだけで札を付ける）")
ap.add_argument("--threads", type=int, default=int(os.environ.get("NSLOTS", "4")))
ap.add_argument("--work", default="", help="中間物の置き場（既定 <out>.work）")
ap.add_argument("--tmp", default="", help="RepeatMasker を走らせる一時の置き場（ノードローカル。既定は $TMPDIR、無ければ <work>/rm）")
ap.add_argument("--step", default="all", choices=["detect", "classify", "rm", "map", "finish", "all", "rm-split", "rm-chunk", "rm-merge"],
                help="rm-split / rm-chunk / rm-merge は RepeatMasker を塊に分けてアレイジョブで回すとき（v2-speed）。"
                     "rm-split で塊を書き、塊ごとに rm-chunk --chunk-id i（i = 0..K-1）、最後に rm-merge で済の印を付ける。その後 --step all で残りを流す")
ap.add_argument("--chunks", type=int, default=1, help="RepeatMasker の入力をこの数の塊に分け、塊ごとに RepeatMasker を走らせる（同時に走らせる数は --rm-procs。"
                "0 = 入力の塩基から決める（2 Mbp に 1 塊、--rm-procs の 2〜8 倍。genes-v3 G5）。"
                "1 = 分けない。塊ごとの結果はアレルの番号で 1 本の結果と同じになるように合わせる）")
ap.add_argument("--rm-procs", type=int, default=0, help="塊に分けたとき同時に走らせる RepeatMasker の数（0 = --threads。1 本は -pa 1。rmblast は 4 スレッドを作るが、v2 chr20 で 8 本同時に 8 スロットの CPU 6.8 本分）")
ap.add_argument("--chunk-id", type=int, default=-1, help="--step rm-chunk で走らせる塊の番号（0 始まり。アレイジョブなら SGE_TASK_ID-1）")
a = ap.parse_args()
T0 = time.time()
def log(m): print(f"[insann {time.time()-T0:7.1f}s] {m}", flush=True)
W = a.work or (a.out + ".work"); os.makedirs(W, exist_ok=True)
RM = os.environ.get("AMIPA_REPEATMASKER", "RepeatMasker"); MM2 = os.environ.get("AMIPA_MINIMAP2", "minimap2")

COMP = bytes.maketrans(b"ACGTNacgtnRYKMSWBDHVrykmswbdhv", b"TGCANtgcanYRMKSWVHDByrmkswvhdb")


def _read_all(path, dtype=np.uint8, offset=0):
    """ファイルを先頭から順に読んでメモリへ（genes-v3 I1）。mmap で 1 塩基ずつ拾うと、ネットワークのファイルシステムでは 4 KiB ずつの飛び読みが
    待ちの大半になった（全ゲノム v1 の検出で壁の 73%）。配列の値は mmap と同じ"""
    n = (os.path.getsize(path) - offset) // np.dtype(dtype).itemsize
    out = np.empty(n, dtype); mv = memoryview(out).cast("B"); got = 0
    with open(path, "rb", buffering=0) as fh:
        fh.seek(offset)
        while got < len(mv):
            k = fh.readinto(mv[got:got + (256 << 20)])
            if not k: raise IOError(f"{path}: 読み切れない（{got}/{len(mv)}）")
            got += k
    return out


def open_distill(D):
    """ノードの配列（s_seq.bin）と区切り（s_seq_off.npy）を順読みでメモリに載せる（genes-v3 I1。以前は mmap）"""
    sid = np.load(f"{D}/s_id.npy").astype(np.int64); so = np.load(f"{D}/s_seq_off.npy")
    inv = np.zeros(int(sid.max()) + 2, np.int64); inv[sid] = np.arange(len(sid))
    seq = _read_all(f"{D}/s_seq.bin")
    return inv, so, seq


def spell(tk, ori, inv, so, seq):
    """トークン列（dense id・向き）の塩基列（bytes）。向き 0 のノードは逆相補"""
    tk = np.asarray(tk, np.int64); ori = np.asarray(ori, np.uint8)
    if not len(tk): return b""
    out = []
    for c0 in range(0, len(tk), 500_000):
        t = tk[c0:c0 + 500_000]; o = ori[c0:c0 + 500_000]; fi = inv[t]
        st = np.asarray(so[fi], np.int64); ln = np.asarray(so[fi + 1], np.int64) - st
        tot = int(ln.sum())
        if not tot: continue
        base = np.repeat(np.cumsum(ln) - ln, ln); within = np.arange(tot, dtype=np.int64) - base
        rs = np.repeat(st, ln); rl = np.repeat(ln, ln); ro = np.repeat(o, ln).astype(bool)
        idx = np.where(ro, rs + within, rs + rl - 1 - within)
        b = np.asarray(seq[idx]).copy()
        if (~ro).any():
            rv = ~ro; b[rv] = np.frombuffer(b[rv].tobytes().translate(COMP), np.uint8)
        out.append(b.tobytes())
    return b"".join(out)


# ───────────────────────── 1. 検出 ─────────────────────────
def detect():
    tr = sqlite3.connect(f"file:{a.trav}?mode=ro", uri=True)
    meta = {k: v for k, v in tr.execute("SELECT key, value FROM meta")}
    params = json.loads(meta.get("params", "{}") or "{}")
    ref = a.ref_key or params.get("seed_ref") or "GRCh38"
    X = get_array(tr, "x_of_dense").astype(np.int64); XF = get_array(tr, "x_fill")
    xof = X.copy()
    if XF is not None: XF = XF.astype(np.int64); m = xof < 0; xof[m] = XF[m]
    BP = get_array(tr, "bp")
    D = a.distill
    if BP is None:
        sid = np.load(f"{D}/s_id.npy").astype(np.int64); sbp = np.load(f"{D}/s_bp.npy"); BP = np.zeros(len(X), np.int64); BP[sid] = sbp
    BP = BP.astype(np.int64); N1 = len(BP)
    paths = tr.execute("SELECT pid, path, hid, excluded FROM paths ORDER BY pid").fetchall()
    H = int(tr.execute("SELECT COUNT(*) FROM haps").fetchone()[0])
    # genes-v3 I1: p_tok・p_ori は mmap でなくパスごとに pread（NpyRange。全ゲノムの p_tok を仮想メモリに写さない。値は同じ）
    p_off = np.load(f"{D}/p_off.npy"); p_tok = NpyRange(f"{D}/p_tok.npy"); p_ori = NpyRange(f"{D}/p_ori.npy")
    try: p_start = np.load(f"{D}/p_start.npy")
    except Exception: p_start = np.zeros(len(p_off), np.int64)
    isref = [split_path(p)[0].lower() == ref.lower() for _, p, _, _ in paths]
    refpids = [pid for (pid, _, _, _), r in zip(paths, isref) if r]
    if not refpids: sys.exit(f"参照 {ref} のパスが無い")
    refhid = paths[refpids[0]][2]
    log(f"参照 {ref}（パス {len(refpids)} 本、hid {refhid}）、パス {len(paths):,}、株 {H}、ノード {N1-1:,}")
    tokof = lambda pid: (int(p_off[pid]), int(p_off[pid + 1]))
    # 参照のノードと、その参照上の位置（最初の出現）
    on_ref = np.zeros(N1, bool); refpos = np.full(N1, -1, np.int64); refpid = np.full(N1, -1, np.int32)
    for pid in refpids:
        s, e = tokof(pid); tk = np.asarray(p_tok[s:e], np.int64)
        cum = np.zeros(len(tk) + 1, np.int64); np.cumsum(BP[tk], out=cum[1:]); pos = cum[:-1] + int(p_start[pid])
        new = ~on_ref[tk]; t2 = tk[new][::-1]; refpos[t2] = pos[new][::-1]; refpid[t2] = pid; on_ref[tk] = True
    log(f"参照のノード {int(on_ref.sum()):,}")
    # 参照以外（除外コンティグを除く）が通る回数
    cnt = np.zeros(N1, np.int64); buf = []; nb = 0; others = set()
    for (pid, p, hid, exc), r in zip(paths, isref):
        if r or exc: continue
        others.add(hid); s, e = tokof(pid); buf.append(np.asarray(p_tok[s:e], np.int64)); nb += e - s
        if nb > 200_000_000: cnt += np.bincount(np.concatenate(buf), minlength=N1)[:N1]; buf = []; nb = 0
    if buf: cnt += np.bincount(np.concatenate(buf), minlength=N1)[:N1]
    thr = int(np.floor(a.ref_minor * len(others)))
    log(f"参照以外の株 {len(others)}、参照だけの区間とみなす通過回数 ≤ {thr}")
    alle = {}; arows = []; ins = []; ntok_all = 0; refspan = set()
    for (pid, p, hid, exc), r in zip(paths, isref):
        if exc: continue
        s, e = tokof(pid)
        if e - s < 3: continue
        tk = np.asarray(p_tok[s:e], np.int64); ori = np.asarray(p_ori[s:e], np.uint8); ntok_all += e - s
        m = (cnt[tk] <= thr) if r else ~on_ref[tk]
        if not m.any(): continue
        d = np.diff(np.r_[0, m.view(np.int8), 0]); st = np.flatnonzero(d == 1); en = np.flatnonzero(d == -1)
        ok = (st > 0) & (en < len(tk)); st = st[ok]; en = en[ok]
        if not len(st): continue
        cum = np.zeros(len(tk) + 1, np.int64); np.cumsum(BP[tk], out=cum[1:])
        L = cum[en] - cum[st]; k = L >= a.min_bp; st = st[k]; en = en[k]; L = L[k]
        ctg = split_path(p)[2]; ps = int(p_start[pid])
        for s_, e_, l_ in zip(st.tolist(), en.tolist(), L.tolist()):
            lft, rgt = int(tk[s_ - 1]), int(tk[e_])
            xa, xb = int(xof[lft]), int(xof[rgt])
            if xa < 0: xa = xb
            if xb < 0: xb = xa
            if r:
                rc, rs, re_ = ctg, ps + int(cum[s_]), ps + int(cum[e_]); rdir = 1
            else:
                pa, pb = int(refpid[lft]), int(refpid[rgt])
                if pa < 0 or pb < 0: continue
                rc = split_path(paths[pa][1])[2]
                rdir = 1
                if pa != pb: rs = re_ = int(refpos[lft] + BP[lft]); rc = rc + "|" + split_path(paths[pb][1])[2]
                else:
                    A = int(refpos[lft] + BP[lft]); B = int(refpos[rgt])
                    if A > B: A, B = int(refpos[rgt] + BP[rgt]), int(refpos[lft]); rdir = -1
                    rs, re_ = (A, B) if B >= A else (A, A)
                    if 0 < re_ - rs <= 10000: refspan.add((pa, rc, rs, re_))   # 置き換えられた参照の配列も綴る（閲覧側が VEP に REF/ALT で渡す）
            tt = tk[s_:e_]; oo = ori[s_:e_]
            f = tt.astype(np.int64).tobytes() + oo.tobytes(); rv = tt[::-1].astype(np.int64).tobytes() + (1 - oo[::-1]).astype(np.uint8).tobytes()
            strand = 1 if f <= rv else -1
            key = hashlib.blake2b(min(f, rv), digest_size=16).digest()
            aid = alle.get(key)
            if aid is None:
                aid = len(arows); alle[key] = aid
                arows.append([tt.copy() if strand > 0 else tt[::-1].copy(), oo.copy() if strand > 0 else (1 - oo[::-1]).astype(np.uint8), int(l_), 0])
            arows[aid][3] += 1
            ins.append((xa if xa <= xb else xb, xb if xa <= xb else xa, hid, pid, s_, e_, ps + int(cum[s_]), ps + int(cum[e_]), aid, strand, "ref" if r else "alt", rc, rs, re_, int(l_), rdir))
    log(f"挿入 {len(ins):,}（アレル {len(arows):,}、のべ {sum(i[-2] for i in ins)/1e6:.1f} Mbp、アレル {sum(r[2] for r in arows)/1e6:.1f} Mbp）、読んだトークン {ntok_all:,}")
    # 配列を綴って FASTA と一時 DB へ
    inv, so, seq = open_distill(D)
    con = sqlite3.connect(f"{W}/detect.db.tmp"); con.execute("PRAGMA journal_mode=OFF")
    con.executescript("""DROP TABLE IF EXISTS ins; DROP TABLE IF EXISTS allele0; DROP TABLE IF EXISTS seq; DROP TABLE IF EXISTS m;
      CREATE TABLE m(key TEXT PRIMARY KEY, value TEXT);
      CREATE TABLE ins(id INTEGER PRIMARY KEY, x0 INTEGER, x1 INTEGER, hid INTEGER, pid INTEGER, i0 INTEGER, i1 INTEGER, cs INTEGER, ce INTEGER, aid INTEGER, strand INTEGER, side TEXT, ref_contig TEXT, ref_s INTEGER, ref_e INTEGER, bp INTEGER, rdir INTEGER);
      CREATE TABLE allele0(aid INTEGER PRIMARY KEY, len INTEGER, nnode INTEGER, gc REAL, n_carrier INTEGER, rep INTEGER);
      CREATE TABLE seq(aid INTEGER PRIMARY KEY, z BLOB);
      DROP TABLE IF EXISTS refseq; CREATE TABLE refseq(ref_contig TEXT, ref_s INTEGER, ref_e INTEGER, seq TEXT, PRIMARY KEY(ref_contig, ref_s, ref_e));""")
    con.executemany("INSERT INTO ins VALUES (NULL,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)", ins)
    # 置き換えられた参照の区間（1 万 bp まで）の配列: 参照パスの累積の位置から区間に掛かるトークンを綴って端を切る
    byp = {}
    for pa, rc, rs, re_ in refspan: byp.setdefault(pa, []).append((rc, rs, re_))
    for pa, lst in byp.items():
        s0, e0 = tokof(pa); tk = np.asarray(p_tok[s0:e0], np.int64); oo = np.asarray(p_ori[s0:e0], np.uint8)
        cum = np.zeros(len(tk) + 1, np.int64); np.cumsum(BP[tk], out=cum[1:]); cum += int(p_start[pa])
        for rc, rs, re_ in lst:
            i0 = max(0, int(np.searchsorted(cum, rs, "right")) - 1); i1 = int(np.searchsorted(cum, re_, "left"))
            sq = spell(tk[i0:i1], oo[i0:i1], inv, so, seq); off = rs - int(cum[i0])
            con.execute("INSERT OR IGNORE INTO refseq VALUES (?,?,?,?)", (rc, rs, re_, sq[off:off + (re_ - rs)].decode()))
    log(f"置き換えられた参照の区間 {len(refspan):,}")
    # 代表のアレル: 同じ座位（参照の区間を 100 bp で丸めたもの）で長さが 1 割以内のアレルは、持つ通過の最も多いもの 1 つだけを分類し、ほかはその札を受け継ぐ。
    #   全ゲノム v1 で、塩基 1 つ違いの長い挿入が株ごとに別のアレルになり、のべ 1.33 Gbp を綴っていた（代表だけなら 0.40 Gbp、20 万 bp 以下は 0.23 Gbp）
    import math
    locus = {}
    for i in ins:
        if i[8] not in locus: locus[i[8]] = (i[11], i[12] // 100, i[13] // 100)
    grp = {}
    for aid, (tt, oo, l_, nc) in enumerate(arows):
        k = locus.get(aid, ("", aid, aid)) + (int(math.log(max(l_, 1)) / math.log(1.1)),)
        g = grp.get(k)
        if g is None or nc > arows[g][3]: grp[k] = aid
    repof = np.arange(len(arows))
    for aid, (tt, oo, l_, nc) in enumerate(arows):
        repof[aid] = grp[locus.get(aid, ("", aid, aid)) + (int(math.log(max(l_, 1)) / math.log(1.1)),)]
    isrep = repof == np.arange(len(arows))
    big = 0; nrm = 0; bprm = 0
    with open(f"{W}/alleles.fa", "w") as fa, open(f"{W}/rm.fa", "w") as fr:
        for aid, (tt, oo, l_, nc) in enumerate(arows):
            sq = spell(tt, oo, inv, so, seq); gc = (sq.count(b"G") + sq.count(b"C") + sq.count(b"g") + sq.count(b"c")) / max(1, len(sq))
            con.execute("INSERT INTO allele0 VALUES (?,?,?,?,?,?)", (aid, len(sq), len(tt), gc, nc, int(repof[aid]))); con.execute("INSERT INTO seq VALUES (?,?)", (aid, zlib.compress(sq, 6)))
            if not isrep[aid]: continue
            if len(sq) <= a.max_classify_bp: fa.write(f">a{aid}\n{sq.decode()}\n")
            else: big += 1
            if len(sq) <= a.max_rm_bp: fr.write(f">a{aid}\n{sq.decode()}\n"); nrm += 1; bprm += len(sq)
    log(f"代表のアレル {int(isrep.sum()):,}（RepeatMasker へ {nrm:,} 本・{bprm/1e6:.1f} Mbp）")
    con.executemany("INSERT INTO m VALUES (?,?)", [("ref_key", ref), ("refhid", str(refhid)), ("H", str(H)), ("ref_minor_thr", str(thr)), ("trav_size", str(os.path.getsize(a.trav))),
                                                   ("n_ins", str(len(ins))), ("n_allele", str(len(arows))), ("n_big", str(big)), ("min_bp", str(a.min_bp)), ("max_classify_bp", str(a.max_classify_bp)), ("max_rm_bp", str(a.max_rm_bp))])
    con.commit(); con.close(); os.replace(f"{W}/detect.db.tmp", f"{W}/detect.db")
    log(f"アレルの配列 → {W}/alleles.fa（{big} 本は長すぎて分類しない）")
    # 参照の FASTA（--ref-fasta が無ければ参照パスを綴る。同じコンティグが複数のパス（断片）に分かれるときは p_start の位置に N で詰める）
    if not a.ref_fasta and not os.path.exists(f"{W}/ref.fa"):
        byc = {}
        for pid in refpids: byc.setdefault(split_path(paths[pid][1])[2], []).append(pid)
        with open(f"{W}/ref.fa.tmp", "w") as fo:
            for c, pids in byc.items():
                pids.sort(key=lambda q: int(p_start[q])); fo.write(f">{c}\n"); cur = 0
                for pid in pids:
                    s, e = tokof(pid); ps = int(p_start[pid])
                    if ps > cur: fo.write("N" * (ps - cur)); cur = ps
                    sq = spell(np.asarray(p_tok[s:e]), np.asarray(p_ori[s:e]), inv, so, seq); fo.write(sq.decode()); cur += len(sq)
                fo.write("\n")
        os.replace(f"{W}/ref.fa.tmp", f"{W}/ref.fa"); log(f"参照を綴った → {W}/ref.fa（{os.path.getsize(f'{W}/ref.fa')/1e6:.0f} MB）")


def tool_version(cmd):
    try: return subprocess.run(cmd, capture_output=True, text=True, timeout=120).stdout.strip().splitlines()[0]
    except Exception as e: return f"? ({e})"


# ───────────────────────── 2. 分類 ─────────────────────────
def _rm_want(fa):
    return f"lib {hashlib.md5(open(a.lib, 'rb').read()).hexdigest()} in {hashlib.md5(open(fa, 'rb').read()).hexdigest()}"


def _rm_input():
    return f"{W}/rm.fa" if os.path.exists(f"{W}/rm.fa") else f"{W}/alleles.fa"


def _rm_exec(fa, d, pa, tag):
    """RepeatMasker を 1 回走らせ、結果（.out・.out.gff・.tbl）を d へ写す"""
    # RepeatMasker は塊ごとの小さな一時ファイルを大量に作るので、ノードローカルの $TMPDIR で走らせて結果（.out・.gff）だけ写す（共有ファイルシステムの負荷を避ける）
    tmpd = a.tmp or os.environ.get("TMPDIR"); run_d = os.path.join(tmpd, f"insann_rm{tag}") if tmpd and os.path.isdir(tmpd) else d
    os.makedirs(run_d, exist_ok=True); os.makedirs(d, exist_ok=True)
    cmd = [RM, "-e", "rmblast", "-lib", os.path.abspath(a.lib), "-pa", str(pa), "-dir", run_d, "-no_is", "-norna", "-xsmall", "-gff", os.path.abspath(fa)]
    log("$ " + " ".join(cmd))
    return subprocess.Popen(cmd, stdout=open(f"{d}/rm.log", "w"), stderr=subprocess.STDOUT, cwd=run_d), run_d


def _rm_collect(run_d, d):
    if run_d != d:
        for fn in os.listdir(run_d):
            if fn.endswith((".out", ".out.gff", ".tbl")): shutil.copy(os.path.join(run_d, fn), os.path.join(d, fn))
        shutil.rmtree(run_d, ignore_errors=True)


RM_FRAG = 60000; RM_OVL = 2000   # RepeatMasker の既定（-frag を渡さない）。SimpleBatcher._packBatches の詰め方を写す


def _rm_split(fa, K, cd):
    """アレルを最大 K 個の塊に分ける（v2-speed）。RepeatMasker は入力を先頭から順に約 60 kb の「バッチ」に詰め、
    バッチに 1 本だけの 2 kb を超える配列ではそのバッチの GC から行列を選ぶ（ほかは 43%）。塊の分け目がバッチの分け目とずれると、
    配列の入るバッチが変わって当たりの点数が変わる（v2 chr20 で 3,851 本中 2〜3 本、ジョブ 133347714）。
    そこで 1 本で走らせたときの詰め方をなぞり、「新しいバッチが始まる配列の前」（その時点の詰め方の状態が空と同じ）だけで切る。
    塊は入力の順の連続した区間で、塩基がほぼ等しくなる所で切る。返り値は塊ごとの塩基（空の塊は作らない）"""
    os.makedirs(cd, exist_ok=True)
    lens = []
    for ln in open(fa):
        if ln.startswith(">"): lens.append(0)
        else: lens[-1] += len(ln.rstrip("\n"))
    n = len(lens); safe = [False] * n; ctr = 0
    for i, L in enumerate(lens):
        # 配列 i の前で詰め方が空から始まるか（_packBatches: 空 / 足すと 1.25×frag を超えて前のバッチを閉じる / frag より長くて分けられる）
        safe[i] = ctr == 0 or ctr + L > RM_FRAG * 1.25 or L > RM_FRAG
        if L > RM_FRAG: ctr = 0                                   # 分けた配列は自分のバッチだけ（最後の片も閉じる）
        elif ctr > 0 and ctr + L > RM_FRAG * 1.25: ctr = L
        else: ctr += L
    tot = sum(lens); cuts = []; acc = 0
    for i, L in enumerate(lens):
        if i > 0 and safe[i] and len(cuts) < K - 1 and acc >= tot * (len(cuts) + 1) / K: cuts.append(i)
        acc += L
    bounds = [0] + cuts + [n]; owner = [0] * n
    for k in range(len(bounds) - 1):
        for i in range(bounds[k], bounds[k + 1]): owner[i] = k
    nk = len(bounds) - 1; outs = [open(f"{cd}/c{k:03d}.fa", "w") for k in range(nk)]; load = [0] * nk; i = -1
    for ln in open(fa):
        if ln.startswith(">"): i += 1; load[owner[i]] += lens[i]
        outs[owner[i]].write(ln)
    for f_ in outs: f_.close()
    return load


def _auto_chunks(fa):
    """--chunks 0: 塊の数を入力の塩基から決める（genes-v3 G5）。塊が少ないと最後に長い塊が 1 本だけ残って他の CPU が空く
    （v2 全ゲノムの 32 塊で 1 塊 451〜1,981 s）。2 Mbp に 1 塊、同時に走らせる数の 2 倍以上 8 倍以下（RepeatMasker の起動の手間があるので小さな入力は分けすぎない）"""
    P = a.rm_procs or max(1, a.threads)
    bp = sum(len(ln) - 1 for ln in open(fa) if not ln.startswith(">"))
    return max(2 * P, min(8 * P, -(-bp // 2_000_000)))


def run_rm():
    if not a.lib: sys.exit("--lib が要る（insann_lib.py で Dfam のライブラリを作る）")
    fa = _rm_input(); d = f"{W}/rm"; os.makedirs(d, exist_ok=True)
    # release-2612: 済の印にライブラリと入力の md5 を書き、違えばやり直す（以前はライブラリを替えても前の結果を使っていた）
    want = _rm_want(fa)
    if os.path.exists(f"{d}/done"):
        have = [ln.strip() for ln in open(f"{d}/done")]
        if want in have: log("RepeatMasker は済"); return
        log("RepeatMasker の前の結果はライブラリか入力が違うのでやり直す"); shutil.rmtree(d, ignore_errors=True); os.makedirs(d, exist_ok=True)
    if os.path.getsize(fa) == 0: open(f"{d}/done", "w").close(); return
    # release-2612: ライブラリに家族が 1 つも無い（Dfam は真核生物だけなので、細菌では系統で絞ると 0 家族になる）ときは
    #   RepeatMasker を走らせず（空のライブラリでは失敗する）、minimap2 の写しだけで札を付ける
    with open(a.lib) as f_:
        if not any(ln.startswith(">") for ln in f_):
            log(f"ライブラリ {a.lib} に家族が無いので RepeatMasker は飛ばす（minimap2 の写しだけで分類する）")
            open(f"{d}/done", "w").write(f"skip: empty library\n{want}\n"); return
    t = time.time(); K = max(1, a.chunks) if a.chunks else _auto_chunks(fa)
    if K == 1:
        pa = max(1, a.threads // 4)
        pr, run_d = _rm_exec(fa, d, pa, "")
        if pr.wait() != 0: sys.exit(f"RepeatMasker が失敗（{pr.returncode}）: {d}/rm.log")
        _rm_collect(run_d, d)
    else:
        # v2-speed: K 個の塊に分け、同時に P = --rm-procs（既定 --threads）本ずつ（1 本 -pa 1）走らせる。
        #   RepeatMasker の後処理（ProcessRepeats）は 1 本の中では 1 スレッドなので、塊に分けるとそこも並ぶ
        load = _rm_split(fa, K, f"{d}/chunks"); K = len(load); log(f"RepeatMasker の入力を {K} 塊に（塩基 最大 {max(load)/1e6:.1f} / 計 {sum(load)/1e6:.1f} Mbp、切れ目はバッチの境）")
        P = a.rm_procs or max(1, a.threads); todo = list(range(K)); run = []
        while todo or run:
            while todo and len(run) < P:
                k = todo.pop(0); cdir = f"{d}/c{k:03d}"
                if os.path.exists(f"{cdir}/done"): continue
                pr, run_d = _rm_exec(f"{d}/chunks/c{k:03d}.fa", cdir, 1, f".c{k:03d}"); run.append((k, pr, run_d, cdir))
            if run:
                # genes-v3 G5: どれか 1 本が終わったら次を入れる（以前は先に入れた塊の終わりを待ち、先に終わった塊の空きを埋めなかった）
                while True:
                    fin = [j for j, x in enumerate(run) if x[1].poll() is not None]
                    if fin: break
                    time.sleep(0.5)
                for j in reversed(fin):
                    k, pr, run_d, cdir = run.pop(j)
                    if pr.returncode != 0: sys.exit(f"RepeatMasker（塊 {k}）が失敗（{pr.returncode}）: {cdir}/rm.log")
                    _rm_collect(run_d, cdir); open(f"{cdir}/done", "w").write("ok\n")
    with open(f"{d}/done", "w") as f: f.write(f"{time.time()-t:.1f}\n{want}\n")
    log(f"RepeatMasker 済 {time.time()-t:.0f} s（塊 {K}）")


def rm_split():
    """アレイジョブ用: 塊を書き、塊の数と入力の印を chunks/manifest に"""
    fa = _rm_input(); d = f"{W}/rm"; K = max(1, a.chunks) if a.chunks else _auto_chunks(fa)
    if os.path.exists(f"{d}/done") and _rm_want(fa) in [ln.strip() for ln in open(f"{d}/done")]: log("RepeatMasker は済"); return
    shutil.rmtree(d, ignore_errors=True); os.makedirs(d, exist_ok=True)
    load = _rm_split(fa, K, f"{d}/chunks"); K = len(load)
    open(f"{d}/chunks/manifest", "w").write(f"{K}\n{_rm_want(fa)}\n")
    log(f"RepeatMasker の入力を {K} 塊に → {d}/chunks（塩基 最大 {max(load)/1e6:.1f} / 計 {sum(load)/1e6:.1f} Mbp）。塊ごとに --step rm-chunk --chunk-id i")


def rm_chunk():
    d = f"{W}/rm"; k = a.chunk_id; cdir = f"{d}/c{k:03d}"
    if k < 0 or not os.path.exists(f"{d}/chunks/c{k:03d}.fa"): sys.exit(f"塊 {k} が無い（先に --step rm-split）")
    if os.path.exists(f"{cdir}/done"): log(f"塊 {k} は済"); return
    t = time.time(); pr, run_d = _rm_exec(f"{d}/chunks/c{k:03d}.fa", cdir, max(1, a.threads // 4), f".c{k:03d}")
    if pr.wait() != 0: sys.exit(f"RepeatMasker（塊 {k}）が失敗（{pr.returncode}）: {cdir}/rm.log")
    _rm_collect(run_d, cdir); open(f"{cdir}/done", "w").write(f"{time.time()-t:.1f}\n"); log(f"塊 {k} 済 {time.time()-t:.0f} s")


def rm_merge():
    d = f"{W}/rm"; K, want = open(f"{d}/chunks/manifest").read().split("\n")[:2]; K = int(K)
    miss = [k for k in range(K) if not os.path.exists(f"{d}/c{k:03d}/done")]
    if miss: sys.exit(f"済でない塊 {len(miss)}: {miss[:20]}")
    if want != _rm_want(_rm_input()): sys.exit("塊を作った後に入力かライブラリが変わった（rm-split からやり直す）")
    open(f"{d}/done", "w").write(f"array {K}\n{want}\n"); log(f"RepeatMasker の塊 {K} がそろった → {d}/done")


def run_map():
    fa = f"{W}/alleles.fa"; out = f"{W}/map.paf"
    if os.path.exists(out + ".done"): log("minimap2 は済"); return
    ref = a.ref_fasta or f"{W}/ref.fa"
    # genes-v3 I2: 参照の索引（3 Gbp で 100〜200 s）を work に置いて使い回す。印は参照の大きさ・更新時刻と索引の preset。
    #   minimap2 は索引の k・w を索引のファイルから読むので、当たりは参照の FASTA を直に渡したときと同じ
    mmi = f"{W}/ref.asm20.mmi"; st_ = os.stat(ref); key = f"{os.path.abspath(ref)}\t{st_.st_size}\t{st_.st_mtime_ns}\tasm20\n"
    if not (os.path.exists(mmi) and os.path.exists(mmi + ".key") and open(mmi + ".key").read() == key):
        t = time.time(); cmd = [MM2, "-x", "asm20", "-t", str(a.threads), "-d", mmi + ".tmp", ref]; log("$ " + " ".join(cmd))
        if subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=open(f"{W}/map.idx.log", "w")).returncode != 0: sys.exit(f"minimap2 の索引作りが失敗: {W}/map.idx.log")
        os.replace(mmi + ".tmp", mmi); open(mmi + ".key", "w").write(key); log(f"minimap2 の索引 {time.time()-t:.0f} s → {mmi}")
    else: log(f"minimap2 の索引を使い回す: {mmi}")
    cmd = [MM2, "-c", "-x", "asm20", "-N", "20", "--secondary=yes", "-t", str(a.threads), mmi, fa]
    log("$ " + " ".join(cmd)); t = time.time()
    with open(out + ".tmp", "w") as fo: r = subprocess.run(cmd, stdout=fo, stderr=open(f"{W}/map.log", "w"))
    if r.returncode != 0: sys.exit(f"minimap2 が失敗: {W}/map.log")
    os.replace(out + ".tmp", out); open(out + ".done", "w").write(f"{time.time()-t:.1f}\n"); log(f"minimap2 済 {time.time()-t:.0f} s")


# ───────────────────────── 3. まとめ ─────────────────────────
def parse_rm(path):
    hits = {}
    if not os.path.exists(path): return hits
    for ln in open(path):
        f = ln.split()
        if len(f) < 15 or not f[0].isdigit(): continue
        q = f[4]
        if not q.startswith("a"): continue
        aid = int(q[1:]); qs, qe = int(f[5]) - 1, int(f[6])
        strand = "-" if f[8] == "C" else "+"; name = f[9]; cls = f[10]
        hits.setdefault(aid, []).append((qs, qe, strand, name, cls, float(f[1]), int(f[0])))
    return hits


def union_len(iv):
    iv = sorted(iv); tot = 0; ce = -1; cs = 0
    for s, e in iv:
        if s > ce:
            if ce > cs: tot += ce - cs
            cs, ce = s, e
        else: ce = max(ce, e)
    if ce > cs: tot += ce - cs
    return tot


def fmt_pos(c, p):
    return f"{c}:{p/1e6:.2f}M" if p >= 1e6 else (f"{c}:{p/1e3:.1f}k" if p >= 1e3 else f"{c}:{p}")


def finish():
    det = sqlite3.connect(f"{W}/detect.db")
    m = dict(det.execute("SELECT key, value FROM m"))
    rmouts = []
    for root, _, files in os.walk(f"{W}/rm"):
        for fn in files:
            if fn.endswith(".fa.out"): rmouts.append(os.path.join(root, fn))
    # 塊に分けたときは塊ごとの .out を合わせる（v2-speed）。アレルは 1 つの塊にしか入らないので、アレルごとの当たりの並びは 1 本の結果と同じ
    hits = {}
    for rp in sorted(rmouts):
        for aid, hl in parse_rm(rp).items(): hits.setdefault(aid, []).extend(hl)
    rmout = sorted(rmouts)[0] if rmouts else None
    # 参照への写し（PAF）: アレルごとに当たりを並べる
    maps = {}
    if os.path.exists(f"{W}/map.paf"):
        for ln in open(f"{W}/map.paf"):
            f = ln.rstrip("\n").split("\t")
            if len(f) < 12: continue
            aid = int(f[0][1:]); ql = int(f[1]); qs, qe = int(f[2]), int(f[3]); tn = f[5]; ts, te = int(f[7]), int(f[8])
            nm, al = int(f[9]), int(f[10]); mq = int(f[11]); tp = next((t[5:] for t in f[12:] if t.startswith("tp:A:")), "P")
            maps.setdefault(aid, []).append(dict(q=(qe - qs) / max(1, ql), id=nm / max(1, al), c=tn, s=ts, e=te, st=f[4], mq=mq, tp=tp, sc=nm))
    # 自分の位置（参照側のアレルは参照の自分自身に当たるので除く。alt は隣の直列重複の判定に使う）
    own = {}
    for aid, side, rc, rs, re_ in det.execute("SELECT aid, side, ref_contig, ref_s, ref_e FROM ins GROUP BY aid"):
        own[aid] = (side, rc, rs, re_)
    # 出典
    libmeta = {}
    lm = a.lib_meta or ((a.lib + ".json") if a.lib else "")
    if lm and os.path.exists(lm): libmeta = json.load(open(lm))
    today = time.strftime("%Y-%m-%d")
    rmver = tool_version([RM, "-v"]) if shutil.which(RM) else "?"
    mmver = tool_version([MM2, "--version"]) if shutil.which(MM2) else "?"
    sources = [
        (1, "classifier", "RepeatMasker", rmver.replace("RepeatMasker version", "").strip(), json.dumps({"options": "-no_is -norna -xsmall", "engine": "rmblast"}), today, "Open Software License v2.1", "https://www.repeatmasker.org/",
         "Smit AFA, Hubley R, Green P. RepeatMasker Open-4.0. 2013-2015. http://www.repeatmasker.org"),
        (2, "library", libmeta.get("name", "Dfam curated"), libmeta.get("version", "?"), json.dumps({k: v for k, v in libmeta.items() if k not in ("name", "version", "citation", "license", "url")}, ensure_ascii=False),
         libmeta.get("date", today), libmeta.get("license", "CC0 1.0"), libmeta.get("url", "https://www.dfam.org/"),
         libmeta.get("citation", "Storer J, Hubley R, Rosen J, Wheeler TJ, Smit AF. The Dfam community resource of transposable element families, sequence models, and genome annotations. Mob DNA. 2021;12:2. doi:10.1186/s13100-020-00230-y")),
        (3, "mapper", "minimap2", mmver, json.dumps({"options": "-c -x asm20 -N 20 --secondary=yes"}), today, "MIT", "https://github.com/lh3/minimap2",
         "Li H. Minimap2: pairwise alignment for nucleotide sequences. Bioinformatics. 2018;34(18):3094-3100. doi:10.1093/bioinformatics/bty191"),
        (4, "reference", f"{m['ref_key']}（グラフの参照パス）" if not a.ref_fasta else os.path.basename(a.ref_fasta), "", json.dumps({"ref_fasta": a.ref_fasta or "graph"}), today, "", "", ""),
    ]
    tmp = a.out + ".tmp"
    if os.path.exists(tmp): os.remove(tmp)
    con = sqlite3.connect(tmp); con.execute("PRAGMA journal_mode=OFF")
    con.executescript("""
      CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT);
      CREATE TABLE sources(sid INTEGER PRIMARY KEY, kind TEXT, name TEXT, version TEXT, detail TEXT, date TEXT, license TEXT, url TEXT, citation TEXT);
      CREATE TABLE allele(aid INTEGER PRIMARY KEY, len INTEGER, nnode INTEGER, gc REAL, n_carrier INTEGER, kind TEXT, label TEXT,
        rm_name TEXT, rm_cls TEXT, rm_div REAL, rm_cov REAL, rm_n INTEGER,
        map_chrom TEXT, map_s INTEGER, map_e INTEGER, map_strand TEXT, map_ident REAL, map_cov REAL, map_mapq INTEGER, map_n INTEGER, src TEXT, rep INTEGER);
      CREATE TABLE rmhit(aid INTEGER, qs INTEGER, qe INTEGER, strand TEXT, name TEXT, cls TEXT, div REAL, score INTEGER);
      CREATE TABLE ins(id INTEGER PRIMARY KEY, x0 INTEGER, x1 INTEGER, hid INTEGER, pid INTEGER, i0 INTEGER, i1 INTEGER, cs INTEGER, ce INTEGER, aid INTEGER, strand INTEGER, side TEXT, ref_contig TEXT, ref_s INTEGER, ref_e INTEGER, bp INTEGER, rdir INTEGER);
      CREATE TABLE seq(aid INTEGER PRIMARY KEY, z BLOB);
    """)
    con.executemany("INSERT INTO sources VALUES (?,?,?,?,?,?,?,?,?)", sources)
    maxcls = a.max_classify_bp if "max_classify_bp" not in m else int(m["max_classify_bp"])
    maxrm = int(m.get("max_rm_bp", maxcls))
    hasrep = "rep" in [r[1] for r in det.execute("PRAGMA table_info(allele0)")]
    kinds = {}; done = {}
    rows0 = det.execute(f"SELECT aid, len, nnode, gc, n_carrier, {'rep' if hasrep else 'aid'} FROM allele0 ORDER BY aid").fetchall()
    rows0.sort(key=lambda r: (r[5] != r[0], r[0]))   # 代表を先に
    for aid, ln_, nn, gc, nc, rp in rows0:
        if rp != aid and rp in done:   # 代表の札を受け継ぐ（RepeatMasker の当たりは代表の行だけ。閲覧側は rep を引く）
            v = list(done[rp]); v[0] = aid; v[1] = ln_; v[2] = nn; v[3] = gc; v[4] = nc; v[-1] = rp
            con.execute("INSERT INTO allele VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)", v); kinds[v[5]] = kinds.get(v[5], 0) + 1; continue
        hs = hits.get(aid, [])
        for h in hs: con.execute("INSERT INTO rmhit VALUES (?,?,?,?,?,?,?,?)", (aid,) + h)
        cov = union_len([(h[0], h[1]) for h in hs]) / max(1, ln_)
        # 最も多くの bp を覆う反復（名前ごと）
        byname = {}
        for h in hs: byname.setdefault((h[3], h[4]), []).append(h)
        top = max(byname.items(), key=lambda kv: union_len([(h[0], h[1]) for h in kv[1]]), default=None)
        rm_name = rm_cls = None; rm_div = None; topcov = 0.0
        if top:
            (rm_name, rm_cls), hh = top; topcov = union_len([(h[0], h[1]) for h in hh]) / max(1, ln_)
            w = sum(h[1] - h[0] for h in hh); rm_div = sum((h[1] - h[0]) * h[5] for h in hh) / max(1, w)
        # 写し: 自分自身（参照側のアレル）を除いた最良
        side, rc, rs, re_ = own.get(aid, ("alt", "", 0, 0))
        cand = []
        for h in maps.get(aid, []):
            if side == "ref" and h["c"] == rc and h["s"] < re_ and h["e"] > rs: continue
            cand.append(h)
        cand.sort(key=lambda h: (-h["q"] * h["id"], -h["sc"]))
        best = cand[0] if cand else None
        good = [h for h in cand if h["q"] >= 0.8 and h["id"] >= 0.9]
        kind, label = "unclassified", ""
        if ln_ > maxcls or (ln_ > maxrm and not (best and best["q"] >= 0.8 and best["id"] >= 0.9)):
            kind, label = "large", "分類せず（長い）"
        elif rm_cls and topcov >= 0.5:
            simple = rm_cls in ("Simple_repeat", "Low_complexity", "Satellite") or rm_cls.startswith("Satellite")
            kind = "simple" if simple else "repeat"
            label = f"{rm_name} {100 - rm_div:.0f}%" if not simple else rm_name
        elif best and best["q"] >= 0.8 and best["id"] >= 0.9:
            near = side == "alt" and best["c"] == rc.split("|")[0] and abs(best["s"] - rs) <= max(1000, ln_)
            if len(good) > 3: kind, label = "multicopy", f"参照に {len(good)} か所の写し"
            elif near: kind, label = "tandem", f"隣の直列重複（{fmt_pos(best['c'], best['s'])}）"
            else: kind, label = "copy", f"{fmt_pos(best['c'], best['s'])} の写し"
        elif rm_cls and cov >= 0.3:
            kind, label = "repeat_part", f"{rm_name} ほか（{cov*100:.0f}%）"
        elif best and best["q"] >= 0.3:
            kind, label = "partial_copy", f"一部が {fmt_pos(best['c'], best['s'])} に似る"
        elif ln_ >= 200:   # 200 bp 未満は minimap2（asm20）が当たりを出しにくいので「写しなし」とは言わない
            kind, label = "novel", "参照に写しなし"
        kinds[kind] = kinds.get(kind, 0) + 1
        src = ",".join(str(s) for s, ok in ((1, ln_ <= maxrm), (2, ln_ <= maxrm), (3, ln_ <= maxcls), (4, ln_ <= maxcls)) if ok)
        v = (aid, ln_, nn, gc, nc, kind, label, rm_name, rm_cls, rm_div, cov if hs else 0.0, len(hs),
            best["c"] if best else None, best["s"] if best else None, best["e"] if best else None, best["st"] if best else None, best["id"] if best else None, best["q"] if best else None,
            best["mq"] if best else None, len(good), src, aid)
        con.execute("INSERT INTO allele VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)", v); done[aid] = v
    con.commit()
    con.execute("ATTACH ? AS d", (f"{W}/detect.db",))
    con.execute("INSERT INTO ins SELECT * FROM d.ins ORDER BY x0, hid")
    con.execute("INSERT INTO seq SELECT * FROM d.seq ORDER BY aid")
    if det.execute("SELECT 1 FROM sqlite_master WHERE name='refseq'").fetchone():
        con.execute("CREATE TABLE refseq(ref_contig TEXT, ref_s INTEGER, ref_e INTEGER, seq TEXT, PRIMARY KEY(ref_contig, ref_s, ref_e))"); con.execute("INSERT INTO refseq SELECT * FROM d.refseq ORDER BY 1, 2, 3")
    con.commit(); con.execute("DETACH d")
    # 前後の端の合意座標が大きく離れる挿入（端が再編成をまたぐ）は左の端の 1 点に置く（閲覧側の範囲の問い合わせを x0 の索引の狭い幅で済ませる）
    con.execute("UPDATE ins SET x1 = x0 WHERE x1 - x0 > 50000"); con.commit()
    con.executescript("CREATE INDEX ins_x ON ins(x0, x1); CREATE INDEX ins_pid ON ins(pid, i0); CREATE INDEX ins_aid ON ins(aid); CREATE INDEX rmhit_aid ON rmhit(aid);")
    maxspan = con.execute("SELECT MAX(x1 - x0) FROM ins").fetchone()[0] or 0
    rmdone = f"{W}/rm/done"; mpdone = f"{W}/map.paf.done"
    mt = dict(format="1", ref_key=m["ref_key"], refhid=m["refhid"], min_bp=m["min_bp"], max_classify_bp=str(maxcls), max_rm_bp=str(maxrm), ref_minor=str(a.ref_minor), ref_minor_thr=m["ref_minor_thr"],
              trav_size=m["trav_size"], n_ins=m["n_ins"], n_allele=m["n_allele"], maxspan=str(maxspan), kinds=json.dumps(kinds, ensure_ascii=False), built=time.strftime("%Y-%m-%d %H:%M:%S"),
              rm_sec=open(rmdone).read().strip() if os.path.exists(rmdone) else "", map_sec=open(mpdone).read().strip() if os.path.exists(mpdone) else "")
    con.executemany("INSERT INTO meta VALUES (?,?)", list(mt.items()))
    con.commit(); con.execute("VACUUM"); con.close(); os.replace(tmp, a.out)
    log(f"→ {a.out}（{os.path.getsize(a.out)/1e6:.1f} MB）種類 {kinds}")


if a.step in ("detect", "all"): detect()
if a.step == "rm-split": rm_split()
if a.step == "rm-chunk": rm_chunk()
if a.step == "rm-merge": rm_merge()
if a.step in ("classify", "rm", "all"): run_rm()
if a.step in ("classify", "map", "all"): run_map()
if a.step in ("finish", "all"): finish()
