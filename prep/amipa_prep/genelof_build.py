#!/usr/bin/env python3
"""遺伝子の写しごとの機能喪失の目安を前計算する（2026-11-12）。設計 amipa-lab/plans/viewer-cold-bounded.md ⑤。

使い方: genelof_build.py <db>.genes <db>.distill <out>.npz [--part K --nparts N]
  N 分割のときは gid の順に N 等分した K 番目だけを計算し、<out> に書く（genex_build.py --lof で全部を読む）

viewer の /genelof（trav.ts の travGeneLof）と同じ規則: 遺伝子ごとに CDS の合計 bp が最大の転写産物（親）の片をトークンの順に並べ、
株の配列（distill の s_seq。ノードの向きが逆なら逆相補）から組み立て、鎖が − なら逆相補にして翻訳する。
  要約: L（CDS の bp）, aa（最初の終止の前までのアミノ酸数）, stop（終止があるか）, start（開始コドンで始まるか）
  11-17: 転写産物は cds_rules.pick_parent（MANE_Select ＞ Ensembl_canonical ＞ CDS の bp。LoF・NMD・_NF の転写産物を除く）。
        元の遺伝子は親ごとに 1 行ずつ出し（写しが別の親を写した古い .genes でも、写しと同じ親の参照と比べられるように）、選んだ親に chosen。
        セレノシステインの転写産物は TGA を終止としない。transl_table=11 は代替開始（CTG・ATT・ATC・ATA）も開始。
        npiece（組み立てた CDS の片の数）と qc（1: 注釈が pseudo、2: 写しの CDS の端を決められなかった＝gene_qc.unanch、4: 注釈が partial・cds_*_NF。写しは元の注釈のビット）
  状態: 写し（proj あり）は元の遺伝子と比べ、fs（L の差が 3 の倍数でない）/ trunc（aa が元の 9 割未満）/ nostart（元にはある開始が無い）/ ok。
        元の遺伝子（proj なし）は自分の L から: nostart / trunc（aa が L/3−1 の 9 割未満）/ ok。CDS が無い・組み立てられない遺伝子は nocds
以前は画面が遺伝子を出すたびに、窓の遺伝子（最大 5,000）の CDS を distill と本体 DB（leaf_seq）から組み立てて翻訳していた（全ゲノムの初回 7.4 秒）。
出力（npz）: gid, par, L, aa, stop, start, npiece, qc, chosen（CDS の無い遺伝子は含めない）
11-20 seqio §3.3: 写し × 親の仕事を先に全部決め、パス（pid）の順に処理する。パスのトークンと向きは pid ごとに 1 回だけ順に読み、
  s_seq は最初にメモリへ読む（cds_extract.py）。以前は CDS の片ごとに p_tok・p_ori・s_seq を飛び飛びに読んでいた（全ゲノムで待ち 45 分）。
  計算の式・出力（行の順も）は以前と同じ。--cds-out <prefix> で組み立てた CDS も書き出す（genevar が後で使う。既定では書かない）
"""
import argparse, os, sqlite3, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cds_rules import pick_parent, ann_flags, STARTS, STARTS11
from cds_extract import SeqStore, PathReader, assemble

ap = argparse.ArgumentParser(); ap.add_argument("genes"); ap.add_argument("distill"); ap.add_argument("out")
ap.add_argument("--part", type=int, default=0); ap.add_argument("--nparts", type=int, default=1)
ap.add_argument("--seq-mem-gb", type=float, default=48.0, help="s_seq をメモリに読む上限（超えるなら mmap のまま。結果は同じ）")
ap.add_argument("--cds-out", default="", help="組み立てた CDS を <prefix>.bin と <prefix>_idx.npy（gid, par, 位置, 長さ）にも書く")
a = ap.parse_args(); t0 = time.time()
def log(m): print(f"[{time.time()-t0:7.1f}s] {m}", flush=True)

g = sqlite3.connect(f"file:{a.genes}?mode=ro", uri=True)
# CDS の片（gid, parent, pid, s0, e0, so, eo, start, end）。gid・行番号の順（viewer の問い合わせと同じ並び＝同点の親は先に出た方）
cq = ("SELECT f.gid, coalesce(f.parent, -1), f.pid, t.s0, t.e0, coalesce(t.so, 0), coalesce(t.eo, 0), coalesce(f.start, 0), coalesce(f.end, 0) "
      "FROM feature f JOIN feature_tok t ON t.fid = f.fid WHERE f.type IN ('CDS','cds') AND f.gid IS NOT NULL ORDER BY f.fid")
# ★11-18: 遺伝子に属さない CDS（gid が NULL。親の gene 行が断片をまたいで捨てられた・親を辿れない等）は判定できないので除く。
#   以前は None が混じって np.array(.., int64) が TypeError で落ちた（ダイズ MC 17 本の GenBank GFF）
parts = []; cur = g.execute(cq)
while True:
    rs = cur.fetchmany(200000)
    if not rs: break
    parts.append(np.array(rs, np.int64))
C = np.concatenate(parts); del parts
C = C[np.argsort(C[:, 0], kind="stable")]
gids_all = np.unique(C[:, 0])
lo_g, hi_g = 0, len(gids_all)
if a.nparts > 1:
    lo_g = len(gids_all) * a.part // a.nparts; hi_g = len(gids_all) * (a.part + 1) // a.nparts
mine = gids_all[lo_g:hi_g]
sel = (C[:, 0] >= mine[0]) & (C[:, 0] <= mine[-1]) if len(mine) else np.zeros(len(C), bool)
C = C[sel]
strand = dict(g.execute("SELECT gid, strand FROM gene"))
has_proj = any(c[1] == "proj" for c in g.execute("PRAGMA table_info(gene)"))
proj_of = dict(g.execute("SELECT gid, proj FROM gene WHERE proj IS NOT NULL")) if has_proj else {}
gpseudo = {r[0] for r in g.execute("SELECT gid FROM gene WHERE pseudo = 1")}
# 元の遺伝子（写しでない）の CDS の attrs（親ごとに最初の行）と、セレノシステインの転写産物
attrs = {}
aq = ("SELECT f.gid, coalesce(f.parent, -1), f.attrs FROM feature f JOIN gene g ON g.gid = f.gid WHERE f.type IN ('CDS','cds') AND g.proj IS NULL ORDER BY f.fid" if has_proj
      else "SELECT gid, coalesce(parent, -1), attrs FROM feature WHERE type IN ('CDS','cds') ORDER BY fid")
for gid_, par_, at_ in g.execute(aq): attrs.setdefault((gid_, par_), at_ or "")
sec = {(r[0], r[1]) for r in g.execute("SELECT gid, coalesce(parent, -1) FROM feature WHERE type = 'stop_codon_redefined_as_selenocysteine'")}
unanch = dict(g.execute("SELECT gid, unanch FROM gene_qc")) if g.execute("SELECT 1 FROM sqlite_master WHERE name = 'gene_qc'").fetchone() else {}
def flags(gid, par):   # (qc のビット 1 pseudo・4 partial, Sec か, transl_table 11 か)。写しは元の遺伝子の同じ親で
    src = proj_of.get(gid, gid); sk, se, t11 = ann_flags(attrs.get((src, par), ""), src in gpseudo)
    return sk, se or (src, par) in sec, t11
log(f"CDS の片 {len(C):,}、遺伝子 {len(mine):,}（全 {len(gids_all):,} の {a.part + 1}/{a.nparts}）")

st = SeqStore(a.distill, a.seq_mem_gb, log=log)
pr = PathReader(a.distill)
CODE = np.full(256, 4, np.int64)
for i, c in enumerate(b"TCAG"): CODE[c] = i
AAS = np.frombuffer(b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", np.uint8)
log("配列を開いた")

AAS_SEC = AAS.copy(); AAS_SEC[CODE[ord('T')] * 16 + CODE[ord('G')] * 4 + CODE[ord('A')]] = ord('U')
def summarize(gid, cds, npiece, par):
    sk, se, t11 = flags(gid, par)
    nc = len(cds) // 3
    if nc:
        cc = CODE[cds[:nc * 3]].reshape(nc, 3); bad = (cc == 4).any(1)
        aa = np.where(bad, ord('X'), (AAS_SEC if se else AAS)[np.minimum(cc[:, 0] * 16 + cc[:, 1] * 4 + cc[:, 2], 63)])
        stp = np.flatnonzero(aa == ord('*')); stop = len(stp) > 0; naa = int(stp[0]) if stop else nc
    else: stop = False; naa = 0
    qc = sk | (2 if unanch.get(gid, 0) > 0 else 0)
    return (gid, par, len(cds), naa, stop, bytes(cds[:3]) in (STARTS11 if t11 else STARTS), npiece, qc)

# 1) 仕事を決める（gid の順、以前と同じ規則）: 遺伝子ごとに (親の並び, 選んだ親)。仕事 = (gid, par, pid, 片の行)
starts = np.flatnonzero(np.r_[True, C[1:, 0] != C[:-1, 0]]); ends = np.r_[starts[1:], len(C)]
plan = []    # 遺伝子ごとに [(par, best, 仕事の番号), ...]。決める途中で例外の出た遺伝子は以前と同じく丸ごと飛ばす
tasks = []   # (gid, par, pid, rows)
for j, (s_, e_) in enumerate(zip(starts, ends)):
    R = C[s_:e_]; gid = int(R[0, 0])
    try:
        seen = []; cbp = {}
        for r in R:
            p_ = int(r[1])
            if p_ not in seen: seen.append(p_)
            cbp[p_] = cbp.get(p_, 0) + int(r[8] - r[7] + 1)
        own = gid not in proj_of
        src = proj_of.get(gid, gid)
        best = pick_parent(seen, cbp, {p_: attrs.get((src, p_), "") for p_ in seen})
        # 元の遺伝子は親ごとに（写しが別の親を写していても比べられるように）。写しは選んだ親だけ
        mine_ = []
        for par in (seen if (own and has_proj) else [best]):
            m = R[R[:, 1] == par]; mine_.append((par, best, len(tasks))); tasks.append((gid, par, int(m[0, 2]), m))
        plan.append((gid, mine_))
    except Exception as e:
        print(f"  gid {gid}: {e}", file=sys.stderr)
log(f"仕事（写し × 親）{len(tasks):,}、パス {len({t[2] for t in tasks}):,}")

# 2) パスの順に: パスの掛かる区間を 1 回だけ読み、そのパスの仕事を全部片付ける
reqs = {}
for gid, par, pid, m in tasks:
    lo = int(m[:, 3].min()); hi = int(max(m[:, 4].max(), m[:, 3].max() + 1))
    o = reqs.get(pid); reqs[pid] = (lo, hi) if o is None else (min(o[0], lo), max(o[1], hi))
by_pid = {}
for k, t in enumerate(tasks): by_pid.setdefault(t[2], []).append(k)
out = [None] * len(tasks)   # 仕事ごとに (結果 or None, cds or None) / 例外は ("err", 例外)
nread = 0; ndone = 0
for pid, lo, tok, ori in pr.spans(reqs):
    nread += 1
    for k in by_pid[pid]:
        gid, par, _, m = tasks[k]
        try:
            cds, npc = assemble(m, tok, ori, lo, st, strand.get(gid) == "-")
            out[k] = (summarize(gid, cds, npc, par) if cds is not None else None, cds if a.cds_out else None)
        except Exception as e:
            out[k] = ("err", e)
        ndone += 1
        if ndone % 100000 == 0: log(f"  {ndone:,}/{len(tasks):,}（パス {nread:,}/{len(reqs):,}）")
pr.close()
log(f"組み立て {ndone:,}、パスの読み {nread:,} 回")

# 3) 遺伝子の順に戻す（例外の出た親から後ろは以前と同じく捨て、メッセージを出す）
res = []   # (gid, par, L, aa, stop, start, npiece, qc, chosen)
cds_keep = []
for gid, mine_ in plan:
    for par, best, k in mine_:
        r = out[k]
        if isinstance(r[0], str) and r[0] == "err":
            print(f"  gid {gid}: {r[1]}", file=sys.stderr); break
        sm, cds = r
        if sm: res.append(sm + (par == best,)); cds_keep.append(cds)
if a.cds_out:
    lens = np.array([len(c) for c in cds_keep], np.int64); offs = np.concatenate([[0], np.cumsum(lens)[:-1]]) if len(lens) else lens
    with open(a.cds_out + ".bin.tmp", "wb") as f:
        for c in cds_keep: f.write(np.ascontiguousarray(c).tobytes())
    os.replace(a.cds_out + ".bin.tmp", a.cds_out + ".bin")
    np.save(a.cds_out + "_idx.npy", np.stack([np.array([r[0] for r in res], np.int64), np.array([r[1] for r in res], np.int64), offs, lens], 1) if res else np.zeros((0, 4), np.int64))
    log(f"→ {a.cds_out}.bin（{int(lens.sum()):,} 塩基）・{a.cds_out}_idx.npy")
cols = list(zip(*res)) if res else [[]] * 9
np.savez(a.out, gid=np.array(cols[0], np.int64), par=np.array(cols[1], np.int64), L=np.array(cols[2], np.int64), aa=np.array(cols[3], np.int64),
         stop=np.array(cols[4], bool), start=np.array(cols[5], bool), npiece=np.array(cols[6], np.int64), qc=np.array(cols[7], np.int64), chosen=np.array(cols[8], bool))
log(f"→ {a.out}（{len(res):,} 行）")
