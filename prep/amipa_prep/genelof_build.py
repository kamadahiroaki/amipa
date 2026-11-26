#!/usr/bin/env python3
"""遺伝子の写しごとの機能喪失の目安を前計算する（2026-11-12）。設計 amipa-lab/plans/viewer-cold-bounded.md ⑤。

使い方: genelof_build.py <db>.genes <db>.distill <out>.npz [--gcol <gcol>] [--part K --nparts N]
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
  計算の式・出力（行の順も）は以前と同じ。--cds-out <prefix> で組み立てた CDS も書き出す（既定では書かない）
11-20 seqio §3.2: CDS の片・遺伝子の鎖・写しの元・親ごとの印（attrs）を .genes の SQL（feature ⋈ feature_tok ほか 6 回の問い合わせ）でなく gcol から
11-21: 組み立てと翻訳の数えは Rust（prep/core/cds_core の lof_run）。仕事の決め方・印・出力は Python のまま。--py で以前の Python の経路（出力は同じ）
"""
import argparse, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cds_rules import pick_parent_rk, STARTS, STARTS11
import gcol
from cds_extract import SeqStore, PathReader, assemble

ap = argparse.ArgumentParser(); ap.add_argument("genes"); ap.add_argument("distill"); ap.add_argument("out")
ap.add_argument("--part", type=int, default=0); ap.add_argument("--nparts", type=int, default=1)
ap.add_argument("--seq-mem-gb", type=float, default=48.0, help="s_seq をメモリに読む上限（超えるなら mmap のまま。結果は同じ）")
ap.add_argument("--gcol", default="", help="遺伝子の列ファイル（genes_project.py --gcol-out）。無ければ .genes から作る")
ap.add_argument("--cds-out", default="", help="組み立てた CDS を <prefix>.bin と <prefix>_idx.npy（gid, par, 位置, 長さ）にも書く")
ap.add_argument("--py", action="store_true", help="CDS の組み立て・翻訳を Python（numpy）で（11-21 以前の経路。既定は Rust の cds_core。出力は同じ）")
ap.add_argument("--threads", type=int, default=int(os.environ.get("NSLOTS", "1") or 1), help="Rust の組み立てのスレッド数（パスごとに並列。出力は変わらない）")
a = ap.parse_args(); t0 = time.time()
def log(m): print(f"[{time.time()-t0:7.1f}s] {m}", flush=True)

# 11-20 seqio §3.2: .genes を SQL で結合して読む代わりに、遺伝子の列ファイル（gcol.py）を順に読む（--gcol が無ければ .genes から作る）
_FKEYS = ("f_ty", "f_gid", "f_par", "f_pid", "f_s0", "f_e0", "f_so", "f_eo", "f_start", "f_end")
_GKEYS = ("g_gid", "g_strand", "g_proj", "g_pseudo", "g_unanch", "s_gid", "s_par", "a_gid", "a_par", "a_excl", "a_pr", "a_pseudo", "a_partial", "a_sec", "a_t11")
def cds_rows(Df):
    """CDS の片（gid, parent, pid, s0, e0, so, eo, start, end）。fid の順（viewer の問い合わせと同じ並び＝同点の親は先に出た方）を gid で安定に並べたもの。
    ★11-18: 遺伝子に属さない CDS（gid が NULL。親の gene 行が断片をまたいで捨てられた・親を辿れない等）は判定できないので除く（gcol に入っていない）"""
    _m = Df["f_ty"] == 0
    C_ = np.stack([Df.pop(k)[_m].astype(np.int64) for k in ("f_gid", "f_par", "f_pid", "f_s0", "f_e0", "f_so", "f_eo", "f_start", "f_end")], 1) if _m.any() else np.zeros((0, 9), np.int64)
    Df.pop("f_ty", None)
    return C_[np.argsort(C_[:, 0], kind="stable")]
# genes-v3 G6: gcol に注釈ファイルの境（parts）があれば、gid の範囲ごとに CDS の片を読んで組み立てる（全ゲノムの CDS を一度に持たない。v2 で仮想 96 GB）。
#   仕事は gid の順なので、範囲ごとの結果をつなげば 1 回で流したものと同じ（行の順も）。--part・--cds-out・--py のときは以前どおり 1 回で
BATCHES = gcol.gid_batches(a.gcol, int(os.environ.get("AMIPA_GENES_BATCH_ROWS", "50000000"))) if (a.nparts == 1 and not a.cds_out and not a.py) else []
if len(BATCHES) > 1:
    try:
        import cds_core as _cc; BATCHES = BATCHES if hasattr(_cc, "lof_run") else []
    except ImportError: BATCHES = []
if len(BATCHES) > 1:
    D, M = gcol.load(a.genes, a.gcol or None, log, keys=_GKEYS)
    C = np.zeros((0, 9), np.int64)
else:
    BATCHES = []
    D, M = gcol.load(a.genes, a.gcol or None, log, keys=_FKEYS + _GKEYS, fsel=lambda get: get("f_ty") == 0)
    C = cds_rows(D)
gids_all = np.unique(C[:, 0])
lo_g, hi_g = 0, len(gids_all)
if a.nparts > 1:
    lo_g = len(gids_all) * a.part // a.nparts; hi_g = len(gids_all) * (a.part + 1) // a.nparts
mine = gids_all[lo_g:hi_g]
sel = (C[:, 0] >= mine[0]) & (C[:, 0] <= mine[-1]) if len(mine) else np.zeros(len(C), bool)
C = C[sel]
log(f"CDS の片 {len(C):,}、遺伝子 {len(mine):,}（全 {len(gids_all):,} の {a.part + 1}/{a.nparts}）")
st = SeqStore(a.distill, a.seq_mem_gb, log=log)
pr_off = np.load(f"{a.distill}/p_off.npy").astype(np.int64)

def fast_path(C=C, save=True):
    """11-25 genes-down: 仕事の決め方（下の Python の経路の 1)〜3)）を numpy でまとめて、組み立てを Rust でパスごとに並列に。
    規則・仕事の順・出力（行の順も）は以前と同じ。戻り値 False は Rust が使えない（以前の経路で）。save=False なら出力の dict を返す（genes-v3 の gid の範囲ごと）"""
    try:
        import cds_core
    except ImportError:
        if os.environ.get("AMIPA_REQUIRE_RUST") == "1": sys.exit("cds_core（Rust）が読めない。prep のイメージでは必ず入っている（AMIPA_REQUIRE_RUST=1）。イメージを焼き直す")
        log("cds_core（Rust）が無いので Python の経路で（prep コンテナには入っている。手元なら prep/core/cds_core を maturin build して入れる）"); return False
    _t = np.load(f"{a.distill}/p_tok.npy", mmap_mode="r"); _o = np.load(f"{a.distill}/p_ori.npy", mmap_mode="r")
    tdt, tof, tn, odt, oof = _t.dtype, _t.offset, _t.shape[0], _o.dtype, _o.offset; del _t, _o
    if tdt != np.dtype("<i4") or odt != np.dtype("u1"):
        log(f"p_tok・p_ori の型 {tdt}・{odt} は cds_core が読めないので Python の経路で"); return False
    gg = D["g_gid"].astype(np.int64)
    def gidx(x):   # gid → gene 側の添字（無ければ -1）
        x = np.asarray(x, np.int64)
        if not len(gg): return np.full(len(x), -1, np.int64)
        j = np.minimum(np.searchsorted(gg, x), len(gg) - 1)
        return np.where(gg[j] == x, j, -1)
    def gval(x, k, dflt):
        j = gidx(x)
        if not len(gg): return np.full(len(j), dflt)
        return np.where(j >= 0, D[k][np.maximum(j, 0)], dflt)
    n = len(C)
    gid = C[:, 0]; par = C[:, 1]
    # (gid, 親) の組: 遺伝子の中で親が最初に出た行、CDS の bp の和、行の数。組は最初の行の順（＝遺伝子の順、その中は親の出た順）
    o = gcol.order_gid_par(gid, par) if n else np.zeros(0, np.int64)
    gs = np.flatnonzero(np.r_[True, (gid[o][1:] != gid[o][:-1]) | (par[o][1:] != par[o][:-1])]) if n else np.zeros(0, np.int64)
    ge = np.r_[gs[1:], n] if n else gs
    first = o[gs]
    bp = (C[o, 8] - C[o, 7] + 1)
    cbp = np.add.reduceat(bp, gs) if n else np.zeros(0, np.int64)
    k_ = np.argsort(first, kind="stable"); gs, ge, first, cbp = gs[k_], ge[k_], first[k_], cbp[k_]
    q_gid = gid[first]; q_par = par[first]; ng = len(first)
    has_proj = M["has_proj"]
    pj = gval(q_gid, "g_proj", -1).astype(np.int64) if has_proj else np.full(ng, -1, np.int64)
    own = pj < 0
    src = np.where(own, q_gid, pj)
    fnd, excl, prk, apseudo, apart, asec, at11 = gcol.flag_lookup(D, src, q_par)
    # 選ぶ親（cds_rules.pick_parent_rk）: 除外でない親があればその中で、(優先度, CDS の bp) の最大、同点は先に出た親
    gb = np.flatnonzero(np.r_[True, q_gid[1:] != q_gid[:-1]]) if ng else np.zeros(0, np.int64)
    gsz = np.diff(np.r_[gb, ng]); gene_of = np.repeat(np.arange(len(gb)), gsz)
    anyok = np.zeros(len(gb), bool); np.logical_or.at(anyok, gene_of, ~excl)
    elig = (~excl) | ~anyok[gene_of]
    rk = np.lexsort((np.arange(ng), -cbp, -prk, ~elig, gene_of))
    best_q = rk[np.r_[True, gene_of[rk][1:] != gene_of[rk][:-1]]] if ng else np.zeros(0, np.int64)
    isbest = np.zeros(ng, bool); isbest[best_q] = True
    best_par = q_par[best_q][gene_of]
    # 仕事: 元の遺伝子（写しでない）は親ごとに（写しがあるとき）、他は選んだ親だけ。仕事の番号は組の順
    tsel = np.flatnonzero((own & bool(has_proj)) | isbest)
    nt = len(tsel)
    t_gid = q_gid[tsel]; t_par = q_par[tsel]; t_best = best_par[tsel]
    t_pid = C[first[tsel], 2]
    t_len = (ge - gs)[tsel]
    log(f"仕事（写し × 親）{nt:,}、パス {len(np.unique(t_pid)):,}")
    # 仕事の行（組の中は行の順）と、パスごとに読む区間（その pid の仕事の全部の行の s0 の最小、max(e0, s0+1) の最大）
    ordr = np.argsort(t_pid, kind="stable")   # pid の順（同じ pid は仕事の番号の順）
    ln = t_len[ordr]; ro = np.zeros(nt + 1, np.int64); ro[1:] = np.cumsum(ln)
    st0 = gs[tsel][ordr]
    ridx = o[np.repeat(st0 - ro[:-1], ln) + np.arange(int(ro[-1]))] if nt else np.zeros(0, np.int64)
    rows4 = C[ridx][:, 3:7].copy() if nt else np.zeros((0, 4), np.int64)
    rpid = np.repeat(t_pid[ordr], ln)
    rp, rfirst = np.unique(rpid, return_index=True)
    if len(rpid):
        lo_r = np.minimum.reduceat(rows4[:, 0], rfirst); hi_r = np.maximum.reduceat(np.maximum(rows4[:, 1], rows4[:, 0] + 1), rfirst)
    else: lo_r = hi_r = np.zeros(0, np.int64)
    # 印（flags）: 写しは元の遺伝子の同じ親で。Sec は (元, 親) が Sec の行にあるか
    fsrc = src[tsel]
    gps = gval(fsrc, "g_pseudo", 0) == 1
    sk = np.where(fnd[tsel], (gps | apseudo[tsel]).astype(np.int64) | np.where(apart[tsel], 4, 0), gps.astype(np.int64))
    se = (asec[tsel] & fnd[tsel]) | gcol.pair_in(D["s_gid"], D["s_par"], fsrc, t_par)
    t11 = at11[tsel] & fnd[tsel]
    qc = sk | np.where(gval(t_gid, "g_unanch", 0) > 0, 2, 0)
    minus = gval(t_gid, "g_strand", 0) == -1
    log(f"仕事を決めた（行 {len(rows4):,}、読むパス {len(rp):,}）→ Rust {a.threads} スレッド")
    rs, L_, aa_, stop_, start_, npc_, cdsb, cdsl, errs = cds_core.lof_run(
        st.s_seq, st.s_off, st.inv, f"{a.distill}/p_tok.npy", int(tof), f"{a.distill}/p_ori.npy", int(oof), int(tn), pr_off,
        rp.astype(np.int64), lo_r.astype(np.int64), hi_r.astype(np.int64), t_pid[ordr].astype(np.int64), ro, np.ascontiguousarray(rows4, np.int64),
        minus[ordr].astype(np.uint8), se[ordr].astype(np.uint8), t11[ordr].astype(np.uint8), bool(a.cds_out), int(a.threads))
    log(f"組み立て {nt:,}、パスの読み {len(rp):,} 回")
    # 仕事の順に戻す
    inv_o = np.empty(nt, np.int64); inv_o[ordr] = np.arange(nt)
    R_ = np.asarray(rs)[inv_o]
    keep = R_ == 0
    if len(errs):   # 例外の出た仕事から後ろ（同じ遺伝子の中）は以前と同じく捨て、メッセージを出す
        em = dict(errs); bad = np.zeros(nt, bool)
        tg = gene_of[tsel]
        done = set()
        for i in sorted(int(ordr[k]) for k, _ in errs):   # 仕事の番号（Rust の並びの k → ordr[k]）の順
            g_ = int(tg[i])
            if g_ in done: continue
            done.add(g_); print(f"  gid {int(t_gid[i])}: {em[int(inv_o[i])]}", file=sys.stderr)
            bad |= (tg == g_) & (np.arange(nt) >= i)
        keep &= ~bad
    w = np.flatnonzero(keep); wo = inv_o[w]
    out = dict(gid=t_gid[w].astype(np.int64), par=t_par[w].astype(np.int64), L=np.asarray(L_)[wo].astype(np.int64), aa=np.asarray(aa_)[wo].astype(np.int64),
               stop=np.asarray(stop_)[wo].astype(bool), start=np.asarray(start_)[wo].astype(bool), npiece=np.asarray(npc_)[wo].astype(np.int64), qc=qc[w].astype(np.int64),
               chosen=(t_par[w] == t_best[w]))
    if a.cds_out:
        co = np.zeros(nt + 1, np.int64); co[1:] = np.cumsum(cdsl)
        lens = np.asarray(cdsl)[wo].astype(np.int64); offs = np.concatenate([[0], np.cumsum(lens)[:-1]]) if len(lens) else lens
        with open(a.cds_out + ".bin.tmp", "wb") as f:
            for k in wo.tolist(): f.write(np.ascontiguousarray(cdsb[co[k]:co[k + 1]]).tobytes())
        os.replace(a.cds_out + ".bin.tmp", a.cds_out + ".bin")
        np.save(a.cds_out + "_idx.npy", np.stack([out["gid"], out["par"], offs, lens], 1) if len(w) else np.zeros((0, 4), np.int64))
        log(f"→ {a.cds_out}.bin（{int(lens.sum()):,} 塩基）・{a.cds_out}_idx.npy")
    if not save: return out
    np.savez(a.out, **out)
    log(f"→ {a.out}（{len(w):,} 行）")
    return True

if BATCHES:
    outs = []
    for k, rng in enumerate(BATCHES):
        Df, _ = gcol.load(a.genes, a.gcol or None, lambda m: None, keys=_FKEYS, fsel=lambda get: get("f_ty") == 0, gid_range=rng)
        Cb = cds_rows(Df); del Df
        log(f"gid {rng[0]:,}〜{rng[1]:,}（{k + 1}/{len(BATCHES)}）: CDS の片 {len(Cb):,}")
        if len(Cb): outs.append(fast_path(Cb, save=False))
        del Cb
    keys_ = ("gid", "par", "L", "aa", "stop", "start", "npiece", "qc", "chosen")
    out = {k: np.concatenate([o[k] for o in outs]) if outs else np.zeros(0, bool if k in ("stop", "start", "chosen") else np.int64) for k in keys_}
    np.savez(a.out, **out)
    log(f"→ {a.out}（{len(out['gid']):,} 行、gid の範囲 {len(BATCHES)} 個）")
    sys.exit(0)
if not a.py and fast_path(): sys.exit(0)

# ---- 以下は以前の経路（--py、または Rust が使えないとき） ----
pr = PathReader(a.distill)
gminus = set(D["g_gid"][D["g_strand"] == -1].tolist())
has_proj = M["has_proj"]
proj_of = dict(zip(D["g_gid"][D["g_proj"] >= 0].tolist(), D["g_proj"][D["g_proj"] >= 0].tolist())) if has_proj else {}
gpseudo = set(D["g_gid"][D["g_pseudo"] == 1].tolist())
FL = gcol.Flags(D)   # 元の遺伝子（写しでない）の CDS の親ごとの印（attrs の最初の行から）
sec = set(zip(D["s_gid"].tolist(), D["s_par"].tolist()))
unanch = dict(zip(D["g_gid"][D["g_unanch"] != 0].tolist(), D["g_unanch"][D["g_unanch"] != 0].tolist()))
def flags(gid, par):   # (qc のビット 1 pseudo・4 partial, Sec か, transl_table 11 か)。写しは元の遺伝子の同じ親で
    src = proj_of.get(gid, gid); sk, se, t11 = FL.ann(src, par, src in gpseudo)
    return sk, se or (src, par) in sec, t11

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
        best = pick_parent_rk(seen, cbp, {p_: FL.rank(src, p_) for p_ in seen})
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
use_rust = not a.py
if use_rust:
    try:
        import cds_core
    except ImportError:
        if os.environ.get("AMIPA_REQUIRE_RUST") == "1": sys.exit("cds_core（Rust）が読めない。prep のイメージでは必ず入っている（AMIPA_REQUIRE_RUST=1）。イメージを焼き直す")
        log("cds_core（Rust）が無いので Python の経路で（prep コンテナには入っている。手元なら prep/core/cds_core を maturin build して入れる）"); use_rust = False
if use_rust and (pr._f["p_tok"][1] != np.dtype("<i4") or pr._f["p_ori"][1] != np.dtype("u1")):
    log(f"p_tok・p_ori の型 {pr._f['p_tok'][1]}・{pr._f['p_ori'][1]} は cds_core が読めないので Python の経路で"); use_rust = False
if use_rust:
    # 11-21: 組み立て（assemble）と要約の数え（L・aa・stop・start・npiece）を Rust（prep/core/cds_core の lof_run）で。パスの区間の読み（reqs）・仕事の順（pid の順、
    #   同じ pid の中は仕事の番号の順）は上と同じ。印（qc・Sec・transl_table）は Python で
    order = sorted(range(len(tasks)), key=lambda k: tasks[k][2])   # 安定: pid の順、同じ pid は by_pid と同じ番号の順
    fl_ = [flags(tasks[k][0], tasks[k][1]) for k in order]
    ro = np.zeros(len(order) + 1, np.int64)
    if order: ro[1:] = np.cumsum([len(tasks[k][3]) for k in order])
    rows4 = np.concatenate([tasks[k][3][:, 3:7] for k in order]).astype(np.int64) if order else np.zeros((0, 4), np.int64)
    rp = sorted(reqs)
    ft, fo = pr._f["p_tok"], pr._f["p_ori"]
    rs, L_, aa_, stop_, start_, npc_, cdsb, cdsl, errs = cds_core.lof_run(
        st.s_seq, st.s_off, st.inv, f"{a.distill}/p_tok.npy", int(ft[2]), f"{a.distill}/p_ori.npy", int(fo[2]), int(ft[3]), pr.p_off.astype(np.int64),
        np.array(rp, np.int64), np.array([reqs[x][0] for x in rp], np.int64), np.array([reqs[x][1] for x in rp], np.int64),
        np.array([tasks[k][2] for k in order], np.int64), ro, rows4,
        np.array([tasks[k][0] in gminus for k in order], np.uint8), np.array([f[1] for f in fl_], np.uint8), np.array([f[2] for f in fl_], np.uint8), bool(a.cds_out))
    errm = dict(errs); co = np.zeros(len(order) + 1, np.int64)
    if a.cds_out: co[1:] = np.cumsum(cdsl)
    for i, k in enumerate(order):
        gid, par, _, _ = tasks[k]; r_ = int(rs[i])
        if r_ == 2: out[k] = ("err", errm.get(i, "?")); continue
        if r_ == 1: out[k] = (None, None); continue
        qc = fl_[i][0] | (2 if unanch.get(gid, 0) > 0 else 0)
        out[k] = ((gid, par, int(L_[i]), int(aa_[i]), bool(stop_[i]), bool(start_[i]), int(npc_[i]), qc), cdsb[co[i]:co[i + 1]] if a.cds_out else None)
    nread = len(rp); ndone = len(order)
else:
  for pid, lo, tok, ori in pr.spans(reqs):
    nread += 1
    for k in by_pid[pid]:
        gid, par, _, m = tasks[k]
        try:
            cds, npc = assemble(m, tok, ori, lo, st, gid in gminus)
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
