#!/usr/bin/env python3
"""遺伝子の写しごとに、参照の転写産物に対する配列の違いの効果を前計算する（2026-11-20）。

使い方: genevar_build.py <db>.genes <db>.distill <out>.npz [--part K --nparts N]
  N 分割のときは元の遺伝子（参照の遺伝子）を N 組に分けた K 番目だけ（同じ元の遺伝子の写しは同じ組に入る＝「9 割の株が同じ」を数えられる）

二つの物差し:
  A（配列の違いの効果）… 写し（gene.proj あり）ごとに、参照の選んだ転写産物（cds_rules.pick_parent）の CDS と、それをグラフで写した
     株の CDS を組み立て、塩基で大域整列（帯つきの Gotoh。長さが同じで違いが 4 か所以下なら整列せずに位置で比べる）し、コドンごとに分類する:
       0 synonymous・1 missense・2 stop_gained・3 stop_lost・4 start_lost・5 inframe_ins・6 inframe_del・7 frameshift
     読み枠: 株の塩基の位置が 3 の倍数で揃い、3 塩基が欠けずに続くコドンだけを比べる（読み枠のずれた区間のコドンは数えない）。
     frameshift は、それまでの挿入−欠失の差が 3 の倍数から外れた indel ごとに 1 つ（ずれが戻った位置と、株の翻訳が止まる位置を持つ）。
     CDS の最後のコドンが終止でなければ（GTF など終止コドンを CDS に含めない注釈）、参照・株とも 3 塩基先まで読んで比べる。
     機能喪失（A）: start_lost、株のタンパク質をその終止までで参照の 9 割未満にする stop_gained、20 コドン以内に戻らない frameshift。
       判定できる写しの 9 割以上（5 本以上）が同じ機能喪失の事象を持つときは、参照の側が外れ値とみなす（状態 4）。
       写しの CDS の片が参照より少ない・端を決められない（gene_qc.unanch）・参照が pseudo/partial のときは判定しない（状態 3）。
  B（株自身の注釈の妥当性）… 株の注釈の遺伝子（gene.orth あり）の選んだ転写産物を翻訳し、
       開始・終止・途中の終止・長さが 3 の倍数か、を調べ、同じパスの写し（対）と CDS の片の境界を比べる:
       1 ok・2 exondiff（読み枠は保つが CDS の境界が参照の写しと違う＝注釈がエキソンの境界を動かした）・3 trunc（途中の終止が参照の 9 割より前）・
       4 nostart・5 nostop・6 nomult3（長さが 3 の倍数でない）・8 partial（注釈が pseudo・partial で判定しない）
  対（pair）… 同じパスの、同じ参照の遺伝子の注釈（orth）と写し（proj）でトークンの範囲が最も重なるもの。B の exondiff と、写しの行に対の注釈の B を出すのに使う。
  11-21: 注釈の遺伝子も自分の CDS で A を持つ（以前は対の写しの A を借りていた）。比べる組（own_pair）: 注釈の転写産物のうち写した元
    （CAT の source_transcript、版番号を問わない）が参照の選んだ転写産物と同じものがあれば、それと参照の選んだ転写産物。無ければ注釈の選んだ
    転写産物と、その写した元に当たる参照の転写産物（無ければ参照の選んだもの）。ref_aa はその参照の転写産物の長さ。9 割の判定は写しと注釈で別々に数える
    11-21（ユーザ判断）: B も同じ組の注釈の転写産物で（trunc の閾値も A が比べた参照の転写産物の長さ）。写した元の id があるのに参照に無い注釈は A を判定しない（状態 6）
11-21: CDS の組み立て・整列・コドンの分類は Rust（prep/core/cds_core の var_run）。何を比べるか・判定しない条件・9 割の判定・出力は Python のまま。
  --py で以前の Python（numpy・numba）の経路（出力は同じ。cds_core が入っていなければ自動で Python）
出力（npz）:
  gene 表: gid, pair, a_st（0 対象外・1 判定して機能喪失なし・2 機能喪失・3 判定しない・4 機能喪失だが 9 割以上の株が同じ・5 整列できない・
           6 判定しない（注釈の転写産物の写した元が参照の注釈に無く、別の転写産物どうしを比べた。事象は持つ＝ホバーにだけ出す。a_aa・a_ty は参考）),
           a_aa（機能喪失の事象の参照のアミノ酸位置）, a_ty（その種類）, cnt（8 種類の数, int32 × 8）, b_st, b_aa（株の注釈の翻訳のアミノ酸数）,
           ref_aa（参照のタンパク質のアミノ酸数。終止を除く）, cat（株の注釈の転写産物の CAT の属性の要約。無ければ空）
  事象表: ev_gid, ev_ty, ev_pos（参照のアミノ酸位置 1 始まり）, ev_ref, ev_alt（アミノ酸は文字コード。indel は欠失・挿入の塩基数、
           frameshift は ref=挿入−欠失の差（符号つき）・alt=ずれた位置から株の翻訳が止まるまでのコドン数（止まらなければ 0））,
           ev_tok（株のパスのトークンの添字＝viewer が座標に直す）, ev_fl（1: 判定できる写しの 9 割以上が同じ事象を持つ。12-15: 開始コドンが整列しない開始喪失と
           CDS の先頭の欠けの位置を stl_cause で置き直したもの 2 継ぎ目・4 上流がパスに無い（その行は状態 3）・8 株が開始コドンのノードを通る）
"""
import argparse, os, re, sqlite3, sys, time, zlib
from collections import defaultdict, Counter
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cds_rules import pick_parent_rk, STARTS, STARTS11
from cds_extract import SeqStore, PathReader
import gcol
from pathnames import sample_of, resolve_ref_distill

ap = argparse.ArgumentParser(); ap.add_argument("genes"); ap.add_argument("distill"); ap.add_argument("out")
ap.add_argument("--part", type=int, default=0); ap.add_argument("--nparts", type=int, default=1)
ap.add_argument("--band", type=int, default=32, help="整列の帯の半幅の初期値（端に触れたら倍にして解き直す）")
ap.add_argument("--gcol", default="", help="遺伝子の列ファイル（genes_project.py --gcol-out）。無ければ .genes から作る")
ap.add_argument("--seq-mem-gb", type=float, default=48.0, help="s_seq をメモリに読む上限（超えるなら mmap のまま。結果は同じ）")
ap.add_argument("--max-cells", type=float, default=2e8, help="整列の格子の上限（超える写しは状態 5）")
ap.add_argument("--py", action="store_true", help="CDS の組み立て・整列・分類を Python（numpy/numba）で（11-21 以前の経路。既定は Rust の cds_core。出力は同じ）")
ap.add_argument("--threads", type=int, default=int(os.environ.get("NSLOTS", "1") or 1), help="Rust の組み立て・整列のスレッド数（パスごとに並列。出力は変わらない）")
ap.add_argument("--no-split", action="store_true", help="大きな gcol でも 1 本で流す（既定は元の遺伝子の組に分けて子プロセスで順に。genes-v3 G6）")
a = ap.parse_args(); t0 = time.time()
def log(m): print(f"[{time.time()-t0:7.1f}s] {m}", flush=True)

# genes-v3 G6: gcol の feature 側が大きいとき（全ゲノム）は、元の遺伝子を N 組に分け（--part k --nparts N と同じ）、組ごとに新しいプロセス（spawn）で順に流して
#   npz をつなぐ。1 つのプロセスが持つ CDS の片・辞書が 1/N になる（v2 で仮想 128 GB）。行は組の順に並ぶ（1 本のときと行の順は違うが、遺伝子ごとの値・事象は同じ。
#   genex は遺伝子ごとに引くので .genex は同じ）。AMIPA_GENEVAR_PART_ROWS（既定 2 億行）ごとに 1 組
if a.nparts == 1 and not a.no_split and a.gcol and os.path.exists(a.gcol):
    _gf = gcol.GcolFile(a.gcol); _nf = _gf.n("f_fid"); _gf.close()
    _N = -(-_nf // int(os.environ.get("AMIPA_GENEVAR_PART_ROWS", "200000000")))
    if _N > 1:
        import subprocess
        log(f"gcol の feature 側 {_nf:,} 行 → 元の遺伝子を {_N} 組に分けて順に流す")
        outs = []
        for k in range(_N):
            pk = f"{a.out}.part{k}.npz"
            cmd = [sys.executable, os.path.abspath(__file__), a.genes, a.distill, pk, "--part", str(k), "--nparts", str(_N), "--band", str(a.band), "--gcol", a.gcol,
                   "--seq-mem-gb", str(a.seq_mem_gb), "--max-cells", str(a.max_cells), "--threads", str(a.threads)] + (["--py"] if a.py else [])
            r = subprocess.run(cmd)
            if r.returncode != 0: sys.exit(f"[genevar] 組 {k} が失敗（{r.returncode}）")
            outs.append(pk)
        Z = [dict(np.load(p_, allow_pickle=True)) for p_ in outs]
        merged = {k: (Z[0][k] if k == "ev_names" else np.concatenate([z[k] for z in Z])) for k in Z[0]}   # ev_names は種類の名前の表（組ごとに同じ）
        np.savez(a.out, **merged)
        for p_ in outs: os.remove(p_)
        log(f"→ {a.out}（{len(merged['gid']):,} 行、{_N} 組をつないだ）")
        sys.exit(0)

EV = ["synonymous", "missense", "stop_gained", "stop_lost", "start_lost", "inframe_ins", "inframe_del", "frameshift"]
SYN, MIS, SG, SL, STL, INS, DEL, FS = range(8)
FS_RESTORE = 20      # frameshift がこのコドン数以内に戻れば機能喪失としない
TRUNC = 0.9          # 参照のタンパク質のこの割合より前の終止は機能喪失

# 11-20 seqio §3.2: .genes を SQL で結合して読む（feature ⋈ feature_tok、feature を 3 回）代わりに、遺伝子の列ファイル（gcol.py）を順に読む
D, M = gcol.load(a.genes, a.gcol or None, log, keys=("f_ty", "f_gid", "f_par", "f_pid", "f_s0", "f_e0", "f_so", "f_eo", "f_start", "f_end",
                                                    "g_gid", "g_pid", "g_strand", "g_proj", "g_orth", "g_pseudo", "g_unanch", "g_has_tok", "g_s0", "g_e0",
                                                    "s_gid", "s_par", "a_gid", "a_par", "a_excl", "a_pr", "a_pseudo", "a_partial", "a_sec", "a_t11",
                                                    "t_fid", "t_ioff", "t_itxt", "t_soff", "t_stxt", "c_fid", "c_off", "c_txt"), fsel=lambda get: get("f_ty") == 0)
has_proj = M["has_proj"]; has_orth = M["has_orth"]
if not (has_proj or has_orth): sys.exit("[genevar] gene に proj も orth も無い（参照に対応づいた遺伝子が無い）→ 何もしない")
g = sqlite3.connect(f"file:{a.genes}?mode=ro", uri=True)
meta = dict(g.execute("SELECT key, value FROM meta")); g.close()
p_names = open(f"{a.distill}/p_names.txt").read().splitlines()
REF = meta.get("ref") or resolve_ref_distill(a.distill, None)[0]
ref_pids = {i for i, nm in enumerate(p_names) if REF and sample_of(nm).lower() == REF.lower()}
G = {}   # gid → (pid, strand, proj, orth, pseudo)
_SD = {1: "+", -1: "-", 0: "."}
for gid, pid, sd, proj, orth, pseudo in zip(D["g_gid"].tolist(), D["g_pid"].tolist(), D["g_strand"].tolist(), D["g_proj"].tolist(), D["g_orth"].tolist(), D["g_pseudo"].tolist()):
    G[gid] = (pid, _SD[sd], proj if proj >= 0 else None, orth if orth >= 0 else None, pseudo)
src_of = {gid: (v[2] if v[2] is not None else v[3]) for gid, v in G.items() if (v[2] is not None or v[3] is not None)}
srcs = sorted(set(src_of.values()))
mine_src = set(srcs[a.part::a.nparts]) if a.nparts > 1 else set(srcs)   # 元の遺伝子を順に配る（隣り合う遺伝子が同じ組に偏らない）
want = {x for x, s in src_of.items() if s in mine_src} | mine_src
log(f"遺伝子 {len(G):,}、参照に対応づいた遺伝子 {len(src_of):,}（元の遺伝子 {len(srcs):,}、この組 {len(mine_src):,}）、参照 {REF} のパス {len(ref_pids)}")

# CDS の片（gid, parent, pid, s0, e0, so, eo, start, end）。fid の順
wa = np.array(sorted(want), np.int64)
_m = D.pop("f_ty") == 0
_m[_m] = np.isin(D["f_gid"][_m], wa)   # 11-25: CDS の行だけで isin（値は同じ）
C = np.stack([D.pop(k)[_m].astype(np.int64) for k in ("f_gid", "f_par", "f_pid", "f_s0", "f_e0", "f_so", "f_eo", "f_start", "f_end")], 1) if _m.any() else np.zeros((0, 9), np.int64)
del _m
C = C[np.argsort(C[:, 0], kind="stable")]
cstart = {};
if len(C):
    st_ = np.flatnonzero(np.r_[True, C[1:, 0] != C[:-1, 0]]); en_ = np.r_[st_[1:], len(C)]
    cstart = dict(zip(C[st_, 0].tolist(), zip(st_.tolist(), en_.tolist())))
log(f"CDS の片 {len(C):,}（遺伝子 {len(cstart):,}）")
# 元の注釈（写しでない）の CDS の親ごとの印（attrs の最初の行から）、セレノシステイン、写しの端の点検
class _FlagsSome:
    """gcol.Flags と同じ値を、要る (gid, 親) だけ配列でまとめて引いておく（11-25 genes-down: 全ゲノムで 940 万行の辞書を作らない）。
    prefetch で入れていない鍵は 1 件ずつ配列で引く（値は同じ）"""
    def __init__(self, d):
        self.d = {k: d[k] for k in ("a_gid", "a_par", "a_excl", "a_pr", "a_pseudo", "a_partial", "a_sec", "a_t11")}; self.m = {}
        self.ix = gcol.FlagIndex(self.d)
    def prefetch(self, gids, pars):
        gids = np.asarray(gids, np.int64); pars = np.asarray(pars, np.int64)
        if not len(gids): return
        f, ex, pr_, ps, pa, se_, t1 = self.ix.lookup(gids, pars)
        for gk, pk, ok, v in zip(gids.tolist(), pars.tolist(), f.tolist(), zip(ex.tolist(), pr_.tolist(), ps.tolist(), pa.tolist(), se_.tolist(), t1.tolist())):
            self.m[(gk, pk)] = v if ok else None
    def _get(self, gid, par):
        k = (gid, par)
        if k not in self.m: self.prefetch([gid], [par])
        return self.m[k]
    def rank(self, gid, par):
        v = self._get(gid, par)
        return (bool(v[0]), v[1]) if v else (False, 0)
    def ann(self, gid, par, gene_pseudo=False):
        v = self._get(gid, par)
        if not v: return (1 if gene_pseudo else 0), False, False
        return (1 if (gene_pseudo or v[2]) else 0) | (4 if v[3] else 0), bool(v[4]), bool(v[5])
FL = _FlagsSome(D)
sec = set(zip(D["s_gid"].tolist(), D["s_par"].tolist()))
unanch = dict(zip(D["g_gid"][D["g_unanch"] != 0].tolist(), D["g_unanch"][D["g_unanch"] != 0].tolist()))
gpseudo = {gid for gid, v in G.items() if v[4]}
_ht = D["g_has_tok"] == 1
tokr = {gid_: (s0_, e0_) for gid_, s0_, e0_ in zip(D["g_gid"][_ht].tolist(), D["g_s0"][_ht].tolist(), D["g_e0"][_ht].tolist()) if gid_ in want}
_cfid, _coff, _ctxt = D["c_fid"], D["c_off"], D["c_txt"].tobytes()   # CAT の属性（11-25: 選んだ親の分だけ最後に引く。gcol.cat_of と同じ値）
def cat_many(fids):
    """{fid: 要約}（gcol.cat_of(D) を引くのと同じ。同じ fid が 2 行あれば後の行）"""
    fids = np.asarray(fids, np.int64); out = {}
    if not len(_cfid) or not len(fids): return out
    o_ = np.argsort(_cfid, kind="stable"); ks = _cfid[o_]; j = np.searchsorted(ks, fids, "right") - 1
    ok = (j >= 0) & (ks[np.maximum(j, 0)] == fids)
    for f_, i_ in zip(fids[ok].tolist(), o_[j[ok]].tolist()): out[f_] = _ctxt[_coff[i_]:_coff[i_ + 1]].decode()
    return out
if len(C):   # genes-v3 G6: 転写産物の id・元の転写産物は、この組の CDS の親の分だけ（全ゲノム v2 の 1.9 億転写産物の辞書を作らない。引くのは CDS の親だけ）
    _tm = np.isin(D["t_fid"], np.unique(C[:, 1]))
    _ti = np.flatnonzero(_tm)
    _io, _it, _so, _st = D["t_ioff"], D["t_itxt"].tobytes(), D["t_soff"], D["t_stxt"].tobytes()
    TX = {int(f): (_it[_io[i]:_io[i + 1]].decode(), _st[_so[i]:_so[i + 1]].decode()) for f, i in zip(D["t_fid"][_ti].tolist(), _ti.tolist())}
    del _tm, _ti, _io, _it, _so, _st
else: TX = {}
# 11-21: CDS の親の行 → (id, CAT の source_transcript)。注釈の A で、注釈が写した元の参照の転写産物を選ぶ
_GA = (D["g_gid"].astype(np.int64), D["g_pid"].astype(np.int64), D["g_proj"].astype(np.int64), D["g_orth"].astype(np.int64))   # 対の下ごしらえ（11-25）
del D

_pidx = {}
def _pieces_all():
    """11-25 genes-down: 全遺伝子の pieces_idx をまとめて（genelof_build の fast_path と同じ numpy の手順。規則は pick_parent_rk）"""
    n = len(C)
    if not n: return
    gid = C[:, 0]; par = C[:, 1]
    o = gcol.order_gid_par(gid, par)
    gs = np.flatnonzero(np.r_[True, (gid[o][1:] != gid[o][:-1]) | (par[o][1:] != par[o][:-1])]); ge = np.r_[gs[1:], n]
    first = o[gs]; cbp = np.add.reduceat(C[o, 8] - C[o, 7] + 1, gs)
    k_ = np.argsort(first, kind="stable"); gs, ge, first, cbp = gs[k_], ge[k_], first[k_], cbp[k_]
    q_gid = gid[first]; q_par = par[first]; ng = len(first)
    _gg_, _, _gj_, _ = _GA; _j = np.minimum(np.searchsorted(_gg_, q_gid), len(_gg_) - 1)   # G[gid][2]（proj、無ければ -1）を配列で
    pj = np.where(_gg_[_j] == q_gid, _gj_[_j], -1)
    src = np.where(pj >= 0, pj, q_gid)
    _, excl, prk, _, _, _, _ = FL.ix.lookup(src, q_par)
    gb = np.flatnonzero(np.r_[True, q_gid[1:] != q_gid[:-1]]); gene_of = np.repeat(np.arange(len(gb)), np.diff(np.r_[gb, ng]))
    anyok = np.zeros(len(gb), bool); np.logical_or.at(anyok, gene_of, ~excl)
    elig = (~excl) | ~anyok[gene_of]
    rk = np.lexsort((np.arange(ng), -cbp, -prk, ~elig, gene_of))
    bq = rk[np.r_[True, gene_of[rk][1:] != gene_of[rk][:-1]]]
    for gk, pk, a_, b_ in zip(q_gid[bq].tolist(), q_par[bq].tolist(), gs[bq].tolist(), ge[bq].tolist()):
        _pidx[gk] = (pk, o[a_:b_])
_pieces_all()
log(f"選んだ転写産物 {len(_pidx):,}")
def pieces_idx(gid):
    """遺伝子の選んだ転写産物 (parent, C の行の添字)。写しは 1 つの親しか持たない"""
    r = _pidx.get(gid)
    if r is not None: return r
    se = cstart.get(gid)
    if se is None: r = (None, None)
    else:
        R = C[se[0]:se[1]]
        seen = []; cbp = {}
        for p_, a_, b_ in zip(R[:, 1].tolist(), R[:, 7].tolist(), R[:, 8].tolist()):
            if p_ not in cbp: seen.append(p_); cbp[p_] = 0
            cbp[p_] += b_ - a_ + 1
        src = G[gid][2] if G[gid][2] is not None else gid
        best = pick_parent_rk(seen, cbp, {p_: FL.rank(src, p_) for p_ in seen})
        r = (best, se[0] + np.flatnonzero(R[:, 1] == best))
    _pidx[gid] = r; return r
def pieces_of(gid):
    """遺伝子の選んだ転写産物の CDS の片 (parent, rows)"""
    best, ix = pieces_idx(gid)
    return (None, None) if ix is None else (best, C[ix])
def par_idx(gid, par):
    """遺伝子の親 par の CDS の片の C の行の添字（fid の順）"""
    se = cstart[gid]; return se[0] + np.flatnonzero(C[se[0]:se[1], 1] == par)

# ---- 配列（11-20 seqio §3.3: s_seq はメモリへ、パスはパスの順に、掛かる区間だけ 1 回読む。cds_extract.py） ----
p_off = np.load(f"{a.distill}/p_off.npy")
seqst = SeqStore(a.distill, a.seq_mem_gb, log=log); preader = PathReader(a.distill)
s_id = seqst.s_id; s_off = seqst.s_off; s_seq = seqst.s_seq; inv = seqst.inv
_sbp = np.load(f"{a.distill}/s_bp.npy"); s_bp = np.zeros(int(s_id.max()) + 1, np.int64); s_bp[s_id] = _sbp   # dense → bp
UP = np.arange(256, dtype=np.uint8); UP[ord('a'):ord('z') + 1] -= 32
COMP = np.arange(256, dtype=np.uint8)
for x_, y_ in zip(b"ACGTNacgtn", b"TGCANtgcan"): COMP[x_] = y_
CODE = np.full(256, 4, np.int64)
for i, c in enumerate(b"TCAG"): CODE[c] = i
AAS = np.frombuffer(b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", np.uint8).copy()
AAS_SEC = AAS.copy(); AAS_SEC[CODE[ord('T')] * 16 + CODE[ord('G')] * 4 + CODE[ord('A')]] = ord('U')
STOP = ord('*')

class PathCtx:
    """パス pid のトークン [k0, k1) の文脈。bp は区間の先頭からの相対（同じパスの中の比べ・CDS の組み立てには絶対の bp と同じに働く）。
    トークンの添字（tok・bp の引数）はパスの中の絶対の位置。区間の外の塩基が要るとき（パスの端でなければ）はパス全体を読み直す（以前はいつもパス全体）"""
    __slots__ = ("pid", "k0", "k1", "toks", "ori", "L", "cum", "at0", "at1", "_full")
    def __init__(self, pid, k0=None, k1=None):
        off = int(p_off[pid]); n = int(p_off[pid + 1] - off)
        k0 = 0 if k0 is None else max(0, k0); k1 = n if k1 is None else min(n, k1)
        self.pid = pid; self.k0 = k0; self.k1 = k1; self.at0 = k0 == 0; self.at1 = k1 == n; self._full = None
        self.toks = preader.read("p_tok", off + k0, off + k1).astype(np.int64); self.ori = preader.read("p_ori", off + k0, off + k1).astype(bool)
        self.L = s_bp[self.toks]; self.cum = np.concatenate(([0], np.cumsum(self.L)))
    def bp(self, k, o):   # トークン k の格納向きのオフセット o → bp（区間の先頭から、0 始まり）
        k -= self.k0
        return int(self.cum[k] + (o if self.ori[k] else self.L[k] - 1 - o))
    def tok(self, p):     # bp → トークンの添字（パスの中）
        return int(np.searchsorted(self.cum, p, "right") - 1) + self.k0
    def seq(self, a_, b_):
        """bp [a_, b_]（両端含む）の配列（パスの向き、大文字）"""
        if b_ < a_: return None
        if (a_ < 0 and not self.at0) or (b_ >= self.cum[-1] and not self.at1):
            nfull[0] += 1
            if self._full is None: self._full = PathCtx(self.pid)
            base = int(self._full.cum[self.k0]); return self._full.seq(a_ + base, b_ + base)
        if a_ < 0 or b_ >= self.cum[-1]: return None
        k0 = int(np.searchsorted(self.cum, a_, "right") - 1); k1 = int(np.searchsorted(self.cum, b_, "right") - 1)
        tk = self.toks[k0:k1 + 1]; oo = self.ori[k0:k1 + 1]; si = inv[tk]; L = self.L[k0:k1 + 1]
        ok = si >= 0; sa = np.where(ok, s_off[np.maximum(si, 0)], 0); sb = np.where(ok, s_off[np.maximum(si, 0) + 1], 0)
        ok &= (sb - sa) == L   # 配列の長さが bp と違う（配列の無いノード）は N
        tot = int(L.sum()); tid = np.repeat(np.arange(len(tk)), L); k = np.arange(tot) - np.repeat(np.cumsum(L) - L, L)
        fwd = oo[tid]; idx = np.where(fwd, sa[tid] + k, sb[tid] - 1 - k)
        out = np.where(ok[tid], s_seq[np.clip(idx, 0, len(s_seq) - 1)], ord('N')).astype(np.uint8)
        out = np.where(fwd, out, COMP[out]).astype(np.uint8)
        c0 = int(self.cum[k0]); return UP[out[a_ - c0: b_ - c0 + 1]]
nfull = [0]; nopen = [0]

# 12-21: 写しの CDS が一部しか無い（片が参照より少ない・端が決まらない）ときの理由。状態 3（判定しない）の行の a_ty に入れる（genex の va の上位 4 ビット）。
#   1 コンティグの端（遺伝子の範囲か、その先の参照の CDS の幅以内でパスが終わる）・2 アセンブリのギャップ（同じ範囲に N が 10 個以上続くノード）・
#   3 欠け（コンティグは続くのに CDS の片が足りない＝部分的な欠失）・4 端が決まらない（片の数は足りるが、写しの端を決められない）。
#   注釈の行（do_Aown）は、注釈が部分の印（cds_start_NF など。CAT はアセンブリの切れ目で欠けた転写産物に付ける）を持つときに同じ理由を調べる。
#   欠けかどうかは、注釈の CDS の長さが参照の CDS（naa × 3）の 9 割未満か
#   調べる範囲は写しの CDS のトークン [k0, k1) と、その両側に参照の CDS の幅（5 kb〜300 kb）
CUT_END, CUT_GAP, CUT_DEL, CUT_UNANCH = 1, 2, 3, 4
# 12-21: 「パスの端」でも、同じコンティグの別の断片がその先に続くなら、コンティグの中の N のギャップ（minigraph-cactus は N でパスを断片に分ける。
#   HG01943#1 の TNKS: 長さを見積もった N 540 kb）。断片の並びは p_names.txt（同じ名前）と p_start.npy（コンティグの上の始まり）から
_fragnb = [None]
def frag_cont(pid, side):
    """pid の断片の side 側（-1＝コンティグの前、+1＝後ろ）に同じコンティグの断片があるか"""
    if _fragnb[0] is None:
        nb = {}
        try:
            names = open(os.path.join(a.distill, "p_names.txt")).read().splitlines(); ps = np.load(os.path.join(a.distill, "p_start.npy"))
            grp = {}
            for i, nm in enumerate(names): grp.setdefault(nm, []).append(i)
            for ids in grp.values():
                if len(ids) < 2: continue
                ids.sort(key=lambda i: float(ps[i]))
                for j, i in enumerate(ids): nb[i] = (j > 0, j < len(ids) - 1)
        except Exception as e: log(f"断片の並びを読めない（{e}）: パスの端は全部コンティグの端とみなす")
        _fragnb[0] = nb
    v = _fragnb[0].get(int(pid)); return bool(v and v[0 if side < 0 else 1])
import stl_cause as _stlc
_nn = {}
def node_n(t):
    """ノード t の配列に N が 10 個以上続くか（配列の無いノードは N とみなす）"""
    v = _nn.get(t)
    if v is None:
        si = int(inv[t]) if t < len(inv) else -1
        if si < 0: v = bool(s_bp[t] > 0)
        else:
            b = bytes(s_seq[int(s_off[si]):int(s_off[si + 1])]); v = b"NNNNNNNNNN" in b or b"nnnnnnnnnn" in b
        _nn[t] = v
    return v
def cut_cause(gid, rows, R_gid, rpar, short):
    pid = int(rows[0, 2]); off = int(p_off[pid]); n = int(p_off[pid + 1] - off)
    k0 = int(rows[:, 3].min()); k1 = int(max(rows[:, 4].max(), rows[:, 3].max() + 1))
    span = 20000
    if R_gid is not None and cstart.get(R_gid) is not None:
        rx = par_idx(R_gid, rpar)
        if len(rx): span = int(C[rx, 8].max() - C[rx, 7].min() + 1)
    span = min(300_000, max(5_000, span))
    toks = [crd().read("p_tok", off + k0, off + k1).astype(np.int64)]
    end = False; gapc = False
    if not short:   # 長さは足りる（端が決まらないだけの見込み）: 遺伝子の範囲の中の N と、範囲がパスの端に接するかだけ（両側を辿らない。全ゲノムで速く）
        if any(node_n(int(t)) for t in np.unique(toks[0])): return CUT_GAP
        if (k0 <= 0 and frag_cont(pid, -1)) or (k1 >= n and frag_cont(pid, 1)): return CUT_GAP
        return CUT_END if (k0 <= 0 or k1 >= n) else CUT_UNANCH
    for p0, d in ((k0 - 1, -1), (k1, 1)):
        acc = 0; last = None
        for pos, t in _stlc._walk(crd(), off, n, p0, d, s_bp, span):
            toks.append(t); acc += int(s_bp[t].sum()); last = int(pos[-1])
        if (p0 < 0 or p0 >= n) or (acc < span and last is not None and (last == 0 or last == n - 1)):
            if frag_cont(pid, d): gapc = True
            else: end = True
    T = np.unique(np.concatenate(toks)) if toks else np.zeros(0, np.int64)
    if any(node_n(int(t)) for t in T) or gapc: return CUT_GAP
    if end: return CUT_END
    return CUT_DEL if short else CUT_UNANCH
ncut = Counter()
_crd = [None]
def crd():
    """理由の判定用の読み手（Rust の経路は preader を先に閉じるので別に開く）"""
    if _crd[0] is None: _crd[0] = PathReader(a.distill)
    return _crd[0]
def _own_short(rows, rf):
    bp = int((rows[:, 8] - rows[:, 7] + 1).sum()); return bp < 0.9 * 3 * max(1, rf["naa"])
SPAN = {}   # pid → (最小のトークン位置, 最大の終わり)。この組の CDS の片の全部
if len(C):   # pid ごとの最小・最大を並べ替えで（pid ごとに全行を比べると全ゲノムで パス数 × 片 1,800 万 になって終わらない）
    o_ = np.argsort(C[:, 2], kind="stable"); P_ = C[o_, 2]; S_ = C[o_, 3]; E_ = np.maximum(C[o_, 4], C[o_, 3] + 1)
    b_ = np.flatnonzero(np.r_[True, P_[1:] != P_[:-1]])
    for pid_, lo_, hi_ in zip(P_[b_].tolist(), np.minimum.reduceat(S_, b_).tolist(), np.maximum.reduceat(E_, b_).tolist()): SPAN[pid_] = (lo_, hi_)
MARGIN = 16   # 3' の先の 3 塩基（extend3）のため、区間の外に余分に読むトークン数
_ctx = {}
def ctx(pid):
    c = _ctx.get(pid)
    if c is None:
        _ctx.clear()   # 処理はパスの順なので、開いておくのは 1 本だけ
        lo, hi = SPAN.get(pid, (None, None)); nopen[0] += 1
        c = _ctx[pid] = PathCtx(pid, None if lo is None else lo - MARGIN, None if hi is None else hi + MARGIN)
    return c

def build_cds(gid, rows):
    """CDS の片 → (転写産物の向きの配列, パスの bp の区間 [(a, b)] パスの順, 鎖, PathCtx)。区間は CDS の位置からパスの bp に戻すのに使う"""
    pid = int(rows[0, 2]); P = ctx(pid); iv = []
    for r in rows:
        x0 = P.bp(int(r[3]), int(r[5])); x1 = P.bp(int(r[4]) - 1, int(r[6]))
        if x1 < x0: x0, x1 = x1, x0
        iv.append((x0, x1))
    iv.sort(); strand = G[gid][1]
    segs = [P.seq(x0, x1) for x0, x1 in iv]
    if any(s is None for s in segs): return None
    sq = np.concatenate(segs) if segs else np.zeros(0, np.uint8)
    if strand == "-": sq = COMP[sq[::-1]]
    return sq, iv, strand, P

def extend3(P, iv, strand):
    """CDS の 3' の先の 3 塩基（転写産物の向き）"""
    if strand == "-":
        s = P.seq(iv[0][0] - 3, iv[0][0] - 1); return None if s is None else COMP[s[::-1]]
    return P.seq(iv[-1][1] + 1, iv[-1][1] + 3)

def cds_pos_to_bp(iv, strand, c):
    """転写産物の向きの CDS の位置 c → パスの bp"""
    order = iv if strand != "-" else iv[::-1]; acc = 0
    for x0, x1 in order:
        n = x1 - x0 + 1
        if c < acc + n: return x0 + (c - acc) if strand != "-" else x1 - (c - acc)
        acc += n
    x0, x1 = order[-1]; return x1 if strand != "-" else x0

def _cause_q(rc, hc, h_):
    """コドン（CODE の 3 つ）の中で事象の原因の塩基の添字（genevar の置換の事象の位置。cds_core の cause_q と同じ）"""
    qs = [q for q in range(3) if rc[q] != hc[q]]
    if len(qs) > 1:
        for q in qs:
            x = [int(rc[0]), int(rc[1]), int(rc[2])]; x[q] = int(hc[q])
            if AAS[x[0] * 16 + x[1] * 4 + x[2]] == h_: return q
    return qs[0] if qs else 0

def translate(sq, se):
    nc = len(sq) // 3
    if nc == 0: return np.zeros(0, np.uint8)
    cc = CODE[sq[:nc * 3]].reshape(nc, 3); bad = (cc == 4).any(1)
    return np.where(bad, ord('X'), (AAS_SEC if se else AAS)[np.minimum(cc[:, 0] * 16 + cc[:, 1] * 4 + cc[:, 2], 63)]).astype(np.uint8)

# ---- 整列（帯つき Gotoh、numba） ----
_need_numba = a.py
if not a.py:
    try: import cds_core as _cc   # noqa: F401
    except ImportError: _need_numba = True
if _need_numba: from numba import njit   # 11-25: Rust の経路では numba を読まない（import に約 1 秒）
else:
    def njit(**_k): return lambda f: f
MISM, GOPEN, GEXT = 3, 5, 1
@njit(cache=False)
def _nw(A, B, w, mism, gop, gex):
    n = A.shape[0]; m = B.shape[0]
    lo = min(0, m - n) - w; hi = max(0, m - n) + w; W = hi - lo + 1
    INF = 1 << 40
    tb = np.zeros((n + 1, W), np.uint8)
    Mp = np.full(W, INF, np.int64); Xp = np.full(W, INF, np.int64); Yp = np.full(W, INF, np.int64)
    Mc = np.full(W, INF, np.int64); Xc = np.full(W, INF, np.int64); Yc = np.full(W, INF, np.int64)
    # 行 0
    for c in range(W):
        j = c + lo
        if j == 0: Mp[c] = 0
        elif j > 0 and j <= m: Yp[c] = gop + gex * j; tb[0, c] = 1 << 4   # Y は左の Y から
    for i in range(1, n + 1):
        for c in range(W):
            Mc[c] = INF; Xc[c] = INF; Yc[c] = INF
        for c in range(W):
            j = i + lo + c
            if j < 0 or j > m: continue
            t = 0
            if j == 0:
                Xc[c] = gop + gex * i; tb[i, c] = 1 << 2; continue
            # M: 前の行の同じ c（i-1, j-1）
            a_ = A[i - 1]; b_ = B[j - 1]
            s = 0 if a_ == b_ else (1 if (a_ == 78 or b_ == 78) else mism)
            best = Mp[c]; k = 0
            if Xp[c] < best: best = Xp[c]; k = 1
            if Yp[c] < best: best = Yp[c]; k = 2
            if best < INF: Mc[c] = best + s; t |= k
            # X（A を消費＝株で欠失）: 前の行の c+1（i-1, j）
            if c + 1 < W:
                b2 = Mp[c + 1] + gop + gex; k2 = 0
                if Xp[c + 1] + gex < b2: b2 = Xp[c + 1] + gex; k2 = 1
                if Yp[c + 1] + gop + gex < b2: b2 = Yp[c + 1] + gop + gex; k2 = 2
                if b2 < INF // 2: Xc[c] = b2; t |= k2 << 2
            # Y（B を消費＝株で挿入）: 同じ行の c-1（i, j-1）
            if c - 1 >= 0:
                b3 = Mc[c - 1] + gop + gex; k3 = 0
                if Yc[c - 1] + gex < b3: b3 = Yc[c - 1] + gex; k3 = 2
                if Xc[c - 1] + gop + gex < b3: b3 = Xc[c - 1] + gop + gex; k3 = 1
                if b3 < INF // 2: Yc[c] = b3; t |= k3 << 4
            tb[i, c] = t
        for c in range(W):
            Mp[c] = Mc[c]; Xp[c] = Xc[c]; Yp[c] = Yc[c]
    cE = m - n - lo
    st = 0; best = Mp[cE]
    if Xp[cE] < best: best = Xp[cE]; st = 1
    if Yp[cE] < best: best = Yp[cE]; st = 2
    ops = np.empty(n + m, np.uint8); no = 0; edge = False
    i = n; j = m
    while i > 0 or j > 0:
        c = j - i - lo
        if c == 0 or c == W - 1: edge = True   # 帯の端に触れた（帯を広げて解き直す）
        t = tb[i, c]
        if i == 0: ops[no] = 2; no += 1; j -= 1; continue
        if j == 0: ops[no] = 1; no += 1; i -= 1; continue
        if st == 0:
            ops[no] = 0; no += 1; st = t & 3; i -= 1; j -= 1
        elif st == 1:
            ops[no] = 1; no += 1; st = (t >> 2) & 3; i -= 1
        else:
            ops[no] = 2; no += 1; st = (t >> 4) & 3; j -= 1
    return ops[:no][::-1].copy(), best, edge

def align(A, B):
    """ops: 0 一致・置換、1 欠失（参照だけ）、2 挿入（株だけ）。None は格子が大きすぎる"""
    n, m = len(A), len(B)
    if n == m:
        mm = np.flatnonzero(A != B)
        if mm.size <= 4: return np.zeros(n, np.uint8)
    w = a.band
    while True:
        W = abs(m - n) + 2 * w + 1
        if (n + 1) * W > a.max_cells: return None
        ops, sc, edge = _nw(A, B, w, MISM, GOPEN, GEXT)
        if not edge or W > n + m: return ops
        w *= 4

def classify(R, H, ops, iv, strand, P, se, ref_naa):
    """参照の CDS R・株の CDS H（転写産物の向き）と整列 → 事象 [(ty, pos, ref, alt, tok)] と、機能喪失の事象（ty, pos）または None"""
    ev = []
    ri = np.cumsum(ops != 2) - 1; hi = np.cumsum(ops != 1) - 1   # 列ごとの参照・株の位置（その列までに消費した最後）
    n = len(R); m = len(H)
    hmap = np.full(n, -1, np.int64); mcol = ops == 0; hmap[ri[mcol]] = hi[mcol]
    rmap = np.full(m, -1, np.int64); rmap[hi[mcol]] = ri[mcol]
    def tok_h(hpos):
        hpos = max(0, min(m - 1, hpos)) if m else 0
        return P.tok(cds_pos_to_bp(iv, strand, hpos)) if m else -1
    # indel の連なり
    lof = None
    if (ops != 0).any():
        chg = np.flatnonzero(np.r_[True, ops[1:] != ops[:-1]]); ends = np.r_[chg[1:], len(ops)]
        net = 0; fs_open = None
        for s_, e_ in zip(chg, ends):
            o = ops[s_]
            if o == 0: continue
            k = int(e_ - s_); before = net % 3; net += k if o == 2 else -k
            rpos = max(0, min(n - 1, int(ri[s_ - 1]) + 1 if s_ > 0 else 0))
            aa = rpos // 3 + 1; hpos = int(hi[s_ - 1]) + 1 if s_ > 0 else 0
            if before == 0 and net % 3 == 0:
                ev.append([INS if o == 2 else DEL, aa, 0 if o == 2 else k, k if o == 2 else 0, tok_h(hpos), 0])
            elif before == 0:
                fs_open = len(ev); ev.append([FS, aa, k if o == 2 else -k, 0, tok_h(hpos), 0]); ev[-1].append(hpos)   # 7 列目＝株の位置（止まる位置を数える）
            elif net % 3 == 0 and fs_open is not None:
                ev[fs_open].append(aa)   # 戻った位置（8 列目）
                fs_open = None
    # 株の翻訳（自分の読み枠）と最初の終止
    Hp = translate(H, se); stops = np.flatnonzero(Hp == STOP)
    for e in ev:
        if e[0] == FS:
            hpos = e[6]; j = stops[stops * 3 >= hpos - 2]
            e[3] = int(j[0] - hpos // 3 + 1) if j.size else 0
    # 比べられるコドン: 参照の 3 塩基が株の連続する 3 塩基に揃い、株の位置が読み枠（3 の倍数）
    nc = n // 3
    if nc:
        h0 = hmap[0:nc * 3:3]; h1 = hmap[1:nc * 3:3]; h2 = hmap[2:nc * 3:3]
        cmpb = (h0 >= 0) & (h1 == h0 + 1) & (h2 == h0 + 2) & (h0 % 3 == 0)
        Rp = translate(R, se)
        ci = np.flatnonzero(cmpb)
        hc = h0[ci] // 3; hc = np.minimum(hc, max(0, len(Hp) - 1))
        if len(Hp):
            rcod = CODE[R[:nc * 3]].reshape(nc, 3)[ci]; hcod = CODE[H[(h0[ci, None] + np.arange(3))].reshape(-1)].reshape(-1, 3) if ci.size else np.zeros((0, 3), np.int64)
            diff = (rcod != hcod).any(1) & ~(hcod == 4).any(1) & ~(rcod == 4).any(1)
            ra = Rp[ci]; ha = Hp[hc]
            for k_ in np.flatnonzero(diff):
                c = int(ci[k_]); r_, h_ = int(ra[k_]), int(ha[k_])
                # 11-28: 事象の位置はコドンの中で参照と違う塩基（以前はコドンの 1 塩基目＝2・3 塩基目の置換で一つ前のノードを指した）。
                #   違う塩基が 2 つ以上なら、その 1 塩基だけを参照のコドンに入れて株のアミノ酸（終止を含む）になるものを先に。無ければ最初に違う塩基
                hq = int(h0[c]) + _cause_q(rcod[k_], hcod[k_], h_)
                if c == 0 and r_ == ord('M'):
                    if h_ != ord('M'): ev.append([STL, 1, r_, h_, tok_h(hq), 0])
                    continue
                if r_ == h_: ty = SYN
                elif h_ == STOP: ty = SG
                elif r_ == STOP: ty = SL
                else: ty = MIS
                ev.append([ty, c + 1, r_, h_, tok_h(hq), 0, int(hc[k_])])   # 7 列目＝株のコドンの番号（終止獲得の機能喪失は株のタンパク質の長さで決める）
        # 開始コドンが欠けた（整列で消えた・読み枠の外）
        if Rp.size and Rp[0] == ord('M') and not cmpb[0]:
            ev.append([STL, 1, ord('M'), ord('-'), tok_h(0), 0])
        # 終止が無くなった: 参照は最後に終止、株の翻訳に終止が無い（比べられるコドンで SL が出ていなければ）
        if Rp.size and Rp[-1] == STOP and stops.size == 0 and not any(e[0] in (SL, FS) for e in ev):
            ev.append([SL, nc, STOP, ord('-'), tok_h(m - 1), 0])
    ev.sort(key=lambda e: (e[1], e[0]))
    # 機能喪失（A）
    for e in ev:
        if e[0] == STL: lof = (STL, e[1]); break
        # 終止獲得: 株のタンパク質（その終止まで）が参照の 9 割未満。参照の位置でなく株の長さで見る（KRTAP10-6: 357 塩基の挿入の後ろの終止は
        #   参照の 261 番目に揃うが、株のタンパク質は 384 aa で参照 365 aa より長い）
        if e[0] == SG and e[6] < TRUNC * ref_naa: lof = (SG, e[1]); break
        if e[0] == FS:
            rest = e[7] if len(e) > 7 else None
            if rest is None or rest - e[1] > FS_RESTORE: lof = (FS, e[1]); break
    return [e[:6] for e in ev], lof

# ---- 参照の CDS ----
refcache = {}
def ref_cds(R_gid, par):
    """参照の遺伝子の親 par（None なら選んだ親）の CDS（終止を含む）と、3' を延ばしたか"""
    key = (R_gid, par)
    if key in refcache: return refcache[key]
    best, rows = pieces_of(R_gid)
    if par is not None and par != best:
        se_ = cstart.get(R_gid); rows = C[se_[0]:se_[1]] if se_ else None; rows = rows[rows[:, 1] == par] if rows is not None else None
        best = par
    res = None
    if rows is not None and len(rows):
        b = build_cds(R_gid, rows)
        if b is not None:
            sq, iv, strand, P = b
            sk, sec_, t11 = FL.ann(R_gid, best, R_gid in gpseudo); sec_ = sec_ or (R_gid, best) in sec
            ext = False; pr = translate(sq, sec_)
            if len(sq) % 3 == 0 and pr.size and pr[-1] != STOP:
                e3 = extend3(P, iv, strand)
                if e3 is not None and translate(e3, sec_)[:1].tolist() == [STOP]: sq = np.concatenate([sq, e3]); ext = True; pr = translate(sq, sec_)
            naa = int(np.flatnonzero(pr == STOP)[0]) if (pr == STOP).any() else int(pr.size)
            res = dict(sq=sq, ext=ext, sec=sec_, skip=sk, naa=naa, npiece=len(rows), iv=iv, par=best)
    refcache[key] = res; return res

# ---- 対（注釈 ↔ 写し） ----
pair = {}
by = defaultdict(lambda: ([], []))   # (pid, 元) → (注釈, 写し)
# 11-25 genes-down: 注釈と写しの両方がある (pid, 元) の遺伝子だけを下のループに通す（他の組は対を作らない。全ゲノムで 520 万回のループを省く。対は同じ）
_gg, _gp, _gj, _go = _GA
_src = np.where(_gj >= 0, _gj, _go); _has = _src >= 0
_isp = _gj >= 0
if _has.any():
    _k = _gp[_has] * (int(_src.max()) + 1) + _src[_has]
    _both = np.intersect1d(_k[_isp[_has]], _k[~_isp[_has]])
    _cand_g = set(_gg[_has][np.isin(_k, _both)].tolist())
else: _cand_g = set()
for gid_, s_ in ((g_, src_of[g_]) for g_ in sorted(_cand_g)):
    if s_ not in mine_src: continue
    pid_, _, pj, oh, _ = G[gid_]
    by[(pid_, s_)][0 if pj is None else 1].append(gid_)
for (pid_, s_), (nat, prj) in by.items():
    if not nat or not prj: continue
    cand = []
    for x in nat:
        for y in prj:
            u = tokr.get(x); v = tokr.get(y)
            if u and v:
                ov = min(u[1], v[1]) - max(u[0], v[0])
                if ov > 0: cand.append((ov, x, y))
    used = set()
    for ov, x, y in sorted(cand, reverse=True):
        if x in used or y in used: continue
        used.add(x); used.add(y); pair[x] = y; pair[y] = x
log(f"対（注釈 ↔ 写し）{len(pair) // 2:,}")

# ---- A: 写しごと ----
rows_g = {}   # gid → [pair, a_st, a_aa, a_ty, cnt(8), b_st, b_aa, ref_aa, cat]
evs = []      # [gid, ty, pos, ref, alt, tok, fl]
def newrow(gid): return [pair.get(gid, -1), 0, 0, -1, [0] * 8, 0, 0, 0, ""]
nal = Counter(); bycopy = defaultdict(list)
todo = [x for x in src_of if src_of[x] in mine_src and G[x][2] is not None]
todo.sort(key=lambda x: G[x][0])
def do_A(j, gid):
    global nal
    R_gid = src_of[gid]; row = newrow(gid); rows_g[gid] = row
    best, rows = pieces_of(gid)
    rf = ref_cds(R_gid, best) if rows is not None else None
    if rows is None and cstart.get(R_gid) is None: nal["noncoding"] += 1; return   # 参照も CDS を持たない（RNA の遺伝子など）＝対象外
    if rows is None or rf is None: row[1] = 3; nal["nocds"] += 1; return
    row[7] = rf["naa"]
    if (rf["skip"] & 1) or unanch.get(gid, 0) > 0 or len(rows) < rf["npiece"]:
        row[1] = 3; nal["partial"] += 1
        if not (rf["skip"] & 1): row[3] = cut_cause(gid, rows, R_gid, best, len(rows) < rf["npiece"]); ncut[row[3]] += 1
        return
    b = build_cds(gid, rows)
    if b is None: row[1] = 3; nal["noseq"] += 1; return
    H, iv, strand, P = b
    if rf["ext"]:
        e3 = extend3(P, iv, strand)
        if e3 is not None: H = np.concatenate([H, e3])
    Rs = rf["sq"]
    if len(H) == len(Rs) and np.array_equal(H, Rs): row[1] = 1; nal["same"] += 1; bycopy[R_gid].append(gid); return
    ops = align(Rs, H)
    if ops is None: row[1] = 5; nal["toolarge"] += 1; return
    ev, lof = classify(Rs, H, ops, iv, strand, P, rf["sec"], rf["naa"])
    if rf["skip"] & 4: ev = [e for e in ev if e[0] != STL]; lof = lof if (lof is None or lof[0] != STL) else None   # 参照が partial なら開始を判定しない
    for e in ev:
        row[4][e[0]] += 1; evs.append([gid] + e)
    if lof: row[1] = 2; row[2] = lof[1]; row[3] = lof[0]
    else: row[1] = 1
    nal["aligned" if len(ops) != len(Rs) or (ops != 0).any() else "subst"] += 1; bycopy[R_gid].append(gid)
    if j % 20000 == 0: log(f"  A {j:,}/{len(todo):,} {dict(nal)}")

# ---- B: 株自身の注釈 ----
natives = [x for x in src_of if src_of[x] in mine_src and G[x][2] is None and G[x][0] not in ref_pids]
natives.sort(key=lambda x: G[x][0])
chosen_par = {}
nb = Counter()
def do_B(gid):
    R_gid = src_of[gid]; row = rows_g.setdefault(gid, newrow(gid))
    best, rows = pieces_of(gid)
    if rows is None: row[5] = 0; nb["nocds"] += 1; return
    # 11-21: B も A（do_Aown）と同じ組（own_pair）の注釈の転写産物で、参照の長さも A が比べた参照の転写産物で見る
    #   （以前は注釈自身の pick_parent と参照の選んだ転写産物。A と B が別の転写産物を見ることがあった）
    hp, q, _ = own_pair_c(gid, best)
    if hp != best: rows = C[cstart[gid][0]:cstart[gid][1]]; rows = rows[rows[:, 1] == hp]; best = hp
    chosen_par[gid] = best
    rf = ref_cds(R_gid, q); row[7] = rf["naa"] if rf else 0
    sk, se_, t11 = FL.ann(gid, best, gid in gpseudo); se_ = se_ or (gid, best) in sec
    if sk & 5: row[5] = 8; nb["partial"] += 1; return
    b = build_cds(gid, rows)
    if b is None: row[5] = 8; nb["noseq"] += 1; return
    H, iv, strand, P = b
    pr = translate(H, se_)
    if len(H) % 3 == 0 and pr.size and pr[-1] != STOP:
        e3 = extend3(P, iv, strand)
        if e3 is not None and translate(e3, se_)[:1].tolist() == [STOP]: H = np.concatenate([H, e3]); pr = translate(H, se_)
    stp = np.flatnonzero(pr == STOP); naa = int(stp[0]) if stp.size else int(pr.size); row[6] = naa
    if len(H) % 3 != 0: st = 6
    elif bytes(H[:3]) not in (STARTS11 if t11 else STARTS): st = 4
    elif stp.size and stp[0] < pr.size - 1 and (rf is None or naa < TRUNC * rf["naa"]): st = 3
    elif not stp.size: st = 5
    else:
        st = 1
        y = pair.get(gid)
        if y is not None and rows_g.get(y) and rows_g[y][1] in (1, 2, 4):
            by_ = pieces_of(y)[1]
            if by_ is not None:
                Py = ctx(int(by_[0, 2])); ivy = sorted((min(Py.bp(int(r[3]), int(r[5])), Py.bp(int(r[4]) - 1, int(r[6]))), max(Py.bp(int(r[3]), int(r[5])), Py.bp(int(r[4]) - 1, int(r[6])))) for r in by_)
                if ivy != iv: st = 2
    row[5] = st; nb[st] += 1

# ---- A を株の注釈自身の CDS で（11-21）。以前は注釈の遺伝子に対の写しの A を見せていた（genex が詰めた）。
#   注釈の転写産物の CDS（B と同じ組み立て）を参照の転写産物の CDS と、写しと同じ整列・コドンの分類で比べる。組は own_pair（下）。
#   判定しない（状態 3）: 参照が pseudo、注釈自身が pseudo・partial（cds_*_NF など）。写しの「片の数が参照より少ない」は使わない（注釈のエキソンの数の違いは事象として出す）
nao = Counter(); bycopy_own = defaultdict(list)
def _unv(x): return x.split(".")[0] if x else ""   # 版番号を外す（CAT は古い GENCODE から写していて版が違う: ENST00000433387.1 と .2）
ref_pars = {}   # 参照の遺伝子 → {版番号を外した転写産物の id: 親}
def _ref_ids(R_gid):
    m = ref_pars.get(R_gid)
    if m is None:
        se_ = cstart.get(R_gid); m = {}
        if se_:
            for p_ in dict.fromkeys(C[se_[0]:se_[1], 1].tolist()):
                i_ = _unv(TX.get(p_, ("", ""))[0])
                if i_: m.setdefault(i_, p_)
        ref_pars[R_gid] = m
    return m
def own_pair(gid, best):
    """注釈 gid の A で比べる (注釈の親, 参照の親 or None＝参照の選んだ親)。
    1) 注釈の転写産物のうち、写した元（source_transcript）が参照の選んだ転写産物と同じもの（版番号を問わない）→ 参照の選んだ親と
    2) 無ければ注釈の選んだ転写産物 best と、その写した元に当たる参照の転写産物（無ければ参照の選んだ親）
    3つ目の値: "同じ元"・"元に当たる参照"・"元が参照に無い"（写した元の id はあるが参照の注釈に無い＝古い版にしか無い転写産物。
      11-21 ユーザ判断: A は判定しない（状態 6）、事象はホバーにだけ出す）・"参照の選んだもの"（写した元の id が無い注釈）"""
    R_gid = src_of[gid]; ids = _ref_ids(R_gid)
    rb, _ = pieces_of(R_gid)
    rbid = _unv(TX.get(rb, ("", ""))[0]) if rb is not None else ""
    se_ = cstart.get(gid)
    if rbid and se_:
        for p_ in dict.fromkeys(C[se_[0]:se_[1], 1].tolist()):
            if _unv(TX.get(p_, ("", ""))[1]) == rbid: return p_, None, "同じ元"
    src = _unv(TX.get(best, ("", ""))[1]); q = ids.get(src) if src else None
    if q is not None: return best, q, "元に当たる参照"
    return best, None, ("元が参照に無い" if src else "参照の選んだもの")
_opc = {}
def own_pair_c(gid, best):
    r = _opc.get(gid)
    if r is None: r = _opc[gid] = own_pair(gid, best)
    return r
def do_Aown(gid):
    R_gid = src_of[gid]; row = rows_g.setdefault(gid, newrow(gid))
    best, rows = pieces_of(gid)
    if rows is None:
        if cstart.get(R_gid) is None: nao["noncoding"] += 1; return
        row[1] = 3; nao["nocds"] += 1; return
    hp, q, how = own_pair_c(gid, best)
    if hp != best: rows = C[cstart[gid][0]:cstart[gid][1]]; rows = rows[rows[:, 1] == hp]
    rf = ref_cds(R_gid, q); nao[how] += 1
    if rf is None: row[1] = 3; nao["nocds"] += 1; return
    row[7] = rf["naa"]
    sk = FL.ann(gid, hp, gid in gpseudo)[0]
    if (rf["skip"] & 1) or (sk & 5):
        row[1] = 3; nao["partial"] += 1
        if not (rf["skip"] & 1) and not (sk & 1) and (sk & 4): row[3] = cut_cause(gid, rows, R_gid, rf["par"], _own_short(rows, rf)); ncut[row[3]] += 1
        return
    b = build_cds(gid, rows)
    if b is None: row[1] = 3; nao["noseq"] += 1; return
    H, iv, strand, P = b
    if rf["ext"]:
        e3 = extend3(P, iv, strand)
        if e3 is not None: H = np.concatenate([H, e3])
    Rs = rf["sq"]; nosrc = how == "元が参照に無い"   # 別の転写産物どうしの比べ: 判定しない（状態 6）、事象は残す（ホバー用）。9 割の数えにも入れない
    if len(H) == len(Rs) and np.array_equal(H, Rs):
        row[1] = 6 if nosrc else 1; nao["same"] += 1
        if not nosrc: bycopy_own[(R_gid, rf["par"])].append(gid)
        return
    ops = align(Rs, H)
    if ops is None: row[1] = 5; nao["toolarge"] += 1; return
    ev, lof = classify(Rs, H, ops, iv, strand, P, rf["sec"], rf["naa"])
    if rf["skip"] & 4: ev = [e for e in ev if e[0] != STL]; lof = lof if (lof is None or lof[0] != STL) else None
    for e in ev:
        row[4][e[0]] += 1; evs.append([gid] + e)
    if lof: row[1] = 2; row[2] = lof[1]; row[3] = lof[0]
    else: row[1] = 1
    if nosrc: row[1] = 6
    nao["aligned" if len(ops) != len(Rs) or (ops != 0).any() else "subst"] += 1
    if not nosrc: bycopy_own[(R_gid, rf["par"])].append(gid)


# ---- 処理の順（11-20 seqio §3.3）: 先に参照の CDS を参照のパスの順に作り、続けてパスの順に、そのパスの写し（A）と株の注釈（B）を片付ける。
#   パスはそれぞれ 1 回だけ、この組の CDS の片の掛かる区間を読む。B は同じパスの対の写しの A（状態が 1・2・4 か）と CDS の境界しか見ないので、
#   パスごとに A の後で B をしてよい（以前は A を全部、9 割の判定、B の順。9 割の判定は状態 2 を 4 にするだけで B の条件に入る・入らないは変わらない）
need = set()
for gid in todo:
    b_, r_ = pieces_of(gid)
    if r_ is not None: need.add((src_of[gid], b_))
for gid in natives:
    b_, r_ = pieces_of(gid)
    if r_ is not None: need.add((src_of[gid], None)); need.add((src_of[gid], own_pair_c(gid, b_)[1]))
ref_by = defaultdict(list)
for key in need:
    se_ = cstart.get(key[0]); ref_by[int(C[se_[0], 2]) if se_ else -1].append(key)
ref_order = [key for pid_ in sorted(ref_by) for key in sorted(ref_by[pid_], key=lambda k: (k[0], -2 if k[1] is None else k[1]))]
A_by = defaultdict(list); B_by = defaultdict(list)
for j, gid in enumerate(todo): A_by[G[gid][0]].append((j, gid))
for gid in natives: B_by[G[gid][0]].append(gid)
use_rust = not a.py
if use_rust:
    try:
        import cds_core
    except ImportError:
        if os.environ.get("AMIPA_REQUIRE_RUST") == "1": sys.exit("cds_core（Rust）が読めない。prep のイメージでは必ず入っている（AMIPA_REQUIRE_RUST=1）。イメージを焼き直す")
        log("cds_core（Rust）が無いので Python の経路で（prep コンテナには入っている。手元なら prep/core/cds_core を maturin build して入れる）"); use_rust = False
if not use_rust:
    for key in ref_order: ref_cds(*key)
    log(f"参照の CDS {len(refcache):,}（パス {len(ref_by):,}）")
    for pid_ in sorted(set(A_by) | set(B_by)):
        for j, gid in A_by.get(pid_, ()): do_A(j, gid)
        for gid in B_by.get(pid_, ()): do_B(gid); do_Aown(gid)
    _ctx.clear(); preader.close()
else:
    # 11-21: 組み立て・整列・分類を Rust（prep/core/cds_core の var_run）で。何を比べるか・判定しない条件・結果の置き方は上の do_* と同じ（Python で決める）。
    #   Rust は渡された仕事を順に（パスの順）片付け、パスの区間を同じ規則（SPAN ± 16、外が要ればパス全体）で pread する。
    _sp = sorted(SPAN); SP = (np.array(_sp, np.int64), np.array([SPAN[x][0] for x in _sp], np.int64), np.array([SPAN[x][1] for x in _sp], np.int64))
    _fd = {nm: preader._f[nm] for nm in ("p_tok", "p_ori")}
    if _fd["p_tok"][1] != np.dtype("<i4") or _fd["p_ori"][1] != np.dtype("u1"): sys.exit(f"[genevar] p_tok・p_ori の型 {_fd['p_tok'][1]}・{_fd['p_ori'][1]} は cds_core が読めない（--py で）")
    preader.close()
    _bp = s_bp.astype(np.int64)
    class Jobs:
        def __init__(self): self.k, self.pid, self.ix, self.mi, self.se, self.t11, self.ref, self.ext, self.s4, self.ns, self.bn, self.pair = ([] for _ in range(12))
        def add(self, kind, ix, minus, se=False, t11=False, ref=-1, ext=False, s4=False, ns=False, bn=-1, pair=-1):
            self.k.append(kind); self.pid.append(int(C[ix[0], 2])); self.ix.append(ix); self.mi.append(minus); self.se.append(se); self.t11.append(t11)
            self.ref.append(ref); self.ext.append(ext); self.s4.append(s4); self.ns.append(ns); self.bn.append(bn); self.pair.append(pair)
            return len(self.k) - 1
        def run(self, rseq, rsoff, rnaa):
            u8 = lambda x: np.array(x, np.uint8); i8 = lambda x: np.array(x, np.int64)
            ro = np.zeros(len(self.k) + 1, np.int64)
            if self.k: ro[1:] = np.cumsum([len(x) for x in self.ix])
            ridx = np.concatenate(self.ix).astype(np.int64) if self.k else np.zeros(0, np.int64)
            fdt, fdo = _fd["p_tok"], _fd["p_ori"]
            r = cds_core.var_run(seqst.s_seq, s_off, inv, _bp, f"{a.distill}/p_tok.npy", int(fdt[2]), f"{a.distill}/p_ori.npy", int(fdo[2]), int(fdt[3]), p_off.astype(np.int64),
                                 SP[0], SP[1], SP[2], C, u8(self.k), i8(self.pid), ro, ridx, u8(self.mi), u8(self.se), u8(self.t11), i8(self.ref), u8(self.ext),
                                 u8(self.s4), u8(self.ns), i8(self.bn), i8(self.pair), rseq, rsoff, rnaa, int(a.band), float(a.max_cells), int(a.threads))
            if r[10]: sys.exit(f"[genevar] cds_core の例外 {len(r[10])} 件（最初: 仕事 {r[10][0][0]} {r[10][0][1]}）")
            nopen[0] += r[9][0]; nfull[0] += r[9][1]
            log(f"  Rust {len(self.k):,} 仕事 {r[9][2]:.1f}s（{a.threads} スレッドの和: パスの読み {r[9][3]:.1f}s・整列 {r[9][4]:.1f}s・分類 {r[9][5]:.1f}s）")
            return r
    # 11-25: FL.ann で引く (gid, 親) を先にまとめて（参照の CDS の親、株の注釈の比べる親）
    _pk = []
    for R_gid, par in ref_order:
        b_, ix_ = pieces_idx(R_gid); _pk.append((R_gid, par if par is not None else (b_ if b_ is not None else -1)))
    for gid in natives:
        b_, ix_ = pieces_idx(gid)
        if ix_ is not None: _pk.append((gid, own_pair_c(gid, b_)[0]))
    if _pk: FL.prefetch([x[0] for x in _pk], [x[1] for x in _pk])
    # 1) 参照の CDS（ref_cds と同じ）
    J1 = Jobs(); ref_meta = {}   # key → (仕事の番号, 親, rows の数, skip, sec)
    for key in ref_order:
        R_gid, par = key; best, ix = pieces_idx(R_gid)
        if par is not None and par != best: ix = par_idx(R_gid, par) if cstart.get(R_gid) else None; best = par
        if ix is None or not len(ix): refcache[key] = None; continue
        sk, sec_, t11 = FL.ann(R_gid, best, R_gid in gpseudo); sec_ = sec_ or (R_gid, best) in sec
        ref_meta[key] = (J1.add(1, ix, G[R_gid][1] == "-", se=sec_), best, len(ix), sk, sec_)
    E0 = np.zeros(0, np.uint8); r1 = J1.run(E0, np.zeros(1, np.int64), np.zeros(0, np.int64))
    rsoff = np.zeros(len(J1.k) + 1, np.int64); rsoff[1:] = np.cumsum(r1[7]); rseq = r1[6]; rnaa = r1[4]
    ref_i = {}
    for key, (j, best, npc, sk, sec_) in ref_meta.items():
        if r1[0][j] != 1: refcache[key] = None; continue
        refcache[key] = dict(sq=None, ext=bool(r1[5][j]), sec=sec_, skip=sk, naa=int(rnaa[j]), npiece=npc, iv=None, par=best); ref_i[key] = j
    log(f"参照の CDS {len(refcache):,}（パス {len(ref_by):,}、Rust）")
    # 2) パスの順に、写しの A・注釈の B・注釈自身の A の仕事を決める（do_A・do_B・do_Aown の Python の部分と同じ）
    J = Jobs(); steps = []   # (種類, gid, 仕事の番号 or None, 補足)
    jobA = {}
    for pid_ in sorted(set(A_by) | set(B_by)):
        for j, gid in A_by.get(pid_, ()):
            R_gid = src_of[gid]; row = newrow(gid); rows_g[gid] = row
            best, ix = pieces_idx(gid)
            rf = refcache.get((R_gid, best)) if ix is not None else None
            if ix is None and cstart.get(R_gid) is None: nal["noncoding"] += 1; continue
            if ix is None or rf is None: row[1] = 3; nal["nocds"] += 1; continue
            row[7] = rf["naa"]
            if (rf["skip"] & 1) or unanch.get(gid, 0) > 0 or len(ix) < rf["npiece"]:
                row[1] = 3; nal["partial"] += 1
                if not (rf["skip"] & 1): row[3] = cut_cause(gid, C[ix], R_gid, best, len(ix) < rf["npiece"]); ncut[row[3]] += 1
                continue
            k = J.add(2, ix, G[gid][1] == "-", se=rf["sec"], ref=ref_i[(R_gid, best)], ext=rf["ext"], s4=bool(rf["skip"] & 4))
            jobA[gid] = k; steps.append(("A", gid, k, R_gid))
        for gid in B_by.get(pid_, ()):
            # B（do_B）
            R_gid = src_of[gid]; row = rows_g.setdefault(gid, newrow(gid))
            best, ix = pieces_idx(gid)
            if ix is None: row[5] = 0; nb["nocds"] += 1
            else:
                hp, q, _ = own_pair_c(gid, best)
                if hp != best: ix = par_idx(gid, hp); best = hp
                chosen_par[gid] = best
                rf = refcache.get((R_gid, q)); row[7] = rf["naa"] if rf else 0
                sk, se_, t11 = FL.ann(gid, best, gid in gpseudo); se_ = se_ or (gid, best) in sec
                if sk & 5: row[5] = 8; nb["partial"] += 1
                else:
                    y = pair.get(gid)
                    k = J.add(3, ix, G[gid][1] == "-", se=se_, t11=t11, bn=rf["naa"] if rf else -1, pair=jobA.get(y, -1) if y is not None else -1)
                    steps.append(("B", gid, k, None))
            # 注釈自身の A（do_Aown）
            best, ix = pieces_idx(gid)
            if ix is None:
                if cstart.get(R_gid) is None: nao["noncoding"] += 1
                else: row[1] = 3; nao["nocds"] += 1
                continue
            hp, q, how = own_pair_c(gid, best)
            if hp != best: ix = par_idx(gid, hp)
            rf = refcache.get((R_gid, q)); nao[how] += 1
            if rf is None: row[1] = 3; nao["nocds"] += 1; continue
            row[7] = rf["naa"]
            sk = FL.ann(gid, hp, gid in gpseudo)[0]
            if (rf["skip"] & 1) or (sk & 5):
                row[1] = 3; nao["partial"] += 1
                if not (rf["skip"] & 1) and not (sk & 1) and (sk & 4): row[3] = cut_cause(gid, C[ix], R_gid, rf["par"], _own_short(C[ix], rf)); ncut[row[3]] += 1
                continue
            nosrc = how == "元が参照に無い"
            k = J.add(4, ix, G[gid][1] == "-", se=rf["sec"], ref=ref_i[(R_gid, q)], ext=rf["ext"], s4=bool(rf["skip"] & 4), ns=nosrc)
            steps.append(("O", gid, k, (R_gid, rf["par"], nosrc)))
    log(f"仕事 {len(J.k):,}（写しの A {sum(1 for x in steps if x[0] == 'A'):,}・注釈の B {sum(1 for x in steps if x[0] == 'B'):,}・注釈自身の A {sum(1 for x in steps if x[0] == 'O'):,}）→ Rust")
    st_, tag_, aaa_, aty_, naa_, _, _, _, EVa, _, _ = J.run(rseq, rsoff, rnaa)
    log("Rust の仕事が終わった")
    # 3) 結果を仕事の順に置く（事象の順も Python の経路と同じ）
    eo_ = np.searchsorted(EVa[:, 0], np.arange(len(J.k) + 1)) if len(EVa) else np.zeros(len(J.k) + 1, np.int64)
    TAGN = {1: "subst", 2: "aligned"}
    EVl = EVa[:, 1:].tolist()
    for kind, gid, k, extra in steps:
        row = rows_g[gid]; s = int(st_[k]); t = int(tag_[k])
        if kind == "B":
            if t == 3: row[5] = 8; nb["noseq"] += 1
            else: row[6] = int(naa_[k]); row[5] = s; nb[s] += 1
            continue
        cnt_ = nal if kind == "A" else nao
        if t == 3: row[1] = 3; cnt_["noseq"] += 1; continue
        if t == 4: row[1] = 5; cnt_["toolarge"] += 1; continue
        keep = True if kind == "A" else not extra[2]
        if t == 0: row[1] = s; cnt_["same"] += 1
        else:
            for e in EVl[eo_[k]:eo_[k + 1]]:
                row[4][e[0]] += 1; evs.append([gid] + e)
            row[1] = s
            if int(aty_[k]) >= 0: row[2] = int(aaa_[k]); row[3] = int(aty_[k])
            cnt_[TAGN[t]] += 1
        if keep:
            if kind == "A": bycopy[extra].append(gid)
            else: bycopy_own[(extra[0], extra[1])].append(gid)
log(f"パスを開いた {nopen[0]:,} 回（区間の外を読むためにパス全体を読み直した {nfull[0]:,} 回）")
log(f"A（写し）: {dict(nal)}、A（注釈自身）: {dict(nao)}、事象 {len(evs):,}")
# 12-15（lof-cause-fix）: 参照の開始コドンが株の CDS に整列しない開始喪失（alt '-'）は、事象の位置が株の CDS の 5' 端（正常な株も通るノード）だった。
#   株のパスを上流へ辿って原因の位置に置き直す（stl_cause.py）。同じ位置にあった CDS の先頭の欠け（aa 1 の欠失・フレームシフト）も同じ所へ。
#   上流が参照に戻らないままパスの端に着いた（遺伝子の途中でパスが始まる。HG01943#1 の TNKS はアセンブリの 54 万 bp の N の直後）なら判定しない（状態 3）
import stl_cause
STL_FIX = {}   # gid → (種類, 元のトークン, 新しいトークン)
STL_FL = {"junction": 2, "pathend": 4, "start": 8}   # 事象の印（ev_fl）のビット: 2 継ぎ目（参照の開始コドンを含む区間を株が飛ばす）・4 上流がパスに無い・8 株は開始コドンのノードを通る
def _junc_n(pid, tk):
    """継ぎ目のトークン tk とその上流側の隣が N のノードか"""
    off = int(p_off[pid]); n = int(p_off[pid + 1] - off)
    t = crd().read("p_tok", off + max(0, tk - 1), off + min(n, tk + 2)).astype(np.int64)
    return any(node_n(int(x)) for x in t)
def stl_fix():
    tg = defaultdict(list)
    for k, e in enumerate(evs):
        if e[1] == STL and e[4] == ord('-'): tg[e[0]].append(k)
    if not tg: return
    rd = PathReader(a.distill); rsets = {}; cnt = Counter()
    for gid in sorted(tg, key=lambda x: G[x][0]):
        R_gid = src_of.get(gid)
        if R_gid is None: continue
        b_ = pieces_idx(gid)[0]
        rf = refcache.get((R_gid, b_)) if G[gid][2] is not None else refcache.get((R_gid, own_pair_c(gid, b_)[1]))
        if not rf: continue
        rk = (R_gid, rf["par"])
        if rk not in rsets:
            ix = par_idx(R_gid, rf["par"]) if cstart.get(R_gid) else None
            rsets[rk] = None if ix is None or not len(ix) else stl_cause.ref_sets(rd, p_off, s_bp, int(C[ix[0], 2]), int(C[ix, 3].min()), int(C[ix, 4].max()), G[R_gid][1])
        rs_ = rsets[rk]
        if rs_ is None: continue
        tk0 = evs[tg[gid][0]][5]
        kind, tk = stl_cause.locate(rd, p_off, s_bp, G[gid][0], G[gid][1], tk0, rs_[0], rs_[1]); cnt[kind] += 1
        STL_FIX[gid] = (kind, tk0, tk)
        if kind == "none": continue
        for k in ev_idx[gid]:
            e = evs[k]
            if e[5] == tk0 and (e[1] == STL or (e[1] in (DEL, FS) and e[2] == 1)): e[5] = tk; e[6] |= STL_FL[kind]
        row = rows_g.get(gid)
        if kind == "pathend" and row is not None and row[1] == 2 and row[3] == STL:
            pid_ = int(G[gid][0]); n_ = int(p_off[pid_ + 1] - p_off[pid_]); cg = frag_cont(pid_, -1 if tk < n_ / 2 else 1)   # 12-21: 先に同じコンティグが続く＝N のギャップ
            row[1] = 3; row[3] = CUT_GAP if cg else CUT_END; cnt["partial"] += 1; ncut[row[3]] += 1
        elif kind == "junction" and row is not None and row[1] == 2 and row[3] == STL and _junc_n(G[gid][0], tk):   # 12-21: 継ぎ目が N（スキャフォールドのギャップ）＝欠失と言えない
            row[1] = 3; row[3] = CUT_GAP; cnt["partial_gap"] += 1; ncut[CUT_GAP] += 1
    rd.close()
    log(f"開始喪失（開始コドンが整列しない）の原因の位置: {dict(cnt)}")
    log(f"一部が切れた写しの理由（1 端・2 ギャップ・3 欠け・4 端が決まらない）: {dict(ncut)}")
ev_idx = defaultdict(list)
for k_, e_ in enumerate(evs): ev_idx[e_[0]].append(k_)
stl_fix()
# 12-21: 同じ元の遺伝子の行（写し・注釈）の半分以上（5 本以上）が「欠け」なら、欠失でなく注釈の違い（参照と別の短い転写産物を選んだ。MROH8）とみなして
#   「端が決まらない」に戻す（9 割の規則と同じ考え。元の遺伝子は同じ組に入るので --part でも数えられる）
_nd = Counter(); _nt = Counter()
for g_, r_ in rows_g.items():
    s_ = src_of.get(g_)
    if s_ is None or r_[1] == 0: continue
    _nt[s_] += 1
    if r_[1] == 3 and r_[3] == CUT_DEL: _nd[s_] += 1
_nfix = 0
for g_, r_ in rows_g.items():
    if r_[1] == 3 and r_[3] == CUT_DEL:
        s_ = src_of.get(g_)
        if _nd[s_] >= 5 and _nd[s_] >= 0.5 * _nt[s_]: r_[3] = CUT_UNANCH; _nfix += 1
log(f"「欠け」のうち同じ遺伝子の半分以上が欠ける（注釈の違い）として戻した {_nfix:,}・残る欠け {sum(1 for r_ in rows_g.values() if r_[1] == 3 and r_[3] == CUT_DEL):,}")
_part = {g_ for g_, v_ in STL_FIX.items() if v_[0] in ("pathend", "junction") and rows_g.get(g_) is not None and rows_g[g_][1] == 3}
if _part:   # 判定しない行は 9 割の数えにも入れない
    for d_ in (bycopy, bycopy_own):
        for k_ in list(d_): d_[k_] = [x for x in d_[k_] if x not in _part]
# 9 割以上の写しが同じ事象 → 参照の側が外れ値（事象に印、機能喪失なら状態 4）
evarr = np.array(evs, np.int64).reshape(-1, 7) if evs else np.zeros((0, 7), np.int64)
ev_by_gid = defaultdict(list)
for k, e in enumerate(evs): ev_by_gid[e[0]].append(k)
ncommon = 0; nref = 0
def ekey(e): return (e[1], e[2], 0 if e[1] == STL else e[4])   # 開始喪失は代わりのアミノ酸を問わない（参照の開始の周りが外れ値のとき、株ごとに整列が違う。POTEH）
for R_gid, cps in list(bycopy.items()) + list(bycopy_own.items()):   # 写しは参照の遺伝子ごと、注釈は (参照の遺伝子, 比べた転写産物) ごとに数える
    if len(cps) < 5: continue
    cnt = Counter()
    for x in cps:
        for k in {ekey(evs[k]): k for k in ev_by_gid.get(x, [])}: cnt[k] += 1
    common = {k for k, c in cnt.items() if c >= 0.9 * len(cps)}
    if not common: continue
    for x in cps:
        for k in ev_by_gid.get(x, []):
            if ekey(evs[k]) in common: evarr[k, 6] |= 1; ncommon += 1
        r_ = rows_g[x]
        if r_[1] == 2 and any(evs[k][1] == r_[3] and evs[k][2] == r_[2] and evarr[k, 6] & 1 for k in ev_by_gid.get(x, [])): r_[1] = 4; nref += 1
log(f"9 割以上の写しが同じ事象 {ncommon:,}、機能喪失だが参照が外れ値 {nref:,}")

# CAT の属性（株の注釈の選んだ転写産物の行。gcol に前もって要約してある）
catv = cat_many(list(chosen_par.values()))
for gid, p in chosen_par.items():
    if p in catv: rows_g[gid][8] = catv[p]
BN = {1: "ok", 2: "exondiff", 3: "trunc", 4: "nostart", 5: "nostop", 6: "nomult3", 8: "partial"}
log(f"B: { {BN.get(k, k): v for k, v in nb.items()} }、CAT の属性 {sum(1 for v in rows_g.values() if v[8]):,}")

gl = sorted(rows_g)
np.savez(a.out, gid=np.array(gl, np.int64), pair=np.array([rows_g[x][0] for x in gl], np.int64),
         a_st=np.array([rows_g[x][1] for x in gl], np.int8), a_aa=np.array([rows_g[x][2] for x in gl], np.int32), a_ty=np.array([rows_g[x][3] for x in gl], np.int8),
         cnt=np.array([rows_g[x][4] for x in gl], np.int32).reshape(-1, 8), b_st=np.array([rows_g[x][5] for x in gl], np.int8), b_aa=np.array([rows_g[x][6] for x in gl], np.int32),
         ref_aa=np.array([rows_g[x][7] for x in gl], np.int32), cat=np.array([rows_g[x][8] for x in gl], dtype=object),
         ev_gid=evarr[:, 0], ev_ty=evarr[:, 1].astype(np.int8), ev_pos=evarr[:, 2].astype(np.int32), ev_ref=evarr[:, 3].astype(np.int32), ev_alt=evarr[:, 4].astype(np.int32),
         ev_tok=evarr[:, 5], ev_fl=evarr[:, 6].astype(np.int8), ev_names=np.array(EV))
log(f"→ {a.out}（遺伝子 {len(gl):,}、事象 {len(evarr):,}）")
