#!/usr/bin/env python3
"""遺伝子レーンの索引 <db>.genex（2026-11-12、genes 段の最後）。設計 amipa-lab/plans/viewer-cold-bounded.md ⑤。

使い方: genex_build.py <db>.genes <db>.trav <out>.genex [--gcol <gcol>] [--lof <genelof_build.py の npz>...] [--vfx <genevar の npz>...]
11-20 seqio: 子・写しの元・組は遺伝子の列ファイル（gcol.py）から、遺伝子の行は gene 表と gene_x を 1 回ずつ順に読む（SQL の結合をしない）。
  出力はノードローカル（--tmp）に主キーの順に書いて写す（Lustre 上の VACUUM をしない）

以前の viewer は /genes のたびに、窓の通過ごとに .genes（全ゲノム 8.7 GB）の gene × gene_tok をトークン範囲で引き（通過 90 本で数千回の読み）、
遺伝子の座標を distill のトークンと全ゲノムの配列から計算し直していた（gene_x に前計算があるのに使っていなかった）。
ここで、窓の遺伝子を合意座標の階層ビン（trav_xindex.py と同じ）の連続読みで引けるよう、遺伝子 1 行に要る列と子（エキソン・CDS・UTR）を並べる。

g_b(bin, x0, gid, ...) WITHOUT ROWID … 遺伝子（写しを含む全行）。x0, x1 は gene_x（両端 1,500 トークンの錨の座標）。錨の無い遺伝子は
  属する通過（同じパスでトークンが最も重なる通過）の中の位置から補間し、anchored = 0。ch … 子の行を詰めた zlib（int32 × 10 列:
  種類（0 CDS・1 exon・2 UTR）, phase（無ければ -1）, 鎖（1 + / -1 − / 0）, parent（無ければ -1）, start, end, s0, e0, so, eo）
11-20: gs … 遺伝子の組のビット（1 = Annotation の組: 元の注釈と、注釈の無いパスへの写し、2 = Projection の組: 参照の元の注釈と全部の写し）。
  gene.gset（genes_project.py）から: 0 → 1（参照の sample のパスなら 3）、1 → 3、2 → 2。gset 列の無い古い .genes は 写し 3・注釈 orth あり 1・それ以外 3
  配列の違いの効果（genevar_build.py、--vfx）: pair（対の遺伝子）, va（A の状態 | 機能喪失の種類 << 4。genevar の a_st・a_ty）, va_aa, vb（B の状態）, vb_aa, v_ref（参照のアミノ酸数）,
    vcnt（8 種類の数を , で）, vcat（CAT の属性）, vev（事象の zlib: int32 × 6 列 ty, pos, ref, alt, tok, fl）。11-21: A・事象は注釈の遺伝子も自分のもの（genevar が注釈自身の CDS で計算）。B は写しの行に対の注釈のもの
"""
import json, os, shutil, sqlite3, sys, tempfile, time, zlib
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gcol

import argparse
ap = argparse.ArgumentParser(); ap.add_argument("genes"); ap.add_argument("trav"); ap.add_argument("out"); ap.add_argument("--lof", nargs="*", default=[])
ap.add_argument("--gcol", default="", help="遺伝子の列ファイル（genes_project.py --gcol-out）。無ければ .genes から作る")
ap.add_argument("--tmp", default=os.environ.get("TMPDIR", ""), help="出力を書く場所（ノードローカル。書き終えてから写す）")
ap.add_argument("--vfx", nargs="*", default=[], help="genevar_build.py の npz（配列の違いの効果。分割したときは全部）")
ap.add_argument("--threads", type=int, default=int(os.environ.get("NSLOTS", "1") or 1), help="子の塊の zlib 圧縮のスレッド数（出力は変わらない）")
A_ = ap.parse_args(); genes, trav, out = A_.genes, A_.trav, A_.out
t0 = time.time()
def log(m): print(f"[{time.time()-t0:7.1f}s] {m}", flush=True)
tr = sqlite3.connect(f"file:{trav}?mode=ro", uri=True)
R = int(json.loads(dict(tr.execute("SELECT key, value FROM meta"))["R"]))
hid_of = dict(tr.execute("SELECT pid, hid FROM paths"))
rows_by_pid = defaultdict(list)
for r in tr.execute("SELECT pid, i0, i1, x0, x1, dir FROM trav"): rows_by_pid[r[0]].append(r)
shifts = []; s = 12
while True:
    shifts.append(s)
    if (1 << s) > R: break
    s += 3
offsets = []; o = 0
for s in shifts: offsets.append(o); o += (R >> s) + 1
def bin_of(x0, x1):
    for L, s in enumerate(shifts):
        if (x0 >> s) == (x1 >> s): return offsets[L] + (x0 >> s)
    return offsets[-1]

g = sqlite3.connect(f"file:{genes}?mode=ro", uri=True)
_gcols = {c[1] for c in g.execute("PRAGMA table_info(gene)")}; has_proj = "proj" in _gcols; has_orth = "orth" in _gcols; has_gset = "gset" in _gcols
_gmeta = dict(g.execute("SELECT key, value FROM meta")); REFS = (_gmeta.get("ref") or "").lower()
ref_pids = {r[0] for r in tr.execute("SELECT pid, path FROM paths") if REFS and (r[1].split("#")[0].lower() == REFS or r[1].split(".")[0].lower() == REFS)}
# 子（全ゲノムで約 4,900 万行）: 11-20 seqio §3.2 遺伝子の列ファイル（gcol.py）から。gid・s0 の順に並べる
#   （以前は feature ⋈ feature_tok を SQL で結合して読んでいた。値は同じ: 種類 0 CDS・1 exon・2 UTR、phase は数字で始まれば CAST・他は -1、鎖 1/-1/0、無い値は -1・0）
_FK = ("f_gid", "f_ty", "f_phase", "f_strand", "f_par", "f_start", "f_end", "f_s0", "f_e0", "f_so", "f_eo")
D, M = gcol.load(genes, A_.gcol or None, log, keys=("g_gid", "g_proj", "g_orth", "g_gset", "g_has_tok", "g_s0", "g_e0"))
# genes-v3 G6: 子の表は gid の範囲（gcol の parts＝注釈ファイルの塊）ごとに読む（以前は全ゲノムの子を int32 × 10 列で一度に持った。v2 で 60 GB）。
#   範囲の中の並び・値は以前と同じ (gid, s0)、同点は fid の順。gcol の無い（.genes から作る）ときは 1 つの範囲で
_parts = gcol.gid_batches(A_.gcol, int(os.environ.get("AMIPA_GENES_BATCH_ROWS", "50000000")))
if not _parts: _parts = [None]
def load_children(rng):
    """gid の範囲 rng（None は全部）の子の表（gid の配列と 10 列の int32）"""
    Df, _ = gcol.load(genes, A_.gcol or None, (lambda m: None) if rng is not None else log, keys=_FK, fsel=lambda get: get("f_ty") <= 2, gid_range=rng)
    _m = Df["f_ty"] <= 2
    _cg = Df.pop("f_gid")[_m].astype(np.int64); _s0 = Df["f_s0"][_m].astype(np.int64); nch = len(_cg)
    if nch and _cg.min() >= 0 and _s0.min() >= 0 and int(_cg.max()) < (1 << 29) and int(_s0.max()) < (1 << 34):
        _o = np.argsort((_cg << 34) | _s0, kind="stable")   # lexsort((s0, gid)) と同じ（安定）。fid の順はほぼ gid の順なので速い
    else:
        _o = np.lexsort((_s0, _cg)) if nch else np.zeros(0, np.int64)
    del _s0
    cg = _cg[_o]; del _cg
    CHV = np.empty((nch, 10), np.int32)
    for i, k in enumerate(_FK[1:]):
        CHV[:, i] = Df.pop(k)[_m][_o].astype(np.int64).astype(np.int32)
    del _o, _m
    CHV = np.ascontiguousarray(CHV)
    return cg, CHV
def children_bounds(cg, gids):
    """遺伝子ごとの子の行の範囲 [a, b)（gids は int64 の配列）"""
    return np.searchsorted(cg, gids, "left"), np.searchsorted(cg, gids, "right")
def _compress_part(CHB, RB, ch, level=6):   # 行 [a, b) のバイト列は CHV（C の順の int32 × 10 列）の [40a, 40b)。np.ascontiguousarray(CHV[a:b]).tobytes() と同じ
    return [zlib.compress(CHB[a_ * RB:b_ * RB], level) if b_ > a_ else None for a_, b_ in ch]
log(f"子の表は gid の範囲 {len(_parts)} 個に分けて読む" if _parts[0] is not None else "子の表は 1 回で読む")

# 機能喪失の目安（genelof_build.py の要約）: 状態 0 ok・1 fs・2 trunc・3 nostart・4 nocds・5 partial・6 refdiff（viewer の trav.ts の LOF_ST と同じ並び）。
#   写しは元の遺伝子（proj）の同じ親（転写産物）と比べる（viewer の travGeneLof と同じ）。11-17:
#   partial … 判定しない: 写しの CDS の片が元より少ない（コンティグの端・写しの外）・CDS の端を決められない・元の注釈が pseudo。
#             元の注釈の遺伝子は pseudo・partial（cds_*_NF など）なら。元が partial の写しは nostart だけ判定しない
#   refdiff … 元の遺伝子と違う（fs・trunc・nostart）が、判定できる写しの 9 割以上（5 本以上）が同じ違いを持つ（参照の側が外れ値の見込み）
LOF_ST = ['ok', 'fs', 'trunc', 'nostart', 'nocds', 'partial', 'refdiff']
summ = {}; summ_par = {}
for f in A_.lof:
    z = np.load(f); n_ = len(z["gid"])
    par = z["par"].tolist() if "par" in z else [-1] * n_; npc = z["npiece"].tolist() if "npiece" in z else [0] * n_
    qc = z["qc"].tolist() if "qc" in z else [0] * n_; ch = z["chosen"].tolist() if "chosen" in z else [True] * n_
    for gid_, p_, L_, aa_, st_, np_, q_, c_ in zip(z["gid"].tolist(), par, z["L"].tolist(), z["aa"].tolist(), z["start"].tolist(), npc, qc, ch):
        v = (L_, aa_, st_, np_, q_, p_); summ_par[(gid_, p_)] = v
        if c_ or gid_ not in summ: summ[gid_] = v
if A_.lof: log(f"機能喪失の目安の要約 {len(summ):,}")
_gg = D["g_gid"]
proj_all = dict(zip(_gg[D["g_proj"] >= 0].tolist(), D["g_proj"][D["g_proj"] >= 0].tolist())) if has_proj else {}
# 11-18: orth（ハプロタイプ別の注釈の遺伝子が対応する参照の遺伝子）も、写しと同じく参照の遺伝子と比べる。自分の注釈の pseudo・partial も判定しない
orth_all = dict(zip(_gg[D["g_orth"] >= 0].tolist(), D["g_orth"][D["g_orth"] >= 0].tolist())) if has_orth else {}
def lof_raw(gid, proj):
    sm = summ.get(gid)
    if sm is None: return (4, None, None, None)
    L_, aa_, start_, np_, qc_, par_ = sm
    own = 0
    if proj is None and gid in orth_all: proj = orth_all[gid]; own = qc_
    ref = (summ_par.get((proj, par_)) or summ.get(proj)) if proj is not None else None
    if ref is not None:
        if (qc_ & 2) or (own & 1) or (ref[4] & 1) or np_ < ref[3]: return (5, aa_, ref[1], None)
        if (L_ - ref[0]) % 3 != 0: return (1, aa_, ref[1], ('fs', L_ - ref[0]))
        if aa_ < 0.9 * ref[1]: return (2, aa_, ref[1], ('trunc', aa_))
        if ref[2] and not start_ and not (ref[4] & 4) and not (own & 4): return (3, aa_, ref[1], ('nostart', L_ - ref[0]))
        return (0, aa_, ref[1], None)
    if qc_ & 5: return (5, aa_, None, None)
    exp = L_ // 3 - 1
    st = 3 if not start_ else 2 if aa_ < 0.9 * exp else 0
    return (st, aa_, None, None)
LOF = {}
set2 = set(_gg[D["g_gset"] == 2].tolist()) if has_gset else set()
if A_.lof:
    byproj = defaultdict(list)
    for gid_ in summ:
        pj = proj_all.get(gid_); r_ = lof_raw(gid_, pj); LOF[gid_] = r_
        if pj is None: pj = orth_all.get(gid_)
        if pj is not None: byproj[(pj, gid_ in set2)].append(gid_)   # 11-20: 注釈のあるパスへの写し（gset 2）は別に数える（同じ株を 2 回数えない）
    nref = 0
    for pj, gs_ in byproj.items():
        judg = [x for x in gs_ if LOF[x][0] in (0, 1, 2, 3)]
        if len(judg) < 5: continue
        cnt = defaultdict(int)
        for x in judg:
            if LOF[x][3] is not None: cnt[LOF[x][3]] += 1
        for sig, c in cnt.items():
            if c >= 0.9 * len(judg):
                for x in judg:
                    if LOF[x][3] == sig: LOF[x] = (6,) + LOF[x][1:]; nref += 1
    log(f"状態 { {LOF_ST[k]: v for k, v in sorted(__import__('collections').Counter(v[0] for v in LOF.values()).items())} }（refdiff {nref:,}）")
# 配列の違いの効果（genevar_build.py）
VFX = {}; VEV = {}
for f in A_.vfx:
    z = dict(np.load(f, allow_pickle=True))   # ★npz は z[key] のたびに展開し直すので、先に全部読む
    cnts = [",".join(map(str, r)) for r in z["cnt"].tolist()]
    for gid_, pr_, as_, at_, aa_, bs_, ba_, rf_, cn_, ct_ in zip(z["gid"].tolist(), z["pair"].tolist(), z["a_st"].tolist(), z["a_ty"].tolist(), z["a_aa"].tolist(), z["b_st"].tolist(), z["b_aa"].tolist(), z["ref_aa"].tolist(), cnts, z["cat"].tolist()):
        VFX[gid_] = (pr_, as_, at_, aa_, bs_, ba_, rf_, cn_, str(ct_))
    eg = z["ev_gid"]
    if len(eg):
        o_ = np.argsort(eg, kind="stable"); M_ = np.stack([z["ev_ty"], z["ev_pos"], z["ev_ref"], z["ev_alt"], z["ev_tok"], z["ev_fl"]], 1).astype(np.int32)[o_]; eg = eg[o_]
        st_ = np.flatnonzero(np.r_[True, eg[1:] != eg[:-1]]); en_ = np.r_[st_[1:], len(eg)]
        def _vev(ch): return [zlib.compress(np.ascontiguousarray(M_[s_:e_]).tobytes(), 6) for s_, e_ in ch]   # 11-25: スレッドで並列に（値は同じ）
        _pp = list(zip(st_.tolist(), en_.tolist())); _ch = [_pp[i:i + 4096] for i in range(0, len(_pp), 4096)]
        with ThreadPoolExecutor(max(1, A_.threads)) as ex:
            _bl = [b for r in ex.map(_vev, _ch) for b in r]
        for g_, b in zip(eg[st_].tolist(), _bl): VEV[g_] = b
if A_.vfx: log(f"配列の違いの効果 {len(VFX):,}（事象のある遺伝子 {len(VEV):,}）")
def vfx_of(gid):
    v = VFX.get(gid)
    if v is None: return (None,) * 9
    pr, ast, aty, aaa, bst, baa, ref, cnt, cat = v
    q = VFX.get(pr) if pr >= 0 else None
    # 写しは対の注釈の B を出す。A と事象は行ごとに自分のもの（11-21: 以前は注釈の遺伝子に対の写しの A と事象を詰めていた。
    #   genevar が注釈自身の CDS で A を計算するようになったので借りない）
    ev = VEV.get(gid)
    if q is not None and bst == 0: bst, baa, cat = q[4], q[5], q[8]
    if ast == 0 and bst == 0: return (pr if pr >= 0 else None,) + (None,) * 8
    return (pr if pr >= 0 else None, ast | (max(0, aty) << 4), aaa, bst, baa, ref, cnt, cat or None, ev)
def lof_of(gid, proj):
    if not A_.lof: return (None, None, None)
    r_ = LOF.get(gid)
    if r_ is None: return (4, None, None)
    return r_[:3]

ninterp = 0
# 遺伝子の行: gene 表を 1 回だけ順に読み、トークンの範囲は gcol（gene_tok）、座標は gene_x を 1 回順に読んで合わせる
#   （以前は gene ⋈ gene_tok ⋈ gene_x の結合。結合と同じく、gene_tok と gene_x の両方にある遺伝子だけ）
#   genes-v3 G6: gid で引く表は辞書でなく gid を添字にした配列（全ゲノム v2 の 3,600 万遺伝子で辞書は 2 つで約 10 GB）
_GMAX = int(max(int(_gg.max()) if len(_gg) else 0, g.execute("SELECT coalesce(max(gid), 0) FROM gene_x").fetchone()[0])) + 1
_ht = D["g_has_tok"] == 1
TOK_S0 = np.zeros(_GMAX, np.int64); TOK_E0 = np.zeros(_GMAX, np.int64); TOK_OK = np.zeros(_GMAX, bool)
TOK_S0[_gg[_ht]] = D["g_s0"][_ht]; TOK_E0[_gg[_ht]] = D["g_e0"][_ht]; TOK_OK[_gg[_ht]] = True
del D, _gg
GX0 = np.zeros(_GMAX, np.int64); GX1 = np.zeros(_GMAX, np.int64); GXOK = np.zeros(_GMAX, bool); GXN0 = np.zeros(_GMAX, bool)
_cx = g.execute("SELECT gid, x0, x1 FROM gene_x ORDER BY gid")
while True:
    _r = _cx.fetchmany(1 << 20)
    if not _r: break
    _a = np.array([(x[0], -1 if x[1] is None else x[1], -1 if x[2] is None else x[2], x[1] is None) for x in _r], np.int64)
    GX0[_a[:, 0]] = _a[:, 1]; GX1[_a[:, 0]] = _a[:, 2]; GXOK[_a[:, 0]] = True; GXN0[_a[:, 0]] = _a[:, 3] == 1
del _cx
q = f"SELECT g.gid, g.pid, g.start, g.end, g.strand, g.type, g.name, g.locus, g.product, g.pseudo, {'g.proj, g.frac' if has_proj else 'NULL, 1.0'}, {'g.orth' if has_orth else 'NULL'}, {'coalesce(g.gset, 0)' if has_gset else '-1'} FROM gene g ORDER BY g.gid"
def gene_rows():
    for r in g.execute(q):
        k = r[0]
        if k >= _GMAX or not TOK_OK[k] or not GXOK[k]: continue
        yield r + (int(TOK_S0[k]), int(TOK_E0[k]), None if GXN0[k] else int(GX0[k]), int(GX1[k]))
def gs_of(pid, proj, orth, gset):
    if gset == 2: return 2
    if gset == 1: return 3
    if gset == 0: return 3 if (pid in ref_pids or not ref_pids) and orth is None else 1
    return 3 if proj is not None or orth is None else 1   # gset 列の無い古い .genes
def gene_rows_blobs(chunk=200000):
    """gene_rows に子の塊（zlib。子の無い遺伝子は None）を添える。11-25 genes-down: 圧縮はスレッドで並列に、次の塊の圧縮を今の塊の処理と重ねる。
    genes-v3 G6: 子の表は gid の範囲ごとに読み替える（遺伝子は gid の順に来るので、範囲は前へしか進まない）"""
    import itertools
    it = gene_rows(); ex = ThreadPoolExecutor(max(1, A_.threads))
    st = {"k": None}
    los = np.array([p_[0] for p_ in _parts], np.int64) if _parts[0] is not None else None
    his = np.array([p_[1] for p_ in _parts], np.int64) if _parts[0] is not None else None
    def ranges(g):   # gid の配列 → 範囲の番号（どの範囲にも入らなければ -1）
        if los is None: return np.zeros(len(g), np.int64)
        k = np.searchsorted(los, g, "right") - 1; ok = (k >= 0) & (g <= his[np.maximum(k, 0)])
        return np.where(ok, k, -1)
    def use(k):
        if st["k"] != k:
            cg, CHV = load_children(_parts[k]); st.update(k=k, cg=cg, CHV=CHV, CHB=memoryview(CHV).cast("B"), RB=CHV.shape[1] * CHV.itemsize)
            if _parts[k] is not None: log(f"子 {len(cg):,}（gid {_parts[k][0]:,}〜{_parts[k][1]:,}）")
            else: log(f"子 {len(cg):,}")
    def submit(rs):
        g = np.fromiter((r[0] for r in rs), np.int64, len(rs)); ks = ranges(g); out = []
        cut = np.flatnonzero(np.diff(ks)) + 1
        for a_, b_ in zip(np.r_[0, cut].tolist(), np.r_[cut, len(rs)].tolist()):
            k = int(ks[a_])
            if k < 0: out.append(("none", b_ - a_)); continue
            use(k); ga, gb = children_bounds(st["cg"], g[a_:b_]); pp = list(zip(ga.tolist(), gb.tolist())); CHB, RB = st["CHB"], st["RB"]
            out.append(("f", [ex.submit(_compress_part, CHB, RB, pp[i:i + 4096]) for i in range(0, len(pp), 4096)]))
        return out
    def blobs(fut):
        for kind, v in fut:
            if kind == "none": yield from (None for _ in range(v))
            else:
                for f in v: yield from f.result()
    rs = list(itertools.islice(it, chunk)); fut = submit(rs) if rs else []
    while rs:
        nxt = list(itertools.islice(it, chunk)); nfut = submit(nxt) if nxt else []
        for r, b_ in zip(rs, blobs(fut)): yield r, b_
        rs, fut = nxt, nfut
    ex.shutdown()
# genes-v3 G6: 行は手元（--tmp）の仮の表に書き流し、最後に (bin, x0, gid) の順に並べて g_b へ（以前は全行をタプルのリストで持って並べた。v2 で数十 GB）
tdir = tempfile.mkdtemp(prefix="genex.", dir=A_.tmp or None); tmpdb = os.path.join(tdir, "out.genex"); stgdb = os.path.join(tdir, "stage.db")
os.environ["SQLITE_TMPDIR"] = tdir
so_ = sqlite3.connect(stgdb); so_.execute("PRAGMA journal_mode=OFF"); so_.execute("PRAGMA synchronous=OFF")
so_.execute(f"CREATE TABLE s({','.join('c%d' % i for i in range(34))})"); stg = []; nrow = 0
for (gid, pid, st, en, strand, typ, name, locus, product, pseudo, proj, frac, orth, gset, s0, e0, x0, x1), blob in gene_rows_blobs():
    anchored = 1
    if x0 is None or x0 < 0 or x1 < 0:
        best = None; bo = 0
        for r in rows_by_pid.get(pid, ()):
            ov = min(r[2] + 1, e0) - max(r[1], s0)
            if ov > bo: best, bo = r, ov
        if best is None: continue
        _, ri0, ri1, rx0, rx1, d = best; Lt = ri1 - ri0 + 1; span = max(1, rx1 - rx0)
        a_ = max(ri0, s0); b_ = min(ri1 + 1, e0); f0 = (a_ - ri0) / Lt; f1 = (b_ - ri0) / Lt
        u0, u1 = (f0, f1) if d >= 0 else (1 - f1, 1 - f0)
        x0 = int(np.floor(rx0 + u0 * span + 0.5)); x1 = int(np.floor(rx0 + u1 * span + 0.5)); anchored = 0; ninterp += 1
    stg.append((bin_of(min(x0, x1), max(x0, x1)), min(x0, x1), gid, max(x0, x1), pid, hid_of.get(pid, -1), s0, e0, st, en, strand, typ, name, locus, product, pseudo, proj, frac, anchored, blob, *lof_of(gid, proj), orth, gs_of(pid, proj, orth, gset), *vfx_of(gid)))
    if len(stg) >= 100000: so_.executemany(f"INSERT INTO s VALUES ({','.join('?' * 34)})", stg); nrow += len(stg); stg = []
if stg: so_.executemany(f"INSERT INTO s VALUES ({','.join('?' * 34)})", stg); nrow += len(stg); stg = []
so_.commit(); so_.close()
log(f"遺伝子 {nrow:,}（錨が無く補間 {ninterp:,}）")
o = sqlite3.connect(tmpdb); o.execute("PRAGMA page_size=16384"); o.execute("PRAGMA journal_mode=OFF"); o.execute("PRAGMA synchronous=OFF")
try: o.execute(f"PRAGMA temp_store_directory = '{tdir}'")
except sqlite3.Error: pass
# genes-v3 G7: page_size 16384。g_b は WITHOUT ROWID で 1 行（子の塊 ch を含む）が 4 KiB の頁の 1 セルに収まらず、溢れの頁の端が空いていた
#   （v2 全ゲノムで 28 GB のうち 11 GB が空き。v1 の試しで 4.03 → 2.69 GB）。中身は同じ
o.execute("CREATE TABLE g_b(bin INT, x0 INT, gid INT, x1 INT, pid INT, hid INT, s0 INT, e0 INT, start INT, end INT, strand TEXT, type TEXT, name TEXT, locus TEXT, product TEXT, pseudo INT, proj INT, frac REAL, anchored INT, ch BLOB, lof_st INT, lof_aa INT, lof_ref INT, orth INT, "
          "gs INT, pair INT, va INT, va_aa INT, vb INT, vb_aa INT, v_ref INT, vcnt TEXT, vcat TEXT, vev BLOB, PRIMARY KEY(bin, x0, gid)) WITHOUT ROWID")
o.execute("ATTACH DATABASE ? AS st", (stgdb,))
o.execute("INSERT INTO g_b SELECT * FROM st.s ORDER BY c0, c1, c2"); o.commit(); o.execute("DETACH DATABASE st"); os.remove(stgdb)   # (bin, x0, gid) の順（gid は一意）
o.execute("CREATE INDEX g_bx ON g_b(bin, x0, x1)")   # 件数（多すぎるかの判定）を子の塊を読まずに数える
st_ = os.stat(genes); st2 = os.stat(trav)
o.execute("CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT)")
o.executemany("INSERT INTO meta VALUES (?,?)", [("format", "1"), ("R", str(R)), ("shifts", json.dumps(shifts)), ("offsets", json.dumps(offsets)), ("has_proj", "1" if has_proj else "0"),
               ("genes_size", str(st_.st_size)), ("trav_size", str(st2.st_size)), ("n_gene", str(nrow)), ("has_lof", "1" if A_.lof else "0"), ("has_vfx", "1" if A_.vfx else "0"), ("gene_sets", _gmeta.get("gene_sets", "annot")), ("lof_states", ",".join(LOF_ST)), ("built", time.strftime("%Y-%m-%d %H:%M"))])
o.commit(); o.close()
shutil.copyfile(tmpdb, out + ".copying"); os.replace(out + ".copying", out); shutil.rmtree(tdir, ignore_errors=True)
log(f"→ {out}（{os.path.getsize(out) / 1e9:.2f} GB）")
