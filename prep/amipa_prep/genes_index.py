#!/usr/bin/env python3
"""遺伝子サイドカー <db>.genes に、viewer が初回の要求で計算していた量を前計算して足す（2026-11-04、genes 段の最後）。

使い方: genes_index.py <db>.genes <db>.trav <db>.distill [--minanch 50]

足すもの（以前は backend の trav.ts が全ゲノムで 38〜81 秒かけて、配信の処理を止めて計算していた）:
- gene_x(gid PRIMARY KEY, x0, x1, xd, var)
    x0, x1 … 遺伝子の先頭 1500 トークンと末尾 1500 トークンにある錨（kind 1・2 で座標のあるノード）の座標の最小・最大（無ければ -1）。遺伝子名の検索の結果に使う
    xd     … 先頭 300 トークンで最初に出会う錨の座標（無ければ -1）。遺伝子密度の位置。参照の注釈（proj が NULL の行）だけ、写しは -1
    var    … 遺伝子密度の「株で違う」印（参照の注釈だけ）: 写しの一致率が 0.8 未満の株がある、または xd を（錨 --minanch 以上の通過で）覆う
             ハプロタイプのどれかで、写しの数（自分の株は自分も数える）が 1 でない
- gene_name(gid, pid, name, locus, product) … 参照の注釈（写しでない行）だけの名前の表。検索はこれをなめ、写しは idx_gene_proj で引く
- 索引 idx_gene_proj ON gene(proj)（orth 列があれば idx_gene_orth も）
11-18: orth（ハプロタイプ別の注釈の遺伝子 → 参照の遺伝子）のある行は写しと同じ扱い（参照の注釈でない・var の数に入る）
- meta: gene_x_minanch, gene_x_nperhap（写しが無いときの密度の割り算: 通るハプロタイプ数）
"""
import argparse, os, sqlite3, sys, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from trav_arrays import get_array, NpyRange

ap = argparse.ArgumentParser(); ap.add_argument("genes"); ap.add_argument("trav"); ap.add_argument("distill"); ap.add_argument("--minanch", type=int, default=50)
ap.add_argument("--gcol", default="", help="遺伝子の列ファイル（genes_build.py --gcol-out）。あれば gene ⋈ gene_tok を SQL で並べ替えずにこれから読む（中身は同じ）")
ap.add_argument("--threads", type=int, default=int(os.environ.get("NSLOTS", "1") or 1), help="パスのトークンを読むスレッド数（出力は変わらない）")
a = ap.parse_args(); t0 = time.time()
def log(m): print(f"[{time.time()-t0:7.1f}s] {m}", flush=True)
tr = sqlite3.connect(f"file:{a.trav}?mode=ro", uri=True)
X = get_array(tr, "x_of_dense").astype(np.int64); K = get_array(tr, "kind")
anchor_x = np.where(((K == 1) | (K == 2)) & (X >= 0), X, -1)   # dense → 錨の座標（錨でなければ -1）
hid_of = dict(tr.execute("SELECT pid, hid FROM paths"))
p_off = np.load(f"{a.distill}/p_off.npy"); p_tok = NpyRange(f"{a.distill}/p_tok.npy")   # 11-25: mmap でなく pread（全ゲノムの p_tok を仮想メモリに写さない。値は同じ）
g = sqlite3.connect(a.genes); g.execute("PRAGMA journal_mode=OFF"); g.execute("PRAGMA synchronous=OFF")
_cols = {c[1] for c in g.execute("PRAGMA table_info(gene)")}; has_proj = "proj" in _cols; has_orth = "orth" in _cols
# 11-18: orth（genes_build.py。ハプロタイプ別の注釈の遺伝子が対応する参照の遺伝子）も写しと同じく「元の遺伝子」の側に数える
SRC = "coalesce(proj, orth)" if has_orth else "proj"; CANON = "(g.proj IS NULL AND g.orth IS NULL)" if has_orth else "g.proj IS NULL"
if a.gcol and os.path.exists(a.gcol):
    # 11-25 genes-down: gene ⋈ gene_tok（全ゲノム v1 で並べ替えに 43 秒）の代わりに gcol の gene 側（gid の順・gene の全行。gene_tok の無い行は g_has_tok = 0）。
    #   proj・orth の NULL は -1。並びは同じ (pid, s0)（同点の順は以前も決まっていない。値は遺伝子ごとに決まるので出力は同じ）
    import gcol as _gc
    _D, _ = _gc.load(a.genes, a.gcol, log, keys=("g_gid", "g_pid", "g_s0", "g_e0", "g_has_tok", "g_proj", "g_orth"))
    _k = _D["g_has_tok"] == 1
    _cn = ((_D["g_proj"][_k] < 0) & ((_D["g_orth"][_k] < 0) if has_orth else True)) if has_proj else np.ones(int(_k.sum()), bool)
    rows = np.stack([_D["g_gid"][_k].astype(np.int64), _D["g_pid"][_k].astype(np.int64), _D["g_s0"][_k].astype(np.int64), _D["g_e0"][_k].astype(np.int64), np.asarray(_cn, np.int64)], 1).reshape(-1, 5)
    rows = rows[np.lexsort((rows[:, 2], rows[:, 1]))]; del _D, _k, _cn
else:
    rows = np.array(g.execute(f"SELECT g.gid, g.pid, k.s0, k.e0, {CANON if has_proj else '1'} FROM gene g JOIN gene_tok k ON k.gid = g.gid ORDER BY g.pid, k.s0").fetchall(), dtype=np.int64).reshape(-1, 5)   # 11-18: 0 件でも 2 次元に
log(f"遺伝子 {len(rows):,}（参照の注釈 {int(rows[:, 4].sum()):,}）")
gid, pid, s0, e0, canon = rows.T
x0 = np.full(len(rows), -1, np.int64); x1 = np.full(len(rows), -1, np.int64); xd = np.full(len(rows), -1, np.int64)
BIG = np.int64(1) << 62
starts = np.flatnonzero(np.r_[True, pid[1:] != pid[:-1]]); ends = np.r_[starts[1:], len(rows)]
def red(f, arr, sa, sb):
    """[sa, sb) ごとの f.reduce（空の区間は単位元）"""
    out = np.full(sa.size, BIG if f is np.minimum else -1, np.int64); m = sb > sa
    if m.any():
        idx = np.empty(2 * int(m.sum()), np.int64); idx[0::2] = sa[m]; idx[1::2] = sb[m]
        ext = np.r_[arr, BIG if f is np.minimum else -1]   # sb が末尾のときの番兵
        out[m] = f.reduceat(ext, idx)[0::2]
    return out
def one_path(a_, b_):
    """パス 1 本（rows[a_:b_]）の x0・x1・xd を埋める（パスごとに別の行なのでスレッドで並列にしてよい）"""
    p = int(pid[a_]); off = int(p_off[p]); n = int(p_off[p + 1] - p_off[p])
    lo = int(s0[a_:b_].min()); hi = min(n, int(e0[a_:b_].max()))
    xp = anchor_x[np.asarray(p_tok[off + lo:off + hi], dtype=np.int64)]   # このパスで遺伝子の掛かる範囲だけ読む
    ok = xp >= 0; xmin = np.where(ok, xp, BIG); xmax = np.where(ok, xp, -1)
    ss = s0[a_:b_] - lo; ee = np.minimum(e0[a_:b_], hi) - lo
    h_a, h_b = ss, np.minimum(ee, ss + 1500); t_a, t_b = np.maximum(ss, ee - 1500), ee
    mn = np.minimum(red(np.minimum, xmin, h_a, h_b), red(np.minimum, xmin, t_a, t_b)); mx = np.maximum(red(np.maximum, xmax, h_a, h_b), red(np.maximum, xmax, t_a, t_b))
    x0[a_:b_] = np.where(mn >= BIG, -1, mn); x1[a_:b_] = mx
    # xd: 先頭 300 トークンで最初の錨（参照の注釈だけ）
    for k in np.flatnonzero(canon[a_:b_]):
        sg = xp[ss[k]:min(ee[k], ss[k] + 300)]; f_ = np.flatnonzero(sg >= 0)
        if f_.size: xd[a_ + k] = sg[f_[0]]
with ThreadPoolExecutor(max(1, a.threads)) as ex:
    for _ in ex.map(lambda ab: one_path(*ab), zip(starts.tolist(), ends.tolist())): pass
log(f"座標: x0 のある遺伝子 {int((x0 >= 0).sum()):,}、xd のある参照の注釈 {int((xd >= 0).sum()):,}")

# var（参照の注釈だけ）
var = np.zeros(len(rows), np.uint8); nperhap = 1
if has_proj:
    pr = np.array(g.execute(f"SELECT {SRC}, pid, coalesce(frac, 1.0) FROM gene WHERE {SRC} IS NOT NULL{' AND coalesce(gset, 0) != 2' if 'gset' in _cols else ''}").fetchall(), dtype=np.float64).reshape(-1, 3)   # 11-20: 注釈のあるパスへの写し（gset 2）は数えない（同じ株の注釈と二重になる）
    H = max(hid_of.values()) + 1
    if len(pr):
        ph = np.array([hid_of.get(int(q), -1) for q in pr[:, 1]], np.int64); okh = ph >= 0
        key = pr[okh, 0].astype(np.int64) * H + ph[okh]; uk, uc = np.unique(key, return_counts=True)
        part = set(np.unique(pr[pr[:, 2] < 0.8, 0].astype(np.int64)).tolist())
    else: uk = np.zeros(0, np.int64); uc = np.zeros(0, np.int64); part = set()
    tv = np.array(tr.execute("SELECT hid, x0, x1 FROM trav WHERE nanch >= ? ORDER BY hid, x0", (a.minanch,)).fetchall(), dtype=np.int64).reshape(-1, 3)
    byh = {}
    for h in np.unique(tv[:, 0]):
        m = tv[:, 0] == h; byh[int(h)] = (tv[m, 1], np.maximum.accumulate(tv[m, 2]))
    ci = np.flatnonzero(canon & (xd >= 0))
    cov = {}   # 各ハプロタイプが覆うか（参照の注釈の xd ごと）
    for h, (xs0, mxs) in byh.items():
        j = np.searchsorted(xs0, xd[ci], side="right"); cov[h] = (j > 0) & (mxs[np.maximum(j - 1, 0)] >= xd[ci])
    # 11-25 genes-down: 遺伝子ごと × 株ごとの Python のループ（v2 の 464 株で 4,000 万回）を株ごとに配列で。値は同じ（どれか 1 株で数が 1 でなければ 1）
    gk = gid[ci]; selfh = np.array([hid_of.get(int(x), -1) for x in pid[ci].tolist()], np.int64)
    vv = np.isin(gk, np.fromiter(part, np.int64, len(part))) if part else np.zeros(len(ci), bool)
    for h, cv in cov.items():
        q = gk * H + h; j = np.minimum(np.searchsorted(uk, q), max(uk.size - 1, 0))
        c = np.where((uk.size > 0) & (uk[j] == q) if uk.size else np.zeros(len(q), bool), uc[j] if uk.size else 0, 0)
        vv |= cv & ((c + (selfh == h)) != 1)
    var[ci] = vv.astype(np.uint8)
    log(f"株で違う印: {int(var.sum()):,} / {len(ci):,}")
else:
    nperhap = len({hid_of.get(int(p), -1) for p in np.unique(pid)}) or 1

g.executescript("DROP TABLE IF EXISTS gene_x; CREATE TABLE gene_x(gid INTEGER PRIMARY KEY, x0 INTEGER, x1 INTEGER, xd INTEGER, var INTEGER);")
_o = np.argsort(gid, kind="stable")   # 11-20 seqio: gid の順に挿入する（表の頁が gid の順に並び、genex が順に読める。中身は同じ）
g.executemany("INSERT INTO gene_x VALUES (?,?,?,?,?)", zip(gid[_o].tolist(), x0[_o].tolist(), x1[_o].tolist(), xd[_o].tolist(), var[_o].tolist()))
g.executescript(f"""DROP TABLE IF EXISTS gene_name;
CREATE TABLE gene_name AS SELECT gid, pid, name, locus, product FROM gene g WHERE {CANON};
CREATE INDEX IF NOT EXISTS idx_gene_proj ON gene(proj);{' CREATE INDEX IF NOT EXISTS idx_gene_orth ON gene(orth);' if has_orth else ''}""" if has_proj else """DROP TABLE IF EXISTS gene_name;
CREATE TABLE gene_name AS SELECT gid, pid, name, locus, product FROM gene;""")
g.executemany("INSERT OR REPLACE INTO meta VALUES (?,?)", [("gene_x_minanch", str(a.minanch)), ("gene_x_nperhap", str(nperhap)), ("gene_x_built", time.strftime("%Y-%m-%d %H:%M"))])
g.commit()
# 11-25（linear-fast）: 索引の統計（sqlite_stat1）。無いと SQLite は gene の proj・orth の索引を見分けられず、全行 NULL の列の索引を選んで
#   viewer の遺伝子の密度（gene_x と gene の結合）が全ゲノムで 2,833 万行をなめた（cold 168〜446 秒）。gene の索引だけを数える
_t = time.time(); g.execute("ANALYZE gene"); g.commit(); log(f"ANALYZE gene {time.time() - _t:.1f} s")
g.close()
log(f"→ {a.genes}（gene_x {len(rows):,} 行、gene_name）")
