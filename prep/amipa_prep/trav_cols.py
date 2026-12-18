"""横軸の後処理（12-18、枝 axis-allele-cols）。trav_build.py から使う純粋な関数（numba）。

1. 孤立した錨の置き直し（stray）: 多数の株で「両隣の錨は横軸で隣り合っているのに、その錨だけが遠い」錨を、両隣の間へ移す。
   例: v2 の CTRB1/CTRB2 の逆位の境界の 1 bp のノード（GFA 58534172）が、両向きの株とも 58534174 の隣を通るのに x 25,029,697 に置かれ、
   多数派 436 株の通過がそこで割れて、2 本目の通過が 1 本目に 1,061 x 重なっていた。
2. 対立の列（column）: 横軸はノード 1 個に x を 1 つ与えるので、SNP の対立ノードも別の x になり、Anchors の段で 1 列おきに抜けた。
   続く x を次の条件をすべて満たすときに 1 つの列にまとめる（x → 列は単調で、X と dense_of_x の 1 対 1 は変えない）:
     - 1 本のパスが 2 つとも通ることが無い（co-visit が無い）
     - 塩基長が同じ
     - 両隣の錨が列の外にあり、左の隣・右の隣がそれぞれ 1 つの列に収まる（同じ両脇）
"""
import numpy as np
from numba import njit

MAXRUN = 8          # 1 列にまとめる x の数の上限（co-visit を x の差 1..MAXRUN-1 で記録する）
NONE_LO = -1        # 左の隣が無い（パスの端）
BIG = np.iinfo(np.int64).max


@njit(nogil=True, cache=True)
def stray_events(xv, D):
    """強い錨の x の並び xv（パスの順）で、|x[k]-x[k-1]| > D かつ |x[k+1]-x[k]| > D かつ |x[k+1]-x[k-1]| <= D の k について
    (x[k], min(x[k-1], x[k+1])) を返す（この株では、その錨は両隣の間＝min の直後にあるはず）"""
    n = xv.size; ox = np.empty(n, np.int64); ot = np.empty(n, np.int64); m = 0
    for k in range(1, n - 1):
        a = xv[k - 1]; b = xv[k]; c = xv[k + 1]
        if abs(b - a) > D and abs(c - b) > D and abs(c - a) <= D:
            ox[m] = b; ot[m] = a if a < c else c; m += 1
    return ox[:m].copy(), ot[:m].copy()


def stray_targets(ex, et, cnt_of_x, D, min_frac=0.5, agree=0.8):
    """全パスの事象 (x, 目標) から、置き直す錨の x と目標（その x の直後へ）を決める。
    条件: 事象の数 >= max(2, min_frac × その錨を 1 回持つ株の数)、目標の最頻値から D 以内の事象が agree 以上。
    返り値: (xs, targets, nev)。nev は採った錨ごとの事象の数（＝その錨で割れていた通過の数の目安）"""
    if ex.size == 0: return np.zeros(0, np.int64), np.zeros(0, np.int64), np.zeros(0, np.int64)
    o = np.lexsort((et, ex)); ex = ex[o]; et = et[o]
    b = np.flatnonzero(np.concatenate(([True], ex[1:] != ex[:-1], [True])))
    xs, ts, nv = [], [], []
    for i0, i1 in zip(b[:-1], b[1:]):
        x = int(ex[i0]); n = i1 - i0
        if n < max(2, min_frac * float(cnt_of_x(x))): continue
        tv = et[i0:i1]; u, c = np.unique(tv, return_counts=True); mode = int(u[np.argmax(c)])
        if (np.abs(tv - mode) <= D).sum() < agree * n: continue
        xs.append(x); ts.append(mode); nv.append(n)
    return np.array(xs, np.int64), np.array(ts, np.int64), np.array(nv, np.int64)


@njit(nogil=True, cache=True)
def col_occ(xv, cand):
    """1 回だけ出る座標つきノードの x の並び xv（パスの順）のうち、候補（cand[x]）の出現ごとに (x, lo, hi)。
    lo・hi は前後の隣の x の小さい方・大きい方（片側が無ければ lo=-1 か hi=-1 にしてその側を数えない）"""
    n = xv.size; ox = np.empty(n, np.int64); ol = np.empty(n, np.int64); oh = np.empty(n, np.int64); m = 0
    for k in range(n):
        x = xv[k]
        if not cand[x]: continue
        p = xv[k - 1] if k > 0 else -1; q = xv[k + 1] if k + 1 < n else -1
        if p >= 0 and q >= 0:
            lo = p if p < q else q; hi = q if p < q else p
        elif p >= 0:
            lo = p if p < x else -1; hi = p if p > x else -1
        elif q >= 0:
            lo = q if q < x else -1; hi = q if q > x else -1
        else:
            lo = -1; hi = -1
        ox[m] = x; ol[m] = lo; oh[m] = hi; m += 1
    return ox[:m].copy(), ol[:m].copy(), oh[:m].copy()


@njit(nogil=True, cache=True)
def col_covisit(xs_sorted, cand, maxrun):
    """パスが通る座標つきノードの x（昇順・重複なし）で、候補 x と x+d（1 <= d < maxrun、x+d も候補）を両方通るときのビット（d-1 番）"""
    n = xs_sorted.size; ox = np.empty(n, np.int64); ob = np.empty(n, np.uint8); m = 0
    for k in range(n):
        x = xs_sorted[k]
        if not cand[x]: continue
        bits = 0
        for j in range(k + 1, n):
            d = xs_sorted[j] - x
            if d >= maxrun: break
            if cand[xs_sorted[j]]: bits |= 1 << (d - 1)
        if bits:
            ox[m] = x; ob[m] = bits; m += 1
    return ox[:m].copy(), ob[:m].copy()


@njit(cache=True)
def occ_reduce(ox, ol, oh, lomin, lomax, himin, himax, seen):
    for k in range(ox.size):
        x = ox[k]; seen[x] = True
        if ol[k] >= 0:
            if ol[k] < lomin[x]: lomin[x] = ol[k]
            if ol[k] > lomax[x]: lomax[x] = ol[k]
        if oh[k] >= 0:
            if oh[k] < himin[x]: himin[x] = oh[k]
            if oh[k] > himax[x]: himax[x] = oh[k]


@njit(cache=True)
def covis_reduce(ox, ob, covis):
    for k in range(ox.size): covis[ox[k]] |= ob[k]


@njit(cache=True)
def compute_columns(cand, seen, bpx, lomin, lomax, himin, himax, covis, maxrun):
    """x → 列（int64、単調・0 から連番）。lomin/lomax は左の隣の x の最小・最大（無ければ lomin=BIG, lomax=-1）、himin/himax は右の隣。
    1) 左から貪欲に、co-visit が無く・塩基長が同じで・全出現の左の隣 < 先頭 かつ 右の隣 > 末尾 の間だけ伸ばす
    2) 各列の左の隣の範囲・右の隣の範囲がそれぞれ 1 つの列に収まらない列は 1 個ずつに割る（割ると隣の列の判定が変わるので、変わらなくなるまで）"""
    R = cand.size; start = np.zeros(R + 1, np.bool_)   # start[x] = x で新しい列が始まる
    x = 0
    while x < R:
        start[x] = True; a = x; b = x
        if cand[a] and seen[a]:
            mxlo = lomax[a]; mnhi = himin[a]
            while b + 1 < R and b + 1 - a < maxrun:
                y = b + 1
                if not (cand[y] and seen[y]) or bpx[y] != bpx[a]: break
                ok = True
                for m in range(a, y):
                    if (covis[m] >> (y - m - 1)) & 1: ok = False; break
                if not ok: break
                nlo = mxlo if mxlo > lomax[y] else lomax[y]; nhi = mnhi if mnhi < himin[y] else himin[y]
                if nlo >= a or nhi <= y: break
                mxlo = nlo; mnhi = nhi; b = y
        x = b + 1
    start[R] = True
    col = np.empty(R, np.int64)
    for it in range(20):
        c = -1
        for x in range(R):
            if start[x]: c += 1
            col[x] = c
        changed = False
        a = 0
        while a < R:
            b = a
            while not start[b + 1]: b += 1
            if b > a:
                l0 = BIG; l1 = -1; h0 = BIG; h1 = -1
                for m in range(a, b + 1):
                    if lomax[m] >= 0:
                        if lomin[m] < l0: l0 = lomin[m]
                        if lomax[m] > l1: l1 = lomax[m]
                    if himax[m] >= 0:
                        if himin[m] < h0: h0 = himin[m]
                        if himax[m] > h1: h1 = himax[m]
                bad = False
                if l1 >= 0 and col[l0] != col[l1]: bad = True
                if h1 >= 0 and col[h0] != col[h1]: bad = True
                if bad:
                    for m in range(a + 1, b + 1): start[m] = True
                    changed = True
            a = b + 1
        if not changed: break
    return col


def column_xbp(col, bpx):
    """列の幅＝列のノードの塩基長の最大。xbp[x] = x の列の始まりの累積 bp（同じ列の x は同じ値）、xbp[R] = 合計"""
    R = col.size
    if R == 0: return np.zeros(1, np.int64)
    ncol = int(col[-1]) + 1; w = np.zeros(ncol, np.int64); np.maximum.at(w, col, bpx.astype(np.int64))
    cs = np.zeros(ncol + 1, np.int64); cs[1:] = np.cumsum(w)
    xbp = np.empty(R + 1, np.int64); xbp[:R] = cs[col]; xbp[R] = cs[ncol]
    return xbp
