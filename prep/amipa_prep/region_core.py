#!/usr/bin/env python3
"""annotate の region（CHM13 の領域を木の上へ伝える）の numba の部品（2026-11-21 seqio x8 C4）。

名前の符号（種類 × 2^40 ＋ 番号。annotate.NodeCols・sqlite_seqscan と同じ）を、並べ替えずに直接の番地（slot）に写す:
  葉（種類 0）は 番号 − lb、G・S（種類 1・2）は L0 ＋ 番号 − nb（lb・nb はそれぞれの番号の最小）。
  emit の名前では G と S の番号は木のノードの通し番号で重ならない。
以前は全ノードの名前の符号を np.unique で並べ（全ゲノムで 3 億個）、層ごとに searchsorted と intersect1d をしていた。
番地が広すぎる（行の数の 4 倍を超える）・G と S の番号が重なる・形でない名前（種類 3）があるときは使わない（呼び側が以前の方法に戻る）。
"""
import numpy as np
from numba import njit

SH = 1 << 40
MASK = SH - 1


@njit(cache=True, nogil=True)
def scan_codes(nm, par, init):
    """(葉の番号の最小・最大, G・S の番号の最小・最大, 種類 3 以上があるか)。無ければ最小 0・最大 -1"""
    ml = -1; mn = -1; bad = False; sl = MASK; sn = MASK
    for arr in (nm, par, init):
        for i in range(arr.size):
            c = arr[i]
            if c < 0:
                continue
            k = c >> 40; v = c & MASK
            if k == 0:
                if v > ml: ml = v
                if v < sl: sl = v
            elif k <= 2:
                if v > mn: mn = v
                if v < sn: sn = v
            else:
                bad = True
    if ml < 0: sl = 0
    if mn < 0: sn = 0
    return sl, ml, sn, mn, bad


@njit(cache=True, nogil=True)
def kinds_of(nm, par, nb, kind):
    """G・S の番地ごとの種類（1・2）を kind に書く。同じ番号が G と S の両方に出たら False"""
    for arr in (nm, par):
        for i in range(arr.size):
            c = arr[i]
            if c < 0 or (c >> 40) == 0:
                continue
            k = c >> 40; v = (c & MASK) - nb
            if kind[v] == 0:
                kind[v] = k
            elif kind[v] != k:
                return False
    return True


@njit(cache=True, nogil=True)
def _slot(c, lb, L0, nb):
    return (c - lb) if (c >> 40) == 0 else L0 + (c & MASK) - nb


@njit(cache=True, nogil=True)
def climb(nm, par, seg_b, seg_e, lb, L0, nb, lo, hi, have):
    """深い層から浅い層へ（seg の順）、層の中は行の順に、子の範囲を親へ min/max で伝える（以前の 1 行ずつの規則そのまま）"""
    for s in range(seg_b.size):
        for r in range(seg_b[s], seg_e[s]):
            a = nm[r]; p = par[r]
            if p == -1 or p == a:
                continue
            ia = _slot(a, lb, L0, nb)
            if not have[ia]:
                continue
            ip = _slot(p, lb, L0, nb)
            if not have[ip]:
                lo[ip] = lo[ia]; hi[ip] = hi[ia]; have[ip] = True
            else:
                if lo[ia] < lo[ip]: lo[ip] = lo[ia]
                if hi[ia] > hi[ip]: hi[ip] = hi[ia]


@njit(cache=True, nogil=True)
def classes_of_rows(nm, lb, L0, nb, cls_slot, out):
    """行ごとのクラス（無しは -1）"""
    for r in range(nm.size):
        c = nm[r]
        out[r] = -1 if c < 0 else cls_slot[_slot(c, lb, L0, nb)]


@njit(cache=True, nogil=True)
def best_multi(idx, lo, hi, span, il, ih, ib_s, ib_e, ib_c, min_frac, best_c):
    """複数の区間に掛かるノードの、重なりの割合が min_frac 以上で最大のクラス（同点は後の区間。以前の Python のループと同じ）"""
    for q in range(idx.size):
        i = idx[q]
        lo_i = lo[i]; hi_i = hi[i]; sp_i = span[i]
        bestf = min_frac; bestc = -1
        for t in range(il[i], ih[i] + 1):
            e = ib_e[t] if ib_e[t] < hi_i else hi_i
            s = ib_s[t] if ib_s[t] > lo_i else lo_i
            ov = e - s
            if ov > 0 and ov / sp_i >= bestf:
                bestf = ov / sp_i; bestc = ib_c[t]
        if bestc >= 0:
            best_c[i] = bestc
