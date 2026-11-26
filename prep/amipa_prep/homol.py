#!/usr/bin/env python3
"""homol 段: グラフだけから、レイアウトで近いところにある相同な組（スーパーノードの対）を層ごとに探す（<db>.homol）。

入力はグラフそのものだけ: 葉（元のセグメント）の塩基配列（<db>.distill の s_seq）、LOD の木とレイアウトの座標
（<db>.ncol の layer_index・node_name・parent_name・xCoord・yCoord）、描画のタイルの格子（<db>.tiled の meta g_L）。
注釈・パス（通過）は使わない。したがってパスの無いグラフでも動き、手間は株の数でなく、ノードの塩基の総量で決まる。

方法:
  1. k の自動選択（choose_k）: k = 11..31 のうち f(k)·exp(-r(k)) が最大のもの
       f(k) = 長さ k 以上の葉が持つ塩基の割合、r(k) = 2 U(k) / 4^k（ある k-mer がグラフの他の窓のどこかに偶然現れる期待回数）
  2. k-mer は 1 つの葉の中だけで取る（正準形と、葉の中の向き）。頻度 d = その k-mer を含む異なる葉の数。
     2 <= d <= dmax の k-mer だけを使い、重み w = 1/(d-1)。
  3. 層 L ごとに葉を層 L の祖先へ写し、k-mer ごとに異なる祖先の対へ 1 回だけ数える。ただし
     レイアウトの距離が R_L = rmult × s_L（s_L は層 L の最近傍距離の中央値）を超える対は作らない（その場で捨てる）。
     m = 共有 k-mer の数、W = 重みの和。
  4. 偶然の期待値 E[W] = U_A U_B / U^2 · Σd（一様に散ると仮定）。score = W の過分散補正つきポアソン上側確率の -log10。
  5. 下の層の証拠を集める: best = max(その対の score, 子孫の層の対の best)。辿るのは距離の上限の内側の対だけ
     （目的は比較的近いルートどうしの相同。--evidence-dmax を 2 以上にすると、上限の外の対も頻度 d <= evidence_dmax の
     k-mer を evidence_min_kmers 以上共有するものは数えて上の層へ best を運ぶ。1 周目で count-min、2 周目で正確に。既定は使わない）
     （別の染色体の塊どうしなど、細かい層ではレイアウトで離れている相同を、近くなる上の層で拾うため）。
  6. 残す対: m >= min_kmers かつ（score >= min_score または best >= best_factor × min_score）。

実装は 2 通りで、出力は同じ（実数の和も同じ順で足す）:
  ・Rust core（homol_core。prep のイメージに入っている）: 3 を threads 本で
  ・Python（numba）: homol_core が無いとき、または --py。イメージの中（AMIPA_REQUIRE_CORES=1）では使わない（core が無ければ止める）

出力: SQLite（既定 <db>.homol、形式 homol-v4）
  links_t(layer, mkey, lid, side, id, oid, x, y, ox, oy, name, oname, ori, best, best_up, score, m, frac, dist)
      リンク 1 本を両端のタイルにそれぞれ 1 行（side 0 = 端 a、1 = 端 b）。mkey は .tiled と同じ格子 g_L の Morton キー。
      id・oid はこの端・相手の端の本体の rowid、x・y・ox・oy はその座標、name・oname は名前（n123・G45・S7）。
      ori 0 = 同じ向き、1 = 逆相補。best_up = best が何層下の対から来たか。frac = m / min(U_A, U_B)。dist = レイアウトの距離。
      PRIMARY KEY(layer, mkey, lid, side) WITHOUT ROWID（viewer は .tiled と同じく矩形 → Z-order の範囲で引く）
  links（VIEW）: side = 0 の行（1 本 1 行）
  meta、kstats（k の表）、dstats（d の分布）、layers（層ごとの間隔・R・対の数・残した本数・次数）

使い方:
  python3 homol.py --db graph.db [--distill DIR] [--ncol FILE] [--tiled FILE] [--out graph.db.homol] [--k auto|N]
                   [--dmax 32] [--min-kmers 4] [--min-score 10] [--best-factor 10] [--rmult 300] [--threads N] [--py]
"""
import argparse
import json
import math
import os
import sqlite3
import sys
import time

import numpy as np
import numba as nb

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ncol as ncolmod  # noqa: E402

FORMAT = "homol-v4"
T0 = time.time()
PROF = {}


def log(*a):
    print(f"[homol {time.time() - T0:7.1f}s]", *a, file=sys.stderr, flush=True)


def lap(name, t0):
    t = time.perf_counter()
    PROF[name] = PROF.get(name, 0.0) + (t - t0)
    return t


def rss_gb():
    try:
        with open("/proc/self/status") as f:
            for ln in f:
                if ln.startswith("VmRSS:"):
                    return int(ln.split()[1]) / 2**20
    except OSError:
        pass
    return -1.0


# ---------------------------------------------------------------- k の選択

def choose_k(lens, kmin=11, kmax=31):
    """lens: 葉の長さ（int64）。表 [(k, f, r, score, U)] と選んだ k を返す"""
    G = float(lens.sum())
    srt = np.sort(lens)
    cs = np.concatenate([[0], np.cumsum(srt[::-1])])[::-1]  # cs[i] = Σ srt[i:]
    rows = []
    for k in range(kmin, kmax + 1):
        i = np.searchsorted(srt, k)
        n_ge = srt.size - i
        bp_ge = float(cs[i])
        U = bp_ge - (k - 1) * n_ge
        f = bp_ge / G if G > 0 else 0.0
        r = 2.0 * U / 4.0 ** k
        rows.append((k, f, r, f * math.exp(-r), U))
    best = max(rows, key=lambda t: t[3])
    return best[0], rows


# ---------------------------------------------------------------- Python（numba）の経路。homol_core と同じ処理・同じ順

@nb.njit(cache=False, inline="always")
def _mix(x):
    x = (x ^ (x >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
    x = (x ^ (x >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
    return x ^ (x >> np.uint64(31))


@nb.njit(cache=False)
def _make_lut():
    lut = np.full(256, 4, np.uint8)
    lut[ord('A')] = 0; lut[ord('a')] = 0
    lut[ord('C')] = 1; lut[ord('c')] = 1
    lut[ord('G')] = 2; lut[ord('g')] = 2
    lut[ord('T')] = 3; lut[ord('t')] = 3
    return lut


@nb.njit(cache=False)
def _scan(seq, kb_off0, kb_off1, k, shift, part, count_only, cnt_parts, out_h, out_node, out_str):
    lut = _make_lut()
    mask = (np.uint64(1) << np.uint64(2 * k)) - np.uint64(1)
    sh = np.uint64(2 * (k - 1))
    n = 0
    for c in range(kb_off0.size):
        s0 = kb_off0[c]; s1 = kb_off1[c]
        fw = np.uint64(0); rc = np.uint64(0); valid = 0
        for p in range(s0, s1):
            b = lut[seq[p]]
            if b > 3:
                valid = 0; fw = np.uint64(0); rc = np.uint64(0)
                continue
            fw = ((fw << np.uint64(2)) | np.uint64(b)) & mask
            rc = (rc >> np.uint64(2)) | (np.uint64(3 - b) << sh)
            valid += 1
            if valid >= k:
                if fw <= rc:
                    km = fw; st = 0
                else:
                    km = rc; st = 1
                if fw == rc:
                    st = 2
                h = _mix(km)
                pp = np.int64(h >> np.uint64(shift)) if shift < 64 else np.int64(0)
                if count_only:
                    cnt_parts[pp] += 1
                elif pp == part:
                    out_h[n] = h; out_node[n] = c; out_str[n] = st
                    n += 1
    return n


@nb.njit(cache=False)
def _isort2(a, b, n):
    for i in range(1, n):
        ka = a[i]; kb = b[i]; j = i - 1
        while j >= 0 and a[j] > ka:
            a[j + 1] = a[j]; b[j + 1] = b[j]; j -= 1
        a[j + 1] = ka; b[j + 1] = kb


@nb.njit(cache=False, inline="always")
def _sk_idx(key, L, row, mask):
    """遠い対の数の概算（count-min、2 行）の番地。homol_core の sk_idx と同じ式"""
    z = key ^ (np.uint64(L + 1) * np.uint64(0x9E3779B97F4A7C15))
    return np.int64(_mix(z + np.uint64(row + 1) * np.uint64(0xD6E8FEB86659FD93)) & mask)


@nb.njit(cache=False)
def _groups(h, node, strand, anc, xs, ys, loff, r2, dmax, dmax_ev, fill, cnt_layer, out_keys, out_w, layer_base, dhist, sums,
            ps, sk, skmask, ev_min):
    """h で並んだ窓を k-mer ごとにまとめ、2<=d<=dmax なら層ごとに祖先の対を出す。距離 <= R_L の対は区分 L（近い対）、
    遠い対は d <= dmax_ev のときだけ区分 nL+L（証拠。上の層へ best を運ぶだけに使う）。
    fill=False なら区分ごとの数を cnt_layer に数えるだけ。キー = a<<33 | b<<1 | ori（a<b、層の中の番号）"""
    n = h.size
    nL = anc.shape[1]
    cap = 1 << 12
    mem_n = np.empty(cap, np.int64)
    mem_s = np.empty(cap, np.int64)
    dn = np.empty(dmax + 1, np.int64)
    dm = np.empty(dmax + 1, np.int64)
    an = np.empty(dmax + 1, np.int64)
    am = np.empty(dmax + 1, np.int64)
    pos = layer_base.copy()
    i = 0
    while i < n:
        j = i + 1
        while j < n and h[j] == h[i]:
            j += 1
        g = j - i
        if g >= 2:
            if g > cap:
                cap2 = cap
                while cap2 < g:
                    cap2 *= 2
                mem_n = np.empty(cap2, np.int64); mem_s = np.empty(cap2, np.int64); cap = cap2
            for t in range(g):
                mem_n[t] = node[i + t]
                st = strand[i + t]
                mem_s[t] = 3 if st == 2 else (1 << st)
            if g <= 64:
                _isort2(mem_n, mem_s, g)
            else:
                o = np.argsort(mem_n[:g], kind="mergesort")
                tn = mem_n[:g][o].copy(); ts = mem_s[:g][o].copy()
                mem_n[:g] = tn; mem_s[:g] = ts
            d = 0
            over = False
            for t in range(g):
                if d > 0 and mem_n[t] == dn[d - 1]:
                    dm[d - 1] |= mem_s[t]
                else:
                    if d == dmax:
                        over = True
                        d += 1
                        last = mem_n[t]
                        for u in range(t + 1, g):
                            if mem_n[u] != last:
                                d += 1; last = mem_n[u]
                        break
                    dn[d] = mem_n[t]; dm[d] = mem_s[t]; d += 1
            if fill and ps == 0:
                if d < dhist.size:
                    dhist[d] += 1
                else:
                    dhist[dhist.size - 1] += 1
            if (not over) and d >= 2:
                w = 1.0 / (d - 1.0)
                if fill and ps == 0:
                    sums[0] += d
                    sums[1] += d * (d - 1)
                    sums[2] += 1
                for L in range(nL):
                    for t in range(d):
                        an[t] = anc[dn[t], L]; am[t] = dm[t]
                    _isort2(an, am, d)
                    q = 0
                    for t in range(d):
                        if q > 0 and an[t] == an[q - 1]:
                            am[q - 1] |= am[t]
                        else:
                            an[q] = an[t]; am[q] = am[t]; q += 1
                    if q < 2:
                        continue
                    o0 = loff[L]
                    for x in range(q):
                        xa = np.float64(xs[o0 + an[x]]); ya = np.float64(ys[o0 + an[x]])
                        for y in range(x + 1, q):
                            dx = xa - np.float64(xs[o0 + an[y]]); dy = ya - np.float64(ys[o0 + an[y]])
                            far = dx * dx + dy * dy > r2[L]
                            if far and d > dmax_ev:
                                continue
                            if (not far) and ps == 1:
                                continue
                            sl = nL + L if far else L
                            om = 0
                            for s in range(2):
                                if (am[x] >> s) & 1:
                                    for t2 in range(2):
                                        if (am[y] >> t2) & 1:
                                            om |= 1 << (s ^ t2)
                            for o2 in range(2):
                                if (om >> o2) & 1:
                                    if far:
                                        key = (np.uint64(an[x]) << np.uint64(33)) | (np.uint64(an[y]) << np.uint64(1)) | np.uint64(o2)
                                        skw = skmask + np.uint64(1)
                                        if ps == 0:
                                            if fill:
                                                for row in range(2):
                                                    ix = row * np.int64(skw) + _sk_idx(key, L, row, skmask)
                                                    if sk[ix] < 65535:
                                                        sk[ix] += 1
                                            continue
                                        c0 = sk[_sk_idx(key, L, 0, skmask)]; c1 = sk[np.int64(skw) + _sk_idx(key, L, 1, skmask)]
                                        if min(c0, c1) < ev_min:
                                            continue
                                    if fill:
                                        b0 = pos[sl]
                                        out_keys[b0] = (np.uint64(an[x]) << np.uint64(33)) | (np.uint64(an[y]) << np.uint64(1)) | np.uint64(o2)
                                        out_w[b0] = w
                                        pos[sl] = b0 + 1
                                    else:
                                        cnt_layer[sl] += 1
        i = j
    return pos


@nb.njit(cache=False)
def _reduce_sorted(keys, w, cnt_in):
    n = keys.size
    uk = np.empty(n, np.uint64); uw = np.empty(n, np.float64); um = np.empty(n, np.int64)
    q = -1
    use_cnt = cnt_in.size == n
    for i in range(n):
        c = cnt_in[i] if use_cnt else 1
        if q >= 0 and keys[i] == uk[q]:
            uw[q] += w[i]; um[q] += c
        else:
            q += 1; uk[q] = keys[i]; uw[q] = w[i]; um[q] = c
    return uk[:q + 1].copy(), uw[:q + 1].copy(), um[:q + 1].copy()


def sort_reduce(keys, w, cnt=None):
    """安定に並べて同じキーを足す（最初の値から順に。homol_core の reduce_sorted と同じ）"""
    o = np.argsort(keys, kind="stable")
    k2 = keys[o]; w2 = w[o]
    c2 = cnt[o] if cnt is not None else np.empty(0, np.int64)
    del o
    return _reduce_sorted(k2, w2, c2)


def pairs_py(seq, kb_off0, kb_off1, anc, xs, ys, loff, r2, k, dmax, pbits, chunk_windows, dmax_ev=0, ev_min=10, sk_bits=24):
    """homol_core.pairs と同じ処理・同じ出力（1 スレッド）"""
    nL = anc.shape[1]; nS = 2 * nL   # 区分: 0..nL-1 近い対、nL..2nL-1 遠い対（証拠）
    P = 1 << pbits; shift = 64 - pbits
    cnt_parts = np.zeros(P, np.int64)
    tp = time.perf_counter()
    _scan(seq, kb_off0, kb_off1, k, shift, 0, True, cnt_parts, np.empty(0, np.uint64), np.empty(0, np.int32), np.empty(0, np.uint8))
    tp = lap("A0 窓を数える", tp)
    dhist = np.zeros(4097, np.int64); sums = np.zeros(3, np.float64); raw = np.zeros(nS, np.int64)
    glob = [(np.empty(0, np.uint64), np.empty(0), np.empty(0, np.int64)) for _ in range(nS)]
    npass = 2 if dmax_ev >= 2 else 1
    skmask = np.uint64((1 << sk_bits) - 1)
    sk = np.zeros(2 << sk_bits if npass == 2 else 1, np.uint16)
    for ps, pp in [(ps_, pp_) for ps_ in range(npass) for pp_ in range(P)]:
        t1 = time.time()
        n_p = int(cnt_parts[pp])
        tp = time.perf_counter()
        hh = np.empty(n_p, np.uint64); nn = np.empty(n_p, np.int32); ss = np.empty(n_p, np.uint8)
        got = _scan(seq, kb_off0, kb_off1, k, shift, pp, False, cnt_parts, hh, nn, ss)
        assert got == n_p
        tp = lap("A1 列挙", tp)
        o = np.argsort(hh, kind="stable")
        hh = hh[o]; nn = nn[o]; ss = ss[o]
        del o
        tp = lap("A2 窓の並べ替え", tp)
        cuts = [0]
        while cuts[-1] < n_p:
            c = min(n_p, cuts[-1] + chunk_windows)
            while c < n_p and hh[c] == hh[c - 1]:
                c += 1
            cuts.append(c)
        per = [[] for _ in range(nS)]
        tot = 0
        for ci in range(len(cuts) - 1):
            h_ = hh[cuts[ci]:cuts[ci + 1]]; n_ = nn[cuts[ci]:cuts[ci + 1]]; s_ = ss[cuts[ci]:cuts[ci + 1]]
            cnt_layer = np.zeros(nS, np.int64)
            _groups(h_, n_, s_, anc, xs, ys, loff, r2, dmax, dmax_ev, False, cnt_layer, np.empty(0, np.uint64), np.empty(0),
                    np.zeros(nS, np.int64), dhist, sums, ps, sk, skmask, ev_min)
            base = np.concatenate([[0], np.cumsum(cnt_layer)[:-1]]).astype(np.int64)
            keys = np.empty(int(cnt_layer.sum()), np.uint64); ww = np.empty(int(cnt_layer.sum()))
            _groups(h_, n_, s_, anc, xs, ys, loff, r2, dmax, dmax_ev, True, cnt_layer, keys, ww, base, dhist, sums, ps, sk, skmask, ev_min)
            raw += cnt_layer; tot += int(cnt_layer.sum())
            for t in range(nS):
                s0 = base[t]; s1 = s0 + cnt_layer[t]
                if s1 > s0:
                    per[t].append(sort_reduce(keys[s0:s1], ww[s0:s1]))
            del keys, ww
        tp = lap("A3 塊（対を作って畳む）", tp)
        for t in range(nS):
            if per[t]:
                K = np.concatenate([p[0] for p in per[t]]); W = np.concatenate([p[1] for p in per[t]]); M = np.concatenate([p[2] for p in per[t]])
                part = sort_reduce(K, W, M)
                g = glob[t]
                glob[t] = sort_reduce(np.concatenate([g[0], part[0]]), np.concatenate([g[1], part[1]]), np.concatenate([g[2], part[2]]))
        tp = lap("A4 分割を全体へ併せる", tp)
        del hh, nn, ss
        log(f"{'証拠 ' if ps else ''}分割 {pp + 1}/{P}: 窓 {n_p:,} 塊 {len(cuts) - 1} 対 {tot:,} 全体 {sum(g[0].size for g in glob):,}  {time.time() - t1:.1f}s rss={rss_gb():.1f}G")
    return dict(keys=[g[0] for g in glob], w=[g[1] for g in glob], m=[g[2] for g in glob], raw=raw, dhist=dhist, sums=sums)


# ---------------------------------------------------------------- 統計

def pois_logsf(m, lam):
    """log P(X >= m), X ~ Poisson(lam)（実数の m も可。m <= lam なら 0）。ベクトル"""
    from scipy.special import gammainc, gammaln
    m = np.asarray(m, np.float64); lam = np.maximum(np.asarray(lam, np.float64), 1e-300)
    out = np.zeros_like(m)
    big = m > lam
    v = gammainc(np.maximum(m[big], 1e-12), lam[big])
    ok = v > 1e-280
    res = np.empty(v.size)
    res[ok] = np.log(v[ok])
    mm = m[big][~ok]; ll = lam[big][~ok]
    res[~ok] = mm * np.log(ll) - ll - gammaln(mm + 1) - np.log1p(-ll / (mm + 1))
    out[big] = res
    return out


# ---------------------------------------------------------------- 木と座標

def load_tree(ncol_path):
    nc = ncolmod.Ncol(ncol_path)
    layers = nc.hdr["layers"]
    li = nc.get("layer_index"); nm = nc.get("node_name"); pn = nc.get("parent_name")
    nL = len(layers)
    names = []; parent_idx = [None] * nL
    for (L, r0, n) in layers:
        names.append(nm[r0 - 1:r0 - 1 + n].copy())
        assert np.all(li[r0 - 1:r0 - 1 + n] == L)
    for t in range(1, nL):
        L, r0, n = layers[t]
        par = pn[r0 - 1:r0 - 1 + n]
        up = names[t - 1]
        o = np.argsort(up)
        pos = np.minimum(np.searchsorted(up[o], par), up.size - 1)
        ok = up[o][pos] == par
        if not ok.all():
            raise SystemExit(f"層 {L} の {int((~ok).sum())} 行の親が層 {layers[t - 1][0]} に無い")
        parent_idx[t] = o[pos].astype(np.int32)
    del li, nm, pn
    return nc, layers, names, parent_idx


def load_xy(nc, layers):
    X = []; Y = []
    for col, dst in (("xCoord", X), ("yCoord", Y)):
        v = nc.get(col)
        for (_, r0, n) in layers:
            dst.append(v[r0 - 1:r0 - 1 + n].astype(np.float32))
        del v
    return X, Y


def spacing(x, y, nsamp=2_000_000, seed=0):
    """層の典型的な間隔: 最近傍の距離の中央値。大きい層は無作為に抜いて測り、密度の比 sqrt(nsamp/n) で戻す"""
    from scipy.spatial import cKDTree
    ok = np.isfinite(x) & np.isfinite(y)
    idx = np.nonzero(ok)[0]
    if idx.size < 2:
        return 0.0
    f = 1.0
    if idx.size > nsamp:
        idx = np.random.default_rng(seed).choice(idx, nsamp, replace=False)
        f = math.sqrt(nsamp / ok.sum())
    P = np.column_stack([x[idx], y[idx]]).astype(np.float64)
    d, _ = cKDTree(P).query(P, k=2)
    return float(np.median(d[:, 1]) * f)


def name_str(v):
    v = int(v); kind = v >> 40; num = v & ((1 << 40) - 1)
    return ("n", "G", "S")[kind] + str(num)


def part1by1(v):
    v = v.astype(np.uint64) & np.uint64(0xffffffff)
    for sh, mk in ((16, 0x0000FFFF0000FFFF), (8, 0x00FF00FF00FF00FF), (4, 0x0F0F0F0F0F0F0F0F),
                   (2, 0x3333333333333333), (1, 0x5555555555555555)):
        v = (v | (v << np.uint64(sh))) & np.uint64(mk)
    return v


def mkey_of(x, y, g):
    """.tiled と同じ格子 g の Morton キー（tile_index.py と同じ式）"""
    tw = 1.0 / (1 << g); lim = (1 << g) - 1
    tx = np.clip((x.astype(np.float64) / tw).astype(np.int64), 0, lim); ty = np.clip((y.astype(np.float64) / tw).astype(np.int64), 0, lim)
    return (part1by1(tx) | (part1by1(ty) << np.uint64(1))).astype(np.int64)


def reduce_max(keys, best, up, fr):
    """並んだキーごとに best の最大（同点は最初のもの）とその best_up、frac の最大"""
    n = keys.size
    if n == 0:
        return keys, best, up, fr
    st = np.concatenate([[0], np.flatnonzero(keys[1:] != keys[:-1]) + 1])
    gb = np.maximum.reduceat(best, st)
    gid = np.repeat(np.arange(st.size), np.diff(np.concatenate([st, [n]])))
    idx = np.where(best == gb[gid], np.arange(n), n)
    first = np.minimum.reduceat(idx, st)
    return keys[st], gb, up[first], np.maximum.reduceat(fr, st)


def core_or_none(force_py):
    """homol_core を返す。無ければ None（イメージの中 AMIPA_REQUIRE_CORES=1 では止める）"""
    if force_py:
        return None
    try:
        import homol_core
        return homol_core
    except ImportError:
        if os.environ.get("AMIPA_REQUIRE_CORES") == "1":
            raise SystemExit("homol_core（Rust）が入っていない。イメージを作り直すこと（AMIPA_REQUIRE_CORES=1 のため Python の経路には戻らない）")
        return None


# ---------------------------------------------------------------- 本体

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--db", required=True)
    ap.add_argument("--distill"); ap.add_argument("--ncol"); ap.add_argument("--tiled"); ap.add_argument("--out")
    ap.add_argument("--k", default="auto")
    ap.add_argument("--kmin", type=int, default=11); ap.add_argument("--kmax", type=int, default=31)
    ap.add_argument("--dmax", type=int, default=32)
    ap.add_argument("--min-kmers", type=int, default=4)
    ap.add_argument("--min-score", type=float, default=10.0)
    ap.add_argument("--best-factor", type=float, default=10.0,
                    help="自分の score が min_score に届かない対は、下の層の best が best_factor × min_score 以上なら残す")
    ap.add_argument("--evidence-dmax", type=int, default=0,
                    help="（既定 0 = 使わない）2 以上にすると、R_L より遠い対も頻度 d がこれ以下の k-mer から数えて上の層へ best を運ぶ（出力はしない。"
                         "別の染色体どうしなど遠い相同を上の層で拾うための試験的な処理。1 周余分に回り、count-min に 4 GB まで使う）")
    ap.add_argument("--evidence-min-kmers", type=int, default=10,
                    help="遠い対（証拠）は共有 k-mer がこれ以上のものだけ数える（count-min の概算で 2 周目に絞る）")
    ap.add_argument("--rmult", type=float, default=300.0, help="層の距離の上限 R_L = rmult × 層の間隔（最近傍距離の中央値）")
    ap.add_argument("--threads", type=int, default=int(os.environ.get("NSLOTS", "0") or 0) or (os.cpu_count() or 1))
    ap.add_argument("--part-windows", type=float, default=1.5e8, help="1 回の分割で扱う窓の数の目安（結果は変わらない量ではない: 和の順が変わる）")
    ap.add_argument("--chunk-windows", type=int, default=10_000_000)
    ap.add_argument("--py", action="store_true", help="Rust core があっても Python（numba）で作る（参照実装。出力は同じ）")
    ap.add_argument("--k-only", action="store_true")
    a = ap.parse_args()

    db = a.db
    dist = a.distill or db + ".distill"
    ncp = a.ncol or db + ".ncol"
    tiledp = a.tiled or db + ".tiled"
    out = a.out or db + ".homol"
    core = core_or_none(a.py)
    log(f"db={db} out={out} 実装={'Rust（homol_core）' if core else 'Python（numba）'} threads={a.threads}")

    s_id = np.load(os.path.join(dist, "s_id.npy")).astype(np.int64)
    s_off = np.load(os.path.join(dist, "s_seq_off.npy")).astype(np.int64)
    lens = np.diff(s_off)
    N = s_id.size; G = int(lens.sum())
    kauto, ktab = choose_k(lens, a.kmin, a.kmax)
    k = kauto if a.k == "auto" else int(a.k)
    for (kk, f, r, sc, U) in ktab:
        if abs(kk - k) <= 2:
            log(f"  k={kk:2d} f={f:.4f} r={r:.3g} f·exp(-r)={sc:.4f}{'  <- 自動' if kk == kauto else ''}{'  <- 使う' if kk == k else ''}")
    if a.k_only:
        return
    if not (11 <= k <= 31):
        raise SystemExit("k は 11..31")
    if not os.path.exists(tiledp):
        raise SystemExit(f"{tiledp} が無い（homol は tiled の後に作る）")
    tc = sqlite3.connect(f"file:{tiledp}?mode=ro", uri=True)
    gL = json.loads(tc.execute("SELECT value FROM meta WHERE key='g_L'").fetchone()[0]); tc.close()

    tp = time.perf_counter()
    nc, layers, names, parent_idx = load_tree(ncp)
    nL = len(layers)
    if len(gL) < max(l[0] for l in layers) + 1:
        raise SystemExit(f".tiled の g_L（{len(gL)} 層）が木の層（{nL}）と合わない")
    id_map = np.load(os.path.join(dist, "id_map.npy")).astype(np.int64)
    leaf_names = names[-1]
    lo = np.argsort(leaf_names)
    orig_of_file = id_map[s_id - 1]
    p = np.minimum(np.searchsorted(leaf_names[lo], orig_of_file), leaf_names.size - 1)
    if not (leaf_names[lo][p] == orig_of_file).all():
        raise SystemExit("distill の葉が ncol の最下層に無い")
    leafidx_of_file = lo[p].astype(np.int32)
    del lo, p, orig_of_file, id_map
    kb = np.nonzero(lens >= k)[0]
    kb_off0 = s_off[kb].copy(); kb_off1 = s_off[kb + 1].copy()
    anc = np.empty((kb.size, nL), np.int32)
    cur = leafidx_of_file[kb]
    anc[:, nL - 1] = cur
    for t in range(nL - 1, 0, -1):
        cur = parent_idx[t][cur]
        anc[:, t - 1] = cur
    Uleaf = np.zeros(leaf_names.size, np.int64)
    Uleaf[leafidx_of_file[kb]] = (kb_off1 - kb_off0) - (k - 1)
    W_total = int(Uleaf.sum())
    X, Y = load_xy(nc, layers)
    sp = np.array([spacing(X[t], Y[t]) for t in range(nL)])
    rmax = a.rmult * sp
    r2 = (rmax * rmax).astype(np.float64)
    loff = np.concatenate([[0], np.cumsum([x.size for x in X])]).astype(np.int64)
    xs = np.concatenate(X); ys = np.concatenate(Y)
    tp = lap("0 木・座標・間隔", tp)
    seq = np.fromfile(os.path.join(dist, "s_seq.bin"), dtype=np.uint8)
    tp = lap("0 配列を読む", tp)
    log(f"葉 {N:,}（k 以上 {kb.size:,}）塩基 {G:,} 層 {nL}  rss={rss_gb():.1f}G")
    pbits = 0
    while (W_total / (1 << pbits)) > a.part_windows:
        pbits += 1

    # 遠い対（証拠）の数の概算の大きさ: 窓の数の半分を 2 の冪に（2^20..2^30）。2 行 × 2 バイト
    sk_bits = int(min(30, max(20, math.ceil(math.log2(max(2, W_total / 2))))))
    # 段 A: 対を作って集める
    if core is not None:
        r = core.pairs(seq, kb_off0, kb_off1, anc, xs, ys, loff, r2, k, a.dmax, pbits, int(a.chunk_windows), threads=max(1, a.threads),
                       dmax_ev=int(a.evidence_dmax), ev_min=int(a.evidence_min_kmers), sk_bits=sk_bits)
        for nm_, v in r["timing"]:
            PROF["A " + nm_] = v
        for (pp, n_p, nch, tot, gsz, sec) in r["parts"]:
            log(f"分割 {pp + 1}/{1 << pbits}: 窓 {n_p:,} 塊 {nch} 対 {tot:,} 全体 {gsz:,}  {sec:.1f}s")
        tp = time.perf_counter()
    else:
        r = pairs_py(seq, kb_off0, kb_off1, anc, xs, ys, loff, r2, k, a.dmax, pbits, int(a.chunk_windows),
                     dmax_ev=int(a.evidence_dmax), ev_min=int(a.evidence_min_kmers), sk_bits=sk_bits)
        tp = time.perf_counter()
    del seq, anc
    keys_L, w_L, m_L = list(r["keys"]), list(r["w"]), list(r["m"])   # 0..nL-1 近い対、nL..2nL-1 遠い対（証拠）
    dhist = np.asarray(r["dhist"]); S1, S2, n_used = [float(v) for v in r["sums"]]
    raw = np.asarray(r["raw"])
    dd = np.arange(dhist.size); sel = (dd >= 2) & (dd <= a.dmax)
    cdisp = float((dhist[sel] * dd[sel] / (dd[sel] - 1)).sum()) / S1 if S1 > 0 else 1.0
    U = float(W_total)
    log(f"使った k-mer {int(n_used):,}、Σd={S1:,.0f} c={cdisp:.3f}  rss={rss_gb():.1f}G")

    # 段 B: 層ごとに仕上げる（細かい層から）
    tmpo = out + ".tmp"
    if os.path.exists(tmpo):
        os.remove(tmpo)
    con = sqlite3.connect(tmpo)
    con.execute("PRAGMA journal_mode=OFF"); con.execute("PRAGMA synchronous=OFF"); con.execute("PRAGMA page_size=8192")
    con.executescript("""
CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT);
CREATE TABLE kstats(k INTEGER, f REAL, r REAL, score REAL, windows INTEGER);
CREATE TABLE dstats(d INTEGER, n INTEGER);
CREATE TABLE layers(layer INTEGER PRIMARY KEY, n_nodes INTEGER, spacing REAL, r_max REAL, g INTEGER, pairs_raw INTEGER,
  pairs_near INTEGER, pairs_min INTEGER, links INTEGER, deg_p50 INTEGER, deg_p99 INTEGER, deg_max INTEGER,
  pairs_raw_far INTEGER, pairs_far INTEGER);
CREATE TABLE links_t(layer INTEGER, mkey INTEGER, lid INTEGER, side INTEGER, id INTEGER, oid INTEGER,
  x REAL, y REAL, ox REAL, oy REAL, name TEXT, oname TEXT, ori INTEGER, best REAL, best_up INTEGER, score REAL,
  m INTEGER, frac REAL, dist REAL, PRIMARY KEY(layer, mkey, lid, side)) WITHOUT ROWID;
CREATE VIEW links AS SELECT layer, lid, id AS a_id, oid AS b_id, name AS a_name, oname AS b_name, ori, best, best_up, score, m, frac, dist
  FROM links_t WHERE side = 0;
""")
    con.executemany("INSERT INTO kstats VALUES (?,?,?,?,?)", [(int(x[0]), x[1], x[2], x[3], int(x[4])) for x in ktab])
    con.executemany("INSERT INTO dstats VALUES (?,?)", [(int(d), int(dhist[d])) for d in np.nonzero(dhist)[0]])
    Ucur = Uleaf.astype(np.float64)
    prop = None
    lid0 = 0
    tot = 0
    for t in range(nL - 1, -1, -1):
        L, r0, nN = layers[t]
        t1 = time.time()
        if t < nL - 1:
            Ucur = np.bincount(parent_idx[t + 1], weights=Ucur, minlength=nN)
        def stats(KK, WW, MM):
            AA = (KK >> np.uint64(33)).astype(np.int64); BB = ((KK >> np.uint64(1)) & np.uint64((1 << 32) - 1)).astype(np.int64)
            ee = Ucur[AA] * Ucur[BB] / (U * U) * S1
            sc = -pois_logsf(WW / cdisp, ee / cdisp) / math.log(10)
            fr = MM / np.maximum(1.0, np.minimum(Ucur[AA], Ucur[BB]))
            ok_ = MM >= a.min_kmers
            bb = np.where(ok_, sc, 0.0); bu = np.zeros(KK.size, np.int16); fb = np.where(ok_, fr, 0.0)
            if prop is not None and prop[0].size and KK.size:
                pk, pb, pu, pf = prop
                j = np.minimum(np.searchsorted(KK, pk), KK.size - 1); okj = KK[j] == pk
                j, pb, pu, pf = j[okj], pb[okj], pu[okj], pf[okj]
                up = pb > bb[j]
                bb[j[up]] = pb[up]; bu[j[up]] = pu[up] + 1
                fb[j] = np.maximum(fb[j], pf)
            return AA, BB, (KK & np.uint64(1)).astype(np.int8), ee, sc, fr, ok_, bb, bu, fb
        K = keys_L[t]; Wt = w_L[t]; Mt = m_L[t]
        K2 = keys_L[nL + t]; W2 = w_L[nL + t]; M2 = m_L[nL + t]
        keys_L[t] = w_L[t] = m_L[t] = keys_L[nL + t] = w_L[nL + t] = m_L[nL + t] = None
        n_near = int(K.size); n_far = int(K2.size)
        A, B, O, ew, score, frac, okm, best, best_up, fbest = stats(K, Wt, Mt)
        A2, B2, O2, _, _, _, _, best2, bup2, fb2 = stats(K2, W2, M2)
        if t > 0 and (K.size or K2.size):
            pi = parent_idx[t]
            AA = np.concatenate([A, A2]); BB = np.concatenate([B, B2]); OO = np.concatenate([O, O2])
            pa = pi[AA].astype(np.int64); pb_ = pi[BB].astype(np.int64)
            ne = pa != pb_
            lo_ = np.minimum(pa[ne], pb_[ne]); hi_ = np.maximum(pa[ne], pb_[ne])
            pkey = (lo_.astype(np.uint64) << np.uint64(33)) | (hi_.astype(np.uint64) << np.uint64(1)) | OO[ne].astype(np.uint64)
            o = np.argsort(pkey, kind="stable")
            prop = reduce_max(pkey[o], np.concatenate([best, best2])[ne][o], np.concatenate([best_up, bup2])[ne][o],
                              np.concatenate([fbest, fb2])[ne][o])
            del pa, pb_, ne, lo_, hi_, pkey, o, AA, BB, OO
        else:
            prop = None
        del K2, W2, M2, A2, B2, O2, best2, bup2, fb2
        keep = okm & ((score >= a.min_score) | (best >= a.best_factor * a.min_score))
        sel = np.nonzero(keep)[0]
        x = X[t]; y = Y[t]
        As, Bs = A[sel], B[sel]
        dist_full = np.zeros(K.size)
        dist_full[sel] = np.hypot(x[As].astype(np.float64) - x[Bs], y[As].astype(np.float64) - y[Bs])
        deg = np.bincount(np.concatenate([As, Bs]), minlength=nN) if sel.size else np.zeros(1, np.int64)
        degn = deg[deg > 0]
        dstat = (int(np.percentile(degn, 50)), int(np.percentile(degn, 99)), int(degn.max())) if degn.size else (0, 0, 0)
        g = int(gL[L])
        mk_a = mkey_of(x[As], y[As], g); mk_b = mkey_of(x[Bs], y[Bs], g)
        nm = names[t]
        ns = sel.size
        lids = np.arange(lid0, lid0 + ns, dtype=np.int64); lid0 += ns
        # 両端の行をまとめて (mkey, lid, side) の順に並べて書く（WITHOUT ROWID の主キーの順に入れる）
        side = np.concatenate([np.zeros(ns, np.int64), np.ones(ns, np.int64)])
        mk = np.concatenate([mk_a, mk_b]); lid2 = np.concatenate([lids, lids])
        me = np.concatenate([As, Bs]); ot = np.concatenate([Bs, As])
        o = np.lexsort((side, lid2, mk))
        side, mk, lid2, me, ot = side[o], mk[o], lid2[o], me[o], ot[o]
        src = np.concatenate([sel, sel])[o]
        nmstr = {}
        for v in np.unique(np.concatenate([As, Bs])) if ns else []:
            nmstr[int(v)] = name_str(nm[v])
        CH = 1_000_000
        for c0 in range(0, side.size, CH):
            c1 = min(side.size, c0 + CH)
            mm_, oo_, ss_ = me[c0:c1], ot[c0:c1], src[c0:c1]
            cols = [np.full(c1 - c0, L).tolist(), mk[c0:c1].tolist(), lid2[c0:c1].tolist(), side[c0:c1].tolist(),
                    (mm_ + r0).tolist(), (oo_ + r0).tolist(),
                    x[mm_].astype(np.float64).tolist(), y[mm_].astype(np.float64).tolist(),
                    x[oo_].astype(np.float64).tolist(), y[oo_].astype(np.float64).tolist(),
                    [nmstr[int(v)] for v in mm_], [nmstr[int(v)] for v in oo_],
                    O[ss_].tolist(), best[ss_].tolist(), best_up[ss_].tolist(), score[ss_].tolist(), Mt[ss_].tolist(),
                    fbest[ss_].tolist(), dist_full[ss_].tolist()]
            con.executemany("INSERT INTO links_t VALUES (" + ",".join("?" * 19) + ")", zip(*cols))
        con.execute("INSERT INTO layers VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                    (L, nN, float(sp[t]), float(rmax[t]), g, int(raw[t]), n_near, int(okm.sum()), int(sel.size), *dstat,
                     int(raw[nL + t]), n_far))
        tot += sel.size
        log(f"層 {L:2d}: ノード {nN:,} 間隔 {sp[t]:.3g} R {rmax[t]:.3g} 対 {raw[t]:,}→近い異なる {n_near:,} m>={a.min_kmers} {int(okm.sum()):,} "
            f"遠い証拠 {n_far:,} 残す {sel.size:,} 次数 p50/p99/max {dstat}  {time.time() - t1:.1f}s rss={rss_gb():.1f}G")
        del K, Wt, Mt, A, B, O, ew, score, frac, best, best_up, fbest, dist_full
    tp = lap("B 層ごとの仕上げ", tp)
    meta = dict(format=FORMAT, k=k, k_auto=kauto, dmax=a.dmax, min_kmers=a.min_kmers, min_score=a.min_score,
                best_factor=a.best_factor, rmult=a.rmult, evidence_dmax=a.evidence_dmax, evidence_min_kmers=a.evidence_min_kmers, sketch_bits=sk_bits, leaves=N, bp=G, windows=W_total, kmers_used=int(n_used),
                S1=S1, S2=S2, cdisp=cdisp, layers=[[int(v) for v in l] for l in layers], links=int(tot),
                impl="rust" if core is not None else "python", part_windows=a.part_windows, chunk_windows=a.chunk_windows,
                tiled_size=os.path.getsize(tiledp), seconds=round(time.time() - T0, 1))
    con.executemany("INSERT INTO meta VALUES (?,?)", [(kk, json.dumps(v)) for kk, v in meta.items()])
    con.commit(); con.close()
    os.replace(tmpo, out)
    lap("B SQLite を閉じる", tp)
    log("計時: " + "  ".join(f"{k_} {v:.1f}s" for k_, v in PROF.items()))
    log(f"完了: {tot:,} 本 -> {out}（{os.path.getsize(out) / 2**20:.1f} MiB） rss={rss_gb():.1f}G")


if __name__ == "__main__":
    main()
