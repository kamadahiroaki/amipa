#!/usr/bin/env python3
"""グラフだけから相同な領域の組を探す（試作。2026-11-26）。

入力はグラフそのものだけ: 葉（元のセグメント）の塩基配列（<db>.distill の s_seq）、辺（l_a・l_b）、
LOD の木（<db>.ncol の layer_index・node_name・parent_name）。注釈・パス（通過）は使わない。
したがってパスの無いグラフでも動き、手間は株の数でなく、ノードの塩基の総量で決まる。

方法:
  1. k の自動選択（choose_k）。k ごとに
       f(k) = 長さ k 以上の葉が持つ塩基の割合（k-mer を取れる塩基の割合）
       r(k) = 2 U(k) / 4^k（ある k-mer が、グラフの他の U(k) 個の窓のどこかに偶然現れる期待回数。U(k) は窓の総数）
     を求め、f(k)·exp(-r(k))（＝偶然の一致を持たない k-mer で覆われる塩基の割合）を最大にする k を 11..31 から選ぶ。
  2. k-mer は 1 つの葉の中だけで取る（葉の境界をまたがない）。正準形（正逆の小さい方）と、葉の中の向き（正 / 逆相補）を持つ。
  3. 頻度 d = その k-mer を含む異なる葉の数（パスの通過回数ではない）。2 <= d <= dmax の k-mer だけを使い、
     重み w = 1/(d-1)（d 個の葉の対に配ると、1 つの葉が 1 つの k-mer から受け取る重みの合計がちょうど 1 になる）。
     d > dmax の k-mer（多コピーの反復）は捨てる。
  4. 層 L ごとに、葉を層 L の祖先（スーパーノード）に写し、k-mer ごとに異なる祖先の対へ 1 回だけ数える。
     対 (A, B, 向き) について m = 共有する異なる k-mer の数、W = 重みの和。向きは葉の中の向きが同じなら 0（正）、違えば 1（逆相補）。
  5. 偶然の期待値: 使った k-mer の d 個の出現が窓の総数 U に一様に散ると仮定すると、A と B の両方に現れる確率は
     ≈ d(d-1)·(U_A/U)(U_B/U)。よって E[m] = U_A U_B / U^2 · Σ d(d-1)、E[W] = U_A U_B / U^2 · Σ d。
     有意性は W に対する過分散補正つきのポアソン上側確率（c = Var/Mean = Σ w^2 d(d-1) / Σ w d(d-1) で割る）を -log10 にしたもの（score）。
  6. 除外: m < min_kmers、層 L で隣接（辺がある）か共通の隣接を持つ（2 ホップ以内）、
     LOD の木で lca_up <= nest_up 層上で同じ祖先に入る（同じバブル・入れ子）。
  7. スーパーノードごとに score の上位 topk 本を残す（A 側・B 側のどちらかで上位なら残す）。

出力: SQLite（既定 <db>.homol）
  links(layer, a, b, a_name, b_name, ori, score, nlp_m, w, m, ew, bp_est, lca_up, frac)
    a, b は層の中の行の番号（0 始まり、rowid = 層の最初の rowid + a）、a < b。a_name・b_name は ncol と同じ整数の名前。
    ori 0 = 同じ向き、1 = 逆相補。score = 重みの有意性（-log10 p）、nlp_m = 個数 m の有意性、ew = E[W]。
    bp_est = m（共有する k-mer の始点の数。長い共有区間では共有塩基数 - (k-1) に等しい。短い区間が多いと過小）。
    lca_up = 何層上で初めて同じ祖先に入るか（入らなければ -1）。
    frac = m / min(U_A, U_B)（小さい側の窓のうち相手と共有する k-mer の割合。大きさの違う層どうしで比べやすい）。
  meta(key, value)、kstats(k, f, r, score)、dstats(d, n)、layers(layer, n_nodes, n_pairs_raw, n_pairs_kept, ...)

使い方:
  python3 homol.py --db graph.db [--distill DIR] [--ncol FILE] [--out graph.db.homol] [--k auto|N]
                   [--dmax 64] [--topk 8] [--min-kmers 4] [--nest-up 1] [--tmp DIR] [--part-windows 150000000]
"""
import argparse
import json
import math
import os
import shutil
import sqlite3
import sys
import time

import numpy as np
import numba as nb

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ncol as ncolmod  # noqa: E402

T0 = time.time()


def log(*a):
    print(f"[homol {time.time() - T0:7.1f}s]", *a, file=sys.stderr, flush=True)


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
    """lens: 葉の長さ（int64）。表 [(k, f, r, score)] と選んだ k を返す"""
    G = float(lens.sum())
    srt = np.sort(lens)
    cs = np.concatenate([[0], np.cumsum(srt[::-1])])[::-1]  # cs[i] = Σ srt[i:]
    rows = []
    for k in range(kmin, kmax + 1):
        i = np.searchsorted(srt, k)  # srt[i:] >= k
        n_ge = srt.size - i
        bp_ge = float(cs[i])
        U = bp_ge - (k - 1) * n_ge
        f = bp_ge / G if G > 0 else 0.0
        r = 2.0 * U / 4.0 ** k
        rows.append((k, f, r, f * math.exp(-r), U))
    best = max(rows, key=lambda t: t[3])
    return best[0], rows


# ---------------------------------------------------------------- k-mer の列挙

@nb.njit(cache=False, inline="always")
def _mix(x):
    # splitmix64 の仕上げ（全単射）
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
    """長さ k 以上の葉（kb の順）の窓を列挙する。count_only なら分割ごとの数を cnt_parts へ。
    そうでなければ分割 part に入る窓だけを (h, node, strand) で書く。書いた数を返す"""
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
                    st = 2  # 回文: 両向き
                h = _mix(km)
                pp = np.int64(h >> np.uint64(shift)) if shift < 64 else np.int64(0)
                if count_only:
                    cnt_parts[pp] += 1
                elif pp == part:
                    out_h[n] = h; out_node[n] = c; out_str[n] = st
                    n += 1
    return n


# ---------------------------------------------------------------- k-mer の組 → 層ごとの対

@nb.njit(cache=False)
def _isort2(a, b, n):
    # a をキーに a, b を並べる（小さい n 用の挿入ソート）
    for i in range(1, n):
        ka = a[i]; kb = b[i]; j = i - 1
        while j >= 0 and a[j] > ka:
            a[j + 1] = a[j]; b[j + 1] = b[j]; j -= 1
        a[j + 1] = ka; b[j + 1] = kb


@nb.njit(cache=False)
def _isort1(a, n):
    for i in range(1, n):
        ka = a[i]; j = i - 1
        while j >= 0 and a[j] > ka:
            a[j + 1] = a[j]; j -= 1
        a[j + 1] = ka


@nb.njit(cache=False)
def _groups(h, node, strand, anc, dmax, fill, cnt_layer, out_keys, out_w, layer_base, dhist, sums):
    """h で並んだ窓を k-mer ごとにまとめ、異なる葉の数 d を数え、2<=d<=dmax なら層ごとに祖先の対を出す。
    fill=False なら層ごとの出力数を cnt_layer に数えるだけ。fill=True なら out_keys/out_w の layer_base[L] から書く。
    anc: [n_kb, nL] int32（層の中の番号）。キー = a<<33 | b<<1 | ori（a<b）"""
    n = h.size
    nL = anc.shape[1]
    cap = 1 << 12
    mem_n = np.empty(cap, np.int64)
    mem_s = np.empty(cap, np.int64)
    dn = np.empty(dmax + 1, np.int64)
    dm = np.empty(dmax + 1, np.int64)
    an = np.empty(dmax + 1, np.int64)
    am = np.empty(dmax + 1, np.int64)
    pk = np.empty(2 * (dmax + 1) * (dmax + 1), np.uint64)
    pos = layer_base.copy()
    i = 0
    while i < n:
        j = i + 1
        while j < n and h[j] == h[i]:
            j += 1
        g = j - i
        if g >= 2:
            # 異なる葉の数（向きの印は OR）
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
                o = np.argsort(mem_n[:g])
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
                        # 数え続ける（ヒストグラム用）
                        last = mem_n[t]
                        for u in range(t + 1, g):
                            if mem_n[u] != last:
                                d += 1; last = mem_n[u]
                        break
                    dn[d] = mem_n[t]; dm[d] = mem_s[t]; d += 1
            if fill:
                if d < dhist.size:
                    dhist[d] += 1
                else:
                    dhist[dhist.size - 1] += 1
            if (not over) and d >= 2:
                w = 1.0 / (d - 1)
                if fill:
                    sums[0] += d
                    sums[1] += d * (d - 1)
                    sums[2] += 1
                for L in range(nL):
                    # 祖先へ写して同じ祖先をまとめる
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
                    npk = 0
                    for x in range(q):
                        for y in range(x + 1, q):
                            om = 0
                            for s in range(2):
                                if (am[x] >> s) & 1:
                                    for t2 in range(2):
                                        if (am[y] >> t2) & 1:
                                            om |= 1 << (s ^ t2)
                            for o2 in range(2):
                                if (om >> o2) & 1:
                                    pk[npk] = (np.uint64(an[x]) << np.uint64(33)) | (np.uint64(an[y]) << np.uint64(1)) | np.uint64(o2)
                                    npk += 1
                    if fill:
                        b0 = pos[L]
                        for t in range(npk):
                            out_keys[b0 + t] = pk[t]; out_w[b0 + t] = w
                        pos[L] = b0 + npk
                    else:
                        cnt_layer[L] += npk
        i = j
    return pos


@nb.njit(cache=False)
def _reduce_sorted(keys, w, cnt_in):
    """並んだキーをまとめる。cnt_in が None 相当（size 0）なら 1 件ずつ数える"""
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
    o = np.argsort(keys, kind="stable")
    k2 = keys[o]; w2 = w[o]
    c2 = cnt[o] if cnt is not None else np.empty(0, np.int64)
    del o
    return _reduce_sorted(k2, w2, c2)


# ---------------------------------------------------------------- 統計

def pois_logsf(m, lam):
    """log P(X >= m), X ~ Poisson(lam)（実数の m も可。m <= lam なら 0 に寄せる）。ベクトル"""
    from scipy.special import gammainc, gammaln
    m = np.asarray(m, np.float64); lam = np.maximum(np.asarray(lam, np.float64), 1e-300)
    out = np.zeros_like(m)
    big = m > lam
    # P(X >= m) = 下側の正則化不完全ガンマ P(m, lam)
    v = gammainc(np.maximum(m[big], 1e-12), lam[big])
    ok = v > 1e-280
    res = np.empty(v.size)
    res[ok] = np.log(v[ok])
    # 裾: log pmf(m) + log(1/(1 - lam/(m+1)))
    mm = m[big][~ok]; ll = lam[big][~ok]
    res[~ok] = mm * np.log(ll) - ll - gammaln(mm + 1) - np.log1p(-ll / (mm + 1))
    out[big] = res
    return out


# ---------------------------------------------------------------- 木

def load_tree(ncol_path):
    nc = ncolmod.Ncol(ncol_path)
    layers = nc.hdr["layers"]  # [layer, first_rowid, n]
    li = nc.get("layer_index")
    nm = nc.get("node_name")
    pn = nc.get("parent_name")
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
        pos = np.searchsorted(up[o], par)
        pos = np.minimum(pos, up.size - 1)
        ok = up[o][pos] == par
        if not ok.all():
            raise SystemExit(f"層 {L} の {int((~ok).sum())} 行の親が層 {layers[t - 1][0]} に無い")
        parent_idx[t] = o[pos].astype(np.int32)
    del li, nm, pn
    return layers, names, parent_idx


# ---------------------------------------------------------------- 本体

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--db", required=True)
    ap.add_argument("--distill")
    ap.add_argument("--ncol")
    ap.add_argument("--out")
    ap.add_argument("--k", default="auto")
    ap.add_argument("--kmin", type=int, default=11)
    ap.add_argument("--kmax", type=int, default=31)
    ap.add_argument("--dmax", type=int, default=64)
    ap.add_argument("--topk", type=int, default=8)
    ap.add_argument("--min-kmers", type=int, default=4)
    ap.add_argument("--nest-up", type=int, default=1, help="この層数以内で同じ祖先に入る対を除く（1 = 同じ親）")
    ap.add_argument("--hop", type=int, default=2, help="層の中でこのホップ数以内の対を除く（1 = 隣接だけ、2 = 共通の隣接も）")
    ap.add_argument("--tmp", default=os.environ.get("TMPDIR", "/tmp"))
    ap.add_argument("--part-windows", type=float, default=1.5e8, help="1 回の分割で扱う窓の数の目安")
    ap.add_argument("--chunk-windows", type=float, default=1e7, help="対を作る塊の窓の数（メモリの目安）")
    ap.add_argument("--min-score", type=float, default=10.0, help="これより弱いリンクは書かない")
    ap.add_argument("--k-only", action="store_true", help="k の表だけ出して終わる")
    a = ap.parse_args()

    db = a.db
    dist = a.distill or db + ".distill"
    ncp = a.ncol or db + ".ncol"
    out = a.out or db + ".homol"
    tmp = os.path.join(a.tmp, f"homol.{os.getpid()}")
    os.makedirs(tmp, exist_ok=True)
    log(f"db={db} distill={dist} ncol={ncp} out={out} tmp={tmp}")

    # 1. 葉の長さ（ファイル順）と k
    s_id = np.load(os.path.join(dist, "s_id.npy")).astype(np.int64)
    s_off = np.load(os.path.join(dist, "s_seq_off.npy")).astype(np.int64)
    lens = np.diff(s_off)
    N = s_id.size
    G = int(lens.sum())
    kauto, ktab = choose_k(lens, a.kmin, a.kmax)
    k = kauto if a.k == "auto" else int(a.k)
    log(f"葉 {N:,}、塩基 {G:,}。k の表（f=k 以上の葉の塩基の割合、r=偶然の一致の期待回数、score=f·exp(-r)）:")
    for (kk, f, r, sc, U) in ktab:
        log(f"  k={kk:2d} f={f:.4f} r={r:.3g} score={sc:.4f}{'  <- auto' if kk == kauto else ''}{'  <- 使う' if kk == k else ''}")
    if a.k_only:
        return
    assert 11 <= k <= 31

    # 2. 木と祖先
    layers, names, parent_idx = load_tree(ncp)
    nL = len(layers)
    leaf_names = names[-1]
    id_map = np.load(os.path.join(dist, "id_map.npy")).astype(np.int64)  # dense -> 元 id
    # 葉の名前 = 元 id（種類 n = 0）
    lo = np.argsort(leaf_names)
    orig_of_file = id_map[s_id - 1]
    p = np.searchsorted(leaf_names[lo], orig_of_file)
    p = np.minimum(p, leaf_names.size - 1)
    okm = leaf_names[lo][p] == orig_of_file
    if not okm.all():
        raise SystemExit(f"distill の葉 {int((~okm).sum())} 個が ncol の最下層に無い")
    leafidx_of_file = lo[p].astype(np.int32)  # ファイル順の葉 -> 最下層の中の番号
    del lo, p, okm, orig_of_file
    log(f"木: {nL} 層 {[l[2] for l in layers]}  rss={rss_gb():.1f}G")

    # 長さ k 以上の葉（ファイル順）
    kb = np.nonzero(lens >= k)[0]
    kb_off0 = s_off[kb]; kb_off1 = s_off[kb + 1]
    n_kb = kb.size
    # anc[c, L]（層の番号は 0..nL-1 を列の順に）
    anc = np.empty((n_kb, nL), np.int32)
    cur = leafidx_of_file[kb]
    anc[:, nL - 1] = cur
    for t in range(nL - 1, 0, -1):
        cur = parent_idx[t][cur]
        anc[:, t - 1] = cur
    log(f"k 以上の葉 {n_kb:,}（{n_kb / N:.1%}）、anc {anc.nbytes / 2**30:.2f} GiB")

    # 窓の数（U）を葉ごとに: 最下層の番号で
    Uleaf = np.zeros(names[-1].size, np.int64)
    Uleaf[leafidx_of_file[kb]] = (kb_off1 - kb_off0) - (k - 1)

    seq = np.fromfile(os.path.join(dist, "s_seq.bin"), dtype=np.uint8)
    log(f"配列 {seq.size / 2**30:.2f} GiB を読んだ  rss={rss_gb():.1f}G")

    # 3. 分割の数を決めて窓を数える
    W_total = int(Uleaf.sum())
    pbits = 0
    while (W_total / (1 << pbits)) > a.part_windows:
        pbits += 1
    P = 1 << pbits
    shift = 64 - pbits
    cnt_parts = np.zeros(P, np.int64)
    dummy_h = np.empty(0, np.uint64); dummy_n = np.empty(0, np.int32); dummy_s = np.empty(0, np.uint8)
    _scan(seq, kb_off0, kb_off1, k, shift, 0, True, cnt_parts, dummy_h, dummy_n, dummy_s)
    log(f"窓 {cnt_parts.sum():,}（N を含む窓を除く）、分割 {P}（最大 {cnt_parts.max():,}）")

    dhist = np.zeros(4097, np.int64)
    sums = np.zeros(3, np.float64)  # Σd, Σd(d-1), 使った k-mer の数
    raw_per_layer = np.zeros(nL, np.int64)
    # 対は層ごとに A の範囲で R 個の桶へ追記する（仕上げは桶ごと＝メモリは桶 1 つ分）
    R = max(1, P)
    nNs = np.array([int(l[2]) for l in layers], np.int64)

    def bucket_path(t, r, what):
        return os.path.join(tmp, f"L{t:02d}.b{r:04d}.{what}")

    for pp in range(P):
        t1 = time.time()
        n_p = int(cnt_parts[pp])
        hh = np.empty(n_p, np.uint64); nn = np.empty(n_p, np.int32); ss = np.empty(n_p, np.uint8)
        got = _scan(seq, kb_off0, kb_off1, k, shift, pp, False, cnt_parts, hh, nn, ss)
        assert got == n_p
        o = np.argsort(hh)
        hh = hh[o]; nn = nn[o]; ss = ss[o]
        del o
        # k-mer の境界で塊に切る
        cuts = [0]
        step = int(a.chunk_windows)
        while cuts[-1] < n_p:
            c = min(n_p, cuts[-1] + step)
            while c < n_p and hh[c] == hh[c - 1]:
                c += 1
            cuts.append(c)
        tot_p = 0
        for ci in range(len(cuts) - 1):
            h_ = hh[cuts[ci]:cuts[ci + 1]]; n_ = nn[cuts[ci]:cuts[ci + 1]]; s_ = ss[cuts[ci]:cuts[ci + 1]]
            cnt_layer = np.zeros(nL, np.int64)
            base0 = np.zeros(nL, np.int64)
            _groups(h_, n_, s_, anc, a.dmax, False, cnt_layer, np.empty(0, np.uint64), np.empty(0, np.float64), base0, dhist, sums)
            base = np.concatenate([[0], np.cumsum(cnt_layer)[:-1]]).astype(np.int64)
            tot = int(cnt_layer.sum())
            keys = np.empty(tot, np.uint64); ww = np.empty(tot, np.float64)
            _groups(h_, n_, s_, anc, a.dmax, True, cnt_layer, keys, ww, base, dhist, sums)
            raw_per_layer += cnt_layer
            tot_p += tot
            for t in range(nL):
                s0 = base[t]; s1 = s0 + cnt_layer[t]
                if s1 <= s0:
                    continue
                uk, uw, um = sort_reduce(keys[s0:s1], ww[s0:s1])
                bA = ((uk >> np.uint64(33)).astype(np.int64) * R) // nNs[t]
                if R == 1:
                    groups = [(0, slice(None))]
                else:
                    ob = np.argsort(bA, kind="stable"); uk, uw, um, bA = uk[ob], uw[ob], um[ob], bA[ob]
                    st = np.searchsorted(bA, np.arange(R + 1))
                    groups = [(r, slice(st[r], st[r + 1])) for r in range(R) if st[r + 1] > st[r]]
                for r, sl in groups:
                    with open(bucket_path(t, r, "k"), "ab") as f:
                        uk[sl].tofile(f)
                    with open(bucket_path(t, r, "w"), "ab") as f:
                        uw[sl].astype(np.float32).tofile(f)
                    with open(bucket_path(t, r, "m"), "ab") as f:
                        um[sl].astype(np.int32).tofile(f)
            del keys, ww
        del hh, nn, ss
        log(f"分割 {pp + 1}/{P}: 窓 {n_p:,} 塊 {len(cuts) - 1} 対 {tot_p:,}  {time.time() - t1:.1f}s rss={rss_gb():.1f}G")
    del seq

    S1, S2, n_used = sums
    U = float(W_total)
    # c = Var/Mean for W:  Σ w^2 d(d-1) / Σ w d(d-1) = Σ d/(d-1) / Σ d
    dd = np.arange(dhist.size)
    sel = (dd >= 2) & (dd <= a.dmax)
    S_wd = float((dhist[sel] * dd[sel] / (dd[sel] - 1)).sum())
    cdisp = S_wd / S1 if S1 > 0 else 1.0
    log(f"使った k-mer {int(n_used):,}（2<=d<={a.dmax}）、Σd={S1:,.0f} Σd(d-1)={S2:,.0f} c={cdisp:.3f}")

    # 4. 層ごとに仕上げ
    if os.path.exists(out + ".tmp"):
        os.remove(out + ".tmp")
    con = sqlite3.connect(out + ".tmp")
    con.execute("PRAGMA journal_mode=OFF"); con.execute("PRAGMA synchronous=OFF")
    con.execute("CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT)")
    con.execute("CREATE TABLE kstats(k INTEGER, f REAL, r REAL, score REAL, windows INTEGER)")
    con.execute("CREATE TABLE dstats(d INTEGER, n INTEGER)")
    con.execute("CREATE TABLE layers(layer INTEGER, n_nodes INTEGER, pairs_raw INTEGER, pairs_distinct INTEGER, "
                "pairs_min INTEGER, pairs_adj INTEGER, pairs_nest INTEGER, pairs_kept INTEGER)")
    con.execute("CREATE TABLE links(layer INTEGER, a INTEGER, b INTEGER, a_name INTEGER, b_name INTEGER, ori INTEGER, "
                "score REAL, nlp_m REAL, w REAL, m INTEGER, ew REAL, bp_est INTEGER, lca_up INTEGER, frac REAL)")
    con.executemany("INSERT INTO kstats VALUES (?,?,?,?,?)", [(int(r[0]), r[1], r[2], r[3], int(r[4])) for r in ktab])
    nz = np.nonzero(dhist)[0]
    con.executemany("INSERT INTO dstats VALUES (?,?)", [(int(d), int(dhist[d])) for d in nz])

    # 層 L の祖先（全葉）: 葉の層から上へ
    l_a = np.load(os.path.join(dist, "l_a.npy")).astype(np.int64)
    l_b = np.load(os.path.join(dist, "l_b.npy")).astype(np.int64)
    # dense -> 最下層の番号
    leafidx_of_dense = np.empty(N + 1, np.int32); leafidx_of_dense[s_id] = leafidx_of_file
    ea = leafidx_of_dense[l_a]; eb = leafidx_of_dense[l_b]
    del l_a, l_b, leafidx_of_dense
    # 層ごとの「葉→祖先」は辺の端点についてだけ上へ辿る
    curA = ea.astype(np.int32); curB = eb.astype(np.int32)
    Ucur = Uleaf.astype(np.float64)
    tot_kept = 0
    for t in range(nL - 1, -1, -1):
        L = layers[t][0]; nN = int(layers[t][2])
        t1 = time.time()
        if t < nL - 1:
            pi = parent_idx[t + 1]
            curA = pi[curA]; curB = pi[curB]
            Ucur = np.bincount(pi, weights=Ucur, minlength=nN)
        # 2 ホップ用の CSR（層全体）
        e_s = np.minimum(curA, curB).astype(np.int64); e_t = np.maximum(curA, curB).astype(np.int64)
        ne = e_s != e_t
        ek = np.unique((e_s[ne] << 32) | e_t[ne])
        del e_s, e_t, ne
        s_ = np.concatenate([ek >> 32, ek & 0xFFFFFFFF]); d_ = np.concatenate([ek & 0xFFFFFFFF, ek >> 32])
        o = np.lexsort((d_, s_)); nbr = d_[o]; s_ = s_[o]
        ptr = np.concatenate([[0], np.cumsum(np.bincount(s_, minlength=nN))]).astype(np.int64)
        del s_, d_, o
        n_distinct = n_min = n_adj = n_nest = 0
        C = []
        for r in range(R):
            if not os.path.exists(bucket_path(t, r, "k")):
                continue
            K = np.fromfile(bucket_path(t, r, "k"), np.uint64)
            Wt = np.fromfile(bucket_path(t, r, "w"), np.float32).astype(np.float64)
            Mt = np.fromfile(bucket_path(t, r, "m"), np.int32).astype(np.int64)
            for what in "kwm":
                os.remove(bucket_path(t, r, what))
            K, Wt, Mt = sort_reduce(K, Wt, Mt)
            n_distinct += K.size
            keep = Mt >= a.min_kmers
            n_min += int(keep.sum())
            K, Wt, Mt = K[keep], Wt[keep], Mt[keep]
            A = (K >> np.uint64(33)).astype(np.int64); B = ((K >> np.uint64(1)) & np.uint64((1 << 32) - 1)).astype(np.int64)
            O = (K & np.uint64(1)).astype(np.int8)
            del K
            # 隣接・2 ホップ
            adj = np.isin((A << 32) | B, ek)
            if a.hop >= 2 and A.size:
                adj |= _share_nb(A, B, ptr, nbr)
            n_adj += int(adj.sum())
            A, B, O, Wt, Mt = A[~adj], B[~adj], O[~adj], Wt[~adj], Mt[~adj]
            # 入れ子（lca_up）
            lca = np.full(A.size, -1, np.int64)
            ca = A.astype(np.int32); cb = B.astype(np.int32)
            for u in range(1, t + 1):
                pi = parent_idx[t - u + 1]
                ca = pi[ca]; cb = pi[cb]
                hit = (lca < 0) & (ca == cb)
                lca[hit] = u
            nest = (lca >= 1) & (lca <= a.nest_up)
            n_nest += int(nest.sum())
            sel = ~nest
            A, B, O, Wt, Mt, lca = A[sel], B[sel], O[sel], Wt[sel], Mt[sel], lca[sel]
            # 期待値と有意性
            fac = Ucur[A] * Ucur[B] / (U * U)
            ew = fac * S1
            em = fac * S2
            score = -pois_logsf(Wt / cdisp, ew / cdisp) / math.log(10)
            nlp_m = -pois_logsf(Mt.astype(np.float64), em) / math.log(10)
            frac = Mt / np.maximum(1.0, np.minimum(Ucur[A], Ucur[B]))
            sel = score >= a.min_score
            C.append(tuple(x[sel] for x in (A, B, O, Wt, Mt, lca, score, nlp_m, ew, frac)))
        del ek, ptr, nbr
        if C:
            A, B, O, Wt, Mt, lca, score, nlp_m, ew, frac = (np.concatenate([c[i] for c in C]) for i in range(10))
        else:
            A = B = Mt = lca = np.empty(0, np.int64); O = np.empty(0, np.int8); Wt = score = nlp_m = ew = frac = np.empty(0)
        del C
        # スーパーノードごとの上位 topk
        keepk = _topk_mask(A, B, score, a.topk)
        A, B, O, Wt, Mt, lca, score, nlp_m, ew, frac = (x[keepk] for x in (A, B, O, Wt, Mt, lca, score, nlp_m, ew, frac))
        o = np.lexsort((B, A))
        A, B, O, Wt, Mt, lca, score, nlp_m, ew, frac = (x[o] for x in (A, B, O, Wt, Mt, lca, score, nlp_m, ew, frac))
        nm = names[t]
        rows = zip([L] * A.size, A.tolist(), B.tolist(), nm[A].tolist(), nm[B].tolist(), O.tolist(),
                   score.tolist(), nlp_m.tolist(), Wt.tolist(), Mt.tolist(), ew.tolist(), Mt.tolist(), lca.tolist(), frac.tolist())
        con.executemany("INSERT INTO links VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?)", rows)
        con.execute("INSERT INTO layers VALUES (?,?,?,?,?,?,?,?)",
                    (L, nN, int(raw_per_layer[t]), n_distinct, n_min, n_adj, n_nest, int(A.size)))
        tot_kept += A.size
        log(f"層 {L:2d}: ノード {nN:,} 対 raw {raw_per_layer[t]:,} 異なる {n_distinct:,} m>={a.min_kmers} {n_min:,} "
            f"隣接 {n_adj:,} 入れ子 {n_nest:,} 残す {A.size:,}  {time.time() - t1:.1f}s rss={rss_gb():.1f}G")
    meta = dict(k=k, k_auto=kauto, dmax=a.dmax, topk=a.topk, min_kmers=a.min_kmers, min_score=a.min_score, nest_up=a.nest_up, hop=a.hop,
                leaves=N, bp=G, windows=W_total, kmers_used=int(n_used), S1=S1, S2=S2, cdisp=cdisp,
                db=os.path.abspath(db), layers=[[int(x) for x in l] for l in layers], seconds=round(time.time() - T0, 1),
                version="homol-proto-2")
    con.executemany("INSERT INTO meta VALUES (?,?)", [(kk, json.dumps(v)) for kk, v in meta.items()])
    con.execute("CREATE INDEX links_a ON links(layer, a)")
    con.execute("CREATE INDEX links_b ON links(layer, b)")
    con.commit(); con.close()
    os.replace(out + ".tmp", out)
    shutil.rmtree(tmp, ignore_errors=True)
    log(f"完了: {tot_kept:,} 本 -> {out}（{os.path.getsize(out) / 2**20:.1f} MiB） rss={rss_gb():.1f}G")


@nb.njit(cache=False)
def _share_nb(A, B, ptr, nbr):
    out = np.zeros(A.size, np.bool_)
    for i in range(A.size):
        a = A[i]; b = B[i]
        p0 = ptr[a]; p1 = ptr[a + 1]; q0 = ptr[b]; q1 = ptr[b + 1]
        while p0 < p1 and q0 < q1:
            x = nbr[p0]; y = nbr[q0]
            if x == y:
                out[i] = True; break
            elif x < y:
                p0 += 1
            else:
                q0 += 1
    return out


def _topk_mask(A, B, score, K):
    n = A.size
    if n == 0:
        return np.zeros(0, bool)
    keep = np.zeros(n, bool)
    for X in (A, B):
        o = np.lexsort((-score, X))
        xs = X[o]
        start = np.r_[0, np.nonzero(xs[1:] != xs[:-1])[0] + 1]
        rank = np.arange(n) - np.repeat(start, np.diff(np.r_[start, n]))
        keep[o[rank < K]] = True
    return keep


if __name__ == "__main__":
    main()
