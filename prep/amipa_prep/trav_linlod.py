#!/usr/bin/env python3
"""Linear の広い窓の詳細度の段（ピラミッド）<db>.linlod（2026-11-26、linear-lod）。

viewer の広い窓の /api/trav/range は、窓の全行（ヒト v2 の全体表示で 42 万行）を読んで株 × 画素の列の要約をその場で作っていた
（viewer/backend/src/travSummary.ts、CPU 4〜5 秒）。ここで合意座標の bp（原子の bp を足し上げた軸。画面の横軸）を
幅 W0·2^L のビンに切った段 L = 0, 1, … を前計算し、viewer は窓の画素の幅に合う段の、窓に掛かるビンだけを読む。
読む量は「株の数 × 画面の列の数」に比例し、窓の行の数に依らない。

規則は travSummary.ts の summarize の写し（片方を直したらもう片方も直す）:
  - 行（通過）は錨の床 50（viewer の Min anchors の既定）で絞り、trim（反復でない重なり）を掛けた両端で測る
  - 段 L で幅が --det（既定 6）ビン以上の行・反復の連なり（rep の行とその直前の行）は「詳細の行」として 1 行ずつ持つ（表 det）。
    viewer は列 1 画素に 2〜4 ビンの段（W_L ≤ c/2 < 2·W_L）を選ぶので、画面で 1.5〜3 画素以上の行が詳細になる（今の要約は 3 画素以上）
  - 残りの細い行は株ごと・ビンごとに、塗りの濃さ（1−Π(1−ov)）・印（逆位・位置の定まらない片・転座・全株共通の置き違い・コピー・反復）・
    詳細の片の前後の 2 層を持つ（表 lod の z）。viewer はビンを画面の列に寄せ集める（ビンを 1 枚の画素として重ねる）
  - 転座・置き違いの判定（隣の通過との距離、全株共通、参照で一続き）は全ゲノムの全行で 1 回（今の要約は窓の行だけで判定する。窓の端で違いうる）

<db>.linlod（SQLite）:
  root(name, z)      … viewer が .trav を開くときに読む haps・paths・atoms・bounds の写し（zlib の JSON、1 行）。.trav の大きさと meta の built（trav_built）が合うときだけ使う
  meta(key, value)   … format, W0, nlev, floor, B（bp の全長）, trav_size, travx_built（.trav・.travx が変わったら作り直す目印）, maxw（段ごとの詳細の行の x の幅の最大、JSON）
  lod(id, cs, ce, ct, ccs, cce, z)、id ＝ lv·2^32 + bin（rowid）。bin は 0..nb（nb＝段のビンの数。最後の 1 つは累積の終端）
      cs＝ビンの始まりより前に始まる行の数、ce＝ビンの始まりまでに終わる行の数（窓の行の数 ＝ cs[k1+1] − ce[k0]）、
      ct＝錨の列の走査量の見積もりの累積（viewer の colsScanTok のビン版）、ccs・cce＝コピーの数の同じ累積
      z＝そのビンに細い行・コピー・反復を持つ株のレコードを hid の順に詰めたもの（1 株 56 バイト、下の REC）。無ければ NULL
  det(lv, x0, id, <.travx の trav_b の列>, dx, dxa, dxb) WITHOUT ROWID、主キー (lv, x0, id)。
      lv＝その行が詳細になる最も粗い段（幅 ≥ det·W_lv）。反復の連なりは lv＝nlev（どの段でも詳細）。段 L の詳細の行＝lv ≥ L の行
      dx＝1 転座・2 全株共通の置き違い（0 なし）、dxa/dxb＝[置き違いの株の数, その場所の株の数]（無ければ NULL）
  bst(k, x0, z) … 持続度の上位 2^k 個の境界で切った区間（x0 から次の区間の手前まで。最初は −1）ごとの株の状態（2 ビット × 株、4 株で 1 バイト）。
      木の並び（ブロックの段）の株 × ブロックの状態を、窓のブロックの境界を含む段の区間の OR で引く
  detc(lv, x0, id, <copies_b の列>)・detr(lv, x0, seq, <reps_b の列>) … 同じく det ビン以上のコピー・反復

使い方: trav_linlod.py <db>.trav <db>.travx <out>.linlod [--w0 0] [--sub 2]
"""
import argparse, json, math, os, sqlite3, sys, time, zlib
import numpy as np

try:
    import numba as nb
    njit = nb.njit(cache=False, nogil=True)
except Exception:   # numba が無ければ遅いが同じ結果
    nb = None
    def njit(f): return f

FLOOR = 50            # viewer の Min anchors の既定（effFloor は広い窓では床そのもの）
BIG_PX = 3
SPARSE_DENS, SPARSE_SPAN, JFAR = 0.01, 20_000, 20_000
LONG = 1_000_000
SF_COV, SF_INV, SF_SPARSE, SF_DISP, SF_COMMON, SF_COPY, SF_REP = 1, 2, 4, 8, 16, 32, 64
# 1 株のレコード（リトルエンディアン、56 バイト）。a＝幅 2 ビン以上の細い行の塗り（上の層）、m・mpos・mw＝幅 --small ビン未満の細い行の数・
#   ビンの中の始まりの平均（0〜255＝ビンの幅）・幅の平均（0〜255＝--small ビン）。画面は 1 画素未満の片を 1 画素で描くので、細かい行はビンに塗らず
#   位置と幅で持ち、viewer が列の幅を知ってから 1 画素以上にして重ねる。ra と mr・rpos・rw は反復の帯の同じもの。
#   f＝幅 --small ビン以上の細い行の印。lr・lp・lw・lf＝そのビンで始まる最後の細かい片（幅 --small ビン未満）の塗り順の番号＋1・始まり・幅・印。
#   mu・mpu・mwu・iru・ipu・iwu＝詳細の片の下へ移した細かい片の数・始まり・幅と最後の細かい逆位の片（下の層でも列で 1 画素以上にして隣の列に掛ける）。
#   rmx＝上の層の細い片の塗り順の番号の最大＋1（列ごとに、最後の詳細の片より前か後かを決める）。ir・ip・iw＝そのビンで始まる最後の細かい逆位の片（後の片に隠れても枠は 3 画素あるので別に持つ）。
#   画面は細かい片を 1 画素で、逆位は 3 画素以上の紫の枠で描くので、印は列の幅を知ってから viewer が付ける（fu は従来どおりビンで）
REC = np.dtype([("hid", "<u2"), ("a", "u1"), ("au", "u1"), ("ca", "u1"), ("ra", "u1"), ("f", "u1"), ("fu", "u1"),
                ("ds", "u1"), ("lf", "u1"), ("ns", "<u2"), ("nx", "<u2"), ("rf", "<u4"), ("rfu", "<u4"),
                ("m", "<u2"), ("mpos", "u1"), ("mw", "u1"), ("mr", "<u2"), ("rpos", "u1"), ("rw", "u1"),
                ("lr", "<u4"), ("lp", "u1"), ("lw", "u1"),
                ("ir", "<u4"), ("ip", "u1"), ("iw", "u1"), ("rmx", "<u4"),
                ("mu", "<u2"), ("mpu", "u1"), ("mwu", "u1"), ("iru", "<u4"), ("ipu", "u1"), ("iwu", "u1")])
RS = REC.itemsize; assert RS == 56
NF = 33   # _level の出力の列

t00 = time.time()
def log(m): print(f"[{time.time()-t00:7.1f}s] linlod: {m}", flush=True)


def jround(v): return math.floor(v + 0.5)


# ---------------------------------------------------------------- 段ごとの細い行の集計（株ごと、画面の塗り順＝pid, i0）
@njit
def _touch(slot, tb, nt, lo, hi):
    for c in range(lo, hi + 1):
        if slot[c] < 0:
            if nt >= tb.shape[0]:
                t2 = np.empty(tb.shape[0] * 2, np.int64); t2[:nt] = tb[:nt]; tb = t2
            slot[c] = nt; tb[nt] = c; nt += 1
    return tb, nt


@njit
def _level(W, nbins, hs, he, u0, u1, cu0, cu1, lmax, L, fl, ds, rank,
           ch_s, ch_e, cp0, cp1, clmax, rh_s, rh_e, rp0, rp1, rlmax, H, SMALL):
    """段 L のセルを作る。hs/he＝株 h の行の範囲（行は株・pid・i0 の順）。戻り値は (セル数, NF) の配列（ビン・株の順に並べる前）
    列: 0 bin 1 hid 2 aw 3 au 4 ca 5 rw 6 f 7 fu 8 ds 9 ns 10 nx 11 rf 12 rfu 13 m 14 psum 15 wsum 16 mr 17 rpsum 18 rwsum 19 lr(+1) 20 lp 21 lw 22 lf 23 ir(+1) 24 ip 25 iw 26 rmx(+1) 27 mu 28 psu 29 wsu 30 iru(+1) 31 ipu 32 iwu
    （aw・au・ca・rw は Π(1−ov)）"""
    out = np.empty((1 << 16, NF)); n = 0
    slot = np.full(nbins, -1, np.int64)
    tb = np.empty(1024, np.int64)
    for h in range(H):
        # ---- 1. この株の細い行・コピー・反復が触るビン ----
        nt = 0
        for i in range(hs[h], he[h]):
            if lmax[i] >= L: continue
            pa = u0[i] / W; pb = u1[i] / W; w = max(1.0, pb - pa)
            e = max(pa + w, pa + max(1.0, w - 2.0) + 2.0)
            lo = max(0, int(math.floor(pa))); hi = min(nbins - 1, int(math.ceil(e)) - 1)
            lo = min(lo, max(0, int(math.floor(cu0[i] / W)))); hi = max(hi, min(nbins - 1, int(math.ceil(cu1[i] / W)) - 1))
            lo = min(lo, nbins - 1); hi = max(hi, lo)
            tb, nt = _touch(slot, tb, nt, lo, hi)
        for k in range(ch_s[h], ch_e[h]):
            if clmax[k] >= L: continue
            lo = max(0, int(math.floor(cp0[k] / W))); hi = min(nbins - 1, int(math.ceil(cp1[k] / W)) - 1)
            lo = min(lo, nbins - 1); hi = max(hi, lo)
            tb, nt = _touch(slot, tb, nt, lo, hi)
        for k in range(rh_s[h], rh_e[h]):
            if rlmax[k] >= L: continue
            pa = rp0[k] / W; pb = rp1[k] / W; pe = pa + max(1.0, pb - pa)
            lo = max(0, int(math.floor(pa))); hi = min(nbins - 1, int(math.ceil(pe)) - 1)
            lo = min(lo, nbins - 1); hi = max(hi, lo)
            tb, nt = _touch(slot, tb, nt, lo, hi)
        if nt == 0: continue
        bins = np.sort(tb[:nt])
        for j in range(nt): slot[bins[j]] = j
        afull = np.ones(nt); aw = np.ones(nt); au = np.ones(nt); cc = np.ones(nt); rw = np.ones(nt)
        f = np.zeros(nt, np.uint8); fu = np.zeros(nt, np.uint8); dsv = np.zeros(nt, np.uint8)
        ns = np.zeros(nt); nx = np.zeros(nt); rf = np.zeros(nt); rfu = np.zeros(nt)
        m = np.zeros(nt); ps = np.zeros(nt); ws = np.zeros(nt); mr = np.zeros(nt); rps = np.zeros(nt); rws = np.zeros(nt)
        ir = np.zeros(nt); ip = np.zeros(nt); iw = np.zeros(nt); rmx = np.zeros(nt)
        mu = np.zeros(nt); psu = np.zeros(nt); wsu = np.zeros(nt); iru = np.zeros(nt); ipu = np.zeros(nt); iwu = np.zeros(nt)
        lr = np.zeros(nt); lp = np.zeros(nt); lw = np.zeros(nt); lf = np.zeros(nt); fw = np.zeros(nt, np.uint8); rfw = np.zeros(nt)
        # ---- 2. 塗り順に ----
        for i in range(hs[h], he[h]):
            pa = u0[i] / W; pb = u1[i] / W
            if lmax[i] >= L:
                # 詳細の片が掛かるビン: それまでの細い片は片の下へ（触るビンだけを二分探索で）
                lo = max(0, int(math.floor(pa))); hi = min(nbins - 1, int(math.ceil(pb)) - 1)
                if hi < lo: continue
                j = np.searchsorted(bins, lo)
                while j < nt and bins[j] <= hi:
                    c = bins[j]; ov = min(pb, c + 1.0) - max(pa, float(c))
                    if ov > 0 and f[j] != 0:
                        # 下の層へ: 幅 small ビン以上の片の塗り（aw）と、細かい片の数・位置・幅（列で 1 画素以上にするので位置のまま持つ）・最後の細かい逆位の片
                        au[j] *= aw[j]; fu[j] = f[j]; rfu[j] = rf[j]; afull[j] = 1.0; aw[j] = 1.0; f[j] = 0
                        mu[j] += m[j]; psu[j] += ps[j]; wsu[j] += ws[j]
                        if ir[j] > 0: iru[j] = ir[j]; ipu[j] = ip[j]; iwu[j] = iw[j]
                        m[j] = 0.0; ps[j] = 0.0; ws[j] = 0.0; lr[j] = 0.0; ir[j] = 0.0; rmx[j] = 0.0; fw[j] = 0
                    j += 1
                continue
            sp = (fl[i] & SF_SPARSE) != 0
            tw = pb - pa; w = max(1.0, tw); small = tw < SMALL
            lo = max(0, int(math.floor(pa))); hi = min(nbins - 1, int(math.ceil(pa + w)) - 1)
            for c in range(lo, hi + 1):
                ov = min(pa + w, c + 1.0) - max(pa, float(c))
                if ov <= 0: continue
                ov = min(1.0, ov); j = slot[c]
                afull[j] *= 1.0 - ov
                if rank[i] + 1.0 > rmx[j]: rmx[j] = rank[i] + 1.0
                if not small:
                    ovt = min(pb, c + 1.0) - max(pa, float(c))
                    if ovt > 0: aw[j] *= 1.0 - min(1.0, ovt)
                if ov >= 0.5 or f[j] == 0:
                    f[j] = SF_SPARSE if sp else SF_COV; rf[j] = rank[i]
                if not small and (ov >= 0.5 or fw[j] == 0):
                    fw[j] = SF_SPARSE if sp else SF_COV; rfw[j] = rank[i]
            if small:
                c0 = min(nbins - 1, max(0, int(math.floor(pa)))); j = slot[c0]
                m[j] += 1.0; ps[j] += min(1.0, max(0.0, pa - c0)); ws[j] += max(0.0, tw)
                lr[j] = rank[i] + 1.0; lp[j] = min(1.0, max(0.0, pa - c0)); lw[j] = max(0.0, tw); lf[j] = fl[i] & (SF_COV | SF_SPARSE | SF_INV | SF_DISP | SF_COMMON)
                if fl[i] & SF_INV: ir[j] = rank[i] + 1.0; ip[j] = lp[j]; iw[j] = lw[j]
            if fl[i] & SF_INV:
                e = pa + max(1.0, w - 2.0) + 2.0
                lo = max(0, int(math.floor(pa))); hi = min(nbins - 1, int(math.ceil(e)) - 1)
                for c in range(lo, hi + 1):
                    ov = min(e, c + 1.0) - max(pa, float(c))
                    if ov >= 0.5:
                        j = slot[c]; f[j] = SF_INV; rf[j] = rank[i]
                        if not small: fw[j] = SF_INV; rfw[j] = rank[i]
            elif fl[i] & (SF_DISP | SF_COMMON):
                e = pa + 1.0
                lo = max(0, int(math.floor(pa))); hi = min(nbins - 1, int(math.ceil(e)) - 1)
                for c in range(lo, hi + 1):
                    ov = min(e, c + 1.0) - max(pa, float(c))
                    if ov >= 0.5:
                        j = slot[c]; f[j] = (f[j] & ~SF_INV) | (fl[i] & (SF_DISP | SF_COMMON)); rf[j] = rank[i]
                        if not small: fw[j] = (fw[j] & ~SF_INV) | (fl[i] & (SF_DISP | SF_COMMON)); rfw[j] = rank[i]
            # 向き（ブロックの状態）と行の数（窓の株ごとの行の数 perHap）。数は trim 前の両端で（範囲の問い合わせと同じ）
            lo = min(nbins - 1, max(0, int(math.floor(pa)))); hi = min(nbins - 1, max(lo, int(math.ceil(pb)) - 1))
            for c in range(lo, hi + 1):
                dsv[slot[c]] |= ds[i]
            c0 = min(nbins - 1, max(0, int(math.floor(cu0[i] / W)))); ns[slot[c0]] += 1
            for c in range(c0 + 1, min(nbins - 1, int(math.ceil(cu1[i] / W)) - 1) + 1):
                nx[slot[c]] += 1
        for k in range(ch_s[h], ch_e[h]):
            if clmax[k] >= L: continue
            pa = cp0[k] / W; pb = cp1[k] / W
            lo = max(0, int(math.floor(pa))); hi = min(nbins - 1, int(math.ceil(pb)) - 1)
            for c in range(lo, hi + 1):
                ov = min(pb, c + 1.0) - max(pa, float(c))
                if ov > 0:
                    j = slot[c]; cc[j] *= 1.0 - min(1.0, ov); f[j] |= SF_COPY; fw[j] |= SF_COPY
        for k in range(rh_s[h], rh_e[h]):
            if rlmax[k] >= L: continue
            pa = rp0[k] / W; pb = rp1[k] / W; tw = pb - pa; pe = pa + max(1.0, tw); small = tw < SMALL
            lo = max(0, int(math.floor(pa))); hi = min(nbins - 1, int(math.ceil(pe)) - 1)
            for c in range(lo, hi + 1):
                ov = min(pe, c + 1.0) - max(pa, float(c))
                if ov > 0:
                    j = slot[c]; f[j] |= SF_REP; fw[j] |= SF_REP
                    if not small: rw[j] *= 1.0 - 0.9 * min(1.0, ov)
            if small:
                c0 = min(nbins - 1, max(0, int(math.floor(pa)))); j = slot[c0]
                mr[j] += 1.0; rps[j] += min(1.0, max(0.0, pa - c0)); rws[j] += max(0.0, tw)
        # ---- 3. 書き出し ----
        if n + nt > out.shape[0]:
            o2 = np.empty((max(out.shape[0] * 2, n + nt), NF)); o2[:n] = out[:n]; out = o2
        for j in range(nt):
            r = out[n]
            r[0] = bins[j]; r[1] = h; r[2] = aw[j]; r[3] = au[j]; r[4] = cc[j]; r[5] = rw[j]; r[6] = fw[j]; r[7] = fu[j]; r[8] = dsv[j]
            r[9] = ns[j]; r[10] = nx[j]; r[11] = rfw[j]; r[12] = rfu[j]; r[13] = m[j]; r[14] = ps[j]; r[15] = ws[j]; r[16] = mr[j]; r[17] = rps[j]; r[18] = rws[j]; r[19] = lr[j]; r[20] = lp[j]; r[21] = lw[j]; r[22] = lf[j]; r[23] = ir[j]; r[24] = ip[j]; r[25] = iw[j]; r[26] = rmx[j]; r[27] = mu[j]; r[28] = psu[j]; r[29] = wsu[j]; r[30] = iru[j]; r[31] = ipu[j]; r[32] = iwu[j]
            n += 1; slot[bins[j]] = -1
    return out[:n]


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("trav"); ap.add_argument("travx"); ap.add_argument("out")
    ap.add_argument("--w0", type=int, default=0, help="段 0 のビンの幅（bp）。0＝全長から（段 0 が約 20 万ビン、1,024 bp 以上の 2 の冪）")
    ap.add_argument("--sub", type=int, default=2, help="viewer が読む段の細かさ: 列 1 画素に 2^sub〜2^(sub+1) ビン（既定 2＝4〜8 ビン）。位置で持つ細かい片は 2^sub ビン未満（必ず 1 画素未満）、詳細の行は 3·2^sub ビン以上（画面で 1.5〜3 画素）")
    a = ap.parse_args()
    build(a.trav, a.travx, a.out, a.w0, a.sub)


def build(trav, travx, out, w0=0, sub=2):
    """<trav>・<travx> から <out>（.linlod）を作る。<out>.tmp に書いて置き換える"""
    A = argparse.Namespace(trav=trav, travx=travx, out=out, w0=w0, sub=sub, small=2 ** sub, det=3 * 2 ** sub)
    tr = sqlite3.connect(f"file:{A.trav}?mode=ro", uri=True)
    tx = sqlite3.connect(f"file:{A.travx}?mode=ro", uri=True)
    tmeta = {}
    for k, v in tr.execute("SELECT key, value FROM meta"):
        try: tmeta[k] = json.loads(v)
        except Exception: tmeta[k] = v
    xmeta = dict(tx.execute("SELECT key, value FROM meta").fetchall())
    R = int(xmeta["R"]); cdir = np.asarray(json.loads(xmeta["cdir"]), np.int64)
    # ---- 原子の bp の軸（画面の bpOfX と同じ: 原子の中は座標に比例） ----
    at = np.asarray(tr.execute("SELECT x0, x1, bp FROM atoms ORDER BY x0").fetchall(), np.float64).reshape(-1, 3)
    ax0, ax1, abp = at[:, 0], at[:, 1], at[:, 2]
    acum = np.concatenate([[0.0], np.cumsum(abp)[:-1]]) if len(abp) else np.zeros(0)
    B = float(abp.sum()) if len(abp) else float(R + 1)

    def bpx(x):
        x = np.asarray(x, np.float64)
        if not len(ax0): return x.copy()
        i = np.clip(np.searchsorted(ax1, x, side="left"), 0, len(ax0) - 1)
        f = np.clip((x - ax0[i]) / (ax1[i] - ax0[i] + 1), 0, 1)
        return acum[i] + f * abp[i]

    # ---- 行（床 50）: 画面の塗り順（hid, pid, i0） ----
    tcols = [c[1] for c in tx.execute("PRAGMA table_info(trav_b)") if c[1] != "bin"]
    ci = {c: i for i, c in enumerate(tcols)}
    rows = tx.execute(f"SELECT {', '.join(tcols)} FROM trav_b WHERE nanch >= ?", (FLOOR,)).fetchall()
    rows.sort(key=lambda r: (r[ci["hid"]], r[ci["pid"]], r[ci["i0"]]))
    n = len(rows)
    col = lambda c, dt=np.int64: np.fromiter((r[ci[c]] for r in rows), dt, n)
    hid = col("hid"); pid = col("pid"); i0 = col("i0"); i1 = col("i1"); x0 = col("x0"); x1 = col("x1"); dirv = col("dir"); nanch = col("nanch")
    rep = col("rep"); tr0 = col("trim0"); tr1 = col("trim1"); bp0 = np.fromiter((-1 if r[ci["bp0"]] is None else r[ci["bp0"]] for r in rows), np.int64, n); bpv = col("bp")
    log(f"行 {n:,}（床 {FLOOR}）・原子 {len(ax0):,}・B {B:,.0f} bp")
    # trim 後の両端（画面が受け取った直後に掛けるもの）
    X0 = x0.astype(np.float64).copy(); X1 = x1.astype(np.float64).copy()
    has = tr0 >= 0
    lo_ = tr0 - x0; hi_ = x1 - tr1
    m1 = has & (lo_ >= hi_); m2 = has & ~(lo_ >= hi_)
    X1[m1] = np.maximum(x0[m1], tr0[m1] - 1); X0[m2] = np.minimum(x1[m2], tr1[m2] + 1)
    span = X1 - X0 + 1
    sparse = (span >= SPARSE_SPAN) & (nanch / np.maximum(1, span) < SPARSE_DENS)
    # ---- 反復の連なり（rep の行とその直前の行、同じパス） ----
    keep = np.zeros(n, bool)
    for i in np.nonzero(rep == 1)[0]:
        keep[i] = True
        if i > 0 and pid[i - 1] == pid[i]: keep[i - 1] = True
    # ---- 転座・全株共通の置き違い（travSummary.ts の pass と同じ規則、全行で） ----
    hstart = {}
    for i in range(n): hstart.setdefault(int(hid[i]), []).append(i)

    def do_pass(skip):
        byKey = {}; found = {}; nbOf = {}
        for h, idxs in hstart.items():
            byPid = {}
            for i in idxs:
                if nanch[i] < 50 or sparse[i] or i in skip: continue
                byPid.setdefault(int(pid[i]), []).append(i)
            for big in byPid.values():
                big.sort(key=lambda k: i0[k])
                for j, r in enumerate(big):
                    nbs = [q for q in ((big[j - 1] if j > 0 else None), (big[j + 1] if j + 1 < len(big) else None)) if q is not None]
                    if not nbs: continue
                    if all(X0[r] > X1[q] + JFAR or X1[r] < X0[q] - JFAR for q in nbs):
                        found[r] = True; nbOf[r] = nbs
                        k = f"{math.floor(X0[r] / 1000)}:{math.floor(X1[r] / 1000)}"
                        e = byKey.get(k)
                        if e is None: e = byKey[k] = {"rows": [], "haps": set(), "x0": X0[r], "x1": X1[r]}
                        e["rows"].append(r); e["haps"].add(h)
        return byKey, found, nbOf

    longI = np.nonzero(X1 - X0 > LONG)[0]; shortI = np.nonzero(~(X1 - X0 > LONG))[0]
    shortI = shortI[np.argsort(X0[shortI], kind="stable")]; sx0 = X0[shortI]

    def present_haps(a, b):
        s = set()
        for i in longI:
            if X1[i] >= a and X0[i] <= b and nanch[i] >= 10: s.add(int(hid[i]))
        lo = np.searchsorted(sx0, a - LONG, side="left"); hi = np.searchsorted(sx0, b, side="right")
        c = shortI[lo:hi]; c = c[(X1[c] >= a) & (nanch[c] >= 10)]
        s.update(int(v) for v in np.unique(hid[c]))
        return s

    common = {}; commonInfo = {}
    k1, f1, nb1 = do_pass(set())
    for e in k1.values():
        if len(e["haps"]) < 3: continue
        pres = present_haps(e["x0"], e["x1"])
        if len(e["haps"]) >= 0.8 * len(pres):
            for r in e["rows"]: common[r] = True; commonInfo[r] = (len(e["haps"]), len(pres))
    k2, f2, nb2 = do_pass(set(common)) if common else (k1, f1, nb1)
    dispAll = set(f2) | set(common)
    # 参照で一続きなら置き違い（画面の loadRefTrav＝参照の株の錨 effFloor(1000) 以上の通過、全ゲノム、trim なし）
    seed = str(tmeta.get("params", {}).get("seed_ref", "") if isinstance(tmeta.get("params"), dict) else "")
    paths = tr.execute("SELECT pid, path, hid FROM paths ORDER BY pid").fetchall()
    pr = next((p for p in paths if seed and p[1].startswith(seed)), None) or (paths[0] if paths else None)
    refHid = pr[2] if pr else -1
    rfloor = min(1000, max(10, math.floor((R + 1) * 0.1)))
    refT = tx.execute(f"SELECT pid, i0, x0, x1, nanch, bp0, bp, dir FROM trav_b WHERE hid = ? AND nanch >= ?", (refHid, rfloor)).fetchall()
    refT.sort(key=lambda r: (r[0], r[1]))
    own = hstart.get(refHid, [])
    Q = [(X0[i], X1[i], int(pid[i]), int(nanch[i]), int(bp0[i]) if bp0[i] >= 0 else None, int(bpv[i]), int(dirv[i])) for i in own] + \
        [(float(r[2]), float(r[3]), r[0], r[4], r[5], r[6], r[7]) for r in refT]
    ordq = sorted([k for k, q in enumerate(Q) if q[3] >= 10 and q[4] is not None], key=lambda k: (Q[k][0], k))
    ox0 = np.asarray([Q[k][0] for k in ordq], np.float64)
    maxW = max([Q[k][1] - Q[k][0] for k in ordq], default=0)

    def refAtX(x):
        bk = -1
        j = int(np.searchsorted(ox0, x - maxW, side="left"))
        while j < len(ox0) and ox0[j] <= x:
            k = ordq[j]; j += 1
            if Q[k][1] < x: continue
            w = Q[k][1] - Q[k][0]
            if bk < 0 or w < Q[bk][1] - Q[bk][0] or (w == Q[bk][1] - Q[bk][0] and k < bk): bk = k
        if bk < 0: return None
        q = Q[bk]; f = (x - q[0]) / max(1, q[1] - q[0])
        return (q[2], q[4] + f * q[5] if q[6] >= 0 else q[4] + (1 - f) * q[5])

    for r in list(f2):
        if r in common: continue
        ends = [e for e in (refAtX(X0[r]), refAtX(X1[r])) if e]
        if not ends: continue
        ok = False
        for q in nb2.get(r, []):
            for e in (refAtX(X0[q]), refAtX(X1[q])):
                if e and any(f[0] == e[0] and abs(f[1] - e[1]) <= 50_000 for f in ends): ok = True; break
            if ok: break
        if ok: common[r] = True; commonInfo[r] = (-1, -1)
    log(f"転座 {len(dispAll) - len(common):,}・置き違い {len(common):,}（参照 hid {refHid}）")
    # ---- 行の印・向き ----
    fl = np.where(sparse, SF_SPARSE, SF_COV).astype(np.int64)
    inv = (cdir[pid] != dirv) & ~sparse
    fl[inv] |= SF_INV
    for r in dispAll: fl[r] |= SF_COMMON if r in common else SF_DISP
    dsb = np.where(np.where(cdir[pid] >= 0, dirv, -dirv) >= 0, 1, 2).astype(np.int64)
    rank = np.arange(n, dtype=np.int64)
    u0 = bpx(X0); u1 = bpx(X1 + 1); cu0 = bpx(x0); cu1 = bpx(x1 + 1)
    W0 = float(A.w0) if A.w0 > 0 else float(max(1024, 2 ** int(round(math.log2(max(1.0, B / 200_000))))))
    nlev = 1
    while W0 * (1 << (nlev - 1)) < B: nlev += 1

    def lmax_of(w, kp=None):
        """その行が詳細（幅 ≥ det ビン）になる最も粗い段（無ければ −1）。浮動小数の端を比較で直す"""
        D = float(A.det)
        lm = np.full(len(w), -1, np.int64); ok = w >= D * W0
        lm[ok] = np.floor(np.log2(w[ok] / (D * W0))).astype(np.int64)
        lm = np.minimum(lm, nlev - 1)
        thr = lambda L: D * W0 * np.power(2.0, L)
        dn = (lm >= 0) & (w < thr(np.maximum(lm, 0))); lm[dn] -= 1
        up = (lm + 1 <= nlev - 1) & (w >= thr(lm + 1)); lm[up] += 1
        if kp is not None: lm[kp] = nlev
        return lm
    lmax = lmax_of(u1 - u0, keep)
    H = max(int(tr.execute("SELECT count(*) FROM haps").fetchone()[0]), int(hid.max()) + 1 if n else 0)
    hs = np.searchsorted(hid, np.arange(H), side="left").astype(np.int64); he = np.searchsorted(hid, np.arange(H), side="right").astype(np.int64)
    # ---- コピー・反復 ----
    ccols = [c[1] for c in tx.execute("PRAGMA table_info(copies_b)") if c[1] != "bin"]
    cc = {c: i for i, c in enumerate(ccols)}
    cps = tx.execute(f"SELECT {', '.join(ccols)} FROM copies_b").fetchall(); cps.sort(key=lambda r: (r[cc["hid"]], r[cc["pid"]], r[cc["id"]]))
    chid = np.fromiter((r[cc["hid"]] for r in cps), np.int64, len(cps))
    cp0 = bpx(np.fromiter((r[cc["x0"]] for r in cps), np.float64, len(cps))); cp1 = bpx(np.fromiter((r[cc["x1"]] + 1 for r in cps), np.float64, len(cps)))
    clmax = lmax_of(cp1 - cp0)
    ch_s = np.searchsorted(chid, np.arange(H), "left").astype(np.int64); ch_e = np.searchsorted(chid, np.arange(H), "right").astype(np.int64)
    rcols = [c[1] for c in tx.execute("PRAGMA table_info(reps_b)") if c[1] != "bin"]
    rc = {c: i for i, c in enumerate(rcols)}
    rps = tx.execute(f"SELECT {', '.join(rcols)} FROM reps_b WHERE tnanch >= ?", (FLOOR,)).fetchall(); rps.sort(key=lambda r: (r[rc["hid"]], r[rc["x0"]], r[rc["seq"]]))
    rhid = np.fromiter((r[rc["hid"]] for r in rps), np.int64, len(rps))
    rp0 = bpx(np.fromiter((r[rc["x0"]] for r in rps), np.float64, len(rps))); rp1 = bpx(np.fromiter((r[rc["x1"]] + 1 for r in rps), np.float64, len(rps)))
    rlmax = lmax_of(rp1 - rp0)
    rh_s = np.searchsorted(rhid, np.arange(H), "left").astype(np.int64); rh_e = np.searchsorted(rhid, np.arange(H), "right").astype(np.int64)
    log(f"段 {nlev}（W0 {int(W0):,} bp）・コピー {len(cps):,}・反復 {len(rps):,}・反復の連なり {int(keep.sum()):,}")
    # ---- 書き出し ----
    tmp = A.out + ".tmp"
    if os.path.exists(tmp): os.remove(tmp)
    o = sqlite3.connect(tmp); o.execute("PRAGMA page_size=65536"); o.execute("PRAGMA journal_mode=OFF"); o.execute("PRAGMA synchronous=OFF")   # 窓のビンは範囲で読むので大きなページ（読みの回数を減らす）
    o.execute("CREATE TABLE lod(id INTEGER PRIMARY KEY, cs INT, ce INT, ct REAL, ccs INT, cce INT, z BLOB)")   # id ＝ lv·2^32 + bin（段・ビンの順。rowid の表は 1 行を 64 KB のページに収められる。WITHOUT ROWID は約 16 KB で溢れ、全ゲノム v2 で 2 倍の大きさになった）
    sc0 = np.sort(cp0); sc1 = np.sort(cp1)
    # 窓の行の数と走査量の累積（全行、trim なし）
    s_u0 = np.sort(cu0); s_u1 = np.sort(cu1)
    tok = (i1 - i0 + 1).astype(np.float64) * 1.2
    dens = tok / np.maximum(1e-9, cu1 - cu0)
    o0 = np.argsort(cu0); o1 = np.argsort(cu1)
    pd0 = np.concatenate([[0.0], np.cumsum(dens[o0])]); pdu0 = np.concatenate([[0.0], np.cumsum((dens * cu0)[o0])])
    pd1 = np.concatenate([[0.0], np.cumsum(dens[o1])]); pdu1 = np.concatenate([[0.0], np.cumsum((dens * cu1)[o1])])
    ncell = 0; maxw = {}
    for L in range(nlev):
        W = W0 * (1 << L); nbn = int(math.ceil(B / W)) if B > 0 else 1; nbn = max(1, nbn)
        e = np.arange(nbn + 1, dtype=np.float64) * W
        cs = np.searchsorted(s_u0, e, side="left"); ce = np.searchsorted(s_u1, e, side="right")
        j0 = np.searchsorted(cu0[o0], e, side="left"); j1 = np.searchsorted(cu1[o1], e, side="left")
        ct = (e * pd0[j0] - pdu0[j0]) - (e * pd1[j1] - pdu1[j1])
        ccs = np.searchsorted(sc0, e, side="left"); cce = np.searchsorted(sc1, e, side="right")
        t0 = time.time()
        res = _level(W, nbn, hs, he, u0, u1, cu0, cu1, lmax, L, fl, dsb, rank, ch_s, ch_e, cp0, cp1, clmax, rh_s, rh_e, rp0, rp1, rlmax, H, float(A.small))
        cb = res[:, 0].astype(np.int64); chh = res[:, 1].astype(np.int64)
        order = np.lexsort((chh, cb)); res = res[order]; cb = cb[order]; m = len(order); ncell += m
        rec = np.zeros(m, REC)
        q8 = lambda v: np.clip(np.floor(255 * (1 - v) + 0.5), 0, 255).astype(np.uint8)
        u16 = lambda v: np.minimum(v, 65535).astype(np.uint16)
        rec["hid"] = res[:, 1]; rec["a"] = q8(res[:, 2]); rec["au"] = q8(res[:, 3]); rec["ca"] = q8(res[:, 4]); rec["ra"] = q8(res[:, 5])
        rec["f"] = res[:, 6]; rec["fu"] = res[:, 7]; rec["ds"] = res[:, 8]; rec["ns"] = u16(res[:, 9]); rec["nx"] = u16(res[:, 10])
        rec["rf"] = res[:, 11]; rec["rfu"] = res[:, 12]
        mm = np.maximum(res[:, 13], 1); rec["m"] = u16(res[:, 13])
        rec["mpos"] = np.clip(np.floor(255 * res[:, 14] / mm + 0.5), 0, 255); rec["mw"] = np.clip(np.floor(255 / A.small * res[:, 15] / mm + 0.5), 0, 255)
        mr = np.maximum(res[:, 16], 1); rec["mr"] = u16(res[:, 16])
        rec["rpos"] = np.clip(np.floor(255 * res[:, 17] / mr + 0.5), 0, 255); rec["rw"] = np.clip(np.floor(255 / A.small * res[:, 18] / mr + 0.5), 0, 255)
        rec["lr"] = res[:, 19]; rec["lp"] = np.clip(np.floor(255 * res[:, 20] + 0.5), 0, 255); rec["lw"] = np.clip(np.floor(255 / A.small * res[:, 21] + 0.5), 0, 255); rec["lf"] = res[:, 22]
        rec["ir"] = res[:, 23]; rec["ip"] = np.clip(np.floor(255 * res[:, 24] + 0.5), 0, 255); rec["iw"] = np.clip(np.floor(255 / A.small * res[:, 25] + 0.5), 0, 255); rec["rmx"] = res[:, 26]
        mmu = np.maximum(res[:, 27], 1); rec["mu"] = u16(res[:, 27]); rec["mpu"] = np.clip(np.floor(255 * res[:, 28] / mmu + 0.5), 0, 255); rec["mwu"] = np.clip(np.floor(255 / A.small * res[:, 29] / mmu + 0.5), 0, 255)
        rec["iru"] = res[:, 30]; rec["ipu"] = np.clip(np.floor(255 * res[:, 31] + 0.5), 0, 255); rec["iwu"] = np.clip(np.floor(255 / A.small * res[:, 32] + 0.5), 0, 255)
        sb = cb; brk = np.searchsorted(sb, np.arange(nbn + 1), "left"); bre = np.searchsorted(sb, np.arange(nbn + 1), "right")
        raw = rec.tobytes()
        o.executemany("INSERT INTO lod VALUES (?,?,?,?,?,?,?)",
                      (((L << 32) + k, int(cs[k]), int(ce[k]), float(ct[k]), int(ccs[k]), int(cce[k]), raw[brk[k] * RS: bre[k] * RS] if bre[k] > brk[k] else None) for k in range(nbn + 1)))
        log(f"段 {L}: W {int(W):,}・ビン {nbn:,}・セル {m:,}・{time.time() - t0:.1f} s")
    # ---- 木の並びのブロックの状態（株 × ブロック: 0 無し・1 順・2 逆・3 両方）----
    # 画面のブロックの境界は、窓の中の持続度の上位の境界（makeBlocks）。持続度の順（同点は x の順）で上位 2^k 個の境界で切った区間ごとに、
    # 株の状態（区間に掛かる全行の向きの OR）を持つ。窓のブロックの境界がすべて上位 2^k に入る k を選べば、ブロックは区間の和で、状態は区間の OR（窓の端の区間を除き厳密）
    bnd = np.asarray(tr.execute("SELECT x, persistence FROM bounds ORDER BY x").fetchall(), np.float64).reshape(-1, 2)
    brank = np.lexsort((bnd[:, 0], -bnd[:, 1])) if len(bnd) else np.zeros(0, np.int64)   # 持続度の降順、同点は x の昇順（画面の安定な並べ替えと同じ）
    o.execute("CREATE TABLE bst(k INT, x0 INT, z BLOB, PRIMARY KEY(k, x0)) WITHOUT ROWID")
    nk = 0; kk = 0
    while True:
        top = np.sort(bnd[brank[: 1 << kk], 0]).astype(np.int64) if len(bnd) else np.zeros(0, np.int64)
        starts = np.concatenate([[-1], top])   # 区間 i ＝ [starts[i], starts[i+1] − 1]（最初は −∞ から）
        ni = len(starts)
        ia = np.searchsorted(top, X0, side="right"); ib = np.searchsorted(top, X1, side="right")   # 行が掛かる区間 [ia, ib]
        st = np.zeros((H, ni), np.uint8)
        for bit in (1, 2):
            sel = dsb == bit
            d = np.zeros((H, ni + 1), np.int32)
            np.add.at(d, (hid[sel], ia[sel]), 1); np.add.at(d, (hid[sel], ib[sel] + 1), -1)
            st |= (np.cumsum(d, axis=1)[:, :ni] > 0).astype(np.uint8) * bit
        Hp = (H + 3) // 4 * 4; pk = np.zeros((Hp, ni), np.uint8); pk[:H] = st
        packed = (pk[0::4] | (pk[1::4] << 2) | (pk[2::4] << 4) | (pk[3::4] << 6)).T.copy()   # 区間 × (H/4) バイト
        o.executemany("INSERT INTO bst VALUES (?,?,?)", ((kk, int(starts[i]), packed[i].tobytes()) for i in range(ni)))
        nk = kk + 1
        if (1 << kk) >= len(bnd): break
        kk += 1
    log(f"ブロックの状態: 境界 {len(bnd):,}・段 {nk}")
    # ---- 詳細の行 ----
    xcols = [c for c in tcols]
    o.execute(f"CREATE TABLE det(lv INT, {', '.join(c + ' INT' for c in xcols)}, dx INT, dxa INT, dxb INT, rk INT, PRIMARY KEY(lv, x0, id)) WITHOUT ROWID")   # rk＝塗り順の番号（株・pid・i0 の順の通し番号。ビンの細い片が詳細の片の前か後か）
    dsel = np.nonzero(lmax >= 0)[0]
    def drow(i):
        r = rows[i]; dx = (2 if i in common else 1) if i in dispAll else 0; inf = commonInfo.get(i)
        return (int(lmax[i]),) + tuple(r) + (dx, inf[0] if inf else None, inf[1] if inf else None, int(i))
    o.executemany(f"INSERT INTO det VALUES ({', '.join('?' * (len(xcols) + 5))})", (drow(int(i)) for i in dsel))
    for L in range(nlev + 1):
        s = (lmax == L); maxw[L] = int((x1[s] - x0[s]).max()) if s.any() else 0
    o.execute(f"CREATE TABLE detc(lv INT, {', '.join(c + ' INT' for c in ccols)}, PRIMARY KEY(lv, x0, id)) WITHOUT ROWID")
    o.executemany(f"INSERT INTO detc VALUES ({', '.join('?' * (len(ccols) + 1))})", ((int(clmax[k]),) + tuple(cps[k]) for k in np.nonzero(clmax >= 0)[0]))
    maxwc = {L: max([cps[k][cc["x1"]] - cps[k][cc["x0"]] for k in np.nonzero(clmax == L)[0]], default=0) for L in range(nlev + 1)}
    o.execute(f"CREATE TABLE detr(lv INT, {', '.join(c + ' INT' for c in rcols)}, PRIMARY KEY(lv, x0, seq)) WITHOUT ROWID")
    o.executemany(f"INSERT INTO detr VALUES ({', '.join('?' * (len(rcols) + 1))})", ((int(rlmax[k]),) + tuple(rps[k]) for k in np.nonzero(rlmax >= 0)[0]))
    maxwr = {L: max([rps[k][rc["x1"]] - rps[k][rc["x0"]] for k in np.nonzero(rlmax == L)[0]], default=0) for L in range(nlev + 1)}
    log(f"詳細の行 {len(dsel):,}・コピー {int((clmax >= 0).sum()):,}・反復 {int((rlmax >= 0).sum()):,}・セル計 {ncell:,}")
    # ---- viewer が .trav を開くときに読む小さな表（haps・paths・atoms・bounds）の写し ----
    # .trav（全ゲノム 7〜12 GB）の中でこれらの表のページは散らばり、cold の Lustre で開くのに 1〜3 秒かかった（v1 は atoms・bounds だけで 2 秒）。
    # 1 つの塊（zlib の JSON）にして連続で読む。meta は .trav から読む（名前の付け替えで書き直されるため）。組は .trav の大きさと meta の built で確かめる
    def rows_of(sql):
        cur = tr.execute(sql); cn = [d[0] for d in cur.description]; return [dict(zip(cn, r)) for r in cur.fetchall()]
    rootj = {"haps": [h for (h,) in tr.execute("SELECT hap FROM haps ORDER BY hid")],
             "paths": rows_of("SELECT pid, path, hid, orient, relation, excluded, ntok, bp FROM paths ORDER BY pid"),
             "atoms": rows_of("SELECT * FROM atoms ORDER BY x0"),
             "bounds": rows_of("SELECT x, support, persistence FROM bounds ORDER BY x")}
    rz = zlib.compress(json.dumps(rootj, separators=(",", ":"), ensure_ascii=False).encode("utf-8"), 6)
    o.execute("CREATE TABLE root(name TEXT PRIMARY KEY, z BLOB)"); o.execute("INSERT INTO root VALUES ('all', ?)", (rz,))
    traw = dict(tr.execute("SELECT key, value FROM meta").fetchall())
    log(f"開くときの表の写し {len(rz) / 1e6:.1f} MB（paths {len(rootj['paths']):,}・atoms {len(rootj['atoms']):,}・bounds {len(rootj['bounds']):,}）")
    st = os.stat(A.trav)
    o.execute("CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT)")
    o.executemany("INSERT INTO meta VALUES (?,?)", [("format", "5"), ("rs", str(RS)), ("W0", str(int(W0))), ("nlev", str(nlev)), ("sub", str(A.sub)), ("small", str(A.small)), ("det", str(A.det)), ("floor", str(FLOOR)), ("B", repr(B)), ("H", str(H)),
                   ("trav_size", str(st.st_size)), ("trav_built", traw.get("built", "")), ("travx_built", xmeta.get("built", "")), ("maxw", json.dumps(maxw)), ("maxwc", json.dumps(maxwc)), ("maxwr", json.dumps(maxwr)),
                   ("tcols", json.dumps(xcols)), ("nbk", str(nk)), ("ccols", json.dumps(ccols)), ("rcols", json.dumps(rcols)), ("built", time.strftime("%Y-%m-%d %H:%M"))])
    o.commit(); o.close()
    os.replace(tmp, A.out)
    log(f"→ {A.out}（{os.path.getsize(A.out) / 1e6:.1f} MB）")


if __name__ == "__main__":
    main()
