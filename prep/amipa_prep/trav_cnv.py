#!/usr/bin/env python3
"""Linear のコピー数 <db>.cnv（2026-12-14、cnv-linear）。trav 段の最後（trav_excl.py の後）と upgrade --only cnv で作る。

何を数えるか: 株（ハプロタイプ）ごとに、共通の横軸の各位置（.trav の dense_of_x の 1 ノード）をその株が何回通るか。
  その株の全コンティグを数える（冗長として行に出さない除外コンティグ paths.excluded=1 も含む）。錨かどうかは問わない（x を持つノードは全部）。
  0 回＝その株に無い（欠失、またはその株のアセンブリが届いていない）、2 回以上＝重複。

区画（ビン）: 横軸の位置（x。.trav の 1 位置＝1 ノード）を W0 位置ずつ（2 の冪、ビンが 2^20 個以下になる最小）切ったものがレベル 0。
  画面の列は x の範囲なので（viewer は原子の中を bp で比例配分して列を x に戻す）、ビンを x で切ると列と片の描き方がずれない。割合は位置の bp で重み付ける。
  レベルが 1 つ上がるごとに幅を 2 倍にし、1 ビンになるまで。1 株・1 ビンのレコード（2 バイト）:
    b0 = qd << 6 | u2 << 3 | u3   qd＝欠失のレベル 0 のビンの割合を 4 段（floor(·4)）、u2・u3＝2 回以上・3 回以上の bp の割合を 7 段で切り上げ（ceil(f·7)）
    b1 = dl << 7 | qn << 4 | cnhi dl＝このビンの中に、DLAG（7）レベル下（レベル 0 より下には行かない）のビンで、足りない bp（欠失のレベル 0 のビンの M − P の和）が
                                  そのビンの M の和の半分以上、かつこのビンの横軸の bp の 2^-7 以上のものがある、
                                  qn＝届いていないレベル 0 のビンの割合を 8 段（floor(·8)、最大 7）、
                                  cnhi＝その株がこのビンで「T（0.25）以上の bp を k 回以上通る」最大の k（0〜15、15 は 15 以上）
  レベル 0 の欠失と「届いていない」: 株がビンで通る bp（1 回以上）を present とし、ビンにその株の通過（.trav の行・除外コンティグの通過）の
    横軸の範囲が掛かる株を「範囲内」とする（同じコンティグの続く 2 つの通過の間、R·0.001 位置までも。大きな欠失はコンティグが跳ぶので）。範囲内の株の present の中央値を M として、範囲内で present < M/2 なら欠失、範囲外で present < M/2 なら
    届いていない（コンティグの切れ目・アセンブリの穴）。M = 0 のビン（大半の株が通らない少数派の位置ばかり）はどちらにもしない。
    12-21: ただし参照の株（viewer の refHidOf と同じ決め方）が範囲内で持つビンでは、参照の present の半分以上を持つ株を「持つ株」とし、
    持つ株が範囲内の株の CARRIER（2 割）以上なら M を持つ株の present の中央値にする（中央値より小さくはしない）。
    多数派の欠失（GSTM1 は v2 の 66%）も欠失になる。参照が持たない少数派の区画（重複の株だけが通る区画）は従来どおり判定しない
    （挿入の多型の「無い側」を欠失と呼ばない）。基準を上げたビンで新たに欠失に加わる株は、足りない bp（M − present）が MIN_DEL_BP（500）以上のものだけ
    （参照が持つ小さな挿入の「無い側」を除く。従来の規則で欠失になる株はそのまま・下限なし）。meta の del_rule に規則（median / ref_carrier0.2_min500）。--no-ref-rule で従来どおり。
  粗いレベルは子の 2 ビンから: qd・qn＝レベル 0 のビンの数での正確な平均、u2・u3・cnhi＝最大。2 回以上の区間は粗いレベルでも消えない
    （ビンの中の最も重複の多い所の割合が残る）。欠失は dl で、ビンの bp の 2^-7 より大きいものだけが残る
    （最大にすると、小さな欠失がどの株にもあるので全景が欠失で埋まる。平均にすると全景では巨大な欠失しか残らない）。

ファイル（SQLite）:
  meta(key, value)  … format=2, W0（位置の数）, nlev, B（横軸の bp の全長）, H, R, chunk（1 行のビンの数）, T, cnmax=15, trav_size, built
  lv(id, z)          … id＝lv·2^32 + chunk。z＝zlib（株 × chunk ビン × 2 バイト、株が外側＝hid の順）
  xpass(id, pid, hid, i0, i1, x0, x1, dir, nanch, bp, c0, c1)
                     … 除外コンティグの通過（トークンの区間つき。trav_excl.py と同じ切り方で、i0・i1＝区間の最初と最後の錨のトークン番号）。
                       Linear の「コピーを展開」で、除外コンティグを株の下の行として描く（錨の列・塩基のレベルでもトークンを引ける）
  索引 xpass(x0, x1)・xpass(hid, x0)

使い方: trav_cnv.py <db>.trav <db>.distill <out>.cnv [--threads 8] [--w0 0] [--gap-frac 0.0002] [--min-anch 10]
"""
import argparse, os, sqlite3, sys, time, zlib
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from trav_arrays import get_array, NpyRange

try:
    import numba as nb
    njit = nb.njit(cache=False, nogil=True)
except Exception:   # numba が無ければ遅いが同じ結果
    nb = None
    def njit(f): return f

CNMAX = 15        # 数える回数の上限（それ以上は 15）
T = 0.25          # cnhi の閾値（ビンの bp のこの割合以上を k 回以上通る最大の k）
CHUNK = 256       # lv の 1 行のビンの数
CARRIER = 0.2    # 12-21: 参照が持つ区画で、持つ株がこの割合以上なら持つ株を基準に欠失を判定する
MIN_DEL_BP = 500  # 12-21: 基準を上げたビンでは、足りない bp（M − present）がこれ以上のときだけ欠失（小さな挿入多型の「無い側」を除く）
DLAG = 7          # 欠失を粗いレベルに残すとき、何レベル下のビンで判定するか
READ = 32 << 20   # トークンを読む単位（個）

t00 = time.time()
def log(m): print(f"[{time.time()-t00:7.1f}s] cnv: {m}", flush=True)


@njit
def _count(cnt, toks, X):
    for k in range(toks.size):
        x = X[toks[k]]
        if x >= 0 and cnt[x] < 255: cnt[x] += 1


@njit
def _hist(cnt, xbp, W0, nb0, hist):
    """位置ごとの回数 cnt を、横軸の位置のビン（W0 位置ずつ）ごとの「回数 → bp」の表 hist[nb0, CNMAX+1] に（重みは位置の bp）"""
    R = cnt.size
    for x in range(R):
        c = cnt[x]
        if c > 15: c = 15
        hist[x // W0, c] += xbp[x + 1] - xbp[x]


@njit
def _rec(hist, Tq, out):
    nb0 = hist.shape[0]
    for k in range(nb0):
        tot = 0
        for c in range(16): tot += hist[k, c]
        if tot <= 0:
            out[k, 0] = 0; out[k, 1] = 0; continue
        s = 0
        cum = np.zeros(17, np.int64)   # cum[c] = 回数 c 以上の bp
        for c in range(15, -1, -1):
            s += hist[k, c]; cum[c] = s
        f2 = cum[2] / tot; f3 = cum[3] / tot
        u2 = int(np.ceil(f2 * 7 - 1e-9));
        if u2 > 7: u2 = 7
        u3 = int(np.ceil(f3 * 7 - 1e-9))
        if u3 > 7: u3 = 7
        hi = 0
        for c in range(15, 0, -1):
            if cum[c] >= Tq * tot:
                hi = c; break
        out[k, 0] = (u2 << 3) | u3; out[k, 1] = hi


@njit
def _up(a, dc, nc, n0, out, dco, nco, n0o):
    """1 つ粗いレベル: 子 2 ビン → 親 1 ビン。a: H × n × 2 のレコード、dc・nc: 欠失・届いていないレベル 0 のビンの数（H × n）、
    n0: そのビンに入るレベル 0 のビンの数（n）。out・dco・nco・n0o は親（ceil(n/2)）"""
    H = a.shape[0]; n = a.shape[1]; m = out.shape[1]
    for j in range(m):
        i = 2 * j; n0o[j] = n0[i] + (n0[i + 1] if i + 1 < n else 0)
    for h in range(H):
        for j in range(m):
            i = 2 * j
            d = dc[h, i]; q = nc[h, i]; u2 = (a[h, i, 0] >> 3) & 7; u3 = a[h, i, 0] & 7; hi = a[h, i, 1] & 15
            if i + 1 < n:
                d += dc[h, i + 1]; q += nc[h, i + 1]
                u2 = max(u2, (a[h, i + 1, 0] >> 3) & 7); u3 = max(u3, a[h, i + 1, 0] & 7); hi = max(hi, a[h, i + 1, 1] & 15)
            dco[h, j] = d; nco[h, j] = q
            qd = (4 * d) // n0o[j]
            if qd > 3: qd = 3
            qn = (8 * q) // n0o[j]
            if qn > 7: qn = 7
            out[h, j, 0] = (qd << 6) | (u2 << 3) | u3; out[h, j, 1] = (qn << 4) | hi


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("trav"); ap.add_argument("distill"); ap.add_argument("out")
    ap.add_argument("--threads", type=int, default=0, help="株を並べて数えるスレッドの数（0 = 環境変数 AMIPA_CNV_THREADS、無ければ 4）。出力は数に依らず同じ")
    ap.add_argument("--w0", type=int, default=0, help="レベル 0 のビンの幅（横軸の位置の数、0 で自動）")
    ap.add_argument("--gap-frac", type=float, default=0.0002); ap.add_argument("--min-anch", type=int, default=10)
    ap.add_argument("--no-ref-rule", action="store_true", help="欠失の基準を従来（範囲内の株の中央値）だけにする")
    ap.add_argument("--span-frac", type=float, default=0.001, help="同じコンティグの続く通過の間を範囲内にする長さの上限（R に対する割合）")
    a = ap.parse_args()
    nthr = a.threads or int(os.environ.get("AMIPA_CNV_THREADS", "4") or 4)
    tr = sqlite3.connect(f"file:{a.trav}?mode=ro", uri=True)
    meta = dict(tr.execute("SELECT key, value FROM meta")); R = int(meta.get("R", 0) or 0)
    X = np.ascontiguousarray(get_array(tr, "x_of_dense").astype(np.int32)); xbp = np.ascontiguousarray(get_array(tr, "xbp").astype(np.int64))
    K = get_array(tr, "kind"); BP = get_array(tr, "bp")
    if R <= 0: R = len(xbp) - 1
    B = int(xbp[R])
    if BP is None:
        sid = np.load(f"{a.distill}/s_id.npy").astype(np.int64); sbp = np.load(f"{a.distill}/s_bp.npy")
        BP = np.zeros(len(X), np.int64); ok = (sid >= 0) & (sid < len(X)); BP[sid[ok]] = sbp[ok]
    BP = BP.astype(np.int64); isA = ((K == 1) | (K == 2)) & (X >= 0)
    H = int(tr.execute("SELECT COUNT(*) FROM haps").fetchone()[0])
    paths = tr.execute("SELECT pid, hid, excluded FROM paths ORDER BY pid").fetchall()
    byhap = [[] for _ in range(H)]
    for pid, hid, ex in paths:
        if hid is not None and 0 <= hid < H: byhap[hid].append((pid, int(ex or 0)))
    W0 = a.w0
    if W0 <= 0:
        W0 = 1
        while R / W0 > (1 << 20): W0 *= 2
    nb0 = max(1, -(-R // W0)); nlev = 1; n = nb0
    while n > 1: n = -(-n // 2); nlev += 1
    gap = max(50, int(R * a.gap_frac)) if R else 200
    try: p_start = np.load(f"{a.distill}/p_start.npy")
    except Exception: p_start = None
    p_off = np.load(f"{a.distill}/p_off.npy"); PT = NpyRange(f"{a.distill}/p_tok.npy"); NT = len(PT)
    log(f"H {H}  R {R:,}  B {B:,} bp  W0 {W0:,}  ビン {nb0:,}  レベル {nlev}  スレッド {nthr}  メモリの目安 {H * nb0 * 4 / 1e9:.2f} GB")
    rec0 = np.zeros((H, nb0, 2), np.uint8); pres = np.zeros((H, nb0), np.float32)
    xrows = [[] for _ in range(H)]; stat = {"tok": 0}

    def one(h):
        cnt = np.zeros(R, np.uint8); buf = None; ntok = 0
        for pid, ex in byhap[h]:
            o = int(p_off[pid]); e = int(p_off[pid + 1]) if pid + 1 < len(p_off) else NT
            if ex: tk_all = []
            for s in range(o, e, READ):
                t, buf = PT.read_into(s, min(e, s + READ), buf)
                _count(cnt, t, X); ntok += t.size
                if ex: tk_all.append(t.astype(np.int64))
            if ex and tk_all:   # 除外コンティグの通過（trav_excl.py と同じ切り方）
                tk = np.concatenate(tk_all)
                cum = np.zeros(len(tk) + 1, np.int64); np.cumsum(BP[tk], out=cum[1:]); cum += int(p_start[pid]) if p_start is not None else 0
                idx = np.nonzero(isA[tk])[0]
                if len(idx) >= a.min_anch:
                    xs = X[tk[idx]].astype(np.int64); cut = np.nonzero(np.abs(np.diff(xs)) > gap)[0] + 1
                    for s0, e0 in zip(np.r_[0, cut], np.r_[cut, len(idx)]):
                        if e0 - s0 < a.min_anch: continue
                        xa, xb = int(xs[s0]), int(xs[e0 - 1]); i0, i1 = int(idx[s0]), int(idx[e0 - 1])
                        xrows[h].append((pid, h, i0, i1, min(xa, xb), max(xa, xb), 1 if xb >= xa else -1, int(e0 - s0), int(cum[i1 + 1] - cum[i0]), int(cum[i0]), int(cum[i1 + 1])))
        hist = np.zeros((nb0, CNMAX + 1), np.int64); _hist(cnt, xbp, W0, nb0, hist)
        out = np.zeros((nb0, 2), np.uint8); _rec(hist, T, out); rec0[h] = out
        pres[h] = (hist.sum(1) - hist[:, 0]).astype(np.float32)
        return ntok

    done = 0
    with ThreadPoolExecutor(max_workers=nthr) as ex:
        for ntok in ex.map(one, range(H)):
            done += 1; stat["tok"] += ntok
            if done % max(1, H // 20) == 0 or done == H: log(f"株 {done}/{H}  トークン {stat['tok']:,}")
    # 範囲内（ビンにその株の通過の横軸の範囲が掛かる）。.trav の行と除外コンティグの通過
    #   同じコンティグの続く 2 つの通過（トークンの順、同じ向き、横軸で前へ進む）の間も範囲内にする（大きな欠失ではコンティグが欠失を跳んで
    #   通過が切れるので、そこを「届いていない」にしないため）。間の長さは R·span_frac（既定 0.001）まで
    span = np.zeros((H, nb0), np.bool_); sp = {}; bypid = {}; LJ = max(gap, int(R * a.span_frac))
    for pid, hid, i0, x0, x1, d in tr.execute("SELECT pid, hid, i0, x0, x1, dir FROM trav"): sp.setdefault(hid, []).append((x0, x1)); bypid.setdefault(pid, []).append((i0, x0, x1, d, hid))
    for rs in xrows:
        for r in rs: sp.setdefault(r[1], []).append((r[4], r[5])); bypid.setdefault(r[0], []).append((r[2], r[4], r[5], r[6], r[1]))
    nj = 0
    for pid, rs in bypid.items():
        rs.sort()
        for (ia, xa0, xa1, da, h), (ib, xb0, xb1, db_, _) in zip(rs, rs[1:]):
            if da != db_: continue
            if da > 0 and xa1 < xb0 <= xa1 + LJ: sp[h].append((xa1, xb0)); nj += 1
            elif da < 0 and xb1 < xa0 <= xb1 + LJ: sp[h].append((xb1, xa0)); nj += 1
    log(f"範囲: 同じコンティグの通過の間 {nj:,} 箇所（{LJ:,} 位置まで）")
    for h, rs in sp.items():
        if not (0 <= h < H): continue
        dd = np.zeros(nb0 + 1, np.int32); v = np.array(rs, np.int64)
        np.add.at(dd, v[:, 0] // W0, 1); np.add.at(dd, np.minimum(v[:, 1] // W0 + 1, nb0), -1)
        span[h] = np.cumsum(dd[:nb0]) > 0
    ref = -1   # 参照の株（viewer の refHidOf と同じ: params.seed_ref で始まるパス、無ければ最初のパス）
    try:
        import json as _j; pre = str((_j.loads(meta.get("params") or "{}") or {}).get("seed_ref") or "")
    except Exception: pre = ""
    if not a.no_ref_rule:
        r0 = tr.execute("SELECT hid FROM paths WHERE path LIKE ? ORDER BY pid LIMIT 1", (pre + "%",)).fetchone() if pre else None
        if r0 is None: r0 = tr.execute("SELECT hid FROM paths ORDER BY pid LIMIT 1").fetchone()
        ref = int(r0[0]) if r0 and r0[0] is not None and 0 <= int(r0[0]) < H else -1
    log(f"参照の株 {ref}（{pre or '最初のパス'}）")
    nup = 0
    dcnt = np.zeros((H, nb0), np.uint32); ncnt = np.zeros((H, nb0), np.uint32)
    miss0 = np.zeros((H, nb0), np.float32); Mb0 = np.zeros(nb0, np.float64)   # 欠失のビンの足りない bp（M − P）と M
    for c0 in range(0, nb0, 65536):
        c1 = min(nb0, c0 + 65536); P = pres[:, c0:c1]; S = span[:, c0:c1]
        with np.errstate(all="ignore"):
            M = np.nanmedian(np.where(S, P, np.nan), axis=0)
        M = np.nan_to_num(M, nan=0.0); up = np.zeros(M.shape, np.bool_)
        if ref >= 0:   # 12-21: 参照が持つ区画は、持つ株（参照の present の半分以上）が範囲内の CARRIER 以上なら、持つ株の中央値を M に
            Pr = P[ref]; car = S & (P >= 0.5 * Pr[None, :]) & (Pr > 0)[None, :]
            nin = S.sum(0); nc = car.sum(0)
            use = S[ref] & (Pr > 0) & (nc >= CARRIER * np.maximum(nin, 1)) & (nc > 0)
            with np.errstate(all="ignore"):
                Mc = np.nanmedian(np.where(car, P, np.nan), axis=0)
            Mc = np.nan_to_num(Mc, nan=0.0); up = use & (Mc > M); nup += int(up.sum())
        low = (M > 0)[None, :] & (P < 0.5 * M[None, :])   # 従来の規則
        if ref >= 0:   # 上げた基準で新たに加わる分は、足りない bp が MIN_DEL_BP 以上のときだけ
            low |= up[None, :] & (P < 0.5 * Mc[None, :]) & ((Mc[None, :] - P) >= MIN_DEL_BP)
            M = np.where(up, Mc, M)
        dl = S & low; nd = (~S) & low
        dcnt[:, c0:c1] = dl; ncnt[:, c0:c1] = nd; Mb0[c0:c1] = M; miss0[:, c0:c1] = np.where(dl, np.maximum(M[None, :] - P, 0), 0)
        rec0[:, c0:c1, 0] |= dl.astype(np.uint8) * (3 << 6); rec0[:, c0:c1, 1] |= nd.astype(np.uint8) * (7 << 4)
    del pres, span
    log(f"基準を持つ株の中央値に上げたビン {nup:,} / {nb0:,}")
    log(f"欠失・範囲: 欠失のビン {int(dcnt.sum()):,}・届いていないビン {int(ncnt.sum()):,}（株 × ビン {H * nb0:,}）")
    tmp = a.out + ".tmp"
    if os.path.exists(tmp): os.remove(tmp)
    db = sqlite3.connect(tmp); db.execute("PRAGMA journal_mode=OFF"); db.execute("PRAGMA synchronous=OFF")
    db.execute("CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT)")
    db.execute("CREATE TABLE lv(id INTEGER PRIMARY KEY, z BLOB)")
    db.execute("CREATE TABLE xpass(id INTEGER PRIMARY KEY, pid INTEGER, hid INTEGER, i0 INTEGER, i1 INTEGER, x0 INTEGER, x1 INTEGER, dir INTEGER, nanch INTEGER, bp INTEGER, c0 INTEGER, c1 INTEGER)")
    def pair(v):   # 最後の軸で隣の 2 つを足す（粗いレベル）
        n = v.shape[-1]; m = -(-n // 2); o = np.zeros(v.shape[:-1] + (m,), v.dtype); o[..., :n // 2] = v[..., 0:2 * (n // 2):2] + v[..., 1:2 * (n // 2):2]
        if n % 2: o[..., m - 1] = v[..., n - 1]
        return o
    bb = np.diff(xbp[np.minimum(np.arange(nb0 + 1) * W0, R)]).astype(np.float64)   # ビンの横軸の bp
    MS, BS, MB = [miss0], [bb], [Mb0]   # レベルごとの 足りない bp・ビンの bp・M の合計
    cur = rec0; nbytes = 0; n0 = np.ones(nb0, np.int64); dc, nc = dcnt, ncnt
    for lv in range(nlev):
        n = cur.shape[1]
        if lv > 0: MS.append(pair(MS[-1])); BS.append(pair(BS[-1])); MB.append(pair(MB[-1]))
        # dl: DLAG 下のレベルのビンで、足りない bp が その M の合計の半分以上 かつ このレベルのビンの bp の 2^-DLAG 以上
        src = max(0, lv - DLAG); f = 1 << (lv - src); ms = MS[src]; ns = ms.shape[1]
        thr = np.repeat(BS[lv] / (1 << DLAG), f)[:ns]
        b = (ms >= 0.5 * MB[src][None, :]) & (ms > 0) & (ms >= thr[None, :])
        if f > 1:   # その OR
            b2 = np.zeros((H, n * f), np.bool_); b2[:, :ns] = b; b = b2.reshape(H, n, f).any(2)
        cur[:, :, 1] |= b.astype(np.uint8) << 7
        for ck in range(0, -(-n // CHUNK)):
            z = zlib.compress(np.ascontiguousarray(cur[:, ck * CHUNK:(ck + 1) * CHUNK, :]).tobytes(), 6); nbytes += len(z)
            db.execute("INSERT INTO lv VALUES (?, ?)", ((lv << 32) + ck, z))
        if lv + 1 < nlev:
            m = -(-n // 2)
            nxt = np.zeros((H, m, 2), np.uint8); dco = np.zeros((H, m), np.uint32); nco = np.zeros((H, m), np.uint32); n0o = np.zeros(m, np.int64)
            _up(cur, dc, nc, n0, nxt, dco, nco, n0o)
            cur, dc, nc, n0 = nxt, dco, nco, n0o
        if lv >= DLAG: MS[lv - DLAG] = None
    xr = sorted((r for rs in xrows for r in rs), key=lambda r: (r[4], r[5], r[0], r[2]))
    db.executemany("INSERT INTO xpass(pid, hid, i0, i1, x0, x1, dir, nanch, bp, c0, c1) VALUES (?,?,?,?,?,?,?,?,?,?,?)", xr)
    db.execute("CREATE INDEX xpass_x ON xpass(x0, x1)"); db.execute("CREATE INDEX xpass_hx ON xpass(hid, x0)")
    db.executemany("INSERT INTO meta VALUES (?, ?)", [("format", "2"), ("del_rule", "median" if ref < 0 else f"ref_carrier{CARRIER}_min{MIN_DEL_BP}"), ("dlag", str(DLAG)), ("W0", str(W0)), ("nlev", str(nlev)), ("B", str(B)), ("H", str(H)), ("R", str(R)),
                    ("chunk", str(CHUNK)), ("T", str(T)), ("cnmax", str(CNMAX)), ("gap", str(gap)), ("min_anch", str(a.min_anch)),
                    ("trav_size", str(os.path.getsize(a.trav))), ("built", time.strftime("%Y-%m-%d %H:%M:%S"))])
    db.commit(); db.close(); os.replace(tmp, a.out)
    log(f"済: トークン {stat['tok']:,}・除外の通過 {len(xr):,}・ビンの塊 {nbytes / 1e6:.1f} MB → {a.out}（{os.path.getsize(a.out) / 1e6:.1f} MB）")


if __name__ == "__main__":
    main()
