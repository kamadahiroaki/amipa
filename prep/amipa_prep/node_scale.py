#!/usr/bin/env python3
"""既定のノードの長さの倍率（manifest.json の display.node_scale）を、DB と <db>.tiled から決める（サーバは要らない）。

viewer はノードを「中心 ± 倍率 × 半径 × (cos 角, sin 角)」の棒として描く。密なグラフでは倍率 1 だと棒どうしが重なって
読めないので、DB を開いたときの既定の倍率をここで決め、manifest に書いておく（利用者はスライダーで変えられる）。

測り方（2026-11-28 に稼働中の viewer へ問い合わせて測っていた nodescale/measure.py・apply.py と同じ。窓の取り方・乱数も同じ）:
  1. 層 L = 2..maxlayer ごとに、画面 1 枚ぶんの正方形の窓（一辺 W / layer_zoom[L]、W は世界の外接矩形の長い辺）を 12 個取る。
     窓の中心は層 min(6, maxlayer) の全ノードから一様に選び（＝ノードのある所。見る所に偏る）、一辺の ±1/4 だけずらす
  2. 窓に重なるノード（viewer の /api/nodes と同じ条件・同じ .tiled の問い合わせ）を取る。20 個未満の窓は捨てる
  3. 倍率 s（1, 0.8, 0.6, 0.5, 0.4, 0.3, 0.2, 0.15, 0.1）ごとに、窓の中で他の棒と交わる棒の割合を出す
  4. 全層の窓の割合の中央値が T（0.05）以下になる最大の s を既定とする。s = 1 なら書かない（viewer の既定が 1）

読むのは主 DB の stats 1 行と、.tiled の層ごとの窓（Z-order の連続範囲の順読み）だけ。全体の走査はしない。
窓の数は (maxlayer - 1) × 12 で、全ゲノム（v2、.tiled 108 GB）でも数百回の範囲読み。時間の上限（--time-limit）を超えたら
そこまでの窓で決め、結果に partial と書く（窓は層をまたいで順に回すので、打ち切っても層が偏らない）。

使い方:
  node_scale.py <db> [--tiled <db>.tiled] [--out result.json] [--time-limit 900] [--keep-windows]
    標準出力に 1 行の要約。--out に結果（倍率・根拠・層ごとの中央値）を JSON で。--keep-windows は窓の点も入れる（照合用）
"""
from __future__ import annotations

import argparse
import datetime
import json
import os
import random
import sqlite3
import sys
import time

import numpy as np

S = [1, 0.8, 0.6, 0.5, 0.4, 0.3, 0.2, 0.15, 0.1]   # 試す倍率（大きい方から）
T_DEFAULT = 0.05            # 他の棒と交わる棒の割合の中央値の上限
NV_DEFAULT = 12             # 層ごとの窓の数（11-28 の測定と同じ）
MIN_NODES = 20              # これより少ない窓は捨てる（measure.py と同じ）
CENTER_LAYER = 6            # 窓の中心を選ぶ層（min(6, maxlayer)）
ROW_CAP = 1_000_000         # 1 窓の行の上限（viewer の /api/nodes の上限 HARD_ROW_CAP と同じ。超えた窓は捨てて数える）
FORMAT = "nodescale-1"


# ── .tiled の問い合わせ（viewer の tiled.ts zranges・buildTiledNodesSql と同じ） ──
def _part1by1(v: int) -> int:
    v &= 0xffffffff
    v = (v | (v << 16)) & 0x0000FFFF0000FFFF
    v = (v | (v << 8)) & 0x00FF00FF00FF00FF
    v = (v | (v << 4)) & 0x0F0F0F0F0F0F0F0F
    v = (v | (v << 2)) & 0x3333333333333333
    return (v | (v << 1)) & 0x5555555555555555


def _morton(tx: int, ty: int) -> int:
    return _part1by1(tx) | (_part1by1(ty) << 1)


def zranges(x1, x2, y1, y2, g, margin=1):
    n = 1 << g; tw = 1 / n
    cl = lambda v: max(0, min(n - 1, v))   # noqa: E731
    tx0, tx1 = cl(int(np.floor(x1 / tw)) - margin), cl(int(np.floor(x2 / tw)) + margin)
    ty0, ty1 = cl(int(np.floor(y1 / tw)) - margin), cl(int(np.floor(y2 / tw)) + margin)
    out, stack = [], [(g, 0, 0)]
    while stack:
        lv, ox, oy = stack.pop()
        sz = 1 << lv; cx1, cy1 = ox + sz - 1, oy + sz - 1
        if cx1 < tx0 or ox > tx1 or cy1 < ty0 or oy > ty1:
            continue
        if (ox >= tx0 and cx1 <= tx1 and oy >= ty0 and cy1 <= ty1) or lv == 0:
            k = _morton(ox, oy); out.append((k, k + (1 << (2 * lv)) - 1)); continue
        h = sz >> 1
        stack += [(lv - 1, ox, oy), (lv - 1, ox + h, oy), (lv - 1, ox, oy + h), (lv - 1, ox + h, oy + h)]
    out.sort()
    merged = []
    for a, b in out:
        if merged and a - merged[-1][1] <= 1: merged[-1][1] = b
        else: merged.append([a, b])
    return merged


_RECT = "n.x+n.r>=? AND n.x-n.r<=? AND n.y+n.r>=? AND n.y-n.r<=?"


def window_nodes(con, g, L, x1, x2, y1, y2, cap):
    """層 L・矩形に重なるノードの (x, y, r, ang) の配列。cap 行を超えたら None"""
    rg = zranges(x1, x2, y1, y2, g[L])
    sql = ("WITH rg(a,b) AS (VALUES " + ",".join("(?,?)" for _ in rg) + ") "
           "SELECT n.x, n.y, n.r, n.ang FROM rg CROSS JOIN nodes_t n ON n.layer=? AND n.mkey BETWEEN rg.a AND rg.b "
           f"WHERE {_RECT} UNION ALL SELECT n.x, n.y, n.r, n.ang FROM nodes_big n WHERE n.layer=? AND {_RECT} LIMIT ?")
    prm = [v for ab in rg for v in ab] + [L, x1, x2, y1, y2, L, x1, x2, y1, y2, cap + 1]
    rows = con.execute(sql, prm).fetchall()
    if len(rows) > cap:
        return None
    a = np.array(rows, dtype=np.float64).reshape(-1, 4)
    a[:, 3] = np.nan_to_num(a[:, 3])   # angle が NULL なら 0（measure.py の n.get("angle") or 0.0）
    return a


# ── 交差の割合（nodescale/crowd.py と同じ値。対を縦の帯に分けて数え、メモリを抑える） ──
PAIR_CHUNK = 4_000_000      # 1 回に扱う近い対の数の目安（1 対あたり約 0.2 KB の作業領域。密な窓は 1 億対を超える）


def cross(P, R, A, s):
    """倍率 s のとき、他の棒と交わる棒の割合。棒 i = 中心 P[i] ± s·R[i]·(cos A[i], sin A[i])。
    近い対（中心の距離 <= s·(R_i+R_j)）だけを線分の交差で判定する。対は x の帯ごとに作る
    （帯の木は左に 2·s·max R の余白を持つので、どの対も少なくとも 1 つの帯で見える。同じ対を 2 回見ても印は同じ）"""
    from scipy.spatial import cKDTree
    n = len(P)
    U = np.c_[np.cos(A), np.sin(A)] * (R * s)[:, None]; a = P - U; b = P + U
    rmax = R.max() * s * 2
    hit = np.zeros(n, bool)
    t = cKDTree(P)
    # 近い対の数の見積り（帯の数を決めるだけ。値には効かない）: 最大 2,000 点の標本の近傍の数から
    m = min(n, 2000); sub = P if m == n else P[np.random.default_rng(0).choice(n, m, replace=False)]
    npairs = int((cKDTree(sub).count_neighbors(t, rmax) - m) * (n / m) / 2)
    if npairs <= 0:
        return 0.0
    nb = max(1, -(-npairs // PAIR_CHUNK))
    ordx = np.argsort(P[:, 0], kind="stable"); xs = P[ordx, 0]
    cuts = [xs[min(n - 1, (k * n) // nb)] for k in range(nb)] + [np.inf]

    def orient(p, q, r):
        return np.sign((q[:, 0] - p[:, 0]) * (r[:, 1] - p[:, 1]) - (q[:, 1] - p[:, 1]) * (r[:, 0] - p[:, 0]))
    for k in range(nb):
        lo, hi = cuts[k], cuts[k + 1]
        if k > 0 and lo == cuts[k - 1]:
            continue   # 同じ x の点が多くて帯が潰れた（前の帯に入っている）
        sel = ordx[np.searchsorted(xs, lo - rmax, "left"):np.searchsorted(xs, hi, "left")] if nb > 1 else np.arange(n)
        if len(sel) < 2:
            continue
        pr = (t if nb == 1 else cKDTree(P[sel])).query_pairs(rmax, output_type="ndarray")
        if not len(pr):
            continue
        i, j = sel[pr[:, 0]], sel[pr[:, 1]]; del pr
        ok = np.linalg.norm(P[i] - P[j], axis=1) <= (R[i] + R[j]) * s; i, j = i[ok], j[ok]
        o1 = orient(a[i], b[i], a[j]); o2 = orient(a[i], b[i], b[j]); o3 = orient(a[j], b[j], a[i]); o4 = orient(a[j], b[j], b[i])
        x = (o1 != o2) & (o3 != o4); hit[i[x]] = True; hit[j[x]] = True
    return float(hit.mean())


def measure(db: str, tiled: str | None = None, nv: int = NV_DEFAULT, T: float = T_DEFAULT, time_limit: float = 900.0,
            seed: int = 1, keep_windows: bool = False, log=None) -> dict:
    t0 = time.time(); log = log or (lambda m: None)
    tiled = tiled or db + ".tiled"
    src = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
    st = json.loads(src.execute("SELECT data FROM stats ORDER BY id LIMIT 1").fetchone()[0]); src.close()
    lz = st["layer_zoom"]; ml = len(lz) - 1
    con = sqlite3.connect(f"file:{tiled}?mode=ro", uri=True)
    meta = dict(con.execute("SELECT key, value FROM meta"))
    x0, x1, y0, y1 = json.loads(meta["world"]); g = json.loads(meta["g_L"])
    W = max(x1 - x0, y1 - y0)

    # 窓の中心の候補: 層 min(6, ml) の全ノード（viewer の /api/nodes に世界全体の矩形を渡したのと同じ行の順）
    cl = min(CENTER_LAYER, ml)
    cen = window_nodes(con, g, cl, x0, x1, y0, y1, 10_000_000)
    cen = [(float(r[0]), float(r[1])) for r in cen]
    # 窓を先に全部決める（乱数の消費は measure.py と同じ順。問い合わせの結果に依らない）
    rnd = random.Random(seed); plan = {L: [] for L in range(2, ml + 1)}
    for L in range(2, ml + 1):
        side = W / lz[L]
        for _ in range(nv):
            cx, cy = rnd.choice(cen); cx += rnd.uniform(-side, side) * 0.25; cy += rnd.uniform(-side, side) * 0.25
            plan[L].append((cx - side / 2, cx + side / 2, cy - side / 2, cy + side / 2))
    # 層をまたいで順に回す（時間で打ち切っても層が偏らない）
    order = [(L, k) for k in range(nv) for L in range(2, ml + 1)]
    per = {s: [] for s in S}; per_layer = {}; kept = {}; n_small = n_big = n_done = 0; partial = False
    for L, k in order:
        if time.time() - t0 > time_limit:
            partial = True; break
        bx1, bx2, by1, by2 = plan[L][k]
        a = window_nodes(con, g, L, bx1, bx2, by1, by2, ROW_CAP); n_done += 1
        if a is None: n_big += 1; continue
        if len(a) < MIN_NODES: n_small += 1; continue
        P = a[:, :2]; R = a[:, 2]; A = a[:, 3]
        fr = [cross(P, R, A, s) for s in S]
        for s, f in zip(S, fr): per[s].append(f)
        per_layer.setdefault(L, []).append(fr[0])
        if keep_windows:
            kept.setdefault(str(L), []).append({"n": len(a), "x": P[:, 0].tolist(), "y": P[:, 1].tolist(), "r": R.tolist(), "a": A.tolist()})
    con.close()
    nwin = len(per[1])
    med = {s: (float(np.median(per[s])) if nwin else None) for s in S}
    ok = [s for s in S if med[s] is not None and med[s] <= T]
    scale = (max(ok) if ok else min(S)) if nwin else None
    secs = round(time.time() - t0, 1)
    res = {
        "format": FORMAT, "db": os.path.basename(db), "node_scale": scale, "threshold": T, "windows": nwin,
        "windows_planned": len(order), "windows_queried": n_done, "windows_small": n_small, "windows_too_big": n_big,
        "partial": partial, "time_limit_s": time_limit, "secs": secs, "maxlayer": ml, "seed": seed, "per_window": nv,
        "median": {str(s): med[s] for s in S},
        "median_by_layer_1x": {str(L): float(np.median(v)) for L, v in sorted(per_layer.items())},
        "measured_at": datetime.date.today().isoformat(),
    }
    if scale is not None:
        res["basis"] = (f"画面の窓ごとに他のノードと交わるノードの割合の中央値が {T} 以下になる最大の倍率"
                        f"（1× で {med[1]:.3f}、{scale}× で {med[scale]:.3f}、窓 {nwin}"
                        + (f"、時間の上限 {time_limit:.0f} 秒で打ち切り" if partial else "") + "）")
    if keep_windows:
        res["layers"] = kept
    log(f"{res['db']}: 倍率 {scale}（窓 {nwin}/{len(order)}、{secs} 秒" + ("、打ち切り" if partial else "") + "）")
    return res


# ── manifest の display.node_scale ──
AUTO_KEYS = ("node_scale", "node_scale_basis", "node_scale_at", "node_scale_by")


def compose_display(old: dict | None, user: float | None, measured: dict | None) -> dict | None:
    """manifest の display を作る。
      user（--node-scale で利用者が明示した値）があればそれ。
      無ければ、前の manifest に手で書かれた値（node_scale があって node_scale_basis も node_scale_by も無い）を残す。
      それも無ければ測った値（measured。1 なら書かない）。測っていなければ前の値をそのまま（以前の道具が書いたもの）。
    display の他の鍵は残す。空になれば None"""
    disp = dict(old or {})
    # 手で書いた値: node_scale があって、測った根拠（basis）も書いた者（by）も無い。by=user は --node-scale の値で、
    #   今の state に無ければ消された（auto に戻した）ということなので残さない
    hand = "node_scale" in disp and "node_scale_basis" not in disp and "node_scale_by" not in disp
    if user is not None:
        for k in AUTO_KEYS: disp.pop(k, None)
        disp.update(node_scale=user, node_scale_by="user")
    elif hand:
        pass
    elif measured and measured.get("node_scale") is not None:
        for k in AUTO_KEYS: disp.pop(k, None)
        s = measured["node_scale"]
        if s < 1:
            disp.update(node_scale=s, node_scale_basis=measured.get("basis"), node_scale_at=measured.get("measured_at"), node_scale_by="prep")
    return disp or None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("db")
    ap.add_argument("--tiled", default=None, help="既定 <db>.tiled")
    ap.add_argument("--out", default=None, help="結果の JSON")
    ap.add_argument("--time-limit", type=float, default=900.0, help="秒（既定 900）。超えたらそこまでの窓で決める")
    ap.add_argument("--threshold", type=float, default=T_DEFAULT)
    ap.add_argument("--per-layer", type=int, default=NV_DEFAULT, help="層ごとの窓の数（既定 12）")
    ap.add_argument("--keep-windows", action="store_true", help="窓の点も JSON に入れる（照合用）")
    a = ap.parse_args()
    res = measure(a.db, a.tiled, a.per_layer, a.threshold, a.time_limit, keep_windows=a.keep_windows,
                  log=lambda m: print(f"[nodescale] {m}", file=sys.stderr, flush=True))
    print(json.dumps({k: res[k] for k in ("db", "node_scale", "windows", "partial", "secs")}, ensure_ascii=False))
    if a.out:
        tmp = a.out + ".part"
        with open(tmp, "w") as f: json.dump(res, f, ensure_ascii=False, indent=1)
        os.replace(tmp, a.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
