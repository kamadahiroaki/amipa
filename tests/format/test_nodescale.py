#!/usr/bin/env python3
"""既定のノードの長さ（prep node_scale.py、manifest の display.node_scale）の単体試験。合成のデータで数秒。

守るもの:
  ・交差の割合 cross が、全部の対を総当たりで調べた値と一致する（帯に分けて数える経路でも同じ）
  ・小さな DB ＋ .tiled から measure が窓を読み、倍率を決める（密なグラフは 1 より小さく、疎なグラフは 1）
  ・compose_display: --node-scale の値 > 手で書いた値 > 測った値。測った値が 1 なら書かない。他の鍵は残す

`amipa/tests/run.sh format` から呼ばれる。scipy が無ければ cross・measure の部分は SKIP。
"""
import json, os, sqlite3, sys, tempfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "prep", "amipa_prep"))
import node_scale as ns  # noqa: E402

FAIL = []
def check(cond, label, detail=""):
    print(f"  {'OK  ' if cond else 'NG  '}{label}{('  ' + str(detail)) if detail and not cond else ''}")
    if not cond: FAIL.append(label)


def brute(P, R, A, s):
    U = np.c_[np.cos(A), np.sin(A)] * (R * s)[:, None]; a = P - U; b = P + U; n = len(P); hit = np.zeros(n, bool)
    def o(p, q, r): return np.sign((q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0]))
    for i in range(n):
        for j in range(i + 1, n):
            if np.linalg.norm(P[i] - P[j]) > (R[i] + R[j]) * s: continue
            if o(a[i], b[i], a[j]) != o(a[i], b[i], b[j]) and o(a[j], b[j], a[i]) != o(a[j], b[j], b[i]):
                hit[i] = hit[j] = True
    return hit.mean()


def make_db(td, name, pts):
    """本体（stats だけ）と .tiled（meta・nodes_t・nodes_big）を作る。pts = {層: (x, y, r, ang) の配列}"""
    db = os.path.join(td, name + ".db"); ml = max(pts)
    lz = [1.0, 1.0] + [2.0 ** (L - 1) for L in range(2, ml + 1)]
    c = sqlite3.connect(db); c.execute("CREATE TABLE stats(id INTEGER PRIMARY KEY, data TEXT)")
    c.execute("INSERT INTO stats VALUES(1, ?)", (json.dumps({"layer_zoom": lz}),)); c.commit(); c.close()
    g = [max(0, min(30, int(round(np.log2(2.5 * z))))) for z in lz]
    t = sqlite3.connect(db + ".tiled")
    t.executescript("CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT);"
                    "CREATE TABLE nodes_t(layer INTEGER, mkey INTEGER, id INTEGER, x REAL, y REAL, r REAL, ang REAL, PRIMARY KEY(layer, mkey, id)) WITHOUT ROWID;"
                    "CREATE TABLE nodes_big(layer INTEGER, id INTEGER, x REAL, y REAL, r REAL, ang REAL, PRIMARY KEY(layer, id)) WITHOUT ROWID;")
    t.executemany("INSERT INTO meta VALUES(?,?)", [("schema", "tiled-v4"), ("world", json.dumps([0.0, 1.0, 0.0, 1.0])), ("g_L", json.dumps(g))])
    nid = 0
    for L, arr in pts.items():
        n = 1 << g[L]
        for x, y, r, an in arr:
            nid += 1
            if r * n > 1:   # タイルより大きいノードは nodes_big（tile_index.py と同じ扱い）
                t.execute("INSERT INTO nodes_big VALUES(?,?,?,?,?,?)", (L, nid, x, y, r, an))
            else:
                tx, ty = min(n - 1, int(x * n)), min(n - 1, int(y * n))
                t.execute("INSERT INTO nodes_t VALUES(?,?,?,?,?,?,?)", (L, ns._morton(tx, ty), nid, x, y, r, an))
    t.commit(); t.close()
    return db


def main():
    print("test_nodescale")
    # compose_display（scipy 不要）
    m = {"node_scale": 0.4, "basis": "b", "measured_at": "2026-12-11"}
    d = ns.compose_display(None, None, m)
    check(d == {"node_scale": 0.4, "node_scale_basis": "b", "node_scale_at": "2026-12-11", "node_scale_by": "prep"}, "測った値を書く", d)
    check(ns.compose_display(None, None, dict(m, node_scale=1)) is None, "測った値が 1 なら書かない")
    check(ns.compose_display({"node_scale": 0.3, "node_scale_basis": "x", "foo": 1}, None, dict(m, node_scale=1)) == {"foo": 1},
          "前の測った値は新しい測定で置き換わる（1 なら消える）・他の鍵は残す")
    check(ns.compose_display({"node_scale": 0.7}, None, m) == {"node_scale": 0.7}, "手で書いた値（根拠なし）は残す")
    check(ns.compose_display({"node_scale": 0.7}, 0.2, m) == {"node_scale": 0.2, "node_scale_by": "user"}, "--node-scale が最優先")
    check(ns.compose_display({"node_scale": 0.2, "node_scale_by": "user"}, None, m)["node_scale"] == 0.4, "--node-scale を消したら測った値に戻る")
    check(ns.compose_display({"node_scale": 0.3, "node_scale_basis": "old"}, None, None)["node_scale"] == 0.3, "測っていなければ前の値のまま")

    try:
        import scipy  # noqa: F401
    except ImportError:
        print("  SKIP  scipy が無いので cross・measure は試さない")
        return 1 if FAIL else 0

    rng = np.random.default_rng(7)
    for trial in range(3):
        n = 300
        P = rng.random((n, 2)); R = rng.uniform(0.005, 0.05, n); A = rng.uniform(0, np.pi, n)
        for s in (1, 0.5, 0.2):
            ref = brute(P, R, A, s); v1 = ns.cross(P, R, A, s)
            old = ns.PAIR_CHUNK; ns.PAIR_CHUNK = 50; v2 = ns.cross(P, R, A, s); ns.PAIR_CHUNK = old
            check(v1 == ref and v2 == ref, f"cross が総当たりと一致（試行 {trial}、s={s}、帯に分けても）", (ref, v1, v2))

    with tempfile.TemporaryDirectory() as td:
        # 密: 各層で長い棒がランダムな向きに密集（交わる）。疎: 短い棒が格子に整列
        dense = {L: [(x, y, 0.02 / 2 ** (L - 2), a) for x, y, a in zip(rng.random(4000), rng.random(4000), rng.uniform(0, np.pi, 4000))] for L in range(2, 6)}
        sparse = {L: [((i + .5) / 40, (j + .5) / 40, 0.002 / 2 ** (L - 2), 0.0) for i in range(40) for j in range(40)] for L in range(2, 6)}
        rd = ns.measure(make_db(td, "dense", dense), time_limit=60)
        rs = ns.measure(make_db(td, "sparse", sparse), time_limit=60)
        check(rd["windows"] > 0 and rd["node_scale"] is not None and rd["node_scale"] < 1, "密なグラフは 1 より小さい", rd.get("node_scale"))
        check(rs["windows"] > 0 and rs["node_scale"] == 1, "疎なグラフは 1", rs.get("node_scale"))
        check(rd["median"][str(rd["node_scale"])] <= ns.T_DEFAULT, "選んだ倍率の中央値は閾値以下")
        r0 = ns.measure(os.path.join(td, "dense.db"), time_limit=0)
        check(r0["partial"] and r0["windows"] == 0 and r0["node_scale"] is None, "時間の上限 0 なら窓を読まずに打ち切る", r0)
    return 1 if FAIL else 0


if __name__ == "__main__":
    sys.exit(main())
