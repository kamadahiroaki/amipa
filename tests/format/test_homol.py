#!/usr/bin/env python3
"""相同な組の索引（prep homol.py、<db>.homol）の単体試験。小さな合成のグラフで数秒。

守るもの:
  ・同じ配列を持つ 2 つの葉（レイアウトで近い）がリンクになり、向き（正 / 逆相補）が正しい
  ・距離の上限 R_L より遠い組はリンクにならない
  ・links_t は 1 本を両端のタイルに 1 行ずつ持ち、mkey が .tiled と同じ式、id・oid・座標・名前が端に合う
  ・上の層の対の best は子孫の層の対の score 以上（下の層の証拠を集める）
  ・Rust core（homol_core）があれば、Python（numba）の経路と出力が一致する

`amipa/tests/run.sh format` から呼ばれる。
"""
import json, os, sqlite3, subprocess, sys, tempfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PREP = os.path.join(HERE, "..", "..", "prep", "amipa_prep")
sys.path.insert(0, PREP)
import ncol as ncolmod  # noqa: E402

FAIL = []
def check(cond, label, detail=""):
    print(f"  {'OK  ' if cond else 'NG  '}{label}{('  ' + str(detail)) if detail and not cond else ''}")
    if not cond: FAIL.append(label)

RC = str.maketrans("ACGT", "TGCA")
rc = lambda s: s.translate(RC)[::-1]
SH = 1 << 40


def build(td):
    rng = np.random.default_rng(3)
    rs = lambda n: "".join("ACGT"[i] for i in rng.integers(0, 4, n))
    rep = rs(400)
    # 葉 1..8。1 と 2 は同じ配列（近い）、3 は 1 の逆相補（近い）、4 は 1 と同じ配列だが遠い、5..8 はばらばら
    seqs = {1: rs(50) + rep + rs(50), 2: rs(30) + rep + rs(30), 3: rc(rep) + rs(40), 4: rs(20) + rep,
            5: rs(500), 6: rs(500), 7: rs(500), 8: rs(500)}
    N = 8
    D = os.path.join(td, "g.db.distill"); os.makedirs(D)
    sid = np.arange(1, N + 1, dtype=np.int32)
    np.save(f"{D}/s_id.npy", sid); np.save(f"{D}/id_map.npy", np.arange(1, N + 1, dtype=np.int64))
    np.save(f"{D}/s_bp.npy", np.array([len(seqs[i]) for i in sid], np.int32))
    open(f"{D}/s_seq.bin", "wb").write("".join(seqs[i] for i in sid).encode())
    np.save(f"{D}/s_seq_off.npy", np.r_[0, np.cumsum([len(seqs[i]) for i in sid])].astype(np.int64))
    # 木: 層 2 = 葉 8、層 1 = G1(1,2) G2(3,5) G3(4,6) G4(7,8)、層 0 = S1(G1,G2) S2(G3,G4)
    leaf_xy = {1: (0.10, 0.50), 2: (0.11, 0.50), 3: (0.12, 0.51), 5: (0.13, 0.52), 4: (0.90, 0.50), 6: (0.91, 0.51), 7: (0.50, 0.90), 8: (0.51, 0.91)}
    l1 = {1: [1, 2], 2: [3, 5], 3: [4, 6], 4: [7, 8]}
    l0 = {1: [1, 2], 2: [3, 4]}
    rows = []   # (layer, name, parent, x, y)
    for s_, gs in l0.items():
        xs = [np.mean([leaf_xy[v][0] for v in l1[g]]) for g in gs]; ys = [np.mean([leaf_xy[v][1] for v in l1[g]]) for g in gs]
        rows.append((0, 2 * SH + s_, -1, float(np.mean(xs)), float(np.mean(ys))))
    par1 = {g: s_ for s_, gs in l0.items() for g in gs}
    for g, vs in l1.items():
        rows.append((1, SH + g, 2 * SH + par1[g], float(np.mean([leaf_xy[v][0] for v in vs])), float(np.mean([leaf_xy[v][1] for v in vs]))))
    par2 = {v: g for g, vs in l1.items() for v in vs}
    for v in range(1, N + 1):
        rows.append((2, v, SH + par2[v], leaf_xy[v][0], leaf_xy[v][1]))
    n = len(rows)
    layers = [[0, 1, 2], [1, 3, 4], [2, 7, N]]
    w = ncolmod.Writer(os.path.join(td, "g.db.ncol"), n, layers, {"by": "test"})
    w.put("layer_index", np.array([r[0] for r in rows], np.int16)); w.put("node_name", np.array([r[1] for r in rows], np.int64))
    w.put("parent_name", np.array([r[2] for r in rows], np.int64)); w.put("xCoord", np.array([r[3] for r in rows])); w.put("yCoord", np.array([r[4] for r in rows]))
    for c in ("ref_contig_id", "ref_bp", "ref_bp_end", "ref_multi"):
        w.put(c, np.full(n, -1))
    w.close()
    open(os.path.join(td, "g.db"), "wb").close()
    t = sqlite3.connect(os.path.join(td, "g.db.tiled"))
    t.execute("CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT)"); t.execute("INSERT INTO meta VALUES ('g_L', ?)", (json.dumps([2, 3, 4]),)); t.commit(); t.close()
    return rows


def run(td, out, extra):
    env = dict(os.environ, AMIPA_REQUIRE_CORES="0")
    # 葉の間隔は 0.01 前後。rmult 10 で R ≈ 0.1: 1-2-3 は届き、4 は遠い。最小の k-mer 数・score は小さな試験に合わせて下げる
    cmd = [sys.executable, os.path.join(PREP, "homol.py"), "--db", os.path.join(td, "g.db"), "--out", out, "--k", "19",
           "--rmult", "10", "--min-kmers", "4", "--min-score", "3", "--threads", "2"] + extra
    return subprocess.run(cmd, capture_output=True, text=True, env=env)


with tempfile.TemporaryDirectory() as td:
    rows = build(td)
    po = os.path.join(td, "py.homol")
    r = run(td, po, ["--py"])
    check(r.returncode == 0, "Python の経路で作れる", r.stderr[-800:])
    c = sqlite3.connect(po)
    meta = {k: json.loads(v) for k, v in c.execute("SELECT key, value FROM meta")}
    check(meta.get("format") == "homol-v4", "形式 homol-v4", meta.get("format"))
    L2 = {(a_, b_): (ori, sc, m) for a_, b_, ori, sc, m in c.execute("SELECT a_name, b_name, ori, score, m FROM links WHERE layer=2")}
    def has(a_, b_, ori):
        return any(o == ori for (x, y), (o, _, _) in L2.items() if {x, y} == {a_, b_})
    check(has("n1", "n2", 0), "同じ配列の近い葉は正向きのリンク", L2)
    check(has("n1", "n3", 1) and has("n2", "n3", 1), "逆相補の近い葉は逆向きのリンク", L2)
    check(not any("n4" in k for k in L2), "遠い葉（R より先）はリンクにならない", L2)
    t_rows = c.execute("SELECT layer, mkey, lid, side, id, oid, x, y, ox, oy, name, oname FROM links_t").fetchall()
    nl = c.execute("SELECT count(*) FROM links").fetchone()[0]
    check(len(t_rows) == 2 * nl, "1 本を両端に 1 行ずつ", (len(t_rows), nl))
    sys.path.insert(0, PREP)
    from homol import mkey_of
    gL = [2, 3, 4]
    okk = all(int(mkey_of(np.array([x], np.float32), np.array([y], np.float32), gL[L])[0]) == mk for L, mk, _, _, _, _, x, y, *_ in t_rows)
    check(okk, "mkey が .tiled と同じ式（端の座標・その層の g）")
    byid = {i + 1: rr for i, rr in enumerate(rows)}
    okid = all(abs(byid[i][3] - x) < 1e-6 and abs(byid[o][3] - ox) < 1e-6 and
               (("n", "G", "S")[byid[i][1] >> 40] + str(byid[i][1] & (SH - 1))) == nm for L, _, _, _, i, o, x, y, ox, oy, nm, onm in t_rows)
    check(okid, "id・oid が本体の rowid、座標と名前が端に合う")
    up = c.execute("SELECT min(best - score) FROM links").fetchone()[0]
    check(up is not None and up >= 0, "best >= score")
    sc2 = max(v[1] for v in L2.values()) if L2 else 0
    b1 = c.execute("SELECT max(best) FROM links WHERE layer=1").fetchone()[0]
    check(b1 is not None and b1 >= sc2 - 1e-9, "上の層の best は下の層の score 以上（証拠を集める）", (b1, sc2))
    c.close()
    try:
        import homol_core  # noqa: F401
        has_core = True
    except ImportError:
        has_core = False
    if has_core:
        ro = os.path.join(td, "rust.homol")
        r = run(td, ro, [])
        check(r.returncode == 0, "Rust core で作れる", r.stderr[-800:])
        a = sqlite3.connect(po).execute("SELECT * FROM links_t ORDER BY layer, mkey, lid, side").fetchall()
        b = sqlite3.connect(ro).execute("SELECT * FROM links_t ORDER BY layer, mkey, lid, side").fetchall()
        check(a == b, "Rust と Python の出力が同じ", (len(a), len(b)))
    else:
        print("  --  homol_core が無いので Rust との比較は飛ばす")

print("test_homol:", "OK" if not FAIL else f"NG {FAIL}")
sys.exit(1 if FAIL else 0)
