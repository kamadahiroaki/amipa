#!/usr/bin/env python3
"""横軸の対立の列（xcol）と孤立した錨の置き直し（12-18、trav_build 3f・3g、trav_cols.py）の試験。test_trav_core.py の合成のグラフ（株ごとの SNP・逆位・転座・重複）で数十秒。

守るもの:
  ・どのパスも 1 つの列に 2 つの異なるノードを置かない（列は「1 本のパスが 2 つとも通ることが無い」対立だけをまとめる）
  ・xcol は 0 から始まり 1 ずつ増える（単調）・1 列の x は trav_cols.MAXRUN 個まで・同じ列のノードは塩基長が同じ
  ・xbp は列ごと（同じ列の x は同じ累積 bp、xbp[R] ＝ 列の塩基長の和）
  ・SNP の対立がまとまる（合成のグラフで 2 個以上の列がある）
  ・--allele-cols 0 なら xcol は x と同じで、xbp は以前の x ごとの累積
  ・孤立した錨の検出（stray_events）が、両隣が隣り合うのにその錨だけが遠い所を拾う
`amipa/tests/run.sh format` から呼ばれる。
"""
import os, sqlite3, subprocess, sys, tempfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PREP = os.path.join(HERE, "..", "..", "prep", "amipa_prep")
sys.path.insert(0, HERE); sys.path.insert(0, PREP)
from test_trav_core import build  # noqa: E402
from trav_arrays import get_array  # noqa: E402

FAIL = []
def check(cond, label, detail=""):
    print(f"  {'OK  ' if cond else 'NG  '}{label}{('  ' + str(detail)) if not cond else ''}")
    if not cond: FAIL.append(label)


def run(D, out, extra=()):
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", NUMBA_NUM_THREADS="1")
    p = subprocess.run([sys.executable, os.path.join(PREP, "trav_build.py"), "--distill", D, "--seed-ref", "REF", "--out", out, "--workers", "1", *extra],
                       env=env, capture_output=True, text=True)
    if p.returncode != 0: print(p.stderr[-3000:])
    return p.returncode == 0


def main():
    print("[trav_cols] 横軸の対立の列と孤立した錨")
    import trav_cols as TCOL
    xv = np.array([10, 11, 12, 400, 13, 14, 15, 16], np.int64)
    ex, et = TCOL.stray_events(xv, 10)
    check(ex.tolist() == [400] and et.tolist() == [12], "stray_events が孤立した錨（x 400、両隣 12・13）を拾う", (ex, et))
    ex2, _ = TCOL.stray_events(np.array([10, 11, 400, 401, 402, 12, 13], np.int64), 10)
    check(ex2.size == 0, "stray_events は連なり（片）の移動を孤立と見なさない", ex2)
    with tempfile.TemporaryDirectory() as td:
        D = os.path.join(td, "g.db.distill"); build(D)
        ok = run(D, f"{td}/a.trav"); check(ok, "trav_build が通る")
        ok0 = run(D, f"{td}/b.trav", ["--allele-cols", "0"]); check(ok0, "trav_build --allele-cols 0 が通る")
        if not ok: return finish()
        c = sqlite3.connect(f"{td}/a.trav")
        xcol = np.asarray(get_array(c, "xcol"), np.int64); xbp = np.asarray(get_array(c, "xbp"), np.int64)
        dox = np.asarray(get_array(c, "dense_of_x"), np.int64); X = np.asarray(get_array(c, "x_of_dense"), np.int64); bp = np.asarray(get_array(c, "bp"), np.int64)
        R = dox.size
        check(xcol.size == R and xcol[0] == 0 and np.all(np.diff(xcol) >= 0) and np.all(np.diff(xcol) <= 1), "xcol は 0 から 1 ずつ増える")
        sz = np.bincount(xcol); check(sz.max() <= TCOL.MAXRUN, "1 列の x は MAXRUN 個まで", sz.max())
        bpx = bp[dox]; first = np.r_[0, np.flatnonzero(np.diff(xcol)) + 1]
        check(np.all(bpx == np.repeat(bpx[first], sz)), "同じ列のノードは塩基長が同じ")
        check(np.all(xbp[:R] == np.repeat(xbp[first], sz)) and xbp[R] == int(bpx[first].sum()), "xbp は列ごと（同じ列は同じ累積 bp）")
        check(int((sz >= 2).sum()) > 0, "SNP の対立がまとまる（2 個以上の列がある）", int((sz >= 2).sum()))
        tok = np.load(f"{D}/p_tok.npy"); off = np.load(f"{D}/p_off.npy"); bad = 0; nb = []
        for pi in range(off.size - 1):
            t = np.unique(tok[off[pi]:off[pi + 1]]); x = X[t]; x = x[x >= 0]; cc = xcol[x]
            if np.unique(cc).size != cc.size: bad += 1; nb.append(pi)
        check(bad == 0, "どのパスも 1 つの列に 2 つのノードを置かない", f"{bad} パス（{nb[:5]}）")
        if ok0:
            c0 = sqlite3.connect(f"{td}/b.trav"); xc0 = np.asarray(get_array(c0, "xcol"), np.int64); xb0 = np.asarray(get_array(c0, "xbp"), np.int64)
            d0 = np.asarray(get_array(c0, "dense_of_x"), np.int64); b0 = np.asarray(get_array(c0, "bp"), np.int64)
            check(np.array_equal(xc0, np.arange(d0.size)) and np.array_equal(xb0, np.r_[0, np.cumsum(b0[d0])]), "--allele-cols 0 は x ごとの列と累積 bp")
    return finish()


def finish():
    print("[trav_cols] " + ("NG: " + ", ".join(FAIL) if FAIL else "OK"))
    sys.exit(1 if FAIL else 0)


if __name__ == "__main__":
    main()
