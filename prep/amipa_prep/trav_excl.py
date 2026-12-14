#!/usr/bin/env python3
"""除外コンティグの通過 <db>.excl（2026-11-22、trav 段の後）。Linear のコンティグの道筋が「同じ株の除外コンティグ（冗長として行に出さないもの）も
そこを通る」を、distill を読まずに引くため。

使い方: trav_excl.py <db>.trav <db>.distill <out>.excl [--gap-frac 0.0002] [--min-anch 10]
続けて trav_cnv.py で <out の .excl を .cnv に替えた名前> を作る（AMIPA_CNV=0 で作らない）。

.trav の paths で excluded=1 のパスごとに、トークンを順にたどって錨（kind 1・2 で x を持つトークン）の合意座標 x を並べ、隣の錨との x の差が
gap（全体の座標数 R × gap-frac、下限 50）を超える所で区切った連続区間を 1 行にする（向き＝区間の x の始まりと終わりの大小）。錨が min-anch 未満の区間は捨てる。
コンティグ上の位置 c0..c1 は p_start（W 行の SeqStart）＋そのトークンまでの bp。

ファイル: SQLite。excl(pid, hid, x0, x1, dir, c0, c1, nanch)、索引 (hid, x0)、meta(key, value)（trav_size＝作った時の .trav の大きさ。読み手は合わなければ使わない）。
"""
import argparse, os, sqlite3, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from trav_arrays import get_array

ap = argparse.ArgumentParser(); ap.add_argument("trav"); ap.add_argument("distill"); ap.add_argument("out")
ap.add_argument("--gap-frac", type=float, default=0.0002); ap.add_argument("--min-anch", type=int, default=10)
a = ap.parse_args(); t0 = time.time()
def log(m): print(f"[{time.time()-t0:7.1f}s] {m}", flush=True)
tr = sqlite3.connect(f"file:{a.trav}?mode=ro", uri=True)
meta = dict(tr.execute("SELECT key, value FROM meta")); R = int(meta.get("R", 0) or 0)
X = get_array(tr, "x_of_dense").astype(np.int64); K = get_array(tr, "kind"); BP = get_array(tr, "bp")
if BP is None:
    sid = np.load(f"{a.distill}/s_id.npy").astype(np.int64); sbp = np.load(f"{a.distill}/s_bp.npy")
    BP = np.zeros(len(X), np.int64); ok = (sid >= 0) & (sid < len(X)); BP[sid[ok]] = sbp[ok]
BP = BP.astype(np.int64); isA = ((K == 1) | (K == 2)) & (X >= 0)
try: p_start = np.load(f"{a.distill}/p_start.npy")
except Exception: p_start = None
p_off = np.load(f"{a.distill}/p_off.npy"); p_tok = np.load(f"{a.distill}/p_tok.npy", mmap_mode="r")
ex = tr.execute("SELECT pid, hid FROM paths WHERE excluded = 1 ORDER BY pid").fetchall()
gap = max(50, int(R * a.gap_frac)) if R else 200
log(f"除外パス {len(ex):,}  R {R:,}  区切りの x の差 {gap:,}")
tmp = a.out + ".tmp"
if os.path.exists(tmp): os.remove(tmp)
db = sqlite3.connect(tmp); db.execute("PRAGMA journal_mode=OFF"); db.execute("PRAGMA synchronous=OFF")
db.execute("CREATE TABLE excl(pid INTEGER, hid INTEGER, x0 INTEGER, x1 INTEGER, dir INTEGER, c0 INTEGER, c1 INTEGER, nanch INTEGER)")
db.execute("CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT)")
nrow = 0; ntok = 0
for pid, hid in ex:
    off = int(p_off[pid]); end = int(p_off[pid + 1]) if pid + 1 < len(p_off) else len(p_tok)
    tk = np.asarray(p_tok[off:end], dtype=np.int64); ntok += len(tk)
    if not len(tk): continue
    cum = np.zeros(len(tk) + 1, np.int64); np.cumsum(BP[tk], out=cum[1:]); cum += int(p_start[pid]) if p_start is not None else 0
    idx = np.nonzero(isA[tk])[0]
    if len(idx) < a.min_anch: continue
    xs = X[tk[idx]]
    cut = np.nonzero(np.abs(np.diff(xs)) > gap)[0] + 1
    for s, e in zip(np.r_[0, cut], np.r_[cut, len(idx)]):
        if e - s < a.min_anch: continue
        xa, xb = int(xs[s]), int(xs[e - 1]); i0, i1 = int(idx[s]), int(idx[e - 1])
        db.execute("INSERT INTO excl VALUES (?, ?, ?, ?, ?, ?, ?, ?)", (pid, hid, min(xa, xb), max(xa, xb), 1 if xb >= xa else -1, int(cum[i0]), int(cum[i1 + 1]), int(e - s))); nrow += 1
db.execute("CREATE INDEX excl_hx ON excl(hid, x0)")
db.executemany("INSERT INTO meta VALUES (?, ?)", [("format", "1"), ("gap", str(gap)), ("min_anch", str(a.min_anch)), ("trav_size", str(os.path.getsize(a.trav))), ("built", time.strftime("%Y-%m-%d %H:%M:%S"))])
db.commit(); db.close(); os.replace(tmp, a.out)
log(f"済: 行 {nrow:,}（トークン {ntok:,}）  {os.path.getsize(a.out) / 1e6:.2f} MB → {a.out}")
# 12-14（cnv-linear）: 続けて Linear のコピー数 <db>.cnv（trav_cnv.py。段の鍵を変えないためここで呼ぶ。既存の出力一式は upgrade --only cnv）
if a.out.endswith(".excl") and os.environ.get("AMIPA_CNV", "1") != "0":
    import subprocess
    subprocess.run([sys.executable, os.path.join(os.path.dirname(os.path.abspath(__file__)), "trav_cnv.py"), a.trav, a.distill, a.out[:-len(".excl")] + ".cnv"], check=True)
