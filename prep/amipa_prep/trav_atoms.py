#!/usr/bin/env python3
"""原子ごとの株の通過の回数（viewer の /api/trav/atoms）を前計算する（2026-11-25、linear-fast）。

viewer は Linear を開くたびに .trav の表を x0 の順に全部引いて数えていた（ヒト v2 で cold 4〜38 秒、応答 37 MB）。
ここで同じ規則で計算し、<db>.travx の表 atom_stats(minanch, z) に zlib で縮めた JSON（応答そのもの）として置く。
viewer は minanch が一致すればそれを返し、無ければ従来どおりその場で計算する（古い DB）。

規則は viewer/backend/src/trav.ts の travAtomStats・repsByHap の写し（片方を直したらもう片方も直す）:
  原子ごとに、その原子に関わる通過（原子の幅の半分以上と重なる、または原子に収まる）を株ごとに x の順に見て、
  既に数えた範囲と 50% 以上重なるものだけを「もう 1 回」と数える。反復（reps）の裏付けが無い再訪は 1 回に戻す。
  tangled ＝ ntangle > 0.3 × max(1, 株の数)、nhap2 ＝ tangled なら 0、でなければ 2 回以上の株の数。

使い方（単体）: trav_atoms.py <db>.trav <db>.travx [--minanch 50]   （.travx に atom_stats を足す・置き換える）
"""
import json, math, sqlite3, sys, zlib, argparse
from collections import defaultdict

ATOMS_MINANCH = 50   # viewer の既定（Min anchors）


def _jround(v):   # JavaScript の Math.round（.5 は +∞ 側へ）
    return math.floor(v + 0.5)


def compute(tr: sqlite3.Connection, minanch: int = ATOMS_MINANCH) -> str:
    atoms = tr.execute("SELECT * FROM atoms ORDER BY x0").fetchall()
    acols = [c[1] for c in tr.execute("PRAGMA table_info(atoms)")]
    ai = {c: i for i, c in enumerate(acols)}
    rows = tr.execute("SELECT hid, x0, x1, nanch FROM trav WHERE nanch >= ? ORDER BY x0", (minanch,)).fetchall()
    # repsByHap: 反復の区間を属する通過の座標に比例で写す（hid → [(r0, r1)] を r0 の順）
    rb = defaultdict(list)
    for hid, i0, i1, tx0, tx1, ti0, ti1, d in tr.execute(
            "SELECT r.hid, r.i0, r.i1, t.x0 AS tx0, t.x1 AS tx1, t.i0 AS ti0, t.i1 AS ti1, t.dir FROM reps r JOIN trav t ON t.pid = r.pid AND t.i0 <= r.i1 AND t.i1 >= r.i0"):
        L = max(1, ti1 - ti0); f0 = max(0.0, min(1.0, (i0 - ti0) / L)); f1 = max(0.0, min(1.0, (i1 - ti0) / L))
        a0, a1 = (f0, f1) if d >= 0 else (1 - f1, 1 - f0)
        rb[hid].append((_jround(tx0 + a0 * (tx1 - tx0)), _jround(tx0 + a1 * (tx1 - tx0))))
    for v in rb.values(): v.sort(key=lambda p: p[0])

    def has_rep(hid, ax0, ax1):
        for r0, r1 in rb.get(hid, ()):
            if r0 > ax1: break
            if r1 >= ax0: return True
        return False

    out = []; j = 0
    for a in atoms:
        ax0, ax1 = a[ai["x0"]], a[ai["x1"]]
        counts = {}; seen = defaultdict(list)
        while j < len(rows) and rows[j][2] < ax0: j += 1
        k = j
        while k < len(rows) and rows[k][1] <= ax1:
            hid, x0, x1, _ = rows[k]; k += 1
            ov = min(x1, ax1) - max(x0, ax0) + 1
            if not (ov >= 0.5 * (ax1 - ax0 + 1) or (x0 >= ax0 and x1 <= ax1)): continue
            rs = seen[hid]; dup = False
            for s0, s1 in rs:
                o2 = min(s1, x1) - max(s0, x0) + 1
                if o2 >= 0.5 * min(s1 - s0 + 1, x1 - x0 + 1): dup = True; break
            if dup or not rs: counts[hid] = counts.get(hid, 0) + 1
            rs.append((x0, x1))
        for hid in list(counts):
            if counts[hid] >= 2 and not has_rep(hid, ax0, ax1): counts[hid] = 1
        v = list(counts.values()); nhap = len(v)
        nt = a[ai["ntangle"]] if "ntangle" in ai and a[ai["ntangle"]] is not None else 0
        tangled = (nt or 0) > 0.3 * max(1, nhap)
        nhap2 = 0 if tangled else sum(1 for n in v if n >= 2)
        # JS の物の鍵（整数）は昇順で並ぶ
        out.append({"id": a[ai["id"]], "nhap": nhap, "nhap2": nhap2, "tangled": tangled, "counts": {str(h): counts[h] for h in sorted(counts)}})
    return json.dumps({"atoms": out}, separators=(",", ":"), ensure_ascii=False)


def write(travx_path: str, trav_path: str, minanch: int = ATOMS_MINANCH) -> int:
    tr = sqlite3.connect(f"file:{trav_path}?mode=ro", uri=True)
    js = compute(tr, minanch); tr.close()
    o = sqlite3.connect(travx_path)
    o.execute("CREATE TABLE IF NOT EXISTS atom_stats(minanch INT PRIMARY KEY, z BLOB)")
    o.execute("INSERT OR REPLACE INTO atom_stats VALUES (?, ?)", (minanch, zlib.compress(js.encode("utf-8"), 6)))
    o.commit(); o.close()
    return len(js)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("trav"); ap.add_argument("travx"); ap.add_argument("--minanch", type=int, default=ATOMS_MINANCH)
    a = ap.parse_args()
    n = write(a.travx, a.trav, a.minanch)
    print(f"atom_stats minanch={a.minanch} {n:,} 文字（伸長後）を {a.travx} に書いた")
