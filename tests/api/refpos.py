#!/usr/bin/env python3
"""Linear の見出しの参照位置（x → 参照の bp）が参照座標と合うかを確かめる（rel-fixes）。
   参照の長い通過の行の中の数か所で、参照の bp → x（/trav/refx）→ bp（/trav/refpts の点を画面と同じ式で補う）と往復し、
   ずれが TOL bp 以下なら OK。以前の画面は行の両端から直線で補っていて、GRCh38 chr22 の 25 Mb の行で最大約 0.8 Mb ずれた。
   使い方: refpos.py <API の URL（…/api）> <db（URL 符号化済み）>   出力 1 行: "OK <説明>" / "NG <説明>" / "SKIP <理由>"
"""
import json
import sys
import urllib.request

API, DB = sys.argv[1], sys.argv[2]
TOL = 2000


def get(q):
    with urllib.request.urlopen(f"{API}/{q}", timeout=300) as r:
        return json.loads(r.read())


def bp_at(P, row, x):   # frontend/src/components/travRender.ts の refBpAt と同じ式
    xs, bs = P["x"], P["bp"]
    if not xs or x < xs[0] or x > xs[-1]:
        return None
    lo, hi = 0, len(xs) - 1
    while lo < hi:
        m = (lo + hi + 1) >> 1
        if xs[m] <= x: lo = m
        else: hi = m - 1
    a, b = lo, min(len(xs) - 1, lo + 1)
    if a == b or xs[b] == xs[a]:
        return bs[a]
    bpx = row["bp"] / max(1, row["x1"] - row["x0"]); dx = xs[b] - xs[a]; db = bs[b] - bs[a]
    if abs(db) <= max(2048, 8 * dx * bpx):
        return bs[a] + (x - xs[a]) / dx * db
    return bs[a] if x - xs[a] <= xs[b] - x else bs[b]


try:
    root = get(f"trav/root?db={DB}")
    R, rh = int(root.get("R") or 0), root.get("refHid")
    if not R or rh is None or rh < 0:
        print("SKIP 参照の株が無い"); sys.exit(0)
    rows = [t for t in get(f"trav/range?db={DB}&x0=0&x1={R}&minanch=1000&hid={rh}")["trav"] if t["hid"] == rh and t.get("bp0") is not None]
    rows.sort(key=lambda t: -t["bp"])
    if not rows:
        print("SKIP 参照の行が無い"); sys.exit(0)
    row = rows[0]
    paths = {p["pid"]: p["path"] for p in (root.get("paths") or []) if isinstance(p, dict)}
    pname = row.get("pn") or paths.get(row["pid"])
    worst, worst_lin, n = 0, 0, 0
    for f in (0.2, 0.5, 0.8):
        pos = int(row["bp0"] + f * row["bp"])
        q = f"trav/refx?db={DB}&start={pos}&end={pos + 1}" + (f"&path={urllib.request.quote(pname, safe='')}" if pname else "")
        rx = get(q)
        if not rx.get("ok"):
            continue
        x = (rx["x0"] + rx["x1"]) / 2
        if not (row["x0"] <= x <= row["x1"]):
            continue
        pts = get(f"trav/refpts?db={DB}&x0={int(x) - 2}&x1={int(x) + 2}&n=64&ids={row['id']}")
        P = next((r for r in pts.get("rows", []) if r["id"] == row["id"]), None)
        if P is None:
            print(f"NG /trav/refpts が行 {row['id']} の点を返さない: {json.dumps(pts)[:200]}"); sys.exit(0)
        b = bp_at(P, row, x)
        if b is None:
            print(f"NG x={x} が点の範囲の外"); sys.exit(0)
        fl = (x - row["x0"]) / max(1, row["x1"] - row["x0"])
        lin = row["bp0"] + (fl if row["dir"] >= 0 else 1 - fl) * row["bp"]
        worst = max(worst, abs(b - pos)); worst_lin = max(worst_lin, abs(lin - pos)); n += 1
    if n == 0:
        print("SKIP 往復できる点が無い（.refx が無い・古い）"); sys.exit(0)
    msg = f"参照の行 {row['id']}（{row['bp'] / 1e6:.1f} Mb）の {n} か所で最大 {worst:,.0f} bp ずれ（直線の補いなら {worst_lin:,.0f} bp）"
    print(("OK " if worst <= TOL else "NG ") + msg)
except Exception as e:  # noqa: BLE001
    print(f"NG {e}")
