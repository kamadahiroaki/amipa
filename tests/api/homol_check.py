#!/usr/bin/env python3
"""verify_api.sh の Homology（/api/homol、api_level 8）の検査。1 行 1 項目で "OK <ラベル>\t<詳細>" / "NG ..." / "SKIP ..." を出す。

  python3 homol_check.py <API のベース URL> <db（符号化済み）> [<負の対照の db> ...]

.homol がある DB:
  ・/api/version の db.avail.homol が ok、api_level >= 8
  ・層と矩形は DB 自身の応答から取る（/homol の layers と /stats の world）。矩形の組は全部「端点の片方が矩形の中」で、
    両端の名前・rowid・座標を持ち、lid は重複しない、ori は 0/1、best >= score
  ・浅い層を全域で引くと、見つけた本数が layers の本数と一致する（Z-order の範囲の分解で取りこぼさない）
  ・cap=3 で間引くと 3 本・thinned、その 3 本が間引かない結果の best の上位 3 本と一致する
.homol が無い DB: /homol が available:false と理由を返し、/version の db.avail.homol が ok でない
負の対照（引数で渡す。例: .homol が無い / 形式が違う / .tiled と大きさが合わない複製）: どれも available:false と理由
"""
import json
import sys
import urllib.parse
import urllib.request

api, db = sys.argv[1], sys.argv[2]
negs = sys.argv[3:]


def get(q):
    with urllib.request.urlopen(f"{api}/{q}", timeout=300) as r:
        return json.load(r)


def out(ok, label, detail=""):
    print(f"{'OK' if ok else 'NG'} {label}\t{detail}")


def homol(dbq, L, r, cap):
    return get(f"homol?db={dbq}&layer={L}&x1={r[0]}&x2={r[1]}&y1={r[2]}&y2={r[3]}&cap={cap}")


try:
    ver = get(f"version?db={db}")
    meta = get(f"homol?db={db}")
except Exception as e:
    out(False, "/homol", f"応答が無い: {e}")
    sys.exit()
av = ((ver.get("db") or {}).get("avail") or {}).get("homol")
out((ver.get("api_level") or 0) >= 8, "api_level >= 8（/homol）", f"api_level={ver.get('api_level')}")

if not meta.get("available"):
    out(bool(meta.get("reason")) and not (av or {}).get("ok", True), "/homol 使えない DB",
        f"available=false why={meta.get('why')} avail.ok={(av or {}).get('ok')} 理由={str(meta.get('reason'))[:60]}…")
    try:
        v = homol(db, 0, (0, 1, 0, 1), 10)
        out(v.get("available") is False and not v.get("links"), "/homol 使えない DB の矩形", "available=false・線なし")
    except Exception as e:
        out(False, "/homol 使えない DB の矩形", str(e))
else:
    layers = {int(k): v for k, v in (meta.get("layers") or {}).items()}
    out(bool(av and av.get("ok")) and bool(layers), "/homol 索引の要約", f"本数 {meta.get('links'):,}・層 {len(layers)}・k={meta.get('k')}")
    st = get(f"stats?db={db}")
    w = st.get("world") or st.get("bbox") or {}
    if isinstance(w, list):
        x0, x1, y0, y1 = w
    else:
        x0, x1, y0, y1 = (w.get(k) for k in ("x0", "x1", "y0", "y1"))
    full = (x0 - 1e-6, x1 + 1e-6, y0 - 1e-6, y1 + 1e-6)
    cx, cy, ww, hh = (x0 + x1) / 2, (y0 + y1) / 2, (x1 - x0) / 4, (y1 - y0) / 4
    quarter = (cx - ww, cx + ww, cy - hh, cy + hh)
    # 画面の検査: 中間の層（4 まで）で、中央 1/4 に組があればそこ、無ければ全域
    cand = [L for L in sorted(layers) if layers[L]["links"] > 0]
    L = max([l for l in cand if l <= 4] or cand[:1])
    r = quarter
    d = homol(db, L, r, 2000)
    if not d.get("links"):
        r = full
        d = homol(db, L, r, 2000)
    ls = d.get("links") or []
    bad = []
    for l in ls:
        if not all(isinstance(l.get(k), (int, float)) for k in ("a", "b", "ax", "ay", "bx", "by", "best", "score", "m")) or not l.get("an") or not l.get("bn"):
            bad.append(("欄", l.get("lid"))); continue
        ina = r[0] <= l["ax"] <= r[1] and r[2] <= l["ay"] <= r[3]
        inb = r[0] <= l["bx"] <= r[1] and r[2] <= l["by"] <= r[3]
        if not (ina or inb):
            bad.append(("矩形の外", l["lid"]))
        if l["ori"] not in (0, 1) or l["best"] + 1e-9 < l["score"]:
            bad.append(("ori/best", l["lid"]))
    dup = len(ls) - len({l["lid"] for l in ls})
    out(bool(ls) and not bad and dup == 0 and d.get("layer") == L, "/homol 画面の組（両端）",
        f"層 {L}・{len(ls):,}/{d.get('seen'):,} 本・{d.get('ranges')} 範囲・{d.get('ms')} ms" + (f"・不正 {bad[:3]}" if bad else "") + (f"・重複 {dup}" if dup else ""))
    # 取りこぼしの検査: 全域の本数 = layers の本数（読む行の上限に当たらない浅い層）
    Ls = min(cand, key=lambda l: layers[l]["links"])
    f = homol(db, Ls, full, 20000)
    if f.get("partial"):
        print(f"SKIP /homol 全域の本数\t層 {Ls} は読む行の上限に当たる（{f.get('rows'):,} 行）")
    else:
        out(f.get("seen") == layers[Ls]["links"], "/homol 全域の本数 = 索引の本数", f"層 {Ls}: {f.get('seen'):,} / {layers[Ls]['links']:,}")
    # 間引き: cap=3 は強い順の上位 3 本
    big = d if not d.get("thinned") else homol(db, L, r, 20000)
    t = homol(db, L, r, 3)
    if (d.get("seen") or 0) <= 3:
        print(f"SKIP /homol 間引き\t画面の組が {d.get('seen')} 本")
    elif big.get("partial") or big.get("thinned"):
        out(len(t.get("links") or []) == 3 and t.get("thinned") is True, "/homol 間引き（cap=3）", f"3 本・thinned（上位の照合は行の上限で省略）")
    else:
        top = sorted((l["best"] for l in big["links"]), reverse=True)[:3]
        got = sorted((l["best"] for l in t.get("links") or []), reverse=True)
        out(len(got) == 3 and t.get("thinned") is True and got == top, "/homol 間引き（cap=3、強い順）", f"best {['%.3g' % v for v in got]} / 上位 {['%.3g' % v for v in top]}")
    # 組の無い層: 空で available
    e = homol(db, 999, full, 10)
    out(e.get("available") is True and e.get("links") == [], "/homol 組の無い層は空", "")

for n in negs:
    nq = urllib.parse.quote(n, safe="")
    try:
        m = get(f"homol?db={nq}")
        v = homol(nq, 3, (0, 1, 0, 1), 10)
        a = ((get(f"version?db={nq}").get("db") or {}).get("avail") or {}).get("homol") or {}
        out(m.get("available") is False and v.get("available") is False and bool(m.get("reason")) and not a.get("ok", True),
            f"/homol 負の対照 {n}", f"why={m.get('why')} 理由={str(m.get('reason'))[:70]}…")
    except Exception as e:
        out(False, f"/homol 負の対照 {n}", str(e))
