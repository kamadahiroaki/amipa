#!/usr/bin/env python3
"""出典と引用（manifest の provenance.credits、--credits）の単体試験。合成の値だけで 1 秒。

守るもの:
  ・既定の出典（グラフ・グラフの作り方・insann の道具とライブラリ）が prep の記録から作られる
  ・--credits の同じ key は既定を上書きし、omit で外れ、新しい項目は利用者の順で先頭に並ぶ
  ・citation の形（文字列・1 件・配列）と doi の接頭辞を揃える
  ・credit_line は利用者の値、無ければ道具以外の provider から作る
  ・形の誤り（role・name・omit の key）は ValueError、知らない項目は警告して捨てる
  ・examples/credits/*.json がすべて検査を通る
`amipa/tests/run.sh format` から呼ばれる。
"""
import glob, json, os, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
PREP = os.path.join(HERE, "..", "..", "prep", "amipa_prep")
EXAMPLES = os.path.join(HERE, "..", "..", "examples", "credits")
sys.path.insert(0, PREP)
import provenance as prov  # noqa: E402

FAIL = []


def check(cond, label, detail=""):
    print(f"  {'OK  ' if cond else 'NG  '}{label}{('  ' + str(detail)) if detail and not cond else ''}")
    if not cond:
        FAIL.append(label)


def raises(fn):
    try:
        fn()
    except ValueError:
        return True
    return False


def main():
    p = {"source": {"gfa": "g.gfa", "url": "https://example.org/g.gfa.gz", "variant": "clip"},
         "graph": {"builder": "Minigraph-Cactus"},
         "annotations": {"insann_sources": [
             {"kind": "classifier", "name": "RepeatMasker", "version": "4.1.6", "license": "OSL", "url": "u1"},
             {"kind": "library", "name": "Dfam curated", "version": "3.8", "license": "CC0 1.0", "url": "u2"},
             {"kind": "mapper", "name": "minimap2", "version": "2.28", "license": "MIT", "url": "u3"},
             {"kind": "reference", "name": "REF", "version": "", "license": "", "url": ""}]}}
    d = prov.default_credits(p)
    keys = [x["key"] for x in d]
    check(keys == ["graph", "tool:minigraph-cactus", "tool:repeatmasker", "repeat-library:dfam", "tool:minimap2"], "既定の出典の並び", keys)
    check(d[0]["url"] == "https://example.org/g.gfa.gz" and d[0]["version"] == "clip", "既定: グラフの URL と種類")
    check(d[3]["version"] == "3.8" and d[3]["citation"][0]["doi"] == "10.1186/s13100-020-00230-y", "既定: Dfam の版と引用")

    user, warns = prov.normalize_credits({
        "credit_line": "Data: X",
        "credits": [
            {"key": "graph", "role": "graph", "name": "My graph", "provider": "P1", "citation": "Someone 2024", "bogus": 1},
            {"role": "reads", "name": "R", "provider": "P2", "citation": {"text": "t", "doi": "https://doi.org/10.1/abc"}},
            {"key": "tool:minimap2", "omit": True},
        ]})
    check(any("bogus" in w for w in warns), "知らない項目は警告", warns)
    check(user["credits"][1]["citation"] == [{"text": "t", "doi": "10.1/abc"}], "doi の接頭辞を外す", user["credits"][1])
    check(user["credits"][0]["citation"] == [{"text": "Someone 2024"}], "文字列の citation を揃える")
    out = prov.build_credits(p, {"credits": user})
    ks = [x["key"] for x in out["credits"]]
    check(ks[:2] == ["graph", "reads:r"] and "tool:minimap2" not in ks, "上書き・omit・並び", ks)
    g = out["credits"][0]
    check(g["name"] == "My graph" and g["url"] == "https://example.org/g.gfa.gz", "上書きは足りない項目を既定から残す", g)
    check(out["credit_line"] == "Data: X", "credit_line は利用者の値")
    user2, _ = prov.normalize_credits([{"role": "graph", "name": "G", "provider": "A"}, {"role": "tool", "name": "T", "provider": "B"},
                                       {"role": "annotation", "name": "N", "provider": "A"}])
    out2 = prov.build_credits(p, {"credits": user2})
    check(out2["credit_line"] == "Data: A", "credit_line は道具以外の provider から", out2.get("credit_line"))
    out3 = prov.build_credits(p, {"credits": {"credits": [], "replace_defaults": True}})
    check(out3["credits"] == [], "replace_defaults で既定を入れない")
    check(prov.build_credits(p, {})["credits"] == d, "--credits 無しは既定のまま")

    check(raises(lambda: prov.normalize_credits({"credits": [{"role": "nope", "name": "x"}]})), "role の誤り")
    check(raises(lambda: prov.normalize_credits({"credits": [{"role": "graph"}]})), "name が無い")
    check(raises(lambda: prov.normalize_credits({"credits": [{"omit": True}]})), "omit に key が無い")
    check(raises(lambda: prov.normalize_credits("x")), "JSON の形の誤り")

    with tempfile.TemporaryDirectory() as td:
        f = os.path.join(td, "c.json")
        with open(f, "w") as fh:
            json.dump({"credits": [{"role": "graph", "name": "G"}]}, fh)
        st = {}
        ch, _ = prov.set_credits(st, f)
        check(ch and st["credits"]["file"] == "c.json" and len(st["credits"]["sha256"]) == 64, "set_credits: 記録")
        ch2, _ = prov.set_credits(st, f)
        check(not ch2, "set_credits: 同じなら変更なし")
        ch3, _ = prov.set_credits(st, "")
        check(ch3 and "credits" not in st, "set_credits: \"\" で消す")

    exs = sorted(glob.glob(os.path.join(EXAMPLES, "*.json")))
    check(len(exs) > 0, "examples/credits の JSON がある")
    for e in exs:
        try:
            _, w = prov.load_credits_file(e)
            check(not w, f"examples: {os.path.basename(e)}", w)
        except ValueError as ex:
            check(False, f"examples: {os.path.basename(e)}", ex)

    print(f"test_credits: {'PASS' if not FAIL else 'FAIL ' + str(FAIL)}")
    return 1 if FAIL else 0


if __name__ == "__main__":
    sys.exit(main())
