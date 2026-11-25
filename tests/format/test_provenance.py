#!/usr/bin/env python3
"""表示名と出所（prep relabel）と名前の付け替え（prep rename）の単体試験。小さな合成の出力一式で数秒。

守るもの:
  ・manifest.json に label と provenance（元の GFA の名前・大きさ、ハプロタイプの数、参照、注釈とリードの入力のファイル名）が入る
  ・relabel は label と出所だけを書き換え、段の鍵（state.json の key）を変えない。"" で消せる
  ・rename は <名前>.db* とディレクトリを付け替え、名前やパスの記録（本体の db_meta・.reads の read_src.path と read_meta・
    .tiled の meta・state.json・manifest.json）を書き直す。別のパスの一部（/x/a/b の /a/b）は書き換えない
  ・.reads の大きさが変わったら .rlabel の reads_size を合わせる
  ・付け替えた後も、段の鍵が付け替える前の鍵と照合できる（どの段もやり直しにならない）。付け替えの後で入力を本当に変えた段は照合しない
  ・付け替え先が既にあれば何も変えずに止まる

`amipa/tests/run.sh format` から呼ばれる。
"""
import json, os, sqlite3, subprocess, sys, tempfile
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
PREP = os.path.join(HERE, "..", "..", "prep", "amipa_prep")
CLI = os.path.join(PREP, "cli.py")
sys.path.insert(0, PREP)
FAIL = []
def check(cond, label, detail=""):
    print(f"  {'OK  ' if cond else 'NG  '}{label}{('  ' + str(detail)) if detail and not cond else ''}")
    if not cond: FAIL.append(label)


def cli(*args, ok=True):
    r = subprocess.run([sys.executable, CLI, *map(str, args)], capture_output=True, text=True)
    if ok and r.returncode != 0:
        print(r.stdout[-2000:], r.stderr[-2000:])
    return r


def make_bundle(root: Path, name: str, gfa: Path):
    root.mkdir(parents=True)
    db = root / f"{name}.db"
    con = sqlite3.connect(db)
    con.execute("CREATE TABLE db_meta(key TEXT PRIMARY KEY, value TEXT)")
    con.execute("CREATE TABLE stats(maxlayer INTEGER, data TEXT)")
    con.execute("INSERT INTO stats VALUES (3, '{}')")
    con.executemany("INSERT INTO db_meta VALUES (?,?)", [
        ("built_at", "2026-11-25 10:00:00"), ("emitter_rev", "abc1234"), ("features", "leaf_seq"),
        ("argv", f"--typed {root}/work/graph.typed --distill {db}.distill --out-db {db}"),
        ("inputs", json.dumps({"npz": {"path": f"{root}/work/graph.npz"}})),
        ("unrelated", f"{root}x/keep {root}2/keep /x{root}/keep")])   # 別のパス（書き換えない）
    con.commit(); con.close()
    d = Path(f"{db}.distill"); d.mkdir()
    (d / "meta.json").write_text(json.dumps({"N": 10, "E": 12, "has_w": True, "gfa": str(gfa)}))
    (d / "p_names.txt").write_text("GRCh38#chr1\nHG1#1#c1\nHG1#2#c2\nHG2#1#c3\nHG2#1#c4\n")
    (root / "reads").mkdir()
    (root / "reads" / "S1.gaf.zst").write_bytes(b"x" * 100)
    rd = sqlite3.connect(f"{db}.reads")
    rd.execute("CREATE TABLE read_src(sample_no INTEGER PRIMARY KEY, sample_id TEXT, path TEXT, container TEXT, n_reads INTEGER)")
    rd.execute("CREATE TABLE read_chunk(chunk_no INTEGER PRIMARY KEY, sample_no INTEGER, base_aln_id INTEGER, n_aln INTEGER)")
    rd.execute("CREATE TABLE read_meta(key TEXT PRIMARY KEY, value TEXT)")
    rd.execute("INSERT INTO read_src VALUES (0, 'S1', ?, 'zstd', 7)", (f"{root}/reads/S1.gaf.zst",))
    rd.execute("INSERT INTO read_chunk VALUES (0, 0, 0, 7)")
    rd.executemany("INSERT INTO read_meta VALUES (?,?)", [("base_db", str(db)), ("out_dir", f"{root}/reads")])
    rd.commit(); rd.close()
    rl = sqlite3.connect(f"{db}.rlabel")
    rl.execute("CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT)")
    rl.execute("INSERT INTO meta VALUES ('reads_size', ?)", (str(os.path.getsize(f"{db}.reads")),))
    rl.commit(); rl.close()
    ti = sqlite3.connect(f"{db}.tiled")
    ti.execute("CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT)")
    ti.execute("INSERT INTO meta VALUES ('source', ?)", (str(db),))
    ti.commit(); ti.close()
    (root / "work" / "log").mkdir(parents=True)
    (root / "work" / "graph.typed").write_text("t")
    return db


def stages_for(cl, root: Path, name: str, gfa: Path, band: Path):
    """state.json に記録する段（実際には走らせない）。鍵は Stage.key で作る"""
    db = root / f"{name}.db"
    S = cl.Stage
    return {
        "distill": S("distill", [["python3", "distill.py", "--gfa", str(gfa), "--out", f"{db}.distill"]], [gfa], [Path(f"{db}.distill/meta.json")]),
        "emit": S("emit", [["python3", "emit.py", "--typed", str(root / "work/graph.typed"), "--out-db", str(db), "--ref-key", "GRCh38"]],
                  [root / "work/graph.typed", Path(f"{db}.distill")], [db]),
        "annot": S("annot", [["python3", "annotate.py", str(db), "--band", str(band)]], [db, band], [db]),
        "reads": S("reads", [["python3", "reads_attach.py", str(db), "--out-dir", str(root / "reads"), "--reads", f"S1={root.parent}/in/S1.gaf.gz"]],
                   [db], [root / "reads"]),
        "xdepth": S("xdepth", [["python3", "reads_xdepth.py", "--db", str(db)]], [Path(f"{db}.reads")], [db]),
        "tiled": S("tiled", [["python3", "tile_index.py", str(db), "--force"]], [db, root / "reads"], [Path(f"{db}.tiled")]),
    }


def main():
    import cli as cl
    import provenance as prov

    # 置き換えの境
    P = prov.path_pairs(["/a/b.amipa"], "old", "/a/c.amipa", "new")
    check(prov._remap("/a/b.amipa/old.db.reads", P) == "/a/c.amipa/new.db.reads", "remap: 名前の付いたサイドカー")
    check(prov._remap("x=/a/b.amipa/reads/S.gaf", P) == "x=/a/c.amipa/reads/S.gaf", "remap: = の後")
    check(prov._remap("/x/a/b.amipa/q /a/b.amipa2/q", P) == "/x/a/b.amipa/q /a/b.amipa2/q", "remap: 別のパスの一部は変えない")

    with tempfile.TemporaryDirectory() as td:
        td = Path(td).resolve()
        (td / "in").mkdir()
        gfa = td / "in" / "hprc-v1.0-mc-grch38.gfa"; gfa.write_text("H\tVN:Z:1.1\tRS:Z:GRCh38\nS\t1\tA\n")
        band = td / "in" / "cytoBand.hg38.txt.gz"; band.write_bytes(b"b")
        root = td / "old.amipa"
        make_bundle(root, "old", gfa)
        b = cl.Bundle(root, "old")
        st0 = stages_for(cl, root, "old", gfa, band)
        state = {"state_version": 1, "name": "old", "source": prov.gfa_source_info(gfa), "stages": {}}
        for k, s in st0.items():
            state["stages"][k] = {"status": "done", "key": s.key(), "outputs": [str(o) for o in s.outputs],
                                  "cmds": [[str(x) for x in c] for c in s.cmds]}
        state["stages"]["bundle"] = {"status": "done", "key": "x", "outputs": [str(root / "manifest.json")], "cmds": []}
        state["stages"]["annot"]["cmds"][0] += ["--gene", str(td / "in" / "gencode.v46.annotation.gff3.gz")]
        b.save_state(state)
        cl.write_manifest(b, 2.0)
        man = json.loads((root / "manifest.json").read_text())
        pv = man.get("provenance") or {}
        check("label" in man and man["label"] is None, "manifest: label の欄（未指定なら null）")
        check(pv.get("source", {}).get("gfa") == gfa.name and pv["source"].get("bytes") == gfa.stat().st_size and "path" not in pv["source"],
              "manifest: 元の GFA の名前・大きさ（絶対パスは出さない）", pv.get("source"))
        g = pv.get("graph") or {}
        check((g.get("n_haplotypes"), g.get("n_samples"), g.get("n_paths"), g.get("reference")) == (4, 3, 5, "GRCh38"),
              "manifest: ハプロタイプ 4・サンプル 3・パス 5・参照", g)
        check(g.get("builder") == "Minigraph-Cactus" and g.get("builder_basis") == "file name", "manifest: 作り方をファイル名から推定", g)
        check(pv.get("annotations", {}).get("band") == band.name and pv["annotations"].get("gene") == "gencode.v46.annotation.gff3.gz",
              "manifest: 注釈の入力のファイル名", pv.get("annotations"))
        check(pv.get("reads") == [{"sample": "S1", "n_reads": 7, "inputs": ["S1.gaf.gz"]}], "manifest: リードのサンプルと入力", pv.get("reads"))

        # relabel: 表示名と出所だけ。段の鍵は変わらない
        keys0 = {k: v["key"] for k, v in json.loads((root / "state.json").read_text())["stages"].items()}
        r = cli("relabel", "--out", root, "--label", "HPRC v1.0 · Minigraph-Cactus · GRCh38 · 4 haplotypes",
                "--source-url", "https://example.org/hprc-v1.0-mc-grch38.gfa.gz", "--source-note", "full graph, not clip",
                "--source-md5", "0123456789abcdef0123456789abcdef", "--variant", "full")
        check(r.returncode == 0, "relabel: 終了ステータス 0", r.stderr[-300:])
        man = json.loads((root / "manifest.json").read_text())
        src = man["provenance"]["source"]
        check(man["label"] == "HPRC v1.0 · Minigraph-Cactus · GRCh38 · 4 haplotypes", "relabel: label", man.get("label"))
        check((src.get("url"), src.get("note"), src.get("md5"), src.get("variant")) ==
              ("https://example.org/hprc-v1.0-mc-grch38.gfa.gz", "full graph, not clip", "0123456789abcdef0123456789abcdef", "full"), "relabel: 出所", src)
        keys1 = {k: v["key"] for k, v in json.loads((root / "state.json").read_text())["stages"].items()}
        check(keys0 == keys1, "relabel: 段の鍵は変わらない")
        r = cli("relabel", "--out", root, "--source-md5", "xyz", ok=False)
        check(r.returncode != 0, "relabel: md5 の形が違えば止まる")
        cli("relabel", "--out", root, "--variant", "")
        check("variant" not in json.loads((root / "manifest.json").read_text())["provenance"]["source"], "relabel: \"\" で消す")

        # rename の前に付け替え先を塞ぐ → 何も変えずに止まる
        (td / "new.amipa").mkdir()
        r = cli("rename", "--out", root, "--name", "new", ok=False)
        check(r.returncode != 0 and (root / "old.db").exists(), "rename: 付け替え先があれば止まる（何も変えない）")
        (td / "new.amipa").rmdir()

        r = cli("rename", "--out", root, "--name", "new")
        check(r.returncode == 0, "rename: 終了ステータス 0", r.stderr[-500:])
        nroot = td / "new.amipa"; ndb = nroot / "new.db"
        check(not root.exists() and ndb.is_file() and Path(f"{ndb}.distill/meta.json").is_file() and Path(f"{ndb}.reads").is_file(),
              "rename: ディレクトリと <名前>.db*（.distill も）")
        con = sqlite3.connect(ndb); m = dict(con.execute("SELECT key, value FROM db_meta")); con.close()
        check(str(nroot / "work/graph.typed") in m["argv"] and f"--out-db {ndb}" in m["argv"] and "old" not in m["argv"].replace(str(td), ""),
              "rename: db_meta の argv", m["argv"])
        check(m["unrelated"] == f"{root}x/keep {root}2/keep /x{root}/keep", "rename: 別のパスは書き換えない", m["unrelated"])
        rd = sqlite3.connect(f"{ndb}.reads")
        check(rd.execute("SELECT path FROM read_src").fetchone()[0] == f"{nroot}/reads/S1.gaf.zst", "rename: .reads の read_src.path")
        rm = dict(rd.execute("SELECT key, value FROM read_meta")); rd.close()
        check(rm == {"base_db": str(ndb), "out_dir": f"{nroot}/reads"}, "rename: .reads の read_meta", rm)
        ti = sqlite3.connect(f"{ndb}.tiled"); tsrc = ti.execute("SELECT value FROM meta WHERE key='source'").fetchone()[0]; ti.close()
        check(tsrc == str(ndb), "rename: .tiled の meta.source", tsrc)
        rl = sqlite3.connect(f"{ndb}.rlabel"); rs = int(rl.execute("SELECT value FROM meta WHERE key='reads_size'").fetchone()[0]); rl.close()
        check(rs == os.path.getsize(f"{ndb}.reads"), "rename: .rlabel の reads_size が .reads の大きさと合う", (rs, os.path.getsize(f"{ndb}.reads")))
        man = json.loads((nroot / "manifest.json").read_text())
        check(man["name"] == "new" and man["db"] == "new.db" and all(not f["name"].startswith("old.") for f in man["files"]),
              "rename: manifest の名前とファイル名", [f["name"] for f in man["files"]])
        check(man["label"] == "HPRC v1.0 · Minigraph-Cactus · GRCh38 · 4 haplotypes" and man["provenance"].get("renamed_from") == ["old"],
              "rename: label を引き継ぎ、前の名前を残す")
        f_reads = next(f for f in man["files"] if f["name"] == "new.db.reads")
        import hashlib
        check(f_reads.get("sha256") == hashlib.sha256(Path(f"{ndb}.reads").read_bytes()).hexdigest(), "rename: 書き直したファイルの sha256 を入れ直す")
        nstate = json.loads((nroot / "state.json").read_text())
        flat = json.dumps(nstate["stages"])
        check(nstate["name"] == "new" and str(root) + "/" not in flat, "rename: state.json の名前と段の記録", nstate["name"])

        # 段の鍵: 付け替えた後の書き方で段を組み直しても、記録の鍵と照合できる
        nb = cl.Bundle(nroot, "new")
        st1 = stages_for(cl, nroot, "new", gfa, band)
        al = cl.rename_aliases(nstate, nb)
        def fresh(k):
            rec = nstate["stages"][k]["key"]
            return rec == st1[k].key() or any(rec == st1[k].key(p, a) for p, a in al)
        bad = [k for k in st1 if not fresh(k)]
        check(not bad, "rename: 付け替えの後もどの段も鍵が一致（やり直しにならない）", bad)
        check(any(st1[k].key() != nstate["stages"][k]["key"] for k in st1), "（前提）付け替えの前の鍵とは素の比較では違う")
        # 付け替えの後で入力を本当に変えた段は照合しない
        bst = band.stat()
        band.write_bytes(b"changed band")
        st2 = stages_for(cl, nroot, "new", gfa, band)
        rec = nstate["stages"]["annot"]["key"]
        check(not (rec == st2["annot"].key() or any(rec == st2["annot"].key(p, a) for p, a in al)), "rename: 入力が変わった段はやり直しになる")

        # 2 回目の付け替え（new → third）も 1 回目の前の鍵に戻れる
        r = cli("rename", "--out", nroot, "--name", "third")
        check(r.returncode == 0, "rename 2 回目: 終了ステータス 0", r.stderr[-300:])
        troot = td / "third.amipa"; tstate = json.loads((troot / "state.json").read_text())
        band.write_bytes(b"b"); os.utime(band, ns=(bst.st_atime_ns, bst.st_mtime_ns))   # 元に戻す（大きさと時刻も）
        st3 = stages_for(cl, troot, "third", gfa, band)
        al3 = cl.rename_aliases(tstate, cl.Bundle(troot, "third"))
        bad = [k for k in st3 if not (tstate["stages"][k]["key"] == st3[k].key() or any(tstate["stages"][k]["key"] == st3[k].key(p, a) for p, a in al3))]
        check(not bad and len(tstate["renames"]) == 2, "rename 2 回目: 鍵が一致", bad)

    print(f"test_provenance: {'PASS' if not FAIL else 'FAIL ' + str(FAIL)}")
    return 1 if FAIL else 0


if __name__ == "__main__":
    sys.exit(main())
