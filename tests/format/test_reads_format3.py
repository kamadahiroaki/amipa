#!/usr/bin/env python3
"""リード索引の並べ替え（R1）と転置索引の形式 3（R2）の単体試験（reads_attach.py）。小さな合成の GAF で数十秒。

守るもの:
  ・形式 3（node_reads_blk）と位置の順の実体で、ノード → リードの集合が以前の形（形式 2・入力の順）と同じ
    （集合は (サンプル, リード名) で比べる。aln_id の振り方は変わる）
  ・辺の支持（edge_reads）・葉の深さ（leaf_cov）・整列の数は以前と同じ
  ・実体の整列の行は鍵（経路の葉の位置の最小値）の昇順、同じ鍵は入力の順。aln_id も実体の行の順
  ・Rust（reads_core）と純 Python（--no-rust）が同じ表・同じ実体を作る（Rust が読み込めるときだけ）
  ・チャンクが多いとき・追記（--append）・既存の実体（.gaf.zst）を入力にした作り直しでも集合が同じ
  ・--node-reads-format 2 は以前の表（node_reads と索引）

`amipa/tests/run.sh format` から呼ばれる。
"""
import gzip, os, sqlite3, subprocess, sys, tempfile, shutil
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PREP = os.path.join(HERE, "..", "..", "prep", "amipa_prep")
VSCR = os.path.join(HERE, "..", "..", "viewer", "scripts")
RA = os.path.join(PREP, "reads_attach.py")
sys.path[:0] = [PREP, VSCR]
import reads_attach as RAM            # noqa: E402  line_key・LeafMap（鍵の照合に使う）
from reads_query import _node_aln_ids  # noqa: E402  閲覧側の読み手（形式 2・3 の両方）
from zstd_seek import SeekableZstdReader  # noqa: E402

FAIL = []
def check(cond, label, detail=""):
    print(f"  {'OK  ' if cond else 'NG  '}{label}{('  ' + str(detail)) if detail and not cond else ''}")
    if not cond: FAIL.append(label)

rng = np.random.default_rng(11)
N = 600
IDS = np.arange(101, 101 + N, dtype=np.int64)        # 葉 id（1 始まりでない）
SIZES = rng.integers(5, 40, N).astype(np.int64)

def write_trav(path):
    """座標: 葉 id の逆順に並べる（id の順と位置の順が違うことを確かめる）。1 割は錨でなく x_fill だけ、2% はどちらも無し"""
    dense = rng.permutation(IDS)                  # dense i+1 → id
    x = np.full(N + 1, -1, np.int32); xf = np.full(N + 1, -1, np.int32)
    for i, g in enumerate(dense):
        pos = int(IDS[-1] - g)
        r = rng.random()
        if r < 0.88: x[i + 1] = pos
        elif r < 0.98: xf[i + 1] = pos
    c = sqlite3.connect(path)
    c.execute("CREATE TABLE arrays(name TEXT PRIMARY KEY, dtype TEXT, blob BLOB)")
    for nm, a in (("x_of_dense", x), ("x_fill", xf), ("id_map", dense.astype(np.int64)), ("dense_of_x", np.arange(N, dtype=np.int32))):
        c.execute("INSERT INTO arrays VALUES (?,?,?)", (nm, str(a.dtype), a.tobytes()))
    c.commit(); c.close()

def gaf_line(name, path_ids, rev):
    toks = "".join(("<" if rev else ">") + str(g) for g in path_ids)
    L = int(sum(SIZES[np.searchsorted(IDS, g)] if IDS[0] <= g <= IDS[-1] else 7 for g in path_ids))
    return f"{name}\t{L}\t0\t{L}\t{'-' if rev else '+'}\t{toks}\t{L}\t0\t{L}\t{L}\t{L}\t60\ttp:A:P\tbq:Z:{'I' * 20}\tcs:Z::{L}\n"

def sample_lines(prefix, n):
    out = ["@HD\tVN:1.0\n"]
    for j in range(n):
        k = int(rng.integers(1, 9)); g0 = int(rng.integers(IDS[0], IDS[-1] - k + 2))
        p = list(range(g0, g0 + k))
        if rng.random() < 0.03: p = [99999 + j]               # DB に無い葉だけ
        if rng.random() < 0.05: p = p + [int(rng.integers(IDS[0], IDS[-1]))]   # 離れた所へ跳ぶ
        out.append(gaf_line(f"{prefix}{j}", p, rng.random() < 0.5))
        if rng.random() < 0.02: out.append("short\tline\n")   # 列が足りない行
    return out

def base(work):
    os.makedirs(work, exist_ok=True)
    db = os.path.join(work, "base.db")
    sqlite3.connect(db).execute("CREATE TABLE stats(maxlayer INTEGER)").connection.commit()
    np.savez_compressed(db + ".leafsizes.npz", ids=IDS, sizes=SIZES, maxlayer=np.int64(0)); os.utime(db + ".leafsizes.npz", None)
    return db

def build(work, reads_args, rust, extra=(), trav=None):
    db = base(work)
    if trav: shutil.copy(trav, db + ".trav")
    cmd = [sys.executable, RA, db, "--out-dir", os.path.join(work, "reads"), "--tmp", work] + list(reads_args) + list(extra) + ([] if rust else ["--no-rust"])
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0: print(r.stderr[-3000:])
    return r.returncode

def node_sets(work):
    """葉 id → {(サンプル, リード名)}（閲覧側の読み手 reads_query._node_aln_ids で）"""
    con = sqlite3.connect(":memory:"); con.execute("ATTACH DATABASE ? AS rd", (os.path.join(work, "base.db.reads"),))
    name = {a: (sid, nm) for a, sid, nm in con.execute("SELECT a.aln_id, s.sample_id, a.read_name FROM rd.read_aln a JOIN rd.read_src s USING(sample_no)")}
    out = {}
    for g in IDS.tolist():
        al = _node_aln_ids(con, g)
        if al != sorted(al): out[g] = "unsorted"; continue
        if al: out[g] = frozenset(name[a] for a in al)
    con.close(); return out

def tables(work, with_nr=True):
    con = sqlite3.connect(os.path.join(work, "base.db.reads"))
    tabs = {r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='table'")}
    d = dict(tabs=tabs,
             er=con.execute("SELECT * FROM edge_reads ORDER BY a, b").fetchall(),
             lc=con.execute("SELECT * FROM leaf_cov ORDER BY gfa_id").fetchall(),
             src=con.execute("SELECT sample_no, sample_id, n_reads FROM read_src ORDER BY sample_no").fetchall(),
             chunk=con.execute("SELECT * FROM read_chunk ORDER BY chunk_no").fetchall(),
             aln=con.execute("SELECT aln_id, sample_no, voff, " + ("read_name" if "read_name" in {r[1] for r in con.execute("PRAGMA table_info(read_aln)")} else "NULL") + " FROM read_aln ORDER BY aln_id").fetchall(),
             meta=dict(con.execute("SELECT key, value FROM read_meta")))
    if "node_reads_blk" in tabs: d["nr"] = con.execute("SELECT k, data FROM node_reads_blk ORDER BY k").fetchall()
    elif "node_reads" in tabs: d["nr"] = con.execute("SELECT gfa_id, chunk_no, postings FROM node_reads ORDER BY gfa_id, chunk_no").fetchall()
    con.close(); return d

def body(work, s):
    r = SeekableZstdReader(os.path.join(work, "reads", f"{s}.gaf.zst"))
    b = b"".join(r._frame(i) for i in range(len(r.csize))); r.close(); return b

def keys_sorted(work, s, skey):
    """実体の行の鍵が昇順か（ヘッダ・短い行は 0 で先頭）、と aln_id が行の順か"""
    lm = RAM.LeafMap(IDS, SIZES)
    ks = [0 if l.startswith("@") else RAM.line_key(l, lm, skey) for l in body(work, s).decode().split("\n") if l]
    return all(a <= b for a, b in zip(ks, ks[1:])), len(ks)

try:
    import reads_core  # noqa: F401
    have_rust = hasattr(reads_core, "build_reads_par") and "sort_key" in (reads_core.build_reads_par.__text_signature__ or "")
except Exception:
    have_rust = False
if not have_rust:
    print("  （reads_core が無いか並べ替えに未対応の古いビルド。--no-rust の経路だけ）")
RUST = [False, True] if have_rust else [False]

with tempfile.TemporaryDirectory() as td:
    trav = os.path.join(td, "x.trav"); write_trav(trav)
    A = sample_lines("a", 500); B = sample_lines("b", 350)
    rng.shuffle(A[1:]); rng.shuffle(B[1:])
    a = os.path.join(td, "a.gaf.gz"); b = os.path.join(td, "b.gaf")
    with gzip.open(a, "wt") as f: f.writelines(A)
    with open(b, "w") as f: f.writelines(B)
    lm = RAM.LeafMap(IDS, SIZES); skey = RAM.sort_key_of_leaves(trav, IDS)
    check(skey is not None and (skey >= 0).sum() > 0.9 * N, "座標（x_of_dense・x_fill）から葉の位置", None if skey is None else int((skey >= 0).sum()))

    R = "--reads"
    old = os.path.join(td, "old")
    check(build(old, [R, f"S1={a}", R, f"S2={b}", "--node-reads-format", "2", "--sort", "none"], have_rust, trav=trav) == 0, "以前の形（形式 2・入力の順）が作れる")
    T0 = tables(old); S0 = node_sets(old)
    check("node_reads" in T0["tabs"] and "node_reads_blk" not in T0["tabs"] and T0["meta"].get("sorted") == "input", "形式 2 は node_reads", T0["meta"].get("sorted"))
    check(len(S0) > 0.9 * N, "以前の形でノードにリードがある", len(S0))

    res = {}
    for rust in RUST:
        tag = "rust" if rust else "python"
        for nm, extra in (("既定", []), ("チャンク多", ["--chunk-visits", "150"]), ("葉の順", ["--sort", "leaf"]), ("名前なし", ["--no-name-index"]), ("run 小", ["--sort-run-mb", "0.07"])):
            w = os.path.join(td, tag, nm)
            rc = build(w, [R, f"S1={a}", R, f"S2={b}"], rust, extra, trav=trav)
            check(rc == 0, f"{tag}/{nm}: 作れる", rc)
            if rc: continue
            T = tables(w); res[(tag, nm)] = (w, T)
            check("node_reads_blk" in T["tabs"] and "node_reads" not in T["tabs"], f"{tag}/{nm}: 形式 3（node_reads_blk だけ）", sorted(T["tabs"]))
            check(T["meta"].get("node_reads_format") == "3" and int(T["meta"].get("node_blk", 0)) >= 1 and T["meta"].get("reads_schema") == "chunked-v3",
                  f"{tag}/{nm}: read_meta（形式 3・塊の大きさ）", {k: T["meta"].get(k) for k in ("node_reads_format", "node_blk", "reads_schema")})
            want_sort = "leaf" if nm == "葉の順" else "linear"
            check(T["meta"].get("sorted") == want_sort, f"{tag}/{nm}: read_meta.sorted={want_sort}", T["meta"].get("sorted"))
            if nm != "名前なし":
                S = node_sets(w)
                check(S == S0, f"{tag}/{nm}: ノード → リードの集合が以前と同じ", sum(1 for g in set(S) | set(S0) if S.get(g) != S0.get(g)))
            check(T["er"] == T0["er"] and T["lc"] == T0["lc"], f"{tag}/{nm}: 辺の支持・葉の深さが以前と同じ")
            check([r[2] for r in T["src"]] == [r[2] for r in T0["src"]], f"{tag}/{nm}: 整列の数が同じ", (T["src"], T0["src"]))
            for s in ("S1", "S2"):
                ok, n = keys_sorted(w, s, None if nm == "葉の順" else skey)
                check(ok, f"{tag}/{nm}: {s} の実体の行が位置の順（{n} 行）")
            if nm != "名前なし":
                # aln_id は実体の行の順（voff の昇順）、サンプルごとに続いた番号
                vo = {}; okv = True
                for aid, sn, v, _ in T["aln"]:
                    if sn in vo and v <= vo[sn]: okv = False
                    vo[sn] = v
                check(okv, f"{tag}/{nm}: aln_id の順 = 実体の行の順")
            if nm == "既定":
                check(b"bq:Z:" not in body(w, "S1"), f"{tag}/{nm}: 落とすタグ（bq）は実体に無い")
                # 以前の形の実体と、行の集合が同じ（並びだけ違う）
                check(sorted(body(w, "S1").split(b"\n")) == sorted(body(old, "S1").split(b"\n")) and body(w, "S1") != body(old, "S1"),
                      f"{tag}/{nm}: 実体の行の集合は以前と同じで並びが違う")

    if have_rust:
        for nm in ("既定", "チャンク多", "葉の順", "名前なし", "run 小"):
            if ("python", nm) in res and ("rust", nm) in res:
                (wp, Tp), (wr, Tr) = res[("python", nm)], res[("rust", nm)]
                same = all(Tp[k] == Tr[k] for k in ("er", "lc", "src", "chunk", "aln", "nr"))
                check(same, f"rust == python（{nm}）: 表の中身が同じ", [k for k in ("er", "lc", "src", "chunk", "aln", "nr") if Tp[k] != Tr[k]])
                check(all(body(wp, s) == body(wr, s) for s in ("S1", "S2")), f"rust == python（{nm}）: 実体がバイト単位で同じ")

    # 追記: S1 を作ってから S2 を足す
    for rust in RUST:
        tag = "rust" if rust else "python"
        w = os.path.join(td, tag, "追記")
        rc1 = build(w, [R, f"S1={a}"], rust, trav=trav)
        db = os.path.join(w, "base.db")
        r = subprocess.run([sys.executable, RA, db, "--out-dir", os.path.join(w, "reads"), "--tmp", w, R, f"S2={b}", "--append"] + ([] if rust else ["--no-rust"]),
                           capture_output=True, text=True)
        if r.returncode: print(r.stderr[-2000:])
        check(rc1 == 0 and r.returncode == 0, f"{tag}/追記: 通る")
        if rc1 == 0 and r.returncode == 0:
            check(node_sets(w) == S0, f"{tag}/追記: ノード → リードの集合が一度に作ったものと同じ")
            T = tables(w); check(T["er"] == T0["er"] and T["lc"] == T0["lc"], f"{tag}/追記: 辺の支持・葉の深さが同じ")
            # 追記した形式 3 を詰め直す（rcompact 段）: 集合は同じ、read_meta は詰め直し済み
            r = subprocess.run([sys.executable, os.path.join(PREP, "reads_compact.py"), db + ".reads", "--tmp", w], capture_output=True, text=True)
            if r.returncode: print(r.stdout[-2000:], r.stderr[-2000:])
            T2 = tables(w)
            check(r.returncode == 0 and node_sets(w) == S0 and T2["meta"].get("node_reads_order") == "blk"
                  and T2["meta"].get("compacted_chunks") == str(len(T2["chunk"])), f"{tag}/追記: 詰め直し（reads_compact）の後も同じ", T2["meta"].get("compacted_chunks"))

    # 座標ごとの深さ（reads_xdepth.py）: 形式 2・入力の順と、形式 3・位置の順で depth の表が同じ
    def xdepth(w):
        r = subprocess.run([sys.executable, os.path.join(PREP, "reads_xdepth.py"), "--db", os.path.join(w, "base.db"), "--tmp", w], capture_output=True, text=True)
        if r.returncode: print(r.stdout[-2000:], r.stderr[-2000:]); return None
        c = sqlite3.connect(os.path.join(w, "base.db.xdepth")); d = c.execute("SELECT * FROM depth ORDER BY level, b, s").fetchall(); c.close(); return d
    if ("rust" if have_rust else "python", "既定") in res:
        d0 = xdepth(old); d1 = xdepth(res[("rust" if have_rust else "python", "既定")][0])
        check(d0 is not None and d0 == d1, "reads_xdepth: 形式 3・位置の順でも depth の表が以前と同じ")

    # 既存の実体（.gaf.zst）を入力にした作り直し（upgrade の道）: 以前の形の実体から形式 3・位置の順へ
    for rust in RUST:
        tag = "rust" if rust else "python"
        w = os.path.join(td, tag, "実体から")
        rc = build(w, [R, f"S1={os.path.join(old, 'reads', 'S1.gaf.zst')}", R, f"S2={os.path.join(old, 'reads', 'S2.gaf.zst')}", "--force-mismatch"], rust, trav=trav)
        check(rc == 0, f"{tag}/実体から: 作れる", rc)
        if rc == 0:
            check(node_sets(w) == S0, f"{tag}/実体から: ノード → リードの集合が以前と同じ")
            new_default = res.get((tag, "既定"))
            if new_default:
                check(all(body(w, s) == body(new_default[0], s) for s in ("S1", "S2")), f"{tag}/実体から: GAF から作った実体とバイト単位で同じ")

print("test_reads_format3:", "NG " + ", ".join(FAIL) if FAIL else "OK")
sys.exit(1 if FAIL else 0)
