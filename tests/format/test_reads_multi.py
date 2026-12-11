#!/usr/bin/env python3
"""1 サンプルに複数の GAF を渡すリードの取り込み（reads_attach.py）の単体試験。小さな合成の GAF で数秒。

守るもの:
  ・`--reads S=a.gaf.gz,b.gaf` と `--reads S=a.gaf.gz --reads S=b.gaf` が、2 本を連結した 1 本の GAF と同じ中身になる
    （read_src は 1 行、整列の数・node_reads・集計の表・実体 <S>.gaf.zst の中身が一致）
  ・最後の行に改行の無い GAF の後ろでも、次のファイルの行とつながらない
  ・別のサンプルは別の sample_no のまま
  ・Rust（reads_core）が読み込めればその経路も、無ければ --no-rust の経路だけを試す

`amipa/tests/run.sh format` から呼ばれる。
"""
import gzip, os, sqlite3, subprocess, sys, tempfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PREP = os.path.join(HERE, "..", "..", "prep", "amipa_prep")
RA = os.path.join(PREP, "reads_attach.py")
sys.path.insert(0, PREP)
import shutil  # noqa: E402

FAIL = []
def check(cond, label, detail=""):
    print(f"  {'OK  ' if cond else 'NG  '}{label}{('  ' + str(detail)) if detail and not cond else ''}")
    if not cond: FAIL.append(label)

N = 40   # 葉 1..N、大きさ 10 bp
rng = np.random.default_rng(7)

def gaf_line(name, k0, k):
    toks = "".join(f">{i}" for i in range(k0, k0 + k))
    L = 10 * k
    return f"{name}\t{L}\t0\t{L}\t+\t{toks}\t{L}\t0\t{L}\t{L}\t{L}\t60\tcs:Z::{L}\n"

def lines(prefix, n):
    out = []
    for j in range(n):
        k = int(rng.integers(1, 6)); k0 = int(rng.integers(1, N - k + 2))
        out.append(gaf_line(f"{prefix}{j}", k0, k))
    return out

def summary(work, sample_ids):
    con = sqlite3.connect(os.path.join(work, "base.db.reads"))
    tabs = {r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='table'")}
    src = con.execute("SELECT sample_no, sample_id, n_reads FROM read_src ORDER BY sample_no").fetchall()
    aln = con.execute("SELECT aln_id, sample_no FROM read_aln ORDER BY aln_id").fetchall()
    nr = con.execute("SELECT count(*) FROM " + ("node_reads_blk" if "node_reads_blk" in tabs else "node_reads")).fetchone()[0]
    er = sorted(con.execute("SELECT * FROM edge_reads").fetchall()) if "edge_reads" in tabs else None
    lc = sorted(con.execute("SELECT * FROM leaf_cov").fetchall()) if "leaf_cov" in tabs else None
    con.close()
    body = {}
    for s in sample_ids:
        fz = os.path.join(work, "reads", f"{s}.gaf.zst")
        if shutil.which("zstd"):
            body[s] = subprocess.run(["zstd", "-dcq", fz], capture_output=True).stdout
        else:   # zstd の CLI が無い（コンテナ）: 容器の枠を順に展開する
            from zstd_seek import SeekableZstdReader
            r = SeekableZstdReader(fz)
            body[s] = b"".join(r._frame(i) for i in range(len(r.csize))); r.close()
    return dict(src=src, aln=aln, nr=nr, er=er, lc=lc, body=body)

def build(work, reads_args, rust):
    os.makedirs(work, exist_ok=True)
    db = os.path.join(work, "base.db")
    sqlite3.connect(db).execute("CREATE TABLE stats(maxlayer INTEGER)").connection.commit()
    ids = np.arange(1, N + 1, dtype=np.int64)
    np.savez_compressed(db + ".leafsizes.npz", ids=ids, sizes=np.full(N, 10, np.int64), maxlayer=np.int64(0))
    os.utime(db + ".leafsizes.npz", None)
    cmd = [sys.executable, RA, db, "--out-dir", os.path.join(work, "reads")] + reads_args + ([] if rust else ["--no-rust"])
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        print(r.stderr[-3000:])
    return r.returncode

try:
    import reads_core
    paths = [False, True]
except Exception:
    paths = [False]
    print("  （reads_core を読み込めないので --no-rust の経路だけ）")

with tempfile.TemporaryDirectory() as td:
    A = lines("a", 300); B = lines("b", 200); C = lines("c", 150)
    a = os.path.join(td, "a.gaf.gz"); b = os.path.join(td, "b.gaf"); c = os.path.join(td, "c.gaf")
    with gzip.open(a, "wt") as f: f.writelines(A[:-1] + [A[-1].rstrip("\n")])   # 最後の行に改行なし
    with open(b, "w") as f: f.writelines(B)
    with open(c, "w") as f: f.writelines(C)
    cat = os.path.join(td, "ab.gaf")
    with open(cat, "w") as f: f.writelines(A + B)

    for rust in paths:
        tag = "rust" if rust else "python"
        print(f"## {tag}")
        rc0 = build(os.path.join(td, tag, "cat"), ["--reads", f"S1={cat}", "--reads", f"S2={c}"], rust)
        rc1 = build(os.path.join(td, tag, "comma"), ["--reads", f"S1={a},{b}", "--reads", f"S2={c}"], rust)
        rc2 = build(os.path.join(td, tag, "repeat"), ["--reads", f"S1={a}", "--reads", f"S2={c}", "--reads", f"S1={b}"], rust)
        check(rc0 == rc1 == rc2 == 0, f"{tag}: 3 通りとも通る", (rc0, rc1, rc2))
        if rust and rc0 == 0 and rc1 != 0:
            print(f"  （読み込んだ reads_core {reads_core.__file__} は複数の GAF に未対応の古いビルド。prep/core/reads_core を作り直す）")
        if FAIL: continue
        s0 = summary(os.path.join(td, tag, "cat"), ["S1", "S2"])
        s1 = summary(os.path.join(td, tag, "comma"), ["S1", "S2"])
        s2 = summary(os.path.join(td, tag, "repeat"), ["S1", "S2"])
        check([r[1] for r in s1["src"]] == ["S1", "S2"], f"{tag}: read_src はサンプルごとに 1 行", s1["src"])
        check(s1["src"][0][2] == len(A) + len(B), f"{tag}: S1 の整列の数 = 2 本の和", s1["src"])
        for nm, s in (("カンマ", s1), ("繰り返し", s2)):
            check(s["src"] == s0["src"], f"{tag}: {nm}: read_src が連結の 1 本と同じ", (s["src"], s0["src"]))
            check(s["aln"] == s0["aln"], f"{tag}: {nm}: read_aln が同じ")
            check(s["nr"] == s0["nr"], f"{tag}: {nm}: node_reads の行数が同じ", (s["nr"], s0["nr"]))
            check(s["er"] == s0["er"] and s["lc"] == s0["lc"], f"{tag}: {nm}: 辺の支持・葉の深さが同じ")
            if s["body"]["S1"] is not None:
                check(s["body"] == s0["body"], f"{tag}: {nm}: 実体 <S>.gaf.zst の中身が同じ")

print("test_reads_multi:", "NG " + ", ".join(FAIL) if FAIL else "OK")
sys.exit(1 if FAIL else 0)
