#!/usr/bin/env python3
"""distill の 1 回読み（v2-speed D2）が 2 回読みとバイト一致するかの単体試験。小さな合成の GFA で数秒。

守るもの:
  ・疎らな id（dense 化あり）・連番（identity）・S 行のタグ・id が大きすぎて表引きにしない場合 で、
    出力の全ファイル（npy・p_names・meta）と ① 用 GFA が 2 回読み（AMIPA_DISTILL_ONEPASS=0）と同じ
  ・P 行・7 列に満たない W 行・H 行（S 行の前と後）を以前どおりに扱う
numba が無い環境では 1 回読みは使われない（それも確かめる）。`amipa/tests/run.sh format` から呼ばれる。
"""
import filecmp, os, random, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
DISTILL = os.path.join(HERE, "..", "..", "prep", "amipa_prep", "distill.py")
FAIL = []
def check(cond, label, detail=""):
    print(f"  {'OK  ' if cond else 'NG  '}{label}{('  ' + str(detail)) if detail and not cond else ''}")
    if not cond: FAIL.append(label)


def synth(path, mode):
    random.seed(3)
    ident = mode == "ident"
    rng = range(10, 10 ** 9) if mode == "big" else range(10, 5000)
    ids = list(range(1, 201)) if ident else random.sample(rng, 200)
    with open(path, "w") as f:
        f.write("H\tVN:Z:1.1\tRS:Z:REF\n")
        for i in ids:
            sq = "".join(random.choice("ACGT") for _ in range(random.randint(1, 30)))
            f.write(f"S\t{i}\t{sq}" + (f"\tLN:i:{len(sq)}" if (mode == "tags" and i % 3) else "") + "\n")
        f.write("H\tXX:Z:mid\n")
        for _ in range(300):
            a, b = random.sample(ids, 2)
            f.write(f"L\t{a}\t{random.choice('+-')}\t{b}\t{random.choice('+-')}\t0M\n")
        for k in range(5):
            w = random.sample(ids, 40)
            f.write(f"P\tREF#0#c{k}[{k * 10}-{k * 10 + 5}]\t{','.join(str(x) + random.choice('+-') for x in w)}\t*\n")
        for k in range(20):
            w = [random.choice(ids) for _ in range(random.randint(0, 60))]
            f.write(f"W\tS{k % 7}\t{k % 2 + 1}\tchr{k % 3}\t{k * 3 if k % 4 else '*'}\t{k * 3 + 99}\t"
                    f"{''.join(random.choice('<>') + str(x) for x in w)}\n")
        f.write("W\tbad\t1\tchrX\t0\t1\n")


def run(gfa, out, onepass):
    env = {**os.environ, "AMIPA_DISTILL_ONEPASS": "1" if onepass else "0", "OPENBLAS_NUM_THREADS": "1"}
    r = subprocess.run([sys.executable, DISTILL, "--gfa", gfa, "--out", out, "--emit-dense-gfa", out + ".dense.gfa"],
                       env=env, capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


try:
    import numba  # noqa: F401
    have_numba = True
except Exception:
    have_numba = False

with tempfile.TemporaryDirectory() as td:
    for mode in ("sparse", "ident", "tags", "big"):
        g = os.path.join(td, f"{mode}.gfa"); synth(g, mode)
        r2, l2 = run(g, os.path.join(td, f"{mode}.2"), False)
        r1, l1 = run(g, os.path.join(td, f"{mode}.1"), True)
        check(r1 == 0 and r2 == 0, f"{mode}: 両方とも終わる", l1[-300:] + l2[-300:])
        used = "(1 回読み)" in l1
        check(used == have_numba, f"{mode}: 1 回読みを{'使った' if have_numba else '使わない（numba 無し）'}", l1[-300:])
        a, b = os.path.join(td, f"{mode}.2"), os.path.join(td, f"{mode}.1")
        fa, fb = sorted(os.listdir(a)), sorted(os.listdir(b))
        check(fa == fb, f"{mode}: ファイルの一覧が同じ", (fa, fb))
        diff = [f for f in fa if f in fb and not filecmp.cmp(os.path.join(a, f), os.path.join(b, f), shallow=False)]
        check(not diff, f"{mode}: 全ファイルがバイト一致（{len(fa)} 個）", diff)
        da, db = a + ".dense.gfa", b + ".dense.gfa"
        check(os.path.exists(da) == os.path.exists(db) and (not os.path.exists(da) or filecmp.cmp(da, db, shallow=False)),
              f"{mode}: ① 用 GFA が同じ（{'あり' if os.path.exists(da) else '無し'}）")

print("test_distill_onepass:", "PASS" if not FAIL else f"FAIL {FAIL}")
sys.exit(1 if FAIL else 0)
