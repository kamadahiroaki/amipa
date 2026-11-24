#!/usr/bin/env python3
"""lod の hap の辺の重み（infomap_supernode.build_quotient_hap_and_edgew_np）を、パスの区間ごとの子（spawn）に分けても
以前の逐次（トークンごとの辞書の版 build_quotient_hap_and_edgew）と同じになるかの単体試験（v2-speed L1）。数秒。

守るもの: App A の商辺の重み w・App B の生辺の重み edge_w（「直前の hap と違えば +1」を区間の境でつなぐ）、
パス数・hap 数が、子 1・2・5 本で以前と一致すること。同じ hap が区間をまたいで続く・戻る並びを含む。
`amipa/tests/run.sh format` から呼ばれる。
"""
import os, random, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
PREP = os.path.join(HERE, "..", "..", "prep", "amipa_prep")
sys.path.insert(0, PREP)
FAIL = []
def check(cond, label, detail=""):
    print(f"  {'OK  ' if cond else 'NG  '}{label}{('  ' + str(detail)) if detail and not cond else ''}")
    if not cond: FAIL.append(label)

def main():
    try:
        import infomap_supernode as ims
    except Exception as e:      # balanced_expand などが無い環境
        print(f"test_hapw_workers: SKIP（{e}）"); return 0

    with tempfile.TemporaryDirectory() as td:
        random.seed(5)
        ids = list(range(1, 301))
        g = os.path.join(td, "g.gfa")
        with open(g, "w") as f:
            for i in ids:
                f.write(f"S\t{i}\tA\n")
            edges = set()
            for _ in range(500):
                a, b = random.sample(ids, 2); edges.add((a, b))
            for a, b in sorted(edges):
                f.write(f"L\t{a}\t+\t{b}\t+\t0M\n")
            # 同じ hap が並ぶ・戻る（S1#1 → S2#1 → S1#1 ...）。辺は L 行に無いものも混ざる
            haps = ["S1#1", "S2#1", "S1#1", "S3#2", "S3#2", "S2#1", "S1#1", "S4#1"] * 3
            for k, h in enumerate(haps):
                w = [random.choice(ids[:120]) for _ in range(random.randint(1, 80))]
                f.write(f"W\t{h.split('#')[0]}\t{h.split('#')[1]}\tc{k % 4}\t0\t9\t{''.join(random.choice('<>') + str(x) for x in w)}\n")
        d = os.path.join(td, "d")
        subprocess.run([sys.executable, os.path.join(PREP, "distill.py"), "--gfa", g, "--out", d],
                       check=True, capture_output=True, env={**os.environ, "OPENBLAS_NUM_THREADS": "1"})
        super_of = {i: (i - 1) // 7 for i in ids if i % 11}
        struct = set()
        for a, b in sorted(edges):
            sa, sb = super_of.get(a), super_of.get(b)
            if sa is not None and sb is not None and sa != sb:
                struct.add((min(sa, sb), max(sa, sb)))
        ref = ims.build_quotient_hap_and_edgew(g, super_of, struct, floor=1, distill=d)
        for W in (1, 2, 5):
            got = ims.build_quotient_hap_and_edgew_np(super_of, struct, d, floor=1, workers=W)
            check(got[0] == ref[0], f"子 {W}: App A の重み w が以前と同じ（{len(ref[0])} 辺）")
            check(dict(got[3]) == dict(ref[3]), f"子 {W}: App B の重み edge_w が以前と同じ（{len(ref[3])} 辺）")
            check(got[1:3] == ref[1:3] and got[4] == ref[4], f"子 {W}: パス数・hap 数", (got[1:3], ref[1:3]))

    print("test_hapw_workers:", "PASS" if not FAIL else f"FAIL {FAIL}")
    return 1 if FAIL else 0


if __name__ == "__main__":   # spawn の子がこのファイルを読み直しても試験を走らせない
    sys.exit(main())
