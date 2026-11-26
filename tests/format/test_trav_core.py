#!/usr/bin/env python3
"""trav 段の Rust core（trav_core）の単体試験。合成のパス（染色体 2 本の参照・株ごとの SNP・逆位・転座・重複・冗長コンティグ）で数十秒。

守るもの:
  ・trav_build.py の Rust の経路（trav_core）と Python の経路（AMIPA_TRAV_PY=1）の .trav が表ごとに同じ（meta の built と入出力のパスは除く）
  ・走査の並びの数（--workers 1 と 3）で出力が変わらない

trav_core が無ければ（ホストに Rust で入れていない）比較は飛ばす。`amipa/tests/run.sh format` から呼ばれる。
"""
import hashlib, json, os, sqlite3, subprocess, sys, tempfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PREP = os.path.join(HERE, "..", "..", "prep", "amipa_prep")

FAIL = []
def check(cond, label, detail=""):
    print(f"  {'OK  ' if cond else 'NG  '}{label}{('  ' + str(detail)) if detail and not cond else ''}")
    if not cond: FAIL.append(label)


def build(D):
    rng = np.random.default_rng(7)
    L = 1500; chrs = [np.arange(1, L + 1), np.arange(L + 1, 2 * L + 1)]; nxt = [2 * L + 1]
    alt = {}   # 参照のノード → 代わりのノード（SNP のバブル）
    for c in chrs:
        for v in c[5::7]: alt[int(v)] = nxt[0]; nxt[0] += 1
    paths, names = [], []
    def add(name, seq): names.append(name); paths.append(np.asarray(seq, np.int32))
    for ci, c in enumerate(chrs): add(f"REF#0#chr{ci + 1}", c)
    for s in range(14):
        for hp in (1, 2):
            whole = []
            for ci, c in enumerate(chrs):
                seq = [alt[int(v)] if int(v) in alt and rng.random() < 0.4 else int(v) for v in c]
                if s % 3 == 0: a = 300 + 10 * s; seq[a:a + 120] = seq[a:a + 120][::-1]          # 逆位
                if s % 4 == 1: a = 700; seq = seq[:a] + seq[a + 80:a + 200] + seq[a:a + 80] + seq[a + 200:]   # 局所の入れ替わり
                if s % 5 == 2: a = 900; seq = seq[:a + 60] + seq[a:a + 60] + seq[a + 60:]          # 縦列の重複（2 回通る）
                whole.append(seq)
            if s % 6 == 3: whole[0], whole[1] = whole[0][:1000] + whole[1][1000:], whole[1][:1000] + whole[0][1000:]   # 転座
            k = 0
            for ci, seq in enumerate(whole):
                cuts = sorted(rng.choice(np.arange(200, len(seq) - 200), size=int(rng.integers(0, 3)), replace=False).tolist())
                for a_, b_ in zip([0] + cuts, cuts + [len(seq)]):
                    add(f"S{s}#{hp}#ctg{k}", seq[a_:b_]); k += 1
            if s % 7 == 4: add(f"S{s}#{hp}#ctg{k}", whole[0][100:400])   # 冗長（同じ株の他のコンティグに丸ごと含まれる）
    N = nxt[0] - 1
    os.makedirs(D)
    tok = np.concatenate(paths); off = np.concatenate(([0], np.cumsum([p.size for p in paths]))).astype(np.int64)
    np.save(f"{D}/p_tok.npy", tok.astype(np.int32)); np.save(f"{D}/p_off.npy", off)
    np.save(f"{D}/id_map.npy", np.arange(1, N + 1, dtype=np.int64))
    np.save(f"{D}/s_id.npy", np.arange(1, N + 1, dtype=np.int32)); np.save(f"{D}/s_bp.npy", rng.integers(1, 60, N).astype(np.int32))
    open(f"{D}/p_names.txt", "w").write("\n".join(names) + "\n")
    json.dump({"N": N, "P": len(names), "ref_samples": ["REF"]}, open(f"{D}/meta.json", "w"))


def table_hashes(f):
    c = sqlite3.connect(f"file:{f}?mode=ro", uri=True); out = {}
    for (t,) in c.execute("select name from sqlite_master where type='table' order by name").fetchall():
        h = hashlib.sha256()
        for r in c.execute(f'select * from "{t}" order by rowid'):
            if t == "meta" and r[0] == "built": continue
            if t == "meta" and r[0] == "params": d = json.loads(r[1]); d.pop("out", None); r = (r[0], json.dumps(d, sort_keys=True))
            h.update(repr(r).encode())
        out[t] = h.hexdigest()
    return out


def run(D, out, env_extra, workers):
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", NUMBA_NUM_THREADS="1", **env_extra)
    p = subprocess.run([sys.executable, os.path.join(PREP, "trav_build.py"), "--distill", D, "--seed-ref", "REF", "--out", out, "--workers", str(workers)],
                       env=env, capture_output=True, text=True)
    if p.returncode != 0: print(p.stderr[-3000:])
    return p.returncode == 0


def main():
    print("[trav_core] trav 段の Rust core と Python の経路")
    try:
        import trav_core  # noqa: F401
        have = True
    except ImportError:
        have = False
    with tempfile.TemporaryDirectory() as td:
        D = os.path.join(td, "g.db.distill"); build(D)
        ok = run(D, f"{td}/py.trav", {"AMIPA_TRAV_PY": "1", "AMIPA_REQUIRE_CORES": "0"}, 1); check(ok, "Python の経路が通る")
        ok3 = run(D, f"{td}/py3.trav", {"AMIPA_TRAV_PY": "1", "AMIPA_REQUIRE_CORES": "0"}, 3); check(ok3, "Python の経路（並び 3）が通る")
        if ok and ok3: check(table_hashes(f"{td}/py.trav") == table_hashes(f"{td}/py3.trav"), "Python の経路は並びの数に依らず同じ")
        if not have:
            print("  --  trav_core が無いので Rust との比較は飛ばす")
        else:
            for w in (1, 3):
                okr = run(D, f"{td}/rs{w}.trav", {"AMIPA_REQUIRE_CORES": "1"}, w); check(okr, f"Rust の経路（並び {w}）が通る")
                if ok and okr:
                    a_, b_ = table_hashes(f"{td}/py.trav"), table_hashes(f"{td}/rs{w}.trav")
                    check(a_ == b_, f"Rust の経路（並び {w}）の .trav が Python と表ごとに同じ", [t for t in a_ if a_[t] != b_.get(t)])
        if ok:
            c = sqlite3.connect(f"{td}/py.trav"); ntrav = c.execute("select count(*) from trav").fetchone()[0]; nrep = c.execute("select count(*) from reps").fetchone()[0]
            nex = c.execute("select count(*) from paths where excluded=1").fetchone()[0]
            check(ntrav > 0 and nrep > 0 and nex > 0, "合成のグラフが通過・反復・冗長コンティグを含む", (ntrav, nrep, nex))
    print("[trav_core] " + ("NG: " + ", ".join(FAIL) if FAIL else "OK"))
    sys.exit(1 if FAIL else 0)


if __name__ == "__main__":
    main()
