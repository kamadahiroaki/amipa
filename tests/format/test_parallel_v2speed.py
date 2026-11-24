#!/usr/bin/env python3
"""並列化しても出力が変わらないことの単体試験（v2-speed）。数秒。

守るもの:
  ・trav_build.py の --workers（スレッドで並べる走査）が 1 と 3 で同じ .trav を出す（meta の built・params.out・workers 以外の全表）。
    塊を小さくして（AMIPA_TRAV_CHUNK_TOK）塊の境が多くできるようにする
  ・insann_build.py の RepeatMasker の塊の切り方（_rm_split）が、RepeatMasker の SimpleBatcher の詰め方のバッチの境でだけ切る。
    塊ごとに詰め直したバッチの並びが、1 本の入力を詰めたバッチの並びと同じになる（GC で選ぶ行列がバッチの中身で決まるため）

`amipa/tests/run.sh format` から呼ばれる。
"""
import json, os, sqlite3, subprocess, sys, tempfile, importlib.util
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PREP = os.path.join(HERE, "..", "..", "prep", "amipa_prep")
FAIL = []
def check(cond, label, detail=""):
    print(f"  {'OK  ' if cond else 'NG  '}{label}{('  ' + str(detail)) if detail and not cond else ''}")
    if not cond: FAIL.append(label)

# ---- 1. trav_build --workers ----
def make_distill(D, rng):
    """参照 1 本と株 12 本（置換・挿入・逆位・重複を少し）。ノード 1..N"""
    os.makedirs(D)
    N0 = 3000; ref = list(range(1, N0 + 1)); nxt = N0 + 1; paths = [("REF#0#chr1", ref, 0)]
    for h in range(12):
        p = list(ref)
        for _ in range(30):   # 置換・挿入
            i = int(rng.integers(10, len(p) - 10))
            if rng.random() < 0.5: p[i] = nxt; nxt += 1
            else: p[i:i] = [nxt, nxt + 1]; nxt += 2
        if h % 3 == 0: i = int(rng.integers(100, 2500)); p[i:i + 200] = p[i:i + 200][::-1]   # 逆位（ノードの順だけ）
        if h % 4 == 1: i = int(rng.integers(100, 2500)); p[i:i] = p[i - 50:i]                   # 縦の重複
        cut = int(rng.integers(1200, 1800)) if h % 5 == 2 else None                          # 2 本のコンティグに割れる株
        if cut: paths += [(f"S{h}#1#c1", p[:cut], 0), (f"S{h}#1#c2", p[cut:], 0)]
        else: paths.append((f"S{h}#1#c1", p, 0))
    N = nxt - 1
    np.save(f"{D}/s_id.npy", np.arange(1, N + 1, dtype=np.int32)); np.save(f"{D}/s_bp.npy", rng.integers(1, 200, N).astype(np.int32))
    np.save(f"{D}/id_map.npy", np.arange(1, N + 1, dtype=np.int64))
    tok = np.concatenate([np.array(p, np.int32) for _, p, _ in paths]); np.save(f"{D}/p_tok.npy", tok)
    np.save(f"{D}/p_off.npy", np.r_[0, np.cumsum([len(p) for _, p, _ in paths])].astype(np.int64))
    open(f"{D}/p_names.txt", "w").write("".join(n + "\n" for n, _, _ in paths))
    json.dump({"N": N, "ref_samples": ["REF"]}, open(f"{D}/meta.json", "w"))

def dump_trav(p):
    c = sqlite3.connect(p); out = {}
    for (t,) in c.execute("select name from sqlite_master where type='table'"):
        rows = list(c.execute(f'select * from "{t}" order by rowid'))
        if t == "meta":
            m = {k: json.loads(v) for k, v in rows if k != "built"}; m.get("params", {}).pop("out", None); rows = m
        out[t] = rows
    return out

with tempfile.TemporaryDirectory() as td:
    rng = np.random.default_rng(3); D = os.path.join(td, "x.distill"); make_distill(D, rng)
    res = {}
    for w in (1, 3):
        env = {**os.environ, "AMIPA_TRAV_CHUNK_TOK": "4000", "NUMBA_CACHE_DIR": td}
        r = subprocess.run([sys.executable, os.path.join(PREP, "trav_build.py"), "--distill", D, "--seed-ref", "REF", "--out", f"{td}/w{w}.trav", "--workers", str(w)],
                           capture_output=True, text=True, env=env)
        check(r.returncode == 0, f"trav_build --workers {w} が走る", r.stderr[-800:])
        if r.returncode == 0: res[w] = dump_trav(f"{td}/w{w}.trav")
    if len(res) == 2:
        check(res[1].get("trav") and len(res[1]["trav"]) > 10, "通過がある（試験のグラフが意味を持つ）", len(res[1].get("trav", [])))
        for t in sorted(res[1]): check(res[1][t] == res[3].get(t), f"trav_build: 表 {t} が --workers 1 と 3 で同じ")

# ---- 2. insann の RepeatMasker の塊 ----
def pack(lens, frag=60000, ovl=2000):
    """RepeatMasker SimpleBatcher._packBatches の写し: バッチ = [(配列の番号, 片の番号 or None)…] の並び"""
    batches = []; cur = []; ctr = 0
    for i, L in enumerate(lens):
        if ctr > 0 and ctr + L > frag * 1.25: batches.append(cur); cur = []; ctr = 0
        if L > frag:
            d = 2
            while (L + (d - 1) * ovl) / d > frag: d += 1
            if ctr > 0: batches.append(cur); cur = []; ctr = 0
            for k in range(d): batches.append([(i, k)])
            cur = []; ctr = 0
        else:
            cur.append((i, None)); ctr += L
    if ctr > 0: batches.append(cur)
    return batches

src = open(os.path.join(PREP, "insann_build.py")).read()
ns = {"os": os}
exec(src[src.index("RM_FRAG = 60000"):src.index("def run_rm():")], ns)
with tempfile.TemporaryDirectory() as td:
    rng = np.random.default_rng(5)
    lens = [int(x) for x in np.concatenate([rng.integers(50, 3000, 300), rng.integers(20000, 70000, 40), rng.integers(70000, 300000, 8)])]
    rng.shuffle(lens)
    fa = f"{td}/rm.fa"; open(fa, "w").write("".join(f">a{i}\n{'A' * L}\n" for i, L in enumerate(lens)))
    for K in (2, 5, 16, 1000):
        load = ns["_rm_split"](fa, K, f"{td}/c{K}")
        files = [f"{td}/c{K}/c{k:03d}.fa" for k in range(len(load))]
        ids = []; per = []
        for f_ in files:
            ls = []; 
            for ln in open(f_):
                if ln.startswith(">"): ids.append(int(ln[2:])); ls.append(0)
                else: ls[-1] += len(ln.rstrip("\n"))
            per.append(ls)
        check(ids == list(range(len(lens))), f"塊 {K}: 入力の順の連続した区間で、全部の配列を 1 回ずつ")
        glob = pack(lens); off = 0; mine = []
        for ls in per:
            mine += [[(i + off, k) for i, k in b] for b in pack(ls)]; off += len(ls)
        check(mine == glob, f"塊 {K}（実際 {len(load)}）: 塊ごとに詰めたバッチの並び = 1 本を詰めた並び")
    check(abs(max(ns["_rm_split"](fa, 4, f"{td}/b4")) - sum(lens) / 4) < 0.25 * sum(lens), "塊 4: 塩基がおおむね揃う")

print("RESULT:", "OK" if not FAIL else f"NG {FAIL}")
sys.exit(1 if FAIL else 0)
