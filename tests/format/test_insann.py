#!/usr/bin/env python3
"""挿入配列の検出（prep insann_build.py の detect 段）の単体試験。小さな合成のグラフで、RepeatMasker も minimap2 も要らない（数秒）。

守るもの:
  ・参照に無いノードの連なりのうち、前後が参照に揃い --min-bp 以上のものだけを挿入にする（短いもの・端のものは外す）
  ・逆向きに通る株の同じ挿入は同じアレルにまとまり、参照の区間と rdir が正しい
  ・置き換え（参照側にも配列がある）は参照の区間の長さに出る
  ・参照だけの配列（ほかの株が通らない）は side=ref
  ・綴った配列が向きどおり（逆向きは逆相補）

`amipa/tests/run.sh format` から呼ばれる。
"""
import json, os, sqlite3, subprocess, sys, tempfile, zlib
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PREP = os.path.join(HERE, "..", "..", "prep", "amipa_prep")
sys.path.insert(0, PREP)
from trav_arrays import put_array  # noqa: E402

FAIL = []
def check(cond, label, detail=""):
    print(f"  {'OK  ' if cond else 'NG  '}{label}{('  ' + str(detail)) if detail and not cond else ''}")
    if not cond: FAIL.append(label)

RC = str.maketrans("ACGT", "TGCA")
rc = lambda s: s.translate(RC)[::-1]

with tempfile.TemporaryDirectory() as td:
    rng = np.random.default_rng(1)
    rs = lambda n: "".join("ACGT"[i] for i in rng.integers(0, 4, n))
    # ノード 1..9: 1,2,3,5,7,9 は参照。4（60 bp）は挿入、6（20 bp）は短い挿入、8（80 bp）は参照の 7 を置き換える
    seqs = {1: rs(30), 2: rs(30), 3: rs(30), 4: rs(60), 5: rs(30), 6: rs(20), 7: rs(60), 8: rs(80), 9: rs(30), 10: rs(70)}
    N = 10
    ref = [(1, 1), (2, 1), (3, 1), (5, 1), (7, 1), (9, 1)]
    a1 = [(1, 1), (2, 1), (4, 1), (3, 1), (5, 1), (6, 1), (9, 1)]                # 7 を短い 6 で置き換え（数えない）
    a2 = [(9, 0), (8, 0), (5, 0), (3, 0), (4, 0), (2, 0), (1, 0)]   # 逆向き: 4 の挿入、7 を 8 で置き換え
    a3 = [(1, 1), (2, 1), (3, 1), (5, 1), (9, 1), (10, 1)]           # 7 を持たない（参照だけの配列）。10 は端なので数えない
    paths = [("REF#0#chr1", ref), ("S1#1#c1", a1), ("S2#1#c2", a2), ("S3#1#c3", a3)]
    D = os.path.join(td, "x.distill"); os.makedirs(D)
    sid = np.arange(1, N + 1, dtype=np.int32); np.save(f"{D}/s_id.npy", sid); np.save(f"{D}/s_bp.npy", np.array([len(seqs[i]) for i in sid], np.int32))
    blob = "".join(seqs[i] for i in sid).encode(); open(f"{D}/s_seq.bin", "wb").write(blob)
    np.save(f"{D}/s_seq_off.npy", np.r_[0, np.cumsum([len(seqs[i]) for i in sid])].astype(np.int64))
    tok = np.array([t for _, p in paths for t, _ in p], np.int32); ori = np.array([o for _, p in paths for _, o in p], np.uint8)
    np.save(f"{D}/p_tok.npy", tok); np.save(f"{D}/p_ori.npy", ori); np.save(f"{D}/p_off.npy", np.r_[0, np.cumsum([len(p) for _, p in paths])].astype(np.int64))
    np.save(f"{D}/p_start.npy", np.zeros(len(paths), np.int64)); open(f"{D}/p_names.txt", "w").write("".join(n + "\n" for n, _ in paths))
    T = os.path.join(td, "x.trav"); con = sqlite3.connect(T)
    con.executescript("CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT); CREATE TABLE haps(hid INTEGER PRIMARY KEY, hap TEXT); CREATE TABLE paths(pid INTEGER PRIMARY KEY, path TEXT, hid INTEGER, orient INTEGER, relation INTEGER, excluded INTEGER, ntok INTEGER, bp INTEGER); CREATE TABLE arrays(name TEXT PRIMARY KEY, dtype TEXT, n INTEGER, blob BLOB);")
    con.execute("INSERT INTO meta VALUES ('params', ?)", (json.dumps({"seed_ref": "REF"}),))
    for i, (n, _) in enumerate(paths): con.execute("INSERT INTO haps VALUES (?,?)", (i, n.rsplit("#", 1)[0])); con.execute("INSERT INTO paths VALUES (?,?,?,1,0,0,0,0)", (i, n, i))
    X = np.full(N + 1, -1, np.int32); X[[1, 2, 3, 5, 7, 9]] = [0, 1, 2, 3, 4, 5]
    cur = con.cursor(); put_array(cur, "x_of_dense", X); put_array(cur, "x_fill", X); put_array(cur, "bp", np.r_[0, [len(seqs[i]) for i in range(1, N + 1)]].astype(np.int32))
    con.commit(); con.close()
    W = os.path.join(td, "w")
    r = subprocess.run([sys.executable, os.path.join(PREP, "insann_build.py"), "--trav", T, "--distill", D, "--out", os.path.join(td, "x.insann"), "--min-bp", "50", "--step", "detect", "--work", W], capture_output=True, text=True)
    check(r.returncode == 0, "detect が走る", r.stderr[-500:])
    d = sqlite3.connect(f"{W}/detect.db")
    ins = d.execute("SELECT hid, side, ref_contig, ref_s, ref_e, bp, rdir, aid, strand, x0, x1 FROM ins ORDER BY hid, ref_s").fetchall()
    got = [(h, s, rs_, re_, bp, rd) for h, s, _, rs_, re_, bp, rd, *_ in ins]
    # 参照の位置: 1=0-30, 2=30-60, 3=60-90, 5=90-120, 7=120-180, 9=180-210
    want = [(1, "alt", 60, 60, 60, 1), (2, "alt", 60, 60, 60, -1), (2, "alt", 120, 180, 80, -1), (0, "ref", 120, 180, 60, 1)]
    check(sorted(got) == sorted(want), "挿入の位置・長さ・向き（短い 20 bp と端の 70 bp は数えない）", f"got={got}")
    a = {(h, rs_): (aid, st) for h, _, _, rs_, _, _, _, aid, st, _, _ in ins}
    check(a[(1, 60)][0] == a[(2, 60)][0], "逆向きの株の同じ挿入は同じアレル")
    check(a[(1, 60)][1] == -a[(2, 60)][1], "向きの印が逆")
    seq0 = zlib.decompress(d.execute("SELECT z FROM seq WHERE aid=?", (a[(1, 60)][0],)).fetchone()[0]).decode()
    check(seq0 in (seqs[4], rc(seqs[4])), "綴った配列（代表の向き）")
    s2 = zlib.decompress(d.execute("SELECT z FROM seq WHERE aid=?", (a[(2, 120)][0],)).fetchone()[0]).decode()
    check(s2 in (seqs[8], rc(seqs[8])), "置き換えの配列")
    rq = d.execute("SELECT seq FROM refseq WHERE ref_s=120 AND ref_e=180").fetchone()
    check(rq is not None and rq[0] == seqs[7], "置き換えられた参照の配列（参照の向き）", rq)
    xs = {(h, rs_): (x0, x1) for h, _, _, rs_, _, _, _, _, _, x0, x1 in ins}
    check(xs[(1, 60)] == (1, 2), "合意座標は前後の端のノード", xs[(1, 60)])

print("===== " + ("PASS" if not FAIL else "FAIL: " + ", ".join(FAIL)))
sys.exit(1 if FAIL else 0)
