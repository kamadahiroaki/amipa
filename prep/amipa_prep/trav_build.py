#!/usr/bin/env python3
"""trav 段: 錨・座標・通過・境界・持続度の木・反復を distill から作り、サイドカー <db>.trav に書く（2026-10-22 の構築器 synteny2_build.py を 11-02 に prep へ移した）。

  1. 出現回数（ハプロタイプごとの 2 回以上出るノードの一覧。ハプロタイプ単位。丸ごと別コンティグに含まれるコンティグは除く）
  2. 強い錨（1 回だけ出る株 ≥ support_strong、2 回以上の株 ≤ max_multi）→ コンティグの向きを揃え、隣接の多数決の有向グラフ → トポロジカル順
  3. 残りの候補（≥2 株で 1 回）を、持つ株ごとに両脇の強い錨から補間し、中央値を座標、ばらつき ≤ tol なら錨（順序一貫）、超えれば「場所が株で違う」
  4. 通過: コンティグごとに座標のある錨を辿り、区分単調（ε）と跳び（J）で切る。同じコンティグで座標区間が重なる通過にコピー番号
  5. 境界: 通過の端（再編成）と被覆（その座標を通るハプロタイプ数）の変化（有無）。持続度の木（狭い原子から弱い境界を潰す）
  6. 反復: 株ごとに 2 回以上出るノードの連なり（出現単位）
出力: <out>（SQLite）。使い方: trav_build.py --distill D --seed-ref <参照パスの名前の頭> --out X.trav（既定の引数は ecoli50・ヒト chr20–22 で使ってきた値）
続けて trav_xfill.py（錨でない葉の座標）と trav_super.py（スーパーノードの座標）が同じ .trav に表を足す
"""
import argparse, collections, heapq, json, os, sqlite3, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from trav_arrays import put_array, NpyRange
from pathnames import resolve_ref, sample_of, distill_ref_samples
import numpy as np
from numba import njit

ap = argparse.ArgumentParser()
ap.add_argument("--distill", required=True); ap.add_argument("--seed-synteny", default="", help="向きと同順の種に古い木（.synteny）の dcol を使う。無ければ --seed-ref の参照パスから作る（11-02）"); ap.add_argument("--gap-fill", type=int, default=1, help="強い錨の片で覆われない区間を補間の錨で切り直して片を足す（11-02）"); ap.add_argument("--reorder-blocks", type=int, default=1, help="大きな塊を種の順に並べ直す（11-02）"); ap.add_argument("--fix-misplaced", type=int, default=1, help="参照の位置が周りと大きく違う小さな連なり（大きな塊未満）を、株の大半がつなぐ参照の順の位置へ戻す（11-23）"); ap.add_argument("--seed-ref", default="", help="種にする参照パスの名前の頭（例 GRCh38）。空なら先頭のパス"); ap.add_argument("--out", required=True)
ap.add_argument("--support-strong", type=float, default=0.5); ap.add_argument("--max-multi", type=float, default=0.1); ap.add_argument("--tol", type=float, default=3.0, help="補間座標のばらつき（強い錨の順位の単位）")
ap.add_argument("--eps", type=int, default=10); ap.add_argument("--J", type=int, default=2000); ap.add_argument("--min-anchors", type=int, default=10); ap.add_argument("--floor-bp", type=int, default=500)
ap.add_argument("--contained", type=float, default=0.9, help="他コンティグとこの割合以上を共有するコンティグは冗長として一意性の計算から除く")
ap.add_argument("--consist", type=float, default=0.1, help="順序一貫の選別: 後ろ向き・跳びがこの割合を超える株で起きる錨を外す"); ap.add_argument("--rounds", type=int, default=3); ap.add_argument("--reloc-rounds", type=int, default=10, help="挿入片の置き直しの最大回数（0 で無効）"); ap.add_argument("--seg-multi", type=int, default=1, help="通過の切り出しに、そのハプロタイプが 2 回以上通る錨も使う（11-02。0 で旧来の 1 回だけ。座標を作る段は常に 1 回だけ）。2 回通るハプロタイプの区間が通過として残らず、行が出なかった")
ap.add_argument("--score-gate", type=int, default=1, help="3c・3d の並べ直しは、全株の強い錨の並びの跳び（|Δx| > J）の延べ数が減るときだけ採る（11-26）"); ap.add_argument("--fix-runs", type=int, default=1, help="3e: 参照パス（参照の株のコンティグ）の中の連なりを、種の前後へ移すと株の跳びが減るときだけ移す。最大の回数（0 で無効。11-26）"); ap.add_argument("--fix-runs-max", type=int, default=200); ap.add_argument("--fix-runs-check", type=int, default=30, help="3e で通過の切り出しまで回して採点する案の数の上限（全ゲノムで 1 回 約 2 分）")
ap.add_argument("--interp-gap", type=int, default=2000, help="補間で錨を置くのは、両隣の強い錨の順位の差がこれ以下のときだけ（0 で制限なし。11-25）")
ap.add_argument("--workers", type=int, default=0, help="トークンの走査を並べる子プロセスの数（0 = 環境変数 AMIPA_TRAV_WORKERS、無ければ 1）。出力は数に依らず同じ（v2-speed）")
ap.add_argument("--stray-fix", type=int, default=2, help="3f: 孤立した錨の置き直しの最大回数（0 で無効。12-18）"); ap.add_argument("--allele-cols", type=int, default=1, help="3g: 対立ノードの x を 1 つの列にまとめる（xcol・列ごとの xbp。0 で以前と同じ x ごと。12-18）")
ap.add_argument("--seg-anchors", default="strong", help="通過の切り出しに使う錨: strong（強い錨だけ）| all（補間で置いた錨も）"); ap.add_argument("--rep-gap", type=int, default=20); ap.add_argument("--rep-gap-bp", type=int, default=500); ap.add_argument("--rep-min-bp", type=int, default=500)
a = ap.parse_args(); T0 = time.time()
OVF_BATCH = 5_000_000; ADJ_BATCH = OVF_BATCH   # 隣接の組を足し込む単位（int64 で 40 MB）。11-02: 5,000 万（400 MB）だと混んだ計算ノードで一時配列の確保（np.unique の複製）が遅く、1 回の集計が 13 秒〜245 秒とばらついた
def _mem():   # 現在の常駐メモリと最大値（GB）。段ごとのメモリを測る（11-02、全ゲノムの見積もり用）
    try:
        st = dict(l.split(":", 1) for l in open("/proc/self/status") if l.startswith(("VmRSS", "VmHWM"))); return f"RSS {int(st['VmRSS'].split()[0]) / 1e6:.1f}/{int(st['VmHWM'].split()[0]) / 1e6:.1f}G"
    except Exception: return ""
def log(*x): print(f"[{time.time()-T0:7.1f}s {_mem()}]", *x, file=sys.stderr, flush=True)
# np.add.at / minimum.at / maximum.at の代わり（11-02）。ufunc.at は 1 要素ごとの処理が遅く、順序一貫の選別と補間のループで時間の大半を占めた。
# 同じ順に 1 要素ずつ処理するので結果（浮動小数の和の順も）は元と同じ
@njit(cache=True)
def _add_at(a, idx, v):
    for k in range(idx.size): a[idx[k]] += v[k]
@njit(cache=True)
def _add1_at(a, idx):
    for k in range(idx.size): a[idx[k]] += 1
@njit(cache=True)
def _min_at(a, idx, v):
    for k in range(idx.size):
        if v[k] < a[idx[k]]: a[idx[k]] = v[k]
@njit(cache=True)
def _max_at(a, idx, v):
    for k in range(idx.size):
        if v[k] > a[idx[k]]: a[idx[k]] = v[k]

D = a.distill
# p_tok は mmap せず、パスの区間を pread で読む（仮想メモリが p_tok の大きさに比例しないように。p_ori は使わないので開かない。scale, 11-21）
# trav-speed（11-27）: p_tok はこの段で 20 回近く頭から終わりまで読む。全ゲノム v2 では 152.8 GB・stripe 1（1 つの OST）で、混んだノードでは
#   スレッドごとの pread が 1 回の全走査あたり 500 s かかった（読み待ち。cpu は 1.5 コア）。大きいときは最初に 1 回だけ順に読んで $TMPDIR
#   （ノードのローカル・quota の外）へ写し、以降はそれを読む（中身は同じ。段の終わりに消す）。AMIPA_TRAV_LOCAL=0 で写さない・=1 で大きさに依らず写す
P_TOK_PATH = D + "/p_tok.npy"; _LOCAL_DIR = None
def _local_copy():
    global P_TOK_PATH, _LOCAL_DIR
    mode = os.environ.get("AMIPA_TRAV_LOCAL", "auto"); src = D + "/p_tok.npy"; size = os.path.getsize(src)
    if mode == "0" or (mode == "auto" and size < (4 << 30)): return
    import tempfile, shutil, atexit
    tdir = os.environ.get("TMPDIR") or tempfile.gettempdir()
    try: free = shutil.disk_usage(tdir).free
    except OSError: return
    if free < size + max(20 << 30, size // 4): log(f"p_tok をローカルに写さない（{tdir} の空き {free / 1e9:.0f} GB < {size / 1e9:.0f} GB＋余裕）"); return
    _LOCAL_DIR = tempfile.mkdtemp(prefix="trav_ptok.", dir=tdir); atexit.register(shutil.rmtree, _LOCAL_DIR, True)
    dst = os.path.join(_LOCAL_DIR, "p_tok.npy"); t0_ = time.time()
    with open(src, "rb", buffering=0) as fi, open(dst, "wb", buffering=0) as fo:
        buf = bytearray(64 << 20); mv = memoryview(buf)
        while True:
            k = fi.readinto(buf)
            if not k: break
            fo.write(mv[:k])
    if os.path.getsize(dst) != size: raise IOError("p_tok の写しの大きさが合わない")
    P_TOK_PATH = dst; log(f"p_tok をローカルに写した: {size / 1e9:.1f} GB・{time.time() - t0_:.0f} s（{tdir}）")
_local_copy()
p_tok = NpyRange(P_TOK_PATH); p_off = np.load(D + "/p_off.npy"); id_map = np.load(D + "/id_map.npy")
names = open(D + "/p_names.txt").read().splitlines(); NP = len(names); N = len(id_map)
_sid = np.load(D + "/s_id.npy"); _sbp = np.load(D + "/s_bp.npy"); bp = np.zeros(N + 1, np.int64); bp[_sid] = _sbp
def hap_of(nm):
    # PanSN（sample#hap#contig）。# の無い名前（全ゲノム MC の参照 `GRCh38.chr1` など、P 行）は最初の . の前を sample、ハプロタイプ 0 とする（11-02。
    # 以前は名前そのままで、GRCh38 の 2,580 本がそれぞれ別のハプロタイプになった）
    f = nm.split("#")
    if len(f) >= 3: return f[0] + "#" + f[1]
    if len(f) == 2: return f[0] + "#0"
    return (nm.split(".", 1)[0] if "." in nm else nm) + "#0"
haps = sorted({hap_of(n) for n in names}); hidx = {h: i for i, h in enumerate(haps)}; H = len(haps); phap = np.array([hidx[hap_of(n)] for n in names])
paths_of = collections.defaultdict(list)
for pi, h in enumerate(phap): paths_of[int(h)].append(pi)
tok = lambda pi: np.asarray(p_tok[p_off[pi]:p_off[pi + 1]])
# 走査の関数（1 パスずつ・トークンの配列を返り値に残さない）は、スレッドごとの読みの場所を使い回す（trav-speed, 11-27。パスごとに新しい配列を確保すると、
#   混んだノードではページの割り当てが遅れる）。返す配列は使い回しの場所の見え方なので、次の tokb の前に使い終えること
import threading as _thr0
_TOKB = _thr0.local()
def tokb(pi):
    v, _TOKB.buf = p_tok.read_into(int(p_off[pi]), int(p_off[pi + 1]), getattr(_TOKB, "buf", None)); return v
# Rust core（trav_core、trav-speed 11-27）: 走査（関係と出現回数・隣接の組・成分の挿入・順序一貫・補間・置き直し・採点・連なりの切れ目）を Rust で。
#   出力は Python の経路と同じ。イメージの中（AMIPA_REQUIRE_CORES=1）では core が無ければ止める（Python に戻らない）。AMIPA_TRAV_PY=1 で Python の経路（照合用）
TC = None
if not os.environ.get("AMIPA_TRAV_PY"):
    try:
        import trav_core as TC
    except ImportError:
        if os.environ.get("AMIPA_REQUIRE_CORES") == "1": raise SystemExit("trav_core（Rust）が入っていない。イメージを作り直すこと（AMIPA_REQUIRE_CORES=1 のため Python の経路には戻らない）")
    if TC is not None and p_tok.dtype != np.int32:
        if os.environ.get("AMIPA_REQUIRE_CORES") == "1": raise SystemExit(f"trav_core は int32 の p_tok だけ読む（{p_tok.dtype}）")
        TC = None
PT = (P_TOK_PATH, int(p_tok.off), p_off.astype(np.int64))   # trav_core に渡す（ファイル・データの始まり・パスの区切り）
def _items(pis): return np.asarray(list(pis), np.int64)
# ---- トークンの走査の並列（v2-speed, 11-24） ----
# パスごとの計算（トークンの読み・強い錨の抜き出し・補間の位置など）をスレッドで並べ、結果をパスの順に受け取って、親（呼び出し側）が
# 以前と同じ順に足し込む（浮動小数の和の順も、隣接の組の数え方も以前のまま）ので、出力は並びの数に依らず同じ。
# プロセス（fork）にしないのは、AGE がジョブの全プロセスの仮想メモリを足して s_vmem×スロットと比べるため（fork の子は親の大きさ × 子の数に
# 数えられ、全ゲノムでは落ちる。v2-speed memtest、job 133344932）。numpy の大きな配列の処理と pread は GIL を放すので、スレッドで並ぶ。
# 先に出す塊は「並びの数 + 2」まで（受け取り待ちの結果のメモリは塊の大きさ CHUNK_TOK × その数で決まる）
import itertools as _itl, concurrent.futures as _cf
NW = a.workers or int(os.environ.get("AMIPA_TRAV_WORKERS") or 1)
_NWC = max(1, NW)   # trav_core のスレッド数
CHUNK_TOK = int(os.environ.get("AMIPA_TRAV_CHUNK_TOK") or 20_000_000)   # 1 つの塊のトークン数の目安
def _pm_mem():
    st = {}
    try:
        for l in open("/proc/self/status"):
            if l.startswith(("VmHWM", "VmPeak")): st[l.split(":")[0]] = int(l.split()[1]) / 1048576
    except OSError: pass
    return st
def _pm_chunks(items, weight, nmin):
    items = list(items); w = [max(1, int(weight(i))) for i in items] if weight else [1] * len(items)
    tot = sum(w); tgt = max(1, min(CHUNK_TOK, -(-tot // max(1, nmin))))
    out = []; cur = []; cw = 0
    for i, wi in zip(items, w):
        cur.append(i); cw += wi
        if cw >= tgt: out.append(cur); cur = []; cw = 0
    if cur: out.append(cur)
    return out
_PROF = bool(os.environ.get("AMIPA_TRAV_PROFILE"))   # 走査ごとの時間とトークン数を出す（出力は変わらない。trav-speed）
def pmap(fn, items, weight=None, label=""):
    """fn(項目) をスレッドで計算し、items の順に結果を 1 つずつ返す（生成子）。並び 1 なら以前と同じくその場で 1 つずつ"""
    items = list(items)
    if _PROF:
        t0_ = time.time(); ntok_ = sum(int(weight(i)) for i in items) if weight else 0
        yield from _pmap(fn, items, weight)
        log(f"  [走査] {label}: {len(items):,} 件・トークン {ntok_:,}・{time.time() - t0_:.1f} s"); return
    yield from _pmap(fn, items, weight)
def _pmap(fn, items, weight):
    if NW <= 1 or len(items) < 2:
        for i in items: yield fn(i)
        return
    run1 = lambda c: [fn(i) for i in c]
    with _cf.ThreadPoolExecutor(NW) as ex:
        it = iter(_pm_chunks(items, weight, 4 * NW)); pend = collections.deque(ex.submit(run1, c) for c in _itl.islice(it, NW + 2))
        while pend:
            r = pend.popleft().result()
            nx = next(it, None)
            if nx is not None: pend.append(ex.submit(run1, nx))
            yield from r
ptok_w = lambda pi: int(p_off[pi + 1] - p_off[pi])
def seed_ref_part(prefix):
    """種（11-02）: 参照パスのトークンの順位。参照に無いノードは、各パスで直前に通った順位のあるノードの値（先頭は次の値）を前に埋め、パスをまたいだ平均 + 0.5。
    最後に順位へ直す（同点はノード番号順）。古い木の dcol（参照の骨格＋補間の合意列）と同じ考え方を distill だけで作る。ここは参照パスの順位まで"""
    refs = [pi for pi, n in enumerate(names) if (sample_of(n).lower() == prefix.lower() if prefix else pi == 0)]   # 11-17: 頭の一致でなく sample の一致（大小無視）
    # 参照の alt・random・chrUn などの断片は種に使わない（全ゲノム MC の GRCh38 は 2,580 本のうち主な染色体 24 本）。最長の 1% 以上の長さのパスだけ
    if len(refs) > 1:
        rl = np.array([p_off[pi + 1] - p_off[pi] for pi in refs]); refs = [pi for pi, l in zip(refs, rl) if l >= 0.01 * rl.max()]
    if not refs: log(f"種: --seed-ref {prefix!r} に当たるパスが無いので先頭のパス {names[0]} を使う"); refs = [0]
    seed = np.full(N + 1, np.nan); r0 = 0.0; bnd_ = []
    for pi in refs:
        bnd_.append(r0)
        t = tok(pi).astype(np.int64); new_ = np.isnan(seed[t]); u, first = np.unique(t[new_], return_index=True); o = np.argsort(first)
        seed[u[o]] = r0 + np.arange(u.size); r0 += u.size
    return refs, seed, r0, bnd_
def _seed_path_t(t, seed):
    t = t.astype(np.int64); v = seed[t]; k = ~np.isnan(v)
    if not k.any() or k.all(): return None
    idx = np.where(k, np.arange(t.size), -1); last = np.maximum.accumulate(idx); fst = int(np.flatnonzero(k)[0])
    fill = np.where(last >= 0, v[np.maximum(last, 0)], v[fst]); m = ~k
    return t[m].astype(np.int64), fill[m]
def seed_finish(refs, seed, r0, bnd_, ssum, scnt):
    un = np.isnan(seed) & (scnt > 0); seed[un] = ssum[un] / scnt[un] + 0.5
    seed[np.isnan(seed)] = r0 + 1
    rank = np.empty(N + 1, np.int64); rank[np.lexsort((np.arange(N + 1), seed))] = np.arange(N + 1)
    log(f"種: 参照パス {len(refs)} 本（{names[refs[0]]} …）順位 {int(r0):,}、前埋め {int(un.sum()):,}、どのパスも参照に届かない {int((seed == r0 + 1).sum()):,}")
    global seed_bounds, seed_paths; seed_paths = list(refs); seed_bounds = np.searchsorted(np.sort(seed), np.array(bnd_ + [r0 + 1]), side="left")   # 参照パスごとの種の順位の区切り（大きな塊の並べ直しに使う）
    return rank
def _seed_ordered(seed):
    """前埋めの和をパスの順に足す（以前と同じ順）。和が 2^53 を超えて丸めが起きうるときだけ使う"""
    ssum = np.zeros(N + 1); scnt = np.zeros(N + 1)
    for r_ in pmap(lambda pi: _seed_path_t(tokb(pi), seed), range(NP), ptok_w, "種"):
        if r_ is None: continue
        tm, fm = r_; _add_at(ssum, tm, fm); _add1_at(scnt, tm)   # 11-02: パスごとにノード数の長さの bincount を足していた（パス数 × ノード数。全ゲノムで 80 分）
    return ssum, scnt
seed_bounds = None; seed_paths = []
KAHN_STALL = (np.zeros(0, np.int64), np.zeros(0, np.int64))
SEEDP = None   # 参照パスの順位まで（前埋めは 1 の走査で一緒に足す。trav-speed）
if a.seed_synteny:
    con0 = sqlite3.connect("file:%s?mode=ro" % a.seed_synteny, uri=True); dt, n_, b_ = con0.execute("select dtype,n,blob from arrays where name='dcol'").fetchone(); dcol = np.frombuffer(b_, np.dtype(dt)).astype(np.int64); con0.close()
else:
    # 参照の選び方は前処理の全段で 1 つ（pathnames.resolve_ref、11-17）
    a.seed_ref, _why = resolve_ref(names, a.seed_ref or None, distill_ref_samples(D)); log(f"参照: {a.seed_ref}（{_why}）")
    SEEDP = seed_ref_part(a.seed_ref)
log(f"ノード {N:,} パス {NP} ハプロタイプ {H}")

def _rep_of(pi, h, t, m):
    """6. 反復（出現単位）: パス pi（ハプロタイプ h、トークン t）の m（そのハプロタイプで 2 回以上出るノード）の連なり"""
    out = []
    if not m.any(): return out
    e = np.diff(np.concatenate(([0], m.view(np.int8), [0]))); st = np.flatnonzero(e == 1); en = np.flatnonzero(e == -1); cum = np.concatenate(([0], np.cumsum(bp[t])))
    ms, me = [int(st[0])], [int(en[0])]
    for s_, e_ in zip(st[1:], en[1:]):
        if s_ - me[-1] <= a.rep_gap and cum[s_] - cum[me[-1]] <= a.rep_gap_bp: me[-1] = int(e_)
        else: ms.append(int(s_)); me.append(int(e_))
    for s_, e_ in zip(ms, me):
        if cum[e_] - cum[s_] >= a.rep_min_bp: out.append((pi, int(h), s_, e_, int(cum[e_] - cum[s_])))
    return out
# ---- 1 の数えの部品（trav-speed, 11-27）: スレッドごとに N+1 の数えの配列を 1 組だけ持って使い回す（使った所だけ 0 に戻す） ----
_TL = _th_local = __import__("threading").local()
def _tbuf():
    if not hasattr(_TL, "c"): _TL.c = np.zeros(N + 1, np.int32); _TL.l = np.zeros(N + 1, np.int32)
    return _TL.c, _TL.l
@njit(nogil=True, cache=True)
def _distinct_add(t, cnt, last, tag):
    # パス（番号 tag）に現れるノードごとに cnt を 1 足す（同じパスで 2 回目以降は足さない）。以前の int16 の数えとは、読む側で int16 に直して揃える
    for k in range(t.size):
        v = t[k]
        if last[v] != tag:
            last[v] = tag; cnt[v] += 1
@njit(nogil=True, cache=True)
def _reset2(t, cnt, last):
    for k in range(t.size): cnt[t[k]] = 0; last[t[k]] = 0
@njit(nogil=True, cache=True)
def _count_add(t, c):
    for k in range(t.size): c[t[k]] += 1
@njit(nogil=True, cache=True)
def _count_apply(t, c, cnt1, cntm):
    # c[v] == 1 → cnt1 に 1、c[v] >= 2 → cntm に 1（ノードごとに 1 回。符号を反転して済みの印にする）。2 回以上のノード数を返す
    nm = 0
    for k in range(t.size):
        v = t[k]; x = c[v]
        if x > 0:
            if x == 1: cnt1[v] += 1
            else: cntm[v] += 1; nm += 1
            c[v] = -x
    return nm
@njit(nogil=True, cache=True)
def _count_take(t, c, out, k):
    # 2 回以上のノードを out に集め、数えを 0 に戻す
    for j in range(t.size):
        v = t[j]; x = c[v]
        if x < 0:
            if x <= -2: out[k] = v; k += 1
            c[v] = 0
    return k
# ---- 1. コンティグの関係と出現回数 ----
relation = np.zeros(NP, np.int8)        # 0 普通, 1 丸ごと含まれる（冗長）, 2 端の重なり, 3 内部共有
def _rel_hap(h, ts):
    ps = paths_of[h]; out = []
    if len(ps) < 2: return out
    cntc, last = _tbuf()
    for j, pi in enumerate(ps): _distinct_add(ts[pi], cntc, last, j + 1)   # cntc[np.unique(t)] += 1 と同じ（パスごとに 1 回）
    for pi in ps:
        t = ts[pi]; sh = cntc[t].astype(np.int16) >= 2
        if not sh.any(): continue
        w = bp[t]; frac = w[sh].sum() / max(1, w.sum()); idx = np.flatnonzero(sh); n = t.size
        if frac >= a.contained: out.append((pi, 1))
        elif ((idx < 0.05 * n) | (idx >= 0.95 * n)).all(): out.append((pi, 2))
        else: out.append((pi, 3))
    for pi in ps: _reset2(ts[pi], cntc, last)   # 使った所だけ 0 に戻す（次のハプロタイプで使い回す）
    return out
_hap_w = lambda h: sum(ptok_w(pi) for pi in paths_of[h])
# 出現回数はハプロタイプごとの「2 回以上出るノード」の一覧（整列済み）だけを持つ（11-02）。以前はノード × ハプロタイプの表 C（uint8）で、
# 全ゲノム 8,142 万ノード × 92 で 7.5 GB、ハプロタイプ数に比例して増えた。使うのは「そのハプロタイプで 1 回だけか / 2 回以上か」と
# ノードごとの数（cnt1: 1 回だけ通るハプロタイプ数、cntm: 2 回以上）だけ。除外したコンティグ（冗長）は数えない
MULTI = [np.zeros(0, np.int64)] * H
cnt1 = np.zeros(N + 1, np.int32); cntm = np.zeros(N + 1, np.int32)
import threading as _th
_mlock = _th.Lock()
def _multi_hap(h, ts, reps_of):
    # ハプロタイプごとの数え上げをスレッドで。cnt1・cntm への足し込みは整数なので順に依らず同じ（足す所だけ鍵をかける）
    ps = [pi for pi in paths_of[h] if not excl[pi]]
    if not ps: return
    # trav-speed（11-27）: 以前は np.bincount(minlength=N+1) と N+1 の真偽の配列 2 本をハプロタイプごとに確保し（v2 全ゲノムで 1 回 1.6 GB × 464）、
    #   混んだノードでは新しいページの確保（直接の回収）で段全体が 10 倍遅れた。スレッドごとの数えの配列を使い回し、トークンで触れた所だけを見る。値は同じ
    c_, _l = _tbuf(); tl = [ts[pi] for pi in ps]
    for t in tl: _count_add(t, c_)
    for pi, t in zip(ps, tl):   # 反復（6）: multi(t, h)＝このハプロタイプ（除外を除く）で 2 回以上＝c_[t] >= 2
        r_ = _rep_of(pi, int(phap[pi]), t, c_[t] >= 2)
        if r_: reps_of[pi] = r_
    with _mlock:
        nm = 0
        for t in tl: nm += _count_apply(t, c_, cnt1, cntm)
        mh = np.empty(nm, np.int64); k = 0
        for t in tl: k = _count_take(t, c_, mh, k)
        mh.sort(); MULTI[h] = mh
# trav-speed（11-27）: 関係（冗長コンティグ）と出現回数を、ハプロタイプのトークンを 1 回読んで続けて数える。冗長かどうかは同じハプロタイプの
#   パスだけで決まるので、そのハプロタイプの関係を書いてから出現回数を数えれば以前（全ハプロタイプの関係 → 出現回数）と同じ。以前は p_tok を 3 回なめていた
#   同じ読みで、種の前埋めの和（参照の順位は整数なので 2^53 未満なら足す順に依らず同じ値。超えたらパスの順に足し直す）・反復（6）・パスの bp も数える
excl = np.zeros(NP, bool); pbp = [0] * NP; reps_of = {}
if SEEDP is not None: ssum = np.zeros(N + 1); scnt = np.zeros(N + 1); _slock = _th.Lock()
def _relmulti_hap(h):
    ts = {pi: tok(pi) for pi in paths_of[h]}
    if SEEDP is not None:
        for pi in paths_of[h]:
            r_ = _seed_path_t(ts[pi], SEEDP[1])
            if r_ is not None:
                with _slock: _add_at(ssum, r_[0], r_[1]); _add1_at(scnt, r_[0])
    for pi in paths_of[h]: pbp[pi] = int(bp[ts[pi]].sum())
    if len(paths_of[h]) >= 2:
        for pi, rv in _rel_hap(h, ts): relation[pi] = rv; excl[pi] = rv == 1
    _multi_hap(h, ts, reps_of)
_seed_redo = False
if TC is not None:
    _t0 = time.time(); _ho = np.zeros(H + 1, np.int64); _ho[1:] = np.cumsum([len(paths_of[h]) for h in range(H)]); _hp = np.array([pi for h in range(H) for pi in paths_of[h]], np.int64)
    _r = TC.stage1(*PT, _ho, _hp, bp.astype(np.int64), SEEDP[1] if SEEDP is not None else np.zeros(0), float(a.contained), int(a.rep_gap), int(a.rep_gap_bp), int(a.rep_min_bp), _NWC)
    relation[:] = _r["relation"]; excl[:] = relation == 1; pbp = _r["pbp"].tolist(); cnt1 = _r["cnt1"]; cntm = _r["cntm"]
    _mo, _mv = _r["multi_off"], _r["multi_vals"]; MULTI = [_mv[_mo[h]:_mo[h + 1]] for h in range(H)]
    _rp = _r["reps"].reshape(-1, 5); reps_of = {}; reps = [tuple(r_) for r_ in _rp.tolist()]
    if SEEDP is not None: ssum = _r["ssum"]; scnt = _r["scnt"]; _seed_redo = bool(_r["seed_over"])
    del _r, _rp
    if _PROF: log(f"  [走査] 関係と出現回数（trav_core）: {time.time() - _t0:.1f} s")
else:
    for _ in pmap(_relmulti_hap, range(H), _hap_w, "関係と出現回数"): pass
    reps = [r_ for pi in range(NP) for r_ in reps_of.get(pi, ())]   # パスの順（以前の 6 の走査と同じ並び）
assert np.array_equal(excl, relation == 1); del reps_of
if SEEDP is not None:
    if _seed_redo or float(ssum.max(initial=0.0)) > 2.0 ** 53: log("種: 前埋めの和が 2^53 を超えるのでパスの順に足し直す"); ssum, scnt = _seed_ordered(SEEDP[1])
    dcol = seed_finish(*SEEDP, ssum, scnt); del ssum, scnt
cnt1[0] = cntm[0] = 0
ANYMULTI = cntm > 0   # どれかのハプロタイプで 2 回以上出るノード（ほとんどのトークンはここで落ちるので、二分探索はその分だけ）
MOFF = np.zeros(H + 1, np.int64); MOFF[1:] = np.cumsum([m_.size for m_ in MULTI]); MVALS = np.concatenate(MULTI).astype(np.int64) if H else np.zeros(0, np.int64)   # trav_core に渡す形
PHAP = phap.astype(np.int64); NONEXCL = None
def _tc(fn, *args):   # trav_core の走査（共通の引数を前に足す）
    t0_ = time.time(); r_ = fn(*PT, *args)
    if _PROF: log(f"  [走査] {fn.__name__}（trav_core）: {time.time() - t0_:.1f} s")
    return r_
# trav-speed（11-27）: トークンの選び出しを 1 回の numba のループに（以前は numpy の配列演算を 6〜8 回、それぞれ一時配列を確保していた）。値は同じ
@njit(nogil=True, cache=True)
def _multi_k(t, anym, mh):
    out = np.zeros(t.size, np.bool_)
    if mh.size == 0: return out
    for k in range(t.size):
        v = t[k]
        if anym[v]:
            i = np.searchsorted(mh, v)
            if i < mh.size and mh[i] == v: out[k] = True
    return out
@njit(nogil=True, cache=True)
def _so_k(t, strong_, anym, mh, need_once):
    """t のうち strong_ で、need_once なら そのハプロタイプで 1 回だけ出るノード（t[strong[t] & once(t, h)] と同じ並び）"""
    out = np.empty(t.size, t.dtype); n = 0
    for k in range(t.size):
        v = t[k]
        if strong_[v]:
            if need_once and anym[v] and mh.size > 0:
                i = np.searchsorted(mh, v)
                if i < mh.size and mh[i] == v: continue
            out[n] = v; n += 1
    return out[:n].copy()
@njit(nogil=True, cache=True)
def _sox_k(t, strong_, anym, mh, need_once, X_):
    """_so_k の錨の X_（X_ >= 0 のものだけ）。np.where(use, X_[t], -1) の >= 0 の値の並びと同じ"""
    out = np.empty(t.size, np.int64); n = 0
    for k in range(t.size):
        v = t[k]
        if strong_[v]:
            if need_once and anym[v] and mh.size > 0:
                i = np.searchsorted(mh, v)
                if i < mh.size and mh[i] == v: continue
            x = X_[v]
            if x >= 0: out[n] = x; n += 1
    return out[:n].copy()
def multi(t, h):
    """トークン列 t のうち、ハプロタイプ h で 2 回以上出るノード（元の C[t, h] >= 2）"""
    return _multi_k(t, ANYMULTI, MULTI[h])
def strong_once(t, h):
    """t[strong[t] & once(t, h)]"""
    return _so_k(t, strong, ANYMULTI, MULTI[h], True)
def once(t, h):
    """ハプロタイプ h で 1 回だけ出るノード（元の C[t, h] == 1。t は除外していないパスのトークン）"""
    return ~multi(t, h)
log(f"冗長コンティグ {int(excl.sum())}（端の重なり {int((relation==2).sum())}、内部共有 {int((relation==3).sum())}）; 候補錨 {int((cnt1>=2).sum()):,}")

# ---- 2. 強い錨の多数決順（順序一貫の選別つき） ----
@njit(cache=True)
def _comp_ins(cs, rr, main):
    """パスの強い錨の並び（成分 cs、順位 rr）で、骨格（main）以外の成分に入る所ごとに (成分, 直前の骨格の順位。無ければその錨の順位)"""
    oc = np.empty(cs.size, np.int64); ov = np.empty(cs.size, np.float64); n = 0; prev_other = -1.0; prev_c = -1
    for k in range(cs.size):
        c = cs[k]
        if c != prev_c:
            if c != main and prev_c >= 0 and prev_c != c:
                oc[n] = c; ov[n] = prev_other if prev_other >= 0 else rr[k]; n += 1
            prev_c = c
        if c == main: prev_other = rr[k]
    return oc[:n], ov[:n]
@njit(cache=True)
def _find_alive(p, by_dcol, done, nxt_alive):
    root = p
    while root < by_dcol.size and done[by_dcol[root]]:
        root = nxt_alive[root + 1] if nxt_alive[root + 1] != root + 1 else root + 1
    q = p
    while q < root:
        nq = nxt_alive[q + 1] if q + 1 < nxt_alive.size else q + 1
        nxt_alive[q] = root; q = nq if nq > q else q + 1
    return root
@njit(cache=True)
def _kahn(snodes, indeg, start, eb, crank, dcol, by_dcol, pos_of, N):
    """Kahn 法（build_order の説明どおり）。ヒープの要素は (成分の順, dcol, ノード)、最前線は (成分の順 × (N+2) + 残りの入次数, dcol, ノード)。
    直前に置いたノードの後続で準備できたもの（local、LIFO・dcol の小さい方を先に）を優先。詰まったら最前線、それも空なら種の順で直前の次"""
    done = np.zeros(N + 1, np.bool_); rank = np.full(N + 1, -1.0); nxt_alive = np.arange(by_dcol.size + 1)
    heap = [(np.int64(0), np.int64(0), np.int64(0))]; heap.pop()
    frontier = [(np.int64(0), np.int64(0), np.int64(0))]; frontier.pop()
    for n in snodes:
        if indeg[n] == 0: heap.append((crank[n], dcol[n], n))
    heapq.heapify(heap)
    r = 0; stalls = 0; far = 0; last = -1; local = [np.int64(0)]; local.pop(); M = np.int64(N + 2)
    snode = [np.int64(0)]; snode.pop(); fnode = [np.int64(0)]; fnode.pop()   # 11-23: 詰まりで置いたノード（最前線・種の順）の記録（置き違いの診断）
    while r < snodes.size:
        n = -1
        while len(local) > 0:
            c = local.pop()
            if not done[c] and indeg[c] == 0:
                n = c; break
        while n < 0 and len(heap) > 0:
            it = heapq.heappop(heap); c = it[2]
            if not done[c] and indeg[c] == 0:
                n = c; break
        if n < 0:
            while len(frontier) > 0:
                it = heapq.heappop(frontier); c = it[2]
                if not done[c] and indeg[c] == it[0] % M and crank[c] == it[0] // M:
                    n = c; break
            if n >= 0:
                stalls += 1; snode.append(n)
            else:
                p = _find_alive(pos_of[last] + 1 if last >= 0 else 0, by_dcol, done, nxt_alive)
                if p >= by_dcol.size: p = _find_alive(0, by_dcol, done, nxt_alive)
                n = by_dcol[p]; stalls += 1; far += 1; fnode.append(n)
        done[n] = True; rank[n] = r; r += 1; last = n
        local = [np.int64(0)]; local.pop()
        for j in range(start[n], start[n + 1]):
            m = eb[j]
            if done[m]: continue
            indeg[m] -= 1
            if indeg[m] <= 0:
                heapq.heappush(heap, (crank[m], dcol[m], m)); local.append(m)
            else:
                heapq.heappush(frontier, (crank[m] * M + indeg[m], dcol[m], m))
        if len(local) > 1:   # dcol の小さい方を先に（LIFO なので逆順に積む。元の list.sort(key=-dcol) と同じ安定な並べ替え）
            la = np.empty(len(local), np.int64)
            for k in range(len(local)): la[k] = local[k]
            o = np.argsort(-dcol[la], kind="mergesort"); local = [np.int64(0)]; local.pop()
            for k in range(o.size): local.append(la[o[k]])
    sa = np.empty(len(snode), np.int64)
    for k in range(len(snode)): sa[k] = snode[k]
    fa = np.empty(len(fnode), np.int64)
    for k in range(len(fnode)): fa[k] = fnode[k]
    return rank, stalls, far, sa, fa
# 隣接する強い錨の組 (a, b) を数える（11-03）。錨ごとに後続の欄を 2 つ持ち、最初に現れた 2 種類の後続はその欄で数える。3 種類目以降だけを
# 溢れの配列に入れ、溢れが一杯になったら並べて足し込む。以前は 500 万組ごとに累計（全ゲノムで 7,000 万組）と連結して並べ直し、全ゲノムの 1 回の
# 走査が 13〜26 分（4 回で 81 分）かかった。数は元と同じ（組ごとの整数の和）
@njit(cache=True)
def _pair_count(s, succ, cnt, ovf, novf, N1):
    for k in range(s.size - 1):
        u = s[k]; v = s[k + 1]
        if succ[u, 0] == v: cnt[u, 0] += 1
        elif succ[u, 0] < 0: succ[u, 0] = v; cnt[u, 0] = 1
        elif succ[u, 1] == v: cnt[u, 1] += 1
        elif succ[u, 1] < 0: succ[u, 1] = v; cnt[u, 1] = 1
        else:
            if novf[0] >= ovf.size: return k   # 溢れが一杯: ここから先は呼び出し側が足し込んでから続ける
            ovf[novf[0]] = u * N1 + v; novf[0] += 1
    return -1
def build_order(strong):
    """コンティグの向きを揃え、隣接する強い錨の組の多数決で有向グラフを作り、トポロジカル順を返す（閉路は dcol の小さい方を先に）"""
    orient = np.ones(NP, np.int8)
    succ = np.full((N + 1, 2), -1, np.int32); cntp = np.zeros((N + 1, 2), np.int32)   # 強い錨は株ごとに 1 回なので組の数はパス数以下
    ovf = np.empty(OVF_BATCH, np.int64); novf = np.zeros(1, np.int64); acc = [np.zeros(0, np.int64), np.zeros(0, np.int64)]
    def fold_ovf():
        n_ = int(novf[0]); novf[0] = 0
        if not n_: return
        k_ = np.sort(ovf[:n_]); b_ = np.flatnonzero(np.concatenate(([True], k_[1:] != k_[:-1]))); u_ = k_[b_]; c_ = np.diff(np.concatenate((b_, [k_.size])))
        if acc[0].size: k2 = np.concatenate((acc[0], u_)); c2 = np.concatenate((acc[1], c_)); o_ = np.argsort(k2, kind="stable"); k2 = k2[o_]; c2 = c2[o_]
        else: k2, c2 = u_, c_
        st_ = np.flatnonzero(np.concatenate(([True], k2[1:] != k2[:-1]))); acc[0] = k2[st_]; acc[1] = np.add.reduceat(c2, st_)
    def _ord_path(pi):   # パスの強い錨の並び（向きを揃えたもの）。数え上げ（_pair_count）は親がパスの順に
        if excl[pi]: return None
        t = tokb(pi); h = phap[pi]; s_ = strong_once(t, h).astype(np.int64)
        if s_.size < 2: return None
        flip = np.mean(np.diff(dcol[s_]) > 0) < 0.5
        return flip, (s_[::-1] if flip else s_)
    if TC is not None:
        # trav_core: 組の数（整数）は足す順に依らないので、スレッドで原子的に数える。返すキーは昇順（下の並べ替えの後と同じ）
        del succ, cntp, ovf; r_ = _tc(TC.pairs, _items(np.flatnonzero(~excl)), PHAP, strong, ANYMULTI, MOFF, MVALS, dcol.astype(np.int64), _NWC)
        orient = r_["orient"]; uk = r_["keys"]; cnt = r_["counts"]; del r_
    else:
        for r_, pi in zip(pmap(_ord_path, range(NP), ptok_w, "順序"), range(NP)):
            if r_ is None: continue
            flip, s_ = r_
            if flip: orient[pi] = -1
            while True:
                k = _pair_count(s_, succ, cntp, ovf, novf, N + 1)
                if k < 0: break
                fold_ovf(); s_ = s_[k:]
        fold_ovf()
        # 欄の組と溢れの組は重ならない（欄が埋まった後の新しい後続だけが溢れる）ので、連結して並べるだけ
        has0 = succ[:, 0] >= 0; has1 = succ[:, 1] >= 0; ar = np.arange(N + 1, dtype=np.int64)
        k_all = np.concatenate((ar[has0] * (N + 1) + succ[has0, 0].astype(np.int64), ar[has1] * (N + 1) + succ[has1, 1].astype(np.int64), acc[0])); c_all = np.concatenate((cntp[has0, 0].astype(np.int64), cntp[has1, 1].astype(np.int64), acc[1]))
        del succ, cntp, ovf; o_ = np.argsort(k_all, kind="stable"); uk = k_all[o_]; cnt = c_all[o_]; del k_all, c_all, o_
    ea = uk // (N + 1); eb = uk % (N + 1); log(f'  [順序] パスの走査と隣接の集計（組 {uk.size:,}）')
    rk = eb * (N + 1) + ea; idx = np.searchsorted(uk, rk); has = (idx < uk.size) & (uk[np.minimum(idx, uk.size - 1)] == rk); crev = np.where(has, cnt[np.minimum(idx, uk.size - 1)], 0)
    keep = (cnt > crev) | ((cnt == crev) & (dcol[ea] < dcol[eb])); ea, eb = ea[keep], eb[keep]; o = np.argsort(ea, kind="stable"); ea, eb = ea[o], eb[o]
    indeg = np.bincount(eb, minlength=N + 1); start = np.searchsorted(ea, np.arange(N + 2)); snodes = np.flatnonzero(strong); rank = np.full(N + 1, -1.0); done = np.zeros(N + 1, bool)
    # Kahn 法。閉路で詰まったら、置いた直後のノードの後続（最前線）のうち残りの入次数が最小のものを強制的に置く（その領域の続きを辿る）。
    # 以前は dcol が最小の残りノードを置いていたので、無関係な領域に飛んで全株の座標が入り乱れた（ecoli50 で 15,000 回）
    # 弱連結成分ごとに順に並べる（染色体＝別成分。成分をまたいで「準備できたノード」を取ると染色体の錨が入り乱れる。ヒト v2 で chr21 の錨が
    # x 370k〜2.75M に散った）。成分の順は種の順序（dcol の最小）
    import scipy.sparse as _sp, scipy.sparse.csgraph as _cg
    g = _sp.coo_matrix((np.ones(ea.size, np.int8), (ea, eb)), shape=(N + 1, N + 1)); ncomp, comp = _cg.connected_components(g, directed=True, connection='weak')
    comp_min = np.full(ncomp, np.iinfo(np.int64).max); np.minimum.at(comp_min, comp[snodes], dcol[snodes]); comp_order = np.argsort(comp_min, kind='stable')
    comp_rank = np.empty(ncomp, np.int64); comp_rank[comp_order] = np.arange(ncomp)
    log('  [順序] 有向グラフ・成分')
    # 最前線も空のとき（別の成分へ移る）: 種の順序（dcol）で「直前に置いたノードの次」から前向きに探す。無ければ先頭から。
    # 以前は dcol 最小の残りを置いていて、ヒトでは 8,000 回も遠くへ飛んだ
    by_dcol = snodes[np.argsort(dcol[snodes], kind="stable")]; pos_of = np.full(N + 1, -1, np.int64); pos_of[by_dcol] = np.arange(by_dcol.size)
    # 11-02: Kahn 法の本体を numba に（_kahn）。Python のヒープで 1 ノードずつだと、ヒト chr20–22 の 244 万錨で 1 回 40 秒、全ゲノムでは 1 回 10 分超
    global KAHN_STALL; rank, stalls, far, _sa, _fa = _kahn(snodes.astype(np.int64), indeg.astype(np.int64), start.astype(np.int64), eb.astype(np.int64), comp_rank[comp].astype(np.int64), dcol.astype(np.int64), by_dcol.astype(np.int64), pos_of, N); KAHN_STALL = (_sa, _fa)
    # 成分の順の修正: 小さな成分（参照に無い島など）は種の dcol が当てにならず末尾に置かれて、全株の途中に「遠い色の片」として現れた。
    # 各成分の挿入位置＝それを持つ株で、成分の最初のノードの直前にある別成分のノードの順位（中央値）。大きい方の成分を骨格にして並べ直す
    comps = sorted(set(comp[snodes].tolist()))
    if len(comps) > 1:
        # 11-02: パスの強い錨を Python で 1 つずつ見ていた所を numba（_comp_ins）に、成分ごとの集計を並べ替え 1 回に（ヒトで 1 回 30 秒超、全ゲノムで成分の数にも比例）
        size_ = np.bincount(comp[snodes]); main = int(np.argmax(size_))
        ic, iv = [], []
        def _ci_path(pi):
            if excl[pi]: return None
            t = tokb(pi); h = phap[pi]; s_ = strong_once(t, h)
            if s_.size < 2: return None
            if orient[pi] < 0: s_ = s_[::-1]
            c_, v_ = _comp_ins(comp[s_].astype(np.int64), rank[s_], main)
            return (c_, v_) if c_.size else None
        if TC is not None:
            r_ = _tc(TC.comp_ins, _items(np.flatnonzero(~excl)), PHAP, strong, ANYMULTI, MOFF, MVALS, orient.astype(np.int8), comp.astype(np.int64), rank.astype(np.float64), int(main), _NWC)
            if r_["ic"].size: ic = [r_["ic"]]; iv = [r_["iv"]]
        else:
            for r_ in pmap(_ci_path, range(NP), ptok_w, "成分の挿入"):
                if r_ is not None: ic.append(r_[0]); iv.append(r_[1])
        pos_c = {}
        if ic:
            ic = np.concatenate(ic); iv = np.concatenate(iv); o_ = np.lexsort((iv, ic)); ic = ic[o_]; iv = iv[o_]
            b_ = np.flatnonzero(np.concatenate(([True], ic[1:] != ic[:-1], [True])))
            for k0, k1 in zip(b_[:-1], b_[1:]): pos_c[int(ic[k0])] = float(np.median(iv[k0:k1]))
        cmin = np.full(size_.size, np.inf); _min_at(cmin, comp[snodes].astype(np.int64), rank[snodes])
        for c in comps:
            if c != main and c not in pos_c: pos_c[c] = float(cmin[c])
        # 新しい順位: 骨格の順位軸に、各成分をその挿入位置の直後へ差し込む
        order_nodes = snodes[np.argsort(rank[snodes], kind='stable')]; oc = comp[order_nodes]
        main_nodes = order_nodes[oc == main]; main_rank = rank[main_nodes]
        others = sorted([c for c in comps if c != main], key=lambda c: pos_c[c])
        pieces = []; cut = 0; og_ = np.argsort(oc, kind='stable'); oc_s = oc[og_]   # 成分ごとの錨（順位の順）を一度にまとめる（成分ごとに全錨をなめない）
        for c in others:
            p_ = pos_c[c]; k_ = int(np.searchsorted(main_rank, p_, side='right'))
            g0, g1 = np.searchsorted(oc_s, c, 'left'), np.searchsorted(oc_s, c, 'right')
            pieces.append(main_nodes[cut:k_]); pieces.append(order_nodes[og_[g0:g1]]); cut = k_
        pieces.append(main_nodes[cut:]); new_order = np.concatenate(pieces); rank[new_order] = np.arange(new_order.size, dtype=np.float64)
    return rank, orient, (stalls, far, len(comps)), ea.size

strong = (cnt1 >= max(2, a.support_strong * H)) & (cntm <= a.max_multi * H); strong[0] = False
rank, orient, stalls, nedge = build_order(strong)
log(f"強い錨（1 回目）{int(strong.sum()):,} 辺 {nedge:,} 閉路の詰まり {stalls[0]:,}（最前線が空 {stalls[1]:,}、成分 {stalls[2]:,}）")
# 順序一貫の選別: 向きを揃えた各株の錨の並びで、前後との順位差が「後ろ向き（< -eps）」か「跳び（> J）」になる錨を数え、
# 持つ株の 1/4 以上で起きる錨を外す（ワームホール＝株によって場所が違う、局所の入れ替わり）。株固有の逆位の内側は 1 株だけなので残る。数回繰り返す
wormhole = np.zeros(N + 1, bool)
for it in range(a.rounds):
    njump = np.zeros(N + 1, np.int32); nseen = np.zeros(N + 1, np.int32)
    def _worm_path(pi):
        if excl[pi]: return None
        t = tokb(pi); h = phap[pi]; s_ = strong_once(t, h)
        if s_.size < 3: return None
        if orient[pi] < 0: s_ = s_[::-1]
        rr = rank[s_]; d = np.diff(rr); bad = (d < -a.eps) | (np.abs(d) > a.J); jp = np.zeros(s_.size, bool); jp[1:] |= bad; jp[:-1] |= bad
        return s_, jp
    if TC is not None:
        r_ = _tc(TC.worm, _items(np.flatnonzero(~excl)), PHAP, strong, ANYMULTI, MOFF, MVALS, orient.astype(np.int8), rank.astype(np.float64), float(a.eps), float(a.J), _NWC); njump = r_["njump"]; nseen = r_["nseen"]; del r_
    else:
      for r_ in pmap(_worm_path, range(NP), ptok_w, "順序一貫"):
        if r_ is None: continue
        s_, jp = r_; _add_at(njump, s_, jp.astype(np.int32)); _add1_at(nseen, s_)
    drop = strong & (nseen > 0) & (njump > np.maximum(2, a.consist * nseen))
    if not drop.any(): break
    wormhole |= drop; strong &= ~drop
    rank, orient, stalls, nedge = build_order(strong)
    log(f"選別 {it+1} 回目: 外した {int(drop.sum()):,} → 強い錨 {int(strong.sum()):,} 閉路の詰まり {stalls[0]:,}（最前線が空 {stalls[1]:,}、成分 {stalls[2]:,}）")

# ---- 3. 残りの候補を補間で置く（順序一貫の選別） ----
cand = (cnt1 >= 2) & ~strong & (cnt1 >= cntm); cand[0] = False
sum_pos = np.zeros(N + 1); sum_sq = np.zeros(N + 1); npos = np.zeros(N + 1, np.int32); nall = np.zeros(N + 1, np.int32); mn = np.full(N + 1, np.inf); mx = np.full(N + 1, -np.inf)
def _interp_path(pi):
    if excl[pi]: return None
    t = tokb(pi); h = phap[pi]; u = once(t, h); si = np.flatnonzero(strong[t] & u)
    if si.size < 2: return None
    ci = np.flatnonzero(cand[t] & u)
    if ci.size == 0: return None
    j = np.searchsorted(si, ci); j0 = np.clip(j - 1, 0, si.size - 1); j1 = np.clip(j, 0, si.size - 1)
    i0, i1 = si[j0], si[j1]; r0, r1 = rank[t[i0]], rank[t[i1]]
    f = np.where(i1 > i0, (ci - i0) / np.maximum(1, i1 - i0), 0.5); pos = r0 + f * (r1 - r0)
    inside = (ci > si[0]) & (ci < si[-1])
    # 11-25: 両隣の強い錨が順位で遠い（株の跳び・置き違いの片の境目）ときは置かない。以前は跳びの全幅に一直線に並べ、後の並べ直しで片が動くと
    #   その錨が合意座標の広い範囲に散った（全ゲノム v1 の GRCh38 chr8:12.29–12.38 Mb が chr8 の q 腕全体に、chr1 の動原体周辺 18 Mb が chr1 全体に）
    #   11-26: 遠い組の値は位置には使わないが、ばらつき（株で場所が違うかどうか）には数える。以前は外していたので、跳びを持つ株の値が消えて「株で場所が違う」
    #   ノードが一致に化け、ecoli50 で錨が 1,095,687 → 1,132,138 に増え、参照の順から外れた錨が 31,814 → 67,025 に倍増した
    near = (np.abs(r1 - r0) <= a.interp_gap) if a.interp_gap > 0 else np.ones(ci.size, bool)
    ci, pos, near = ci[inside], pos[inside], near[inside]
    return t[ci], pos, near
if TC is not None:   # trav_core: 和は塊ごとにパスの順・トークンの順に足す（以前と同じ順）
    r_ = _tc(TC.interp, _items(np.flatnonzero(~excl)), PHAP, strong, cand, ANYMULTI, MOFF, MVALS, rank.astype(np.float64), float(a.interp_gap), int(CHUNK_TOK) * max(1, NW), _NWC)
    sum_pos, sum_sq, npos, nall, mn, mx = r_["sum_pos"], r_["sum_sq"], r_["npos"], r_["nall"], r_["mn"], r_["mx"]; del r_
for r_ in (pmap(_interp_path, range(NP), ptok_w, "補間") if TC is None else ()):   # 浮動小数の和はパスの順に親で足す（以前と同じ順）
    if r_ is None: continue
    nodes, pos, near = r_; _min_at(mn, nodes, pos); _max_at(mx, nodes, pos); _add1_at(nall, nodes)
    nodes, pos = nodes[near], pos[near]; _add_at(sum_pos, nodes, pos); _add_at(sum_sq, nodes, pos * pos); _add1_at(npos, nodes)
placed = nall >= 1; spread = np.where(placed, mx - mn, 0.0); consistent = placed & (spread <= a.tol) & (npos >= 1)   # 遠い組だけのノードは置かない（場所が違う扱い）
rank[consistent] = sum_pos[consistent] / npos[consistent]
kind = np.zeros(N + 1, np.int8)                 # 0 無, 1 強い錨, 2 補間で置いた錨, 3 場所が株で違う, 4 多重（座標なし）, 5 私有
kind[strong] = 1; kind[consistent] = 2; kind[placed & ~consistent] = 3; kind[wormhole & ~consistent] = 3; kind[(cntm > cnt1) & (cnt1 + cntm > 0)] = 4; kind[(cnt1 == 1) & (cntm == 0)] = 5
hasx = rank >= 0; xs_nodes = np.flatnonzero(hasx); order = xs_nodes[np.argsort(rank[xs_nodes], kind="stable")]; X = np.full(N + 1, -1, np.int64); X[order] = np.arange(order.size); R = order.size
log(f"座標のあるノード {R:,}（強い {int(strong.sum()):,} 補間 {int(consistent.sum()):,}）場所が違う {int((kind==3).sum()):,} 多重 {int((kind==4).sum()):,} 私有 {int((kind==5).sum()):,}")
xbp = np.zeros(R + 1, np.int64); xbp[1:] = np.cumsum(bp[order])     # 座標 → 累積 bp

# ---- 4. 通過 ----
@njit(cache=True)
def segment(xv, eps, J, fold):
    # fold[x // FOLDBIN] が真の座標では、単調性の違反で切らずに（最大/最小を現在値に置き直して）続ける。座標軸の局所的な折り目を株の再編成と誤認しないため
    n = xv.size; cuts = np.empty(n, np.int64); kinds = np.empty(n, np.int8); nc = 0; mx_ = xv[0]; mn_ = xv[0]; inc = True; dec = True
    for i in range(1, n):
        x = xv[i]
        if abs(x - xv[i - 1]) > J:
            cuts[nc] = i; kinds[nc] = 2; nc += 1; mx_ = x; mn_ = x; inc = True; dec = True; continue
        if inc and x < mx_ - eps: inc = False
        if dec and x > mn_ + eps: dec = False
        if not inc and not dec:
            if fold.size > 0 and fold[x // FOLDBIN]:
                mx_ = x; mn_ = x; inc = True; dec = True; continue
            cuts[nc] = i; kinds[nc] = 1; nc += 1; mx_ = x; mn_ = x; inc = True; dec = True; continue
        if x > mx_: mx_ = x
        if x < mn_: mn_ = x
    return cuts[:nc], kinds[:nc]
FOLDBIN = 50
# ---- 3b. 挿入片の置き直し（2026-10-27） ----
# トポロジカル順は、株の大半で「A → B → C（A と C は合意で隣）」と別の場所に挟まっている大きな片 B を、座標の遠い所（環状の末尾など）に置くことがある。
# ecoli50 では x 1,013k–1,046k（錨 3.3 万）が全 50 株で x≈335k の中に挟まっているのに末尾に置かれ、全株の各行の並びで「転座」として現れた。
# 各株の強い錨の通過（錨 >= RELOC_MIN）を作り、A・C の接合が合意で隣（|入口C − 出口A| <= J）なのに B の入口が遠いものを数え、
# B の座標区間で束ねて、それを覆う株の半分以上で起きていれば B を A の出口の直後（中央値）へ移す。向きは株の多数（B が A と逆なら区間を裏返す）。1 回に 1 片、最大 a.reloc_rounds 回
RELOC_MIN = 200; RELOC_MIN_B = 50   # 隣の通過は錨 200 以上、動かす片は 50 以上（ecoli の 497 bp・198 錨の片が 49/50 株で別の場所にあった）
# 置き直しのパスごとの結果の控え（scale, 11-21）。置き直し（_apply）で X が変わるのは合意座標の窓 [a, b] の中だけ（その中の並べ替え）なので、
# 錨の x の範囲 [xmin, xmax] がどの変わった窓にも掛からないパスは、前回と同じ結果になる。そのパスは読み直さない。
# 全ゲノムでは置き直しが 1 つの染色体の中で起きるので、他の染色体のパスを毎回なめていた分（WG v1 で置き直し 10 回 ≒ 750 s）が消える。
# 結果（recs の並べ替え、segs_by_hap の数え）はパスの順に連結するので以前と同じ
_RELOC_CACHE = {}   # minB → [世代, パスごとの結果]
_X_WIN = []         # X を変えた窓 (a, b) の履歴（世代 = 添字）
def _x_changed(order_old, order_new):
    d = np.flatnonzero(order_old != order_new)
    if d.size: _X_WIN.append((int(d[0]), int(d[-1])))
def _reloc_path(pi, X_, minB):
    """パス pi の (nseg, h, segs, recs, xmin, xmax)。xmin・xmax は使う錨の x の範囲（錨が無ければどの窓にも掛からない値）"""
    t = tokb(pi); h = phap[pi]; xv = _sox_k(t, strong, ANYMULTI, MULTI[h], True, X_)
    if xv.size == 0: return (0, int(h), [], [], 1 << 62, -1)
    xmin, xmax = int(xv.min()), int(xv.max())
    if xv.size < RELOC_MIN: return (0, int(h), [], [], xmin, xmax)
    recs = []; segs = []; nseg = 0
    if True:
        cuts, _k = segment(xv, a.eps, a.J, np.zeros(0, np.bool_)); bnd = [0] + [int(c) for c in cuts] + [xv.size]
        big = [(bnd[i], bnd[i + 1]) for i in range(len(bnd) - 1) if bnd[i + 1] - bnd[i] >= minB]; nseg += sum(1 for s_, e_ in big if e_ - s_ >= RELOC_MIN)
        for s_, e_ in big: segs.append((int(xv[s_:e_].min()), int(xv[s_:e_].max())))
        # 片 B の「x の小さい側の隣」: B を x の昇順に読む向きで直前に来る通過の端（B が順向きなら前の通過 A の出口、逆向きなら次の通過 C の入口）。
        # その点が B から遠い（> 5J）なら、B はその点の直後に挟まっている（株の中では）。ecoli の島は 345,167 の直後（A 順向きの株も、逆向きに読む株も同じ点）
        for j in range(len(big)):
            bs, be = big[j]; bx = xv[bs:be]; lo_, hi_ = int(bx.min()), int(bx.max()); dB = 1 if xv[be - 1] >= xv[bs] else -1
            if dB > 0:
                if j == 0: continue
                ns, ne = big[j - 1]; pnt = int(xv[ne - 1]); dN = 1 if xv[ne - 1] >= xv[ns] else -1
            else:
                if j + 1 >= len(big): continue
                ns, ne = big[j + 1]; pnt = int(xv[ns]); dN = 1 if xv[ne - 1] >= xv[ns] else -1
            if lo_ - 5 * a.J <= pnt <= hi_ + 5 * a.J: continue
            recs.append((lo_, hi_, int(h), pnt + (0.5 if dN > 0 else -0.5), dB * dN))
    return (nseg, int(h), segs, recs, xmin, xmax)
def _reloc_batch(pis, X_, minB, label):
    """pis（除外していないパス）の _reloc_path の結果（pis の順）"""
    if TC is None: return list(pmap(lambda pi: _reloc_path(pi, X_, minB), pis, ptok_w, label))
    pis = list(pis)
    if not pis: return []
    r_ = _tc(TC.reloc, _items(pis), PHAP, strong, ANYMULTI, MOFF, MVALS, X_.astype(np.int64, copy=False), int(minB), int(RELOC_MIN), int(a.eps), int(a.J), _NWC)
    so, sg, ro = r_["seg_off"], r_["segs"].reshape(-1, 2), r_["rec_off"]; out = []
    nseg, xmn, xmx = r_["nseg"].tolist(), r_["xmin"].tolist(), r_["xmax"].tolist(); rlo, rhi, rpn, rre = r_["rec_lo"].tolist(), r_["rec_hi"].tolist(), r_["rec_pnt"].tolist(), r_["rec_rel"].tolist()
    for k, pi in enumerate(pis):
        h = int(phap[pi])
        out.append((nseg[k], h, [tuple(x_) for x_ in sg[so[k]:so[k + 1]].tolist()], [(rlo[q], rhi[q], h, rpn[q], rre[q]) for q in range(ro[k], ro[k + 1])], xmn[k], xmx[k]))
    return out
def _reloc_once(X_, minB=RELOC_MIN):
    ent = _RELOC_CACHE.get(minB)
    if ent is None or os.environ.get('RELOC_NOCACHE'):
        res = [None] * NP; _ne = [pi for pi in range(NP) if not excl[pi]]
        for pi, r_ in zip(_ne, _reloc_batch(_ne, X_, minB, "置き直し")): res[pi] = r_
        nre = NP
    else:
        gen, res = ent; wins = _X_WIN[gen:]; nre = 0
        if wins:
            wa = np.array([w_[0] for w_ in wins]); wb = np.array([w_[1] for w_ in wins])
            redo = [pi for pi in range(NP) if res[pi] is not None and np.any((wa <= res[pi][5]) & (wb >= res[pi][4]))]
            for pi, r_ in zip(redo, _reloc_batch(redo, X_, minB, "置き直し（読み直し）")): res[pi] = r_
            nre = len(redo)
    _RELOC_CACHE[minB] = [len(_X_WIN), res]
    recs = []; segs_by_hap = {}; nseg = 0
    for r_ in res:
        if r_ is None: continue
        nseg += r_[0]
        if r_[2]: segs_by_hap.setdefault(r_[1], []).extend(r_[2])
        recs.extend(r_[3])
    if os.environ.get('RELOC_DEBUG'): log(f'[reloc] 読み直したパス {nre}/{NP}')
    if os.environ.get('RELOC_DEBUG'):
        log(f'[reloc] 候補 {len(recs)}'); 
        for r_ in recs[:15]: log(f'  {r_}')
    recs = [r_ for r_ in recs if r_[1] - r_[0] + 1 <= R // 4]   # ゲノムの大半に及ぶ片は束ねる前に除く（小さな片を飲み込んで束が壊れる）
    if os.environ.get('RELOC_DEBUG') and minB < RELOC_MIN:
        for r_ in recs:
            if 140000 <= r_[0] <= 150000: log(f'   rec {r_}')
    if not recs: return [], nseg   # 候補なし（11-17: None を返していて、2 段目の内包表記が TypeError で落ちた。小さいグラフでは普通に起きる）
    recs.sort(); cl = []
    for r_ in recs:
        if cl and min(cl[-1][1], r_[1]) - max(cl[-1][0], r_[0]) >= 0.5 * min(cl[-1][1] - cl[-1][0], r_[1] - r_[0]): cl[-1][0] = min(cl[-1][0], r_[0]); cl[-1][1] = max(cl[-1][1], r_[1]); cl[-1][2].append(r_)
        else: cl.append([r_[0], r_[1], [r_]])
    cands = []
    # trav-speed（11-27）: 株の数え（cover・carr）を全株の片の配列で一度に（以前は束ごとに全株の片を Python で回し、束の数 × 片の数）。
    #   cover は他の条件を満たす束だけで数える（値は同じ。他の条件で落ちる束の cover は使われない）
    SH_ = np.array([h_ for h_, ss in segs_by_hap.items() for _ in ss], np.int64); SA_ = np.array([a_ for ss in segs_by_hap.values() for a_, _ in ss], np.int64); SB_ = np.array([b_ for ss in segs_by_hap.values() for _, b_ in ss], np.int64)
    _nh = lambda m: int(np.unique(SH_[m]).size)
    for lo, hi, rs in cl:
        # 支持: 新しい場所（A と C の間）に挟まる株の数。対抗: いまの場所の両端のどちらかを通過が切れずにまたぐ株の数（＝いまの置き方を支持する株）。
        # 新しい場所の支持が対抗より多く 3 株以上、片の大きさが座標全体の 1/4 以下のときだけ移す（ゲノムの大半を動かすのは置き直しでなく別の問題）
        insm = float(np.median([r_[3] for r_ in rs])); rs = [r_ for r_ in rs if abs(r_[3] - insm) <= a.J]   # 同じ挿入点の株だけ数える
        sup = len({r_[2] for r_ in rs})
        ins = float(np.median([r_[3] for r_ in rs]))
        if sup >= max(3, 0.2 * H) and hi - lo + 1 <= R // 4 and not (lo - 5 * a.J <= ins <= hi + 5 * a.J):
            cover = _nh(((SA_ < lo - 2) & (SB_ > lo + 2)) | ((SA_ < hi - 2) & (SB_ > hi + 2)))
            if not sup > cover: continue
            carr = _nh(np.minimum(hi, SB_) >= np.maximum(lo, SA_))   # その片を持つ株
            cands.append((sup, cover, lo, hi, ins, 1 if sum(r_[4] for r_ in rs) >= 0 else -1, carr))
    if os.environ.get('RELOC_DEBUG'):
        for lo, hi, rs in sorted(cl, key=lambda c: -len(c[2]))[:8]: log(f'  cluster x {lo}-{hi} recs {len(rs)} haps {len({r_[2] for r_ in rs})} ins med {np.median([r_[3] for r_ in rs]):.0f} cover {sum(1 for h_, ss in segs_by_hap.items() if any((a_ < lo - 2 and b > lo + 2) or (a_ < hi - 2 and b > hi + 2) for a_, b in ss))} R/4 {R//4}')
    cands.sort(key=lambda c: -(c[0] - c[1])); return cands, nseg
# 置き直しは「全株の通過の数」が減るときだけ採る（環状ゲノムの起点の付け替えのように局所では正しくても全体を悪くする移動を止める）
def _apply(order_, lo, hi, ins, rel):
    blk = order_[lo:hi + 1]; rest = np.concatenate((order_[:lo], order_[hi + 1:])); restx = np.concatenate((np.arange(lo), np.arange(hi + 1, R)))
    k_ = int(np.searchsorted(restx, ins)); return np.concatenate((rest[:k_], blk if rel > 0 else blk[::-1], rest[k_:]))
_done = 0
# 1 段目: 大きな片（錨 >= RELOC_MIN の通過）。全株の大きな通過の数が減る移動だけ採る
cands, nseg_now = _reloc_once(X)
while _done < a.reloc_rounds and cands:
    took = False
    for sup, cover, lo, hi, ins, rel, carr in cands[:1]:   # 最上位の候補だけ試し、減らなければ止める（環状の起点の付け替えに入らない）
        order_prev = order; order = _apply(order, lo, hi, ins, rel); X[order] = np.arange(order.size); _x_changed(order_prev, order)
        c2, n2 = _reloc_once(X)
        if n2 < nseg_now:
            _done += 1; log(f"挿入片の置き直し {_done}: x {lo:,}–{hi:,}（錨の座標 {hi-lo+1:,}）を x {ins:,.0f} の直後へ（{sup}/{cover} 株、向き {'同' if rel > 0 else '逆'}）通過 {nseg_now:,} → {n2:,}")
            cands, nseg_now = c2, n2; took = True; break
        _x_changed(order, order_prev); order = order_prev; X[order] = np.arange(order.size)
    if not took: break
if os.environ.get('RELOC_DEBUG'):
    _c, _n = _reloc_once(X, RELOC_MIN_B); log(f'[reloc] 段 1 の後の候補 {len(_c)}');
    for c_ in _c[:12]: log(f'   {c_}')
# 2 段目: その片を持つ株の 8 割以上が同じ挿入点に持つ片（合意の置き違い）。株ごとに場所が違う可動因子は動かない。
# 2 つの片が互いの場所に挟まっている（入れ替わり）ときは、2 つとも条件を満たせば入れ替える
def _ok(c): return c[0] >= 0.8 * c[6] and c[0] >= max(3, 0.2 * H) and c[3] - c[2] + 1 <= R // 10   # 座標の 1/10 を超える片（ヒトでは染色体の腕）は動かさない
for _it in range(a.reloc_rounds):
    cands, _n = _reloc_once(X, RELOC_MIN_B); good = [c for c in cands if _ok(c)]
    if not good: break
    c = good[0]; sup, cover, lo, hi, ins, rel, carr = c
    mate = next((d for d in good[1:] if lo - 2 * a.J <= d[4] <= hi + 2 * a.J and d[2] - 2 * a.J <= ins <= d[3] + 2 * a.J), None)
    order_prev = order; order = _apply(order, lo, hi, ins, rel); X[order] = np.arange(order.size); _x_changed(order_prev, order); _done += 1
    log(f"挿入片の置き直し {_done}（多数一致）: x {lo:,}–{hi:,} を x {ins:,.0f} の直後へ（{sup}/{carr} 株が同じ挿入点）" + ("、相方あり" if mate else ""))
# ---- 並べ直しの採否（11-26）: 並べ直しの前後で、通過の切り出し（4 と同じ規則）の片の数と跳びの数を数え、どちらも増えないときだけ採る。
#   参照の株のコンティグ（参照パス）は並べ直しの案を作るのにだけ使い、採否は株の通過だけで決める。細切れのコンティグでも参照を使わないより悪くならない
# trav-speed（11-27）: 採点は 1 回の走査で済ませ、パスごとの結果を控えて、並べ直しで X が変わった窓に掛かるパスだけを読み直す。
#   segment() は折り目（fold）で切らないときも、切ったときと同じく状態（最大・最小・単調の旗）を置き直す。したがって fold ありの切れ目は
#   fold なしの切れ目から「単調性の違反（kind 1）で着地点が折り目のもの」を除いたものと同じで、2 パス目（f2）はトークンを読み直さずに求まる。
#   並べ直しで X が変わるのは order と order_new が違う区間 [d0, d1] の錨だけ（その中の並べ替え）なので、錨の x の範囲がそこに掛からない
#   パスの結果は前と同じ。結果（片の数・跳びの数・折り目）は以前の 2 回の全走査と同じ
def _f1_path(pi, X_):
    """並び X_ でのパス pi の切り出し（fold なし）: (ハプロタイプ, x の最小, 最大, 錨の数, 切れ目の位置, 種類, 切れ目の x)。錨が min_anchors 未満なら None"""
    if excl[pi] and a.min_anchors > 0: return None   # 除外したコンティグは錨を使わない（use が全部偽）ので読まない
    t = tokb(pi); h = phap[pi]; xv = _sox_k(t, strong if a.seg_anchors == 'strong' else hasx, ANYMULTI, MULTI[h], not a.seg_multi, X_)   # 除外したパスは上で返している
    if xv.size < a.min_anchors: return None
    cuts, kinds = segment(xv, a.eps, a.J, np.zeros(0, np.bool_))
    return (int(h), int(xv.min()), int(xv.max()), int(xv.size), cuts.astype(np.int64), kinds, xv[cuts].astype(np.int64))
def _f1_all(X_, pis, label):
    if TC is None: return list(pmap(lambda pi: _f1_path(pi, X_), pis, ptok_w, label))
    pis = list(pis); out = [None] * len(pis); ne = [k for k, pi in enumerate(pis) if not (excl[pi] and a.min_anchors > 0)]
    if not ne: return out
    r_ = _tc(TC.f1, _items([pis[k] for k in ne]), PHAP, strong if a.seg_anchors == 'strong' else hasx, ANYMULTI, MOFF, MVALS, not a.seg_multi, X_.astype(np.int64, copy=False), int(a.eps), int(a.J), _NWC)
    n_, xmn, xmx, co = r_["n"].tolist(), r_["xmin"].tolist(), r_["xmax"].tolist(), r_["cut_off"]; cu, ki, xc = r_["cuts"], r_["kinds"], r_["xc"]
    for j, k in enumerate(ne):
        if n_[j] < a.min_anchors: continue
        out[k] = (int(phap[pis[k]]), xmn[j], xmx[j], n_[j], cu[co[j]:co[j + 1]].copy(), ki[co[j]:co[j + 1]].copy(), xc[co[j]:co[j + 1]].copy())
    return out
def _seg_agg(res):
    """パスごとの f1 の結果から (片の数, 跳びの切れ目の数, 折り目の配列)。以前の f1 の集計（cv・fc・fold）と f2 と同じ値"""
    NB = R // FOLDBIN + 2; fold = np.zeros(NB, np.bool_); ok = [r_ for r_ in res if r_ is not None]
    if not ok: return 0, 0, fold
    hh = np.array([r_[0] for r_ in ok], np.int64); xmn = np.array([r_[1] for r_ in ok], np.int64); xmx = np.array([r_[2] for r_ in ok], np.int64); nn = np.array([r_[3] for r_ in ok], np.int64)
    ncut = np.array([r_[4].size for r_ in ok], np.int64); pidx = np.repeat(np.arange(len(ok), dtype=np.int64), ncut)
    cuts = np.concatenate([r_[4] for r_ in ok]); kinds = np.concatenate([r_[5] for r_ in ok]); xc = np.concatenate([r_[6] for r_ in ok])
    cv = np.cumsum(np.bincount(xmn, minlength=R + 2)[:R + 2].astype(np.int64) - np.bincount(xmx + 1, minlength=R + 2)[:R + 2])[:R]
    l1 = kinds == 1; key = np.unique(hh[pidx[l1]] * NB + xc[l1] // FOLDBIN); fc = np.bincount(key % NB, minlength=NB)
    b_ = np.flatnonzero(fc > 0); c_ = cv[np.minimum(R - 1, b_ * FOLDBIN)]; fold[b_] = (c_ >= 2) & (fc[b_] >= 0.5 * c_)
    keep = ~(l1 & fold[xc // FOLDBIN]); kp = pidx[keep]; kc = cuts[keep]
    nseg = 0; last = np.zeros(len(ok), np.int64)
    if kp.size:
        first = np.ones(kp.size, bool); first[1:] = kp[1:] != kp[:-1]; prev = np.zeros(kp.size, np.int64); prev[1:] = kc[:-1]; prev[first] = 0
        nseg += int(((kc - prev) >= a.min_anchors).sum()); li = np.flatnonzero(np.concatenate((kp[1:] != kp[:-1], [True]))); last[kp[li]] = kc[li]
    nseg += int(((nn - last) >= a.min_anchors).sum())
    return nseg, int((kinds[keep] == 2).sum()), fold
_SC = {"ref": None, "res": None}   # 採点の控え: ref = その結果を出した並び（order）、res = パスごとの f1
def _sc_valid(order_):
    r_ = _SC["ref"]
    return r_ is not None and (r_ is order_ or (r_.size == order_.size and np.array_equal(r_, order_)))
def _seg_score(X_, order_new=None):
    """並び X_ での通過の切り出しの結果（4 の 1・2 パス目と同じ規則）: (片の数, 跳びの切れ目の数, パスごとの f1)。折り目（通る株の半分以上が同じ所で後ろへ跳ぶ所）では切らない。
    order_new を渡し、控えがいまの order のものなら、order と order_new が違う区間に錨の x が掛かるパスだけを読み直す"""
    if order_new is not None and _sc_valid(order) and not os.environ.get("AMIPA_TRAV_SCORE_FULL"):
        res = list(_SC["res"]); d = np.flatnonzero(order != order_new)
        if d.size:
            d0, d1 = int(d[0]), int(d[-1])
            redo = [pi for pi, r_ in enumerate(res) if r_ is not None and r_[1] <= d1 and r_[2] >= d0]
            for pi, r_ in zip(redo, _f1_all(X_, redo, "切り出しの採点（読み直し）")): res[pi] = r_
            log(f"  [採点] 並びの変わった区間 x {d0:,}–{d1:,}、読み直したパス {len(redo):,}/{NP:,}")
    else:
        res = _f1_all(X_, range(NP), "切り出しの採点")
    s_ = _seg_agg(res); return s_[0], s_[1], res
_SCORE = [None]   # いまの並びの採点（並びを変えたら入れ替える）
def _cur_score():
    if _SCORE[0] is None:
        n_, j_, res = _seg_score(X); _SCORE[0] = (n_, j_); _SC["ref"] = order; _SC["res"] = res
    return _SCORE[0]
def _gate(order_new, cuts, what):
    """order_new を採るか。通過の切り出しの片の数＋跳びの数が増えないときだけ採る（参照の株を使わないより悪くしない）。採らないときは None"""
    if not a.score_gate: _SCORE[0] = None; return order_new
    s0 = _cur_score(); Xn = X.copy(); Xn[order_new] = np.arange(order_new.size); n1, j1, res1 = _seg_score(Xn, order_new); del Xn; s1 = (n1, j1)
    ok = s1[0] + s1[1] <= s0[0] + s0[1]   # 片の数＋跳びの数（どちらも株の行の切れ目）が増えないとき。両方を別々に求めると、片 −1,500・跳び +256 のような入れ替わりで全ゲノムの 3c が採られなかった
    log(f"{what}: 片 {s0[0]:,} → {s1[0]:,}・跳び {s0[1]:,} → {s1[1]:,}（和 {s0[0] + s0[1]:,} → {s1[0] + s1[1]:,}）→ {'採る' if ok else '採らない'}")
    if ok: _SCORE[0] = s1; _SC["ref"] = order_new; _SC["res"] = res1
    return order_new if ok else None
# ---- 3c. 大きな塊を種の順に並べ直す（11-02）: トポロジカル順は成分とつながりだけで決まるので、腕の共有配列で別の染色体とつながると
#   染色体が離れた 2 か所に分かれた（種を参照パスにした chr202122v2 で chr20 の p 腕が先頭、q 腕が chr22 の後ろ）。参照パス（染色体）の単位の塊を
#   参照の順に並べる。参照が 1 本なら何もしない（種の跳びで切って並べると、参照株自身の逆位・転座を全体に押し付けて ecoli50 の座標が細切れになった）
if a.reorder_blocks and seed_bounds is not None and len(seed_bounds) > 2:
    # 塊の単位は「どの参照パス（染色体）の種か」。1 本の参照の中の並び（参照株自身の逆位・転座）は持ち込まない（ecoli で全体が細切れになった）。
    # 錨ごとに種の属する参照パスの番号を付け、同じ番号の連なりを塊にする。小さな連なり（R の 0.5% 未満）は直前の塊に含める。塊は（番号、種の中央値）の順
    sv = dcol[order]; lab = np.searchsorted(seed_bounds, sv, side="right") - 1; MINB = max(1000, int(0.005 * order.size))
    # 11-05: 番号は細かく入れ替わる（染色体の継ぎ目・参照に無い区間の前埋め）。以前は錨ごとの連なりで切り、MINB 未満の連なりを直前の塊に足していたため、
    #   細切れの連なりが続く染色体が丸ごと前の塊に飲まれた（fly16: chrX の本体 105 万座標が chr3L の塊に入り、chrX の末端 7.6 万だけが chr3R の後ろに出た）。
    #   区画（MINB の 1/8）ごとの多数決の番号で連なりを作ってから、小さな連なりを前に付ける
    B_ = max(200, MINB // 8); nb_ = (order.size + B_ - 1) // B_; L_ = int(lab.max()) + 2
    blab = np.array([int(np.bincount(lab[k * B_:(k + 1) * B_] + 1, minlength=L_).argmax()) - 1 for k in range(nb_)])
    nsw_ = int((np.diff(lab) != 0).sum()); nswb_ = int((np.diff(blab) != 0).sum())
    cut_ = (np.flatnonzero(np.diff(blab) != 0) + 1) * B_; st_ = np.concatenate(([0], cut_)); en_ = np.concatenate((cut_, [order.size]))
    runs = []
    for p_, q_ in zip(st_, en_):
        lb_ = int(blab[p_ // B_])
        if runs and (q_ - p_ < MINB or lb_ == runs[-1][2]): runs[-1][1] = q_
        else: runs.append([p_, q_, lb_])
    log(f"塊の番号: 錨ごとの切り替わり {nsw_:,} → 区画（{B_:,} 錨）の多数決で {nswb_:,}")
    key_ = [(r_[2], float(np.median(sv[r_[0]:r_[1]]))) for r_ in runs]; ob = sorted(range(len(runs)), key=lambda i: key_[i])
    on_ = np.concatenate([order[runs[i][0]:runs[i][1]] for i in ob])
    log(f"大きな塊の並べ直し（参照パスの単位）: 塊 {len(runs)}、並び " + " ".join(f"{runs[i][2]}:{runs[i][1] - runs[i][0]:,}" for i in ob))
    if ob != sorted(ob): on_ = _gate(on_, [r_[0] for r_ in runs] + [order.size], "大きな塊の並べ直しの採否")
    if on_ is not None: order = on_; X[order] = np.arange(order.size)
# ---- 3d. 置き違いの小さな連なりを戻す（11-23） ----
#   大きな塊（MINB＝錨の 0.5%）未満の連なりは 3c で直前の塊に含まれるので、トポロジカル順が置いた場所に残る。全ゲノム MC で 8p23.1 の逆位を含む
#   chr8:8.4–12.3 Mb（錨 13 万）が chr8 の q 端の後ろに、17q21.31（MAPT、3 万）が chr17 の q 端の後ろに置かれ、各行の並びで転座に見えた。
#   両側の隣と種（参照の順位）が JUMP 以上離れた連なりのうち、参照で前後に来る錨（種の直前・直後）が合意座標で隣り合っている（穴がある）ものを候補にし、
#   株の通過で「いまの隣」と「穴」のどちらにつながるかを数え、穴の方が多く、かつ持つ株の半分以上なら穴へ移す（向きは種の昇順）。
#   挿入片の置き直し（3b）で株の大半がいる所へ動かした片は、いまの隣を株が支持するので動かない
    if a.fix_misplaced:
        # 連なりの見つけ方: 錨を BIN 個ずつの区画に分け、区画の種の中央値が JUMP を超えて跳ぶ所（か参照の番号が替わる所）で切る（錨ごとの種は
        #   参照に無いノードの前埋めで細かく跳ぶので区画で均す）。端は錨の単位で詰め直す
        sv = dcol[order]; JUMP = max(1000, int(0.002 * (N + 1))); MINSEG = 1000; BIN = 500; W5 = 5 * a.J
        lab3 = np.searchsorted(seed_bounds, sv, side="right") - 1
        nbn = (order.size + BIN - 1) // BIN; bmed = np.array([np.median(sv[k * BIN:(k + 1) * BIN]) for k in range(nbn)])
        blb = np.array([int(np.bincount(lab3[k * BIN:(k + 1) * BIN] + 1).argmax()) - 1 for k in range(nbn)])
        cutb = np.flatnonzero((np.abs(np.diff(bmed)) > JUMP) | (np.diff(blb) != 0)) + 1; sb_ = np.concatenate(([0], cutb)); eb_ = np.concatenate((cutb, [nbn]))
        cands3 = []
        for k_ in range(1, len(sb_) - 1):
            b0, b1 = int(sb_[k_]), int(eb_[k_]); s0_, e0_ = b0 * BIN, min(order.size, b1 * BIN); n_ = e0_ - s0_
            if n_ < MINSEG or n_ >= MINB: continue
            seg = sv[s0_:e0_]; lo_s, hi_s = float(np.percentile(seg, 5)), float(np.percentile(seg, 95))
            near = lambda v: lo_s - JUMP <= v <= hi_s + JUMP
            if near(bmed[b0 - 1]) or near(bmed[b1]): continue
            # 端を錨の単位で: 前後 BIN の中で、種が片の範囲に入る最初・最後の錨（50 個の中央値でも入る所）
            inr = (sv >= lo_s - JUMP) & (sv <= hi_s + JUMP)
            i = max(0, s0_ - BIN)
            while i < s0_ + BIN and not (inr[i] and lo_s - JUMP <= np.median(sv[i:i + 50]) <= hi_s + JUMP): i += 1
            j = min(order.size, e0_ + BIN)
            while j > e0_ - BIN and not (inr[j - 1] and lo_s - JUMP <= np.median(sv[max(0, j - 50):j]) <= hi_s + JUMP): j -= 1
            if cands3 and i < cands3[-1][1]: i = cands3[-1][1]   # 前の候補と重ねない
            if j - i < MINSEG: continue
            lb_ = int(np.bincount(lab3[i:j] + 1).argmax()) - 1
            # 染色体の端に置かれた連なりだけ（直前か直後が別の参照の番号、または座標の端）。染色体の中の置き違いは 3b（挿入片の置き直し、株の大多数の挿入点）に任せる
            #   （1 回目の試しで、3b が株の大多数に合わせて動かした chr1 の 15 万錨まで種の順へ戻そうとした）
            if not (j >= order.size or lab3[j] != lb_ or i == 0 or lab3[i - 1] != lb_): continue
            cands3.append([i, j, lo_s, hi_s, lb_])
        log(f"置き違いの候補（{BIN} 錨の区画の種の中央値が両隣から {JUMP:,} 以上離れた {MINSEG:,}〜{MINB:,} 錨の連なりで、染色体の端に置かれたもの）{len(cands3)}")
        if cands3:
            inC = np.zeros(order.size, bool)
            for c_ in cands3: inC[c_[0]:c_[1]] = True
            restI = np.flatnonzero(~inC); rsv = sv[restI]; ro = np.argsort(rsv, kind="stable"); rsv_s = rsv[ro]; rx_s = restI[ro]
            cid = np.full(N + 1, -1, np.int64)
            for i_, c_ in enumerate(cands3):
                # 戻す先: 同じ参照の番号で、種が片の 5 パーセンタイル未満の最大の錨の直後。いまの場所のすぐ隣なら動かさない
                j0 = int(np.searchsorted(rsv_s, c_[2], side="left")) - 1
                while j0 >= 0 and lab3[rx_s[j0]] != c_[4]: j0 -= 1
                px = int(rx_s[j0]) if j0 >= 0 else -1
                if j0 < 0:
                    # 12-16: 手前に同じ参照の番号の錨が無い＝参照パスの先端の連なり（全ゲノム v2 の chr2 の先頭 1.2 Mb）。種の順で次に来る錨（同じ番号の 500 個の
                    #   位置の中央値の近くで最も手前のもの）の直前へ。以前は戻す先が無いものとして動かさず、株の全部が参照の順の隣につながっていても離れたままだった
                    j1 = int(np.searchsorted(rsv_s, c_[3], side="right")); nx_ = rx_s[j1:j1 + 20000]; nx_ = nx_[lab3[nx_] == c_[4]][:500]
                    if nx_.size: px = int(nx_[np.abs(nx_ - np.median(nx_)) <= W5].min()) - 1
                ok = (px >= 0 or (px == -1 and j0 < 0 and nx_.size > 0)) and not (c_[0] - W5 <= px <= c_[1] + W5)
                c_ += [px, ok]; cid[order[c_[0]:c_[1]]] = i_
            # 株の通過での隣（片の外の直前・直後の強い錨）: いまの場所の両端の近く（5J）なら「いまの隣」、そうでなく種が片の範囲から JUMP 以内なら「参照の順の隣」
            curS = [set() for _ in cands3]; refS = [set() for _ in cands3]; carS = [set() for _ in cands3]
            def _mis_path(pi):
                ev = []   # (集合の種類 0 car・1 cur・2 ref, 候補, 株)
                if excl[pi]: return ev
                t = tokb(pi); h = int(phap[pi]); s_ = strong_once(t, h)
                if s_.size < 2: return ev
                cc = cid[s_]
                if not (cc >= 0).any(): return ev
                xs_ = X[s_]; ch = np.flatnonzero(np.diff(cc) != 0) + 1; bs = np.concatenate(([0], ch)); be = np.concatenate((ch, [cc.size]))
                for b0, b1 in zip(bs, be):
                    c = int(cc[b0])
                    if c < 0 or b1 - b0 < 10: continue
                    c_ = cands3[c]; ev.append((0, c, h))
                    for nb in ([b0 - 1] if b0 > 0 else []) + ([b1] if b1 < cc.size else []):
                        xn = int(xs_[nb]); dn = int(dcol[s_[nb]])
                        if abs(xn - (c_[0] - 1)) <= W5 or abs(xn - c_[1]) <= W5: ev.append((1, c, h))
                        elif c_[2] - JUMP <= dn <= c_[3] + JUMP: ev.append((2, c, h))
                return ev
            mis_pis = range(NP)
            if _sc_valid(order) and a.min_anchors <= 10 and not os.environ.get("AMIPA_TRAV_SCORE_FULL"):
                # trav-speed（11-27）: 採点の控え（いまの並びの f1。錨は強い錨の全部＝ここで使う錨を含む）で、錨の x の範囲が候補の区間に掛かるパスだけを読む。
                #   掛からないパス・錨が min_anchors（10 以下）未満のパスは、候補の錨の 10 個以上の連なりを持たないので ev は空（以前と同じ）
                ca_ = np.array([c_[0] for c_ in cands3], np.int64); cb_ = np.array([c_[1] - 1 for c_ in cands3], np.int64)
                mis_pis = [pi for pi, r_ in enumerate(_SC["res"]) if r_ is not None and bool(np.any((ca_ <= r_[2]) & (cb_ >= r_[1])))]
                log(f"  [置き違い] 候補の区間に掛かるパス {len(mis_pis):,}/{NP:,}")
            for ev in pmap(_mis_path, mis_pis, ptok_w, "置き違い"):
                for k_, c, h in ev: (carS, curS, refS)[k_][c].add(h)
            moves = []
            for i_, c_ in enumerate(cands3):
                segn = order[c_[0]:c_[1]]; nst = int(np.isin(segn, KAHN_STALL[0]).sum()); nfar = int(np.isin(segn, KAHN_STALL[1]).sum())
                nh, nc, ncar = len(refS[i_]), len(curS[i_]), len(carS[i_])
                take = bool(c_[6]) and nh > nc and nh >= max(3, 0.5 * ncar)
                if take or nh > 0 or c_[1] - c_[0] >= 10000:
                    log(f"  置き違いの候補 x {c_[0]:,}–{c_[1] - 1:,}（錨 {c_[1] - c_[0]:,}、参照の番号 {c_[4]}、種 {int(c_[2]):,}–{int(c_[3]):,}、順序の詰まりで置いた錨 {nst}・種の順で置いた錨 {nfar}）: "
                        f"戻す先 x {c_[5]:,}{'' if c_[6] else '（いまの隣）'}、参照の順の隣につながる株 {nh}・いまの隣につながる株 {nc}・持つ株 {ncar} → {'戻す' if take else '動かさない'}")
                if take: moves.append(c_)
            if moves:
                ins_after = {}
                for c_ in moves:
                    blk = order[c_[0]:c_[1]]; bsv = sv[c_[0]:c_[1]]
                    if np.corrcoef(np.arange(bsv.size), bsv)[0, 1] < 0: blk = blk[::-1]
                    ins_after.setdefault(int(c_[5]), []).append(blk)
                mv = np.zeros(order.size, bool)
                for c_ in moves: mv[c_[0]:c_[1]] = True
                pieces = []; last = 0
                for anc in sorted(ins_after):
                    keep_ = np.flatnonzero(~mv[last:anc + 1]) + last; pieces.append(order[keep_]); pieces.extend(ins_after[anc]); last = anc + 1
                keep_ = np.flatnonzero(~mv[last:]) + last; pieces.append(order[keep_])
                on_ = np.concatenate(pieces); assert on_.size == R
                on_ = _gate(on_, [c_[0] for c_ in moves] + [c_[1] for c_ in moves] + [a_ + 1 for a_ in ins_after], "置き違いの連なりの採否")
                if on_ is not None: order = on_; X[order] = np.arange(order.size); log(f"置き違いの連なりを戻した: {len(moves)}（錨 {sum(c_[1] - c_[0] for c_ in moves):,}）")
# ---- 3e. 参照パスの中の置き違いの連なり（11-26） ----
#   3d は参照パス（参照の株のコンティグ）の端に置かれた小さな連なりしか戻さない。全ゲノム v1 の GRCh38.chr1 は [0–16.5 Mb][143–249][21.4–125][16.75–21.4] の順に置かれ、
#   全株の行がこのパスの中で 4 つに割れた（動原体では株の通過がつながらず、トポロジカル順に並びの材料が無い）。
#   参照パスの中を種（参照パスの順位）の跳びで連なりに切り、各連なりを「種が直前の錨の直後」か「種が直後の錨の直前」へ（向きはそのまま）移す案を作る。
#   全株の通過の切れ目（前へ J 超の跳び・後ろへ eps 超の戻り）の延べ数が増えない案のうち、切れ目が減るか、切れ目が同じで参照パスの替わり目が減るものを、
#   （切れ目、替わり目）の小さい順に 1 つずつ採る。動原体のように株の通過がつながらない所（chr20 の p 腕と q 腕）は株では決まらず、参照パスの替わり目で決まる。
#   株の切れ目は決して増えないので、参照の株のコンティグが細切れでも参照を使わないより悪くならない
if a.fix_runs and a.fix_runs_max > 0 and seed_bounds is not None:
    sv = dcol[order]; lab = np.searchsorted(seed_bounds, sv, side="right") - 1; BIN = 500; JUMP = max(1000, int(0.002 * (N + 1))); MINSEG = 1000
    nbn = (order.size + BIN - 1) // BIN; bmed = np.array([np.median(sv[k * BIN:(k + 1) * BIN]) for k in range(nbn)])
    blb = np.array([int(np.bincount(lab[k * BIN:(k + 1) * BIN] + 1).argmax()) - 1 for k in range(nbn)])
    cutb = np.flatnonzero((np.abs(np.diff(bmed)) > JUMP) | (np.diff(blb) != 0)) + 1
    st_ = np.concatenate(([0], cutb)) * BIN; en_ = np.minimum(np.concatenate((cutb, [nbn])) * BIN, order.size)
    # 12-16: 切れ目を区画の境でなく実際に跳ぶ錨の位置まで詰めた連なりも案に加える。区画の境だけだと、前の段で動いた錨の数しだいで格子がずれ、同じ連なりが案に
    #   出たり出なかったりした（全ゲノム v2 の chrX の NXF2B 付近の 3,000 錨）。境の両側の区画の中で、左は左の中央値・右は右の中央値に近い錨が最も多くなる所を切れ目にする
    cutx = []
    for k_ in cutb.tolist():
        w0, w1 = (k_ - 1) * BIN, min((k_ + 1) * BIN, order.size); r1_ = np.abs(sv[w0:w1] - bmed[k_]) < np.abs(sv[w0:w1] - bmed[k_ - 1])
        sc_ = np.concatenate(([0], np.cumsum(~r1_))) + np.concatenate((np.cumsum(r1_[::-1])[::-1], [0])); cutx.append(w0 + int(sc_.argmax()) if bmed[k_] != bmed[k_ - 1] else k_ * BIN)
    cutx = np.unique(np.asarray(cutx, np.int64)); runs_ = list(zip(st_.tolist(), en_.tolist())); seen_ = set(runs_)
    runs_ += [r_ for r_ in zip([0] + cutx.tolist(), cutx.tolist() + [int(order.size)]) if r_ not in seen_]
    ro = np.argsort(sv, kind="stable"); svs = sv[ro]
    cand = []; cuts = []
    for s0_, e0_ in runs_:
        if e0_ - s0_ < MINSEG: continue
        lb_ = int(np.bincount(lab[s0_:e0_] + 1).argmax()) - 1
        if lb_ < 0: continue
        seg = sv[s0_:e0_]; lo_s, hi_s = float(np.percentile(seg, 5)), float(np.percentile(seg, 95)); tg = []
        j = int(np.searchsorted(svs, lo_s, side="left")) - 1; k_ = 0   # 種が連なりより前で最大の錨（同じ参照パス・連なりの外）の直後
        while j >= 0 and k_ < 5000 and (lab[ro[j]] != lb_ or s0_ <= ro[j] < e0_): j -= 1; k_ += 1
        if j >= 0 and k_ < 5000: tg.append((int(order[ro[j]]), 1))
        j = int(np.searchsorted(svs, hi_s, side="right")); k_ = 0     # 種が連なりより後で最小の錨の直前
        while j < svs.size and k_ < 5000 and (lab[ro[j]] != lb_ or s0_ <= ro[j] < e0_): j += 1; k_ += 1
        if j < svs.size and k_ < 5000: tg.append((int(order[ro[j]]), 0))
        tg = [(nd, af) for nd, af in tg if not (s0_ <= X[nd] + af <= e0_)]   # いまの場所のすぐ隣なら案にしない
        if not tg: continue
        cand.append((int(order[s0_]), int(order[e0_ - 1]), e0_ - s0_, tg, lb_, lo_s, hi_s)); cuts += [s0_, e0_] + [int(X[nd]) + af for nd, af in tg]
    # 同じ参照パスの区画が続く塊（区画の多数決の番号の連なり）も丸ごとの案に。腕が別々の場所に置かれたとき（chr20 の q 腕が chr22 の後ろ）、腕の中が
    #   種の跳びで細かく切れていると、1 つの連なりだけを動かす案は腕の中に切れ目を作って採られない。行き先は同じ番号の別の塊の直後・直前
    bst = np.concatenate(([0], np.flatnonzero(np.diff(blb) != 0) + 1)); ben = np.concatenate((bst[1:], [nbn])); lblk = collections.defaultdict(list)
    for b0, b1 in zip(bst.tolist(), ben.tolist()):
        if blb[b0] >= 0: lblk[int(blb[b0])].append((b0 * BIN, min(order.size, b1 * BIN)))
    nlb = 0
    for lb_, bl in lblk.items():
        if len(bl) < 2: continue
        for i_, (s0_, e0_) in enumerate(bl):
            if e0_ - s0_ < MINSEG: continue
            tg = []
            for j_, (s1_, e1_) in enumerate(bl):
                if j_ != i_: tg += [(int(order[e1_ - 1]), 1), (int(order[s1_]), 0)]
            tg = [(nd, af) for nd, af in tg if not (s0_ <= X[nd] + af <= e0_)]
            if tg: cand.append((int(order[s0_]), int(order[e0_ - 1]), e0_ - s0_, tg, lb_, float(np.percentile(sv[s0_:e0_], 5)), float(np.percentile(sv[s0_:e0_], 95)))); cuts += [s0_, e0_] + [int(X[nd]) + af for nd, af in tg]; nlb += 1
    log(f"参照パスの中の連なりの案 {len(cand)}（うち同じ参照パスの塊 {nlb}。{BIN} 錨の区画の種の中央値が {JUMP:,} を超えて跳ぶ所で切った {MINSEG:,} 錨以上の連なり）")
    if cand:
        # 採否の数え方: 株の強い錨の並び（コンティグの主な向きに揃える）で、隣どうしが前へ J を超えて跳ぶか後ろへ eps を超えて戻る所（通過の切れ目と同じ規則）。
        #   連なりは裏返さずに動かすので、切れ目（動かす連なりの両端・差し込む所）をまたがない対の差は変わらない。またぐ対だけを集めて数える
        cuts = np.unique(np.asarray(cuts, np.int64))
        def _cp(pi):
            if excl[pi]: return None
            t = tokb(pi); s_ = _so_k(t, strong, ANYMULTI, MULTI[phap[pi]], not a.seg_multi).astype(np.int64)   # 通過の切り出しと同じ錨
            if s_.size < 2: return None
            if orient[pi] < 0: s_ = s_[::-1]
            ci_ = np.searchsorted(cuts, X[s_], 'right'); k = np.flatnonzero(ci_[1:] != ci_[:-1])
            return (s_[k], s_[k + 1]) if k.size else None
        U_ = []; V_ = []
        if TC is not None:
            r_ = _tc(TC.cut_pairs, _items(np.flatnonzero(~excl)), PHAP, strong, ANYMULTI, MOFF, MVALS, not a.seg_multi, orient.astype(np.int8), X.astype(np.int64, copy=False), cuts.astype(np.int64), _NWC)
            if r_["u"].size: U_.append(r_["u"]); V_.append(r_["v"])
        else:
          for r_ in pmap(_cp, range(NP), ptok_w, "連なりの切れ目"):
            if r_ is not None: U_.append(r_[0]); V_.append(r_[1])
        U_ = np.concatenate(U_) if U_ else np.zeros(0, np.int64); V_ = np.concatenate(V_) if V_ else np.zeros(0, np.int64)
        nbr = lambda du: int(((du > a.J) | (du < -a.eps)).sum())
        xu = X[U_]; xv = X[V_]; jtot = nbr(xv - xu); nmv = 0
        # 跳びが同じときの決め手: 隣どうしの錨で参照パスの番号が替わる所（2）と、同じパスの中で種が JUMP を超えて跳ぶ所（1）。どの案も最後に通過の切り出しで
        #   採点する（片＋跳びが増えれば採らない）ので、参照の株の中の並びを株に押し付けることは無い（動原体のように株が何も言わない所だけで効く）
        labn = lambda nd: -2 if nd < 0 else int(np.searchsorted(seed_bounds, dcol[nd], side="right")) - 1
        def _dref(lo, hi, b):
            nd = lambda i: int(order[i]) if 0 <= i < R else -1
            br = lambda u, v: 0 if (u < 0 or v < 0) else (2 if labn(u) != labn(v) else int(abs(int(dcol[u]) - int(dcol[v])) > JUMP))   # パスの替わり目 2、パスの中の種の跳び 1
            return (br(nd(lo - 1), nd(hi + 1)) + br(nd(b - 1), nd(lo)) + br(nd(hi), nd(b))) - (br(nd(lo - 1), nd(lo)) + br(nd(hi), nd(hi + 1)) + br(nd(b - 1), nd(b)))
        def _newpos(x, lo, hi, b):
            L = hi - lo + 1; y = x.copy(); inb = (x >= lo) & (x <= hi)
            if b < lo: mid = (x >= b) & (x < lo); y[mid] = x[mid] + L; y[inb] = b + (x[inb] - lo)
            else: mid = (x > hi) & (x < b); y[mid] = x[mid] - L; y[inb] = b - L + (x[inb] - lo)
            return y
        banned_n = set(); nchk = 0   # 採点で退けた（連なりの先頭のノード, 差し込む所の直後のノード）
        for it in range(a.fix_runs_max):
            best = None
            for ci, (f_, l_, n_, tg, lb_, lo_s, hi_s) in enumerate(cand):
                lo, hi = int(X[f_]), int(X[l_])
                if hi - lo + 1 != n_: continue
                for nd, af in tg:
                    b = int(X[nd]) + af
                    if lo <= b <= hi + 1 or (f_, int(order[b]) if b < R else -1) in banned_n: continue
                    w0, w1 = min(lo, b), max(hi, b - 1); m = ((xu >= w0) & (xu <= w1)) | ((xv >= w0) & (xv <= w1))
                    d = (nbr(_newpos(xv[m], lo, hi, b) - _newpos(xu[m], lo, hi, b)) - nbr(xv[m] - xu[m])) if m.any() else 0
                    if d > 0: continue
                    dr = _dref(lo, hi, b); key_ = (d, dr)
                    if (d < 0 or dr < 0) and (best is None or key_ < best[0]): best = (key_, ci, lo, hi, b)
            if best is None or nchk >= a.fix_runs_check: break
            (d, dr), ci, lo, hi, b = best; blk = order[lo:hi + 1]
            rest = np.concatenate((order[:lo], order[hi + 1:])); k_ = b if b < lo else b - (hi - lo + 1)
            on_ = np.concatenate((rest[:k_], blk, rest[k_:])); assert on_.size == R; nchk += 1
            c_ = cand[ci]; nm_ = names[seed_paths[c_[4]]] if seed_paths and c_[4] < len(seed_paths) else f"参照の番号 {c_[4]}"
            on_ = _gate(on_, [], f"  連なりの案 {nm_} の x {lo:,}–{hi:,} を x {b:,} へ（株の切れ目の見込み {d:+,}・参照パスの替わり目 {dr:+d}）")
            if on_ is None: banned_n.add((c_[0], int(order[b]) if b < R else -1)); continue
            order = on_; X[order] = np.arange(order.size); xu = X[U_]; xv = X[V_]; nmv += 1; jtot += d
            log(f"  連なりを移した {nmv}: {nm_} の x {lo:,}–{hi:,}（錨 {hi - lo + 1:,}、種 {c_[5]:,.0f}–{c_[6]:,.0f}）を x {b:,} へ、株の切れ目 {d:+,}（延べ {jtot:,}）・参照パスの替わり目 {dr:+d}")
        log(f"参照パスの中の連なり: 移した {nmv}")
# ---- 3f. 孤立した錨の置き直し（12-18、枝 axis-allele-cols。trav_cols.py） ----
#   多数の株で「両隣の強い錨は横軸で隣り合う（差 <= eps）のに、その錨だけが両隣から eps を超えて離れている」錨を、両隣の間へ移す。
#   v2 の CTRB1/CTRB2 の逆位の境界の 1 bp のノード（GFA 58534172）は、両向きの株とも 58534174 の隣を通るのに x 25,029,697（1,061 手前）に置かれ、
#   多数派 436 株の通過がそこで割れて、2 本目の通過が 1 本目と重なり、Linear の行で約 16 kb の偽の欠失に見えた。逆位の中の少数派の短絡の辺が閉路を作り、
#   トポロジカル順の詰まりで置かれた（局所の再現 functions/ctrb/sim_kahn*.py）。順序の作り方は変えず、出来上がった並びの後で直す。採否は他の並べ直しと同じ採点
import trav_cols as _TCOL
STRAY_STATS = {"rounds": 0, "moved": 0, "events": 0}
if a.stray_fix:
    _cnt1x = lambda x: int(cnt1[order[x]])
    for _rnd in range(a.stray_fix):
        def _stray_path(pi):
            if excl[pi]: return None
            t = tokb(pi); h = phap[pi]; xv = _sox_k(t, strong, ANYMULTI, MULTI[h], True, X)
            if xv.size < 3: return None
            ex_, et_ = _TCOL.stray_events(xv, int(a.eps)); return (ex_, et_) if ex_.size else None
        _ex, _et = [], []
        for r_ in pmap(_stray_path, range(NP), ptok_w, "孤立した錨"):
            if r_ is not None: _ex.append(r_[0]); _et.append(r_[1])
        _ex = np.concatenate(_ex) if _ex else np.zeros(0, np.int64); _et = np.concatenate(_et) if _et else np.zeros(0, np.int64)
        sx_, st_, sn_ = _TCOL.stray_targets(_ex, _et, _cnt1x, int(a.eps))
        log(f"孤立した錨（{_rnd + 1} 回目）: 事象 {_ex.size:,}（錨 {np.unique(_ex).size:,}）→ 置き直す錨 {sx_.size:,}（事象 {int(sn_.sum()):,}）" + (" 例 " + " ".join(f"x{int(x_):,}→{int(t_):,}({int(n_)})" for x_, t_, n_ in list(zip(sx_, st_, sn_))[:8]) if sx_.size else ""))
        if not sx_.size: break
        # 採点で採らなければ、ほぼ全株（その錨を 1 回持つ株の 9 割以上）で孤立している錨だけでもう一度（株で場所が本当に分かれる錨を巻き込まない）
        on_ = None
        for tier in (0, 1):
            if tier == 1:
                k_ = np.array([int(n_) >= 0.9 * _cnt1x(int(x_)) for x_, n_ in zip(sx_, sn_)], bool)
                if k_.all() or not k_.any(): break
                sx_, st_, sn_ = sx_[k_], st_[k_], sn_[k_]
            key = np.arange(R, dtype=np.float64); key[sx_] = st_ + 0.5
            on_ = _gate(order[np.argsort(key, kind="stable")], [], f"孤立した錨の置き直し {sx_.size:,}" + ("（9 割以上の株で孤立のものだけ）" if tier else ""))
            if on_ is not None: break
        if on_ is None: break
        order = on_; X[order] = np.arange(order.size); STRAY_STATS["rounds"] += 1; STRAY_STATS["moved"] += int(sx_.size); STRAY_STATS["events"] += int(sn_.sum())
# ---- 3g. 対立の列（12-18、trav_cols.py）: 続く x のうち、1 本のパスが 2 つとも通ることが無く・塩基長が同じで・同じ両脇の錨を持つものを 1 つの列に。
#   x と dense_of_x の 1 対 1 は変えない。xbp は列ごと（列の幅＝列のノードの塩基長の最大、同じ列の x は同じ累積 bp）。配列 xcol（x → 列）を書く
bpx = bp[order].astype(np.int64)
if a.allele_cols and R > 1:
    _c1 = cnt1[order].astype(np.int64); _nm = (cntm[order] == 0)
    _pair = (bpx[1:] == bpx[:-1]) & (_c1[1:] + _c1[:-1] <= H) & _nm[1:] & _nm[:-1]
    candx = np.zeros(R, np.bool_); candx[:-1] |= _pair; candx[1:] |= _pair; del _c1, _nm, _pair
    lomin = np.full(R, _TCOL.BIG, np.int64); lomax = np.full(R, -1, np.int64); himin = np.full(R, _TCOL.BIG, np.int64); himax = np.full(R, -1, np.int64)
    seenx = np.zeros(R, np.bool_); covis = np.zeros(R, np.uint8)
    def _col_path(pi):
        t = tokb(pi); h = phap[pi]
        xa = _sox_k(t, hasx, ANYMULTI, MULTI[h], False, X)   # 共訪問: 除外したコンティグも含め、そのパスが通る座標つきノードすべて
        cx, cb = _TCOL.col_covisit(np.unique(xa), candx, _TCOL.MAXRUN)
        if excl[pi]: return cx, cb, None
        xv = _sox_k(t, hasx, ANYMULTI, MULTI[h], True, X)    # 両脇: 除外していないパスの 1 回だけ出るノード
        return cx, cb, _TCOL.col_occ(xv, candx)
    for cx, cb, oc in pmap(_col_path, range(NP), ptok_w, "対立の列"):
        _TCOL.covis_reduce(cx, cb, covis)
        if oc is not None: _TCOL.occ_reduce(oc[0], oc[1], oc[2], lomin, lomax, himin, himax, seenx)
    xcol = _TCOL.compute_columns(candx, seenx, bpx, lomin, lomax, himin, himax, covis, _TCOL.MAXRUN)
    del lomin, lomax, himin, himax, seenx, covis
    _ncol = int(xcol[-1]) + 1; _sz = np.bincount(xcol)
    log(f"対立の列: 候補 {int(candx.sum()):,} → 列 {_ncol:,}（x {R:,}、2 個以上の列 {int((_sz >= 2).sum()):,}・まとめた x {int(_sz[_sz >= 2].sum()):,}、大きさの内訳 {dict(zip(*np.unique(_sz[_sz >= 2], return_counts=True))) if (_sz >= 2).any() else {}}）")
    del candx
else:
    xcol = np.arange(R, dtype=np.int64)
xbp = _TCOL.column_xbp(xcol, bpx) if a.allele_cols else np.concatenate(([0], np.cumsum(bpx))).astype(np.int64)
log(f"横軸の bp: x ごとの和 {int(bpx.sum()):,} → 列ごと {int(xbp[R]):,}")
# 1 パス目: 単調性の違反の着地点を数え、その座標を通る株の半分以上が同じ所で跳ぶなら座標軸の「折り目」とする（2 パス目では切らない）
if a.score_gate and _sc_valid(order) and not os.environ.get("AMIPA_TRAV_SCORE_FULL"):
    # trav-speed（11-27）: 採否の採点で控えたいまの並びの f1 から（下の走査と同じ値）。読み直さない
    fold = _seg_agg(_SC["res"])[2]
else:
    fold_cnt = np.zeros(R // FOLDBIN + 2, np.int32); cov1 = np.zeros(R + 2, np.int32); seen_fold = {}
    def _fold_path(pi):
        t = tokb(pi); h = phap[pi]; use = (strong[t] if a.seg_anchors == 'strong' else hasx[t]) & (True if a.seg_multi else once(t, h)) & (not excl[pi]); xs = np.where(use, X[t], -1); vi = np.flatnonzero(xs >= 0)
        if vi.size < a.min_anchors: return None
        xv = xs[vi]; cuts, kinds = segment(xv, a.eps, a.J, np.zeros(0, np.bool_))
        return int(h), int(xv.min()), int(xv.max()), [int(xv[c_]) for c_, k_ in zip(cuts, kinds) if k_ == 1]
    for r_ in pmap(_fold_path, range(NP), ptok_w, "折り目"):
        if r_ is None: continue
        h, xmn, xmx, lands = r_
        cov1[xmn] += 1; cov1[xmx + 1] -= 1
        for xl in lands:
            key = (h, xl // FOLDBIN)
            if key not in seen_fold: seen_fold[key] = 1; fold_cnt[key[1]] += 1
    cov1 = np.cumsum(cov1)[:R]
    fold = np.zeros(R // FOLDBIN + 2, np.bool_)
    for b_ in np.flatnonzero(fold_cnt > 0):
        x0_ = b_ * FOLDBIN; c_ = int(cov1[min(R - 1, x0_)])
        if c_ >= 2 and fold_cnt[b_] >= 0.5 * c_: fold[b_] = True
_SC["res"] = None; _SC["ref"] = None   # 控えはここまで（メモリを返す）
log(f"座標軸の折り目（通る株の半分以上が同じ所で後ろへ跳ぶ）{int(fold.sum()):,} 箇所（{FOLDBIN} 刻み）")
trav = []    # (pid, hap, i0, i1, x0, x1, dir, copy, nanch, bp)
copies = []  # (pid, hap, x0, x1, i0_a, i1_a, i0_b, i1_b) 同じコンティグの 2 つの通過が座標区間で重なる部分（重複の候補）
ends = collections.Counter()   # 座標 → 通過の端の支持（ハプロタイプ数）
breaks_rev = []                # (x, hap) 単調性の違反（後ろ向き）による切断の着地点。多くの株が同じ所で跳ぶ＝順序が線形にならない硬い領域
cov = np.zeros(R + 2, np.int32)
def _trav_path(pi):
    brk = []; cps = []
    if excl[pi] and a.min_anchors > 0: return [], [], []   # trav-speed: 除外したコンティグは錨を使わない（片なし）ので読まない
    t = tokb(pi); h = phap[pi]; mult_ok = (True if a.seg_multi else once(t, h)) & (not excl[pi])
    use = (strong[t] if a.seg_anchors == 'strong' else hasx[t]) & mult_ok; xs = np.where(use, X[t], -1); vi = np.flatnonzero(xs >= 0)
    cum = np.concatenate(([0], np.cumsum(bp[t]))); segs = []
    def add_segs(vi_, xv_, cuts_, fill=0):
        st_ = np.concatenate(([0], cuts_)); en_ = np.concatenate((cuts_, [vi_.size]))
        for s0, e0 in zip(st_, en_):
            if e0 - s0 < a.min_anchors: continue
            i0, i1 = int(vi_[s0]), int(vi_[e0 - 1]); x0, x1 = int(xv_[s0:e0].min()), int(xv_[s0:e0].max()); d = int(np.sign(xv_[e0 - 1] - xv_[s0])) or 1
            segs.append([pi, int(h), i0, i1, x0, x1, d, 0, int(e0 - s0), int(cum[i1 + 1] - cum[i0]), int(cum[i0]), fill])   # bp0: コンティグ上の bp オフセット（i0 の開始）、fill: 穴埋めの片
    if vi.size >= a.min_anchors:
        xv = xs[vi]; cuts, kinds = segment(xv, a.eps, a.J, fold)
        for c_, k_ in zip(cuts, kinds):
            if k_ == 1: brk.append((int(xv[c_]), int(h)))
        add_segs(vi, xv, cuts)
    # 隙間の穴埋め（11-02）: 強い錨の片で覆われないトークンの区間を、補間で置いた錨も使って切り直して片を足す。強い錨の無い区間（両隣の片が座標の跳びで
    #   切れる所）がどの片にも入らず、Traversals の行が抜けた（ecoli50 x 828,098 付近の 9 株、ヒト x 1.64–1.68 M の GRCh38 chr21 など。
    #   tests/trav/check_coverage.py）。全体を補間の錨で切ると ecoli の通過が 4 倍に細切れになった（v10）ので、穴だけに使う。
    #   穴埋めの片（fill=1）は行の表示に使うだけで、コピー番号・境界・被覆（＝ブロックの構造）には入れない（入れるとヒトで境界が 2,199 → 6,460、v11）
    if a.gap_fill and a.seg_anchors == 'strong':
        xa = np.where(hasx[t] & mult_ok, X[t], -1); va = np.flatnonzero(xa >= 0)
        if va.size >= a.min_anchors:
            inside = np.zeros(t.size + 1, np.int32)
            for sg in segs: inside[sg[2]] += 1; inside[sg[3] + 1] -= 1
            inside = np.cumsum(inside)[:t.size] > 0; vg = va[~inside[va]]
            if vg.size >= a.min_anchors:
                ci = np.cumsum(inside)   # 片を 1 つでも挟めば別の穴
                grp = np.flatnonzero(ci[vg[1:]] != ci[vg[:-1]]) + 1
                for g0, g1 in zip(np.concatenate(([0], grp)), np.concatenate((grp, [vg.size]))):
                    if g1 - g0 < a.min_anchors: continue
                    vv = vg[g0:g1]; xg = xa[vv]; cg, _kg = segment(xg, a.eps, a.J, fold); add_segs(vv, xg, cg, 1)
        segs.sort(key=lambda sg: sg[2])
    # コピー番号: 座標区間が 50% 以上重なる通過に、コンティグの中の順で 1, 2, …
    byx = sorted((i for i in range(len(segs)) if not segs[i][11]), key=lambda i: segs[i][4]); groups = []
    for i in byx:
        g = None
        for G in groups:
            ov = min(G[1], segs[i][5]) - max(G[0], segs[i][4])
            if ov >= 0.5 * min(segs[i][5] - segs[i][4], G[1] - G[0]): g = G; break
        if g is None: groups.append([segs[i][4], segs[i][5], [i]])
        else: g[0] = min(g[0], segs[i][4]); g[1] = max(g[1], segs[i][5]); g[2].append(i)
    for G in groups:
        if len(G[2]) >= 2:
            for c, i in enumerate(sorted(G[2], key=lambda i: segs[i][2]), 1): segs[i][7] = c
            mem = sorted(G[2], key=lambda i: segs[i][2])
            for ai in range(len(mem)):
                for bi in range(ai + 1, len(mem)):
                    A_, B_ = segs[mem[ai]], segs[mem[bi]]; xo0, xo1 = max(A_[4], B_[4]), min(A_[5], B_[5])
                    if xo1 - xo0 + 1 < a.min_anchors: continue
                    def span(seg):     # 重なりの座標区間に入る錨のトークン範囲
                        ii = np.arange(seg[2], seg[3] + 1); xx = xs[ii]; sel = ii[(xx >= xo0) & (xx <= xo1)]
                        return (int(sel.min()), int(sel.max())) if sel.size else (seg[2], seg[2])
                    sa, sb = span(A_), span(B_); cps.append((pi, int(h), int(xo0), int(xo1), sa[0], sa[1], sb[0], sb[1], int(cum[sa[1] + 1] - cum[sa[0]]), int(cum[sb[1] + 1] - cum[sb[0]])))
    return segs, cps, brk
def _trav_core_all():
    """trav_core の通過（_trav_path と同じ値をパスの順に）"""
    ne = [pi for pi in range(NP) if not (excl[pi] and a.min_anchors > 0)]
    r_ = _tc(TC.trav_segs, _items(ne), PHAP, strong if a.seg_anchors == 'strong' else hasx, hasx, ANYMULTI, MOFF, MVALS, not a.seg_multi, X.astype(np.int64, copy=False),
             bp.astype(np.int64), fold, int(a.eps), int(a.J), int(a.min_anchors), bool(a.gap_fill and a.seg_anchors == 'strong'), _NWC)
    sg, so, cp, co, bx, bo = r_["segs"].reshape(-1, 12).tolist(), r_["seg_off"], r_["cps"].reshape(-1, 10).tolist(), r_["cp_off"], r_["brk"].tolist(), r_["brk_off"]
    k = 0
    for pi in range(NP):
        if k < len(ne) and ne[k] == pi:
            yield sg[so[k]:so[k + 1]], [tuple(c_) for c_ in cp[co[k]:co[k + 1]]], [(x_, int(phap[pi])) for x_ in bx[bo[k]:bo[k + 1]]]; k += 1
        else: yield [], [], []
for segs, cps, brk in (pmap(_trav_path, range(NP), ptok_w, "通過") if TC is None else _trav_core_all()):   # パスの bp（pbp）は 1 の読みで数えた
    breaks_rev.extend(brk); copies.extend(cps)
    for sg in segs:
        trav.append(tuple(sg))
        if not sg[11]: ends[sg[4]] += 1; ends[sg[5] + 1] += 1; cov[sg[4]] += 1; cov[sg[5] + 1] -= 1
cov = np.cumsum(cov)[:R]
pt = collections.Counter(t_[1] for t_ in trav if not t_[11]); log(f"通過 {sum(1 for t_ in trav if not t_[11]):,}＋穴埋め {sum(1 for t_ in trav if t_[11]):,}（ハプロタイプあたり中央値 {np.median(list(pt.values())):.0f}、長さ中央値 {np.median([t_[9] for t_ in trav if not t_[11]]):,.0f} bp）コピーの重なり {len(copies):,} 組 {sum(c_[8] for c_ in copies)/1e6:.2f} Mb")

# ---- 5. 境界と持続度の木 ----
dcov = np.diff(np.concatenate(([0], cov))); bpos = np.flatnonzero(dcov != 0); support = np.abs(dcov[bpos])
bsup = collections.Counter()
for x_, s_ in zip(bpos.tolist(), support.tolist()): bsup[x_] = max(bsup[x_], s_)
for x_, s_ in ends.items():
    if 0 < x_ < R: bsup[x_] = max(bsup[x_], s_)
bx = np.array(sorted(x_ for x_ in bsup if 0 < x_ < R), np.int64); bs = np.array([bsup[x_] for x_ in bx], np.int64)
# 床: 幅 < floor_bp の原子は弱い方の境界を先に潰す。持続度 = 潰すときの原子の幅（bp）
edges = np.concatenate(([0], bx, [R])); alive = np.ones(edges.size, bool); alive[0] = alive[-1] = True
persist = np.zeros(edges.size); sup = np.concatenate(([10**9], bs, [10**9]))
prev = np.arange(edges.size) - 1; nxt = np.arange(edges.size) + 1
width = lambda i, j: xbp[edges[j]] - xbp[edges[i]]
hp = [(width(i, i + 1), i) for i in range(edges.size - 1)]; heapq.heapify(hp); removed = 0
while hp:
    w, i = heapq.heappop(hp)
    if not alive[i] or nxt[i] >= edges.size or not alive[nxt[i]] or width(i, nxt[i]) != w: continue
    j = nxt[i]
    if i == 0 and j == edges.size - 1: break
    # 原子 [i, j]: 弱い側の境界を潰す（端は潰さない）
    cands = [q for q in (i, j) if 0 < q < edges.size - 1]
    if not cands: break
    q = min(cands, key=lambda q: (sup[q], -w)); persist[q] = w; alive[q] = False; removed += 1
    pq, nq = prev[q], nxt[q]; nxt[pq] = nq; prev[nq] = pq
    heapq.heappush(hp, (width(pq, nq), pq))
persist[0] = persist[-1] = xbp[R] * 2
log(f"境界 {bx.size:,}（被覆の変化 {bpos.size:,}、通過の端 {len(ends):,}）潰した {removed:,}")

# 原子: 持続度 >= floor_bp の境界で切る。各原子の bp と、通るハプロタイプ数（被覆の中央値）
keepb = [q for q in range(edges.size) if q == 0 or q == edges.size - 1 or persist[q] >= a.floor_bp]
atoms = []
brx = np.array([b_[0] for b_ in breaks_rev], np.int64) if breaks_rev else np.zeros(0, np.int64); brh = np.array([b_[1] for b_ in breaks_rev], np.int64) if breaks_rev else np.zeros(0, np.int64); o_ = np.argsort(brx); brx, brh = brx[o_], brh[o_]
for q0, q1 in zip(keepb, keepb[1:]):
    x0, x1 = int(edges[q0]), int(edges[q1]); lo_, hi_ = np.searchsorted(brx, x0), np.searchsorted(brx, x1)
    ntangle = int(np.unique(brh[lo_:hi_]).size)     # この原子の中に単調性の違反の切断を持つハプロタイプ数
    atoms.append((x0, x1, int(xbp[x1] - xbp[x0]), int(np.median(cov[x0:x1])) if x1 > x0 else 0, ntangle))
log(f"原子（持続度 >= {a.floor_bp} bp）{len(atoms):,}")

# ---- 6. 反復（出現単位）: 1 の読みで数えた（_rep_of） ----
log(f"反復の連なり {len(reps):,}")

# ---- 出力 ----
if os.path.exists(a.out): os.remove(a.out)
con = sqlite3.connect(a.out); cur = con.cursor()
cur.executescript("""
CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT);
CREATE TABLE haps(hid INTEGER PRIMARY KEY, hap TEXT);
CREATE TABLE paths(pid INTEGER PRIMARY KEY, path TEXT, hid INTEGER, orient INTEGER, relation INTEGER, excluded INTEGER, ntok INTEGER, bp INTEGER);
CREATE TABLE nodes(dense INTEGER PRIMARY KEY, x INTEGER, kind INTEGER, nuniq INTEGER, nmulti INTEGER, spread REAL);
CREATE TABLE trav(id INTEGER PRIMARY KEY, pid INTEGER, hid INTEGER, i0 INTEGER, i1 INTEGER, x0 INTEGER, x1 INTEGER, dir INTEGER, copy INTEGER, nanch INTEGER, bp INTEGER, bp0 INTEGER, fill INTEGER DEFAULT 0);
CREATE INDEX idx_trav_x ON trav(x0, x1); CREATE INDEX idx_trav_pid ON trav(pid, i0);
CREATE TABLE bounds(x INTEGER PRIMARY KEY, support INTEGER, persistence REAL);
CREATE TABLE reps(id INTEGER PRIMARY KEY, pid INTEGER, hid INTEGER, i0 INTEGER, i1 INTEGER, bp INTEGER);
CREATE TABLE copies(id INTEGER PRIMARY KEY, pid INTEGER, hid INTEGER, x0 INTEGER, x1 INTEGER, ia0 INTEGER, ia1 INTEGER, ib0 INTEGER, ib1 INTEGER, bpa INTEGER, bpb INTEGER);
CREATE TABLE atoms(id INTEGER PRIMARY KEY, x0 INTEGER, x1 INTEGER, bp INTEGER, nhap INTEGER, ntangle INTEGER);
CREATE TABLE arrays(name TEXT PRIMARY KEY, dtype TEXT, n INTEGER, blob BLOB);
""")
cur.executemany("INSERT INTO haps VALUES (?,?)", list(enumerate(haps)))
cur.executemany("INSERT INTO paths VALUES (?,?,?,?,?,?,?,?)", [(pi, names[pi], int(phap[pi]), int(orient[pi]), int(relation[pi]), int(excl[pi]), int(p_off[pi + 1] - p_off[pi]), pbp[pi]) for pi in range(NP)])
def _node_rows(nz, B=1 << 20):
    # trav-speed: 行の値は以前の (int(n), int(X[n]), …, float(spread[n])) と同じ。numpy の要素を 1 つずつ変換せず、塊ごとに tolist で作る（全ゲノム v2 で 1.1 億行）
    for k in range(0, nz.size, B):
        n_ = nz[k:k + B]; yield from zip(n_.tolist(), X[n_].tolist(), kind[n_].tolist(), cnt1[n_].tolist(), cntm[n_].tolist(), spread[n_].tolist())
nz = np.flatnonzero((kind > 0)); cur.executemany("INSERT INTO nodes VALUES (?,?,?,?,?,?)", _node_rows(nz))
cur.executemany("INSERT INTO trav VALUES (NULL,?,?,?,?,?,?,?,?,?,?,?,?)", trav)
cur.executemany("INSERT INTO bounds VALUES (?,?,?)", [(int(edges[q]), int(sup[q]) if sup[q] < 10**9 else 0, float(persist[q])) for q in range(edges.size)])
cur.executemany("INSERT INTO reps VALUES (NULL,?,?,?,?,?)", reps); cur.executemany("INSERT INTO copies VALUES (NULL,?,?,?,?,?,?,?,?,?,?)", copies); cur.executemany("INSERT INTO atoms VALUES (NULL,?,?,?,?,?)", atoms)
for nm, arr in (("x_of_dense", X.astype(np.int32)), ("dense_of_x", order.astype(np.int32)), ("xbp", xbp), ("xcol", xcol.astype(np.int32)), ("cov", cov.astype(np.int32)), ("kind", kind), ("id_map", id_map), ("bp", np.minimum(bp, np.iinfo(np.int32).max).astype(np.int32))):   # bp: dense → ノードの bp（11-04。viewer が distill の s_id/s_bp から毎回作り直していた）
    put_array(cur, nm, arr)   # 256 MiB ごとの行に分ける（trav_arrays.py。viewer は 1 値 537 MB までしか読めない）
meta = dict(version=4, stray=STRAY_STATS, ncol=int(xcol[-1]) + 1 if R else 0, id_identity=bool(id_map.size == N and np.array_equal(id_map, np.arange(1, N + 1))), nfold=int(fold.sum()), N=N, H=H, NP=NP, R=R, params={k_: v_ for k_, v_ in vars(a).items() if k_ != "workers"}, strong=int(strong.sum()), interp=int(consistent.sum()), inconsistent=int((kind == 3).sum()), ntrav=len(trav), nbounds=int(bx.size), nreps=len(reps), ncopies=len(copies), natoms=len(atoms), built=time.strftime("%Y-%m-%d %H:%M"))
cur.executemany("INSERT INTO meta VALUES (?,?)", [(k_, json.dumps(v_, ensure_ascii=False)) for k_, v_ in meta.items()]); con.commit(); con.close()
log(f"→ {a.out} ({os.path.getsize(a.out)/1e6:.0f} MB)")
_pm = _pm_mem(); log(f"メモリ（GB）: 最大 RSS {_pm.get('VmHWM', 0):.2f}・仮想の最大 {_pm.get('VmPeak', 0):.2f}（走査の並び {NW}）")
