#!/usr/bin/env python3
"""遺伝子の密度のピラミッド <db>.gdens（2026-11-26、genes 段の最後。既存の出力一式には `amipa prep upgrade --only gdens`）。

使い方: gene_density.py <db>.genes <db>.trav <out>.gdens [--minanch 50] [--w0 0]

viewer の /api/trav/genedensity（Linear の全景の遺伝子の帯）は、以前は閲覧のたびに gene_x を全部読んで集計していた
（ヒト v2 は全株の注釈で 3,654 万行。cold で 900 秒を超えて返らなかった）。ここで合意座標の区間ごとに集計しておき、
viewer は窓に掛かる区間だけを、要求の区間の数に合う段から読む。

軸: 合意座標の bp（原子の bp を足し上げた軸＝画面の横軸。.linlod と同じ）。段 0 の区間幅 W0 は .linlod と同じ決め方
（全長 / 20 万に近い 2 の冪、下限 1,024。v1・v2 は 16,384）、段ごとに 2 倍。

値（区間ごと、遺伝子の組ごと）:
  n … 1 株あたりの遺伝子の数 = その区間に位置（xd、無ければ x0）がある遺伝子の数（全株の和） / その区間を覆う株の数
  v … 株で違う遺伝子（gene_x.var）の数を同じく 1 株あたりに
  段 0 で割り算し、上の段は子の和（1 株あたりの数は区間について足せる）
遺伝子の組は viewer の gsOf と同じ: gs = 2（gset 2＝注釈のある株への写し）、proj があるか orth が無ければ 3、それ以外（orth のある株自身の注釈）は 1。
  a 列 … gs & 1（注釈の組。株自身の注釈と、注釈の無い株への写し。注釈のある株への写しは入れない＝二重に数えない）
  p 列 … 写しの組: 参照の株の注釈と、写し（proj のある行。gset 2 も）。viewer の gsOf は株自身の注釈のうち orth の無いものも 3（両方の組）にするが、
         それは写しではないので入れない（入れると、写しの無い v1・v2 で「参照の注釈＋全株の対応の無い注釈」を株の数で割った値になる）
「覆う株」: 錨 --minanch 以上の通過がその区間に掛かる株のうち、その組の遺伝子を 1 つでも持つ株（注釈の無い株で割らない）。

表:
  gd(L, b, na, va, np, vp)  PRIMARY KEY (L, b)、WITHOUT ROWID。0 の区間は持たない
  meta(key, value)          format, W0, nlev, B, minanch, genes_size, trav_size, n_genes, built
"""
import argparse, json, math, os, sqlite3, sys, time
import numpy as np


def build(genes: str, trav: str, out: str, minanch: int = 50, w0: float = 0, log=print) -> dict:
    t0 = time.time()
    tr = sqlite3.connect(f"file:{trav}?mode=ro", uri=True)
    at = np.asarray(tr.execute("SELECT x0, x1, bp FROM atoms ORDER BY x0").fetchall(), np.float64).reshape(-1, 3)
    ax0, ax1, abp = at[:, 0], at[:, 1], at[:, 2]
    acum = np.concatenate([[0.0], np.cumsum(abp)[:-1]]) if len(abp) else np.zeros(0)
    R = int(tr.execute("SELECT max(x1) FROM atoms").fetchone()[0] or 0) + 1
    B = float(abp.sum()) if len(abp) else float(R)

    def bpx(x):   # 画面の bpOfX と同じ（原子の中は座標に比例）
        x = np.asarray(x, np.float64)
        if not len(ax0): return x.copy()
        i = np.clip(np.searchsorted(ax1, x, side="left"), 0, len(ax0) - 1)
        f = np.clip((x - ax0[i]) / (ax1[i] - ax0[i] + 1), 0, 1)
        return acum[i] + f * abp[i]

    W0 = float(w0) if w0 and w0 > 0 else float(max(1024, 2 ** int(round(math.log2(max(1.0, B / 200_000))))))
    nlev = 1
    while W0 * (1 << (nlev - 1)) < B: nlev += 1
    N0 = max(1, int(math.ceil(B / W0)))
    hid_of_pid = dict(tr.execute("SELECT pid, hid FROM paths"))
    # 参照の株（viewer の refHidOf と同じ: meta の params.seed_ref で始まるパスの株、無ければ最初のパスの株）
    seed = ""
    try: seed = str(json.loads(dict(tr.execute("SELECT key, value FROM meta").fetchall()).get("params", "{}")).get("seed_ref", "") or "")
    except Exception: seed = ""
    ref_hid = -1
    for p_, path_ in tr.execute("SELECT pid, path FROM paths ORDER BY pid"):
        if not seed or path_.startswith(seed): ref_hid = hid_of_pid[p_]; break
    H = (max(hid_of_pid.values()) + 1) if hid_of_pid else 1
    P = (max(hid_of_pid) + 1) if hid_of_pid else 1
    pid2hid = np.full(P, -1, np.int64)
    for p, h in hid_of_pid.items(): pid2hid[p] = h

    # ---- 遺伝子: 株・組・位置・印（gene ⋈ gene_x を gid の順に流す。どちらも主キーの順なので読みは順） ----
    g = sqlite3.connect(f"file:{genes}?mode=ro", uri=True)
    cols = {c[1] for c in g.execute("PRAGMA table_info(gene)")}
    e_proj = "g.proj IS NOT NULL" if "proj" in cols else "0"
    e_orth = "g.orth IS NOT NULL" if "orth" in cols else "0"
    e_gset = "coalesce(g.gset, 0)" if "gset" in cols else "0"
    cur = g.execute(f"SELECT g.pid, {e_proj}, {e_orth}, {e_gset}, x.x0, x.xd, x.var FROM gene g JOIN gene_x x ON x.gid = g.gid")
    # 段 0 の区間 × 株 の遺伝子の数は大きくなりうる（v2: 19 万区間 × 464 株）ので、区間 × 組 の和と、株 × 組 の「持つか」と、
    #   株ごとの位置の区間の集合（覆う株の判定に要らない: 覆う株は通過から）だけを持つ
    Sa = np.zeros(N0, np.float64); Va = np.zeros(N0, np.float64); Sp = np.zeros(N0, np.float64); Vp = np.zeros(N0, np.float64)
    hasA = np.zeros(H, bool); hasP = np.zeros(H, bool)
    ng = 0; nnopos = 0
    while True:
        ch = cur.fetchmany(1 << 20)
        if not ch: break
        A = np.asarray(ch, np.int64).reshape(-1, 7); ng += len(A)
        pid, isproj, hasorth, gset, x0, xd, var = A.T
        hid = np.where((pid >= 0) & (pid < P), pid2hid[np.clip(pid, 0, P - 1)], -1)
        gs = np.where(gset == 2, 2, np.where((isproj == 1) | (hasorth == 0), 3, 1))
        pos = np.where(xd >= 0, xd, x0)
        ok = (hid >= 0) & (pos >= 0); nnopos += int((~ok).sum())
        hid, gs, pos, var = hid[ok], gs[ok], pos[ok], var[ok]
        b = np.clip((bpx(pos) // W0).astype(np.int64), 0, N0 - 1)
        ma = (gs & 1) != 0; mp = (isproj[ok] == 1) | (gset[ok] == 2) | (hid == ref_hid)
        Sa += np.bincount(b[ma], minlength=N0); Va += np.bincount(b[ma], weights=(var[ma] != 0).astype(np.float64), minlength=N0)
        Sp += np.bincount(b[mp], minlength=N0); Vp += np.bincount(b[mp], weights=(var[mp] != 0).astype(np.float64), minlength=N0)
        hasA[np.unique(hid[ma])] = True; hasP[np.unique(hid[mp])] = True
    g.close()
    log(f"遺伝子 {ng:,}（位置の無いもの {nnopos:,}）・注釈の組を持つ株 {int(hasA.sum())}・写しの組を持つ株 {int(hasP.sum())}・段 0 {N0:,} 区間（W0 {int(W0):,} bp、{nlev} 段）")

    # ---- 覆う株の数: 錨 minanch 以上の通過の [x0, x1] を bp の区間に、株ごとに区間の和集合をとって数える ----
    tv = np.asarray(tr.execute("SELECT hid, x0, x1 FROM trav WHERE nanch >= ? ORDER BY hid, x0", (minanch,)).fetchall(), np.int64).reshape(-1, 3)
    tr.close()
    Ca = np.zeros(N0 + 1, np.int64); Cp = np.zeros(N0 + 1, np.int64)
    if len(tv):
        bl = np.clip((bpx(tv[:, 1]) // W0).astype(np.int64), 0, N0 - 1); bh = np.clip((np.maximum(bpx(tv[:, 2] + 1) - 1e-9, 0) // W0).astype(np.int64), 0, N0 - 1)
        bh = np.maximum(bh, bl)
        starts = np.flatnonzero(np.r_[True, tv[1:, 0] != tv[:-1, 0]]); ends = np.r_[starts[1:], len(tv)]
        for s, e in zip(starts, ends):
            h = int(tv[s, 0]); lo = bl[s:e]; hi = bh[s:e]
            o = np.argsort(lo, kind="stable"); lo = lo[o]; hi = np.maximum.accumulate(hi[o])
            # 区間の和集合（ビンの番号で）: 前の終わり +1 より後で始まる所で切る
            brk = np.r_[True, lo[1:] > hi[:-1] + 1]
            gs_ = np.flatnonzero(brk); ge_ = np.r_[gs_[1:], len(lo)] - 1
            for C, has in ((Ca, hasA), (Cp, hasP)):
                if 0 <= h < H and has[h]:
                    np.add.at(C, lo[gs_], 1); np.add.at(C, hi[ge_] + 1, -1)
        Ca = np.cumsum(Ca)[:N0]; Cp = np.cumsum(Cp)[:N0]
    else:
        Ca = Ca[:N0]; Cp = Cp[:N0]
    # 段 0: 1 株あたり。覆う株が 0 の区間に遺伝子がある（通過の床の外）ときは、その組を持つ株の数で割る代わりに 1 株と見なさない＝遺伝子の数をそのまま
    #   （通過の無い所の遺伝子は稀。割らずに残して位置だけは見せる）
    da = np.maximum(Ca, 1).astype(np.float64); dp = np.maximum(Cp, 1).astype(np.float64)
    lv = [(Sa / da, Va / da, Sp / dp, Vp / dp)]
    for L in range(1, nlev):
        prev = lv[-1]; n = (len(prev[0]) + 1) // 2
        nxt = []
        for arr in prev:
            z = np.zeros(2 * n); z[:len(arr)] = arr; nxt.append(z[0::2] + z[1::2])
        lv.append(tuple(nxt))

    tmp = out + ".part"
    if os.path.exists(tmp): os.remove(tmp)
    o = sqlite3.connect(tmp); o.execute("PRAGMA journal_mode=OFF"); o.execute("PRAGMA synchronous=OFF")
    o.executescript("CREATE TABLE gd(L INTEGER, b INTEGER, na REAL, va REAL, np REAL, vp REAL, PRIMARY KEY (L, b)) WITHOUT ROWID; CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT);")
    nrow = 0
    for L, (na, va, np_, vp) in enumerate(lv):
        nz = np.flatnonzero((na > 0) | (np_ > 0))
        o.executemany("INSERT INTO gd VALUES (?,?,?,?,?,?)", zip([L] * len(nz), nz.tolist(), np.round(na[nz], 4).tolist(), np.round(va[nz], 4).tolist(), np.round(np_[nz], 4).tolist(), np.round(vp[nz], 4).tolist()))
        nrow += len(nz)
    meta = {"format": "1", "W0": str(int(W0)), "nlev": str(nlev), "B": str(int(B)), "minanch": str(minanch), "n_genes": str(ng),
            "n_haps_a": str(int(hasA.sum())), "n_haps_p": str(int(hasP.sum())), "ref_hid": str(ref_hid),
            "genes_size": str(os.stat(genes).st_size), "trav_size": str(os.stat(trav).st_size), "built": time.strftime("%Y-%m-%d %H:%M")}
    o.executemany("INSERT INTO meta VALUES (?,?)", meta.items()); o.commit(); o.close()
    os.replace(tmp, out)
    log(f"→ {out}（{nrow:,} 行、{os.stat(out).st_size / 1e6:.1f} MB、{time.time() - t0:.1f} s）")
    return meta


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("genes"); ap.add_argument("trav"); ap.add_argument("out")
    ap.add_argument("--minanch", type=int, default=50); ap.add_argument("--w0", type=float, default=0, help="段 0 の区間幅（bp）。0＝.linlod と同じ決め方")
    a = ap.parse_args(); T = time.time()
    build(a.genes, a.trav, a.out, a.minanch, a.w0, log=lambda m: print(f"[{time.time() - T:7.1f}s] {m}", flush=True))
