#!/usr/bin/env python3
"""ノードごとの「ハプロタイプの間のコピー数のばらつき」を、グラフのタイル（<db>.tiled）と同じ並びのサイドカー <db>.tiledcn に書く（2026-12-14）。

グラフ画面の Copy number ▸ Variation（パスを選ばずに、全ハプロタイプでのコピー数のばらつきでノードを塗る）の材料。

材料（どれも既存のもの。パスのトークン p_tok は読まない）:
  - 葉（最深層のノード）を通るハプロタイプの数 hb … <db>.ncov（cov_format=hapcov1）
  - 葉ごと・ハプロタイプごとのコピー数（2 以上だけ）… 本体の node_hap_mult（同じハプロタイプの全コンティグを合算。除外・冗長コンティグも含む）
  - 葉の長さ … <db>.distill の s_bp・s_id・id_map
  - 層の親子 … <db>.ncol（layer_index・node_name・parent_name）

葉 v での数え方:
  1. 対象のハプロタイプ E(v) = v を含む最も小さい祖先で長さ（配下の葉の bp の和）が --ctx-bp（既定 1 Mb）以上のものを通るハプロタイプの数。
     その祖先を通らないハプロタイプ（そこに配列が無い株。性染色体・組み立ての穴）は数えない
  2. コピー数の分布: ×0 = E − hb(v)、×1 = hb(v) − (2 以上の数)、×c = node_hap_mult で c のハプロタイプの数
  3. 最頻値 m(v) を決め、増 f_g(v) = (コピー数 > m の数) / E、減 f_l(v) = (コピー数 < m の数) / E
  4. 長さで重みを付けた量 V_g = bp(v)·f_g、V_l = bp(v)·f_l（そのハプロタイプが平均して何 bp 多い・少ないか。1 bp の SNP の
     アレルは 1 bp しか効かないので、長い領域の有無と反復の回数の違いだけが大きく残る）
上の層のノード S: V_g(S)・V_l(S)・B(S) は配下の葉の和。密度 d_g = V_g/B、d_l = V_l/B。
画面で塗る値（g・l）:
  - 自分または子孫に長さ --min-bp（既定 5 kb）以上のノードがあれば、その中の密度の最大（引いた表示でも小さな CNV が埋もれない）
  - 無ければ（短い葉など）、長さ --min-bp 以上の最も近い祖先の密度（周りの領域の値）
代表の葉: 配下で bp·(f_g+f_l) が最大の葉。ホバーにその葉のコピー数の分布を出す。

出力 <db>.tiledcn:
  cn(layer, mkey, id, g, l, v, h) WITHOUT ROWID … nodes_t・nodes_big と同じ鍵（nodes_big は mkey = -1）。
    g・l = 塗る値（増・減の密度、千分率の整数 0..1000）、v = 自分の V_g+V_l（bp、整数）、
    h = 代表の葉 "n<id>|E|m|×0,×1,×2,×3,×4以上|最大"。
    g・l がどちらも --store-min（既定 10‰）未満の行は書かない（閲覧側は「ばらつき無し」として塗る）
  meta … format、tiled_size（.tiled の大きさ。合わなければ閲覧側は使わない）、n_hap、min_bp、ctx_bp、store_min、行の数など

使い方: cn_var.py <db> [--out <db>.tiledcn] [--min-bp 5000] [--ctx-bp 1000000] [--store-min 10]
"""
from __future__ import annotations

import argparse
import json
import os
import sqlite3
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ncol as ncolmod   # noqa: E402

FORMAT = "1"
SH = 1 << 40
MIN_BP = 5000
CTX_BP = 1_000_000
STORE_MIN = 10   # 千分率
PEAK_DEPTH = 2   # 子孫の最大を見る深さ（層の数）


def _log_default(m):
    print(f"[cnvar] {m}", file=sys.stderr, flush=True)


def _ro(p):
    return sqlite3.connect(f"file:{p}?mode=ro", uri=True)


def leaf_bp(distill: str, leaf_ids: np.ndarray, log) -> np.ndarray | None:
    """葉の名前の番号（GFA の id）→ bp。distill の s_bp はファイルの順なので s_id（dense、1 始まり）で並べ直す。
    dense → GFA の id は id_map（dense − 1 の位置）。dense_identity なら同じ"""
    try:
        meta = json.load(open(os.path.join(distill, "meta.json")))
        sid = np.load(os.path.join(distill, "s_id.npy")); sbp = np.load(os.path.join(distill, "s_bp.npy"))
        N = int(meta.get("N", sid.max()))
        bp = np.zeros(N + 1, np.int64); bp[sid] = sbp; del sid, sbp
        if meta.get("dense_identity"):
            dense = leaf_ids
        else:
            im = np.load(os.path.join(distill, "id_map.npy")).astype(np.int64)
            o = np.argsort(im, kind="stable"); ims = im[o]
            p = np.minimum(np.searchsorted(ims, leaf_ids), len(ims) - 1)
            ok = ims[p] == leaf_ids
            if not ok.all():
                log(f"distill: 葉 {int((~ok).sum()):,} 個が id_map に無い（distill が本体と合わない）"); return None
            dense = o[p] + 1; del im, o, ims
        if dense.max() > N:
            log("distill: dense の番号が N を超える"); return None
        return bp[dense]
    except (OSError, ValueError, KeyError) as e:
        log(f"distill を読めない（{e}）"); return None


def leaf_bp_from_db(db: str, lo: int, hi: int) -> np.ndarray:
    """予備: 本体の nodes.size を rowid の範囲で順に読む"""
    con = _ro(db); out = np.zeros(hi - lo + 1, np.int64)
    cur = con.execute("SELECT rowid, size FROM nodes WHERE rowid BETWEEN ? AND ?", (lo, hi))
    while True:
        rs = cur.fetchmany(1_000_000)
        if not rs: break
        a = np.array(rs, np.float64); out[a[:, 0].astype(np.int64) - lo] = np.rint(a[:, 1]).astype(np.int64)
    con.close(); return out


def read_hb(ncov: str, lo: int, hi: int) -> np.ndarray:
    """<db>.ncov の hb（行 lo..hi）。無い行は 0"""
    con = _ro(ncov); out = np.zeros(hi - lo + 1, np.int32)
    cur = con.execute("SELECT node_rowid, hb FROM ncov WHERE node_rowid BETWEEN ? AND ?", (lo, hi))
    while True:
        rs = cur.fetchmany(2_000_000)
        if not rs: break
        a = np.array(rs, np.int64); out[a[:, 0] - lo] = a[:, 1]
    con.close(); return out


def hb_at(ncov: str, rowids: np.ndarray) -> np.ndarray:
    con = _ro(ncov); out = np.zeros(len(rowids), np.int32)
    for k, r in enumerate(rowids.tolist()):
        v = con.execute("SELECT hb FROM ncov WHERE node_rowid = ?", (int(r),)).fetchone()
        out[k] = v[0] if v else 0
    con.close(); return out


def decode_mult(blobs: list, H: int):
    """node_hap_mult の blob（[u32 個数(|幅<<24)][id × 幅][u8 cn × 個数]）の列 → (行の番号, cn) の対。幅は長さから決める"""
    lens = np.fromiter((len(b) for b in blobs), np.int64, len(blobs))
    buf = np.frombuffer(b"".join(blobs), np.uint8)
    off = np.concatenate(([0], np.cumsum(lens)[:-1]))
    h = (buf[off].astype(np.int64) | (buf[off + 1].astype(np.int64) << 8) | (buf[off + 2].astype(np.int64) << 16) | (buf[off + 3].astype(np.int64) << 24))
    n = h & 0xFFFFFF
    n_alt = h   # 古い形（幅の印が無い u32 の個数）
    ok = (n > 0) & ((lens - 4) % np.maximum(n, 1) == 0)
    n = np.where(ok, n, n_alt)
    w = np.where(n > 0, (lens - 4) // np.maximum(n, 1) - 1, 0)
    if not np.isin(w[n > 0], (1, 2, 4)).all():
        raise ValueError("node_hap_mult の blob の形が分からない")
    vstart = off + 4 + n * w
    row = np.repeat(np.arange(len(blobs)), n)
    pos = np.repeat(vstart - np.concatenate(([0], np.cumsum(n)[:-1])), n) + np.arange(int(n.sum()))
    return row, buf[pos].astype(np.int64), n


def write_skipped(out: str, tiled: str, reason: str) -> dict:
    """コピー数を持たない DB: 空の cn と meta.skipped を書く（閲覧側は Color by variation を出さない）"""
    tmp = out + ".tmp"
    if os.path.exists(tmp): os.remove(tmp)
    o = sqlite3.connect(tmp)
    o.execute("CREATE TABLE cn(layer INT, mkey INT, id INT, g INT, l INT, v INT, h TEXT, PRIMARY KEY(layer, mkey, id)) WITHOUT ROWID")
    o.execute("CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT)")
    o.executemany("INSERT INTO meta VALUES (?,?)", [("format", FORMAT), ("tiled_size", str(os.stat(tiled).st_size)), ("rows", "0"),
                                                    ("skipped", reason), ("built", time.strftime("%Y-%m-%d %H:%M"))])
    o.commit(); o.close(); os.replace(tmp, out)
    return {"out": out, "rows": 0, "skipped": reason}


class Skip(Exception):
    pass


def build(db: str, out: str | None = None, min_bp: int = MIN_BP, ctx_bp: int = CTX_BP, store_min: int = STORE_MIN, log=None, cache: str | None = None, peak_depth: int = PEAK_DEPTH) -> dict:
    log = log or _log_default
    out = out or db + ".tiledcn"; tiled = db + ".tiled"
    if not os.path.exists(tiled): raise FileNotFoundError(f"{tiled} が無い（amipa prep add-tiled）")
    try:
        return _build(db, out, min_bp, ctx_bp, store_min, log, cache, peak_depth)
    except Skip as e:
        log(f"コピー数のばらつきは作らない: {e}（空のサイドカーを書く）")
        return write_skipped(out, tiled, str(e))


def _build(db: str, out: str | None = None, min_bp: int = MIN_BP, ctx_bp: int = CTX_BP, store_min: int = STORE_MIN, log=None, cache: str | None = None, peak_depth: int = PEAK_DEPTH) -> dict:
    t0 = time.time()
    out = out or db + ".tiledcn"
    tiled = db + ".tiled"; ncov = db + ".ncov"; distill = db + ".distill"
    if not os.path.exists(tiled): raise FileNotFoundError(f"{tiled} が無い（amipa prep add-tiled）")
    con = _ro(db)
    dbm = dict(con.execute("SELECT key, value FROM db_meta").fetchall()) if con.execute("SELECT 1 FROM sqlite_master WHERE name='db_meta'").fetchone() else {}
    if not con.execute("SELECT 1 FROM sqlite_master WHERE name='node_hap_mult'").fetchone():
        raise Skip("node_hap_mult が無い（コピー数を持たない DB）")
    min_cn = int(dbm.get("hap_mult_min_cn") or 1)
    has_ncov = os.path.exists(ncov)
    if min_cn >= 2 and not has_ncov:
        raise Skip("node_hap_mult が 2 以上だけの形で、通るハプロタイプの数（<db>.ncov）が無い")
    if has_ncov:
        H = int(dict(_ro(ncov).execute("SELECT key, value FROM meta").fetchall()).get("n_hap") or 0)
    else:
        H = 0; last = None
        for s, hp in con.execute("SELECT sample, haplotype FROM contig_dict ORDER BY contig_id"):
            if (s, hp) != last: H += 1; last = (s, hp)
    if H <= 0: raise Skip("ハプロタイプが無い（パスの無いグラフ）")
    log(f"ハプロタイプ {H}、node_hap_mult の下限 {min_cn}、ncov {'あり' if has_ncov else '無し'}")

    # ── 層と親子（ncol） ──
    nc = ncolmod.open_for(db, con, ["layer_index", "node_name", "parent_name"], log=log)
    if nc is None:   # 古い DB（emit が ncol を書く前）: 本体を 1 回順に読んで作る
        log("<db>.ncol が無いか本体と合わないので作る"); ncolmod.build_from_db(db, log=log)
        nc = ncolmod.open_for(db, con, ["layer_index", "node_name", "parent_name"], log=log)
        if nc is None: raise ValueError("<db>.ncol を作れない")
    layers = [tuple(x) for x in nc.hdr["layers"]]   # (L, 最初の rowid, 行の数)
    NR = nc.n; ML = max(L for L, _, _ in layers)
    first = {L: f for L, f, _ in layers}; cnt = {L: c for L, _, c in layers}
    name = nc.get("node_name"); par = nc.get("parent_name")
    log(f"行 {NR:,}、層 0..{ML}、葉 {cnt[ML]:,}（{time.time() - t0:.1f}s）")
    # 子（層 L+1）→ 親（層 L）の層内の番号
    pidx = {}
    for L in range(ML):
        a = first[L] - 1; c = cnt[L]; codes = name[a:a + c]
        o = np.argsort(codes, kind="stable"); sc = codes[o]
        b = first[L + 1] - 1; pc = par[b:b + cnt[L + 1]]
        p = np.minimum(np.searchsorted(sc, pc), c - 1)
        if not (sc[p] == pc).all():
            raise ValueError(f"層 {L + 1} の親が層 {L} に無い行がある")
        pidx[L + 1] = o[p].astype(np.int64); del o, sc, codes, pc, p
    leaf_first = first[ML]; NL = cnt[ML]
    leaf_ids = name[leaf_first - 1:leaf_first - 1 + NL] & (SH - 1)
    if ((name[leaf_first - 1:leaf_first - 1 + NL] >> 40) != 0).any():
        raise ValueError("最深層に葉（n<番号>）でないノードがある")
    del name, par
    log(f"親子の対応（{time.time() - t0:.1f}s）")

    CK = ("b", "hb", "E", "nm", "c2", "c3", "c4", "cmax", "m2c", "m2n", "pu", "pc", "pk")
    if cache and os.path.exists(cache) and int(np.load(cache)["ctx_bp"]) == ctx_bp and int(np.load(cache)["NL"]) == NL:
        z = np.load(cache); b, hb, E, nm, c2, c3, c4, cmax, m2c, m2n, pu, pc, pk = (z[k] for k in CK)
        pairs = [(pu, pc, pk)] if len(pu) else []
        B = {ML: b}
        for L in range(ML - 1, -1, -1):
            B[L] = np.bincount(pidx[L + 1], weights=B[L + 1], minlength=cnt[L])
        log(f"葉の値を {cache} から（{time.time() - t0:.1f}s）")
    else:
        # ── 葉の長さ ──
        b = leaf_bp(distill, leaf_ids, log) if os.path.isdir(distill) else None
        if b is None:
            log("葉の長さを本体の nodes.size から読む"); b = leaf_bp_from_db(db, leaf_first, leaf_first + NL - 1)
        b = b.astype(np.float64)
        log(f"葉の長さ 計 {b.sum() / 1e6:,.1f} Mb（{time.time() - t0:.1f}s）")

        # ── 配下の長さ B（下から）と、--ctx-bp 以上の最も近い祖先（上から） ──
        B = {ML: b}
        for L in range(ML - 1, -1, -1):
            B[L] = np.bincount(pidx[L + 1], weights=B[L + 1], minlength=cnt[L])
        ctx = {0: np.arange(cnt[0], dtype=np.int64) + first[0]}   # 行の rowid
        for L in range(1, ML + 1):
            own = np.arange(cnt[L], dtype=np.int64) + first[L]
            ctx[L] = np.where(B[L] >= ctx_bp, own, ctx[L - 1][pidx[L]])
            del ctx[L - 1]
        leaf_ctx = ctx.pop(ML)
        # ── 通るハプロタイプの数 ──
        if has_ncov:
            hb = read_hb(ncov, leaf_first, leaf_first + NL - 1)
            uc, inv = np.unique(leaf_ctx, return_inverse=True)
            hc = np.empty(len(uc), np.int32)
            isleaf = uc >= leaf_first
            hc[isleaf] = hb[uc[isleaf] - leaf_first]
            hc[~isleaf] = hb_at(ncov, uc[~isleaf])
            E = hc[inv].astype(np.int32); nctx = int((~isleaf).sum()); del inv, uc, hc
            log(f"通るハプロタイプの数（葉 {NL:,}、祖先 {nctx:,}、{time.time() - t0:.1f}s）")
        else:
            hb = None; E = np.full(NL, H, np.int32)
        del leaf_ctx

        # ── コピー数（2 以上）: node_hap_mult を葉の rowid の範囲で順に ──
        c2 = np.zeros(NL, np.int32); c3 = np.zeros(NL, np.int32); c4 = np.zeros(NL, np.int32); cmax = np.ones(NL, np.int16)
        nm = np.zeros(NL, np.int64)                                  # コピー数 2 以上のハプロタイプの数
        m2c = np.zeros(NL, np.int16); m2n = np.zeros(NL, np.int64)  # 2 以上の中で最も多い cn と、その数
        if hb is None: hb = np.zeros(NL, np.int32)                   # 古い形（1 以上を全部持つ）は blob の個数から
        pairs = []                                                   # (葉, cn, 数)。2 以上の対は多くない
        cur = con.execute("SELECT node_rowid, blob FROM node_hap_mult WHERE node_rowid >= ? ORDER BY node_rowid", (leaf_first,))
        nrows = 0; npairs = 0
        while True:
            rs = cur.fetchmany(500_000)
            if not rs: break
            rid = np.fromiter((r[0] for r in rs), np.int64, len(rs)) - leaf_first
            row, cn, n = decode_mult([bytes(r[1]) for r in rs], H); del rs
            li = rid[row]
            if min_cn < 2:
                if not has_ncov: hb[rid] = n
                keep = cn >= 2; li = li[keep]; cn = cn[keep]
            nrows += len(rid); npairs += len(li)
            if not len(li): continue
            np.maximum.at(cmax, li, cn.astype(np.int16))
            key = li * 256 + np.minimum(cn, 255); uk, kc = np.unique(key, return_counts=True)
            ul = uk // 256; uc_ = (uk % 256).astype(np.int16)
            nm += np.bincount(ul, weights=kc, minlength=NL).astype(np.int64)
            for cval, arr in ((2, c2), (3, c3)):
                s_ = uc_ == cval; arr[ul[s_]] += kc[s_].astype(np.int32)
            s_ = uc_ >= 4; c4 += np.bincount(ul[s_], weights=kc[s_], minlength=NL).astype(np.int32)
            o = np.lexsort((-uc_, kc, ul)); last = np.r_[ul[o][1:] != ul[o][:-1], True]   # 葉ごとに数の昇順（同数なら小さい cn を後ろ）→ 最後が最多
            m2c[ul[o][last]] = uc_[o][last]; m2n[ul[o][last]] = kc[o][last]
            pairs.append((ul.astype(np.int64), uc_, kc.astype(np.int64)))
        log(f"node_hap_mult: 葉 {nrows:,} 行、2 以上の (葉, ハプロタイプ) {npairs:,}（{time.time() - t0:.1f}s）")
        con.close()

        if cache:
            pu = np.concatenate([p[0] for p in pairs]) if pairs else np.zeros(0, np.int64)
            pc = np.concatenate([p[1] for p in pairs]) if pairs else np.zeros(0, np.int16)
            pk = np.concatenate([p[2] for p in pairs]) if pairs else np.zeros(0, np.int64)
            np.savez(cache, b=b, hb=hb, E=E, nm=nm, c2=c2, c3=c3, c4=c4, cmax=cmax, m2c=m2c, m2n=m2n, pu=pu, pc=pc, pk=pk, ctx_bp=ctx_bp, NL=NL)
            pairs = [(pu, pc, pk)] if len(pu) else []; log(f"葉の値を {cache} に残した")

    # ── 葉ごとの最頻値と増減 ──
    hb = hb.astype(np.int64); E = np.maximum(E.astype(np.int64), hb)
    n0 = E - hb; n1 = hb - nm
    # 最頻値: ×1 を優先、次に ×0、次に 2 以上の最多
    mode = np.where(n1 >= n0, 1, 0).astype(np.int16); bn = np.maximum(n1, n0)
    up = m2n > bn; mode[up] = m2c[up]; del bn, up
    Ef = np.maximum(E, 1).astype(np.float64)
    gain = (np.where(mode == 0, n1, 0) + np.where(mode <= 1, nm, 0)).astype(np.int64)
    loss = (np.where(mode >= 1, n0, 0) + np.where(mode >= 2, n1, 0)).astype(np.int64)
    if pairs:
        ul = np.concatenate([p[0] for p in pairs]); uc_ = np.concatenate([p[1] for p in pairs]); kc = np.concatenate([p[2] for p in pairs]); del pairs
        m = mode[ul] >= 2
        # 最頻値が 2 以上の葉: 2 以上の cn ごとに、最頻値より大なら増・小なら減（×0・×1 は上で減に入れた）
        g_ = m & (uc_ > mode[ul]); l_ = m & (uc_ < mode[ul])
        gain += np.bincount(ul[g_], weights=kc[g_], minlength=NL).astype(np.int64)
        loss += np.bincount(ul[l_], weights=kc[l_], minlength=NL).astype(np.int64)
        del ul, uc_, kc, m, g_, l_
    fg = gain / Ef; fl = loss / Ef; del gain, loss, Ef
    log(f"葉: 最頻値 ×0 {int((mode == 0).sum()):,}・×1 {int((mode == 1).sum()):,}・×2 以上 {int((mode >= 2).sum()):,}、"
        f"2 以上を持つ葉 {int((nm > 0).sum()):,}、対象 0 の葉 {int((E == 0).sum()):,}（{time.time() - t0:.1f}s）")

    # ── 上の層へ: V の和、密度、代表の葉、子孫の中の密度の最大 ──
    Vg = {ML: b * fg}; Vl = {ML: b * fl}
    sc = b * (fg + fl); rep = {ML: np.arange(NL, dtype=np.int64)}; best_sc = {ML: sc}
    for L in range(ML - 1, -1, -1):
        p = pidx[L + 1]
        Vg[L] = np.bincount(p, weights=Vg[L + 1], minlength=cnt[L]); Vl[L] = np.bincount(p, weights=Vl[L + 1], minlength=cnt[L])
        o = np.lexsort((best_sc[L + 1], p)); last = np.r_[p[o][1:] != p[o][:-1], True]
        bs = np.zeros(cnt[L]); rp = np.zeros(cnt[L], np.int64)
        bs[p[o][last]] = best_sc[L + 1][o][last]; rp[p[o][last]] = rep[L + 1][o][last]
        best_sc[L] = bs; rep[L] = rp
    def dens(V, Bv):
        return np.where(Bv > 0, V / np.maximum(Bv, 1e-9), 0.0)
    # 子孫の中の密度の最大（長さ min_bp 以上のノードだけ。無ければ -1）。見るのは peak_depth 層下まで
    # （層ごとにノードは約 2 倍に割れるので、2 層＝自分の約 1/4 の大きさまで。深く見るほど引いた表示が小さな変化で塗りつぶされる。
    #   HPRC v2 の層 4 で、塗られる（1% 以上の）ノードが 無制限 46% → 2 層 21%。既知の CNV 座位の順位はほぼ同じ）
    Pg = {}; Pl = {}; prev = None
    for L in range(ML, -1, -1):
        q = B[L] >= min_bp
        og = np.where(q, dens(Vg[L], B[L]), -1.0).astype(np.float32); ol = np.where(q, dens(Vl[L], B[L]), -1.0).astype(np.float32)
        cur = [(og, ol)]
        if prev is not None:
            p = pidx[L + 1]
            for d in range(1, peak_depth + 1):
                cg = np.full(cnt[L], -1.0, np.float32); np.maximum.at(cg, p, prev[min(d - 1, len(prev) - 1)][0])
                cl = np.full(cnt[L], -1.0, np.float32); np.maximum.at(cl, p, prev[min(d - 1, len(prev) - 1)][1])
                cur.append((np.maximum(og, cg), np.maximum(ol, cl)))
        Pg[L] = cur[-1][0].astype(np.float64); Pl[L] = cur[-1][1].astype(np.float64); prev = cur
    del prev, cur
    # 塗る値: 子孫に長いノードが無ければ、長さ min_bp 以上の最も近い祖先の密度
    G = np.zeros(NR, np.int16); Lo = np.zeros(NR, np.int16); Vt = np.zeros(NR, np.int64); R = np.zeros(NR, np.int64)
    Cg = Cl = None
    for L in range(0, ML + 1):
        q = B[L] >= min_bp
        dg = dens(Vg[L], B[L]); dl = dens(Vl[L], B[L])
        if L == 0:
            cg = np.where(q, dg, 0.0); cl = np.where(q, dl, 0.0)
        else:
            cg = np.where(q, dg, Cg[pidx[L]]); cl = np.where(q, dl, Cl[pidx[L]])
        Cg, Cl = cg, cl
        gg = np.where(Pg[L] >= 0, Pg[L], cg); ll = np.where(Pl[L] >= 0, Pl[L], cl)
        a = first[L] - 1; c = cnt[L]
        G[a:a + c] = np.rint(np.clip(gg, 0, 1) * 1000); Lo[a:a + c] = np.rint(np.clip(ll, 0, 1) * 1000)
        Vt[a:a + c] = np.rint(Vg[L] + Vl[L]); R[a:a + c] = rep[L]
    del Vg, Vl, Pg, Pl, B, rep, best_sc, pidx
    nst = int(((G >= store_min) | (Lo >= store_min)).sum())
    log(f"塗る値: 書く行 {nst:,} / {NR:,}（{time.time() - t0:.1f}s）")

    # ── 書き出し: .tiled の nodes_t・nodes_big と同じ鍵の順 ──
    tmp = out + ".tmp"
    if os.path.exists(tmp): os.remove(tmp)
    o = sqlite3.connect(tmp); o.execute("PRAGMA journal_mode=OFF"); o.execute("PRAGMA synchronous=OFF"); o.execute("PRAGMA page_size=4096")
    o.execute("CREATE TABLE cn(layer INT, mkey INT, id INT, g INT, l INT, v INT, h TEXT, PRIMARY KEY(layer, mkey, id)) WITHOUT ROWID")
    # タイルの鍵は .tiled を読まずに求める（.tiled は全ゲノムで 108 GB あり、走査すると 1 時間かかった）:
    #   mkey = 中心のタイルの Morton キー（tile_index.py・tiled_core と同じ式）。nodes_big（半径がタイルの半分を超える行）だけは .tiled から引く
    td = _ro(tiled); gL = json.loads(dict(td.execute("SELECT key, value FROM meta").fetchall())["g_L"])
    big = {}
    for L_, i_ in td.execute("SELECT layer, id FROM nodes_big"): big.setdefault(int(L_), []).append(int(i_))
    td.close()
    X = nc.get("xCoord"); Y = nc.get("yCoord")
    def part1by1(v):
        v = v.astype(np.uint64) & np.uint64(0xffffffff)
        for sh, mk in ((16, 0x0000FFFF0000FFFF), (8, 0x00FF00FF00FF00FF), (4, 0x0F0F0F0F0F0F0F0F), (2, 0x3333333333333333), (1, 0x5555555555555555)):
            v = (v | (v << np.uint64(sh))) & np.uint64(mk)
        return v
    hcache = {}
    def hist(k):
        s = hcache.get(k)
        if s is None:
            n0k = int(n0[k]); n1k = int(n1[k])
            s = f"n{int(leaf_ids[k])}|{int(E[k])}|{int(mode[k])}|{n0k},{n1k},{int(c2[k])},{int(c3[k])},{int(c4[k])}|{int(max(cmax[k], 1 if n1k else 0))}"
            if len(hcache) < 2_000_000: hcache[k] = s
        return s
    n = NR; nw = 0
    for L in range(ML + 1):
        a0 = first[L] - 1; c = cnt[L]
        ix = a0 + np.flatnonzero((G[a0:a0 + c] >= store_min) | (Lo[a0:a0 + c] >= store_min))
        if not len(ix): continue
        g = gL[L]; tw = 1.0 / (1 << g); lim = (1 << g) - 1
        tx = np.clip((X[ix] / tw).astype(np.int64), 0, lim); ty = np.clip((Y[ix] / tw).astype(np.int64), 0, lim)
        mk = (part1by1(tx) | (part1by1(ty) << np.uint64(1))).astype(np.int64)
        if L in big:
            bi = np.array(big[L], np.int64) - 1; mk[np.isin(ix, bi)] = -1
        o_ = np.lexsort((ix, mk)); ix = ix[o_]; mk = mk[o_]
        for s0 in range(0, len(ix), 1_000_000):
            sl = slice(s0, s0 + 1_000_000)
            o.executemany("INSERT INTO cn VALUES (?,?,?,?,?,?,?)",
                          [(L, int(m_), int(i_ + 1), int(x), int(y), int(v_), hist(int(r_)))
                           for m_, i_, x, y, v_, r_ in zip(mk[sl], ix[sl], G[ix[sl]], Lo[ix[sl]], Vt[ix[sl]], R[ix[sl]])])
        nw += len(ix)
        log(f"  層 {L}: {len(ix):,} 行（{time.time() - t0:.1f}s）")
    st = os.stat(tiled)
    meta = {"format": FORMAT, "tiled_size": str(st.st_size), "n_hap": str(H), "min_bp": str(min_bp), "ctx_bp": str(ctx_bp),
            "store_min": str(store_min), "peak_depth": str(peak_depth), "rows": str(nw), "node_rows": str(n), "built": time.strftime("%Y-%m-%d %H:%M"),
            "units": "g,l: permille; v: bp; h: leaf|E|mode|n0,n1,n2,n3,n4+|max"}
    o.execute("CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT)")
    o.executemany("INSERT INTO meta VALUES (?,?)", list(meta.items()))
    o.commit(); o.close(); os.replace(tmp, out)
    res = {"out": out, "rows": nw, "node_rows": n, "bytes": os.path.getsize(out), "secs": round(time.time() - t0, 1)}
    log(f"→ {out}（{nw:,} 行、{res['bytes'] / 1e6:,.1f} MB、{res['secs']} 秒）")
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("db"); ap.add_argument("--out", default=None)
    ap.add_argument("--min-bp", type=int, default=MIN_BP, help=f"塗る値の最小の領域の長さ（既定 {MIN_BP}）")
    ap.add_argument("--ctx-bp", type=int, default=CTX_BP, help=f"対象のハプロタイプを決める祖先の長さ（既定 {CTX_BP}）")
    ap.add_argument("--store-min", type=int, default=STORE_MIN, help=f"書く行の下限（千分率、既定 {STORE_MIN}）")
    ap.add_argument("--peak-depth", type=int, default=PEAK_DEPTH, help=f"子孫の密度の最大を見る深さ（層の数、既定 {PEAK_DEPTH}）")
    ap.add_argument("--cache", default=None, help="葉の値を npz に残す・あれば使う（試行用。--ctx-bp が同じときだけ）")
    a = ap.parse_args()
    r = build(a.db, a.out, a.min_bp, a.ctx_bp, a.store_min, cache=a.cache, peak_depth=a.peak_depth)
    print(json.dumps(r, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
