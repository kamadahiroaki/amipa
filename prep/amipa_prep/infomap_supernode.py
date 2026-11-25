#!/usr/bin/env python3
"""infomap_supernode.py — 「先に バブルを畳んで数万スーパーノードにしてから Infomap」版。

Phase B の layer0 unit(=top-level flubble を1個に畳んだタイル + 背骨ノード群; PGGB で ~86,062,
chrY で ~260) を頂点とし、GFA エッジが別 unit を跨ぐ本数を重みとする商グラフ(quotient graph)を
作って、Infomap 入力(重み付きリンクリスト)に書き出す。

狙い: Infomap をかける対象を 3.76M ノード(フルグラフ, two-level で 7.8GB) → ~8.6万ノードに縮約し、
メモリ問題を回避しつつ「layer0 の"上"にもう一段の粗視化(=layer0 表示数の cap)」を Infomap で得る。
ExpandModel のノード分割(claim=内部 / boundary_owner=境界 / pure_backbone=背骨・leak内部)は
互いに素なので、各 original node を一意に layer0 supernode へ写せる。

用法:
  infomap_supernode.py --gfa X.compact.gfa --pvst A.pvst [B.pvst ...] --out edges.txt
  → edges.txt(sa sb weight) と <out>.map(node -> super) を書き、統計を表示。
  そのあと: infomap edges.txt outdir --flow-model undirected --seed 1 -N1 --tree
"""
import argparse
import json
import os
import re
import sys
import time
from collections import defaultdict

import numpy as np

# ★絶対パスを埋めない（コンテナや他人のマシンで壊れる。ホームが bind される環境では
#   「たまたま動く」ぶん厄介＝**ホスト側のコードを黙って読む**）。リポ相対で解決する。
sys.path.insert(0, os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "scripts"))
from balanced_expand import ExpandModel, log


def build_super_map(M):
    """各 original node -> layer0 supernode index。layer0 = group_consecutive(base_units)。
    返り値: super_of（int32 の配列。ノード id → 層 0 の番号、無い = -1）, nsuper, l0（Layer0。j 番目は以前と同じタプル）。
    以前は node -> super の辞書だった（全ゲノムで数十 GB）。値は同じ。"""
    l0 = M.layer0()
    nsuper = len(l0)
    uj = l0.unit_super()
    isf = l0.kind == 1
    sup_flub = np.full(M.F, -1, np.int64)
    sup_flub[l0.val[isf]] = uj[isf]
    super_of = np.full(M.nid, -1, np.int32 if nsuper < 2 ** 31 else np.int64)
    co = M.claim_order
    s_c = sup_flub[M.top[M.claim[co]]]
    s_b = sup_flub[M.top[M.bo_fi]]
    if (s_c < 0).any() or (s_b < 0).any():
        raise KeyError("層 0 に無いバブルに割り当てられたノードがある")
    super_of[co] = s_c
    super_of[M.bo_nodes] = s_b
    isn = ~isf
    super_of[l0.val[isn]] = uj[isn]
    return super_of, nsuper, l0


def build_quotient_arr(la, lb, super_of, nsuper):
    """build_quotient の配列版（L 行の端点の配列と super の配列から）。w の挿入順は以前と同じ（L 行で初めて現れた順）。"""
    sa = super_of[la].astype(np.int64); sb = super_of[lb].astype(np.int64)
    miss = (sa < 0) | (sb < 0)
    same = ~miss & (sa == sb)
    keep = ~miss & ~same
    lo = np.minimum(sa[keep], sb[keep]); hi = np.maximum(sa[keep], sb[keep])
    del sa, sb
    key = lo * nsuper + hi
    del lo, hi
    uk, first, cnt = np.unique(key, return_index=True, return_counts=True)
    o = np.argsort(first, kind="stable")
    ns = int(nsuper)
    w = {(k // ns, k % ns): c for k, c in zip(uk[o].tolist(), cnt[o].tolist())}
    return w, int(miss.sum()), int(same.sum())


def _iter_edges(gfa, distill):
    """L 行の (a, b) を file order で yield。distill 指定時は l_a/l_b 配列(dense)を読む。"""
    if distill is not None:
        l_a = np.load(os.path.join(distill, "l_a.npy")).tolist()
        l_b = np.load(os.path.join(distill, "l_b.npy")).tolist()
        for i in range(len(l_a)):
            yield l_a[i], l_b[i]
        return
    with open(gfa) as f:
        for line in f:
            if line[0] != "L":
                continue
            p = line.split("\t")
            yield int(p[1]), int(p[3])


def build_quotient(gfa, super_of, distill=None):
    """L 行を1回走査し、別 super を跨ぐエッジ本数を重みに商グラフを作る。
    distill 指定時は l_a/l_b 配列(dense, file order)を代わりに読む(出力は GFA 版と同一)。"""
    w = defaultdict(int)
    miss = 0
    n_self = 0
    for a, b in _iter_edges(gfa, distill):
        sa = super_of.get(a)
        sb = super_of.get(b)
        if sa is None or sb is None:
            miss += 1
            continue
        if sa == sb:
            n_self += 1
            continue
        key = (sa, sb) if sa < sb else (sb, sa)
        w[key] += 1
    return w, miss, n_self


def pansn_hapkey(name):
    """PanSN 命名から「相異ハプロタイプ」キーを頑健に決める。

    - `sample#hap#contig[...]` (3フィールド以上かつ第2が整数) → `sample#hap`
      (正しく書かれた PanSN。二倍体の hap1/hap2 を分離)
    - `sample#contig` (2フィールドで第2が非整数=ハプロ番号欠落の参照など) → `sample`
      (第2をコンティグと判断。断片化した参照サブレンジを1本に束ねる)
    - 単一フィールド → そのまま
    整数ヒューリスティックで `CHM13#chrY[..]`(コンティグ) と `HG002#1`(ハプロ) を弁別する。
    """
    p = name.split("#")
    if len(p) >= 3 and p[1].isdigit():
        return p[0] + "#" + p[1]
    return p[0]


def build_quotient_hap(gfa, super_of, struct_edges, floor=1):
    """P 行を1回走査し、supernode を跨ぐ辺ごとに『相異ハプロタイプ数』を重みにする。

    - キー付けは pansn_hapkey(参照は普通のハプロとして計数=特別扱いなし)。
    - 重みは struct_edges(=build_quotient の辺集合=商グラフのトポロジ) に沿って付与し、
      path が通らない辺は floor(既定1) で下支え(連結性維持)。→ 辺集合・連結成分は不変、値だけ変わる。
    返り値: w(dict edge->相異ハプロ数), npath, n_hap(相異ハプロ総数)。
    """
    edge_haps = defaultdict(set)
    npath = 0
    all_haps = set()
    with open(gfa) as f:
        for line in f:
            if line[0] != "P":
                continue
            parts = line.rstrip("\n").split("\t")
            hk = pansn_hapkey(parts[1])
            all_haps.add(hk)
            npath += 1
            prev = None
            for tok in parts[2].split(","):
                nid = int(tok[:-1])  # 末尾の向き(+/-)を除去
                s = super_of.get(nid)
                if s is None:
                    prev = None
                    continue
                if prev is not None and prev != s:
                    k = (prev, s) if prev < s else (s, prev)
                    edge_haps[k].add(hk)
                prev = s
    w = {k: max(floor, len(edge_haps.get(k, ()))) for k in struct_edges}
    return w, npath, len(all_haps)


def ekey(u, v):
    """生 GFA 辺(無向)の int エンコードキー。(min<<32)|max。node id < 2**32 前提
    (chr22 PGGB 最大 3.76M で十分)。tuple より軽く 5M 辺級の dict でも省メモリ。"""
    return (u << 32) | v if u < v else (v << 32) | u


def build_edge_hapw(gfa):
    """P 行を1回走査し、生 GFA 辺ごとの『相異ハプロタイプ数』を事前計算する(App B 用に保存)。

    App B(_kid_quotient)は バブル発火のたびに直接子間の生辺を数えるので、path を毎回走査すると
    重い。ここで一度だけ計算して dict に保存し、以降は辞書引きだけにする。

    HPRC/MC の P 行は同一 hapkey(sample#hap) のコンティグが連続して並ぶので、edge_lasthap で
    「直近に加算したハプロ」を覚えておけば、断片化コンティグの二重計上を避けて(ほぼ)ハプロタイプ
    単位の distinct 計数になる。辺キーは ekey() の int エンコードで軽量化。
    返り値: dict ekey->相異ハプロ数(covered edge のみ; 未計上辺は lookup 側で floor)。
    """
    edge_w = {}
    edge_last = {}
    hid = {}
    with open(gfa) as f:
        for line in f:
            if line[0] != "P":
                continue
            parts = line.rstrip("\n").split("\t")
            hk = pansn_hapkey(parts[1])
            h = hid.get(hk)
            if h is None:
                h = len(hid)
                hid[hk] = h
            prev = None
            for tok in parts[2].split(","):
                nid = int(tok[:-1])
                if prev is not None and prev != nid:
                    e = (prev << 32) | nid if prev < nid else (nid << 32) | prev
                    if edge_last.get(e) != h:
                        edge_last[e] = h
                        edge_w[e] = edge_w.get(e, 0) + 1
                prev = nid
    del edge_last  # 走査後は不要(edge_w だけ保持)
    return edge_w, len(hid)


def _iter_path_tokens(gfa, distill):
    """P/W 行の (name, token_iterable[int]) を file order で yield。distill 指定時は
    p_names/p_off/p_tok(dense) を読む。token は dense int。

    ★ hap エッジ重み用に **W 行(iswalk==1)も算入**する(実ハプロタイプ)。以前は P 行のみ
    (② の GFA-P-only 名残)だったが、MC など walk 主体のグラフでは実ハプロが数えられず hap 重みが
    縮退する(v2 MC は n_p=0=全 W → 全エッジ floor)。P 行のみ(pggb/chrY, n_w==0)では W が無く挙動不変。

    p_tok は全 mmap(=T*4B の VSZ 予約)せず .npy を open して per-path で seek+read する
    (WG 規模 T~4e10 で p_tok が 150GB+ になり memmap の VSZ 予約が RLIMIT_AS を超過するのを回避;
    p_off は単調・file order 走査ゆえ実質シーケンシャル。読む値は mmap 版と bit 同一)。"""
    if distill is not None:
        import numpy.lib.format as _npf
        names = open(os.path.join(distill, "p_names.txt")).read().split("\n")
        if names and names[-1] == "":
            names = names[:-1]
        p_off = np.load(os.path.join(distill, "p_off.npy"))
        with open(os.path.join(distill, "p_tok.npy"), "rb") as fh:
            ver = _npf.read_magic(fh)
            _shape, _fortran, dtype = _npf._read_array_header(fh, ver)
            data_off = fh.tell()
            isz = dtype.itemsize
            for k in range(len(names)):
                a = int(p_off[k]); b = int(p_off[k + 1])
                fh.seek(data_off + a * isz)
                buf = fh.read((b - a) * isz)
                yield names[k], np.frombuffer(buf, dtype=dtype).tolist()
        return
    with open(gfa) as f:
        for line in f:
            c = line[0]
            if c == "P":
                parts = line.rstrip("\n").split("\t")
                yield parts[1], (int(tok[:-1]) for tok in parts[2].split(","))
            elif c == "W":
                parts = line.rstrip("\n").split("\t")
                yield (f"{parts[1]}#{parts[2]}#{parts[3]}",
                       (int(m) for m in re.findall(r"[<>](\d+)", parts[6])))


def build_quotient_hap_and_edgew(gfa, super_of, struct_edges, floor=1, distill=None):
    """build_quotient_hap と build_edge_hapw の**融合版**: P 行を1回だけ走査し、
    App A(super-edge 相異ハプロ数で再重み) と App B(生edge 相異ハプロ数) を同時計算する。

    2関数を別々に呼ぶと同じ P 行・同じトークン列を2回走査・2回 int 化するため、
    ここで1パスに畳んで GFA 読み+トークン parse を半減する(WG/MC で律速)。
    蓄積先はそれぞれ独立(super 粒度のハプロ集合 / 生edge の last-hap dedup 計数)なので
    **出力は両関数と厳密一致**(w, edge_w, npath, 相異ハプロ数)。

    返り値: (w, npath, n_hap, edge_w, n_hap_B)
      - w        : dict struct-edge -> max(floor, 相異ハプロ数)  [= build_quotient_hap の w]
      - edge_w   : dict ekey(生edge) -> 相異ハプロ数            [= build_edge_hapw の edge_w]
      - n_hap == n_hap_B == 相異 hapkey 総数 (両者は同じ集合を数えるので一致)
    """
    edge_haps = defaultdict(set)  # App A: super-edge -> hapkey 集合
    npath = 0
    all_haps = set()              # App A: 相異 hapkey
    edge_w = {}                   # App B: 生edge ekey -> 計数
    edge_last = {}                # App B: 生edge ekey -> 直近加算 hid
    hid = {}                      # App B: hapkey -> 連番 id
    for pname, toks in _iter_path_tokens(gfa, distill):
        hk = pansn_hapkey(pname)
        all_haps.add(hk)          # App A
        npath += 1
        h = hid.get(hk)           # App B の hap id(P 行出現順で連番)
        if h is None:
            h = len(hid)
            hid[hk] = h
        prev_s = None             # App A: 直前の super
        prev_n = None             # App B: 直前の生 node
        for nid in toks:          # dense int(GFA 版は tok[:-1] の int 化)
            # ---- App B(生edge, last-hap dedup) ----
            if prev_n is not None and prev_n != nid:
                e = (prev_n << 32) | nid if prev_n < nid else (nid << 32) | prev_n
                if edge_last.get(e) != h:
                    edge_last[e] = h
                    edge_w[e] = edge_w.get(e, 0) + 1
            prev_n = nid
            # ---- App A(super-edge, 集合で distinct) ----
            s = super_of.get(nid)
            if s is None:
                prev_s = None
                continue
            if prev_s is not None and prev_s != s:
                k = (prev_s, s) if prev_s < s else (s, prev_s)
                edge_haps[k].add(hk)
            prev_s = s
    w = {k: max(floor, len(edge_haps.get(k, ()))) for k in struct_edges}
    del edge_last  # 走査後は不要
    return w, npath, len(all_haps), edge_w, len(hid)


def _sup_table(super_of, distill):
    """super の表（ノード id → super、無い = -1）と nsup。大きさは max(覆う最大の id, M+1)+1（未知の id は dense で M+1 になりうる）。
    super_of は辞書（以前の形）でも配列（lod-mem、無い = -1）でもよい。値は同じ。"""
    meta = json.load(open(os.path.join(distill, "meta.json")))
    if isinstance(super_of, np.ndarray):
        cov = np.flatnonzero(super_of >= 0)
        kmax = int(cov[-1]) if cov.size else 0
        nsup = int(super_of[cov].max()) + 1 if cov.size else 1
        del cov
        top = max(kmax, int(meta.get("M", meta.get("N", 0))) + 1)
        sup = np.full(top + 1, -1, np.int32 if nsup < 2 ** 31 else np.int64)
        n = min(super_of.size, top + 1)
        sup[:n] = super_of[:n]
        return sup, nsup
    if super_of:
        kmax = max(super_of)
        sk = np.fromiter(super_of.keys(), np.int64, len(super_of))
        sv = np.fromiter(super_of.values(), np.int64, len(super_of))
    else:
        kmax = 0; sk = sv = np.empty(0, np.int64)
    nsup = int(sv.max()) + 1 if sv.size else 1
    top = max(int(kmax), int(meta.get("M", meta.get("N", 0))) + 1)
    sup = np.full(top + 1, -1, np.int32 if nsup < 2 ** 31 else np.int64)
    sup[sk] = sv
    return sup, nsup


def _hapw_np_prep(super_of, distill, lkeys=None):
    """build_quotient_hap_and_edgew_np の前処理（親で 1 回）: パス名・hap 番号・L 行の辺の表・super の配列。"""
    names = open(os.path.join(distill, "p_names.txt")).read().split("\n")
    if names and names[-1] == "":
        names = names[:-1]
    p_off = np.load(os.path.join(distill, "p_off.npy"))
    if lkeys is None:
        la = np.load(os.path.join(distill, "l_a.npy")).astype(np.int64)
        lb = np.load(os.path.join(distill, "l_b.npy")).astype(np.int64)
        keep = la != lb
        lo = np.minimum(la[keep], lb[keep]); hi = np.maximum(la[keep], lb[keep])
        lkeys = np.unique((lo << 32) | hi)
        del la, lb, keep, lo, hi
    sup, nsup = _sup_table(super_of, distill)
    # hap の番号は「パスの順に初めて現れた順」（以前の逐次の hid と同じ）を親で先に決める
    hid = {}; hp = np.empty(len(names), np.int64)
    for k, nm in enumerate(names):
        hk = pansn_hapkey(nm)
        h = hid.get(hk)
        if h is None:
            h = len(hid); hid[hk] = h
        hp[k] = h
    return dict(names=names, p_off=p_off, lkeys=lkeys, sup=sup, nsup=nsup, hp=hp, nhap=len(hid))


def _hapw_np_chunk(P, distill, k0, k1):
    """パス k0..k1-1 を以前と同じ処理で流す。辺ごとの「直前の hap と違えば +1」は区間の中だけで数え、
    区間の頭の hap（first）・終わりの hap（last）と一緒に返す（区間をつなぐ側で以前と同じ数に直す）。"""
    import numpy.lib.format as _npf
    lkeys = P["lkeys"]; hp = P["hp"]; p_off = P["p_off"]; nsup = P["nsup"]
    last_h = np.full(lkeys.size, -1, np.int32)
    first_h = np.full(lkeys.size, -1, np.int32)
    cnt = np.zeros(lkeys.size, np.int32)
    x_first = {}; x_last = {}; x_cnt = {}
    sup = P["sup"]                 # super の表（大きさは max(kmax, 最大の dense id)+1、無い = -1。以前の伸ばしながら作る表と同じ値）
    pairs_k = []; pairs_h = []
    with open(os.path.join(distill, "p_tok.npy"), "rb") as fh:
        ver = _npf.read_magic(fh)
        _shape, _fortran, dtype = _npf._read_array_header(fh, ver)
        data_off = fh.tell(); isz = dtype.itemsize
        for k in range(k0, k1):
            a = int(p_off[k]); b = int(p_off[k + 1])
            fh.seek(data_off + a * isz)
            t = np.frombuffer(fh.read((b - a) * isz), dtype=dtype).astype(np.int64)
            h = int(hp[k])
            if t.size < 2:
                continue
            u = t[:-1]; v = t[1:]
            m = u != v
            if m.any():
                uu = u[m]; vv = v[m]
                e = np.unique((np.minimum(uu, vv) << 32) | np.maximum(uu, vv))
                if lkeys.size:
                    ix = np.searchsorted(lkeys, e)
                    ix[ix >= lkeys.size] = 0
                    f = lkeys[ix] == e
                else:
                    ix = np.zeros(e.size, np.int64); f = np.zeros(e.size, bool)
                sel = ix[f]
                inc = sel[last_h[sel] != h]
                cnt[inc] += 1
                nf = sel[first_h[sel] < 0]
                first_h[nf] = h
                last_h[sel] = h
                if not f.all():
                    for ee in e[~f].tolist():
                        if x_last.get(ee) != h:
                            x_last[ee] = h; x_cnt[ee] = x_cnt.get(ee, 0) + 1
                        x_first.setdefault(ee, h)
            s_ = sup[t].astype(np.int64)
            s0 = s_[:-1]; s1 = s_[1:]
            m = (s0 >= 0) & (s1 >= 0) & (s0 != s1)
            if m.any():
                a0 = s0[m]; a1 = s1[m]
                kk = np.unique(np.minimum(a0, a1) * nsup + np.maximum(a0, a1))
                pairs_k.append(kk); pairs_h.append(np.full(kk.size, h, np.int32))
    touched = np.flatnonzero(first_h >= 0)
    return dict(idx=touched, first=first_h[touched], last=last_h[touched], cnt=cnt[touched],
                x_first=x_first, x_last=x_last, x_cnt=x_cnt,
                pk=np.concatenate(pairs_k) if pairs_k else np.empty(0, np.int64),
                ph=np.concatenate(pairs_h) if pairs_h else np.empty(0, np.int32))


def build_quotient_hap_and_edgew_np(super_of, struct_edges, distill, floor=1, workers=1):
    """build_quotient_hap_and_edgew(distill 版)と同じ結果を、パスごとの numpy 処理で出す(scale, 11-21)。

    以前はトークン 1 個ごとに Python の辞書を引いていた(WG v1 で 1,902 s、v2chr20 で 249 s。
    トークン数に比例するので v2WG では約 5 h)。ここではパスを 1 本ずつ配列で読み、
      - App B: 隣り合うトークンの生辺 ekey をパスの中で一意にし、L 行の辺の表(並べた ekey)で番地に直して
        「直前に数えた hap と違えば +1」を配列で行う。パスの中では hap が一定なので、トークンの順の
        1 個ずつの更新と結果は同じ(パスの順は file order のまま)。L 行に無い辺は辞書で同じ規則。
      - App A: 隣り合う 2 トークンの super がどちらも有り、違うときの (min, max) を、パスの中で一意にして
        (辺, hap) の組として貯め、最後に組の数を数える(以前の set への add と同じ)。
    返り値は以前と同じ (w, npath, n_hap, edge_w, n_hap)。w は struct_edges を同じ順に回して作る
    (下流の隣接リストの順が変わらないように)。edge_w の挿入順は以前と違うが、使う側は .get だけ。

    v2-speed: workers>1 ならパスを連続した区間に分け、fork の子で流す。区間ごとの (first, last, cnt) を
    パスの順につなぐ（cnt += 区間の cnt − [それまでの last == 区間の first]）ので、App B の数は逐次と同じ。
    App A は (辺, hap) の集合なので区間の順に依らない。子は numpy の配列だけを読む（gc.freeze で
    親の Python のオブジェクトに触らない＝fork の写しが増えない）。"""
    w, npath, nhap, lkeys, cnt, x_cnt = build_quotient_hap_np_arrays(
        super_of, struct_edges, distill, floor=floor, workers=workers)
    nz = np.flatnonzero(cnt)
    edge_w = dict(zip(lkeys[nz].tolist(), cnt[nz].tolist()))
    # 以前は L 行に無い辺の数も同じ辞書に入れていた（数は以前の逐次と同じ。挿入順は辞書を引く側に効かない）
    edge_w.update(x_cnt)
    return w, npath, nhap, edge_w, nhap


def build_quotient_hap_np_arrays(super_of, struct_edges, distill, floor=1, workers=1, lkeys=None):
    """build_quotient_hap_and_edgew_np の本体。App B の辺の重みを辞書にせず配列で返す（lod-mem）。
    返り値 (w, npath, n_hap, lkeys, cnt, x_cnt):
      lkeys : 自己ループを除く L 行の辺のキー（並べて一意）。lkeys を渡せばそれを使う
      cnt   : lkeys の各辺の相異ハプロ数（int32、0 = パスが通らない）
      x_cnt : L 行に無い辺の数（辞書。App B は L 行の辺しか引かないので lod では使わない）
    super_of は配列（ノード id → super、無い = -1）でも辞書でもよい。"""
    P = _hapw_np_prep(super_of, distill, lkeys=lkeys)
    names = P["names"]; p_off = P["p_off"]; lkeys = P["lkeys"]; nsup = P["nsup"]
    npath = len(names)
    W = max(1, min(int(workers), npath or 1))
    # 区間: トークン数でほぼ等分（パスの順は保つ）
    if W > 1:
        tot = int(p_off[-1]) if npath else 0
        cuts = [0] + [int(np.searchsorted(p_off, tot * i // W, side="left")) for i in range(1, W)] + [npath]
        cuts = sorted(set(min(max(c, 0), npath) for c in cuts))
    else:
        cuts = [0, npath]
    ranges = [(cuts[i], cuts[i + 1]) for i in range(len(cuts) - 1) if cuts[i + 1] > cuts[i]]
    if len(ranges) <= 1:
        parts = [_hapw_np_chunk(P, distill, 0, npath)]
    else:
        parts = _hapw_fork(P, distill, ranges)
    # 区間をパスの順につなぐ
    cnt = np.zeros(lkeys.size, np.int32)
    glast = np.full(lkeys.size, -1, np.int32)
    x_cnt = {}; x_glast = {}
    pk = []; ph = []
    for r in parts:
        ix = r["idx"]
        cnt[ix] += r["cnt"] - (glast[ix] == r["first"]).astype(np.int32)
        glast[ix] = r["last"]
        for ee, c in r["x_cnt"].items():
            x_cnt[ee] = x_cnt.get(ee, 0) + c - (1 if x_glast.get(ee) == r["x_first"][ee] else 0)
            x_glast[ee] = r["x_last"][ee]
        pk.append(r["pk"]); ph.append(r["ph"])
    cntA = {}
    K = np.concatenate(pk) if pk else np.empty(0, np.int64)
    if K.size:
        H = np.concatenate(ph)
        o = np.lexsort((H, K)); K = K[o]; H = H[o]
        newpair = np.ones(K.size, bool)
        newpair[1:] = (K[1:] != K[:-1]) | (H[1:] != H[:-1])
        K = K[newpair]
        uk, uc = np.unique(K, return_counts=True)
        cntA = {(int(q) // nsup, int(q) % nsup): int(c) for q, c in zip(uk.tolist(), uc.tolist())}
    w = {k: max(floor, cntA.get(k, 0)) for k in struct_edges}
    return w, npath, P["nhap"], lkeys, cnt, x_cnt


def _hapw_worker(spec_path):
    """spawn の子: 区間のパスを流して結果を pickle に書く。親の配列は npy から読む（fork しない）。"""
    import pickle
    with open(spec_path, "rb") as f:
        sp = pickle.load(f)
    P = {k: (np.load(v) if isinstance(v, str) and v.endswith(".npy") else v) for k, v in sp["P"].items()}
    r = _hapw_np_chunk(P, sp["distill"], sp["k0"], sp["k1"])
    r["mem"] = _proc_mem_gb()
    with open(sp["out"], "wb") as f:
        pickle.dump(r, f, protocol=4)


def _hapw_fork(P, distill, ranges):
    """区間ごとに spawn の子で _hapw_np_chunk を走らせ、結果を区間の順に返す。
    ★fork しない: AGE はジョブの全プロセスの仮想メモリを足すので、全ゲノムで約 200 GB の lod の親を fork すると
    子の本数だけ数えられて殺される（memtest、job 133344932）。子は npy（L 行の辺の表・super の表・hap の番号）だけを読む。"""
    import multiprocessing as mp, pickle, tempfile, shutil as _sh
    tmpd = tempfile.mkdtemp(prefix="hapw.", dir=os.environ.get("TMPDIR") or None)
    Pf = {}
    for k in ("p_off", "lkeys", "sup", "hp"):
        fp = os.path.join(tmpd, f"{k}.npy"); np.save(fp, P[k]); Pf[k] = fp
    Pf["nsup"] = P["nsup"]
    ctx = mp.get_context("spawn")
    procs = []
    for i, (k0, k1) in enumerate(ranges):
        spec = dict(P=Pf, distill=distill, k0=k0, k1=k1, out=os.path.join(tmpd, f"{i:03d}.pkl"))
        sp_ = os.path.join(tmpd, f"spec{i:03d}.pkl")
        with open(sp_, "wb") as f:
            pickle.dump(spec, f, protocol=4)
        pr = ctx.Process(target=_hapw_worker, args=(sp_,)); pr.start(); procs.append(pr)
    for pr in procs:
        pr.join()
    bad = [pr.exitcode for pr in procs if pr.exitcode != 0]
    if bad:
        _sh.rmtree(tmpd, ignore_errors=True)
        raise RuntimeError(f"hap 重みの子が失敗（exit {bad}）")
    def gen():                                   # 1 つずつ読んでつなぐ側へ渡す（全部の結果を同時に持たない）
        mm = []
        try:
            for i in range(len(ranges)):
                with open(os.path.join(tmpd, f"{i:03d}.pkl"), "rb") as fi:
                    r = pickle.load(fi)
                mm.append(r.pop("mem"))
                yield r
        finally:
            _sh.rmtree(tmpd, ignore_errors=True)
        log(f"hap 重み: {len(ranges)} 本の子（spawn。GB、最大の子 / 合計）: 最大 RSS {max(m['hwm'] for m in mm):.1f} / "
            f"{sum(m['hwm'] for m in mm):.1f}、仮想の最大 {max(m['vmpeak'] for m in mm):.1f} / {sum(m['vmpeak'] for m in mm):.1f}")
    return gen()


def _proc_mem_gb():
    out = {"hwm": 0.0, "vmpeak": 0.0, "pdirty": 0.0}
    try:
        for ln in open("/proc/self/status"):
            if ln.startswith("VmHWM:"):
                out["hwm"] = int(ln.split()[1]) / 1048576
            elif ln.startswith("VmPeak:"):
                out["vmpeak"] = int(ln.split()[1]) / 1048576
        for ln in open("/proc/self/smaps_rollup"):
            if ln.startswith("Private_Dirty:"):
                out["pdirty"] = int(ln.split()[1]) / 1048576
    except OSError:
        pass
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gfa", required=True)
    ap.add_argument("--pvst", nargs="+", required=True)
    ap.add_argument("--nsplit", type=int, default=6)
    ap.add_argument("--out", required=True, help="商グラフの重み付きリンクリスト出力先")
    args = ap.parse_args()

    t0 = time.time()
    M = ExpandModel(args.gfa, args.pvst, nsplit=args.nsplit)

    log("build super map (node -> layer0 unit)")
    sup_arr, nsuper, l0 = build_super_map(M)
    cov = np.flatnonzero(sup_arr >= 0)
    super_of = dict(zip(cov.tolist(), sup_arr[cov].tolist()))
    del sup_arr, cov
    log(f"supernodes(layer0 units) = {nsuper}  covered nodes = {len(super_of)} / N={M.N}")

    # supernode サイズ(内部 original node 数)分布
    size = np.zeros(nsuper, np.int64)
    for nd, j in super_of.items():
        size[j] += 1
    nz = size[size > 0]
    log(f"super size: min={nz.min()} median={int(np.median(nz))} "
        f"mean={nz.mean():.1f} max={nz.max()} singleton(size1)={int((size==1).sum())}")

    log("build quotient graph from GFA edges")
    w, miss, n_self = build_quotient(args.gfa, super_of)
    log(f"quotient edges = {len(w)}  (self-edges skipped={n_self}, unmapped-endpoint edges={miss})")

    deg = defaultdict(int)
    for (a, b), c in w.items():
        deg[a] += 1
        deg[b] += 1
    degv = np.array([deg.get(j, 0) for j in range(nsuper)])
    log(f"quotient degree: min={degv.min()} median={int(np.median(degv))} "
        f"mean={degv.mean():.1f} max={degv.max()} isolated(deg0)={int((degv==0).sum())}")

    with open(args.out, "w") as o:
        for (a, b), c in w.items():
            o.write(f"{a} {b} {c}\n")
    log(f"wrote {args.out}  ({len(w)} weighted links)")

    mp = args.out + ".map"
    with open(mp, "w") as o:
        for nd in sorted(super_of):
            o.write(f"{nd} {super_of[nd]}\n")
    log(f"wrote {mp}  (node->super, {len(super_of)} lines)")

    print(f"RESULT supernodes={nsuper} quotient_edges={len(w)} "
          f"maxdeg={int(degv.max())} covered={len(super_of)}/{M.N} "
          f"({time.time()-t0:.1f}s)")


if __name__ == "__main__":
    main()
