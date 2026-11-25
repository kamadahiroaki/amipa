#!/usr/bin/env python3
"""balanced_expand.py — 「合理的な階層化を保証する」展開木を構築し最大depthを計測する。

方針(2 つの不変条件):
  (1) 連続flubble(sink==次のsource を共有する兄弟チェーン; 間の素ノードも含む)を擬似入れ子の
      スーパーノードに束ね、展開時は累積子孫ノード数で「約4分割」する(横幅 ~1/4/層)。
      ※真の入れ子(親子)ではなく兄弟チェーンである点に注意。
  (2) flubble F の1回展開で「露出要素の最大子孫ノード数 ≤ D(F)/2」になるよう、閾値 D(F)/2 を
      超える子は同じレイヤ内で複数段まとめて再展開(=単一子テレスコープを一気に開く)。
      → 1展開で最大要素が半減 → 深さ ≤ log2(N) を保証。

本スクリプトは「毎レイヤ全展開」した時の最大depthとレイヤ毎要素数(=上昇ペース)を計測する。
実際の階層決定(選択的展開)は後段(phaseb_layers.py が ExpandModel を import して使う)。

unit 表現: (0,nodeid)=葉ノード / (1,F)=flubble / (2,members_list,D)=連続群。
"""
import argparse
import bisect
import os
import re
import sys
import time
from array import array
from collections import deque

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

OR = {"+": 1, "-": 0}


def log(*a):
    print(f"[{time.strftime('%H:%M:%S')}]", *a, file=sys.stderr, flush=True)


# ---------------------------------------------------------------------------
# グラフ（S/L）は numpy の配列で持つ（lod-mem, 2026-11-25）
#
# 以前はノードごとの Python の辞書・リスト（無向の隣接 nadj、端ごとの隣接 sideadj、ノードの集合）を作っていて、
# 全ゲノムでは lod のメモリの大半を占めていた（v1 で約 107 GB、v2 で約 180 GB）。ここでは
#   off[u]..off[u+1]  : ノード u の隣接の区間（CSR）
#   nb[i]             : 隣のノード（L 行の順。以前の nadj[u] のリストと同じ並び）
#   side[i]           : その L 行での u の端（以前の sideadj[(u, end)] は side[i] == end の要素を同じ順に拾ったもの）
#   line[i]           : その L 行の番号（App B の辺の重みを付けるまでの間だけ持つ）
# の 4 本にする。並びは以前のリストと同じなので、フラッドの訪問順・割り当ての順も以前と同じ。
# ---------------------------------------------------------------------------
def read_gfa_arrays(path):
    """GFA の S/L から (s_id, l_a, l_b, l_oa, l_ob) を返す（l_oa/l_ob は 1=`+`, 0=`-`）。"""
    sid = array("q"); la = array("q"); lb = array("q"); oa = bytearray(); ob = bytearray()
    with open(path) as f:
        for line in f:
            c = line[0]
            if c == "S":
                sid.append(int(line.split("\t", 2)[1]))
            elif c == "L":
                p = line.split("\t")
                la.append(int(p[1])); lb.append(int(p[3]))
                oa.append(1 if p[2] == "+" else 0); ob.append(1 if p[4] == "+" else 0)
    return (np.frombuffer(sid, np.int64).copy(), np.frombuffer(la, np.int64).copy(),
            np.frombuffer(lb, np.int64).copy(), np.frombuffer(bytes(oa), np.uint8).copy(),
            np.frombuffer(bytes(ob), np.uint8).copy())


def read_distill_arrays(distill):
    """distill の S/L 配列（dense id, file order）。read_gfa_arrays と同じ形。"""
    ld = lambda n: np.load(os.path.join(distill, n))
    return ld("s_id.npy"), ld("l_a.npy"), ld("l_b.npy"), ld("l_oa.npy"), ld("l_ob.npy")


def set_order(ids):
    """`set(int(x) for x in ids)` を回したときの順（以前はノードの集合をこの順で回していた）。
    0 以上の相異なる整数で最大値が個数以下なら、集合の表の大きさが最大値を超えるので衝突がなく昇順になる
    （distill の dense id 1..N はこれ）。それ以外は実際に集合を作って順を写す。"""
    ids = np.asarray(ids)
    u = np.unique(ids)
    if u.size == 0 or (u[0] >= 0 and u[-1] <= u.size):
        return u.astype(np.int64)
    s = set(ids.tolist())
    return np.fromiter(s, np.int64, len(s))


class Adjacency:
    """無向の隣接（CSR）。並びは L 行の順（以前の nadj / sideadj のリストと同じ）。"""

    def __init__(self, l_a, l_b, l_oa, l_ob, nid):
        E = int(l_a.size)
        it = np.int32 if nid < 2 ** 31 else np.int64
        src = np.empty(2 * E, it); src[0::2] = l_a; src[1::2] = l_b
        order = np.argsort(src, kind="stable")             # 同じノードの中は L 行の順（a 側→b 側）
        deg = np.bincount(src, minlength=nid)
        del src
        self.off = np.zeros(nid + 1, np.int64)
        np.cumsum(deg, out=self.off[1:])
        del deg
        dst = np.empty(2 * E, it); dst[0::2] = l_b; dst[1::2] = l_a
        self.nb = dst[order]
        del dst
        sd = np.empty(2 * E, np.int8)
        sd[0::2] = (np.asarray(l_oa) != 0)                  # a の出口側 end（1=`+`）
        sd[1::2] = (np.asarray(l_ob) == 0)                  # b の入口側 end
        self.side = sd[order]
        del sd
        self.line = (order >> 1).astype(np.int32 if E < 2 ** 31 else np.int64)
        del order
        self.nid = nid
        self.weight = None                                 # App B の辺の重み（set_weights で付ける）
        self._mv()

    def _mv(self):
        self.off_mv = memoryview(self.off)
        self.nb_mv = memoryview(self.nb)
        self.side_mv = memoryview(self.side)

    def neighbors(self, u):
        if not 0 <= u < self.nid:
            return []
        return self.nb_mv[self.off_mv[u]:self.off_mv[u + 1]].tolist()

    def set_weights(self, line_w):
        """L 行ごとの重み（int）を隣接の要素ごとに写す。line は以後要らないので捨てる。"""
        self.weight = np.asarray(line_w)[self.line].astype(np.int32)
        self.line = None
        self.weight_mv = memoryview(self.weight)

    def drop_line(self):
        self.line = None

    def nbytes(self):
        return sum(a.nbytes for a in (self.off, self.nb, self.side, self.line, self.weight) if a is not None)


def edge_keys(l_a, l_b):
    """自己ループを除く L 行の無向の辺のキー（(min<<32)|max）を並べて一意にしたもの。"""
    la = np.asarray(l_a, np.int64); lb = np.asarray(l_b, np.int64)
    keep = la != lb
    lo = np.minimum(la[keep], lb[keep]); hi = np.maximum(la[keep], lb[keep])
    return np.unique((lo << 32) | hi)


FLOOD_MODES = ("through", "legacy")


def flood_claim(A, Z, AS, ZS, depth, adj, leak_cap=200000, mode="through"):
    """深さ降順の有界フラッドで各ノードを、それを内部に含む最も深いバブルに割り当てる（claim）。
    返り値: claim（int32 の配列。ノード→バブル、無い = -1）、claim_order（割り当てた順のノード列）、
    n_members(F), leak(F)。claim_order は以前の claim 辞書の挿入順で、直接の葉の並びを決める。

    mode="through"（既定）: 外側のバブルのフラッドは、内側のバブルが割り当て済みのノードも**通り抜けて**辿り
      （割り当て直しはしない）、まだ割り当てのないノードだけを自分に割り当てる。各ノードは入れ子の深さの回数だけ
      辿られる（実測の深さは 7〜18。chr22 pggb 115 万バブルで 2.9 秒）。塊ごとに外周へ飛ぶ線形版も書いたが、
      割り当ては完全に一致し、外周の管理の分だけ遅かった（5.0 秒）ので採らなかった（2026-11-16）。
    mode="legacy": 割り当て済みのノードでフラッドを止める旧動作。外側のバブルが内側のバブルの先へ届かず、
      その先の内部ノードが背骨扱いになる（chrY で 13 %、chr22 pggb で 6 %。2026-11-16 実測）。
      旧 DB を再現するときだけ使う。

    フラッドの中の訪問済み集合は以前と同じ Python の set のまま（割り当てる順＝その set を回す順を変えないため）。"""
    if mode not in FLOOD_MODES:
        raise ValueError(f"unknown flood mode: {mode}")
    legacy = mode == "legacy"
    F = A.size
    nid = adj.nid
    claim = np.full(nid, -1, np.int32)
    cl = memoryview(claim)
    corder = array("i" if nid < 2 ** 31 else "q")
    n_members = np.zeros(F, np.int64)
    leak = np.zeros(F, np.int8)
    off = adj.off_mv; nb = adj.nb_mv; sd = adj.side_mv
    Al = A.tolist(); Zl = Z.tolist()
    aplus = (np.asarray(AS) == "+").tolist()
    order = np.argsort(-depth) if legacy else np.argsort(-depth, kind="stable")
    for fi in order.tolist():
        a_, z_ = Al[fi], Zl[fi]
        aex = 1 if aplus[fi] else 0
        seen = set()
        if 0 <= a_ < nid:
            if legacy:
                stack = [nb[i] for i in range(off[a_], off[a_ + 1])
                         if sd[i] == aex and nb[i] != a_ and nb[i] != z_ and cl[nb[i]] < 0]
            else:
                stack = [nb[i] for i in range(off[a_], off[a_ + 1])
                         if sd[i] == aex and nb[i] != a_ and nb[i] != z_]
        else:
            stack = []
        capped = False
        while stack:
            u = stack.pop()
            if u in seen:
                continue
            seen.add(u)
            if len(seen) > leak_cap:
                capped = True
                break
            if legacy:
                for v in nb[off[u]:off[u + 1]].tolist():
                    if v == a_ or v == z_ or cl[v] >= 0 or v in seen:
                        continue
                    stack.append(v)
            else:
                for v in nb[off[u]:off[u + 1]].tolist():
                    if v == a_ or v == z_ or v in seen:
                        continue
                    stack.append(v)
        if capped:
            leak[fi] = 1
            continue
        if legacy:
            new = list(seen)
        else:
            new = [u for u in seen if cl[u] < 0]
        for u in new:
            cl[u] = fi
        corder.extend(new)
        n_members[fi] = len(new)
    claim_order = np.frombuffer(corder, np.int32 if corder.typecode == "i" else np.int64).copy()
    del corder
    return claim, claim_order, n_members, leak


def parse_pvst_csr(paths):
    """bubble_membership.parse_pvst と同じ結果を、子のリストを CSR（kid_off, kid_val）で返す。
    返り値: A, Z, AS, ZS, kid_off, kid_val, root_children(list)。
    ファイルは 2 回読む（1 回目で番号を振り、2 回目で子をつなぐ。行を全部持たない）。"""
    A = array("q"); Z = array("q"); AS = []; ZS = []
    own = array("q"); kid = array("q"); own_row = array("q")
    root_children = []
    OR_ = {">": "+", "<": "-"}
    BND = re.compile(r"([<>])(\d+)")
    row_no = 0
    last_row = None
    for path in paths:
        base = len(A)
        idxs = array("q"); gl = array("q")       # この pvst の idx → 通し番号（flubble の行だけ）
        with open(path) as f:
            f.readline()
            for line in f:
                p = line.rstrip("\n").split("\t")
                if len(p) < 4:
                    continue
                fam = p[0]
                if fam == "D":
                    continue
                m = BND.findall(p[2])
                if len(m) != 2:
                    continue
                idxs.append(int(p[1])); gl.append(len(A))
                (oa, ida), (oz, idz) = m
                A.append(int(ida)); Z.append(int(idz)); AS.append(OR_[oa]); ZS.append(OR_[oz])
        # 同じ idx が複数あれば後の行が勝つ（以前の dict の上書きと同じ）
        ia = np.frombuffer(idxs, np.int64); ga = np.frombuffer(gl, np.int64)
        local = {}
        if ia.size and ia.min() >= 0 and ia.max() <= 8 * ia.size + 1024:
            lmap = np.full(int(ia.max()) + 1, -1, np.int64); lmap[ia] = ga
            lmv = memoryview(lmap); lmax = lmap.size

            def loc(k):
                return lmv[k] if 0 <= k < lmax else -1
        else:
            local = dict(zip(ia.tolist(), ga.tolist()))

            def loc(k):
                return local.get(k, -1)
        del idxs, gl
        with open(path) as f:
            f.readline()
            for line in f:
                p = line.rstrip("\n").split("\t")
                if len(p) < 4:
                    continue
                fam, idx_s, ch = p[0], p[1], p[3]
                ks = [] if ch == "." else [int(x) for x in ch.split(",") if x.strip()]
                gks = [g for g in (loc(k) for k in ks) if g >= 0]
                if fam == "D":
                    root_children.extend(gks)
                    continue
                g = loc(int(idx_s))
                if g < 0:
                    continue
                for c in gks:
                    own.append(g); kid.append(c); own_row.append(row_no)
                if last_row is None:
                    last_row = {}
                last_row[g] = row_no
                row_no += 1
        del local
    F = len(A)
    own_a = np.frombuffer(own, np.int64); kid_a = np.frombuffer(kid, np.int64)
    if own_a.size:
        lr = np.full(F, -1, np.int64)
        if last_row:
            lr[np.fromiter(last_row.keys(), np.int64, len(last_row))] = \
                np.fromiter(last_row.values(), np.int64, len(last_row))
        keep = lr[own_a] == np.frombuffer(own_row, np.int64)
        own_a = own_a[keep]; kid_a = kid_a[keep]
    o = np.argsort(own_a, kind="stable")
    kid_val = kid_a[o].astype(np.int32 if F < 2 ** 31 else np.int64)
    kid_off = np.zeros(F + 1, np.int64)
    np.cumsum(np.bincount(own_a, minlength=F), out=kid_off[1:])
    return (np.frombuffer(A, np.int64).copy(), np.frombuffer(Z, np.int64).copy(),
            np.array(AS), np.array(ZS), kid_off, kid_val, root_children)


def compute_depth_csr(F, kids, root_children):
    """bubble_membership.compute_depth と同じ（root の子を深さ 1 とした BFS）。kids は CSRLists。"""
    depth = np.zeros(F, np.int32)
    parent = np.full(F, -1, np.int64)
    dv = memoryview(depth); pv = memoryview(parent)
    ko = kids.off_mv; kv = kids.val_mv
    dq = deque()
    for k in root_children:
        dv[k] = 1; dq.append(k)
    while dq:
        u = dq.popleft()
        du = dv[u] + 1
        for v in kv[ko[u]:ko[u + 1]].tolist():
            if dv[v] == 0:
                dv[v] = du
                pv[v] = u
                dq.append(v)
    return depth, parent


class CSRLists:
    """CSR（off, val）を「リストの列」に見せる。[i]・.get(i, 既定) はその区間の Python のリスト。"""

    def __init__(self, off, val):
        self.off = off
        self.val = val
        self.off_mv = memoryview(off)
        self.val_mv = memoryview(val)
        self.n = off.size - 1

    def __len__(self):
        return self.n

    def __getitem__(self, i):
        return self.val_mv[self.off_mv[i]:self.off_mv[i + 1]].tolist()

    def get(self, i, default=()):
        if 0 <= i < self.n:
            return self.val_mv[self.off_mv[i]:self.off_mv[i + 1]].tolist()
        return default

    def nbytes(self):
        return self.off.nbytes + self.val.nbytes


def csr_group(keys, vals, n):
    """keys の順に vals をまとめた CSR（同じキーの中は元の順）。"""
    o = np.argsort(keys, kind="stable")
    off = np.zeros(n + 1, np.int64)
    np.cumsum(np.bincount(keys, minlength=n), out=off[1:])
    return CSRLists(off, np.ascontiguousarray(vals[o]))


def flubble_top(parent):
    """flubble -> 根の祖先（親の無い flubble）。以前の union-find（root_of）と同じ値をポインタの跳躍で。"""
    F = parent.size
    top = np.where(parent >= 0, parent, np.arange(F, dtype=np.int64))
    while True:
        nxt = top[top]
        if np.array_equal(nxt, top):
            return top
        top = nxt


class Layer0:
    """層 0 の unit の列（ExpandModel.layer0 が作る）。j 番目を以前の group_consecutive と同じタプル
    （(0, node) / (1, flubble) / (2, [メンバのタプル], D)）で返す。メンバは配列で持ち、タプルは引くときに作る。"""

    def __init__(self, kind, val, D, off, mem):
        self.kind, self.val, self.D, self.off, self.mem = kind, val, D, off, mem

    def __len__(self):
        return self.off.size - 1

    def _unit(self, u):
        return (int(self.kind[u]), int(self.val[u]))

    def __getitem__(self, j):
        a, b = int(self.off[j]), int(self.off[j + 1])
        if b - a == 1:
            return self._unit(self.mem[a])
        ms = self.mem[a:b]
        return (2, [self._unit(u) for u in ms.tolist()], int(self.D[ms].sum()))

    def unit_super(self):
        """unit 番号 → 層 0 の番号。"""
        j = np.empty(self.val.size, np.int64)
        j[self.mem] = np.repeat(np.arange(len(self)), np.diff(self.off))
        return j


class ExpandModel:
    """GFA + バブル木（pvst）から balanced expansion の unit 操作を提供する。

    主な属性（すべて numpy の配列。lod-mem で辞書・リストから置き換えた）:
      A/Z/AS/ZS, kids（CSRLists）, root_children, depth, parent, top,
      adj（Adjacency）, nid（ノード id の上限+1）, node_order（以前のノード集合を回す順）, N,
      claim（ノード→内部に含む最も深いバブル、-1=無し）, claim_order, bo（境界の持ち主、-1=無し）,
      bo_nodes/bo_fi（境界の持ち主を決めた順）, direct_leaves（CSRLists）, pure_backbone, ndesc, lkeys。
    主なメソッド: D_of/ports_of/expandable/group_consecutive/four_split/
                 raw_expand/expand_once/root_children_units/layer0。
    """

    def __init__(self, gfa, pvst_list, half=0.5, nsplit=4, leak_cap=200000,
                 verbose=True, distill=None, flood="through"):
        self.half = half
        self.nsplit = nsplit
        self.verbose = verbose

        self._log("parse pvst")
        A, Z, AS, ZS, kid_off, kid_val, root_children = parse_pvst_csr(list(pvst_list))
        F = A.size
        kids = CSRLists(kid_off, kid_val)
        depth, parent = compute_depth_csr(F, kids, root_children)
        self._log(f"flubbles={F} max_nesting_depth={int(depth.max()) if F else 0} "
                  f"root_children={len(root_children)}")
        self.A, self.Z, self.AS, self.ZS = A, Z, AS, ZS
        self.kids, self.root_children = kids, root_children
        self.depth, self.parent, self.F = depth, parent, F

        if distill is not None:
            self._log(f"read distill S/L arrays ({distill})")
            s_id, l_a, l_b, l_oa, l_ob = read_distill_arrays(distill)
        else:
            self._log("read gfa")
            s_id, l_a, l_b, l_oa, l_ob = read_gfa_arrays(gfa)
        mx = [int(x.max()) for x in (s_id, l_a, l_b, A, Z) if x.size]
        nid = (max(mx) + 1) if mx else 1
        self.nid = nid
        self.node_order = set_order(s_id)
        del s_id
        self.N = int(self.node_order.size)
        self.adj = Adjacency(l_a, l_b, l_oa, l_ob, nid)
        del l_oa, l_ob
        self.lkeys = edge_keys(l_a, l_b)
        it = np.int32 if nid < 2 ** 31 else np.int64
        self.la = l_a.astype(it, copy=False); self.lb = l_b.astype(it, copy=False)   # 商グラフを作るまで
        del l_a, l_b
        self._log(f"nodes={self.N} edges(adj built) adj={self.adj.nbytes() / 2**30:.2f} GB")

        self._log(f"bounded flood (deepest-first, mode={flood})")
        claim, claim_order, n_members, leak = flood_claim(A, Z, AS, ZS, depth, self.adj,
                                                          leak_cap, mode=flood)
        self.claim, self.claim_order, self.n_members, self.leak = claim, claim_order, n_members, leak
        self._log(f"claimed={claim_order.size} leaks={int(leak.sum())}")

        unclaimed = self.node_order[claim[self.node_order] < 0]
        self.node_order = None                             # 以後要らない
        self._log(f"unclaimed (backbone/boundary nodes)={unclaimed.size}")

        # 境界ノードの二重表現を解消: 未claim な flubble 境界(a/z)は、その flubble の
        # owned-leaf に1回だけ計上(展開時に枠として露出)。どの flubble 境界でもない
        # 未claim ノードのみ「純背骨ノード」として単独 leaf にする。
        # 以前の「fi の順に A[fi], Z[fi] を見て、未 claim で未登録なら登録」と同じ順・同じ持ち主を配列で。
        seq = np.empty(2 * F, np.int64); seq[0::2] = A; seq[1::2] = Z
        cand = np.flatnonzero(claim[seq] < 0)
        _, first = np.unique(seq[cand], return_index=True)
        pos = np.sort(cand[first])
        self.bo_nodes = seq[pos].astype(it)
        self.bo_fi = (pos >> 1).astype(np.int32 if F < 2 ** 31 else np.int64)
        del seq, cand, first, pos
        bo = np.full(nid, -1, np.int32 if F < 2 ** 31 else np.int64)
        bo[self.bo_nodes] = self.bo_fi
        self.bo = bo
        self.pure_backbone = unclaimed[bo[unclaimed] < 0]
        del unclaimed
        # direct_leaves[F] = このflubbleが deepest claim した素ノード列（claim の順）＋持ち主の境界（登録の順）
        self.direct_leaves = csr_group(
            np.concatenate([claim[claim_order].astype(np.int64), self.bo_fi.astype(np.int64)]),
            np.concatenate([claim_order.astype(it), self.bo_nodes]), F)
        self._log(f"boundary-owned={self.bo_nodes.size} "
                  f"pure_backbone={self.pure_backbone.size}")

        # ndesc[F] = 部分木の内部メンバ総数(深さ降順=子が先に確定; owned境界含む)
        dl_cnt = np.diff(self.direct_leaves.off).tolist()
        nd = [0] * F
        ko = kids.off_mv; kv = kids.val_mv
        for fi in np.argsort(-depth).tolist():
            s = dl_cnt[fi]
            for c in kv[ko[fi]:ko[fi + 1]].tolist():
                s += nd[c]
            nd[fi] = s
        ndesc = np.array(nd, np.int64)
        del nd, dl_cnt
        self.ndesc = ndesc
        self.top = flubble_top(parent)
        rc_sum = sum(int(ndesc[c]) for c in root_children)
        self._log(f"ndesc[root_children] sum={rc_sum} + pure_backbone "
                  f"{self.pure_backbone.size} = {rc_sum + self.pure_backbone.size} "
                  f"(==N? {self.N})")

    def drop_edge_lists(self):
        """L 行の端点（la/lb）と辺のキー（lkeys）を捨てる（商グラフ・辺の重みを作った後は要らない）。"""
        self.la = self.lb = self.lkeys = None

    def has_edge(self, x, e):
        """x[i]–e[i] の間に L 行があるか（向きは問わない。x==e は呼ぶ側で）。"""
        x = np.asarray(x, np.int64); e = np.asarray(e, np.int64)
        k = (np.minimum(x, e) << 32) | np.maximum(x, e)
        lk = self.lkeys
        if lk.size == 0:
            return np.zeros(k.size, bool)
        ix = np.searchsorted(lk, k)
        ix[ix >= lk.size] = 0
        return lk[ix] == k

    # ---- 層 0（root の子の連続チェーン化）を配列で ----
    def layer0(self):
        """group_consecutive(base_units) と同じまとまりを配列で作る（base_units は背骨ノード→root の子の順）。
        返り値 Layer0（j 番目の unit を以前と同じタプルで返す列。メンバは配列で持つ）。"""
        rc = np.asarray(self.root_children, np.int64)
        rc = rc[self.ndesc[rc] > 0] if rc.size else rc
        pb = self.pure_backbone.astype(np.int64)
        kind = np.concatenate([np.zeros(pb.size, np.int8), np.ones(rc.size, np.int8)])
        val = np.concatenate([pb, rc])
        p0 = np.concatenate([pb, self.A[rc]]); p1 = np.concatenate([pb, self.Z[rc]])
        D = np.concatenate([np.ones(pb.size, np.int64), self.ndesc[rc]])
        n = val.size
        if n <= 1:
            return Layer0(kind, val, D, np.arange(n + 1, dtype=np.int64), np.arange(n, dtype=np.int64))

        def chain(units, reverse):
            """_chain と同じ: units（unit 番号の列）を source で（安定に）並べ、前の sink と次の source が
            同じか隣り合えば同じ連鎖に。返り値 (並べた unit 番号, 連鎖の頭の位置)。"""
            o = units[np.argsort(-p0[units] if reverse else p0[units], kind="stable")]
            x = p1[o[:-1]]; e = p0[o[1:]]
            conn = (x == e)
            t = np.flatnonzero(~conn)
            if t.size:
                conn[t] = self.has_edge(x[t], e[t])
            starts = np.concatenate([[0], np.flatnonzero(~conn) + 1])
            return o, starts

        o1, s1 = chain(np.arange(n, dtype=np.int64), False)
        len1 = np.diff(np.append(s1, o1.size))
        single_seg = np.flatnonzero(len1 == 1)
        singles = o1[s1[single_seg]]                        # g1 の順
        res_off = None
        if singles.size > 1:
            o2, s2 = chain(singles, True)
            len2 = np.diff(np.append(s2, o2.size))
            grp2 = np.flatnonzero(len2 >= 2)
            if grp2.size:
                # 逆向きの strip は、そのメンバのうち g1 で最初に現れる位置へ 1 回だけ置く
                rank = np.empty(n, np.int64); rank[singles] = np.arange(singles.size)
                seg2 = np.repeat(np.arange(s2.size), len2)  # o2 の各位置 → 逆向きの連鎖の番号
                absorbed = np.full(singles.size, -1, np.int64)
                isg = len2[seg2] >= 2
                absorbed[rank[o2[isg]]] = seg2[isg]
                firstpos = np.full(s2.size, np.iinfo(np.int64).max, np.int64)
                np.minimum.at(firstpos, seg2[isg], rank[o2[isg]])
                # 出力: g1 の連鎖を順に。連鎖（2 個以上）はそのまま、単独は吸収されていなければそのまま、
                # 吸収先の逆向きの連鎖の最初のメンバなら逆向きの連鎖、それ以外は出さない
                srank = np.full(s1.size, -1, np.int64); srank[single_seg] = np.arange(single_seg.size)
                is_s = srank >= 0
                g = np.full(s1.size, -1, np.int64); g[is_s] = absorbed[srank[is_s]]
                e1 = ~is_s | (g < 0)
                gg = np.where(g >= 0, g, 0)
                e2 = is_s & (g >= 0) & (firstpos[gg] == srank)
                keep = e1 | e2
                e1 = e1[keep]; gk = gg[keep]
                st = np.where(e1, s1[keep], s2[gk]); ln = np.where(e1, len1[keep], len2[gk])
                res_off = np.zeros(ln.size + 1, np.int64); np.cumsum(ln, out=res_off[1:])
                ent = np.repeat(np.arange(ln.size), ln)
                pos = st[ent] + (np.arange(int(res_off[-1])) - res_off[:-1][ent])
                f1 = e1[ent]
                mem = np.empty(pos.size, np.int64)
                mem[f1] = o1[pos[f1]]; mem[~f1] = o2[pos[~f1]]
                del ent, pos, f1
        if res_off is None:
            mem = o1
            res_off = np.append(s1, o1.size).astype(np.int64)
        return Layer0(kind, val, D, res_off, mem)

    def _log(self, *a):
        if self.verbose:
            log(*a)

    # ---- unit 操作 ----
    def ports_of(self, u):
        t = u[0]
        if t == 0:
            return (u[1], u[1])
        if t == 1:
            c = u[1]
            return (int(self.A[c]), int(self.Z[c]))
        mem = u[1]
        return (self.ports_of(mem[0])[0], self.ports_of(mem[-1])[1])

    def D_of(self, u):
        t = u[0]
        if t == 0:
            return 1
        if t == 1:
            return int(self.ndesc[u[1]])
        return u[2]

    def expandable(self, u):
        t = u[0]
        if t == 0:
            return False
        if t == 1:
            c = u[1]
            # ndesc==0 の空flubble(内部も境界も他に claim 済み)は中身ゼロ＝展開不可。
            # leak は「自分の内部 flood を打ち切った」印に過ぎず(漏れた内部は pure_backbone
            # に計上済)、子を通じた展開はできる→ leak で展開を止めない。
            if self.ndesc[c] == 0:
                return False
            return len(self.direct_leaves.get(c, ())) > 0 or len(self.kids[c]) > 0
        return True  # grp は必ず >=2 メンバ

    # ---- 連続チェーン抽出(位置=トポロジカルID順 + 接続チェック) ----
    def _connected(self, x_exit, e_next):
        if x_exit == e_next:
            return True
        if e_next in self.adj.neighbors(x_exit):
            return True
        if x_exit in self.adj.neighbors(e_next):
            return True
        return False

    def _chain(self, units, reverse):
        """単方向の連続チェーン化。reverse=False は source(A) 昇順で「前の sink(Z) →
        次の source(A)」を繋ぐ(=現行)。reverse=True は source 降順で同じ接続規則を使い、
        source-id > sink-id の逆向きチェーン(MC 等で頻出)を traversal 順に畳む。
        strip のメンバ順は必ず traversal 順(entry→exit)になるので ports_of/four_split が整合。"""
        if len(units) <= 1:
            return list(units)
        order = sorted(units, key=lambda u: self.ports_of(u)[0], reverse=reverse)
        result = []
        cur = [order[0]]
        cur_exit = self.ports_of(order[0])[1]
        for u in order[1:]:
            e = self.ports_of(u)[0]
            if self._connected(cur_exit, e):
                cur.append(u)
            else:
                result.append(cur)
                cur = [u]
            cur_exit = self.ports_of(u)[1]
        result.append(cur)
        out = []
        for ch in result:
            if len(ch) == 1:
                out.append(ch[0])
            else:
                out.append((2, ch, sum(self.D_of(m) for m in ch)))
        return out

    def group_consecutive(self, units):
        """向き対応の2パス連続チェーン化。
        パス1: 順向き(source 昇順)=現行と完全一致。
        パス2: パス1 で単独のまま残ったユニットだけを逆向きに連鎖化し、元の位置へ差し込む。
        逆向き連鎖が生じなければパス1 の結果をそのまま返す(=完全 no-op; 順向きグラフ不変)。"""
        n = len(units)
        if n <= 1:
            return list(units)
        g1 = self._chain(units, reverse=False)
        singles = [u for u in g1 if u[0] != 2]
        if len(singles) <= 1:
            return g1
        rev = self._chain(singles, reverse=True)
        absorbed = {}                     # id(member) -> 逆向き strip
        for gu in rev:
            if gu[0] == 2:
                for m in gu[1]:
                    absorbed[id(m)] = gu
        if not absorbed:
            return g1                      # 逆向き連鎖なし → 完全 no-op
        out, emitted = [], set()
        for u in g1:
            if u[0] == 2:
                out.append(u)
                continue
            st = absorbed.get(id(u))
            if st is None:
                out.append(u)
            elif id(st) not in emitted:    # 逆向き strip は最初に現れたメンバ位置へ1回だけ
                out.append(st)
                emitted.add(id(st))
        return out

    # ---- 連続チェーンを累積Dで約 nsplit 分割(できるだけ均等) ----
    def four_split(self, members):
        NSPLIT = self.nsplit
        k = len(members)
        if k <= NSPLIT:
            return list(members)
        Ds = [self.D_of(m) for m in members]
        tot = sum(Ds)
        # prefix[i] = 先頭 i 要素の D 合計。各 j について prefix>= j*tot/NSPLIT の
        # 最小 index を切れ目に。巨大メンバ偏在で切れ目が作れない時は個数中央で必ず分割
        # (進捗保証=無限ループ防止)。
        prefix = [0.0] * (k + 1)
        for i in range(k):
            prefix[i + 1] = prefix[i] + Ds[i]
        cuts = set()
        if tot > 0:
            for j in range(1, NSPLIT):
                c = bisect.bisect_left(prefix, j * tot / NSPLIT)
                if 0 < c < k:
                    cuts.add(c)
        if not cuts:
            cuts.add(k // 2)            # フォールバック: 個数で半分(必ず2塊以上)
        bounds = [0] + sorted(cuts) + [k]
        out = []
        for s, e in zip(bounds[:-1], bounds[1:]):
            ch = members[s:e]
            if len(ch) == 1:
                out.append(ch[0])
            else:
                out.append((2, ch, sum(self.D_of(m) for m in ch)))
        return out

    def raw_expand(self, u):
        t = u[0]
        if t == 1:
            c = u[1]
            # 中身ゼロの空flubble(ndesc==0)は子として出さない=phantom super を排除。
            child_units = [(0, x) for x in self.direct_leaves.get(c, ())] + \
                          [(1, k) for k in self.kids[c] if self.ndesc[k] > 0]
            return self.group_consecutive(child_units)
        if t == 2:
            return self.four_split(u[1])
        return [u]  # node: stays

    def expand_once(self, u):
        """1 レイヤ展開(半減則: 露出要素が D(u)*HALF を超える間まとめて再展開)。"""
        thr = self.D_of(u) * self.half
        frontier = self.raw_expand(u)
        it = 0
        while True:
            it += 1
            if it > 2000:
                log(f"RUNAWAY expand_once it={it} D(u)={self.D_of(u)} thr={thr} "
                    f"len(frontier)={len(frontier)} "
                    f"sample={[(w[0], self.D_of(w)) for w in frontier[:8]]}")
                raise SystemExit("runaway")
            changed = False
            newf = []
            for w in frontier:
                if self.expandable(w) and self.D_of(w) > thr:
                    newf.extend(self.raw_expand(w))
                    changed = True
                else:
                    newf.append(w)
            frontier = newf
            if not changed:
                break
        return frontier

    def root_children_units(self):
        cu = [(0, x) for x in self.pure_backbone.tolist()] + \
             [(1, c) for c in self.root_children if self.ndesc[c] > 0]
        return self.group_consecutive(cu)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gfa", required=True)
    ap.add_argument("--pvst", nargs="+", required=True)
    ap.add_argument("--half", type=float, default=0.5,
                    help="入れ子展開の閾値割合(既定0.5=半減)")
    ap.add_argument("--nsplit", type=int, default=4,
                    help="連続チェーンの分割数(既定4)")
    ap.add_argument("--leak-cap", type=int, default=200000)
    ap.add_argument("--trace", action="store_true",
                    help="最深 lineage の各層を flubble-open / chain-split で分解表示")
    args = ap.parse_args()

    t0 = time.time()
    M = ExpandModel(args.gfa, args.pvst, half=args.half, nsplit=args.nsplit,
                    leak_cap=args.leak_cap)
    N = M.N

    log("BFS full-expansion ...")
    # layer 1: root を展開した直後(=root_children_units)を layer1 とする。
    frontier = M.root_children_units()
    layers = []  # (layer, n_units, n_super, n_leaf, max_child_D)
    layer = 1
    MAXIT = 200
    while True:
        n_units = len(frontier)
        n_leaf = sum(1 for u in frontier if u[0] == 0)
        n_super = n_units - n_leaf
        maxD = max((M.D_of(u) for u in frontier), default=0)
        n_exp = sum(1 for u in frontier if M.expandable(u))
        layers.append((layer, n_units, n_super, n_leaf, maxD))
        log(f"  layer {layer}: units={n_units} super={n_super} leaf={n_leaf} "
            f"expandable={n_exp} maxD={maxD}")
        # 展開可能な unit が尽きたら終了(空flubble等の非展開superが残っても止まる)。
        if n_exp == 0:
            break
        newf = []
        for u in frontier:
            if M.expandable(u):
                newf.extend(M.expand_once(u))
            else:
                newf.append(u)
        frontier = newf
        layer += 1
        if layer > MAXIT:
            log("WARN: hit MAXIT")
            break

    max_depth = layers[-1][0]
    final_leaf = layers[-1][3]
    print("\n=== balanced expansion: レイヤ毎の要素数(毎レイヤ全展開) ===")
    print(f"{'layer':>5} {'units':>9} {'super':>9} {'leaf':>9} {'max_childD':>11}")
    for (l, nu, ns, nl, md) in layers:
        print(f"{l:>5} {nu:>9} {ns:>9} {nl:>9} {md:>11}")
    print(f"\n最大depth={max_depth}  最終leaf={final_leaf} "
          f"(N={N}, 一致={'OK' if final_leaf==N else 'NG'})")
    print(f"理論上限 log2(N)/log({int(1/M.half)})≈{np.log2(N):.1f} (half), "
          f"log{M.nsplit}(N)≈{np.log(N)/np.log(M.nsplit):.1f} (chain)")

    if args.trace:
        # 最深 lineage を再帰DFSで求め、各層を「flubble-open(nest深さ)」「chain-split(長さ)」に分解。
        log("trace deepest lineage ...")
        sys.setrecursionlimit(1 << 20)

        def deepest(u):
            if not M.expandable(u):
                return (0, [])
            ch = M.expand_once(u)
            best = (-1, [])
            for c in ch:
                d, p = deepest(c)
                if d > best[0]:
                    best = (d, p)
            if u[0] == 1:
                fi = u[1]
                kind = f"open  flubble F{fi} (nest depth {int(M.depth[fi])})"
            elif u[0] == 2:
                kind = f"split chain (members {len(u[1])})"
            else:
                kind = "node"
            return (1 + best[0], [(kind, M.D_of(u), len(ch))] + best[1])

        best = (-1, [])
        for r in M.root_children_units():
            d, p = deepest(r)
            if d > best[0]:
                best = (d, p)
        n_open = sum(1 for (k, _, _) in best[1] if k.startswith("open"))
        n_split = sum(1 for (k, _, _) in best[1] if k.startswith("split"))
        print(f"\n=== 最深 lineage の分解 (全 {len(best[1])} 層: "
              f"open={n_open}, chain-split={n_split}) ===")
        for i, (kind, D, nc) in enumerate(best[1], 1):
            print(f"  step{i:>2}: {kind:<40} D={D:<7} -> {nc} children")

    log(f"done {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
