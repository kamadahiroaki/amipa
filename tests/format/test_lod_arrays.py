#!/usr/bin/env python3
"""lod の配列化（lod-mem）が以前の辞書・リストの作りと同じ構造を作るかの単体試験。合成のグラフとバブル木で数秒。

以前の lod は、ノードごとの隣接・割り当て（claim）・境界の持ち主・直接の葉・層 0 の super を Python の辞書とリストで
持っていた。いまは numpy の配列（CSR）で持つ。下流（Infomap に渡す点と辺の並び）は辞書の挿入順に依るので、
値だけでなく並びも以前と同じでなければならない。ここでは以前の作りをこのファイルの中に写しておき、
  ・隣接（nadj・sideadj）の並び
  ・フラッドの割り当てと、その順（claim の挿入順）。through・legacy の両方、漏れ（leak）あり
  ・境界の持ち主（登録の順）・背骨ノード・直接の葉の並び・ndesc
  ・層 0（向きの両方の連続チェーン化。逆向きの連鎖の差し込みを含む）・node → super・商グラフの辺の順
  ・トップのバブルごとのノードの並び
が一致することを、GFA から読む経路と distill から読む経路の両方で確かめる。
`amipa/tests/run.sh format` から呼ばれる。
"""
import os, random, re, subprocess, sys, tempfile
from collections import defaultdict, deque

HERE = os.path.dirname(os.path.abspath(__file__))
PREP = os.path.join(HERE, "..", "..", "prep", "amipa_prep")
sys.path.insert(0, PREP)
FAIL = []


def check(cond, label, detail=""):
    print(f"  {'OK  ' if cond else 'NG  '}{label}{('  ' + str(detail)) if detail and not cond else ''}")
    if not cond:
        FAIL.append(label)


# ---------------------------------------------------------------------------
# 以前の作り（release-2612 の balanced_expand / infomap_supernode / lod から写したもの）
# ---------------------------------------------------------------------------
def old_parse_pvst(paths):
    BND = re.compile(r"([<>])(\d+)")
    OR = {">": "+", "<": "-"}
    A, Z, AS, ZS, kids, root_children = [], [], [], [], [], []
    for path in paths:
        local = {}
        rows = []
        with open(path) as f:
            f.readline()
            for line in f:
                p = line.rstrip("\n").split("\t")
                if len(p) < 4:
                    continue
                rows.append((p[0], int(p[1]), p[2], p[3]))
        for fam, idx, bnd, ch in rows:
            if fam == "D":
                continue
            m = BND.findall(bnd)
            if len(m) != 2:
                continue
            local[idx] = len(A)
            (oa, ida), (oz, idz) = m
            A.append(int(ida)); Z.append(int(idz)); AS.append(OR[oa]); ZS.append(OR[oz])
            kids.append([])
        for fam, idx, bnd, ch in rows:
            ks = [] if ch == "." else [int(x) for x in ch.split(",") if x.strip()]
            gks = [local[k] for k in ks if k in local]
            if fam == "D":
                root_children.extend(gks)
            elif idx in local:
                kids[local[idx]] = gks
    return A, Z, AS, ZS, kids, root_children


def old_depth(F, kids, root_children):
    depth = [0] * F; parent = [-1] * F
    dq = deque()
    for k in root_children:
        depth[k] = 1; dq.append(k)
    while dq:
        u = dq.popleft()
        for v in kids[u]:
            if depth[v] == 0:
                depth[v] = depth[u] + 1; parent[v] = u; dq.append(v)
    return depth, parent


def old_graph(sids, L):
    nodes = set(sids)
    nadj = defaultdict(list); sideadj = defaultdict(list)
    for a_, oa, b_, ob in L:
        nadj[a_].append(b_); nadj[b_].append(a_)
        sideadj[(a_, 1 if oa else 0)].append(b_)
        sideadj[(b_, 0 if ob else 1)].append(a_)
    return nodes, nadj, sideadj


def old_flood(A, Z, AS, depth, nadj, sideadj, leak_cap, mode):
    import numpy as np
    F = len(A)
    claim = {}
    leak = [0] * F
    order = np.argsort(-np.asarray(depth)) if mode == "legacy" else np.argsort(-np.asarray(depth), kind="stable")
    for fi in order:
        fi = int(fi)
        a_, z_ = A[fi], Z[fi]
        aex = 1 if AS[fi] == "+" else 0
        seen = set()
        if mode == "legacy":
            stack = [s for s in sideadj.get((a_, aex), ()) if s != a_ and s != z_ and s not in claim]
        else:
            stack = [s for s in sideadj.get((a_, aex), ()) if s != a_ and s != z_]
        capped = False
        while stack:
            u = stack.pop()
            if u in seen:
                continue
            seen.add(u)
            if len(seen) > leak_cap:
                capped = True
                break
            for v in nadj.get(u, ()):
                if v == a_ or v == z_ or v in seen or (mode == "legacy" and v in claim):
                    continue
                stack.append(v)
        if capped:
            leak[fi] = 1
            continue
        for u in [u for u in seen if u not in claim]:
            claim[u] = fi
    return claim, leak


def old_model(pvst, sids, L, leak_cap, mode):
    A, Z, AS, ZS, kids, rc = old_parse_pvst([pvst])
    F = len(A)
    depth, parent = old_depth(F, kids, rc)
    nodes, nadj, sideadj = old_graph(sids, L)
    claim, leak = old_flood(A, Z, AS, depth, nadj, sideadj, leak_cap, mode)
    dl = defaultdict(list)
    for u, fi in claim.items():
        dl[fi].append(u)
    unclaimed = [u for u in nodes if u not in claim]
    bo = {}
    for fi in range(F):
        for nd in (A[fi], Z[fi]):
            if nd not in claim and nd not in bo:
                bo[nd] = fi
    for nd, fi in bo.items():
        dl[fi].append(nd)
    pb = [u for u in unclaimed if u not in bo]
    import numpy as np
    ndesc = [0] * F
    for fi in np.argsort(-np.asarray(depth)):
        fi = int(fi)
        ndesc[fi] = len(dl.get(fi, ())) + sum(ndesc[c] for c in kids[fi])
    top = list(range(F))
    for fi in range(F):
        r = fi
        while parent[r] >= 0:
            r = parent[r]
        top[fi] = r

    def ports(u):
        if u[0] == 0:
            return (u[1], u[1])
        if u[0] == 1:
            return (A[u[1]], Z[u[1]])
        return (ports(u[1][0])[0], ports(u[1][-1])[1])

    def D(u):
        return 1 if u[0] == 0 else (ndesc[u[1]] if u[0] == 1 else u[2])

    def conn(x, e):
        return x == e or e in nadj.get(x, ()) or x in nadj.get(e, ())

    def chain(units, rev):
        if len(units) <= 1:
            return list(units)
        order = sorted(units, key=lambda u: ports(u)[0], reverse=rev)
        res = []; cur = [order[0]]; ce = ports(order[0])[1]
        for u in order[1:]:
            if conn(ce, ports(u)[0]):
                cur.append(u)
            else:
                res.append(cur); cur = [u]
            ce = ports(u)[1]
        res.append(cur)
        return [ch[0] if len(ch) == 1 else (2, ch, sum(D(m) for m in ch)) for ch in res]

    def group(units):
        if len(units) <= 1:
            return list(units)
        g1 = chain(units, False)
        singles = [u for u in g1 if u[0] != 2]
        if len(singles) <= 1:
            return g1
        rev = chain(singles, True)
        absorbed = {}
        for gu in rev:
            if gu[0] == 2:
                for m in gu[1]:
                    absorbed[id(m)] = gu
        if not absorbed:
            return g1
        out, emitted = [], set()
        for u in g1:
            if u[0] == 2:
                out.append(u); continue
            st = absorbed.get(id(u))
            if st is None:
                out.append(u)
            elif id(st) not in emitted:
                out.append(st); emitted.add(id(st))
        return out

    l0 = group([(0, x) for x in pb] + [(1, c) for c in rc if ndesc[c] > 0])
    k2s = {}
    for j, u in enumerate(l0):
        for m in (u[1] if u[0] == 2 else [u]):
            k2s[m] = j
    sup = {}
    for nd, fi in claim.items():
        sup[nd] = k2s[(1, top[fi])]
    for nd, fi in bo.items():
        sup[nd] = k2s[(1, top[fi])]
    for nd in pb:
        sup[nd] = k2s[(0, nd)]
    w = defaultdict(int)
    for a_, _, b_, _ in L:
        sa, sb = sup.get(a_), sup.get(b_)
        if sa is None or sb is None or sa == sb:
            continue
        w[(sa, sb) if sa < sb else (sb, sa)] += 1
    nbt = defaultdict(list)
    for nd, f in claim.items():
        nbt[top[f]].append(nd)
    for nd, f in bo.items():
        nbt[top[f]].append(nd)
    return dict(claim=list(claim.items()), leak=leak, bo=list(bo.items()), pb=pb, dl=dl, ndesc=ndesc,
                l0=l0, sup=sup, w=list(w.items()), nbt=nbt, nadj=nadj, sideadj=sideadj, F=F, kids=kids,
                depth=depth, parent=parent, top=top)


# ---------------------------------------------------------------------------
# 合成のグラフとバブル木
# ---------------------------------------------------------------------------
def synth(td, seed, sparse):
    rnd = random.Random(seed)
    n = 400
    ids = rnd.sample(range(10, 10 ** 6), n) if sparse else list(range(1, n + 1))
    L = []
    for i in range(n - 1):                         # 背骨の鎖
        L.append((ids[i], 1, ids[i + 1], 1))
    for _ in range(260):                            # 枝・逆向き・重複・自己ループ
        a, b = rnd.choice(ids), rnd.choice(ids)
        L.append((a, rnd.randint(0, 1), b, rnd.randint(0, 1)))
    L += L[:7]
    gfa = os.path.join(td, f"g{seed}.gfa")
    with open(gfa, "w") as f:
        for i in ids:
            f.write(f"S\t{i}\tA\n")
        for a, oa, b, ob in L:
            f.write(f"L\t{a}\t{'+' if oa else '-'}\t{b}\t{'+' if ob else '-'}\t0M\n")
        for k in range(3):
            w = [rnd.choice(ids) for _ in range(50)]
            f.write(f"P\tS{k}#1#c\t{','.join(str(x) + '+' for x in w)}\t*\n")
    # バブル: 背骨の区間 [i, i+span] を a→z とし、入れ子に子を置く。逆向き（source > sink）の連鎖も作る
    rows = []
    nf = 0

    def mk(lo, hi, depth):
        nonlocal nf
        nf += 1
        me = nf
        kids = []
        if depth < 3 and hi - lo > 6:
            p = lo + 1
            while p + 3 < hi and rnd.random() < 0.7:
                q = min(hi - 1, p + rnd.randint(2, 6))
                kids.append(mk(p, q, depth + 1))
                p = q + rnd.randint(0, 2)
        a, z = ids[lo], ids[hi]
        if rnd.random() < 0.2:
            bnd = f"<{z}<{a}"
        else:
            bnd = f">{a}>{z}"
        rows.append((me, bnd, kids))
        return me

    top = []
    p = 2
    while p + 8 < n:
        q = p + rnd.randint(3, 25)
        if q >= n - 1:
            break
        top.append(mk(p, q, 0))
        p = q + rnd.choice([0, 0, 1, 5])            # 0 = 次の source が前の sink（連続チェーン）
    off = 1000 if sparse else 0                      # pvst の idx を疎らにして辞書の経路も通す
    pv = os.path.join(td, f"g{seed}.pvst")
    with open(pv, "w") as f:
        f.write("H\tbubblefinder\t.\t.\t.\n")
        f.write(f"D\t0\t.\t{','.join(str(t * 7 + off if sparse else t) for t in top) or '.'}\t.\n")
        for me, bnd, kids in sorted(rows):
            idx = me * 7 + off if sparse else me
            ch = ",".join(str(k * 7 + off if sparse else k) for k in kids) or "."
            f.write(f"F\t{idx}\t{bnd}\t{ch}\tL\n")
        f.write("F\t999999\t>1\t.\tL\n")            # 境界の壊れた行は飛ばす
    return gfa, pv, ids, L


def compare(tag, M, ref, la, lb):
    import numpy as np
    from infomap_supernode import build_super_map, build_quotient_arr
    from balanced_expand import csr_group
    co = M.claim_order.tolist()
    check([(u, int(M.claim[u])) for u in co] == ref["claim"], f"{tag}: 割り当て（claim）と、その順")
    check(M.leak.tolist() == ref["leak"], f"{tag}: 漏れ（leak）", sum(ref["leak"]))
    check(list(zip(M.bo_nodes.tolist(), M.bo_fi.tolist())) == ref["bo"], f"{tag}: 境界の持ち主と登録の順")
    check(M.pure_backbone.tolist() == ref["pb"], f"{tag}: 背骨ノードとその順")
    check(all(M.direct_leaves.get(f, ()) == ref["dl"].get(f, []) for f in range(ref["F"])),
          f"{tag}: 直接の葉の並び")
    check(all(M.kids[f] == ref["kids"][f] for f in range(ref["F"])), f"{tag}: 子のバブル")
    check(M.depth.tolist() == ref["depth"] and M.parent.tolist() == ref["parent"], f"{tag}: 深さ・親")
    check(M.ndesc.tolist() == ref["ndesc"], f"{tag}: ndesc")
    check(M.top.tolist() == ref["top"], f"{tag}: 根のバブル")
    ok = True
    for u in set(ref["nadj"]) | {x for (x, _) in ref["sideadj"]}:
        if M.adj.neighbors(u) != ref["nadj"].get(u, []):
            ok = False
        o0, o1 = int(M.adj.off[u]), int(M.adj.off[u + 1])
        for e in (0, 1):
            got = [int(M.adj.nb[i]) for i in range(o0, o1) if M.adj.side[i] == e]
            if got != ref["sideadj"].get((u, e), []):
                ok = False
    check(ok, f"{tag}: 隣接（nadj・sideadj）の並び")
    sup, nsuper, l0 = build_super_map(M)
    check([l0[j] for j in range(len(l0))] == ref["l0"], f"{tag}: 層 0 の unit（{len(ref['l0'])} 個）")
    cov = np.flatnonzero(sup >= 0)
    check(dict(zip(cov.tolist(), sup[cov].tolist())) == ref["sup"], f"{tag}: node → super")
    w, miss, nself = build_quotient_arr(la, lb, sup, nsuper)
    check(list(w.items()) == ref["w"], f"{tag}: 商グラフの辺とその順（{len(w)} 辺）")
    nbt = csr_group(np.concatenate([M.top[M.claim[M.claim_order]], M.top[M.bo_fi]]).astype(np.int64),
                    np.concatenate([M.claim_order, M.bo_nodes.astype(M.claim_order.dtype)]), M.F)
    check(all(nbt.get(f, []) == ref["nbt"].get(f, []) for f in range(ref["F"])), f"{tag}: トップのバブルごとのノードの並び")


def main():
    try:
        import numpy as np
        from balanced_expand import ExpandModel, set_order
    except Exception as e:
        print(f"test_lod_arrays: SKIP（{e}）"); return 0
    import balanced_expand
    balanced_expand.log = lambda *a: None
    # 集合を回す順: 連番は昇順、疎らなら実際の集合と同じ
    for ids in ([5, 3, 1, 2, 4], list(range(1, 1000)), [10 ** 6, 17, 3, 99999, 1 << 33]):
        check(set_order(np.array(ids)).tolist() == list(set(ids)), f"set_order（{len(ids)} 個）")
    with tempfile.TemporaryDirectory() as td:
        for seed, sparse in ((1, False), (2, False), (3, True), (4, True)):
            gfa, pv, ids, L = synth(td, seed, sparse)
            la = np.array([x[0] for x in L]); lb = np.array([x[2] for x in L])
            for mode in ("through", "legacy"):
                for cap in (200000, 25):
                    ref = old_model(pv, ids, L, cap, mode)
                    M = ExpandModel(gfa, [pv], leak_cap=cap, verbose=False, flood=mode)
                    compare(f"seed{seed}{' 疎' if sparse else ''} {mode} cap{cap} GFA", M, ref, la, lb)
            if not sparse:
                d = os.path.join(td, f"d{seed}")
                subprocess.run([sys.executable, os.path.join(PREP, "distill.py"), "--gfa", gfa, "--out", d],
                               check=True, capture_output=True, env={**os.environ, "OPENBLAS_NUM_THREADS": "1"})
                ref = old_model(pv, ids, L, 200000, "through")
                M = ExpandModel(None, [pv], verbose=False, distill=d)
                compare(f"seed{seed} distill", M, ref, la, lb)

    print("test_lod_arrays:", "PASS" if not FAIL else f"FAIL {FAIL}")
    return 1 if FAIL else 0


if __name__ == "__main__":
    sys.exit(main())
