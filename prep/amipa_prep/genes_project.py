#!/usr/bin/env python3
"""参照の遺伝子注釈を、ノードの共有で各ハプロタイプのパスに写す（2026-10-27）。

使い方: genes_project.py <in.genes> <distill_dir> <out.genes> [--min-frac 0.3] [--gap 0.5] [--into-annotated]
  --into-annotated（11-20。cli の --gene-sets annot,proj）: 注釈のあるパス（参照の sample 以外）にも写す。写しは gene.gset = 2 で、
    viewer の Genes の Projection／Both でだけ出る（既定の組 Annotation には入らない）。genevar_build.py はこの写しで、株の注釈と参照の写しを比べる

- 注釈のあるパス（参照）のトークン位置を各ノードに付け（refpos[dense] = 参照の何番目のトークンか、最初の出現）、
  注釈の無いパスのトークンを参照の位置に引き直す。遺伝子 [s0, e0) は、その位置が範囲に入るトークンの連なりとして各パスに現れる。
- 連なりは、パス上で遺伝子の長さの gap 倍（最小 200 トークン）以内の隙間なら繋ぐ。連なりが 1 本のパスに 2 つ以上あれば 2 コピー。
- 写した遺伝子の一致率 frac ＝ 連なりの中で参照の遺伝子と共有するノードの bp ÷ 参照の遺伝子の bp。min-frac 未満は捨てる。
- 子（CDS・エキソン・UTR）は最長の転写産物だけ写す（行数を抑えるため）。
- 出力は入力の全表に行を足したもの。足した gene には proj 列（写した元の gid）と frac 列を付ける（元の注釈は proj = NULL）。
  11-20 seqio: 入力の複製＋追記＋Lustre 上の VACUUM をやめ、ノードローカル（--tmp）の新しいファイルに表を 1 つずつ主キーの順に書いて、
  二次索引は最後に張り、Lustre へ写す。--gcol-out で遺伝子の列ファイル（gcol.py）も書く
"""
import sys, os, shutil, sqlite3, argparse, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cds_rules import pick_parent
from pathnames import resolve_ref_distill, sample_of
from trav_arrays import NpyRange

def compute(cur, distill, ref_key="", into_annotated=False, min_frac=0.3, gap_frac=0.5, log=print, range_of=None, attrs_fn=None, feat_src=None):
    """写しを計算する（.genes は読むだけ）。range_of(写す元の pid の list) → (gid の範囲, fid の範囲)（両端含む）を渡すと、
    写す元の遺伝子・子をその範囲の行からだけ読む（11-24 genes_build.py: 写す元のパスの注釈ファイルの行の範囲。索引の無い新しい .genes を全部読まない）。
    戻り値 dict: out_g, out_gt, out_f, out_ft（足す行）, unanch, ref_pids, nproj, ncopy2, next_ext, next_gid, next_fid"""
    p_off = np.load(distill + "/p_off.npy"); p_names = open(distill + "/p_names.txt").read().splitlines()
    # genes-v3 G2: p_tok・p_ori は mmap でなくパスごとに pread（NpyRange）。mmap だと全ゲノム v2 の p_tok（153 GB）・p_ori（38 GB）が
    #   仮想メモリに数えられ、genes 段の仮想の山（200 GB）の一因だった。読む値は同じ
    p_tok = NpyRange(distill + "/p_tok.npy"); p_ori = NpyRange(distill + "/p_ori.npy")
    id_map = NpyRange(distill + "/id_map.npy")   # 長さだけ使う
    s_id = np.load(distill + "/s_id.npy"); s_bp = np.load(distill + "/s_bp.npy")
    N = len(id_map)
    bp_of = np.zeros(N + 1, np.int64)                      # dense（1 始まり）→ bp。s_bp は S 行の順、s_id はその行の dense id
    bp_of[s_id.astype(np.int64)] = s_bp
    log(f"ノード {N:,} パス {len(p_names):,}")

    # 11-20 seqio §3.2: 入力は読み取りだけ。出力は最後にノードローカルの新しいファイルへ表ごとに主キーの順に書き、Lustre へ写す
    #   （以前は入力を複製して行を足し、Lustre の上で VACUUM していた＝ファイル全体を 3 回書いていた）
    cols = [r[1] for r in cur.execute("PRAGMA table_info(gene)")]
    ref_pids = sorted(r[0] for r in cur.execute("SELECT DISTINCT pid FROM gene"))
    # 11-18: 注釈のあるパス（genes_build.py の path_gff）には写さない。写す元は参照の sample のパス（参照に注釈が無ければ注釈のある全パス）。
    #   以前は遺伝子の無いパス全部へ、遺伝子のある全パスから写していた（全株に注釈があると、遺伝子の無い小さなコンティグに株の数だけ重なった写しが付く）
    annotated = set()
    if cur.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='path_gff'").fetchone():
        annotated = {r[0] for r in cur.execute("SELECT pid FROM path_gff")}
        REF, _why = resolve_ref_distill(distill, ref_key or None)
        rp_ = [p for p in ref_pids if sample_of(p_names[p]).lower() == REF.lower()]
        if rp_ and len(rp_) < len(ref_pids): log(f"写す元は参照 {REF} のパス {len(rp_)} 本（注釈のある他のパス {len(ref_pids) - len(rp_)} 本は写す元にしない）")
        if rp_: ref_pids = rp_
    log(f"写す元のパス {ref_pids[:20]}{' …' if len(ref_pids) > 20 else ''}、注釈のあるパス {len(annotated):,}（そこには写さない）")

    _rin = ",".join(str(int(p)) for p in ref_pids) or "-1"   # 写す元のパスの遺伝子だけ読む（11-18: 全株に注釈があると他の行は数百万）
    gid_range, fid_range = range_of(ref_pids) if (range_of and ref_pids) else (None, None)
    # 範囲があるとき（索引をまだ張っていない新しい .genes）は、外側を gene・feature に固定して rowid の範囲で読む（CROSS JOIN）。
    #   普通の JOIN だと SQLite が gene_tok・feature_tok（2 億行）を外側に全部読む計画を選んだ（全ゲノムで 5 分以上、以前は 12 秒）
    _gr = f" AND g.gid BETWEEN {int(gid_range[0])} AND {int(gid_range[1])} AND k.gid BETWEEN {int(gid_range[0])} AND {int(gid_range[1])}" if gid_range else ""
    _fr = f" AND f.fid BETWEEN {int(fid_range[0])} AND {int(fid_range[1])} AND t.fid BETWEEN {int(fid_range[0])} AND {int(fid_range[1])}" if fid_range else ""
    _gj = "CROSS JOIN" if gid_range else "JOIN"; _fj = "CROSS JOIN" if fid_range else "JOIN"
    _fr2 = f" AND fid BETWEEN {int(fid_range[0])} AND {int(fid_range[1])}" if fid_range else ""
    genes = cur.execute(f"SELECT g.gid, g.pid, g.start, g.end, g.strand, g.type, g.name, g.locus, g.product, g.pseudo, k.s0, k.e0, k.so, k.eo FROM gene g {_gj} gene_tok k ON k.gid = g.gid WHERE g.pid IN ({_rin}){_gr} ORDER BY g.gid").fetchall()
    log(f"写す元の遺伝子を読んだ {len(genes):,}（gid の範囲 {gid_range}）")
    # 子: 遺伝子ごとに最長の転写産物（CDS があれば CDS の bp、無ければエキソンの bp が最大の親）
    if feat_src is not None:   # genes-v3 .genes format 6: 子は fcol の塊から（gid の範囲の塊だけ。行・並びは下の問い合わせと同じ。gid の無い行は写しに使わないので含めない）
        feats = feat_src.feats(set(int(p) for p in ref_pids), fid_range, gid_range, ('CDS', 'exon', 'five_prime_UTR', 'three_prime_UTR'))
    else:
        feats = cur.execute(f"SELECT f.fid, f.gid, f.type, f.parent, f.phase, f.strand, f.start, f.end, t.s0, t.e0, t.so, t.eo FROM feature f {_fj} feature_tok t ON t.fid = f.fid WHERE f.pid IN ({_rin}){_fr} AND f.type IN ('CDS','exon','five_prime_UTR','three_prime_UTR') ORDER BY f.fid").fetchall()
    log(f"写す元の子を読んだ {len(feats):,}（fid の範囲 {fid_range}）")
    # 11-17: CDS のある遺伝子は cds_rules.pick_parent（MANE_Select ＞ Ensembl_canonical ＞ CDS の bp、LoF・NMD・_NF の転写産物を除く）で選ぶ。
    #   genelof_build.py・trav.ts の travGeneLof と同じ規則（写しと元の遺伝子で同じ転写産物を比べる）
    cds_attrs = {}
    if attrs_fn is None:
        cq = cur.execute(f"SELECT gid, parent, attrs FROM feature WHERE pid IN ({_rin}){_fr2} AND type IN ('CDS','cds') ORDER BY fid").fetchall()
    else:   # 11-24 .genes format 5: attrs は GFF の行の塊（gffstore）から。最初の行だけ使うので、(gid, parent) ごとの最初の fid だけ引く
        first = {}
        for fid_, gid_, par_ in (feat_src.cds(set(int(p) for p in ref_pids), fid_range, gid_range) if feat_src is not None else
                                 cur.execute(f"SELECT fid, gid, parent FROM feature WHERE pid IN ({_rin}){_fr2} AND type IN ('CDS','cds') ORDER BY fid")):
            first.setdefault((gid_, par_), fid_)
        am = attrs_fn(first.values())
        cq = [(g_, p_, am.get(f_)) for (g_, p_), f_ in first.items()]
    for gid_, par_, at_ in cq:
        cds_attrs.setdefault((gid_, par_), at_ or "")
    byg = {}
    for f in feats: byg.setdefault(f[1], []).append(f)
    kids = {}
    for gid, fs in byg.items():
        score = {}
        for f in fs:
            k = f[3]; s = score.get(k, [0, 0]); (s.__setitem__(0, s[0] + f[7] - f[6] + 1) if f[2] == 'CDS' else s.__setitem__(1, s[1] + f[7] - f[6] + 1)); score[k] = s
        if any(v[0] > 0 for v in score.values()):
            order = []
            for f in fs:
                if f[2] == 'CDS' and f[3] not in order: order.append(f[3])
            best = pick_parent(order, {k: v[0] for k, v in score.items()}, {k: cds_attrs.get((gid, k), "") for k in order})
        else:
            best = max(score, key=lambda k: (score[k][0], score[k][1]))
        kids[gid] = [f for f in fs if f[3] == best]
    log(f"遺伝子 {len(genes):,}、子（最長の転写産物）{sum(len(v) for v in kids.values()):,}")

    next_gid = (cur.execute("SELECT max(gid) FROM gene").fetchone()[0] or 0) + 1   # 11-17: 遺伝子 0 件（seqid が合わない等）で None + 1 になって落ちた
    next_fid = (feat_src.max_fid() if feat_src is not None else (cur.execute("SELECT max(fid) FROM feature").fetchone()[0] or 0)) + 1
    out_g, out_gt, out_f, out_ft = [], [], [], []
    unanch = {}   # 写しの gid → 端を決められなかった CDS の端の数
    nproj = 0; ncopy2 = 0; next_ext = [0, 0]   # 端を参照に無いノードまで広げた数（遺伝子, 子）
    # 各パスが共有する参照パスを先に 1 回の走査で調べ、参照ごとの内側のループをそのパスだけにする（11-02）。以前は参照ごとに全パスのトークンを読み、
    # 計算量が 参照パス数 × 全トークン数（全ゲノムは参照 24 本以上・トークン 44 億）。ノードと、それを含む参照パスの組を全部持つ（参照どうしの共有も落とさない）
    touch = [[] for _ in ref_pids]   # 参照ごとの、ノードを共有するパス
    refset = set(ref_pids)
    if 0 < len(ref_pids) <= 64:
        # 11-03: ノード → 含む参照パスのビット（uint64）。各パスは自分のトークンのビットの OR を 1 回取るだけ（全ゲノムで 63 分 → 数分。
        #   以前はパスごとに np.unique と、共有ノードごとの Python の範囲の連結だった）
        rmask = np.zeros(N + 1, np.uint64)
        for k_, rp in enumerate(ref_pids):
            u_ = np.unique(np.asarray(p_tok[int(p_off[rp]):int(p_off[rp + 1])]).astype(np.int64)); rmask[u_] |= np.uint64(1 << k_)
        for pi in range(len(p_names)):
            if pi in refset or (pi in annotated and not into_annotated): continue
            pa, pb = int(p_off[pi]), int(p_off[pi + 1])
            if pb - pa < 50: continue
            bits = int(np.bitwise_or.reduce(rmask[np.asarray(p_tok[pa:pb])]))
            k_ = 0
            while bits:
                if bits & 1: touch[k_].append(pi)
                bits >>= 1; k_ += 1
    else:
        pr_n, pr_r = [], []
        for k_, rp in enumerate(ref_pids):
            u_ = np.unique(np.asarray(p_tok[int(p_off[rp]):int(p_off[rp + 1])]).astype(np.int64)); pr_n.append(u_); pr_r.append(np.full(u_.size, k_, np.int64))
        pr_n = np.concatenate(pr_n) if pr_n else np.zeros(0, np.int64); pr_r = np.concatenate(pr_r) if pr_r else np.zeros(0, np.int64)
        o_ = np.lexsort((pr_r, pr_n)); pr_n = pr_n[o_]; pr_r = pr_r[o_]
        for pi in range(len(p_names)):
            if pi in refset or (pi in annotated and not into_annotated): continue
            pa, pb = int(p_off[pi]), int(p_off[pi + 1])
            if pb - pa < 50 or pr_n.size == 0: continue
            u_ = np.unique(np.asarray(p_tok[pa:pb]).astype(np.int64)); lo_ = np.searchsorted(pr_n, u_, "left"); hi_ = np.searchsorted(pr_n, u_, "right"); m_ = hi_ > lo_
            if not m_.any(): continue
            rs = np.unique(np.concatenate([pr_r[a_:b_] for a_, b_ in zip(lo_[m_], hi_[m_])])) if m_.sum() < 64 else np.unique(pr_r[np.concatenate([np.arange(a_, b_) for a_, b_ in zip(lo_[m_], hi_[m_])])])
            for k_ in rs.tolist(): touch[k_].append(pi)
    log(f"参照を共有するパス {sum(len(v) for v in touch):,}（参照 {len(ref_pids)} 本）")
    for k_ref, rp in enumerate(ref_pids):
        ra, rb = int(p_off[rp]), int(p_off[rp + 1]); rtok = np.asarray(p_tok[ra:rb]).astype(np.int64); rori = np.asarray(p_ori[ra:rb])
        refpos = np.full(N + 1, -1, np.int64); order = np.arange(rtok.size)[::-1]; refpos[rtok[order]] = order   # 最初の出現
        gs = [g for g in genes if g[1] == rp]
        gs_s0 = np.array([g[10] for g in gs]); gs_e0 = np.array([g[11] for g in gs])
        gbp = np.array([int(bp_of[rtok[g[10]:g[11]]].sum()) for g in gs], np.int64)
        for pi in touch[k_ref]:
            pa, pb = int(p_off[pi]), int(p_off[pi + 1])
            if pb - pa < 50: continue
            t = np.asarray(p_tok[pa:pb]).astype(np.int64); r = refpos[t]; m = np.flatnonzero(r >= 0)
            if m.size == 0: continue
            rr = r[m]; srt = np.argsort(rr, kind="stable"); rr_s = rr[srt]; m_s = m[srt]
            lo = np.searchsorted(rr_s, gs_s0, "left"); hi = np.searchsorted(rr_s, gs_e0, "left")
            oo = np.asarray(p_ori[pa:pb])
            for gi in np.flatnonzero(hi > lo):
                g = gs[gi]; idx = np.sort(m_s[lo[gi]:hi[gi]]); glen = g[11] - g[10]; gap = max(200, int(gap_frac * glen))
                brk = np.flatnonzero(np.diff(idx) > gap); starts = np.concatenate(([0], brk + 1)); ends = np.concatenate((brk + 1, [idx.size]))
                # 11-17: 隙間で割れた連なりのうち、参照の位置が重ならず同じ向きに続くもの（遺伝子の中の大きな挿入）は 1 つの写しにつなぐ
                #   （以前は遺伝子が 2 つの部分的な写しに割れ、どちらも CDS の片が欠けて fs・trunc に見えていた）
                if len(starts) > 1:
                    ms, me = [int(starts[0])], [int(ends[0])]; gdir = 0
                    for s_, e_ in zip(starts[1:], ends[1:]):
                        pa_ = r[idx[ms[-1]:me[-1]]]; nb_ = r[idx[s_:e_]]
                        step = 1 if pa_.max() < nb_.min() else -1 if pa_.min() > nb_.max() else 0
                        sg_ = int(np.sign(np.sign(np.diff(nb_)).sum())) if nb_.size >= 2 else 0
                        sa_ = int(np.sign(np.sign(np.diff(pa_)).sum())) if pa_.size >= 2 else 0
                        if step != 0 and (gdir in (0, step)) and sg_ in (0, step) and sa_ in (0, step):
                            me[-1] = int(e_); gdir = step
                        else:
                            ms.append(int(s_)); me.append(int(e_)); gdir = 0
                    starts, ends = np.array(ms), np.array(me)
                copies = []
                for s_, e_ in zip(starts, ends):
                    ii = idx[s_:e_]; fr = float(bp_of[t[ii]].sum()) / max(1, gbp[gi])
                    if fr >= min_frac: copies.append((ii, min(fr, 1.0)))
                if len(copies) >= 2: ncopy2 += 1
                for ii, fr in copies:
                    s0, e0 = int(ii.min()), int(ii.max()) + 1
                    # 向き: 参照と同じ向きに読む位置の増減（参照位置の並びが増えれば同じ向き）
                    rseq = r[ii]; same = (np.sign(np.diff(rseq)).sum() >= 0) if ii.size >= 2 else (oo[ii[0]] == rori[r[ii[0]]])
                    strand = g[4] if same else ('-' if g[4] == '+' else '+' if g[4] == '-' else g[4])
                    ngid = next_gid; next_gid += 1; nproj += 1
                    out_g.append((ngid, pi, g[2], g[3], strand, g[5], g[6], g[7], g[8], g[9], None, g[0], round(fr, 3), 2 if pi in annotated else 1))
                    # 境界のノードが参照と同じなら参照のオフセット（格納向き）、違えばノード全体（ウォークの向きで先頭／末尾 → 格納向きに直す）
                    def full0(k): L_ = int(bp_of[t[k]]); return 0 if oo[k] else max(0, L_ - 1)
                    def full1(k): L_ = int(bp_of[t[k]]); return max(0, L_ - 1) if oo[k] else 0
                    # 逆向きの写し（コンティグが参照と逆）は、ウォークの先頭が参照の末尾に当たるので、参照の末尾のノード・オフセットと比べる（オフセットは格納向きなのでそのまま使える）
                    def bnd(k, rk_same, off_same, rk_rev, off_rev, full):
                        if same and t[k] == rk_same: return off_same
                        if (not same) and t[k] == rk_rev: return off_rev
                        return full(k)
                    # 11-06: 端が参照に無いノード 1 つで置き換わっている（SNP・端の小さな indel）ときは、そのノードまで広げる。
                    #   条件: 写しの端の内側のトークンが参照の端の 1 つ内側、パス上の 1 つ外が参照に無いノード、2 つ外が参照の端の 1 つ外。
                    #   長さが参照の端のノードと同じならオフセットを引き継ぎ（ウォーク上の位置で）、違えばノード全体。
                    #   以前は端のノードが欠け、CDS の長さが 3 の倍数でなく変わって、ただの SNP がフレームシフトに見えていた（fly16 で fs の大半）
                    nt = t.size
                    def ext(k, start, rs0, re0, rso, reo):
                        if same: rb, rof, inner, outer = (rs0, rso, rs0 + 1, rs0 - 1) if start else (re0 - 1, reo, re0 - 2, re0)
                        else:    rb, rof, inner, outer = (re0 - 1, reo, re0 - 2, re0) if start else (rs0, rso, rs0 + 1, rs0 - 1)
                        d = -1 if start else 1; k1, k2 = k + d, k + 2 * d
                        if re0 - rs0 < 2 or k2 < 0 or k2 >= nt or r[k] != inner or r[k1] >= 0 or r[k2] != outer: return None
                        L_, Lr = int(bp_of[t[k1]]), int(bp_of[rtok[rb]])
                        if L_ != Lr or rof is None: return k1, (full0(k1) if start else full1(k1))
                        w = rof if rori[rb] else Lr - 1 - rof
                        if not same: w = L_ - 1 - w
                        return k1, (w if oo[k1] else L_ - 1 - w)
                    so = bnd(s0, rtok[g[10]], g[12], rtok[g[11] - 1], g[13], full0); eo = bnd(e0 - 1, rtok[g[11] - 1], g[13], rtok[g[10]], g[12], full1)
                    x_ = ext(s0, True, g[10], g[11], g[12], g[13])
                    if x_: s0, so = x_[0], x_[1]; next_ext[0] += 1
                    x_ = ext(e0 - 1, False, g[10], g[11], g[12], g[13])
                    if x_: e0, eo = x_[0] + 1, x_[1]; next_ext[0] += 1
                    out_gt.append((ngid, s0, e0, so, eo))
                    # 11-17: 子の端の一般化。端の塩基のノードが写しに無いとき、端の内側で最初に共有するノード（内の錨）から、参照の塩基数だけ外へ延ばした
                    #   位置を端とする（内の錨と端の間に indel は無いとみなす。間の差は端の外＝イントロン・UTR 側に置く）。外側で最初に共有するノード（外の錨）
                    #   か、パスの端までに、延ばすだけの塩基が写しに無いとき（端の欠失・コンティグの端）だけ端は決められない＝unanch に数える
                    #   （genelof_build.py が partial にする）。以前の ext は 1 ノードの置換だけ、11-17 の初版は内外の錨の間が同じ bp のときだけだった
                    def anchor(k, start, rs0, re0, rso, reo):
                        d = -1 if start else 1; dr = d if same else -d
                        rb, rof = (rs0, rso) if (start == same) else (re0 - 1, reo)
                        if rof is None: return None
                        rk = int(r[k])
                        if rk < 0 or (rk - rb) * (-dr) <= 0: return None
                        ko = k + d; nstep = 0
                        while 0 <= ko < nt and r[ko] < 0 and nstep < 5000: ko += d; nstep += 1
                        if 0 <= ko < nt and r[ko] >= 0 and (int(r[ko]) - rb) * dr <= 0: return None   # 外の錨が端より内側（並びが崩れている）
                        lo_c, hi_c = (max(ko, -1) + 1, k) if d < 0 else (k + 1, min(ko, nt))
                        cbp = int(bp_of[t[lo_c:hi_c]].sum())   # 内の錨の外側で、写しが持つ共有しない塩基（外の錨かパスの端まで）
                        js = np.arange(rk + dr, rb, dr) if rk + dr != rb else np.zeros(0, np.int64)
                        D = int(bp_of[rtok[js]].sum()) if js.size else 0
                        Lb = int(bp_of[rtok[rb]]); w = rof if rori[rb] else Lb - 1 - rof
                        D += w if dr > 0 else Lb - 1 - w
                        if D >= cbp: return None
                        kk = k + d
                        while True:
                            Lk = int(bp_of[t[kk]])
                            if D < Lk: break
                            D -= Lk; kk += d
                        wc = D if d > 0 else Lk - 1 - D
                        return kk, (wc if oo[kk] else Lk - 1 - wc)
                    # 子: 参照の範囲 [cs0, ce0) に引き直されるトークン（この写しの中）の最小〜最大
                    for f in kids.get(g[0], []):
                        sel = ii[(rseq >= f[8]) & (rseq < f[9])]
                        if sel.size == 0: continue
                        nfid = next_fid; next_fid += 1
                        out_f.append((nfid, pi, f[2], f[3], f[4], strand, f[6], f[7], ngid))
                        k0_, k1_ = int(sel.min()), int(sel.max())
                        fo0 = bnd(k0_, rtok[f[8]], f[10], rtok[f[9] - 1], f[11], full0); fo1 = bnd(k1_, rtok[f[9] - 1], f[11], rtok[f[8]], f[10], full1)
                        ex0 = t[k0_] == (rtok[f[8]] if same else rtok[f[9] - 1]); ex1 = t[k1_] == (rtok[f[9] - 1] if same else rtok[f[8]])
                        if not ex0:
                            x_ = anchor(k0_, True, f[8], f[9], f[10], f[11])
                            if x_: k0_, fo0 = x_[0], x_[1]; next_ext[1] += 1
                            elif f[2] == 'CDS': unanch[ngid] = unanch.get(ngid, 0) + 1
                        if not ex1:
                            x_ = anchor(k1_, False, f[8], f[9], f[10], f[11])
                            if x_: k1_, fo1 = x_[0], x_[1]; next_ext[1] += 1
                            elif f[2] == 'CDS': unanch[ngid] = unanch.get(ngid, 0) + 1
                        out_ft.append((nfid, k0_, k1_ + 1, fo0, fo1))
        log(f"参照 {p_names[rp]}: 写し {nproj:,}（累計）")
    return dict(out_g=out_g, out_gt=out_gt, out_f=out_f, out_ft=out_ft, unanch=unanch, ref_pids=ref_pids, nproj=nproj, ncopy2=ncopy2,
                next_ext=next_ext, next_gid=next_gid, next_fid=next_fid)


def main():
    global a
    ap = argparse.ArgumentParser()
    ap.add_argument("genes"); ap.add_argument("distill"); ap.add_argument("out")
    ap.add_argument("--min-frac", type=float, default=0.3); ap.add_argument("--gap", type=float, default=0.5)
    ap.add_argument("--into-annotated", action="store_true", help="注釈のあるパスにも参照の遺伝子を写す（--gene-sets annot,proj。gene.gset = 2。viewer で注釈と写しを比べる・genevar_build.py の物差し A）")
    ap.add_argument("--gcol-out", default="", help="遺伝子の列ファイル（gcol.py。genelof・genevar・genex が順に読む）も書く")
    ap.add_argument("--tmp", default=os.environ.get("TMPDIR", ""), help="新しい .genes を書く場所（ノードローカル。既定 $TMPDIR）")
    ap.add_argument("--ref-key", default="", help="写す元の参照の sample（既定は pathnames.resolve_ref の規則）。.genes に path_gff があるときだけ使う")
    a = ap.parse_args()
    T0 = time.time()
    def log(m): print(f"[{time.time()-T0:7.1f}s] {m}", flush=True)

    con = sqlite3.connect(f"file:{a.genes}?mode=ro", uri=True); cur = con.cursor()
    if cur.execute("SELECT 1 FROM sqlite_master WHERE name = 'gffblk'").fetchone():
        sys.exit("genes_project.py の CLI は format 4 の .genes（genes_build.py --format 4）を入力にする。format 5 は genes_build.py --project で写しまで作る")
    R = compute(cur, a.distill, a.ref_key, a.into_annotated, a.min_frac, a.gap, log)
    out_g, out_gt, out_f, out_ft, unanch, ref_pids, nproj, ncopy2, next_ext = (R[k] for k in ("out_g", "out_gt", "out_f", "out_ft", "unanch", "ref_pids", "nproj", "ncopy2", "next_ext"))

    # ---- 出力: 新しいファイル（ノードローカル）に、表を 1 つずつ主キーの順に書く。足す行の id は元の最大より大きいので、元の行の後ろに付ければ順になる ----
    import tempfile
    tdir = tempfile.mkdtemp(prefix="genes_project.", dir=a.tmp or None)
    tmpdb = os.path.join(tdir, "out.genes")
    o = sqlite3.connect(tmpdb, uri=True); o.execute("PRAGMA journal_mode=OFF"); o.execute("PRAGMA synchronous=OFF")
    o.execute(f"ATTACH DATABASE 'file:{os.path.abspath(a.genes)}?mode=ro' AS src")
    objs = cur.execute("SELECT type, name, sql FROM sqlite_master WHERE sql IS NOT NULL ORDER BY rowid").fetchall()
    tabs = [(n, q) for t, n, q in objs if t == "table" and not n.startswith("sqlite_")]
    adds = {"gene": out_g, "gene_tok": out_gt, "feature": out_f, "feature_tok": out_ft}
    for name, sql in tabs:
        if name == "gene_qc": continue   # 作り直す（以前も DROP して作っていた）
        o.execute(sql)
        tcols = [r[1] for r in cur.execute(f'PRAGMA table_info("{name}")')]
        if name == "gene":
            # 以前と同じ ALTER（sqlite_master の sql が同じになる）。gset … 0 = 元の注釈、1 = 注釈の無いパスへの写し（既定の遺伝子の組に入る）、
            #   2 = 注釈のあるパスへの写し（--into-annotated。写しの組だけ）
            if "proj" not in tcols: o.execute("ALTER TABLE gene ADD COLUMN proj INTEGER"); o.execute("ALTER TABLE gene ADD COLUMN frac REAL")
            if "gset" not in tcols: o.execute("ALTER TABLE gene ADD COLUMN gset INTEGER")
            ocols = [r[1] for r in o.execute('PRAGMA table_info("gene")')]
            sel = ", ".join(("coalesce(gset, 0)" if c == "gset" else c) if c in tcols else ("0" if c == "gset" else "NULL") for c in ocols)
            o.execute(f"INSERT INTO main.gene({', '.join(ocols)}) SELECT {sel} FROM src.gene ORDER BY rowid")
            o.executemany("INSERT INTO main.gene(gid, pid, start, end, strand, type, name, locus, product, pseudo, fid, proj, frac, gset) VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?)", out_g)
            continue
        qc = ", ".join(f'"{c}"' for c in tcols)
        o.execute(f'INSERT INTO main."{name}"(rowid, {qc}) SELECT rowid, {qc} FROM src."{name}" ORDER BY rowid')
        if name == "gene_tok": o.executemany("INSERT INTO main.gene_tok VALUES (?,?,?,?,?)", out_gt)
        elif name == "feature": o.executemany("INSERT INTO main.feature(fid, pid, type, parent, phase, strand, start, end, gid) VALUES (?,?,?,?,?,?,?,?,?)", out_f)
        elif name == "feature_tok": o.executemany("INSERT INTO main.feature_tok VALUES (?,?,?,?,?)", out_ft)
        o.commit()
    log(f"表を書いた（{len(tabs)} 表）")
    # 11-17: 写しの点検（genelof_build.py・trav.ts が読む）。unanch … 端を決められなかった CDS の端の数（> 0 なら機能喪失の目安は partial）
    o.execute("CREATE TABLE gene_qc(gid INTEGER PRIMARY KEY, unanch INT)")
    o.executemany("INSERT INTO gene_qc VALUES (?,?)", sorted(unanch.items()))
    o.execute("INSERT OR REPLACE INTO meta VALUES ('projected', ?)", (f"{nproj} genes from pids {ref_pids}, min_frac {a.min_frac}, {time.strftime('%Y-%m-%d %H:%M')}",))
    o.execute("INSERT OR REPLACE INTO meta VALUES ('gene_sets', ?)", ("annot,proj" if a.into_annotated else "annot",))
    o.commit()
    for t, n, q in objs:   # 二次索引は最後に張る
        if t == "index" and not n.startswith("sqlite_"): o.execute(q)
    o.commit(); o.execute("DETACH DATABASE src"); o.close(); con.close()
    log("索引を張った")
    if a.gcol_out:
        import gcol
        gcol.save(gcol.build(tmpdb, log), a.gcol_out)
        log(f"→ {a.gcol_out}（{os.path.getsize(a.gcol_out) / 1e9:.2f} GB）")
    shutil.copyfile(tmpdb, a.out + ".copying"); os.replace(a.out + ".copying", a.out)
    shutil.rmtree(tdir, ignore_errors=True)
    log(f"端を参照に無いノードまで広げた: 遺伝子の端 {next_ext[0]:,}、子の端 {next_ext[1]:,}")
    log(f"写した遺伝子 {nproj:,}（2 コピー以上の遺伝子×パス {ncopy2:,}）子 {len(out_f):,} → {a.out} ({os.path.getsize(a.out)/1e6:.0f} MB)")


if __name__ == "__main__":
    main()
