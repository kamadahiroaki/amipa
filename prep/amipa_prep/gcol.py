#!/usr/bin/env python3
"""遺伝子の列ファイル（gcol。2026-11-20 seqio §3.2）。genelof・genevar・genex が .genes を SQL の結合（feature ⋈ feature_tok、
gene ⋈ gene_tok）で読む代わりに、これを順に読む。

作り方:
  - genes_project.py --gcol-out <path>: .genes を新しいファイルとして書き直した直後に、ノードローカルの新しいファイルから作る
  - 古い .genes からは `gcol.py <db>.genes <out>`（表を 1 つずつ rowid の順に 1 回だけ読む。結合はしない）
  - 読む側（load）は --gcol が無ければ .genes から同じものをメモリに作る（ファイルは書かない）

中身（npz、無圧縮。読む側は要る配列だけを順に読む）:
  feature 側（fid の順。種類が CDS・exon・UTR の行で、gid があり feature_tok のある行だけ）:
    f_fid, f_gid, f_par（parent、無ければ -1）, f_pid, f_s0, f_e0, f_so, f_eo（無ければ 0）, f_start, f_end（無ければ 0）,
    f_ty（0 CDS・1 exon・2 UTR）, f_phase（数字で始まれば CAST、他は -1）, f_strand（1 + / -1 − / 0）
    以前の SQL（genelof・genevar・genex の cq）の coalesce・CASE と同じ値にする
  gene 側（gid の順。gene の全行）:
    g_gid, g_pid, g_strand（1 + / -1 − / 0）, g_proj, g_orth（無ければ -1）, g_pseudo（NULL は 0）, g_gset（NULL・列なしは -1）,
    g_s0, g_e0（gene_tok。無ければ -1、g_has_tok = 0）, g_unanch（gene_qc。無ければ 0）
  Sec の行（stop_codon_redefined_as_selenocysteine、gid のあるもの）: s_gid, s_par
  親ごとの印（元の注釈＝proj の無い遺伝子の CDS の、(gid, parent) ごとに fid の順で最初の行の attrs から。cds_rules と同じ規則）:
    a_gid, a_par, a_excl, a_pr（tx_rank）, a_pseudo（attrs の pseudo=true）, a_partial, a_sec（transl_except の Sec・tag の selenocysteine）, a_t11
  転写産物（format 2。CDS の親の行）: t_fid, t_ioff・t_itxt（feature.id）, t_soff・t_stxt（attrs の source_transcript。CAT の注釈が写した元の参照の転写産物）
  CAT の属性（genevar の B。CDS の親になっている行の attrs に proper_orf= か transcript_class= があるもの）:
    c_fid, c_off, c_txt（genevar の CATK の要約を utf-8 でつなげたもの）
  meta（JSON の文字列）: has_proj, has_orth, has_gset, max_gid, max_fid, n_gene, n_feat（作ったときの .genes。読む側が照合する）
"""
import json, os, sqlite3, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cds_rules import tx_rank, ann_flags, kv

FORMAT = 2   # 2: 転写産物の id と CAT の source_transcript（t_*）
TY = {"CDS": 0, "cds": 0, "exon": 1, "five_prime_UTR": 2, "three_prime_UTR": 2, "UTR": 2, "stop_codon_redefined_as_selenocysteine": 3}
CATK = ("frameshift", "valid_start", "valid_stop", "proper_orf", "transcript_class", "transcript_modes")


def cat_summary(at):
    """genevar の B の CAT の属性の要約（以前の genevar_build と同じ式）。対象でなければ None"""
    if at and ("proper_orf=" in at or "transcript_class=" in at):
        return ";".join(f"{k}={kv(at, k)}" for k in CATK if kv(at, k))
    return None


def _fetch(cur, ncol, dtype=np.int64, chunk=500000):
    parts = []
    while True:
        rs = cur.fetchmany(chunk)
        if not rs: break
        parts.append(np.array(rs, dtype).reshape(-1, ncol))
    return np.concatenate(parts) if parts else np.zeros((0, ncol), dtype)


def build(genes, log=print):
    """.genes から gcol の配列（dict）を作る。各表を 1 回だけ、rowid の順に読む（結合しない）"""
    t0 = time.time()
    g = sqlite3.connect(f"file:{genes}?mode=ro", uri=True)
    gcols = {c[1] for c in g.execute("PRAGMA table_info(gene)")}
    has_proj = "proj" in gcols; has_orth = "orth" in gcols; has_gset = "gset" in gcols
    tabs = {r[0] for r in g.execute("SELECT name FROM sqlite_master WHERE type='table'")}
    # gene（gid の順）
    G = _fetch(g.execute(
        "SELECT gid, coalesce(pid, -1), CASE strand WHEN '+' THEN 1 WHEN '-' THEN -1 ELSE 0 END, "
        f"{'coalesce(proj, -1)' if has_proj else '-1'}, {'coalesce(orth, -1)' if has_orth else '-1'}, coalesce(pseudo, 0), "
        f"{'coalesce(gset, -1)' if has_gset else '-1'} FROM gene ORDER BY gid"), 7)
    T = _fetch(g.execute("SELECT gid, s0, e0 FROM gene_tok ORDER BY gid"), 3)
    gid = G[:, 0]
    s0 = np.full(len(G), -1, np.int64); e0 = np.full(len(G), -1, np.int64); has_tok = np.zeros(len(G), np.int8)
    if len(T):
        k = np.searchsorted(gid, T[:, 0]); ok = (k < len(gid)) & (gid[np.minimum(k, len(gid) - 1)] == T[:, 0])
        s0[k[ok]] = T[ok, 1]; e0[k[ok]] = T[ok, 2]; has_tok[k[ok]] = 1
    unanch = np.zeros(len(G), np.int64)
    if "gene_qc" in tabs:
        Q = _fetch(g.execute("SELECT gid, coalesce(unanch, 0) FROM gene_qc ORDER BY gid"), 2)
        if len(Q):
            k = np.searchsorted(gid, Q[:, 0]); ok = (k < len(gid)) & (gid[np.minimum(k, len(gid) - 1)] == Q[:, 0]); unanch[k[ok]] = Q[ok, 1]
    log(f"[gcol] gene {len(G):,}（gene_tok {len(T):,}） {time.time() - t0:.1f}s")
    proj_ids = set(gid[G[:, 3] >= 0].tolist()) if has_proj else set()
    # feature（fid の順、1 回の走査。attrs は CDS の親ごとの最初の行と、CAT の属性のある行だけ使う）
    fq = ("SELECT fid, gid, type, coalesce(parent, -1), coalesce(pid, -1), coalesce(start, 0), coalesce(end, 0), "
          "CASE WHEN phase GLOB '[0-9]*' THEN CAST(phase AS INT) ELSE -1 END, CASE strand WHEN '+' THEN 1 WHEN '-' THEN -1 ELSE 0 END, attrs, id "
          "FROM feature ORDER BY fid")
    parts = []; aflag = {}; catc = {}; cds_par = set(); sec = []; txid = {}
    cur = g.execute(fq)
    while True:
        rs = cur.fetchmany(200000)
        if not rs: break
        rows = []   # 塊ごとに numpy へ（全ゲノムの 4,970 万行を Python の組で持たない）
        for fid, gid_, typ, par, pid, st, en, ph, sd, at, fid_s in rs:
            ty = TY.get(typ)
            if at:
                c = cat_summary(at)
                if c is not None: catc[fid] = c
            if ty is None and (fid_s or (at and "source_transcript=" in at)):   # 転写産物など子でない行: id と CAT の元の転写産物（後で CDS の親だけ残す）
                txid[fid] = (fid_s or "", kv(at, "source_transcript") if at else "")
            if ty is None or gid_ is None: continue
            if ty == 3: sec.append((gid_, par)); continue   # Sec の行は feature_tok を問わない（以前の SQL と同じ）
            rows.append((fid, gid_, par, pid, st, en, ty, ph, sd))
            if ty == 0:
                cds_par.add(par)
                if gid_ not in proj_ids and (gid_, par) not in aflag:
                    ex, pr = tx_rank(at or ""); sk, se, t11 = ann_flags(at or "", False)
                    aflag[(gid_, par)] = (ex, pr, sk & 1, (sk >> 2) & 1, se, t11)
        if rows: parts.append(np.array(rows, np.int64).reshape(-1, 9))
    F = np.concatenate(parts) if parts else np.zeros((0, 9), np.int64); del parts
    log(f"[gcol] feature の対象 {len(F):,}、親の印 {len(aflag):,}、CAT の属性 {len(catc):,} {time.time() - t0:.1f}s")
    FT = _fetch(g.execute("SELECT fid, s0, e0, coalesce(so, 0), coalesce(eo, 0) FROM feature_tok ORDER BY fid"), 5)
    k = np.searchsorted(FT[:, 0], F[:, 0]) if len(FT) else np.zeros(len(F), np.int64)
    ok = (k < len(FT)) & (FT[np.minimum(k, max(0, len(FT) - 1)), 0] == F[:, 0]) if len(FT) else np.zeros(len(F), bool)
    F = F[ok]; k = k[ok]; FTk = FT[k]; del FT
    log(f"[gcol] feature_tok と合わせて {len(F):,} {time.time() - t0:.1f}s")
    ak = sorted(aflag); A = np.array([k_ + aflag[k_] for k_ in ak], np.int64).reshape(-1, 8)
    cf = sorted(f for f in catc if f in cds_par)
    enc = [catc[f].encode() for f in cf]
    c_off = np.zeros(len(enc) + 1, np.int64)
    if enc: c_off[1:] = np.cumsum([len(e) for e in enc])
    tf = sorted(f for f in txid if f in cds_par)
    def _pack(xs):
        e = [x.encode() for x in xs]; off = np.zeros(len(e) + 1, np.int64)
        if e: off[1:] = np.cumsum([len(x) for x in e])
        return off, np.frombuffer(b"".join(e), np.uint8).copy()
    t_ioff, t_itxt = _pack([txid[f][0] for f in tf]); t_soff, t_stxt = _pack([txid[f][1] for f in tf])
    meta = dict(format=FORMAT, has_proj=has_proj, has_orth=has_orth, has_gset=has_gset,
                max_gid=int(g.execute("SELECT max(gid) FROM gene").fetchone()[0] or 0), max_fid=int(g.execute("SELECT max(fid) FROM feature").fetchone()[0] or 0),
                n_gene=int(len(G)), n_feat=int(len(F)), built=time.strftime("%Y-%m-%d %H:%M"))
    g.close()
    i32 = np.int32
    return dict(
        f_fid=F[:, 0], f_gid=F[:, 1], f_par=F[:, 2], f_pid=F[:, 3].astype(i32), f_s0=FTk[:, 1], f_e0=FTk[:, 2], f_so=FTk[:, 3], f_eo=FTk[:, 4],
        f_start=F[:, 4], f_end=F[:, 5], f_ty=F[:, 6].astype(np.int8), f_phase=F[:, 7].astype(np.int8), f_strand=F[:, 8].astype(np.int8),
        g_gid=gid, g_pid=G[:, 1].astype(i32), g_strand=G[:, 2].astype(np.int8), g_proj=G[:, 3], g_orth=G[:, 4], g_pseudo=G[:, 5], g_gset=G[:, 6].astype(np.int8),
        g_s0=s0, g_e0=e0, g_has_tok=has_tok, g_unanch=unanch,
        a_gid=A[:, 0], a_par=A[:, 1], a_excl=A[:, 2].astype(np.int8), a_pr=A[:, 3].astype(np.int8), a_pseudo=A[:, 4].astype(np.int8),
        a_partial=A[:, 5].astype(np.int8), a_sec=A[:, 6].astype(np.int8), a_t11=A[:, 7].astype(np.int8),
        s_gid=np.array([x[0] for x in sec], np.int64), s_par=np.array([x[1] for x in sec], np.int64),
        t_fid=np.array(tf, np.int64), t_ioff=t_ioff, t_itxt=t_itxt, t_soff=t_soff, t_stxt=t_stxt,
        c_fid=np.array(cf, np.int64), c_off=c_off, c_txt=np.frombuffer(b"".join(enc), np.uint8).copy(),
        meta=np.array(json.dumps(meta)))


def save(d, path):
    tmp = path + ".tmp.npz"
    np.savez(tmp, **d)
    os.replace(tmp, path)


def check(d, genes):
    """gcol が .genes と食い違っていないか（最大の gid・fid）。食い違えば例外"""
    m = json.loads(str(d["meta"]))
    g = sqlite3.connect(f"file:{genes}?mode=ro", uri=True)
    mg = int(g.execute("SELECT max(gid) FROM gene").fetchone()[0] or 0); mf = int(g.execute("SELECT max(fid) FROM feature").fetchone()[0] or 0)
    g.close()
    if (mg, mf) != (m["max_gid"], m["max_fid"]):
        raise SystemExit(f"[gcol] .genes と合わない（gcol: gid {m['max_gid']} fid {m['max_fid']}、.genes: gid {mg} fid {mf}）。gcol.py で作り直す")
    return m


def load(genes, path=None, log=print):
    """gcol を読む（path が無ければ .genes から作る）。戻り値 (配列の dict, meta)"""
    t0 = time.time()
    if path and os.path.exists(path):
        with np.load(path) as z: d = {k: z[k] for k in z.files}
        m = check(d, genes)
        log(f"[gcol] {path} を読んだ（{os.path.getsize(path) / 1e9:.2f} GB、{time.time() - t0:.1f}s）")
    else:
        if path: log(f"[gcol] {path} が無い → .genes から作る")
        d = build(genes, log); m = json.loads(str(d["meta"]))
    return d, m


class Flags:
    """親ごとの印 (gid, par) → (excl, pr, apseudo, partial, sec, t11)。無ければ attrs が空のときと同じ"""
    def __init__(self, d):
        self.m = {}
        for row in zip(d["a_gid"].tolist(), d["a_par"].tolist(), d["a_excl"].tolist(), d["a_pr"].tolist(), d["a_pseudo"].tolist(),
                       d["a_partial"].tolist(), d["a_sec"].tolist(), d["a_t11"].tolist()):
            self.m[(row[0], row[1])] = row[2:]

    def rank(self, gid, par):
        """cds_rules.tx_rank と同じ (除外か, 優先度)"""
        v = self.m.get((gid, par))
        return (bool(v[0]), v[1]) if v else (False, 0)

    def ann(self, gid, par, gene_pseudo=False):
        """cds_rules.ann_flags と同じ (qc のビット, Sec か, transl_table 11 か)"""
        v = self.m.get((gid, par))
        if not v: return (1 if gene_pseudo else 0), False, False
        return (1 if (gene_pseudo or v[2]) else 0) | (4 if v[3] else 0), bool(v[4]), bool(v[5])


def tx_of(d):
    """CDS の親の行 fid → (id, CAT の source_transcript)。古い gcol（format 1）には無いので空"""
    if "t_fid" not in d: return {}
    io, it, so, stx = d["t_ioff"], d["t_itxt"].tobytes(), d["t_soff"], d["t_stxt"].tobytes()
    return {f: (it[io[i]:io[i + 1]].decode(), stx[so[i]:so[i + 1]].decode()) for i, f in enumerate(d["t_fid"].tolist())}


def cat_of(d):
    """CAT の属性 fid → 要約"""
    off = d["c_off"]; txt = d["c_txt"].tobytes()
    return {f: txt[off[i]:off[i + 1]].decode() for i, f in enumerate(d["c_fid"].tolist())}


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(); ap.add_argument("genes"); ap.add_argument("out")
    A = ap.parse_args()
    d = build(A.genes); save(d, A.out)
    print(f"→ {A.out}（{os.path.getsize(A.out) / 1e9:.2f} GB）")
