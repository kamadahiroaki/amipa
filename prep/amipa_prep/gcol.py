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


def _phase(ph):
    """SQL の CASE WHEN phase GLOB '[0-9]*' THEN CAST(phase AS INT) ELSE -1 END と同じ"""
    if ph and "0" <= ph[0] <= "9":
        n = 0
        for ch in ph:
            if "0" <= ch <= "9": n = n * 10 + (ord(ch) - 48)
            else: break
        return n
    return -1


def _strand(sd):
    return 1 if sd == "+" else -1 if sd == "-" else 0


class FeatAcc:
    """feature の行を fid の順に 1 行ずつ受け取り、gcol の feature 側の配列（f_*・a_*・s_*・t_*・c_*）を作る（11-24）。
    build（.genes を SQL で読む）と genes_build.py（GFF を並列に読む。ファイルごとに 1 つ、id はファイルの中の番号）が共有する。
    値は .genes の列のまま（NULL は None）。tok は feature_tok の (s0, e0, so, eo)、行が無ければ None"""
    def __init__(self, proj_ids=()):
        self.proj_ids = proj_ids; self.parts = []; self.rows = []
        self.aflag = {}; self.catc = {}; self.cds_par = set(); self.sec = []; self.txid = {}

    def add(self, fid, gid, typ, par, pid, st, en, ph, sd, at, fid_s, tok):
        ty = TY.get(typ)
        if at:
            c = cat_summary(at)
            if c is not None: self.catc[fid] = c
        if ty is None and (fid_s or (at and "source_transcript=" in at)):   # 転写産物など子でない行: id と CAT の元の転写産物（後で CDS の親だけ残す）
            self.txid[fid] = (fid_s or "", kv(at, "source_transcript") if at else "")
        if ty is None or gid is None: return
        if par is None: par = -1
        if ty == 3: self.sec.append((gid, par)); return   # Sec の行は feature_tok を問わない（以前の SQL と同じ）
        if ty == 0:
            self.cds_par.add(par)
            if gid not in self.proj_ids and (gid, par) not in self.aflag:
                ex, pr = tx_rank(at or ""); sk, se, t11 = ann_flags(at or "", False)
                self.aflag[(gid, par)] = (ex, pr, sk & 1, (sk >> 2) & 1, se, t11)
        if tok is None: return
        so, eo = tok[2], tok[3]
        self.rows.append((fid, gid, par, -1 if pid is None else pid, 0 if st is None else st, 0 if en is None else en, ty, _phase(ph), _strand(sd),
                          tok[0], tok[1], 0 if so is None else so, 0 if eo is None else eo))
        if len(self.rows) >= 200000: self.parts.append(np.array(self.rows, np.int64).reshape(-1, 13)); self.rows = []

    def finish(self):
        """この塊の配列（id はこの塊の番号のまま）。t_*・c_* の文字列は (off, txt)"""
        if self.rows: self.parts.append(np.array(self.rows, np.int64).reshape(-1, 13)); self.rows = []
        F = np.concatenate(self.parts) if self.parts else np.zeros((0, 13), np.int64); self.parts = []
        ak = sorted(self.aflag); A = np.array([k_ + self.aflag[k_] for k_ in ak], np.int64).reshape(-1, 8)
        cf = sorted(f for f in self.catc if f in self.cds_par)
        c_off, c_txt = _pack([self.catc[f] for f in cf])
        tf = sorted(f for f in self.txid if f in self.cds_par)
        t_ioff, t_itxt = _pack([self.txid[f][0] for f in tf]); t_soff, t_stxt = _pack([self.txid[f][1] for f in tf])
        i32 = np.int32; i8 = np.int8
        return dict(
            f_fid=F[:, 0], f_gid=F[:, 1], f_par=F[:, 2], f_pid=F[:, 3].astype(i32), f_s0=F[:, 9], f_e0=F[:, 10], f_so=F[:, 11], f_eo=F[:, 12],
            f_start=F[:, 4], f_end=F[:, 5], f_ty=F[:, 6].astype(i8), f_phase=F[:, 7].astype(i8), f_strand=F[:, 8].astype(i8),
            a_gid=A[:, 0], a_par=A[:, 1], a_excl=A[:, 2].astype(i8), a_pr=A[:, 3].astype(i8), a_pseudo=A[:, 4].astype(i8),
            a_partial=A[:, 5].astype(i8), a_sec=A[:, 6].astype(i8), a_t11=A[:, 7].astype(i8),
            s_gid=np.array([x[0] for x in self.sec], np.int64), s_par=np.array([x[1] for x in self.sec], np.int64),
            t_fid=np.array(tf, np.int64), t_ioff=t_ioff, t_itxt=t_itxt, t_soff=t_soff, t_stxt=t_stxt,
            c_fid=np.array(cf, np.int64), c_off=c_off, c_txt=c_txt,
            cds_par=np.array(sorted(self.cds_par), np.int64))


def _pack(xs):
    e = [x.encode() for x in xs]; off = np.zeros(len(e) + 1, np.int64)
    if e: off[1:] = np.cumsum([len(x) for x in e])
    return off, np.frombuffer(b"".join(e), np.uint8).copy()


# 配列の並び（npz の中の順。build と GcolWriter で同じ）。値は dtype
COLS = dict(
    f_fid=np.int64, f_gid=np.int64, f_par=np.int64, f_pid=np.int32, f_s0=np.int64, f_e0=np.int64, f_so=np.int64, f_eo=np.int64,
    f_start=np.int64, f_end=np.int64, f_ty=np.int8, f_phase=np.int8, f_strand=np.int8,
    g_gid=np.int64, g_pid=np.int32, g_strand=np.int8, g_proj=np.int64, g_orth=np.int64, g_pseudo=np.int64, g_gset=np.int8,
    g_s0=np.int64, g_e0=np.int64, g_has_tok=np.int8, g_unanch=np.int64,
    a_gid=np.int64, a_par=np.int64, a_excl=np.int8, a_pr=np.int8, a_pseudo=np.int8, a_partial=np.int8, a_sec=np.int8, a_t11=np.int8,
    s_gid=np.int64, s_par=np.int64,
    t_fid=np.int64, t_ioff=np.int64, t_itxt=np.uint8, t_soff=np.int64, t_stxt=np.uint8,
    c_fid=np.int64, c_off=np.int64, c_txt=np.uint8)
_OFFS = {"t_ioff": "t_itxt", "t_soff": "t_stxt", "c_off": "c_txt"}   # 区切りの配列 → 文字の配列


def shift_part(d, foff, goff):
    """塊の id（fid・gid）をずらす（親 -1 はそのまま）。d を書き換えて返す"""
    if foff:
        for k in ("f_fid", "t_fid", "c_fid"): d[k] = d[k] + foff
        for k in ("f_par", "a_par", "s_par"): d[k] = np.where(d[k] >= 0, d[k] + foff, d[k])
    if goff:
        for k in ("f_gid", "a_gid", "s_gid"): d[k] = d[k] + goff
    return d


def gene_arrays(G, T, Q):
    """gene の行 G（gid の順、7 列: gid, pid, strand, proj, orth, pseudo, gset）、gene_tok T（gid, s0, e0）、gene_qc Q（gid, unanch）→ g_*"""
    gid = G[:, 0]
    s0 = np.full(len(G), -1, np.int64); e0 = np.full(len(G), -1, np.int64); has_tok = np.zeros(len(G), np.int8)
    if len(T):
        k = np.searchsorted(gid, T[:, 0]); ok = (k < len(gid)) & (gid[np.minimum(k, len(gid) - 1)] == T[:, 0])
        s0[k[ok]] = T[ok, 1]; e0[k[ok]] = T[ok, 2]; has_tok[k[ok]] = 1
    unanch = np.zeros(len(G), np.int64)
    if len(Q):
        k = np.searchsorted(gid, Q[:, 0]); ok = (k < len(gid)) & (gid[np.minimum(k, len(gid) - 1)] == Q[:, 0]); unanch[k[ok]] = Q[ok, 1]
    return dict(g_gid=gid, g_pid=G[:, 1].astype(np.int32), g_strand=G[:, 2].astype(np.int8), g_proj=G[:, 3], g_orth=G[:, 4], g_pseudo=G[:, 5],
                g_gset=G[:, 6].astype(np.int8), g_s0=s0, g_e0=e0, g_has_tok=has_tok, g_unanch=unanch)


def build(genes, log=print):
    """.genes から gcol の配列（dict）を作る。各表を 1 回だけ、rowid の順に読む（feature と feature_tok は fid の順に突き合わせる）"""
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
    Q = _fetch(g.execute("SELECT gid, coalesce(unanch, 0) FROM gene_qc ORDER BY gid"), 2) if "gene_qc" in tabs else np.zeros((0, 2), np.int64)
    gd = gene_arrays(G, T, Q)
    log(f"[gcol] gene {len(G):,}（gene_tok {len(T):,}） {time.time() - t0:.1f}s")
    proj_ids = set(G[G[:, 3] >= 0, 0].tolist()) if has_proj else set()
    # feature と feature_tok（どちらも fid の順に 1 回ずつ流し、突き合わせる）
    acc = FeatAcc(proj_ids)
    import featcols
    v6 = featcols.is_v6(g)
    if v6:   # genes-v3 .genes format 6: feat・feature_tok は fcol の塊（遺伝子の順）。全部を伸長して fid の順に並べ直す（gcol が無いときの代わりの経路）
        fs = featcols.FeatStore(g); Rall = featcols._cat(list(fs.iter_blocks())); o = np.argsort(Rall["fid"], kind="stable"); Rall = {k: v[o] for k, v in Rall.items()}
        ftup, ttup = featcols.feat_tuples(g, Rall); del Rall
        tc = iter([t for t in ttup if t is not None])
    else:
        tc = g.cursor(); tc.execute("SELECT fid, s0, e0, so, eo FROM feature_tok ORDER BY fid")
    tbuf = []; ti = 0; tcur = None
    def next_tok():
        nonlocal tbuf, ti
        if v6: return next(tc, None)
        if ti >= len(tbuf):
            tbuf = tc.fetchmany(200000); ti = 0
            if not tbuf: return None
        r = tbuf[ti]; ti += 1; return r
    tcur = next_tok()
    v5 = g.execute("SELECT 1 FROM sqlite_master WHERE name = 'gffblk'").fetchone() is not None
    if v5:   # 11-24 .genes format 5: attrs・id は GFF の行の塊（注釈ファイルごとに伸長）と feat_id から
        import gffstore, bisect
        st_ = gffstore.Store(g); accs = sorted(g.execute("SELECT f0, f1, a FROM facc WHERE f0 IS NOT NULL").fetchall()); af0 = [x[0] for x in accs]
        ids = dict(g.execute("SELECT fid, id FROM feat_id"))
        cur_a = [None, {}]
        def at_id(fid):
            i = bisect.bisect_right(af0, fid) - 1
            if i < 0 or fid > accs[i][1]: return None, None
            if cur_a[0] != accs[i][2]:
                cur_a[0] = accs[i][2]; cur_a[1] = {f: (ln.split("\t", 8)[8] if ln.count("\t") >= 8 else "") for f, ln in st_.iter_acc(accs[i][2]) if f}
            at = cur_a[1].get(fid)
            return at, (ids[fid] if fid in ids else gffstore.id_from_attrs(at))
        if v6:
            class _C:   # feature の問い合わせと同じ列の行（fid の順）
                def __init__(self, rows): self.rows = rows; self.i = 0
                def fetchmany(self, n): r = self.rows[self.i:self.i + n]; self.i += n; return r
            cur = _C([(f, g_, ty, par, pid, st, en, ph, sd) for (f, pid, _sq, _src, ty, st, en, _sc, sd, ph, par, g_, _ln, _sup) in ftup]); del ftup
        else:
            cur = g.execute("SELECT fid, gid, type, parent, pid, start, end, phase, strand FROM feature ORDER BY fid")
    else:
        cur = g.execute("SELECT fid, gid, type, parent, pid, start, end, phase, strand, attrs, id FROM feature ORDER BY fid")
    while True:
        rs = cur.fetchmany(200000)
        if not rs: break
        if v5: rs = [r + at_id(r[0]) for r in rs]
        for fid, gid_, typ, par, pid, st, en, ph, sd, at, fid_s in rs:
            while tcur is not None and tcur[0] < fid: tcur = next_tok()
            tok = tcur[1:] if (tcur is not None and tcur[0] == fid) else None
            acc.add(fid, gid_, typ, par, pid, st, en, ph, sd, at, fid_s, tok)
    fd = acc.finish(); fd.pop("cds_par")
    log(f"[gcol] feature の対象 {len(fd['f_fid']):,}、親の印 {len(fd['a_gid']):,}、CAT の属性 {len(fd['c_fid']):,} {time.time() - t0:.1f}s")
    meta = dict(format=FORMAT, has_proj=has_proj, has_orth=has_orth, has_gset=has_gset,
                max_gid=int(g.execute("SELECT max(gid) FROM gene").fetchone()[0] or 0), max_fid=(featcols.FeatStore(g).max_fid() if v6 else int(g.execute(f"SELECT max(fid) FROM {'feat' if v5 else 'feature'}").fetchone()[0] or 0)),
                n_gene=int(len(G)), n_feat=int(len(fd["f_fid"])), built=time.strftime("%Y-%m-%d %H:%M"))
    g.close()
    d = {**fd, **gd}
    return {**{k: d[k] for k in COLS}, "meta": np.array(json.dumps(meta))}


class GcolWriter:
    """gcol を塊ごとに書き足し、最後に npz にまとめる（11-24。genes_build.py が使う）。配列は列ごとの一時ファイルに追記するので、
    全ゲノム（feature 2 億行）でもメモリに全部を持たない。npz の中身は build と同じ（np.load で同じ配列になる）"""
    def __init__(self, tmpdir):
        self.dir = tmpdir; os.makedirs(tmpdir, exist_ok=True)
        self.fh = {k: open(os.path.join(tmpdir, k + ".bin"), "wb") for k in COLS}
        self.n = {k: 0 for k in COLS}; self.nbytes = {k: 0 for k in _OFFS.values()}
        self.lo = {k: 0 for k in COLS}; self.hi = {k: 0 for k in COLS}
        self.parts = []   # genes-v3: feature 側を足した塊ごとの [f の行の終わり, gid の最小, gid の最大]（読む側が gid の範囲の行だけを読む）
        for k in _OFFS: self._put(k, np.zeros(1, np.int64))   # 区切りの先頭の 0

    def _put(self, k, arr):
        a = np.ascontiguousarray(arr, dtype=COLS[k]); self.fh[k].write(a.tobytes()); self.n[k] += len(a)
        if len(a) and COLS[k] == np.int64:
            self.lo[k] = min(self.lo[k], int(a.min())); self.hi[k] = max(self.hi[k], int(a.max()))

    def add(self, d, gid_range=None):
        """塊（FeatAcc.finish の形で id はずらし済み、または gene_arrays の形）を足す。塊は id の順に渡す。
        gid_range（genes-v3）: この塊の feature 側の行の gid の範囲（両端含む。注釈ファイル 1 つの範囲）。無ければ行の gid の最小・最大"""
        if "f_fid" in d:
            fg = np.asarray(d["f_gid"]); lo_, hi_ = gid_range if gid_range else ((int(fg.min()), int(fg.max())) if len(fg) else (0, -1))
            self.parts.append([self.n["f_fid"] + len(d["f_fid"]), int(lo_), int(hi_)])
        base = dict(self.nbytes)
        for k, v in d.items():
            if k not in COLS: continue
            if k in _OFFS:
                self._put(k, v[1:] + base[_OFFS[k]])
            else:
                self._put(k, v)
                if k in self.nbytes: self.nbytes[k] += len(v)

    def close(self, path, meta):
        """npz にまとめる。genes-v3 G6: int64 の列で値が int32 に収まるものは int32 で書く（読む側 load・GcolFile は COLS の型に戻す。
        全ゲノム v2 の gcol 130 GB の大半は int64 の f_* 列）。feature 側の塊の境（parts）を meta に"""
        import zipfile
        for f in self.fh.values(): f.close()
        tmp = path + ".tmp.npz"
        meta = dict(meta, parts=self.parts, narrow=True)
        with zipfile.ZipFile(tmp, "w", zipfile.ZIP_STORED, allowZip64=True) as zf:
            for k, dt in COLS.items():
                narrow = np.dtype(dt) == np.int64 and self.lo[k] >= -(1 << 31) and self.hi[k] < (1 << 31)
                with zf.open(k + ".npy", "w", force_zip64=True) as out:
                    np.lib.format.write_array_header_1_0(out, {"descr": np.lib.format.dtype_to_descr(np.dtype(np.int32 if narrow else dt)), "fortran_order": False, "shape": (self.n[k],)})
                    with open(os.path.join(self.dir, k + ".bin"), "rb") as src:
                        while True:
                            b = src.read(1 << 24)
                            if not b: break
                            out.write(np.frombuffer(b, np.int64).astype(np.int32).tobytes() if narrow else b)
                os.remove(os.path.join(self.dir, k + ".bin"))
            with zf.open("meta.npy", "w", force_zip64=True) as out:
                np.lib.format.write_array(out, np.array(json.dumps(meta)))
        os.replace(tmp, path)


class GcolFile:
    """gcol（無圧縮の npz）を配列の区間ごとに pread で読む（genes-v3 G6。np.load の npz は配列を丸ごと読む）。値は COLS の型に戻す"""
    def __init__(self, path):
        import zipfile, struct
        self.path = path; self.fd = os.open(path, os.O_RDONLY); self.m = {}
        with zipfile.ZipFile(path) as zf:
            for zi in zf.infolist():
                if zi.compress_type != zipfile.ZIP_STORED: raise ValueError("gcol が圧縮されている")
                h = os.pread(self.fd, 30, zi.header_offset); nl, el = struct.unpack_from("<HH", h, 26)
                off = zi.header_offset + 30 + nl + el
                hb = os.pread(self.fd, 4096, off)
                import io
                fh = io.BytesIO(hb); ver = np.lib.format.read_magic(fh)
                shape, fortran, dt = np.lib.format._read_array_header(fh, ver)
                self.m[zi.filename[:-4]] = (off + fh.tell(), np.dtype(dt), shape)
        with np.load(path) as z: self.meta = json.loads(str(z["meta"]))

    def n(self, k):
        return int(self.m[k][2][0])

    def read(self, k, a=0, b=None):
        off, dt, shape = self.m[k]; n = int(shape[0]); b = n if b is None else min(b, n); a = max(0, a)
        if b <= a: out = np.zeros(0, dt)
        else:
            nb = (b - a) * dt.itemsize; buf = bytearray(nb); mv = memoryview(buf); got = 0
            while got < nb:
                r = os.preadv(self.fd, [mv[got:]], off + a * dt.itemsize + got)
                if r <= 0: raise IOError(f"{self.path}: 読み切れない")
                got += r
            out = np.frombuffer(buf, dt)
        want = COLS.get(k)
        return out.astype(want) if want is not None and out.dtype != np.dtype(want) else out

    def f_range_of_gids(self, g_lo, g_hi):
        """gid [g_lo, g_hi] の feature 側の行の範囲 [a, b)（parts が無ければ全部）"""
        parts = self.meta.get("parts")
        if not parts: return 0, self.n("f_fid")
        a = None; b = 0; prev = 0
        for end, lo, hi in parts:
            if hi >= lo and not (hi < g_lo or lo > g_hi):
                if a is None: a = prev
                b = end
            prev = end
        return (0, 0) if a is None else (a, b)

    def close(self):
        os.close(self.fd)


def gid_batches(path, max_rows=50_000_000):
    """gcol の parts（注釈ファイルごとの f の行の終わり・gid の範囲）を、f の行が max_rows ほどになるまでまとめた gid の範囲 [(lo, hi)]。
    parts が無い・範囲が重なる（古い gcol）なら []（呼び手は全部を 1 回で読む）。genes-v3 G6"""
    if not path or not os.path.exists(path): return []
    gf = GcolFile(path); pp = gf.meta.get("parts") or []; gf.close()
    out = []; lo = hi = None; n = 0; prev = 0
    for end, lo_, hi_ in pp:
        if hi_ >= lo_:
            lo = lo_ if lo is None else lo; hi = hi_; n += end - prev
        prev = end
        if lo is not None and n >= max_rows: out.append((lo, hi)); lo = None; n = 0
    if lo is not None: out.append((lo, hi))
    if any(b[0] <= a[1] for a, b in zip(out, out[1:])): return []
    return out


def save(d, path):
    tmp = path + ".tmp.npz"
    np.savez(tmp, **d)
    os.replace(tmp, path)


def check(d, genes):
    """gcol が .genes と食い違っていないか（最大の gid・fid）。食い違えば例外"""
    m = json.loads(str(d["meta"]))
    g = sqlite3.connect(f"file:{genes}?mode=ro", uri=True)
    import featcols
    mg = int(g.execute("SELECT max(gid) FROM gene").fetchone()[0] or 0)
    if featcols.is_v6(g): mf = featcols.FeatStore(g).max_fid()   # genes-v3 format 6: meta の max_fid
    else: mf = int(g.execute("SELECT max(fid) FROM " + ("feat" if g.execute("SELECT 1 FROM sqlite_master WHERE name = 'feat'").fetchone() else "feature")).fetchone()[0] or 0)
    g.close()
    if (mg, mf) != (m["max_gid"], m["max_fid"]):
        raise SystemExit(f"[gcol] .genes と合わない（gcol: gid {m['max_gid']} fid {m['max_fid']}、.genes: gid {mg} fid {mf}）。gcol.py で作り直す")
    return m


def load(genes, path=None, log=print, keys=None, fsel=None, gid_range=None):
    """gcol を読む（path が無ければ .genes から作る）。戻り値 (配列の dict, meta)。
    11-25 genes-down: keys（名前の並び）を渡すと、その配列（と meta）だけを読む（全ゲノム v1 で 18 GB を毎回全部読んでいた）。
    fsel（get(名前) → feature 側の行の bool の配列）を渡すと、feature 側の配列（f_*）はその行だけを 1 列ずつ読んで残す
    （全部の列を丸ごと持たない。全ゲノム v2 では f_* が 1 列 12 GB 前後）"""
    t0 = time.time()
    if path and os.path.exists(path):
        # genes-v3 G6: 配列は区間ごとに pread（GcolFile）。f_* を fsel で絞るときは 3,200 万行ずつ読んで絞る（全ゲノムの f_* 列を丸ごと持たない）。
        #   gid_range があれば、その範囲の行だけ（gcol の parts。値・並びは全部を読んで gid で絞ったものと同じ）
        gf = GcolFile(path); names = list(gf.m)
        want = names if keys is None else [k for k in names if k in set(keys) or k == "meta"]
        d = {"meta": np.array(json.dumps(gf.meta))}
        for k in want:
            if not k.startswith("f_") and k != "meta": d[k] = gf.read(k)
        fk = [k for k in want if k.startswith("f_")]
        if fk:
            a0, b0 = gf.f_range_of_gids(*gid_range) if gid_range else (0, gf.n("f_fid"))
            parts = {k: [] for k in fk}; CH = 32 << 20
            for a_ in range(a0, b0, CH):
                b_ = min(b0, a_ + CH); cache = {}
                def get(k):
                    if k not in cache: cache[k] = gf.read(k, a_, b_)
                    return cache[k]
                msk = np.ones(b_ - a_, bool) if fsel is None else np.asarray(fsel(get), bool)
                if gid_range: msk &= (get("f_gid") >= gid_range[0]) & (get("f_gid") <= gid_range[1])
                for k in fk: parts[k].append(get(k)[msk])
                del cache, msk
            for k in fk: d[k] = np.concatenate(parts[k]) if parts[k] else np.zeros(0, COLS[k])
        gf.close()
        m = check(d, genes)
        log(f"[gcol] {path} を読んだ（{os.path.getsize(path) / 1e9:.2f} GB のうち {sum(v.nbytes for v in d.values()) / 1e9:.2f} GB{f'、gid {gid_range[0]}〜{gid_range[1]}' if gid_range else ''}、{time.time() - t0:.1f}s）")
    else:
        if path: log(f"[gcol] {path} が無い → .genes から作る")
        d = build(genes, log); m = json.loads(str(d["meta"]))
        if fsel is not None or gid_range:
            msk = np.ones(len(d["f_fid"]), bool) if fsel is None else fsel(lambda k: d[k])
            if gid_range: msk &= (d["f_gid"] >= gid_range[0]) & (d["f_gid"] <= gid_range[1])
            for k in list(d):
                if k.startswith("f_"): d[k] = d[k][msk]
    return d, m


def order_gid_par(gid, par):
    """np.lexsort((np.arange(n), par, gid)) と同じ並び（(gid, par) の順、同点は元の順）。11-25 genes-down: 1 つの鍵の安定な並べ替えで
    （行はふつう gid の順に並んでいて親もほぼ出た順なので、timsort はほぼ 1 回なめるだけ。全ゲノムの CDS 7,300 万行で lexsort は数十秒）"""
    gid = np.asarray(gid, np.int64); par = np.asarray(par, np.int64); n = len(gid)
    if not n: return np.zeros(0, np.int64)
    pm = int(par.max()) + 2
    if int(par.min()) >= -1 and int(gid.min()) >= 0 and (int(gid.max()) + 1) * pm < (1 << 62):
        return np.argsort(gid * pm + (par + 1), kind="stable")
    return np.lexsort((np.arange(n), par, gid))


class FlagIndex:
    """Flags.m を配列でまとめて引く索引（11-25 genes-down）。並べ替えは 1 回だけ"""
    def __init__(self, d):
        self.d = d; ag = d["a_gid"].astype(np.int64); ap_ = d["a_par"].astype(np.int64); self.n = len(ag)
        if self.n:
            self.M = int(max(ap_.max(), 0)) + 2
            if min(int(ap_.min()), 0) < -1 or (int(ag.max()) + 1) * (self.M + (1 << 32)) >= (1 << 62): raise ValueError("FlagIndex: 鍵が int64 に収まらない")
            ka = ag * self.M + (ap_ + 1); o = np.argsort(ka, kind="stable"); ks = ka[o]
            last = np.r_[ks[1:] != ks[:-1], True]; self.ks = ks[last]; self.oi = o[last]   # 同じ (gid, par) が 2 行あれば後の行（dict と同じ）

    def lookup(self, gid, par):
        """戻り値 (見つかったか, excl, pr, apseudo, partial, sec, t11)（gid・par は同じ長さの配列）"""
        gid = np.asarray(gid, np.int64); par = np.asarray(par, np.int64); n = len(gid)
        found = np.zeros(n, bool); idx = np.zeros(n, np.int64)
        if self.n and n:
            ok = (par + 1 >= 0) & (par + 1 < self.M)   # 範囲の外の親は無い
            q = gid * self.M + np.clip(par + 1, 0, self.M - 1); j = np.minimum(np.searchsorted(self.ks, q), len(self.ks) - 1)
            found = ok & (self.ks[j] == q); idx = self.oi[j]
        def col(k):
            v = self.d[k][idx] if self.n else np.zeros(n, np.int64)
            return np.where(found, v, 0)
        return found, col("a_excl") != 0, col("a_pr").astype(np.int64), col("a_pseudo") != 0, col("a_partial") != 0, col("a_sec") != 0, col("a_t11") != 0


def flag_lookup(d, gid, par):
    """Flags.m を配列でまとめて引く（11-25 genes-down）。gid・par は同じ長さの int64 の配列。
    戻り値 (見つかったか, excl, pr, apseudo, partial, sec, t11)（bool・int の配列）。同じ (gid, par) が 2 行あれば後の行（dict と同じ）"""
    return FlagIndex(d).lookup(gid, par)


def pair_in(sg, sp, gid, par):
    """(gid, par) が (sg, sp) の組に入るか（set の in をまとめて）"""
    sg = np.asarray(sg, np.int64); sp = np.asarray(sp, np.int64); gid = np.asarray(gid, np.int64); par = np.asarray(par, np.int64)
    if not len(sg) or not len(gid): return np.zeros(len(gid), bool)
    M = int(max(sp.max(), par.max(), 0)) + 2
    ks = np.unique(sg * M + (sp + 1)); q = gid * M + (par + 1)
    j = np.minimum(np.searchsorted(ks, q), len(ks) - 1)
    return ks[j] == q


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


# ---- format 6 の .genes から gcol を塊ごとに作る（12-16）。build は全行を Python の行に展開するので、全ゲノム v2（17 億行）では 400 GB でも足りない ----
def _acc_part(job):
    """注釈ファイル 1 つ（job["a"]）か写しの行（a が None）の feature 側の配列を npz に書く。値・並びは FeatAcc に fid の順に入れたものと同じ"""
    import featcols, gffstore
    con = sqlite3.connect(f"file:{job['genes']}?mode=ro", uri=True); i64 = np.int64
    f0, f1, g0, g1 = job["f0"], job["f1"], job["g0"], job["g1"]
    fs = featcols.FeatStore(con); want = ("fid", "gid", "pid", "ty", "st", "ph", "parent", "start", "end", "has", "s0", "e0", "so", "eo")
    parts = []
    def take(sql, arg):
        for (z,) in con.execute(sql, arg):
            R = featcols.decode(fs.zd.decompress(z)); m = (R["fid"] >= f0) & (R["fid"] <= f1)
            if m.any(): parts.append({k: R[k][m] for k in want})
    if g1 >= g0:
        bs = fs.blocks_for(g0, g1)
        if bs: take("SELECT z FROM fcol WHERE b BETWEEN ? AND ? AND g0 IS NOT NULL ORDER BY b", (bs[0], bs[-1]))
    if job["nb"]: take("SELECT z FROM fcol WHERE b BETWEEN ? AND ? ORDER BY b", job["nb"])   # gid の無い行（fid の順の塊）
    R = {k: np.concatenate([p[k] for p in parts]) for k in want} if parts else {k: np.zeros(0, bool if k == "has" else i64) for k in want}
    del parts
    o = np.argsort(R["fid"], kind="stable"); R = {k: v[o] for k, v in R.items()}; del o
    if len(R["fid"]) != job["n"]: raise SystemExit(f"[gcol] 行の数が合わない（注釈ファイル {job['a']}: {len(R['fid']):,} 行、記録は {job['n']:,} 行）")
    code = {}
    for col, c, v in con.execute("SELECT col, code, val FROM fdict WHERE col IN ('type', 'phase', 'strand')"): code.setdefault(col, {})[c] = v
    def table(col, f, none):
        d = code.get(col, {}); t = np.full(max(d, default=0) + 2, none, i64)   # 末尾（-1）は NULL
        for c, v in d.items(): t[c] = f(v)
        return t
    fid, gid, par = R["fid"], R["gid"], np.where(R["parent"] < 0, -1, R["parent"])
    ty = table("type", lambda v: TY.get(v, -1), -1)[R["ty"]]
    val = (ty >= 0) & (gid >= 0); sm = val & (ty == 3); cm = val & (ty == 0); fm = val & (ty <= 2) & R["has"].astype(bool)
    cds_par = np.unique(par[cm])
    at = {}; A_ = []; ci = np.zeros(0, i64); pi = np.zeros(0, i64); ids = {}
    if job["a"] is not None and len(fid):
        c = np.flatnonzero(cm)
        if len(c):
            M = int(max(par.max(), 0)) + 2
            _, first = np.unique((gid[c] - g0) * M + (par[c] + 1), return_index=True); ci = c[first]   # (gid, 親) の順。fid の順で最初の CDS
        q = cds_par[cds_par >= 1]
        if len(q): j = np.minimum(np.searchsorted(fid, q), len(fid) - 1); pi = j[fid[j] == q]
        need = np.unique(np.concatenate([fid[ci], fid[pi]]))
        b0, b1 = con.execute("SELECT b0, b1 FROM facc WHERE a = ?", (job["a"],)).fetchone()
        if len(need) and b0 is not None:
            for fo, txt, fb in con.execute("SELECT fo, txt, fids FROM gffblk WHERE b BETWEEN ? AND ? ORDER BY b", (b0, b1)):
                f = featcols.decode_fids(np.frombuffer(fs.zd.decompress(fb), np.int32).astype(i64)); f = np.where(f > 0, f + fo, 0)
                k = np.minimum(np.searchsorted(need, f), len(need) - 1); hit = np.flatnonzero((need[k] == f) & (f > 0))
                if not len(hit): continue
                t = fs.zd.decompress(txt); nl = np.flatnonzero(np.frombuffer(t, np.uint8) == 10)
                for i in hit.tolist():
                    ln = t[int(nl[i - 1]) + 1 if i else 0:int(nl[i])].decode("utf-8")
                    at[int(f[i])] = ln.split("\t", 8)[8] if ln.count("\t") >= 8 else ""
        ids = dict(con.execute("SELECT fid, id FROM feat_id WHERE fid BETWEEN ? AND ?", (f0, f1)))
    for i in ci.tolist():
        x = at.get(int(fid[i])) or ""; ex, pr = tx_rank(x); sk, se, t11 = ann_flags(x, False)
        A_.append((int(gid[i]), int(par[i]), ex, pr, sk & 1, (sk >> 2) & 1, se, t11))
    A2 = np.array(A_, i64).reshape(-1, 8)
    cf = []; ct = []; tf = []; ti = []; ts = []
    for i in pi.tolist():
        f = int(fid[i]); x = at.get(f); c = cat_summary(x)
        if c is not None: cf.append(f); ct.append(c)
        if ty[i] < 0:
            fs_ = ids[f] if f in ids else gffstore.id_from_attrs(x)
            if fs_ or (x and "source_transcript=" in x): tf.append(f); ti.append(fs_ or ""); ts.append(kv(x, "source_transcript") if x else "")
    c_off, c_txt = _pack(ct); t_ioff, t_itxt = _pack(ti); t_soff, t_stxt = _pack(ts)
    i32 = np.int32; i8 = np.int8; nz = lambda k: np.where(R[k][fm] == featcols.SO_NULL, 0, R[k][fm])
    np.savez(job["out"],
        f_fid=fid[fm], f_gid=gid[fm], f_par=par[fm], f_pid=np.where(R["pid"][fm] < 0, -1, R["pid"][fm]).astype(i32), f_s0=R["s0"][fm], f_e0=R["e0"][fm], f_so=nz("so"), f_eo=nz("eo"),
        f_start=R["start"][fm], f_end=R["end"][fm], f_ty=ty[fm].astype(i8), f_phase=table("phase", _phase, -1)[R["ph"][fm]].astype(i8), f_strand=table("strand", _strand, 0)[R["st"][fm]].astype(i8),
        a_gid=A2[:, 0], a_par=A2[:, 1], a_excl=A2[:, 2].astype(i8), a_pr=A2[:, 3].astype(i8), a_pseudo=A2[:, 4].astype(i8),
        a_partial=A2[:, 5].astype(i8), a_sec=A2[:, 6].astype(i8), a_t11=A2[:, 7].astype(i8), s_gid=gid[sm], s_par=par[sm],
        t_fid=np.array(tf, i64), t_ioff=t_ioff, t_itxt=t_itxt, t_soff=t_soff, t_stxt=t_stxt, c_fid=np.array(cf, i64), c_off=c_off, c_txt=c_txt, cds_par=cds_par)
    con.close(); return job["out"]


def build_stream(genes, out, tmp, threads=1, log=print):
    """format 6 の .genes から gcol を注釈ファイルごとに作って out に書く。中身は build と同じ（並びは meta の parts があるぶん genes_build.py の gcol と同じ形）"""
    import collections, multiprocessing as mp, shutil, tempfile, featcols
    t0 = time.time(); work = tempfile.mkdtemp(prefix="gcol.", dir=tmp)
    try:
        g = sqlite3.connect(f"file:{genes}?mode=ro", uri=True); gcols = {c[1] for c in g.execute("PRAGMA table_info(gene)")}
        has = {k: k in gcols for k in ("proj", "orth", "gset")}; col = lambda k: f"coalesce({k}, -1)" if has[k] else "-1"
        G = _fetch(g.execute("SELECT gid, coalesce(pid, -1), CASE strand WHEN '+' THEN 1 WHEN '-' THEN -1 ELSE 0 END, "
                             f"{col('proj')}, {col('orth')}, coalesce(pseudo, 0), {col('gset')}, coalesce(fid, -1) FROM gene ORDER BY gid"), 8)
        T = _fetch(g.execute("SELECT gid, s0, e0 FROM gene_tok ORDER BY gid"), 3)
        qc = g.execute("SELECT 1 FROM sqlite_master WHERE name = 'gene_qc'").fetchone()
        Q = _fetch(g.execute("SELECT gid, coalesce(unanch, 0) FROM gene_qc ORDER BY gid"), 2) if qc else np.zeros((0, 2), np.int64)
        gw = GcolWriter(os.path.join(work, "cols")); gw.add(gene_arrays(G[:, :7], T, Q)); del T, Q
        log(f"[gcol] gene {len(G):,} {time.time() - t0:.1f}s")
        mf = featcols.FeatStore(g).max_fid(); own = G[:, 3] < 0; og, of = G[own, 0], G[own, 7]; pg = G[~own, 0]
        n_gene = len(G); max_gid = int(G[-1, 0]) if n_gene else 0; del G
        # gid の無い行の塊（fid の順）: 塊ごとの fid の範囲 → 注釈ファイルごとに要る塊
        nb = []; fs = featcols.FeatStore(g)
        for b, z in g.execute("SELECT b, z FROM fcol WHERE g0 IS NULL ORDER BY b"):
            f = featcols.decode(fs.zd.decompress(z))["fid"]; nb.append((b, int(f.min()), int(f.max())))
        jobs = []; last = 0
        for a, f0, f1 in g.execute("SELECT a, f0, f1 FROM facc WHERE f0 IS NOT NULL ORDER BY f0"):
            m = (of >= f0) & (of <= f1); gg = og[m]; jobs.append(dict(a=a, f0=f0, f1=f1, g0=int(gg.min()) if len(gg) else 0, g1=int(gg.max()) if len(gg) else -1)); last = f1
        if mf > last: jobs.append(dict(a=None, f0=last + 1, f1=mf, g0=int(pg.min()) if len(pg) else 0, g1=int(pg.max()) if len(pg) else -1))
        g.close(); del og, of, own, pg
        for i, j in enumerate(jobs):
            u = [b for b, lo, hi in nb if hi >= j["f0"] and lo <= j["f1"]]
            j.update(genes=genes, n=j["f1"] - j["f0"] + 1, nb=(u[0], u[-1]) if u else None, out=os.path.join(work, f"p{i:05d}.npz"))
        W = max(1, min(int(threads), len(jobs)))
        with mp.get_context("spawn").Pool(W) as pool:
            pend = collections.deque(); i = 0
            while i < len(jobs) or pend:
                while i < len(jobs) and len(pend) < W + 2: pend.append((jobs[i], pool.apply_async(_acc_part, (jobs[i],)))); i += 1
                j, r = pend.popleft(); p = r.get()
                with np.load(p) as z: part = {k: z[k] for k in z.files if k != "cds_par"}
                os.remove(p); gw.add(part, gid_range=(j["g0"], j["g1"]))
        n_feat = int(gw.n["f_fid"])
        meta = dict(format=FORMAT, has_proj=has["proj"], has_orth=has["orth"], has_gset=has["gset"], max_gid=max_gid, max_fid=mf, n_gene=n_gene, n_feat=n_feat, built=time.strftime("%Y-%m-%d %H:%M"))
        log(f"[gcol] feature の対象 {n_feat:,}、親の印 {gw.n['a_gid']:,}、CAT の属性 {gw.n['c_fid']:,}（注釈 {len(jobs)} 組、{W} プロセス） {time.time() - t0:.1f}s")
        gw.close(out, meta)
    finally:
        shutil.rmtree(work, ignore_errors=True)


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(); ap.add_argument("genes"); ap.add_argument("out")
    ap.add_argument("--tmp", default="", help="一時ファイルの置き場（既定は out の隣）"); ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--in-memory", action="store_true", help="全部をメモリに読む以前の経路（照合用）")
    A = ap.parse_args()
    import featcols
    _g = sqlite3.connect(f"file:{A.genes}?mode=ro", uri=True); _v6 = featcols.is_v6(_g); _g.close()
    if _v6 and not A.in_memory: build_stream(A.genes, A.out, A.tmp or os.path.dirname(os.path.abspath(A.out)), A.threads)
    else: save(build(A.genes), A.out)
    print(f"→ {A.out}（{os.path.getsize(A.out) / 1e9:.2f} GB）")
