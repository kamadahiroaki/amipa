#!/usr/bin/env python3
""".genes format 6（genes-v3、2026-11-27）: GFF の行の数値の表（format 5 の feat と feature_tok）を、遺伝子の順に並べた列の塊で持つ。
genes_build.py が書き（BlockWriter）、gcol.py・gffstore.py・genes_project.py・cli の upgrade が読む（FeatStore）。
viewer の backend は featStore.ts が同じ形を読む。形の変更は両方を直す。

表（.genes の中）:
  fcol(b INTEGER PRIMARY KEY, g0 INTEGER, g1 INTEGER, n INTEGER, z BLOB)   索引 idx_fcol_g1 ON fcol(g1)
      … 行を (gid, fid) の順に並べ、約 BLOCK_ROWS 行ずつ（遺伝子の境で。1 遺伝子がそれより多ければその遺伝子だけで複数の塊）に分けた塊。
        g0・g1 は塊の gid の最小・最大。遺伝子に属さない行（gid が NULL）は最後の塊（g0・g1 が NULL）に fid の順で。
        遺伝子 g の行は「g1 >= g の最初の塊」から g0 <= g の間の塊にある（索引 1 回と塊 1〜2 個の読み）
  flno(b INTEGER PRIMARY KEY, z BLOB)
      … fid → 行番号（feat.lineno）。fid の [b << 16, (b + 1) << 16) の行番号（NULL は -1、無い fid は -1）。fid だけ分かる行の属性を引くとき（gffStore の lineOf）に使う
  gffblk.fids … format 6 では各行の fid（'#' の行は 0）を「直前の 0 でない fid との差を zigzag にして 1 足したもの（'#' の行は 0）」の int32 にして zstd（G11）

塊（z）の中身（zstd で伸長したもの）: b"FC" 版 1 バイト 列数 1 バイト 行数 u32、列ごとの幅（1/2/4/8 バイト、符号つき）を列の数だけ、続いて列ごとの値（小さい端から）。
  列（COLS の順。NULL は fl のビット）:
    fid（前の行との差）, gid（前の行との差。NULL の行は 0）, pid（前の行との差。NULL は fl）, sq, src, ty, sc, st, ph（format 5 の feat と同じ番号。sq の NULL は fl）,
    parent（parent − fid。NULL は fl）, start（前の行との差）, len（end − start）, lineno（前の行との差。NULL は fl）, sup（NULL は 0）,
    fl（1 pid NULL・2 sq NULL・4 parent NULL・8 lineno NULL・16 feature_tok あり・32 gid NULL・64 so NULL・128 eo NULL）,
    s0（前の行との差）, e0（e0 − s0）, so, eo（feature_tok の無い行は 0）
"""
import os, struct, sqlite3
import numpy as np

FORMAT = 6
BLOCK_ROWS = int(os.environ.get("AMIPA_FCOL_ROWS", "2048"))
LNO_SHIFT = 16
LEVEL = 9
COLS = ("fid", "gid", "pid", "sq", "src", "ty", "sc", "st", "ph", "parent", "start", "len", "lineno", "sup", "fl", "s0", "e0", "so", "eo")
F_PID, F_SQ, F_PAR, F_LNO, F_TOK, F_GID, F_SO, F_EO = 1, 2, 4, 8, 16, 32, 64, 128
_DT = {1: "<i1", 2: "<i2", 4: "<i4", 8: "<i8"}
SO_NULL = -(1 << 62)   # feature_tok.so・eo の NULL（写しの行で端を決められなかったもの）


def _zc(level=LEVEL):
    import zstandard
    return zstandard.ZstdCompressor(level=level)


def _zd():
    import zstandard
    return zstandard.ZstdDecompressor()


def _width(a):
    if not len(a): return 1
    lo, hi = int(a.min()), int(a.max())
    for w, (mn, mx) in ((1, (-128, 127)), (2, (-32768, 32767)), (4, (-(1 << 31), (1 << 31) - 1))):
        if mn <= lo and hi <= mx: return w
    return 8


def _delta(a):
    a = np.asarray(a, np.int64)
    if not len(a): return a
    d = np.empty_like(a); d[0] = a[0]; d[1:] = a[1:] - a[:-1]
    return d


def encode(R):
    """R: 行の dict（feat の列の名前: fid, gid, pid, sq, src, ty, sc, st, ph, parent, start, end, lineno, sup, has, s0, e0, so, eo。NULL は -1、sup の NULL は 0、
    sq の NULL（パスのコンティグ）は -1、so・eo の NULL は SO_NULL）。行は既に並べてあること。戻り値は伸長前のバイト列"""
    n = len(R["fid"]); i64 = np.int64
    fid = np.asarray(R["fid"], i64); gid = np.asarray(R["gid"], i64); pid = np.asarray(R["pid"], i64); sq = np.asarray(R["sq"], i64)
    par = np.asarray(R["parent"], i64); lno = np.asarray(R["lineno"], i64); has = np.asarray(R["has"], bool)
    so_ = np.asarray(R["so"], i64); eo_ = np.asarray(R["eo"], i64)
    fl = (np.where(pid < 0, F_PID, 0) | np.where(sq < 0, F_SQ, 0) | np.where(par < 0, F_PAR, 0) | np.where(lno < 0, F_LNO, 0)
          | np.where(has, F_TOK, 0) | np.where(gid < 0, F_GID, 0) | np.where(has & (so_ == SO_NULL), F_SO, 0) | np.where(has & (eo_ == SO_NULL), F_EO, 0)).astype(i64)
    gz = np.where(gid < 0, 0, gid); pz = np.where(pid < 0, 0, pid); lz = np.where(lno < 0, 0, lno)
    s0 = np.where(has, np.asarray(R["s0"], i64), 0); e0 = np.where(has, np.asarray(R["e0"], i64), 0)
    start = np.asarray(R["start"], i64)
    cols = {
        "fid": _delta(fid), "gid": _delta(gz), "pid": _delta(pz), "sq": np.where(sq < 0, 0, sq), "src": R["src"], "ty": R["ty"], "sc": R["sc"], "st": R["st"], "ph": R["ph"],
        "parent": np.where(par < 0, 0, par - fid), "start": _delta(start), "len": np.asarray(R["end"], i64) - start, "lineno": _delta(lz),
        "sup": R["sup"], "fl": fl, "s0": _delta(s0), "e0": e0 - s0, "so": np.where(has & (so_ != SO_NULL), so_, 0), "eo": np.where(has & (eo_ != SO_NULL), eo_, 0)}
    arrs = [np.asarray(cols[k], i64) for k in COLS]; ws = [_width(a) for a in arrs]
    head = b"FC" + bytes([1, len(COLS)]) + struct.pack("<I", n) + bytes(ws)
    return head + b"".join(a.astype(_DT[w]).tobytes() for a, w in zip(arrs, ws))


def decode(buf):
    """encode の逆。戻り値は feat の列の dict（NULL は -1、sq の NULL は -1、sup の NULL は 0、has は bool）"""
    if buf[:3] != b"FC\x01": raise ValueError("fcol の塊でない")
    nc = buf[3]; n = struct.unpack_from("<I", buf, 4)[0]; ws = list(buf[8:8 + nc]); p = 8 + nc; c = {}
    for k, w in zip(COLS, ws):
        c[k] = np.frombuffer(buf, _DT[w], n, p).astype(np.int64); p += n * w
    fl = c["fl"]; has = (fl & F_TOK) != 0
    fid = np.cumsum(c["fid"]); s0 = np.cumsum(c["s0"]); start = np.cumsum(c["start"])
    return dict(
        fid=fid, gid=np.where(fl & F_GID, -1, np.cumsum(c["gid"])), pid=np.where(fl & F_PID, -1, np.cumsum(c["pid"])),
        sq=np.where(fl & F_SQ, -1, c["sq"]), src=c["src"], ty=c["ty"], sc=c["sc"], st=c["st"], ph=c["ph"],
        parent=np.where(fl & F_PAR, -1, c["parent"] + fid), start=start, end=start + c["len"],
        lineno=np.where(fl & F_LNO, -1, np.cumsum(c["lineno"])), sup=c["sup"], has=has,
        s0=np.where(has, s0, -1), e0=np.where(has, s0 + c["e0"], -1), so=np.where(has & ((fl & F_SO) == 0), c["so"], SO_NULL), eo=np.where(has & ((fl & F_EO) == 0), c["eo"], SO_NULL))


def encode_fids(f):
    """gffblk.fids（format 6、G11）: 0（'#' の行）はそのまま 0、他は直前の 0 でない fid との差の zigzag + 1"""
    f = np.asarray(f, np.int64); out = np.zeros(len(f), np.int64); nz = np.flatnonzero(f)
    if len(nz):
        v = f[nz]; prev = np.r_[0, v[:-1]]; d = v - prev
        out[nz] = ((d << 1) ^ (d >> 63)) + 1
    if len(out) and int(out.max()) >= (1 << 31): raise ValueError("fid の差が int32 に収まらない")
    return out.astype(np.int32)


def decode_fids(e):
    e = np.asarray(e, np.int64); nz = np.flatnonzero(e); out = np.zeros(len(e), np.int64)
    if len(nz):
        z = e[nz] - 1; d = (z >> 1) ^ -(z & 1); out[nz] = np.cumsum(d)
    return out


class BlockWriter:
    """行を (gid, fid) の順に受け取り fcol に書く（gid のある行）。gid の無い行は fid の順に溜めて最後に書く。fid → 行番号の flno も書く
    （fid は増える順に渡すこと: 注釈ファイルの順、写しは最後）"""
    def __init__(self, con, tmpdir, level=LEVEL, rows=BLOCK_ROWS, threads=1):
        from concurrent.futures import ThreadPoolExecutor
        import collections
        self.con = con; self.rows = rows; self.level = level; self.zc = _zc(level)
        con.executescript("CREATE TABLE fcol(b INTEGER PRIMARY KEY, g0 INTEGER, g1 INTEGER, n INTEGER, z BLOB); CREATE TABLE flno(b INTEGER PRIMARY KEY, z BLOB);")
        self.pend = None; self.nb = 0; self.null_parts = []; self.tmpdir = tmpdir; self.nrows = 0
        self.lno_b = None; self.lno = None; self.max_fid = 0
        # 塊の符号化と zstd はスレッドで（zstandard・numpy は GIL を外す）。挿入は塊の順に
        self.threads = max(1, threads); self._ex = ThreadPoolExecutor(self.threads); self._q = collections.deque()

    def _enc(self, sub):
        return _zc(self.level).compress(encode(sub))

    def _put(self, g0, g1, sub):
        self.nb += 1; n = len(sub["fid"]); self.nrows += n
        self._q.append((self.nb, g0, g1, n, self._ex.submit(self._enc, sub)))
        while len(self._q) > 4 * self.threads: self._drain_one()

    def _drain_one(self):
        b, g0, g1, n, fu = self._q.popleft()
        self.con.execute("INSERT INTO fcol VALUES (?,?,?,?,?)", (b, g0, g1, n, fu.result()))

    def _flush(self, R, a, b, g0, g1):
        self._put(g0, g1, {k: v[a:b].copy() for k, v in R.items()})

    def add(self, R):
        """R: 行の dict（encode と同じ列）。gid のある行は (gid, fid) で並べ、gid の無い行は後で。fid は前に渡した行より大きいこと"""
        fid = np.asarray(R["fid"], np.int64)
        if not len(fid): return
        self._lno(fid, np.asarray(R["lineno"], np.int64))
        gid = np.asarray(R["gid"], np.int64); m = gid >= 0
        if (~m).any():
            p = os.path.join(self.tmpdir, f"fcol_null.{len(self.null_parts):05d}.npz")
            np.savez(p, **{k: np.asarray(v)[~m] for k, v in R.items()}); self.null_parts.append(p)
        if not m.any(): return
        o = np.flatnonzero(m); o = o[np.lexsort((fid[o], gid[o]))]
        S = {k: np.asarray(v)[o] for k, v in R.items()}
        if self.pend is not None:   # 前の add の終わりの遺伝子の途中の行（遺伝子の境で切るため持ち越した分）とつなぐ
            S = {k: np.concatenate([self.pend[k], S[k]]) for k in S}
            if len(S["gid"]) > 1 and np.any(np.diff(S["gid"]) < 0): raise ValueError("fcol: gid が前の塊より小さい行（注釈ファイルの gid の範囲が重なる）")
        self.pend = None
        self._cut(S, final=False)

    def _cut(self, S, final):
        g = S["gid"]; n = len(g); a = 0
        while n - a > 0:
            if n - a < self.rows and not final:
                self.pend = {k: v[a:] for k, v in S.items()}; return
            b = min(n, a + self.rows)
            if b < n:
                # 遺伝子の境で切る（塊の終わりの遺伝子の始まりまで戻す。1 遺伝子だけで塊を超えるときは途中で切る）
                gb = g[b - 1]; c = int(np.searchsorted(g[a:b], gb, "left")) + a
                if c > a and g[b] == gb: b = c
            self._flush(S, a, b, int(g[a]), int(g[b - 1])); a = b

    def _lno(self, fid, lno):
        if len(fid) and int(fid[0]) <= self.max_fid: raise ValueError("fcol: fid は増える順に渡す")
        self.max_fid = int(fid[-1]) if len(fid) else self.max_fid
        if np.any(np.diff(fid) <= 0): raise ValueError("fcol: fid が増える順でない")
        bs = fid >> LNO_SHIFT
        for bk in np.unique(bs).tolist():
            m = bs == bk
            if self.lno_b is not None and self.lno_b != bk: self._lno_flush()
            if self.lno_b is None: self.lno_b = bk; self.lno = np.full(1 << LNO_SHIFT, -1, np.int64)
            self.lno[fid[m] & ((1 << LNO_SHIFT) - 1)] = lno[m]

    def _lno_flush(self):
        if self.lno_b is None: return
        d = _delta(self.lno); w = _width(d)
        self.con.execute("INSERT INTO flno VALUES (?,?)", (self.lno_b, self.zc.compress(bytes([w]) + d.astype(_DT[w]).tobytes())))
        self.lno_b = None; self.lno = None

    def sync(self):
        """持ち越しの塊を書き切り、符号化の待ちも書く（書いた行を FeatStore で読めるように。以後の add は大きい gid の行であること）"""
        if self.pend is not None:
            S = self.pend; self.pend = None; self._cut(S, final=True)
        while self._q: self._drain_one()

    def lineno_of(self, fids):
        """{fid: 行番号}（書き手の手元の flno の塊も見る）"""
        fids = [int(f) for f in fids]; out = {}; rest = []
        for f in fids:
            if self.lno_b is not None and (f >> LNO_SHIFT) == self.lno_b:
                v = int(self.lno[f & ((1 << LNO_SHIFT) - 1)])
                if v >= 0: out[f] = v
            else: rest.append(f)
        if rest: out.update(FeatStore(self.con).lineno_of(rest))
        return out

    def close(self):
        if self.pend is not None:
            S = self.pend; self.pend = None; self._cut(S, final=True)
        self._lno_flush()
        # gid の無い行（fid の順）
        if self.null_parts:
            S = None
            for p in self.null_parts:
                with np.load(p) as z: P = {k: z[k] for k in z.files}
                os.remove(p)
                S = P if S is None else {k: np.concatenate([S[k], P[k]]) for k in S}
                while len(S["fid"]) >= self.rows:
                    self._null_flush({k: v[:self.rows] for k, v in S.items()}); S = {k: v[self.rows:] for k, v in S.items()}
            if S is not None and len(S["fid"]): self._null_flush(S)
        while self._q: self._drain_one()
        self._ex.shutdown()
        self.con.execute("CREATE INDEX idx_fcol_g1 ON fcol(g1)")
        return self.nb, self.nrows

    def _null_flush(self, S):
        self._put(None, None, {k: np.asarray(v).copy() for k, v in S.items()})


def is_v6(con):
    return con.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='fcol'").fetchone() is not None


class FeatStore:
    """読む側（.genes の接続）。gid の範囲の行・全行・fid の行番号"""
    def __init__(self, con):
        self.con = con; self.zd = _zd(); self._cache = {}

    def _block(self, b):
        v = self._cache.get(b)
        if v is None:
            r = self.con.execute("SELECT z FROM fcol WHERE b = ?", (b,)).fetchone()
            v = decode(self.zd.decompress(r[0]))
            if len(self._cache) > 16: self._cache.clear()
            self._cache[b] = v
        return v

    def blocks_for(self, g_lo, g_hi):
        """gid [g_lo, g_hi] の行のある塊の番号（順に）"""
        r = self.con.execute("SELECT b FROM fcol WHERE g1 >= ? ORDER BY g1, b LIMIT 1", (int(g_lo),)).fetchone()
        if not r: return []
        out = []; b = r[0]
        for b_, g0 in self.con.execute("SELECT b, g0 FROM fcol WHERE b >= ? ORDER BY b", (b,)):
            if g0 is None or g0 > g_hi: break
            out.append(b_)
        return out

    def rows_gid_range(self, g_lo, g_hi):
        """gid [g_lo, g_hi] の行（(gid, fid) の順）の dict"""
        parts = []
        for b in self.blocks_for(g_lo, g_hi):
            R = self._block(b); m = (R["gid"] >= g_lo) & (R["gid"] <= g_hi)
            if m.any(): parts.append({k: v[m] for k, v in R.items()})
        return _cat(parts)

    def iter_blocks(self):
        """全部の塊を b の順に（伸長した dict）"""
        for (z,) in self.con.execute("SELECT z FROM fcol ORDER BY b"):
            yield decode(self.zd.decompress(z))

    def lineno_of(self, fids):
        """{fid: 行番号}（NULL・無い fid は入れない）"""
        out = {}; fids = sorted(set(int(x) for x in fids)); cur = None; arr = None
        for f in fids:
            bk = f >> LNO_SHIFT
            if bk != cur:
                cur = bk; r = self.con.execute("SELECT z FROM flno WHERE b = ?", (bk,)).fetchone(); arr = None
                if r:
                    raw = self.zd.decompress(r[0]); w = raw[0]; arr = np.cumsum(np.frombuffer(raw, _DT[w], offset=1).astype(np.int64))
            if arr is not None:
                v = int(arr[f & ((1 << LNO_SHIFT) - 1)])
                if v >= 0: out[f] = v
        return out

    def max_fid(self):
        """最大の fid（meta の max_fid。無ければ全部の塊を見る）"""
        r = self.con.execute("SELECT value FROM meta WHERE key = 'max_fid'").fetchone()
        if r: return int(r[0])
        mf = 0
        for R in self.iter_blocks():
            if len(R["fid"]): mf = max(mf, int(R["fid"].max()))
        return mf


def _cat(parts):
    if not parts: return {k: np.zeros(0, np.int64) if k != "has" else np.zeros(0, bool) for k in ("fid", "gid", "pid", "sq", "src", "ty", "sc", "st", "ph", "parent", "start", "end", "lineno", "sup", "has", "s0", "e0", "so", "eo")}
    return {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}


def feat_tuples(con, R):
    """FeatStore の行 → format 5 の feature の VIEW と同じ値の行（fid, pid, seqid, source, type, start, end, score, strand, phase, parent, gid, lineno, sup）と
    feature_tok の行（fid, s0, e0, so, eo。無い行は None）。試験・変換の照合用"""
    d = {}
    for col, code, val in con.execute("SELECT col, code, val FROM fdict"): d[(col, code)] = val
    pc = dict(con.execute("SELECT pid, contig FROM pcontig"))
    out = []; tok = []
    N = lambda x: None if x < 0 else int(x)
    for i in range(len(R["fid"])):
        sq = int(R["sq"][i]); pid = int(R["pid"][i])
        seqid = pc.get(pid) if sq < 0 else (None if sq == 0 else d.get(("seqid", sq)))
        out.append((int(R["fid"][i]), N(pid), seqid, d.get(("source", int(R["src"][i]))), d.get(("type", int(R["ty"][i]))), int(R["start"][i]), int(R["end"][i]),
                    d.get(("score", int(R["sc"][i]))), d.get(("strand", int(R["st"][i]))), d.get(("phase", int(R["ph"][i]))), N(int(R["parent"][i])), N(int(R["gid"][i])),
                    N(int(R["lineno"][i])), None if int(R["sup"][i]) == 0 else int(R["sup"][i])))
        so, eo = int(R["so"][i]), int(R["eo"][i])
        tok.append((int(R["fid"][i]), int(R["s0"][i]), int(R["e0"][i]), None if so == SO_NULL else so, None if eo == SO_NULL else eo) if R["has"][i] else None)
    return out, tok


class WriterSource:
    """genes_project.compute に、書き途中の .genes の fcol から写す元の子を渡す（format 6。format 5 の feature ⋈ feature_tok の問い合わせと同じ行・並び）"""
    def __init__(self, con, bw, inv):
        self.con = con; self.bw = bw; self.inv = inv; self.st = FeatStore(con)

    def _rows(self, pids, fid_range, gid_range):
        g_lo, g_hi = gid_range if gid_range else (1, 1 << 62)
        R = self.st.rows_gid_range(g_lo, g_hi)
        m = np.isin(R["pid"], np.asarray(sorted(pids), np.int64))
        if fid_range: m &= (R["fid"] >= fid_range[0]) & (R["fid"] <= fid_range[1])
        R = {k: v[m] for k, v in R.items()}; o = np.argsort(R["fid"], kind="stable")
        return {k: v[o] for k, v in R.items()}

    def feats(self, pids, fid_range, gid_range, types):
        """(fid, gid, type, parent, phase, strand, start, end, s0, e0, so, eo)。feature_tok のある行だけ、fid の順（gid の無い行は含めない: 写しに使わない）"""
        R = self._rows(pids, fid_range, gid_range); inv = self.inv; out = []
        N = lambda x: None if x < 0 else int(x)
        for i in range(len(R["fid"])):
            ty = inv["type"].get(int(R["ty"][i]))
            if ty not in types or not R["has"][i]: continue
            so, eo = int(R["so"][i]), int(R["eo"][i])
            out.append((int(R["fid"][i]), N(R["gid"][i]), ty, N(R["parent"][i]), inv["phase"].get(int(R["ph"][i])), inv["strand"].get(int(R["st"][i])),
                        int(R["start"][i]), int(R["end"][i]), int(R["s0"][i]), int(R["e0"][i]), None if so == SO_NULL else so, None if eo == SO_NULL else eo))
        return out

    def cds(self, pids, fid_range, gid_range):
        """(fid, gid, parent) の CDS の行（fid の順）"""
        R = self._rows(pids, fid_range, gid_range); inv = self.inv; out = []
        for i in range(len(R["fid"])):
            if inv["type"].get(int(R["ty"][i])) in ("CDS", "cds"):
                p = int(R["parent"][i]); out.append((int(R["fid"][i]), int(R["gid"][i]), None if p < 0 else p))
        return out

    def max_fid(self):
        return self.bw.max_fid
