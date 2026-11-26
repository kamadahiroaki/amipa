#!/usr/bin/env python3
"""株ごとの GFF の行を zstd の塊で持つ（.genes format 5、2026-11-24）。genes_build.py が書き、gsearch_build.py・gcol.py・genes_project.py が読む。
viewer の backend は gffStore.ts が同じ形を読む。

表（.genes の中）:
  facc(a INTEGER PRIMARY KEY, acc TEXT UNIQUE, f0, f1, nfeat, b0, b1)
      … 注釈ファイル 1 つ（acc = sample か sample#hap）。feature の fid は [f0, f1] の連続した範囲、塊は b の [b0, b1]
  gffblk(b INTEGER PRIMARY KEY, a, f0, f1, fo, n, l0, l1, txt, fids)
      … 書き出しの行（GET /api/trav/gff と同じ: '#' の行と、9 列を TAB でつないだ行。行番号の順、同じ行番号は fid の順）を
        約 4 MiB ごとに zstd にしたもの。txt を伸長して acc の塊を b の順につなげば、その株の GFF の書き出しと 1 バイトも違わない。
        fids … 各行の fid（'#' の行は 0）を、ファイルの中の番号（fid - fo）で int32 にして zstd。f0・f1 はこの塊にある fid の最小・最大、
        l0・l1 は行番号（feat.lineno）の最小・最大。塊は行番号の順なので、fid の塊は行番号で引く（GTF で補った gene の行は fid が後ろでも行番号は前）
1 行の属性（第 9 列）は、fid の行番号の入る塊（ふつう 1 つ、境界で同じ行番号が分かれれば 2 つ）を伸長すれば取れる（attrs_of・line_of）。
"""
import sqlite3
import numpy as np

BLOCK_BYTES = 4 << 20
LEVEL = 9   # 実測（CAT の GFF 40 MB）: 9 で 1.6%・500 MB/s。19 は 1.5% で 8 MB/s


def _zc(level):
    import zstandard
    return zstandard.ZstdCompressor(level=level)


def _zd():
    import zstandard
    return zstandard.ZstdDecompressor()


def make_blocks(lines, level=LEVEL, block_bytes=BLOCK_BYTES):
    """lines: (fid（ファイルの中の番号、'#' の行は 0）, 行番号, 行の文字列（改行なし）) を書き出しの順に。
    戻り値: [(f0, f1, n, l0, l1, txt, fids)]（f0・f1・l0・l1 は塊の fid・行番号の最小・最大。'#' の行は数えない。'#' の行だけなら None）"""
    zc = _zc(level); out = []; buf = []; fl = []; ll = []; size = 0
    def flush():
        nonlocal buf, fl, ll, size
        if not buf: return
        b = "".join(buf).encode("utf-8"); a = np.array(fl, np.int32); nz = a[a > 0]
        out.append((int(nz.min()) if nz.size else None, int(nz.max()) if nz.size else None, len(fl), min(ll) if ll else None, max(ll) if ll else None,
                    zc.compress(b), zc.compress(a.tobytes())))
        buf = []; fl = []; ll = []; size = 0
    for fid, ln, line in lines:
        buf.append(line); buf.append("\n"); fl.append(fid); size += len(line) + 1
        if fid: ll.append(ln)
        if size >= block_bytes: flush()
    flush()
    return out


def export_lines(recs_sorted, hdr, cols_of):
    """GET /api/trav/gff（format 4）と同じ並びの行。recs_sorted: 行番号・fid の順の行、hdr: [(lineno, line)] の行番号順、
    cols_of(r) → (fid, lineno, [seqid, source, type, start, end, score, strand, phase, attrs])。None は空の文字列（JS の join と同じ）"""
    hi = 0
    for r in recs_sorted:
        fid, ln, cols = cols_of(r)
        while hi < len(hdr) and hdr[hi][0] < ln:
            yield 0, hdr[hi][0], hdr[hi][1]; hi += 1
        yield fid, ln, "\t".join("" if x is None else str(x) for x in cols)
    while hi < len(hdr):
        yield 0, hdr[hi][0], hdr[hi][1]; hi += 1


def is_v5(con):
    return con.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='gffblk'").fetchone() is not None


class Store:
    """読む側（.genes の接続を渡す）。genes-v3: format 6 は fids が差分（featcols.decode_fids）、fid の行番号は flno（lineno_fn で渡せる）"""
    def __init__(self, con, lineno_fn=None):
        import featcols
        self.con = con; self.zd = _zd(); self.cache = {}
        self.v6 = featcols.is_v6(con)
        self._fd = featcols.decode_fids if self.v6 else (lambda a: a)
        self._lnfn = lineno_fn or (featcols.FeatStore(con).lineno_of if self.v6 else None)

    def _linenos(self, fids):
        """{fid: 行番号}（無い・NULL は入れない）"""
        if self._lnfn is not None: return self._lnfn(fids)
        out = {}; fl = list(fids)
        for i in range(0, len(fl), 900):
            ch = fl[i:i + 900]
            for fid, ln in self.con.execute(f"SELECT fid, lineno FROM feat WHERE fid IN ({','.join('?' * len(ch))})", ch):
                if ln is not None: out[fid] = ln
        return out

    def _block(self, b):
        v = self.cache.get(b)
        if v is None:
            fo, txt, fids = self.con.execute("SELECT fo, txt, fids FROM gffblk WHERE b = ?", (b,)).fetchone()
            lines = self.zd.decompress(txt).decode("utf-8").split("\n")[:-1]
            f = self._fd(np.frombuffer(self.zd.decompress(fids), np.int32).astype(np.int64))
            f = np.where(f > 0, f + fo, 0)
            v = (lines, {int(x): i for i, x in enumerate(f.tolist()) if x})
            if len(self.cache) > 8: self.cache.clear()
            self.cache[b] = v
        return v

    def blocks_of(self, fid):
        """fid の行のある塊（注釈ファイルの fid の範囲 facc → その塊のうち f0〜f1 に入るもの。普通は 1 つ）"""
        if not hasattr(self, "_acc"):
            import bisect
            self._acc = sorted((f0, f1, b0, b1) for f0, f1, b0, b1 in self.con.execute("SELECT f0, f1, b0, b1 FROM facc WHERE f0 IS NOT NULL AND b0 IS NOT NULL"))
            self._acc_f0 = [x[0] for x in self._acc]; self._bisect = bisect.bisect_right
        i = self._bisect(self._acc_f0, fid) - 1
        if i < 0 or fid > self._acc[i][1]: return []
        _, _, b0, b1 = self._acc[i]
        ln = self._linenos([fid]).get(fid)
        if ln is None: return []
        return [x[0] for x in self.con.execute("SELECT b FROM gffblk WHERE b BETWEEN ? AND ? AND l0 <= ? AND l1 >= ? ORDER BY b", (b0, b1, ln, ln))]

    def line_of(self, fid):
        """fid の行（書き出しのとおりの 1 行）。無ければ None（写しの行など）"""
        for b in self.blocks_of(fid):
            lines, idx = self._block(b)
            i = idx.get(fid)
            if i is not None: return lines[i]
        return None

    def attrs_of(self, fids):
        """{fid: 第 9 列}（行に TAB を含む第 9 列以降もそのまま）。
        11-25 genes-down: 多くの fid をまとめて引く。行番号は feat を 900 件ずつ、塊の行番号の範囲は gffblk を 1 回なめて引き、
        fid を最初の候補の塊の順に並べて各塊を 1 回だけ伸長する（以前は fid ごとに 2 回の問い合わせ。全ゲノム v1 の gsearch で 8.6 万件に約 90 秒）。
        どの塊のどの行を返すかは line_of と同じ（行番号の入る塊を b の順に見て、最初に fid のある塊の行）"""
        import bisect
        fl = sorted(set(int(x) for x in fids)); out = {}
        if not fl: return out
        if not hasattr(self, "_acc"):
            self._acc = sorted((f0, f1, b0, b1) for f0, f1, b0, b1 in self.con.execute("SELECT f0, f1, b0, b1 FROM facc WHERE f0 IS NOT NULL AND b0 IS NOT NULL"))
            self._acc_f0 = [x[0] for x in self._acc]; self._bisect = bisect.bisect_right
        lnof = self._linenos(fl)
        # 塊の行番号の範囲は、引く fid のある注釈ファイルの塊だけ読む（gffblk を全部なめると、塊ごとに大きな行の先頭のページを読み、
        #   全ゲノム v1 の冷えた Lustre で 1.5 万回の飛び読みになった）
        need = sorted({i for i in (self._bisect(self._acc_f0, f) - 1 for f in fl) if i >= 0})
        blk = []
        for i in need:
            _, _, b0, b1 = self._acc[i]
            blk.extend(x for x in self.con.execute("SELECT b, l0, l1 FROM gffblk WHERE b BETWEEN ? AND ? ORDER BY b", (b0, b1)) if x[1] is not None and x[2] is not None)
        blk = sorted(set(blk)); bb = [x[0] for x in blk]
        per = {}   # 注釈ファイル（_acc の番号）→ (塊の範囲 j0, j1, 行番号が塊の順に並ぶか)
        def acc_blocks(i):
            v = per.get(i)
            if v is None:
                _, _, b0, b1 = self._acc[i]
                j0 = bisect.bisect_left(bb, b0); j1 = bisect.bisect_right(bb, b1)
                mono = all(blk[j][1] <= blk[j + 1][1] and blk[j][2] <= blk[j + 1][2] for j in range(j0, j1 - 1))
                v = per[i] = (j0, j1, mono, [blk[j][2] for j in range(j0, j1)])
            return v
        cand = []   # (最初の候補の塊, fid, 候補の塊の並び)
        for fid in fl:
            i = self._bisect(self._acc_f0, fid) - 1
            if i < 0 or fid > self._acc[i][1]: continue
            ln = lnof.get(fid)
            if ln is None: continue
            j0, j1, mono, l1s = acc_blocks(i)
            if mono:   # 塊は行番号の順（l0・l1 とも増えない）: l1 >= ln の最初の塊から、l0 <= ln の間
                cs = []; j = j0 + bisect.bisect_left(l1s, ln)
                while j < j1 and blk[j][1] <= ln:
                    if blk[j][2] >= ln: cs.append(blk[j][0])
                    j += 1
            else:
                cs = [blk[j][0] for j in range(j0, j1) if blk[j][1] <= ln <= blk[j][2]]
            if cs: cand.append((cs[0], fid, cs))
        # 候補の塊を前から順に: 1 回目は各 fid の最初の候補、見つからなければ次の候補（line_of と同じ）。
        #   塊ごとに fid の行だけを切り出す（塊の全行を分けて辞書にしない）。伸長と切り出しはスレッドで並列に（zstd・numpy は GIL を外す）
        pend = [(fid, cs, 0) for _, fid, cs in sorted(cand)]
        while pend:
            byb = {}
            for fid, cs, k in pend: byb.setdefault(cs[k], []).append(fid)
            got = self._lines_in_blocks(byb)
            nxt = []
            for fid, cs, k in pend:
                ln = got.get(fid)
                if ln is not None: out[fid] = ln.split("\t", 8)[8] if ln.count("\t") >= 8 else ""
                elif k + 1 < len(cs): nxt.append((fid, cs, k + 1))
            pend = nxt
        return out

    def _lines_in_blocks(self, byb, threads=None, batch=64):
        """{塊: [fid]} → {fid: 行}（その塊に fid の行が無ければ入れない）。_block の idx と同じく、同じ fid が塊に 2 行あれば後の行"""
        import os
        from concurrent.futures import ThreadPoolExecutor
        threads = threads or max(1, int(os.environ.get("NSLOTS", "1") or 1))
        fd = self._fd
        def parse(fo, txt, fids, want):
            t = _zd().decompress(txt)   # 伸長器はスレッドごとに
            f = fd(np.frombuffer(_zd().decompress(fids), np.int32).astype(np.int64)); f = np.where(f > 0, f + fo, 0)
            res = {}; nl = None
            for fid in want:
                pos = np.flatnonzero(f == fid)
                if not pos.size: continue
                if nl is None: nl = np.flatnonzero(np.frombuffer(t, np.uint8) == 10)
                i = int(pos[-1]); a_ = int(nl[i - 1]) + 1 if i > 0 else 0
                res[fid] = t[a_:int(nl[i])].decode("utf-8")
            return res
        out = {}; bs = sorted(byb)
        with ThreadPoolExecutor(threads) as ex:
            futs = []
            for i in range(0, len(bs), batch):
                ch = bs[i:i + batch]
                rows = self.con.execute(f"SELECT b, fo, txt, fids FROM gffblk WHERE b IN ({','.join('?' * len(ch))})", ch).fetchall()
                futs.extend(ex.submit(parse, fo, txt, fids, byb[b]) for b, fo, txt, fids in rows)
                if len(futs) > 4 * threads:   # 読んだ塊を溜めすぎない
                    for fu in futs[:-2 * threads]: out.update(fu.result())
                    futs = futs[-2 * threads:]
            for fu in futs: out.update(fu.result())
        return out

    def iter_acc(self, a):
        """注釈ファイル a の全行 (fid, line)（書き出しの順）"""
        b0, b1 = self.con.execute("SELECT b0, b1 FROM facc WHERE a = ?", (a,)).fetchone()
        if b0 is None: return
        for b in range(b0, b1 + 1):
            lines, idx = self._block(b)
            inv = {i: f for f, i in idx.items()}
            for i, ln in enumerate(lines): yield inv.get(i, 0), ln


def id_from_attrs(attrs):
    """attrs の ID=（同じ鍵が 2 度あれば後のもの、値は符号のまま）。genes_build の _id_par と同じ"""
    i = None
    if attrs and "ID=" in attrs:
        for kv in attrs.split(";"):
            k, eq, v = kv.partition("=")
            if eq and k == "ID": i = v
    return i


# CAT の属性のうち数値で持つもの（feat_cat・feat.sup）。値はその行の第 9 列（--gff-attrs compact の後）から
CAT_BOOL = ("frameshift", "valid_start", "valid_stop", "proper_orf")


def _b(v):
    return 1 if v == "True" else 0 if v == "False" else None


def support_bits(attrs):
    """rna・reference の支持のビット（feat.sup。cat_values の 2 つ目と同じ値）。genes-v3: feat_cat を作らなくなったので sup だけ求める"""
    if not attrs or ("=" not in attrs) or '"' in attrs.split("=", 1)[0]: return None
    if "_support=" not in attrs: return None
    r = s = None
    for kv in attrs.split(";"):
        k, eq, v = kv.partition("=")
        if eq:
            if k == "rna_support": r = v
            elif k == "reference_support": s = v
    b = (1 if r == "True" else 2 if r == "False" else 0) | (4 if s == "True" else 8 if s == "False" else 0)
    return b or None


def cat_values(attrs):
    """(frameshift, valid_start, valid_stop, proper_orf, paralogy, unfiltered_paralogy, tsl, transcript_score) と sup（rna・reference の支持のビット）。
    True/False → 1/0、nan・N/A・NA → NULL。paralogy は並んだ転写産物の数（nan は 0）。sup: 1 rna True、2 rna False、4 reference True、8 reference False"""
    if not attrs or ("=" not in attrs) or '"' in attrs.split("=", 1)[0]: return None, None
    d = {}
    for kv in attrs.split(";"):
        k, eq, v = kv.partition("=")
        if eq: d[k] = v
    vals = [_b(d.get(k)) for k in CAT_BOOL]
    for k in ("paralogy", "unfiltered_paralogy"):
        v = d.get(k); vals.append(None if v is None else 0 if v in ("nan", "N/A", "", "None") else len(v.split(",")))
    v = d.get("transcript_support_level"); vals.append(int(v) if v and v.isdigit() else None)
    v = d.get("transcript_score")
    try: vals.append(float(v) if v not in (None, "nan", "N/A", "NA", "") else None)
    except ValueError: vals.append(None)
    s = 0
    r = d.get("rna_support"); s |= 1 if r == "True" else 2 if r == "False" else 0
    r = d.get("reference_support"); s |= 4 if r == "True" else 8 if r == "False" else 0
    return (tuple(vals) if any(x is not None for x in vals) else None), (s or None)
