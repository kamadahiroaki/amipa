#!/usr/bin/env python3
"""annotate: 構築済みの DB 本体に外部アノテーショントラックを後付けする (Part B)。

設計: ANNOTATION_IMPL_PLAN.md / ANNOTATE_HOWTO.md。本体 DB の nodes/edges/*_rtree は不変。
アノテは **per-node の相乗り表 `node_annot`（node_rowid キー）** に保存する。これは coverage 系
(`node_contig_cov(node_rowid PK, blob)`) と同型で、viewer は rtree の rowid で node fetch に相乗り取得
できる。列は additive（トラック追加ごとに ALTER で増やす）。

  node_annot(node_rowid INTEGER PRIMARY KEY,
             band_id INTEGER, band_multi INTEGER,   -- band(ギムザ)
             region_class INTEGER,                    -- region(CHM13 セントロメア等)
             gene_cnt INTEGER, gene_blob BLOB)        -- gene 密度スカラー + 詳細 blob

  gene_blob = [u32 count] + count×(u32 feature_id, u32 seg_start, u32 seg_end, u8 exonic)   (LE)

== 効率(WG 1億ノード級) ==
rowid キーなので **GROUP BY node_name 不要**（各 layer 行を直接注記=順次フルスキャン, NOT INDEXED)。
gene は「ノード毎に重なる遺伝子」を per-contig 射影して blob 化 → 旧 node_feature の
idx(node_name)/idx(track,feature)/gene_count GROUP BY という **3大ソートが消える**。
書き込みは node_rowid の UPSERT。出力は chunk ストリームで RAM 有界。詳細は ANNOTATE_HOWTO.md。

== トラック ==
  --band  = 各ノードの GRCh38 ref_bp × UCSC cytoBand（区間結合, 外部ツール不要）
  --gene  = GRCh38 ref_bp × GENCODE GTF（区間結合。gene_blob + gene_cnt + gene_exons + goto 代表位置）
  --region= CHM13 座標 BED を CHM13 パス walk(distill)で射影。super-node は森 climb。goto 代表位置付き
"""
import argparse
import gzip
import json
import os
import re
import sqlite3
import struct
import sys

import numpy as np


sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from textio import open_text as _open_text   # noqa: E402  .gz/.zst（11-17）
from pathnames import contig_of, sample_of    # noqa: E402


_LAP = [None]


def _lap(name=None):
    """前の _lap からの壁時間・user・sys と最大 RSS を stderr に 1 行（段ごとの内訳。11-21 seqio x8）。name=None は起点を置くだけ"""
    import resource, time
    r = resource.getrusage(resource.RUSAGE_SELF); now = (time.perf_counter(), r.ru_utime, r.ru_stime)
    if name is not None and _LAP[0] is not None:
        a = _LAP[0]
        vm = {}
        try:
            for ln in open("/proc/self/status"):
                if ln.startswith(("VmSize:", "VmPeak:", "VmRSS:")): vm[ln.split(":")[0]] = int(ln.split()[1]) / 1048576
        except OSError:
            pass
        print(f"[annotate 時間] {name:<24} 壁 {now[0] - a[0]:8.1f} s  user {now[1] - a[1]:8.1f}  sys {now[2] - a[2]:7.1f}  "
              f"最大 RSS {r.ru_maxrss / 1048576:5.1f} GB"
              + (f"  RSS {vm.get('VmRSS', 0):5.1f}・仮想 {vm.get('VmSize', 0):5.1f}（最大 {vm.get('VmPeak', 0):5.1f}）GB" if vm else ""),
              file=sys.stderr, flush=True)
    _LAP[0] = now


# --- 大規模(WG)向け: 出力を全て貯めず chunk 単位で書き出しメモリ上限を切る ---
_READ_CHUNK = 2_000_000     # nodes の fetchmany 単位
_WRITE_CHUNK = 200_000      # executemany の 1 バッチ行数(blob 含むので控えめ)
_GENE_WIDE_LEN = 200_000    # gene 射影: これ超のノードは全走査, 以下は start 窓で絞る

# gene_blob の 1 レコード(13B, packed): feature_id/seg_start/seg_end(u32) + exonic(u8)
GENE_REC = np.dtype([("fid", "<u4"), ("s", "<u4"), ("e", "<u4"), ("ex", "u1")])
assert GENE_REC.itemsize == 13, GENE_REC.itemsize


def _pack_gene_blob(fids, ss, es, exs):
    """u32 count 前置き + GENE_REC 配列。node_hap_mult と同じ count-prefixed 方式。"""
    rec = np.empty(fids.size, GENE_REC)
    rec["fid"] = fids
    rec["s"] = ss
    rec["e"] = es
    rec["ex"] = exs
    return struct.pack("<I", int(fids.size)) + rec.tobytes()


def _pack_gene_pool(fids, ss, es, exs, starts):
    """_pack_gene_blob をまとめて（11-21 seqio x8 C1）。レコードはノードごとに連続して並び、starts はノードの先頭の添字（昇順）。
    戻り値: (cnt, off, pool)。ノード k の blob は pool[off[k] : off[k] + 4 + 13 * cnt[k]] で、_pack_gene_blob と同じバイト列
    （u32 の数を前に置いた GENE_REC の並び）。以前はノードごとに小さな構造体の配列と bytes を作っていた（全ゲノムで 3,360 万＋3,700 万回）"""
    n = int(fids.size); starts = np.asarray(starts, np.int64)
    cnt = np.diff(np.append(starts, n))
    rec = np.empty(n, GENE_REC)
    rec["fid"] = fids; rec["s"] = ss; rec["e"] = es; rec["ex"] = exs
    hdr = cnt.astype("<u4").view(np.uint8)                      # ノードごとの 4 バイト
    pool = np.insert(rec.view(np.uint8), np.repeat(starts * 13, 4), hdr)   # 同じ位置への挿入は与えた順に入る
    off = starts * 13 + 4 * np.arange(starts.size, dtype=np.int64)
    return cnt, off, pool


def _executemany_chunked(cur, sql, rows_iter, con=None, chunk=_WRITE_CHUNK):
    """rows_iter を chunk 行ずつ executemany。con 指定時は chunk 毎に commit。総行数を返す。"""
    buf = []
    total = 0
    for r in rows_iter:
        buf.append(r)
        if len(buf) >= chunk:
            cur.executemany(sql, buf)
            total += len(buf)
            buf.clear()
            if con is not None:
                con.commit()
    if buf:
        cur.executemany(sql, buf)
        total += len(buf)
    if con is not None:
        con.commit()
    return total


def ensure_node_annot(cur, cols):
    """node_annot(node_rowid PK) を用意し、無い列を additive に ALTER 追加。"""
    cur.execute("CREATE TABLE IF NOT EXISTS node_annot(node_rowid INTEGER PRIMARY KEY)")
    have = {r[1] for r in cur.execute("PRAGMA table_info(node_annot)")}
    for name, typ in cols:
        if name not in have:
            cur.execute(f"ALTER TABLE node_annot ADD COLUMN {name} {typ}")


# 出力する列の順番（新規作成時。既存 DB の列順もこれに揃う）
_ANNOT_COLS = (("band_id", "INTEGER"), ("band_multi", "INTEGER"),
               ("gene_cnt", "INTEGER"), ("gene_blob", "BLOB"),
               ("region_class", "INTEGER"))

# node_annot の id が指す辞書の表（サイドカーに同梱する。写す順もこの順）
DICT_TABLES = ("band_dict", "feature_dict", "region_dict", "gene_exons",
               "annot_track", "track_dict", "annot_meta")


def inherit_source(con, main_path, sidecar_path, skip):
    """前回の結果（node_annot の列と辞書の表）をどこから引き継ぐか。既存のサイドカーがあればそこ。
    無ければ、本体に旧い node_annot があって今回書かない列を持つときだけ本体（サイドカーより前の DB）。それ以外は引き継がない（None）。
    11-21 seqio x8 D: 以前はサイドカーが無ければ必ず本体の辞書の表を写していた。新しく emit した本体には無く、旧い本体では
    散った読みで全ゲノム 60–100 s かかっていた。今回のトラックが全部書き直すなら、本体の旧い辞書は使われない"""
    if sidecar_path and os.path.exists(sidecar_path):
        return sidecar_path
    have = {r[1] for r in con.execute("PRAGMA table_info(node_annot)")}
    if any(c in have and c not in skip for c, _ in _ANNOT_COLS):
        return main_path
    return None


def open_dict_db(main_path, sidecar_path, src_path=None):
    """辞書の表を作る一時 DB（ノードローカルの $TMPDIR）を開き、前回の辞書を引き継ぐ（11-20 seqio §3.5）。

    以前は辞書を本体 DB に作り（DROP/DELETE/INSERT）、最後にサイドカーへ写していた。本体を書き換えるので
    「本体は不変」の約束（manifest のハッシュ・配信中の読み手）が破れ、本体の freelist も増えていた。
    今は本体を読み取り専用で開き、辞書はここに作る。引き継ぎ元は node_annot の列（load_existing）と同じ:
    inherit_source が決めた src_path（既存のサイドカー、旧い本体、または None＝引き継がない）。今回走らせないトラックの辞書を残すため。
    写すのは以前と同じ `INSERT INTO t SELECT * FROM s.t`（SQLite の転送最適化で rowid も保たれる）。索引も写す（以前は本体に残っていた）"""
    import tempfile
    fd, path = tempfile.mkstemp(prefix="annot_dict.", suffix=".db", dir=os.environ.get("TMPDIR") or None)
    os.close(fd); os.unlink(path)
    d = sqlite3.connect(f"file:{path}", uri=True)
    d.execute("PRAGMA journal_mode=OFF"); d.execute("PRAGMA synchronous=OFF")
    if src_path is None:
        return d, path
    d.execute("ATTACH DATABASE ? AS s", (f"file:{os.path.abspath(src_path)}?mode=ro",))
    for t in DICT_TABLES:
        ddl = d.execute("SELECT sql FROM s.sqlite_master WHERE type='table' AND name=?", (t,)).fetchone()
        if not ddl or not ddl[0]:
            continue
        d.execute(ddl[0])
        d.execute(f"INSERT INTO main.{t} SELECT * FROM s.{t}")
    for (sql,) in d.execute("SELECT sql FROM s.sqlite_master WHERE type='index' AND sql IS NOT NULL AND tbl_name IN (%s)"
                            % ",".join("?" * len(DICT_TABLES)), DICT_TABLES).fetchall():
        d.execute(sql)
    d.commit()
    d.execute("DETACH DATABASE s")
    return d, path


_SH = 1 << 40
_NAME_RE = re.compile(r"([nGS])(\d+)")
_COLS_BAND = ("ref_contig_id", "ref_bp", "ref_bp_end")
_COLS_GENE = ("layer_index", "node_name", "ref_contig_id", "ref_bp", "ref_bp_end", "ref_multi", "xCoord", "yCoord")
_COLS_REGION = ("layer_index", "node_name", "parent_name", "xCoord", "yCoord")
_KIND = {"layer_index": "int", "node_name": "name", "parent_name": "name", "ref_contig_id": "int", "ref_bp": "int",
         "ref_bp_end": "int", "ref_multi": "int", "xCoord": "real", "yCoord": "real"}


class NodeCols:
    """本体 nodes の要る列を **1 回の順読み**で配列に持つ（11-20 seqio §3.1 の読み手側・項目 5）。

    以前は band・gene・region の範囲・region の行で、本体の nodes を `NOT INDEXED` で 4 回全走査していた。
    本体の nodes は葉のページが索引のページと入り混じって物理的に散っており（seqio §2 P1）、全ゲノムで 1 回 29 分前後・
    annot 全体で待ち 54 分＋sys 60 分だった。ここでは sqlite_seqscan でファイルを前から 1 回だけ読み、要る列を取り出す。
    行は rowid の順（SQLite の NOT INDEXED 走査と同じ順）。
      整数の列: NULL は -1（ref_bp などは 0 以上なので区別できる）
      名前の列: 接頭辞（n=0, G=1, S=2）* 2^40 ＋ 整数（trav_super と同じ符号）。NULL と空文字は -1
      実数の列: float64、NULL は NaN
    名前が n/G/S＋整数の形でない行があるとき（seqscan はそれを区別できない）と、seqscan が使えないときは、
    SQL の走査（1 回）に戻り、形でない名前には 3 * 2^40 ＋ 通し番号を振る（名前ごとに別の符号）。"""

    def __init__(self, db_path, con, cols, ncol_path=None):
        self.cols = [c for c in _KIND if c in set(cols)]
        t0 = __import__("time").time()
        got = None
        if ncol_path is not False:            # 11-21 seqio x8 B: 列ファイル <db>.ncol があればそれを順に読む（本体を走査しない）
            got = self._ncol(db_path, con, ncol_path)
            self.src = "ncol"
        if got is None:
            got = self._seqscan(db_path)
            self.src = "seqscan"
        if got is None:
            got = self._sql(con)
            self.src = "sql"
        rid, A = got
        self.rid = rid
        for j, c in enumerate(self.cols):
            if isinstance(A, dict):            # 列ファイル: 列ごとの配列（写さない）
                setattr(self, c, A[c])
            else:
                v = A[:, j]
                if not v.flags.c_contiguous:   # SQL の走査の表（行ごと）。seqscan の表は列ごとに連続なので写さない（11-21）
                    v = v.copy()
                setattr(self, c, v.view(np.float64) if _KIND[c] == "real" else v)
        del A
        self.n = rid.size
        print(f"[annotate] nodes の列 {', '.join(self.cols)} を 1 回で読んだ（{self.src}）: {self.n:,} 行 "
              f"({__import__('time').time() - t0:.1f}s)", flush=True)

    def _seqscan(self, db_path):
        try:
            import sqlite_seqscan
            rid, A = sqlite_seqscan.scan(db_path, "nodes", [(c, _KIND[c]) for c in self.cols],
                                         log=lambda *x: print(*x, file=sys.stderr, flush=True))
        except Exception as e:
            print(f"  [nodes] 順読みに失敗したので SQL で走査する: {e}", file=sys.stderr)
            return None
        bad = any(_KIND[c] == "name" and bool(((A[:, j] >= 0) & ((A[:, j] >> 40) == 3)).any())
                  for j, c in enumerate(self.cols))
        if bad:
            print("  [nodes] n/G/S＋整数の形でない名前がある → SQL で走査する", file=sys.stderr)
            return None
        return rid, A

    def _ncol(self, db_path, con, path):
        """列ファイルから (rid, {列: 配列})。整数の列は int64・NULL は -1、実数は float64・NULL は NaN（seqscan と同じ値）"""
        import ncol
        log = lambda m: print(m, file=sys.stderr, flush=True)
        if path:                            # 明示された場所（既定は <db>.ncol）
            if not os.path.exists(path):
                log(f"  [ncol] {path} が無い"); return None
            try:
                nc = ncol.Ncol(path)
                ok, why = ncol.matches_db(con, nc)
                if not ok: raise ValueError(why)
                miss = [c for c in self.cols if c not in nc.cols]
                if miss: raise ValueError(f"列が無い: {miss}")
            except Exception as e:
                log(f"  [ncol] {path} を使わない: {e}"); return None
        else:
            nc = ncol.open_for(db_path, con, self.cols, log=log)
            if nc is None:
                return None
        A = {c: nc.get(c, np.float64 if _KIND[c] == "real" else np.int64) for c in self.cols}   # 整数は int64、NULL は -1（seqscan と同じ）
        log(f"  [ncol] {nc.path} から {nc.n:,} 行・{len(self.cols)} 列")
        return np.arange(1, nc.n + 1, dtype=np.int64), A

    def _sql(self, con):
        other = {}
        def enc(v):
            if v is None or v == "":
                return -1
            m = _NAME_RE.fullmatch(v)
            if m:
                return "nGS".index(m.group(1)) * _SH + int(m.group(2))
            return other.setdefault(v, 3 * _SH + len(other))
        q = con.execute(f"SELECT rowid, {', '.join(self.cols)} FROM nodes NOT INDEXED")
        rids, parts = [], []
        while True:
            recs = q.fetchmany(_READ_CHUNK)
            if not recs:
                break
            m = len(recs)
            rids.append(np.fromiter((r[0] for r in recs), np.int64, m))
            blk = np.empty((m, len(self.cols)), np.int64)
            for j, c in enumerate(self.cols):
                k = _KIND[c]
                if k == "name":
                    blk[:, j] = np.fromiter((enc(r[j + 1]) for r in recs), np.int64, m)
                elif k == "int":
                    blk[:, j] = np.fromiter((-1 if r[j + 1] is None else r[j + 1] for r in recs), np.int64, m)
                else:
                    blk[:, j] = np.fromiter((np.nan if r[j + 1] is None else r[j + 1] for r in recs), np.float64, m).view(np.int64)
            parts.append(blk)
        return (np.concatenate(rids) if rids else np.zeros(0, np.int64),
                np.concatenate(parts) if parts else np.zeros((0, len(self.cols)), np.int64))


class AnnotAccum:
    """3 トラックの結果を **rowid をそのまま添字にした配列**へ貯め、最後に `node_annot` を
    **新規表として 1 回だけ rowid 昇順で** 書く。

    == なぜこうするか（2026-08-09 実測） ==
    旧実装は 3 トラックがそれぞれ `INSERT .. ON CONFLICT DO UPDATE` で同じ `node_annot` を
    書き換えていた。これが WG で致命的だった:
      ① band が 1 行 ~10B の行を 199.8M 行作る(2GB) → gene が `gene_blob`(平均 51B)を **後から
         足す**ので 1 行 ~62B に育つ ＝ **表全体が in-place で 6 倍**になりほぼ全ページが分割・再書き
      ② `journal_mode=delete` なので既存ページの更新は「元ページをジャーナルへ退避 + 本体書き」
         の 3 重。散らばった更新では全部がランダム I/O
      ③ gene は contig 順に flush するので rowid が全域に飛ぶ
    実測 (ann_pg2, PGGB 312.9GB): CPU 22.8% / **2,198 iops / 7.8 MB/s / 1 回 3.5KB**
    ＝ ページ単位のランダム I/O。同じ Lustre の順読みは 1,300-1,800 MB/s なので **0.5%**。

    新実装は書き込みが「新規表への rowid 昇順 INSERT」だけになる。新規ページには退避すべき
    元ページが無いのでジャーナルもほぼ空で、追記＝順次書きになる。

    == メモリ ==
    DB サイズではなく **(ノード, 層) の対の数 = LOD 木の生存ノード総数** で決まる。
    PGGB WG (199.8M 行) で band 1.0GB + gene_cnt 0.8GB + ptr 1.6GB + region 0.2GB
    + blob 実体(chr22 からの外挿で 4-10GB) ≒ 8-13GB。旧実装の maxvmem 82.5GB より小さい。
    """

    def __init__(self, con, con_path=None, dcon=None, dcon_path=None):
        self.con = con
        self.con_path = con_path
        self.dcon = dcon         # 辞書の表（band_dict など）を持つ一時 DB。最後にサイドカーへ写す（11-20: 本体には書かない）
        self.dcon_path = dcon_path
        self.n = int(con.execute("SELECT MAX(rowid) FROM nodes").fetchone()[0] or 0)
        self.band_id = None      # int32, -1 = 無し（band_id は 0 始まりなので 0 は有効値）
        self.band_multi = None   # int8,  -1 = 無し
        self.region = None       # int16, -1 = 無し
        self.gene_cnt = None     # int32,  0 = 無し（blob の count は必ず 1 以上）
        self.gene_ptr = None     # int64,  0 = 無し / それ以外は gene_buf 内 offset+1
        self.gene_buf = None     # bytearray（blob 長は 4+13*gene_cnt で復元できるので長さは持たない）

    # --- 遅延確保（走らせたトラックの列だけ確保する）---
    def _need_band(self):
        if self.band_id is None:
            self.band_id = np.full(self.n + 1, -1, np.int32)
            self.band_multi = np.full(self.n + 1, -1, np.int8)

    def _need_gene(self):
        if self.gene_cnt is None:
            self.gene_cnt = np.zeros(self.n + 1, np.int32)
            self.gene_ptr = np.zeros(self.n + 1, np.int64)
            self.gene_buf = bytearray()

    def _need_region(self):
        if self.region is None:
            self.region = np.full(self.n + 1, -1, np.int16)

    # --- 各トラックの投入口（旧実装のジェネレータをそのまま渡せる形）---
    def feed_band(self, rows):
        self._need_band()
        n = 0
        for rid, bid, multi in rows:
            self.band_id[rid] = bid
            self.band_multi[rid] = multi
            n += 1
        return n

    def feed_gene(self, rows):
        self._need_gene()
        n = 0
        buf = self.gene_buf
        for rid, cnt, blob in rows:
            self.gene_cnt[rid] = cnt
            self.gene_ptr[rid] = len(buf) + 1        # 1-based。0 を「無し」に使うため
            buf += blob
            n += 1
        return n

    def add_gene_pool(self, pool):
        """_pack_gene_pool の pool を gene_buf の後ろに足し、その先頭の位置（0 始まり）を返す"""
        self._need_gene()
        base = len(self.gene_buf)
        self.gene_buf += memoryview(pool)
        return base

    def set_gene(self, rid, cnt, pos):
        """rowid の配列に、数と blob の位置（gene_buf の中、0 始まり）を書く。feed_gene と同じく後から来たものが勝つ"""
        self._need_gene()
        self.gene_cnt[rid] = cnt
        self.gene_ptr[rid] = pos + 1
        return int(np.asarray(rid).size)

    def feed_band_arrays(self, rid, bid, multi):
        """feed_band と同じ（rowid ごとに 1 回だけ来る前提。rowid は一意）"""
        self._need_band()
        self.band_id[rid] = bid
        self.band_multi[rid] = multi
        return int(rid.size)

    def feed_region_arrays(self, rid, cls):
        self._need_region()
        self.region[rid] = cls
        return int(rid.size)

    def feed_region(self, rows):
        self._need_region()
        n = 0
        for rid, cls in rows:
            self.region[rid] = cls
            n += 1
        return n

    def load_existing(self, skip=(), sidecar_path=None, src_path=None):
        """既存 `node_annot` を順次読みして配列へ復元する。今回のトラックが上書きする列は
        `skip` で読み飛ばす（WG では gene_blob 列が 10GB 規模なので、gene を走らせる時に
        それを読まないだけで大きく違う）。部分再実行でも他トラックの値を失わないための処置。"""
        # サイドカーが在ればそちらを引き継ぐ（新方式の既定）。無ければ主 DB の旧 node_annot（inherit_source）。
        if src_path is None:
            return 0
        src = self.con
        if sidecar_path and os.path.abspath(src_path) == os.path.abspath(sidecar_path):
            src = sqlite3.connect(f"file:{sidecar_path}?mode=ro", uri=True)
        have = {r[1] for r in src.execute("PRAGMA table_info(node_annot)")}
        if not have:
            return 0
        sel = [c for c, _ in _ANNOT_COLS if c in have and c not in skip]
        if not sel:
            return 0
        if "band_id" in sel or "band_multi" in sel:
            self._need_band()
        if "gene_cnt" in sel:
            self._need_gene()
        if "region_class" in sel:
            self._need_region()
        ix = {c: i + 1 for i, c in enumerate(sel)}
        cur = src.execute(
            f"SELECT node_rowid, {', '.join(sel)} FROM node_annot")   # PK 順 = rowid 順 = 順次
        n = 0
        while True:
            recs = cur.fetchmany(_READ_CHUNK)
            if not recs:
                break
            for r in recs:
                rid = r[0]
                if "band_id" in ix and r[ix["band_id"]] is not None:
                    self.band_id[rid] = r[ix["band_id"]]
                if "band_multi" in ix and r[ix["band_multi"]] is not None:
                    self.band_multi[rid] = r[ix["band_multi"]]
                if "region_class" in ix and r[ix["region_class"]] is not None:
                    self.region[rid] = r[ix["region_class"]]
                if "gene_cnt" in ix and r[ix["gene_cnt"]] is not None:
                    self.gene_cnt[rid] = r[ix["gene_cnt"]]
                    if "gene_blob" in ix and r[ix["gene_blob"]] is not None:
                        self.gene_ptr[rid] = len(self.gene_buf) + 1
                        self.gene_buf += r[ix["gene_blob"]]
            n += len(recs)
        return n

    def write(self, sidecar_path=None):
        """`node_annot` を rowid 昇順に 1 回で書く。

        sidecar_path を渡すと **新規ファイル `<db>.annot` へ直接書く**（既定・推奨）。

        == なぜ主 DB に書かないか（2026-08-13）==
        主 DB は大きな表を drop した跡の freelist が巨大で（wgpggb.povu.fin 14.2GB /
        mcgrch38.povu.fin 11.6GB）、SQLite は新ページを **freelist から優先再利用**する。
        そのため rowid 昇順に書いても **物理配置が散る**。実測でその表の走査は
        4KB ランダム読み 0.4 MB/s まで落ち、被覆索引を張るだけで 7 時間見込みになった。
        以前は「主 DB に書く → 別ジョブ annot_index / annotate が読み戻して
        サイドカーへ写す」構成にしていたが、**その読み戻しが散在読みそのもの**で、
        `dd` で主 DB を丸ごと順読みしてページキャッシュに載せる（77x）という
        当て物で凌いでいた。キャッシュ残留は保証されないので恒久策にならない。

        新規ファイルには freelist が無いので **追記＝物理連続が保証される**。
        読みは元から順次（`FROM nodes NOT INDEXED`）、集計はメモリ上（この class）、
        書きも順次追記になり、経路全体で随機アクセスが消える。読み戻しの段自体が不要。
        """
        if sidecar_path is not None:
            return self._write_sidecar(sidecar_path)
        raise RuntimeError("主 DB 内への書き込み（--into-db）は廃止した（11-20。本体は読み取り専用で開く）")


    def _write_sidecar(self, path):
        """`<db>.annot`（新規 sqlite ファイル）へ node_annot を書き、被覆索引まで作る。

        新規ファイルなので freelist が無く、rowid 昇順の INSERT は純粋な追記＝物理連続。
        表が連続なので索引構築も順次スキャンで済む（実測 chr22 0.98s / WG 47-54s）。
        `.part` に書いて完成後に rename（途中の中途半端なファイルを使わせない）。
        """
        cols = self._cols()
        if not cols:
            return 0
        typ = dict(_ANNOT_COLS)
        tmp = path + ".part"
        for q in (tmp, tmp + "-journal"):
            if os.path.exists(q):
                os.unlink(q)
        dst = sqlite3.connect(tmp)
        dst.execute("PRAGMA journal_mode=OFF")     # 新規ファイル＝ロールバック不要。純粋な追記に
        dst.execute("PRAGMA synchronous=OFF")
        dst.execute("PRAGMA cache_size=-1000000")
        dcur = dst.cursor()
        dcur.execute("CREATE TABLE node_annot(node_rowid INTEGER PRIMARY KEY, "
                     + ", ".join(f"{c} {typ[c]}" for c in cols) + ")")
        total = 0
        import time
        t_ins = 0.0; it = self._batches(cols)
        while True:
            batch = next(it, None)
            if batch is None:
                break
            t0 = time.perf_counter()
            dcur.executemany(
                f"INSERT INTO node_annot(node_rowid, {', '.join(cols)}) VALUES ("
                + ",".join("?" * (len(cols) + 1)) + ")", batch)
            total += len(batch); t_ins += time.perf_counter() - t0
        dst.commit()
        _lap(f"write.1 行（挿入 {t_ins:.0f} s）")
        # 被覆索引: viewer の高速経路が rowid で点引きするのに必須（無いと 269x 遅い）。
        # 表が物理連続なのでここは順次スキャンで済む。
        idx_cols = [c for c in ("band_id", "gene_cnt", "region_class") if c in cols]
        if idx_cols:
            dst.execute("PRAGMA temp_store=MEMORY")
            dcur.execute("CREATE INDEX idx_na_cov ON node_annot(node_rowid, "
                         + ", ".join(idx_cols) + ")")
            dst.commit()
        # ★辞書表もサイドカーへ複製して **自己完結** にする。
        #   node_annot の band_id / gene_cnt / region_class は辞書の id を指す。片方だけ
        #   差し替わると **黙って違う色・違う名前**になる（split-brain）。id と辞書が
        #   同じファイルに同居していれば、サイドカーを差し替えるだけで整合が保たれ、
        #   複数バージョンを並べて置ける（ファイル名で切り替え）。
        #   辞書は小さい（chr22 で最大 9,164 行 / WG でも feature_dict 78,733 + gene_exons 423,778）。
        #   11-20: 辞書は本体 DB に作らず、メモリ上の dcon に作ってここで写す（本体は読み取り専用で開く）。
        #   写し方は以前（本体を ATTACH して INSERT … SELECT *、転送最適化で rowid も保つ）と同じ。索引は写さない
        _lap("write.2 索引")
        n_dict = {}
        self.dcon.commit()
        dst.execute("ATTACH DATABASE ? AS m", (self.dcon_path,))
        for t in DICT_TABLES:
            ddl = dst.execute(
                "SELECT sql FROM m.sqlite_master WHERE type='table' AND name=?", (t,)
            ).fetchone()
            if not ddl or not ddl[0]:
                continue                 # その辞書は今回作られていない
            dst.execute(ddl[0])
            dst.execute(f"INSERT INTO {t} SELECT * FROM m.{t}")
            n_dict[t] = dst.execute(f"SELECT COUNT(*) FROM {t}").fetchone()[0]
        dst.commit()
        dst.execute("DETACH DATABASE m")
        if n_dict:
            print("[annotate] 辞書もサイドカーへ同梱: "
                  + ", ".join(f"{k}={v:,}" for k, v in sorted(n_dict.items())))
        dst.close()
        os.replace(tmp, path)
        _lap("write.3 辞書")
        return total

    def _cols(self):
        cols = []
        if self.band_id is not None:
            cols += ["band_id", "band_multi"]
        if self.gene_cnt is not None:
            cols += ["gene_cnt", "gene_blob"]
        if self.region is not None:
            cols += ["region_class"]
        return cols

    def _batches(self, cols):
        """書く行を rowid 昇順の chunk で生成する（write/_write_sidecar 共用）。
        11-21 C3: 列ごとに作って zip する（以前は 1 行ずつ int() と bytes の切り出し）。無しは None、blob は gene_buf の切り出し"""
        mask = np.zeros(self.n + 1, bool)
        if self.band_id is not None:
            mask |= self.band_id >= 0
            mask |= self.band_multi >= 0
        if self.gene_cnt is not None:
            mask |= self.gene_cnt > 0
        if self.region is not None:
            mask |= self.region >= 0
        mask[0] = False
        rids = np.nonzero(mask)[0]
        mv = memoryview(self.gene_buf) if self.gene_cnt is not None else None

        def opt(a, none):
            """数の配列 → Python の int のリスト。none が真の所は None"""
            o = a.astype(np.int64).astype(object)
            o[none] = None
            return o.tolist()

        for i0 in range(0, rids.size, _WRITE_CHUNK):
            r = rids[i0:i0 + _WRITE_CHUNK]
            colv = [r.tolist()]
            if self.band_id is not None:
                b = self.band_id[r]; m = self.band_multi[r]
                colv += [opt(b, b < 0), opt(m, m < 0)]
            if self.gene_cnt is not None:
                c = self.gene_cnt[r]; pt = self.gene_ptr[r]
                colv.append(opt(c, c <= 0))
                a = (pt - 1).tolist(); e = (pt - 1 + 4 + 13 * c.astype(np.int64)).tolist()
                colv.append([None if p_ == 0 else bytes(mv[a_:e_]) for p_, a_, e_ in zip(pt.tolist(), a, e)])
            if self.region is not None:
                g = self.region[r]
                colv.append(opt(g, g < 0))
            yield list(zip(*colv))


def _pansn_contig(nm):
    """PanSN 風 path/contig 名から染色体トークンを取り出す。'#'(PanSN: GRCh38#0#chr1)と
    '.'(MC: GRCh38.chr1)の両区切りに対応。'GRCh38.chr1'->'chr1'; 'CHM13#0#chr1'->'chr1'; 'chr1'->'chr1'。"""
    if "#" in nm:
        return contig_of(nm)   # 11-17: PanSN の 4 項目（…#MT#0）は 3 項目目。コンティグ名の中の . では切らない
    return re.split(r"[#.]", nm)[-1]


def _pansn_sample(nm):
    """PanSN 風名の sample(先頭フィールド)。'#' 優先、無ければ '.'。区切りが無ければ ''。"""
    return sample_of(nm)   # 11-17: 区切りの無い名前（`CASBIT01`）は名前そのもの（以前は '' で参照パスに当たらなかった）


def load_ref_contigs(con, ref_key):
    rows = con.execute(
        "SELECT contig_id, name FROM ref_contigs WHERE ref_key=?", (ref_key,)
    ).fetchall()
    if not rows:
        sys.exit(f"[annotate] ref_contigs に ref_key={ref_key} が無い")
    cid2name = {cid: name for cid, name in rows}
    # 完全一致(full name)を最優先。加えて染色体トークン('GRCh38.chr1'->'chr1')・小文字の別名キーを、
    # 曖昧でない範囲で張る(アノテーション入力 'chr1' を DB 命名 'GRCh38.chr1'/'grch38#chr1' に一致させる)。
    name2cid = {name: cid for cid, name in rows}
    alias = {}
    for cid, name in rows:
        for k in {_pansn_contig(name), name.lower(), _pansn_contig(name).lower()}:
            if k in name2cid:            # full name と衝突するキーは触らない
                continue
            alias.setdefault(k, set()).add(cid)
    for k, cids in alias.items():
        if len(cids) == 1:               # 曖昧(複数 contig が同一トークン)は捨てる
            name2cid[k] = next(iter(cids))
    return name2cid, cid2name


def load_cytoband(path, name2cid):
    """cytoBand -> {contig_id: (starts, ends, names, stains) start 昇順}"""
    per = {}
    with _open_text(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            chrom, start, end, name, stain = f[0], int(f[1]), int(f[2]), f[3], f[4]
            cid = name2cid.get(chrom)
            if cid is not None:
                per.setdefault(cid, []).append((start, end, name, stain))
    for cid in per:
        per[cid].sort()
    return per


# ---------------------------------------------------------------------------
# band (cytoBand): 各 rowid(=node×layer) に band_id/band_multi。GROUP BY 不要=順次スキャン。
# ---------------------------------------------------------------------------
def annotate_band(con, dcon, band_path, ref_key, source, acc, cols=None):
    name2cid, cid2name = load_ref_contigs(con, ref_key)
    per = load_cytoband(band_path, name2cid)
    if not per:
        sys.exit("[annotate] cytoBand に一致する contig 名が無い (PanSN 命名不一致?)")

    band_rows = []
    contig_bands = {}                  # cid -> (starts, ids)
    bid = 0
    for cid, rows in per.items():
        starts = np.array([r[0] for r in rows], dtype=np.int64)
        ids = np.arange(bid, bid + len(rows), dtype=np.int64)
        for i, (s, e, nm, st) in enumerate(rows):
            band_rows.append((int(ids[i]), cid, nm, st))
        bid += len(rows)
        contig_bands[cid] = (starts, ids)

    cur = dcon.cursor()                  # 辞書は dcon（本体には書かない）
    cur.execute("DROP TABLE IF EXISTS band_dict")
    cur.execute("CREATE TABLE band_dict("
                "band_id INTEGER PRIMARY KEY, contig_id INTEGER, name TEXT, gie_stain TEXT)")
    cur.executemany("INSERT INTO band_dict VALUES (?,?,?,?)", band_rows)

    counters = {"skipped": 0}

    def rows_gen():
        # 各 ref 行(=rowid, 層重複はそのまま各層に付与)を chunk 読み→contig 毎 searchsorted ベクトル化
        rcur = con.execute(
            "SELECT rowid, ref_contig_id, ref_bp, ref_bp_end "
            "FROM nodes NOT INDEXED WHERE ref_bp IS NOT NULL")
        while True:
            recs = rcur.fetchmany(_READ_CHUNK)
            if not recs:
                break
            m = len(recs)
            rid = np.fromiter((r[0] for r in recs), np.int64, m)
            cid = np.fromiter((r[1] if r[1] is not None else -1 for r in recs), np.int64, m)
            bp = np.fromiter((r[2] for r in recs), np.int64, m)
            bpe = np.fromiter((r[3] if r[3] is not None else -1 for r in recs), np.int64, m)
            bpe = np.where(bpe > bp, bpe, bp + 1)
            mid = (bp + bpe) // 2
            hipos = np.maximum(bp, bpe - 1)
            band_id = np.full(m, -1, dtype=np.int64)
            multi = np.zeros(m, dtype=np.int64)
            for cv in np.unique(cid):
                c = int(cv)
                if c not in contig_bands:
                    continue
                sel = cid == cv
                starts, ids = contig_bands[c]
                last = len(starts) - 1
                jm = np.clip(np.searchsorted(starts, mid[sel], side="right") - 1, 0, last)
                jl = np.clip(np.searchsorted(starts, bp[sel], side="right") - 1, 0, last)
                jh = np.clip(np.searchsorted(starts, hipos[sel], side="right") - 1, 0, last)
                band_id[sel] = ids[jm]
                multi[sel] = (jl != jh).astype(np.int64)
            valid = band_id >= 0
            counters["skipped"] += int((~valid).sum())
            for i in np.nonzero(valid)[0]:
                yield (int(rid[i]), int(band_id[i]), int(multi[i]))

    def band_of(rid, cid, bp, bpe):
        """rows_gen と同じ計算を配列で（行ごとに独立）"""
        m = rid.size
        bpe = np.where(bpe > bp, bpe, bp + 1)
        mid = (bp + bpe) // 2
        hipos = np.maximum(bp, bpe - 1)
        band_id = np.full(m, -1, dtype=np.int64)
        multi = np.zeros(m, dtype=np.int64)
        for cv in np.unique(cid):
            c = int(cv)
            if c not in contig_bands:
                continue
            sel = cid == cv
            starts, ids = contig_bands[c]
            last = len(starts) - 1
            jm = np.clip(np.searchsorted(starts, mid[sel], side="right") - 1, 0, last)
            jl = np.clip(np.searchsorted(starts, bp[sel], side="right") - 1, 0, last)
            jh = np.clip(np.searchsorted(starts, hipos[sel], side="right") - 1, 0, last)
            band_id[sel] = ids[jm]
            multi[sel] = (jl != jh).astype(np.int64)
        valid = band_id >= 0
        counters["skipped"] += int((~valid).sum())
        return rid[valid], band_id[valid], multi[valid]

    if cols is not None:                 # 11-20: 1 回の順読みで持った列から（本体を走査しない）
        n = 0
        sel = np.flatnonzero(cols.ref_bp != -1)          # ref_bp IS NOT NULL
        for i0 in range(0, sel.size, _READ_CHUNK):
            s_ = sel[i0:i0 + _READ_CHUNK]
            r_, b_, m_ = band_of(cols.rid[s_], cols.ref_contig_id[s_], cols.ref_bp[s_], cols.ref_bp_end[s_])
            n += acc.feed_band_arrays(r_, b_, m_)
    else:
        n = acc.feed_band(rows_gen())        # DB へは書かず配列へ。書き出しは main の acc.write()
    cur.execute("CREATE TABLE IF NOT EXISTS annot_track("
                "track TEXT, kind TEXT, ref_key TEXT, source TEXT, note TEXT)")
    cur.execute("DELETE FROM annot_track WHERE track='band'")
    cur.execute("INSERT INTO annot_track VALUES (?,?,?,?,?)",
                ("band", "band", ref_key, source, f"{n} rows / {len(band_rows)} bands"))
    dcon.commit()
    print(f"[annotate band] node_annot rows(band)={n} band_dict={len(band_rows)} "
          f"(ref={ref_key}, skipped {counters['skipped']} w/o band-ref contig)")


# ---------------------------------------------------------------------------
# gene (GENCODE GTF): rowid 毎に gene_blob。per-contig 射影→ノードでグループ化→blob。
# ---------------------------------------------------------------------------
_ATTR = re.compile(r'(\w+) "([^"]*)"')


def load_gtf(path, name2cid, gene_types=None):
    """GTF または GFF3(1-based closed) -> (genes, exons) を 0-based half-open で返す。gene_types 指定時は絞る。
    11-17: GFF3 も読む（第 9 列が key=value; のとき）。gene 行は type が gene / pseudogene、名前は Name → gene_name → ID、
    型は gene_biotype → gene_type → biotype → type。exon は Parent（転写産物）を辿って属する gene に付ける。"""
    genes, exons = {}, {}
    keep = set(gene_types) if gene_types else None
    tx2gene = {}            # GFF3: 転写産物の ID → 親（gene の ID）
    tx_span = {}            # GTF: gene_id → transcript/exon の範囲（gene 行が無いときに gene を作る。最初に出た染色体のものだけ）
    gff3_exons = []         # GFF3: (Parent の ID 群, start0, end)
    with _open_text(path) as fh:
        for line in fh:
            if not line or line[0] == "#":
                if line.startswith("##FASTA"):
                    break           # GFF3 の末尾の配列（SGD など）
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 9:
                continue
            cid = name2cid.get(c[0])
            if cid is None:
                continue
            feat = c[2]
            if '="' not in c[8] and '"' in c[8]:                       # GTF: key "value";
                if feat not in ("gene", "exon", "transcript"):
                    continue
                a = dict(_ATTR.findall(c[8]))
                gid = a.get("gene_id")
                if not gid:
                    continue
                if keep is not None and (a.get("gene_type") or a.get("gene_biotype") or "") not in keep:
                    continue
                if feat in ("transcript", "exon"):                     # gene 行の無い GTF（UCSC の dm6.gtf など）では gene をここから作る
                    s0, e0 = int(c[3]) - 1, int(c[4])
                    g = tx_span.get(gid)
                    if g is None:
                        tx_span[gid] = dict(cid=cid, start=s0, end=e0, strand=c[6], name=a.get("gene_name", gid),
                                            gtype=a.get("gene_type") or a.get("gene_biotype") or "")
                    elif g["cid"] == cid:
                        g["start"] = min(g["start"], s0); g["end"] = max(g["end"], e0)
                    if feat == "transcript":
                        continue
                if feat == "gene":
                    genes[gid] = dict(cid=cid, start=int(c[3]) - 1, end=int(c[4]),
                                      strand=c[6], name=a.get("gene_name", gid),
                                      gtype=a.get("gene_type", ""))
                else:
                    exons.setdefault(gid, []).append((int(c[3]) - 1, int(c[4])))
                continue
            a = dict(kv.split("=", 1) for kv in c[8].strip().split(";") if "=" in kv)   # GFF3: key=value;
            if feat in ("gene", "pseudogene"):
                gid = a.get("ID")
                if not gid:
                    continue
                gtype = a.get("gene_biotype") or a.get("gene_type") or a.get("biotype") or feat
                if keep is not None and gtype not in keep:
                    continue
                genes[gid] = dict(cid=cid, start=int(c[3]) - 1, end=int(c[4]), strand=c[6],
                                  name=a.get("Name") or a.get("gene_name") or gid, gtype=gtype)
            elif feat == "exon":
                if a.get("Parent"):
                    gff3_exons.append((a["Parent"].split(","), int(c[3]) - 1, int(c[4])))
            elif a.get("ID") and a.get("Parent"):
                tx2gene[a["ID"]] = a["Parent"].split(",")[0]
    # rel-fixes: GTF に gene 行が無い gene_id は transcript/exon の範囲から gene を作る（以前は 0 件になり、グラフの遺伝子が出なかった）
    made = 0
    for gid, g in tx_span.items():
        if gid not in genes:
            genes[gid] = g; made += 1
    if made:
        print(f"[gene] gene 行の無い {made:,} 個の gene_id を transcript/exon の範囲から作った", file=sys.stderr)
    for parents, s0, e0 in gff3_exons:
        for par in parents:
            g = par if par in genes else tx2gene.get(par)
            if g in genes:
                exons.setdefault(g, []).append((s0, e0))
                break
    if keep is not None:                    # gene 行に出なかった gid の exon を捨てる
        exons = {g: v for g, v in exons.items() if g in genes}
    return genes, exons


class _NpySlices:
    """.npy の 1 次元配列から区間を pread で読む（mmap しない）。11-21 seqio x8: np.load(mmap_mode="r") は p_tok（全ゲノム 17.6 GB）を
    丸ごと仮想メモリに写すので、s_vmem（仮想メモリの上限）を gene と region でそれぞれ 17.6 GB 食っていた（読むのは参照のパスの区間だけ）"""

    def __init__(self, path):
        self.path = path
        with open(path, "rb") as f:
            ver = np.lib.format.read_magic(f)
            shape, fortran, dtype = (np.lib.format.read_array_header_1_0(f) if ver == (1, 0)
                                     else np.lib.format.read_array_header_2_0(f))
            self.off = f.tell()
        if len(shape) != 1:
            raise ValueError(f"{path} は 1 次元でない")
        self.n = shape[0]; self.dtype = dtype

    def __getitem__(self, sl):
        a, b, _ = sl.indices(self.n)
        return np.fromfile(self.path, dtype=self.dtype, count=max(b - a, 0), offset=self.off + a * self.dtype.itemsize)


class _LeafBlobs:
    """葉の blob（11-21 C1。以前は {元の id: (数, bytes)} の辞書）。元の id の昇順に、数と gene_buf の中の位置を持つ"""

    def __init__(self):
        self.oid = np.zeros(0, np.int64); self.cnt = np.zeros(0, np.int64); self.pos = np.zeros(0, np.int64)

    def set(self, oid, cnt, pos):
        o = np.argsort(oid, kind="stable"); oid = oid[o]
        last = np.concatenate((oid[1:] != oid[:-1], [True])) if oid.size else np.zeros(0, bool)   # 同じ id は後のもの（辞書と同じ）
        self.oid = oid[last]; self.cnt = cnt[o][last]; self.pos = pos[o][last]

    def __len__(self):
        return int(self.oid.size)

    def feed(self, acc, rid, oid):
        """葉の行（rowid・元の id）のうち blob のあるものを acc へ"""
        if not self.oid.size or not rid.size:
            return
        j = np.minimum(np.searchsorted(self.oid, oid), self.oid.size - 1)
        hit = self.oid[j] == oid
        acc.set_gene(rid[hit], self.cnt[j[hit]], self.pos[j[hit]])


def annotate_gene(con, dcon, gtf_path, ref_key, source, acc, gene_types=None,
                  distill_dir=None, ref_path_key="grch38", cols=None):
    name2cid, cid2name = load_ref_contigs(con, ref_key)
    genes, exons = load_gtf(gtf_path, name2cid, gene_types)
    _lap("gene.1 GTF")
    if not genes:
        sys.exit(f"[annotate] 注釈（GTF/GFF3）に、参照 {ref_key} のコンティグ（{sorted(set(cid2name.values()))[:8]}…）と seqid が一致する gene 行が無い（命名/型フィルタ?）")

    feat_rows, gene_list, gene_by_contig = [], [], {}
    fid = 0
    for gid, g in genes.items():
        attrs = json.dumps({"gene_id": gid, "gene_type": g["gtype"], "strand": g["strand"],
                            "chrom": cid2name.get(g["cid"]), "start": g["start"], "end": g["end"]},
                           ensure_ascii=False)
        feat_rows.append((fid, g["name"], attrs))
        gene_list.append((fid, g["cid"], g["start"], g["end"], gid))
        gene_by_contig.setdefault(g["cid"], []).append((fid, g["start"], g["end"], gid))
        fid += 1
    nfeat = fid

    cur = dcon.cursor()                  # 辞書は dcon（本体には書かない）
    cur.execute("CREATE TABLE IF NOT EXISTS track_dict("
                "track_id INTEGER PRIMARY KEY, kind TEXT, name TEXT, ref_key TEXT, source TEXT)")
    cur.execute("CREATE TABLE IF NOT EXISTS feature_dict("
                "feature_id INTEGER, track_id INTEGER, name TEXT, attrs TEXT, "
                "cx REAL, cy REAL, layer INTEGER)")
    for col in ("cx", "cy", "layer"):        # 既存 DB への additive 追加
        if col not in {r[1] for r in cur.execute("PRAGMA table_info(feature_dict)")}:
            cur.execute(f"ALTER TABLE feature_dict ADD COLUMN {col} "
                        f"{'INTEGER' if col == 'layer' else 'REAL'}")
    row = cur.execute("SELECT track_id FROM track_dict WHERE kind='gene' AND ref_key=?",
                      (ref_key,)).fetchone()
    if row:
        track_id = row[0]
        cur.execute("DELETE FROM feature_dict WHERE track_id=?", (track_id,))
        cur.execute("UPDATE track_dict SET source=? WHERE track_id=?", (source, track_id))
    else:
        track_id = cur.execute(
            "SELECT COALESCE(MAX(track_id), -1) + 1 FROM track_dict").fetchone()[0]
        cur.execute("INSERT INTO track_dict VALUES (?,?,?,?,?)",
                    (track_id, "gene", "gene", ref_key, source))
    # 再実行冪等化: 旧実装は `UPDATE node_annot SET gene_cnt=NULL,...` で表を全走査していたが
    # (索引が無いので 199.8M 行スキャン + 全ページ書き換え)、新実装は acc が gene 列を
    # **今回の結果だけで作り直す**ので不要（main が load_existing の skip に gene を入れる）。

    # goto 代表位置(遺伝子毎): 会員ノードの重心 + 最粗(最小 layer)会員の座標
    g_sumx = np.zeros(nfeat); g_sumy = np.zeros(nfeat); g_cnt = np.zeros(nfeat, np.int64)
    g_minlay = np.full(nfeat, 1 << 30, np.int64); g_mlx = np.zeros(nfeat); g_mly = np.zeros(nfeat)
    stats = {"assoc": 0, "exonic": 0, "wide": 0, "nodes": 0, "maxcnt": 0}

    # --- (b) 葉ノードは GRCh38 パスを distill で walk し「実 occurrence 区間」に遺伝子を射影 ---
    # 多重ノード(ref_multi)も、その配列が実際に遺伝子内に落ちた occurrence だけ拾える(=[min,max] 外接
    # ボックスに頼らない)。super-node は下の範囲射影(近似)のまま。distill 未指定なら葉も範囲射影(旧挙動)。
    # leaf_blob[origid(=node_name の n<id>)] = (gene_cnt, blob)。dense→origid は id_map。
    leaf_blob = None
    gene_rep_pos = {}     # fid -> (x,y,layer): goto 代表 = 実 occurrence 葉の座標(粗い super-node でなく葉を使う)
    rep_by_origid = {}    # origid(n<id>) -> [fid]: その葉を goto 代表とする遺伝子群(blobs 走査で座標を拾う)
    if distill_dir:
        import os
        names_d = open(os.path.join(distill_dir, "p_names.txt")).read().splitlines()
        p_off = np.load(os.path.join(distill_dir, "p_off.npy"))
        p_tok = _NpySlices(os.path.join(distill_dir, "p_tok.npy"))
        s_id = np.load(os.path.join(distill_dir, "s_id.npy"))
        s_bp = np.load(os.path.join(distill_dir, "s_bp.npy"))
        id_map = np.load(os.path.join(distill_dir, "id_map.npy"))
        bp_by_dense = np.zeros(int(s_id.max()) + 1, dtype=np.int64)
        bp_by_dense[s_id] = s_bp
        LA_d, LA_f, LA_s, LA_e, LA_x = [], [], [], [], []   # dense, fid, seg_s, seg_e, ex
        gene_rep_dense, gene_rep_bp = {}, {}   # fid -> 代表葉 dense / その ref start(最小=5'端 occurrence)
        walked = 0
        for k, nm in enumerate(names_d):
            if _pansn_sample(nm).lower() != ref_path_key.lower():
                continue          # 大小無視・'#'/'.'両対応('grch38' が 'GRCh38#chrY'/'GRCh38.chr1' に一致)
            cid = name2cid.get(_pansn_contig(nm))
            glist = gene_by_contig.get(cid) if cid is not None else None
            if not glist:
                continue
            walked += 1
            a, b = int(p_off[k]), int(p_off[k + 1])
            toks = np.asarray(p_tok[a:b], dtype=np.int64)
            seglen = bp_by_dense[toks]
            start = np.empty(len(toks), dtype=np.int64)
            start[0] = 0
            np.cumsum(seglen[:-1], out=start[1:])          # 参照は連続タイル: start[i+1]=end[i]
            end = start + seglen
            for feature_id, gs, ge, gid in glist:
                lo = max(int(np.searchsorted(start, gs, side="right")) - 1, 0)
                hi = int(np.searchsorted(start, ge, side="left"))
                if hi <= lo:
                    continue
                os_, oe, od = start[lo:hi], end[lo:hi], toks[lo:hi]
                keep = (os_ < ge) & (oe > gs)              # 実際に重なる occurrence のみ
                os_, oe, od = os_[keep], oe[keep], od[keep]
                if od.size == 0:
                    continue
                # goto 代表 = この遺伝子の最小 ref start(5'端)の occurrence 葉。粗い super-node でなく実葉位置へ。
                _ai = int(np.argmin(os_)); _ms = int(os_[_ai])
                if feature_id not in gene_rep_bp or _ms < gene_rep_bp[feature_id]:
                    gene_rep_bp[feature_id] = _ms; gene_rep_dense[feature_id] = int(od[_ai])
                ex = exons.get(gid)
                if ex:
                    ex_s = np.fromiter((e[0] for e in ex), np.int64, len(ex))
                    ex_e = np.fromiter((e[1] for e in ex), np.int64, len(ex))
                    exon = np.any((ex_s[None, :] < oe[:, None]) & (ex_e[None, :] > os_[:, None]),
                                  axis=1).astype(np.uint8)
                else:
                    exon = np.zeros(od.size, np.uint8)
                LA_d.append(od); LA_f.append(np.full(od.size, feature_id, np.int64))
                LA_s.append(np.maximum(os_, gs)); LA_e.append(np.minimum(oe, ge)); LA_x.append(exon)
        _lap("gene.2 葉の walk")
        leaf_blob = _LeafBlobs()
        if LA_d:
            Ad = np.concatenate(LA_d); Af = np.concatenate(LA_f)
            As = np.concatenate(LA_s); Ae = np.concatenate(LA_e); Ax = np.concatenate(LA_x)
            # (葉 dense, 遺伝子 fid) で dedup: 同一遺伝子に複数 occurrence(反復)でも 1 エントリ。
            # exonic は OR(いずれかの occurrence が exon なら exon), seg はその代表。
            key = Ad.astype(np.int64) * (nfeat + 1) + Af.astype(np.int64)
            order = np.lexsort((-(Ax.astype(np.int64)), key))   # key 昇順, 同 key 内は exonic 降順
            key = key[order]; Ad = Ad[order]; Af = Af[order]; As = As[order]; Ae = Ae[order]; Ax = Ax[order]
            keep = np.empty(key.size, bool); keep[0] = True; keep[1:] = key[1:] != key[:-1]
            Ad = Ad[keep]; Af = Af[keep].astype(np.uint32)
            As = As[keep].astype(np.uint32); Ae = Ae[keep].astype(np.uint32); Ax = Ax[keep]
            # Ad は key 順＝dense の昇順。葉ごとの blob を 1 本の pool にまとめて詰める（11-21 C1。以前は葉ごとに _pack_gene_blob）
            si = np.flatnonzero(np.concatenate(([True], Ad[1:] != Ad[:-1])))
            uq = Ad[si]
            cnt, off, pool = _pack_gene_pool(Af, As, Ae, Ax, si)
            del Af, As, Ae
            leaf_blob.set(id_map[uq - 1].astype(np.int64), cnt, acc.add_gene_pool(pool) + off)   # dense は 1-based → id_map[d-1]=元id
            del pool
            if cnt.size and int(cnt.max()) > stats["maxcnt"]:
                stats["maxcnt"] = int(cnt.max())
            stats["assoc"] += int(Ad.size); stats["exonic"] += int(Ax.sum()); stats["nodes"] += uq.size
        print(f"  [gene walk] ref-path={ref_path_key} paths={walked} "
              f"leaf-assoc={stats['assoc']} leaf-nodes={len(leaf_blob)}")
        for _fid, _dense in gene_rep_dense.items():
            rep_by_origid.setdefault(int(id_map[_dense - 1]), []).append(_fid)  # dense 1-based

    def flush(cid, rid, bp, bpe0, x, y, lay):
        """1 contig ぶんの super-node 群に遺伝子を射影する。引数は **numpy 配列**
        （旧: DB 行のリスト）。呼び側が contig ごとに切って渡す。"""
        glist = gene_by_contig.get(cid)
        if not glist:
            return
        bpe = np.where(bpe0 > bp, bpe0, bp + 1)
        order = np.argsort(bp, kind="stable")
        bp_s = bp[order]; bpe_s = bpe[order]
        length = bpe_s - bp_s
        narrow = length <= _GENE_WIDE_LEN
        ns_start, ns_end, ns_o = bp_s[narrow], bpe_s[narrow], order[narrow]
        wmask = ~narrow
        wd_start, wd_end, wd_o = bp_s[wmask], bpe_s[wmask], order[wmask]
        stats["wide"] += int(wmask.sum())

        P_node, P_fid, P_s, P_e, P_ex = [], [], [], [], []
        for feature_id, gs, ge, gid in glist:
            lo = int(np.searchsorted(ns_start, gs - _GENE_WIDE_LEN, side="left"))
            hi = int(np.searchsorted(ns_start, ge, side="left"))
            cs, ce, co = ns_start[lo:hi], ns_end[lo:hi], ns_o[lo:hi]
            keep = ce > gs
            cs, ce, co = cs[keep], ce[keep], co[keep]
            if wd_start.size:
                wk = (wd_start < ge) & (wd_end > gs)
                cs = np.concatenate([cs, wd_start[wk]])
                ce = np.concatenate([ce, wd_end[wk]])
                co = np.concatenate([co, wd_o[wk]])
            if co.size == 0:
                continue
            ex = exons.get(gid)
            if ex:
                ex_s = np.fromiter((e[0] for e in ex), np.int64, len(ex))
                ex_e = np.fromiter((e[1] for e in ex), np.int64, len(ex))
                # ★2 次元ブロードキャスト `(ex_s[None,:] < ce[:,None]) & ...` は
                #   (候補ノード数 × エクソン数) の bool 配列を作る。WG では
                #   (65,799 × 1,400) = 88MiB が 2 本必要になり s_vmem の仮想上限で落ちた
                #   （物理は余っていた。memory: hpc-svmem-is-virtual-arena-cap）。
                #   区間の重なりは searchsorted + 終端の累積 max で厳密に同じ答えが出る:
                #     「ex_s < ce を満たすエクソン(=先頭から j まで)の中に ex_e > cs があるか」
                #     ⇔ prefix_max(ex_e)[j] > cs
                #   エクソンが重なっていても順不同でも正しい（累積 max がそれを吸収する）。
                so = np.argsort(ex_s, kind="stable")
                ex_s = ex_s[so]
                ex_emax = np.maximum.accumulate(ex_e[so])
                j = np.searchsorted(ex_s, ce, side="left") - 1
                exonic = np.zeros(co.size, np.uint8)
                ok = j >= 0
                if ok.any():
                    exonic[ok] = (ex_emax[j[ok]] > cs[ok]).astype(np.uint8)
            else:
                exonic = np.zeros(co.size, np.uint8)
            seg_s = np.maximum(cs, gs)
            seg_e = np.minimum(ce, ge)
            P_node.append(co); P_fid.append(np.full(co.size, feature_id, np.int64))
            P_s.append(seg_s); P_e.append(seg_e); P_ex.append(exonic)
            stats["assoc"] += int(co.size); stats["exonic"] += int(exonic.sum())
            # goto 集計
            g_sumx[feature_id] += float(x[co].sum()); g_sumy[feature_id] += float(y[co].sum())
            g_cnt[feature_id] += co.size
            j = int(co[int(np.argmin(lay[co]))])
            if lay[j] < g_minlay[feature_id]:
                g_minlay[feature_id] = int(lay[j]); g_mlx[feature_id] = x[j]; g_mly[feature_id] = y[j]

        if not P_node:
            return
        A_node = np.concatenate(P_node)
        A_fid = np.concatenate(P_fid).astype(np.uint32)
        A_s = np.concatenate(P_s).astype(np.uint32)
        A_e = np.concatenate(P_e).astype(np.uint32)
        A_ex = np.concatenate(P_ex)
        o2 = np.argsort(A_node, kind="stable")        # ノードでグループ化(contig 内の小ソート)
        A_node = A_node[o2]; A_fid = A_fid[o2]; A_s = A_s[o2]; A_e = A_e[o2]; A_ex = A_ex[o2]
        start_idx = np.flatnonzero(np.concatenate(([True], A_node[1:] != A_node[:-1])))
        uniq = A_node[start_idx]
        stats["nodes"] += uniq.size
        cnt, off, pool = _pack_gene_pool(A_fid, A_s, A_e, A_ex, start_idx)   # 11-21 C1: ノードごとの blob をまとめて
        if uniq.size:
            stats["maxcnt"] = max(stats["maxcnt"], int(cnt.max()))
        acc.set_gene(rid[uniq], cnt, acc.add_gene_pool(pool) + off)

    def blobs():
        # 1回のフルスキャンで葉(n<id>: walk 由来 leaf_blob を即書き)と super-node(G/S: 範囲射影)を両方処理。
        # → 葉用の別スキャンを削減。node_name は SELECT 末尾(flush の rec[0..6] を保つ)。
        # 葉は walk が GRCh38 上で見つけた occurrence なので **ref_bp/ref_contig_id が NULL でも書く**
        # (emitter が一意配置できず ref_bp 未付与の GRCh38 葉が存在する)。よって walk 時は葉('n*')を
        # ref_bp 条件と OR で拾い、cid=None チェックより前に処理する。NOT INDEXED は全行走査なので追加I/Oなし。
        # walk 無し(旧挙動)は葉も範囲射影する(ref_multi 除外)ので leaf 分岐を通さず全て buf へ。
        # ★旧実装は `ORDER BY ref_contig_id` を付けて contig の連続 run を作っていたが、これは
        #   **199.8M 行 × 8 列の外部ソート**（temp_store=FILE なので一時ファイルへ spill）で、
        #   WG の遅さの主因の一つだった。ソートは DB にやらせず、rowid 順（= B-tree の素の順 =
        #   順次読み）で読んで **contig ごとに numpy 配列へ振り分ける**。
        #   ref contig は GRCh38 で 25 本程度なので、振り分け先はごく少数。
        where = ("ref_bp IS NOT NULL OR node_name GLOB 'n*'" if leaf_blob is not None
                 else "ref_bp IS NOT NULL AND (ref_multi IS NULL OR ref_multi = 0)")
        rcur = con.execute(
            "SELECT rowid, ref_contig_id, ref_bp, ref_bp_end, xCoord, yCoord, layer_index, node_name "
            "FROM nodes NOT INDEXED WHERE " + where)
        C = [[], [], [], [], [], [], []]          # rid, cid, bp, bpe, x, y, lay のチャンク列
        while True:
            recs = rcur.fetchmany(_READ_CHUNK)
            if not recs:
                break
            keep = []; L_rid = []; L_oid = []
            for rec in recs:
                if leaf_blob is not None and rec[7] and rec[7][0] == 'n':  # 葉: walk 済 → 即書き
                    _oid = int(rec[7][1:])
                    L_rid.append(rec[0]); L_oid.append(_oid)
                    _reps = rep_by_origid.get(_oid)
                    if _reps:                          # この葉を goto 代表とする遺伝子に実座標を記録
                        for _fid in _reps:             # 同一 origid が複数層なら最細層(max layer)
                            _prev = gene_rep_pos.get(_fid)
                            if _prev is None or rec[6] > _prev[2]:
                                gene_rep_pos[_fid] = (rec[4], rec[5], rec[6])
                    continue
                if rec[1] is None:
                    continue
                keep.append(rec)                  # super(walk時) / 全ノード(非walk時)
            if L_rid:
                leaf_blob.feed(acc, np.array(L_rid, np.int64), np.array(L_oid, np.int64))
            if not keep:
                continue
            m = len(keep)
            C[0].append(np.fromiter((r[0] for r in keep), np.int64, m))
            C[1].append(np.fromiter((r[1] for r in keep), np.int64, m))
            C[2].append(np.fromiter((r[2] if r[2] is not None else 0 for r in keep), np.int64, m))
            C[3].append(np.fromiter((r[3] if r[3] is not None else -1 for r in keep), np.int64, m))
            C[4].append(np.fromiter((r[4] if r[4] is not None else 0.0 for r in keep), np.float64, m))
            C[5].append(np.fromiter((r[5] if r[5] is not None else 0.0 for r in keep), np.float64, m))
            C[6].append(np.fromiter((r[6] if r[6] is not None else 0 for r in keep), np.int64, m))
        if not C[0]:
            return
        rid, cidv, bp, bpe0, x, y, lay = (np.concatenate(c) for c in C)
        C = None
        o = np.argsort(cidv, kind="stable")       # contig でグループ化（contig 数は数十）
        cs = cidv[o]
        uq, si = np.unique(cs, return_index=True)
        ei = np.append(si[1:], cs.size)
        for k in range(uq.size):
            g = o[si[k]:ei[k]]
            flush(int(uq[k]), rid[g], bp[g], bpe0[g], x[g], y[g], lay[g])

    def blobs_cols():
        """blobs と同じ行・同じ順・同じ値を、1 回の順読みで持った列から（11-20）。
        葉（名前が n）: rowid の順に leaf_blob を出し、goto 代表の座標を記録。それ以外: contig ごとに flush"""
        nm = cols.node_name; rid_all = cols.rid
        isn = (nm >= 0) & ((nm >> 40) == 0)                 # node_name GLOB 'n*'（n＋整数）
        if leaf_blob is not None:
            li = np.flatnonzero(isn); oid = nm[li] & (_SH - 1)
            if leaf_blob:
                leaf_blob.feed(acc, rid_all[li], oid)
            if rep_by_origid:
                rk = np.fromiter(rep_by_origid.keys(), np.int64, len(rep_by_origid))
                hit = np.isin(oid, rk)
                for i, o in zip(li[hit].tolist(), oid[hit].tolist()):   # rowid の順。同じ origid が複数層なら最細層（同点は先）
                    lay_i = int(cols.layer_index[i])
                    for _fid in rep_by_origid[o]:
                        _prev = gene_rep_pos.get(_fid)
                        if _prev is None or lay_i > _prev[2]:
                            gene_rep_pos[_fid] = (float(cols.xCoord[i]), float(cols.yCoord[i]), lay_i)
            keep = ~isn & (cols.ref_bp != -1) & (cols.ref_contig_id != -1)
        else:
            keep = (cols.ref_bp != -1) & ((cols.ref_multi == -1) | (cols.ref_multi == 0)) & (cols.ref_contig_id != -1)
        k = np.flatnonzero(keep)
        if k.size == 0:
            return
        rid = rid_all[k]; cidv = cols.ref_contig_id[k]; bp = cols.ref_bp[k]; bpe0 = cols.ref_bp_end[k]
        x = cols.xCoord[k]; x = np.where(np.isnan(x), 0.0, x)
        y = cols.yCoord[k]; y = np.where(np.isnan(y), 0.0, y)
        lay = cols.layer_index[k]; lay = np.where(lay == -1, 0, lay)
        o = np.argsort(cidv, kind="stable")
        cs = cidv[o]
        si = np.flatnonzero(np.concatenate(([True], cs[1:] != cs[:-1])))   # 11-21: np.unique は並べ替えをもう 1 回する（全ゲノムで仮想メモリの上限に当たった）
        ei = np.append(si[1:], cs.size)
        del cs
        for kk in range(si.size):
            g = o[si[kk]:ei[kk]]
            flush(int(cidv[g[0]]), rid[g], bp[g], bpe0[g], x[g], y[g], lay[g])

    _lap("gene.3 葉の blob")
    acc._need_gene()
    blobs_cols() if cols is not None else blobs()   # DB へは書かず配列へ（acc.set_gene）。書き出しは main の acc.write()

    _lap("gene.4 ノードへ")
    # feature_dict(+goto 代表位置) を書く
    frows = []
    for fid_, name, attrs in feat_rows:
        if fid_ in gene_rep_pos:
            # walk 由来: goto 代表 = 実 occurrence 葉の座標(遺伝子ごとに distinct)。粗い super-node に潰れない。
            _rx, _ry, _rl = gene_rep_pos[fid_]
            cx = float(_rx); cy = float(_ry); lay = int(_rl)
        elif g_cnt[fid_] > 0:
            # 非walk(範囲射影)フォールバック: 最粗(最小 layer)会員ノードの実座標。重心(mean)だとグラフ
            # レイアウト上どのノードからも離れた点になり得る(座標は非線形)ため使わない。
            cx = float(g_mlx[fid_]); cy = float(g_mly[fid_])
            lay = int(g_minlay[fid_])
        else:
            cx = cy = None; lay = None
        frows.append((fid_, track_id, name, attrs, cx, cy, lay))
    cur.executemany("INSERT INTO feature_dict(feature_id,track_id,name,attrs,cx,cy,layer) "
                    "VALUES (?,?,?,?,?,?,?)", frows)

    # gene_exons: マージ exon に転写方向で番号(strand-aware)。exon/intron 塗り分け用。
    cur.execute("CREATE TABLE IF NOT EXISTS gene_exons("
                "feature_id INTEGER, track_id INTEGER, exon_no INTEGER, start INTEGER, end INTEGER)")
    cur.execute("DELETE FROM gene_exons WHERE track_id=?", (track_id,))
    ge_rows = []
    for feature_id, cid, gs, ge, gid in gene_list:
        ex = exons.get(gid)
        if not ex:
            continue
        merged = []
        for s, e in sorted(ex):
            if merged and s <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        ordered = merged if genes[gid]["strand"] != '-' else merged[::-1]
        for i, (s, e) in enumerate(ordered, 1):
            ge_rows.append((feature_id, track_id, i, s, e))
    cur.executemany("INSERT INTO gene_exons VALUES (?,?,?,?,?)", ge_rows)
    cur.execute("CREATE INDEX IF NOT EXISTS idx_gene_exons_feat ON gene_exons(feature_id)")
    # max(gene_cnt) を meta に保存(viewer の密度ランプ正規化用。WG では node_annot 全走査が重いため)
    cur.execute("CREATE TABLE IF NOT EXISTS annot_meta(key TEXT PRIMARY KEY, value INTEGER)")
    cur.execute("INSERT OR REPLACE INTO annot_meta VALUES ('max_gene_cnt', ?)", (stats["maxcnt"],))
    dcon.commit()

    _lap("gene.5 辞書")
    print(f"[annotate gene] track_id={track_id} genes={len(feat_rows)} exons={len(ge_rows)} "
          f"assoc(gene-node)={stats['assoc']} (exonic={stats['exonic']}) "
          f"blob-nodes={stats['nodes']} wide={stats['wide']} ref={ref_key}"
          + (f" types={','.join(gene_types)}" if gene_types else ""))


# ---------------------------------------------------------------------------
# region (CHM13 BED を CHM13 パス walk で射影 → node_name → rowid, goto 代表位置付き)
# ---------------------------------------------------------------------------
def _load_distill(d):
    import os
    names = open(os.path.join(d, "p_names.txt")).read().splitlines()
    p_off = np.load(os.path.join(d, "p_off.npy"))
    p_tok = _NpySlices(os.path.join(d, "p_tok.npy"))
    s_id = np.load(os.path.join(d, "s_id.npy"))
    s_bp = np.load(os.path.join(d, "s_bp.npy"))
    id_map = np.load(os.path.join(d, "id_map.npy"))
    bp_by_dense = np.zeros(int(s_id.max()) + 1, dtype=np.int64)
    bp_by_dense[s_id] = s_bp
    return names, p_off, p_tok, bp_by_dense, id_map


def _load_region_bed(path):
    per = {}
    with _open_text(path) as fh:
        for line in fh:
            if not line.strip() or line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            per.setdefault(f[0], []).append((int(f[1]), int(f[2]),
                                             f[3] if len(f) > 3 else "region"))
    return per


def _layer_rowid_ranges(con):
    """層 L -> (rowid_lo, rowid_hi) を返す。rowid が層メジャー昇順でなければ None。

    stats の層別ノード数から境界を出し、実際に引いて確かめる（層数ぶんの点引きだけ）。
    これがあれば「深→浅」の走査を **層ごとの前向きレンジスキャン**に分解できる。
    """
    import json
    try:
        st = json.loads(con.execute("SELECT data FROM stats ORDER BY id LIMIT 1").fetchone()[0])
        ln = st["layer_nodes"]
    except Exception:
        return None
    out, cum = {}, 0
    for L, cnt in enumerate(ln):
        if not cnt:
            continue
        lo, hi = cum + 1, cum + cnt
        for rid in (lo, hi):
            r = con.execute("SELECT layer_index FROM nodes WHERE rowid=?", (rid,)).fetchone()
            if r is None or r[0] != L:
                return None
        out[L] = (lo, hi)
        cum = hi
    if cum != int(con.execute("SELECT MAX(rowid) FROM nodes").fetchone()[0] or 0):
        return None
    return out


def _rowid_is_layer_major(con):
    """`nodes.rowid` が層メジャー昇順か（emitter は層ごとに rid_base を進めて書くのでそのはず）。

    そうなら層順の走査は `ORDER BY rowid` で済み、**199.8M 行の外部ソートを丸ごと省ける**。
    仮定に頼らず、stats の層別ノード数から境界 rowid を出して実際に引いて確かめる
    （層数ぶんの点引きだけ = 数十シーク）。1 つでも違えば False を返して従来の ORDER BY に戻す。"""
    import json
    try:
        st = json.loads(con.execute("SELECT data FROM stats ORDER BY id LIMIT 1").fetchone()[0])
        ln = st["layer_nodes"]
    except Exception:
        return False
    cum = 0
    for L, cnt in enumerate(ln):
        if not cnt:
            continue
        lo, hi = cum + 1, cum + cnt          # 層 L はこの rowid 範囲を占めるはず
        for rid in (lo, hi):
            r = con.execute("SELECT layer_index FROM nodes WHERE rowid=?", (rid,)).fetchone()
            if r is None or r[0] != L:
                return False
        cum = hi
    return cum == int(con.execute("SELECT MAX(rowid) FROM nodes").fetchone()[0] or 0)


def _region_core():
    try:
        import region_core
        return region_core
    except Exception as e:                 # numba が無い環境では以前の numpy・Python の経路
        print(f"  [region] region_core を使えない（{e}）→ numpy の経路", file=sys.stderr)
        return None


def _climb_slots(cols, init, ilo, ihi):
    """_climb_cols と同じ結果を、名前の符号を直接の番地に写して numba で（11-21 seqio x8 C4）。使えないときは None。
    戻り値: (範囲を持つ名前の符号（昇順）, lo, hi, (lb, L0, nb, S))。番地は葉が 番号 − lb、G・S が L0 ＋ 番号 − nb、全部で S"""
    rc = _region_core()
    if rc is None:
        return None
    nm = np.ascontiguousarray(cols.node_name, np.int64); par = np.ascontiguousarray(cols.parent_name, np.int64)
    lay = cols.layer_index
    if lay.size == 0 or not bool((lay[1:] >= lay[:-1]).all()):
        return None                        # 層の順に並んでいない（以前の方法で並べ替える）
    lb, ml, nb, mn, bad = (int(x) for x in rc.scan_codes(nm, par, init))
    L0 = ml - lb + 1; S = L0 + mn - nb + 1
    if bad or S > 4 * max(nm.size, 1) + 16:
        return None                        # 形でない名前・番号が疎ら（以前の方法で）
    kind = np.zeros(max(mn - nb + 1, 0), np.int8)
    if not rc.kinds_of(nm, par, nb, kind):
        return None                        # G と S の番号が重なる
    lo = np.full(S, np.iinfo(np.int64).max, np.int64); hi = np.full(S, -1, np.int64); have = np.zeros(S, bool)
    lo[init - lb] = ilo; hi[init - lb] = ihi; have[init - lb] = True     # 葉の番地は 番号 − lb
    Ls = np.unique(lay)
    b = np.searchsorted(lay, Ls, side="left"); e = np.searchsorted(lay, Ls, side="right")
    rc.climb(nm, par, b[::-1].copy(), e[::-1].copy(), lb, L0, nb, lo, hi, have)   # 深い層から
    leaf = np.flatnonzero(have[:L0])
    v = np.flatnonzero(have[L0:]); kv = kind[v]
    g = v[kv == 1]; s_ = v[kv == 2]
    codes = np.concatenate([leaf + lb, g + nb + _SH, s_ + nb + 2 * _SH])   # 葉 < G < S で、それぞれ番号の昇順＝符号の昇順
    sl = np.concatenate([leaf, L0 + g, L0 + s_])
    print(f"  [region climb] 列から（層 {Ls.size}、直接の番地 {S:,}）")
    return codes, lo[sl], hi[sl], (lb, L0, nb, S)


def _climb_cols(cols, present, cmin, cmax, id_map):
    """region の範囲を子から親へ伝える（以前の「深い層から浅い層へ、層の中は rowid の順に、名前の辞書で min/max」と同じ規則）を配列で。

    名前を符号にし、層ごとに (子, 親) の対をまとめて伝える。層の中で「ある行の親が、同じ層の別の行の子でもある」ときだけ、
    順に伝えるか同時に伝えるかで結果が変わりうるので、その層だけ以前と同じく 1 行ずつ伝える（chrY・chr202122v2 では 0 層）。
    戻り値: (範囲を持つ名前の符号（昇順）, lo, hi)"""
    nm = cols.node_name; par = cols.parent_name; lay = cols.layer_index
    init = id_map[present - 1].astype(np.int64)          # dense は 1 始まり → 元の id（n<id> の符号は種類 0）
    got = _climb_slots(cols, init, cmin[present], cmax[present])
    if got is not None:
        return got
    valid = (par != -1) & (par != nm)                     # par is None or par == nm は飛ばす
    U = np.unique(np.concatenate([init, nm[valid], par[valid]]))
    BIG = np.iinfo(np.int64).max
    lo = np.full(U.size, BIG, np.int64); hi = np.full(U.size, -1, np.int64); have = np.zeros(U.size, bool)
    iu = np.searchsorted(U, init)
    lo[iu] = cmin[present]; hi[iu] = cmax[present]; have[iu] = True
    # 層の行の範囲（rowid は層の順のはず。違えば層で安定に並べ替える＝以前の ORDER BY layer_index DESC 相当）
    if lay.size and (lay[1:] >= lay[:-1]).all():
        order = None
        Ls = np.unique(lay)
        b = np.searchsorted(lay, Ls, side="left"); e = np.searchsorted(lay, Ls, side="right")
        seg = {int(L): (int(b_), int(e_)) for L, b_, e_ in zip(Ls, b, e)}
    else:
        order = np.argsort(-lay, kind="stable"); ls = lay[order]
        Ls = np.unique(lay)
        seg = {int(L): (int(np.searchsorted(-ls, -L, side="left")), int(np.searchsorted(-ls, -L, side="right"))) for L in Ls}
    nseq = 0
    for L in sorted(seg, reverse=True):
        b_, e_ = seg[L]
        rows = np.arange(b_, e_) if order is None else order[b_:e_]
        rows = rows[valid[rows]]
        if rows.size == 0:
            continue
        ni = np.searchsorted(U, nm[rows]); pi = np.searchsorted(U, par[rows])
        if np.intersect1d(ni, pi).size:                # 層の中の依存 → 以前と同じく 1 行ずつ
            nseq += 1
            for a_, p_ in zip(ni.tolist(), pi.tolist()):
                if not have[a_]:
                    continue
                if not have[p_]:
                    lo[p_] = lo[a_]; hi[p_] = hi[a_]; have[p_] = True
                else:
                    if lo[a_] < lo[p_]: lo[p_] = lo[a_]
                    if hi[a_] > hi[p_]: hi[p_] = hi[a_]
            continue
        m = have[ni]
        if not m.any():
            continue
        np.minimum.at(lo, pi[m], lo[ni[m]]); np.maximum.at(hi, pi[m], hi[ni[m]]); have[pi[m]] = True
    print(f"  [region climb] 列から（層 {len(seg)}、1 行ずつ伝えた層 {nseq}）")
    return U[have], lo[have], hi[have], None


def annotate_region(con, dcon, bed_path, ref_key, distill_dir, source, acc,
                    dry_run=False, min_frac=0.5, cols=None):
    names, p_off, p_tok, bp_by_dense, id_map = _load_distill(distill_dir)
    bed = _load_region_bed(bed_path)
    classes = sorted({c for rows in bed.values() for (_, _, c) in rows})
    class_id = {c: i for i, c in enumerate(classes)}

    BASE = 1 << 40                    # 複数 CHM13 contig の座標衝突回避(1 contig なら base=0)
    contig_base = {}
    leaf_hit = np.zeros(bp_by_dense.size, bool)     # 区間に掛かった葉（dense）。数えるだけ（以前の node_class の大きさ）
    stats = {c: [0, 1 << 62, 0] for c in classes}
    cmin = np.full(bp_by_dense.size, 1 << 62, dtype=np.int64)
    cmax = np.full(bp_by_dense.size, -1, dtype=np.int64)
    walked = 0
    for k, nm in enumerate(names):
        sample, contig = _pansn_sample(nm), _pansn_contig(nm)
        if sample.lower() != ref_key.lower() or contig not in bed:   # '#'/'.'両対応・大小無視
            continue
        if contig not in contig_base:
            contig_base[contig] = len(contig_base) * BASE
        base = contig_base[contig]
        walked += 1
        a, b = int(p_off[k]), int(p_off[k + 1])
        toks = np.asarray(p_tok[a:b], dtype=np.int64)
        bp = bp_by_dense[toks]
        start = np.empty(len(toks), dtype=np.int64)
        start[0] = 0
        np.cumsum(bp[:-1], out=start[1:])
        end = start + bp
        np.minimum.at(cmin, toks, start + base)
        np.maximum.at(cmax, toks, end + base)
        # 区間に掛かる位置（start < be かつ end > bs）は連続した範囲: start・end はどちらも広義の昇順（end[i] = start[i+1]）。
        # 11-21 C2: 以前は区間ごとにパス全長へ比較を作り、当たった葉ごとに名前の文字列を作って辞書へ入れていた（数えるためだけ）
        for (bs, be, cls) in bed[contig]:
            lo = int(np.searchsorted(end, bs, side="right")); hi = int(np.searchsorted(start, be, side="left"))
            if hi <= lo:
                continue
            leaf_hit[toks[lo:hi]] = True
            s = stats[cls]; s[0] += hi - lo
            s[1] = min(s[1], int(start[lo:hi].min())); s[2] = max(s[2], int(end[lo:hi].max()))

    _lap("region.1 walk")
    print(f"[annotate region] ref={ref_key} paths_walked={walked} "
          f"leaf-hits(distinct node)={int(leaf_hit.sum())} classes={classes}")
    for c in classes:
        s = stats[c]
        print(f"  {c:12} leaf-marks={s[0]:8} CHM13 pos[{s[1] if s[0] else 0:,},{s[2]:,}]")
    if dry_run:
        print("  (dry-run: DB 未書き込み)")
        return

    # --- in-memory 森 climb: 葉の CHM13 範囲(offset)を parent 森で min/max 伝播 ---
    # 旧: _rng temp + 18連 SQL self-join(node_name×layer で 258GB を毎回引く=WG で random I/O 律速)。
    # 新: nodes を layer 深→浅で順次1回読み、rng[node_name]=[cmin,cmax] 辞書(=CHM13 被覆部分木のみ)で
    #     child→parent 伝播。DB ランダムアクセス無し。木サイズはグラフ上限(パス数非依存)でメモリ許容範囲。
    present = np.nonzero(cmax >= 0)[0]
    cur = dcon.cursor()                  # 辞書は dcon（本体には書かない）
    if cols is not None:
        cov_codes, cov_lo, cov_hi, slots = _climb_cols(cols, present, cmin, cmax, id_map)
    else:
        cov_codes = None; slots = None
        rng = {}
        for d in present.tolist():
            rng["n" + str(int(id_map[d - 1]))] = [int(cmin[d]), int(cmax[d])]   # dense 1-based
        # 深→浅の順で子から親へ伝播する。順序の作り方が性能を決める:
        #   ・`ORDER BY layer_index DESC` … 199.8M 行の**外部ソート**（旧実装）
        #   ・`ORDER BY rowid DESC` ……… ソートは消えるが **逆方向スキャン**になり、
        #       Lustre の readahead は前向きしか検知しないので **全ページがランダム読み**に化ける。
        #       2026-08-10 実測: OST が 1.4GB/s 出る状況で 0.35 MB/s / CPU 3%（4000 分の 1）。
        #       7.4M ページ × 13.8ms ≒ 28 時間。私がこれを入れて大幅に遅くした。
        #   ・**層ごとの前向きレンジスキャンを深い層から順に並べる**（採用）…
        #       各スキャンが前向きなので readahead が効き、かつ層順は保てる。
        #       rowid は層メジャーなので `WHERE rowid BETWEEN lo AND hi` で層を切り出せる。
        _ranges = _layer_rowid_ranges(con)
        print(f"  [region climb] 層別 rowid 範囲={'取得できた' if _ranges else '取れない'} "
              f"→ {'層ごとの前向きスキャン(深→浅)' if _ranges else 'ORDER BY layer_index DESC(外部ソート)'}")
        if _ranges:
            scans = [con.execute("SELECT node_name, layer_index, parent_name FROM nodes NOT INDEXED "
                                 "WHERE rowid BETWEEN ? AND ?", _ranges[L])
                     for L in sorted(_ranges, reverse=True)]
        else:
            scans = [con.execute("SELECT node_name, layer_index, parent_name FROM nodes NOT INDEXED "
                                 "ORDER BY layer_index DESC")]
        for scur in scans:
            while True:
                recs = scur.fetchmany(_READ_CHUNK)
                if not recs:
                    break
                for nm, lay, par in recs:        # 深→浅: 子は先に確定済 → 親へ min/max 伝播
                    r = rng.get(nm)
                    if r is None or par is None or par == nm:
                        continue
                    pr = rng.get(par)
                    if pr is None:
                        rng[par] = [r[0], r[1]]
                    else:
                        if r[0] < pr[0]:
                            pr[0] = r[0]
                        if r[1] > pr[1]:
                            pr[1] = r[1]

    _lap("region.2 climb")
    # --- 重なり割合 >= min_frac のノードを region-class に(offset 込み interval, searchsorted) ---
    ivs = sorted((bs + base, be + base, class_id[cls])
                 for contig, base in contig_base.items() for (bs, be, cls) in bed[contig])
    ib_s = np.fromiter((v[0] for v in ivs), np.int64, len(ivs))
    ib_e = np.fromiter((v[1] for v in ivs), np.int64, len(ivs))
    ib_c = np.fromiter((v[2] for v in ivs), np.int64, len(ivs))
    nlast = len(ivs) - 1

    # rng(covered names) をベクトル化マーキング → marks{name: class}(min_frac 以上で最大重なりクラス)
    if cov_codes is None:
        names_cov = list(rng.keys())
    else:                                  # 11-20: 名前の符号（昇順）と範囲の配列
        names_cov = cov_codes
    marks = {}
    mk_i, mk_c = [], []                    # cols のとき: names_cov の添字とクラス
    for i0 in range(0, len(names_cov), _READ_CHUNK):
        chunk = names_cov[i0:i0 + _READ_CHUNK]
        m = len(chunk)
        if cov_codes is None:
            lo = np.fromiter((rng[n][0] for n in chunk), np.int64, m)
            hi = np.fromiter((rng[n][1] for n in chunk), np.int64, m)
        else:
            lo = cov_lo[i0:i0 + m]; hi = cov_hi[i0:i0 + m]
        span = np.maximum(hi - lo, 1)
        il = np.clip(np.searchsorted(ib_s, lo, side="right") - 1, 0, nlast)
        ih = np.clip(np.searchsorted(ib_s, np.maximum(hi - 1, lo), side="right") - 1, 0, nlast)
        best_c = np.full(m, -1, dtype=np.int64)
        single = il == ih
        if single.any():
            idx = np.nonzero(single)[0]
            b1 = il[idx]
            ov = np.minimum(hi[idx], ib_e[b1]) - np.maximum(lo[idx], ib_s[b1])
            ok = (ov > 0) & (ov / span[idx] >= min_frac)
            best_c[idx[ok]] = ib_c[b1[ok]]
        multi_i = np.nonzero(~single)[0]
        rc = _region_core() if multi_i.size else None
        if rc is not None:                 # 11-21 C4: 複数の区間に掛かるノードを numba で（以前と同じ比べ方・同点の扱い）
            rc.best_multi(multi_i.astype(np.int64), lo.astype(np.int64), hi.astype(np.int64), span.astype(np.int64),
                          il.astype(np.int64), ih.astype(np.int64), ib_s, ib_e, ib_c, float(min_frac), best_c)
            multi_i = multi_i[:0]
        for i in multi_i:
            lo_i, hi_i, sp_i = int(lo[i]), int(hi[i]), int(span[i])
            bestf, bestc = min_frac, -1
            for t in range(int(il[i]), int(ih[i]) + 1):
                ov = min(hi_i, int(ib_e[t])) - max(lo_i, int(ib_s[t]))
                if ov > 0 and ov / sp_i >= bestf:
                    bestf, bestc = ov / sp_i, int(ib_c[t])
            if bestc >= 0:
                best_c[i] = bestc
        if cov_codes is None:
            for i in np.nonzero(best_c >= 0)[0]:
                marks[chunk[i]] = int(best_c[i])
        else:
            nz = np.nonzero(best_c >= 0)[0]; mk_i.append(nz + i0); mk_c.append(best_c[nz])
    if cov_codes is None:
        n_marks = len(marks)
    else:
        mk_i = np.concatenate(mk_i) if mk_i else np.zeros(0, np.int64)
        mcode = names_cov[mk_i]; mcls = np.concatenate(mk_c) if mk_c else np.zeros(0, np.int64)   # mcode は昇順
        n_marks = int(mcode.size)

    _lap("region.3 重なり")
    # --- marks(node_name) を rowid に解決して node_annot へ + goto 集計(1 順次スキャン, in-memory) ---
    cur.execute("DROP TABLE IF EXISTS region_dict")
    cur.execute("CREATE TABLE region_dict("
                "region_id INTEGER PRIMARY KEY, name TEXT, ref_key TEXT, cx REAL, cy REAL, layer INTEGER)")
    goto = {i: [0.0, 0.0, 0, 1 << 30] for i in range(len(classes))}   # cls -> [sumx,sumy,cnt,minlayer]

    def region_annot_rows():
        rcur = con.execute("SELECT rowid, node_name, xCoord, yCoord, layer_index FROM nodes NOT INDEXED")
        while True:
            recs = rcur.fetchmany(_READ_CHUNK)
            if not recs:
                break
            for rid, nm, x, y, lay in recs:
                cls = marks.get(nm)
                if cls is None:
                    continue
                g = goto[cls]
                g[0] += (x or 0.0); g[1] += (y or 0.0); g[2] += 1
                if lay is not None and lay < g[3]:
                    g[3] = lay
                yield (rid, cls)

    if cov_codes is None:
        n_rows = acc.feed_region(region_annot_rows())   # DB へは書かず配列へ
    else:   # 11-20: 1 回の順読みで持った列から。goto の和は以前と同じく rowid の順に 1 つずつ足す（cumsum は逐次の和）
        nm = cols.node_name
        if slots is not None:              # 11-21 C4: 名前 → クラスを直接の番地で（147M 行の searchsorted をしない）
            lb, L0, nb, S = slots
            cls_slot = np.full(S, -1, np.int16)
            cls_slot[np.where((mcode >> 40) == 0, mcode - lb, L0 + (mcode & (_SH - 1)) - nb)] = mcls
            cls_row = np.empty(nm.size, np.int16)
            _region_core().classes_of_rows(np.ascontiguousarray(nm, np.int64), lb, L0, nb, cls_slot, cls_row)
            del cls_slot
            hi_ = np.flatnonzero(cls_row >= 0)
            cls_h = cls_row[hi_].astype(np.int64)
            del cls_row
        else:
            k = np.searchsorted(mcode, nm)
            hit = np.zeros(nm.size, bool)
            if mcode.size:
                hit = (k < mcode.size) & (mcode[np.minimum(k, mcode.size - 1)] == nm) & (nm != -1)
            hi_ = np.flatnonzero(hit)
            cls_h = mcls[k[hi_]]
        xh = cols.xCoord[hi_]; yh = cols.yCoord[hi_]; lh = cols.layer_index[hi_]
        xh = np.where(np.isnan(xh) | (xh == 0), 0.0, xh); yh = np.where(np.isnan(yh) | (yh == 0), 0.0, yh)   # (x or 0.0)
        for ci_ in range(len(classes)):
            sel = cls_h == ci_
            cnt = int(sel.sum())
            if not cnt:
                continue
            g = goto[ci_]
            g[0] = float(np.cumsum(xh[sel])[-1]); g[1] = float(np.cumsum(yh[sel])[-1]); g[2] = cnt
            lm = lh[sel]; lm = lm[lm != -1]
            if lm.size and int(lm.min()) < g[3]:
                g[3] = int(lm.min())
        n_rows = acc.feed_region_arrays(cols.rid[hi_], cls_h)

    _lap("region.4 rowid へ")
    rdrows = []
    for c in classes:
        i = class_id[c]; g = goto[i]
        if g[2] > 0:
            rdrows.append((i, c, ref_key, g[0] / g[2], g[1] / g[2], (g[3] if g[3] < (1 << 30) else None)))
        else:
            rdrows.append((i, c, ref_key, None, None, None))
    cur.executemany("INSERT INTO region_dict VALUES (?,?,?,?,?,?)", rdrows)
    cur.execute("CREATE TABLE IF NOT EXISTS annot_track("
                "track TEXT, kind TEXT, ref_key TEXT, source TEXT, note TEXT)")
    cur.execute("DELETE FROM annot_track WHERE track='region'")
    cur.execute("INSERT INTO annot_track VALUES (?,?,?,?,?)",
                ("region", "region", ref_key, source,
                 f"{n_rows} rows (climb frac>={min_frac}) / {len(classes)} classes"))
    dcon.commit()
    print(f"  in-mem climb: covered node_name={len(rng) if cov_codes is None else len(cov_codes)} -> marked {n_marks} "
          f"-> node_annot rows(region)={n_rows} (overlap frac >= {min_frac})")


def main():
    ap = argparse.ArgumentParser(
        description="annotate: 構築済みの DB 本体への後付けアノテーション (Part B, per-node blob)")
    ap.add_argument("db")
    ap.add_argument("--band", metavar="cytoBand.txt[.gz]")
    ap.add_argument("--band-ref", default="GRCh38")
    ap.add_argument("--source", default="UCSC hg38 cytoBand")
    ap.add_argument("--gene", metavar="annotation.gtf[.gz]")
    ap.add_argument("--gene-ref", default="GRCh38")
    ap.add_argument("--gene-source", default=None, help="出典の表記（既定: ファイル名に gencode を含めば GENCODE GTF、それ以外はファイル名）")
    ap.add_argument("--gene-type", metavar="csv",
                    help="gene_type を絞る(例 protein_coding,lncRNA)。省略で全 type")
    ap.add_argument("--gene-distill", metavar="DIR",
                    help="葉ノードを GRCh38 パス walk で実 occurrence 射影する distill dir(既定の正確法)。"
                         "super-node は範囲射影。省略時は --distill を流用、どちらも無ければ "
                         "--gene-range-fallback が無い限りエラー(旧・全ノード範囲射影の暗黙採用を防ぐ)")
    ap.add_argument("--gene-ref-path", default="grch38",
                    help="gene walk する distill パスの sample key (既定 grch38, 大小無視)")
    ap.add_argument("--gene-range-fallback", action="store_true",
                    help="distill 無しで旧・全ノード範囲射影(近似)を明示採用(既定は walk 必須)")
    ap.add_argument("--region", metavar="regions.bed")
    ap.add_argument("--region-ref", default="chm13")
    ap.add_argument("--distill")
    ap.add_argument("--region-source", default="T2T-CHM13 cytoBand/CenSat")
    ap.add_argument("--region-min-frac", type=float, default=0.5)
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--ncol", default=None, metavar="PATH",
                    help="ノードの列ファイル（既定は <db>.ncol があればそれ）。本体と合わなければ使わずに本体を順読みする")
    ap.add_argument("--no-ncol", action="store_true", help="列ファイルを使わない（本体を順読みする）")
    ap.add_argument("--sql-scan", action="store_true",
                    help="nodes を以前どおり SQLite でトラックごとに走査する（比較用。既定は 1 回の順読み）")
    ap.add_argument("--annot-out", default=None,
                    help="サイドカーの出力先を明示する（既定 <db>.annot）。別ファイルへ書けば"
                         "既存のアノテを壊さずに作り直せ、複数バージョンを並べて置ける。"
                         "viewer に見せるものは <db>.annot に rename/symlink で切り替える")
    ap.add_argument("--into-db", action="store_true",
                    help="廃止（11-20）。主 DB は読み取り専用で開く。node_annot と辞書は <db>.annot サイドカーにだけ書く")
    args = ap.parse_args()
    _lap()

    if not (args.band or args.gene or args.region):
        ap.error("--band / --gene / --region のいずれかが必要")
    if args.into_db:
        ap.error("--into-db は廃止した（11-20）。主 DB は読み取り専用で開き、<db>.annot サイドカーにだけ書く")
    if args.region and not args.distill:
        ap.error("--region には --distill が必要")
    gene_types = [s.strip() for s in args.gene_type.split(",")] if args.gene_type else None

    # gene 射影の既定 = GRCh38 パス walk(正確法)。distill は --gene-distill か --distill から解決。
    # どちらも無い時は暗黙で旧・範囲射影に落ちないよう、--gene-range-fallback を要求(明示 opt-out)。
    gene_distill = args.gene_distill or args.distill
    if args.gene and not gene_distill and not args.gene_range_fallback:
        ap.error("--gene は既定で --gene-distill DIR(または --distill DIR)による GRCh38 walk 射影を使う。"
                 "distill を渡すか、旧・範囲射影(近似)を使うなら --gene-range-fallback を明示せよ")

    need_db = bool(args.band or args.gene or (args.region and not args.dry_run))
    # 11-20: 主 DB は読み取り専用で開く（以前は辞書の表をここに書いていた。今は dcon に作ってサイドカーへ）
    con = sqlite3.connect(f"file:{os.path.abspath(args.db)}?mode=ro", uri=True) if need_db else None
    # アノテの置き場: 既定は `<db>.annot` サイドカー（新規ファイル＝追記＝物理連続）。
    sc_path = args.annot_out or (args.db + ".annot")
    if con is not None:
        con.execute("PRAGMA cache_size=-2000000")
    acc = None
    dcon = dcon_path = None
    if con is not None:
        # 今回書き換える列は既存値を読む必要が無い。特に gene_blob は WG で 10GB 級なので、
        # --gene を走らせる時にそれを読まないだけで大きく違う。
        skip = set()
        if args.band:
            skip |= {"band_id", "band_multi"}
        if args.gene:
            skip |= {"gene_cnt", "gene_blob"}
        if args.region and not args.dry_run:
            skip |= {"region_class"}
        src = inherit_source(con, args.db, sc_path, skip)
        print(f"[annotate] 前回の結果の引き継ぎ元: {src or '無し（サイドカーが無く、本体にも引き継ぐ列が無い）'}", flush=True)
        dcon, dcon_path = open_dict_db(args.db, sc_path, src)
        acc = AnnotAccum(con, con_path=args.db, dcon=dcon, dcon_path=dcon_path)
        nprev = acc.load_existing(skip=skip, sidecar_path=sc_path, src_path=src)
        if nprev:
            print(f"[annotate] 既存 node_annot から {nprev:,} 行を引き継ぎ"
                  f"（今回書く列 {sorted(skip)} は読み飛ばし）")
    _lap("init")
    cols = None
    if acc is not None and not args.sql_scan:
        need = set()
        if args.band: need |= set(_COLS_BAND)
        if args.gene: need |= set(_COLS_GENE)
        if args.region and not args.dry_run: need |= set(_COLS_REGION)
        if need:
            cols = NodeCols(os.path.abspath(args.db), con, need,
                            ncol_path=False if args.no_ncol else args.ncol)
            _lap("nodes")
    if args.band:
        annotate_band(con, dcon, args.band, args.band_ref, args.source, acc, cols=cols)
        _lap("band")
    if args.gene:
        gsrc = args.gene_source or ("GENCODE GTF" if "gencode" in os.path.basename(str(args.gene)).lower() else os.path.basename(str(args.gene)))
        annotate_gene(con, dcon, args.gene, args.gene_ref, gsrc, acc, gene_types,
                      distill_dir=gene_distill, ref_path_key=args.gene_ref_path, cols=cols)
    if args.region:
        annotate_region(con, dcon, args.region, args.region_ref, args.distill,
                        args.region_source, acc, dry_run=args.dry_run,
                        min_frac=args.region_min_frac, cols=cols)
        _lap("region.5 辞書")
    if acc is not None:
        import time
        t0 = time.time()
        n = acc.write(sidecar_path=sc_path)   # <db>.annot へ直接（物理連続）
        where = f"{sc_path}（新規ファイル＝追記＝物理連続, 索引 idx_na_cov 込み）"
        print(f"[annotate] node_annot を書き出し: {n:,} 行 / {time.time() - t0:.1f}s → {where}")
    if con is not None:
        con.close()
    if dcon is not None:
        dcon.close()
        os.unlink(dcon_path)


if __name__ == "__main__":
    main()
