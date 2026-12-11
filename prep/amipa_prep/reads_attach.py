#!/usr/bin/env python3
"""
reads_attach.py — リード整列（オンデマンド取得）を DB に足す。

per-read 行は DB 本体に入れない。実体は **seekable zstd の GAF**（`zstd_seek.py`。行単位で
ランダム取得できる）に持ち、DB 側は「索引＋サマリ」だけを **サイドカー `<db>.reads`** に入れる。
**base の多層 DB は一切改変しない**（annot と同じ ATTACH 方式）。base からは葉サイズと
maxlayer を読むだけ（読取専用）。

サイドカーに作るもの（チャンク追記型 v2）:
  read_src(sample_no PK, sample_id, path, container, n_reads)  -- サンプル→実体ファイル
  read_chunk(chunk_no PK, sample_no, base_aln_id, n_aln, n_visits)
                                                               -- 追記の単位（下記）
  node_reads(gfa_id, chunk_no, postings BLOB)                  -- 転置索引: ノード→通過リード
                                                               --   aln_id(チャンク内相対 delta+varint)
  read_aln(aln_id PK, sample_no, voff[, read_name])            -- read→位置(voff=非圧縮バイトオフセット)
  leaf_cov(gfa_id PK, depth, cov_bases)                        -- 概観ヒートマップ用(葉平均深度＋分子)。形式 1 は read_cov(node_name PK)
  edge_reads(a, b, support) WITHOUT ROWID, PK(a,b), a<b        -- エッジ太さ(base の edges は触らない)。形式 1 は edge_read_support(名前・両向き)
  read_meta(key, value)                                        -- scheme/容器の設定/base_db 等
実体 = 各サンプルの `<out-dir>/<sample>.gaf.zst`。取得は voff→フレーム→そのフレームだけ展開。

★チャンク（v2 で導入）: 転置索引はノード毎 1 blob ではなく **(ノード, チャンク) 毎 1 blob**。
  チャンクは「path のノード通過数が --chunk-visits に達するか、サンプルが替わったら閉じる」単位で、
  blob 内の delta は **チャンク内の相対 aln_id**（起点 read_chunk.base_aln_id）。これで
    1) 構築メモリがチャンク 1 個分で頭打ちになる（v1 は全リードの通過数に比例して 24GB/WG）
    2) `--append` でサンプルを後から足せる（既存チャンクの行は 1 行も書き換えない）
    3) delta の上限が 1 チャンクのリード数になり、ショートリード数十億本でも 32bit を溢れない
       （v1 は 2^32 本目以降、release ビルドの wrap で索引が黙って壊れた）
  read_cov / edge_read_support は追記のたびに丸ごと作り直す（分子 cov_bases を保存しているので
  加算が成立する。全書換でも INSERT の一括流し込みで、既存 blob の read-modify-write はしない）。

★保存するのは**表示に要る列だけ**。既定で塩基クオリティ `bq:Z` を落とす（`--drop-tags` で変更可）。
  HiFi の GAF は 1 行 ~20KB の **70% が bq:Z** だが、ビューアは一切使わない。落とした上で zstd に
  すると、同じ内容が BGZF の **1/8** に収まる（HPRC の HiFi GAF 256MiB で実測: BGZF 51MB →
  タグ選別 + zstd-9 で 6MB）。元の GAF は入力として手元に残るので、捨てるのは複製の側だけ。

★照合は「DB の葉の名前空間」で行う（v2）。葉 n{id} の id 集合を昇順配列に持ち、
  GAF path のトークンは二分探索（連番なら差分の直アクセス）で葉序数に解決する。
  v1 の「最大 id + 1 の密配列」をやめたので、id が疎（部分グラフ・非連番）でもメモリは葉数比例。
  構築前に先頭 1 万行で一致率を検査し、低ければ**その場で失敗する**（黙って捨てない）。

★サンプル単位の並列（reads-fast, 2026-11-26）: 既定の Rust 経路（reads_core.build_reads_par）はサンプル（GAF）ごとにスレッドを分ける。
  1 サンプルの中も「gzip の展開」「解析」「zstd の圧縮（独立フレームなので並列）」「書き出し」に分ける。
  チャンクはサンプルの中で閉じるので、各サンプルの postings・チャンクの切れ目は他のサンプルに依存しない。閉じたチャンクは
  葉の順の一時ファイル（run、--tmp）に書き、全サンプルが済んだら k-way で併合して node_reads を (gfa_id, chunk_no) の順に入れる
  （＝reads_compact.py で詰め直した形。read_meta に node_reads_order=gfa を書くので rcompact 段は何もしない）。
  辺のリード支持は distill のリンクから作った葉の CSR に数える（ハッシュ表を引かない）。
  座標の深さ（xdepth 段）の材料もこの読みの中で作り、--xdepth-cache に置く（xdepth 段は合うサンプルの node_reads を読まない）。
  出力は以前の build_reads → reads_compact.py と表の中身が同じ（chr20-22・全ゲノム v1 で照合、amipa-lab notes/reads_fast）。
  以前の 1 本の経路は --legacy-rust。

★位置の順（R1、reads-format3 12-11）: 既定で、1 サンプルの GAF の行を「リードの位置」の順に並べ替えてから詰める（外部ソート。
  run の大きさでメモリを押さえる。並べ替えの一時ファイルは --tmp）。位置は経路の葉の Linear の横軸の座標の最小値（.trav の x_of_dense、
  錨でない葉は x_fill）。.trav が無ければ最小の葉 id の順。aln_id もこの順に振るので、Linear の窓のリードは実体の数フレームにまとまり、
  転置索引の差分も小さくなる。read_meta の sorted（linear / leaf / input）に記録する。--sort none で入力の順。

★転置索引の形式 3（R2、同）: node_reads（(gfa_id, chunk_no) ごとに 1 行＋索引）の代わりに node_reads_blk(k INTEGER PRIMARY KEY, data BLOB)。
  1 行 =「連続する gfa_id の B 個の塊 × チャンク」、k = 塊 << 20 | チャンク番号（塊 = gfa_id // B）。data は塊の中の葉 id の昇順に
  [varint(gfa_id − 塊×B), varint(長さ), postings（形式 2 と同じ。チャンク内の相対 aln_id の差分）] を並べたもの。
  B は 1 行の中身の平均が --blk-bytes 前後になるように決め、read_meta の node_blk に書く。行ごとの固定費（形式 2 は表と索引で 1 行 約 30 B）が
  塊の数だけになる。read_meta: reads_schema=chunked-v3、node_reads_format=3。--node-reads-format 2 で以前の形。追記は既存の形式に合わせる。

使い方:
  reads_attach.py BASE_DB --reads HG002=hg002.gaf[.gz] --reads HG003=... --out-dir <実体の保存先>
                          [--sidecar <path>] [--level 6] [--frame-bytes 1048576]
                          [--append] [--chunk-visits N] [--no-name-index]
                          [--threads N] [--tmp DIR] [--xdepth-cache DIR]
"""
import sys, os, re, time, sqlite3, argparse, gzip, array, json
import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HERE)
from zstd_seek import SeekableZstdWriter, DEFAULT_FRAME_BYTES, DEFAULT_LEVEL  # 容器（形式の正）

TOK = re.compile(r'([<>])(\d+)')
LEAF_RE = re.compile(r'n(\d+)$')

# 保存時に捨てる GAF タグ（2 文字のタグ名）。既定は塩基クオリティのみ。
# ビューアが読むのは 1..12 列と tp:A / cg:Z / cs:Z だけなので、これ以外を落としても表示は変わらない。
# 「知らないタグは残す」側に倒してある（落とすのは大きさが分かっている物だけ）。
DEFAULT_DROP_TAGS = ("bq",)

# 1 チャンクの通過数予算。HiFi(1 通過 ~60bp)で 180 万リード/チャンク・postings ~1.5GB、
# ショートリード(1 リード 3-4 通過)でも同じメモリで 1.3 億リード/チャンク になる
# （チャンク数が read 長に依らずメモリで決まる）。
DEFAULT_CHUNK_VISITS = 500_000_000
# 新しいサイドカーのページの大きさ（12-11、reads-robust）。SQLite 3.45 より前（prep イメージの python 3.9＝bookworm の 3.40 も）は
# 1 ファイルのページ数の上限が 2^30 で、4 KiB のページでは 4 TiB を超えて書けない（"database or disk is full"。読むのはできる）。
# Rust（rusqlite 3.45）が node_reads を書いた後に python が read_meta などを書くので、そこで止まる。ショートリード 30x は 1 サンプルの
# サイドカーが数十 GB になり、数十〜100 サンプルで 4 TiB に届く。入力が大きいときだけページを大きくする（上限 16 KiB で 16 TiB）。
# 小さい入力は 4 KiB のまま（cold の Lustre の 1 回の読みの量を増やさない）
AUTO_BIG_INPUT = 1 << 40      # GAF の入力の合計（gzip のまま）がこれを超えたら大きなページ
BIG_PAGE_SIZE = 16384
# 形式 3 の 1 行の中身の目安 = ページの大きさ ÷ 16（4 KiB で 256 B、16 KiB で 1 KiB）。12-11 の測定（chr20-22 HiFi 3 サンプル）で
#   4 KiB のページ: 64 B 462 MB・128 B 420・256 B 413・512 B 422・1 KiB 455・2 KiB 519（行が 1 頁に 2〜3 個しか入らず頁が埋まらない）・4 KiB 427（あふれ頁）、
#   16 KiB のページ: 512 B 390・1 KiB 396・4 KiB 448。以前の形（node_reads＋索引）は 660 MB
BLK_BYTES_PER_PAGE = 16
BLK_CHUNK_BITS = 20
# チャンク内 aln 数の上限（delta を 32bit に収める保険。visits 予算が先に効くのが普通）。
CHUNK_ALN_CAP = (1 << 32) - 2


class _ZstLines:
    """既存のリード実体（seekable zstd、<sample>.gaf.zst）を行の流れとして読む（12-11、upgrade で実体から作り直すとき）"""
    def __init__(self, path):
        from zstd_seek import SeekableZstdReader
        self.r = SeekableZstdReader(path)
    def __enter__(self): return self
    def __exit__(self, *a): self.r.close()
    def __iter__(self):
        carry = b""
        for i in range(len(self.r.csize)):
            buf = carry + self.r._frame(i); parts = buf.split(b"\n"); carry = parts.pop()
            for p in parts:
                yield p.decode() + "\n"
        if carry:
            yield carry.decode()


def _open_text(path):
    if path.endswith(".zst"):
        return _ZstLines(path)
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


class _Chain:
    """1 サンプルの複数の GAF（12-xx: 8 月の整列＋取りこぼしの回収など）を 1 本の流れとして読む。
    各ファイルの最後の行に改行が無くても次のファイルの行とつながらないようにする"""
    def __init__(self, paths): self.paths = list(paths); self.f = None
    def __enter__(self): return self
    def __exit__(self, *a):
        if self.f: self.f.close()
    def __iter__(self):
        for p in self.paths:
            with _open_text(p) as f:
                self.f = f
                for line in f:
                    yield line if line.endswith("\n") else line + "\n"
            self.f = None


def _open_gafs(gafs):
    return _open_text(gafs[0]) if len(gafs) == 1 else _Chain(gafs)


def parse_read_specs(specs):
    """--reads の並び → [(sample, [GAF …])]（最初に出た順）。同じサンプルは `S=a,b` でも --reads の繰り返しでもよく、
    どれも 1 つの <sample>.gaf.zst・同じ sample_no に入る（12-xx。以前は同名の 2 本目が実体を上書きした）"""
    out = {}
    for spec in specs:
        if "=" not in spec:
            raise SystemExit(f"--reads は SAMPLE=GAF[,GAF…] の形で指定する: {spec}")
        s, g = spec.split("=", 1)
        for x in g.split(","):
            if not x:
                continue
            lst = out.setdefault(s, [])
            if x in lst:
                raise SystemExit(f"--reads: {s} に同じ GAF が 2 回ある: {x}")
            lst.append(x)
    return list(out.items())


def _write_varint(buf, v):
    """LEB128 unsigned varint を bytearray buf に追記(Rust write_varint と同一)。"""
    while True:
        b = v & 0x7f
        v >>= 7
        if v:
            buf.append(b | 0x80)
        else:
            buf.append(b)
            break


def load_leaves(con):
    """葉 n{id} の (ids 昇順 int64, sizes 同順 int64) を返す。DB は 1 回だけ走査。

    v1 は「最大 id + 1」の密配列だったため、id が疎（WG の部分グラフ等）だと葉数と無関係に
    メモリを食った。v2 は実在する葉だけを持つ（照合は二分探索/連番なら直アクセス）。
    """
    ids = array.array('q'); szs = array.array('q')
    bad = 0
    cur = con.cursor()
    cur.execute("SELECT node_name, size FROM nodes NOT INDEXED WHERE is_bubble=0")
    while True:
        recs = cur.fetchmany(1_000_000)
        if not recs:
            break
        for nm, size in recs:
            m = LEAF_RE.fullmatch(nm)
            if not m:
                bad += 1
                continue
            ids.append(int(m.group(1))); szs.append(int(size) if size else 0)
    if len(ids) == 0:
        raise SystemExit("FATAL: 葉 n{id} が無い（対象 DB が多層 DB か確認）")
    if bad:
        # is_bubble=0 には葉 n<整数> のほかに少数の S/G クラスタ行（kind=2 の連鎖・単独クラスタ）が
        # 混ざる。少数なら照合対象から除外するだけでよい（旧実装の GLOB も同じ挙動）。
        # **大半が n<整数> でない**ときは前提（leaf_key='orig-int'）が崩れているので黙って進めない。
        if bad > len(ids):
            raise SystemExit(f"FATAL: is_bubble=0 の行の大半（{bad:,}/{bad + len(ids):,}）が n<整数> でない。"
                             "この DB の葉の名前空間には未対応（reads-node-id-space 計画を参照）")
        print(f"  葉走査: n<整数> でない is_bubble=0 行 {bad:,} 個（S/G クラスタ）を照合対象から除外",
              file=sys.stderr)
    ids = np.frombuffer(ids, dtype=np.int64); szs = np.frombuffer(szs, dtype=np.int64)
    o = np.argsort(ids, kind="stable")
    ids, szs = ids[o], szs[o]
    keep = np.r_[True, ids[1:] != ids[:-1]]      # 層をまたぐ重複行を除去
    return np.ascontiguousarray(ids[keep]), np.ascontiguousarray(szs[keep])


def load_leaves_distill(distill, con):
    """葉の (ids 昇順, sizes) を distill から作る（本体の nodes を読まない。11-20 seqio 項目 3）。

    本体の葉の行は emit が distill のセグメント 1 つにつき 1 つ作り（名前 n<GFA の id>、size＝そのセグメントの bp、
    葉は 1 個のクラスタなので is_bubble=0）、最深層は葉だけからなる（葉は消えない）。そこで
    stats の最深層のノード数がセグメントの数と等しいときだけ、id_map と s_bp をそのまま使う。
    等しくなければ（emit が小さな成分を落とした等）None を返し、呼び側は本体を読む。
    確認（11-20）: chr202122v2・ecoli50・ecoli50np・全ゲノムで、本体から作った .leafsizes.npz と ids・sizes が一致"""
    try:
        st = json.loads(con.execute("SELECT data FROM stats ORDER BY id LIMIT 1").fetchone()[0])
        nleaf = int(st["layer_nodes"][int(st["maxlayer"])])
        id_map = np.load(os.path.join(distill, "id_map.npy")).astype(np.int64)
        s_id = np.load(os.path.join(distill, "s_id.npy")).astype(np.int64)
        s_bp = np.load(os.path.join(distill, "s_bp.npy")).astype(np.int64)
    except Exception as e:
        print(f"  葉サイズ: distill から作れない（{e}）", file=sys.stderr)
        return None
    if id_map.size != nleaf or s_id.size != id_map.size:
        print(f"  葉サイズ: 最深層のノード数 {nleaf:,} とセグメント数 {id_map.size:,} が違う → 本体を読む", file=sys.stderr)
        return None
    bp = np.zeros(id_map.size + 1, np.int64); bp[s_id] = s_bp       # dense は 1 始まり
    o = np.argsort(id_map, kind="stable"); ids = id_map[o]
    if ids.size > 1 and not (ids[1:] > ids[:-1]).all():
        print("  葉サイズ: distill の id が一意でない → 本体を読む", file=sys.stderr)
        return None
    return np.ascontiguousarray(ids), np.ascontiguousarray(bp[o + 1])


def load_leaves_seqscan(db_path):
    """load_leaves と同じ行（is_bubble=0 かつ n<整数>）を、SQLite を通さずファイルの順読みで（sqlite_seqscan）。
    WG の SQL 走査は 1,680 s（nodes の葉のページが物理的に散っているため）"""
    import sqlite_seqscan
    rid, A = sqlite_seqscan.scan(db_path, "nodes", [("is_bubble", "int"), ("node_name", "name"), ("size", "real")],
                                 log=lambda *x: print(*x, file=sys.stderr, flush=True))
    sz = A[:, 2].view(np.float64)
    leaf0 = A[:, 0] == 0
    isn = leaf0 & ((A[:, 1] >> 40) == 0) & (A[:, 1] >= 0)
    bad = int((leaf0 & ~isn).sum())
    ids = A[isn, 1] & ((1 << 40) - 1)
    f = sz[isn]; szs = np.where(np.isnan(f) | (f == 0), 0, f).astype(np.int64)   # int(size) if size else 0
    del A, rid
    if ids.size == 0:
        raise SystemExit("FATAL: 葉 n{id} が無い（対象 DB が多層 DB か確認）")
    if bad:
        if bad > ids.size:
            raise SystemExit(f"FATAL: is_bubble=0 の行の大半（{bad:,}/{bad + ids.size:,}）が n<整数> でない。"
                             "この DB の葉の名前空間には未対応（reads-node-id-space 計画を参照）")
        print(f"  葉走査: n<整数> でない is_bubble=0 行 {bad:,} 個（S/G クラスタ）を照合対象から除外",
              file=sys.stderr)
    o = np.argsort(ids, kind="stable")
    ids, szs = ids[o], szs[o]
    keep = np.r_[True, ids[1:] != ids[:-1]]
    return np.ascontiguousarray(ids[keep]), np.ascontiguousarray(szs[keep])


class LeafMap:
    """GAF path トークン(整数 id) → 葉序数。連番なら O(1)、疎でも二分探索。"""

    def __init__(self, ids, sizes):
        self.ids = ids; self.sizes = sizes
        self.n = ids.size
        self.lo = int(ids[0]); self.hi = int(ids[-1])
        self.contig = (self.hi - self.lo + 1 == self.n)

    def ord_of(self, gid):
        """葉序数 or -1。"""
        if gid < self.lo or gid > self.hi:
            return -1
        if self.contig:
            return gid - self.lo
        i = int(np.searchsorted(self.ids, gid))
        return i if i < self.n and self.ids[i] == gid else -1


def precheck_match(gaf, lmap, sample_id, max_lines=10_000, min_match=0.5, force=False):
    """先頭 max_lines 行（整列行のみ）で path トークンの葉一致率を検査。

    低ければ **その場で失敗する**。v1 は skip_rate に記録するだけで完走してしまい、
    「リードが少ない」ようにしか見えなかった（沈黙する失敗）。
    """
    tot = hit = lines = 0
    with _open_text(gaf) as f:   # 1 ファイルずつ呼ぶ（呼び側がサンプルの各 GAF について）
        for line in f:
            if line.startswith("@"):
                continue
            cols = line.split("\t", 6)
            if len(cols) < 6:
                continue
            toks = TOK.findall(cols[5])
            if not toks:
                continue
            lines += 1
            for _, g in toks:
                tot += 1
                if lmap.ord_of(int(g)) >= 0:
                    hit += 1
            if lines >= max_lines:
                break
    precheck_report(sample_id, lines, tot, hit, min_match=min_match, force=force)


def precheck_report(sample_id, lines, tot, hit, min_match=0.5, force=False):
    if tot == 0:
        print(f"  [precheck] {sample_id}: path トークンが見つからない（未マップのみ？）— 続行", file=sys.stderr)
        return
    rate = hit / tot
    print(f"  [precheck] {sample_id}: 先頭 {lines:,} 整列行 一致 {hit:,}/{tot:,} ({rate*100:.1f}%)", file=sys.stderr)
    if rate < min_match and not force:
        raise SystemExit(
            f"FATAL: GAF のノード名が DB の葉と一致しない（一致率 {rate*100:.1f}% < {min_match*100:.0f}%）。\n"
            f"  ・`vg giraffe --named-coordinates` で整列したか\n"
            f"  ・整列に使った GFA がこの DB の元と同じか（dense 再番号 GFA ではないか）\n"
            f"  を確認する。承知の上で続けるなら --force-mismatch。")


def sort_key_of_leaves(trav, leaf_ids):
    """葉（昇順の id）ごとの位置: 錨なら Linear の横軸の座標（x_of_dense）、錨でなければ x_fill（直前の錨の座標）、どちらも無ければ -1（int64）"""
    tr = sqlite3.connect(f"file:{trav}?mode=ro", uri=True)
    def arr(n):
        rows = sorted(tr.execute("SELECT name, dtype, blob FROM arrays WHERE name = ? OR name GLOB ?", (n, n + "#*")).fetchall(),
                      key=lambda r: 0 if r[0] == n else int(r[0].rsplit("#", 1)[1]))
        return np.frombuffer(b"".join(r[2] for r in rows), np.dtype(rows[0][1])) if rows else None
    xod = arr("x_of_dense"); idm = arr("id_map"); xf = arr("x_fill"); tr.close()
    if xod is None or idm is None:
        return None
    x = xod.astype(np.int64)
    if xf is not None and len(xf) == len(x):
        x = np.where(x >= 0, x, xf.astype(np.int64))
    order = np.argsort(idm, kind="stable"); ids_sorted = idm[order]
    g = np.asarray(leaf_ids, np.int64)
    pos = np.minimum(np.searchsorted(ids_sorted, g), len(ids_sorted) - 1); ok = ids_sorted[pos] == g
    out = np.full(len(g), -1, np.int64); out[ok] = x[order[pos[ok]] + 1]     # dense は 1 始まり（添字 + 1）
    return np.ascontiguousarray(np.where(out >= 0, out, -1))


KEY_NOPOS = 1 << 40
KEY_NOLEAF = (1 << 64) - 2


def line_key(line, lmap, key):
    """Rust の sort.rs line_key と同じ鍵（行は末尾の改行を除いたもの）"""
    cols = line.split("\t")
    if len(cols) < 12:
        return 0
    minx = mino = None
    for m in TOK.finditer(cols[5]):
        o = lmap.ord_of(int(m.group(2)))
        if o < 0:
            continue
        if mino is None or o < mino: mino = o
        if key is not None:
            v = int(key[o])
            if v >= 0 and (minx is None or v < minx): minx = v
    if key is not None:
        return 1 + minx if minx is not None else (KEY_NOPOS + mino if mino is not None else KEY_NOLEAF)
    return 1 + mino if mino is not None else KEY_NOLEAF


def choose_blk(ids, chunk_stats, target):
    """Rust の par.rs choose_blk と同じ: chunk_stats = [(rows, bytes)]（サンプル・チャンクの順）"""
    span = float(max(1, int(ids[-1]) - int(ids[0]) + 1)); nch = 0.0; tot = 0.0
    for rows, byts in chunk_stats:
        nch += 1.0; tot += float(byts) + 3.0 * float(rows)
    if nch == 0.0 or tot == 0.0:
        return 1
    import math
    return int(min(1 << 16, max(1, math.floor(float(target) * nch * span / tot + 0.5))))


def blk_rows(items, B):
    """(gfa_id, chunk_no, postings) を (gfa_id, chunk_no) の昇順に受けて、形式 3 の (k, data) を k の昇順に返す（Rust の BlkAcc と同じ）"""
    cur = None; rows = {}
    def flush():
        for cn in sorted(rows):
            yield (cur << BLK_CHUNK_BITS) | cn, bytes(rows[cn])
    for gid, cn, blob in items:
        if cn >= (1 << BLK_CHUNK_BITS):
            raise SystemExit(f"チャンク番号 {cn} が形式 3 の上限を超えた")
        blk = gid // B
        if blk != cur:
            if cur is not None:
                yield from flush()
            cur = blk; rows = {}
        b = rows.setdefault(cn, bytearray())
        _write_varint(b, gid - blk * B); _write_varint(b, len(blob)); b += blob
    if cur is not None:
        yield from flush()


def main():
    ap = argparse.ArgumentParser(description="オンデマンド版リード索引の構築（サイドカー＋転置索引）。")
    ap.add_argument("db", help="base 多層 DB（読取専用: 葉サイズ・maxlayer を読むだけ。改変しない）")
    ap.add_argument("--reads", action="append", required=True, metavar="SAMPLE=GAF[,GAF…]",
                    help="同じサンプルの GAF が複数あれば カンマでつなぐか --reads を繰り返す（1 つの実体・sample_no にまとまる）")
    ap.add_argument("--out-dir", required=True, help="リード実体(<sample>.gaf.zst)の保存先")
    ap.add_argument("--sidecar", help="read 索引を書くサイドカー DB（既定 <db>.reads）")
    ap.add_argument("--append", action="store_true",
                    help="既存サイドカーに**サンプルを追記**する（v2 サイドカーのみ）。既存の "
                         "node_reads チャンク・read_aln・実体ファイルは触らず、read_cov と "
                         "edge_read_support だけ作り直す")
    ap.add_argument("--chunk-visits", type=int, default=DEFAULT_CHUNK_VISITS,
                    help=f"転置索引 1 チャンクのノード通過数予算（既定 {DEFAULT_CHUNK_VISITS:,}）。"
                         "小さいほど構築メモリが減り、チャンク数（読み出し時の blob 数）が増える")
    ap.add_argument("--no-name-index", action="store_true",
                    help="read_aln の read_name 列と名前索引を作らない。リード名での検索は不可になるが、"
                         "表示は GAF 行から名前を取るので変わらない。数十億リードでは索引だけで "
                         "数百 GB になるため、ショートリードのコホートではこれを推奨")
    ap.add_argument("--min-match", type=float, default=0.5,
                    help="構築前検査（先頭 1 万整列行）の一致率下限（既定 0.5）。下回ると失敗する")
    ap.add_argument("--force-mismatch", action="store_true",
                    help="構築前検査の一致率が低くても続行する")
    ap.add_argument("--level", type=int, default=DEFAULT_LEVEL,
                    help=f"zstd 圧縮レベル（既定 {DEFAULT_LEVEL}）。上げると容量は減るが構築が遅くなる")
    ap.add_argument("--frame-bytes", type=int, default=DEFAULT_FRAME_BYTES,
                    help=f"1 フレームの非圧縮サイズ（既定 {DEFAULT_FRAME_BYTES}）。"
                         "大きいほど容量は減り、1 行取得あたりの展開量は増える")
    ap.add_argument("--drop-tags", default=",".join(DEFAULT_DROP_TAGS),
                    help=f"保存時に捨てる GAF タグ（コンマ区切り、既定 {','.join(DEFAULT_DROP_TAGS)}）。"
                         "ビューアが使わない大きなタグを落とすのが容量に一番効く。"
                         "空文字を渡すと何も落とさない")
    ap.add_argument("--leafsize-cache", metavar="NPZ",
                    help="葉サイズ走査（全ゲノムで 30-40 分）の結果を置く npz。"
                         "既定は <db>.leafsizes.npz。base を読み取り専用で mount しているときは"
                         "書ける場所をここに渡す。base より新しいものだけ使う")
    ap.add_argument("--distill", metavar="DIR",
                    help="葉の id と大きさを読む distill（既定 <db>.distill）。本体の nodes を読まずに済む")
    ap.add_argument("--no-cov", action="store_true", help="read_cov(深度サマリ) を作らない")
    ap.add_argument("--no-rust", action="store_true",
                    help="reads_core(Rust)を使わず純 Python 経路で構築(検証・フォールバック用)")
    ap.add_argument("--legacy-rust", action="store_true",
                    help="以前の 1 本の Rust 経路（build_reads。node_reads はチャンクの順、詰め直しは rcompact 段）")
    ap.add_argument("--threads", type=int, default=int(os.environ.get("NSLOTS", "0") or 0) or 4,
                    help="使うスレッドの目安（既定 $NSLOTS か 4）。サンプルを並べる本数と 1 サンプルの圧縮の本数に割り振る")
    ap.add_argument("--workers", type=int, default=0, help="同時に処理するサンプルの数（既定は --threads とメモリから決める）")
    ap.add_argument("--comp-threads", type=int, default=0, help="1 サンプルの zstd 圧縮のスレッド数（既定は --threads から決める）")
    ap.add_argument("--tmp", default=os.environ.get("TMPDIR", "/tmp"),
                    help="一時領域（チャンクの run＝node_reads とほぼ同じ大きさ、node-local を推奨）")
    ap.add_argument("--xdepth-cache", metavar="DIR",
                    help="座標の深さ（xdepth 段）の材料をサンプルごとに置く場所。<db>.trav があるときだけ作る")
    ap.add_argument("--trav", help="座標の割り当て（既定 <db>.trav）。--xdepth-cache のときに読む")
    ap.add_argument("--page-size", type=int, default=0,
                    help="新しく作るサイドカーの SQLite のページの大きさ（バイト）。既定 0 は自動: GAF の入力の合計が "
                         f"{AUTO_BIG_INPUT / 2**40:.0f} TiB を超えたら {BIG_PAGE_SIZE}、ほかは 4096。既存のサイドカー（--append・作り直し）は変えない")
    ap.add_argument("--mem-gib", type=float, default=0, help="使ってよいメモリ（GiB、既定は s_vmem とノードの空きから）")
    ap.add_argument("--sort", choices=("auto", "linear", "leaf", "none"), default="auto",
                    help="実体の行と aln_id の並び。auto（既定）= .trav があれば linear（Linear の横軸の位置）、無ければ leaf（最小の葉 id）。none = 入力の順")
    ap.add_argument("--sort-run-mb", type=float, default=0, help="並べ替えの 1 run のメモリ（MB、既定はチャンクの postings と同じ見積り）")
    ap.add_argument("--node-reads-format", type=int, choices=(2, 3), default=3,
                    help="転置索引の形式（既定 3 = gfa_id の塊 × チャンクで 1 行。2 = 以前の (gfa_id, chunk_no) ごとに 1 行）。追記は既存に合わせる")
    ap.add_argument("--blk-bytes", type=int, default=0, help="形式 3 の 1 行の中身の目安（バイト、既定はページの大きさ ÷ 16）")
    args = ap.parse_args()

    drop_tags = [t.strip() for t in args.drop_tags.split(",") if t.strip()]
    for t in drop_tags:
        if len(t) != 2:
            raise SystemExit(f"--drop-tags は 2 文字のタグ名で指定する: {t!r}")

    samples = parse_read_specs(args.reads)   # [(sample, [GAF …])]
    for s, gs in samples:
        for g in gs:
            if not os.path.exists(g):
                raise SystemExit(f"GAF が無い: {g}")
    os.makedirs(args.out_dir, exist_ok=True)
    sidecar = args.sidecar or (args.db + ".reads")

    # 名前モードのグラフ（11-17）: <db>.segnames があれば、GAF の経路の元のセグメント名を内部 id に書き換えた GAF を作って、それを取り込む
    #   （以降の照合・保存・閲覧はすべて内部 id。閲覧側が表示のときに元の名前へ戻す）
    segp = args.db + ".segnames"
    if os.path.exists(segp):
        sdb = sqlite3.connect(f"file:{os.path.abspath(segp)}?mode=ro", uri=True)
        n2i = {nm: i for i, nm in sdb.execute("SELECT id, name FROM segs")}; sdb.close()
        tok_re = re.compile(r"([<>])([^<>\s]+)")
        conv = []
        for s_, g in samples:
            out = os.path.join(args.out_dir, f".{s_}.internal.gaf"); miss = 0; nl = 0
            with _open_gafs(g) as fi, open(out, "w") as fo:
                for ln in fi:
                    if not ln.strip() or ln.startswith("#"): continue
                    p = ln.split("\t", 6)
                    if len(p) > 5:
                        def sub(m):
                            nonlocal miss
                            k = n2i.get(m.group(2))
                            if k is None: miss += 1; return m.group(0)
                            return f"{m.group(1)}{k}"
                        p[5] = tok_re.sub(sub, p[5])
                    fo.write("\t".join(p)); nl += 1
            print(f"  名前モード: {s_} の GAF {nl:,} 行の経路を内部 id に（表に無い名前 {miss:,}）→ {out}", file=sys.stderr)
            conv.append((s_, [out]))
        samples = conv
        import atexit; atexit.register(lambda: [os.remove(x[0]) for _, x in conv if os.path.exists(x[0])])   # 書き換えた GAF は取り込んだら要らない（実体は reads/<sample>.gaf.zst に入る）

    # --- base DB(読取専用)から葉 id/size + maxlayer ---
    # ★この走査は全ゲノム(230GB, 共有FS)で **30-40 分の固定費**。base は静的なので npz に
    #   キャッシュし、base より新しいキャッシュがあれば即ロードする。
    #   既定は base の隣。base を読み取り専用で mount している場合は書けないので、
    #   --leafsize-cache で書ける場所を渡す（失敗しても止めない＝ただ遅いだけ）。
    t0 = time.time()
    cache = args.leafsize_cache or (os.path.abspath(args.db) + ".leafsizes.npz")
    leaf_ids = leaf_sizes = ml = None
    try:
        if os.path.exists(cache) and os.path.getmtime(cache) >= os.path.getmtime(args.db):
            z = np.load(cache)
            if "ids" in z:                                   # v2 形式
                leaf_ids, leaf_sizes, ml = z["ids"], z["sizes"], int(z["maxlayer"])
            elif "size_arr" in z:                            # v1 形式(密配列)から変換
                sa = z["size_arr"]; nz = np.nonzero(sa)[0]
                leaf_ids = nz.astype(np.int64); leaf_sizes = sa[nz].astype(np.int64)
                ml = int(z["maxlayer"])
            if leaf_ids is not None:
                print(f"  葉サイズ: キャッシュから即ロード {cache} ({time.time()-t0:.1f}s)", file=sys.stderr)
    except Exception as e:
        print(f"  葉サイズキャッシュを読めない({e}) → 走査し直す", file=sys.stderr)
        leaf_ids = None
    if leaf_ids is None:
        base = sqlite3.connect(f"file:{os.path.abspath(args.db)}?mode=ro", uri=True)
        # 11-20 seqio: まず distill から（本体を読まない）。合わなければ本体を順読みで 1 回、それも駄目なら SQL の走査
        distill = args.distill or (os.path.abspath(args.db) + ".distill")
        got = load_leaves_distill(distill, base) if os.path.isdir(distill) else None
        if got is not None:
            leaf_ids, leaf_sizes = got
            print(f"  葉サイズ: distill から {distill}", file=sys.stderr)
        else:
            print(f"葉サイズ走査中(base 読取専用: {args.db}) ...", file=sys.stderr)
            try:
                leaf_ids, leaf_sizes = load_leaves_seqscan(os.path.abspath(args.db))
            except SystemExit:
                raise
            except Exception as e:
                print(f"  順読みに失敗したので SQLite で走査する: {e}", file=sys.stderr)
                leaf_ids, leaf_sizes = load_leaves(base)
        ml = base.execute("SELECT maxlayer FROM stats LIMIT 1").fetchone()[0]
        base.close()
        try:
            np.savez_compressed(cache, ids=leaf_ids, sizes=leaf_sizes, maxlayer=np.int64(ml))
            print(f"  葉サイズ: キャッシュを保存 {cache}", file=sys.stderr)
        except Exception as e:
            print(f"  葉サイズキャッシュを保存できない({e}) 続行", file=sys.stderr)
    lmap = LeafMap(leaf_ids, leaf_sizes)
    print(f"  葉サイズ: 葉 {lmap.n:,} 個  id=[{lmap.lo:,},{lmap.hi:,}]"
          f"{'(連番)' if lmap.contig else '(疎: 二分探索)'}  maxlayer={ml} ({time.time()-t0:.1f}s)",
          file=sys.stderr)

    # --- 構築前検査（沈黙する取りこぼしの排除）---
    #   reads-fast: Rust で GAF ごとに並列に（数え方は precheck_match と同じ。1 GAF 数秒だが、サンプルが多いと直列では効く）
    rc_mod = None
    if not args.no_rust:
        try:
            import reads_core as rc_mod
        except ImportError:
            rc_mod = None
    jobs = [(sample_id + (f"（{os.path.basename(gaf)}）" if len(gafs) > 1 else ""), gaf) for sample_id, gafs in samples for gaf in gafs]
    if rc_mod is not None and hasattr(rc_mod, "precheck_par"):
        res = rc_mod.precheck_par([g for _, g in jobs], leaf_ids, 10_000, max(1, args.threads))
        for (label, _), (lines, tot, hit) in zip(jobs, res):
            precheck_report(label, lines, tot, hit, min_match=args.min_match, force=args.force_mismatch)
    else:
        for label, gaf in jobs:
            precheck_match(gaf, lmap, label, min_match=args.min_match, force=args.force_mismatch)

    # --- 並べ替え（R1）と転置索引の形式（R2）---
    nr_fmt = 2 if args.legacy_rust else args.node_reads_format
    sort_mode = "input" if (args.sort == "none" or args.legacy_rust) else args.sort
    skey = None
    if sort_mode in ("auto", "linear"):
        trav = args.trav or (os.path.abspath(args.db) + ".trav")
        if os.path.exists(trav):
            skey = sort_key_of_leaves(trav, leaf_ids)
        if skey is None:
            if sort_mode == "linear":
                raise SystemExit(f"--sort linear: 座標（{trav} の x_of_dense）が無い")
            sort_mode = "leaf"
        else:
            sort_mode = "linear"
            print(f"  並べ替え: Linear の横軸の位置の順（位置を持つ葉 {int((skey >= 0).sum()):,} / {skey.size:,}）", file=sys.stderr)
    if sort_mode == "leaf":
        print("  並べ替え: 最小の葉 id の順（.trav が無い）", file=sys.stderr)

    # --- サイドカー DB のスキーマ(base は触らない) ---
    fresh = not os.path.exists(sidecar) or os.path.getsize(sidecar) == 0
    con = sqlite3.connect(sidecar)
    cur = con.cursor()
    if not args.append:
        gz_in = sum(os.path.getsize(g) for _, gs in samples for g in gs)
        psz = args.page_size or (BIG_PAGE_SIZE if gz_in > AUTO_BIG_INPUT else 4096)
        if psz not in (512, 1024, 2048, 4096, 8192, 16384, 32768, 65536):
            raise SystemExit(f"--page-size は 512〜65536 の 2 のべき: {psz}")
        if fresh:
            cur.execute(f"PRAGMA page_size={psz}")
        elif int(cur.execute("PRAGMA page_size").fetchone()[0]) != psz:
            print(f"  ★既存のサイドカーのページは {cur.execute('PRAGMA page_size').fetchone()[0]} バイト（{psz} にするにはファイルを消してから作る）",
                  file=sys.stderr)
    cur.execute("PRAGMA synchronous=OFF")
    cur.execute("PRAGMA temp_store=MEMORY")
    cur.execute("PRAGMA cache_size=-2000000")

    name_index = not args.no_name_index
    fmti = {"blk": 0}        # 形式 3 の塊の大きさ（0 = これから決める。_build_par・純 Python 経路が書く）
    blk_bytes = args.blk_bytes or max(64, int(cur.execute("PRAGMA page_size").fetchone()[0]) // BLK_BYTES_PER_PAGE)
    old_sorted = None
    base_aln_id = 0          # このランの aln_id の起点（append なら既存の続き）
    base_chunk_no = 0        # 同、チャンク番号
    sample_no_base = 0

    if args.append:
        have = {r[0] for r in cur.execute("SELECT name FROM sqlite_master WHERE type='table'")}
        if "read_chunk" not in have:
            raise SystemExit("FATAL: --append は v2（チャンク型）サイドカーにのみ使える。"
                             "旧形式は全サンプルを列挙して作り直す")
        existing = {r[0] for r in cur.execute("SELECT sample_id FROM read_src")}
        for s, _ in samples:
            if s in existing:
                raise SystemExit(f"FATAL: サンプル {s} は既にある（同名サンプルへの追記は未対応）")
        r = cur.execute("SELECT COALESCE(MAX(base_aln_id + n_aln),0), COALESCE(MAX(chunk_no)+1,0) "
                        "FROM read_chunk").fetchone()
        base_aln_id, base_chunk_no = int(r[0]), int(r[1])
        sample_no_base = int(cur.execute("SELECT COALESCE(MAX(sample_no)+1,0) FROM read_src").fetchone()[0])
        # 名前索引の有無は既存に合わせる（混在させない）
        cols = {r[1] for r in cur.execute("PRAGMA table_info(read_aln)")}
        name_index = "read_name" in cols
        if args.no_name_index and name_index:
            print("  [append] 既存が名前索引あり → --no-name-index は無視して合わせる", file=sys.stderr)
        # 転置索引の形式は既存に合わせる（混在させない）。並べ替えはサンプルの中だけなので混ぜてよい（read_meta.sorted は mixed にする）
        m0 = dict(cur.execute("SELECT key, value FROM read_meta")) if "read_meta" in have else {}
        if "node_reads_blk" in have:
            nr_fmt = 3; fmti["blk"] = int(m0.get("node_blk") or 0)
            if fmti["blk"] <= 0:
                raise SystemExit("FATAL: 形式 3 のサイドカーなのに read_meta.node_blk が無い")
            if args.legacy_rust:
                raise SystemExit("FATAL: 形式 3 のサイドカーには --legacy-rust で追記できない")
        else:
            nr_fmt = 2
        old_sorted = m0.get("sorted", "input")
        print(f"  [append] 転置索引の形式 {nr_fmt}" + (f"（塊 {fmti['blk']}）" if nr_fmt == 3 else ""), file=sys.stderr)
        print(f"  [append] 続きから: aln_id>{base_aln_id:,} chunk_no>={base_chunk_no} "
              f"sample_no>={sample_no_base}", file=sys.stderr)
    else:
        # 旧スキーマ(read_node / bgzf_path 時代の read_src)も含めて作り直す（冪等）
        for t in ("read_node", "node_reads", "node_reads_blk", "read_aln", "read_src", "read_cov",
                  "edge_read_support", "leaf_cov", "edge_reads", "read_chunk"):
            cur.execute(f"DROP TABLE IF EXISTS {t}")
        cur.execute("DELETE FROM read_meta") if cur.execute("SELECT 1 FROM sqlite_master WHERE name='read_meta'").fetchone() else None
        cur.execute("CREATE TABLE read_src(sample_no INTEGER PRIMARY KEY, sample_id TEXT, "
                    "path TEXT, container TEXT, n_reads INTEGER)")
        namecol = ", read_name TEXT" if name_index else ""
        cur.execute(f"CREATE TABLE read_aln(aln_id INTEGER PRIMARY KEY, sample_no INTEGER, "
                    f"voff INTEGER{namecol})")
        cur.execute("CREATE TABLE read_chunk(chunk_no INTEGER PRIMARY KEY, sample_no INTEGER, "
                    "base_aln_id INTEGER, n_aln INTEGER, n_visits INTEGER)")
        if nr_fmt == 3:
            cur.execute("CREATE TABLE node_reads_blk(k INTEGER PRIMARY KEY, data BLOB)")
        else:
            cur.execute("CREATE TABLE node_reads(gfa_id INTEGER, chunk_no INTEGER, postings BLOB)")
    cur.execute("CREATE TABLE IF NOT EXISTS read_meta(key TEXT PRIMARY KEY, value TEXT)")
    con.commit()

    INS_SRC = ("INSERT INTO read_src(sample_no,sample_id,path,container,n_reads) "
               "VALUES(?,?,?,'zstd',0)")

    def out_path(sample_id):
        return os.path.abspath(os.path.join(args.out_dir, f"{sample_id}.gaf.zst"))

    def write_meta(con, n_aln_total, max_depth, skip, n_chunks, depth_p99):
        all_samples = [r[0] for r in con.execute("SELECT sample_id FROM read_src ORDER BY sample_no")]
        srt = sort_mode if old_sorted is None or old_sorted == sort_mode else "mixed"
        meta = {"scheme": "ondemand-zstd-inv", "reads_schema": "chunked-v3" if nr_fmt == 3 else "chunked-v2",
                "node_reads_format": str(nr_fmt), "sorted": srt,
                "leaf_key": "orig-int", "container": "zstd",
                "zstd_level": str(args.level), "frame_bytes": str(args.frame_bytes),
                "dropped_tags": ",".join(drop_tags),   # 保存時に捨てた GAF タグ（正直に残す）
                "samples": ",".join(all_samples),
                "n_samples": str(len(all_samples)), "n_aln": str(n_aln_total),
                "n_chunks": str(n_chunks), "chunk_visits": str(args.chunk_visits),
                "name_index": "1" if name_index else "0",
                "max_depth": repr(max_depth), "depth_p99": repr(depth_p99),
                "skip_rate": f"{skip:.4f}",
                "maxlayer": str(ml), "base_db": os.path.abspath(args.db),
                "out_dir": os.path.abspath(args.out_dir),
                # 集計の表の形（scale, 11-21）: 2 = edge_reads(a<b の葉 id、1 辺 1 行、WITHOUT ROWID)・leaf_cov(gfa_id PK)。
                # 1（このキーが無い）= edge_read_support(名前・両向き 2 行)・read_cov(node_name PK)
                "aux_format": "2"}
        if nr_fmt == 3:
            meta["node_blk"] = str(fmti["blk"]); meta["blk_bytes"] = str(blk_bytes)
            if not args.append:
                # 形式 3 を最初から作ると行は rowid（塊, チャンク）の順に書かれている＝詰め直し済み。rcompact 段（reads_compact.py）はこれを見て何もしない
                meta["node_reads_order"] = "blk"; meta["compacted_chunks"] = str(n_chunks)
        for k, v in meta.items():
            con.execute("INSERT OR REPLACE INTO read_meta VALUES(?,?)", (k, v))

    def report_sizes():
        ti = tz = 0
        for sid, gafs in samples:
            o = out_path(sid)
            if os.path.exists(o):
                i = sum(os.path.getsize(g) for g in gafs); z = os.path.getsize(o)
                ti += i; tz += z
                print(f"  {sid}: 入力 {i/2**30:.1f}GiB → 保存 {z/2**30:.2f}GiB "
                      f"（入力比 {z/i*100:.0f}%）", file=sys.stderr)
        if ti:
            print(f"  計: 入力 {ti/2**30:.1f}GiB → 保存 {tz/2**30:.2f}GiB "
                  f"（捨てたタグ: {','.join(drop_tags) or 'なし'}、zstd-{args.level}）",
                  file=sys.stderr)

    if not args.no_rust and not args.legacy_rust:
        return _build_par(args, cur, con, samples, sidecar, leaf_ids, leaf_sizes, ml, drop_tags, name_index,
                          base_aln_id, base_chunk_no, sample_no_base, INS_SRC, out_path, write_meta, report_sizes,
                          skey if sort_mode != "input" else None, sort_mode != "input", nr_fmt, fmti, blk_bytes)

    if not args.no_rust:
        # ===== Rust 経路(reads_core): 容器の書込・voff 採取・GAF 走査・read_aln/node_reads/
        #       edge_read_support/read_cov すべて Rust。Python はスキーマ+read_src+read_meta のみ。=====
        sample_nos, sample_ids, gaf_paths = [], [], []
        for i, (sample_id, gaf) in enumerate(samples):
            sn = sample_no_base + i
            cur.execute(INS_SRC, (sn, sample_id, out_path(sample_id)))
            sample_nos.append(sn); sample_ids.append(sample_id); gaf_paths.append("\t".join(gaf))   # 複数の GAF はタブでつなぐ（reads_core が順に読む）
        con.commit(); con.close()             # Rust が同じサイドカーを開くので閉じる
        import reads_core
        t1 = time.time()
        per_nreads, tot, miss, max_depth, n_chunks, depth_p99 = reads_core.build_reads(
            sidecar, sample_nos, sample_ids, gaf_paths, os.path.abspath(args.out_dir),
            leaf_ids, leaf_sizes, int(ml), bool(args.no_cov), int(args.frame_bytes),
            int(args.level), drop_tags, int(args.chunk_visits), bool(name_index),
            bool(args.append), int(base_aln_id), int(base_chunk_no))
        n_aln_total = base_aln_id + int(sum(per_nreads))
        skip = miss / tot if tot else 0.0
        print(f"[rust] build_reads: {time.time()-t1:.1f}s  per-sample n_reads={per_nreads}  "
              f"tot={tot:,} miss={miss:,} skip={skip*100:.2f}%  chunks(+{n_chunks})", file=sys.stderr)
        con = sqlite3.connect(sidecar)
        nch = int(con.execute("SELECT COUNT(*) FROM read_chunk").fetchone()[0])
        write_meta(con, n_aln_total, max_depth, skip, nch, depth_p99)
        con.commit(); con.close()
        report_sizes()
        print(f"完了(rust,サイドカー={sidecar}): aln={n_aln_total:,}  node_reads(転置索引)済  "
              f"max_depth={max_depth:.2f}  skip={skip*100:.2f}%", file=sys.stderr)
        return

    # ===== --no-rust 純 Python 経路(検証・フォールバック) =====
    # Rust と**同じチャンク規則・同じバイト列**を出す（回帰の基準）。
    if name_index:
        RA = "INSERT INTO read_aln(aln_id,sample_no,voff,read_name) VALUES(?,?,?,?)"
    else:
        RA = "INSERT INTO read_aln(aln_id,sample_no,voff) VALUES(?,?,?)"
    ra_batch = []

    def flush():
        if ra_batch:
            cur.executemany(RA, ra_batch); ra_batch.clear()
        con.commit()

    # 既存の集計を読み戻す（append 時のみ）。cov は分子(cov_bases)を保存してあるので加算できる。
    cov_bases = np.zeros(lmap.n, dtype=np.int64)     # 葉序数添字
    edge_sup = {}   # 葉↔葉リード横断数(無向 sorted pair, 元 id)
    if args.append:
        have_t = {r[0] for r in cur.execute("SELECT name FROM sqlite_master WHERE type='table'")}
        # 集計の表は形式 2（leaf_cov・edge_reads）か形式 1（read_cov・edge_read_support）。あるほうから読み戻す
        covq = ("SELECT gfa_id, cov_bases FROM leaf_cov" if "leaf_cov" in have_t else
                "SELECT CAST(substr(node_name, 2) AS INTEGER), cov_bases FROM read_cov" if "read_cov" in have_t else None)
        if covq:
            for gid, cb in cur.execute(covq):
                o = lmap.ord_of(int(gid))
                if o >= 0:
                    cov_bases[o] = int(cb or 0)
        if "edge_reads" in have_t:
            for a, b, sup in cur.execute("SELECT a, b, support FROM edge_reads"):
                edge_sup[(int(a), int(b))] = int(sup)
        elif "edge_read_support" in have_t:
            for s, t, sup in cur.execute("SELECT source, target, support FROM edge_read_support"):
                a, b = int(s[1:]), int(t[1:])
                if a < b:                                 # 両向き 2 行のうち片側だけ拾う
                    edge_sup[(a, b)] = int(sup)

    aln_id = base_aln_id
    tot = miss = 0
    dropset = {t + ":" for t in drop_tags}    # "bq" → 行中の "bq:..." を落とす

    # チャンク状態
    chunk_no = base_chunk_no
    chunk_sample = None
    chunk_base = aln_id
    chunk_visits = 0
    postings = {}        # 葉序数 -> bytearray(delta+varint, チャンク内相対)
    last_local = {}      # 葉序数 -> 直前の chunk 内 aln_id

    pend3 = []           # 形式 3: (gfa_id, chunk_no, postings)。最後に塊にまとめて書く（純 Python 経路は検証用なのでメモリに持つ）
    chunk_stats = []     # 形式 3 の塊の大きさを決める (行, バイト)（Rust の choose_blk と同じ材料）

    def close_chunk():
        nonlocal chunk_no, chunk_base, chunk_visits
        n_aln_c = aln_id - chunk_base
        if n_aln_c == 0 and not postings:
            return
        nr = [(int(lmap.ids[o]), chunk_no, bytes(b)) for o, b in sorted(postings.items())]
        if nr_fmt == 3:
            pend3.extend(nr); chunk_stats.append((len(nr), sum(len(x[2]) for x in nr)))
        else:
          for i in range(0, len(nr), 200000):
            cur.executemany("INSERT INTO node_reads(gfa_id,chunk_no,postings) VALUES(?,?,?)",
                            nr[i:i+200000])
        cur.execute("INSERT INTO read_chunk(chunk_no,sample_no,base_aln_id,n_aln,n_visits) "
                    "VALUES(?,?,?,?,?)", (chunk_no, chunk_sample, chunk_base, n_aln_c, chunk_visits))
        con.commit()
        postings.clear(); last_local.clear()
        chunk_no += 1; chunk_base = aln_id; chunk_visits = 0

    def out_line(cols, line):
        """保存する行（要らないタグを落とした物）。Rust 側と同じ規則。"""
        if not dropset or len(cols) <= 12:
            return line
        return "\t".join(cols[:12] + [t for t in cols[12:] if t[:3] not in dropset]) + "\n"

    for i, (sample_id, gaf) in enumerate(samples):
        sample_no = sample_no_base + i
        out = out_path(sample_id)
        cur.execute(INS_SRC, (sample_no, sample_id, out))
        chunk_sample = sample_no
        n_reads = 0
        print(f"[{sample_id}] zstd 化＋索引: {', '.join(gaf)} → {out}", file=sys.stderr)
        w = SeekableZstdWriter(out, frame_bytes=args.frame_bytes, level=args.level)
        with _open_gafs(gaf) as f0:
            f = _sorted_lines(f0, lmap, skey, dropset) if sort_mode != "input" else f0
            for line in f:
                if line == "\n":
                    continue   # 空行は容器にも書かない（Rust の経路と同じ）
                if line.startswith("@"):
                    w.write_line(line.encode()); continue
                cols = line.rstrip("\n").split("\t")
                voff = w.write_line(out_line(cols, line).encode())   # 行頭の非圧縮オフセット
                if len(cols) < 12:
                    continue
                aln_id += 1; n_reads += 1
                path = cols[5]
                try:
                    path_start = int(cols[7]); path_end = int(cols[8])
                except ValueError:
                    continue
                if name_index:
                    ra_batch.append((aln_id, sample_no, voff, cols[0]))
                else:
                    ra_batch.append((aln_id, sample_no, voff))
                offset = 0
                seen_here = set()
                prev_gid = None
                local = aln_id - chunk_base
                for m in TOK.finditer(path):
                    tot += 1
                    gid = int(m.group(2))
                    o = lmap.ord_of(gid)
                    seg = int(lmap.sizes[o]) if o >= 0 else 0
                    if seg == 0:
                        miss += 1
                        prev_gid = None
                        continue
                    chunk_visits += 1
                    if gid not in seen_here:
                        buf = postings.get(o)
                        if buf is None:
                            buf = postings[o] = bytearray()
                        _write_varint(buf, local - last_local.get(o, 0))
                        last_local[o] = local
                        seen_here.add(gid)
                    a0 = max(path_start, offset); a1 = min(path_end, offset + seg)
                    if a1 > a0:
                        cov_bases[o] += (a1 - a0)
                    if prev_gid is not None and prev_gid != gid:
                        key = (prev_gid, gid) if prev_gid < gid else (gid, prev_gid)
                        edge_sup[key] = edge_sup.get(key, 0) + 1
                    prev_gid = gid
                    offset += seg
                if chunk_visits >= args.chunk_visits or (aln_id - chunk_base) >= CHUNK_ALN_CAP:
                    flush(); close_chunk()
                if len(ra_batch) >= 200000:
                    flush()
        w.close()
        flush(); close_chunk()                          # サンプル境界でチャンクを閉じる
        cur.execute("UPDATE read_src SET n_reads=? WHERE sample_no=?", (n_reads, sample_no))
        print(f"[{sample_id}] reads={n_reads:,}  zstd={os.path.getsize(out):,}B", file=sys.stderr)
    flush()

    if not args.append and name_index:
        cur.execute("CREATE INDEX idx_read_aln_name ON read_aln(read_name)")
    if nr_fmt == 3:
        if not fmti["blk"]:
            fmti["blk"] = choose_blk(lmap.ids, chunk_stats, blk_bytes)
        pend3.sort(key=lambda r: (r[0], r[1]))
        rows3 = list(blk_rows(pend3, fmti["blk"])); pend3.clear()
        cur.executemany("INSERT INTO node_reads_blk(k, data) VALUES(?,?)", rows3)
        print(f"node_reads_blk: {len(rows3):,} 行（塊 B = {fmti['blk']}）", file=sys.stderr)
    else:
        cur.execute("CREATE INDEX IF NOT EXISTS idx_node_reads ON node_reads(gfa_id, chunk_no)")
    con.commit()

    # 辺のリード支持（形式 2、scale 11-21。Rust と同じ）: edge_reads(a<b の葉 id、1 辺 1 行、WITHOUT ROWID)をキーの順に。
    # 追記時は丸ごと作り直す。形式 1 の edge_read_support（名前・両向き 2 行＋索引）は消す
    cur.execute("DROP TABLE IF EXISTS edge_read_support")
    cur.execute("DROP TABLE IF EXISTS edge_reads")
    cur.execute("CREATE TABLE edge_reads(a INTEGER, b INTEGER, support INTEGER, PRIMARY KEY(a, b)) WITHOUT ROWID")
    esrows = sorted((a, b, cnt) for (a, b), cnt in edge_sup.items())
    for i in range(0, len(esrows), 200000):
        cur.executemany("INSERT INTO edge_reads VALUES(?,?,?)", esrows[i:i+200000])
    con.commit()
    print(f"edge_reads: {len(edge_sup):,} 葉↔葉エッジ(maxlayer={ml} は backend で適用)", file=sys.stderr)

    max_depth = depth_p99 = 0.0
    if not args.no_cov:
        print("leaf_cov(深度サマリ) 書込中 ...", file=sys.stderr)
        cur.execute("DROP TABLE IF EXISTS read_cov")
        cur.execute("DROP TABLE IF EXISTS leaf_cov")
        cur.execute("CREATE TABLE leaf_cov(gfa_id INTEGER PRIMARY KEY, depth REAL, cov_bases INTEGER)")
        with np.errstate(divide='ignore', invalid='ignore'):
            depth = np.where(lmap.sizes > 0, cov_bases / np.maximum(lmap.sizes, 1), 0.0)
        rows = []
        for o in np.nonzero(depth > 0)[0]:
            rows.append((int(lmap.ids[o]), float(depth[o]), int(cov_bases[o])))
            if len(rows) >= 200000:
                cur.executemany("INSERT INTO leaf_cov VALUES(?,?,?)", rows); rows.clear()
        cur.executemany("INSERT INTO leaf_cov VALUES(?,?,?)", rows)
        con.commit()
        pos = depth[depth > 0]
        if pos.size:
            max_depth = float(pos.max())
            depth_p99 = float(np.sort(pos)[max(0, int(0.99 * pos.size) - 1)])

    skip = miss / tot if tot else 0.0
    n_aln_total = aln_id
    write_meta(con, n_aln_total, max_depth, skip, chunk_no, depth_p99)
    con.commit()
    con.close()
    report_sizes()
    print(f"完了(py,サイドカー={sidecar}): aln={n_aln_total:,}  node_reads(転置索引)済  "
          f"max_depth={max_depth:.2f}  skip={skip*100:.2f}%", file=sys.stderr)


def _sorted_lines(f, lmap, skey, dropset):
    """純 Python 経路の並べ替え（Rust の sort.rs と同じ行・同じ順）: タグを落として末尾に改行を付け、鍵で安定に並べる"""
    ents = []
    for line in f:
        if line == "\n" or not line:
            continue
        l = line[:-1] if line.endswith("\n") else line
        if l.startswith("@"):
            ents.append((0, l + "\n")); continue
        cols = l.split("\t")
        if dropset and len(cols) > 12:
            l = "\t".join(cols[:12] + [t for t in cols[12:] if t[:3] not in dropset])
        ents.append((line_key(l, lmap, skey), l + "\n"))
    ents.sort(key=lambda e: e[0])
    for _, l in ents:
        yield l


def leaf_edge_csr(distill, leaf_ids):
    """distill のリンク（l_a・l_b、dense id）から、葉序数の CSR（lo < hi、lo ごとに hi の昇順）を作る。
    リードの経路の隣り合う葉はほぼ必ずグラフの辺なので、辺の数え上げを配列の添字で済ませる（無い組はハッシュに落ちる）。
    返り値 (off int64[葉数+1], tgt uint32[辺数]) か、distill が無ければ None"""
    try:
        idm = np.load(os.path.join(distill, "id_map.npy")).astype(np.int64)
        la = np.load(os.path.join(distill, "l_a.npy")); lb = np.load(os.path.join(distill, "l_b.npy"))
    except Exception as e:
        print(f"  辺の CSR: distill から作れない（{e}）→ 辺はハッシュで数える", file=sys.stderr)
        return None
    n = leaf_ids.size
    def ords(d):
        g = idm[np.asarray(d, np.int64) - 1]
        p = np.searchsorted(leaf_ids, g); p = np.minimum(p, n - 1)
        return np.where(leaf_ids[p] == g, p, -1)
    oa = ords(la); ob = ords(lb); del la, lb, idm
    ok = (oa >= 0) & (ob >= 0) & (oa != ob)
    lo = np.minimum(oa, ob)[ok]; hi = np.maximum(oa, ob)[ok]; del oa, ob, ok
    key = np.unique((lo.astype(np.uint64) << np.uint64(32)) | hi.astype(np.uint64)); del lo, hi
    lo = (key >> np.uint64(32)).astype(np.int64); tgt = (key & np.uint64(0xffffffff)).astype(np.uint32); del key
    off = np.zeros(n + 1, np.int64); np.cumsum(np.bincount(lo, minlength=n), out=off[1:])
    return off, tgt


def _mem_avail_gib():
    """使ってよいメモリ（GiB）: s_vmem（ulimit -v）とノードの空きの小さい方"""
    node = 8.0
    try:
        for line in open("/proc/meminfo"):
            if line.startswith("MemAvailable:"): node = int(line.split()[1]) / 2**20
    except OSError: pass
    try:
        import resource
        soft = resource.getrlimit(resource.RLIMIT_AS)[0]
        if soft not in (resource.RLIM_INFINITY, -1): node = min(node, soft / 2**30)
    except Exception: pass
    return node


def _build_par(args, cur, con, samples, sidecar, leaf_ids, leaf_sizes, ml, drop_tags, name_index,
               base_aln_id, base_chunk_no, sample_no_base, INS_SRC, out_path, write_meta, report_sizes,
               skey=None, do_sort=False, nr_fmt=2, fmti=None, blk_bytes=1024):
    import reads_core, shutil, tempfile
    t0 = time.time()
    if not hasattr(reads_core, "build_reads_par"):
        raise SystemExit("reads_core が古い（build_reads_par が無い）。prep イメージを焼き直すか --legacy-rust")
    if (do_sort or nr_fmt == 3) and "sort_key" not in (getattr(reads_core.build_reads_par, "__text_signature__", "") or ""):
        raise SystemExit("reads_core が古い（並べ替え・形式 3 に未対応、12-11 より前のビルド）。prep イメージを焼き直すか、以前の形で作るなら --sort none --node-reads-format 2")
    sample_nos, sample_ids, gaf_paths = [], [], []
    for i, (sample_id, gaf) in enumerate(samples):
        sn = sample_no_base + i
        cur.execute(INS_SRC, (sn, sample_id, out_path(sample_id)))
        sample_nos.append(sn); sample_ids.append(sample_id); gaf_paths.append("\t".join(gaf))
    con.commit(); con.close()
    n_leaf = leaf_ids.size
    # 辺の CSR（distill のリンク）
    distill = args.distill or (os.path.abspath(args.db) + ".distill")
    csr = leaf_edge_csr(distill, leaf_ids) if os.path.isdir(distill) else None
    if csr is not None:
        print(f"  辺の CSR: 葉の辺 {csr[1].size:,}（{time.time()-t0:.1f}s）", file=sys.stderr)
    # 座標の深さの材料（.trav があり、控えの置き場が渡されたとき）
    xd = None
    if args.xdepth_cache:
        trav = args.trav or (os.path.abspath(args.db) + ".trav")
        if os.path.exists(trav):
            import reads_xdepth as XD
            xod, idm, R = XD.trav_arrays(trav)
            xd = dict(x=XD.leaf_x(xod, idm, leaf_ids), R=int(R), sig=XD.trav_sig(xod, idm, R, 200), gap=200)
            del xod, idm
            print(f"  座標の深さ: 座標 {R:,}・錨の葉 {int((xd['x'] >= 0).sum()):,}（{time.time()-t0:.1f}s）", file=sys.stderr)
        else:
            print(f"  座標の深さ: {trav} が無いので材料は作らない（xdepth 段が node_reads から数える）", file=sys.stderr)
    # 本数とメモリ: 1 サンプル ≈ postings（チャンク 1 つ分）＋葉ごとの状態＋座標の深さ
    ns = len(samples)
    per = (args.chunk_visits * 5.0 + n_leaf * 13 + (xd["R"] * 8 if xd else 0)) / 2**30 + 0.3
    shared = (n_leaf * 8 + (csr[1].size * 8 + n_leaf * 8 if csr else 0) + (n_leaf * 4 if xd else 0)
              + (n_leaf * 8 if skey is not None else 0)) / 2**30
    # 並べ替えの run（R1）: 解析の postings より前に使い終わる（入力を全部読んでから解析に流す）ので、postings と同じ見積りの中に収める
    sort_run = 0
    if do_sort:
        sort_run = int(args.sort_run_mb * 2**20) if args.sort_run_mb else int(min(8 << 30, max(64 << 20, args.chunk_visits * 5)))
    avail = args.mem_gib or _mem_avail_gib()
    T = max(1, args.threads)
    if args.workers:
        W = args.workers
    else:
        W = max(1, min(ns, T // 2 if T >= 4 else 1, int(max(1.0, (avail * 0.85 - shared - 1.0)) // per)))
    C = args.comp_threads or max(1, min(6, -(-(T - W) // max(1, W))))   # 残りのスレッドを圧縮に（切り上げ。読み手と解析は待ちがあるので少し重ねてよい）
    print(f"  並列: サンプル {W} 本 × 圧縮 {C} 本（--threads {T}、メモリの見積り 共有 {shared:.1f} GiB＋1 本 {per:.1f} GiB、使える {avail:.0f} GiB）",
          file=sys.stderr)
    # チャンクの run（≒ node_reads の大きさ。全ゲノム HiFi で GAF.gz の約 0.33 倍）。node-local に入らなければ出力先の隣（Lustre）に置く
    gz = sum(os.path.getsize(g) for _, gs in samples for g in gs)
    need = 0.45 * gz + 2e9
    rd_base = args.tmp
    try:
        if shutil.disk_usage(args.tmp).free < need:
            rd_base = os.path.dirname(os.path.abspath(sidecar))
            print(f"  一時領域 {args.tmp} の空き {shutil.disk_usage(args.tmp).free / 1e9:.0f} GB < 見込み {need / 1e9:.0f} GB → run は {rd_base} に置く", file=sys.stderr)
    except OSError:
        pass
    run_dir = tempfile.mkdtemp(prefix="reads_runs.", dir=rd_base)
    # スレッドごとの malloc の領域（glibc の既定はコア数×8 個、1 つ 64 MB の仮想）を抑える。AGE はジョブの仮想メモリで数える
    try:
        import ctypes
        ctypes.CDLL("libc.so.6").mallopt(-8, 8)   # M_ARENA_MAX
    except Exception:
        pass
    os.environ["SQLITE_TMPDIR"] = run_dir   # 索引の並べ替えの一時ファイルも node-local に
    try:
        t1 = time.time()
        per_nreads, tot, miss, max_depth, n_chunks, depth_p99, xd_paths, stats = reads_core.build_reads_par(
            sidecar, sample_nos, sample_ids, gaf_paths, os.path.abspath(args.out_dir),
            leaf_ids, leaf_sizes, bool(args.no_cov), int(args.frame_bytes), int(args.level), drop_tags,
            int(args.chunk_visits), bool(name_index), bool(args.append), int(base_aln_id), int(base_chunk_no),
            int(W), int(C), run_dir,
            csr[0] if csr else None, csr[1] if csr else None,
            xd["x"] if xd else None, xd["R"] if xd else 0, xd["gap"] if xd else 200,
            sort_key=skey, sort_run_bytes=int(sort_run), nr_blk=(-1 if nr_fmt == 2 else int(fmti["blk"])), nr_blk_bytes=int(blk_bytes))
        if nr_fmt == 3:
            fmti["blk"] = int(json.loads(stats)["nr_blk"])
        n_aln_total = base_aln_id + int(sum(per_nreads))
        skip = miss / tot if tot else 0.0
        print(f"[rust] build_reads_par: {time.time()-t1:.1f}s  per-sample n_reads={per_nreads}  "
              f"tot={tot:,} miss={miss:,} skip={skip*100:.2f}%  chunks(+{n_chunks})", file=sys.stderr)
        print(f"  統計 {stats}", file=sys.stderr)
        con = sqlite3.connect(sidecar)
        nch = int(con.execute("SELECT COUNT(*) FROM read_chunk").fetchone()[0])
        write_meta(con, n_aln_total, max_depth, skip, nch, depth_p99)
        if not args.append:
            # node_reads は (gfa_id, chunk_no) の順に入れた＝reads_compact.py で詰め直した形と同じ。同じ鍵を同じ順に書く
            #   形式 3 の node_reads_blk は rowid（塊, チャンク）の順に書いた＝同じく詰め直し済み
            kv = [("node_reads_order", "gfa" if nr_fmt == 2 else "blk"), ("compacted", time.strftime("%Y-%m-%d %H:%M:%S")), ("compacted_chunks", str(nch)),
                  ("aux_format", "2")]
            con.executemany("INSERT OR REPLACE INTO read_meta(key, value) VALUES (?, ?)", kv)
        con.commit()
        # 座標の深さの控え（サンプルごと）。行の作り方は reads_xdepth.py と同じ関数
        if xd:
            # サンプルごとに段の平均と zlib（numpy と zlib は GIL を外すのでスレッドで並ぶ。1 本 ≈ 座標数×20 バイト）
            import reads_xdepth as XD
            from concurrent.futures import ThreadPoolExecutor
            R = xd["R"]; t2 = time.time()
            keys = {sn: XD.sample_key(con, sn, xd["sig"]) for sn in sample_nos}
            def one(job):
                sn, sid, p = job
                a = np.fromfile(p, dtype=np.uint32, count=2 * R)
                rows, st = XD.depth_rows(a[:R].astype(np.int64), a[R:], R, sn)
                XD.write_cache(args.xdepth_cache, sn, sid, keys[sn], rows, st)
                os.remove(p)
            jobs = [(sn, sid, p) for sn, sid, p in zip(sample_nos, sample_ids, xd_paths) if p]
            nt = max(1, min(len(jobs), W, int(max(1.0, avail * 0.5) // max(0.1, R * 24 / 2**30))))
            with ThreadPoolExecutor(max_workers=nt) as ex:
                list(ex.map(one, jobs))
            print(f"  座標の深さの控え: {len(jobs)} サンプル → {args.xdepth_cache}（{nt} 本、{time.time()-t2:.1f}s）", file=sys.stderr)
        con.close()
    finally:
        shutil.rmtree(run_dir, ignore_errors=True)
    report_sizes()
    print(f"完了(rust-par,サイドカー={sidecar}): aln={n_aln_total:,}  node_reads(転置索引・gfa 順)済  "
          f"max_depth={max_depth:.2f}  skip={skip*100:.2f}%  {time.time()-t0:.1f}s", file=sys.stderr)


if __name__ == "__main__":
    main()
