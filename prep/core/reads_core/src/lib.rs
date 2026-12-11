// reads_core — オンデマンド reads の索引付与の hot path(Rust)。
//
// **リード実体の容器(seekable zstd)の書き出しもここが担当する**(GAF 1パス化・Python との
// 二重読み解消・書込高速化)。形式の正は `prep/amipa_prep/zstd_seek.py` の docstring:
// 「非圧縮 frame_bytes ごとに独立 zstd フレーム + 末尾に skippable frame のシークテーブル」
// (zstd 公式 seekable format v0.1.0)。フレームは**行の切れ目でだけ閉じる**ので 1 行が
// フレームを跨がない。位置(`read_aln.voff`)は**素の非圧縮バイトオフセット**＝容器実装に依存しない。
//
// Python(reads_attach.py)側:
//   - スキーマ作成(node_reads/read_chunk/read_aln/read_src/read_meta)、read_src 登録、con.close()
//   - reads_core.build_reads(...) を呼ぶ。read_meta は後で書く。
// Rust(build_reads)側:
//   - 各サンプル: 入力 GAF(gzip)を1パス読み → zstd 書込(voff 採取) → path 走査
//   - read_aln を rusqlite 直書き、edge_sup を compact HashMap、cov→read_cov、node_reads 転置索引
//
// ★チャンク型 v2（reads_attach.py の docstring 参照）:
//   - 転置索引は (gfa_id, chunk_no) 毎 1 blob。delta は**チャンク内相対 aln_id**（起点
//     read_chunk.base_aln_id）。チャンクは visits 予算かサンプル境界で閉じ、閉じた時点で
//     postings のメモリを解放する → ピークはチャンク 1 個分（v1 は全リード比例で WG 24GB）。
//   - delta の上限が 1 チャンクの aln 数（CHUNK_ALN_CAP で 2^32 未満を保証）になり、
//     32bit wrap で索引が黙って壊れる v1 の欠陥（2^32 本目以降）が構造的に消える。
//   - --append: 既存 read_cov(cov_bases=分子) と edge_read_support を読み戻して加算し、
//     この 2 表だけ丸ごと作り直す。既存の node_reads チャンク・read_aln は 1 行も触らない。
//
// ★照合は葉 id の昇順配列（連番なら直アクセス、疎なら二分探索）。v1 の「max_id+1 の密配列」を
//   やめたので、id が疎な部分グラフでもメモリは葉数比例。
//
// ★Python 意味論の忠実移植(内容一致検証用):
//   TOK=[<>](\d+) / ヘッダ(@)は容器に書くが voff/parse しない / aln_id は len(cols)>=12 で加算
//   (座標parse失敗でも消費) / 転置索引は 1リード内 gid 重複を集約 / offset は found ノードのみ前進 /
//   edge key は canonical (min,max) / チャンク境界の判定は「1 リードの走査を終えた直後」。

use flate2::read::MultiGzDecoder;
use numpy::PyReadonlyArray1;
use pyo3::exceptions::PyRuntimeError;
use pyo3::prelude::*;
use rusqlite::{params, Connection};
use std::collections::HashSet;
use std::error::Error;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};

mod btree;
mod pages;
mod par;
mod sort;

const SKIPPABLE_MAGIC: u32 = 0x184D_2A5E; // zstd skippable frame(素の zstd は読み飛ばす)
const SEEKABLE_MAGIC: u32 = 0x8F92_EAB1; // seekable format のフッタ

/// チャンク内 aln 数の上限（delta を 32bit に収める保険。visits 予算が先に効くのが普通）。
const CHUNK_ALN_CAP: i64 = (1 << 32) - 2;

/// 行を追記して「行頭の**非圧縮**オフセット」を返す seekable zstd ライタ。
/// zstd_seek.py の SeekableZstdWriter と同じ物を書く(相互に読める)。
struct ZstdSeekWriter<W: Write> {
    inner: W,
    buf: Vec<u8>,
    frame_bytes: usize,
    uoffset: u64,             // 現フレーム先頭の非圧縮オフセット
    entries: Vec<(u32, u32)>, // (圧縮size, 非圧縮size)
    cctx: zstd::bulk::Compressor<'static>,
}
impl<W: Write> ZstdSeekWriter<W> {
    fn new(inner: W, frame_bytes: usize, level: i32) -> std::io::Result<Self> {
        let mut cctx = zstd::bulk::Compressor::new(level)?;
        // フレーム毎に xxhash を付ける(壊れた読み出しを黙って通さない)。
        cctx.set_parameter(zstd::zstd_safe::CParameter::ChecksumFlag(true))?;
        Ok(Self {
            inner,
            buf: Vec::with_capacity(frame_bytes + (1 << 16)),
            frame_bytes,
            uoffset: 0,
            entries: Vec::new(),
            cctx,
        })
    }
    /// 次に書くバイト(=行頭)の非圧縮オフセット。
    #[inline]
    fn virtual_position(&self) -> i64 {
        (self.uoffset + self.buf.len() as u64) as i64
    }
    /// 1 行(末尾 \n 込み)を書く。フレームは**行の切れ目でだけ**閉じる。
    fn write_bytes(&mut self, data: &[u8]) -> std::io::Result<()> {
        self.buf.extend_from_slice(data);
        if self.buf.len() >= self.frame_bytes {
            self.flush_frame()?;
        }
        Ok(())
    }
    fn flush_frame(&mut self) -> std::io::Result<()> {
        if self.buf.is_empty() {
            return Ok(());
        }
        let comp = self.cctx.compress(&self.buf)?;
        if comp.len() > u32::MAX as usize || self.buf.len() > u32::MAX as usize {
            return Err(std::io::Error::new(
                std::io::ErrorKind::Other,
                "zstd frame > 4GiB",
            ));
        }
        self.inner.write_all(&comp)?;
        self.entries.push((comp.len() as u32, self.buf.len() as u32));
        self.uoffset += self.buf.len() as u64;
        self.buf.clear();
        Ok(())
    }
    /// 残りを吐き出し、シークテーブル(skippable frame)を書いて閉じる。
    fn close(mut self) -> std::io::Result<()> {
        self.flush_frame()?;
        let n = self.entries.len() as u32;
        let tbl_len = n as usize * 8 + 9;
        self.inner.write_all(&SKIPPABLE_MAGIC.to_le_bytes())?;
        self.inner.write_all(&(tbl_len as u32).to_le_bytes())?;
        let mut tbl = Vec::with_capacity(tbl_len);
        for (cs, ds) in &self.entries {
            tbl.extend_from_slice(&cs.to_le_bytes());
            tbl.extend_from_slice(&ds.to_le_bytes());
        }
        tbl.extend_from_slice(&n.to_le_bytes());
        tbl.push(0u8); // descriptor: エントリに checksum は付けない
        tbl.extend_from_slice(&SEEKABLE_MAGIC.to_le_bytes());
        self.inner.write_all(&tbl)?;
        self.inner.flush()?;
        Ok(())
    }
}

/// LEB128 unsigned varint を buf に追記。
#[inline]
fn write_varint(buf: &mut Vec<u8>, mut v: u64) {
    loop {
        let mut byte = (v & 0x7f) as u8;
        v >>= 7;
        if v != 0 {
            byte |= 0x80;
        }
        buf.push(byte);
        if v == 0 {
            break;
        }
    }
}

/// バイト列を非負 i64 として厳密パース(全バイト数字のときのみ Some)。GAF 座標が "*" 等なら None。
fn parse_u_i64(b: &[u8]) -> Option<i64> {
    if b.is_empty() {
        return None;
    }
    let mut v: i64 = 0;
    for &c in b {
        if !c.is_ascii_digit() {
            return None;
        }
        v = v.saturating_mul(10).saturating_add((c - b'0') as i64);
    }
    Some(v)
}

/// 葉 id → 葉序数。連番なら O(1)、疎でも二分探索（Python 側 LeafMap と同義）。
struct LeafMap<'a> {
    ids: &'a [i64],
    lo: i64,
    hi: i64,
    contig: bool,
}
impl<'a> LeafMap<'a> {
    fn new(ids: &'a [i64]) -> Self {
        let lo = ids[0];
        let hi = ids[ids.len() - 1];
        let contig = hi - lo + 1 == ids.len() as i64;
        Self { ids, lo, hi, contig }
    }
    #[inline]
    fn ord_of(&self, gid: i64) -> i64 {
        if gid < self.lo || gid > self.hi {
            return -1;
        }
        if self.contig {
            return gid - self.lo;
        }
        match self.ids.binary_search(&gid) {
            Ok(i) => i as i64,
            Err(_) => -1,
        }
    }
}

/// read_cov の node_name 'n<id>' から id を取る（それ以外は None）。
fn leaf_name_id(name: &str) -> Option<i64> {
    let b = name.as_bytes();
    if b.len() < 2 || b[0] != b'n' {
        return None;
    }
    parse_u_i64(&b[1..])
}

#[pyfunction]
#[allow(clippy::too_many_arguments)]
#[pyo3(signature = (db_path, sample_nos, sample_ids, gaf_paths, out_dir, leaf_ids, leaf_sizes,
                    maxlayer, no_cov, frame_bytes, level, drop_tags,
                    chunk_visits, name_index, append, base_aln_id, base_chunk_no))]
fn build_reads(
    db_path: String,
    sample_nos: Vec<i64>,
    sample_ids: Vec<String>,
    gaf_paths: Vec<String>,
    out_dir: String,
    leaf_ids: PyReadonlyArray1<i64>,
    leaf_sizes: PyReadonlyArray1<i64>,
    maxlayer: i64,
    no_cov: bool,
    frame_bytes: usize,
    level: i32,
    drop_tags: Vec<String>,
    chunk_visits: i64,
    name_index: bool,
    append: bool,
    base_aln_id: i64,
    base_chunk_no: i64,
) -> PyResult<(Vec<i64>, i64, i64, f64, i64, f64)> {
    let ids = leaf_ids
        .as_slice()
        .map_err(|e| PyRuntimeError::new_err(format!("leaf_ids: {e}")))?;
    let sizes = leaf_sizes
        .as_slice()
        .map_err(|e| PyRuntimeError::new_err(format!("leaf_sizes: {e}")))?;
    if ids.is_empty() || ids.len() != sizes.len() {
        return Err(PyRuntimeError::new_err("leaf_ids/leaf_sizes が空か長さ不一致"));
    }
    // 落とすタグは 2 文字の名前で受ける("bq" → 行中の "bq:Z:..." を捨てる)
    let mut drop2: Vec<[u8; 2]> = Vec::new();
    for t in &drop_tags {
        let b = t.as_bytes();
        if b.len() != 2 {
            return Err(PyRuntimeError::new_err(format!(
                "drop_tags は 2 文字のタグ名で指定する: {t:?}"
            )));
        }
        drop2.push([b[0], b[1]]);
    }

    let ns = sample_nos.len();
    if sample_ids.len() != ns || gaf_paths.len() != ns {
        return Err(PyRuntimeError::new_err(
            "sample_nos/sample_ids/gaf_paths の長さ不一致",
        ));
    }

    let run = || -> Result<(Vec<i64>, i64, i64, f64, i64, f64), Box<dyn Error>> {
        let lmap = LeafMap::new(ids);
        let n_leaf = ids.len();
        let mut conn = Connection::open(&db_path)?;
        conn.execute_batch(
            "PRAGMA synchronous=OFF; PRAGMA temp_store=MEMORY; PRAGMA cache_size=-2000000;",
        )?;

        // ---- append: 既存の集計（cov 分子・edge 支持）を読み戻す ----
        let mut cov_bases: Vec<i64> = vec![0; n_leaf];
        // edge_sup: canonical (序数 lo, 序数 hi) → 回数。序数順 == id 順（ids は昇順）なので
        // canonical の意味は v1 (id の min,max) と同一。
        let mut edge_sup: std::collections::HashMap<(u32, u32), u32> =
            std::collections::HashMap::new();
        if append {
            // 集計の表は 2 つの形がある（scale, 11-21）: 形式 2 = leaf_cov(gfa_id PK)・edge_reads(a<b の 1 行)、
            // 形式 1 = read_cov(node_name 'n<id>')・edge_read_support(名前・両向き 2 行)。あるほうから読み戻す
            let has = |t: &str| -> rusqlite::Result<bool> {
                conn.query_row("SELECT count(*) FROM sqlite_master WHERE type='table' AND name=?1", [t], |r| r.get::<_, i64>(0)).map(|n| n > 0)
            };
            if has("leaf_cov")? {
                let mut st = conn.prepare("SELECT gfa_id, cov_bases FROM leaf_cov")?;
                let mut rows = st.query([])?;
                while let Some(r) = rows.next()? {
                    let gid: i64 = r.get(0)?;
                    let cb: i64 = r.get::<_, Option<i64>>(1)?.unwrap_or(0);
                    let o = lmap.ord_of(gid);
                    if o >= 0 { cov_bases[o as usize] = cb; }
                }
            } else if has("read_cov")? {
                let mut st = conn.prepare("SELECT node_name, cov_bases FROM read_cov")?;
                let mut rows = st.query([])?;
                while let Some(r) = rows.next()? {
                    let name: String = r.get(0)?;
                    let cb: i64 = r.get::<_, Option<i64>>(1)?.unwrap_or(0);
                    if let Some(gid) = leaf_name_id(&name) {
                        let o = lmap.ord_of(gid);
                        if o >= 0 {
                            cov_bases[o as usize] = cb;
                        }
                    }
                }
            }
            if has("edge_reads")? {
                let mut st = conn.prepare("SELECT a, b, support FROM edge_reads")?;
                let mut rows = st.query([])?;
                while let Some(r) = rows.next()? {
                    let a: i64 = r.get(0)?;
                    let b: i64 = r.get(1)?;
                    let sup: i64 = r.get::<_, Option<i64>>(2)?.unwrap_or(0);
                    let (oa, ob) = (lmap.ord_of(a), lmap.ord_of(b));
                    if oa >= 0 && ob >= 0 {
                        edge_sup.insert((oa as u32, ob as u32), sup.clamp(0, u32::MAX as i64) as u32);
                    }
                }
            } else if has("edge_read_support")? {
                let mut st = conn.prepare("SELECT source, target, support FROM edge_read_support")?;
                let mut rows = st.query([])?;
                while let Some(r) = rows.next()? {
                    let s: String = r.get(0)?;
                    let t: String = r.get(1)?;
                    let sup: i64 = r.get::<_, Option<i64>>(2)?.unwrap_or(0);
                    if let (Some(a), Some(b)) = (leaf_name_id(&s), leaf_name_id(&t)) {
                        if a < b {
                            // 両向き 2 行のうち片側だけ拾う
                            let (oa, ob) = (lmap.ord_of(a), lmap.ord_of(b));
                            if oa >= 0 && ob >= 0 {
                                edge_sup.insert((oa as u32, ob as u32), sup.clamp(0, u32::MAX as i64) as u32);
                            }
                        }
                    }
                }
            }
        }

        // ★posting-list(転置索引): 葉序数 -> チャンク内相対 aln_id の delta+varint 列。
        //   チャンクを閉じるたびに node_reads へ書いてメモリを解放する。
        let mut postings: Vec<Vec<u8>> = Vec::new();
        postings.resize_with(n_leaf, Vec::new);
        let mut last_local: Vec<u32> = vec![0; n_leaf];
        let mut per_sample_nreads: Vec<i64> = Vec::with_capacity(ns);
        let mut aln_id: i64 = base_aln_id; // 全サンプル通し（append なら既存の続き）
        let mut tot: i64 = 0;
        let mut miss: i64 = 0;
        let mut chunk_no: i64 = base_chunk_no;
        let mut chunk_base: i64 = aln_id;
        let mut chunk_vis: i64 = 0;

        let tx = conn.transaction()?;
        {
            let mut ins_ra_name = tx
                .prepare("INSERT INTO read_aln(aln_id,sample_no,voff,read_name) VALUES(?,?,?,?)")?;
            let mut ins_ra = tx.prepare("INSERT INTO read_aln(aln_id,sample_no,voff) VALUES(?,?,?)")?;
            let mut ins_nr =
                tx.prepare("INSERT INTO node_reads(gfa_id,chunk_no,postings) VALUES(?,?,?)")?;
            let mut ins_ck = tx.prepare(
                "INSERT INTO read_chunk(chunk_no,sample_no,base_aln_id,n_aln,n_visits) VALUES(?,?,?,?,?)",
            )?;
            let mut seen: HashSet<i64> = HashSet::new();

            // チャンクを閉じる（postings を書き出してメモリ解放）。closure だと borrow が絡むので macro。
            macro_rules! close_chunk {
                ($sample_no:expr) => {{
                    let n_aln_c = aln_id - chunk_base;
                    if n_aln_c != 0 || postings.iter().any(|p| !p.is_empty()) {
                        for o in 0..n_leaf {
                            if !postings[o].is_empty() {
                                let blob = std::mem::take(&mut postings[o]); // 容量ごと解放
                                ins_nr.execute(params![ids[o], chunk_no, blob])?;
                                last_local[o] = 0;
                            }
                        }
                        ins_ck.execute(params![chunk_no, $sample_no, chunk_base, n_aln_c, chunk_vis])?;
                        chunk_no += 1;
                        chunk_base = aln_id;
                        chunk_vis = 0;
                    }
                }};
            }

            for si in 0..ns {
                let sample_no = sample_nos[si];
                let gpath = &gaf_paths[si];
                let out_path = format!("{}/{}.gaf.zst", out_dir, sample_ids[si]);

                // 入力 GAF(gzip or plain)を読む。1 サンプルに複数の GAF があればタブでつないで渡される（12-xx）。
                //   順に読み、ファイルの境目には改行を挟む（最後の行に改行が無いファイルでも次の行とつながらない。空行は下で飛ばす）
                let mut reader: Box<dyn std::io::Read> = Box::new(std::io::empty());
                for (k, gp) in gpath.split('\t').enumerate() {
                    let inf = File::open(gp)?;
                    let one: Box<dyn std::io::Read> = if gp.ends_with(".gz") {
                        Box::new(MultiGzDecoder::new(inf))
                    } else {
                        Box::new(inf)
                    };
                    reader = if k == 0 { one } else { Box::new(std::io::Read::chain(std::io::Read::chain(reader, &b"\n"[..]), one)) };
                }
                let mut br = BufReader::with_capacity(1 << 20, reader);

                // 出力 seekable zstd
                let outf = File::create(&out_path)?;
                let mut bw = ZstdSeekWriter::new(
                    BufWriter::with_capacity(1 << 20, outf),
                    frame_bytes,
                    level,
                )?;

                let mut line: Vec<u8> = Vec::with_capacity(1 << 16);
                let mut outline: Vec<u8> = Vec::with_capacity(1 << 16);
                let mut n_reads: i64 = 0;
                let mut tabs: Vec<usize> = Vec::with_capacity(32);

                loop {
                    line.clear();
                    let n = br.read_until(b'\n', &mut line)?;
                    if n == 0 {
                        break;
                    }
                    if line[0] == b'\n' {
                        continue; // 空行（複数の GAF の境目に挟んだ改行など）は容器にも書かない
                    }
                    if line[0] == b'@' {
                        bw.write_bytes(&line)?; // ヘッダは容器に書くが voff/parse しない
                        continue;
                    }

                    // 末尾 \n を除いてパース
                    let l: &[u8] = if *line.last().unwrap() == b'\n' {
                        &line[..line.len() - 1]
                    } else {
                        &line[..]
                    };
                    tabs.clear();
                    for (i, &b) in l.iter().enumerate() {
                        if b == b'\t' {
                            tabs.push(i);
                        }
                    }
                    let ncols = tabs.len() + 1;
                    let field = |j: usize| -> &[u8] {
                        let s = if j == 0 { 0 } else { tabs[j - 1] + 1 };
                        let e = if j < tabs.len() { tabs[j] } else { l.len() };
                        &l[s..e]
                    };

                    // ★保存するのは「必要なタグだけ」に間引いた行(既定では塩基クオリティ bq:Z を捨てる)。
                    //   間引きは**書き出す行**にだけ効く。以下の解析は元の行から行う。
                    let v = bw.virtual_position(); // 行頭の voff(=非圧縮オフセット。書込**前**に採る)
                    if drop2.is_empty() || ncols <= 12 {
                        bw.write_bytes(&line)?;
                    } else {
                        outline.clear();
                        outline.extend_from_slice(&l[..tabs[11]]); // 1..12 列はそのまま
                        for j in 12..ncols {
                            let f = field(j);
                            if f.len() >= 3 && f[2] == b':' && drop2.contains(&[f[0], f[1]]) {
                                continue;
                            }
                            outline.push(b'\t');
                            outline.extend_from_slice(f);
                        }
                        outline.push(b'\n');
                        bw.write_bytes(&outline)?;
                    }

                    if ncols < 12 {
                        continue; // <12 列: aln_id 加算せず
                    }

                    aln_id += 1;
                    n_reads += 1;

                    let ps = parse_u_i64(field(7));
                    let pe = parse_u_i64(field(8));
                    if ps.is_none() || pe.is_none() {
                        continue; // 座標 parse 失敗(未マップ等): aln_id 消費・行は出さない
                    }
                    let path_start = ps.unwrap();
                    let path_end = pe.unwrap();

                    if name_index {
                        let name = std::str::from_utf8(field(0)).unwrap_or("");
                        ins_ra_name.execute(params![aln_id, sample_no, v, name])?;
                    } else {
                        ins_ra.execute(params![aln_id, sample_no, v])?;
                    }

                    // path トークン走査([<>]\d+)
                    let pb = field(5);
                    let mut offset: i64 = 0;
                    let mut prev_ord: i64 = -1;
                    seen.clear();
                    let local = (aln_id - chunk_base) as u64; // チャンク内相対（u32 に収まる: CAP 保証）
                    let mut i = 0usize;
                    while i < pb.len() {
                        let c = pb[i];
                        if c == b'<' || c == b'>' {
                            let mut j = i + 1;
                            let mut gid: i64 = 0;
                            let mut any = false;
                            while j < pb.len() && pb[j].is_ascii_digit() {
                                gid = gid * 10 + (pb[j] - b'0') as i64;
                                any = true;
                                j += 1;
                            }
                            if !any {
                                i += 1;
                                continue;
                            }
                            tot += 1;
                            let o = lmap.ord_of(gid);
                            let seg = if o >= 0 { sizes[o as usize] } else { 0 };
                            if seg == 0 {
                                miss += 1;
                                prev_ord = -1;
                                i = j;
                                continue;
                            }
                            let ou = o as usize;
                            chunk_vis += 1;
                            if seen.insert(gid) {
                                // 転置索引に aln_id を追記(昇順なので delta は非負)
                                let d = local - last_local[ou] as u64;
                                write_varint(&mut postings[ou], d);
                                last_local[ou] = local as u32;
                            }
                            let a0 = path_start.max(offset);
                            let a1 = path_end.min(offset + seg);
                            if a1 > a0 {
                                cov_bases[ou] += a1 - a0;
                            }
                            if prev_ord >= 0 && prev_ord != o {
                                let (pa, pb2) = (prev_ord as u32, o as u32);
                                let key = if pa < pb2 { (pa, pb2) } else { (pb2, pa) };
                                let c = edge_sup.entry(key).or_insert(0);
                                *c = c.saturating_add(1); // 12-11: u32 で頭打ち（release の += は 2^32 回目で 0 に戻った）
                            }
                            prev_ord = o;
                            offset += seg;
                            i = j;
                        } else {
                            i += 1;
                        }
                    }
                    // ★チャンク境界の判定は「1 リードの走査を終えた直後」（Python と同一）。
                    if chunk_vis >= chunk_visits || (aln_id - chunk_base) >= CHUNK_ALN_CAP {
                        close_chunk!(sample_no);
                    }
                }
                bw.close()?; // 残フレーム + シークテーブル
                close_chunk!(sample_no); // サンプル境界でチャンクを閉じる
                per_sample_nreads.push(n_reads);
                tx.execute(
                    "UPDATE read_src SET n_reads=?1 WHERE sample_no=?2",
                    params![n_reads, sample_no],
                )?;
            }
        }
        tx.commit()?;

        let _ = maxlayer; // maxlayer は backend が edge_read_support を join する層。Rust では未使用。

        conn.execute(
            "CREATE INDEX IF NOT EXISTS idx_node_reads ON node_reads(gfa_id, chunk_no)",
            [],
        )?;
        if !append && name_index {
            conn.execute("CREATE INDEX idx_read_aln_name ON read_aln(read_name)", [])?;
        }

        // 辺のリード支持（形式 2、scale 11-21）: edge_reads(a, b, support) WITHOUT ROWID、a<b の葉の GFA id で 1 辺 1 行。
        // 以前（形式 1）は edge_read_support(source TEXT, target TEXT) の両向き 2 行＋索引で、全ゲノムで 7.3 GB あった。
        // 集計値の表なので追記時も丸ごと作り直す。キーの順に並べて挿入する（HashMap の順は毎回違った）
        conn.execute_batch(
            "DROP TABLE IF EXISTS edge_read_support; DROP TABLE IF EXISTS edge_reads;
             CREATE TABLE edge_reads(a INTEGER, b INTEGER, support INTEGER, PRIMARY KEY(a, b)) WITHOUT ROWID;",
        )?;
        {
            let mut ev: Vec<(i64, i64, u32)> = edge_sup
                .iter()
                .map(|(&(a, b), &c)| (ids[a as usize], ids[b as usize], c))
                .collect();
            ev.sort_unstable();
            let tx2 = conn.transaction()?;
            {
                let mut ins_es = tx2.prepare("INSERT INTO edge_reads(a,b,support) VALUES(?,?,?)")?;
                for (a, b, cnt) in ev {
                    ins_es.execute(params![a, b, cnt as i64])?;
                }
            }
            tx2.commit()?;
        }

        // read_cov(葉平均深度サマリ)。分子 cov_bases も保存する（追記時の加算のため）。
        let mut max_depth: f64 = 0.0;
        let mut depth_p99: f64 = 0.0;
        if !no_cov {
            // 葉の深さ（形式 2）: leaf_cov(gfa_id INTEGER PRIMARY KEY)。以前は read_cov(node_name TEXT PRIMARY KEY)＋自動索引
            conn.execute_batch(
                "DROP TABLE IF EXISTS read_cov; DROP TABLE IF EXISTS leaf_cov;
                 CREATE TABLE leaf_cov(gfa_id INTEGER PRIMARY KEY, depth REAL, cov_bases INTEGER);",
            )?;
            let mut pos: Vec<f64> = Vec::new();
            let tx3 = conn.transaction()?;
            {
                let mut ins_cov =
                    tx3.prepare("INSERT INTO leaf_cov(gfa_id,depth,cov_bases) VALUES(?,?,?)")?;
                for o in 0..n_leaf {
                    let sz = sizes[o];
                    if sz > 0 && cov_bases[o] > 0 {
                        let d = cov_bases[o] as f64 / (sz as f64);
                        if d > max_depth {
                            max_depth = d;
                        }
                        if d > 0.0 {
                            ins_cov.execute(params![ids[o], d, cov_bases[o]])?;
                            pos.push(d);
                        }
                    }
                }
            }
            tx3.commit()?;
            if !pos.is_empty() {
                pos.sort_by(|a, b| a.partial_cmp(b).unwrap());
                let k = ((0.99_f64 * pos.len() as f64) as usize).saturating_sub(1);
                depth_p99 = pos[k.min(pos.len() - 1)];
            }
        }

        Ok((
            per_sample_nreads,
            tot,
            miss,
            max_depth,
            chunk_no - base_chunk_no,
            depth_p99,
        ))
    };

    run().map_err(|e| PyRuntimeError::new_err(e.to_string()))
}


/// サンプル単位で並列に組む版（reads-fast, 2026-11-26）。出力は build_reads → reads_compact.py と表の中身が同じ
/// （node_reads は最初から (gfa_id, chunk_no) の順）。座標の深さ（xdepth）の材料もこの 1 回の読みで作る。
/// 戻り値: (サンプルごとの n_reads, tot, miss, max_depth, 足したチャンク数, depth_p99, サンプルごとの xd ファイル, 統計 JSON)
#[pyfunction]
#[allow(clippy::too_many_arguments)]
#[pyo3(signature = (db_path, sample_nos, sample_ids, gaf_paths, out_dir, leaf_ids, leaf_sizes,
                    no_cov, frame_bytes, level, drop_tags, chunk_visits, name_index, append,
                    base_aln_id, base_chunk_no, workers, comp_threads, run_dir,
                    csr_off=None, csr_tgt=None, xd_x=None, xd_r=0, xd_gap=200, presort_index=false, page_writer=true, name_budget_mb=1024,
                    sort_key=None, sort_run_bytes=0, nr_blk=-1, nr_blk_bytes=1024))]
fn build_reads_par(
    db_path: String,
    sample_nos: Vec<i64>,
    sample_ids: Vec<String>,
    gaf_paths: Vec<String>,
    out_dir: String,
    leaf_ids: PyReadonlyArray1<i64>,
    leaf_sizes: PyReadonlyArray1<i64>,
    no_cov: bool,
    frame_bytes: usize,
    level: i32,
    drop_tags: Vec<String>,
    chunk_visits: i64,
    name_index: bool,
    append: bool,
    base_aln_id: i64,
    base_chunk_no: i64,
    workers: usize,
    comp_threads: usize,
    run_dir: String,
    csr_off: Option<PyReadonlyArray1<i64>>,
    csr_tgt: Option<PyReadonlyArray1<u32>>,
    xd_x: Option<PyReadonlyArray1<i32>>,
    xd_r: usize,
    xd_gap: i64,
    presort_index: bool,
    page_writer: bool,
    name_budget_mb: u64,
    sort_key: Option<PyReadonlyArray1<i64>>,
    sort_run_bytes: usize,
    nr_blk: i64,
    nr_blk_bytes: usize,
) -> PyResult<(Vec<i64>, i64, i64, f64, i64, f64, Vec<Option<String>>, String)> {
    let t0 = std::time::Instant::now();
    let log = |m: &str| eprintln!("[reads_core {:8.1}s] {m}", t0.elapsed().as_secs_f64());
    let ids = leaf_ids.as_slice().map_err(|e| PyRuntimeError::new_err(format!("leaf_ids: {e}")))?;
    let sizes = leaf_sizes.as_slice().map_err(|e| PyRuntimeError::new_err(format!("leaf_sizes: {e}")))?;
    if ids.is_empty() || ids.len() != sizes.len() {
        return Err(PyRuntimeError::new_err("leaf_ids/leaf_sizes が空か長さ不一致"));
    }
    let mut drop2: Vec<[u8; 2]> = Vec::new();
    for t in &drop_tags {
        let b = t.as_bytes();
        if b.len() != 2 {
            return Err(PyRuntimeError::new_err(format!("drop_tags は 2 文字のタグ名で指定する: {t:?}")));
        }
        drop2.push([b[0], b[1]]);
    }
    let ns = sample_nos.len();
    if sample_ids.len() != ns || gaf_paths.len() != ns {
        return Err(PyRuntimeError::new_err("sample_nos/sample_ids/gaf_paths の長さ不一致"));
    }
    let csr_off_s = match &csr_off { Some(a) => Some(a.as_slice().map_err(|e| PyRuntimeError::new_err(format!("csr_off: {e}")))?), None => None };
    let csr_tgt_s = match &csr_tgt { Some(a) => Some(a.as_slice().map_err(|e| PyRuntimeError::new_err(format!("csr_tgt: {e}")))?), None => None };
    if let (Some(o), Some(_)) = (csr_off_s, csr_tgt_s) {
        if o.len() != ids.len() + 1 { return Err(PyRuntimeError::new_err("csr_off の長さは葉数+1")); }
    }
    let xd_s = match &xd_x { Some(a) => Some(a.as_slice().map_err(|e| PyRuntimeError::new_err(format!("xd_x: {e}")))?), None => None };
    if let Some(x) = xd_s {
        if x.len() != ids.len() { return Err(PyRuntimeError::new_err("xd_x の長さは葉数")); }
        if x.iter().any(|&v| v >= 0 && v as usize >= xd_r) { return Err(PyRuntimeError::new_err("xd_x に xd_r 以上の座標")); }
    }
    let sk_s = match &sort_key { Some(a) => Some(a.as_slice().map_err(|e| PyRuntimeError::new_err(format!("sort_key: {e}")))?), None => None };
    if let Some(k) = sk_s {
        if k.len() != ids.len() { return Err(PyRuntimeError::new_err("sort_key の長さは葉数")); }
    }
    // 形式: nr_blk < 0 = 形式 2、0 = 形式 3（塊の大きさを nr_blk_bytes から決める）、> 0 = 形式 3（塊の大きさ固定。追記のとき既存に合わせる）
    let fmt3 = nr_blk >= 0;
    let mut cfg = par::Cfg {
        ids, sizes, drop2, frame_bytes, level, chunk_visits, name_index,
        out_dir: out_dir.clone(), run_dir: run_dir.clone(), comp_threads,
        csr_off: csr_off_s, csr_tgt: csr_tgt_s, xd_x: xd_s, xd_r, xd_gap,
        sort_run_bytes, sort_key: sk_s, nr_blk: 0,
    };
    let mut run = || -> Result<(Vec<i64>, i64, i64, f64, i64, f64, Vec<Option<String>>, String), String> {
        let mut conn = Connection::open(&db_path).map_err(|e| e.to_string())?;
        conn.execute_batch("PRAGMA journal_mode=OFF; PRAGMA synchronous=OFF; PRAGMA cache_size=-2000000; PRAGMA threads=4;")
            .map_err(|e| e.to_string())?;
        let sh = par::make_shared(&conn, &cfg, append)?;
        log(&format!("共有の集計を用意（葉 {}・辺 {}・追記 {append}）", ids.len(), cfg.csr_tgt.map(|t| t.len()).unwrap_or(0)));
        // ---- サンプルを並列に ----
        let next = std::sync::atomic::AtomicUsize::new(0);
        let failed = std::sync::atomic::AtomicBool::new(false);
        let outs: std::sync::Mutex<Vec<Option<Result<par::SampleOut, String>>>> = std::sync::Mutex::new((0..ns).map(|_| None).collect());
        let w = workers.max(1).min(ns.max(1));
        std::thread::scope(|s| {
            for _ in 0..w {
                s.spawn(|| loop {
                    if failed.load(std::sync::atomic::Ordering::Relaxed) { return; }
                    let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    if i >= ns { return; }
                    let r = par::process_sample(&cfg, &sh, i, &sample_ids[i], &gaf_paths[i]);
                    match &r {
                        Ok(so) => log(&format!(
                            "  {}: 整列 {}  通過 {}  チャンク {}  入力（展開後）{:.2} GB  {:.1} s（読み待ち {:.1} s・圧縮待ち {:.1} s・チャンク書き出し {:.1} s・圧縮の稼働 {:.1} s・postings 最大 {:.2} GB）",
                            sample_ids[i], so.n_reads, so.tot, so.chunks.len(), so.bytes_in as f64 / 1e9, so.t_wall,
                            so.t_read_wait, so.t_send_wait, so.t_close, so.t_comp, so.post_mem as f64 / 1e9)),
                        Err(e) => { log(&format!("  {}: 失敗 {e}", sample_ids[i])); failed.store(true, std::sync::atomic::Ordering::Relaxed); }
                    }
                    outs.lock().unwrap()[i] = Some(r);
                });
            }
        });
        let mut v: Vec<par::SampleOut> = Vec::with_capacity(ns);
        for (i, o) in outs.into_inner().unwrap().into_iter().enumerate() {
            match o {
                Some(Ok(so)) => v.push(so),
                Some(Err(e)) => return Err(format!("{}: {e}", sample_ids[i])),
                None => return Err(format!("{}: 処理されなかった（他のサンプルの失敗で止めた）", sample_ids[i])),
            }
        }
        let t_par = t0.elapsed().as_secs_f64();
        log(&format!("サンプルの処理 {t_par:.1} s（{w} 本並列）"));
        if fmt3 {
            cfg.nr_blk = if nr_blk > 0 { nr_blk } else { par::choose_blk(ids, &v, nr_blk_bytes) };
            log(&format!("node_reads 形式 3: 塊 B = {} 葉 id（1 行の中身の目安 {} バイト）", cfg.nr_blk, nr_blk_bytes));
        }
        let cfg = &cfg;
        // ---- SQLite へ ----
        let tm = std::time::Instant::now();
        // 新規で page_writer なら node_reads と idx_node_reads はページを直接書く（btree.rs）。追記は SQLite の INSERT
        let pw = page_writer && !append;
        if !append {
            // 詰め直し済みの形と同じ sqlite_master の並び: 表（…, edge_reads, leaf_cov）→ idx_node_reads → idx_read_aln_name
            conn.execute_batch(
                "DROP TABLE IF EXISTS edge_read_support; DROP TABLE IF EXISTS edge_reads;
             CREATE TABLE edge_reads(a INTEGER, b INTEGER, support INTEGER, PRIMARY KEY(a, b)) WITHOUT ROWID;",
            ).map_err(|e| e.to_string())?;
            if !no_cov {
                conn.execute_batch(
                    "DROP TABLE IF EXISTS read_cov; DROP TABLE IF EXISTS leaf_cov;
                 CREATE TABLE leaf_cov(gfa_id INTEGER PRIMARY KEY, depth REAL, cov_bases INTEGER);",
                ).map_err(|e| e.to_string())?;
            }
            if (presort_index || pw) && !fmt3 {
                // 空の索引を先に作る（根のページを割り当てる）。page_writer ならそこへ差し込む
                conn.execute("CREATE INDEX IF NOT EXISTS idx_node_reads ON node_reads(gfa_id, chunk_no)", []).map_err(|e| e.to_string())?;
            }
        }
        // 追記: 名前の索引は一度外して最後に張り直す（行ごとに索引へ入れると、名前の順がばらばらなので索引のページを
        //   ランダムに読み書きする。サンプルが増えて索引がページキャッシュに入らなくなると桁で遅い。張り直しは並べ替え 1 回）
        let mut name_idx_dropped = false;
        if append && name_index {
            let has: i64 = conn.query_row("SELECT count(*) FROM sqlite_master WHERE type='index' AND name='idx_read_aln_name'", [], |r| r.get(0)).map_err(|e| e.to_string())?;
            if has > 0 {
                conn.execute_batch("DROP INDEX idx_read_aln_name;").map_err(|e| e.to_string())?;
                name_idx_dropped = true;
            }
        }
        if pw && name_index {
            // 空の索引を作っておく（根のページ）。sqlite_master の並びは idx_node_reads → idx_read_aln_name
            conn.execute("CREATE INDEX idx_read_aln_name ON read_aln(read_name)", []).map_err(|e| e.to_string())?;
        }
        let (ms, sbase, cbase) = {
            let tx = conn.transaction().map_err(|e| e.to_string())?;
            let r = par::merge_into(&tx, &cfg, &v, &sample_nos, base_aln_id, base_chunk_no, pw, &log)?;
            tx.commit().map_err(|e| e.to_string())?;
            r
        };
        let (max_depth, depth_p99, nr_rows, t_nr, t_idx_nr, t_idx_nm, t_aux, t_aln);
        if pw {
            // read_aln・node_reads・edge_reads・leaf_cov と 2 つの索引をページで（pages.rs）
            let root = |name: &str| -> Result<u32, String> {
                let r: i64 = conn.query_row("SELECT rootpage FROM sqlite_master WHERE name=?1", [name], |r| r.get(0)).map_err(|e| e.to_string())?;
                Ok(r as u32)
            };
            let nr_tbl = if fmt3 { "node_reads_blk" } else { "node_reads" };
            for t in ["read_aln", nr_tbl, "edge_reads"] {
                let n: i64 = conn.query_row(&format!("SELECT count(*) FROM {t}"), [], |r| r.get(0)).map_err(|e| e.to_string())?;
                if n != 0 { return Err(format!("{t} が空でない（{n} 行）")); }
            }
            let roots = pages::Roots {
                read_aln: root("read_aln")?, node_reads: root(nr_tbl)?, idx_node_reads: if fmt3 { None } else { Some(root("idx_node_reads")?) },
                edge_reads: root("edge_reads")?, leaf_cov: if no_cov { None } else { Some(root("leaf_cov")?) },
                idx_name: if name_index { Some(root("idx_read_aln_name")?) } else { None },
            };
            drop(conn);
            let budget = (name_budget_mb.max(64) as usize) << 20;
            let ps = pages::write_new_pages(&db_path, &roots, &cfg, &sh, &v, &sample_nos, &sbase, &cbase, budget, &log)?;
            conn = Connection::open(&db_path).map_err(|e| e.to_string())?;
            conn.execute_batch("PRAGMA journal_mode=OFF; PRAGMA synchronous=OFF; PRAGMA cache_size=-2000000; PRAGMA threads=4;")
                .map_err(|e| e.to_string())?;
            let c: i64 = conn.query_row(&format!("SELECT count(*) FROM {nr_tbl}"), [], |r| r.get(0)).map_err(|e| e.to_string())?;
            if c as u64 != ps.nr_rows { return Err(format!("差し込んだ node_reads の行数が合わない（{c} / {}）", ps.nr_rows)); }
            let mut tn = ps.t_idx_name;
            if ps.name_reindex {
                let t1 = std::time::Instant::now();
                conn.execute_batch("REINDEX idx_read_aln_name;").map_err(|e| e.to_string())?;
                tn += t1.elapsed().as_secs_f64();
            }
            max_depth = ps.max_depth; depth_p99 = ps.depth_p99; nr_rows = ps.nr_rows; t_nr = ps.t_nr; t_idx_nr = ps.t_idx_nr;
            t_idx_nm = tn; t_aux = ps.t_aux; t_aln = ps.t_aln;
        } else {
            // 表の行（edge_reads・leaf_cov まで）を書いてから索引を張る（reads_compact.py と同じく、表のページが続き、索引のページも続く）
            let t1 = std::time::Instant::now();
            let (a, b) = par::write_aux(&mut conn, &cfg, &sh, no_cov, append)?;
            max_depth = a; depth_p99 = b;
            t_aux = t1.elapsed().as_secs_f64();
            log(&format!("  edge_reads・leaf_cov {t_aux:.1} s"));
            let t1 = std::time::Instant::now();
            if !fmt3 {
                conn.execute("CREATE INDEX IF NOT EXISTS idx_node_reads ON node_reads(gfa_id, chunk_no)", []).map_err(|e| e.to_string())?;
            }
            t_idx_nr = t1.elapsed().as_secs_f64();
            let t1 = std::time::Instant::now();
            if (!append && name_index) || name_idx_dropped {
                conn.execute("CREATE INDEX idx_read_aln_name ON read_aln(read_name)", []).map_err(|e| e.to_string())?;
            }
            t_idx_nm = t1.elapsed().as_secs_f64();
            nr_rows = ms.nr_rows; t_nr = ms.t_nr; t_aln = ms.t_aln;
        }
        log(&format!("  索引 idx_node_reads {t_idx_nr:.1} s・idx_read_aln_name {t_idx_nm:.1} s"));
        let t_sql = tm.elapsed().as_secs_f64();
        let per: Vec<i64> = v.iter().map(|s| s.n_reads).collect();
        let tot: i64 = v.iter().map(|s| s.tot).sum();
        let miss: i64 = v.iter().map(|s| s.miss).sum();
        let nch: i64 = v.iter().map(|s| s.chunks.len() as i64).sum();
        let xd: Vec<Option<String>> = v.iter().map(|s| s.xd_path.clone()).collect();
        let samples_json: Vec<String> = v.iter().enumerate().map(|(i, s)| {
            let so = s.sort.clone().unwrap_or_default();
            format!(
            "{{\"sample\":\"{}\",\"wall\":{:.2},\"read_wait\":{:.2},\"send_wait\":{:.2},\"comp\":{:.2},\"close\":{:.2},\"bytes_in\":{},\"tot\":{},\"post_mem\":{},\"sorted\":{},\"sort_lines\":{},\"sort_runs\":{},\"sort_spill\":{},\"sort_pass1\":{:.2},\"sort_merge\":{:.2},\"sort_mem\":{}}}",
            sample_ids[i].replace('"', ""), s.t_wall, s.t_read_wait, s.t_send_wait, s.t_comp, s.t_close, s.bytes_in, s.tot, s.post_mem,
            s.sort.is_some(), so.lines, so.runs, so.spill_bytes, so.t_pass1, so.t_merge, so.max_mem) }).collect();
        let stats = format!(
            "{{\"t_par\":{t_par:.2},\"workers\":{w},\"nr_blk\":{},\"t_aln\":{:.2},\"t_nr\":{:.2},\"nr_rows\":{},\"t_idx_nr\":{t_idx_nr:.2},\"page_writer\":{pw},\"t_idx_name\":{t_idx_nm:.2},\"t_aux\":{t_aux:.2},\"t_sql\":{t_sql:.2},\"samples\":[{}]}}",
            cfg.nr_blk, t_aln, t_nr, nr_rows, samples_json.join(","));
        Ok((per, tot, miss, max_depth, nch, depth_p99, xd, stats))
    };
    run().map_err(PyRuntimeError::new_err)
}

/// 構築前検査（reads_attach.py の precheck_match と同じ数え方）を GAF ごとに並列に。各 GAF の (整列行, トークン, 葉に当たったトークン)
#[pyfunction]
fn precheck_par(paths: Vec<String>, leaf_ids: PyReadonlyArray1<i64>, max_lines: i64, threads: usize) -> PyResult<Vec<(i64, i64, i64)>> {
    let ids = leaf_ids.as_slice().map_err(|e| PyRuntimeError::new_err(format!("leaf_ids: {e}")))?;
    if ids.is_empty() { return Err(PyRuntimeError::new_err("leaf_ids が空")); }
    let lmap = LeafMap::new(ids);
    let one = |p: &str| -> Result<(i64, i64, i64), String> {
        let f = File::open(p).map_err(|e| format!("open {p}: {e}"))?;
        let r: Box<dyn std::io::Read> = if p.ends_with(".gz") { Box::new(MultiGzDecoder::new(BufReader::with_capacity(1 << 20, f))) }
            else if p.ends_with(".zst") { Box::new(zstd::stream::read::Decoder::with_buffer(BufReader::with_capacity(1 << 20, f)).map_err(|e| format!("zstd {p}: {e}"))?) }
            else { Box::new(f) };
        let mut br = BufReader::with_capacity(1 << 20, r);
        let (mut lines, mut tot, mut hit) = (0i64, 0i64, 0i64);
        let mut line: Vec<u8> = Vec::new();
        loop {
            line.clear();
            if br.read_until(b'\n', &mut line).map_err(|e| format!("read {p}: {e}"))? == 0 { break; }
            if line.first() == Some(&b'@') { continue; }
            // cols = line.split("\t", 6); len(cols) < 6 なら飛ばす。経路は 6 列目
            let mut it = line.split(|&c| c == b'\t');
            let mut col5: Option<&[u8]> = None;
            for k in 0..6 { match it.next() { Some(c) => { if k == 5 { col5 = Some(c) } } None => break } }
            let pb = match col5 { Some(c) => c, None => continue };
            let pb = if pb.last() == Some(&b'\n') { &pb[..pb.len() - 1] } else { pb };
            let (mut t, mut h) = (0i64, 0i64);
            let mut i = 0usize;
            while i < pb.len() {
                let c = pb[i];
                if c == b'<' || c == b'>' {
                    let mut j = i + 1; let mut gid: i64 = 0; let mut any = false;
                    while j < pb.len() && pb[j].is_ascii_digit() { gid = gid.wrapping_mul(10).wrapping_add((pb[j] - b'0') as i64); any = true; j += 1; }
                    if !any { i += 1; continue; }
                    t += 1; if lmap.ord_of(gid) >= 0 { h += 1; }
                    i = j;
                } else { i += 1; }
            }
            if t == 0 { continue; }
            lines += 1; tot += t; hit += h;
            if lines >= max_lines { break; }
        }
        Ok((lines, tot, hit))
    };
    let next = std::sync::atomic::AtomicUsize::new(0);
    let res: std::sync::Mutex<Vec<Option<Result<(i64, i64, i64), String>>>> = std::sync::Mutex::new((0..paths.len()).map(|_| None).collect());
    std::thread::scope(|s| {
        for _ in 0..threads.max(1).min(paths.len().max(1)) {
            s.spawn(|| loop {
                let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                if i >= paths.len() { return; }
                let r = one(&paths[i]);
                res.lock().unwrap()[i] = Some(r);
            });
        }
    });
    let mut out = Vec::with_capacity(paths.len());
    for r in res.into_inner().unwrap() {
        out.push(r.unwrap().map_err(PyRuntimeError::new_err)?);
    }
    Ok(out)
}

/// 詰め直しの速い経路（reads_compact.py から）。par::compact_node_reads を参照
#[pyfunction]
#[pyo3(signature = (src, dst, root_tbl, root_idx, run_dir, max_runs=256))]
fn compact_node_reads(src: String, dst: String, root_tbl: u32, root_idx: u32, run_dir: String, max_runs: usize) -> PyResult<(u64, usize, f64, f64)> {
    let t0 = std::time::Instant::now();
    let log = |m: &str| eprintln!("[reads_core {:8.1}s] {m}", t0.elapsed().as_secs_f64());
    par::compact_node_reads(&src, &dst, root_tbl, root_idx, &run_dir, max_runs, &log).map_err(PyRuntimeError::new_err)
}

#[pymodule]
fn reads_core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(build_reads, m)?)?;
    m.add_function(wrap_pyfunction!(build_reads_par, m)?)?;
    m.add_function(wrap_pyfunction!(precheck_par, m)?)?;
    m.add_function(wrap_pyfunction!(compact_node_reads, m)?)?;
    Ok(())
}
