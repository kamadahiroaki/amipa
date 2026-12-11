// par.rs — リード索引の構築をサンプル単位で並列に（reads-fast, 2026-11-26）。
//
// 出力は lib.rs の build_reads → reads_compact.py（詰め直し）を通したものと表の中身が同じ:
//   - <sample>.gaf.zst はバイト単位で同じ（フレームの切れ目は非圧縮の大きさだけで決まり、各フレームは独立に同じ設定で圧縮する）
//   - node_reads・read_aln・read_chunk・edge_reads・leaf_cov は行（と rowid）が同じ。node_reads は最初から (gfa_id, chunk_no) の順に
//     挿入する＝詰め直し済みの形（read_meta の node_reads_order=gfa は Python 側が書く）
// 並列の単位はサンプル（GAF）。チャンクはサンプルの中だけで閉じる（サンプルが替わると必ず閉じる）ので、各サンプルのチャンクの切れ目・
// postings のバイト列（delta はチャンク内の相対 aln_id）は他のサンプルに依存しない。aln_id とチャンク番号の起点だけを最後に足す。
//
// 1 サンプルの流れ（スレッド）:
//   読み手   : gzip を展開し、行の切れ目で切ったブロックを送る（展開は zlib-rs）
//   解析     : 行ごとに タグの間引き→フレームに詰める・voff・path の走査（postings・被覆・辺・座標の深さ）
//   圧縮 ×C  : フレームを zstd で圧縮（独立フレームなので順不同で圧縮し、書き手が順に並べる）
//   書き手   : 圧縮したフレームを順に書き、最後にシークテーブル
// チャンクを閉じると postings を葉序数の順に一時ファイル（run）へ書いてメモリを返す。全サンプルが済んだら run を k-way で併合して
// node_reads を (gfa_id, chunk_no) の順に挿入する。
//
// メモリ（1 サンプルあたり）: postings の arena（16 バイトのブロック、チャンク 1 つ分）＋葉ごとの状態 13 バイト×葉数
//   ＋座標の深さ（あれば）8 バイト×座標数。共有: 被覆 8 バイト×葉数、辺の計数 4 バイト×辺数＋CSR。
// ★仮想メモリは AGE がジョブ全体で数える（スレッドは 1 つのアドレス空間なので fork と違って二重に数えない）。

use crate::{parse_u_i64, LeafMap, CHUNK_ALN_CAP, SEEKABLE_MAGIC, SKIPPABLE_MAGIC};
use flate2::read::MultiGzDecoder;
use rusqlite::{params, Connection};
use rustc_hash::FxHashMap;
use std::collections::BinaryHeap;
use std::cmp::Reverse;
use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Write};
use std::sync::atomic::{AtomicI64, AtomicU32, AtomicUsize, Ordering::Relaxed};
use std::sync::mpsc::{sync_channel, Receiver};
use std::sync::{Arc, Mutex};
use std::time::Instant;

type Res<T> = Result<T, String>;
fn e2s<E: std::fmt::Display>(ctx: &'static str) -> impl Fn(E) -> String {
    move |e| format!("{ctx}: {e}")
}

const NIL: u32 = u32::MAX;
const BLK: usize = 16; // 1 ブロック = 12 バイトの中身 + 次のブロックの番号（u32）
const BPAY: u8 = 12;
const SEG: usize = 1 << 20; // arena の 1 区画のブロック数（16 MiB）。伸ばすときに既存を写さない

/// 1 サンプル（の 1 チャンク）分の転置索引を組み立てる arena。
struct Post {
    head: Vec<u32>,
    tail: Vec<u32>,
    fill: Vec<u8>,
    last: Vec<u32>, // チャンク内の直前の aln（0 = まだ無い）。「このリードで既に見た」は last == local で判定する
    segs: Vec<Box<[[u8; BLK]]>>,
    nblk: usize,
    any: bool,
}
impl Post {
    fn new(n: usize) -> Self {
        Post { head: vec![NIL; n], tail: vec![NIL; n], fill: vec![0; n], last: vec![0; n], segs: Vec::new(), nblk: 0, any: false }
    }
    #[inline]
    fn blk(&mut self, i: u32) -> &mut [u8; BLK] {
        let i = i as usize;
        &mut self.segs[i / SEG][i % SEG]
    }
    #[inline]
    fn alloc(&mut self) -> Res<u32> {
        if self.nblk >= (NIL as usize) {
            return Err("postings の arena が 2^32 ブロックを超えた（--chunk-visits を小さく）".into());
        }
        if self.nblk / SEG >= self.segs.len() {
            self.segs.push(vec![[0u8; BLK]; SEG].into_boxed_slice());
        }
        let i = self.nblk as u32;
        self.nblk += 1;
        let b = self.blk(i);
        b[12..16].copy_from_slice(&NIL.to_le_bytes());
        Ok(i)
    }
    #[inline]
    fn push(&mut self, o: usize, v: u64) -> Res<()> {
        let mut tmp = [0u8; 10];
        let mut n = 0usize;
        let mut v = v;
        loop {
            let mut byte = (v & 0x7f) as u8;
            v >>= 7;
            if v != 0 {
                byte |= 0x80;
            }
            tmp[n] = byte;
            n += 1;
            if v == 0 {
                break;
            }
        }
        for &b in &tmp[..n] {
            if self.head[o] == NIL {
                let i = self.alloc()?;
                self.head[o] = i;
                self.tail[o] = i;
                self.fill[o] = 0;
            } else if self.fill[o] == BPAY {
                let i = self.alloc()?;
                let t = self.tail[o];
                self.blk(t)[12..16].copy_from_slice(&i.to_le_bytes());
                self.tail[o] = i;
                self.fill[o] = 0;
            }
            let t = self.tail[o];
            let f = self.fill[o] as usize;
            self.blk(t)[f] = b;
            self.fill[o] += 1;
        }
        self.any = true;
        Ok(())
    }
    /// 葉序数の順に (序数 u32, 長さ u32, バイト列) を w に書き、状態を空に戻す。書いた行数とバイト数を返す
    fn drain_to<W: Write>(&mut self, w: &mut W) -> Res<(u64, u64)> {
        let mut rows = 0u64;
        let mut bytes = 0u64;
        let mut buf: Vec<u8> = Vec::with_capacity(1 << 16);
        for o in 0..self.head.len() {
            let mut i = self.head[o];
            if i == NIL {
                continue;
            }
            buf.clear();
            let t = self.tail[o];
            loop {
                let last_blk = i == t;
                let b = *self.blk(i);
                let n = if last_blk { self.fill[o] as usize } else { BPAY as usize };
                buf.extend_from_slice(&b[..n]);
                if last_blk {
                    break;
                }
                i = u32::from_le_bytes([b[12], b[13], b[14], b[15]]);
            }
            w.write_all(&(o as u32).to_le_bytes()).map_err(e2s("run write"))?;
            w.write_all(&(buf.len() as u32).to_le_bytes()).map_err(e2s("run write"))?;
            w.write_all(&buf).map_err(e2s("run write"))?;
            rows += 1;
            bytes += buf.len() as u64;
            self.head[o] = NIL;
            self.tail[o] = NIL;
            self.fill[o] = 0;
            self.last[o] = 0;
        }
        self.nblk = 0;
        self.any = false;
        Ok((rows, bytes))
    }
    fn mem_bytes(&self) -> usize {
        self.segs.len() * SEG * BLK + self.head.len() * 13
    }
}

pub struct Cfg<'a> {
    pub ids: &'a [i64],
    pub sizes: &'a [i64],
    pub drop2: Vec<[u8; 2]>,
    pub frame_bytes: usize,
    pub level: i32,
    pub chunk_visits: i64,
    pub name_index: bool,
    pub out_dir: String,
    pub run_dir: String,
    pub comp_threads: usize,
    // 辺: 葉序数の CSR（lo → hi の昇順、lo < hi）。無ければ全部 extras（ハッシュ）
    pub csr_off: Option<&'a [i64]>,
    pub csr_tgt: Option<&'a [u32]>,
    // 座標の深さ（xdepth）: 葉序数 → 座標（錨でなければ -1）
    pub xd_x: Option<&'a [i32]>,
    pub xd_r: usize,
    pub xd_gap: i64,
    // R1（12-11）: 行を位置の順に並べてから解析する（sort.rs）。0 なら入力の順。葉序数 → 位置（-1 = 無し）、None なら葉序数で
    pub sort_run_bytes: usize,
    pub sort_key: Option<&'a [i64]>,
    // R2（12-11）: node_reads の形式。0 = 形式 2（(gfa_id, chunk_no) ごとに 1 行）、B > 0 = 形式 3（gfa_id の B 個の塊 × チャンクで 1 行、node_reads_blk）
    pub nr_blk: i64,
}

pub struct Shared {
    pub cov: Vec<AtomicI64>,
    pub ecnt: Vec<AtomicU32>,
    pub extras: Mutex<FxHashMap<u64, u32>>,
}

#[derive(Default, Clone)]
pub struct ChunkOut {
    pub local_base: i64, // サンプルの中の起点（aln の数）
    pub n_aln: i64,
    pub n_visits: i64,
    pub rows: u64,
    pub bytes: u64, // postings の中身のバイト（形式 3 の塊の大きさを決めるのに使う）
}

#[derive(Default)]
pub struct SampleOut {
    pub n_reads: i64,
    pub tot: i64,
    pub miss: i64,
    pub chunks: Vec<ChunkOut>,
    pub run_path: String, // チャンクの run を続けて書いたファイル（チャンクごとの開始位置は run_offs）
    pub run_offs: Vec<u64>,
    pub aln_path: String,
    pub n_aln_rows: u64,
    pub xd_path: Option<String>,
    pub t_read_wait: f64,
    pub t_parse: f64,
    pub t_close: f64,
    pub t_wall: f64,
    pub t_send_wait: f64, // 解析が圧縮待ちで止まった時間
    pub t_comp: f64,      // 圧縮スレッドの稼働の合計
    pub bytes_in: u64,
    pub post_mem: usize,
    pub sort: Option<crate::sort::SortStats>,
}

fn open_chain(paths: &str) -> Res<Box<dyn Read + Send>> {
    // 1 サンプルに複数の GAF はタブでつないで渡される。境目に改行を挟む（lib.rs と同じ）
    let mut reader: Box<dyn Read + Send> = Box::new(std::io::empty());
    for (k, gp) in paths.split('\t').enumerate() {
        let inf = File::open(gp).map_err(|e| format!("open {gp}: {e}"))?;
        let one: Box<dyn Read + Send> = if gp.ends_with(".gz") {
            Box::new(MultiGzDecoder::new(BufReader::with_capacity(1 << 20, inf)))
        } else if gp.ends_with(".zst") {
            // 12-11: 既存のリード実体（seekable zstd。末尾のシーク表は skippable frame なので読み飛ばされる）を入力にできる（upgrade で使う）
            Box::new(zstd::stream::read::Decoder::with_buffer(BufReader::with_capacity(1 << 20, inf)).map_err(|e| format!("zstd {gp}: {e}"))?)
        } else {
            Box::new(inf)
        };
        reader = if k == 0 { one } else { Box::new(reader.chain(&b"\n"[..]).chain(one)) };
    }
    Ok(reader)
}

/// 1 サンプルを処理する。
pub fn process_sample(cfg: &Cfg, sh: &Shared, si: usize, sample_id: &str, gpaths: &str) -> Res<SampleOut> {
    let t0 = Instant::now();
    let lmap = LeafMap::new(cfg.ids);
    let sizes = cfg.sizes;
    let n_leaf = cfg.ids.len();
    let mut so = SampleOut::default();
    let out_path = format!("{}/{}.gaf.zst", cfg.out_dir, sample_id);
    so.run_path = format!("{}/s{si}.runs", cfg.run_dir);
    so.aln_path = format!("{}/s{si}.aln", cfg.run_dir);
    let bytes_in = Arc::new(AtomicUsize::new(0));

    std::thread::scope(|s| -> Res<SampleOut> {
        // ---- 読み手 ----（R1: 並べ替えるときは 読み手 → 並べ替え（sort.rs）→ 解析。並べ替えは入力を全部読んでから流し始める）
        let (ptx, brx) = sync_channel::<Vec<u8>>(4); // 解析の口
        let (btx, sort_h) = if cfg.sort_run_bytes > 0 {
            let (rtx, rrx) = sync_channel::<Vec<u8>>(4);
            let scfg = crate::sort::SortCfg {
                ids: cfg.ids,
                key: cfg.sort_key,
                drop2: &cfg.drop2,
                run_bytes: cfg.sort_run_bytes,
                run_prefix: format!("{}/s{si}", cfg.run_dir),
            };
            let h = s.spawn(move || -> Res<crate::sort::SortStats> { crate::sort::sort_feed(&scfg, rrx, &ptx) });
            (rtx, Some(h))
        } else {
            (ptx, None)
        };
        let gp = gpaths.to_string();
        let bi = bytes_in.clone();
        let reader_h = s.spawn(move || -> Res<()> {
            let mut r = open_chain(&gp)?;
            let mut carry: Vec<u8> = Vec::new();
            const BS: usize = 8 << 20;
            loop {
                let mut buf = Vec::with_capacity(BS + carry.len());
                buf.extend_from_slice(&carry);
                carry.clear();
                let start = buf.len();
                buf.resize(start + BS, 0);
                let mut got = 0usize;
                while got < BS {
                    let n = r.read(&mut buf[start + got..]).map_err(e2s("read gaf"))?;
                    if n == 0 {
                        break;
                    }
                    got += n;
                }
                buf.truncate(start + got);
                bi.fetch_add(got, Relaxed);
                if got == 0 {
                    if !buf.is_empty() {
                        if btx.send(buf).is_err() {
                            return Ok(());
                        }
                    }
                    return Ok(());
                }
                // 行の切れ目で切る（最後の \n の後ろは次へ持ち越す）
                match memchr::memrchr(b'\n', &buf) {
                    Some(p) => {
                        carry.extend_from_slice(&buf[p + 1..]);
                        buf.truncate(p + 1);
                    }
                    None => {
                        carry = buf;
                        continue;
                    }
                }
                if btx.send(buf).is_err() {
                    return Ok(());
                }
            }
        });

        // ---- 圧縮 ×C と書き手 ----
        let nc = cfg.comp_threads.max(1);
        let (ftx, frx) = sync_channel::<(u64, Vec<u8>)>(nc * 2 + 2);
        let frx = Arc::new(Mutex::new(frx));
        let (ctx, crx) = sync_channel::<(u64, Vec<u8>, u32)>(nc * 2 + 2);
        let mut comp_hs = Vec::new();
        let comp_busy = Arc::new(Mutex::new(0f64));
        for _ in 0..nc {
            let comp_busy = comp_busy.clone();
            let frx = frx.clone();
            let ctx = ctx.clone();
            let level = cfg.level;
            comp_hs.push(s.spawn(move || -> Res<()> {
                let mut cctx = zstd::bulk::Compressor::new(level).map_err(e2s("zstd"))?;
                cctx.set_parameter(zstd::zstd_safe::CParameter::ChecksumFlag(true)).map_err(e2s("zstd"))?;
                loop {
                    let msg = { frx.lock().unwrap().recv() };
                    let (seq, fb) = match msg {
                        Ok(m) => m,
                        Err(_) => return Ok(()),
                    };
                    let tc = Instant::now();
                    let comp = cctx.compress(&fb).map_err(e2s("zstd compress"))?;
                    *comp_busy.lock().unwrap() += tc.elapsed().as_secs_f64();
                    if comp.len() > u32::MAX as usize || fb.len() > u32::MAX as usize {
                        return Err("zstd frame > 4GiB".into());
                    }
                    if ctx.send((seq, comp, fb.len() as u32)).is_err() {
                        return Ok(());
                    }
                }
            }));
        }
        drop(ctx);
        let op = out_path.clone();
        let writer_h = s.spawn(move || -> Res<()> {
            write_frames(&op, crx)
        });

        // ---- 解析（このスレッド）----
        let res = (|| -> Res<SampleOut> {
            // 並べ替えた行はタグを落とし済み（sort.rs）
            let drop2: &[[u8; 2]] = if cfg.sort_run_bytes > 0 { &[] } else { &cfg.drop2 };
            let mut post = Post::new(n_leaf);
            let mut runw = BufWriter::with_capacity(4 << 20, File::create(&so.run_path).map_err(e2s("create run"))?);
            let mut run_pos: u64 = 0;
            let mut alnw = BufWriter::with_capacity(4 << 20, File::create(&so.aln_path).map_err(e2s("create aln"))?);
            let mut extras: FxHashMap<u64, u32> = FxHashMap::default();
            let (mut xd_diff, mut xd_vis) = if cfg.xd_x.is_some() {
                (vec![0i32; cfg.xd_r + 1], vec![0u32; cfg.xd_r])
            } else {
                (Vec::new(), Vec::new())
            };
            let mut xs: Vec<i32> = Vec::with_capacity(4096);
            let mut fbuf: Vec<u8> = Vec::with_capacity(cfg.frame_bytes + (1 << 16));
            let mut uoff: u64 = 0; // 現フレーム先頭の非圧縮オフセット
            let mut seq: u64 = 0;
            let mut outline: Vec<u8> = Vec::with_capacity(1 << 16);
            let mut tabs: Vec<usize> = Vec::with_capacity(64);
            let mut aln: i64 = 0; // サンプル内の aln の数（= aln_id - サンプルの起点）
            let mut chunk_base: i64 = 0;
            let mut chunk_vis: i64 = 0;
            let mut t_wait = 0f64;
            let mut t_close = 0f64;
            let mut t_send = 0f64;

            macro_rules! close_chunk {
                () => {{
                    let n_aln_c = aln - chunk_base;
                    if n_aln_c != 0 || post.any {
                        let tc = Instant::now();
                        so.post_mem = so.post_mem.max(post.mem_bytes());
                        let (rows, bytes) = post.drain_to(&mut runw)?;
                        so.run_offs.push(run_pos);
                        run_pos += rows * 8 + bytes;
                        so.chunks.push(ChunkOut { local_base: chunk_base, n_aln: n_aln_c, n_visits: chunk_vis, rows, bytes });
                        chunk_base = aln;
                        chunk_vis = 0;
                        t_close += tc.elapsed().as_secs_f64();
                    }
                }};
            }
            macro_rules! put_frame_bytes {
                ($data:expr) => {{
                    fbuf.extend_from_slice($data);
                    if fbuf.len() >= cfg.frame_bytes {
                        let fb = std::mem::replace(&mut fbuf, Vec::with_capacity(cfg.frame_bytes + (1 << 16)));
                        uoff += fb.len() as u64;
                        let ts = Instant::now();
                        if ftx.send((seq, fb)).is_err() {
                            return Err("圧縮スレッドが止まった".into());
                        }
                        t_send += ts.elapsed().as_secs_f64();
                        seq += 1;
                    }
                }};
            }

            loop {
                let tw = Instant::now();
                let block = match brx.recv() {
                    Ok(b) => b,
                    Err(_) => break,
                };
                t_wait += tw.elapsed().as_secs_f64();
                let mut p = 0usize;
                while p < block.len() {
                    let e = match memchr::memchr(b'\n', &block[p..]) {
                        Some(k) => p + k + 1,
                        None => block.len(),
                    };
                    let line = &block[p..e];
                    p = e;
                    if line[0] == b'\n' {
                        continue;
                    }
                    if line[0] == b'@' {
                        put_frame_bytes!(line);
                        continue;
                    }
                    let l: &[u8] = if *line.last().unwrap() == b'\n' { &line[..line.len() - 1] } else { line };
                    tabs.clear();
                    tabs.extend(memchr::memchr_iter(b'\t', l));
                    let ncols = tabs.len() + 1;
                    let field = |j: usize| -> &[u8] {
                        let s0 = if j == 0 { 0 } else { tabs[j - 1] + 1 };
                        let e0 = if j < tabs.len() { tabs[j] } else { l.len() };
                        &l[s0..e0]
                    };
                    let v = (uoff + fbuf.len() as u64) as i64; // 行頭の voff（書く前）
                    if drop2.is_empty() || ncols <= 12 {
                        put_frame_bytes!(line);
                    } else {
                        outline.clear();
                        outline.extend_from_slice(&l[..tabs[11]]);
                        for j in 12..ncols {
                            let f = field(j);
                            if f.len() >= 3 && f[2] == b':' && drop2.contains(&[f[0], f[1]]) {
                                continue;
                            }
                            outline.push(b'\t');
                            outline.extend_from_slice(f);
                        }
                        outline.push(b'\n');
                        put_frame_bytes!(&outline);
                    }
                    if ncols < 12 {
                        continue;
                    }
                    aln += 1;
                    let ps = parse_u_i64(field(7));
                    let pe = parse_u_i64(field(8));
                    if ps.is_none() || pe.is_none() {
                        continue;
                    }
                    let path_start = ps.unwrap();
                    let path_end = pe.unwrap();
                    // read_aln の行: (サンプル内 aln, voff, 名前)
                    alnw.write_all(&aln.to_le_bytes()).map_err(e2s("aln write"))?;
                    alnw.write_all(&v.to_le_bytes()).map_err(e2s("aln write"))?;
                    if cfg.name_index {
                        let nm = field(0);
                        // lib.rs は from_utf8 に失敗したら空文字にしていた
                        let nm: &[u8] = if std::str::from_utf8(nm).is_ok() { nm } else { b"" };
                        alnw.write_all(&(nm.len() as u32).to_le_bytes()).map_err(e2s("aln write"))?;
                        alnw.write_all(nm).map_err(e2s("aln write"))?;
                    }
                    so.n_aln_rows += 1;

                    let pb = field(5);
                    let mut offset: i64 = 0;
                    let mut prev_ord: i64 = -1;
                    let local = (aln - chunk_base) as u32; // >= 1
                    xs.clear();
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
                            so.tot += 1;
                            let o = lmap.ord_of(gid);
                            let seg = if o >= 0 { sizes[o as usize] } else { 0 };
                            if seg == 0 {
                                so.miss += 1;
                                prev_ord = -1;
                                i = j;
                                continue;
                            }
                            let ou = o as usize;
                            chunk_vis += 1;
                            if post.last[ou] != local {
                                let d = local as u64 - post.last[ou] as u64;
                                post.push(ou, d)?;
                                post.last[ou] = local;
                                if let Some(xx) = cfg.xd_x {
                                    let x = xx[ou];
                                    if x >= 0 {
                                        xs.push(x);
                                    }
                                }
                            }
                            let a0 = path_start.max(offset);
                            let a1 = path_end.min(offset + seg);
                            if a1 > a0 {
                                sh.cov[ou].fetch_add(a1 - a0, Relaxed);
                            }
                            if prev_ord >= 0 && prev_ord != o {
                                let (pa, pb2) = (prev_ord as u32, o as u32);
                                let (lo, hi) = if pa < pb2 { (pa, pb2) } else { (pb2, pa) };
                                let mut hit = false;
                                if let (Some(off), Some(tgt)) = (cfg.csr_off, cfg.csr_tgt) {
                                    let (s0, e0) = (off[lo as usize] as usize, off[lo as usize + 1] as usize);
                                    let sl = &tgt[s0..e0];
                                    let k = if sl.len() <= 16 {
                                        sl.iter().position(|&t| t == hi)
                                    } else {
                                        sl.binary_search(&hi).ok()
                                    };
                                    if let Some(k) = k {
                                        // 12-11（reads-robust）: u32 で頭打ちにする（以前は 2^32 回目で 0 に戻った。集めた繰り返しの辺は
                                        //   ショートリード 100 サンプルで届きうる）。fetch_add の後で溢れを見たときだけ書き戻す（普段は 1 命令のまま）
                                        if sh.ecnt[s0 + k].fetch_add(1, Relaxed) == u32::MAX {
                                            sh.ecnt[s0 + k].store(u32::MAX, Relaxed);
                                        }
                                        hit = true;
                                    }
                                }
                                if !hit {
                                    let key = ((lo as u64) << 32) | hi as u64;
                                    let c = extras.entry(key).or_insert(0);
                                    *c = c.saturating_add(1);
                                }
                            }
                            prev_ord = o;
                            offset += seg;
                            i = j;
                        } else {
                            i += 1;
                        }
                    }
                    // 座標の深さ: この整列が通る錨の座標を並べ、GAP を超えて飛ぶ所で片に切って、片 [最小, 最大] を数える（reads_xdepth.py と同じ）
                    if !xs.is_empty() {
                        xs.sort_unstable();
                        let mut st = xs[0];
                        for k in 0..xs.len() {
                            xd_vis[xs[k] as usize] += 1;
                            if k + 1 == xs.len() || (xs[k + 1] as i64 - xs[k] as i64) > cfg.xd_gap {
                                xd_diff[st as usize] += 1;
                                xd_diff[xs[k] as usize + 1] -= 1;
                                if k + 1 < xs.len() {
                                    st = xs[k + 1];
                                }
                            }
                        }
                    }
                    if chunk_vis >= cfg.chunk_visits || (aln - chunk_base) >= CHUNK_ALN_CAP {
                        close_chunk!();
                    }
                }
            }
            // 残りのフレーム
            if !fbuf.is_empty() {
                let fb = std::mem::take(&mut fbuf);
                if ftx.send((seq, fb)).is_err() {
                    return Err("圧縮スレッドが止まった".into());
                }
            }
            close_chunk!();
            runw.flush().map_err(e2s("run flush"))?;
            alnw.flush().map_err(e2s("aln flush"))?;
            so.n_reads = aln;
            so.t_read_wait = t_wait;
            so.t_close = t_close;
            so.t_send_wait = t_send;
            if !extras.is_empty() {
                let mut g = sh.extras.lock().unwrap();
                for (k, c) in extras {
                    let e = g.entry(k).or_insert(0);
                    *e = e.saturating_add(c);
                }
            }
            if cfg.xd_x.is_some() {
                // 深さ（またぐ整列の数、u32）と錨そのものを通る数（u32）を書く。Python が段ごとの平均にして zlib で畳む
                let p = format!("{}/s{si}.xd", cfg.run_dir);
                let mut w = BufWriter::with_capacity(4 << 20, File::create(&p).map_err(e2s("xd create"))?);
                let mut acc: i64 = 0;
                let mut out: Vec<u8> = Vec::with_capacity(cfg.xd_r * 4);
                for k in 0..cfg.xd_r {
                    acc += xd_diff[k] as i64;
                    out.extend_from_slice(&(acc as u32).to_le_bytes());
                }
                w.write_all(&out).map_err(e2s("xd write"))?;
                out.clear();
                for k in 0..cfg.xd_r {
                    out.extend_from_slice(&xd_vis[k].to_le_bytes());
                }
                w.write_all(&out).map_err(e2s("xd write"))?;
                w.flush().map_err(e2s("xd flush"))?;
                so.xd_path = Some(p);
            }
            Ok(std::mem::take(&mut so))
        })();
        drop(ftx);
        drop(brx); // 失敗時に読み手を止める
        let rr = reader_h.join().map_err(|_| "reader panicked".to_string())?;
        let sr = match sort_h {
            Some(h) => Some(h.join().map_err(|_| "sorter panicked".to_string())?),
            None => None,
        };
        for h in comp_hs {
            h.join().map_err(|_| "compressor panicked".to_string())??;
        }
        writer_h.join().map_err(|_| "writer panicked".to_string())??;
        let mut out = res?;
        rr?;
        if let Some(sr) = sr {
            out.sort = Some(sr?); // 並べ替えが途中で止まったら（解析には途中までしか届いていない）失敗にする
        }
        out.bytes_in = bytes_in.load(Relaxed) as u64;
        out.t_wall = t0.elapsed().as_secs_f64();
        out.t_parse = out.t_wall - out.t_read_wait;
        out.t_comp = *comp_busy.lock().unwrap();
        Ok(out)
    })
}

/// 圧縮済みフレームを順に並べて書き、最後にシークテーブル（lib.rs の ZstdSeekWriter::close と同じ）
fn write_frames(path: &str, crx: Receiver<(u64, Vec<u8>, u32)>) -> Res<()> {
    let mut w = BufWriter::with_capacity(4 << 20, File::create(path).map_err(e2s("create zst"))?);
    let mut pending: std::collections::BTreeMap<u64, (Vec<u8>, u32)> = std::collections::BTreeMap::new();
    let mut next: u64 = 0;
    let mut entries: Vec<(u32, u32)> = Vec::new();
    for (seq, comp, ulen) in crx {
        pending.insert(seq, (comp, ulen));
        while let Some((comp, ulen)) = pending.remove(&next) {
            w.write_all(&comp).map_err(e2s("zst write"))?;
            entries.push((comp.len() as u32, ulen));
            next += 1;
        }
    }
    if !pending.is_empty() {
        return Err("フレームが欠けた".into());
    }
    let n = entries.len() as u32;
    let tbl_len = n as usize * 8 + 9;
    w.write_all(&SKIPPABLE_MAGIC.to_le_bytes()).map_err(e2s("zst write"))?;
    w.write_all(&(tbl_len as u32).to_le_bytes()).map_err(e2s("zst write"))?;
    let mut tbl = Vec::with_capacity(tbl_len);
    for (cs, ds) in &entries {
        tbl.extend_from_slice(&cs.to_le_bytes());
        tbl.extend_from_slice(&ds.to_le_bytes());
    }
    tbl.extend_from_slice(&n.to_le_bytes());
    tbl.push(0u8);
    tbl.extend_from_slice(&SEEKABLE_MAGIC.to_le_bytes());
    w.write_all(&tbl).map_err(e2s("zst write"))?;
    w.flush().map_err(e2s("zst flush"))?;
    Ok(())
}

/// 形式 3（R2、12-11）の行の鍵: rowid = 塊 << 20 | チャンク番号
pub const BLK_CHUNK_BITS: u32 = 20;

/// 形式 3 の行を組む。(葉 id, チャンク, postings) を (葉 id, チャンク) の昇順に受け、塊（葉 id / B）が替わるたびに
/// (塊, チャンク) ごとの行を rowid の昇順に emit する。行の中身は 葉 id の昇順に [varint(葉 id − 塊 × B), varint(長さ), postings] の並び
pub struct BlkAcc {
    pub b: i64,
    cur: i64,
    rows: std::collections::BTreeMap<i64, Vec<u8>>,
    pub n_rows: u64,
    pub max_row: usize,
}
impl BlkAcc {
    pub fn new(b: i64) -> Self {
        BlkAcc { b: b.max(1), cur: -1, rows: std::collections::BTreeMap::new(), n_rows: 0, max_row: 0 }
    }
    pub fn add<F: FnMut(i64, &[u8]) -> Res<()>>(&mut self, gid: i64, cn: i64, blob: &[u8], emit: &mut F) -> Res<()> {
        if gid < 0 {
            return Err(format!("葉 id が負（{gid}）"));
        }
        if cn < 0 || cn >= (1i64 << BLK_CHUNK_BITS) {
            return Err(format!("チャンク番号 {cn} が形式 3 の上限（2^{BLK_CHUNK_BITS}）を超えた（--chunk-visits を大きく）"));
        }
        let blk = gid / self.b;
        if blk > (i64::MAX >> BLK_CHUNK_BITS) {
            return Err(format!("葉 id {gid} が大きすぎて形式 3 の鍵に入らない"));
        }
        if blk != self.cur {
            self.flush(emit)?;
            self.cur = blk;
        }
        let v = self.rows.entry(cn).or_default();
        crate::write_varint(v, (gid - blk * self.b) as u64);
        crate::write_varint(v, blob.len() as u64);
        v.extend_from_slice(blob);
        Ok(())
    }
    pub fn flush<F: FnMut(i64, &[u8]) -> Res<()>>(&mut self, emit: &mut F) -> Res<()> {
        for (cn, v) in std::mem::take(&mut self.rows) {
            self.n_rows += 1;
            self.max_row = self.max_row.max(v.len());
            emit((self.cur << BLK_CHUNK_BITS) | cn, &v)?;
        }
        Ok(())
    }
}

/// 形式 3 の塊の大きさ B（葉 id の数）を、1 行の中身の平均が target バイト前後になるように決める。
/// 1 行 =（塊, チャンク）。平均の中身 ≈ B × Σ_チャンク(postings のバイト + 葉ごとの見出し 3 バイト) /（チャンク数 × 葉 id の幅）
pub fn choose_blk(ids: &[i64], outs: &[SampleOut], target: usize) -> i64 {
    let span = (ids[ids.len() - 1] - ids[0] + 1).max(1) as f64;
    let mut nch = 0f64;
    let mut tot = 0f64;
    for so in outs {
        for ch in &so.chunks {
            nch += 1.0;
            tot += ch.bytes as f64 + 3.0 * ch.rows as f64;
        }
    }
    if nch == 0.0 || tot == 0.0 {
        return 1;
    }
    let b = (target as f64) * nch * span / tot;
    (b.round() as i64).clamp(1, 1 << 16)
}

/// run（1 チャンク分）の読み手
struct RunReader {
    r: BufReader<File>,
    left: u64, // このチャンクの残りの行数
    chunk_no: i64,
    cur_ord: u32,
    cur: Vec<u8>,
}
impl RunReader {
    fn next(&mut self) -> Res<bool> {
        if self.left == 0 {
            return Ok(false);
        }
        let mut h = [0u8; 8];
        self.r.read_exact(&mut h).map_err(e2s("run read"))?;
        self.cur_ord = u32::from_le_bytes([h[0], h[1], h[2], h[3]]);
        let n = u32::from_le_bytes([h[4], h[5], h[6], h[7]]) as usize;
        self.cur.resize(n, 0);
        self.r.read_exact(&mut self.cur).map_err(e2s("run read"))?;
        self.left -= 1;
        Ok(true)
    }
}

pub struct MergeStats {
    pub t_aln: f64,
    pub t_nr: f64,
    pub nr_rows: u64,
}

/// 全サンプルの run を併合して SQLite に書く（read_aln → read_chunk → node_reads の順。node_reads は (gfa_id, chunk_no) の順）
pub fn merge_into(
    conn: &Connection,
    cfg: &Cfg,
    outs: &[SampleOut],
    sample_nos: &[i64],
    base_aln_id: i64,
    base_chunk_no: i64,
    skip_node_reads: bool,
    log: &dyn Fn(&str),
) -> Res<(MergeStats, Vec<i64>, Vec<i64>)> {
    let ids = cfg.ids;
    let mut st = MergeStats { t_aln: 0.0, t_nr: 0.0, nr_rows: 0 };
    // サンプルの起点
    let mut sbase = Vec::with_capacity(outs.len());
    let mut cbase = Vec::with_capacity(outs.len());
    let (mut a, mut c) = (base_aln_id, base_chunk_no);
    for so in outs {
        sbase.push(a);
        cbase.push(c);
        a += so.n_reads;
        c += so.chunks.len() as i64;
    }
    // read_aln（aln_id の順）。ページで書くときは飛ばす（pages.rs）
    let t = Instant::now();
    if !skip_node_reads {
        let sql = if cfg.name_index {
            "INSERT INTO read_aln(aln_id,sample_no,voff,read_name) VALUES(?,?,?,?)"
        } else {
            "INSERT INTO read_aln(aln_id,sample_no,voff) VALUES(?,?,?)"
        };
        let mut ins = conn.prepare(sql).map_err(e2s("prepare read_aln"))?;
        for (k, so) in outs.iter().enumerate() {
            let mut r = BufReader::with_capacity(4 << 20, File::open(&so.aln_path).map_err(e2s("open aln"))?);
            let mut h = [0u8; 16];
            let mut nm: Vec<u8> = Vec::new();
            for _ in 0..so.n_aln_rows {
                r.read_exact(&mut h).map_err(e2s("aln read"))?;
                let la = i64::from_le_bytes(h[0..8].try_into().unwrap());
                let v = i64::from_le_bytes(h[8..16].try_into().unwrap());
                let aid = sbase[k] + la;
                ins.raw_bind_parameter(1, aid).map_err(e2s("bind"))?;
                ins.raw_bind_parameter(2, sample_nos[k]).map_err(e2s("bind"))?;
                ins.raw_bind_parameter(3, v).map_err(e2s("bind"))?;
                if cfg.name_index {
                    let mut l4 = [0u8; 4];
                    r.read_exact(&mut l4).map_err(e2s("aln read"))?;
                    nm.resize(u32::from_le_bytes(l4) as usize, 0);
                    r.read_exact(&mut nm).map_err(e2s("aln read"))?;
                    // lib.rs と同じく TEXT として束縛する
                    let s = std::str::from_utf8(&nm).unwrap_or("");
                    ins.raw_bind_parameter(4, s).map_err(e2s("bind"))?;
                }
                ins.raw_execute().map_err(e2s("insert read_aln"))?;
            }
            let _ = std::fs::remove_file(&so.aln_path);
        }
    }
    st.t_aln = t.elapsed().as_secs_f64();
    log(&format!("  read_aln {:.1} s", st.t_aln));
    // read_chunk・read_src.n_reads
    {
        let mut ins = conn
            .prepare("INSERT INTO read_chunk(chunk_no,sample_no,base_aln_id,n_aln,n_visits) VALUES(?,?,?,?,?)")
            .map_err(e2s("prepare read_chunk"))?;
        for (k, so) in outs.iter().enumerate() {
            for (j, ch) in so.chunks.iter().enumerate() {
                ins.execute(params![cbase[k] + j as i64, sample_nos[k], sbase[k] + ch.local_base, ch.n_aln, ch.n_visits])
                    .map_err(e2s("insert read_chunk"))?;
            }
            conn.execute("UPDATE read_src SET n_reads=?1 WHERE sample_no=?2", params![so.n_reads, sample_nos[k]])
                .map_err(e2s("update read_src"))?;
        }
    }
    // node_reads: SQLite の INSERT で（ページを直接書くときは呼び側が merge_runs を使い、ここは飛ばす）
    if !skip_node_reads {
        let t = Instant::now();
        if cfg.nr_blk > 0 {
            // 形式 3（追記のとき）: 新しいチャンクの (塊, チャンク) の行を足す（既存の行は書き換えない）
            let mut ins = conn.prepare("INSERT INTO node_reads_blk(k, data) VALUES(?,?)").map_err(e2s("prepare node_reads_blk"))?;
            let mut acc = BlkAcc::new(cfg.nr_blk);
            let mut emit = |k: i64, d: &[u8]| -> Res<()> {
                ins.raw_bind_parameter(1, k).map_err(e2s("bind"))?;
                ins.raw_bind_parameter(2, d).map_err(e2s("bind"))?;
                ins.raw_execute().map_err(e2s("insert node_reads_blk"))?;
                Ok(())
            };
            merge_runs(outs, &cbase, |o, cn, blob| acc.add(ids[o as usize], cn, blob, &mut emit), log)?;
            acc.flush(&mut emit)?;
            st.nr_rows = acc.n_rows;
        } else {
        let mut ins = conn
            .prepare("INSERT INTO node_reads(gfa_id,chunk_no,postings) VALUES(?,?,?)")
            .map_err(e2s("prepare node_reads"))?;
        let n = merge_runs(outs, &cbase, |o, cn, blob| {
            ins.raw_bind_parameter(1, ids[o as usize]).map_err(e2s("bind"))?;
            ins.raw_bind_parameter(2, cn).map_err(e2s("bind"))?;
            ins.raw_bind_parameter(3, blob).map_err(e2s("bind"))?;
            ins.raw_execute().map_err(e2s("insert node_reads"))?;
            Ok(())
        }, log)?;
        st.nr_rows = n;
        }
        st.t_nr = t.elapsed().as_secs_f64();
        log(&format!("  node_reads {} 行 {:.1} s", st.nr_rows, st.t_nr));
    }
    Ok((st, sbase, cbase))
}

/// 全サンプルの run を k-way で併合し、(葉序数, チャンク番号) の昇順に f を呼ぶ。済んだ run は消す
pub fn merge_runs<F: FnMut(u32, i64, &[u8]) -> Res<()>>(outs: &[SampleOut], cbase: &[i64], mut f: F, log: &dyn Fn(&str)) -> Res<u64> {
    let t = Instant::now();
    let mut rs: Vec<RunReader> = Vec::new();
    for (k, so) in outs.iter().enumerate() {
        for (j, ch) in so.chunks.iter().enumerate() {
            let mut fh = File::open(&so.run_path).map_err(e2s("open run"))?;
            use std::io::Seek;
            fh.seek(std::io::SeekFrom::Start(so.run_offs[j])).map_err(e2s("seek run"))?;
            rs.push(RunReader { r: BufReader::with_capacity(1 << 20, fh), left: ch.rows, chunk_no: cbase[k] + j as i64, cur_ord: 0, cur: Vec::new() });
        }
    }
    let mut heap: BinaryHeap<Reverse<(u32, i64, usize)>> = BinaryHeap::new();
    for (i, r) in rs.iter_mut().enumerate() {
        if r.next()? {
            heap.push(Reverse((r.cur_ord, r.chunk_no, i)));
        }
    }
    let mut n: u64 = 0;
    while let Some(Reverse((o, cn, i))) = heap.pop() {
        f(o, cn, &rs[i].cur)?;
        n += 1;
        if n % 100_000_000 == 0 {
            log(&format!("  node_reads {n} 行 ({:.1} s)", t.elapsed().as_secs_f64()));
        }
        if rs[i].next()? {
            heap.push(Reverse((rs[i].cur_ord, rs[i].chunk_no, i)));
        }
    }
    drop(rs);
    for so in outs {
        let _ = std::fs::remove_file(&so.run_path);
    }
    Ok(n)
}

/// node_reads（表）と idx_node_reads（索引）のページを直接書く（btree.rs）。表のページを先に全部、索引のページは後に続けて置く
/// （詰め直した形と同じく、それぞれのページが続く）。3 本のスレッドで流す: run の併合 → 表のページ（DB の末尾へ）→ 索引の葉（一時ファイル）。
/// 表が済んだら索引の葉を DB の末尾へ写し、上の段を組む
pub fn write_node_reads_pages(db_path: &str, root_tbl: u32, root_idx: u32, cfg: &Cfg, outs: &[SampleOut], cbase: &[i64],
                              log: &dyn Fn(&str)) -> Res<(u64, f64, f64)> {
    use crate::btree::{record, Col, IndexBuilder, PageFile, TableBuilder, TempPages};
    let ids = cfg.ids;
    let t = Instant::now();
    let mut pf = PageFile::open(db_path)?;
    let (fmt4, psz, usable) = (pf.fmt4, pf.psz, pf.usable);
    let ipath = format!("{}/idx_leaves.bin", cfg.run_dir);
    type Batch = (Vec<u8>, Vec<(u32, i64, u32, u32)>);
    let (rtx, rrx) = sync_channel::<Batch>(4);
    let (ktx, krx) = sync_channel::<Vec<i64>>(8);
    let res = std::thread::scope(|s| -> Res<(u64, f64)> {
        // 索引の葉（一時ファイルへ）
        let ih = s.spawn(move || -> Res<(TempPages, crate::btree::IndexTail)> {
            let mut tp = TempPages::create(&ipath)?;
            let mut ib = IndexBuilder::with_geometry(psz, usable, root_idx);
            let mut rec: Vec<u8> = Vec::with_capacity(64);
            let mut rowid: i64 = 0;
            for b in krx {
                for k in b.chunks_exact(2) {
                    rowid += 1;
                    rec.clear();
                    record(&mut rec, &[Col::Int(k[0]), Col::Int(k[1]), Col::Int(rowid)], fmt4);
                    ib.add(&mut tp, &rec)?;
                }
            }
            let tail = ib.finish_leaves(&mut tp)?;
            Ok((tp, tail))
        });
        // run の併合（行をまとめて送る）
        let mh = s.spawn(move || -> Res<u64> {
            let mlog = |m: &str| eprintln!("[reads_core merge] {m}");
            let mut buf: Vec<u8> = Vec::with_capacity(9 << 20);
            let mut idx: Vec<(u32, i64, u32, u32)> = Vec::with_capacity(1 << 16);
            let n = merge_runs(outs, cbase, |o, cn, blob| {
                idx.push((o, cn, buf.len() as u32, blob.len() as u32));
                buf.extend_from_slice(blob);
                if buf.len() >= (8 << 20) || idx.len() >= (1 << 16) {
                    let b = (std::mem::replace(&mut buf, Vec::with_capacity(9 << 20)), std::mem::replace(&mut idx, Vec::with_capacity(1 << 16)));
                    rtx.send(b).map_err(|_| "表のスレッドが止まった".to_string())?;
                }
                Ok(())
            }, &mlog)?;
            if !idx.is_empty() {
                rtx.send((buf, idx)).map_err(|_| "表のスレッドが止まった".to_string())?;
            }
            Ok(n)
        });
        // 表（このスレッド）
        let mut tb = TableBuilder::new(&pf, root_tbl);
        let mut rec: Vec<u8> = Vec::with_capacity(1 << 16);
        let mut rowid: i64 = 0;
        let mut err: Option<String> = None;
        for (buf, idx) in rrx.iter() {
            let mut keys: Vec<i64> = Vec::with_capacity(idx.len() * 2);
            for &(o, cn, off, len) in &idx {
                rowid += 1;
                let gid = ids[o as usize];
                rec.clear();
                record(&mut rec, &[Col::Int(gid), Col::Int(cn), Col::Blob(&buf[off as usize..(off + len) as usize])], fmt4);
                if let Err(e) = tb.add(&mut pf, rowid, &rec) {
                    err = Some(e);
                    break;
                }
                keys.push(gid);
                keys.push(cn);
            }
            if err.is_some() {
                break;
            }
            if ktx.send(keys).is_err() {
                err = Some("索引のスレッドが止まった".into());
                break;
            }
        }
        drop(rrx);
        drop(ktx);
        let n = mh.join().map_err(|_| "merge panicked".to_string())??;
        let (tp, tail) = ih.join().map_err(|_| "index panicked".to_string())??;
        if let Some(e) = err {
            return Err(e);
        }
        if n != rowid as u64 {
            return Err(format!("併合した行 {n} と書いた行 {rowid} が合わない"));
        }
        tb.finish(&mut pf)?;
        let t_tbl = t.elapsed().as_secs_f64();
        log(&format!("  node_reads {n} 行をページで {t_tbl:.1} s（{} ページ。索引の葉は並行して一時ファイルへ {} 枚）", pf.pages_added, tp.n));
        let map = tp.copy_into(&mut pf)?;
        tail.build(&mut pf, Some(&map))?;
        Ok((n, t_tbl))
    });
    let (n, t_tbl) = res?;
    pf.finish()?;
    let t_idx = t.elapsed().as_secs_f64() - t_tbl;
    log(&format!("  idx_node_reads（写して上の段）{t_idx:.1} s"));
    Ok((n, t_tbl, t_idx))
}

/// 共有の集計を作る（追記なら既存の leaf_cov・edge_reads を読み戻す）
pub fn make_shared(conn: &Connection, cfg: &Cfg, append: bool) -> Res<Shared> {
    let lmap = LeafMap::new(cfg.ids);
    let n_leaf = cfg.ids.len();
    let ne = cfg.csr_tgt.map(|t| t.len()).unwrap_or(0);
    let sh = Shared {
        cov: (0..n_leaf).map(|_| AtomicI64::new(0)).collect(),
        ecnt: (0..ne).map(|_| AtomicU32::new(0)).collect(),
        extras: Mutex::new(FxHashMap::default()),
    };
    if !append {
        return Ok(sh);
    }
    let has = |t: &str| -> Res<bool> {
        conn.query_row("SELECT count(*) FROM sqlite_master WHERE type='table' AND name=?1", [t], |r| r.get::<_, i64>(0))
            .map(|n| n > 0)
            .map_err(e2s("sqlite_master"))
    };
    if has("leaf_cov")? {
        let mut st = conn.prepare("SELECT gfa_id, cov_bases FROM leaf_cov").map_err(e2s("leaf_cov"))?;
        let mut rows = st.query([]).map_err(e2s("leaf_cov"))?;
        while let Some(r) = rows.next().map_err(e2s("leaf_cov"))? {
            let gid: i64 = r.get(0).map_err(e2s("leaf_cov"))?;
            let cb: i64 = r.get::<_, Option<i64>>(1).map_err(e2s("leaf_cov"))?.unwrap_or(0);
            let o = lmap.ord_of(gid);
            if o >= 0 {
                sh.cov[o as usize].store(cb, Relaxed);
            }
        }
    } else if has("read_cov")? {
        let mut st = conn.prepare("SELECT node_name, cov_bases FROM read_cov").map_err(e2s("read_cov"))?;
        let mut rows = st.query([]).map_err(e2s("read_cov"))?;
        while let Some(r) = rows.next().map_err(e2s("read_cov"))? {
            let name: String = r.get(0).map_err(e2s("read_cov"))?;
            let cb: i64 = r.get::<_, Option<i64>>(1).map_err(e2s("read_cov"))?.unwrap_or(0);
            if let Some(gid) = crate::leaf_name_id(&name) {
                let o = lmap.ord_of(gid);
                if o >= 0 {
                    sh.cov[o as usize].store(cb, Relaxed);
                }
            }
        }
    }
    let mut put = |a: i64, b: i64, sup: i64| {
        let (oa, ob) = (lmap.ord_of(a), lmap.ord_of(b));
        if oa < 0 || ob < 0 {
            return;
        }
        // lib.rs は (序数 a, 序数 b) をそのまま鍵にしていた（a < b の行なので lo < hi）
        let (lo, hi) = (oa as u32, ob as u32);
        if let (Some(off), Some(tgt)) = (cfg.csr_off, cfg.csr_tgt) {
            if lo < hi {
                let (s0, e0) = (off[lo as usize] as usize, off[lo as usize + 1] as usize);
                if let Ok(k) = tgt[s0..e0].binary_search(&hi) {
                    sh.ecnt[s0 + k].store(sup.clamp(0, u32::MAX as i64) as u32, Relaxed);
                    return;
                }
            }
        }
        sh.extras.lock().unwrap().insert(((lo as u64) << 32) | hi as u64, sup.clamp(0, u32::MAX as i64) as u32);
    };
    if has("edge_reads")? {
        let mut st = conn.prepare("SELECT a, b, support FROM edge_reads").map_err(e2s("edge_reads"))?;
        let mut rows = st.query([]).map_err(e2s("edge_reads"))?;
        while let Some(r) = rows.next().map_err(e2s("edge_reads"))? {
            let a: i64 = r.get(0).map_err(e2s("edge_reads"))?;
            let b: i64 = r.get(1).map_err(e2s("edge_reads"))?;
            let sup: i64 = r.get::<_, Option<i64>>(2).map_err(e2s("edge_reads"))?.unwrap_or(0);
            put(a, b, sup);
        }
    } else if has("edge_read_support")? {
        let mut st = conn.prepare("SELECT source, target, support FROM edge_read_support").map_err(e2s("ers"))?;
        let mut rows = st.query([]).map_err(e2s("ers"))?;
        while let Some(r) = rows.next().map_err(e2s("ers"))? {
            let s: String = r.get(0).map_err(e2s("ers"))?;
            let t: String = r.get(1).map_err(e2s("ers"))?;
            let sup: i64 = r.get::<_, Option<i64>>(2).map_err(e2s("ers"))?.unwrap_or(0);
            if let (Some(a), Some(b)) = (crate::leaf_name_id(&s), crate::leaf_name_id(&t)) {
                if a < b {
                    put(a, b, sup);
                }
            }
        }
    }
    Ok(sh)
}

/// edge_reads（a<b の葉 id の順）と leaf_cov を作り直す。(max_depth, depth_p99) を返す
pub fn write_aux(conn: &mut Connection, cfg: &Cfg, sh: &Shared, no_cov: bool, recreate: bool) -> Res<(f64, f64)> {
    let ids = cfg.ids;
    // 追記のときは lib.rs と同じく作り直す（新規のときは呼び側が先に空の表を作ってある）
    if recreate {
        conn.execute_batch(
            "DROP TABLE IF EXISTS edge_read_support; DROP TABLE IF EXISTS edge_reads;
             CREATE TABLE edge_reads(a INTEGER, b INTEGER, support INTEGER, PRIMARY KEY(a, b)) WITHOUT ROWID;",
        )
        .map_err(e2s("edge_reads"))?;
    }
    {
        // CSR の順（lo, hi の昇順＝id の昇順）に extras を差し込む
        let mut ex: Vec<(u32, u32, u32)> = sh
            .extras
            .lock()
            .unwrap()
            .iter()
            .map(|(&k, &c)| ((k >> 32) as u32, (k & 0xffff_ffff) as u32, c))
            .collect();
        ex.sort_unstable();
        let tx = conn.transaction().map_err(e2s("tx"))?;
        {
            let mut ins = tx.prepare("INSERT INTO edge_reads(a,b,support) VALUES(?,?,?)").map_err(e2s("prepare edge_reads"))?;
            let mut put = |lo: u32, hi: u32, c: u32| -> Res<()> {
                // lib.rs は (ids[a], ids[b]) で並べ替えていた。序数の順 == id の順
                ins.execute(params![ids[lo as usize], ids[hi as usize], c as i64]).map_err(e2s("insert edge_reads"))?;
                Ok(())
            };
            let mut xi = 0usize;
            if let (Some(off), Some(tgt)) = (cfg.csr_off, cfg.csr_tgt) {
                for lo in 0..ids.len() {
                    let (s0, e0) = (off[lo] as usize, off[lo + 1] as usize);
                    for e in s0..e0 {
                        let c = sh.ecnt[e].load(Relaxed);
                        if c == 0 {
                            continue;
                        }
                        let hi = tgt[e];
                        while xi < ex.len() && (ex[xi].0, ex[xi].1) < (lo as u32, hi) {
                            put(ex[xi].0, ex[xi].1, ex[xi].2)?;
                            xi += 1;
                        }
                        put(lo as u32, hi, c)?;
                    }
                }
            }
            while xi < ex.len() {
                put(ex[xi].0, ex[xi].1, ex[xi].2)?;
                xi += 1;
            }
        }
        tx.commit().map_err(e2s("commit"))?;
    }
    let mut max_depth: f64 = 0.0;
    let mut depth_p99: f64 = 0.0;
    if !no_cov {
        if recreate {
            conn.execute_batch(
                "DROP TABLE IF EXISTS read_cov; DROP TABLE IF EXISTS leaf_cov;
                 CREATE TABLE leaf_cov(gfa_id INTEGER PRIMARY KEY, depth REAL, cov_bases INTEGER);",
            )
            .map_err(e2s("leaf_cov"))?;
        }
        let mut pos: Vec<f64> = Vec::new();
        let tx = conn.transaction().map_err(e2s("tx"))?;
        {
            let mut ins = tx.prepare("INSERT INTO leaf_cov(gfa_id,depth,cov_bases) VALUES(?,?,?)").map_err(e2s("prepare leaf_cov"))?;
            for o in 0..ids.len() {
                let sz = cfg.sizes[o];
                let cb = sh.cov[o].load(Relaxed);
                if sz > 0 && cb > 0 {
                    let d = cb as f64 / (sz as f64);
                    if d > max_depth {
                        max_depth = d;
                    }
                    if d > 0.0 {
                        ins.execute(params![ids[o], d, cb]).map_err(e2s("insert leaf_cov"))?;
                        pos.push(d);
                    }
                }
            }
        }
        tx.commit().map_err(e2s("commit"))?;
        if !pos.is_empty() {
            pos.sort_by(|a, b| a.partial_cmp(b).unwrap());
            let k = ((0.99_f64 * pos.len() as f64) as usize).saturating_sub(1);
            depth_p99 = pos[k.min(pos.len() - 1)];
        }
    }
    Ok((max_depth, depth_p99))
}

/// 詰め直し（reads_compact.py）の速い経路: 元の node_reads を rowid の順に 1 回見て「(gfa_id, chunk_no) の昇順の連なり（run）」に分け、
/// run ごとの順読みを k-way で併合して、新しいファイルの node_reads・idx_node_reads をページで直接書く。
/// 以前は INSERT … SELECT … ORDER BY（索引で引く＝チャンクの数だけ離れた所を読む）＋CREATE INDEX（全行の並べ替え）だった。
/// 新しいファイルには他の表を入れ、空の node_reads と idx_node_reads を作っておく（根のページ root_tbl・root_idx）。
/// 返り値 (行数, run の数, 表の秒, 索引の秒)
pub fn compact_node_reads(src: &str, dst: &str, root_tbl: u32, root_idx: u32, run_dir: &str, max_runs: usize,
                          log: &dyn Fn(&str)) -> Res<(u64, usize, f64, f64)> {
    use crate::btree::{record, Col, IndexBuilder, PageFile, TableBuilder};
    let t = Instant::now();
    let conn = Connection::open_with_flags(src, rusqlite::OpenFlags::SQLITE_OPEN_READ_ONLY | rusqlite::OpenFlags::SQLITE_OPEN_URI)
        .map_err(e2s("open src"))?;
    conn.execute_batch("PRAGMA cache_size=-200000;").map_err(e2s("pragma"))?;
    // 1. run に分ける（gfa_id・chunk_no だけを読む。postings はページ内の後ろの列なので、あふれページは読まない）
    let mut runs: Vec<(i64, i64)> = Vec::new();
    {
        let mut st = conn.prepare("SELECT rowid, gfa_id, chunk_no FROM node_reads ORDER BY rowid").map_err(e2s("scan"))?;
        let mut rows = st.query([]).map_err(e2s("scan"))?;
        let mut prev: Option<(i64, i64)> = None;
        let (mut lo, mut last) = (0i64, 0i64);
        while let Some(r) = rows.next().map_err(e2s("scan"))? {
            let rid: i64 = r.get(0).map_err(e2s("scan"))?;
            let g: i64 = r.get(1).map_err(e2s("scan"))?;
            let c: i64 = r.get(2).map_err(e2s("scan"))?;
            match prev {
                None => lo = rid,
                Some(p) => {
                    if (g, c) <= p {
                        runs.push((lo, last));
                        lo = rid;
                        if runs.len() > max_runs {
                            return Err(format!("run が多すぎる（> {max_runs}）"));
                        }
                    }
                }
            }
            prev = Some((g, c));
            last = rid;
        }
        if prev.is_some() {
            runs.push((lo, last));
        }
    }
    log(&format!("  node_reads の run {} 本（{:.1} s）", runs.len(), t.elapsed().as_secs_f64()));
    // 2. 併合してページで書く
    let t = Instant::now();
    let mut pf = PageFile::open(dst)?;
    let fmt4 = pf.fmt4;
    let kpath = format!("{run_dir}/idx_keys.bin");
    let mut kw = BufWriter::with_capacity(8 << 20, File::create(&kpath).map_err(e2s("create keys"))?);
    let mut tb = TableBuilder::new(&pf, root_tbl);
    let mut rec: Vec<u8> = Vec::with_capacity(1 << 16);
    let mut n: u64 = 0;
    {
        let mut stmts: Vec<rusqlite::Statement> = Vec::with_capacity(runs.len());
        for _ in &runs {
            stmts.push(conn.prepare("SELECT gfa_id, chunk_no, postings FROM node_reads WHERE rowid BETWEEN ?1 AND ?2 ORDER BY rowid").map_err(e2s("prepare run"))?);
        }
        let mut cur: Vec<rusqlite::Rows> = Vec::with_capacity(runs.len());
        for (s, &(a, b)) in stmts.iter_mut().zip(&runs) {
            cur.push(s.query(params![a, b]).map_err(e2s("query run"))?);
        }
        let mut heads: Vec<Option<(i64, i64, Vec<u8>)>> = Vec::with_capacity(runs.len());
        let mut heap: BinaryHeap<Reverse<(i64, i64, usize)>> = BinaryHeap::new();
        for (i, r) in cur.iter_mut().enumerate() {
            let h = match r.next().map_err(e2s("run read"))? {
                Some(row) => Some((row.get::<_, i64>(0).map_err(e2s("g"))?, row.get::<_, i64>(1).map_err(e2s("c"))?, row.get::<_, Vec<u8>>(2).map_err(e2s("p"))?)),
                None => None,
            };
            if let Some((g, c, _)) = &h {
                heap.push(Reverse((*g, *c, i)));
            }
            heads.push(h);
        }
        while let Some(Reverse((g, c, i))) = heap.pop() {
            let (_, _, blob) = heads[i].take().unwrap();
            n += 1;
            rec.clear();
            record(&mut rec, &[Col::Int(g), Col::Int(c), Col::Blob(&blob)], fmt4);
            tb.add(&mut pf, n as i64, &rec)?;
            kw.write_all(&g.to_le_bytes()).map_err(e2s("keys"))?;
            kw.write_all(&c.to_le_bytes()).map_err(e2s("keys"))?;
            if n % 100_000_000 == 0 {
                log(&format!("  node_reads {n} 行 ({:.1} s)", t.elapsed().as_secs_f64()));
            }
            if let Some(row) = cur[i].next().map_err(e2s("run read"))? {
                let ng: i64 = row.get(0).map_err(e2s("g"))?;
                let nc: i64 = row.get(1).map_err(e2s("c"))?;
                heads[i] = Some((ng, nc, row.get::<_, Vec<u8>>(2).map_err(e2s("p"))?));
                heap.push(Reverse((ng, nc, i)));
            }
        }
    }
    tb.finish(&mut pf)?;
    kw.flush().map_err(e2s("keys"))?;
    drop(kw);
    let t_tbl = t.elapsed().as_secs_f64();
    log(&format!("  node_reads {n} 行をページで {t_tbl:.1} s"));
    let t = Instant::now();
    let mut ib = IndexBuilder::new(&pf, root_idx);
    let mut kr = BufReader::with_capacity(8 << 20, File::open(&kpath).map_err(e2s("open keys"))?);
    let mut h = [0u8; 16];
    for r in 1..=n as i64 {
        kr.read_exact(&mut h).map_err(e2s("keys read"))?;
        let g = i64::from_le_bytes(h[0..8].try_into().unwrap());
        let c = i64::from_le_bytes(h[8..16].try_into().unwrap());
        rec.clear();
        record(&mut rec, &[Col::Int(g), Col::Int(c), Col::Int(r)], fmt4);
        ib.add(&mut pf, &rec)?;
    }
    ib.finish(&mut pf)?;
    let _ = std::fs::remove_file(&kpath);
    pf.finish()?;
    let t_idx = t.elapsed().as_secs_f64();
    log(&format!("  idx_node_reads をページで {t_idx:.1} s"));
    Ok((n, runs.len(), t_tbl, t_idx))
}
