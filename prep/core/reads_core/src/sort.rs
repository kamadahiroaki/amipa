// sort.rs — リード実体の行を Linear の横軸の位置の順に並べ替える（R1、reads-format3 2026-12-11）。
//
// 1 サンプルの GAF の行を「リードの位置の鍵」で外部ソートしてから、いつもの解析（par.rs の解析ループ）に渡す。
// 解析ループは届いた順に aln_id を振り、実体（<sample>.gaf.zst）に詰めるので、aln_id も実体の行もこの順になる。
//
// 鍵（小さいほど前。同じ鍵は入力の順＝安定）:
//   0                     … ヘッダ行（@）と列の足りない行（整列でない。入力の順のまま先頭に置く）
//   1 + x                 … 経路の葉の位置の最小値 x（葉ごとの位置 sort_key[o]：錨はその座標、錨でない葉は x_fill。無ければ -1）
//   2^40 + 最小の葉序数   … 位置を持つ葉を 1 つも通らない整列（座標の無い成分）。葉の id の順に末尾へ
//   u64::MAX - 1          … 葉を 1 つも通らない整列（経路が DB の葉と合わない）
// sort_key が無い（.trav が無い DB）ときは 1 + 最小の葉序数（グラフの id の順。MC のグラフではほぼ参照の順）。
//
// 外部ソート: 行（タグを落とした後）と鍵をメモリに貯め、run_bytes に達したら鍵で並べて一時ファイル（zstd-1 の流れ）に書く。
// 入力が尽きたら run を k-way で併合して流す。run が 1 本で済むとき（メモリに収まるとき）はファイルを書かない。
// 同じ鍵は run の番号（＝入力の順）で並べるので、全体として入力の順に安定。
// メモリ: run_bytes（行のバイト＋1 行 36 バイトの見出しと並べ替えの作業域を含めて数える）＋併合時は run ごとに数 MB。

use crate::LeafMap;
use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Write};
use std::sync::mpsc::{Receiver, SyncSender};
use std::time::Instant;

type Res<T> = Result<T, String>;
fn e2s<E: std::fmt::Display>(ctx: &'static str) -> impl Fn(E) -> String {
    move |e| format!("{ctx}: {e}")
}

pub const KEY_NOPOS: u64 = 1 << 40;
pub const KEY_NOLEAF: u64 = u64::MAX - 1;
const IN_MEM_MAX: usize = 256 << 20;

pub struct SortCfg<'a> {
    pub ids: &'a [i64],
    pub key: Option<&'a [i64]>, // 葉序数 → 位置（-1 = 無し）。None なら葉序数で
    pub drop2: &'a [[u8; 2]],
    pub run_bytes: usize,
    pub run_prefix: String, // 一時ファイルの頭（<run_dir>/s<si>）
}

#[derive(Default, Clone, Debug)]
pub struct SortStats {
    pub lines: u64,
    pub runs: usize,
    pub spill_bytes: u64, // run に書いた（圧縮後の）バイト
    pub t_pass1: f64,
    pub t_merge: f64,
    pub max_mem: usize,
}

/// 1 行（末尾の \n を除いた l）の鍵。列が 12 未満なら 0
pub fn line_key(l: &[u8], lmap: &LeafMap, key: Option<&[i64]>) -> u64 {
    // 6 列目（添字 5）を探す
    let mut col = 0usize;
    let mut s0 = 0usize;
    let mut ncols = 1usize;
    let mut path: &[u8] = &[];
    for (i, &c) in l.iter().enumerate() {
        if c == b'\t' {
            if col == 5 {
                path = &l[s0..i];
            }
            col += 1;
            ncols += 1;
            s0 = i + 1;
        }
    }
    if col == 5 {
        path = &l[s0..];
    }
    if ncols < 12 {
        return 0;
    }
    let mut minx: i64 = i64::MAX;
    let mut mino: i64 = i64::MAX;
    let pb = path;
    let mut i = 0usize;
    while i < pb.len() {
        let c = pb[i];
        if c == b'<' || c == b'>' {
            let mut j = i + 1;
            let mut gid: i64 = 0;
            let mut any = false;
            while j < pb.len() && pb[j].is_ascii_digit() {
                gid = gid.wrapping_mul(10).wrapping_add((pb[j] - b'0') as i64);
                any = true;
                j += 1;
            }
            if !any {
                i += 1;
                continue;
            }
            let o = lmap.ord_of(gid);
            if o >= 0 {
                if o < mino {
                    mino = o;
                }
                if let Some(k) = key {
                    let v = k[o as usize];
                    if v >= 0 && v < minx {
                        minx = v;
                    }
                }
            }
            i = j;
        } else {
            i += 1;
        }
    }
    match key {
        Some(_) => {
            if minx != i64::MAX {
                1 + minx as u64
            } else if mino != i64::MAX {
                KEY_NOPOS + mino as u64
            } else {
                KEY_NOLEAF
            }
        }
        None => {
            if mino != i64::MAX {
                1 + mino as u64
            } else {
                KEY_NOLEAF
            }
        }
    }
}

/// 保存する行（タグを落とし、末尾に \n）を out に足す。解析ループ（par.rs）と同じ規則
fn put_line(out: &mut Vec<u8>, l: &[u8], drop2: &[[u8; 2]]) {
    if l.first() == Some(&b'@') || drop2.is_empty() {
        out.extend_from_slice(l);
        out.push(b'\n');
        return;
    }
    let ntab = memchr::memchr_iter(b'\t', l).count();
    if ntab + 1 <= 12 {
        out.extend_from_slice(l);
        out.push(b'\n');
        return;
    }
    let mut first = true;
    for (j, f) in l.split(|&c| c == b'\t').enumerate() {
        if j >= 12 && f.len() >= 3 && f[2] == b':' && drop2.contains(&[f[0], f[1]]) {
            continue;
        }
        if !first {
            out.push(b'\t');
        }
        out.extend_from_slice(f);
        first = false;
    }
    out.push(b'\n');
}

struct RunIn {
    r: BufReader<zstd::stream::read::Decoder<'static, BufReader<File>>>,
    key: u64,
    cur: Vec<u8>,
}
impl RunIn {
    fn next(&mut self) -> Res<bool> {
        let mut h = [0u8; 12];
        let mut got = 0usize;
        while got < 12 {
            let n = self.r.read(&mut h[got..]).map_err(e2s("sort run read"))?;
            if n == 0 {
                if got == 0 {
                    return Ok(false);
                }
                return Err("sort run が途中で切れた".into());
            }
            got += n;
        }
        self.key = u64::from_le_bytes(h[0..8].try_into().unwrap());
        let n = u32::from_le_bytes(h[8..12].try_into().unwrap()) as usize;
        self.cur.resize(n, 0);
        self.r.read_exact(&mut self.cur).map_err(e2s("sort run read"))?;
        Ok(true)
    }
}

/// 生の行のブロック（行の切れ目で切ったもの）を受けて、鍵の順に並べた行のブロックを btx へ流す
pub fn sort_feed(cfg: &SortCfg, rrx: Receiver<Vec<u8>>, btx: &SyncSender<Vec<u8>>) -> Res<SortStats> {
    let t0 = Instant::now();
    let lmap = LeafMap::new(cfg.ids);
    let mut st = SortStats::default();
    let mut buf: Vec<u8> = Vec::new();
    let mut ents: Vec<(u64, u64, u32)> = Vec::new(); // (鍵, buf の位置, 長さ)
    let mut runs: Vec<String> = Vec::new();
    const ENT: usize = 36; // 1 行の見出し 24 B ＋並べ替えの作業域（stable sort は半分の大きさの作業域）
    let budget = cfg.run_bytes.max(1 << 16);

    let spill = |buf: &mut Vec<u8>, ents: &mut Vec<(u64, u64, u32)>, runs: &mut Vec<String>, st: &mut SortStats| -> Res<()> {
        ents.sort_by_key(|e| e.0); // 安定（同じ鍵は入力の順）
        let p = format!("{}.sort{}.zst", cfg.run_prefix, runs.len());
        let f = File::create(&p).map_err(e2s("create sort run"))?;
        let mut enc = zstd::stream::write::Encoder::new(BufWriter::with_capacity(4 << 20, f), 1).map_err(e2s("zstd"))?;
        for &(k, off, len) in ents.iter() {
            enc.write_all(&k.to_le_bytes()).map_err(e2s("sort run write"))?;
            enc.write_all(&len.to_le_bytes()).map_err(e2s("sort run write"))?;
            enc.write_all(&buf[off as usize..off as usize + len as usize]).map_err(e2s("sort run write"))?;
        }
        let mut w = enc.finish().map_err(e2s("zstd finish"))?;
        w.flush().map_err(e2s("sort run flush"))?;
        drop(w);
        st.spill_bytes += std::fs::metadata(&p).map(|m| m.len()).unwrap_or(0);
        runs.push(p);
        buf.clear();
        ents.clear();
        Ok(())
    };

    for block in rrx {
        let mut p = 0usize;
        while p < block.len() {
            let e = match memchr::memchr(b'\n', &block[p..]) {
                Some(k) => p + k + 1,
                None => block.len(),
            };
            let line = &block[p..e];
            p = e;
            if line.is_empty() || line[0] == b'\n' {
                continue;
            }
            let l: &[u8] = if *line.last().unwrap() == b'\n' { &line[..line.len() - 1] } else { line };
            let k = if l[0] == b'@' { 0 } else { line_key(l, &lmap, cfg.key) };
            let off = buf.len();
            put_line(&mut buf, l, cfg.drop2);
            let len = buf.len() - off;
            if len > u32::MAX as usize {
                return Err("1 行が 4 GiB を超えた".into());
            }
            ents.push((k, off as u64, len as u32));
            st.lines += 1;
            let mem = buf.len() + ents.len() * ENT;
            if mem > st.max_mem {
                st.max_mem = mem;
            }
            if mem >= budget {
                spill(&mut buf, &mut ents, &mut runs, &mut st)?;
            }
        }
    }
    st.t_pass1 = t0.elapsed().as_secs_f64();
    let t1 = Instant::now();
    let mut out: Vec<u8> = Vec::with_capacity(9 << 20);
    macro_rules! emit {
        ($bytes:expr) => {{
            out.extend_from_slice($bytes);
            if out.len() >= (8 << 20) {
                let b = std::mem::replace(&mut out, Vec::with_capacity(9 << 20));
                if btx.send(b).is_err() {
                    return Err("解析のスレッドが止まった".into());
                }
            }
        }};
    }
    // メモリに収まり、しかも小さいときだけファイルを書かない（大きいまま持つと、解析の postings と同時にメモリに載る）
    if runs.is_empty() && buf.len() + ents.len() * ENT <= IN_MEM_MAX {
        // メモリに収まった: そのまま並べて流す
        ents.sort_by_key(|e| e.0);
        for &(_, off, len) in ents.iter() {
            emit!(&buf[off as usize..off as usize + len as usize]);
        }
        st.runs = 0;
    } else {
        if !ents.is_empty() {
            spill(&mut buf, &mut ents, &mut runs, &mut st)?;
        }
        drop(buf);
        drop(ents);
        st.runs = runs.len();
        let mut rs: Vec<RunIn> = Vec::with_capacity(runs.len());
        for p in &runs {
            let f = File::open(p).map_err(e2s("open sort run"))?;
            let d = zstd::stream::read::Decoder::with_buffer(BufReader::with_capacity(1 << 20, f)).map_err(e2s("zstd"))?;
            rs.push(RunIn { r: BufReader::with_capacity(1 << 20, d), key: 0, cur: Vec::new() });
        }
        let mut heap: BinaryHeap<Reverse<(u64, usize)>> = BinaryHeap::new();
        for (i, r) in rs.iter_mut().enumerate() {
            if r.next()? {
                heap.push(Reverse((r.key, i)));
            }
        }
        while let Some(Reverse((_, i))) = heap.pop() {
            emit!(&rs[i].cur);
            if rs[i].next()? {
                heap.push(Reverse((rs[i].key, i)));
            }
        }
        drop(rs);
        for p in &runs {
            let _ = std::fs::remove_file(p);
        }
    }
    if !out.is_empty() && btx.send(out).is_err() {
        return Err("解析のスレッドが止まった".into());
    }
    st.t_merge = t1.elapsed().as_secs_f64();
    Ok(st)
}
