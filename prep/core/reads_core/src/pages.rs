// pages.rs — 新規の .reads の行の多い表と索引を、SQLite を通さずページで書く（reads-fast, 2026-11-26）。
//
// 置く順（表のページが続き、索引のページが続く。reads_compact.py で詰め直した形に近い並び）:
//   read_aln → node_reads → edge_reads → leaf_cov → idx_node_reads → idx_read_aln_name
// read_src・read_chunk・read_meta は小さいので SQLite で書く（呼び側）。表と索引は呼び側が空のまま作り、根のページをここへ渡す。
// 中身は SQLite の INSERT／CREATE INDEX で作ったものと同じ（chr20-22・全ゲノムで表の中身を照合、integrity_check）。
//
// 索引 idx_node_reads の葉は表と並行して別スレッドで一時ファイルに組み、表の後に写す。
// 索引 idx_read_aln_name は (read_name, aln_id) を区切りごとに並べ替えた run（別スレッド）にして、最後に k-way で併合して書く。
// 名前が長すぎる（あふれページが要る）ときは組まずに返し、呼び側が REINDEX する。

use crate::btree::{record, Col, IndexBuilder, IndexTail, PageFile, TableBuilder, TempPages};
use crate::par::{merge_runs, Cfg, SampleOut, Shared};
use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Write};
use std::sync::atomic::Ordering::Relaxed;
use std::sync::mpsc::sync_channel;
use std::time::Instant;

type Res<T> = Result<T, String>;
fn e2s<E: std::fmt::Display>(ctx: &'static str) -> impl Fn(E) -> String {
    move |e| format!("{ctx}: {e}")
}

pub struct Roots {
    pub read_aln: u32,
    pub node_reads: u32,              // 形式 3 では node_reads_blk の根
    pub idx_node_reads: Option<u32>,  // 形式 3 には無い（rowid が鍵）
    pub edge_reads: u32,
    pub leaf_cov: Option<u32>,
    pub idx_name: Option<u32>,
}

#[derive(Default, Debug)]
pub struct PageStats {
    pub t_aln: f64,
    pub t_nr: f64,
    pub t_aux: f64,
    pub t_idx_nr: f64,
    pub t_idx_name: f64,
    pub nr_rows: u64,
    pub name_reindex: bool,
    pub max_depth: f64,
    pub depth_p99: f64,
}

/// (名前, rowid) を区切りごとに並べて run ファイルにする（別スレッドで並べ替え）。最後に併合して順に返す
struct NameRuns {
    dir: String,
    budget: usize,
    buf: Vec<u8>,
    ents: Vec<(u32, u32, i64)>,
    runs: Vec<(String, u64)>,
    sorters: Vec<std::thread::JoinHandle<Res<(String, u64)>>>,
    too_long: bool,
    limit: usize,
}
fn sort_ents(buf: &[u8], ents: &mut [(u32, u32, i64)]) {
    ents.sort_unstable_by(|a, b| {
        let x = &buf[a.0 as usize..(a.0 + a.1) as usize];
        let y = &buf[b.0 as usize..(b.0 + b.1) as usize];
        x.cmp(y).then(a.2.cmp(&b.2))
    });
}
impl NameRuns {
    fn new(dir: &str, budget: usize, limit: usize) -> Self {
        NameRuns { dir: dir.to_string(), budget, buf: Vec::new(), ents: Vec::new(), runs: Vec::new(), sorters: Vec::new(), too_long: false, limit }
    }
    fn add(&mut self, name: &[u8], rowid: i64) -> Res<()> {
        if self.too_long {
            return Ok(());
        }
        if name.len() > self.limit {
            self.too_long = true;
            self.buf = Vec::new();
            self.ents = Vec::new();
            return Ok(());
        }
        self.ents.push((self.buf.len() as u32, name.len() as u32, rowid));
        self.buf.extend_from_slice(name);
        if self.buf.len() >= self.budget || self.ents.len() >= (1 << 28) {
            self.spill()?;
        }
        Ok(())
    }
    fn spill(&mut self) -> Res<()> {
        // 並べ替えは別スレッド（同時に 2 本まで）
        while self.sorters.len() >= 2 {
            let h = self.sorters.remove(0);
            let r = h.join().map_err(|_| "name sort panicked".to_string())??;
            self.runs.push(r);
        }
        let buf = std::mem::take(&mut self.buf);
        let mut ents = std::mem::take(&mut self.ents);
        let path = format!("{}/names.{}.run", self.dir, self.runs.len() + self.sorters.len());
        self.sorters.push(std::thread::spawn(move || -> Res<(String, u64)> {
            sort_ents(&buf, &mut ents);
            let mut w = BufWriter::with_capacity(8 << 20, File::create(&path).map_err(e2s("names run"))?);
            for &(o, l, r) in &ents {
                w.write_all(&l.to_le_bytes()).map_err(e2s("names run"))?;
                w.write_all(&buf[o as usize..(o + l) as usize]).map_err(e2s("names run"))?;
                w.write_all(&r.to_le_bytes()).map_err(e2s("names run"))?;
            }
            w.flush().map_err(e2s("names run"))?;
            Ok((path, ents.len() as u64))
        }));
        Ok(())
    }
    /// 併合して (名前, rowid) の昇順に f を呼ぶ。run が 1 つも無ければメモリの上で並べる
    fn drain<F: FnMut(&[u8], i64) -> Res<()>>(mut self, mut f: F) -> Res<()> {
        if self.runs.is_empty() && self.sorters.is_empty() {
            let mut ents = std::mem::take(&mut self.ents);
            sort_ents(&self.buf, &mut ents);
            for &(o, l, r) in &ents {
                f(&self.buf[o as usize..(o + l) as usize], r)?;
            }
            return Ok(());
        }
        if !self.ents.is_empty() {
            self.spill()?;
        }
        for h in std::mem::take(&mut self.sorters) {
            let r = h.join().map_err(|_| "name sort panicked".to_string())??;
            self.runs.push(r);
        }
        struct R {
            r: BufReader<File>,
            left: u64,
            name: Vec<u8>,
            rowid: i64,
        }
        impl R {
            fn next(&mut self) -> Res<bool> {
                if self.left == 0 {
                    return Ok(false);
                }
                let mut l4 = [0u8; 4];
                self.r.read_exact(&mut l4).map_err(e2s("names read"))?;
                self.name.resize(u32::from_le_bytes(l4) as usize, 0);
                self.r.read_exact(&mut self.name).map_err(e2s("names read"))?;
                let mut r8 = [0u8; 8];
                self.r.read_exact(&mut r8).map_err(e2s("names read"))?;
                self.rowid = i64::from_le_bytes(r8);
                self.left -= 1;
                Ok(true)
            }
        }
        let mut rs: Vec<R> = Vec::new();
        for (p, n) in &self.runs {
            rs.push(R { r: BufReader::with_capacity(1 << 20, File::open(p).map_err(e2s("names open"))?), left: *n, name: Vec::new(), rowid: 0 });
        }
        // 鍵 (名前, rowid) の最小を取る。名前は R の中にあるので、ヒープには (rowid の代わりに) 添字を入れて比較は手で
        #[derive(PartialEq, Eq)]
        struct K(Vec<u8>, i64, usize);
        impl Ord for K {
            fn cmp(&self, o: &Self) -> std::cmp::Ordering {
                self.0.cmp(&o.0).then(self.1.cmp(&o.1)).then(self.2.cmp(&o.2))
            }
        }
        impl PartialOrd for K {
            fn partial_cmp(&self, o: &Self) -> Option<std::cmp::Ordering> {
                Some(self.cmp(o))
            }
        }
        let mut heap: BinaryHeap<Reverse<K>> = BinaryHeap::new();
        for (i, r) in rs.iter_mut().enumerate() {
            if r.next()? {
                heap.push(Reverse(K(std::mem::take(&mut r.name), r.rowid, i)));
            }
        }
        while let Some(Reverse(K(name, rowid, i))) = heap.pop() {
            f(&name, rowid)?;
            let r = &mut rs[i];
            r.name = name; // 使い回す
            if r.next()? {
                heap.push(Reverse(K(std::mem::take(&mut r.name), r.rowid, i)));
            }
        }
        for (p, _) in &self.runs {
            let _ = std::fs::remove_file(p);
        }
        Ok(())
    }
}

/// 新規の .reads の read_aln・node_reads・edge_reads・leaf_cov と 2 つの索引をページで書く
#[allow(clippy::too_many_arguments)]
pub fn write_new_pages(db_path: &str, roots: &Roots, cfg: &Cfg, sh: &Shared, outs: &[SampleOut], sample_nos: &[i64],
                       sbase: &[i64], cbase: &[i64], name_budget: usize, log: &dyn Fn(&str)) -> Res<PageStats> {
    let ids = cfg.ids;
    let mut st = PageStats::default();
    let mut pf = PageFile::open(db_path)?;
    let (fmt4, psz, usable) = (pf.fmt4, pf.psz, pf.usable);
    let mut rec: Vec<u8> = Vec::with_capacity(1 << 16);

    // ---- read_aln（aln_id = rowid の順）。名前は索引のために (名前, rowid) を run へ ----
    let t = Instant::now();
    let name_limit = ((usable - 12) * 64 / 255) - 23 - 16; // 索引のセルがあふれない長さ（rowid と見出しの分を引く）
    let mut names = if roots.idx_name.is_some() { Some(NameRuns::new(&cfg.run_dir, name_budget, name_limit)) } else { None };
    {
        let mut tb = TableBuilder::new(&pf, roots.read_aln);
        for (k, so) in outs.iter().enumerate() {
            let mut r = BufReader::with_capacity(4 << 20, File::open(&so.aln_path).map_err(e2s("open aln"))?);
            let mut h = [0u8; 16];
            let mut nm: Vec<u8> = Vec::new();
            for _ in 0..so.n_aln_rows {
                r.read_exact(&mut h).map_err(e2s("aln read"))?;
                let la = i64::from_le_bytes(h[0..8].try_into().unwrap());
                let v = i64::from_le_bytes(h[8..16].try_into().unwrap());
                let aid = sbase[k] + la;
                rec.clear();
                if cfg.name_index {
                    let mut l4 = [0u8; 4];
                    r.read_exact(&mut l4).map_err(e2s("aln read"))?;
                    nm.resize(u32::from_le_bytes(l4) as usize, 0);
                    r.read_exact(&mut nm).map_err(e2s("aln read"))?;
                    record(&mut rec, &[Col::Null, Col::Int(sample_nos[k]), Col::Int(v), Col::Text(&nm)], fmt4);
                    if let Some(n) = names.as_mut() {
                        n.add(&nm, aid)?;
                    }
                } else {
                    record(&mut rec, &[Col::Null, Col::Int(sample_nos[k]), Col::Int(v)], fmt4);
                }
                tb.add(&mut pf, aid, &rec)?;
            }
            let _ = std::fs::remove_file(&so.aln_path);
        }
        tb.finish(&mut pf)?;
    }
    st.t_aln = t.elapsed().as_secs_f64();
    log(&format!("  read_aln をページで {:.1} s", st.t_aln));

    // ---- 形式 3（R2、12-11）: node_reads_blk（rowid = 塊 << 20 | チャンク）。索引は無い ----
    let t = Instant::now();
    let mut tp_tail: Option<(TempPages, IndexTail)> = None;
    if cfg.nr_blk > 0 {
        let (rtx, rrx) = sync_channel::<(Vec<u8>, Vec<(u32, i64, u32, u32)>)>(4);
        let n = std::thread::scope(|s| -> Res<u64> {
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
            let mut tb = TableBuilder::new(&pf, roots.node_reads);
            let mut acc = crate::par::BlkAcc::new(cfg.nr_blk);
            let mut err: Option<String> = None;
            {
                let pfr = &mut pf;
                let recr = &mut rec;
                let mut emit = |k: i64, d: &[u8]| -> Res<()> {
                    recr.clear();
                    record(recr, &[Col::Null, Col::Blob(d)], fmt4);
                    tb.add(pfr, k, recr)
                };
                for (buf, idx) in rrx.iter() {
                    for &(o, cn, off, len) in &idx {
                        if let Err(e) = acc.add(ids[o as usize], cn, &buf[off as usize..(off + len) as usize], &mut emit) {
                            err = Some(e);
                            break;
                        }
                    }
                    if err.is_some() {
                        break;
                    }
                }
                drop(rrx);
                if err.is_none() {
                    if let Err(e) = acc.flush(&mut emit) {
                        err = Some(e);
                    }
                }
            }
            let n = mh.join().map_err(|_| "merge panicked".to_string())??;
            if let Some(e) = err {
                return Err(e);
            }
            tb.finish(&mut pf)?;
            log(&format!("  node_reads_blk: 併合 {n} 行 → {} 行（塊 B = {}、最大の行 {} バイト）", acc.n_rows, cfg.nr_blk, acc.max_row));
            Ok(acc.n_rows)
        })?;
        st.nr_rows = n;
    } else {
    // ---- node_reads（表）と idx_node_reads の葉（並行して一時ファイルへ）----
    let ipath = format!("{}/idx_leaves.bin", cfg.run_dir);
    type Batch = (Vec<u8>, Vec<(u32, i64, u32, u32)>);
    let (rtx, rrx) = sync_channel::<Batch>(4);
    let (ktx, krx) = sync_channel::<Vec<i64>>(8);
    let root_idx = roots.idx_node_reads.ok_or("idx_node_reads の根が無い")?;
    let (n, tp, tail) = std::thread::scope(|s| -> Res<(u64, TempPages, IndexTail)> {
        let ih = s.spawn(move || -> Res<(TempPages, IndexTail)> {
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
        let mut tb = TableBuilder::new(&pf, roots.node_reads);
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
        Ok((n, tp, tail))
    })?;
    st.nr_rows = n;
    log(&format!("  node_reads {n} 行をページで（索引の葉 {} 枚は並行して一時ファイルへ）", tp.n));
    tp_tail = Some((tp, tail));
    }
    st.t_nr = t.elapsed().as_secs_f64();
    log(&format!("  node_reads {:.1} s", st.t_nr));

    // ---- edge_reads（a<b の葉 id の順。WITHOUT ROWID = 索引の形）と leaf_cov ----
    let t = Instant::now();
    {
        let mut ex: Vec<(u32, u32, u32)> = sh.extras.lock().unwrap().iter().map(|(&k, &c)| ((k >> 32) as u32, (k & 0xffff_ffff) as u32, c)).collect();
        ex.sort_unstable();
        let mut ib = IndexBuilder::new(&pf, roots.edge_reads);
        let mut put = |pf: &mut PageFile, lo: u32, hi: u32, c: u32| -> Res<()> {
            rec.clear();
            record(&mut rec, &[Col::Int(ids[lo as usize]), Col::Int(ids[hi as usize]), Col::Int(c as i64)], fmt4);
            ib.add(pf, &rec)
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
                        put(&mut pf, ex[xi].0, ex[xi].1, ex[xi].2)?;
                        xi += 1;
                    }
                    put(&mut pf, lo as u32, hi, c)?;
                }
            }
        }
        while xi < ex.len() {
            put(&mut pf, ex[xi].0, ex[xi].1, ex[xi].2)?;
            xi += 1;
        }
        ib.finish(&mut pf)?;
    }
    if let Some(root_lc) = roots.leaf_cov {
        let mut tb = TableBuilder::new(&pf, root_lc);
        let mut pos: Vec<f64> = Vec::new();
        let mut max_depth = 0f64;
        for o in 0..ids.len() {
            let sz = cfg.sizes[o];
            let cb = sh.cov[o].load(Relaxed);
            if sz > 0 && cb > 0 {
                let d = cb as f64 / (sz as f64);
                if d > max_depth {
                    max_depth = d;
                }
                if d > 0.0 {
                    rec.clear();
                    record(&mut rec, &[Col::Null, Col::Real(d), Col::Int(cb)], fmt4);
                    tb.add(&mut pf, ids[o], &rec)?;
                    pos.push(d);
                }
            }
        }
        tb.finish(&mut pf)?;
        if !pos.is_empty() {
            pos.sort_by(|a, b| a.partial_cmp(b).unwrap());
            let k = ((0.99_f64 * pos.len() as f64) as usize).saturating_sub(1);
            st.depth_p99 = pos[k.min(pos.len() - 1)];
        }
        st.max_depth = max_depth;
    }
    st.t_aux = t.elapsed().as_secs_f64();
    log(&format!("  edge_reads・leaf_cov をページで {:.1} s", st.t_aux));

    // ---- idx_node_reads（葉を写して上の段）----
    let t = Instant::now();
    if let Some((tp, tail)) = tp_tail {
        let map = tp.copy_into(&mut pf)?;
        tail.build(&mut pf, Some(&map))?;
    }
    st.t_idx_nr = t.elapsed().as_secs_f64();
    log(&format!("  idx_node_reads {:.1} s", st.t_idx_nr));

    // ---- idx_read_aln_name ----
    let t = Instant::now();
    if let (Some(root_nm), Some(nr)) = (roots.idx_name, names) {
        if nr.too_long {
            st.name_reindex = true; // 呼び側が REINDEX
        } else {
            let mut ib = IndexBuilder::new(&pf, root_nm);
            nr.drain(|nm, rowid| {
                rec.clear();
                record(&mut rec, &[Col::Text(nm), Col::Int(rowid)], fmt4);
                ib.add(&mut pf, &rec)
            })?;
            ib.finish(&mut pf)?;
        }
    }
    st.t_idx_name = t.elapsed().as_secs_f64();
    log(&format!("  idx_read_aln_name {:.1} s{}", st.t_idx_name, if st.name_reindex { "（名前が長いので後で REINDEX）" } else { "" }));
    pf.finish()?;
    Ok(st)
}
