//! homol 段の hot path（homol.py の pairs_py と同じ処理・同じ出力）。
//!
//! 1. 分割 pp（k-mer のハッシュの上位 pbits ビット）ごとに、長さ k 以上の葉の窓を列挙する（N を含む窓は捨てる）。
//! 2. ハッシュで並べ、1 千万窓ほどの塊に k-mer の境で切る（Python と同じ切り方）。
//! 3. 塊ごとに k-mer をまとめ、異なる葉の数 d が 2..=dmax なら、層ごとに祖先へ写し、
//!    レイアウトの距離が R_L 以内の祖先の対だけを (キー, w = 1/(d-1)) で出す（出す順も Python と同じ）。
//! 4. 塊の中で層ごとに安定に並べて足す → 分割の中で塊の順に足す → 全体へ分割の順に足す。
//!    実数の和の順を Python と揃えているので、w の値も一致する。
//!
//! 並列: 窓の列挙は葉の範囲で、窓の並べ替えはハッシュの次の 12 ビットの桶で、塊の処理は塊ごとに threads 本。

use numpy::{IntoPyArray, PyArray1, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::prelude::*;
use pyo3::types::PyDict;
use std::sync::atomic::{AtomicU16, AtomicUsize, Ordering};
use std::time::Instant;

#[inline(always)]
fn mix(mut x: u64) -> u64 {
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D049BB133111EB);
    x ^ (x >> 31)
}

fn lut() -> [u8; 256] {
    let mut l = [4u8; 256];
    l[b'A' as usize] = 0; l[b'a' as usize] = 0;
    l[b'C' as usize] = 1; l[b'c' as usize] = 1;
    l[b'G' as usize] = 2; l[b'g' as usize] = 2;
    l[b'T' as usize] = 3; l[b't' as usize] = 3;
    l
}

/// 葉 c の窓を列挙して、分割 part に入るものを out へ（part < 0 なら分割ごとの数を cnt へ）
fn scan_leaf(seq: &[u8], s0: usize, s1: usize, c: u32, k: usize, shift: u32, part: i64,
             lut: &[u8; 256], cnt: &mut [i64], out: &mut Vec<(u64, u32, u8)>) {
    let mask: u64 = if k == 32 { u64::MAX } else { (1u64 << (2 * k)) - 1 };
    let sh = (2 * (k - 1)) as u32;
    let mut fw = 0u64; let mut rc = 0u64; let mut valid = 0usize;
    for p in s0..s1 {
        let b = lut[seq[p] as usize];
        if b > 3 { valid = 0; fw = 0; rc = 0; continue; }
        fw = ((fw << 2) | b as u64) & mask;
        rc = (rc >> 2) | (((3 - b) as u64) << sh);
        valid += 1;
        if valid >= k {
            let (km, mut st) = if fw <= rc { (fw, 0u8) } else { (rc, 1u8) };
            if fw == rc { st = 2; }
            let h = mix(km);
            let pp: i64 = if shift < 64 { (h >> shift) as i64 } else { 0 };
            if part < 0 { cnt[pp as usize] += 1; } else if pp == part { out.push((h, c, st)); }
        }
    }
}

/// 遠い対（証拠）の数の概算（count-min、2 行）の番地。Python の _sk_idx と同じ式
#[inline(always)]
fn sk_idx(key: u64, l: usize, row: u64, mask: u64) -> usize {
    let z = key ^ ((l as u64) + 1).wrapping_mul(0x9E3779B97F4A7C15);
    (mix(z.wrapping_add((row + 1).wrapping_mul(0xD6E8FEB86659FD93))) & mask) as usize
}

/// 葉の範囲を threads 本に分ける（窓の数でおおよそ均す）
fn leaf_ranges(off0: &[i64], off1: &[i64], threads: usize) -> Vec<(usize, usize)> {
    let n = off0.len();
    let tot: i64 = (0..n).map(|i| off1[i] - off0[i]).sum();
    let per = (tot / threads.max(1) as i64).max(1);
    let mut out = Vec::new(); let mut s = 0usize; let mut acc = 0i64;
    for i in 0..n {
        acc += off1[i] - off0[i];
        if acc >= per && out.len() + 1 < threads { out.push((s, i + 1)); s = i + 1; acc = 0; }
    }
    out.push((s, n));
    out
}

/// 安定ソート＋同じキーを足す（最初の値から順に足す）
fn reduce_sorted(mut v: Vec<(u64, f64, i64)>) -> (Vec<u64>, Vec<f64>, Vec<i64>) {
    v.sort_by_key(|e| e.0); // 安定
    let mut k = Vec::new(); let mut w = Vec::new(); let mut m = Vec::new();
    for (kk, ww, mm) in v {
        if let Some(&last) = k.last() {
            if last == kk { let q = w.len() - 1; w[q] += ww; m[q] += mm; continue; }
        }
        k.push(kk); w.push(ww); m.push(mm);
    }
    (k, w, m)
}

struct Chunk { per_layer: Vec<(Vec<u64>, Vec<f64>, Vec<i64>)>, far: Vec<(Vec<u64>, Vec<f64>, Vec<i64>)>, raw: Vec<i64>, raw2: Vec<i64>, dhist: Vec<i64>, sums: [f64; 3] }

/// 1 塊（窓は h で並んでいる）を処理する（Python の _groups と同じ順で出す）
#[allow(clippy::too_many_arguments)]
fn do_chunk(h: &[u64], node: &[u32], st: &[u8], anc: &[i32], nl: usize, xs: &[f32], ys: &[f32], loff: &[i64],
            r2: &[f64], dmax: usize, dmax_ev: usize, nhist: usize, pass: usize, sk: &[AtomicU16], skmask: u64, ev_min: u16) -> Chunk {
    let skw = (skmask + 1) as usize;
    let n = h.len();
    let mut emit: Vec<Vec<(u64, f64, i64)>> = (0..nl).map(|_| Vec::new()).collect();
    let mut emit2: Vec<Vec<(u64, f64, i64)>> = (0..nl).map(|_| Vec::new()).collect();
    let mut raw = vec![0i64; nl]; let mut raw2 = vec![0i64; nl];
    let mut dhist = vec![0i64; nhist];
    let mut sums = [0f64; 3];
    let mut mem: Vec<(i64, i64)> = Vec::new();
    let mut dn = vec![0i64; dmax + 1]; let mut dm = vec![0i64; dmax + 1];
    let mut an = vec![0i64; dmax + 1]; let mut am = vec![0i64; dmax + 1];
    let mut i = 0;
    while i < n {
        let mut j = i + 1;
        while j < n && h[j] == h[i] { j += 1; }
        let g = j - i;
        if g >= 2 {
            mem.clear();
            for t in 0..g {
                let s = st[i + t];
                mem.push((node[i + t] as i64, if s == 2 { 3 } else { 1i64 << s }));
            }
            mem.sort_by_key(|e| e.0); // 安定（Python の挿入ソート / argsort と同じ並び。同じ葉は印を OR するので順は効かない）
            let mut d = 0usize; let mut over = false;
            let mut t = 0;
            while t < g {
                let (nd, ms) = mem[t];
                if d > 0 && nd == dn[d - 1] { dm[d - 1] |= ms; }
                else {
                    if d == dmax {
                        over = true; d += 1;
                        let mut last = nd;
                        for u in (t + 1)..g { if mem[u].0 != last { d += 1; last = mem[u].0; } }
                        break;
                    }
                    dn[d] = nd; dm[d] = ms; d += 1;
                }
                t += 1;
            }
            if pass == 0 { if d < nhist { dhist[d] += 1; } else { dhist[nhist - 1] += 1; } }
            if !over && d >= 2 {
                let w = 1.0 / (d as f64 - 1.0);
                if pass == 0 { sums[0] += d as f64; sums[1] += (d * (d - 1)) as f64; sums[2] += 1.0; }
                for l in 0..nl {
                    for t in 0..d { an[t] = anc[(dn[t] as usize) * nl + l] as i64; am[t] = dm[t]; }
                    // 挿入ソート（安定、Python の _isort2 と同じ）
                    for x in 1..d {
                        let ka = an[x]; let kb = am[x]; let mut y = x;
                        while y > 0 && an[y - 1] > ka { an[y] = an[y - 1]; am[y] = am[y - 1]; y -= 1; }
                        an[y] = ka; am[y] = kb;
                    }
                    let mut q = 0usize;
                    for t in 0..d {
                        if q > 0 && an[t] == an[q - 1] { am[q - 1] |= am[t]; } else { an[q] = an[t]; am[q] = am[t]; q += 1; }
                    }
                    if q < 2 { continue; }
                    let o = loff[l] as usize;
                    for x in 0..q {
                        let xa = xs[o + an[x] as usize] as f64; let ya = ys[o + an[x] as usize] as f64;
                        for y in (x + 1)..q {
                            let dx = xa - xs[o + an[y] as usize] as f64; let dy = ya - ys[o + an[y] as usize] as f64;
                            let far = dx * dx + dy * dy > r2[l];
                            if far && d > dmax_ev { continue; }
                            if !far && pass == 1 { continue; }
                            let mut om = 0i64;
                            for s in 0..2 { if (am[x] >> s) & 1 == 1 { for t2 in 0..2 { if (am[y] >> t2) & 1 == 1 { om |= 1 << (s ^ t2); } } } }
                            for o2 in 0..2 {
                                if (om >> o2) & 1 == 1 {
                                    let key = ((an[x] as u64) << 33) | ((an[y] as u64) << 1) | o2 as u64;
                                    if !far { emit[l].push((key, w, 1)); raw[l] += 1; }
                                    else if pass == 0 {
                                        for row in 0..2u64 {
                                            let c = &sk[row as usize * skw + sk_idx(key, l, row, skmask)];
                                            let _ = c.fetch_update(Ordering::Relaxed, Ordering::Relaxed, |v| if v < u16::MAX { Some(v + 1) } else { None });
                                        }
                                    } else {
                                        let c0 = sk[sk_idx(key, l, 0, skmask)].load(Ordering::Relaxed);
                                        let c1 = sk[skw + sk_idx(key, l, 1, skmask)].load(Ordering::Relaxed);
                                        if c0.min(c1) >= ev_min { emit2[l].push((key, w, 1)); raw2[l] += 1; }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        i = j;
    }
    let per_layer = emit.into_iter().map(reduce_sorted).collect();
    let far = emit2.into_iter().map(reduce_sorted).collect();
    Chunk { per_layer, far, raw, raw2, dhist, sums }
}

/// 並んだ 2 つ（全体 a と分割 b）を併せる。同じキーは a の値に b を足す
fn merge(a: (Vec<u64>, Vec<f64>, Vec<i64>), b: (Vec<u64>, Vec<f64>, Vec<i64>)) -> (Vec<u64>, Vec<f64>, Vec<i64>) {
    let (ak, aw, am) = a; let (bk, bw, bm) = b;
    let mut k = Vec::with_capacity(ak.len() + bk.len()); let mut w = Vec::with_capacity(ak.len() + bk.len()); let mut m = Vec::with_capacity(ak.len() + bk.len());
    let (mut i, mut j) = (0, 0);
    while i < ak.len() || j < bk.len() {
        if j >= bk.len() || (i < ak.len() && ak[i] < bk[j]) { k.push(ak[i]); w.push(aw[i]); m.push(am[i]); i += 1; }
        else if i >= ak.len() || bk[j] < ak[i] { k.push(bk[j]); w.push(bw[j]); m.push(bm[j]); j += 1; }
        else { k.push(ak[i]); w.push(aw[i] + bw[j]); m.push(am[i] + bm[j]); i += 1; j += 1; }
    }
    (k, w, m)
}

/// 全分割を処理して、層ごとの (keys, w, m)（キーの順）と d の分布・和・層ごとの対の数・計時を返す
#[pyfunction]
#[pyo3(signature = (seq, kb_off0, kb_off1, anc, xs, ys, loff, r2, k, dmax, pbits, chunk_windows, threads=1, log_every=1, dmax_ev=0, ev_min=10, sk_bits=24))]
#[allow(clippy::too_many_arguments)]
fn pairs<'py>(py: Python<'py>, seq: PyReadonlyArray1<u8>, kb_off0: PyReadonlyArray1<i64>, kb_off1: PyReadonlyArray1<i64>,
              anc: PyReadonlyArray2<i32>, xs: PyReadonlyArray1<f32>, ys: PyReadonlyArray1<f32>, loff: PyReadonlyArray1<i64>,
              r2: PyReadonlyArray1<f64>, k: usize, dmax: usize, pbits: u32, chunk_windows: usize, threads: usize, log_every: usize, dmax_ev: usize, ev_min: u16, sk_bits: u32)
              -> PyResult<Bound<'py, PyDict>> {
    let seq = seq.as_slice()?; let off0 = kb_off0.as_slice()?; let off1 = kb_off1.as_slice()?;
    let anc_v = anc.as_array(); let nl = anc_v.shape()[1];
    let anc = anc.as_slice()?; let xs = xs.as_slice()?; let ys = ys.as_slice()?; let loff = loff.as_slice()?; let r2 = r2.as_slice()?;
    if !(11..=31).contains(&k) { return Err(pyo3::exceptions::PyValueError::new_err("k は 11..31")); }
    let threads = threads.max(1);
    let p = 1usize << pbits; let shift: u32 = 64 - pbits;
    let nhist = 4097usize;
    let lut = lut();
    let ranges = leaf_ranges(off0, off1, threads);
    let mut tm = [0f64; 6];
    let res = py.allow_threads(|| {
        // 分割ごとの窓の数
        let t0 = Instant::now();
        let cnts: Vec<Vec<i64>> = std::thread::scope(|sc| {
            let hs: Vec<_> = ranges.iter().map(|&(a, b)| { let lut = &lut; sc.spawn(move || {
                let mut c = vec![0i64; p]; let mut dummy = Vec::new();
                for i in a..b { scan_leaf(seq, off0[i] as usize, off1[i] as usize, i as u32, k, shift, -1, lut, &mut c, &mut dummy); }
                c })}).collect();
            hs.into_iter().map(|h| h.join().unwrap()).collect()
        });
        let mut cnt_parts = vec![0i64; p];
        for c in &cnts { for q in 0..p { cnt_parts[q] += c[q]; } }
        tm[0] += t0.elapsed().as_secs_f64();
        let mut glob: Vec<(Vec<u64>, Vec<f64>, Vec<i64>)> = (0..2 * nl).map(|_| (Vec::new(), Vec::new(), Vec::new())).collect();
        let mut raw = vec![0i64; 2 * nl]; let mut dhist = vec![0i64; nhist]; let mut sums = [0f64; 3];
        let mut part_log = Vec::new();
        // 遠い対（証拠）: 1 周目で count-min に数え、2 周目で概算が ev_min 以上の対だけを正確に数える（近い対は 1 周目だけ）
        let npass = if dmax_ev >= 2 { 2 } else { 1 };
        let skmask: u64 = (1u64 << sk_bits) - 1;
        let sk: Vec<AtomicU16> = if npass == 2 { (0..2 * (1usize << sk_bits)).map(|_| AtomicU16::new(0)).collect() } else { Vec::new() };
        for pass in 0..npass {
        for pp in 0..p {
            let tp = Instant::now();
            // 列挙（葉の範囲ごと）
            let t1 = Instant::now();
            let parts: Vec<Vec<(u64, u32, u8)>> = std::thread::scope(|sc| {
                let hs: Vec<_> = ranges.iter().map(|&(a, b)| { let lut = &lut; sc.spawn(move || {
                    let mut out = Vec::new(); let mut dummy = vec![0i64; 1];
                    for i in a..b { scan_leaf(seq, off0[i] as usize, off1[i] as usize, i as u32, k, shift, pp as i64, lut, &mut dummy, &mut out); }
                    out })}).collect();
                hs.into_iter().map(|h| h.join().unwrap()).collect()
            });
            let n_p: usize = parts.iter().map(|v| v.len()).sum();
            tm[1] += t1.elapsed().as_secs_f64();
            // 並べ替え: 次の 12 ビットで桶に分け、桶ごとに並べる
            let t2 = Instant::now();
            let bsh: u32 = if shift >= 12 { shift - 12 } else { 0 };
            let nb = 4096usize;
            let mut bc = vec![0usize; nb + 1];
            for v in &parts { for e in v { bc[((e.0 >> bsh) & 0xFFF) as usize + 1] += 1; } }
            for q in 0..nb { bc[q + 1] += bc[q]; }
            let mut win: Vec<(u64, u32, u8)> = vec![(0, 0, 0); n_p];
            { let mut pos = bc.clone(); for v in &parts { for e in v { let b = ((e.0 >> bsh) & 0xFFF) as usize; win[pos[b]] = *e; pos[b] += 1; } } }
            drop(parts);
            {
                // 桶を threads 本で並べる（連続の区間に分けて渡す）
                let mut slices: Vec<&mut [(u64, u32, u8)]> = Vec::new();
                let mut rest: &mut [(u64, u32, u8)] = &mut win[..];
                for q in 0..nb { let (a, b) = rest.split_at_mut(bc[q + 1] - bc[q]); slices.push(a); rest = b; }
                let per = slices.len().div_ceil(threads);
                std::thread::scope(|sc| {
                    let mut it = slices.into_iter();
                    loop {
                        let grp: Vec<&mut [(u64, u32, u8)]> = it.by_ref().take(per).collect();
                        if grp.is_empty() { break; }
                        sc.spawn(move || { for s in grp { s.sort_unstable_by_key(|e| e.0); } });
                    }
                });
            }
            tm[2] += t2.elapsed().as_secs_f64();
            // 塊に切る（Python と同じ）
            let mut cuts = vec![0usize];
            while *cuts.last().unwrap() < n_p {
                let mut c = (cuts.last().unwrap() + chunk_windows).min(n_p);
                while c < n_p && win[c].0 == win[c - 1].0 { c += 1; }
                cuts.push(c);
            }
            let nch = cuts.len() - 1;
            let hh: Vec<u64> = win.iter().map(|e| e.0).collect();
            let nn: Vec<u32> = win.iter().map(|e| e.1).collect();
            let ss: Vec<u8> = win.iter().map(|e| e.2).collect();
            drop(win);
            // 塊を threads 本で（結果は塊の番号の順に置く）
            let t3 = Instant::now();
            let next = AtomicUsize::new(0);
            let mut chunks: Vec<Option<Chunk>> = (0..nch).map(|_| None).collect();
            {
                let results: Vec<Vec<(usize, Chunk)>> = std::thread::scope(|sc| {
                    let hs: Vec<_> = (0..threads.min(nch.max(1))).map(|_| { let (next, cuts, hh, nn, ss, sk) = (&next, &cuts, &hh, &nn, &ss, &sk); sc.spawn(move || {
                        let mut out = Vec::new();
                        loop {
                            let ci = next.fetch_add(1, Ordering::SeqCst);
                            if ci >= nch { break; }
                            let (a, b) = (cuts[ci], cuts[ci + 1]);
                            out.push((ci, do_chunk(&hh[a..b], &nn[a..b], &ss[a..b], anc, nl, xs, ys, loff, r2, dmax, dmax_ev, nhist, pass, sk, skmask, ev_min)));
                        }
                        out })}).collect();
                    hs.into_iter().map(|h| h.join().unwrap()).collect()
                });
                for v in results { for (ci, c) in v { chunks[ci] = Some(c); } }
            }
            tm[3] += t3.elapsed().as_secs_f64();
            // 分割の中で塊の順に足す → 全体へ
            let t4 = Instant::now();
            // 0..nl = 近い対、nl..2nl = 遠い対（証拠）
            let mut per_layer: Vec<Vec<(u64, f64, i64)>> = (0..2 * nl).map(|_| Vec::new()).collect();
            let mut tot = 0i64;
            for c in chunks.into_iter().flatten() {
                for q in 0..nhist { dhist[q] += c.dhist[q]; }
                for q in 0..3 { sums[q] += c.sums[q]; }
                for l in 0..nl { raw[l] += c.raw[l]; raw[nl + l] += c.raw2[l]; tot += c.raw[l] + c.raw2[l]; }
                for (l, (kk, ww, mm)) in c.per_layer.into_iter().enumerate() {
                    per_layer[l].extend(kk.into_iter().zip(ww).zip(mm).map(|((a, b), c)| (a, b, c)));
                }
                for (l, (kk, ww, mm)) in c.far.into_iter().enumerate() {
                    per_layer[nl + l].extend(kk.into_iter().zip(ww).zip(mm).map(|((a, b), c)| (a, b, c)));
                }
            }
            // 層ごとに（threads 本で）分割の中を畳んで全体と併せる
            let olds: Vec<(Vec<u64>, Vec<f64>, Vec<i64>)> = std::mem::take(&mut glob);
            let jobs: Vec<(usize, Vec<(u64, f64, i64)>, (Vec<u64>, Vec<f64>, Vec<i64>))> =
                per_layer.into_iter().zip(olds).enumerate().map(|(l, (a, b))| (l, a, b)).collect();
            let nxt = AtomicUsize::new(0);
            let jobs_cell: Vec<std::sync::Mutex<Option<(usize, Vec<(u64, f64, i64)>, (Vec<u64>, Vec<f64>, Vec<i64>))>>> =
                jobs.into_iter().map(|j| std::sync::Mutex::new(Some(j))).collect();
            let mut merged: Vec<(usize, (Vec<u64>, Vec<f64>, Vec<i64>))> = std::thread::scope(|sc| {
                let hs: Vec<_> = (0..threads.min(2 * nl)).map(|_| { let (nxt, jc) = (&nxt, &jobs_cell); sc.spawn(move || {
                    let mut out = Vec::new();
                    loop {
                        let i = nxt.fetch_add(1, Ordering::SeqCst);
                        if i >= jc.len() { break; }
                        let (l, part, old) = jc[i].lock().unwrap().take().unwrap();
                        if part.is_empty() { out.push((l, old)); continue; }
                        let red = reduce_sorted(part);
                        out.push((l, merge(old, red)));
                    }
                    out })}).collect();
                hs.into_iter().flat_map(|h| h.join().unwrap()).collect()
            });
            merged.sort_by_key(|e| e.0);
            glob = merged.into_iter().map(|e| e.1).collect();
            tm[4] += t4.elapsed().as_secs_f64();
            let gsz: usize = glob.iter().map(|g| g.0.len()).sum();
            part_log.push((pass * p + pp, n_p, nch, tot, gsz, tp.elapsed().as_secs_f64()));
            let _ = log_every;
        }
        }
        (glob, raw, dhist, sums, cnt_parts, part_log)
    });
    let (glob, raw, dhist, sums, cnt_parts, part_log) = res;
    let d = PyDict::new_bound(py);
    let ks = pyo3::types::PyList::empty_bound(py);
    let wsl = pyo3::types::PyList::empty_bound(py);
    let msl = pyo3::types::PyList::empty_bound(py);
    for (kk, ww, mm) in glob {   // 0..nl = 近い対、nl..2nl = 遠い対（証拠）
        ks.append(kk.into_pyarray_bound(py))?; wsl.append(ww.into_pyarray_bound(py))?; msl.append(mm.into_pyarray_bound(py))?;
    }
    d.set_item("keys", ks)?; d.set_item("w", wsl)?; d.set_item("m", msl)?;
    let rawa: Bound<'py, PyArray1<i64>> = raw.into_pyarray_bound(py); d.set_item("raw", rawa)?;
    d.set_item("dhist", dhist.into_pyarray_bound(py))?;
    d.set_item("sums", sums.to_vec().into_pyarray_bound(py))?;
    d.set_item("cnt_parts", cnt_parts.into_pyarray_bound(py))?;
    d.set_item("parts", part_log)?;
    d.set_item("timing", vec![("窓を数える", tm[0]), ("列挙", tm[1]), ("窓の並べ替え", tm[2]), ("塊（対を作って畳む）", tm[3]), ("分割を全体へ併せる", tm[4])])?;
    Ok(d)
}

#[pymodule]
fn homol_core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(pairs, m)?)?;
    m.add("FORMAT", 1)?;
    Ok(())
}
