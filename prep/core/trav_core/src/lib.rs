//! trav_core: trav_build.py の走査の hot path（trav-speed, 2026-11-27）。
//!
//! どの関数も p_tok.npy（int32、パスのトークンの列を連結したもの）をパスごとに pread し、スレッドで並べて数える。
//! 出力は Python 実装（trav_build.py、AMIPA_TRAV_PY=1）と同一:
//!   - 整数の数え（出現回数・隣接の組・順序一貫の数え）は足す順に依らないので、スレッドから原子的に足す
//!   - 実数の和（補間の位置）は Python と同じ「パスの順・トークンの順」に、呼び出し側のスレッドが足す（塊ごとに並べて計算 → 順に足す）
//!   - 種の前埋めの和は整数（参照パスの順位）なので u64 で正確に足し、2^53 を超えたら呼び出し側が Python の順の和に戻す
use numpy::{IntoPyArray, PyReadonlyArray1};
use pyo3::prelude::*;
use pyo3::types::PyDict;
use std::fs::File;
use std::os::unix::fs::FileExt;
use std::sync::atomic::{AtomicI32, AtomicU64, AtomicUsize, Ordering::Relaxed};
use std::sync::Mutex;

const FOLDBIN: i64 = 50;

// ---------------------------------------------------------------- 読み

struct Toks<'a> { f: File, off: u64, p_off: &'a [i64] }
impl<'a> Toks<'a> {
    fn open(path: &str, off: u64, p_off: &'a [i64]) -> PyResult<Self> {
        let f = File::open(path).map_err(|e| pyo3::exceptions::PyIOError::new_err(format!("{path}: {e}")))?;
        Ok(Toks { f, off, p_off })
    }
    fn ntok(&self, pi: usize) -> usize { (self.p_off[pi + 1] - self.p_off[pi]) as usize }
    /// パス pi のトークンを buf に読む（buf は使い回す）
    fn read(&self, pi: usize, buf: &mut Vec<i32>) {
        let n = self.ntok(pi); buf.clear(); buf.resize(n, 0);
        let bytes = unsafe { std::slice::from_raw_parts_mut(buf.as_mut_ptr() as *mut u8, n * 4) };
        let pos = self.off + (self.p_off[pi] as u64) * 4;
        self.f.read_exact_at(bytes, pos).expect("p_tok の読みが短い");
    }
}

/// items を threads 本で動的に分けて f(状態, 読みの場所, 位置, 項目) を回し、結果を items の順に返す
fn par_map<R: Send, S, MS: Fn() -> S + Sync, F: Fn(&mut S, &mut Vec<i32>, usize, usize) -> R + Sync>(items: &[usize], threads: usize, mk: MS, f: F) -> Vec<R> {
    let next = AtomicUsize::new(0);
    let parts: Vec<Vec<(usize, R)>> = std::thread::scope(|sc| {
        let hs: Vec<_> = (0..threads.max(1)).map(|_| sc.spawn(|| {
            let mut st = mk(); let mut buf: Vec<i32> = Vec::new(); let mut out = Vec::new();
            loop {
                let k = next.fetch_add(1, Relaxed);
                if k >= items.len() { break; }
                out.push((k, f(&mut st, &mut buf, k, items[k])));
            }
            out
        })).collect();
        hs.into_iter().map(|h| h.join().unwrap()).collect()
    });
    let mut slots: Vec<Option<R>> = (0..items.len()).map(|_| None).collect();
    for p in parts { for (k, r) in p { slots[k] = Some(r); } }
    slots.into_iter().map(|r| r.unwrap()).collect()
}

/// once の判定: ハプロタイプで 2 回以上出るノード（mh は昇順の一覧）か
#[inline]
fn is_multi(v: usize, anym: &[bool], mh: &[i64]) -> bool { anym[v] && !mh.is_empty() && mh.binary_search(&(v as i64)).is_ok() }

struct Multi<'a> { off: &'a [i64], vals: &'a [i64] }
impl<'a> Multi<'a> { fn of(&self, h: usize) -> &'a [i64] { &self.vals[self.off[h] as usize..self.off[h + 1] as usize] } }

/// t[strong[t] & once(t, h)]（need_once が偽なら strong だけ）
fn sel_nodes(t: &[i32], strong: &[bool], anym: &[bool], mh: &[i64], need_once: bool, out: &mut Vec<i64>) {
    out.clear();
    for &v in t { let v = v as usize; if strong[v] && !(need_once && is_multi(v, anym, mh)) { out.push(v as i64); } }
}
/// 上の錨の X（X >= 0 のものだけ）
fn sel_x(t: &[i32], strong: &[bool], anym: &[bool], mh: &[i64], need_once: bool, x: &[i64], out: &mut Vec<i64>) {
    out.clear();
    for &v in t { let v = v as usize; if strong[v] && !(need_once && is_multi(v, anym, mh)) { let xx = x[v]; if xx >= 0 { out.push(xx); } } }
}

/// trav_build.py の segment() と同じ（cuts は xv の添字、kinds 1 = 単調性の違反、2 = 跳び）
fn segment(xv: &[i64], eps: i64, jj: i64, fold: &[bool], cuts: &mut Vec<i64>, kinds: &mut Vec<i8>) {
    cuts.clear(); kinds.clear();
    if xv.is_empty() { return; }
    let (mut mx, mut mn) = (xv[0], xv[0]); let (mut inc, mut dec) = (true, true);
    for i in 1..xv.len() {
        let x = xv[i];
        if (x - xv[i - 1]).abs() > jj { cuts.push(i as i64); kinds.push(2); mx = x; mn = x; inc = true; dec = true; continue; }
        if inc && x < mx - eps { inc = false; }
        if dec && x > mn + eps { dec = false; }
        if !inc && !dec {
            if !fold.is_empty() && fold[(x / FOLDBIN) as usize] { mx = x; mn = x; inc = true; dec = true; continue; }
            cuts.push(i as i64); kinds.push(1); mx = x; mn = x; inc = true; dec = true; continue;
        }
        if x > mx { mx = x; }
        if x < mn { mn = x; }
    }
}

fn atomics_i32(n: usize, v: i32) -> Vec<AtomicI32> { (0..n).map(|_| AtomicI32::new(v)).collect() }
fn unatom_i32(a: Vec<AtomicI32>) -> Vec<i32> { a.into_iter().map(|x| x.into_inner()).collect() }

// ---------------------------------------------------------------- 1. 関係・出現回数・種の前埋め・反復・パスの bp

#[derive(Default)]
struct HapOut { rel: Vec<(usize, i8)>, pbp: Vec<(usize, i64)>, reps: Vec<(usize, [i64; 5])>, mh: Vec<i64>, seed_over: bool }

/// ハプロタイプごとに 1 回読んで、関係（冗長コンティグ）・出現回数（cnt1・cntm・2 回以上の一覧）・種の前埋めの和・反復・パスの bp を数える
#[pyfunction]
#[pyo3(signature = (ptok, off, p_off, hap_off, hap_paths, bp, seed, contained, rep_gap, rep_gap_bp, rep_min_bp, threads))]
#[allow(clippy::too_many_arguments)]
fn stage1<'py>(py: Python<'py>, ptok: &str, off: u64, p_off: PyReadonlyArray1<i64>, hap_off: PyReadonlyArray1<i64>, hap_paths: PyReadonlyArray1<i64>,
               bp: PyReadonlyArray1<i64>, seed: PyReadonlyArray1<f64>, contained: f64, rep_gap: i64, rep_gap_bp: i64, rep_min_bp: i64, threads: usize) -> PyResult<Bound<'py, PyDict>> {
    let p_off = p_off.as_slice()?; let hap_off = hap_off.as_slice()?; let hap_paths = hap_paths.as_slice()?; let bp = bp.as_slice()?; let seed = seed.as_slice()?;
    let np_ = p_off.len() - 1; let n1 = bp.len(); let nh = hap_off.len() - 1;
    let tk = Toks::open(ptok, off, p_off)?;
    let use_seed = !seed.is_empty();
    let (cnt1, cntm) = (atomics_i32(n1, 0), atomics_i32(n1, 0));
    let ssum: Vec<AtomicU64> = (0..if use_seed { n1 } else { 0 }).map(|_| AtomicU64::new(0)).collect();
    let scnt: Vec<AtomicU64> = (0..if use_seed { n1 } else { 0 }).map(|_| AtomicU64::new(0)).collect();
    let items: Vec<usize> = (0..nh).collect();
    let outs: Vec<HapOut> = py.allow_threads(|| par_map(&items, threads, || (vec![0i32; n1], vec![0i32; n1]), |st, _buf, _k, h| {
        let (c, last) = (&mut st.0, &mut st.1);
        let ps: Vec<usize> = hap_paths[hap_off[h] as usize..hap_off[h + 1] as usize].iter().map(|&p| p as usize).collect();
        let ts: Vec<Vec<i32>> = ps.iter().map(|&pi| { let mut b = Vec::new(); tk.read(pi, &mut b); b }).collect();
        let mut o = HapOut::default();
        // 種の前埋め（_seed_path_t）
        if use_seed {
            for t in &ts {
                let mut nk = 0usize; let mut fst = f64::NAN;
                for &v in t { let s = seed[v as usize]; if !s.is_nan() { if nk == 0 { fst = s; } nk += 1; } }
                if nk == 0 || nk == t.len() { continue; }
                let mut lastv = f64::NAN;
                for &v in t {
                    let s = seed[v as usize];
                    if !s.is_nan() { lastv = s; continue; }
                    let fill = if lastv.is_nan() { fst } else { lastv };
                    let fu = fill as u64; if fu as f64 != fill || fill < 0.0 { o.seed_over = true; }
                    let prev = ssum[v as usize].fetch_add(fu, Relaxed);
                    if prev.checked_add(fu).map_or(true, |s| s > (1u64 << 53)) { o.seed_over = true; }
                    scnt[v as usize].fetch_add(1, Relaxed);
                }
            }
        }
        for (j, &pi) in ps.iter().enumerate() { o.pbp.push((pi, ts[j].iter().map(|&v| bp[v as usize]).sum())); }
        // 関係（_rel_hap）
        let mut excl = vec![false; ps.len()];
        if ps.len() >= 2 {
            for (j, t) in ts.iter().enumerate() { let tag = (j + 1) as i32; for &v in t { let v = v as usize; if last[v] != tag { last[v] = tag; c[v] += 1; } } }
            for (j, t) in ts.iter().enumerate() {
                let n = t.len(); let (mut wsh, mut wall) = (0i64, 0i64); let mut any = false; let mut edge = true;
                for (k, &v) in t.iter().enumerate() {
                    let w = bp[v as usize]; wall += w;
                    if (c[v as usize] as i16) >= 2 {
                        any = true; wsh += w;
                        let kf = k as f64; if !(kf < 0.05 * n as f64 || kf >= 0.95 * n as f64) { edge = false; }
                    }
                }
                if !any { continue; }
                let frac = wsh as f64 / (wall.max(1)) as f64;
                let rv: i8 = if frac >= contained { 1 } else if edge { 2 } else { 3 };
                o.rel.push((ps[j], rv)); if rv == 1 { excl[j] = true; }
            }
            for t in &ts { for &v in t { c[v as usize] = 0; last[v as usize] = 0; } }
        }
        // 出現回数（_multi_hap）と反復（_rep_of）
        let keep: Vec<usize> = (0..ps.len()).filter(|&j| !excl[j]).collect();
        if !keep.is_empty() {
            for &j in &keep { for &v in &ts[j] { c[v as usize] += 1; } }
            for &j in &keep {
                let t = &ts[j]; let m: Vec<bool> = t.iter().map(|&v| c[v as usize] >= 2).collect();
                if !m.iter().any(|&b| b) { continue; }
                let mut cum = vec![0i64; t.len() + 1]; for k in 0..t.len() { cum[k + 1] = cum[k] + bp[t[k] as usize]; }
                let (mut st_, mut en_) = (Vec::new(), Vec::new());
                for k in 0..t.len() { let p = k > 0 && m[k - 1]; if m[k] && !p { st_.push(k); } if !m[k] && p { en_.push(k); } }
                if m[t.len() - 1] { en_.push(t.len()); }
                let (mut ms, mut me) = (vec![st_[0]], vec![en_[0]]);
                for q in 1..st_.len() {
                    let (s_, e_) = (st_[q], en_[q]); let l = *me.last().unwrap();
                    if (s_ - l) as i64 <= rep_gap && cum[s_] - cum[l] <= rep_gap_bp { *me.last_mut().unwrap() = e_; } else { ms.push(s_); me.push(e_); }
                }
                let pi = ps[j]; let hh = h as i64;
                for (s_, e_) in ms.into_iter().zip(me) { let b = cum[e_] - cum[s_]; if b >= rep_min_bp { o.reps.push((pi, [pi as i64, hh, s_ as i64, e_ as i64, b])); } }
            }
            for &j in &keep { for &v in &ts[j] { let v = v as usize; let x = c[v];
                if x > 0 { if x == 1 { cnt1[v].fetch_add(1, Relaxed); } else { cntm[v].fetch_add(1, Relaxed); o.mh.push(v as i64); } c[v] = 0; } } }
            o.mh.sort_unstable();
        }
        o
    }));
    let d = PyDict::new_bound(py);
    let mut rel = vec![0i8; np_]; let mut pbp = vec![0i64; np_]; let mut reps_by: Vec<Vec<[i64; 5]>> = vec![Vec::new(); np_];
    let mut moff = vec![0i64; nh + 1]; let mut mvals: Vec<i64> = Vec::new(); let mut over = false;
    for (h, o) in outs.into_iter().enumerate() {
        for (pi, r) in o.rel { rel[pi] = r; }
        for (pi, b) in o.pbp { pbp[pi] = b; }
        for (pi, r) in o.reps { reps_by[pi].push(r); }
        mvals.extend_from_slice(&o.mh); moff[h + 1] = mvals.len() as i64; over |= o.seed_over;
    }
    let reps: Vec<i64> = reps_by.into_iter().flatten().flatten().collect();
    d.set_item("relation", rel.into_pyarray_bound(py))?; d.set_item("pbp", pbp.into_pyarray_bound(py))?;
    d.set_item("reps", reps.into_pyarray_bound(py))?;
    d.set_item("multi_off", moff.into_pyarray_bound(py))?; d.set_item("multi_vals", mvals.into_pyarray_bound(py))?;
    d.set_item("cnt1", unatom_i32(cnt1).into_pyarray_bound(py))?; d.set_item("cntm", unatom_i32(cntm).into_pyarray_bound(py))?;
    if use_seed {
        let ss: Vec<f64> = ssum.into_iter().map(|x| x.into_inner() as f64).collect(); let sc: Vec<f64> = scnt.into_iter().map(|x| x.into_inner() as f64).collect();
        d.set_item("ssum", ss.into_pyarray_bound(py))?; d.set_item("scnt", sc.into_pyarray_bound(py))?;
    }
    d.set_item("seed_over", over)?;
    Ok(d)
}

// ---------------------------------------------------------------- 2. 隣接の組（build_order の _ord_path ＋ _pair_count）

/// 各パスの強い錨の並び（向きを揃える）の隣接の組 (a, b) を数える。返す: orient（-1 = 裏返した）・組のキー a*(N+1)+b（昇順）・数
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn pairs<'py>(py: Python<'py>, ptok: &str, off: u64, p_off: PyReadonlyArray1<i64>, items: PyReadonlyArray1<i64>, phap: PyReadonlyArray1<i64>,
              strong: PyReadonlyArray1<bool>, anym: PyReadonlyArray1<bool>, multi_off: PyReadonlyArray1<i64>, multi_vals: PyReadonlyArray1<i64>,
              dcol: PyReadonlyArray1<i64>, threads: usize) -> PyResult<Bound<'py, PyDict>> {
    let p_off = p_off.as_slice()?; let items: Vec<usize> = items.as_slice()?.iter().map(|&x| x as usize).collect(); let phap = phap.as_slice()?;
    let strong = strong.as_slice()?; let anym = anym.as_slice()?; let mu = Multi { off: multi_off.as_slice()?, vals: multi_vals.as_slice()? }; let dcol = dcol.as_slice()?;
    let n1 = strong.len(); let np_ = p_off.len() - 1;
    let tk = Toks::open(ptok, off, p_off)?;
    let succ = atomics_i32(2 * n1, -1); let cnt = atomics_i32(2 * n1, 0); let ovf: Mutex<Vec<i64>> = Mutex::new(Vec::new());
    let flips: Vec<bool> = py.allow_threads(|| par_map(&items, threads, || (Vec::<i64>::new(), Vec::<i64>::new()), |st, buf, _k, pi| {
        tk.read(pi, buf); let h = phap[pi] as usize; let (s, lo) = (&mut st.0, &mut st.1);
        sel_nodes(buf, strong, anym, mu.of(h), true, s);
        if s.len() < 2 { return false; }
        let npos = s.windows(2).filter(|w| dcol[w[1] as usize] - dcol[w[0] as usize] > 0).count();
        let flip = (npos as f64) / ((s.len() - 1) as f64) < 0.5;
        if flip { s.reverse(); }
        for w in s.windows(2) {
            let (u, v) = (w[0] as usize, w[1] as i32);
            let mut done = false;
            for slot in 0..2 {
                let sl = &succ[2 * u + slot];
                let cur = sl.load(Relaxed);
                let cur = if cur == -1 { match sl.compare_exchange(-1, v, Relaxed, Relaxed) { Ok(_) => v, Err(x) => x } } else { cur };
                if cur == v { cnt[2 * u + slot].fetch_add(1, Relaxed); done = true; break; }
            }
            if !done { lo.push(u as i64 * n1 as i64 + v as i64); }
        }
        if !lo.is_empty() { ovf.lock().unwrap().append(lo); }   // パスごとに溢れを渡す（スレッドの状態は最後に捨てられるので）
        flip
    }));
    Ok({
        let d = PyDict::new_bound(py);
        let mut orient = vec![1i8; np_]; for (k, &pi) in items.iter().enumerate() { if flips[k] { orient[pi] = -1; } }
        d.set_item("orient", orient.into_pyarray_bound(py))?;
        let succ = unatom_i32(succ); let cnt = unatom_i32(cnt);
        let mut ov = ovf.into_inner().unwrap();
        let (keys, counts) = py.allow_threads(|| {
            ov.sort_unstable();
            let mut kv: Vec<(i64, i64)> = Vec::with_capacity(ov.len() / 2 + 16);
            let mut i = 0; while i < ov.len() { let mut j = i; while j < ov.len() && ov[j] == ov[i] { j += 1; } kv.push((ov[i], (j - i) as i64)); i = j; }
            for u in 0..n1 { for slot in 0..2 { let v = succ[2 * u + slot]; if v >= 0 { kv.push((u as i64 * n1 as i64 + v as i64, cnt[2 * u + slot] as i64)); } } }
            kv.sort_unstable_by_key(|x| x.0);
            let keys: Vec<i64> = kv.iter().map(|x| x.0).collect(); let counts: Vec<i64> = kv.iter().map(|x| x.1).collect();
            (keys, counts)
        });
        d.set_item("keys", keys.into_pyarray_bound(py))?; d.set_item("counts", counts.into_pyarray_bound(py))?;
        d
    })
}

// ---------------------------------------------------------------- 2b. 成分の挿入（_ci_path ＋ _comp_ins）・順序一貫（_worm_path）

#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn comp_ins<'py>(py: Python<'py>, ptok: &str, off: u64, p_off: PyReadonlyArray1<i64>, items: PyReadonlyArray1<i64>, phap: PyReadonlyArray1<i64>,
                 strong: PyReadonlyArray1<bool>, anym: PyReadonlyArray1<bool>, multi_off: PyReadonlyArray1<i64>, multi_vals: PyReadonlyArray1<i64>,
                 orient: PyReadonlyArray1<i8>, comp: PyReadonlyArray1<i64>, rank: PyReadonlyArray1<f64>, main: i64, threads: usize) -> PyResult<Bound<'py, PyDict>> {
    let p_off = p_off.as_slice()?; let items: Vec<usize> = items.as_slice()?.iter().map(|&x| x as usize).collect(); let phap = phap.as_slice()?;
    let strong = strong.as_slice()?; let anym = anym.as_slice()?; let mu = Multi { off: multi_off.as_slice()?, vals: multi_vals.as_slice()? };
    let orient = orient.as_slice()?; let comp = comp.as_slice()?; let rank = rank.as_slice()?;
    let tk = Toks::open(ptok, off, p_off)?;
    let res: Vec<(Vec<i64>, Vec<f64>)> = py.allow_threads(|| par_map(&items, threads, Vec::<i64>::new, |s, buf, _k, pi| {
        tk.read(pi, buf); sel_nodes(buf, strong, anym, mu.of(phap[pi] as usize), true, s);
        let (mut oc, mut ov) = (Vec::new(), Vec::new());
        if s.len() < 2 { return (oc, ov); }
        if orient[pi] < 0 { s.reverse(); }
        let (mut prev_other, mut prev_c) = (-1.0f64, -1i64);
        for &v in s.iter() {
            let c = comp[v as usize]; let r = rank[v as usize];
            if c != prev_c { if c != main && prev_c >= 0 && prev_c != c { oc.push(c); ov.push(if prev_other >= 0.0 { prev_other } else { r }); } prev_c = c; }
            if c == main { prev_other = r; }
        }
        (oc, ov)
    }));
    let (mut ic, mut iv) = (Vec::new(), Vec::new()); for (a, b) in res { ic.extend(a); iv.extend(b); }
    let d = PyDict::new_bound(py); d.set_item("ic", ic.into_pyarray_bound(py))?; d.set_item("iv", iv.into_pyarray_bound(py))?; Ok(d)
}

#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn worm<'py>(py: Python<'py>, ptok: &str, off: u64, p_off: PyReadonlyArray1<i64>, items: PyReadonlyArray1<i64>, phap: PyReadonlyArray1<i64>,
             strong: PyReadonlyArray1<bool>, anym: PyReadonlyArray1<bool>, multi_off: PyReadonlyArray1<i64>, multi_vals: PyReadonlyArray1<i64>,
             orient: PyReadonlyArray1<i8>, rank: PyReadonlyArray1<f64>, eps: f64, jj: f64, threads: usize) -> PyResult<Bound<'py, PyDict>> {
    let p_off = p_off.as_slice()?; let items: Vec<usize> = items.as_slice()?.iter().map(|&x| x as usize).collect(); let phap = phap.as_slice()?;
    let strong = strong.as_slice()?; let anym = anym.as_slice()?; let mu = Multi { off: multi_off.as_slice()?, vals: multi_vals.as_slice()? };
    let orient = orient.as_slice()?; let rank = rank.as_slice()?; let n1 = strong.len();
    let tk = Toks::open(ptok, off, p_off)?;
    let (njump, nseen) = (atomics_i32(n1, 0), atomics_i32(n1, 0));
    py.allow_threads(|| par_map(&items, threads, || (Vec::<i64>::new(), Vec::<bool>::new()), |st, buf, _k, pi| {
        tk.read(pi, buf); let (s, jp) = (&mut st.0, &mut st.1); sel_nodes(buf, strong, anym, mu.of(phap[pi] as usize), true, s);
        if s.len() < 3 { return; }
        if orient[pi] < 0 { s.reverse(); }
        jp.clear(); jp.resize(s.len(), false);
        for k in 0..s.len() - 1 { let d = rank[s[k + 1] as usize] - rank[s[k] as usize]; if d < -eps || d.abs() > jj { jp[k + 1] = true; jp[k] = true; } }
        for k in 0..s.len() { let v = s[k] as usize; if jp[k] { njump[v].fetch_add(1, Relaxed); } nseen[v].fetch_add(1, Relaxed); }
    }));
    let d = PyDict::new_bound(py); d.set_item("njump", unatom_i32(njump).into_pyarray_bound(py))?; d.set_item("nseen", unatom_i32(nseen).into_pyarray_bound(py))?; Ok(d)
}

// ---------------------------------------------------------------- 3. 補間（_interp_path）。和は Python と同じ順に足す

#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn interp<'py>(py: Python<'py>, ptok: &str, off: u64, p_off: PyReadonlyArray1<i64>, items: PyReadonlyArray1<i64>, phap: PyReadonlyArray1<i64>,
               strong: PyReadonlyArray1<bool>, cand: PyReadonlyArray1<bool>, anym: PyReadonlyArray1<bool>, multi_off: PyReadonlyArray1<i64>, multi_vals: PyReadonlyArray1<i64>,
               rank: PyReadonlyArray1<f64>, interp_gap: f64, batch_tok: i64, threads: usize) -> PyResult<Bound<'py, PyDict>> {
    let p_off = p_off.as_slice()?; let items: Vec<usize> = items.as_slice()?.iter().map(|&x| x as usize).collect(); let phap = phap.as_slice()?;
    let strong = strong.as_slice()?; let cand = cand.as_slice()?; let anym = anym.as_slice()?; let mu = Multi { off: multi_off.as_slice()?, vals: multi_vals.as_slice()? };
    let rank = rank.as_slice()?; let n1 = strong.len();
    let tk = Toks::open(ptok, off, p_off)?;
    let mut sum_pos = vec![0f64; n1]; let mut sum_sq = vec![0f64; n1]; let mut npos = vec![0i32; n1]; let mut nall = vec![0i32; n1];
    let mut mn = vec![f64::INFINITY; n1]; let mut mx = vec![f64::NEG_INFINITY; n1];
    py.allow_threads(|| {
        let mut i0 = 0;
        while i0 < items.len() {
            let mut i1 = i0; let mut w = 0i64;
            while i1 < items.len() && (i1 == i0 || w < batch_tok) { w += tk.ntok(items[i1]) as i64; i1 += 1; }
            let res: Vec<(Vec<i32>, Vec<f64>, Vec<bool>)> = par_map(&items[i0..i1], threads, || (Vec::<usize>::new(), Vec::<usize>::new()), |st, t, _k, pi| {
                tk.read(pi, t); let mh = mu.of(phap[pi] as usize); let (si, ci) = (&mut st.0, &mut st.1); si.clear(); ci.clear();
                for (k, &v) in t.iter().enumerate() { let v = v as usize; if is_multi(v, anym, mh) { continue; } if strong[v] { si.push(k); } if cand[v] { ci.push(k); } }
                let (mut nodes, mut pos, mut near) = (Vec::new(), Vec::new(), Vec::new());
                if si.len() < 2 || ci.is_empty() { return (nodes, pos, near); }
                let (sfirst, slast) = (si[0], si[si.len() - 1]);
                for &c in ci.iter() {
                    if !(c > sfirst && c < slast) { continue; }
                    let j = si.partition_point(|&x| x < c);
                    let j0 = if j == 0 { 0 } else { j - 1 }.min(si.len() - 1); let j1 = j.min(si.len() - 1);
                    let (a0, a1) = (si[j0], si[j1]); let (r0, r1) = (rank[t[a0] as usize], rank[t[a1] as usize]);
                    let f = if a1 > a0 { (c as i64 - a0 as i64) as f64 / ((a1 as i64 - a0 as i64).max(1)) as f64 } else { 0.5 };
                    nodes.push(t[c]); pos.push(r0 + f * (r1 - r0)); near.push(if interp_gap > 0.0 { (r1 - r0).abs() <= interp_gap } else { true });
                }
                (nodes, pos, near)
            });
            for (nodes, pos, near) in res {
                for k in 0..nodes.len() { let v = nodes[k] as usize; let p = pos[k]; if p < mn[v] { mn[v] = p; } if p > mx[v] { mx[v] = p; } nall[v] += 1; }
                for k in 0..nodes.len() { if near[k] { let v = nodes[k] as usize; let p = pos[k]; sum_pos[v] += p; sum_sq[v] += p * p; npos[v] += 1; } }
            }
            i0 = i1;
        }
    });
    let d = PyDict::new_bound(py);
    d.set_item("sum_pos", sum_pos.into_pyarray_bound(py))?; d.set_item("sum_sq", sum_sq.into_pyarray_bound(py))?; d.set_item("npos", npos.into_pyarray_bound(py))?;
    d.set_item("nall", nall.into_pyarray_bound(py))?; d.set_item("mn", mn.into_pyarray_bound(py))?; d.set_item("mx", mx.into_pyarray_bound(py))?;
    Ok(d)
}

// ---------------------------------------------------------------- 3b. 挿入片の置き直し（_reloc_path）

/// items の各パスの (nseg, xmin, xmax, segs, recs)。返す配列は items の順に連結（off で区切る）
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn reloc<'py>(py: Python<'py>, ptok: &str, off: u64, p_off: PyReadonlyArray1<i64>, items: PyReadonlyArray1<i64>, phap: PyReadonlyArray1<i64>,
              strong: PyReadonlyArray1<bool>, anym: PyReadonlyArray1<bool>, multi_off: PyReadonlyArray1<i64>, multi_vals: PyReadonlyArray1<i64>,
              x: PyReadonlyArray1<i64>, min_b: i64, reloc_min: i64, eps: i64, jj: i64, threads: usize) -> PyResult<Bound<'py, PyDict>> {
    let p_off = p_off.as_slice()?; let items: Vec<usize> = items.as_slice()?.iter().map(|&x| x as usize).collect(); let phap = phap.as_slice()?;
    let strong = strong.as_slice()?; let anym = anym.as_slice()?; let mu = Multi { off: multi_off.as_slice()?, vals: multi_vals.as_slice()? }; let xa = x.as_slice()?;
    let tk = Toks::open(ptok, off, p_off)?;
    type R = (i64, i64, i64, Vec<[i64; 2]>, Vec<(i64, i64, f64, i64)>);
    let res: Vec<R> = py.allow_threads(|| par_map(&items, threads, || (Vec::<i64>::new(), Vec::<i64>::new(), Vec::<i8>::new()), |st, buf, _k, pi| {
        tk.read(pi, buf); let (xv, cuts, kinds) = (&mut st.0, &mut st.1, &mut st.2);
        sel_x(buf, strong, anym, mu.of(phap[pi] as usize), true, xa, xv);
        if xv.is_empty() { return (0, 1i64 << 62, -1, Vec::new(), Vec::new()); }
        let (xmin, xmax) = (*xv.iter().min().unwrap(), *xv.iter().max().unwrap());
        if (xv.len() as i64) < reloc_min { return (0, xmin, xmax, Vec::new(), Vec::new()); }
        segment(xv, eps, jj, &[], cuts, kinds);
        let mut bnd = vec![0usize]; bnd.extend(cuts.iter().map(|&c| c as usize)); bnd.push(xv.len());
        let big: Vec<(usize, usize)> = (0..bnd.len() - 1).filter(|&i| (bnd[i + 1] - bnd[i]) as i64 >= min_b).map(|i| (bnd[i], bnd[i + 1])).collect();
        let nseg = big.iter().filter(|&&(s, e)| (e - s) as i64 >= reloc_min).count() as i64;
        let mm = |s: usize, e: usize| (*xv[s..e].iter().min().unwrap(), *xv[s..e].iter().max().unwrap());
        let segs: Vec<[i64; 2]> = big.iter().map(|&(s, e)| { let (a, b) = mm(s, e); [a, b] }).collect();
        let mut recs = Vec::new();
        for j in 0..big.len() {
            let (bs, be) = big[j]; let (lo, hi) = mm(bs, be); let db: i64 = if xv[be - 1] >= xv[bs] { 1 } else { -1 };
            let (pnt, dn);
            if db > 0 { if j == 0 { continue; } let (ns, ne) = big[j - 1]; pnt = xv[ne - 1]; dn = if xv[ne - 1] >= xv[ns] { 1 } else { -1 }; }
            else { if j + 1 >= big.len() { continue; } let (ns, ne) = big[j + 1]; pnt = xv[ns]; dn = if xv[ne - 1] >= xv[ns] { 1 } else { -1 }; }
            if lo - 5 * jj <= pnt && pnt <= hi + 5 * jj { continue; }
            recs.push((lo, hi, pnt as f64 + if dn > 0 { 0.5 } else { -0.5 }, db * dn));
        }
        (nseg, xmin, xmax, segs, recs)
    }));
    let d = PyDict::new_bound(py);
    let mut nseg = Vec::new(); let mut xmn = Vec::new(); let mut xmx = Vec::new(); let mut soff = vec![0i64]; let mut segs = Vec::new(); let mut roff = vec![0i64];
    let (mut rlo, mut rhi, mut rpnt, mut rrel) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for (n, a, b, sg, rc) in res {
        nseg.push(n); xmn.push(a); xmx.push(b);
        for s in sg { segs.push(s[0]); segs.push(s[1]); } soff.push(segs.len() as i64 / 2);
        for r in rc { rlo.push(r.0); rhi.push(r.1); rpnt.push(r.2); rrel.push(r.3); } roff.push(rlo.len() as i64);
    }
    for (k, v) in [("nseg", nseg), ("xmin", xmn), ("xmax", xmx), ("seg_off", soff), ("segs", segs), ("rec_off", roff), ("rec_lo", rlo), ("rec_hi", rhi), ("rec_rel", rrel)] { d.set_item(k, v.into_pyarray_bound(py))?; }
    d.set_item("rec_pnt", rpnt.into_pyarray_bound(py))?;
    Ok(d)
}

// ---------------------------------------------------------------- 並べ直しの採点（_f1_path）・連なりの切れ目（_cp）

/// items の各パスの f1: 錨の数・x の最小・最大・切れ目（fold なしの segment）の位置・種類・x
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn f1<'py>(py: Python<'py>, ptok: &str, off: u64, p_off: PyReadonlyArray1<i64>, items: PyReadonlyArray1<i64>, phap: PyReadonlyArray1<i64>,
           anchor: PyReadonlyArray1<bool>, anym: PyReadonlyArray1<bool>, multi_off: PyReadonlyArray1<i64>, multi_vals: PyReadonlyArray1<i64>, need_once: bool,
           x: PyReadonlyArray1<i64>, eps: i64, jj: i64, threads: usize) -> PyResult<Bound<'py, PyDict>> {
    let p_off = p_off.as_slice()?; let items: Vec<usize> = items.as_slice()?.iter().map(|&x| x as usize).collect(); let phap = phap.as_slice()?;
    let anchor = anchor.as_slice()?; let anym = anym.as_slice()?; let mu = Multi { off: multi_off.as_slice()?, vals: multi_vals.as_slice()? }; let xa = x.as_slice()?;
    let tk = Toks::open(ptok, off, p_off)?;
    type R = (i64, i64, i64, Vec<i64>, Vec<i8>, Vec<i64>);
    let res: Vec<R> = py.allow_threads(|| par_map(&items, threads, || Vec::<i64>::new(), |xv, buf, _k, pi| {
        tk.read(pi, buf); sel_x(buf, anchor, anym, mu.of(phap[pi] as usize), need_once, xa, xv);
        if xv.is_empty() { return (0, 0, -1, Vec::new(), Vec::new(), Vec::new()); }
        let (mut cuts, mut kinds) = (Vec::new(), Vec::new()); segment(xv, eps, jj, &[], &mut cuts, &mut kinds);
        let xc: Vec<i64> = cuts.iter().map(|&c| xv[c as usize]).collect();
        (xv.len() as i64, *xv.iter().min().unwrap(), *xv.iter().max().unwrap(), cuts, kinds, xc)
    }));
    let d = PyDict::new_bound(py);
    let (mut n, mut xmn, mut xmx, mut coff, mut cuts, mut kinds, mut xc) = (Vec::new(), Vec::new(), Vec::new(), vec![0i64], Vec::new(), Vec::new(), Vec::new());
    for (a, b, c, cu, ki, x_) in res { n.push(a); xmn.push(b); xmx.push(c); cuts.extend(cu); kinds.extend(ki); xc.extend(x_); coff.push(cuts.len() as i64); }
    for (k, v) in [("n", n), ("xmin", xmn), ("xmax", xmx), ("cut_off", coff), ("cuts", cuts), ("xc", xc)] { d.set_item(k, v.into_pyarray_bound(py))?; }
    d.set_item("kinds", kinds.into_pyarray_bound(py))?;
    Ok(d)
}

/// 3e の連なりの切れ目（_cp）: パスの錨の並び（向きを揃える）で、cuts の区間をまたぐ隣どうしの組 (U, V)。パスの順に連結
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn cut_pairs<'py>(py: Python<'py>, ptok: &str, off: u64, p_off: PyReadonlyArray1<i64>, items: PyReadonlyArray1<i64>, phap: PyReadonlyArray1<i64>,
                  strong: PyReadonlyArray1<bool>, anym: PyReadonlyArray1<bool>, multi_off: PyReadonlyArray1<i64>, multi_vals: PyReadonlyArray1<i64>, need_once: bool,
                  orient: PyReadonlyArray1<i8>, x: PyReadonlyArray1<i64>, cuts: PyReadonlyArray1<i64>, threads: usize) -> PyResult<Bound<'py, PyDict>> {
    let p_off = p_off.as_slice()?; let items: Vec<usize> = items.as_slice()?.iter().map(|&x| x as usize).collect(); let phap = phap.as_slice()?;
    let strong = strong.as_slice()?; let anym = anym.as_slice()?; let mu = Multi { off: multi_off.as_slice()?, vals: multi_vals.as_slice()? };
    let orient = orient.as_slice()?; let xa = x.as_slice()?; let cuts = cuts.as_slice()?;
    let tk = Toks::open(ptok, off, p_off)?;
    let res: Vec<(Vec<i64>, Vec<i64>)> = py.allow_threads(|| par_map(&items, threads, Vec::<i64>::new, |s, buf, _k, pi| {
        tk.read(pi, buf); sel_nodes(buf, strong, anym, mu.of(phap[pi] as usize), need_once, s);
        let (mut u, mut v) = (Vec::new(), Vec::new());
        if s.len() < 2 { return (u, v); }
        if orient[pi] < 0 { s.reverse(); }
        let ci = |nd: i64| cuts.partition_point(|&c| c <= xa[nd as usize]);
        let mut prev = ci(s[0]);
        for k in 1..s.len() { let c = ci(s[k]); if c != prev { u.push(s[k - 1]); v.push(s[k]); } prev = c; }
        (u, v)
    }));
    let (mut u, mut v) = (Vec::new(), Vec::new()); for (a, b) in res { u.extend(a); v.extend(b); }
    let d = PyDict::new_bound(py); d.set_item("u", u.into_pyarray_bound(py))?; d.set_item("v", v.into_pyarray_bound(py))?; Ok(d)
}

// ---------------------------------------------------------------- 4. 通過（_trav_path）

fn add_segs(pi: usize, h: i64, vi: &[usize], xv: &[i64], cuts: &[i64], fill: i64, min_anchors: i64, cum: &[i64], segs: &mut Vec<[i64; 12]>) {
    let n = vi.len();
    let mut st = vec![0usize]; st.extend(cuts.iter().map(|&c| c as usize));
    let mut en: Vec<usize> = cuts.iter().map(|&c| c as usize).collect(); en.push(n);
    for (s0, e0) in st.into_iter().zip(en) {
        if ((e0 as i64) - (s0 as i64)) < min_anchors { continue; }
        let (i0, i1) = (vi[s0], vi[e0 - 1]);
        let x0 = *xv[s0..e0].iter().min().unwrap(); let x1 = *xv[s0..e0].iter().max().unwrap();
        let d = (xv[e0 - 1] - xv[s0]).signum(); let d = if d == 0 { 1 } else { d };
        segs.push([pi as i64, h, i0 as i64, i1 as i64, x0, x1, d, 0, (e0 - s0) as i64, cum[i1 + 1] - cum[i0], cum[i0], fill]);
    }
}

/// items（除外していないパス）の通過の片・コピーの重なり・単調性の違反の着地点。trav_build.py の _trav_path と同じ値
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn trav_segs<'py>(py: Python<'py>, ptok: &str, off: u64, p_off: PyReadonlyArray1<i64>, items: PyReadonlyArray1<i64>, phap: PyReadonlyArray1<i64>,
                  anchor: PyReadonlyArray1<bool>, hasx: PyReadonlyArray1<bool>, anym: PyReadonlyArray1<bool>, multi_off: PyReadonlyArray1<i64>, multi_vals: PyReadonlyArray1<i64>, need_once: bool,
                  x: PyReadonlyArray1<i64>, bp: PyReadonlyArray1<i64>, fold: PyReadonlyArray1<bool>, eps: i64, jj: i64, min_anchors: i64, gap_fill: bool, threads: usize) -> PyResult<Bound<'py, PyDict>> {
    let p_off = p_off.as_slice()?; let items: Vec<usize> = items.as_slice()?.iter().map(|&x| x as usize).collect(); let phap = phap.as_slice()?;
    let anchor = anchor.as_slice()?; let hasx = hasx.as_slice()?; let anym = anym.as_slice()?; let mu = Multi { off: multi_off.as_slice()?, vals: multi_vals.as_slice()? };
    let xa_ = x.as_slice()?; let bp = bp.as_slice()?; let fold = fold.as_slice()?;
    let tk = Toks::open(ptok, off, p_off)?;
    type R = (Vec<[i64; 12]>, Vec<[i64; 10]>, Vec<i64>);
    let res: Vec<R> = py.allow_threads(|| par_map(&items, threads, || (), |_st, t, _k, pi| {
        tk.read(pi, t); let h = phap[pi]; let mh = mu.of(h as usize); let n = t.len();
        let mok: Vec<bool> = t.iter().map(|&v| !(need_once && is_multi(v as usize, anym, mh))).collect();
        let xs: Vec<i64> = (0..n).map(|k| { let v = t[k] as usize; if anchor[v] && mok[k] { xa_[v] } else { -1 } }).collect();
        let vi: Vec<usize> = (0..n).filter(|&k| xs[k] >= 0).collect();
        let mut cum = vec![0i64; n + 1]; for k in 0..n { cum[k + 1] = cum[k] + bp[t[k] as usize]; }
        let mut segs: Vec<[i64; 12]> = Vec::new(); let mut brk = Vec::new(); let (mut cuts, mut kinds) = (Vec::new(), Vec::new());
        if vi.len() as i64 >= min_anchors {
            let xv: Vec<i64> = vi.iter().map(|&k| xs[k]).collect(); segment(&xv, eps, jj, fold, &mut cuts, &mut kinds);
            for (c, &kd) in cuts.iter().zip(kinds.iter()) { if kd == 1 { brk.push(xv[*c as usize]); } }
            add_segs(pi, h, &vi, &xv, &cuts, 0, min_anchors, &cum, &mut segs);
        }
        if gap_fill {
            let xg_all: Vec<i64> = (0..n).map(|k| { let v = t[k] as usize; if hasx[v] && mok[k] { xa_[v] } else { -1 } }).collect();
            let va: Vec<usize> = (0..n).filter(|&k| xg_all[k] >= 0).collect();
            if va.len() as i64 >= min_anchors {
                let mut ins = vec![0i32; n + 1]; for sg in &segs { ins[sg[2] as usize] += 1; ins[sg[3] as usize + 1] -= 1; }
                let mut inside = vec![false; n]; let mut acc = 0i32; for k in 0..n { acc += ins[k]; inside[k] = acc > 0; }
                let vg: Vec<usize> = va.iter().copied().filter(|&k| !inside[k]).collect();
                if vg.len() as i64 >= min_anchors {
                    let mut ci = vec![0i64; n]; let mut c = 0i64; for k in 0..n { if inside[k] { c += 1; } ci[k] = c; }
                    let mut g0 = 0usize;
                    for g in 1..=vg.len() {
                        if g < vg.len() && ci[vg[g]] == ci[vg[g - 1]] { continue; }
                        if (g - g0) as i64 >= min_anchors {
                            let vv = &vg[g0..g]; let xg: Vec<i64> = vv.iter().map(|&k| xg_all[k]).collect();
                            let (mut cg, mut kg) = (Vec::new(), Vec::new()); segment(&xg, eps, jj, fold, &mut cg, &mut kg);
                            add_segs(pi, h, vv, &xg, &cg, 1, min_anchors, &cum, &mut segs);
                        }
                        g0 = g;
                    }
                }
            }
            segs.sort_by_key(|sg| sg[2]);   // 安定な並べ替え（Python の list.sort と同じ）
        }
        // コピー番号
        let mut byx: Vec<usize> = (0..segs.len()).filter(|&i| segs[i][11] == 0).collect(); byx.sort_by_key(|&i| segs[i][4]);
        let mut groups: Vec<(i64, i64, Vec<usize>)> = Vec::new();
        for &i in &byx {
            let (x0, x1) = (segs[i][4], segs[i][5]);
            let g = groups.iter().position(|gg| { let ov = gg.1.min(x1) - gg.0.max(x0); (ov as f64) >= 0.5 * ((x1 - x0).min(gg.1 - gg.0) as f64) });
            match g { None => groups.push((x0, x1, vec![i])), Some(q) => { let gg = &mut groups[q]; gg.0 = gg.0.min(x0); gg.1 = gg.1.max(x1); gg.2.push(i); } }
        }
        let mut cps: Vec<[i64; 10]> = Vec::new();
        for gg in &groups {
            if gg.2.len() < 2 { continue; }
            let mut mem = gg.2.clone(); mem.sort_by_key(|&i| segs[i][2]);
            for (c, &i) in mem.iter().enumerate() { segs[i][7] = c as i64 + 1; }
            for ai in 0..mem.len() { for bi in ai + 1..mem.len() {
                let (aa, bb) = (segs[mem[ai]], segs[mem[bi]]); let (xo0, xo1) = (aa[4].max(bb[4]), aa[5].min(bb[5]));
                if xo1 - xo0 + 1 < min_anchors { continue; }
                let span = |sg: &[i64; 12]| { let (mut lo, mut hi) = (i64::MAX, i64::MIN);
                    for k in sg[2]..=sg[3] { let xx = xs[k as usize]; if xx >= xo0 && xx <= xo1 { lo = lo.min(k); hi = hi.max(k); } }
                    if lo == i64::MAX { (sg[2], sg[2]) } else { (lo, hi) } };
                let (sa, sb) = (span(&aa), span(&bb));
                cps.push([pi as i64, h, xo0, xo1, sa.0, sa.1, sb.0, sb.1, cum[sa.1 as usize + 1] - cum[sa.0 as usize], cum[sb.1 as usize + 1] - cum[sb.0 as usize]]);
            } }
        }
        (segs, cps, brk)
    }));
    let d = PyDict::new_bound(py);
    let (mut sg, mut so, mut cp, mut co, mut bx, mut bo) = (Vec::new(), vec![0i64], Vec::new(), vec![0i64], Vec::new(), vec![0i64]);
    for (a, b, c) in res { for r in a { sg.extend_from_slice(&r); } so.push(sg.len() as i64 / 12); for r in b { cp.extend_from_slice(&r); } co.push(cp.len() as i64 / 10); bx.extend(c); bo.push(bx.len() as i64); }
    for (k, v) in [("segs", sg), ("seg_off", so), ("cps", cp), ("cp_off", co), ("brk", bx), ("brk_off", bo)] { d.set_item(k, v.into_pyarray_bound(py))?; }
    Ok(d)
}

#[pymodule]
fn trav_core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(stage1, m)?)?;
    m.add_function(wrap_pyfunction!(pairs, m)?)?;
    m.add_function(wrap_pyfunction!(comp_ins, m)?)?;
    m.add_function(wrap_pyfunction!(worm, m)?)?;
    m.add_function(wrap_pyfunction!(interp, m)?)?;
    m.add_function(wrap_pyfunction!(reloc, m)?)?;
    m.add_function(wrap_pyfunction!(f1, m)?)?;
    m.add_function(wrap_pyfunction!(cut_pairs, m)?)?;
    m.add_function(wrap_pyfunction!(trav_segs, m)?)?;
    m.add("FORMAT", 1)?;
    Ok(())
}
