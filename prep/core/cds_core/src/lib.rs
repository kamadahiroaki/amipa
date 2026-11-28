//! cds_core — 遺伝子の写しの CDS を組み立てて比べる hot path（2026-11-21、seqio）。
//!
//! 参照実装は prep/amipa_prep/genelof_build.py（cds_extract.assemble・summarize）と genevar_build.py
//! （PathCtx・build_cds・extend3・ref_cds・do_A・do_B・do_Aown・align・_nw・classify）。**出力は Python と同一**であること
//! （`--py` で Python の経路を通して比べる）。どの写し × 親を比べるか・判定しない条件・9 割の判定・出力の組み立ては Python のまま。
//!
//! パスのトークン（p_tok.npy、int32）と向き（p_ori.npy、uint8）はここで pread する（Python の PathReader・PathCtx と同じ区間を同じ順に）。
//! s_seq・s_seq_off・inv・s_bp は Python が読んだ numpy の配列をそのまま借りる。

use numpy::ndarray::Array2;
use numpy::{IntoPyArray, PyArray1, PyArray2, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::exceptions::PyRuntimeError;
use pyo3::prelude::*;
use std::fs::File;
use std::os::unix::fs::FileExt;
use std::time::Instant;

fn err<E: std::fmt::Display>(ctx: &str, e: E) -> PyErr {
    PyRuntimeError::new_err(format!("{ctx}: {e}"))
}

// ── 表 ─────────────────────────────────────────────────────────────────────
const AAS: &[u8; 64] = b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
const STOP: u8 = b'*';
fn up(c: u8) -> u8 {
    if c.is_ascii_lowercase() { c - 32 } else { c }
}
fn comp(c: u8) -> u8 {
    match c {
        b'A' => b'T', b'C' => b'G', b'G' => b'C', b'T' => b'A', b'N' => b'N',
        b'a' => b't', b'c' => b'g', b'g' => b'c', b't' => b'a', b'n' => b'n',
        _ => c,
    }
}
fn code(c: u8) -> u8 {
    match c { b'T' => 0, b'C' => 1, b'A' => 2, b'G' => 3, _ => 4 }
}
/// genevar_build.translate / genelof の summarize と同じ（N などを含むコドンは X、Sec なら TGA は U）
fn translate(sq: &[u8], sec: bool) -> Vec<u8> {
    let nc = sq.len() / 3;
    let mut out = Vec::with_capacity(nc);
    for i in 0..nc {
        let (a, b, c) = (code(sq[3 * i]), code(sq[3 * i + 1]), code(sq[3 * i + 2]));
        if a == 4 || b == 4 || c == 4 { out.push(b'X'); continue; }
        let k = (a as usize) * 16 + (b as usize) * 4 + c as usize;
        out.push(if sec && k == 0 * 16 + 3 * 4 + 2 { b'U' } else { AAS[k] });
    }
    out
}
/// 11-28: コドン（code の 3 つ）の中で事象の原因の塩基の添字。違う塩基が 2 つ以上なら、その 1 塩基だけを参照のコドンに入れて
/// 株のアミノ酸（終止を含む）になるものを先に。無ければ最初に違う塩基（genevar_build._cause_q と同じ）
fn cause_q(rc: &[u8; 3], hc: &[u8; 3], h_: i64) -> i64 {
    let qs: Vec<usize> = (0..3).filter(|&q| rc[q] != hc[q]).collect();
    if qs.len() > 1 {
        for &q in &qs {
            let mut x = *rc; x[q] = hc[q];
            if AAS[(x[0] as usize) * 16 + (x[1] as usize) * 4 + x[2] as usize] as i64 == h_ { return q as i64; }
        }
    }
    qs.first().map(|&q| q as i64).unwrap_or(0)
}
fn is_start(cds: &[u8], t11: bool) -> bool {
    if cds.len() < 3 { return false; }
    let s = &cds[..3];
    let base: [&[u8]; 3] = [b"ATG", b"GTG", b"TTG"];
    let alt: [&[u8]; 4] = [b"CTG", b"ATT", b"ATC", b"ATA"];
    base.iter().any(|x| *x == s) || (t11 && alt.iter().any(|x| *x == s))
}

// ── パスのファイル ───────────────────────────────────────────────────────────
struct Paths {
    tok: File,
    tok_off: u64,
    ori: File,
    ori_off: u64,
    n: i64,
}
impl Paths {
    fn open(tok: &str, tok_off: u64, ori: &str, ori_off: u64, n: i64) -> PyResult<Self> {
        Ok(Paths { tok: File::open(tok).map_err(|e| err(tok, e))?, tok_off, ori: File::open(ori).map_err(|e| err(ori, e))?, ori_off, n })
    }
    fn pread(f: &File, pos: u64, buf: &mut [u8]) -> PyResult<()> {
        let mut got = 0usize;
        while got < buf.len() {
            let k = f.read_at(&mut buf[got..], pos + got as u64).map_err(|e| err("pread", e))?;
            if k == 0 { return Err(err("pread", format!("短い読み（{got}/{}）", buf.len()))); }
            got += k;
        }
        Ok(())
    }
    /// ファイルの中のトークン位置 [a, b)（[0, n) に切る）。PathReader.read と同じ
    fn read(&self, a: i64, b: i64) -> PyResult<(Vec<i64>, Vec<u8>)> {
        let a = a.max(0);
        let b = b.min(self.n);
        if b <= a { return Ok((vec![], vec![])); }
        let k = (b - a) as usize;
        let mut tb = vec![0u8; k * 4];
        Self::pread(&self.tok, self.tok_off + a as u64 * 4, &mut tb)?;
        let mut ori = vec![0u8; k];
        Self::pread(&self.ori, self.ori_off + a as u64, &mut ori)?;
        let tok = tb.chunks_exact(4).map(|c| i32::from_le_bytes([c[0], c[1], c[2], c[3]]) as i64).collect();
        Ok((tok, ori))
    }
}

#[derive(Clone, Copy)]
struct Seqs<'a> {
    s_seq: &'a [u8],
    s_off: &'a [i64],
    inv: &'a [i64],
}
impl<'a> Seqs<'a> {
    /// トークン → (配列の始まり, 終わり, 見つかったか)
    fn span(&self, t: i64) -> Option<(i64, i64, bool)> {
        if t < 0 || t as usize >= self.inv.len() { return None; }
        let si = self.inv[t as usize];
        if si < 0 { return Some((0, 0, false)); }
        let si = si as usize;
        if si + 1 >= self.s_off.len() { return None; }
        Some((self.s_off[si], self.s_off[si + 1], true))
    }
    fn at(&self, idx: i64) -> u8 {
        let n = self.s_seq.len() as i64;
        self.s_seq[idx.clamp(0, (n - 1).max(0)) as usize]
    }
}

// ── genelof（cds_extract.assemble・seg_seq と genelof_build.summarize） ────────────
/// python の a[s:e]（s, e は 0 以上）
fn pyslice(len: i64, s: i64, e: i64) -> (usize, usize) {
    let s = s.clamp(0, len);
    let e = e.clamp(0, len);
    if e <= s { (s as usize, s as usize) } else { (s as usize, e as usize) }
}

/// seg_seq: トークン [s0, e0)（区間の中の位置）の配列。None は片が空
fn seg_seq(sq: &Seqs, tok: &[i64], ori: &[u8], s0: i64, e0: i64, so: i64, eo: i64) -> Result<Option<Vec<u8>>, String> {
    let (a, b) = pyslice(tok.len() as i64, s0, e0);
    let tk = &tok[a..b];
    let oo = &ori[a..b];
    let n = tk.len();
    if n == 0 { return Ok(None); }
    let mut sp = Vec::with_capacity(n);
    for &t in tk {
        sp.push(sq.span(t).ok_or_else(|| format!("トークン {t} が配列の索引の外"))?);
    }
    let len_of = |x: &(i64, i64, bool)| if x.2 { x.1 - x.0 } else { 1 };
    let mut so = so;
    let mut eo = eo;
    if oo[0] == 0 { so = len_of(&sp[0]) - 1 - so; }
    if oo[n - 1] == 0 { eo = len_of(&sp[n - 1]) - 1 - eo; }
    let mut out: Vec<u8> = Vec::new();
    for (k, x) in sp.iter().enumerate() {
        if !x.2 { out.push(b'N'); continue; }
        if oo[k] != 0 {
            for p in x.0..x.1 { out.push(sq.at(p)); }
        } else {
            for p in (x.0..x.1).rev() { out.push(comp(sq.at(p))); }
        }
    }
    let tot = out.len() as i64;
    let last0 = tot - len_of(&sp[n - 1]);
    let (s, e) = if n > 1 { pyslice(tot, so.max(0), last0 + eo.max(0) + 1) } else { pyslice(tot, so.max(0), eo.max(0) + 1) };
    Ok(Some(out[s..e].to_vec()))
}

/// 1 つの仕事（写し × 親）。rows は (s0, e0, so, eo)（パスの中の位置）
fn assemble(sq: &Seqs, rows: &[[i64; 4]], tok: &[i64], ori: &[u8], lo: i64, minus: bool) -> Result<(Option<Vec<u8>>, i64), String> {
    let mut keyed: Vec<(i64, i64, usize)> = Vec::with_capacity(rows.len());
    for (i, r) in rows.iter().enumerate() {
        let s0 = r[0] - lo;
        if s0 < 0 || s0 as usize >= tok.len() { return Err(format!("index {s0} is out of bounds for axis 0 with size {}", tok.len())); }
        let t = tok[s0 as usize];
        let x = sq.span(t).ok_or_else(|| format!("トークン {t} が配列の索引の外"))?;
        let l0 = if x.2 { x.1 - x.0 } else { 1 };
        let eff = if ori[s0 as usize] != 0 { r[2] } else { l0 - 1 - r[2] };
        keyed.push((r[0], eff, i));
    }
    keyed.sort_by(|p, q| (p.0, p.1).cmp(&(q.0, q.1)));   // 安定（np.lexsort と同じ）
    let mut cds: Vec<u8> = Vec::new();
    let mut np_ = 0i64;
    for &(_, _, i) in &keyed {
        let r = rows[i];
        if let Some(s) = seg_seq(sq, tok, ori, r[0] - lo, r[1] - lo, r[2], r[3])? {
            if !s.is_empty() { cds.extend(s.iter().map(|&c| up(c))); np_ += 1; }
        }
    }
    if np_ == 0 { return Ok((None, 0)); }
    if minus { cds.reverse(); for c in cds.iter_mut() { *c = comp(*c); } }
    Ok((Some(cds), np_))
}

/// 仕事の塊（groups の番号）を threads 本のスレッドで。塊は大きい順に配り（weight）、結果は塊の番号の順に返す。
/// 11-25 genes-down: genelof・genevar の仕事はパスごとに独立（同じパスの中は順に）なので、パスの塊ごとに並列にしてよい（出力は 1 本のときと同じ）
fn par_groups<T: Send, F: Fn(usize) -> T + Sync>(ng: usize, weight: &[usize], threads: usize, f: F) -> Vec<T> {
    let threads = threads.max(1).min(ng.max(1));
    if threads <= 1 {
        return (0..ng).map(&f).collect();
    }
    let mut order: Vec<usize> = (0..ng).collect();
    order.sort_by(|&a, &b| weight[b].cmp(&weight[a]).then(a.cmp(&b)));
    let next = std::sync::atomic::AtomicUsize::new(0);
    let mut parts: Vec<Vec<(usize, T)>> = Vec::new();
    std::thread::scope(|sc| {
        let hs: Vec<_> = (0..threads).map(|_| sc.spawn(|| {
            let mut mine = Vec::new();
            loop {
                let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                if i >= ng { break; }
                let g = order[i];
                mine.push((g, f(g)));
            }
            mine
        })).collect();
        for h in hs { parts.push(h.join().expect("スレッドが落ちた")); }
    });
    let mut out: Vec<Option<T>> = (0..ng).map(|_| None).collect();
    for p in parts { for (g, t) in p { out[g] = Some(t); } }
    out.into_iter().map(|x| x.unwrap()).collect()
}

/// genelof の 1 仕事の結果
#[derive(Default)]
struct LofRes { st: u8, l: i64, aa: i64, stop: u8, start: u8, npc: i64, cds: Vec<u8>, err: Option<String> }

/// genelof_build の組み立てと要約。仕事は pid の昇順に並べて渡す（reqs も pid の昇順）。
/// 戻り値: (状態 0 結果あり・1 CDS が組み立たない・2 例外, L, aa, stop, start, npiece, CDS の塩基（want_cds のとき）, その長さ, 例外のメッセージ)
/// 11-25: パス（reqs の 1 行）ごとに threads 本で並列に（パスの区間を読むのも各スレッドで。出力は 1 本のときと同じ）
#[pyfunction]
#[pyo3(signature = (s_seq, s_off, inv, ptok, ptok_off, pori, pori_off, ntok, p_off, req_pid, req_lo, req_hi, t_pid, t_roff, rows, t_minus, t_sec, t_t11, want_cds, threads=1))]
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn lof_run<'py>(
    py: Python<'py>, s_seq: PyReadonlyArray1<u8>, s_off: PyReadonlyArray1<i64>, inv: PyReadonlyArray1<i64>,
    ptok: &str, ptok_off: u64, pori: &str, pori_off: u64, ntok: i64, p_off: PyReadonlyArray1<i64>,
    req_pid: PyReadonlyArray1<i64>, req_lo: PyReadonlyArray1<i64>, req_hi: PyReadonlyArray1<i64>,
    t_pid: PyReadonlyArray1<i64>, t_roff: PyReadonlyArray1<i64>, rows: PyReadonlyArray2<i64>,
    t_minus: PyReadonlyArray1<u8>, t_sec: PyReadonlyArray1<u8>, t_t11: PyReadonlyArray1<u8>, want_cds: bool, threads: usize,
) -> PyResult<(Bound<'py, PyArray1<u8>>, Bound<'py, PyArray1<i64>>, Bound<'py, PyArray1<i64>>, Bound<'py, PyArray1<u8>>, Bound<'py, PyArray1<u8>>, Bound<'py, PyArray1<i64>>, Bound<'py, PyArray1<u8>>, Bound<'py, PyArray1<i64>>, Vec<(usize, String)>)> {
    let sq = Seqs { s_seq: s_seq.as_slice()?, s_off: s_off.as_slice()?, inv: inv.as_slice()? };
    let paths = Paths::open(ptok, ptok_off, pori, pori_off, ntok)?;
    let p_off = p_off.as_slice()?;
    let (rp, rl, rh) = (req_pid.as_slice()?, req_lo.as_slice()?, req_hi.as_slice()?);
    let (tp, tro) = (t_pid.as_slice()?, t_roff.as_slice()?);
    let rows = rows.as_array();
    if rows.ncols() != 4 { return Err(err("rows", "列は 4（s0, e0, so, eo）")); }
    let (tm, tsec, t11) = (t_minus.as_slice()?, t_sec.as_slice()?, t_t11.as_slice()?);
    let nt = tp.len();
    // reqs の行ごとの仕事の範囲（t_pid は昇順。以前の逐次の版と同じく、reqs に無い pid の仕事は状態 1 のまま）
    let ranges: Vec<(usize, usize)> = rp.iter().map(|&pid| (tp.partition_point(|&x| x < pid), tp.partition_point(|&x| x <= pid))).collect();
    // 仕事の単位: パスの仕事を最大 chunk 個ずつに分ける（参照のパスに仕事が偏ると 1 本のスレッドが残る）。同じパスの単位は区間を 1 回だけ読んで共有する
    let total: usize = ranges.iter().map(|r| r.1 - r.0).sum();
    let chunk = (total / (threads.max(1) * 8)).max(256);
    let mut units: Vec<(usize, usize, usize)> = Vec::new();   // (reqs の行, k0, k1)
    let mut nunit = vec![0usize; rp.len()];
    for (ri, &(k0, k1)) in ranges.iter().enumerate() {
        let mut k = k0;
        loop {
            let e = (k + chunk).min(k1);
            units.push((ri, k, e)); nunit[ri] += 1;
            if e >= k1 { break; }
            k = e;
        }
    }
    type Span = std::sync::Arc<(Vec<i64>, Vec<u8>)>;
    let spans: Vec<std::sync::Mutex<(Option<Span>, usize)>> = nunit.iter().map(|&n| std::sync::Mutex::new((None, n))).collect();
    let weight: Vec<usize> = units.iter().map(|u| (u.2 - u.1) + 1).collect();
    let res: Vec<Result<Vec<LofRes>, String>> = py.allow_threads(|| par_groups(units.len(), &weight, threads, |ui| {
        let (ri, k0, k1) = units[ui];
        let pid = rp[ri];
        let (lo, hi) = (rl[ri], rh[ri]);
        let sp: Span = {
            let mut g = spans[ri].lock().unwrap();
            if g.0.is_none() {
                let off = p_off[pid as usize];
                let r = paths.read(off + lo, off + hi).map_err(|e| e.to_string())?;
                g.0 = Some(std::sync::Arc::new(r));
            }
            let x = g.0.clone().unwrap();
            g.1 -= 1;
            if g.1 == 0 { g.0 = None; }   // このパスの最後の単位（読んだ区間はこの単位が持つ分だけ残る）
            x
        };
        let (tok, ori) = (&sp.0, &sp.1);
        let mut out = Vec::with_capacity(k1 - k0);
        for k in k0..k1 {
            let r: Vec<[i64; 4]> = (tro[k] as usize..tro[k + 1] as usize).map(|i| [rows[[i, 0]], rows[[i, 1]], rows[[i, 2]], rows[[i, 3]]]).collect();
            let mut o = LofRes { st: 1, ..Default::default() };
            match assemble(&sq, &r, tok, ori, lo, tm[k] != 0) {
                Err(e) => { o.st = 2; o.err = Some(e); }
                Ok((None, _)) => {}
                Ok((Some(cds), np_)) => {
                    o.st = 0; o.l = cds.len() as i64; o.npc = np_;
                    let pr = translate(&cds, tsec[k] != 0);
                    match pr.iter().position(|&c| c == STOP) { Some(i) => { o.stop = 1; o.aa = i as i64; } None => { o.aa = pr.len() as i64; } }
                    o.start = is_start(&cds, t11[k] != 0) as u8;
                    if want_cds { o.cds = cds; }
                }
            }
            out.push(o);
        }
        Ok(out)
    }));
    let mut st = vec![1u8; nt];
    let mut l_ = vec![0i64; nt];
    let mut aa = vec![0i64; nt];
    let mut stop = vec![0u8; nt];
    let mut start = vec![0u8; nt];
    let mut npc = vec![0i64; nt];
    let mut cdsb: Vec<u8> = Vec::new();
    let mut cdsl = vec![0i64; if want_cds { nt } else { 0 }];
    let mut errs: Vec<(usize, String)> = Vec::new();
    for (ui, r) in res.into_iter().enumerate() {
        let r = r.map_err(|e| err("pread", e))?;
        let k0 = units[ui].1;
        for (i, o) in r.into_iter().enumerate() {
            let k = k0 + i;
            st[k] = o.st; l_[k] = o.l; aa[k] = o.aa; stop[k] = o.stop; start[k] = o.start; npc[k] = o.npc;
            if let Some(e) = o.err { errs.push((k, e)); }
            if want_cds && o.st == 0 { cdsl[k] = o.cds.len() as i64; cdsb.extend_from_slice(&o.cds); }
        }
    }
    Ok((st.into_pyarray_bound(py), l_.into_pyarray_bound(py), aa.into_pyarray_bound(py), stop.into_pyarray_bound(py), start.into_pyarray_bound(py),
        npc.into_pyarray_bound(py), cdsb.into_pyarray_bound(py), cdsl.into_pyarray_bound(py), errs))
}

// ── genevar（PathCtx・build_cds・整列・分類） ───────────────────────────────────
struct Ctx {
    pid: i64,
    k0: i64,
    at0: bool,
    at1: bool,
    toks: Vec<i64>,
    ori: Vec<u8>,
    l: Vec<i64>,
    cum: Vec<i64>,
    full: Option<Box<Ctx>>,
}
struct Var<'a> {
    sq: Seqs<'a>,
    s_bp: &'a [i64],
    paths: &'a Paths,
    p_off: &'a [i64],
    span_pid: &'a [i64],
    span_lo: &'a [i64],
    span_hi: &'a [i64],
    nopen: i64,
    nfull: i64,
    t_read: f64,
}
const MARGIN: i64 = 16;
fn upper_bound(v: &[i64], x: i64) -> usize {
    v.partition_point(|&y| y <= x)
}
impl<'a> Var<'a> {
    fn open(&mut self, pid: i64, k0: Option<i64>, k1: Option<i64>) -> Result<Ctx, String> {
        let off = self.p_off[pid as usize];
        let n = self.p_off[pid as usize + 1] - off;
        let k0 = k0.map(|x| x.max(0)).unwrap_or(0);
        let k1 = k1.map(|x| x.min(n)).unwrap_or(n);
        let t0 = Instant::now();
        let (toks, ori) = self.paths.read(off + k0, off + k1).map_err(|e| e.to_string())?;
        self.t_read += t0.elapsed().as_secs_f64();
        let mut l = Vec::with_capacity(toks.len());
        for &t in &toks {
            if t < 0 || t as usize >= self.s_bp.len() { return Err(format!("トークン {t} が s_bp の外")); }
            l.push(self.s_bp[t as usize]);
        }
        let mut cum = Vec::with_capacity(l.len() + 1);
        cum.push(0i64);
        let mut acc = 0i64;
        for &x in &l { acc += x; cum.push(acc); }
        Ok(Ctx { pid, k0, at0: k0 == 0, at1: k1 == n, toks, ori, l, cum, full: None })
    }
    /// ctx(pid): SPAN の区間 ± MARGIN
    fn ctx(&mut self, pid: i64) -> Result<Ctx, String> {
        self.nopen += 1;
        let (k0, k1) = match self.span_pid.binary_search(&pid) {
            Ok(i) => (Some(self.span_lo[i] - MARGIN), Some(self.span_hi[i] + MARGIN)),
            Err(_) => (None, None),
        };
        self.open(pid, k0, k1)
    }
    fn bp(&self, c: &Ctx, k: i64, o: i64) -> Result<i64, String> {
        let kk = k - c.k0;
        if kk < 0 || kk as usize >= c.l.len() { return Err(format!("トークン位置 {k} が区間の外")); }
        let kk = kk as usize;
        Ok(c.cum[kk] + if c.ori[kk] != 0 { o } else { c.l[kk] - 1 - o })
    }
    fn tok(&self, c: &Ctx, p: i64) -> i64 {
        upper_bound(&c.cum, p) as i64 - 1 + c.k0
    }
    fn seq(&mut self, c: &mut Ctx, a: i64, b: i64) -> Result<Option<Vec<u8>>, String> {
        if b < a { return Ok(None); }
        let end = *c.cum.last().unwrap();
        if (a < 0 && !c.at0) || (b >= end && !c.at1) {
            self.nfull += 1;
            if c.full.is_none() { let f = self.open(c.pid, None, None)?; c.full = Some(Box::new(f)); }
            let mut f = c.full.take().unwrap();
            let base = f.cum[c.k0 as usize];
            let r = self.seq(&mut f, a + base, b + base);
            c.full = Some(f);
            return r;
        }
        if a < 0 || b >= end { return Ok(None); }
        let k0 = upper_bound(&c.cum, a) - 1;
        let k1 = upper_bound(&c.cum, b) - 1;
        let c0 = c.cum[k0];
        let mut out: Vec<u8> = Vec::with_capacity((c.cum[k1 + 1] - c0) as usize);
        for k in k0..=k1 {
            let t = c.toks[k];
            let lk = c.l[k];
            let x = self.sq.span(t).ok_or_else(|| format!("トークン {t} が配列の索引の外"))?;
            let ok = x.2 && (x.1 - x.0) == lk;
            let fwd = c.ori[k] != 0;
            for j in 0..lk {
                let ch = if ok { if fwd { self.sq.at(x.0 + j) } else { self.sq.at(x.1 - 1 - j) } } else { b'N' };
                out.push(if fwd { ch } else { comp(ch) });
            }
        }
        let (s, e) = ((a - c0) as usize, (b - c0 + 1) as usize);
        Ok(Some(out[s..e].iter().map(|&x| up(x)).collect()))
    }
    /// build_cds: (転写産物の向きの配列, パスの bp の区間（並べた）)。None は配列が取れない片がある
    fn build(&mut self, c: &mut Ctx, rows: &[[i64; 4]], minus: bool) -> Result<Option<(Vec<u8>, Vec<(i64, i64)>)>, String> {
        let iv = self.ivs(c, rows)?;
        let mut sq: Vec<u8> = Vec::new();
        for &(x0, x1) in &iv {
            match self.seq(c, x0, x1)? { Some(s) => sq.extend_from_slice(&s), None => return Ok(None) }
        }
        if minus { sq.reverse(); for x in sq.iter_mut() { *x = comp(*x); } }
        Ok(Some((sq, iv)))
    }
    fn ivs(&self, c: &Ctx, rows: &[[i64; 4]]) -> Result<Vec<(i64, i64)>, String> {
        let mut iv = Vec::with_capacity(rows.len());
        for r in rows {
            let mut x0 = self.bp(c, r[0], r[2])?;
            let mut x1 = self.bp(c, r[1] - 1, r[3])?;
            if x1 < x0 { std::mem::swap(&mut x0, &mut x1); }
            iv.push((x0, x1));
        }
        iv.sort();
        Ok(iv)
    }
    fn extend3(&mut self, c: &mut Ctx, iv: &[(i64, i64)], minus: bool) -> Result<Option<Vec<u8>>, String> {
        if minus {
            let s = self.seq(c, iv[0].0 - 3, iv[0].0 - 1)?;
            Ok(s.map(|mut v| { v.reverse(); for x in v.iter_mut() { *x = comp(*x); } v }))
        } else {
            self.seq(c, iv[iv.len() - 1].1 + 1, iv[iv.len() - 1].1 + 3)
        }
    }
}
fn cds_pos_to_bp(iv: &[(i64, i64)], minus: bool, c: i64) -> i64 {
    let mut acc = 0i64;
    let n = iv.len();
    for i in 0..n {
        let (x0, x1) = if minus { iv[n - 1 - i] } else { iv[i] };
        let len = x1 - x0 + 1;
        if c < acc + len { return if !minus { x0 + (c - acc) } else { x1 - (c - acc) }; }
        acc += len;
    }
    let (x0, x1) = if minus { iv[0] } else { iv[n - 1] };
    if !minus { x1 } else { x0 }
}

// ── 整列（genevar_build._nw と同じ。帯つき Gotoh） ─────────────────────────────
// 点数の型: 以前（numba）は int64・INF = 2^40。点数が 2^27 未満で済む整列（ほぼ全部）は i32・INF = 2^29 で同じ比べになる
//   （INF に足すのは高々 gop + gex。「< INF」「< INF/2」の判定は実の点数が INF/2 未満なら型に依らない）。i32 にすると 1 命令で 4 つ比べられる
macro_rules! nw_impl {
    ($name:ident, $t:ty, $inf:expr) => {
#[inline(always)]
fn $name(a: &[u8], b: &[u8], w: i64, mism: i64, gop: i64, gex: i64) -> (Vec<u8>, bool) {
    const INF: $t = $inf;
    let (mism, gop, gex) = (mism as $t, gop as $t, gex as $t);
    let n = a.len() as i64;
    let m = b.len() as i64;
    let lo = 0.min(m - n) - w;
    let hi = 0.max(m - n) + w;
    let ww = (hi - lo + 1) as usize;
    let mut tb = vec![0u8; (n as usize + 1) * ww];
    let mut mp = vec![INF; ww];
    let mut xp = vec![INF; ww];
    let mut yp = vec![INF; ww];
    let mut mc = vec![INF; ww];
    let mut xc = vec![INF; ww];
    let mut yc = vec![INF; ww];
    for c in 0..ww {
        let j = c as i64 + lo;
        if j == 0 { mp[c] = 0; } else if j > 0 && j <= m { yp[c] = gop + gex * j as $t; tb[c] = 1 << 4; }
    }
    // 行ごとに 2 回に分ける（結果は 1 回で順に計算するのと同じ）: M と X は前の行だけに依るのでまとめて（分岐なし・ベクトル化）、
    //   Y は同じ行の左（M・X・Y）に依るので左から順に。範囲は j が [0, m] に入る c だけ（外は INF のまま）
    for i in 1..=n {
        mc.fill(INF); xc.fill(INF); yc.fill(INF);
        let cmin = (-(i + lo)).max(0);
        let cmax = (m - i - lo).min(ww as i64 - 1);
        if cmax >= cmin {
            let (cmin, cmax) = (cmin as usize, cmax as usize);
            let row = &mut tb[i as usize * ww..(i as usize + 1) * ww];
            let mut c0 = cmin;
            if i + lo + cmin as i64 == 0 { xc[cmin] = gop + gex * i as $t; row[cmin] = 1 << 2; c0 = cmin + 1; }   // j == 0
            if c0 <= cmax {
                let a_ = a[i as usize - 1];
                let a_n = a_ == 78;
                let j0 = (i + lo + c0 as i64) as usize;   // c0 の j（1 以上）
                // 最後の c が帯の右端（c + 1 が無い）なら、そこだけ X を前の行の右から取らない
                let last = cmax + 1 >= ww;
                let k = if last { cmax - c0 } else { cmax - c0 + 1 };
                if k > 0 {
                    let bs = &b[j0 - 1..j0 - 1 + k];
                    let (m0, x0, y0) = (&mp[c0..c0 + k], &xp[c0..c0 + k], &yp[c0..c0 + k]);
                    let (m1, x1, y1) = (&mp[c0 + 1..c0 + 1 + k], &xp[c0 + 1..c0 + 1 + k], &yp[c0 + 1..c0 + 1 + k]);
                    let (mo, xo) = (&mut mc[c0..c0 + k], &mut xc[c0..c0 + k]);
                    let ro = &mut row[c0..c0 + k];
                    for q in 0..k {
                        let b_ = bs[q];
                        let s: $t = if a_ == b_ { 0 } else if a_n | (b_ == 78) { 1 } else { mism };
                        let (mm, xx, yy) = (m0[q], x0[q], y0[q]);
                        let cx = xx < mm; let best = if cx { xx } else { mm }; let k1: u8 = if cx { 1 } else { 0 };
                        let cy = yy < best; let best = if cy { yy } else { best }; let k1 = if cy { 2 } else { k1 };
                        let okm = best < INF;
                        mo[q] = if okm { best + s } else { INF };
                        let k1 = if okm { k1 } else { 0 };
                        let b2 = m1[q] + gop + gex;
                        let v1 = x1[q] + gex; let c1 = v1 < b2; let b2 = if c1 { v1 } else { b2 }; let k2: u8 = if c1 { 1 } else { 0 };
                        let v2 = y1[q] + gop + gex; let c2 = v2 < b2; let b2 = if c2 { v2 } else { b2 }; let k2 = if c2 { 2 } else { k2 };
                        let okx = b2 < INF / 2;
                        xo[q] = if okx { b2 } else { INF };
                        ro[q] = k1 | if okx { k2 << 2 } else { 0 };
                    }
                }
                if last {   // c = ww - 1: M だけ
                    let c = cmax;
                    let b_ = b[(i + lo + c as i64) as usize - 1];
                    let s: $t = if a_ == b_ { 0 } else if a_n || b_ == 78 { 1 } else { mism };
                    let mut best = mp[c];
                    let mut t = 0u8;
                    if xp[c] < best { best = xp[c]; t = 1; }
                    if yp[c] < best { best = yp[c]; t = 2; }
                    if best < INF { mc[c] = best + s; } else { t = 0; }
                    row[c] = t;
                }
                for c in c0.max(1)..=cmax {
                    let mut b3 = mc[c - 1] + gop + gex;
                    let mut k3 = 0u8;
                    if yc[c - 1] + gex < b3 { b3 = yc[c - 1] + gex; k3 = 2; }
                    if xc[c - 1] + gop + gex < b3 { b3 = xc[c - 1] + gop + gex; k3 = 1; }
                    if b3 < INF / 2 { yc[c] = b3; row[c] |= k3 << 4; }
                }
            }
        }
        std::mem::swap(&mut mp, &mut mc);
        std::mem::swap(&mut xp, &mut xc);
        std::mem::swap(&mut yp, &mut yc);
    }
    let ce = (m - n - lo) as usize;
    let mut st = 0u8;
    let mut best = mp[ce];
    if xp[ce] < best { best = xp[ce]; st = 1; }
    if yp[ce] < best { st = 2; }
    let mut ops: Vec<u8> = Vec::with_capacity((n + m) as usize);
    let mut edge = false;
    let (mut i, mut j) = (n, m);
    while i > 0 || j > 0 {
        let c = j - i - lo;
        if c == 0 || c == ww as i64 - 1 { edge = true; }
        let t = if c >= 0 && (c as usize) < ww { tb[i as usize * ww + c as usize] } else { edge = true; 0 };
        if i == 0 { ops.push(2); j -= 1; continue; }
        if j == 0 { ops.push(1); i -= 1; continue; }
        if st == 0 { ops.push(0); st = t & 3; i -= 1; j -= 1; }
        else if st == 1 { ops.push(1); st = (t >> 2) & 3; i -= 1; }
        else { ops.push(2); st = (t >> 4) & 3; j -= 1; }
    }
    ops.reverse();
    (ops, edge)
}
    };
}
nw_impl!(nw64, i64, 1i64 << 40);
nw_impl!(nw32, i32, 1i32 << 29);
/// AVX-512 のある CPU（SHIROKANE の計算ノード）では同じ本体を AVX-512 で（実行時に判定。結果は同じ、速さは約 1.8 倍。AVX2 だけでは変わらなかった）
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,avx512f,avx512bw,avx512vl,avx512dq,bmi1,bmi2,lzcnt,popcnt")]
unsafe fn nw32_avx512(a: &[u8], b: &[u8], w: i64, mism: i64, gop: i64, gex: i64) -> (Vec<u8>, bool) {
    nw32(a, b, w, mism, gop, gex)
}
fn nw(a: &[u8], b: &[u8], w: i64, mism: i64, gop: i64, gex: i64) -> (Vec<u8>, bool) {
    // 点数の上限（全部ギャップでも (n + m) × (gop + gex)、全部置換でも n × mism）が 2^27 未満なら i32
    let bound = (a.len() as i64 + b.len() as i64 + 1) * (gop + gex + mism);
    if bound >= (1i64 << 27) { return nw64(a, b, w, mism, gop, gex); }
    #[cfg(target_arch = "x86_64")]
    {
        use std::arch::is_x86_feature_detected as has;
        if has!("avx512f") && has!("avx512bw") && has!("avx512vl") && has!("avx512dq") && has!("avx2") && has!("bmi1") && has!("bmi2") && has!("lzcnt") && has!("popcnt") {
            return unsafe { nw32_avx512(a, b, w, mism, gop, gex) };
        }
    }
    nw32(a, b, w, mism, gop, gex)
}
const MISM: i64 = 3;
const GOPEN: i64 = 5;
const GEXT: i64 = 1;
/// align: ops 0 一致・置換、1 欠失、2 挿入。None は格子が大きすぎる
fn align(a: &[u8], b: &[u8], band: i64, max_cells: f64) -> Option<Vec<u8>> {
    let (n, m) = (a.len() as i64, b.len() as i64);
    if n == m {
        let mm = a.iter().zip(b.iter()).filter(|(x, y)| x != y).count();
        if mm <= 4 { return Some(vec![0u8; n as usize]); }
    }
    let mut w = band;
    loop {
        let ww = (m - n).abs() + 2 * w + 1;
        if ((n + 1) * ww) as f64 > max_cells { return None; }
        let (ops, edge) = nw(a, b, w, MISM, GOPEN, GEXT);
        if !edge || ww > n + m { return Some(ops); }
        w *= 4;
    }
}

// 事象の種類（genevar_build.EV）
const SYN: i64 = 0;
const MIS: i64 = 1;
const SG: i64 = 2;
const SL: i64 = 3;
const STL: i64 = 4;
const INS: i64 = 5;
const DEL: i64 = 6;
const FS: i64 = 7;
const FS_RESTORE: i64 = 20;
const TRUNC: f64 = 0.9;
#[derive(Clone)]
struct Ev { e: [i64; 6], x6: Option<i64>, x7: Option<i64> }
fn pymod(a: i64, b: i64) -> i64 { a.rem_euclid(b) }

/// classify: 事象と機能喪失（種類, 位置）
#[allow(clippy::too_many_arguments)]
fn classify(v: &Var, c: &Ctx, r: &[u8], h: &[u8], ops: &[u8], iv: &[(i64, i64)], minus: bool, se: bool, ref_naa: i64) -> (Vec<[i64; 6]>, Option<(i64, i64)>) {
    let n = r.len() as i64;
    let m = h.len() as i64;
    let no = ops.len();
    let mut ri = vec![0i64; no];
    let mut hi = vec![0i64; no];
    let (mut ar, mut ah) = (-1i64, -1i64);
    for (k, &o) in ops.iter().enumerate() {
        if o != 2 { ar += 1; }
        if o != 1 { ah += 1; }
        ri[k] = ar; hi[k] = ah;
    }
    let mut hmap = vec![-1i64; n as usize];
    for k in 0..no { if ops[k] == 0 { hmap[ri[k] as usize] = hi[k]; } }
    let tok_h = |hpos: i64| -> i64 {
        if m == 0 { return -1; }
        let hp = hpos.min(m - 1).max(0);
        v.tok(c, cds_pos_to_bp(iv, minus, hp))
    };
    let mut ev: Vec<Ev> = Vec::new();
    if ops.iter().any(|&o| o != 0) {
        let mut net = 0i64;
        let mut fs_open: Option<usize> = None;
        let mut s_ = 0usize;
        while s_ < no {
            let mut e_ = s_ + 1;
            while e_ < no && ops[e_] == ops[s_] { e_ += 1; }
            let o = ops[s_];
            if o != 0 {
                let k = (e_ - s_) as i64;
                let before = pymod(net, 3);
                net += if o == 2 { k } else { -k };
                let rpos = (if s_ > 0 { ri[s_ - 1] + 1 } else { 0 }).min(n - 1).max(0);
                let aa = rpos / 3 + 1;
                let hpos = if s_ > 0 { hi[s_ - 1] + 1 } else { 0 };
                if before == 0 && pymod(net, 3) == 0 {
                    ev.push(Ev { e: [if o == 2 { INS } else { DEL }, aa, if o == 2 { 0 } else { k }, if o == 2 { k } else { 0 }, tok_h(hpos), 0], x6: None, x7: None });
                } else if before == 0 {
                    fs_open = Some(ev.len());
                    ev.push(Ev { e: [FS, aa, if o == 2 { k } else { -k }, 0, tok_h(hpos), 0], x6: Some(hpos), x7: None });
                } else if pymod(net, 3) == 0 {
                    if let Some(fo) = fs_open { ev[fo].x7 = Some(aa); fs_open = None; }
                }
            }
            s_ = e_;
        }
    }
    let hp = translate(h, se);
    let stops: Vec<i64> = hp.iter().enumerate().filter(|(_, &x)| x == STOP).map(|(i, _)| i as i64).collect();
    for e in ev.iter_mut() {
        if e.e[0] == FS {
            let hpos = e.x6.unwrap();
            e.e[3] = match stops.iter().find(|&&j| j * 3 >= hpos - 2) { Some(&j) => j - hpos.div_euclid(3) + 1, None => 0 };
        }
    }
    let nc = (n / 3) as usize;
    if nc > 0 {
        let rp = translate(r, se);
        let mut cmpb = vec![false; nc];
        for ci in 0..nc {
            let (h0, h1, h2) = (hmap[3 * ci], hmap[3 * ci + 1], hmap[3 * ci + 2]);
            cmpb[ci] = h0 >= 0 && h1 == h0 + 1 && h2 == h0 + 2 && pymod(h0, 3) == 0;
        }
        if !hp.is_empty() {
            let hmax = (hp.len() as i64 - 1).max(0);
            for ci in 0..nc {
                if !cmpb[ci] { continue; }
                let h0 = hmap[3 * ci];
                let hc = (h0.div_euclid(3)).min(hmax);
                let mut diff = false;
                let mut bad = false;
                let mut q0: i64 = 0;   // 11-28: 事象の位置＝コドンの中で原因の塩基（cause_q。genevar_build._cause_q と同じ）
                let mut rcs = [0u8; 3]; let mut hcs = [0u8; 3];
                for q in 0..3 {
                    let rc = code(r[3 * ci + q]);
                    let hcd = code(h[(h0 + q as i64) as usize]);
                    rcs[q] = rc; hcs[q] = hcd;
                    if rc != hcd { diff = true; }
                    if rc == 4 || hcd == 4 { bad = true; }
                }
                if !diff || bad { continue; }
                let (r_, h_) = (rp[ci] as i64, hp[hc as usize] as i64);
                if !bad { q0 = cause_q(&rcs, &hcs, h_); }
                if ci == 0 && r_ == b'M' as i64 {
                    if h_ != b'M' as i64 { ev.push(Ev { e: [STL, 1, r_, h_, tok_h(h0 + q0), 0], x6: None, x7: None }); }
                    continue;
                }
                let ty = if r_ == h_ { SYN } else if h_ == STOP as i64 { SG } else if r_ == STOP as i64 { SL } else { MIS };
                ev.push(Ev { e: [ty, ci as i64 + 1, r_, h_, tok_h(h0 + q0), 0], x6: Some(hc), x7: None });
            }
        }
        if !rp.is_empty() && rp[0] == b'M' && !cmpb[0] {
            ev.push(Ev { e: [STL, 1, b'M' as i64, b'-' as i64, tok_h(0), 0], x6: None, x7: None });
        }
        if !rp.is_empty() && rp[rp.len() - 1] == STOP && stops.is_empty() && !ev.iter().any(|e| e.e[0] == SL || e.e[0] == FS) {
            ev.push(Ev { e: [SL, nc as i64, STOP as i64, b'-' as i64, tok_h(m - 1), 0], x6: None, x7: None });
        }
    }
    ev.sort_by(|p, q| (p.e[1], p.e[0]).cmp(&(q.e[1], q.e[0])));   // 安定（list.sort と同じ）
    let mut lof = None;
    for e in &ev {
        if e.e[0] == STL { lof = Some((STL, e.e[1])); break; }
        if e.e[0] == SG && (e.x6.unwrap() as f64) < TRUNC * ref_naa as f64 { lof = Some((SG, e.e[1])); break; }
        if e.e[0] == FS {
            match e.x7 { None => { lof = Some((FS, e.e[1])); break; } Some(rest) => if rest - e.e[1] > FS_RESTORE { lof = Some((FS, e.e[1])); break; } }
        }
    }
    (ev.into_iter().map(|e| e.e).collect(), lof)
}

/// genevar の 1 つの塊（連続した仕事 [j0, j1)）の結果。添字は塊の中
#[derive(Default)]
struct VarPart { st: Vec<i8>, tag: Vec<i8>, a_aa: Vec<i64>, a_ty: Vec<i64>, naa: Vec<i64>, ext: Vec<u8>, oseq: Vec<u8>, olen: Vec<i64>,
                 evs: Vec<[i64; 7]>, errs: Vec<(usize, String)>, nopen: i64, nfull: i64, t_read: f64, t_align: f64, t_cls: f64 }

/// genevar の仕事を順に。種類: 1 参照の CDS（ref_cds）、2 写しの A（do_A の Rust の部分）、3 注釈の B（do_B）、4 注釈自身の A（do_Aown）。
/// Python が判定しない・対象外と決めた仕事は渡さない。仕事は Python と同じ順（パスの順）に並べる。
/// 参照の CDS（種類 2・4 が比べる相手）は ref_seq（つないだもの）・ref_soff・ref_naa・ref_ext で渡す（種類 1 の結果を Python が並べ直したもの）。
/// 戻り値（仕事ごと）: st（1 参照: 0 組み立たない・1 できた / A: 3 配列が取れない・1・2・5・6 / B: 8 配列が取れない・1〜6）, tag（A: 0 same・1 subst・2 aligned・3 noseq・4 toolarge）,
///   a_aa, a_ty, naa（参照: タンパク質の長さ / B: 株の注釈の長さ）, ext（参照: 3' を延ばしたか）,
///   参照の CDS の塩基（つないだもの）と長さ, 事象 [k, 7]（仕事の番号, 種類, 位置, ref, alt, tok, fl）, (パスを開いた回数, 全体を読み直した回数), 例外 [(仕事, メッセージ)]
/// 11-25 genes-down: 同じパスの連続した仕事を 1 つの塊にし、塊ごとに threads 本で並列に（塊の中は以前と同じ順。B が見る対の A（pair）は
///   同じパスなので同じ塊にある。万一別の塊なら、その間の塊を 1 つにまとめて順に処理する）。時間は各スレッドの和（全体の壁時間は別）
#[pyfunction]
#[pyo3(signature = (s_seq, s_off, inv, s_bp, ptok, ptok_off, pori, pori_off, ntok, p_off, span_pid, span_lo, span_hi, crows, j_kind, j_pid, j_roff, j_ridx, j_minus, j_sec, j_t11, j_ref, j_ext, j_skip4, j_nosrc, j_bnaa, j_pair, ref_seq, ref_soff, ref_naa, band, max_cells, threads=1))]
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn var_run<'py>(
    py: Python<'py>, s_seq: PyReadonlyArray1<u8>, s_off: PyReadonlyArray1<i64>, inv: PyReadonlyArray1<i64>, s_bp: PyReadonlyArray1<i64>,
    ptok: &str, ptok_off: u64, pori: &str, pori_off: u64, ntok: i64, p_off: PyReadonlyArray1<i64>,
    span_pid: PyReadonlyArray1<i64>, span_lo: PyReadonlyArray1<i64>, span_hi: PyReadonlyArray1<i64>,
    crows: PyReadonlyArray2<i64>,
    j_kind: PyReadonlyArray1<u8>, j_pid: PyReadonlyArray1<i64>, j_roff: PyReadonlyArray1<i64>, j_ridx: PyReadonlyArray1<i64>,
    j_minus: PyReadonlyArray1<u8>, j_sec: PyReadonlyArray1<u8>, j_t11: PyReadonlyArray1<u8>, j_ref: PyReadonlyArray1<i64>, j_ext: PyReadonlyArray1<u8>,
    j_skip4: PyReadonlyArray1<u8>, j_nosrc: PyReadonlyArray1<u8>, j_bnaa: PyReadonlyArray1<i64>, j_pair: PyReadonlyArray1<i64>,
    ref_seq: PyReadonlyArray1<u8>, ref_soff: PyReadonlyArray1<i64>, ref_naa: PyReadonlyArray1<i64>, band: i64, max_cells: f64, threads: usize,
) -> PyResult<(Bound<'py, PyArray1<i8>>, Bound<'py, PyArray1<i8>>, Bound<'py, PyArray1<i64>>, Bound<'py, PyArray1<i64>>, Bound<'py, PyArray1<i64>>, Bound<'py, PyArray1<u8>>,
               Bound<'py, PyArray1<u8>>, Bound<'py, PyArray1<i64>>, Bound<'py, PyArray2<i64>>, (i64, i64, f64, f64, f64, f64), Vec<(usize, String)>)> {
    let crows = crows.as_array();
    if crows.ncols() < 7 { return Err(err("crows", "列は 9（gid, parent, pid, s0, e0, so, eo, start, end）")); }
    let paths = Paths::open(ptok, ptok_off, pori, pori_off, ntok)?;
    let sq = Seqs { s_seq: s_seq.as_slice()?, s_off: s_off.as_slice()?, inv: inv.as_slice()? };
    let s_bp = s_bp.as_slice()?;
    let p_off = p_off.as_slice()?;
    let (span_pid, span_lo, span_hi) = (span_pid.as_slice()?, span_lo.as_slice()?, span_hi.as_slice()?);
    let (kind, pid, roff, ridx) = (j_kind.as_slice()?, j_pid.as_slice()?, j_roff.as_slice()?, j_ridx.as_slice()?);
    let (minus, sec, t11, jref, jext, skip4, nosrc, bnaa, pair) = (j_minus.as_slice()?, j_sec.as_slice()?, j_t11.as_slice()?, j_ref.as_slice()?, j_ext.as_slice()?,
        j_skip4.as_slice()?, j_nosrc.as_slice()?, j_bnaa.as_slice()?, j_pair.as_slice()?);
    let (rseq, rsoff, rnaa) = (ref_seq.as_slice()?, ref_soff.as_slice()?, ref_naa.as_slice()?);
    let nj = kind.len();
    // 塊: 同じ pid の連続した仕事。B の対（pair）が別の塊にあれば、その間の塊をまとめる
    let mut gstart: Vec<usize> = Vec::new();
    for j in 0..nj { if j == 0 || pid[j] != pid[j - 1] { gstart.push(j); } }
    let ng0 = gstart.len();
    let gof = |j: usize| gstart.partition_point(|&s| s <= j) - 1;
    let mut join_prev = vec![false; ng0];
    for j in 0..nj {
        if kind[j] == 3 && pair[j] >= 0 && (pair[j] as usize) < nj {
            let (gj, gy) = (gof(j), gof(pair[j] as usize));
            for g in gj.min(gy) + 1..=gj.max(gy) { join_prev[g] = true; }
        }
    }
    let mut ranges: Vec<(usize, usize)> = Vec::new();
    for g in 0..ng0 {
        let e = if g + 1 < ng0 { gstart[g + 1] } else { nj };
        if g > 0 && join_prev[g] { ranges.last_mut().unwrap().1 = e; } else { ranges.push((gstart[g], e)); }
    }
    // 大きな塊は、B と対の A の間を切らない位置で、最大 chunk 個ずつに分ける（パスの区間はそれぞれが読む。結果は同じ、開いた回数だけ増える）
    let mut blocked = vec![0i64; nj + 2];
    for j in 0..nj {
        if kind[j] == 3 && pair[j] >= 0 && (pair[j] as usize) < nj {
            let (lo, hi) = (j.min(pair[j] as usize), j.max(pair[j] as usize));
            blocked[lo + 1] += 1; blocked[hi + 1] -= 1;
        }
    }
    for i in 1..blocked.len() { blocked[i] += blocked[i - 1]; }
    let chunk = (nj / (threads.max(1) * 8)).max(256);
    let mut r2: Vec<(usize, usize)> = Vec::new();
    for &(a0, a1) in &ranges {
        let mut s0 = a0;
        for c in a0 + 1..a1 {
            if c - s0 >= chunk && blocked[c] == 0 { r2.push((s0, c)); s0 = c; }
        }
        r2.push((s0, a1));
    }
    let ranges = r2;
    let weight: Vec<usize> = ranges.iter().map(|r| r.1 - r.0).collect();
    let rows_of = |j: usize| -> Vec<[i64; 4]> {
        (roff[j] as usize..roff[j + 1] as usize).map(|i| { let r = ridx[i] as usize; [crows[[r, 3]], crows[[r, 4]], crows[[r, 5]], crows[[r, 6]]] }).collect()
    };
    let t_all = Instant::now();
    let parts: Vec<VarPart> = py.allow_threads(|| par_groups(ranges.len(), &weight, threads, |gi| {
        let (j0, j1) = ranges[gi];
        let n = j1 - j0;
        let mut v = Var { sq, s_bp, paths: &paths, p_off, span_pid, span_lo, span_hi, nopen: 0, nfull: 0, t_read: 0.0 };
        let mut o = VarPart { st: vec![0i8; n], tag: vec![0i8; n], a_aa: vec![0i64; n], a_ty: vec![-1i64; n], naa: vec![0i64; n], ext: vec![0u8; n], olen: vec![0i64; n], ..Default::default() };
        let mut cur: Option<Ctx> = None;
        for j in j0..j1 {
            let q = j - j0;
            let p = pid[j];
            if cur.as_ref().map(|c| c.pid) != Some(p) {
                cur = None;
                match v.ctx(p) { Ok(c) => cur = Some(c), Err(e) => { o.errs.push((j, e)); continue; } }
            }
            let mut c = cur.take().unwrap();
            let rows = rows_of(j);
            let res: Result<(), String> = (|| {
                let mi = minus[j] != 0;
                let se = sec[j] != 0;
                match kind[j] {
                    1 => {   // 参照の CDS（ref_cds）
                        let b = v.build(&mut c, &rows, mi)?;
                        let Some((mut sq_, iv)) = b else { o.st[q] = 0; return Ok(()); };
                        let mut pr = translate(&sq_, se);
                        if sq_.len() % 3 == 0 && !pr.is_empty() && pr[pr.len() - 1] != STOP {
                            if let Some(e3) = v.extend3(&mut c, &iv, mi)? {
                                if translate(&e3, se).first() == Some(&STOP) { sq_.extend_from_slice(&e3); o.ext[q] = 1; pr = translate(&sq_, se); }
                            }
                        }
                        o.naa[q] = pr.iter().position(|&x| x == STOP).map(|i| i as i64).unwrap_or(pr.len() as i64);
                        o.st[q] = 1; o.olen[q] = sq_.len() as i64; o.oseq.extend_from_slice(&sq_);
                    }
                    2 | 4 => {   // A（写し・注釈自身）
                        let b = v.build(&mut c, &rows, mi)?;
                        let Some((mut h, iv)) = b else { o.st[q] = 3; o.tag[q] = 3; return Ok(()); };
                        if jext[j] != 0 { if let Some(e3) = v.extend3(&mut c, &iv, mi)? { h.extend_from_slice(&e3); } }
                        let ri = jref[j] as usize;
                        let rs = &rseq[rsoff[ri] as usize..rsoff[ri + 1] as usize];
                        let ns = nosrc[j] != 0;
                        if h.len() == rs.len() && h == rs { o.st[q] = if ns { 6 } else { 1 }; o.tag[q] = 0; return Ok(()); }
                        let ta = Instant::now();
                        let al = align(rs, &h, band, max_cells);
                        o.t_align += ta.elapsed().as_secs_f64();
                        let Some(ops) = al else { o.st[q] = 5; o.tag[q] = 4; return Ok(()); };
                        let tc = Instant::now();
                        let (mut ev, mut lof) = classify(&v, &c, rs, &h, &ops, &iv, mi, se, rnaa[ri]);
                        o.t_cls += tc.elapsed().as_secs_f64();
                        if skip4[j] != 0 {
                            ev.retain(|e| e[0] != STL);
                            if let Some((ty, _)) = lof { if ty == STL { lof = None; } }
                        }
                        for e in &ev { o.evs.push([j as i64, e[0], e[1], e[2], e[3], e[4], e[5]]); }
                        if let Some((ty, pos)) = lof { o.st[q] = 2; o.a_aa[q] = pos; o.a_ty[q] = ty; } else { o.st[q] = 1; }
                        if ns { o.st[q] = 6; }
                        o.tag[q] = if ops.len() != rs.len() || ops.iter().any(|&x| x != 0) { 2 } else { 1 };
                    }
                    3 => {   // B（株自身の注釈）
                        let b = v.build(&mut c, &rows, mi)?;
                        let Some((mut h, iv)) = b else { o.st[q] = 8; o.tag[q] = 3; return Ok(()); };
                        let mut pr = translate(&h, se);
                        if h.len() % 3 == 0 && !pr.is_empty() && pr[pr.len() - 1] != STOP {
                            if let Some(e3) = v.extend3(&mut c, &iv, mi)? {
                                if translate(&e3, se).first() == Some(&STOP) { h.extend_from_slice(&e3); pr = translate(&h, se); }
                            }
                        }
                        let stp = pr.iter().position(|&x| x == STOP);
                        let na = stp.map(|i| i as i64).unwrap_or(pr.len() as i64);
                        o.naa[q] = na;
                        let rn = bnaa[j];
                        let s = if h.len() % 3 != 0 { 6 }
                            else if !is_start(&h, t11[j] != 0) { 4 }
                            else if stp.is_some() && (stp.unwrap() as i64) < pr.len() as i64 - 1 && (rn < 0 || (na as f64) < TRUNC * rn as f64) { 3 }
                            else if stp.is_none() { 5 }
                            else {
                                let mut s = 1;
                                let y = pair[j];
                                // 対の A の状態（同じ塊の中。以前の逐次の版で、まだ処理していない仕事・範囲外は 0 と同じ）
                                let sy = if y >= 0 && (y as usize) >= j0 && (y as usize) < j1 { o.st[y as usize - j0] } else { 0 };
                                if y >= 0 && matches!(sy, 1 | 2) {
                                    let ry = rows_of(y as usize);
                                    if !ry.is_empty() {
                                        let ivy = v.ivs(&c, &ry)?;
                                        if ivy != iv { s = 2; }
                                    }
                                }
                                s
                            };
                        o.st[q] = s;
                    }
                    k => return Err(format!("仕事の種類 {k} は知らない")),
                }
                Ok(())
            })();
            if let Err(e) = res { o.errs.push((j, e)); }
            cur = Some(c);
        }
        o.nopen = v.nopen; o.nfull = v.nfull; o.t_read = v.t_read;
        o
    }));
    let t_wall = t_all.elapsed().as_secs_f64();
    let mut st = vec![0i8; nj];
    let mut tag = vec![0i8; nj];
    let mut a_aa = vec![0i64; nj];
    let mut a_ty = vec![-1i64; nj];
    let mut naa = vec![0i64; nj];
    let mut ext = vec![0u8; nj];
    let mut oseq: Vec<u8> = Vec::new();
    let mut olen = vec![0i64; nj];
    let mut evs: Vec<[i64; 7]> = Vec::new();
    let mut errs: Vec<(usize, String)> = Vec::new();
    let (mut nopen, mut nfull, mut t_read, mut t_align, mut t_cls) = (0i64, 0i64, 0.0f64, 0.0f64, 0.0f64);
    for (gi, o) in parts.into_iter().enumerate() {
        let j0 = ranges[gi].0;
        let n = o.st.len();
        st[j0..j0 + n].copy_from_slice(&o.st); tag[j0..j0 + n].copy_from_slice(&o.tag); a_aa[j0..j0 + n].copy_from_slice(&o.a_aa);
        a_ty[j0..j0 + n].copy_from_slice(&o.a_ty); naa[j0..j0 + n].copy_from_slice(&o.naa); ext[j0..j0 + n].copy_from_slice(&o.ext);
        olen[j0..j0 + n].copy_from_slice(&o.olen); oseq.extend_from_slice(&o.oseq); evs.extend_from_slice(&o.evs); errs.extend(o.errs);
        nopen += o.nopen; nfull += o.nfull; t_read += o.t_read; t_align += o.t_align; t_cls += o.t_cls;
    }
    let ne = evs.len();
    let mut ea = Array2::<i64>::zeros((ne, 7));
    for (i, e) in evs.iter().enumerate() { for q in 0..7 { ea[[i, q]] = e[q]; } }
    Ok((st.into_pyarray_bound(py), tag.into_pyarray_bound(py), a_aa.into_pyarray_bound(py), a_ty.into_pyarray_bound(py), naa.into_pyarray_bound(py), ext.into_pyarray_bound(py),
        oseq.into_pyarray_bound(py), olen.into_pyarray_bound(py), ea.into_pyarray_bound(py), (nopen, nfull, t_wall, t_read, t_align, t_cls), errs))
}

/// 試験用: 帯つき Gotoh 1 回（genevar_build._nw と比べる）。(ops, 帯の端に触れたか)
#[pyfunction]
fn nw_ops(a: &[u8], b: &[u8], w: i64, wide: bool) -> (Vec<u8>, bool) {
    if wide { nw64(a, b, w, MISM, GOPEN, GEXT) } else { nw(a, b, w, MISM, GOPEN, GEXT) }
}

mod gff;

#[pymodule]
fn cds_core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<gff::GffParser>()?;
    m.add_function(wrap_pyfunction!(nw_ops, m)?)?;
    m.add_function(wrap_pyfunction!(lof_run, m)?)?;
    m.add_function(wrap_pyfunction!(var_run, m)?)?;
    Ok(())
}
