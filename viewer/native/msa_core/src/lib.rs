// 塩基の段（Traversals パネルの Nodes/Bases）の計算部分。viewer/backend/src/msa.ts の bubbleMsaRanges の後半
// （「リード: cs を歩く」から応答の JSON まで）を同じ規則で移したもの。読み出しは JS 側（msaNative.ts が材料を集めて渡す）。
//   出力は JS 版と同じバイト列。JS の値の並び（Map の挿入順・安定な並べ替え・文字列の比較・数の文字列化）をそのまま写している。
//   想定外の入力（ASCII でない塩基や cs、桁あふれ）では None を返し、呼び手は JS 版で計算する。
use napi::bindgen_prelude::*;
use napi_derive::napi;
use rustc_hash::{FxHashMap, FxHashSet};
use serde::Deserialize;
use std::cmp::Ordering;
use std::time::Instant;

const NONE: u32 = u32::MAX;
const HEAD: i64 = 7;
const TAIL: i64 = 3;

// ---------------------------------------------------------------- 入力
#[derive(Deserialize)]
struct RdIn {
  aln: f64,
  sample: String,
  #[serde(default)]
  group: Option<String>,
  name: String,
  mapq: Option<f64>,
  ps: f64,
  cs: String,
  tg: Vec<f64>,
  to: Vec<u8>,
  i0: usize,
  i1: usize,
  tix: Vec<usize>,
}
#[derive(Deserialize)]
struct RunIn {
  label: String,
  samp: String,
  path: String,
  isref: bool,
  pi: Option<f64>,
  dir: Option<f64>,
  n: usize,
  brk: Vec<(f64, f64)>,
  cend: (bool, bool),
  rd: Option<RdIn>,
}
#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct Meta {
  label: String,
  n_leaves: f64,
  n_contigs: f64,
  ntok_all: f64,
  cap: f64,
  max_cols: f64,
  has_order: bool,
  leaves: Vec<f64>,
  runs: Vec<RunIn>,
  seq_ids: Vec<f64>,
  seqs: Vec<String>,
  rb_ids: Vec<f64>,
  rb_v: Vec<f64>,
  rc_ids: Vec<f64>,
  #[serde(default)]
  prof: bool,
  // 12-15（mem）: リード込みの取り直しで、リードの行だけを返す（株の行と列は省く。列の署名 colsig で画面が前の応答と同じ列か確かめる）
  #[serde(default)]
  reads_only: bool,
}

// ---------------------------------------------------------------- 文字列の置き場（逆相補を覚える）
struct Arena {
  s: Vec<Vec<u8>>,
  rc: Vec<u32>,
}
fn comp(c: u8) -> u8 {
  match c {
    b'A' => b'T', b'C' => b'G', b'G' => b'C', b'T' => b'A', b'N' => b'N',
    b'a' => b't', b'c' => b'g', b'g' => b'c', b't' => b'a', b'n' => b'n',
    x => x,
  }
}
fn rcb(s: &[u8]) -> Vec<u8> { s.iter().rev().map(|&c| comp(c)).collect() }
impl Arena {
  fn add(&mut self, v: Vec<u8>) -> u32 { self.s.push(v); self.rc.push(NONE); (self.s.len() - 1) as u32 }
  fn rc(&mut self, i: u32) -> u32 {
    let r = self.rc[i as usize];
    if r != NONE { return r }
    let v = rcb(&self.s[i as usize]);
    let j = self.add(v);
    self.rc[i as usize] = j;
    self.rc[j as usize] = i;   // 逆相補は対合（COMP は自分自身の逆）
    j
  }
  #[inline] fn get(&self, i: u32) -> &[u8] { &self.s[i as usize] }
  #[inline] fn eq(&self, a: u32, b: u32) -> bool { a == b || self.s[a as usize] == self.s[b as usize] }
}

// ---------------------------------------------------------------- JS の値の比較・文字列化
#[inline] fn jcmp(a: f64, b: f64) -> i32 { if a < b { -1 } else if a > b { 1 } else { 0 } }
#[inline] fn jsign(x: f64) -> f64 { if x > 0.0 { 1.0 } else if x < 0.0 { -1.0 } else { x } }   // Math.sign（0 と NaN はそのまま）
fn sign_sum(v: &[f64]) -> f64 { let mut s = 0.0; for i in 1..v.len() { s += jsign(v[i] - v[i - 1]) } s }
fn cmp_utf16(a: &str, b: &str) -> i32 {
  if a.is_ascii() && b.is_ascii() { return match a.as_bytes().cmp(b.as_bytes()) { Ordering::Less => -1, Ordering::Greater => 1, _ => 0 } }
  let mut x = a.encode_utf16(); let mut y = b.encode_utf16();
  loop {
    match (x.next(), y.next()) {
      (None, None) => return 0,
      (None, Some(_)) => return -1,
      (Some(_), None) => return 1,
      (Some(p), Some(q)) => { if p < q { return -1 } if p > q { return 1 } }
    }
  }
}
#[inline] fn cmp_bytes(a: &[u8], b: &[u8]) -> i32 { match a.cmp(b) { Ordering::Less => -1, Ordering::Greater => 1, _ => 0 } }
// Number.prototype.toString（JSON.stringify の数）
fn js_num(out: &mut String, x: f64) {
  if !x.is_finite() { out.push_str("null"); return }
  if x == 0.0 { out.push('0'); return }
  if x.fract() == 0.0 && x.abs() < 1e15 { js_int(out, x as i64); return }
  let e = format!("{:e}", x);   // 最短の往復表現（例 -1.2345e-7）
  let (mant, ex) = e.split_once('e').unwrap();
  let ex: i64 = ex.parse().unwrap();
  let (neg, mant) = if let Some(m) = mant.strip_prefix('-') { (true, m) } else { (false, mant) };
  let digits: String = mant.chars().filter(|c| *c != '.').collect();
  let k = digits.len() as i64; let n = ex + 1;
  if neg { out.push('-') }
  if k <= n && n <= 21 { out.push_str(&digits); for _ in 0..(n - k) { out.push('0') } }
  else if 0 < n && n <= 21 { out.push_str(&digits[..n as usize]); out.push('.'); out.push_str(&digits[n as usize..]) }
  else if -6 < n && n <= 0 { out.push_str("0."); for _ in 0..(-n) { out.push('0') } out.push_str(&digits) }
  else {
    out.push_str(&digits[..1]); if k > 1 { out.push('.'); out.push_str(&digits[1..]) }
    out.push('e'); let m = n - 1; if m >= 0 { out.push('+') } else { out.push('-') } out.push_str(&m.abs().to_string())
  }
}
#[inline] fn js_int(out: &mut String, x: i64) {
  let mut b = [0u8; 24]; let mut i = 24; let neg = x < 0; let mut u = x.unsigned_abs();
  loop { i -= 1; b[i] = b'0' + (u % 10) as u8; u /= 10; if u == 0 { break } }
  if neg { i -= 1; b[i] = b'-' }
  unsafe { out.as_mut_vec().extend_from_slice(&b[i..]) }
}
fn js_str(out: &mut String, s: &str) { js_bytes(out, s.as_bytes()) }
// JSON.stringify の文字列（" \ と 0x20 未満を逃がす。他はそのまま）。入力は正しい UTF-8
fn js_bytes(out: &mut String, s: &[u8]) {
  let v = unsafe { out.as_mut_vec() };
  v.push(b'"');
  let mut st = 0;
  for (i, &c) in s.iter().enumerate() {
    if !NEEDS_ESC[c as usize] { continue }
    let esc: Option<&[u8]> = match c {
      b'"' => Some(b"\\\""), b'\\' => Some(b"\\\\"), 0x08 => Some(b"\\b"), 0x0c => Some(b"\\f"),
      b'\n' => Some(b"\\n"), b'\r' => Some(b"\\r"), b'\t' => Some(b"\\t"),
      c if c < 0x20 => None, _ => { continue }
    };
    v.extend_from_slice(&s[st..i]);
    match esc { Some(e) => v.extend_from_slice(e), None => { let h = b"0123456789abcdef"; v.extend_from_slice(b"\\u00"); v.push(h[(c >> 4) as usize]); v.push(h[(c & 15) as usize]) } }
    st = i + 1;
  }
  v.extend_from_slice(&s[st..]);
  v.push(b'"');
}
static NEEDS_ESC: [bool; 256] = { let mut t = [false; 256]; let mut i = 0; while i < 32 { t[i] = true; i += 1 } t[b'"' as usize] = true; t[b'\\' as usize] = true; t };
fn js_bool(out: &mut String, b: bool) { out.push_str(if b { "true" } else { "false" }) }
fn bisect_left_i(a: &[i64], x: i64) -> usize { let (mut lo, mut hi) = (0usize, a.len()); while lo < hi { let m = (lo + hi) >> 1; if a[m] < x { lo = m + 1 } else { hi = m } } lo }
fn bisect_left_u(a: &[usize], x: usize) -> usize { let (mut lo, mut hi) = (0usize, a.len()); while lo < hi { let m = (lo + hi) >> 1; if a[m] < x { lo = m + 1 } else { hi = m } } lo }
// 狭義増加の最長部分列。選んだ添字を昇順で返す。msa.ts の lisIdx と同じ手順
fn lis_idx(v: &[f64]) -> Vec<usize> {
  let mut tv: Vec<f64> = Vec::new(); let mut ti: Vec<usize> = Vec::new(); let mut prev: Vec<i64> = vec![-1; v.len()];
  for (i, &x) in v.iter().enumerate() {
    let (mut lo, mut hi) = (0usize, tv.len()); while lo < hi { let m = (lo + hi) >> 1; if tv[m] < x { lo = m + 1 } else { hi = m } }
    prev[i] = if lo > 0 { ti[lo - 1] as i64 } else { -1 };
    if lo == tv.len() { tv.push(x); ti.push(i) } else { tv[lo] = x; ti[lo] = i }
  }
  let mut out: Vec<usize> = Vec::new(); let mut j: i64 = if tv.is_empty() { -1 } else { ti[tv.len() - 1] as i64 };
  while j >= 0 { out.push(j as usize); j = prev[j as usize] }
  out.reverse(); out
}
// numpy.interp（xp は昇順）。msa.ts の interp と同じ式
fn interp(x: f64, xp: &[f64], fp: &[f64]) -> f64 {
  let n = xp.len(); if x <= xp[0] { return fp[0] } if x >= xp[n - 1] { return fp[n - 1] }
  let (mut lo, mut hi) = (0usize, n); while lo < hi { let m = (lo + hi) >> 1; if xp[m] <= x { lo = m + 1 } else { hi = m } }
  let j = lo - 1; let slope = (fp[j + 1] - fp[j]) / (xp[j + 1] - xp[j]); slope * (x - xp[j]) + fp[j]
}
// msa.ts の Heap をそのまま（押す順・比べ方が同じなら取り出す順も同じ）
struct Heap<T, F: Fn(&T, &T) -> bool> { a: Vec<T>, lt: F }
impl<T: Clone, F: Fn(&T, &T) -> bool> Heap<T, F> {
  fn push(&mut self, x: T) { self.a.push(x); let mut i = self.a.len() - 1; while i > 0 { let p = (i - 1) >> 1; if (self.lt)(&self.a[i], &self.a[p]) { self.a.swap(i, p); i = p } else { break } } }
  fn pop(&mut self) -> T {
    let top = self.a[0].clone(); let last = self.a.pop().unwrap();
    if !self.a.is_empty() { self.a[0] = last; let mut i = 0; let n = self.a.len(); loop { let l = 2 * i + 1; let r = l + 1; let mut m = i; if l < n && (self.lt)(&self.a[l], &self.a[m]) { m = l } if r < n && (self.lt)(&self.a[r], &self.a[m]) { m = r } if m == i { break } self.a.swap(i, m); i = m } }
    top
  }
}
struct Bits { w: usize, v: Vec<u64> }
impl Bits {
  fn new(n: usize, w: usize) -> Bits { Bits { w, v: vec![0; n * w] } }
  #[inline] fn row(&self, i: usize) -> &[u64] { &self.v[i * self.w..(i + 1) * self.w] }
  #[inline] fn set(&mut self, i: usize, b: usize) { self.v[i * self.w + (b >> 6)] |= 1u64 << (b & 63) }
  fn count(&self, i: usize) -> u32 { self.row(i).iter().map(|x| x.count_ones()).sum() }
}
#[inline] fn disjoint(a: &[u64], b: &[u64]) -> bool { a.iter().zip(b).all(|(x, y)| x & y == 0) }

#[derive(Clone, Copy, PartialEq, Eq, Hash)]
enum Key { G(i64), C(i64, i64, u32) }

struct Row {
  is_read: bool,
  label: String, samp: String, path: String,
  pi: Option<f64>, dir: Option<f64>, isref: bool,
  nodes: Vec<u32>, ors: Vec<u8>, brk_in: Vec<(f64, f64)>, cend: (bool, bool),
  rd: Option<RdIn>,
  rdocc: Option<Vec<u32>>, nins: i64, rins0: Vec<(u32, i64, u32, usize)>,
  // raw
  rev: bool, cflip: bool,
  occ: Vec<u32>, occ0: Vec<u32>, occ_inv: Vec<bool>, occ_st: Vec<u32>, seq: Vec<u32>, hseq: Vec<u8>, occ_flip: Vec<u32>,
  cells: Vec<u32>, inv: Vec<u32>, ends: (bool, bool), brk: Vec<(u32, u32, f64)>, minus: bool,
  rins: Vec<(u32, i64, u32, i64)>,
  occ_at: Vec<(Key, usize)>,
  s: Vec<u8>, st: Option<Vec<u8>>, oc: Vec<i32>,
  rins_out: Vec<(i64, i64, u32)>, rext: Vec<(i64, i64, Vec<u8>, String)>,
  allele: usize,
}

fn as_id(x: f64) -> Option<i64> { if x.is_finite() && x.fract() == 0.0 && x.abs() <= 9007199254740991.0 { Some(x as i64) } else { None } }

struct Ctx {
  map: FxHashMap<i64, u32>,
  id: Vec<i64>, name: Vec<String>, len: Vec<i64>,
  fwd: Vec<u32>,   // 塩基（無ければ NONE）
}
impl Ctx {
  fn intern(&mut self, id: i64) -> u32 {
    if let Some(&k) = self.map.get(&id) { return k }
    let k = self.id.len() as u32; self.map.insert(id, k); self.id.push(id); self.name.push(format!("n{}", id)); self.len.push(0); self.fwd.push(NONE); k
  }
}

fn nthreads() -> usize {
  if let Ok(v) = std::env::var("AMIPA_MSA_THREADS") { if let Ok(n) = v.parse::<usize>() { return n.max(1) } }
  std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1).min(4)
}
// 要素ごとに f を、nt 本のスレッドで連続した塊に分けて（結果は 1 本のときと同じ）
fn par_each<T: Send>(v: &mut [T], nt: usize, f: &(dyn Fn(&mut T) + Sync)) {
  if nt <= 1 || v.len() < 2 { for x in v.iter_mut() { f(x) } return }
  let k = (v.len() + nt - 1) / nt;
  std::thread::scope(|sc| { for ch in v.chunks_mut(k) { sc.spawn(move || { for x in ch.iter_mut() { f(x) } }); } });
}
// 0..n を nt 個の連続した区間に分けて g(区間) → 文字列、順につなぐ
fn par_concat(n: usize, nt: usize, out: &mut String, g: &(dyn Fn(std::ops::Range<usize>, &mut String) + Sync)) {
  if nt <= 1 || n < 64 { g(0..n, out); return }
  let k = (n + nt - 1) / nt;
  let parts: Vec<String> = std::thread::scope(|sc| { let hs: Vec<_> = (0..n).step_by(k).map(|a| sc.spawn(move || { let mut s = String::new(); g(a..(a + k).min(n), &mut s); s })).collect(); hs.into_iter().map(|h| h.join().unwrap()).collect() });
  for p in parts { out.push_str(&p) }
}

pub struct Out { pub head: String, pub tail: String, pub ref_node: Option<i64> }

fn compute(m: Meta, gid: &[f64], ordv: &[f64], ors_in: &[u8]) -> Option<Out> {
  let prof = m.prof; let mut tp = Instant::now();
  let mut pf = |s: &str| { if prof { let n = Instant::now(); eprintln!("[msa-rs] {} {} ms", s, (n - tp).as_millis()); tp = n } };
  let mut ar = Arena { s: Vec::new(), rc: Vec::new() };
  let a_empty = ar.add(Vec::new()); let a_q = ar.add(b"?".to_vec()); let a_n = ar.add(b"N".to_vec());
  let mut cx = Ctx { map: FxHashMap::default(), id: Vec::new(), name: Vec::new(), len: Vec::new(), fwd: Vec::new() };
  // ---- 行 ----
  let total: usize = m.runs.iter().map(|r| r.n).sum();
  if gid.len() != total || ordv.len() != total || ors_in.len() != total { return None }
  let mut rows: Vec<Row> = Vec::with_capacity(m.runs.len());
  let mut node_ord: Vec<f64> = Vec::new(); let mut has_ord: Vec<bool> = Vec::new();
  let mut p = 0usize;
  for r in m.runs.into_iter() {
    let mut nodes = Vec::with_capacity(r.n); let mut ors = Vec::with_capacity(r.n);
    for i in p..p + r.n {
      let id = as_id(gid[i])?; let k = cx.intern(id) as usize;
      if node_ord.len() <= k { node_ord.resize(k + 1, -1.0); has_ord.resize(k + 1, false) }
      if !has_ord[k] { has_ord[k] = true; node_ord[k] = ordv[i] }   // dense_of_name（最初の dense）
      nodes.push(k as u32); ors.push(if ors_in[i] != 0 { 1 } else { 0 });
    }
    p += r.n;
    if let Some(rd) = &r.rd { for &g in &rd.tg { cx.intern(as_id(g)?); } }
    rows.push(Row { is_read: r.rd.is_some(), label: r.label, samp: r.samp, path: r.path, pi: r.pi, dir: r.dir, isref: r.isref, nodes, ors, brk_in: r.brk, cend: r.cend, rd: r.rd,
      rdocc: None, nins: 0, rins0: Vec::new(), rev: false, cflip: false, occ: Vec::new(), occ0: Vec::new(), occ_inv: Vec::new(), occ_st: Vec::new(), seq: Vec::new(), hseq: Vec::new(), occ_flip: Vec::new(),
      cells: Vec::new(), inv: Vec::new(), ends: (false, false), brk: Vec::new(), minus: false, rins: Vec::new(), occ_at: Vec::new(), s: Vec::new(), st: None, oc: Vec::new(),
      rins_out: Vec::new(), rext: Vec::new(), allele: 0 });
  }
  let leafset: FxHashSet<i64> = { let mut s = FxHashSet::default(); for &x in &m.leaves { s.insert(as_id(x)?); } s };
  // 塩基・参照位置（窓の外の id は使われないので、表にある分だけ）
  if m.seq_ids.len() != m.seqs.len() || m.rb_ids.len() != m.rb_v.len() { return None }
  for (i, &x) in m.seq_ids.iter().enumerate() {
    let id = as_id(x)?; if let Some(&k) = cx.map.get(&id) {
      let s = &m.seqs[i]; if !s.is_ascii() { return None }
      cx.len[k as usize] = s.len() as i64; cx.fwd[k as usize] = ar.add(s.as_bytes().to_vec());
    }
  }
  let nn = cx.id.len();
  node_ord.resize(nn, -1.0);
  let mut refbp: Vec<Option<f64>> = vec![None; nn];
  for (i, &x) in m.rb_ids.iter().enumerate() { if let Some(&k) = cx.map.get(&as_id(x)?) { refbp[k as usize] = Some(m.rb_v[i]) } }
  let mut has_rc: Vec<bool> = vec![false; nn];
  for &x in &m.rc_ids { if let Some(&k) = cx.map.get(&as_id(x)?) { has_rc[k as usize] = true } }
  let ln = |n: u32| cx.len[n as usize];
  let fwd_or = |n: u32, d: u32| { let f = cx.fwd[n as usize]; if f == NONE { d } else { f } };
  pf("入力");
  // ---- リードの行: cs を歩く ----
  for r in rows.iter_mut() {
    let rd = match &r.rd { Some(x) => x, None => continue };
    let ntk = rd.tg.len(); if rd.to.len() != ntk || rd.i0 > rd.i1 || rd.i1 >= ntk { return None }
    if !rd.cs.is_ascii() { return None }
    let ps = as_id(rd.ps)?;
    let tn: Vec<u32> = rd.tg.iter().map(|&g| cx.map[&(g as i64)]).collect();
    let mut of = Vec::with_capacity(ntk); let mut o2 = 0i64; for &n in &tn { of.push(o2); o2 += ln(n) }
    let (i0, i1) = (rd.i0, rd.i1);
    let lo_ = of[i0]; let hi_ = of[i1] + ln(tn[i1]);
    let mut bufs: Vec<Vec<u8>> = (i0..=i1).map(|t| vec![b'.'; ln(tn[t]) as usize]).collect();
    let mut tbase: Vec<u32> = vec![NONE; i1 - i0 + 1];
    let tok_at = |pos: i64| -> i64 {
      let (mut lo, mut hi) = (i0, i1 + 1); while lo < hi { let md = (lo + hi) >> 1; if pos < of[md] { hi = md } else { lo = md + 1 } }
      let t = lo as i64 - 1; if t < i0 as i64 { return -1 } let t = t as usize; if of[t] <= pos && pos < of[t] + ln(tn[t]) { t as i64 } else { -1 }
    };
    let mut nins = 0i64; let mut rins: Vec<(u32, i64, u32, usize)> = Vec::new();
    let cs = rd.cs.to_ascii_lowercase(); let b = cs.as_bytes(); let nb = b.len();
    let mut pos = ps; let mut i = 0usize;
    macro_rules! put { ($q:expr, $ch:expr) => {{ let q: i64 = $q; let t = tok_at(q); if t >= 0 { let t = t as usize; let k = (q - of[t]) as usize; let c: Option<u8> = $ch;
      let v = match c { Some(c) => c, None => { let mut bs = tbase[t - i0]; if bs == NONE { let f = fwd_or(tn[t], a_empty); bs = if rd.to[t] != 0 { f } else { ar.rc(f) }; tbase[t - i0] = bs } ar.get(bs)[k] } };
      bufs[t - i0][k] = v } }} }
    while i < nb {
      let c = b[i];
      if c == b':' && i + 1 < nb && b[i + 1].is_ascii_digit() {
        let mut j = i + 1; while j < nb && b[j].is_ascii_digit() { j += 1 }
        if j - i - 1 > 15 { return None }
        let lc: i64 = std::str::from_utf8(&b[i + 1..j]).ok()?.parse().ok()?;
        let (qa, qb) = (pos.max(lo_), (pos + lc).min(hi_)); let mut q = qa; while q < qb { put!(q, None); q += 1 }
        pos += lc; i = j;
      } else if c == b'*' && i + 2 < nb && b[i + 1].is_ascii_lowercase() && b[i + 2].is_ascii_lowercase() {
        if lo_ <= pos && pos < hi_ { put!(pos, Some(b[i + 2].to_ascii_uppercase())) }
        pos += 1; i += 3;
      } else if c == b'-' && i + 1 < nb && b[i + 1].is_ascii_lowercase() {
        let mut j = i + 1; while j < nb && b[j].is_ascii_lowercase() { j += 1 }
        let l = (j - i - 1) as i64; let (qa, qb) = (pos.max(lo_), (pos + l).min(hi_)); let mut q = qa; while q < qb { put!(q, Some(b'-')); q += 1 }
        pos += l; i = j;
      } else if c == b'+' && i + 1 < nb && b[i + 1].is_ascii_lowercase() {
        let mut j = i + 1; while j < nb && b[j].is_ascii_lowercase() { j += 1 }
        let l = (j - i - 1) as i64;
        if lo_ <= pos && pos < hi_ {
          nins += l; let t = tok_at(pos);
          if t >= 0 { let t = t as usize; let k_ = pos - of[t]; let sq: Vec<u8> = b[i + 1..j].iter().map(|c| c.to_ascii_uppercase()).collect(); let o = rd.to[t] != 0;
            let a = ar.add(sq); let a = if o { a } else { ar.rc(a) }; rins.push((tn[t], if o { k_ } else { ln(tn[t]) - k_ }, a, t)) }
        }
        i = j;
      } else { i += 1; continue }
      if pos >= hi_ { break }
    }
    let mut rdt: Vec<u32> = Vec::with_capacity(i1 - i0 + 1);
    for t in i0..=i1 { let w = std::mem::take(&mut bufs[t - i0]); let a = ar.add(w); rdt.push(if rd.to[t] != 0 { a } else { ar.rc(a) }) }
    let mut tpos: FxHashMap<usize, usize> = FxHashMap::default();
    for (k, &t) in rd.tix.iter().enumerate() { if t < i0 || t > i1 { return None } tpos.insert(t, k); }
    if rd.tix.len() != r.nodes.len() { return None }
    r.rdocc = Some(rd.tix.iter().map(|&t| rdt[t - i0]).collect());
    r.nins = nins;
    r.rins0 = rins.into_iter().filter_map(|(n, k, q, t)| tpos.get(&t).map(|&qq| (n, k, q, qq))).collect();
  }
  pf("リード: cs を歩く");
  // ---- 行の向き ----
  let ctrend = |seq: &mut dyn Iterator<Item = u32>| -> f64 {
    if !m.has_order { return 0.0 }
    let mut cs: Vec<f64> = Vec::new(); for n in seq { let v = node_ord[n as usize]; if v >= 0.0 { cs.push(v) } }
    if cs.len() >= 2 { sign_sum(&cs) } else { 0.0 }
  };
  for r in rows.iter_mut() { let (mut wp, mut wm) = (0i64, 0i64); for (i, &n) in r.nodes.iter().enumerate() { if r.ors[i] != 0 { wp += ln(n) } else { wm += ln(n) } } r.rev = wm > wp }
  let nr = rows.len();
  let mut bi = rows.iter().position(|r| r.isref).unwrap_or(0);
  if nr == 0 { bi = 0 }
  let mut fixed = vec![false; nr];
  if nr > 0 {
    let refdir = rows[bi].dir;
    for (k, r) in rows.iter_mut().enumerate() { let d = match r.dir { Some(d) if r.pi.is_some() => d, _ => continue }; r.rev = match refdir { Some(rd) => d != rd, None => d < 0.0 }; fixed[k] = true }
  }
  // 基準の行 = 合意の並びに最もよく沿う行（12-18）。msa.ts の同じ箇所の注記を参照
  if nr > 0 && m.has_order {
    let mut sp: Vec<i64> = Vec::with_capacity(nr); let mut sm: Vec<i64> = Vec::with_capacity(nr); let (mut vp, mut vm) = (0usize, 0usize);
    let mut seen: Vec<u32> = vec![NONE; nn];
    for (k, r) in rows.iter().enumerate() {
      if r.is_read { sp.push(-1); sm.push(-1); continue }
      let mut cs: Vec<f64> = Vec::new();
      let mut f = |n: u32| { if seen[n as usize] == k as u32 { return } seen[n as usize] = k as u32; let v = node_ord[n as usize]; if v >= 0.0 { cs.push(v) } };
      if r.rev { for &n in r.nodes.iter().rev() { f(n) } } else { for &n in r.nodes.iter() { f(n) } }
      let a = lis_idx(&cs).len() as i64; let neg: Vec<f64> = cs.iter().map(|x| -x).collect(); let b = lis_idx(&neg).len() as i64;
      sp.push(a); sm.push(b); if a > b { vp += 1 } else if b > a { vm += 1 }
    }
    let sc = if vm > vp { &sm } else { &sp }; let mut best = bi; for k in 0..nr { if sc[k] > sc[best] { best = k } }
    bi = best;
  }
  if nr > 0 {
    let disp = |r: &Row| -> Vec<u32> { if r.rev { r.nodes.iter().rev().cloned().collect() } else { r.nodes.clone() } };
    let bseq = disp(&rows[bi]);
    let mut bpos: Vec<u32> = vec![NONE; nn]; for (k, &n) in bseq.iter().enumerate() { if bpos[n as usize] == NONE { bpos[n as usize] = k as u32 } }
    let btrend = ctrend(&mut bseq.iter().cloned());
    for k in 0..nr {
      if k == bi { continue }
      let sq = disp(&rows[k]); let sh: Vec<f64> = sq.iter().filter_map(|&n| { let b = bpos[n as usize]; if b != NONE { Some(b as f64) } else { None } }).collect();
      let mut t = if sh.len() >= 2 { sign_sum(&sh) } else { 0.0 };
      if fixed[k] { if sh.len() >= 4 && -t >= f64::max(3.0, 0.3 * (sh.len() as f64 - 1.0)) { rows[k].rev = !rows[k].rev; rows[k].cflip = true } continue }
      if t == 0.0 && btrend != 0.0 { t = ctrend(&mut sq.iter().cloned()) * (if btrend > 0.0 { 1.0 } else { -1.0 }) }
      if t < 0.0 { rows[k].rev = !rows[k].rev }
    }
  }
  let has_h = rows.iter().any(|r| !r.is_read);
  let mut rc_votes: Vec<i64> = vec![0; nn];
  let mut stamp: Vec<u32> = vec![NONE; nn];
  for (ri, r) in rows.iter_mut().enumerate() {
    let vote = !(r.rdocc.is_some() && has_h); let rev = r.rev; let nl = r.nodes.len();
    let mut occ = Vec::with_capacity(nl); let mut oi = Vec::with_capacity(nl); let mut ost = Vec::with_capacity(nl);
    for (k, &n) in r.nodes.iter().enumerate() {
      let o = r.ors[k] != 0; let st = match &r.rdocc { Some(d) => d[k], None => fwd_or(n, a_q) }; let iv = (!o) != rev; let s = if iv { ar.rc(st) } else { st };
      occ.push(s); oi.push(iv); ost.push(st);
      if stamp[n as usize] == ri as u32 { continue } stamp[n as usize] = ri as u32;
      if iv { r.inv.push(n) } if vote { rc_votes[n as usize] += if iv { 1 } else { -1 } } r.cells.push(n);
    }
    if rev { occ.reverse(); oi.reverse(); ost.reverse() }
    r.rins = r.rins0.iter().map(|&(n, k, q, i)| (n, k, q, if rev { nl as i64 - 1 - i as i64 } else { i as i64 })).collect();
    let ce = r.cend;
    r.brk = r.brk_in.iter().filter(|&&(i, _)| 0.0 < i && i < nl as f64).map(|&(i, n)| { let i = i as usize; (r.nodes[i - 1], r.nodes[i], n.trunc()) }).collect();
    if r.brk_in.iter().any(|&(i, _)| i.fract() != 0.0) { return None }
    let mut h: Vec<u8> = Vec::new();
    match &r.rdocc {
      None => { for (i, &n) in r.nodes.iter().enumerate() { let f = fwd_or(n, a_n); let a = if r.ors[i] != 0 { f } else { ar.rc(f) }; h.extend_from_slice(ar.get(a)) } }
      Some(d) => { for (i, &st) in d.iter().enumerate() { let a = if r.ors[i] != 0 { st } else { ar.rc(st) }; for &c in ar.get(a) { if c != b'-' && c != b'.' { h.push(c) } } } }
    }
    r.hseq = h;
    r.minus = rev; r.ends = if rev { (ce.1, ce.0) } else { ce };
    r.seq = if rev { r.nodes.iter().rev().cloned().collect() } else { r.nodes.clone() };
    r.occ = occ; r.occ_inv = oi; r.occ_st = ost;
  }
  let norm_row = |r: &mut Row, ar: &mut Arena| {
    let mut occ = r.occ0.clone(); let n = r.seq.len(); let mut i = 0;
    while i < n {
      if !r.occ_inv[i] { i += 1; continue } let mut j = i; while j < n && r.occ_inv[j] { j += 1 }
      let (mut sum, mut big) = (0i64, false); for q in i..j { let l = ln(r.seq[q]); sum += l; if l > 3 { big = true } }
      if sum >= 10 || big { for q in i..j { occ[q] = if rc_votes[r.seq[q] as usize] > 0 { ar.rc(r.occ_st[q]) } else { r.occ_st[q] } } }
      i = j;
    }
    for q in 0..n { let nd = r.seq[q]; if !r.occ_inv[q] && rc_votes[nd as usize] > 0 && ln(nd) > 3 { occ[q] = ar.rc(r.occ_st[q]) } }
    r.occ = occ;
  };
  for r in rows.iter_mut() { r.occ0 = r.occ.clone(); norm_row(r, &mut ar) }
  pf("行の向き・文字");
  // ---- 列 ----
  let craw: Vec<usize> = if has_h { (0..nr).filter(|&i| !rows[i].is_read).collect() } else { (0..nr).collect() };
  let nc = craw.len(); let words = (nc + 63) / 64;
  let mut alln: Vec<u32> = Vec::new(); { let mut seen = vec![false; nn]; for &ri in &craw { for &n in &rows[ri].nodes { if !seen[n as usize] { seen[n as usize] = true; alln.push(n) } } } }
  alln.sort_by(|&a, &b| cx.id[a as usize].cmp(&cx.id[b as usize]));
  let mut aidx: Vec<u32> = vec![NONE; nn]; for (i, &n) in alln.iter().enumerate() { aidx[n as usize] = i as u32 }
  let mut present = Bits::new(alln.len(), words.max(1));
  for (ci, &ri) in craw.iter().enumerate() { for &n in &rows[ri].nodes { present.set(aidx[n as usize] as usize, ci) } }
  let psize: Vec<u32> = (0..alln.len()).map(|i| present.count(i)).collect();
  let pr = |n: u32| present.row(aidx[n as usize] as usize);
  let psz = |n: u32| psize[aidx[n as usize] as usize];
  let base_row = if nc > 0 && craw.contains(&bi) { bi } else { craw.iter().cloned().find(|&i| rows[i].isref).unwrap_or(if nc > 0 { craw[0] } else { return None }) };
  let mut is_inv = vec![false; nn]; let mut seg_pos: Vec<i64> = vec![i64::MIN; nn]; let mut ninv = 0usize;
  if m.has_order {
    let colof = |n: u32| node_ord[n as usize];
    let mut succ: Vec<Vec<u32>> = vec![Vec::new(); nn]; let mut eset: FxHashSet<(u32, u32)> = FxHashSet::default(); let mut succ_order: Vec<u32> = Vec::new();
    for &ri in &craw { let sq = &rows[ri].seq; for i in 0..sq.len().saturating_sub(1) { let (a, b) = (sq[i], sq[i + 1]); if eset.insert((a, b)) { if succ[a as usize].is_empty() { succ_order.push(a) } succ[a as usize].push(b) } } }
    let mut paired = vec![false; nn];
    for &a0 in &succ_order {
      let s_: Vec<u32> = succ[a0 as usize].iter().cloned().filter(|&n| !succ[n as usize].is_empty()).collect();
      if s_.len() < 2 || s_.len() > 16 { continue }
      for ia in 0..s_.len() { for ib in ia + 1..s_.len() {
        let (a, b) = (s_[ia], s_[ib]);
        let inter = succ[a as usize].iter().any(|&x| eset.contains(&(b, x))); if !inter { continue }
        if disjoint(pr(a), pr(b)) { paired[a as usize] = true; paired[b as usize] = true }
      } }
    }
    let need = std::cmp::max(2, (nc + 3) / 4) as u32;
    let invn: Vec<u32> = alln.iter().cloned().filter(|&n| !paired[n as usize] && psz(n) >= need && colof(n) >= 0.0).collect();
    for &n in &invn { is_inv[n as usize] = true } ninv = invn.len();
    let mut bposf: Vec<(u32, usize)> = Vec::new(); let mut has_b = vec![false; nn];
    for (k, &n) in rows[base_row].seq.iter().enumerate() { if is_inv[n as usize] && !has_b[n as usize] { has_b[n as usize] = true; bposf.push((n, k)) } }
    let mut prio: Vec<(f64, f64)> = vec![(0.0, 0.0); nn];
    { let mut bk: Vec<usize> = vec![0; nn]; for &(n, k) in &bposf { bk[n as usize] = k }
      for &n in &invn { prio[n as usize] = if has_b[n as usize] { (0.0, bk[n as usize] as f64) } else { (1.0, colof(n)) } } }
    let mut outs: Vec<Vec<u32>> = vec![Vec::new(); nn]; let mut oset: FxHashSet<(u32, u32)> = FxHashSet::default(); let mut indeg: Vec<i64> = vec![0; nn];
    for &ri in &craw { let sq: Vec<u32> = rows[ri].seq.iter().cloned().filter(|&n| is_inv[n as usize]).collect();
      for i in 0..sq.len().saturating_sub(1) { let (a, b) = (sq[i], sq[i + 1]); if a != b && oset.insert((a, b)) { outs[a as usize].push(b); indeg[b as usize] += 1 } } }
    let mut bl: Vec<(f64, usize)> = bposf.iter().map(|&(n, k)| (colof(n), k)).collect();
    bl.sort_by(|x, y| { let c = jcmp(x.0, y.0); let c = if c != 0 { c } else { jcmp(x.1 as f64, y.1 as f64) }; c.cmp(&0) });
    // 補間の表は基準の行の位置が合意の値について単調な点だけ（12-18）
    if !bl.is_empty() { let ks: Vec<f64> = bl.iter().map(|x| x.1 as f64).collect(); let nk: Vec<f64> = ks.iter().map(|x| -x).collect();
      let ip = lis_idx(&ks); let im = lis_idx(&nk); let pick = if im.len() > ip.len() { im } else { ip }; bl = pick.iter().map(|&i| bl[i]).collect() }
    if !bl.is_empty() { let xs: Vec<f64> = bl.iter().map(|x| x.0).collect(); let ys: Vec<f64> = bl.iter().map(|x| x.1 as f64).collect();
      for &n in &invn { if !has_b[n as usize] { prio[n as usize] = (0.0, interp(colof(n), &xs, &ys) + 1e-3) } } }
    let names = &cx.name;
    let lt = |x: &((f64, f64), u32), y: &((f64, f64), u32)| -> bool { let c = jcmp(x.0 .0, y.0 .0); if c != 0 { return c < 0 } let c = jcmp(x.0 .1, y.0 .1); if c != 0 { return c < 0 } cmp_bytes(names[x.1 as usize].as_bytes(), names[y.1 as usize].as_bytes()) < 0 };
    let mut heap = Heap { a: Vec::new(), lt };
    for &n in &invn { if indeg[n as usize] == 0 { heap.push((prio[n as usize], n)) } }
    let mut done = vec![false; nn]; let mut order: Vec<u32> = Vec::with_capacity(invn.len());
    while order.len() < invn.len() {
      if heap.a.is_empty() {
        let mut mm: u32 = NONE;
        for &n in &invn { if done[n as usize] { continue } if mm == NONE { mm = n; continue }
          let (a, b) = (prio[n as usize], prio[mm as usize]); let c = { let c = jcmp(a.0, b.0); if c != 0 { c } else { let c = jcmp(a.1, b.1); if c != 0 { c } else { jcmp(cx.id[n as usize] as f64, cx.id[mm as usize] as f64) } } }; if c < 0 { mm = n } }
        indeg[mm as usize] = 0; heap.push((prio[mm as usize], mm));
      }
      let (_, n) = heap.pop(); if done[n as usize] { continue }
      done[n as usize] = true; order.push(n);
      for &mm in &outs[n as usize] { indeg[mm as usize] -= 1; if indeg[mm as usize] == 0 && !done[mm as usize] { heap.push((prio[mm as usize], mm)) } }
    }
    for (k, &n) in order.iter().enumerate() { seg_pos[n as usize] = k as i64 }
  } else {
    for &n in &alln { if psz(n) as usize == nc { is_inv[n as usize] = true; ninv += 1 } }
    let mut cnt = 0i64;
    for (i, &n) in rows[base_row].seq.iter().enumerate() { if is_inv[n as usize] && seg_pos[n as usize] == i64::MIN { seg_pos[n as usize] = i as i64; cnt += 1 } }
    let mut nseg = cnt;
    for &ri in &craw { for &n in &rows[ri].seq { if is_inv[n as usize] && seg_pos[n as usize] == i64::MIN { seg_pos[n as usize] = nseg; nseg += 1 } } }
  }
  let _ = ninv;
  // 列の鍵 =（骨格の位置, 相, 枝の順位, 骨格からの bp）。相 0 = 最初の骨格より前、1 = 骨格のノード、2 = 骨格の後ろ（12-11）。
  //   骨格でない連なり（行の中で、隣り合う骨格の間）を、ノードを共有する連なりどうしで 1 つの枝にまとめ、枝ごとに続けて置く
  //   （以前は鍵が（骨格, bp）だけで、別々の経路のノードが bp で交互に並んだ）。枝の中は以前と同じく bp の順。
  //   どの行でも同じノード列（＝長さの並びも同じ）の枝どうしは 1 つの組にして列を分け合う（SNP など同じ長さの置き換えが 1 列に揃う）。
  //   組の順は 通る行の数の多い順 → 最小の行番号 → 組の番号。骨格のノードの相対順は変えない。msa.ts の JS 版と同じ手順
  let mut keyof: Vec<Option<(i64, i64, i64)>> = vec![None; nn];   // (骨格の位置, 相, bp)
  let mut krun: Vec<u32> = vec![NONE; nn];                         // 鍵を決めた連なりの番号
  let mut run_rows: Vec<usize> = Vec::new(); let mut run_seg: Vec<(i64, i64)> = Vec::new(); let mut run_nodes: Vec<Vec<u32>> = Vec::new();
  // 相 2 の鍵は、そのノードを通る行のうち一番後ろの骨格の後ろに置く（12-18。msa.ts の setk と同じ）
  { let mut setk = |n: u32, v: (i64, i64, i64), run: u32| { let rep = match keyof[n as usize] { None => true, Some(o) => run != NONE && o.1 == 2 && v.1 == 2 && v.0 > o.0 }; if rep { keyof[n as usize] = Some(v); krun[n as usize] = run } };
    for (ci, &ri) in craw.iter().enumerate() {
      let sq = &rows[ri].seq;
      if m.has_order {
        let mut add_run = |ns: Vec<u32>, seg: (i64, i64)| -> u32 { run_rows.push(ci); run_seg.push(seg); run_nodes.push(ns); (run_nodes.len() - 1) as u32 };
        if let Some(first) = sq.iter().position(|&n| is_inv[n as usize]) { if first > 0 {
          let sp = seg_pos[sq[first] as usize]; let ns: Vec<u32> = sq[..first].iter().rev().cloned().collect(); let run = add_run(ns, (sp, 0));
          let mut back = 0i64; for i in (0..first).rev() { back += ln(sq[i]); setk(sq[i], (sp, 0, -1 - back), run) } } }
        let sidx: Vec<usize> = (0..sq.len()).filter(|&i| is_inv[sq[i] as usize]).collect();
        for &i in &sidx { setk(sq[i], (seg_pos[sq[i] as usize], 1, -1), NONE) }
        for z in 0..sidx.len().saturating_sub(1) { let (a, b) = (sidx[z], sidx[z + 1]); if b <= a + 1 { continue }
          let (aa, bb) = (sq[a], sq[b]); let (base, rev) = if seg_pos[aa as usize] <= seg_pos[bb as usize] { (aa, false) } else { (bb, true) };
          let sp = seg_pos[base as usize]; let ns: Vec<u32> = if !rev { sq[a + 1..b].to_vec() } else { sq[a + 1..b].iter().rev().cloned().collect() };
          let run = add_run(ns.clone(), (sp, 2)); let mut off2 = ln(base);
          for &n in &ns { setk(n, (sp, 2, off2), run); off2 += ln(n) } }
        if let Some(&last) = sidx.last() { if last + 1 < sq.len() { let seg = seg_pos[sq[last] as usize]; let ns: Vec<u32> = sq[last + 1..].to_vec(); let run = add_run(ns.clone(), (seg, 2));
          let mut off2 = ln(sq[last]); for &n in &ns { setk(n, (seg, 2, off2), run); off2 += ln(n) } } }
        else if sidx.is_empty() && !sq.is_empty() { let run = add_run(sq.clone(), (-1, 2)); let mut off2 = 0i64; for &n in sq { setk(n, (-1, 2, off2), run); off2 += ln(n) } }
        continue;
      }
      let (mut seg, mut off2) = (-1i64, 0i64);
      for &n in sq { let l = ln(n); if is_inv[n as usize] { seg = seg_pos[n as usize]; off2 = 0; setk(n, (seg, 0, -1), NONE); off2 += l; continue } setk(n, (seg, 0, off2), NONE); off2 += l }
    } }
  // 骨格の後ろの連なりのノードの bp は、連なりをつないだ有向グラフの最長路で決め直す（12-11）。行ごとに入り口が違う 1 本の鎖
  //   （例: 長さの違う単純反復）でも、鎖の順に並ぶ（以前は入った行の bp で決まり、鎖の途中のノードが先頭に来て交互に並んだ）。閉路は (bp, id) の小さいノードで切る
  { let mut innode = vec![false; nn]; let mut nodes2: Vec<u32> = Vec::new(); let mut outs2: Vec<Vec<u32>> = vec![Vec::new(); nn]; let mut indeg2: Vec<u32> = vec![0; nn]; let mut eset2: FxHashSet<(u32, u32)> = FxHashSet::default();
    let is2 = |n: u32, keyof: &Vec<Option<(i64, i64, i64)>>, krun: &Vec<u32>| krun[n as usize] != NONE && matches!(keyof[n as usize], Some((_, 2, _)));
    for (k, ns) in run_nodes.iter().enumerate() { if run_seg[k].1 != 2 { continue }
      for &n in ns { if is2(n, &keyof, &krun) && !innode[n as usize] { innode[n as usize] = true; nodes2.push(n) } }
      for w in ns.windows(2) { let (a, b) = (w[0], w[1]); if a != b && innode[a as usize] && innode[b as usize] && eset2.insert((a, b)) { outs2[a as usize].push(b); indeg2[b as usize] += 1 } } }
    let mut off: Vec<i64> = vec![0; nn]; for &n in &nodes2 { off[n as usize] = keyof[n as usize].unwrap().2 }
    let mut done = vec![false; nn]; let mut ndone = 0usize; let mut st: Vec<u32> = nodes2.iter().cloned().filter(|&n| indeg2[n as usize] == 0).collect(); st.reverse();
    while ndone < nodes2.len() {
      if st.is_empty() { let mut mm = NONE; for &n in &nodes2 { if done[n as usize] { continue } if mm == NONE || (off[n as usize], cx.id[n as usize]) < (off[mm as usize], cx.id[mm as usize]) { mm = n } } st.push(mm) }
      let u = st.pop().unwrap(); if done[u as usize] { continue } done[u as usize] = true; ndone += 1;
      let ou = off[u as usize] + ln(u);
      for &v in &outs2[u as usize] { if done[v as usize] { continue } if ou > off[v as usize] { off[v as usize] = ou } indeg2[v as usize] -= 1; if indeg2[v as usize] == 0 { st.push(v) } }
    }
    for &n in &nodes2 { if let Some(k) = keyof[n as usize].as_mut() { k.2 = off[n as usize] } } }
  // 枝 = ノードを共有する連なりの集まり（union-find）→ 組 → 順位
  let mut crank: Vec<i64> = vec![0; run_nodes.len()];   // 連なり → その組の順位
  if !run_nodes.is_empty() {
    let mut par: Vec<u32> = vec![NONE; nn];
    fn find(par: &mut [u32], x: u32) -> u32 { let mut r = x; while par[r as usize] != r { r = par[r as usize] } let mut y = x; while par[y as usize] != r { let nx = par[y as usize]; par[y as usize] = r; y = nx } r }
    for ns in &run_nodes { for &n in ns { if par[n as usize] == NONE { par[n as usize] = n } } }
    for ns in &run_nodes { for w in ns.windows(2) { let (a, b) = (find(&mut par, w[0]), find(&mut par, w[1])); if a != b { if a < b { par[b as usize] = a } else { par[a as usize] = b } } } }
    // 枝ごと: 最初の連なり・どの連なりも同じノード列か
    let mut comp_of_run: Vec<u32> = Vec::with_capacity(run_nodes.len()); let mut cfirst: FxHashMap<u32, usize> = FxHashMap::default(); let mut cuni: FxHashMap<u32, bool> = FxHashMap::default();
    for (k, ns) in run_nodes.iter().enumerate() { let c = find(&mut par, ns[0]); comp_of_run.push(c)
      ; match cfirst.get(&c) { None => { cfirst.insert(c, k); cuni.insert(c, true); } Some(&f) => { if run_nodes[f] != *ns { cuni.insert(c, false); } } } }
    // 組: どの連なりも同じノード列の枝は（骨格の位置, 相, 長さの並び）で、それ以外は枝ごとに 1 つ
    let mut cls_key: FxHashMap<(i64, i64, Vec<i64>), usize> = FxHashMap::default(); let mut cls_of_comp: FxHashMap<u32, usize> = FxHashMap::default(); let mut ncls = 0usize;
    for k in 0..run_nodes.len() { let c = comp_of_run[k]; if cls_of_comp.contains_key(&c) { continue } let f = cfirst[&c];
      let id = if cuni[&c] { let key = (run_seg[f].0, run_seg[f].1, run_nodes[f].iter().map(|&n| ln(n)).collect::<Vec<i64>>()); *cls_key.entry(key).or_insert_with(|| { ncls += 1; ncls - 1 }) } else { ncls += 1; ncls - 1 };
      cls_of_comp.insert(c, id); }
    let mut crow: Vec<FxHashSet<usize>> = vec![FxHashSet::default(); ncls]; let mut cmin: Vec<usize> = vec![usize::MAX; ncls];
    for k in 0..run_nodes.len() { let cl = cls_of_comp[&comp_of_run[k]]; crow[cl].insert(run_rows[k]); cmin[cl] = cmin[cl].min(run_rows[k]) }
    let mut ord: Vec<usize> = (0..ncls).collect(); ord.sort_by(|&a, &b| crow[b].len().cmp(&crow[a].len()).then(cmin[a].cmp(&cmin[b])).then(a.cmp(&b)));
    let mut rank = vec![0i64; ncls]; for (r, &cl) in ord.iter().enumerate() { rank[cl] = r as i64 }
    for k in 0..run_nodes.len() { crank[k] = rank[cls_of_comp[&comp_of_run[k]]] }
  }
  let mut bykey: Vec<((i64, i64, i64, i64), Vec<u32>)> = Vec::new(); { let mut kmap: FxHashMap<(i64, i64, i64, i64), usize> = FxHashMap::default();
    for &n in &alln { let key = match keyof[n as usize] { Some((s, p, o)) => (s, p, if krun[n as usize] == NONE { 0 } else { crank[krun[n as usize] as usize] }, o), None => (-2, 0, 0, cx.id[n as usize]) };
      match kmap.get(&key) { Some(&i) => bykey[i].1.push(n), None => { kmap.insert(key, bykey.len()); bykey.push((key, vec![n])) } } } }
  bykey.sort_by(|a, b| a.0.cmp(&b.0));
  let mut groups: Vec<Vec<u32>> = Vec::new();
  for (_, ns) in &bykey {
    let mut members = ns.clone(); members.sort_by(|&a, &b| psz(b).cmp(&psz(a)));
    let mut pools: Vec<(Vec<u32>, Vec<u64>)> = Vec::new();
    for &n in &members { let mut put = false; let pn = pr(n);
      for pl in pools.iter_mut() { if disjoint(pn, &pl.1) && ln(n) == ln(pl.0[0]) { pl.0.push(n); for (x, y) in pl.1.iter_mut().zip(pn) { *x |= *y } put = true; break } }
      if !put { pools.push((vec![n], pn.to_vec())) } }
    for pl in pools { groups.push(pl.0) }
  }
  let mut gidx: Vec<i64> = vec![-1; nn]; for (gi, g) in groups.iter().enumerate() { for &n in g { if gidx[n as usize] < 0 { gidx[n as usize] = gi as i64 } } }
  pf("列の区切り");
  let lis_len = |v: &mut dyn Iterator<Item = i64>| -> usize { let mut t: Vec<i64> = Vec::new(); for x in v { let k = bisect_left_i(&t, x); if k == t.len() { t.push(x) } else { t[k] = x } } t.len() };
  if has_h { for r in rows.iter_mut() {
    if !r.is_read { continue }
    // リードの向き（12-22）: 両方の向きで fold_inv と同じ折り返しをしてみて、折り返した後の LIS が長い向き（msa.ts の foldLis と同じ手順・理由はそちら）
    let mut g: Vec<i64> = Vec::new(); let mut d: Vec<bool> = Vec::new(); let mut w: Vec<i64> = Vec::new();
    for (k, &n) in r.seq.iter().enumerate() { let gi = gidx[n as usize]; if gi < 0 { continue } g.push(gi); d.push(r.occ_inv[k] != (rc_votes[n as usize] > 0)); w.push(ln(n)) }
    let fold_lis = |g: &[i64], d: &[bool], w: &[i64]| -> usize { let mut v = g.to_vec(); let mut s = 0usize;
      while s < g.len() { let mut e = s; while e + 1 < g.len() && g[e + 1] < g[e] { e += 1 }
        if e > s { let (mut fb, mut tb) = (0i64, 0i64); for q in s..=e { tb += w[q]; if d[q] { fb += w[q] } } if 2 * fb > tb { for q in s..=e { v[q] = g[s + e - q] } } }
        s = e + 1 }
      lis_len(&mut v.into_iter()) };
    let gr: Vec<i64> = g.iter().rev().cloned().collect(); let dr: Vec<bool> = d.iter().rev().map(|x| !*x).collect(); let wr: Vec<i64> = w.iter().rev().cloned().collect();
    if fold_lis(&gr, &dr, &wr) <= fold_lis(&g, &d, &w) { continue }
    let l = r.seq.len() as i64; r.seq.reverse(); r.occ_st.reverse(); r.occ_inv.reverse(); for x in r.occ_inv.iter_mut() { *x = !*x }
    r.occ0.reverse(); for x in r.occ0.iter_mut() { *x = ar.rc(*x) } norm_row(r, &mut ar);
    r.minus = !r.minus; r.ends = (r.ends.1, r.ends.0);
    for x in r.rins.iter_mut() { x.3 = l - 1 - x.3 }
    let mut seen: FxHashSet<u32> = FxHashSet::default(); let mut inv = Vec::new();
    for (q, &n) in r.seq.iter().enumerate() { if seen.insert(n) { if r.occ_inv[q] { inv.push(n) } } }
    r.inv = inv;
  } }
  // 出現 → 列の鍵
  let mut is_c = vec![false; nr]; for &i in &craw { is_c[i] = true }
  let mut copies_after: FxHashMap<i64, Vec<(i64, u32)>> = FxHashMap::default(); let mut cpset: FxHashSet<(i64, i64, u32)> = FxHashSet::default();
  let order_rows: Vec<usize> = (0..nr).filter(|&i| is_c[i]).chain((0..nr).filter(|&i| !is_c[i])).collect();
  for &ri in &order_rows {
    let mk = is_c[ri]; let r = &mut rows[ri];
    // 行の中の逆位の区間を主の列に重ねる（12-18）。msa.ts の foldInv と同じ手順
    { let n = r.seq.len(); r.occ_flip = vec![0; n];   // 裏返した区間の番号（1 から。0 ＝裏返していない）
      let si: Vec<usize> = (0..n).filter(|&k| gidx[r.seq[k] as usize] >= 0).collect();
      let mut segs: Vec<(usize, usize)> = Vec::new(); let mut s = 0usize;
      while s < si.len() {
        let mut e = s; while e + 1 < si.len() && gidx[r.seq[si[e + 1]] as usize] < gidx[r.seq[si[e]] as usize] { e += 1 }
        if e > s { let (mut fb, mut tb) = (0i64, 0i64); for q in s..=e { let k = si[q]; let nd = r.seq[k]; let l = ln(nd); tb += l; if r.occ_inv[k] != (rc_votes[nd as usize] > 0) { fb += l } } if 2 * fb > tb { segs.push((si[s], si[e])) } }
        s = e + 1;
      }
      if !segs.is_empty() {
        let (sq, st, oi, o0) = (r.seq.clone(), r.occ_st.clone(), r.occ_inv.clone(), r.occ0.clone());
        for (z, &(a, b)) in segs.iter().enumerate() { for k in a..=b { let m = a + b - k; r.seq[k] = sq[m]; r.occ_st[k] = st[m]; r.occ_inv[k] = !oi[m]; r.occ0[k] = ar.rc(o0[m]); r.occ_flip[k] = z as u32 + 1 } }
        norm_row(r, &mut ar);
        for x in r.rins.iter_mut() { for &(a, b) in &segs { if x.3 >= a as i64 && x.3 <= b as i64 { x.3 = (a + b) as i64 - x.3; break } } }
      } }
    let seqi: Vec<usize> = (0..r.seq.len()).filter(|&k| gidx[r.seq[k] as usize] >= 0).collect();
    let gl: Vec<i64> = seqi.iter().map(|&k| gidx[r.seq[k] as usize]).collect();
    let mut tails: Vec<i64> = Vec::new(); let mut tidx: Vec<usize> = Vec::new(); let mut prev: Vec<i64> = vec![-1; gl.len()];
    for (i, &v) in gl.iter().enumerate() { let k = bisect_left_i(&tails, v); if k > 0 { prev[i] = tidx[k - 1] as i64 } if k == tails.len() { tails.push(v); tidx.push(i) } else { tails[k] = v; tidx[k] = i } }
    let mut keep = vec![false; gl.len()]; let mut k: i64 = if let Some(&t) = tidx.last() { t as i64 } else { -1 }; while k >= 0 { keep[k as usize] = true; k = prev[k as usize] }
    let (mut anchor, mut j) = (-1i64, 0i64);
    for i in 0..seqi.len() { let n = r.seq[seqi[i]];
      if keep[i] { anchor = gl[i]; j = 0; r.occ_at.push((Key::G(gl[i]), seqi[i])); continue }
      let key = Key::C(anchor, j, n); j += 1;
      if !cpset.contains(&(anchor, j - 1, n)) { if !mk { continue } cpset.insert((anchor, j - 1, n)); copies_after.entry(anchor).or_default().push((j - 1, n)) }
      r.occ_at.push((key, seqi[i]));
    }
  }
  let sort_cp = |a: &Vec<(i64, u32)>| -> Vec<(i64, u32)> { let mut v = a.clone(); v.sort_by(|x, y| { let c = jcmp(x.0 as f64, y.0 as f64); let c = if c != 0 { c } else { cmp_bytes(cx.name[x.1 as usize].as_bytes(), cx.name[y.1 as usize].as_bytes()) }; c.cmp(&0) }); v };
  // final: (ノード, 鍵)
  let mut fin: Vec<(Vec<u32>, Key, bool)> = Vec::new();
  if let Some(v) = copies_after.get(&-1) { for c in sort_cp(v) { fin.push((vec![c.1], Key::C(-1, c.0, c.1), true)) } }
  let mut used_g = vec![false; groups.len()]; for r in &rows { for (k, _) in &r.occ_at { if let Key::G(g) = k { used_g[*g as usize] = true } } }
  for (gi, g) in groups.iter().enumerate() {
    if used_g[gi] { fin.push((g.clone(), Key::G(gi as i64), false)) }
    if let Some(v) = copies_after.get(&(gi as i64)) { for c in sort_cp(v) { fin.push((vec![c.1], Key::C(gi as i64, c.0, c.1), true)) } }
  }
  struct Col { fi: u32, ell: bool, off: i64 }
  struct FinMeta { rb: Option<f64>, ri: Option<usize>, w: i64 }
  let mut fm: Vec<FinMeta> = Vec::with_capacity(fin.len());
  let mut cols: Vec<Col> = Vec::new();
  for (fi, (g, _, _)) in fin.iter().enumerate() {
    let ri = g.iter().position(|&n| refbp[n as usize].is_some()); let rb = ri.map(|i| refbp[g[i] as usize].unwrap());
    let mut w = 0i64; for &n in g { w = w.max(ln(n)) } fm.push(FinMeta { rb, ri, w }); if w == 0 { continue }
    let fi = fi as u32;
    if (w as f64) <= m.cap { for k in 0..w { cols.push(Col { fi, ell: false, off: k }) } }
    else { for k in 0..HEAD { cols.push(Col { fi, ell: false, off: k }) } cols.push(Col { fi, ell: true, off: 0 }); for k in w - TAIL..w { cols.push(Col { fi, ell: false, off: k }) } }
  }
  pf("列");
  let so_of = |n: u32, k: i64| -> i64 { let l = ln(n); if k >= l { -1 } else if rc_votes[n as usize] > 0 { l - 1 - k } else { k } };
  let mut cols_of_key: FxHashMap<Key, Vec<usize>> = FxHashMap::default();
  for (ci, c) in cols.iter().enumerate() { cols_of_key.entry(fin[c.fi as usize].1).or_default().push(ci) }
  let ncol = cols.len();
  let pad_dots = |s: &mut Vec<u8>| { let f = s.iter().position(|&c| c != b'-' && c != b'~'); match f { None => { for c in s.iter_mut() { *c = b'.' } } Some(i0) => { let i1 = s.iter().rposition(|&c| c != b'-' && c != b'~').unwrap(); for c in s[..i0].iter_mut() { *c = b'.' } for c in s[i1 + 1..].iter_mut() { *c = b'.' } } } };
  let row_str = |occ: &[u32], oc: &[i32], ar: &Arena| -> Vec<u8> { let mut b = Vec::with_capacity(ncol);
    for ci in 0..ncol { let k = oc[ci]; if k < 0 { b.push(45); continue } let c = &cols[ci]; if c.ell { b.push(126); continue } let s0 = ar.get(occ[k as usize]); let o = c.off; b.push(if o < 0 { 0 } else if (o as usize) < s0.len() { s0[o as usize] } else { 45 }) }
    b };
  let nt = nthreads(); let nt_rows = if nr * ncol >= 200_000 { nt } else { 1 };
  { let ar = &ar; let cok = &cols_of_key;
    par_each(&mut rows, nt_rows, &|r: &mut Row| {
      let mut oc = vec![-1i32; ncol];
      for (k, v) in &r.occ_at { if let Some(cs) = cok.get(k) { for &ci in cs { oc[ci] = *v as i32 } } }
      let mut s = row_str(&r.occ, &oc, ar); pad_dots(&mut s);
      let same = r.occ0.len() == r.occ.len() && r.occ0.iter().zip(&r.occ).all(|(&a, &b)| ar.eq(a, b));
      r.st = if same { None } else { let mut t = row_str(&r.occ0, &oc, ar); pad_dots(&mut t); Some(t) };
      // 逆位の中で終わるリードの折り返しの継ぎ目の列を '-' でなく '.' に（12-22。msa.ts の foldGaps と同じ手順・理由はそちら）
      if r.is_read && r.occ_flip.iter().any(|&z| z > 0) {
        let fl = &r.occ_flip; let n = fl.len(); let mut ed: Vec<(i32, i32)> = Vec::new(); let mut a = 0usize;
        while a < n { if fl[a] == 0 { a += 1; continue } let mut b = a; while b + 1 < n && fl[b + 1] == fl[a] { b += 1 }
          if b == n - 1 && a > 0 { ed.push(((a - 1) as i32, a as i32)) } if a == 0 && b < n - 1 { ed.push((b as i32, (b + 1) as i32)) } a = b + 1 }
        for (p, q) in ed {
          let cl = oc.iter().rposition(|&k| k == p); let cr = oc.iter().position(|&k| k == q);
          if let (Some(cl), Some(cr)) = (cl, cr) { if cr > cl + 1 { for ci in cl + 1..cr { if s[ci] == b'-' { s[ci] = b'.' } if let Some(t) = r.st.as_mut() { if t[ci] == b'-' { t[ci] = b'.' } } } } }
        }
      }
      r.s = s; r.oc = oc;
    }); }
  pf("行の文字列");
  let hraw: Vec<usize> = (0..nr).filter(|&i| !rows[i].is_read).collect();
  // 窓 [lo, hi) を全長の列の上で持つ（JS は文字列と列を切り詰めるが、位置は同じ）
  let (mut lo, mut hi) = (0usize, ncol);
  if ncol > 0 {
    let mut t0 = 0usize; while t0 < std::cmp::min(40, ncol - 1) && hraw.iter().any(|&i| rows[i].s[t0] == b'.' && !rows[i].ends.0) { t0 += 1 }
    let mut t1 = ncol; while t1 - 1 > t0 && ncol - t1 < 40 && hraw.iter().any(|&i| rows[i].s[t1 - 1] == b'.' && !rows[i].ends.1) { t1 -= 1 }
    lo = t0; hi = t1;
  }
  { let n = hi - lo;
    let intidx: Vec<usize> = (0..n).filter(|&ci| fin[cols[lo + ci].fi as usize].0.iter().any(|&nd| leafset.contains(&cx.id[nd as usize]))).collect();
    let (a, mut b);
    if !intidx.is_empty() { a = intidx[0].saturating_sub(3); b = std::cmp::min(n, intidx[intidx.len() - 1] + 4) }
    else {
      let is_var = |ci: usize| -> bool { let mut v0: Option<u8> = None; for &i in &hraw { let ch = rows[i].s[lo + ci]; if ch == b'~' || ch == b'.' { continue } match v0 { None => v0 = Some(ch), Some(x) => if x != ch { return true } } } false };
      let varidx: Vec<usize> = (0..n).filter(|&ci| is_var(ci)).collect();
      if !varidx.is_empty() { a = varidx[0].saturating_sub(3); b = std::cmp::min(n, varidx[varidx.len() - 1] + 4) } else { a = 0; b = n }
    }
    let max_cols = m.max_cols;
    if max_cols != 0.0 && ((b - a) as f64) > max_cols { b = a + max_cols as usize }
    hi = lo + b; lo += a;
  }
  let ncols = hi - lo;
  let variant: Vec<bool> = (0..ncols).map(|ci| { let mut v0: Option<u8> = None; for &i in &hraw { let ch = rows[i].s[lo + ci]; if ch == b'~' || ch == b'.' { continue } match v0 { None => v0 = Some(ch), Some(x) => if x != ch { return true } } } false }).collect();
  pf("切り詰め");
  // リードの印（列に置かれなかった通過）
  for r in rows.iter_mut() {
    if !r.is_read { continue }
    let mut placed: FxHashMap<usize, (i64, i64)> = FxHashMap::default();
    for (k, v) in &r.occ_at { if let Some(cs) = cols_of_key.get(k) { for &c0 in cs { if c0 < lo || c0 >= hi { continue } let ci = (c0 - lo) as i64; let e = placed.entry(*v).or_insert((ci, ci)); if ci < e.0 { e.0 = ci } if ci > e.1 { e.1 = ci } } } }
    if placed.is_empty() { continue }
    let mut pk: Vec<usize> = placed.keys().cloned().collect(); pk.sort();
    let (lok, hik) = (pk[0], pk[pk.len() - 1]); let sq = &r.seq; let mut i = 0usize;
    while i < sq.len() {
      if placed.contains_key(&i) || i < lok || i > hik { i += 1; continue }
      let mut j = i; while j < sq.len() && !placed.contains_key(&j) { j += 1 }
      let mut bases: Vec<u8> = Vec::new(); for q in i..j { for &c in ar.get(r.occ0[q]) { if c != b'-' && c != b'.' { bases.push(c) } } }
      if !bases.is_empty() {
        let l = bisect_left_u(&pk, i); let prv = if l > 0 { Some(pk[l - 1]) } else { None };
        let h = bisect_left_u(&pk, j); let nxt = if h < pk.len() { Some(pk[h]) } else { None };
        let (ci, side) = match prv { Some(p) => (placed[&p].1, 1), None => (placed[&nxt?].0, 0) };
        let nn_ = &sq[i..j]; let kind = if nn_.iter().all(|&n| gidx[n as usize] >= 0) { "株より多い周回" } else { "株に無い経路" };
        let mut t = format!("{}（ノード {} 個: ", kind, nn_.len());
        for (z, &n) in nn_.iter().take(4).enumerate() { if z > 0 { t.push(' ') } t.push_str(&cx.name[n as usize]) }
        if nn_.len() > 4 { t.push_str(" …") } t.push('）');
        r.rext.push((ci, side, bases, t));
      }
      i = j;
    }
  }
  pf("リードの印");
  if rows.iter().any(|r| !r.rins.is_empty()) { for r in rows.iter_mut() {
    if r.rins.is_empty() { continue }
    let mut want: FxHashMap<i64, FxHashMap<u32, FxHashSet<i64>>> = FxHashMap::default();
    for &(n0, k, _, q) in &r.rins { let st = want.entry(q).or_default().entry(n0).or_default(); for d in -2..=1 { st.insert(k + d); } }
    #[derive(PartialEq, Eq, Hash, Clone, Copy)] enum SK { V(i64), Ell }
    let mut so_at: FxHashMap<(i64, u32, SK), i64> = FxHashMap::default();
    for ci in 0..ncols { let q = r.oc[lo + ci]; if q < 0 { continue } let q = q as i64; let wq = match want.get(&q) { Some(w) => w, None => continue }; let c = &cols[lo + ci];
      for &n in &fin[c.fi as usize].0 { let ws = match wq.get(&n) { Some(w) => w, None => continue };
        if c.ell { so_at.entry((q, n, SK::Ell)).or_insert(ci as i64); } else { let v = so_of(n, c.off); if v >= 0 && ws.contains(&v) { so_at.insert((q, n, SK::V(v)), ci as i64); } } } }
    let mut out: Vec<(i64, i64, u32)> = Vec::new();
    for &(n0, k, sq, q) in &r.rins {
      let g = |kk: SK| so_at.get(&(q, n0, kk)).cloned();
      let (a, b) = (g(SK::V(k - 1)), g(SK::V(k)));
      let (ci, side) = if let (Some(a), Some(b)) = (a, b) { (a.max(b), 0) }
        else if let Some(b) = b { (b, if g(SK::V(k + 1)).unwrap_or(b + 1) > b { 0 } else { 1 }) }
        else if let Some(a) = a { (a, if g(SK::V(k - 2)).unwrap_or(a - 1) < a { 1 } else { 0 }) }
        else if let Some(e) = g(SK::Ell) { (e, 2) } else { continue };
      if r.s[lo + ci as usize] == b'.' { continue }
      out.push((ci, side, sq));
    }
    r.rins_out = out;
  } }
  pf("リードの挿入");
  let mut gseq: Vec<usize> = Vec::with_capacity(ncols); { let mut g: i64 = -1; let mut last: Option<u32> = None;
    for ci in 0..ncols { let fi = cols[lo + ci].fi; let same = match last { Some(l) => l == fi || fin[l as usize].0 == fin[fi as usize].0, None => false }; if !same { g += 1; last = Some(fi) } gseq.push(g as usize) } }
  // 並べ替え・アレル
  let mut ord: Vec<usize> = (0..nr).collect();
  ord.sort_by(|&i, &j| { let (a, b) = (&rows[i], &rows[j]);
    let c = jcmp(if a.isref { 0.0 } else { 1.0 }, if b.isref { 0.0 } else { 1.0 }); let c = if c != 0 { c } else { cmp_bytes(&a.s[lo..hi], &b.s[lo..hi]) }; let c = if c != 0 { c } else { cmp_utf16(&a.label, &b.label) };
    let c = if c != 0 { c } else { i as i32 - j as i32 }; c.cmp(&0) });
  let al = { let mut aid: FxHashMap<&[u8], usize> = FxHashMap::default(); let mut nu = 0usize; let mut al = vec![0usize; nr];
    for &i in &ord { let s = &rows[i].s[lo..hi]; let v = *aid.entry(s).or_insert_with(|| { nu += 1; nu - 1 }); al[i] = v } al };
  for (i, r) in rows.iter_mut().enumerate() { r.allele = al[i] }
  let nallele = { let mut s: FxHashSet<&[u8]> = FxHashSet::default(); for r in &rows { s.insert(&r.s[lo..hi]); } s.len() };
  // 参照の最小
  let mut min_a: Option<(f64, u32)> = None;
  for ci in 0..ncols { let fi = cols[lo + ci].fi; let rb = match fm[fi as usize].rb { Some(v) if v != 0.0 && !v.is_nan() => v, _ => continue };
    match min_a { None => min_a = Some((rb, fi)), Some((mb, mf)) => {
      let c = jcmp(rb, mb); let c = if c != 0 { c } else { let (x, y) = (&fin[fi as usize].0, &fin[mf as usize].0); let mut c = 0; for z in 0..x.len().min(y.len()) { c = cmp_bytes(cx.name[x[z] as usize].as_bytes(), cx.name[y[z] as usize].as_bytes()); if c != 0 { break } } if c != 0 { c } else { x.len() as i32 - y.len() as i32 } };
      if c < 0 { min_a = Some((rb, fi)) } } } }
  let ref_node = min_a.and_then(|(_, fi)| fin[fi as usize].0.iter().find(|&&n| has_rc[n as usize]).map(|&n| cx.id[n as usize]));
  pf("並べ替え・アレル");
  // ---- 出力 ----
  let mut head = String::new();
  head.push_str("{\"name\":"); js_str(&mut head, &m.label); head.push_str(",\"bp\":"); match min_a { Some((b, _)) => js_num(&mut head, b), None => head.push_str("null") } head.push_str(",\"refname\":");
  let est: usize = rows.iter().map(|r| 3 * ncols + r.hseq.len() + 200).sum::<usize>() + ncols * 80;
  let mut o = String::with_capacity(est);
  o.push_str(",\"nrow\":"); js_int(&mut o, nr as i64); o.push_str(",\"nallele\":"); js_int(&mut o, nallele as i64);
  o.push_str(",\"scan\":{\"leaves\":"); js_num(&mut o, m.n_leaves); o.push_str(",\"contigs\":"); js_num(&mut o, m.n_contigs); o.push_str(",\"tokens\":"); js_num(&mut o, m.ntok_all); o.push('}');
  let write_cols = |rg: std::ops::Range<usize>, o: &mut String| { for ci in rg {
    let c = &cols[lo + ci]; let (g, key, _) = &fin[c.fi as usize]; let f = &fm[c.fi as usize];
    if ci > 0 { o.push(',') }
    o.push_str(if c.ell { "{\"kind\":\"ell\",\"nodes\":[" } else { "{\"kind\":\"base\",\"nodes\":[" });
    for (z, &n) in g.iter().enumerate() { if z > 0 { o.push(',') } js_str(o, &cx.name[n as usize]) }
    o.push_str("],\"g\":"); js_int(o, gseq[ci] as i64); o.push_str(",\"rb\":"); match f.rb { Some(v) => js_num(o, v), None => o.push_str("null") }
    o.push_str(",\"variant\":"); js_bool(o, variant[ci]);
    if c.ell { o.push_str(",\"bp\":"); js_int(o, f.w) } else {
      o.push_str(",\"off\":"); js_int(o, c.off); o.push_str(",\"so\":["); for (z, &n) in g.iter().enumerate() { if z > 0 { o.push(',') } js_int(o, so_of(n, c.off)) } o.push(']') }
    o.push_str(",\"nl\":"); js_int(o, f.w); o.push_str(",\"cp\":"); o.push(if matches!(key, Key::C(..)) { '1' } else { '0' });
    o.push_str(",\"ri\":"); match f.ri { Some(v) => js_int(o, v as i64), None => o.push_str("null") } o.push('}');
  } };
  // 12-15（mem）: 列の JSON を別に作り、その FNV-1a 64 を colsig として出す（readsOnly のときは列を省く。株の行の内容は列と同じ材料から決まる）
  let mut oc = String::with_capacity(ncols * 80);
  par_concat(ncols, if ncols >= 20_000 { nt } else { 1 }, &mut oc, &write_cols);
  let colsig = { let mut h: u64 = 0xcbf29ce484222325; for &b in oc.as_bytes() { h ^= b as u64; h = h.wrapping_mul(0x100000001b3) } h };
  o.push_str(",\"ncol\":"); js_int(&mut o, ncols as i64); o.push_str(",\"colsig\":\""); o.push_str(&format!("{:016x}", colsig)); o.push('"');
  if m.reads_only {
    // 全部の並び（ord）の中でのリードの行の位置 zr と、株の行のアレル番号 ha（株の行の並びの順）。画面はこれで全部を受けたときと同じ行の並び・アレル番号に組み直す
    o.push_str(",\"zr\":["); let mut first = true; for (z, &i) in ord.iter().enumerate() { if rows[i].is_read { if !first { o.push(',') } first = false; js_int(&mut o, z as i64) } } o.push(']');
    o.push_str(",\"ha\":["); let mut first = true; for &i in ord.iter() { if !rows[i].is_read { if !first { o.push(',') } first = false; js_int(&mut o, rows[i].allele as i64) } } o.push(']');
  }
  if !m.reads_only {
    // 12-18: 逆相補で並べたノードの id（列に出る順）。画面が全リードの鎖別の本数（/trav/readtally）を頼むときに使う
    o.push_str(",\"rcn\":["); let mut seen: FxHashSet<u32> = FxHashSet::default(); let mut first = true;
    for ci in 0..ncols { let (g, _, _) = &fin[cols[lo + ci].fi as usize]; for &n in g.iter() { if rc_votes[n as usize] > 0 && seen.insert(n) { if !first { o.push(',') } first = false; o.push_str(&cx.name[n as usize][1..]) } } }
    o.push(']');
  }
  if m.reads_only { o.push_str(",\"readsOnly\":true,\"cols\":[") } else { o.push_str(",\"cols\":["); o.push_str(&oc) }
  drop(oc);
  let ordw: Vec<usize> = if m.reads_only { ord.iter().cloned().filter(|&i| rows[i].is_read).collect() } else { ord.clone() };
  let nw = ordw.len();
  o.push_str("],\"rows\":[");
  let write_rows = |rg: std::ops::Range<usize>, o: &mut String| { for z in rg { let i = ordw[z];
    let r = &rows[i]; if z > 0 { o.push(',') }
    o.push_str("{\"pi\":"); match r.pi { Some(v) => js_num(o, v), None => o.push_str("null") }
    o.push_str(",\"samp\":"); js_str(o, &r.samp); o.push_str(",\"label\":"); js_str(o, &r.label); o.push_str(",\"path\":"); js_str(o, &r.path);
    o.push_str(if r.minus { ",\"strand\":\"-\",\"seq\":" } else { ",\"strand\":\"+\",\"seq\":" }); js_bytes(o, &r.s[lo..hi]);
    o.push_str(",\"isref\":"); js_bool(o, r.isref); o.push_str(",\"allele\":"); js_int(o, r.allele as i64);
    o.push_str(",\"inv\":["); { let iv: FxHashSet<u32> = r.inv.iter().cloned().collect(); let mut z2 = 0; for &n in &r.cells { if iv.contains(&n) != (rc_votes[n as usize] > 0) { if z2 > 0 { o.push(',') } z2 += 1; js_str(o, &cx.name[n as usize]) } } }
    o.push_str("],\"invc\":[");
    let oc = &r.oc[lo..hi];
    if r.cflip { let a = oc.iter().position(|&k| k >= 0); if let Some(a) = a { let b = oc.iter().rposition(|&k| k >= 0).unwrap(); o.push('['); js_int(o, a as i64); o.push(','); js_int(o, b as i64); o.push(']') } }
    else {
      // 12-18: 裏返して主の列に重ねた区間（occ_flip）は丸ごと逆位。同じ区間の中の欠けでは帯を切らない（msa.ts の invcols と同じ）
      let fsg = |k: usize| -> u32 { r.occ_flip.get(k).cloned().unwrap_or(0) };
      let f: Vec<bool> = (0..r.occ_inv.len()).map(|k| fsg(k) > 0 || r.occ_inv[k] != (rc_votes[r.seq[k] as usize] > 0)).collect();
      let mut st: Option<usize> = None; let mut z2 = 0; let mut pend: i64 = -1; let mut lseg: u32 = 0;
      let emit = |o: &mut String, a: usize, b: i64, z2: &mut i32| { if *z2 > 0 { o.push(',') } *z2 += 1; o.push('['); js_int(o, a as i64); o.push(','); js_int(o, b); o.push(']') };
      for ci in 0..ncols { let k = oc[ci];
        if k < 0 { if let Some(s) = st { if lseg > 0 { if pend < 0 { pend = ci as i64 } } else { emit(o, s, ci as i64 - 1, &mut z2); st = None } } continue }
        let fl = f[k as usize]; let sg = if fl { fsg(k as usize) } else { 0 };
        if let Some(s) = st { if pend >= 0 && !(fl && sg == lseg) { emit(o, s, pend - 1, &mut z2); st = None } }
        pend = -1;
        if fl { if st.is_none() { st = Some(ci) } lseg = sg } else if let Some(s) = st { emit(o, s, ci as i64 - 1, &mut z2); st = None }
      }
      if let Some(s) = st { emit(o, s, (if pend >= 0 { pend } else { ncols as i64 }) - 1, &mut z2) }
    }
    o.push_str("],\"cinv\":"); js_bool(o, r.cflip); o.push_str(",\"hseq\":"); js_bytes(o, &r.hseq);
    o.push_str(",\"read\":");
    match &r.rd { None => o.push_str("null"), Some(rd) => {
      o.push_str("{\"aln\":"); js_num(o, rd.aln); o.push_str(",\"sample\":"); js_str(o, &rd.sample);
      if let Some(g) = &rd.group { o.push_str(",\"group\":"); js_str(o, g) }
      o.push_str(",\"name\":"); js_str(o, &rd.name); o.push_str(",\"mapq\":"); match rd.mapq { Some(v) => js_num(o, v), None => o.push_str("null") }
      o.push_str(",\"nins\":"); js_int(o, r.nins); o.push('}') } }
    o.push_str(",\"rins\":");
    if r.is_read && (!r.rins_out.is_empty() || !r.rext.is_empty()) {
      o.push('['); let mut z2 = 0;
      for (ci, side, sq) in &r.rins_out { if z2 > 0 { o.push(',') } z2 += 1; o.push('['); js_int(o, *ci); o.push(','); js_int(o, *side); o.push(','); js_bytes(o, ar.get(*sq)); o.push(']') }
      for (ci, side, b, t) in &r.rext { if z2 > 0 { o.push(',') } z2 += 1; o.push('['); js_int(o, *ci); o.push(','); js_int(o, *side); o.push(','); js_bytes(o, b); o.push(','); js_str(o, t); o.push(']') }
      o.push(']');
    } else { o.push_str("null") }
    o.push_str(",\"seqt\":"); match &r.st { Some(t) if t[lo..hi] != r.s[lo..hi] => js_bytes(o, &t[lo..hi]), _ => o.push_str("null") }
    o.push_str(",\"ends\":["); js_bool(o, r.ends.0); o.push(','); js_bool(o, r.ends.1); o.push_str("],\"brk\":[");
    for (z2, &(a, b, n)) in r.brk.iter().enumerate() { if z2 > 0 { o.push(',') } o.push('['); js_str(o, &cx.name[a as usize]); o.push(','); js_str(o, &cx.name[b as usize]); o.push(','); js_num(o, n); o.push(']') }
    o.push_str("]}");
  } };
  par_concat(nw, if nw * ncols >= 200_000 { nt } else { 1 }, &mut o, &write_rows);
  o.push(']');
  pf("JSON");
  Some(Out { head, tail: o, ref_node })
}

#[napi(object)]
pub struct MsaOut { pub head: String, pub tail: Buffer, pub ref_node: Option<f64> }

/// 塩基の段の計算（msa.ts の bubbleMsaRanges の後半）。想定外の入力では null（呼び手は JS 版で計算する）
#[napi]
pub fn msa_compute(meta: String, gid: Float64Array, ordv: Float64Array, ors: Uint8Array) -> Option<MsaOut> {
  let m: Meta = match serde_json::from_str(&meta) { Ok(m) => m, Err(e) => { eprintln!("[msa-rs] 入力を読めない: {}", e); return None } };
  let prof = m.prof; let t0 = Instant::now();
  let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| compute(m, &gid, &ordv, &ors)));
  if prof { eprintln!("[msa-rs] 計算（片付けまで） {} ms", t0.elapsed().as_millis()) }
  match r { Ok(Some(o)) => Some(MsaOut { head: o.head, tail: Buffer::from(o.tail.into_bytes()), ref_node: o.ref_node.map(|x| x as f64) }), Ok(None) => None, Err(_) => { eprintln!("[msa-rs] 計算が落ちた（JS 版で計算する）"); None } }
}

/// zstd の 1 フレームを展開する（msaReads.ts の SeekableZstd。fzstd と同じ結果）
// 列の並べ方の版（12-11）。msaNative.ts の MSA_ALGO と合わない .node（古いビルド）は使わず JS 版で計算する（黙って古い並べ方に戻らないように）
//   1 = 枝ごとに続けて置く（linear-mapt）。2 = 基準の行を合意の並びに最もよく沿う行に（12-18）。3 = 相 2 の鍵を一番後ろの骨格で（12-18）。列・行の出力を変えたら両方を上げる
#[napi]
pub fn algo_version() -> u32 { 4 }

#[napi]
pub fn zstd_decompress(src: Buffer, cap: u32) -> Result<Buffer> {
  zstd::bulk::decompress(&src, cap as usize).map(Buffer::from).map_err(|e| Error::from_reason(e.to_string()))
}
