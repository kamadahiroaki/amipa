//! gff — genes_build.py の注釈ファイルを読む子の hot path（genes-v3 G4、2026-11-27）。
//!
//! 参照実装は prep/amipa_prep/genes_build.py の load_gff・_id_par・_attrs・_compact と、gffstore.export_lines・make_blocks（の伸長前）・
//! support_bits・id_from_attrs。**出力は Python と同一**であること（genes_build.py --gff-py で Python の経路を通して比べる）。
//! GFF3 の行だけを扱う。GTF の行・gene 行の無い gene_id（GTF の遺伝子を補う処理）・'\r'・UTF-8 でないバイト・整数でない座標など、
//! Python と細部まで同じに読めるか確かでない入力は「後戻り」（finish が理由の文字列を返す）にして、呼び手が Python の経路で読み直す。
//!
//! 使い方（Python）: p = cds_core.GffParser(want, alias, skip_types, compact, keep_attr, keep_types)
//!   for chunk in 伸長したバイト列: p.feed(chunk)
//!   r = p.finish(block_bytes)   # dict（後戻りなら {"fallback": 理由}）

use numpy::{IntoPyArray};
use pyo3::prelude::*;
use pyo3::types::{PyBytes, PyDict, PyList};
use std::collections::{HashMap, HashSet};

#[derive(Default)]
struct Interner {
    map: HashMap<Vec<u8>, u32>,
    vals: Vec<Vec<u8>>,
}
impl Interner {
    fn get(&mut self, s: &[u8]) -> u32 {
        if let Some(&c) = self.map.get(s) { return c; }
        let c = self.vals.len() as u32;
        self.map.insert(s.to_vec(), c);
        self.vals.push(s.to_vec());
        c
    }
}

/// Python の str.isspace が真になる ASCII（\t \n \v \f \r \x1c-\x1f と空白）
fn ascii_ws(b: u8) -> bool {
    matches!(b, 9 | 10 | 11 | 12 | 13 | 28 | 29 | 30 | 31 | 32)
}

/// Python の int(s) と同じに読めるときだけ値（[+-]?[0-9]+。前後の空白・_・全角数字などは None＝後戻り）
fn parse_int(s: &[u8]) -> Option<i64> {
    if s.is_empty() { return None; }
    let (neg, d) = match s[0] { b'+' => (false, &s[1..]), b'-' => (true, &s[1..]), _ => (false, s) };
    if d.is_empty() || !d.iter().all(|c| c.is_ascii_digit()) { return None; }
    let mut v: i64 = 0;
    for &c in d { v = v.checked_mul(10)?.checked_add((c - b'0') as i64)?; }
    Some(if neg { -v } else { v })
}

fn split_once(s: &[u8], c: u8) -> (&[u8], Option<&[u8]>) {
    match s.iter().position(|&x| x == c) { Some(i) => (&s[..i], Some(&s[i + 1..])), None => (s, None) }
}

/// urllib.parse.unquote（errors='replace'）と同じ。%XX を戻したバイト列が UTF-8 でなければ None（後戻り）
fn unquote(v: &[u8]) -> Option<Vec<u8>> {
    if !v.contains(&b'%') { return Some(v.to_vec()); }
    let hex = |c: u8| -> Option<u8> { (c as char).to_digit(16).map(|x| x as u8) };
    let mut out = Vec::with_capacity(v.len());
    let mut i = 0;
    while i < v.len() {
        if v[i] == b'%' && i + 2 < v.len() {
            if let (Some(a), Some(b)) = (hex(v[i + 1]), hex(v[i + 2])) {
                out.push(a * 16 + b); i += 3; continue;
            }
        }
        out.push(v[i]); i += 1;
    }
    if std::str::from_utf8(&out).is_err() { return None; }
    Some(out)
}

/// 第 9 列の key=value（Python の dict 内包と同じ: "=" のある片だけ、最初の "=" で割る、同じ鍵は後のもの）。
/// unq = true なら ID・Parent・Derives_from 以外の値の %XX を戻す（_attrs と同じ）
fn attr_dict(raw: &[u8], unq: bool) -> Option<HashMap<Vec<u8>, Vec<u8>>> {
    let mut d: HashMap<Vec<u8>, Vec<u8>> = HashMap::new();
    for kv in raw.split(|&c| c == b';') {
        if let (k, Some(v)) = split_once(kv, b'=') { d.insert(k.to_vec(), v.to_vec()); }
    }
    if unq {
        for (k, v) in d.iter_mut() {
            if v.contains(&b'%') && !(k.as_slice() == b"ID" || k.as_slice() == b"Parent" || k.as_slice() == b"Derives_from") {
                *v = unquote(v)?;
            }
        }
    }
    Some(d)
}

/// attr_dict(raw)[key] と同じ（"=" のある片で鍵が key の最後の値。%XX は戻さない）
fn dict_last<'a>(raw: &'a [u8], key: &[u8]) -> Option<&'a [u8]> {
    let mut out = None;
    for kv in raw.split(|&c| c == b';') {
        if let (k, Some(v)) = split_once(kv, b'=') { if k == key { out = Some(v); } }
    }
    out
}

/// _id_par と同じ: (ID, Parent, gene_id)。ID・Parent は符号のまま、gene_id は %XX を戻す
fn id_par(raw: &[u8]) -> Option<(Option<Vec<u8>>, Option<Vec<u8>>, Option<Vec<u8>>)> {
    let has = |pat: &[u8]| raw.windows(pat.len()).any(|w| w == pat);
    if !has(b"ID=") && !has(b"Parent=") && !has(b"gene_id=") { return Some((None, None, None)); }
    let (mut i, mut p, mut g) = (None, None, None);
    for kv in raw.split(|&c| c == b';') {
        let (k, v) = split_once(kv, b'=');
        let v = match v { Some(v) => v, None => continue };
        if k == b"ID" { i = Some(v.to_vec()); } else if k == b"Parent" { p = Some(v.to_vec()); } else if k == b"gene_id" { g = Some(unquote(v)?); }
    }
    Some((i, p, g))
}

/// gffstore.id_from_attrs と同じ
fn id_from_attrs(a: &[u8]) -> Option<Vec<u8>> {
    if a.is_empty() || !a.windows(3).any(|w| w == b"ID=") { return None; }
    let mut i = None;
    for kv in a.split(|&c| c == b';') {
        let (k, v) = split_once(kv, b'=');
        if let Some(v) = v { if k == b"ID" { i = Some(v.to_vec()); } }
    }
    i
}

/// gffstore.support_bits と同じ（feat.sup）
fn support_bits(a: &[u8]) -> i64 {
    if a.is_empty() || !a.contains(&b'=') { return 0; }
    let pos = a.iter().position(|&c| c == b'=').unwrap();
    if a[..pos].contains(&b'"') { return 0; }
    let (mut r, mut s): (Option<&[u8]>, Option<&[u8]>) = (None, None);
    for kv in a.split(|&c| c == b';') {
        let (k, v) = split_once(kv, b'=');
        if let Some(v) = v { if k == b"rna_support" { r = Some(v); } else if k == b"reference_support" { s = Some(v); } }
    }
    (match r { Some(b"True") => 1, Some(b"False") => 2, _ => 0 }) | (match s { Some(b"True") => 4, Some(b"False") => 8, _ => 0 })
}

fn nchars(s: &[u8]) -> usize { s.iter().filter(|&&c| (c & 0xC0) != 0x80).count() }

fn first_comma(s: &[u8]) -> &[u8] { split_once(s, b',').0 }

#[pyclass]
pub struct GffParser {
    want: HashSet<Vec<u8>>,
    alias: HashMap<Vec<u8>, Vec<u8>>,
    skip: HashSet<Vec<u8>>,
    compact: bool,
    keep_attr: HashSet<Vec<u8>>,
    keep_types: HashSet<Vec<u8>>,
    carry: Vec<u8>,
    ln: i64,
    stop: bool,
    fallback: Option<String>,
    lineno: Vec<i64>,
    cols: [Vec<u32>; 6],          // seqid, source, type, score, strand, phase の番号
    tabs: [Interner; 6],
    start: Vec<i64>,
    end: Vec<i64>,
    arena: Vec<u8>,
    aoff: Vec<usize>,
    hdr: Vec<(i64, Vec<u8>)>,
    n_skip: i64,
    n_type: i64,
    n_alias: i64,
}

impl GffParser {
    fn fail(&mut self, why: &str) { if self.fallback.is_none() { self.fallback = Some(why.to_string()); } }

    fn line(&mut self, raw: &[u8]) {
        // raw は末尾の '\n' を含む（最後の行は含まないこともある）。Python の enumerate(fh, 1) と同じく行番号は全行で数える
        if self.stop || self.fallback.is_some() { return; }
        self.ln += 1;
        if raw.contains(&b'\r') { self.fail("CR を含む行"); return; }
        if std::str::from_utf8(raw).is_err() { self.fail("UTF-8 でない行"); return; }   // Python はファイル全体を UTF-8 で読む（読み飛ばす行も）
        if raw.first() != Some(&b'#') {
            let mut it = raw.splitn(4, |&c| c == b'\t');
            let q0 = it.next().unwrap_or(b"");
            if !self.want.contains(q0) && !self.alias.contains_key(q0) {
                if !self.is_blank(raw) { self.n_skip += 1; }
                return;
            }
            let _q1 = it.next();
            let q2 = it.next();
            let q3 = it.next();
            if !self.skip.is_empty() {
                if let (Some(q2), Some(q3)) = (q2, q3) {
                    if self.skip.contains(q2) && q3.iter().filter(|&&c| c == b'\t').count() >= 5 { self.n_type += 1; return; }
                }
            }
        }
        let mut line = raw;
        while line.last() == Some(&b'\n') { line = &line[..line.len() - 1]; }
        if self.is_blank(line) { return; }
        if line.starts_with(b"##FASTA") { self.stop = true; return; }
        if line.starts_with(b"#") { self.hdr.push((self.ln, line.to_vec())); return; }
        let p: Vec<&[u8]> = line.split(|&c| c == b'\t').collect();
        if p.len() < 9 { self.hdr.push((self.ln, line.to_vec())); return; }
        if self.skip.contains(p[2]) { self.n_type += 1; return; }
        let seq: Vec<u8> = if self.want.contains(p[0]) { p[0].to_vec() } else {
            match self.alias.get(p[0]) { Some(a) => { self.n_alias += 1; a.clone() } None => { self.fail("seqid"); return; } }
        };
        let (s, e) = match (parse_int(p[3]), parse_int(p[4])) { (Some(s), Some(e)) => (s, e), _ => { self.fail("整数でない座標"); return; } };
        // 第 9 列以降（TAB でつなぐ）
        let a0 = self.arena.len();
        for (k, x) in p[8..].iter().enumerate() { if k > 0 { self.arena.push(b'\t'); } self.arena.extend_from_slice(x); }
        let attrs = &self.arena[a0..];
        // GTF の行（_attrs と同じ判定）
        if let Some(qi) = attrs.iter().position(|&c| c == b'"') {
            if !attrs[..qi].contains(&b'=') { self.arena.truncate(a0); self.fail("GTF の行"); return; }
        }
        self.aoff.push(a0);
        self.lineno.push(self.ln);
        let vals: [&[u8]; 6] = [&seq, p[1], p[2], p[5], p[6], p[7]];
        for k in 0..6 { let c = self.tabs[k].get(vals[k]); self.cols[k].push(c); }
        self.start.push(s); self.end.push(e);
    }

    fn is_blank(&mut self, s: &[u8]) -> bool {
        if s.iter().all(|&c| ascii_ws(c)) { return true; }
        // 空白でない ASCII があれば空でない。無く（空白と非 ASCII だけ）なら Unicode の空白の判定が要る → 後戻り
        if s.iter().any(|&c| c < 0x80 && !ascii_ws(c)) { return false; }
        self.fail("非 ASCII の空白だけの行かもしれない"); false
    }
}

#[pymethods]
impl GffParser {
    #[new]
    fn new(want: Vec<String>, alias: HashMap<String, String>, skip_types: Vec<String>, compact: bool, keep_attr: Vec<String>, keep_types: Vec<String>) -> Self {
        GffParser {
            want: want.into_iter().map(|s| s.into_bytes()).collect(),
            alias: alias.into_iter().map(|(k, v)| (k.into_bytes(), v.into_bytes())).collect(),
            skip: skip_types.into_iter().map(|s| s.into_bytes()).collect(),
            compact,
            keep_attr: keep_attr.into_iter().map(|s| s.into_bytes()).collect(),
            keep_types: keep_types.into_iter().map(|s| s.into_bytes()).collect(),
            carry: Vec::new(), ln: 0, stop: false, fallback: None,
            lineno: Vec::new(), cols: Default::default(), tabs: Default::default(), start: Vec::new(), end: Vec::new(),
            arena: Vec::new(), aoff: Vec::new(), hdr: Vec::new(), n_skip: 0, n_type: 0, n_alias: 0,
        }
    }

    /// 伸長したバイト列の続きを渡す（行の途中で切れていてよい）
    fn feed(&mut self, chunk: &[u8]) {
        if self.stop || self.fallback.is_some() { return; }
        let mut buf = std::mem::take(&mut self.carry);
        buf.extend_from_slice(chunk);
        let mut a = 0;
        while let Some(i) = buf[a..].iter().position(|&c| c == b'\n') {
            let e = a + i + 1;
            self.line(&buf[a..e]);
            a = e;
            if self.stop || self.fallback.is_some() { return; }
        }
        self.carry = buf[a..].to_vec();
    }

    /// 読み終わり。block_bytes は gffstore.make_blocks の塊の大きさ（伸長後の文字数）
    fn finish(&mut self, py: Python<'_>, block_bytes: usize) -> PyResult<PyObject> {
        if !self.carry.is_empty() && !self.stop && self.fallback.is_none() { let c = std::mem::take(&mut self.carry); self.line(&c); }
        let out = PyDict::new_bound(py);
        if let Some(w) = &self.fallback { out.set_item("fallback", w)?; return Ok(out.into()); }
        let n = self.lineno.len();
        let arena = std::mem::take(&mut self.arena); let mut aoff = std::mem::take(&mut self.aoff); aoff.push(arena.len());
        let attrs = |i: usize| -> &[u8] { &arena[aoff[i]..aoff[i + 1]] };
        // ID・Parent・gene_id（_id_par）
        let mut ids: Vec<Option<Vec<u8>>> = Vec::with_capacity(n);
        let mut pars: Vec<Option<Vec<u8>>> = Vec::with_capacity(n);
        let ty_gene = self.tabs[2].map.get(b"gene".as_slice()).copied();
        let mut gtf_ids: HashSet<Vec<u8>> = HashSet::new();
        let mut have: HashSet<Vec<u8>> = HashSet::new();
        for i in 0..n {
            let (a, b, g) = match id_par(attrs(i)) { Some(x) => x, None => { out.set_item("fallback", "gene_id の %XX")?; return Ok(out.into()); } };
            if let Some(g) = g { if Some(self.cols[2][i]) == ty_gene { have.insert(g); } else { gtf_ids.insert(g); } }
            ids.push(a); pars.push(b);
        }
        // _synth_gtf_genes: gene 行の無い gene_id があれば（GTF の遺伝子を補う処理）Python で
        if gtf_ids.iter().any(|g| !have.contains(g)) { out.set_item("fallback", "gene 行の無い gene_id")?; return Ok(out.into()); }
        // id2（ID → 行、後のもの）と親
        let mut id2: HashMap<&[u8], usize> = HashMap::new();
        for i in 0..n { if let Some(x) = &ids[i] { id2.insert(x.as_slice(), i); } }
        let mut parent = vec![-1i64; n];
        let mut refd: HashSet<&[u8]> = HashSet::new();   // Parent の最初の値として引かれる ID
        for i in 0..n {
            if let Some(pa) = &pars[i] {
                if pa.is_empty() { continue; }
                let f = first_comma(pa); refd.insert(f);
                if let Some(&q) = id2.get(f) { parent[i] = q as i64 + 1; }
            }
        }
        // --gff-attrs compact（_compact）。親の辞書は書き換える前の第 9 列から
        let mut fin: Vec<u8> = Vec::with_capacity(if self.compact { self.arena.len() / 3 } else { 0 });
        let mut foff: Vec<usize> = Vec::with_capacity(if self.compact { n + 1 } else { 0 });
        let (mut n0, mut n1) = (0usize, 0usize);
        if self.compact {
            let mut dicts: HashMap<usize, HashMap<Vec<u8>, Vec<u8>>> = HashMap::new();
            for i in 0..n {
                foff.push(fin.len());
                let a = attrs(i);
                let q = match &pars[i] {
                    Some(pa) if !pa.is_empty() && !a.contains(&b'"') => id2.get(first_comma(pa)).copied(),
                    _ => None,
                };
                let q = match q { Some(q) => q, None => { fin.extend_from_slice(a); continue; } };
                if !dicts.contains_key(&q) {
                    match attr_dict(attrs(q), true) { Some(d) => { dicts.insert(q, d); } None => { out.set_item("fallback", "%XX が UTF-8 でない")?; return Ok(out.into()); } }
                }
                let d = &dicts[&q];
                n0 += nchars(a);
                let s0 = fin.len(); let mut first = true;
                for kv in a.split(|&c| c == b';') {
                    let (k, v) = split_once(kv, b'=');
                    let v = v.unwrap_or(b"");
                    if self.keep_attr.contains(k) || d.get(k).map(|x| x.as_slice()) != Some(v) {
                        if !first { fin.push(b';'); }
                        fin.extend_from_slice(kv); first = false;
                    }
                }
                n1 += nchars(&fin[s0..]);
            }
            foff.push(fin.len());
        }
        let (farena, foffs): (&[u8], &[usize]) = if self.compact { (&fin, &foff) } else { (&arena, &aoff) };
        let fattr = |i: usize| -> &[u8] { &farena[foffs[i]..foffs[i + 1]] };
        // 行ごと: sup、id_from_attrs と違う ID（feat_id）
        let mut sup = vec![0i64; n];
        let fid_id = PyList::empty_bound(py);
        for i in 0..n {
            sup[i] = support_bits(fattr(i));
            let fa = id_from_attrs(fattr(i));
            if fa != ids[i] {
                if let Some(x) = &ids[i] { fid_id.append((i as i64 + 1, String::from_utf8_lossy(x).to_string()))?; }
                else { fid_id.append((i as i64 + 1, py.None()))?; }
            }
        }
        // 書き出しの行の塊（gffstore.export_lines → make_blocks の伸長前）。行番号の順（GFF3 は fid の順と同じ）
        let blocks = PyList::empty_bound(py);
        {
            let mut buf: Vec<u8> = Vec::new(); let mut fl: Vec<i32> = Vec::new(); let mut ll: Vec<i64> = Vec::new(); let mut size = 0usize;
            let flush = |buf: &mut Vec<u8>, fl: &mut Vec<i32>, ll: &mut Vec<i64>, size: &mut usize| -> PyResult<()> {
                if fl.is_empty() { return Ok(()); }
                let nz: Vec<i32> = fl.iter().copied().filter(|&x| x > 0).collect();
                let f0 = nz.iter().min().copied(); let f1 = nz.iter().max().copied();
                let l0 = ll.iter().min().copied(); let l1 = ll.iter().max().copied();
                let fb: Vec<u8> = fl.iter().flat_map(|x| x.to_le_bytes()).collect();
                blocks.append((f0, f1, fl.len() as i64, l0, l1, PyBytes::new_bound(py, buf), PyBytes::new_bound(py, &fb)))?;
                buf.clear(); fl.clear(); ll.clear(); *size = 0; Ok(())
            };
            let mut hi = 0usize;
            let push = |fid: i32, ln: i64, text: &[u8], buf: &mut Vec<u8>, fl: &mut Vec<i32>, ll: &mut Vec<i64>, size: &mut usize| -> PyResult<()> {
                buf.extend_from_slice(text); buf.push(b'\n'); fl.push(fid); *size += nchars(text) + 1;
                if fid != 0 { ll.push(ln); }
                if *size >= block_bytes { flush(buf, fl, ll, size)?; }
                Ok(())
            };
            let mut line: Vec<u8> = Vec::new();
            for i in 0..n {
                let ln = self.lineno[i];
                while hi < self.hdr.len() && self.hdr[hi].0 < ln { let h = self.hdr[hi].1.clone(); push(0, self.hdr[hi].0, &h, &mut buf, &mut fl, &mut ll, &mut size)?; hi += 1; }
                line.clear();
                for k in 0..3 { line.extend_from_slice(&self.tabs[k].vals[self.cols[k][i] as usize]); line.push(b'\t'); }
                line.extend_from_slice(self.start[i].to_string().as_bytes()); line.push(b'\t');
                line.extend_from_slice(self.end[i].to_string().as_bytes()); line.push(b'\t');
                for k in 3..6 { line.extend_from_slice(&self.tabs[k].vals[self.cols[k][i] as usize]); line.push(b'\t'); }
                line.extend_from_slice(fattr(i));
                push(i as i32 + 1, ln, &line.clone(), &mut buf, &mut fl, &mut ll, &mut size)?;
            }
            while hi < self.hdr.len() { let h = self.hdr[hi].1.clone(); push(0, self.hdr[hi].0, &h, &mut buf, &mut fl, &mut ll, &mut size)?; hi += 1; }
            flush(&mut buf, &mut fl, &mut ll, &mut size)?;
        }
        // Python が遺伝子の行・CDS の束ね（gene_of）に使う行: KEEP の型・CDS・親として引かれる ID を持つ行
        let ty_cds = self.tabs[2].map.get(b"CDS".as_slice()).copied();
        let keep_codes: HashSet<u32> = self.keep_types.iter().filter_map(|t| self.tabs[2].map.get(t.as_slice()).copied()).collect();
        let need_i = PyList::empty_bound(py);
        let need = PyList::empty_bound(py);
        for i in 0..n {
            let t = self.cols[2][i];
            let is_keep = keep_codes.contains(&t); let is_cds = Some(t) == ty_cds;
            let is_ref = ids[i].as_ref().map(|x| refd.contains(x.as_slice())).unwrap_or(false);
            if !(is_keep || is_cds || is_ref) { continue; }
            let s = |x: &Option<Vec<u8>>| -> PyObject { match x { Some(v) => String::from_utf8_lossy(v).to_string().into_py(py), None => py.None() } };
            // 元の第 9 列（KEEP の行は Python が辞書を作る）。CDS は product・pseudo（辞書の値、%XX を戻したもの）
            let orig: PyObject = if is_keep { String::from_utf8_lossy(attrs(i)).to_string().into_py(py) } else { py.None() };
            let (prod, pse): (PyObject, PyObject) = if is_cds {
                // 辞書（attr_dict）の product・pseudo と同じ値（"=" のある片の最後のもの、%XX を戻す）を、辞書を作らずに
                let g = |k: &[u8]| -> Result<PyObject, ()> { match dict_last(attrs(i), k) { Some(v) => match unquote(v) { Some(u) => Ok(String::from_utf8_lossy(&u).to_string().into_py(py)), None => Err(()) }, None => Ok(py.None()) } };
                match (g(b"product"), g(b"pseudo")) { (Ok(a), Ok(b)) => (a, b), _ => { out.set_item("fallback", "%XX が UTF-8 でない")?; return Ok(out.into()); } }
            } else { (py.None(), py.None()) };
            need_i.append(i as i64)?;
            need.append((s(&ids[i]), s(&pars[i]), orig, prod, pse, is_ref))?;
        }
        // 返す
        out.set_item("n", n)?;
        out.set_item("lineno", std::mem::take(&mut self.lineno).into_pyarray_bound(py))?;
        out.set_item("start", std::mem::take(&mut self.start).into_pyarray_bound(py))?;
        out.set_item("end", std::mem::take(&mut self.end).into_pyarray_bound(py))?;
        out.set_item("parent", parent.into_pyarray_bound(py))?;
        out.set_item("sup", sup.into_pyarray_bound(py))?;
        let names = ["seqid", "source", "type", "score", "strand", "phase"];
        for k in 0..6 {
            let codes: Vec<i32> = self.cols[k].iter().map(|&c| c as i32).collect();
            out.set_item(format!("c_{}", names[k]), codes.into_pyarray_bound(py))?;
            let vals: Vec<String> = self.tabs[k].vals.iter().map(|v| String::from_utf8_lossy(v).to_string()).collect();
            out.set_item(format!("t_{}", names[k]), vals)?;
        }
        out.set_item("attrs", PyBytes::new_bound(py, farena))?;
        let fo: Vec<i64> = foffs.iter().map(|&x| x as i64).collect();
        out.set_item("attrs_off", fo.into_pyarray_bound(py))?;
        let hdr = PyList::empty_bound(py);
        for (ln, h) in &self.hdr { hdr.append((*ln, String::from_utf8_lossy(h).to_string()))?; }
        out.set_item("hdr", hdr)?;
        out.set_item("blocks", blocks)?;
        out.set_item("fid_id", fid_id)?;
        out.set_item("need_i", need_i)?;
        out.set_item("need", need)?;
        out.set_item("n_skip", self.n_skip)?; out.set_item("n_type", self.n_type)?; out.set_item("n_alias", self.n_alias)?;
        out.set_item("cmp", (n0, n1))?;
        Ok(out.into())
    }
}
