//! 被覆の表の新しい形 hapcov1（seqio next、11-22。amipa-lab plans/sequential-io.md §11）
//!
//! 旧（f0）: node_contig_cov(node_rowid, blob=[u32 n][n×u32 contig][n×u8 q], hb)・edge_contig_cov(edge_rowid, blob=[u32 n][n×u32 contig], hb)
//! 新: サイドカー 2 本（本体には置かない）
//!   `<db>.ncov`  ncov(node_rowid INTEGER PRIMARY KEY, hb, hs BLOB, q BLOB, x BLOB)
//!                  x = 同じ hap の 2 本目以降の contig（u32 LE の昇順の列、無ければ NULL。11-22 (b): 別表 nctg_x を行の中へ）
//!                nctg(hap, lo, contig) WITHOUT ROWID … hap ごとに rowid の順で「その hap の主 contig」が替わる所
//!                meta(key, value)
//!   `<db>.ecov`  ecov(edge_rowid INTEGER PRIMARY KEY, hs BLOB) … 辺の hap 集合が両端ノードの hap 集合の積と違う辺だけ
//!                （通る contig が無い辺で両端の積が空でないものは hs = 空集合で載る）
//!
//! hs（hap 集合）: 先頭 1 B が形。0 = u16 の昇順配列、1 = 補集合の u16 昇順配列、2 = bitset（ceil(H/8) B、bit h = byte h>>3 の bit h&7）、3 = 全 hap。
//!   空集合は [0]。4 つのうち最も短いもの（同じ長さなら番号の小さい方）。
//! q: hap ごとの cov（その hap の contig の q の最大。旧 rangeMax と同じ）。全部 255 なら NULL。
//!   それ以外は [最頻値 u8][(hap u16, q u8) × 例外の数]（最頻値と違う hap だけ、hap の昇順）。最頻値が同数なら値の大きい方。
//! (node, hap) の contig: nctg の hap の lo ≤ node_rowid の最後の行（主 contig）＋ その行の x のうち hap が同じもの。
//!
//! 辺の判定のために、ノード側を書くときに層ごとの hs を一時ファイル `<hs_dir>/ncov_hs_{lw:03}.bin` に残す:
//!   [u64 n][n×u32 vis（在圏ノードの番号、昇順＝rowid の順）][(n+1)×u64 offsets][bytes]（行の無いノードは長さ 0）

use super::{apply_write_pragmas, sqlite_err, RowSet};
use pyo3::exceptions::PyRuntimeError;
use pyo3::prelude::*;
use rusqlite::params;
use std::io::{Read, Write};

pub(crate) const FORMAT: &str = "hapcov1";

/// 層ごとの進み具合（12-xx e4: .ncov の層 lw の hs ファイルを書き終えたら .ecov の層 lw を書き始められる）。
/// 値 = 書き終えた層の数。終わり（失敗を含む）は usize::MAX
pub(crate) struct LayerSignal {
    m: std::sync::Mutex<usize>,
    cv: std::sync::Condvar,
}
impl LayerSignal {
    pub(crate) fn new() -> Self { LayerSignal { m: std::sync::Mutex::new(0), cv: std::sync::Condvar::new() } }
    pub(crate) fn set(&self, v: usize) {
        let mut g = self.m.lock().unwrap();
        if v > *g { *g = v; }
        self.cv.notify_all();
    }
    fn wait(&self, v: usize) {
        let mut g = self.m.lock().unwrap();
        while *g < v { g = self.cv.wait(g).unwrap(); }
    }
}
/// 抜けるときに必ず「終わり」を知らせる
pub(crate) struct SignalOnDrop<'a>(pub(crate) Option<&'a LayerSignal>);
impl Drop for SignalOnDrop<'_> {
    fn drop(&mut self) { if let Some(s) = self.0 { s.set(usize::MAX); } }
}

/// hap 集合（昇順・重複なし）を hs に符号化
pub(crate) fn enc_hs(haps: &[u16], h: usize, out: &mut Vec<u8>) {
    out.clear();
    let k = haps.len();
    if h > 0 && k == h {
        out.push(3);
        return;
    }
    let arr = 2 * k;
    let comp = 2 * (h.saturating_sub(k));
    let bits = (h + 7) / 8;
    if arr <= comp && arr <= bits {
        out.push(0);
        for &x in haps { out.extend_from_slice(&x.to_le_bytes()); }
    } else if comp <= bits {
        out.push(1);
        let mut j = 0usize;
        for x in 0..h as u32 {
            if j < k && haps[j] as u32 == x { j += 1; continue; }
            out.extend_from_slice(&(x as u16).to_le_bytes());
        }
    } else {
        out.push(2);
        let base = out.len();
        out.resize(base + bits, 0);
        for &x in haps { out[base + (x as usize >> 3)] |= 1 << (x & 7); }
    }
}

/// hs を hap の昇順列に復号（out は消してから足す）
pub(crate) fn dec_hs(b: &[u8], h: usize, out: &mut Vec<u16>) {
    out.clear();
    if b.is_empty() { return; }
    let p = &b[1..];
    match b[0] {
        0 => { for c in p.chunks_exact(2) { out.push(u16::from_le_bytes([c[0], c[1]])); } }
        1 => {
            let mut j = 0usize;
            let n = p.len() / 2;
            for x in 0..h {
                if j < n && u16::from_le_bytes([p[2 * j], p[2 * j + 1]]) as usize == x { j += 1; continue; }
                out.push(x as u16);
            }
        }
        2 => {
            for (i, &by) in p.iter().enumerate() {
                let mut v = by;
                while v != 0 {
                    let t = v.trailing_zeros() as usize;
                    let x = i * 8 + t;
                    if x < h { out.push(x as u16); }
                    v &= v - 1;
                }
            }
        }
        3 => { for x in 0..h { out.push(x as u16); } }
        _ => {}
    }
}

fn intersect(a: &[u16], b: &[u16], out: &mut Vec<u16>) {
    out.clear();
    let (mut i, mut j) = (0usize, 0usize);
    while i < a.len() && j < b.len() {
        if a[i] < b[j] { i += 1 } else if a[i] > b[j] { j += 1 } else { out.push(a[i]); i += 1; j += 1 }
    }
}

fn ioe(ctx: &'static str) -> impl Fn(std::io::Error) -> PyErr {
    move |e| PyRuntimeError::new_err(format!("{ctx}: {e}"))
}

fn open_side(path: &str, ddl: &str) -> PyResult<rusqlite::Connection> {
    let _ = std::fs::remove_file(path);
    let conn = rusqlite::Connection::open(path).map_err(|e| sqlite_err("open side", e))?;
    apply_write_pragmas(&conn)?;
    conn.execute_batch("PRAGMA page_size=4096;").map_err(|e| sqlite_err("page_size", e))?;
    conn.execute_batch(ddl).map_err(|e| sqlite_err("side ddl", e))?;
    Ok(conn)
}

/// LayerRows の 1 行を読む（rowid, hb, blob）。終わりなら None
fn read_row(r: &mut impl Read, blob: &mut Vec<u8>) -> PyResult<Option<(i64, i64)>> {
    let mut hdr = [0u8; 20];
    match r.read_exact(&mut hdr) {
        Ok(()) => {}
        Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof => return Ok(None),
        Err(e) => return Err(PyRuntimeError::new_err(format!("read rows: {e}"))),
    }
    let rowid = i64::from_le_bytes(hdr[0..8].try_into().unwrap());
    let hb = i64::from_le_bytes(hdr[8..16].try_into().unwrap());
    let len = u32::from_le_bytes(hdr[16..20].try_into().unwrap()) as usize;
    blob.resize(len, 0);
    r.read_exact(blob).map_err(ioe("read rows"))?;
    Ok(Some((rowid, hb)))
}

/// f0 blob の contig 列（と q）を取り出す
fn f0_parts(blob: &[u8]) -> (usize, &[u8], &[u8]) {
    let n = u32::from_le_bytes(blob[0..4].try_into().unwrap()) as usize;
    let ids = &blob[4..4 + 4 * n];
    let qs = if blob.len() >= 4 + 5 * n { &blob[4 + 4 * n..4 + 5 * n] } else { &[][..] };
    (n, ids, qs)
}

/// ノード側: cascade の層ごとの行（f0 の blob）を `<db>.ncov` に書き、辺のための層ごとの hs ファイルを残す。
/// 返り値 層ごとの行数・hb の最大・(区間表の行数, 2 本目の contig の数)
pub(crate) fn insert_ncov(rows: &RowSet, side_path: &str, c2h: &[i64], n_hap: usize,
                          present: &[Vec<u32>], rid_base: &[i64], hs_dir: &str, done: Option<&LayerSignal>)
                          -> PyResult<(Vec<i64>, i64, i64, i64)> {
    let _fin = SignalOnDrop(done);
    if n_hap == 0 || n_hap > 65536 {
        return Err(PyRuntimeError::new_err(format!("hapcov1: hap の数 {n_hap} は 1..65536 でない")));
    }
    std::fs::create_dir_all(hs_dir).map_err(ioe("hs_dir"))?;
    let mut conn = open_side(side_path,
        "CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT);\
         CREATE TABLE ncov(node_rowid INTEGER PRIMARY KEY, hb INTEGER, hs BLOB, q BLOB, x BLOB);")?;
    let mut last_primary: Vec<i64> = vec![-1; n_hap];
    let mut ivt: Vec<(u16, i64, u32)> = Vec::new();
    let mut n_extra: i64 = 0;
    let mut max_hb: i64 = 0;
    let mut prev_rowid: i64 = 0;
    let mut blob: Vec<u8> = Vec::new();
    let mut hs: Vec<u8> = Vec::new();
    let mut qb: Vec<u8> = Vec::new();
    let mut haps: Vec<u16> = Vec::new();
    let mut hq: Vec<u8> = Vec::new();
    let mut extra: Vec<u32> = Vec::new();
    let mut xb: Vec<u8> = Vec::new();
    for lw in 0..rows.layers.len() {
        let np = present[lw].len();
        let mut offs: Vec<u64> = Vec::with_capacity(np + 1);
        offs.push(0);
        let mut bytes: Vec<u8> = Vec::new();
        let mut r = rows.open_layer(lw).map_err(ioe("open rows"))?;
        let tx = conn.transaction().map_err(|e| sqlite_err("begin", e))?;
        {
            let mut ins = tx.prepare("INSERT INTO ncov(node_rowid,hb,hs,q,x) VALUES(?1,?2,?3,?4,?5)").map_err(|e| sqlite_err("prep ncov", e))?;
            while let Some((rowid, hb)) = read_row(&mut r, &mut blob)? {
                if rowid <= prev_rowid {
                    return Err(PyRuntimeError::new_err(format!("hapcov1: ノードの行が rowid の順でない（{prev_rowid} の後に {rowid}）")));
                }
                prev_rowid = rowid;
                let rank = (rowid - rid_base[lw] - 1) as usize;
                if rank >= np {
                    return Err(PyRuntimeError::new_err(format!("hapcov1: rowid {rowid} が層 {lw} の範囲の外")));
                }
                while offs.len() <= rank { offs.push(bytes.len() as u64); }
                let (n, ids, qs) = f0_parts(&blob);
                haps.clear(); hq.clear(); extra.clear();
                let mut lh: i64 = -1;
                for k in 0..n {
                    let cid = u32::from_le_bytes(ids[4 * k..4 * k + 4].try_into().unwrap());
                    let h = c2h[cid as usize];
                    let q = if qs.is_empty() { 255 } else { qs[k] };
                    if h != lh {
                        haps.push(h as u16); hq.push(q); lh = h;
                        // 主 contig（その hap の最小の contig）が替わった所だけ区間表に
                        if last_primary[h as usize] != cid as i64 {
                            ivt.push((h as u16, rowid, cid));
                            last_primary[h as usize] = cid as i64;
                        }
                    } else {
                        let e = hq.last_mut().unwrap();
                        if q > *e { *e = q; }
                        extra.push(cid);
                    }
                }
                enc_hs(&haps, n_hap, &mut hs);
                // q: 全部 255 なら NULL、それ以外は最頻値＋例外
                let q_val: Option<&[u8]> = if hq.iter().all(|&q| q == 255) { None } else {
                    let mut cnt = [0u32; 256];
                    for &q in &hq { cnt[q as usize] += 1; }
                    let mut mode = 0usize;
                    for v in 0..256 { if cnt[v] >= cnt[mode] { mode = v; } }
                    qb.clear(); qb.push(mode as u8);
                    for (i, &q) in hq.iter().enumerate() {
                        if q as usize != mode { qb.extend_from_slice(&haps[i].to_le_bytes()); qb.push(q); }
                    }
                    Some(&qb[..])
                };
                let hbv = haps.len() as i64;
                let _ = hb;
                if hbv > max_hb { max_hb = hbv; }
                xb.clear();
                for &c in &extra { xb.extend_from_slice(&c.to_le_bytes()); }
                let x_val: Option<&[u8]> = if xb.is_empty() { None } else { Some(&xb[..]) };
                ins.execute(params![rowid, hbv, hs.as_slice(), q_val, x_val]).map_err(|e| sqlite_err("ins ncov", e))?;
                n_extra += extra.len() as i64;
                bytes.extend_from_slice(&hs);
                offs.push(bytes.len() as u64);
            }
        }
        tx.commit().map_err(|e| sqlite_err("commit", e))?;
        while offs.len() <= np { offs.push(bytes.len() as u64); }
        // 辺のための層の hs ファイル
        let hp = format!("{hs_dir}/ncov_hs_{lw:03}.bin");
        let mut w = std::io::BufWriter::with_capacity(1 << 22, std::fs::File::create(&hp).map_err(ioe("hs file"))?);
        w.write_all(&(np as u64).to_le_bytes()).map_err(ioe("hs file"))?;
        for &v in &present[lw] { w.write_all(&v.to_le_bytes()).map_err(ioe("hs file"))?; }
        for &o in &offs { w.write_all(&o.to_le_bytes()).map_err(ioe("hs file"))?; }
        w.write_all(&bytes).map_err(ioe("hs file"))?;
        w.flush().map_err(ioe("hs file"))?;
        drop(w);
        if let Some(d) = done { d.set(lw + 1); }
        rows.remove_layer(lw);
    }
    // 区間表は (hap, lo) の順に書く（WITHOUT ROWID の主キーの順＝追記）
    ivt.sort_unstable();
    let n_ivt = ivt.len() as i64;
    let tx = conn.transaction().map_err(|e| sqlite_err("begin", e))?;
    {
        tx.execute_batch("CREATE TABLE nctg(hap INTEGER, lo INTEGER, contig INTEGER, PRIMARY KEY(hap, lo)) WITHOUT ROWID;")
            .map_err(|e| sqlite_err("nctg ddl", e))?;
        let mut ins = tx.prepare("INSERT INTO nctg(hap,lo,contig) VALUES(?1,?2,?3)").map_err(|e| sqlite_err("prep nctg", e))?;
        for &(h, lo, c) in &ivt { ins.execute(params![h as i64, lo, c]).map_err(|e| sqlite_err("ins nctg", e))?; }
        let mut m = tx.prepare("INSERT INTO meta(key,value) VALUES(?1,?2)").map_err(|e| sqlite_err("prep meta", e))?;
        for (k, v) in [("format", FORMAT.to_string()), ("side", "node".to_string()), ("n_hap", n_hap.to_string()),
                       ("max_hb", max_hb.to_string()), ("nctg_rows", n_ivt.to_string()), ("x_contigs", n_extra.to_string())] {
            m.execute(params![k, v]).map_err(|e| sqlite_err("ins meta", e))?;
        }
    }
    tx.commit().map_err(|e| sqlite_err("commit", e))?;
    Ok((rows.nrows.clone(), max_hb, n_ivt, n_extra))
}

struct LayerHs {
    vis: Vec<u32>,
    offs: Vec<u64>,
    bytes: Vec<u8>,
}
fn load_layer_hs(path: &str) -> PyResult<LayerHs> {
    let mut f = std::io::BufReader::with_capacity(1 << 22, std::fs::File::open(path).map_err(ioe("open hs file"))?);
    let mut b8 = [0u8; 8];
    f.read_exact(&mut b8).map_err(ioe("hs file"))?;
    let n = u64::from_le_bytes(b8) as usize;
    let mut raw = vec![0u8; 4 * n];
    f.read_exact(&mut raw).map_err(ioe("hs file"))?;
    let vis: Vec<u32> = raw.chunks_exact(4).map(|c| u32::from_le_bytes(c.try_into().unwrap())).collect();
    let mut raw = vec![0u8; 8 * (n + 1)];
    f.read_exact(&mut raw).map_err(ioe("hs file"))?;
    let offs: Vec<u64> = raw.chunks_exact(8).map(|c| u64::from_le_bytes(c.try_into().unwrap())).collect();
    let mut bytes = Vec::with_capacity(offs[n] as usize);
    f.read_to_end(&mut bytes).map_err(ioe("hs file"))?;
    Ok(LayerHs { vis, offs, bytes })
}
impl LayerHs {
    fn get(&self, vis: i64, h: usize, out: &mut Vec<u16>) {
        out.clear();
        if vis < 0 { return; }
        if let Ok(i) = self.vis.binary_search(&(vis as u32)) {
            let (a, b) = (self.offs[i] as usize, self.offs[i + 1] as usize);
            if b > a { dec_hs(&self.bytes[a..b], h, out); }
        }
    }
}

/// 辺側: cascade の層ごとの行（f0 の contig 列）を、両端ノードの hap 集合の積と比べて違う辺だけ `<db>.ecov` に書く。
/// uk は層ごとの辺の集合（lo*n+hi、rowid = 層の先頭 + 1 + 位置）。返り値 層ごとの「通る contig がある辺」の数・例外の辺の数
pub(crate) fn insert_ecov(rows: &RowSet, side_path: &str, c2h: &[i64], n_hap: usize,
                          uk: &[Vec<i64>], erid_base: &[i64], n: i64, hs_dir: &str, wait: Option<&LayerSignal>)
                          -> PyResult<(Vec<i64>, i64, i64)> {
    let mut conn = open_side(side_path,
        "CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT);\
         CREATE TABLE ecov(edge_rowid INTEGER PRIMARY KEY, hs BLOB);")?;
    let mut blob: Vec<u8> = Vec::new();
    let mut hs: Vec<u8> = Vec::new();
    let (mut s, mut t, mut ii, mut e) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let mut n_exc: i64 = 0;
    let mut n_empty_exc: i64 = 0;
    for lw in 0..rows.layers.len() {
        if let Some(w) = wait { w.wait(lw + 1); }
        let lh = load_layer_hs(&format!("{hs_dir}/ncov_hs_{lw:03}.bin"))?;
        let mut r = rows.open_layer(lw).map_err(ioe("open rows"))?;
        let mut next = read_row(&mut r, &mut blob)?;
        let tx = conn.transaction().map_err(|e| sqlite_err("begin", e))?;
        {
            let mut ins = tx.prepare("INSERT INTO ecov(edge_rowid,hs) VALUES(?1,?2)").map_err(|e| sqlite_err("prep ecov", e))?;
            let mut last_lo: i64 = -1;
            for (pos, &key) in uk[lw].iter().enumerate() {
                let rowid = erid_base[lw] + 1 + pos as i64;
                let (lo, hi) = (key / n, key % n);
                if lo != last_lo { lh.get(lo, n_hap, &mut s); last_lo = lo; }
                lh.get(hi, n_hap, &mut t);
                intersect(&s, &t, &mut ii);
                e.clear();
                match next {
                    Some((rid, _)) if rid == rowid => {
                        let (k, ids, _) = f0_parts(&blob);
                        let mut lhap: i64 = -1;
                        for j in 0..k {
                            let cid = u32::from_le_bytes(ids[4 * j..4 * j + 4].try_into().unwrap());
                            let h = c2h[cid as usize];
                            if h != lhap { e.push(h as u16); lhap = h; }
                        }
                        next = read_row(&mut r, &mut blob)?;
                    }
                    Some((rid, _)) if rid < rowid => {
                        return Err(PyRuntimeError::new_err(format!("hapcov1: 辺の行が rowid の順でない（層 {lw}、{rid} < {rowid}）")));
                    }
                    _ => {}
                }
                if e != ii {
                    enc_hs(&e, n_hap, &mut hs);
                    ins.execute(params![rowid, hs.as_slice()]).map_err(|e| sqlite_err("ins ecov", e))?;
                    n_exc += 1;
                    if e.is_empty() { n_empty_exc += 1; }
                }
            }
            if let Some((rid, _)) = next {
                return Err(PyRuntimeError::new_err(format!("hapcov1: 辺の行 {rid} が層 {lw} の辺の集合に無い")));
            }
        }
        tx.commit().map_err(|e| sqlite_err("commit", e))?;
        rows.remove_layer(lw);
    }
    let tx = conn.transaction().map_err(|e| sqlite_err("begin", e))?;
    {
        let mut m = tx.prepare("INSERT INTO meta(key,value) VALUES(?1,?2)").map_err(|e| sqlite_err("prep meta", e))?;
        for (k, v) in [("format", FORMAT.to_string()), ("side", "edge".to_string()), ("n_hap", n_hap.to_string()),
                       ("exceptions", n_exc.to_string()), ("empty_exceptions", n_empty_exc.to_string())] {
            m.execute(params![k, v]).map_err(|e| sqlite_err("ins meta", e))?;
        }
    }
    tx.commit().map_err(|e| sqlite_err("commit", e))?;
    // 層の hs ファイルは辺を書き終えたら要らない
    for lw in 0..rows.layers.len() { let _ = std::fs::remove_file(format!("{hs_dir}/ncov_hs_{lw:03}.bin")); }
    Ok((rows.nrows.clone(), n_exc, n_empty_exc))
}
