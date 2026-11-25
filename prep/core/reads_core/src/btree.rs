// btree.rs — 並べ済みの行から SQLite の B-tree のページを直接書く（reads-fast, 2026-11-26）。
//
// なぜ: node_reads は行が多い（全ゲノム 5 サンプルで 6.2 億行、サンプル数に比例）。SQLite の INSERT は 1 行ずつで
// 毎秒 200〜300 万行、索引は後で全行を並べ替える。行は最初から鍵の順に並んでいるので、葉のページを順に詰めて書き、
// 上の段を最後に組めば、書き込みは順で 1 回きりになる。
//
// やり方（「差し込み」）: SQLite で表と索引を空のまま作る（根のページ R が割り当てられる）→ 接続を閉じる →
// ファイルの末尾にページを足していき、最後に根の中身を R に書く → ヘッダのページ数を直す → 接続を開き直して続きを SQLite で。
// 形式は https://www.sqlite.org/fileformat2.html（表の B-tree = intkey、索引の B-tree = 項目が内部ノードにも入る）。
// 前提: auto_vacuum なし（ポインタマップのページが無い）・スキーマ形式 4・予約領域はヘッダの値に従う。
// 確認: PRAGMA integrity_check と、SQLite の INSERT で作ったものと表の中身が同じこと（chr20-22・全ゲノム）。

use std::fs::{File, OpenOptions};
use std::io::{BufWriter, Read, Seek, SeekFrom, Write};

type Res<T> = Result<T, String>;
fn e2s<E: std::fmt::Display>(ctx: &'static str) -> impl Fn(E) -> String {
    move |e| format!("{ctx}: {e}")
}

/// SQLite の可変長整数（大きい桁から 7 ビットずつ、9 バイト目は 8 ビット）
pub fn put_varint(buf: &mut Vec<u8>, v: u64) {
    if v <= 0x7f {
        buf.push(v as u8);
        return;
    }
    if v > 0x00ff_ffff_ffff_ffff {
        // 9 バイト: 先頭 8 バイトに 7 ビットずつ（上位から 56 ビット）、最後の 1 バイトに下位 8 ビット
        let mut b = [0u8; 9];
        b[8] = v as u8;
        let mut w = v >> 8;
        for i in (0..8).rev() {
            b[i] = ((w & 0x7f) as u8) | 0x80;
            w >>= 7;
        }
        buf.extend_from_slice(&b);
        return;
    }
    let mut tmp = [0u8; 10];
    let mut n = 0;
    let mut w = v;
    while w != 0 {
        tmp[n] = ((w & 0x7f) as u8) | 0x80;
        w >>= 7;
        n += 1;
    }
    tmp[0] &= 0x7f;
    for i in (0..n).rev() {
        buf.push(tmp[i]);
    }
}
#[inline]
pub fn varint_len(v: u64) -> usize {
    if v > 0x00ff_ffff_ffff_ffff {
        return 9;
    }
    let bits = 64 - v.leading_zeros() as usize;
    if bits == 0 {
        1
    } else {
        (bits + 6) / 7
    }
}

/// 整数の serial type と本体のバイト数（スキーマ形式 4: 0 と 1 は 8・9 で本体なし）
fn int_serial(v: i64, fmt4: bool) -> (u64, usize) {
    if fmt4 && v == 0 {
        return (8, 0);
    }
    if fmt4 && v == 1 {
        return (9, 0);
    }
    let u = if v < 0 { !(v as u64) } else { v as u64 };
    if u <= 127 {
        (1, 1)
    } else if u <= 32767 {
        (2, 2)
    } else if u <= 8_388_607 {
        (3, 3)
    } else if u <= 2_147_483_647 {
        (4, 4)
    } else if u <= 140_737_488_355_327 {
        (5, 6)
    } else {
        (6, 8)
    }
}

/// sqlite3VdbeIntegerAffinity と同じ: 実数がちょうど整数で、i64 の両端でなければその整数
fn real_as_int(r: f64) -> Option<i64> {
    if !r.is_finite() {
        return None;
    }
    let ix = r as i64; // 飽和する（doubleToInt64 と同じく範囲外は端）
    if (ix as f64) == r && ix > i64::MIN && ix < i64::MAX {
        Some(ix)
    } else {
        None
    }
}

pub enum Col<'a> {
    Null,
    Int(i64),
    Real(f64),
    Blob(&'a [u8]),
    Text(&'a [u8]),
}

/// レコード（列の並び）を符号化して out に足す
pub fn record(out: &mut Vec<u8>, cols: &[Col], fmt4: bool) {
    let mut types_a = [0u64; 16];
    let mut types_v: Vec<u64> = Vec::new();
    let types: &mut [u64] = if cols.len() <= 16 { &mut types_a[..cols.len()] } else { types_v.resize(cols.len(), 0); &mut types_v[..] };
    let mut body_len = 0usize;
    for (k, c) in cols.iter().enumerate() {
        let (t, n) = match c {
            Col::Null => (0, 0),
            Col::Int(v) => int_serial(*v, fmt4),
            // SQLite は REAL の列の整数値の実数を整数として置く（読むと実数に戻る。datatype3「REAL … written to disk as integers」）。
            //   OP_MakeRecord と同じく、整数にして 8 バイトになるものは実数のまま
            Col::Real(r) => match real_as_int(*r) {
                Some(ix) => {
                    let (t, n) = int_serial(ix, fmt4);
                    if t == 6 { (7, 8) } else { (t, n) }
                }
                None => (7, 8),
            },
            Col::Blob(b) => (b.len() as u64 * 2 + 12, b.len()),
            Col::Text(b) => (b.len() as u64 * 2 + 13, b.len()),
        };
        types[k] = t;
        body_len += n;
    }
    let tl: usize = types.iter().map(|&t| varint_len(t)).sum();
    let mut hl = tl + 1;
    while tl + varint_len(hl as u64) != hl {
        hl = tl + varint_len(hl as u64);
    }
    out.reserve(hl + body_len);
    put_varint(out, hl as u64);
    for &t in types.iter() {
        put_varint(out, t);
    }
    for (c, &t) in cols.iter().zip(types.iter()) {
        match c {
            Col::Null => {}
            Col::Int(v) => {
                let n = match t {
                    1 => 1,
                    2 => 2,
                    3 => 3,
                    4 => 4,
                    5 => 6,
                    6 => 8,
                    _ => 0,
                };
                let be = v.to_be_bytes();
                out.extend_from_slice(&be[8 - n..]);
            }
            Col::Real(v) => {
                if t == 7 {
                    out.extend_from_slice(&v.to_bits().to_be_bytes());
                } else {
                    let ix = real_as_int(*v).unwrap_or(0);
                    let n = match t { 1 => 1, 2 => 2, 3 => 3, 4 => 4, 5 => 6, _ => 0 };
                    out.extend_from_slice(&ix.to_be_bytes()[8 - n..]);
                }
            }
            Col::Blob(b) | Col::Text(b) => out.extend_from_slice(b),
        }
    }
}

/// 差し込み先のファイル（末尾にページを足す）
pub struct PageFile {
    w: BufWriter<File>,
    pub psz: usize,
    pub usable: usize,
    pub next_pg: u32, // 次に足すページ番号（1 始まり）
    pub fmt4: bool,
    path: String,
    pub pages_added: u64,
    lock_pg: u32, // ロックバイトのページ（1 GiB の位置）。SQLite は使わない
}
impl PageFile {
    pub fn open(path: &str) -> Res<Self> {
        let mut f = OpenOptions::new().read(true).write(true).open(path).map_err(e2s("open db"))?;
        let mut h = [0u8; 100];
        f.read_exact(&mut h).map_err(e2s("read header"))?;
        if &h[0..16] != b"SQLite format 3\0" {
            return Err("SQLite のファイルでない".into());
        }
        let ps = u16::from_be_bytes([h[16], h[17]]) as usize;
        let psz = if ps == 1 { 65536 } else { ps };
        let reserved = h[20] as usize;
        let npages = u32::from_be_bytes([h[28], h[29], h[30], h[31]]);
        let change = u32::from_be_bytes([h[24], h[25], h[26], h[27]]);
        let valid_for = u32::from_be_bytes([h[92], h[93], h[94], h[95]]);
        let vacuum = u32::from_be_bytes([h[52], h[53], h[54], h[55]]);
        let fmt = u32::from_be_bytes([h[44], h[45], h[46], h[47]]);
        let enc = u32::from_be_bytes([h[56], h[57], h[58], h[59]]);
        if vacuum != 0 {
            return Err("auto_vacuum のファイルには差し込めない".into());
        }
        if enc != 1 && enc != 0 {
            return Err(format!("テキストの符号化が UTF-8 でない（{enc}）"));
        }
        let len = f.metadata().map_err(e2s("stat"))?.len();
        if change != valid_for || len != npages as u64 * psz as u64 {
            return Err(format!("ヘッダのページ数が当てにならない（{npages} ページ・{len} バイト・{change}/{valid_for}）"));
        }
        f.seek(SeekFrom::Start(len)).map_err(e2s("seek"))?;
        Ok(PageFile {
            w: BufWriter::with_capacity(8 << 20, f),
            psz,
            usable: psz - reserved,
            next_pg: npages + 1,
            fmt4: fmt >= 4,
            path: path.to_string(),
            pages_added: 0,
            lock_pg: (0x4000_0000usize / psz) as u32 + 1,
        })
    }
    /// 末尾に 1 ページ足す（番号を返す）
    /// これから足す i 番目（0 始まり）のページの番号（ロックバイトのページを飛ばす）
    pub fn upcoming(&self, i: usize) -> u32 {
        let mut p = self.next_pg;
        if p == self.lock_pg {
            p += 1;
        }
        for _ in 0..i {
            p += 1;
            if p == self.lock_pg {
                p += 1;
            }
        }
        p
    }
    pub fn append(&mut self, page: &[u8]) -> Res<u32> {
        debug_assert_eq!(page.len(), self.psz);
        if self.next_pg == self.lock_pg {
            let z = vec![0u8; self.psz];
            self.w.write_all(&z).map_err(e2s("write lock page"))?;
            self.next_pg += 1;
        }
        self.w.write_all(page).map_err(e2s("write page"))?;
        let p = self.next_pg;
        self.next_pg += 1;
        self.pages_added += 1;
        Ok(p)
    }
    /// 既にあるページ（根）を書き換える
    pub fn write_at(&mut self, pg: u32, page: &[u8]) -> Res<()> {
        self.w.flush().map_err(e2s("flush"))?;
        let f = self.w.get_mut();
        let end = f.stream_position().map_err(e2s("pos"))?;
        f.seek(SeekFrom::Start((pg as u64 - 1) * self.psz as u64)).map_err(e2s("seek"))?;
        f.write_all(page).map_err(e2s("write root"))?;
        f.seek(SeekFrom::Start(end)).map_err(e2s("seek"))?;
        Ok(())
    }
    /// ヘッダのページ数・変更カウンタを直して閉じる
    pub fn finish(mut self) -> Res<()> {
        self.w.flush().map_err(e2s("flush"))?;
        let f = self.w.get_mut();
        let mut h = [0u8; 100];
        f.seek(SeekFrom::Start(0)).map_err(e2s("seek"))?;
        f.read_exact(&mut h).map_err(e2s("read header"))?;
        let change = u32::from_be_bytes([h[24], h[25], h[26], h[27]]).wrapping_add(1);
        h[24..28].copy_from_slice(&change.to_be_bytes());
        h[28..32].copy_from_slice(&(self.next_pg - 1).to_be_bytes());
        h[92..96].copy_from_slice(&change.to_be_bytes());
        f.seek(SeekFrom::Start(0)).map_err(e2s("seek"))?;
        f.write_all(&h).map_err(e2s("write header"))?;
        f.sync_all().map_err(e2s("sync"))?;
        let len = f.metadata().map_err(e2s("stat"))?.len();
        if len != (self.next_pg as u64 - 1) * self.psz as u64 {
            return Err(format!("{}: 大きさがページ数と合わない", self.path));
        }
        Ok(())
    }
}

/// 葉のページの書き先（DB の末尾、または別スレッドで組むときの一時ファイル）。返り値はページ番号（一時ファイルなら何枚目か）
pub trait PageSink {
    fn put(&mut self, page: &[u8]) -> Res<u32>;
}
impl PageSink for PageFile {
    fn put(&mut self, page: &[u8]) -> Res<u32> {
        self.append(page)
    }
}
/// 一時ファイルに葉のページを順に書く（後で DB の末尾へ写し、番号を付け直す）
pub struct TempPages {
    w: BufWriter<File>,
    pub n: u32,
    pub path: String,
}
impl TempPages {
    pub fn create(path: &str) -> Res<Self> {
        Ok(TempPages { w: BufWriter::with_capacity(8 << 20, File::create(path).map_err(e2s("create temp pages"))?), n: 0, path: path.to_string() })
    }
    /// DB の末尾へ写す。i 枚目の本当のページ番号の表を返す
    pub fn copy_into(mut self, pf: &mut PageFile) -> Res<Vec<u32>> {
        self.w.flush().map_err(e2s("flush temp pages"))?;
        drop(self.w);
        let mut r = std::io::BufReader::with_capacity(8 << 20, File::open(&self.path).map_err(e2s("open temp pages"))?);
        let mut pg = vec![0u8; pf.psz];
        let mut map = Vec::with_capacity(self.n as usize);
        for _ in 0..self.n {
            r.read_exact(&mut pg).map_err(e2s("read temp pages"))?;
            map.push(pf.append(&pg)?);
        }
        let _ = std::fs::remove_file(&self.path);
        Ok(map)
    }
}
impl PageSink for TempPages {
    fn put(&mut self, page: &[u8]) -> Res<u32> {
        self.w.write_all(page).map_err(e2s("write temp pages"))?;
        self.n += 1;
        Ok(self.n - 1)
    }
}

/// 1 ページを組み立てる（セルのポインタは前から、中身は後ろから）
struct PageBuf {
    d: Vec<u8>,
    hdr: usize, // ヘッダの大きさ（葉 8・内部 12）
    n: usize,
    content: usize, // 中身の先頭
    usable: usize,
}
impl PageBuf {
    fn new(psz: usize, usable: usize, kind: u8) -> Self {
        let hdr = if kind == 13 || kind == 10 { 8 } else { 12 };
        let mut d = vec![0u8; psz];
        d[0] = kind;
        PageBuf { d, hdr, n: 0, content: usable, usable }
    }
    fn free(&self) -> usize {
        self.content - (self.hdr + 2 * self.n)
    }
    fn fits(&self, cell_len: usize) -> bool {
        cell_len + 2 <= self.free()
    }
    fn add(&mut self, cell: &[u8]) {
        self.content -= cell.len();
        self.d[self.content..self.content + cell.len()].copy_from_slice(cell);
        let p = self.hdr + 2 * self.n;
        self.d[p..p + 2].copy_from_slice(&(self.content as u16).to_be_bytes());
        self.n += 1;
    }
    fn finish(mut self, right: u32) -> Vec<u8> {
        self.d[1..3].copy_from_slice(&0u16.to_be_bytes());
        self.d[3..5].copy_from_slice(&(self.n as u16).to_be_bytes());
        let cs = if self.content == 65536 { 0u16 } else { self.content as u16 };
        self.d[5..7].copy_from_slice(&cs.to_be_bytes());
        self.d[7] = 0;
        if self.hdr == 12 {
            self.d[8..12].copy_from_slice(&right.to_be_bytes());
        }
        let _ = self.usable;
        self.d
    }
}

/// 表（rowid）の B-tree を rowid の昇順の行から組む
pub struct TableBuilder {
    root: u32,
    leaf: PageBuf,
    leaf_max: i64,
    held: Option<(Vec<u8>, i64)>, // 1 つ前に閉じた葉（根に回すかもしれないので書くのを 1 つ遅らせる）
    children: Vec<(u32, i64)>,
    cell: Vec<u8>,
    pub rows: u64,
    last_rowid: i64,
}
impl TableBuilder {
    pub fn new(pf: &PageFile, root: u32) -> Self {
        TableBuilder {
            root,
            leaf: PageBuf::new(pf.psz, pf.usable, 13),
            leaf_max: 0,
            held: None,
            children: Vec::new(),
            cell: Vec::with_capacity(pf.psz),
            rows: 0,
            last_rowid: i64::MIN,
        }
    }
    fn close_leaf(&mut self, pf: &mut PageFile) -> Res<()> {
        let fresh = PageBuf::new(pf.psz, pf.usable, 13);
        let page = std::mem::replace(&mut self.leaf, fresh).finish(0);
        if let Some((p, k)) = self.held.take() {
            let pg = pf.append(&p)?;
            self.children.push((pg, k));
        }
        self.held = Some((page, self.leaf_max));
        Ok(())
    }
    /// 1 行（rowid と レコード）
    pub fn add(&mut self, pf: &mut PageFile, rowid: i64, payload: &[u8]) -> Res<()> {
        if rowid <= self.last_rowid {
            return Err("rowid が昇順でない".into());
        }
        self.last_rowid = rowid;
        let u = pf.usable;
        let p = payload.len();
        let x = u - 35;
        let local = if p <= x {
            p
        } else {
            let m = ((u - 12) * 32 / 255) - 23;
            let k = m + ((p - m) % (u - 4));
            if k <= x {
                k
            } else {
                m
            }
        };
        let clen = varint_len(p as u64) + varint_len(rowid as u64) + local + if local < p { 4 } else { 0 };
        if !self.leaf.fits(clen) {
            self.close_leaf(pf)?;
        }
        self.cell.clear();
        put_varint(&mut self.cell, p as u64);
        put_varint(&mut self.cell, rowid as u64);
        self.cell.extend_from_slice(&payload[..local]);
        if local < p {
            // あふれた分は続けて足すページの鎖（次のページ番号＋中身）
            let first = pf.upcoming(0);
            self.cell.extend_from_slice(&first.to_be_bytes());
            let rest = &payload[local..];
            let per = u - 4;
            let nov = (rest.len() + per - 1) / per;
            let mut pg = vec![0u8; pf.psz];
            for i in 0..nov {
                let s = i * per;
                let e = (s + per).min(rest.len());
                let next = if i + 1 < nov { pf.upcoming(1) } else { 0 };
                pg.iter_mut().for_each(|b| *b = 0);
                pg[0..4].copy_from_slice(&next.to_be_bytes());
                pg[4..4 + (e - s)].copy_from_slice(&rest[s..e]);
                let want = pf.upcoming(0);
                let got = pf.append(&pg)?;
                if got != want {
                    return Err("あふれページの番号がずれた".into());
                }
            }
        }
        let c = std::mem::take(&mut self.cell);
        self.leaf.add(&c);
        self.cell = c;
        self.leaf_max = rowid;
        self.rows += 1;
        Ok(())
    }
    pub fn finish(mut self, pf: &mut PageFile) -> Res<()> {
        if self.leaf.n > 0 || self.held.is_none() {
            self.close_leaf(pf)?;
        }
        let (last, lk) = self.held.take().unwrap();
        if self.children.is_empty() {
            return pf.write_at(self.root, &last);
        }
        let pg = pf.append(&last)?;
        self.children.push((pg, lk));
        let mut level = std::mem::take(&mut self.children);
        loop {
            // 1 ページに入る子の数（セル = 子 4 バイト＋鍵の varint ≤ 9、ポインタ 2）。最後のページが子 1 つにならないように割る
            let cap = (pf.usable - 12) / 15 + 1;
            let n = level.len();
            let npg = (n + cap - 1) / cap;
            let mut up: Vec<(u32, i64)> = Vec::with_capacity(npg);
            let mut pages: Vec<(Vec<u8>, i64)> = Vec::with_capacity(npg);
            let mut i = 0usize;
            for g in 0..npg {
                let take = (n - i) / (npg - g); // 均等に
                let take = take.max(2).min(n - i);
                let mut pb = PageBuf::new(pf.psz, pf.usable, 5);
                let mut c = Vec::with_capacity(16);
                for j in i..i + take - 1 {
                    c.clear();
                    c.extend_from_slice(&level[j].0.to_be_bytes());
                    put_varint(&mut c, level[j].1 as u64);
                    pb.add(&c);
                }
                let (rp, rk) = level[i + take - 1];
                pages.push((pb.finish(rp), rk));
                i += take;
            }
            if pages.len() == 1 {
                return pf.write_at(self.root, &pages[0].0);
            }
            for (p, k) in pages {
                let pg = pf.append(&p)?;
                up.push((pg, k));
            }
            level = up;
        }
    }
}

/// 葉 1 枚分の項目（平らなバッファ＋区切り）
#[derive(Default)]
struct Entries {
    buf: Vec<u8>,
    off: Vec<(u32, u32)>,
}
impl Entries {
    fn push(&mut self, r: &[u8]) {
        self.off.push((self.buf.len() as u32, r.len() as u32));
        self.buf.extend_from_slice(r);
    }
    fn pop(&mut self) -> Option<Vec<u8>> {
        let (s, l) = self.off.pop()?;
        let v = self.buf[s as usize..(s + l) as usize].to_vec();
        self.buf.truncate(s as usize);
        Some(v)
    }
    fn is_empty(&self) -> bool {
        self.off.is_empty()
    }
    fn page(&self, psz: usize, usable: usize) -> Vec<u8> {
        let mut pb = PageBuf::new(psz, usable, 10);
        let mut c = Vec::with_capacity(64);
        for &(s, l) in &self.off {
            c.clear();
            put_varint(&mut c, l as u64);
            c.extend_from_slice(&self.buf[s as usize..(s + l) as usize]);
            pb.add(&c);
        }
        pb.finish(0)
    }
}

/// 索引の B-tree を鍵の昇順の項目（レコード）から組む。項目は葉か内部ノードのどちらか 1 か所に入る
/// （葉が満ちたら次の項目を区切りとして上の段へ回し、その次から新しい葉）
pub const INDEX_LOCAL_MAX_4096: usize = ((4096 - 12) * 64 / 255) - 23;

pub struct IndexBuilder {
    root: u32,
    cur: Entries,
    cur_used: usize,           // 葉のヘッダ＋セル＋ポインタ
    held: Option<Entries>,     // 書くのを 1 つ遅らせた葉（最後の区切りの取り直しと根のため）
    pending_sep: Option<Vec<u8>>,
    children: Vec<u32>,
    seps: Vec<Vec<u8>>,
    pub entries: u64,
    xmax: usize,
    usable: usize,
    psz: usize,
}
impl IndexBuilder {
    pub fn new(pf: &PageFile, root: u32) -> Self {
        Self::with_geometry(pf.psz, pf.usable, root)
    }
    pub fn with_geometry(psz: usize, usable: usize, root: u32) -> Self {
        let u = usable;
        IndexBuilder {
            root,
            cur: Entries::default(),
            cur_used: 8,
            held: None,
            pending_sep: None,
            children: Vec::new(),
            seps: Vec::new(),
            entries: 0,
            xmax: ((u - 12) * 64 / 255) - 23,
            usable: u,
            psz,
        }
    }
    fn close_leaf(&mut self, pf: &mut dyn PageSink) -> Res<()> {
        let page = std::mem::take(&mut self.cur);
        self.cur_used = 8;
        if let Some(h) = self.held.take() {
            let pg = pf.put(&h.page(self.psz, self.usable))?;
            self.children.push(pg);
        }
        self.held = Some(page);
        Ok(())
    }
    fn cell_len(rec: &[u8]) -> usize {
        varint_len(rec.len() as u64) + rec.len() + 2
    }
    pub fn add(&mut self, pf: &mut dyn PageSink, rec: &[u8]) -> Res<()> {
        if rec.len() > self.xmax {
            return Err("索引の項目が大きすぎる（あふれページは未対応）".into());
        }
        self.entries += 1;
        if let Some(sep) = self.pending_sep.take() {
            self.seps.push(sep);
            self.cur.push(rec);
            self.cur_used += Self::cell_len(rec);
            return Ok(());
        }
        let cl = Self::cell_len(rec);
        if self.cur_used + cl > self.usable && !self.cur.is_empty() {
            self.close_leaf(pf)?;
            self.pending_sep = Some(rec.to_vec());
            return Ok(());
        }
        self.cur.push(rec);
        self.cur_used += cl;
        Ok(())
    }
    pub fn finish(self, pf: &mut PageFile) -> Res<()> {
        let tail = self.finish_leaves(pf)?;
        tail.build(pf, None)
    }
    /// 葉を書き終える（最後の葉は書かずに返す。根に回すかもしれないため）
    pub fn finish_leaves(mut self, pf: &mut dyn PageSink) -> Res<IndexTail> {
        if let Some(sep) = self.pending_sep.take() {
            // 区切りの後ろに項目が無い: 直前の葉の最後の項目を区切りにし、この項目だけの葉を最後に置く
            let mut h = self.held.take().ok_or("索引: 区切りの前の葉が無い")?;
            let s = h.pop().ok_or("索引: 空の葉")?;
            if h.is_empty() {
                return Err("索引: 葉が空になる".into());
            }
            self.held = Some(h);
            self.seps.push(s);
            self.cur.push(&sep);
        }
        if !self.cur.is_empty() || self.held.is_none() {
            self.close_leaf(pf)?;
        }
        let last = self.held.take().unwrap().page(self.psz, self.usable);
        Ok(IndexTail { root: self.root, children: std::mem::take(&mut self.children), seps: std::mem::take(&mut self.seps),
                       last, usable: self.usable, psz: self.psz })
    }
}

/// 葉を書き終えた索引の残り（最後の葉・子・区切り）。上の段を組んで根に書く
pub struct IndexTail {
    root: u32,
    children: Vec<u32>,
    seps: Vec<Vec<u8>>,
    last: Vec<u8>,
    usable: usize,
    psz: usize,
}
impl IndexTail {
    /// remap があれば子の番号（一時ファイルの何枚目か）を本当のページ番号に直す
    pub fn build(mut self, pf: &mut PageFile, remap: Option<&[u32]>) -> Res<()> {
        if let Some(m) = remap {
            for c in self.children.iter_mut() {
                *c = m[*c as usize];
            }
        }
        if self.children.is_empty() {
            return pf.write_at(self.root, &self.last);
        }
        let pg = pf.append(&self.last)?;
        self.children.push(pg);
        // 子 c0..c(n-1) と区切り s0..s(n-2)。1 ページ = セル (c_k, s_k) k=i..j-1 と右端 c_j、s_j は上の段へ
        let mut ch = std::mem::take(&mut self.children);
        let mut sp = std::mem::take(&mut self.seps);
        loop {
            let n = ch.len();
            if sp.len() + 1 != n {
                return Err(format!("索引: 子 {n} と区切り {} の数が合わない", sp.len()));
            }
            let mut pages: Vec<Vec<u8>> = Vec::new();
            let mut up_sep: Vec<Vec<u8>> = Vec::new();
            let mut i = 0usize;
            let cell = |k: usize| -> Vec<u8> {
                let mut c = Vec::with_capacity(sp[k].len() + 16);
                c.extend_from_slice(&ch[k].to_be_bytes());
                put_varint(&mut c, sp[k].len() as u64);
                c.extend_from_slice(&sp[k]);
                c
            };
            while i < n {
                // 貪欲に: セル k を入れられる限り入れる（最後の子は必ず右端）
                let mut used = 12usize;
                let mut j = i;
                while j + 1 < n {
                    let cl = 4 + varint_len(sp[j].len() as u64) + sp[j].len() + 2;
                    if used + cl > self.usable {
                        break;
                    }
                    used += cl;
                    j += 1;
                }
                // 残りが子 1 つ（次のページのセルが 0）にならないように 1 つ戻す
                if j + 1 < n && n - (j + 1) == 1 {
                    if j - i < 2 {
                        return Err("索引: 内部ページの割り方が見つからない".into());
                    }
                    j -= 1;
                }
                if j == i && n > 1 {
                    return Err("索引: 内部ページに区切りが入らない".into());
                }
                let mut pb = PageBuf::new(self.psz, self.usable, 2);
                for k in i..j {
                    pb.add(&cell(k));
                }
                pages.push(pb.finish(ch[j]));
                if j + 1 < n {
                    up_sep.push(sp[j].clone());
                }
                i = j + 1;
            }
            if pages.len() == 1 {
                return pf.write_at(self.root, &pages[0]);
            }
            let mut up_ch = Vec::with_capacity(pages.len());
            for p in pages {
                up_ch.push(pf.append(&p)?);
            }
            ch = up_ch;
            sp = up_sep;
        }
    }
}
