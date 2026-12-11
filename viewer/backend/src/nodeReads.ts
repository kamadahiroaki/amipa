// リード索引 <db>.reads の転置索引（ノード → 整列 id）の行を、形式によらず同じ形で返す（12-11、reads-format3）。
//   形式 1: node_reads(gfa_id, postings)                        … 1 ノード 1 行。差分の起点 0
//   形式 2: node_reads(gfa_id, chunk_no, postings)＋索引        … (ノード, チャンク) ごとに 1 行。差分の起点は read_chunk.base_aln_id
//   形式 3: node_reads_blk(k INTEGER PRIMARY KEY, data BLOB)    … k = 塊 << 20 | チャンク、塊 = gfa_id ÷ B（read_meta.node_blk）。
//           data は塊の中の葉 id の昇順に [varint(gfa_id − 塊×B), varint(長さ), postings（形式 2 と同じ）] の並び
// 返す行は (gfa_id, chunk_no) の昇順。postings は形式 3 では行の data の一部（写さない）
import Database from 'better-sqlite3'

export interface NRRow { gfa_id: number; chunk_no: number | null; postings: Buffer }
export interface NodeReadsIdx {
  fmt: 1 | 2 | 3
  blk: number                      // 形式 3 の B（ほかは 0）
  // ids の行（chunks を渡せばそのチャンクだけ）
  rowsIn(ids: number[], chunks?: number[] | null): NRRow[]
  rowsRange(lo: number, hi: number): NRRow[]
  rowsOf(gid: number): NRRow[]
}

const SH = 1048576   // 2^20（チャンクの桁）。JS の << は 32 ビットなので掛け算で

function varint(b: Buffer, i: number): [number, number] {
  let v = 0, s = 1
  for (;;) { const x = b[i++]; v += (x & 0x7f) * s; if (!(x & 0x80)) return [v, i]; s *= 128 }
}

export function openNodeReads(db: Database.Database, schema = 'main'): NodeReadsIdx | null {
  const S = schema === 'main' ? '' : schema + '.'
  const has = (t: string) => !!db.prepare(`SELECT 1 FROM ${S}sqlite_master WHERE type='table' AND name=?`).get(t)
  if (has('node_reads_blk')) {
    let B = 0
    try { const r = db.prepare(`SELECT value FROM ${S}read_meta WHERE key='node_blk'`).get() as { value: string } | undefined; B = Number(r?.value || 0) } catch { /* */ }
    if (!(B >= 1)) throw new Error('node_reads_blk があるのに read_meta.node_blk が無い')
    const q = db.prepare(`SELECT k, data FROM ${S}node_reads_blk WHERE k BETWEEN ? AND ?`)
    // 塊 b0..b1 の行を読み、want（無ければ [lo, hi]）の葉の項を拾う
    const scan = (b0: number, b1: number, out: NRRow[], want: Set<number> | null, lo: number, hi: number, chunks: Set<number> | null) => {
      for (const r of q.all(b0 * SH, b1 * SH + (SH - 1)) as { k: number; data: Buffer }[]) {
        const blk = Math.floor(r.k / SH), cn = r.k - blk * SH; if (chunks && !chunks.has(cn)) continue
        const d = r.data, base = blk * B; let i = 0
        while (i < d.length) { let o: number, n: number; [o, i] = varint(d, i); [n, i] = varint(d, i); const g = base + o
          if (want ? want.has(g) : (g >= lo && g <= hi)) out.push({ gfa_id: g, chunk_no: cn, postings: d.subarray(i, i + n) })
          else if (!want && g > hi) break
          i += n }
      }
    }
    const sortRows = (a: NRRow[]) => a.sort((p, q2) => p.gfa_id - q2.gfa_id || (p.chunk_no! - q2.chunk_no!))
    return {
      fmt: 3, blk: B,
      rowsIn: (ids, chunks) => { const out: NRRow[] = []; if (!ids.length) return out; const want = new Set(ids); const cs = chunks ? new Set(chunks) : null
        const bl = [...new Set(ids.map(g => Math.floor(g / B)))].sort((a, b) => a - b)
        // 続いた塊は 1 回の範囲で
        let i = 0; while (i < bl.length) { let j = i; while (j + 1 < bl.length && bl[j + 1] === bl[j] + 1) j++; scan(bl[i], bl[j], out, want, 0, 0, cs); i = j + 1 }
        return sortRows(out) },
      rowsRange: (lo, hi) => { const out: NRRow[] = []; if (hi < lo) return out; scan(Math.floor(lo / B), Math.floor(hi / B), out, null, lo, hi, null); return sortRows(out) },
      rowsOf: gid => { const out: NRRow[] = []; const b = Math.floor(gid / B); scan(b, b, out, new Set([gid]), 0, 0, null); return sortRows(out) },
    }
  }
  if (!has('node_reads')) return null
  const hasChunk = (db.prepare(`PRAGMA ${S}table_info(node_reads)`).all() as { name: string }[]).some(c => c.name === 'chunk_no')
  const cc = hasChunk ? 'chunk_no' : 'NULL AS chunk_no'
  const qOne = db.prepare(`SELECT gfa_id, ${cc}, postings FROM ${S}node_reads WHERE gfa_id=?${hasChunk ? ' ORDER BY chunk_no' : ''}`)
  const qRange = db.prepare(`SELECT gfa_id, ${cc}, postings FROM ${S}node_reads WHERE gfa_id BETWEEN ? AND ?`)
  return {
    fmt: hasChunk ? 2 : 1, blk: 0,
    rowsIn: (ids, chunks) => { const out: NRRow[] = []; const s = [...new Set(ids)].sort((a, b) => a - b)
      const cf = hasChunk && chunks ? ` AND chunk_no IN (${chunks.map(c => Number(c)).join(',')})` : ''
      if (hasChunk && chunks && !chunks.length) return out
      for (let i = 0; i < s.length; i += 500) { const part = s.slice(i, i + 500)
        for (const r of db.prepare(`SELECT gfa_id, ${cc}, postings FROM ${S}node_reads WHERE gfa_id IN (${part.map(() => '?').join(',')})${cf} ORDER BY gfa_id${hasChunk ? ', chunk_no' : ''}`).all(...part) as NRRow[]) out.push(r) }
      return out },
    rowsRange: (lo, hi) => qRange.all(lo, hi) as NRRow[],
    rowsOf: gid => qOne.all(gid) as NRRow[],
  }
}

// 整列 id のハッシュ（msa.ts の間引きと同じ式）。整列 id は形式 3 では Linear の横軸の位置の順（read_meta.sorted=linear）なので、
// 「先頭の n 本」は位置の偏った n 本になる。上限で切るときはハッシュの順で切ると、id の付け方によらずサンプルの中で一様になる
export function alnHash(a: number): number { let h = (a % 4294967296) ^ Math.floor(a / 4294967296); h = Math.imul(h ^ (h >>> 16), 0x45d9f3b); h = Math.imul(h ^ (h >>> 16), 0x45d9f3b); return (h ^ (h >>> 16)) >>> 0 }
export function spreadPick(al: number[], n: number): number[] { return al.length <= n ? al : al.map(a => [alnHash(a), a]).sort((p, q) => p[0] - q[0]).slice(0, n).map(p => p[1]).sort((p, q) => p - q) }
