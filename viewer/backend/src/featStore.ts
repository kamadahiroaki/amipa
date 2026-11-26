// .genes format 6（genes-v3、2026-11-27）の GFF の行の数値の列を読む。書く側は prep/amipa_prep/featcols.py（形の説明もそちら）。
//   fcol(b, g0, g1, n, z) … 行を (gid, fid) の順に並べた約 2,048 行ずつの zstd の塊。遺伝子 g の行は「g1 >= g の最初の塊」から g0 <= g の間の塊にある
//     （索引 idx_fcol_g1 を 1 回引き、塊を 1〜2 個読む。全ゲノムの配列をメモリに載せない）
//   flno(b, z) … fid → 行番号（fid >> 16 の塊。fid だけ分かる行の属性を gffStore で引くとき）
//   format 5 の feat ⋈ feature_tok の問い合わせと同じ値を返す（type・phase・strand は fdict の番号から戻す。NULL は null）
import type Database from 'better-sqlite3'
import { decompress } from 'fzstd'

export type FeatRow = {
  fid: number; gid: number | null; pid: number | null; type: string | null; phase: string | null; strand: string | null
  parent: number | null; start: number; end: number; lineno: number | null; has: boolean; s0: number; e0: number; so: number | null; eo: number | null
}
const COLS = ['fid', 'gid', 'pid', 'sq', 'src', 'ty', 'sc', 'st', 'ph', 'parent', 'start', 'len', 'lineno', 'sup', 'fl', 's0', 'e0', 'so', 'eo']
const F_PID = 1, F_PAR = 4, F_LNO = 8, F_TOK = 16, F_GID = 32, F_SO = 64, F_EO = 128
const LNO_SHIFT = 16

function col(buf: Uint8Array, off: number, n: number, w: number): Float64Array {
  const dv = new DataView(buf.buffer, buf.byteOffset + off, n * w); const out = new Float64Array(n)
  if (w === 1) for (let i = 0; i < n; i++) out[i] = dv.getInt8(i)
  else if (w === 2) for (let i = 0; i < n; i++) out[i] = dv.getInt16(2 * i, true)
  else if (w === 4) for (let i = 0; i < n; i++) out[i] = dv.getInt32(4 * i, true)
  else for (let i = 0; i < n; i++) out[i] = Number(dv.getBigInt64(8 * i, true))
  return out
}

/** 塊を伸長して列に（featcols.decode と同じ） */
export function decodeBlock(z: Uint8Array): Record<string, Float64Array> & { n: number } {
  const buf = decompress(z)
  if (buf[0] !== 0x46 || buf[1] !== 0x43 || buf[2] !== 1) throw new Error('fcol の塊でない')
  const nc = buf[3]; const n = new DataView(buf.buffer, buf.byteOffset + 4, 4).getUint32(0, true)
  const ws = Array.from(buf.subarray(8, 8 + nc)); let p = 8 + nc; const c: Record<string, Float64Array> = {}
  for (let k = 0; k < nc; k++) { c[COLS[k]] = col(buf, p, n, ws[k]); p += n * ws[k] }
  const cum = (a: Float64Array) => { let s = 0; for (let i = 0; i < a.length; i++) { s += a[i]; a[i] = s } return a }
  cum(c.fid); cum(c.gid); cum(c.pid); cum(c.start); cum(c.lineno); cum(c.s0)
  for (let i = 0; i < n; i++) { c.parent[i] = c.parent[i] + c.fid[i]; c.len[i] = c.start[i] + c.len[i]; c.e0[i] = c.s0[i] + c.e0[i] }   // len → end、e0 は s0 からの差
  return Object.assign(c, { n })
}

export class FeatStore {
  private cache = new Map<number, Record<string, Float64Array> & { n: number }>()
  private dict = new Map<string, Map<number, string>>()
  private qFirst: Database.Statement; private qBlk: Database.Statement; private qLno: Database.Statement
  constructor(private db: Database.Database) {
    this.qFirst = db.prepare('SELECT b FROM fcol WHERE g1 >= ? ORDER BY g1, b LIMIT 1')
    this.qBlk = db.prepare('SELECT g0, g1, z FROM fcol WHERE b = ?')
    this.qLno = db.prepare('SELECT z FROM flno WHERE b = ?')
  }
  static isV6(db: Database.Database): boolean { return !!db.prepare("SELECT 1 FROM sqlite_master WHERE type='table' AND name='fcol'").get() }
  private names(colName: string): Map<number, string> {
    let m = this.dict.get(colName)
    if (!m) { m = new Map(); for (const r of this.db.prepare('SELECT code, val FROM fdict WHERE col = ?').all(colName) as any[]) m.set(r.code, r.val); this.dict.set(colName, m) }
    return m
  }
  private block(b: number): { g0: number | null; g1: number | null; c: Record<string, Float64Array> & { n: number } } | null {
    const r = this.qBlk.get(b) as any; if (!r) return null
    let c = this.cache.get(b)
    if (!c) { c = decodeBlock(r.z); if (this.cache.size > 32) this.cache.clear(); this.cache.set(b, c) }
    return { g0: r.g0, g1: r.g1, c }
  }
  /** gid が [lo, hi] の行（(gid, fid) の順） */
  rowsGidRange(lo: number, hi: number): FeatRow[] {
    const first = this.qFirst.get(lo) as any; if (!first) return []
    const out: FeatRow[] = []; const ty = this.names('type'), ph = this.names('phase'), sd = this.names('strand')
    for (let b = first.b; ; b++) {
      const k = this.block(b); if (!k || k.g0 == null || k.g0 > hi) break
      const c = k.c
      for (let i = 0; i < c.n; i++) {
        const fl = c.fl[i]; if (fl & F_GID) continue
        const g = c.gid[i]; if (g < lo || g > hi) continue
        const has = (fl & F_TOK) !== 0
        out.push({ fid: c.fid[i], gid: g, pid: fl & F_PID ? null : c.pid[i], type: ty.get(c.ty[i]) ?? null, phase: ph.get(c.ph[i]) ?? null, strand: sd.get(c.st[i]) ?? null,
          parent: fl & F_PAR ? null : c.parent[i], start: c.start[i], end: c.len[i], lineno: fl & F_LNO ? null : c.lineno[i], has,
          s0: has ? c.s0[i] : -1, e0: has ? c.e0[i] : -1, so: has && !(fl & F_SO) ? c.so[i] : null, eo: has && !(fl & F_EO) ? c.eo[i] : null })
      }
    }
    return out
  }
  /** 複数の gid の行（gid の昇順に、近い gid はまとめて塊を読む） */
  rowsForGids(gids: number[]): FeatRow[] {
    const gs = [...new Set(gids)].sort((a, b) => a - b); const want = new Set(gs); const out: FeatRow[] = []
    let i = 0
    while (i < gs.length) {
      let j = i; while (j + 1 < gs.length && gs[j + 1] - gs[j] <= 64) j++   // 近い gid は 1 回の範囲で（同じ塊にあることが多い）
      for (const r of this.rowsGidRange(gs[i], gs[j])) if (want.has(r.gid!)) out.push(r)
      i = j + 1
    }
    return out
  }
  /** fid の行番号（無ければ null） */
  linenoOf(fid: number): number | null {
    const r = this.qLno.get(fid >> LNO_SHIFT) as any; if (!r) return null
    const buf = decompress(r.z); const w = buf[0]; const n = 1 << LNO_SHIFT
    const a = col(buf, 1, (buf.length - 1) / w, w); let s = 0; const k = fid & (n - 1)
    for (let i = 0; i <= k; i++) s += a[i]
    return s >= 0 ? s : null
  }
}

/** gffblk.fids（format 6）: 0 は '#' の行、他は直前の 0 でない fid との差の zigzag + 1（featcols.encode_fids の逆） */
export function decodeFids(e: Int32Array): Int32Array {
  const out = new Int32Array(e.length); let prev = 0
  for (let i = 0; i < e.length; i++) { const v = e[i]; if (v === 0) continue; const z = v - 1; const d = (z >>> 1) ^ -(z & 1); prev += d; out[i] = prev }
  return out
}
