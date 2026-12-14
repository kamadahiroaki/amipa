// Linear のコピー数（12-14、cnv-linear）。prep の <db>.cnv（trav_cnv.py）を引く。
//   /api/trav/cnv?db&x0&x1&ncol … 範囲の株ごと・ビンごとのコピー数の要約（レベルは範囲のビンの数が ncol 以下になる最も細かいもの）。
//     読むのは範囲に掛かる塊（1 塊 256 ビン × 株）だけで、ビンの数の上限は ncol（最大 4,000）なので、1 要求の読みは（株の数 × 4,000 × 2 バイト）の圧縮に収まる
//   /api/trav/cnvat?db&hid&x0&x1 … 株の 1 区間のコピー数の内訳（その区間に掛かる通過をコンティグごとに数える。除外コンティグも）
//   除外コンティグの通過（xpass）は /trav/range・/trav/cols に xp=1 で足す（Linear の「コピーを展開」）
import fs from 'fs'
import path from 'path'
import zlib from 'zlib'
import Database from 'better-sqlite3'
import { getDbDir } from './db'
import type { Trav, TravRow } from './trav'

export interface CnvFile { db: Database.Database; W0: number; nlev: number; H: number; R: number; chunk: number; T: number; nbAt: number[]; file: string }
export type XPassRow = TravRow & { xp: 1; pn: string; cs: number; ce: number }

function sidecar(t: Trav, ext: string): string | null {
  const base = path.join(getDbDir(), path.basename(t.dbFile)); const cands = [base + ext]; try { cands.push(fs.realpathSync(base) + ext) } catch { /* */ }
  return cands.find(p => { try { return fs.existsSync(p) } catch { return false } }) ?? null
}

// .trav の大きさと合わないもの（.trav を作り直した後）は使わない（null）。理由は __cnvWhy に残す（root の avail に出す）
export function cnvOf(t: Trav): CnvFile | null {
  const c = (t as any).__cnv as CnvFile | null | undefined; if (c !== undefined) return c
  let out: CnvFile | null = null; let why = ''
  const f = sidecar(t, '.cnv')
  if (!f) why = 'no .cnv sidecar（amipa prep upgrade --only cnv で作れる）'
  else try {
    const d = new Database(f, { readonly: true, fileMustExist: true })
    const m = Object.fromEntries((d.prepare('SELECT key, value FROM meta').all() as { key: string; value: string }[]).map(r => [r.key, r.value]))
    const tsz = fs.statSync(t.file).size
    if (m.format !== '2') { why = `.cnv の形式 ${m.format} は読めない`; d.close() }
    else if (Number(m.trav_size) !== tsz) { why = `.cnv が .trav と合わない（trav_size ${m.trav_size} ≠ ${tsz}。amipa prep upgrade --only cnv --force で作り直す）`; d.close() }
    else {
      const W0 = Number(m.W0), nlev = Number(m.nlev), R = Number(m.R); const nbAt: number[] = []; let n = Math.ceil(R / W0); for (let l = 0; l < nlev; l++) { nbAt.push(n); n = Math.ceil(n / 2) }
      out = { db: d, W0, nlev, H: Number(m.H), R, chunk: Number(m.chunk), T: Number(m.T), nbAt, file: f }
    }
  } catch (e) { why = String(e); out = null }
  ;(t as any).__cnv = out; (t as any).__cnvWhy = why; return out
}
export const cnvWhy = (t: Trav): string => ((t as any).__cnvWhy as string) || ''

// 範囲 [x0, x1] の、ビンの数が ncol 以下になる最も細かいレベルの、範囲に掛かるビンのレコード。
//   rec は株が外側（hid の順）・ビンが内側・1 レコード 2 バイト（prep の trav_cnv.py の説明を参照）。ビン k の x の範囲は [k·W, (k+1)·W)
export function travCnv(t: Trav, x0: number, x1: number, ncol: number): any {
  const C = cnvOf(t); if (!C) return { error: cnvWhy(t) || 'no .cnv' }
  const T0 = Date.now()
  ncol = Math.max(16, Math.min(4000, Math.floor(ncol) || 1000))
  x0 = Math.max(0, Math.floor(x0)); x1 = Math.min(C.R - 1, Math.ceil(x1)); if (x1 < x0) return { error: 'empty' }
  let lv = 0; while (lv < C.nlev - 1 && Math.ceil((x1 - x0 + 1) / (C.W0 * 2 ** lv)) > ncol) lv++
  const W = C.W0 * 2 ** lv; const nbL = C.nbAt[lv]; const k0 = Math.floor(x0 / W), k1 = Math.min(nbL - 1, Math.floor(x1 / W)); const nb = k1 - k0 + 1
  const H = C.H; const out = new Uint8Array(H * nb * 2)
  const q = C.db.prepare('SELECT id, z FROM lv WHERE id BETWEEN ? AND ? ORDER BY id')
  const c0 = Math.floor(k0 / C.chunk), c1 = Math.floor(k1 / C.chunk); let nbytes = 0
  for (const r of q.iterate(lv * 2 ** 32 + c0, lv * 2 ** 32 + c1) as Iterable<{ id: number; z: Buffer }>) {
    const ck = r.id - lv * 2 ** 32; nbytes += r.z.length; const a = zlib.inflateSync(r.z)
    const cb0 = ck * C.chunk; const n = Math.min(C.chunk, nbL - cb0)   // この塊のビンの数（最後の塊は短い）
    const lo = Math.max(k0, cb0), hi = Math.min(k1, cb0 + n - 1); if (hi < lo) continue
    for (let h = 0; h < H; h++) { const src = h * n * 2 + (lo - cb0) * 2; out.set(a.subarray(src, src + (hi - lo + 1) * 2), h * nb * 2 + (lo - k0) * 2) }
  }
  const b64 = (u: Uint8Array) => Buffer.from(u.buffer, u.byteOffset, u.byteLength).toString('base64')
  return { lv, W, k0, nb, H, T: C.T, nbytes, ms: Date.now() - T0, rec: b64(out) }
}

// 除外コンティグの通過（範囲に掛かるもの、錨の床つき）。id は負（−1 − xpass の id）で .trav の行と重ならない
export function xpassInRange(t: Trav, x0: number, x1: number, floor = 0, hid?: number, max = 4000): XPassRow[] {
  const C = cnvOf(t); if (!C) return []
  const rows = (hid != null
    ? C.db.prepare('SELECT * FROM xpass WHERE hid = ? AND x0 <= ? AND x1 >= ? AND nanch >= ? LIMIT ?').all(hid, x1, x0, floor, max)
    : C.db.prepare('SELECT * FROM xpass WHERE x0 <= ? AND x1 >= ? AND nanch >= ? LIMIT ?').all(x1, x0, floor, max)) as any[]
  return rows.map(r => ({ id: -1 - r.id, pid: r.pid, hid: r.hid, i0: r.i0, i1: r.i1, x0: r.x0, x1: r.x1, dir: r.dir, copy: 1, nanch: r.nanch, bp: r.bp, xp: 1 as const, pn: t.paths[r.pid]?.path ?? '', cs: r.c0, ce: r.c1 }))
}

// 株 hid の区間 [x0, x1] に掛かる通過（.trav の行と除外コンティグ）をコンティグごとに数える（ホバーの「×N（内訳）」）
export function travCnvAt(t: Trav, hid: number, x0: number, x1: number, rowsOf: (x0: number, x1: number, hid: number) => TravRow[]): any {
  const by = new Map<number, { pid: number; path: string; n: number; excl: boolean; x0: number; x1: number; c0: number | null; c1: number | null }>()
  const add = (r: TravRow, excl: boolean) => { const cs = (r as any).cs as number | undefined, ce = (r as any).ce as number | undefined; const e = by.get(r.pid)
    if (e) { e.n++; e.x0 = Math.min(e.x0, r.x0); e.x1 = Math.max(e.x1, r.x1); if (cs != null && ce != null) { e.c0 = Math.min(e.c0 ?? cs, cs, ce); e.c1 = Math.max(e.c1 ?? ce, cs, ce) } }
    else by.set(r.pid, { pid: r.pid, path: t.paths[r.pid]?.path ?? String(r.pid), n: 1, excl, x0: r.x0, x1: r.x1, c0: cs != null && ce != null ? Math.min(cs, ce) : null, c1: cs != null && ce != null ? Math.max(cs, ce) : null }) }
  for (const r of rowsOf(x0, x1, hid)) add(r, false)
  for (const r of xpassInRange(t, x0, x1, 0, hid, 200)) add(r, true)
  return { hid, x0, x1, contigs: [...by.values()].sort((a, b) => Number(a.excl) - Number(b.excl) || b.n - a.n || a.path.localeCompare(b.path)).slice(0, 40) }
}
