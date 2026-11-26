// Linear の広い窓の詳細度の段（ピラミッド）<db>.linlod を読む（11-26、linear-lod）。作り方と形式は prep/amipa_prep/trav_linlod.py。
//
// 広い窓の /api/trav/range は、これまで窓の全行を読んで株 × 画素の列の要約をその場で作っていた（travSummary.ts。ヒト v2 の全体表示で
// 42 万行・CPU 4〜5 秒）。ここでは窓の画素の幅 c（bp/画素）に対して W_L ≤ c < 2·W_L の段 L を選び、窓に掛かるビン（画面の列の 1〜2 倍）と、
// その段で詳細になる行（幅 ≥ 3 ビン、反復の連なり）だけを読む。読む量は「株の数 × 画面の列の数」と詳細の行の数で決まり、窓の行の数に依らない。
// 応答の形は travSummary.ts の summarize と同じ（画面は変えない）。ビンから列へは、列に掛かるビンの濃さを覆う割合で足す（Σ A·r、1 で頭打ち）。幅 2 ビン未満の片は位置と幅で持ち、列の幅で 1 画素以上にして重ねる。
// 使わない（null を返し、呼び手がその場の要約に回す）: .linlod が無い・.trav/.travx と合わない・床が既定と違う・紫の印（dups）を求められた・
//   窓が細かすぎる（c < W0）・窓の行が要約の閾値以下
import Database from 'better-sqlite3'
import fs from 'fs'
import zlib from 'zlib'
import type { Trav, TravRow, CopyRow } from './trav'
import { bpOfXAtoms } from './travSummary'
import { checkCancel } from './travCancel'

interface LinLod {
  db: Database.Database; W0: number; nlev: number; floor: number; B: number; H: number
  maxw: Record<string, number>; maxwc: Record<string, number>; maxwr: Record<string, number>
  tcols: string[]; ccols: string[]; rcols: string[]
  nbk: number; small: number; sub: number
  q: { cnt: Database.Statement; lod: Database.Statement; det: Database.Statement; detc: Database.Statement; detr: Database.Statement; bst: Database.Statement; bstFirst: Database.Statement }
}
const cache = new Map<string, LinLod | null>()
/** demo-workers: /api/admin/mem 用。DB ごとに持っている配列の大きさ */
export function linlodCacheBytes(): Record<string, number> | null {
  const out: Record<string, number> = {}
  const sz = (o: any, d = 3): number => { if (!o || typeof o !== 'object') return 0; if (typeof o.byteLength === 'number') return o.byteLength; if (d <= 0) return 0; let s = 0; for (const v of (o instanceof Map ? o.values() : Object.values(o))) s += sz(v, d - 1); return s }
  for (const [k, v] of cache) { const n = sz(v); if (n >= 1e6) out[k.replace(/^.*\//, '')] = n }
  return Object.keys(out).length ? out : null
}
const RS = 56   // trav_linlod.py の REC

export function openLinLod(t: Trav): LinLod | null {
  const f = t.file.replace(/\.trav$/, '') + '.linlod'; const key = f + '\t' + t.mtime   // .trav を作り直したら開き直す
  if (cache.has(key)) return cache.get(key)!
  let r: LinLod | null = null
  if ((process.env.AMIPA_TRAV_LOD ?? '1') === '0' || !t.tx) { cache.set(key, null); return null }
  try {
    if (fs.existsSync(f)) {
      const db = new Database(f, { readonly: true, fileMustExist: true })
      const m = Object.fromEntries((db.prepare('SELECT key, value FROM meta').all() as { key: string; value: string }[]).map(x => [x.key, x.value]))
      const xb = (t.tx.db.prepare("SELECT value FROM meta WHERE key = 'built'").get() as { value: string } | undefined)?.value ?? ''
      const sz = String(fs.statSync(t.file).size)
      if (m.format !== '5' || Number(m.rs ?? 0) !== RS) { console.log(`[linlod] ${f} は古い形式（format ${m.format}）。その場の要約を使う`); db.close() }
      else if (m.trav_size !== sz || m.travx_built !== xb) { console.log(`[linlod] ${f} は .trav/.travx と合わない（作り直しが要る: amipa prep upgrade --only linlod）。その場の要約を使う`); db.close() }
      else {
        const tc = JSON.parse(m.tcols) as string[], cc = JSON.parse(m.ccols) as string[], rc = JSON.parse(m.rcols) as string[]
        r = { db, W0: Number(m.W0), nlev: Number(m.nlev), floor: Number(m.floor), B: Number(m.B), H: Number(m.H), maxw: JSON.parse(m.maxw), maxwc: JSON.parse(m.maxwc), maxwr: JSON.parse(m.maxwr), tcols: tc, ccols: cc, rcols: rc, nbk: Number(m.nbk ?? 0), small: Number(m.small ?? 2), sub: Number(process.env.AMIPA_LINLOD_SUB ?? m.sub ?? 1),
          q: {
            cnt: db.prepare('SELECT cs, ce, ct, ccs, cce FROM lod WHERE id = ?').raw(true),   // id ＝ lv·2^32 + bin
            lod: db.prepare('SELECT id, z FROM lod WHERE id BETWEEN ? AND ?').raw(true),
            det: db.prepare(`SELECT ${tc.join(', ')}, dx, dxa, dxb, rk FROM det WHERE lv = ? AND x0 BETWEEN ? AND ? AND x1 >= ?`).raw(true),
            detc: db.prepare(`SELECT ${cc.join(', ')} FROM detc WHERE lv = ? AND x0 BETWEEN ? AND ? AND x1 >= ?`).raw(true),
            detr: db.prepare(`SELECT ${rc.join(', ')} FROM detr WHERE lv = ? AND x0 BETWEEN ? AND ? AND x1 >= ?`).raw(true),
            bst: db.prepare('SELECT x0, z FROM bst WHERE k = ? AND x0 BETWEEN ? AND ? ORDER BY x0').raw(true),
            bstFirst: db.prepare('SELECT x0 FROM bst WHERE k = ? AND x0 <= ? ORDER BY x0 DESC LIMIT 1').raw(true),
          } }
      }
    }
  } catch (e) { console.log('[linlod] ' + String(e)); r = null }
  cache.set(key, r); return r
}

/** .linlod の root 表（.trav を開くときの haps・paths・atoms・bounds の写し）。.trav の大きさと meta の built（生の値）が合うときだけ。無ければ null */
export function linlodRoot(travFile: string, travBuiltRaw: string): { haps: string[]; paths: any[]; atoms: any[]; bounds: any[] } | null {
  if ((process.env.AMIPA_TRAV_LOD ?? '1') === '0') return null
  const f = travFile.replace(/\.trav$/, '') + '.linlod'
  try {
    if (!fs.existsSync(f)) return null
    const db = new Database(f, { readonly: true, fileMustExist: true })
    try {
      const m = Object.fromEntries((db.prepare("SELECT key, value FROM meta WHERE key IN ('trav_size', 'trav_built')").all() as { key: string; value: string }[]).map(x => [x.key, x.value]))
      if (m.trav_size !== String(fs.statSync(travFile).size) || m.trav_built == null || m.trav_built !== travBuiltRaw) return null
      const hasRoot = db.prepare("SELECT 1 FROM sqlite_master WHERE name = 'root'").get(); if (!hasRoot) return null
      const r = db.prepare("SELECT z FROM root WHERE name = 'all'").get() as { z: Buffer } | undefined; if (!r) return null
      const j = JSON.parse(zlib.inflateSync(r.z).toString('utf8'))
      return Array.isArray(j.haps) && Array.isArray(j.paths) && Array.isArray(j.atoms) && Array.isArray(j.bounds) ? j : null
    } finally { db.close() }
  } catch (e) { console.log('[linlod] root: ' + String(e)); return null }
}

const SF = { COV: 1, INV: 2, SPARSE: 4, DISP: 8, COMMON: 16, COPY: 32, REP: 64 } as const
/** 境界の持続度の順位（降順、同点は x の昇順。画面の makeBlocks の安定な並べ替えと同じ） */
function boundRanks(t: Trav): Map<number, number> {
  const c = (t as any).__brank as Map<number, number> | undefined; if (c) return c
  const o = t.bounds.map((b, i) => ({ x: b.x, p: b.persistence, i })).sort((a, b) => b.p - a.p || a.x - b.x)
  const m = new Map<number, number>(); o.forEach((b, r) => m.set(b.x, r)); (t as any).__brank = m; return m
}
const b64 = (a: ArrayBufferView) => Buffer.from(a.buffer, a.byteOffset, a.byteLength).toString('base64')

/** 段を使えれば応答（travRangeX の要約の形）、使えなければ null */
export function lodRange(t: Trav, x0: number, x1: number, opts: { minAnchors: number; minOverlap: number; dups: boolean; pxw: number; bx: number[] | null; sumMin: number; cdir: number[] | null }, bpOf: (x: number) => number): any | null {
  const LL = openLinLod(t); if (!LL) return null
  const tm: [string, number][] = []; let tl = Date.now(); const lap = (k: string) => { const n = Date.now(); tm.push([k, n - tl]); tl = n }   // 段ごとの時間（遅いときだけログ）
  const ma = Math.min(opts.minAnchors, Math.max(10, Math.floor((x1 - x0 + 1) * 0.1)))   // effFloor
  if (ma !== LL.floor || opts.minOverlap > 0 || opts.dups || !(opts.pxw > 0)) return null
  const pxw = opts.pxw; const b0 = bpOfXAtoms(t, x0), b1 = bpOfXAtoms(t, x1 + 1); const s = Math.max(1e-9, (b1 - b0) / pxw)
  // 列 1 画素に 2^sub〜2^(sub+1) ビン（meta の sub、作るときの --sub。既定 2＝4〜8 ビン）。細かい片（幅 small＝2^sub ビン未満）は必ず 1 画素未満
  let L = Math.floor(Math.log2(s / LL.W0)) - LL.sub; if (!(L >= 0)) return null; L = Math.min(L, LL.nlev - 1)
  const W = LL.W0 * 2 ** L; const nbn = Math.max(1, Math.ceil(LL.B / W))
  const k0 = Math.max(0, Math.min(nbn - 1, Math.floor(b0 / W))), k1 = Math.max(k0, Math.min(nbn - 1, Math.ceil(b1 / W) - 1))
  // 窓の行の数は両端のビンの累積の 2 値（ビンの中身を読む前に、要約にならない窓を返す）
  const LB = L * 2 ** 32
  const ca = LL.q.cnt.get(LB + k0) as [number, number, number, number, number] | undefined, cb = LL.q.cnt.get(LB + k1 + 1) as [number, number, number, number, number] | undefined
  if (!ca || !cb) return null
  const ntrav = cb[0] - ca[1]
  if (ntrav <= opts.sumMin) return null
  const ncopies = cb[3] - ca[4]
  lap('cnt')
  const zs = new Map<number, Buffer>(); for (const [id, z] of LL.q.lod.all(LB + k0, LB + k1) as [number, Buffer | null][]) if (z) zs.set(id - LB, z)
  checkCancel()
  // ---- 詳細の行（その段で幅 ≥ 3 ビン、反復の連なり）: lv ≥ L の段ごとに x0 の範囲を 1 回ずつ ----
  const C = LL.tcols; const ix = (n: string) => C.indexOf(n)
  const I = { id: ix('id'), pid: ix('pid'), hid: ix('hid'), i0: ix('i0'), i1: ix('i1'), x0: ix('x0'), x1: ix('x1'), dir: ix('dir'), copy: ix('copy'), nanch: ix('nanch'), bp: ix('bp'), bp0: ix('bp0'), fill: ix('fill'),
    rep: ix('rep'), trim0: ix('trim0'), trim1: ix('trim1'), cs: ix('cs'), ce: ix('ce'), fs: ix('fs'), fe: ix('fe'), cs0: ix('cs0'), ceL: ix('ceL') }
  const nc = C.length
  let rows: TravRow[] = []; const rkOf = new Map<any, number>(); const keepSet = new Set<any>()
  for (let lv = L; lv <= LL.nlev; lv++) {
    const mw = LL.maxw[String(lv)] ?? 0
    for (const r of LL.q.det.all(lv, x0 - mw, x1, x0) as any[][]) {
      const p = t.paths[r[I.pid]]; const rep = r[I.rep]
      const o: any = { id: r[I.id], pid: r[I.pid], hid: r[I.hid], i0: r[I.i0], i1: r[I.i1], x0: r[I.x0], x1: r[I.x1], dir: r[I.dir], copy: r[I.copy], nanch: r[I.nanch], bp: r[I.bp], bp0: r[I.bp0], fill: r[I.fill],
        rep: rep < 0 ? undefined : rep === 1, pn: p ? p.path : '', cs: r[I.cs], ce: r[I.ce], fs: !!r[I.fs], fe: !!r[I.fe], cs0: !!r[I.cs0], ce1: false, ceL: !!r[I.ceL] }
      if (r[I.trim0] >= 0) o.trim = [r[I.trim0], r[I.trim1]]
      if (r[nc]) { o.dx = r[nc]; if (r[nc + 1] != null) o.dxi = [r[nc + 1], r[nc + 2]] }
      rows.push(o as TravRow); rkOf.set(o, r[nc + 3]); if (lv === LL.nlev) keepSet.add(o)
    }
  }
  rows.sort((a, b) => a.hid - b.hid || a.pid - b.pid || a.i0 - b.i0)
  lap('det'); checkCancel()
  const copies: CopyRow[] = []; const CC = LL.ccols
  for (let lv = L; lv <= LL.nlev; lv++) { const mw = LL.maxwc[String(lv)] ?? 0; for (const v of LL.q.detc.all(lv, x0 - mw, x1, x0) as any[][]) { const o: any = {}; for (let k = 0; k < CC.length; k++) o[CC[k]] = v[k]; copies.push(o as CopyRow) } }
  copies.sort((a, b) => a.hid - b.hid || a.pid - b.pid || a.id - b.id)
  const RC = LL.rcols; const ri = (n: string) => RC.indexOf(n); const R_ = { id: ri('id'), pid: ri('pid'), hid: ri('hid'), i0: ri('i0'), i1: ri('i1'), bp: ri('bp'), x0: ri('x0'), x1: ri('x1') }
  const reps: any[] = []
  for (let lv = L; lv <= LL.nlev; lv++) { const mw = LL.maxwr[String(lv)] ?? 0; for (const v of LL.q.detr.all(lv, x0 - mw, x1, x0) as any[][]) reps.push({ id: v[R_.id], pid: v[R_.pid], hid: v[R_.hid], i0: v[R_.i0], i1: v[R_.i1], bp: v[R_.bp], x0: v[R_.x0], x1: v[R_.x1] }) }
  lap('detcr')
  // ---- ビンの株ごとのレコード（ビンの順）: 位置だけ持ち、値は使うときに Buffer から読む ----
  //   11-26: 以前は株ごとに窓のビンの密な配列を 23 本作っていた（v2 全体 464 株 × 約 6,000 ビンで 0.3 秒・数百 MB）。空のビンは何も足さないので飛ばしても同じ
  const recs = new Map<number, { k: number[]; z: Buffer[]; o: number[] }>(); const perHap: Record<number, number> = {}
  let nNarrow = 0
  for (let k = k0; k <= k1; k++) {
    const z = zs.get(k); if (!z) continue
    for (let o = 0; o + RS <= z.length; o += RS) {
      const h = z.readUInt16LE(o); let e = recs.get(h); if (!e) { e = { k: [], z: [], o: [] }; recs.set(h, e) }
      e.k.push(k); e.z.push(z); e.o.push(o)
      const ns = z.readUInt16LE(o + 10), nx = z.readUInt16LE(o + 12)
      const add = ns + (k === k0 ? nx : 0); if (add) { perHap[h] = (perHap[h] || 0) + add; nNarrow += add }
    }
  }
  for (const r of rows) perHap[r.hid] = (perHap[r.hid] || 0) + 1
  lap('cells'); checkCancel()
  // ---- 画面で 3 画素未満の詳細の行・コピー・反復は列の要約へ（今の要約と同じ: 詳細は 3 画素以上と反復の連なり）----
  //   段の詳細の行は det ビン以上（画面で 1.5〜3 画素以上）なので、1.5〜3 画素の行を 1 本ずつ返すと、今の要約（列にまとめる）と描き方が違った
  //   （v1 全体で段とその場の要約の違いの大半）。ここでは正確な両端で summarize と同じ規則で列に足す
  const N = Math.max(1, Math.ceil(pxw))
  const pxOfX = (x: number) => (bpOfXAtoms(t, x) - b0) / s
  const trimmedOf = (r: any): [number, number] => { let a = r.x0, b = r.x1; if (r.trim) { const [p, q] = r.trim; const lo = p - a, hi = b - q; if (lo >= hi) b = Math.max(a, p - 1); else a = Math.min(b, q + 1) } return [a, b] }
  type FoldEv = { r: any; pa: number; pb: number; rk: number }
  const fold = new Map<number, FoldEv[]>()
  { const keepRows: TravRow[] = []
    for (const r of rows as any[]) { const [a, b] = trimmedOf(r); const pa = pxOfX(a), pb = pxOfX(b + 1)
      if (keepSet.has(r) || pb - pa >= 3) { keepRows.push(r); continue }
      let L2 = fold.get(r.hid); if (!L2) { L2 = []; fold.set(r.hid, L2) } L2.push({ r, pa, pb, rk: rkOf.get(r) ?? -1 }) }
    rows = keepRows }
  const foldC = new Map<number, { pa: number; pb: number }[]>(), foldR = new Map<number, { pa: number; pb: number }[]>()
  { const kc: CopyRow[] = []; for (const c of copies as any[]) { const pa = pxOfX(c.x0), pb = pxOfX(c.x1 + 1); if (pb - pa >= 3) { kc.push(c); continue } let L2 = foldC.get(c.hid); if (!L2) { L2 = []; foldC.set(c.hid, L2) } L2.push({ pa, pb }) } copies.length = 0; copies.push(...kc) }
  { const kr: any[] = []; for (const c of reps) { const pa = pxOfX(c.x0), pb = pxOfX(c.x1 + 1); if (pb - pa >= 3) { kr.push(c); continue } let L2 = foldR.get(c.hid); if (!L2) { L2 = []; foldR.set(c.hid, L2) } L2.push({ pa, pb }) } reps.length = 0; reps.push(...kr) }
  // ---- ビン → 画面の列 ----
  const H: { hid: number; a: string; f: string; au: string; fu: string; ca: string; ra: string }[] = []
  const q8 = (v: number) => Math.round(255 * v)
  // 詳細の片が掛かる列ごとの、最後に描く詳細の片の塗り順の番号（その前に描いた細い片は片の下＝au・fu。画面の summarize と同じ規則を列で）
  const lastDet = new Map<number, Float64Array>()
  for (const r of rows as any[]) {
    let a = r.x0, b = r.x1; if (r.trim) { const [p, q] = r.trim; const lo = p - a, hi = b - q; if (lo >= hi) b = Math.max(a, p - 1); else a = Math.min(b, q + 1) }
    const pa = (bpOfXAtoms(t, a) - b0) / s, pb = (bpOfXAtoms(t, b + 1) - b0) / s; const c0 = Math.max(0, Math.floor(pa)), c1 = Math.min(N - 1, Math.ceil(pb) - 1); if (c1 < c0) continue
    let L2 = lastDet.get(r.hid); if (!L2) { L2 = new Float64Array(N).fill(-1); lastDet.set(r.hid, L2) }
    const rk = rkOf.get(r) ?? -1; for (let c = c0; c <= c1; c++) if (Math.min(pb, c + 1) - Math.max(pa, c) > 0 && rk > L2[c]) L2[c] = rk
  }
  const sm = LL.small
  const cdirA = opts.cdir
  const span = (pa: number, pb: number, fn: (c: number, ov: number) => void) => { const lo = Math.max(0, Math.floor(pa)), hi = Math.min(N - 1, Math.ceil(pb) - 1); for (let c = lo; c <= hi; c++) { const ov = Math.min(pb, c + 1) - Math.max(pa, c); if (ov > 0) fn(c, Math.min(1, ov)) } }
  const emptyRec = { k: [] as number[], z: [] as Buffer[], o: [] as number[] }
  const hapsOut = [...new Set([...recs.keys(), ...fold.keys(), ...foldC.keys(), ...foldR.keys()])].sort((p, q) => p - q)
  for (const h of hapsOut) { const e = recs.get(h) ?? emptyRec
    // 列にまとめる 3 画素未満の行（summarize の細い行と同じ規則）: 塗りの積・印（塗り順の番号つき）を上下の層ごとに
    const LDh = lastDet.get(h)
    let fOv: Float64Array | null = null, fUn: Float64Array | null = null, fM: Uint8Array | null = null, fMr: Float64Array | null = null, fW: Uint8Array | null = null, fUM: Uint8Array | null = null, fUMr: Float64Array | null = null
    let fCA: Float64Array | null = null, fRA: Float64Array | null = null, fOrb: Uint8Array | null = null
    const evs = fold.get(h)
    if (evs) { fOv = new Float64Array(N).fill(1); fUn = new Float64Array(N).fill(1); fM = new Uint8Array(N); fMr = new Float64Array(N).fill(-1); fW = new Uint8Array(N); fUM = new Uint8Array(N); fUMr = new Float64Array(N).fill(-1)
      for (const ev of evs) { const r = ev.r; const [a, b] = trimmedOf(r); const spn = b - a + 1
        const sp = spn >= 20_000 && r.nanch / Math.max(1, spn) < 0.01; const dom = cdirA && cdirA[r.pid] != null ? cdirA[r.pid] : null
        let fl = sp ? SF.SPARSE : SF.COV; if (dom != null && r.dir !== dom && !sp) fl |= SF.INV; if (r.dx) fl |= r.dx === 2 ? SF.COMMON : SF.DISP
        const w = Math.max(1, ev.pb - ev.pa); const pa = ev.pa
        const put = (c: number, mark: number, rk: number) => { const un = !!LDh && LDh[c] >= 0 && ev.rk < LDh[c]; if (un) { if (rk >= fUMr![c]) { fUM![c] = mark; fUMr![c] = rk } } else if (rk >= fMr![c]) { fM![c] = mark; fMr![c] = rk } }
        span(pa, pa + w, (c, ov) => { const un = !!LDh && LDh[c] >= 0 && ev.rk < LDh[c]; if (un) fUn![c] *= 1 - ov; else fOv![c] *= 1 - ov
          if (ov >= 0.5) put(c, sp ? SF.SPARSE : SF.COV, ev.rk); else if (!un && !fW![c]) fW![c] = sp ? SF.SPARSE : SF.COV })
        if (fl & SF.INV) span(pa, pa + Math.max(1, w - 2) + 2, (c, ov) => { if (ov >= 0.5) put(c, SF.INV, ev.rk + 0.5) })
        else if (fl & (SF.DISP | SF.COMMON)) span(pa, pa + 1, (c, ov) => { if (ov >= 0.5) put(c, (sp ? SF.SPARSE : SF.COV) | (fl & (SF.DISP | SF.COMMON)), ev.rk + 0.5) }) } }
    const fc = foldC.get(h), fr = foldR.get(h)
    if (fc || fr) { fCA = new Float64Array(N).fill(1); fRA = new Float64Array(N).fill(1); fOrb = new Uint8Array(N)
      if (fc) for (const q of fc) span(q.pa, q.pb, (c, ov) => { fCA![c] *= 1 - ov; fOrb![c] |= SF.COPY })
      if (fr) for (const q of fr) span(q.pa, q.pa + Math.max(1, q.pb - q.pa), (c, ov) => { fRA![c] *= 1 - 0.9 * ov; fOrb![c] |= SF.REP }) }
    // 値は以前の Float32Array と同じ丸め（Math.fround）。出力をバイト一致にするため
    const LD = lastDet.get(h); const KK = e.k, ZZ = e.z, OO = e.o, n = KK.length
    const A = new Uint8Array(N), AU = new Uint8Array(N), CA = new Uint8Array(N), RA = new Uint8Array(N), F = new Uint8Array(N), FU = new Uint8Array(N)
    let p1 = 0, p2 = 0   // ja・jm はどちらも列とともに増えるので、レコードの位置を前に進めるだけ
    for (let c = 0; c < N; c++) {
      const cs_ = b0 + c * s, ce_ = cs_ + s
      const ja = Math.max(k0, Math.floor(cs_ / W)), jb = Math.min(k1, Math.ceil(ce_ / W) - 1)
      const jm = Math.max(k0, Math.floor((cs_ - Math.max(s, sm * W) - 3 * s) / W))
      while (p1 < n && KK[p1] < ja) p1++
      while (p2 < n && KK[p2] < jm) p2++
      if ((p1 >= n || KK[p1] > jb) && (p2 >= n || KK[p2] > jb) && !(fOv && (fOv[c] < 1 || fUn![c] < 1 || fM![c] || fUM![c] || fW![c])) && !(fOrb && fOrb[c])) continue   // この列に掛かるレコードも 3 画素未満の行も無い（全部 0）
      const LDc = LD ? LD[c] : -1
      let sa = 0, sau = 0, sca = 0, sra = 0; let fBest = 0, fRank = -1, fuBest = 0, fuRank = -1, orb = 0
      for (let q = p1; q < n && KK[q] <= jb; q++) {
        const k = KK[q], z = ZZ[q], o = OO[q]
        const ov = Math.min(ce_, (k + 1) * W) - Math.max(cs_, k * W); if (ov <= 0) continue
        const r = Math.min(1, ov / s); const own = (k + 0.5) * W >= cs_ && (k + 0.5) * W < ce_   // 印はビンの中央を含む列にだけ（隣の列に滲ませない）
        const fv = z[o + 6]; orb |= fv & (SF.COPY | SF.REP); const fm = fv & ~(SF.COPY | SF.REP)
        const rmx = z.readUInt32LE(o + 42)
        const under = LDc >= 0 && rmx > 0 && rmx - 1 < LDc   // このビンの上の層の細い片（最後のものの塗り順 rmx）はこの列の最後の詳細の片より前 → 片の下
        // ビンは列の中で横に並ぶ片なので覆う割合を足す（重ねる合成は 1 本の行が 2 ビンに跨ると薄くなる）
        const av = Math.fround(z[o + 2] / 255)
        if (under) sau += av * r; else sa += av * r
        sau += Math.fround(z[o + 3] / 255) * r; sca += Math.fround(z[o + 4] / 255) * r; sra += Math.fround(z[o + 5] / 255) * r
        // 印＝最後に描いた細い片（塗り順の番号 rf が大きい方）
        if (own && fm) { const rf = z.readUInt32LE(o + 14)
          if (!under && rf >= fRank) { fBest = fm; fRank = rf }   // 幅 small ビン以上の細い行の印（細かい片の印は下で画素の幅から）
          if (under && rf >= fuRank) { fuBest = fm; fuRank = rf } }
        const fu = z[o + 7]; if (own && fu) { const rfu = z.readUInt32LE(o + 18); if (rfu >= fuRank) { fuBest = fu; fuRank = rfu } }
      }
      let pa = 1 - Math.min(1, sa), pau = 1 - Math.min(1, sau), pca = 1 - Math.min(1, sca), pra = 1 - Math.min(1, sra)
      // 細かい片（幅 small ビン未満）: 画面と同じく 1 画素以上の幅にして、始まりの位置から列に重ねる
      for (let q = p2; q < n && KK[q] <= jb; q++) {
        const k = KK[q], z = ZZ[q], o = OO[q]
        const rmx = z.readUInt32LE(o + 42); const under = LDc >= 0 && rmx > 0 && rmx - 1 < LDc
        const m = z.readUInt16LE(o + 22)
        if (m) { const p = (k + Math.fround(z[o + 24] / 255)) * W; const ov = (Math.min(ce_, p + Math.max(s, Math.fround(z[o + 25] * sm / 255) * W)) - Math.max(cs_, p)) / s; if (ov > 0) { const f = Math.pow(1 - Math.min(1, ov), m); if (under) pau *= f; else pa *= f } }
        const lr = z.readUInt32LE(o + 30)
        if (under) { if (lr && lr - 1 >= fuRank) { const p = (k + Math.fround(z[o + 34] / 255)) * W; const wpx = Math.max(1, Math.fround(z[o + 35] * sm / 255) * W / s); if ((Math.min(ce_, p + wpx * s) - Math.max(cs_, p)) / s >= 0.5) { fuBest = z[o + 9] & (SF.COV | SF.SPARSE | SF.INV); fuRank = lr - 1 } } }
        else {
          // 細かい片の印（そのビンで始まる最後のもの）: 画面と同じく画素で、塗り [p, p+max(1,w)) が列の半分以上（列に印が無ければ少しでも）→ 塗りの印、
          //   逆位は紫の枠 [p, p + max(1, w − 2) + 2) が半分以上、転座・置き違いは左端の 1 画素が半分以上。同じ片の中では枠・破線が塗りの後
          if (lr) { const p = (k + Math.fround(z[o + 34] / 255)) * W; const wpx = Math.max(1, Math.fround(z[o + 35] * sm / 255) * W / s); const r0 = lr - 1; const lf = z[o + 9]
            const ovOf = (wd: number) => (Math.min(ce_, p + wd * s) - Math.max(cs_, p)) / s
            const of = ovOf(wpx)
            if (of > 0 && (of >= 0.5 || fRank < 0) && r0 >= fRank) { fBest = lf & (SF.COV | SF.SPARSE); fRank = r0 }
            if ((lf & SF.INV) && ovOf(Math.max(1, wpx - 2) + 2) >= 0.5 && r0 + 0.5 >= fRank) { fBest = SF.INV; fRank = r0 + 0.5 }
            else if ((lf & (SF.DISP | SF.COMMON)) && ovOf(1) >= 0.5 && r0 + 0.5 >= fRank) { fBest = (fBest & ~SF.INV) | (lf & (SF.DISP | SF.COMMON)); fRank = r0 + 0.5 } }
          // 同じビンの後の片に隠れた細かい逆位の片の枠（画面では 3 画素あるので隣の列に残る）
          const ir = z.readUInt32LE(o + 36)
          if (ir && ir !== lr) { const p = (k + Math.fround(z[o + 40] / 255)) * W; const wpx = Math.max(1, Math.fround(z[o + 41] * sm / 255) * W / s); const r0 = ir - 1
            if ((Math.min(ce_, p + (Math.max(1, wpx - 2) + 2) * s) - Math.max(cs_, p)) / s >= 0.5 && r0 + 0.5 >= fRank) { fBest = SF.INV; fRank = r0 + 0.5 } }
        }
        const mr = z.readUInt16LE(o + 26)
        // 下の層へ移した細かい片（builder が詳細の片より前と決めたもの）: 下の層で列で 1 画素以上にして重ねる・最後の細かい逆位の片の枠
        const mu = z.readUInt16LE(o + 46)
        if (mu) { const p = (k + Math.fround(z[o + 48] / 255)) * W; const ov = (Math.min(ce_, p + Math.max(s, Math.fround(z[o + 49] * sm / 255) * W)) - Math.max(cs_, p)) / s; if (ov > 0) pau *= Math.pow(1 - Math.min(1, ov), mu) }
        const iru = z.readUInt32LE(o + 50)
        if (iru && iru - 1 + 0.5 >= fuRank) { const p = (k + Math.fround(z[o + 54] / 255)) * W; const wpx = Math.max(1, Math.fround(z[o + 55] * sm / 255) * W / s)
          if ((Math.min(ce_, p + (Math.max(1, wpx - 2) + 2) * s) - Math.max(cs_, p)) / s >= 0.5) { fuBest = SF.INV; fuRank = iru - 1 + 0.5 } }
        if (mr) { const p = (k + Math.fround(z[o + 28] / 255)) * W; const ov = (Math.min(ce_, p + Math.max(s, Math.fround(z[o + 29] * sm / 255) * W)) - Math.max(cs_, p)) / s; if (ov > 0) pra *= Math.pow(1 - 0.9 * Math.min(1, ov), mr) } }
      if (fOv) { pa *= fOv[c]; pau *= fUn![c]
        if (fM![c] && fMr![c] >= fRank) { fBest = fM![c]; fRank = fMr![c] }
        if (fUM![c] && fUMr![c] >= fuRank) { fuBest = fUM![c]; fuRank = fUMr![c] }
        if (!fBest && fW![c]) fBest = fW![c] }
      if (fCA) { pca *= fCA[c]; pra *= fRA![c]; orb |= fOrb![c] }
      A[c] = q8(1 - pa); AU[c] = q8(1 - pau); CA[c] = q8(1 - pca); RA[c] = q8(1 - pra); F[c] = fBest | orb; FU[c] = fuBest
    }
    H.push({ hid: h, a: b64(A), f: b64(F), au: b64(AU), fu: b64(FU), ca: b64(CA), ra: b64(RA) })
  }
  lap('cols')
  // ---- 木の並びの株 × ブロックの状態（0 無し・1 順・2 逆・3 両方）----
  //   ブロックの境界（窓の端を除く）がすべて持続度の上位 2^k 個に入る段 k の区間（表 bst）の OR。区間は全行（床 50）の向きから前計算
  let bstate: string | undefined
  const bx = opts.bx
  if (bx && bx.length >= 2 && LL.nbk > 0) {
    const nb = bx.length - 1; const st = new Uint8Array(t.H * nb)
    const rk = boundRanks(t); let maxr = 0, ok = true
    for (let i = 1; i < nb; i++) { const r = rk.get(bx[i]); if (r == null) { ok = false; break } maxr = Math.max(maxr, r) }
    const k = ok ? Math.min(LL.nbk - 1, Math.ceil(Math.log2(maxr + 1))) : LL.nbk - 1
    // 窓に掛かる区間: 始まりが窓の始まり以下の最後の区間から、窓の終わりまで
    const first = LL.q.bstFirst.get(k, bx[0]) as [number] | undefined
    const iv = LL.q.bst.all(k, first ? first[0] : -1, bx[nb] - 1) as [number, Buffer][]
    const blockAt = (x: number) => { let lo = 0, hi = nb - 1; while (lo < hi) { const m = (lo + hi) >> 1; if (bx[m + 1] - 1 < x) lo = m + 1; else hi = m } return lo }
    for (let i = 0; i < iv.length; i++) {
      const a = Math.max(iv[i][0], bx[0]), e = Math.min(i + 1 < iv.length ? iv[i + 1][0] - 1 : bx[nb] - 1, bx[nb] - 1); if (e < a) continue
      const z = iv[i][1]
      for (let bi = blockAt(a); bi < nb && bx[bi] <= e; bi++) for (let h = 0; h < t.H; h++) { const v = (z[h >> 2] >> ((h & 3) * 2)) & 3; if (v) st[h * nb + bi] |= v }
    }
    if (!ok) console.log('[linlod] ブロックの境界が持続度の境界と合わない（区間の段の最も細かいもので近似）')
    bstate = b64(st)
  }
  const ntok = Math.round(cb[2] - ca[2]) + 1000 * ntrav
  lap('bstate'); const tot = tm.reduce((a, b) => a + b[1], 0); if (tot > 300) console.log(`[linlod] ${x0}-${x1} L${L} rows ${rows.length} ${tot}ms ` + tm.map(([k, v]) => `${k}=${v}`).join(' '))
  return { x0, x1, bp0: bpOf(x0), bp1: bpOf(x1 + 1), trav: rows, copies, reps, perHap, dups: [], colsScan: { ntok, max: 0, nrows: ntrav }, ntrav, ncopies,
    sum: { pxw, N, b0, b1, nNarrow, H, bx: bx ?? null }, bstate, lod: { L, W, k0, k1 } }
}
