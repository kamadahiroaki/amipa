// 広い窓の /api/trav/range の要約（11-25、linear-fast）。設計と計測: ggb/functions/linear-perf/NOTES.md
//
// ヒト v2 の全体表示は窓に通過が 42 万行あり、応答が 172 MB、画面の描画が 1 回 3〜4 秒かかった。
// 全体表示では 1 画素が約 10 万座標で、行の 86% は画面で 1 画素に満たない。そこで行を 2 つに分ける:
//   詳細の行 … 画面で 3 画素以上の行（枠・斜線・×k の札が付きうる）、反復の連なり（mergePasses がまとめる rep の行とその直前の行）。
//              これまでどおり 1 行ずつ返し、画面はこれまでの描き方で描く
//   細い行   … 残り。株ごと・画素の列ごとに、塗りの濃さ（同じ色の矩形を重ねたときの合成 1−Π(1−aᵢ)、aᵢ は矩形が列を覆う割合）と
//              印（逆位・位置の定まらない片・転座・全株共通の置き違い・コピー・反復）だけを返す
// 画面は細い行を「列の塗り＋印」で描き、詳細の行を従来どおり重ねる。転座の判定（離れた片、全株共通の置き違い、参照で一続き）は
// 細い行も隣として要るので、ここで全行について画面と同じ規則で計算し、詳細の行に dx（1＝転座、2＝全株共通の置き違い）として付ける。
// 木の並び（ブロックの段）に要る「株 × ブロックの状態」も全行から作って返す（画面がブロックの境界 bx を渡す）。
// 画面の規則（travRender.ts の drawCore・mergePasses・treeOrder・isSparse）を写したもの。片方を直したらもう片方も直す。
import type { Trav, TravRow, CopyRow } from './trav'
import { checkCancel } from './travCancel'

export const SUM_MIN = (() => { const v = Number(process.env.AMIPA_TRAV_SUMMARY_MIN); return Number.isFinite(v) && v >= 0 ? v : 20_000 })()
const BIG_PX = 3                 // 3 画素以上の片は枠を描くので詳細に
const SPARSE_DENS = 0.01, SPARSE_SPAN = 20_000, JFAR = 20_000
export const SF = { COV: 1, INV: 2, SPARSE: 4, DISP: 8, COMMON: 16, COPY: 32, REP: 64 } as const

function atomCumOf(t: Trav): Float64Array {
  const c = (t as any).__atomCum as Float64Array | undefined; if (c) return c
  const a = new Float64Array(t.atoms.length); let s = 0; t.atoms.forEach((x, i) => { a[i] = s; s += x.bp }); (t as any).__atomCum = a; return a
}
/** 画面の bpOfX と同じ（原子の中は座標に比例） */
export function bpOfXAtoms(t: Trav, x: number): number {
  const A = t.atoms; if (!A.length) return x; const C = atomCumOf(t)
  let lo = 0, hi = A.length - 1; while (lo < hi) { const m = (lo + hi) >> 1; if (A[m].x1 < x) lo = m + 1; else hi = m }
  const i = Math.max(0, Math.min(A.length - 1, lo)); const a = A[i]; const f = Math.max(0, Math.min(1, (x - a.x0) / (a.x1 - a.x0 + 1))); return C[i] + f * a.bp
}
const b64 = (a: ArrayBufferView) => Buffer.from(a.buffer, a.byteOffset, a.byteLength).toString('base64')

type R = TravRow & { rep?: boolean; trim?: [number, number]; dx?: number; dxi?: [number, number] }

/** rows: 床で絞った窓の通過（hid, pid, i0 の順。txRows の物）。refTrav: 参照の株の錨 1,000 以上の通過（画面の loadRefTrav と同じ、全ゲノム） */
export function summarize(t: Trav, rowsIn: TravRow[], copies: CopyRow[], reps: any[], x0: number, x1: number, pxw: number, bx: number[] | null, refHid: number, refTrav: TravRow[], cdir: number[] | null): any {
  const rows = rowsIn as R[]
  // 画面が受け取った直後に掛ける trim（反復でない重なり）を、判定のための写しに掛ける（返す行は元のまま。画面が掛ける）
  // 行に番号を振り、trim 後の両端を配列に持つ（Map で引くと全体表示で 8 秒かかった）
  const n = rows.length; const ax0 = new Float64Array(n), ax1 = new Float64Array(n)
  const idx = new Map<R, number>()
  rows.forEach((r, i) => { idx.set(r, i); let a = r.x0, b = r.x1; if (r.trim) { const [p, q] = r.trim; const lo = p - a, hi = b - q; if (lo >= hi) b = Math.max(a, p - 1); else a = Math.min(b, q + 1) } ax0[i] = a; ax1[i] = b })
  const X0 = (r: R) => ax0[idx.get(r)!], X1 = (r: R) => ax1[idx.get(r)!]
  // 区間 [a, b] に掛かる行を引く索引: 長い行（LONG 座標超）は全部、残りは始まりの順に並べて [a − LONG, b] を二分探索
  const LONG = 1_000_000; const longIdx: number[] = []; const shortIdx: number[] = []
  for (let i = 0; i < n; i++) (ax1[i] - ax0[i] > LONG ? longIdx : shortIdx).push(i)
  shortIdx.sort((p, q) => ax0[p] - ax0[q]); const sx0 = Float64Array.from(shortIdx, i => ax0[i])
  const overlapping = (a: number, b: number, fn: (i: number) => void) => {
    for (const i of longIdx) if (ax1[i] >= a && ax0[i] <= b) fn(i)
    let lo = 0, hi = sx0.length; while (lo < hi) { const m = (lo + hi) >> 1; if (sx0[m] < a - LONG) lo = m + 1; else hi = m }
    for (let k = lo; k < sx0.length && sx0[k] <= b; k++) { const i = shortIdx[k]; if (ax1[i] >= a) fn(i) } }
  const isSparse = (r: R) => X1(r) - X0(r) + 1 >= SPARSE_SPAN && r.nanch / Math.max(1, X1(r) - X0(r) + 1) < SPARSE_DENS
  const b0 = bpOfXAtoms(t, x0), b1 = bpOfXAtoms(t, x1 + 1); const sc = pxw / Math.max(1, b1 - b0)
  const pxOf = (x: number) => (bpOfXAtoms(t, x) - b0) * sc
  // ---- 反復の連なり（画面の mergePasses がまとめる）: rep の行とその直前の行（同じパス、i0 の順）は詳細に ----
  const keep = new Set<R>()
  for (let i = 0; i < rows.length; i++) if (rows[i].rep === true) { keep.add(rows[i]); const p = rows[i - 1]; if (p && p.pid === rows[i].pid) keep.add(p) }
  // ---- 転座・全株共通の置き違い（画面の drawCore の前段と同じ規則。全行で） ----
  const byHap = new Map<number, R[]>(); for (const r of rows) { let a = byHap.get(r.hid); if (!a) { a = []; byHap.set(r.hid, a) } a.push(r) }
  const pass = (skip: Set<R>) => {
    const byKey = new Map<string, { rows: R[]; haps: Set<number>; x0: number; x1: number }>(); const found = new Set<R>(); const nbOf = new Map<R, R[]>()
    for (const [h, rs] of byHap) { const byPid = new Map<number, R[]>(); for (const r of rs) { if (r.nanch < 50 || isSparse(r) || skip.has(r)) continue; let a = byPid.get(r.pid); if (!a) { a = []; byPid.set(r.pid, a) } a.push(r) }
      for (const big of byPid.values()) { big.sort((a, b) => a.i0 - b.i0)
        for (let i = 0; i < big.length; i++) { const r = big[i]; const nb = [big[i - 1], big[i + 1]].filter(Boolean) as R[]; if (!nb.length) continue
          if (nb.every(q => X0(r) > X1(q) + JFAR || X1(r) < X0(q) - JFAR)) { found.add(r); nbOf.set(r, nb); const k = Math.floor(X0(r) / 1000) + ':' + Math.floor(X1(r) / 1000); const e = byKey.get(k) || { rows: [], haps: new Set<number>(), x0: X0(r), x1: X1(r) }; e.rows.push(r); e.haps.add(h); byKey.set(k, e) } } } }
    return { byKey, found, nbOf } }
  const dispAll = new Set<R>(), common = new Set<R>(); const commonInfo = new Map<R, [number, number]>()
  const p1 = pass(new Set())
  for (const e of p1.byKey.values()) { if (e.haps.size < 3) continue
    const present = new Set<number>(); overlapping(e.x0, e.x1, i => { if (rows[i].nanch >= 10) present.add(rows[i].hid) })
    if (e.haps.size >= 0.8 * present.size) for (const r of e.rows) { common.add(r); commonInfo.set(r, [e.haps.size, present.size]) } }
  const p2 = common.size ? pass(common) : p1
  for (const r of p2.found) dispAll.add(r); for (const r of common) dispAll.add(r)
  { const refRows: R[] = [...(byHap.get(refHid) || []), ...(refTrav as R[])]
    // 参照の通過（refTrav）は画面でも trim を掛けない。候補は refRows の順で、幅が真に小さいものだけ置き換える（画面と同じ選び方）
    const nr = (byHap.get(refHid) || []).length
    const qa0 = Float64Array.from(refRows, (q, k) => k < nr ? X0(q) : q.x0), qa1 = Float64Array.from(refRows, (q, k) => k < nr ? X1(q) : q.x1)
    const ok = Uint8Array.from(refRows, q => q.nanch >= 10 && q.bp0 != null ? 1 : 0)
    const ord = refRows.map((_, k) => k).filter(k => ok[k]).sort((p, q) => qa0[p] - qa0[q] || p - q); const ox0 = Float64Array.from(ord, k => qa0[k])
    let maxW = 0; for (const k of ord) maxW = Math.max(maxW, qa1[k] - qa0[k])
    const refAtX = (x: number): [number, number] | null => { let bk = -1
      let lo = 0, hi = ox0.length; while (lo < hi) { const m = (lo + hi) >> 1; if (ox0[m] < x - maxW) lo = m + 1; else hi = m }
      for (let j = lo; j < ox0.length && ox0[j] <= x; j++) { const k = ord[j]; if (qa1[k] < x) continue; const w = qa1[k] - qa0[k]; if (bk < 0 || w < qa1[bk] - qa0[bk] || (w === qa1[bk] - qa0[bk] && k < bk)) bk = k }
      if (bk < 0) return null; const best = refRows[bk]; const f = (x - qa0[bk]) / Math.max(1, qa1[bk] - qa0[bk]); return [best.pid, best.dir >= 0 ? best.bp0! + f * best.bp : best.bp0! + (1 - f) * best.bp] }
    for (const r of p2.found) { if (common.has(r)) continue; const ends = [refAtX(X0(r)), refAtX(X1(r))].filter(Boolean) as [number, number][]; if (!ends.length) continue
      const col = (p2.nbOf.get(r) || []).some(q => [refAtX(X0(q)), refAtX(X1(q))].some(e => e && ends.some(f => f[0] === e[0] && Math.abs(f[1] - e[1]) <= 50_000)))
      if (col) { common.add(r); commonInfo.set(r, [-1, -1]) } } }
  // ---- 行を分ける。細い行は列の塗りと印へ ----
  // 列の状態は画面の塗り順（株ごとに行の順＝pid, i0）で作る。細い行は塗りの濃さを重ね（1−Π(1−aᵢ)）、印はその列で最後に描いた細い行のもの。
  //   列ごとに 2 層: 最後に詳細の片が掛かるより前の細い行（下、画面は詳細の片の前に描く）と後の細い行（上、後に描く）
  const N = Math.max(1, Math.ceil(pxw))
  type HC = { a: Float32Array; f: Uint8Array; au: Float32Array; fu: Uint8Array; ca: Float32Array; ra: Float32Array }
  const hapCols = new Map<number, HC>()
  const colsOf = (h: number) => { let c = hapCols.get(h); if (!c) { c = { a: new Float32Array(N).fill(1), f: new Uint8Array(N), au: new Float32Array(N).fill(1), fu: new Uint8Array(N), ca: new Float32Array(N).fill(1), ra: new Float32Array(N).fill(1) }; hapCols.set(h, c) } return c }   // a・ca・ra は Π(1−aᵢ)
  const span = (pa: number, pb: number, fn: (c: number, ov: number) => void) => { const lo = Math.max(0, Math.floor(pa)), hi = Math.min(N - 1, Math.ceil(pb) - 1)
    for (let c = lo; c <= hi; c++) { const ov = Math.min(pb, c + 1) - Math.max(pa, c); if (ov > 0) fn(c, Math.min(1, ov)) } }
  const out: R[] = []; let nNarrow = 0
  let nIt = 0
  for (const r of rows) {
    if ((++nIt & 8191) === 0) checkCancel()
    const pa = pxOf(X0(r)), pb = pxOf(X1(r) + 1)
    if (keep.has(r) || pb - pa >= BIG_PX) {
      if (dispAll.has(r)) { r.dx = common.has(r) ? 2 : 1; if (commonInfo.has(r)) r.dxi = commonInfo.get(r) }
      // 詳細の片が掛かる列: それまでの細い行は片の下（au・fu、画面は詳細の片の前に描く）へ移し、上（a・f）を空にする
      out.push(r); const C = hapCols.get(r.hid); if (C) span(pa, pb, c => { if (C.f[c]) { C.au[c] *= C.a[c]; C.fu[c] = C.f[c]; C.a[c] = 1; C.f[c] = 0 } }); continue }
    nNarrow++
    const sp = isSparse(r); const dom = cdir && cdir[r.pid] != null ? cdir[r.pid] : null
    let fl = sp ? SF.SPARSE : SF.COV   // COV＝位置の定まる片、SPARSE＝位置の定まらない片
    if (dom != null && r.dir !== dom && !sp) fl |= SF.INV
    if (dispAll.has(r)) fl |= common.has(r) ? SF.COMMON : SF.DISP
    // 画面の 1 本の細い片の描き方: 塗り [pa, pa+max(1,w)) → 位置の定まらない片は白く薄め → 逆位は紫の枠（線幅 2 で [pa, pa+max(1,w−2)+2) を覆う）
    //   → 転座・置き違いは左端 pa+0.5 の破線。列の見た目は最後に描いたもの（列の半分以上を覆ったもの）で決める
    const C = colsOf(r.hid); const w = Math.max(1, pb - pa)
    span(pa, pa + w, (c, ov) => { C.a[c] *= 1 - ov; if (ov >= 0.5 || !C.f[c]) C.f[c] = sp ? SF.SPARSE : SF.COV })
    if (fl & SF.INV) span(pa, pa + Math.max(1, w - 2) + 2, (c, ov) => { if (ov >= 0.5) C.f[c] = SF.INV })
    else if (fl & (SF.DISP | SF.COMMON)) span(pa, pa + 1, (c, ov) => { if (ov >= 0.5) C.f[c] = (C.f[c] & ~SF.INV) | (fl & (SF.DISP | SF.COMMON)) })
  }
  // 細いコピー・反復（画面は株の片を描いた後に、コピーは長さどおりの線、反復は 1 画素以上の帯）。3 画素以上は詳細に残す
  const cOut: CopyRow[] = []; for (const c of copies) { const pa = pxOf(c.x0), pb = pxOf(c.x1 + 1); if (pb - pa >= BIG_PX) cOut.push(c); else { const C = colsOf(c.hid); span(pa, pb, (k, ov) => { C.ca[k] *= 1 - ov; C.f[k] |= SF.COPY }) } }
  const rOut: any[] = []; for (const c of reps) { const pa = pxOf(c.x0), pb = pxOf(c.x1 + 1); if (pb - pa >= BIG_PX) rOut.push(c); else { const C = colsOf(c.hid); span(pa, pa + Math.max(1, pb - pa), (k, ov) => { C.ra[k] *= 1 - 0.9 * ov; C.f[k] |= SF.REP })   /* 画面の帯は不透明度 .9 */ } }
  // 列: 濃さ（0〜255）と印。a＝細い行の塗り、ca＝コピーの線、ra＝反復の帯
  const q8 = (v: Float32Array) => { const A = new Uint8Array(N); for (let c = 0; c < N; c++) A[c] = Math.round(255 * (1 - v[c])); return b64(A) }
  const H: { hid: number; a: string; f: string; au: string; fu: string; ca: string; ra: string }[] = []
  for (const [hid, C] of [...hapCols].sort((p, q) => p[0] - q[0])) H.push({ hid, a: q8(C.a), f: b64(C.f), au: q8(C.au), fu: b64(C.fu), ca: q8(C.ca), ra: q8(C.ra) })
  // 木の並び（ブロックの段）の株 × ブロックの状態（0 無し・1 順・2 逆・3 両方）。画面の treeOrder と同じ。bx＝ブロックの始まりの座標（昇順）と最後の終わり＋1
  let bstate: string | undefined
  if (bx && bx.length >= 2) {
    const nb = bx.length - 1; const st = new Uint8Array(t.H * nb)
    const blockAt = (x: number) => { let lo = 0, hi = nb - 1; while (lo < hi) { const m = (lo + hi) >> 1; if (bx[m + 1] - 1 < x) lo = m + 1; else hi = m } return lo }
    const domSum = new Map<number, number>(); if (!cdir) for (const r of rows) domSum.set(r.pid, (domSum.get(r.pid) || 0) + r.dir * r.nanch)
    for (const r of rows) { const dm = cdir && cdir[r.pid] != null ? cdir[r.pid] : (domSum.get(r.pid) || 0); const d = dm >= 0 ? r.dir : -r.dir
      for (let bi = blockAt(X0(r)); bi < nb && bx[bi] <= X1(r); bi++) { const k = r.hid * nb + bi; const nv = d >= 0 ? 1 : 2; st[k] = st[k] === 0 ? nv : (st[k] === nv ? nv : 3) } }
    bstate = b64(st)
  }
  return { rows: out, copies: cOut, reps: rOut, sum: { pxw, N, b0, b1, nNarrow, H, bx: bx ?? null }, bstate }
}
