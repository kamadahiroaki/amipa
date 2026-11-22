// コンティグの道筋（11-22）: 1 本のコンティグ（同じ名前の断片をまとめる）が参照の上をどう進むかを、.trav の通過と参照の株の通過から作る。
//   ・行＝通過（合意座標を切れ目なく通る区間と向き）。参照座標は、参照の株の通過（合意座標 x ↔ 参照 bp の線形）で粗く写し、
//     <db>.refx（参照は 256 bp ごとの点）があれば近くの点で補間して詰める（fly16 A2 chr3R で、distill を直接たどった値と 100 bp 以内）
//   ・続く通過（同じ断片・同じ向き・同じ染色体・参照で 50 kb 未満の飛び）を 1 つの区間にまとめ、まとめた中身は「内訳」に残す
//   ・2 回通る区間＝別の区間と参照座標で 200 bp 以上重なる所。断片の境目（クリップ）は行の間に印
//   ・読むのは、そのコンティグの通過の行（pid の索引）、参照の株の通過（初回に 1 回読んで覚える）、区間の端ごとの .refx の点（数十行）だけ。distill は p_start だけ
import fs from 'fs'
import Database from 'better-sqlite3'
import path from 'path'
import { getDbDir } from './db'
import { distillFor } from './routes/bubbleMsa'
import { openDistill } from './distill'
import { refHidOf, travPathBp, type Trav } from './trav'
import { readTiles, rowTokens } from './xtiles'

type CRFineLike = { c0: number; c1: number }
type RefRow = { id: number; pid: number; x0: number; x1: number; dir: number; bp: number; bp0: number }
type Seg = { k: number; pid: number; frag: number; dir: number; chrom: string; r0: number; r1: number; c0: number; c1: number; x0: number; x1: number; nanch: number; fine: { id: number; pid: number; i0: number; i1: number; r0: number; r1: number; c0: number; c1: number; x0: number; x1: number; dir: number; tdir: number }[] }

/** 軸の株（参照か、ほかの株）の通過の行。株ごとに 1 回読んで覚える */
function refRowsOf(t: Trav, h: number = refHidOf(t)): RefRow[] {
  const CC: Map<number, RefRow[]> = (t as any).__axRows || ((t as any).__axRows = new Map()); const c = CC.get(h); if (c) return c
  // 参照の株のパスごとに pid の索引で引く（hid には索引が無く、全ゲノムでは表を丸ごと読んで 7 秒かかった）
  const st = t.db.prepare('SELECT id, pid, x0, x1, dir, bp, bp0 FROM trav WHERE pid = ? AND nanch >= 10'); const rows: RefRow[] = []
  for (const pid of (t as any).hapPaths?.[h] ?? t.paths.filter(p => p.hid === h).map(p => p.pid)) for (const r of st.all(pid) as RefRow[]) rows.push(r)
  rows.sort((a, b) => a.x0 - b.x0)
  // 前からの x1 の最大（x を含みうる行を後ろから探すとき、これが x 未満になったら打ち切る。長い行の後ろに短い行が何百と続いても取りこぼさない）
  let mx = -Infinity; for (const r of rows) { mx = Math.max(mx, r.x1); (r as any).mx = mx }
  CC.set(h, rows); while (CC.size > 6) CC.delete(CC.keys().next().value as number); return rows
}
function refxDb(t: Trav): { st: any; one: any; all: any; first: any; last: any; firstN: any; lastN: any } | null {
  const c = (t as any).__crRefx; if (c !== undefined) return c
  let r: { st: any; one: any; all: any; first: any; last: any; firstN: any; lastN: any } | null = null
  try {
    const base = path.join(getDbDir(), path.basename(t.dbFile)); const cands = [base + '.refx']; try { cands.push(fs.realpathSync(base) + '.refx') } catch { /* */ }
    const f = cands.find(p => { try { return fs.existsSync(p) } catch { return false } })
    if (f) { const d = new Database(f, { readonly: true, fileMustExist: true }); r = { st: d.prepare('SELECT bp, x FROM refx WHERE pid = ? AND bp BETWEEN ? AND ? ORDER BY bp'), one: d.prepare('SELECT bp, x FROM refx WHERE pid = ? AND bp >= ? ORDER BY bp LIMIT 1'), all: d.prepare('SELECT bp, x FROM refx WHERE pid = ? ORDER BY bp'),
      first: d.prepare('SELECT bp, x, ti FROM refx WHERE pid = ? AND ti BETWEEN ? AND ? ORDER BY ti LIMIT 1'), last: d.prepare('SELECT bp, x, ti FROM refx WHERE pid = ? AND ti BETWEEN ? AND ? ORDER BY ti DESC LIMIT 1'),
      firstN: d.prepare('SELECT bp, x, ti FROM refx WHERE pid = ? AND ti BETWEEN ? AND ? ORDER BY ti LIMIT 8'), lastN: d.prepare('SELECT bp, x, ti FROM refx WHERE pid = ? AND ti BETWEEN ? AND ? ORDER BY ti DESC LIMIT 8') } }
  } catch { r = null }
  ;(t as any).__crRefx = r; return r
}
// 参照のパス 1 本の .refx の点（256 bp ごと）を丸ごと順に読んで覚える（主キー (pid, bp) の順＝ファイル上で連続なので 1 回の順読み。
//   ヒト chr1 で約 100 万点・12 MB）。x の順の並びも作り、x → bp を 2 分探索で引く。通過の中で x が bp に単調でない所（合意の順と参照の順が違う所）でも引ける
type RefPts = { bp: Int32Array; x: Int32Array; byX: Int32Array }
function refPtsOf(t: Trav, pid: number): RefPts | null {
  const C: Map<number, RefPts> = (t as any).__crPts || ((t as any).__crPts = new Map())
  const c = C.get(pid); if (c) { C.delete(pid); C.set(pid, c); return c }
  const X = refxDb(t); if (!X) return null
  const rows = X.all.raw(true).all(pid) as [number, number][]; const n = rows.length   // 行を配列で（物にすると 60 万行で数秒）
  const bp = new Int32Array(n), x = new Int32Array(n); for (let i = 0; i < n; i++) { bp[i] = rows[i][0]; x[i] = rows[i][1] }
  const byX = Int32Array.from({ length: n }, (_, i) => i).sort((a, b) => x[a] - x[b] || a - b)
  const r = { bp, x, byX }; C.set(pid, r); while (C.size > 32) C.delete(C.keys().next().value as number)   // パス 32 本まで（参照の染色体・株のコンティグ）
  return r
}
/** 合意座標 x → 参照（染色体名・bp）。参照の株が x を通らなければ null。hint＝近くの参照 bp（同じ x を参照が 2 回通るときは近い方） */
function refAt(t: Trav, x: number, hint?: number, hid?: number): { chrom: string; bp: number; pid: number } | null {
  const R = refRowsOf(t, hid); let lo = 0, hi = R.length - 1
  while (lo <= hi) { const m = (lo + hi) >> 1; if (R[m].x0 <= x) lo = m + 1; else hi = m - 1 }
  const cand: RefRow[] = []; for (let i = Math.min(hi, R.length - 1); i >= 0 && (R[i] as any).mx >= x; i--) { const r = R[i]; if (r.x0 <= x && r.x1 >= x) cand.push(r) }
  if (!cand.length) return null
  let best: { pid: number; bp: number; d: number } | null = null
  for (const r of cand) {
    let bp = r.dir >= 0 ? r.bp0 + (x - r.x0) / Math.max(1, r.x1 - r.x0) * r.bp : r.bp0 + (1 - (x - r.x0) / Math.max(1, r.x1 - r.x0)) * r.bp
    const P = refPtsOf(t, r.pid)
    if (P && P.x.length) {   // x に最も近い点（その通過の bp の範囲の中）を探し、bp の順で隣の点との間を補間
      const A = P.byX; let l = 0, h = A.length; while (l < h) { const m = (l + h) >> 1; if (P.x[A[m]] < x) l = m + 1; else h = m }
      let pick = -1, pd = Infinity
      for (let k = Math.max(0, l - 64); k < Math.min(A.length, l + 64); k++) { const i = A[k]; const b = P.bp[i]; if (b < r.bp0 - 512 || b > r.bp0 + r.bp + 512) continue
        const d = Math.abs(P.x[i] - x) * 1e6 + (hint != null ? Math.abs(b - hint) : 0); if (d < pd) { pd = d; pick = i } }
      if (pick >= 0) { bp = P.bp[pick]
        for (const j of [pick - 1, pick + 1]) { if (j < 0 || j >= P.x.length) continue; const xa = P.x[pick], xb = P.x[j]; if ((xa - x) * (xb - x) <= 0 && xa !== xb && Math.abs(P.bp[j] - P.bp[pick]) <= 4096) { bp = P.bp[pick] + (x - xa) / (xb - xa) * (P.bp[j] - P.bp[pick]); break } } }
    }
    const d = hint != null ? Math.abs(bp - hint) : -r.bp
    if (!best || d < best.d) best = { pid: r.pid, bp, d }
  }
  const pth = t.paths[best!.pid]?.path || ''; const chrom = pth.includes('#') ? pth.slice(pth.lastIndexOf('#') + 1) : pth
  return { chrom, bp: Math.round(best!.bp), pid: best!.pid }
}

// ---- 比較相手（軸）（11-23）: 参照（既定）・合意座標・ほかの株。軸の座標は「軸の株のパスの位置」（合意座標なら x そのもの） ----
export type Axis = { kind: 'ref' | 'hap' | 'cons'; hid: number; label: string }
export function axisOf(t: Trav, spec?: string): Axis | { error: string } {
  const rh = refHidOf(t)
  if (!spec || spec === 'ref') return { kind: 'ref', hid: rh, label: t.haps[rh] || '参照' }
  if (spec === 'cons') return { kind: 'cons', hid: -1, label: '合意座標' }
  const name = spec.startsWith('hap:') ? spec.slice(4) : spec
  let hid = t.haps.indexOf(name); if (hid < 0) hid = t.haps.findIndex(h => h.split('#')[0] === name || h === name + '#0')
  if (hid < 0) return { error: `株 ${name} は無い` }
  return { kind: hid === rh ? 'ref' : 'hap', hid, label: t.haps[hid] }
}
type AxPos = { chrom: string; bp: number; pid: number }
function axisAt(t: Trav, A: Axis, x: number, hint?: number): AxPos | null { return A.kind === 'cons' ? { chrom: '合意座標', bp: x, pid: -1 } : refAt(t, x, hint, A.hid) }
const pathTail = (p: string) => p.includes('#') ? p.slice(p.lastIndexOf('#') + 1) : p
/** 通過の行の最初（または最後）の錨: コンティグ上の位置と合意座標は .refx の点（各通過の最初と最後の錨は必ず点になる）、軸の位置は同じノード（錨＝株の中で 1 回だけ）を
 *  軸の株の行のトークンから .xtiles で探し、そのトークンのパス上の位置を travPathBp で出す（どちらも bp の精度）。取れなければ null（呼び手は .refx の補間に戻る） */
/** 錨 1 つ（合意座標 xx・ノード d）を軸の株の行の中で探し、そのトークンのパス上の位置（bp の精度）。軸の株がそのノードを通らなければ null */
// 1 要求で bp の精度に詰める作業の上限（11-23）: 軸の株の行を探す回数。超えたら残りの端は .refx の補間（全ゲノムの大きなコンティグで、内側へ探し続けて 30 秒かかった）
export const exDbg: Record<string, number> = {}; const dbg = (k: string) => { exDbg[k] = (exDbg[k] || 0) + 1 }
let exactSkipped = false   // 上限（回数・時間）で探すのをやめた（＝対応が無いとは言えない）
let exactBudget = Infinity, exactDeadline = Infinity   // 時間の上限は最後の防波堤（冷えた Lustre で 1 回の travPathBp が 1 秒かかることがある）
function axisExactAt(t: Trav, A: Axis, xx: number, d: number): AxPos | null {
  if (A.kind === 'cons') return { chrom: '合意座標', bp: xx, pid: -1 }
  if (exactBudget <= 0 || Date.now() > exactDeadline) { exactSkipped = true; return null } exactBudget--
  const xt = t.xt; if (!xt) return null; const R = refRowsOf(t, A.hid)
    const tt = xx >> xt.S; const tls = readTiles(xt, tt, tt)
    let lo = 0, hi = R.length - 1; while (lo <= hi) { const m = (lo + hi) >> 1; if (R[m].x0 <= xx) lo = m + 1; else hi = m - 1 }
    for (let i = Math.min(hi, R.length - 1); i >= 0 && (R[i] as any).mx >= xx; i--) { const r = R[i]; if (r.x0 > xx || r.x1 < xx) continue
      const U = rowTokens(xt, tls, tt, r.id); for (let k = 0; k < U.n; k++) { if (U.d[k] !== d) continue
        dbg('node'); let b = travPathBp(t, [[r.pid, U.ti[k]]], xx, xx)
        if (!('error' in b) && b[0] && !b[0].exact && exactBudget > 0) { exactBudget -= 4; const W = 8 << xt.S; b = travPathBp(t, [[r.pid, U.ti[k]]], xx - W, xx + W) }
        if (!('error' in b) && b[0] && b[0].exact) { dbg('ok'); return { chrom: pathTail(t.paths[r.pid]?.path || ''), bp: b[0].bp, pid: r.pid } }
        dbg('notexact'); break } }
    dbg('try'); return null
  }

function exactEnd(t: Trav, A: Axis, row: { id: number; pid: number; i0: number; i1: number }, which: 'first' | 'last'): { c: number; x: number; ax: AxPos | null } | null {
  const X = refxDb(t); if (!X) return null
  if (A.kind !== 'cons' && (exactBudget <= 0 || Date.now() > exactDeadline)) { exactSkipped = true; return null }
  const pt0 = (which === 'first' ? X.first : X.last).get(row.pid, row.i0, row.i1) as { bp: number; x: number; ti: number } | undefined; if (!pt0) return null
  if (A.kind === 'cons') return { c: pt0.bp, x: pt0.x, ax: { chrom: '合意座標', bp: pt0.x, pid: -1 } }
  const xt = t.xt; if (!xt) return { c: pt0.bp, x: pt0.x, ax: null }
  const R = refRowsOf(t, A.hid)
  const onAxis = (xx: number, d: number) => axisExactAt(t, A, xx, d)
  // 端の錨から内側へ: まず端の点のタイルの中の錨（近い順に 60 個）、だめなら .refx のその行の点（内側へ 40 個まで。参照 256 bp・ほかの株 16 kb ごと）のまわりで同じことをする。
  //   端の錨が軸の株に無いノード（その株だけの配列で終わる）ときに、軸の株も通る最初の錨を bp の精度で取る（その錨のコンティグ上の位置も返す）
  const pts = (which === 'first' ? X.firstN : X.lastN).all(row.pid, row.i0, row.i1) as { bp: number; x: number; ti: number }[]
  const stopAt = exactBudget - 120   // 端 1 つあたりの上限（軸の株の行を探す回数）
  for (const pt of pts) {
    if (exactBudget <= stopAt || Date.now() > exactDeadline) { if (exactBudget <= 0 || Date.now() > exactDeadline) exactSkipped = true; break }
    if (exactBudget <= 0) break; exactBudget -= 3
    const tile = pt.x >> xt.S; const tl = readTiles(xt, Math.max(0, tile - 1), tile + 1); const T = rowTokens(xt, tl, Math.max(0, tile - 1), row.id)
    const cand: number[] = []; for (let i = 0; i < T.n; i++) if (T.anchor[i] && (which === 'first' ? T.ti[i] >= pt.ti : T.ti[i] <= pt.ti)) cand.push(i)
    cand.sort((a, b) => Math.abs(T.ti[a] - pt.ti) - Math.abs(T.ti[b] - pt.ti))
    for (const ci of cand.slice(0, 48)) {
      if (exactBudget <= 0 || exactBudget <= stopAt) break
      const ax = onAxis(T.x[ci], T.d[ci]); if (!ax) continue
      let c = pt.bp; if (T.ti[ci] !== pt.ti) { const cb = travPathBp(t, [[row.pid, T.ti[ci]]], T.x[ci], T.x[ci]); if (!('error' in cb) && cb[0] && cb[0].bp >= 0) c = cb[0].bp }
      return { c, x: T.x[ci], ax }
    }
  }
  dbg('endfail'); return { c: pt0.bp, x: pt0.x, ax: null }
}

// 除外コンティグの通過 <db>.excl（prep trav_excl.py）。無い・.trav と合わない（作った時の大きさが違う）ときは null
function exclDb(t: Trav): { q: any } | null {
  const c = (t as any).__excl; if (c !== undefined) return c
  let r: { q: any } | null = null
  try {
    const base = path.join(getDbDir(), path.basename(t.dbFile)); const cands = [base + '.excl']; try { cands.push(fs.realpathSync(base) + '.excl') } catch { /* */ }
    const f = cands.find(p => { try { return fs.existsSync(p) } catch { return false } })
    if (f) { const d = new Database(f, { readonly: true, fileMustExist: true }); const m = Object.fromEntries((d.prepare('SELECT key, value FROM meta').all() as { key: string; value: string }[]).map(o => [o.key, o.value]))
      if (Number(m.trav_size) === fs.statSync(t.file).size) r = { q: d.prepare('SELECT pid, x0, x1, dir, c0, c1, nanch FROM excl WHERE hid = ? AND x0 <= ? AND x1 >= ?') }
      else console.warn(`[excl] ${f} は今の .trav と合わない（作り直す）`) }
  } catch (e) { console.warn('[excl]', e); r = null }
  ;(t as any).__excl = r; return r
}

export function travContigRoute(t: Trav, pathName: string, opt: { axis?: string; wx0?: number; wx1?: number } = {}, maxRows = 5000): any {
  for (const k in exDbg) delete exDbg[k]
  const T0 = Date.now(); const lap: Record<string, number> = {}; let tl = T0; const mark = (k: string) => { const n = Date.now(); lap[k] = n - tl; tl = n }
  const pids = t.paths.filter(p => p.path === pathName).map(p => p.pid)
  if (!pids.length) return { error: `コンティグ ${pathName} は無い` }
  if (pids.some(p => t.paths[p].excluded)) return { error: '冗長なコンティグ（同じ株の別のコンティグに含まれる）なので道筋は作っていない' }
  const A = axisOf(t, opt.axis); if ('error' in A) return A
  const win = opt.wx0 != null && opt.wx1 != null ? [opt.wx0, opt.wx1] : null   // 株単位の表示: 窓に掛かる通過だけ
  // 断片の開始位置（distill の p_start。無ければ 0）
  let pst: Float64Array | null = null; let D: any = null
  try { const dir = distillFor(path.join(getDbDir(), path.basename(t.dbFile))); if (dir) { D = openDistill(dir); pst = D.pStart() } } catch { /* */ }
  // distill のパス番号: .trav の pid は distill の p_names の順（同じ名前の断片が複数あるので名前では引かない）
  const startOf = (pid: number) => { if (!pst || !D) return 0; const pi = D.names[pid] === t.paths[pid].path ? pid : D.pidx.get(t.paths[pid].path); return pi == null ? 0 : (pst[pi] ?? 0) }
  mark('pstart')
  if (A.kind !== 'cons') refRowsOf(t, A.hid); mark('refRows'); exactBudget = 5000; exactDeadline = Date.now() + 4000
  let nExact = 0, nEnds = 0, unmapped = 0, nConflict = 0
  const q = t.db.prepare('SELECT id, pid, i0, i1, x0, x1, dir, nanch, bp, bp0, fill FROM trav WHERE pid = ? ORDER BY i0')
  type Row = { id: number; pid: number; i0: number; i1: number; x0: number; x1: number; dir: number; nanch: number; bp: number; bp0: number; fill: number }
  const frags = pids.map(pid => ({ pid, s: startOf(pid), bp: t.paths[pid].bp })).sort((a, b) => a.s - b.s)
  const rows: (Row & { c0: number; c1: number; frag: number; ra: { chrom: string; bp: number } | null; rb: { chrom: string; bp: number } | null })[] = []
  let prevRef: number | undefined
  frags.forEach((fr, fi) => {
    for (const r of q.all(fr.pid) as Row[]) {
      if (rows.length >= maxRows) break
      if (r.nanch < 10) continue
      if (win && (r.x1 < win[0] || r.x0 > win[1])) continue
      const c0 = fr.s + (r.bp0 ?? 0), c1 = c0 + r.bp
      // 道の向きに沿った端: 順向きなら x0 が始まり、逆向きなら x1 が始まり
      // 端の x を参照が通らない（参照に無い配列で終わる）ときは、通過の内側へ 1/32 ずつ寄せて最初に参照が通る所
      const refIn = (xe: number, xo: number, hint?: number) => { for (let k = 0; k <= 32; k++) { const v = axisAt(t, A, Math.round(xe + (xo - xe) * k / 32), hint); if (v) return v } return null }
      const xs = r.dir >= 0 ? r.x0 : r.x1, xe = r.dir >= 0 ? r.x1 : r.x0
      // 11-23: 端は bp の精度で（exactEnd）。取れない端だけ .refx の補間（参照 256 bp・ほかの株 16 kb ごとの点）
      // 参照・合意座標は .refx が細かい（256 bp・x そのもの）ので、ここでは補間のまま。区間の端だけ後で bp の精度に詰める。ほかの株（16 kb ごと）は通過ごとに詰める
      exactSkipped = false
      const ea = A.kind === 'hap' ? exactEnd(t, A, r, 'first') : null, eb = A.kind === 'hap' ? exactEnd(t, A, r, 'last') : null; if (A.kind === 'hap') { nEnds += 2; if (ea?.ax) nExact++; if (eb?.ax) nExact++ }
      const ra = ea?.ax ?? refIn(xs, xe, prevRef), rb = eb?.ax ?? refIn(xe, xs, ra ? ra.bp + (r.dir >= 0 ? 1 : -1) * r.bp : undefined); if (rb) prevRef = rb.bp
      // ほかの株が軸のとき（.refx は 16 kb ごとで粗い）: 両端とも軸の株に対応する錨が無い通過は出さない。片端だけ補間のときも、もう一方の端から通過の長さ以上離れたら出さない
      if (A.kind === 'hap' && !exactSkipped && (!ea?.ax && !eb?.ax || (ra && rb && (!ea?.ax || !eb?.ax) && (ra.chrom !== rb.chrom || Math.abs(rb.bp - ra.bp) > r.bp * 1.5 + 50_000)))) { unmapped++; continue }
      rows.push({ ...r, c0, c1, frag: fi, ra, rb })
    }
  })
  rows.sort((a, b) => a.c0 - b.c0); mark('rows+ref'); exactBudget = Infinity; exactDeadline = Infinity
  // 11-23: 端の 2 つが通過の長さと釣り合わない行（分節重複が合意座標で 1 つにまとまり、同じ x を参照が 2 か所で通る所）は、もう一方の端に合わせた
  //   組み直しを 2 通り作り、前後の行との続き具合で選ぶ（8p23.1 で、7.4 Mb の写しを通る行の始まりが 12.1 Mb の写しに写って縦に跳んでいた）
  if (A.kind !== 'cons') for (let i = 0; i < rows.length; i++) {
    const r = rows[i]; if (!r.ra || !r.rb || r.ra.chrom !== r.rb.chrom) continue
    const span = Math.abs(r.rb.bp - r.ra.bp), lim = r.bp * 1.5 + 20_000; if (span <= lim) continue
    dbg('fixTry')
    const xs = r.dir >= 0 ? r.x0 : r.x1, xe = r.dir >= 0 ? r.x1 : r.x0; const sg = (r.rb.bp >= r.ra.bp ? 1 : -1)
    const refIn2 = (a: number, b: number, hint: number) => { for (let k = 0; k <= 32; k++) { const v = axisAt(t, A, Math.round(a + (b - a) * k / 32), hint); if (v) return v } return null }
    const optA = { ra: r.ra, rb: refIn2(xe, xs, r.ra.bp + sg * r.bp) }, optB = { ra: refIn2(xs, xe, r.rb.bp - sg * r.bp), rb: r.rb }
    const prev = i > 0 ? rows[i - 1].rb : null, next = i + 1 < rows.length ? rows[i + 1].ra : null
    const score = (o: { ra: { chrom: string; bp: number } | null; rb: { chrom: string; bp: number } | null }) => { if (!o.ra || !o.rb || o.ra.chrom !== o.rb.chrom || Math.abs(o.rb.bp - o.ra.bp) > lim) return Infinity
      // 前後の行との差を、コンティグ上の隙間で割り引く（隙間の大きい側の続き具合は当てにならない）
      const gp = i > 0 ? 1 + Math.max(0, r.c0 - rows[i - 1].c1) / 10_000 : 1, gn = i + 1 < rows.length ? 1 + Math.max(0, rows[i + 1].c0 - r.c1) / 10_000 : 1
      return (prev && prev.chrom === o.ra.chrom ? Math.abs(o.ra.bp - prev.bp) / gp : 1e9) + (next && next.chrom === o.rb.chrom ? Math.abs(next.bp - o.rb.bp) / gn : 1e9) }
    const sa = score(optA), sb = score(optB); if (sa === Infinity && sb === Infinity) { dbg('fixNone'); continue }
    const o = sa <= sb ? optA : optB; r.ra = o.ra; r.rb = o.rb
  }
  // 区間にまとめる（同じ断片・同じ向き・同じ染色体・参照で 50 kb 未満の飛びで、進む向きに続く）
  const JUMP = 50_000; const segs: Seg[] = []
  for (const r of rows) {
    if (!r.ra || !r.rb || r.ra.chrom !== r.rb.chrom) continue
    const rdir = r.rb.bp >= r.ra.bp ? 1 : -1
    const fine = { id: r.id, pid: r.pid, i0: r.i0, i1: r.i1, r0: r.ra.bp, r1: r.rb.bp, c0: r.c0, c1: r.c1, x0: r.x0, x1: r.x1, dir: rdir, tdir: r.dir >= 0 ? 1 : -1 }
    const s = segs[segs.length - 1]
    if (s && s.frag === r.frag && s.dir === rdir && s.chrom === r.ra.chrom && Math.abs(r.ra.bp - s.r1) < JUMP && (r.ra.bp - s.r1) * rdir > -JUMP / 10) {
      s.r1 = r.rb.bp; s.c1 = r.c1; s.x0 = Math.min(s.x0, r.x0); s.x1 = Math.max(s.x1, r.x1); s.nanch += r.nanch; s.fine.push(fine); continue }
    segs.push({ k: segs.length + 1, pid: r.pid, frag: r.frag, dir: rdir, chrom: r.ra.chrom, r0: r.ra.bp, r1: r.rb.bp, c0: r.c0, c1: r.c1, x0: r.x0, x1: r.x1, nanch: r.nanch, fine: [fine] })
  }
  // 区間の端（最初の通過の始まり・最後の通過の終わり）を bp の精度に（参照・合意座標のとき。ほかの株は通過ごとに済み）
  if (A.kind !== 'hap') { exactBudget = 6000; exactDeadline = Date.now() + 2500
    for (const sg of segs) { const f0 = sg.fine[0], f1 = sg.fine[sg.fine.length - 1]
      const ea = exactEnd(t, A, f0, 'first'), eb = exactEnd(t, A, f1, 'last'); nEnds += 2
      // 11-23: 補間の値から通過の長さ以上離れた答えは採らない。分節重複が合意座標で 1 つにまとまった所では、同じノードを参照が別の写しの位置で通り、
      //   その位置へ跳んでいた（8p23.1 の #4 の縦の跳び。端のノードは 12.1 Mb の写しで、コンティグは 7.4 Mb の写しを通っていた）
      const tol = (f: CRFineLike) => Math.max(2 * Math.abs(f.c1 - f.c0), 50_000)
      if (ea?.ax && ea.ax.chrom === sg.chrom) { if (Math.abs(ea.ax.bp - f0.r0) <= tol(f0)) { f0.r0 = sg.r0 = ea.ax.bp; nExact++ } else nConflict++ }
      if (eb?.ax && eb.ax.chrom === sg.chrom) { if (Math.abs(eb.ax.bp - f1.r1) <= tol(f1)) { f1.r1 = sg.r1 = eb.ax.bp; nExact++ } else nConflict++ } }
    exactBudget = Infinity; exactDeadline = Infinity }
  mark('exact')
  // 2 回通る区間（参照座標で 200 bp 以上重なる区間の組）
  const dups: { a: number; b: number; chrom: string; r0: number; r1: number }[] = []
  for (let i = 0; i < segs.length; i++) for (let j = i + 1; j < segs.length; j++) {
    const A = segs[i], B = segs[j]; if (A.chrom !== B.chrom) continue
    const lo = Math.max(Math.min(A.r0, A.r1), Math.min(B.r0, B.r1)), hi = Math.min(Math.max(A.r0, A.r1), Math.max(B.r0, B.r1))
    if (hi - lo >= 200) dups.push({ a: A.k, b: B.k, chrom: A.chrom, r0: lo, r1: hi })
  }
  // 同じ株の除外コンティグ（冗長として行に出さないもの）の通過のうち、この道筋の区間と合意座標で重なるもの（<db>.excl。無い DB は null）
  let excl: any[] | null = null
  { const E = exclDb(t); if (E) { excl = []; const hid = t.paths[pids[0]].hid; const seen = new Set<string>()
      for (const sg of segs) for (const f of sg.fine) for (const e of E.q.all(hid, f.x1, f.x0) as { pid: number; x0: number; x1: number; dir: number; c0: number; c1: number; nanch: number }[]) {
        const key = `${e.pid}:${e.x0}:${e.x1}`; if (seen.has(key) || excl.length >= 200) continue; seen.add(key)
        const xs = e.dir >= 0 ? e.x0 : e.x1, xe = e.dir >= 0 ? e.x1 : e.x0
        const ra = axisAt(t, A, xs) ?? axisAt(t, A, Math.round((xs + xe) / 2)), rb = axisAt(t, A, xe, ra?.bp) ?? ra
        if (!ra || !rb) continue
        excl.push({ path: t.paths[e.pid]?.path || '', x0: e.x0, x1: e.x1, chrom: ra.chrom, r0: ra.bp, r1: rb.bp, c0: e.c0, c1: e.c1, nanch: e.nanch, dir: rb.bp >= ra.bp ? 1 : -1 }) } } }
  mark('excl')
  // 断片の境目（クリップ）: 隣り合う断片の間のコンティグ上の隙間
  const clips = frags.slice(1).map((fr, i) => ({ after: i, c0: frags[i].s + frags[i].bp, c1: fr.s }))
  const refHap = t.haps[refHidOf(t)] || ''
  return { path: pathName, hap: t.haps[t.paths[pids[0]].hid] || '', axis: A, exactEnds: [nExact, nEnds], unmapped, conflicts: nConflict, refHap, ctgLen: frags.length ? frags[frags.length - 1].s + frags[frags.length - 1].bp : 0,
    frags: frags.map(f => ({ pid: f.pid, c0: f.s, c1: f.s + f.bp })), refHid: refHidOf(t), segs, dups, clips, excl, nrows: rows.length, truncated: rows.length >= maxRows, refx: !!refxDb(t), ms: Date.now() - T0, lap, dbg: { ...exDbg } }
}

/** 区間 k の内訳を細かく（11-22）: その区間の通過の行のトークンを .xtiles から読み（その行の合意座標の範囲のタイルだけ）、錨を道の順にたどって
 *  参照座標で 3 kb 以上飛ぶ所・向きが変わる所で切る（試作 route.py と同じ規則）。錨の参照座標はコンティグ上で 500 bp ごとに 1 つ引く（それより細かい飛びは見ない）。
 *  読みの上限: タイルの合計 MAX_BYTES。超えるときは error（区間が長すぎる） */
const FINE_MAX_BYTES = 96 * 1024 * 1024
export function travContigFine(t: Trav, pathName: string, k: number, axis?: string): any {
  const T0 = Date.now()
  const xt = t.xt; if (!xt) return { error: 'この DB には .xtiles が無いので細かい内訳は出せない' }
  const route = travContigRouteCached(t, pathName, axis); if (route.error) return route; const A = route.axis as Axis
  const sg = (route.segs as Seg[]).find(s => s.k === k); if (!sg) return { error: `区間 #${k} は無い` }
  let bytes = 0; for (const f of sg.fine) { const a = f.x0 >> xt.S, b = f.x1 >> xt.S; bytes += xt.offs[Math.min(xt.ntile, b + 1)] - xt.offs[Math.max(0, a)] }
  if (bytes > FINE_MAX_BYTES) return { error: `区間が長すぎる（読む量 ${(bytes / 1e6).toFixed(0)} MB）` }
  const fs0 = route.frags as { pid: number; c0: number }[]; const startOf = (pid: number) => fs0.find(f => f.pid === pid)?.c0 ?? 0
  const runs: { r0: number; r1: number; c0: number; c1: number; n: number; exact?: number }[] = []
  let cur: { r0: number; r1: number; c0: number; c1: number; n: number; dir: number; a: [number, number]; b: [number, number] } | null = null
  // 11-23: 区間の端（最初と最後の錨）は軸の株の同じノードの位置で詰める（bp の精度。無ければ 500 bp ごとの見積もりのまま）
  const push = () => { if (!cur || cur.n < 3) return; let ex = 0; const pa = axisExactAt(t, A, cur.a[0], cur.a[1]), pb = axisExactAt(t, A, cur.b[0], cur.b[1])
    if (pa && pa.chrom === sg.chrom) { cur.r0 = pa.bp; ex++ } if (pb && pb.chrom === sg.chrom) { cur.r1 = pb.bp; ex++ } runs.push({ r0: cur.r0, r1: cur.r1, c0: cur.c0, c1: cur.c1, n: cur.n, exact: ex }) }
  let hint: number | undefined; exactBudget = 400; exactDeadline = Date.now() + 3000
  for (const f of sg.fine) {
    const tA = f.x0 >> xt.S, tB = f.x1 >> xt.S; const T = rowTokens(xt, readTiles(xt, tA, tB), tA, f.id)
    // コンティグ上の位置: 行の始まり（c0）から道の順にトークンの bp を足す。rowTokens はトークン番号の順（道の順）
    let c = f.c0, lastC = -Infinity
    for (let i = 0; i < T.n; i++) {
      const bp = T.bp[i]; const here = c; c += bp
      if (!T.anchor[i] || here - lastC < 500) continue
      lastC = here; const r = axisAt(t, A, T.x[i], hint); if (!r || r.chrom !== sg.chrom) continue; hint = r.bp
      if (cur && Math.abs(r.bp - cur.r1) < 3000 && (cur.dir === 0 || Math.sign(r.bp - cur.r1) === 0 || Math.sign(r.bp - cur.r1) === cur.dir)) {
        if (cur.dir === 0 && r.bp !== cur.r1) cur.dir = Math.sign(r.bp - cur.r1); cur.r1 = r.bp; cur.c1 = here + bp; cur.n++; cur.b = [T.x[i], T.d[i]] }
      else { push(); cur = { r0: r.bp, r1: r.bp, c0: here, c1: here + bp, n: 1, dir: 0, a: [T.x[i], T.d[i]], b: [T.x[i], T.d[i]] } }
    }
  }
  push(); void startOf; exactBudget = Infinity; exactDeadline = Infinity
  return { k, runs, bytes, ms: Date.now() - T0 }
}
const routeCache = new Map<string, any>()
function travContigRouteCached(t: Trav, pathName: string, axis?: string): any {
  const key = t.file + '|' + pathName + '|' + (axis || 'ref'); const c = routeCache.get(key); if (c) return c
  const r = travContigRoute(t, pathName, { axis }); routeCache.set(key, r); while (routeCache.size > 64) routeCache.delete(routeCache.keys().next().value as string); return r
}

/** 株単位（11-23）: 合意座標の窓 [x0, x1] を通るその株のコンティグを全部（窓に掛かる通過だけ）。コンティグは窓に掛かる錨の多い順に MAX まで */
export function travHapRoute(t: Trav, hapName: string, x0: number, x1: number, axis?: string, MAX = 30): any {
  const T0 = Date.now()
  let hid = t.haps.indexOf(hapName); if (hid < 0) hid = t.haps.findIndex(h => h.split('#')[0] === hapName)
  if (hid < 0) return { error: `株 ${hapName} は無い` }
  const st = t.db.prepare('SELECT pid, nanch, x0, x1 FROM trav WHERE pid = ? AND nanch >= 10'); const byPath = new Map<string, number>()
  for (const pid of (t as any).hapPaths?.[hid] ?? []) { const p = t.paths[pid]; if (!p || p.excluded) continue
    for (const r of st.all(pid) as { pid: number; nanch: number; x0: number; x1: number }[]) { if (r.x1 < x0 || r.x0 > x1) continue
      const ov = Math.min(r.x1, x1) - Math.max(r.x0, x0) + 1; byPath.set(p.path, (byPath.get(p.path) || 0) + Math.max(1, ov)) } }
  const all = [...byPath].sort((a, b) => b[1] - a[1]); const pick = all.slice(0, MAX)
  const contigs = pick.map(([p]) => travContigRoute(t, p, { axis, wx0: x0, wx1: x1 })).filter(r => !r.error)
  return { hap: t.haps[hid], axis: axisOf(t, axis), x0, x1, contigs, ncontig: all.length, truncated: all.length > MAX ? `コンティグ ${all.length} 本のうち窓に多く掛かる ${MAX} 本だけ（窓を狭めると全部出る）` : null, ms: Date.now() - T0 }
}
