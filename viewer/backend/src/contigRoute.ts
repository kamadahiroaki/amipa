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
import { refHidOf, type Trav } from './trav'

type RefRow = { pid: number; x0: number; x1: number; dir: number; bp: number; bp0: number }
type Seg = { k: number; pid: number; frag: number; dir: number; chrom: string; r0: number; r1: number; c0: number; c1: number; x0: number; x1: number; nanch: number; fine: { r0: number; r1: number; c0: number; c1: number; x0: number; x1: number; dir: number; tdir: number }[] }

function refRowsOf(t: Trav): RefRow[] {
  const c = (t as any).__refRows as RefRow[] | undefined; if (c) return c
  const h = refHidOf(t)
  // 参照の株のパスごとに pid の索引で引く（hid には索引が無く、全ゲノムでは表を丸ごと読んで 7 秒かかった）
  const st = t.db.prepare('SELECT pid, x0, x1, dir, bp, bp0 FROM trav WHERE pid = ? AND nanch >= 10'); const rows: RefRow[] = []
  for (const pid of (t as any).hapPaths?.[h] ?? t.paths.filter(p => p.hid === h).map(p => p.pid)) for (const r of st.all(pid) as RefRow[]) rows.push(r)
  rows.sort((a, b) => a.x0 - b.x0)
  // 前からの x1 の最大（x を含みうる行を後ろから探すとき、これが x 未満になったら打ち切る。長い行の後ろに短い行が何百と続いても取りこぼさない）
  let mx = -Infinity; for (const r of rows) { mx = Math.max(mx, r.x1); (r as any).mx = mx }
  ;(t as any).__refRows = rows; return rows
}
function refxDb(t: Trav): { st: any; one: any; all: any } | null {
  const c = (t as any).__crRefx; if (c !== undefined) return c
  let r: { st: any; one: any; all: any } | null = null
  try {
    const base = path.join(getDbDir(), path.basename(t.dbFile)); const cands = [base + '.refx']; try { cands.push(fs.realpathSync(base) + '.refx') } catch { /* */ }
    const f = cands.find(p => { try { return fs.existsSync(p) } catch { return false } })
    if (f) { const d = new Database(f, { readonly: true, fileMustExist: true }); r = { st: d.prepare('SELECT bp, x FROM refx WHERE pid = ? AND bp BETWEEN ? AND ? ORDER BY bp'), one: d.prepare('SELECT bp, x FROM refx WHERE pid = ? AND bp >= ? ORDER BY bp LIMIT 1'), all: d.prepare('SELECT bp, x FROM refx WHERE pid = ? ORDER BY bp') } }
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
  const r = { bp, x, byX }; C.set(pid, r); while (C.size > 8) C.delete(C.keys().next().value as number)   // 染色体 8 本まで
  return r
}
/** 合意座標 x → 参照（染色体名・bp）。参照の株が x を通らなければ null。hint＝近くの参照 bp（同じ x を参照が 2 回通るときは近い方） */
function refAt(t: Trav, x: number, hint?: number): { chrom: string; bp: number } | null {
  const R = refRowsOf(t); let lo = 0, hi = R.length - 1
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
  return { chrom, bp: Math.round(best!.bp) }
}

export function travContigRoute(t: Trav, pathName: string, maxRows = 5000): any {
  const T0 = Date.now(); const lap: Record<string, number> = {}; let tl = T0; const mark = (k: string) => { const n = Date.now(); lap[k] = n - tl; tl = n }
  const pids = t.paths.filter(p => p.path === pathName).map(p => p.pid)
  if (!pids.length) return { error: `コンティグ ${pathName} は無い` }
  if (pids.some(p => t.paths[p].excluded)) return { error: '冗長なコンティグ（同じ株の別のコンティグに含まれる）なので道筋は作っていない' }
  // 断片の開始位置（distill の p_start。無ければ 0）
  let pst: Float64Array | null = null; let D: any = null
  try { const dir = distillFor(path.join(getDbDir(), path.basename(t.dbFile))); if (dir) { D = openDistill(dir); pst = D.pStart() } } catch { /* */ }
  // distill のパス番号: .trav の pid は distill の p_names の順（同じ名前の断片が複数あるので名前では引かない）
  const startOf = (pid: number) => { if (!pst || !D) return 0; const pi = D.names[pid] === t.paths[pid].path ? pid : D.pidx.get(t.paths[pid].path); return pi == null ? 0 : (pst[pi] ?? 0) }
  mark('pstart')
  refRowsOf(t); mark('refRows')
  const q = t.db.prepare('SELECT id, pid, i0, i1, x0, x1, dir, nanch, bp, bp0, fill FROM trav WHERE pid = ? ORDER BY i0')
  type Row = { id: number; pid: number; i0: number; i1: number; x0: number; x1: number; dir: number; nanch: number; bp: number; bp0: number; fill: number }
  const frags = pids.map(pid => ({ pid, s: startOf(pid), bp: t.paths[pid].bp })).sort((a, b) => a.s - b.s)
  const rows: (Row & { c0: number; c1: number; frag: number; ra: { chrom: string; bp: number } | null; rb: { chrom: string; bp: number } | null })[] = []
  let prevRef: number | undefined
  frags.forEach((fr, fi) => {
    for (const r of q.all(fr.pid) as Row[]) {
      if (rows.length >= maxRows) break
      if (r.nanch < 10) continue
      const c0 = fr.s + (r.bp0 ?? 0), c1 = c0 + r.bp
      // 道の向きに沿った端: 順向きなら x0 が始まり、逆向きなら x1 が始まり
      // 端の x を参照が通らない（参照に無い配列で終わる）ときは、通過の内側へ 1/32 ずつ寄せて最初に参照が通る所
      const refIn = (xe: number, xo: number, hint?: number) => { for (let k = 0; k <= 32; k++) { const v = refAt(t, Math.round(xe + (xo - xe) * k / 32), hint); if (v) return v } return null }
      const xs = r.dir >= 0 ? r.x0 : r.x1, xe = r.dir >= 0 ? r.x1 : r.x0
      const ra = refIn(xs, xe, prevRef), rb = refIn(xe, xs, ra ? ra.bp + (r.dir >= 0 ? 1 : -1) * r.bp : undefined); if (rb) prevRef = rb.bp
      rows.push({ ...r, c0, c1, frag: fi, ra, rb })
    }
  })
  rows.sort((a, b) => a.c0 - b.c0); mark('rows+ref')
  // 区間にまとめる（同じ断片・同じ向き・同じ染色体・参照で 50 kb 未満の飛びで、進む向きに続く）
  const JUMP = 50_000; const segs: Seg[] = []
  for (const r of rows) {
    if (!r.ra || !r.rb || r.ra.chrom !== r.rb.chrom) continue
    const rdir = r.rb.bp >= r.ra.bp ? 1 : -1
    const fine = { r0: r.ra.bp, r1: r.rb.bp, c0: r.c0, c1: r.c1, x0: r.x0, x1: r.x1, dir: rdir, tdir: r.dir >= 0 ? 1 : -1 }
    const s = segs[segs.length - 1]
    if (s && s.frag === r.frag && s.dir === rdir && s.chrom === r.ra.chrom && Math.abs(r.ra.bp - s.r1) < JUMP && (r.ra.bp - s.r1) * rdir > -JUMP / 10) {
      s.r1 = r.rb.bp; s.c1 = r.c1; s.x0 = Math.min(s.x0, r.x0); s.x1 = Math.max(s.x1, r.x1); s.nanch += r.nanch; s.fine.push(fine); continue }
    segs.push({ k: segs.length + 1, pid: r.pid, frag: r.frag, dir: rdir, chrom: r.ra.chrom, r0: r.ra.bp, r1: r.rb.bp, c0: r.c0, c1: r.c1, x0: r.x0, x1: r.x1, nanch: r.nanch, fine: [fine] })
  }
  // 2 回通る区間（参照座標で 200 bp 以上重なる区間の組）
  const dups: { a: number; b: number; chrom: string; r0: number; r1: number }[] = []
  for (let i = 0; i < segs.length; i++) for (let j = i + 1; j < segs.length; j++) {
    const A = segs[i], B = segs[j]; if (A.chrom !== B.chrom) continue
    const lo = Math.max(Math.min(A.r0, A.r1), Math.min(B.r0, B.r1)), hi = Math.min(Math.max(A.r0, A.r1), Math.max(B.r0, B.r1))
    if (hi - lo >= 200) dups.push({ a: A.k, b: B.k, chrom: A.chrom, r0: lo, r1: hi })
  }
  // 断片の境目（クリップ）: 隣り合う断片の間のコンティグ上の隙間
  const clips = frags.slice(1).map((fr, i) => ({ after: i, c0: frags[i].s + frags[i].bp, c1: fr.s }))
  const refHap = t.haps[refHidOf(t)] || ''
  return { path: pathName, hap: t.haps[t.paths[pids[0]].hid] || '', refHap, ctgLen: frags.length ? frags[frags.length - 1].s + frags[frags.length - 1].bp : 0,
    frags: frags.map(f => ({ pid: f.pid, c0: f.s, c1: f.s + f.bp })), refHid: refHidOf(t), segs, dups, clips, nrows: rows.length, truncated: rows.length >= maxRows, refx: !!refxDb(t), ms: Date.now() - T0, lap }
}
