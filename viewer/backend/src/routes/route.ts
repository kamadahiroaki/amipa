// コンティグの道筋（11-10）: GET /api/route?db&path&layer&x1&y1&x2&y2
//   リボン（/api/ribbon）は「群が通るノードの集合」しか返さないので、同じノードを 2 回通る所や逆位の折り返しで、どこからどこへ続くかが読めない。
//   ここではコンティグ（同じ名前の W 行の断片すべて）のトークン列を distill から順に読み、表示中の層 L のノード（矩形の中）に写して、
//   通る順のノード列（連続する同じノードは 1 つにまとめる）と、各ステップのコンティグ上の位置 p を返す。矩形の外へ出たところで列（run）を切る。
//   12-16: pid・start・end（コンティグの座標）を渡すと、その区間のトークンだけを読む（.refx の点で範囲を決める）。
//   ★子を引く問い合わせは INDEXED BY idx_nodes_parent が要る（無いとプランナが layer_index の索引で層全体を走査し、層 11 で 139 秒かかった）
//   葉 → 層 L のノードは、矩形の中の層 L のノードから parent_name を下へたどって作る（同じ名前のノードが層をまたいで続き、parent_name は一つ上の層を指す）
import { Router } from 'express'
import path from 'path'
import { getDb, getDbDir } from '../db'
import { spatialSource } from '../spatial'
import { openDistill } from '../distill'
import { distillFor } from './bubbleMsa'
import { openAnc, ancOf, ancCode, ancSlice } from '../anc'

import { sendBg } from '../bgClient'
import fs from 'fs'
import Database from 'better-sqlite3'

export const routeRouter = Router()

const MAX_LEAVES = Number(process.env.AMIPA_ROUTE_MAX_LEAVES) || 400_000
const MAX_STEPS = 200_000
const MAX_EST_LEAVES = Number(process.env.AMIPA_ROUTE_MAX_EST) || 200_000
const MAX_NODES = 8000
const MAX_TOK = Number(process.env.AMIPA_ROUTE_MAX_TOK) || 2_000_000   // 12-16: 区間の指定があるとき 1 要求で読むトークンの上限

// 12-16: 区間（start・end、コンティグの座標）の指定があるとき、パスを頭から読まない。<db>.refx の点（bp・ti）で区間を挟むトークンの範囲を決める。
//   .trav の paths でパスの名前を確かめる（.refx の pid は .trav の pid。distill の pid と名前が違えば使わない）
interface Aux { name: any; lo: any; hi: any }
const auxCache = new Map<string, { sig: string; aux: Aux | null }>()
function auxOf(base: string): Aux | null {
  const cands = [base]; try { const rp = fs.realpathSync(base); if (rp !== base) cands.push(rp) } catch { /* */ }
  const f = cands.find(c => fs.existsSync(c + '.refx') && fs.existsSync(c + '.trav')); if (!f) return null
  const st = fs.statSync(f + '.refx'), tv = fs.statSync(f + '.trav'); const sig = `${f}|${st.size}|${st.mtimeMs}|${tv.size}|${tv.mtimeMs}`
  const c = auxCache.get(base); if (c && c.sig === sig) return c.aux
  let aux: Aux | null = null
  try {
    const R = new Database(f + '.refx', { readonly: true, fileMustExist: true }), T = new Database(f + '.trav', { readonly: true, fileMustExist: true })
    const m = Object.fromEntries((R.prepare('SELECT key, value FROM meta').all() as { key: string; value: string }[]).map(r => [r.key, r.value]))
    if (Number(m.format) >= 2 && Number(m.trav_size) === tv.size) aux = {
      name: T.prepare('SELECT path, bp FROM paths WHERE pid = ?'),
      lo: R.prepare('SELECT bp, ti FROM refx WHERE pid = ? AND bp <= ? AND ti IS NOT NULL ORDER BY bp DESC LIMIT 1'),
      hi: R.prepare('SELECT bp, ti FROM refx WHERE pid = ? AND bp >= ? AND ti IS NOT NULL ORDER BY bp LIMIT 1') }
    else { R.close(); T.close() }
  } catch (e) { console.warn('[route] .refx', e) }
  auxCache.set(base, { sig, aux }); return aux
}
// 直前に読んだトークン（パン・ズームのたびに同じ区間を読み直さない）。3 本まで、1 本 最大 MAX_TOK × 9 B
interface Slice { tok: Int32Array; ori: Uint8Array; bp: Int32Array }
const slices = new Map<string, Slice>()
function layerNodesOf(d: any): number[] | null {
  const c = (d as any).__layerNodes; if (c !== undefined) return c
  let v: number[] | null = null
  try { const row = d.prepare('SELECT data FROM stats ORDER BY id DESC LIMIT 1').get() as { data: string } | undefined; v = row?.data ? JSON.parse(row.data).layer_nodes ?? null : null } catch { /* ignore */ }
  ;(d as any).__layerNodes = v; return v
}

function maxLayerOf(d: any): number {
  const c = (d as any).__maxLayer; if (c != null) return c
  let m = 0
  try { const row = d.prepare('SELECT maxlayer, data FROM stats ORDER BY id DESC LIMIT 1').get() as { maxlayer: number | null; data: string } | undefined
    m = row?.maxlayer ?? (row?.data ? JSON.parse(row.data).maxlayer : 0) ?? 0 } catch { /* ignore */ }
  ;(d as any).__maxLayer = m; return m
}

export function routeHandler(req: { query: any }, res: any): void {
  const q = req.query as Record<string, string>
  const T0 = Date.now()
  if (!q.db || !q.path || q.layer == null) { res.status(400).json({ error: 'Missing db/path/layer' }); return }
  const L = Number(q.layer)
  const [x1, y1, x2, y2] = ['x1', 'y1', 'x2', 'y2'].map(k => Number(q[k]))
  if (![x1, y1, x2, y2].every(Number.isFinite)) { res.status(400).json({ error: 'Missing bbox' }); return }
  try {
    const d = getDb(q.db)
    const dir = distillFor(path.join(getDbDir(), path.basename(q.db)))
    if (!dir) { res.json({ error: 'no distill', nodes: [], runs: [] }); return }
    const dist = openDistill(dir)
    const pids = dist.pidsOf(q.path)
    if (!pids.length) { res.json({ error: 'no such path', nodes: [], runs: [] }); return }
    // 11-12: dense＝元の id の DB は id_map（全ゲノム 651 MB）を読まない。bp もコンティグのトークンの番号の範囲だけ s_seq_off から（以前は s_id・s_bp を丸ごと展開）
    const ident = dist.identity()
    const idm = ident ? null : dist.idMap(); if (!ident && !idm) { res.json({ error: 'no id_map', nodes: [], runs: [] }); return }
    const idOfT = (t: number) => (idm ? idm[t - 1] : t)
    const bpd0 = ident ? null : dist.bpOfDense()
    // 1) 矩形の中の層 L のノード
    const sp = spatialSource(d, L, { x1, x2, y1, y2 })
    // 11-12: 空間ソース（.tiled）は中心・半径・角度・名前を持つ（本体の nodes を引かない）
    const nodes = d.prepare(`SELECT rt.nm AS name, rt.cx AS x, rt.cy AS y, rt.ang AS a, rt.rad AS r FROM ${sp.from}`)
      .all(...sp.params) as { name: string; x: number; y: number; a: number; r: number }[]
    // 11-12: <db>.anc（葉 → 各層の祖先）があれば、本体の nodes を親の索引で下へたどらない（層 13 の初回 12.6 秒の主因）。
    //   コンティグのトークンの葉の祖先を層 L の配列から引き、矩形の中のノードなら添字を付ける（下の 3) で使う ancIdx）
    const ANC = (process.env.AMIPA_ANC ?? '1') !== '0' ? openAnc(path.join(getDbDir(), path.basename(q.db))) : null
    const codeIdx = ANC ? new Map(nodes.map((n, i) => [ancCode(n.name), i] as [number, number]).filter(([c]) => c >= 0)) : null
    // 2) 葉（最深層）→ 層 L のノードの添字。parent_name を下へたどる
    const ML = maxLayerOf(d)
    // 重すぎる範囲は先に断る（11-10: 広い表示で数分かかり、その間メインスレッドが塞がって他の取得も止まった）。
    //   葉の数の見込み ＝ 矩形の中のノード数 × （最深層のノード数 ÷ 層 L のノード数）
    const ln = layerNodesOf(d)
    const est = ln && ln[L] ? nodes.length * (ln[ML] / ln[L]) : nodes.length
    if ((!ANC && est > MAX_EST_LEAVES) || nodes.length > MAX_NODES) { res.json({ tooBig: true, est: Math.round(est), nodes: [], runs: [], ms: Date.now() - T0 }); return }
    const leafAnc = new Map<number, number>()   // 元の GFA id → nodes の添字
    let front = new Map<string, number>(nodes.map((n, i) => [n.name, i]))
    let truncated = false
    const qChild = new Map<number, any>()
    for (let l = L; l < ML && front.size && !ANC; l++) {
      const next = new Map<string, number>()
      const names = [...front.keys()]
      for (let i = 0; i < names.length; i += 500) {
        const part = names.slice(i, i + 500)
        const k = part.length
        let st = qChild.get(k); if (!st) { st = d.prepare(`SELECT node_name AS c, parent_name AS p FROM nodes INDEXED BY idx_nodes_parent WHERE parent_name IN (${part.map(() => '?').join(',')}) AND layer_index = ?`).raw(); qChild.set(k, st) }
        for (const [c, p] of st.all(...part, l + 1) as [string, string][]) next.set(c, front.get(p)!)
      }
      if (next.size > MAX_LEAVES) { truncated = true; break }
      front = next
    }
    if (truncated) { res.json({ error: 'too many leaves', tooBig: true, nodes: [], runs: [] }); return }
    if (!ANC) for (const [nm, i] of front) { const m = /^n(\d+)$/.exec(nm); if (m) leafAnc.set(Number(m[1]), i) }
    // 3) コンティグの断片ごとにトークンを順に写す。区間の指定があれば、その範囲のトークンだけ（pid があればその断片だけ）
    const pst = dist.pStart()
    const qs = q.start != null && q.start !== '' ? Number(q.start) : NaN, qe = q.end != null && q.end !== '' ? Number(q.end) : NaN
    const ranged = Number.isFinite(qs) && Number.isFinite(qe) && qe > qs
    const base = path.join(getDbDir(), path.basename(q.db)); const aux = ranged ? auxOf(base) : null
    const info = (p: number): { bp: number } | null => { const r = aux?.name.get(p) as { path: string; bp: number } | undefined; return r && r.path === q.path ? r : null }
    const onePid = q.pid != null && q.pid !== '' && pids.includes(Number(q.pid)) ? Number(q.pid) : -1
    const runs: any[] = []; const ends = new Map<number, { s: number; e: number | null }>()
    let nSteps = 0, nTok = 0
    for (const pid of pids) {
      if (onePid >= 0 && pid !== onePid) continue
      const nt = dist.ntok(pid); const fs0 = pst ? pst[pid] : 0
      let ta = 0, tb = nt, pos = fs0
      if (ranged) {
        const inf = info(pid); if (fs0 >= qe || (inf && fs0 + inf.bp <= qs)) continue
        if (inf) { const l = aux!.lo.get(pid, qs) as { bp: number; ti: number } | undefined, h = aux!.hi.get(pid, qe) as { bp: number; ti: number } | undefined
          if (l) { ta = l.ti; pos = l.bp } if (h) tb = Math.min(nt, h.ti + 1) }
        if (tb - ta > MAX_TOK - nTok) { tb = ta + MAX_TOK - nTok; truncated = true }
        if (tb <= ta) break
      }
      const n = tb - ta; nTok += n
      const key = `${dir}|${pid}|${ta}|${tb}`; let sl = slices.get(key)
      if (sl) { slices.delete(key); slices.set(key, sl) }
      else {
        const tk = dist.read(pid, ta, tb), bp = new Int32Array(n)
        if (bpd0) for (let i = 0; i < n; i++) bp[i] = bpd0[tk[i]] || 0
        else if (n) { let lo = Infinity, hi = -1; for (let i = 0; i < n; i++) { const t = tk[i]; if (t < lo) lo = t; if (t > hi) hi = t }
          if (hi - lo <= 8_000_000) { const r = dist.bpRange(lo, hi); if (r) for (let i = 0; i < n; i++) bp[i] = r[tk[i] - lo] }
          else {   // 番号が離れて散る（転座など）: 近い番号の塊ごとに読む
            const u = [...new Set(Array.from(tk))].sort((x, y) => x - y), m = new Map<number, number>(); let i0 = 0
            while (i0 < u.length) { let k1 = i0; while (k1 + 1 < u.length && u[k1 + 1] - u[k1] <= 65536) k1++; const r = dist.bpRange(u[i0], u[k1]); if (r) for (let k = i0; k <= k1; k++) m.set(u[k], r[u[k] - u[i0]]); i0 = k1 + 1 }
            for (let i = 0; i < n; i++) bp[i] = m.get(tk[i]) ?? 0 } }
        sl = { tok: Int32Array.from(tk), ori: dist.readOri(pid, ta, tb), bp }
        if (n <= MAX_TOK) { slices.set(key, sl); while (slices.size > 3) slices.delete(slices.keys().next().value as string) }
      }
      // トークン → 矩形の中の層 L のノードの添字（無ければ -1）
      const at = new Int32Array(n).fill(-1)
      if (ANC && codeIdx) {   // 番号がまとまっていれば範囲 1 回の型付き配列で（11-12: Map で 100 万個を引くと 1 秒かかった）
        if (L >= ANC.maxlayer) { for (let i = 0; i < n; i++) { const k = codeIdx.get(idOfT(sl.tok[i])); if (k !== undefined) at[i] = k } }
        else {
          let lo = Infinity, hi = -1; for (let i = 0; i < n; i++) { const v = idOfT(sl.tok[i]); if (v < lo) lo = v; if (v > hi) hi = v }
          const an = n && hi - lo <= 8_000_000 ? ancSlice(ANC, L, lo, hi) : null
          if (an) { let pc = 0xFFFFFFFF, pk = -1; for (let i = 0; i < n; i++) { const c = an[idOfT(sl.tok[i]) - lo]; if (c === 0xFFFFFFFF) continue; if (c !== pc) { pc = c; pk = codeIdx.get(c) ?? -1 } at[i] = pk } }
          else if (n) { const ids = new Set<number>(); for (let i = 0; i < n; i++) ids.add(idOfT(sl.tok[i])); const m = new Map<number, number>(); for (const [leafId, c] of ancOf(ANC, L, ids)) { const k = codeIdx.get(c); if (k !== undefined) m.set(leafId, k) }
            for (let i = 0; i < n; i++) at[i] = m.get(idOfT(sl.tok[i])) ?? -1 } }
      } else for (let i = 0; i < n; i++) at[i] = leafAnc.get(idOfT(sl.tok[i])) ?? -1
      let cur: { pid: number; t0: number; t1: number; s: number[]; o: number[]; p: number[]; c0: number; c1: number; iv0?: boolean; iv1?: boolean } | null = null
      let first = true, i = 0
      for (; i < n; i++) {
        const bp = sl.bp[i]
        if (ranged) { if (pos + bp <= qs) { pos += bp; continue } if (pos >= qe) break }
        const a = at[i]
        if (a < 0) { if (cur) { runs.push(cur); cur = null } pos += bp; first = false; continue }
        if (!cur) cur = { pid, t0: ta + i, t1: ta + i, s: [a], o: [sl.ori[i]], p: [Math.round(pos)], c0: pos, c1: pos + bp, iv0: ranged && first }
        else { if (cur.s[cur.s.length - 1] !== a) { cur.s.push(a); cur.o.push(sl.ori[i]); cur.p.push(Math.round(pos)); nSteps++ } cur.t1 = ta + i; cur.c1 = pos + bp }
        pos += bp; first = false
      }
      if (cur) { cur.iv1 = ranged; runs.push(cur) }
      ends.set(pid, { s: fs0, e: ta + i >= nt ? pos : null })
      if (nSteps > MAX_STEPS) { truncated = true; break }
    }
    let ctgMax = -Infinity
    if (ranged) { for (const p of pids) { const inf = info(p); if (inf) ctgMax = Math.max(ctgMax, (pst ? pst[p] : 0) + inf.bp) } }
    for (const v of ends.values()) if (v.e != null) ctgMax = Math.max(ctgMax, v.e)
    // 端の種類: ctg ＝コンティグの本当の端、clip ＝断片の端（クリップの切れ目）、iv ＝指定した区間の端、cut ＝矩形の外へ出る
    for (const r of runs) {
      const nt = dist.ntok(r.pid), E = ends.get(r.pid)!
      // 本当の端は W の start が 0 の始まりだけ。終わりはコンティグの長さが分からないので 'last'（最後の断片の終わり）止まり（11-10）
      r.k0 = r.t0 === 0 ? (E.s === 0 ? 'ctg' : 'clip') : r.iv0 ? 'iv' : 'cut'
      r.k1 = r.t1 === nt - 1 ? (E.e != null && E.e >= ctgMax ? 'last' : 'clip') : r.iv1 ? 'iv' : 'cut'
      delete r.iv0; delete r.iv1
    }
    // 断片の並び（コンティグ上の位置）順に
    runs.sort((a, b) => a.c0 - b.c0)
    res.json({ path: q.path, layer: L, nodes, runs, truncated, ntok: nTok, ms: Date.now() - T0 })
  } catch (e) {
    res.status(500).json({ error: String(e), nodes: [], runs: [] })
  }
}
routeRouter.get('/route', (req, res) => sendBg(req, res, 'route'))   // 11-10: 専用の worker で
