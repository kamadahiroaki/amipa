// 辺を調べる（11-26、段階 3。設計 amipa-lab/plans/selection-inspector.md §4.4・§7.2）。
//   本体（メインスレッド）: 辺の行・両端・通る株（.ecov に行があればそれ、無ければ両端の .ncov の積。厳密）・リード（.reads の edge_reads）・上の層の辺がまとめる葉の辺
//   trav の worker: 葉の辺の株ごとの通過の回数と向き（edgePasses）、通過ごとのコンティグの座標（edgeCoords）
import path from 'path'
import fs from 'fs'
import Database from 'better-sqlite3'
import type { Database as Db } from 'better-sqlite3'
import { type Trav, travNodeOri, denseOf } from './trav'
import { nodeToks, bpOfToken, hidOfHap, io, ioReset } from './interval'
import { covKind, covNHap, decodeHs, edgeHapSets } from './covStore'
import { listAll, covFmt } from './covBlob'
import { contigToHap } from './hapidx'
import { getDbDir } from './db'
import { readsSourceFor } from './msaReads'

// ---- worker 側 ----
/** 葉の辺 s—t を株ごとに: 隣り合うトークン（同じパス、ti と ti+1）を数える。順向き＝s の次に t、逆向き＝t の次に s。トークンは両端の葉の .xtiles（無ければ近くの窓、interval.ts の nodeToks）から。
 *  1 要求の読み: 両端の葉のタイル各 3 枚＋継ぎ目の窓（1 要求 100 万トークンまで） */
export function edgePasses(t: Trav, q: Record<string, any>): any {
  const s = String(q.source || ''), tg = String(q.target || '')
  if (!/^n\d+$/.test(s) || !/^n\d+$/.test(tg)) return { per: [], notes: ['上の層の辺は通過の回数を数えない（葉の辺だけ）'] }
  ioReset(); const T0 = Date.now()
  const oa: any = travNodeOri(t, s), ob: any = travNodeOri(t, tg)
  if (oa.kind === 'none' || ob.kind === 'none') return { per: [], notes: [`横軸の位置の無いノード（${oa.kind === 'none' ? s : tg}）なので数えない`] }
  const haps = String(q.haps || '').split(',').filter(Boolean)
  const per: any[] = []
  for (const h of haps.slice(0, 2000)) {
    const hid = hidOfHap(t, h); if (hid < 0) continue
    const A = nodeToks(t, hid, s, oa), B = nodeToks(t, hid, tg, ob)
    // 11-26: 片方の端のトークンが見つかれば、隣のトークン（ti−1・ti+1）を distill で 1 つずつ読んで、もう片方かを確かめる（もう片方を探さなくてよい）
    const ds = denseOf(t)(Number(s.slice(1))), dt = denseOf(t)(Number(tg.slice(1))); const dist = t.dist!
    const seen = new Set<string>(); let fwd = 0, rev = 0; const pass: { pid: number; ti: number; dir: number; o: string }[] = []
    const sg = (o: number) => o < 0 ? '−' : '+'
    const look = (pid: number, ti: number, me: number) => {   // トークン ti（me＝その dense）の前後
      const pi = dist.names[pid] === t.paths[pid].path ? pid : dist.pidx.get(t.paths[pid].path); if (pi == null) return
      const a = Math.max(0, ti - 1), b = Math.min(dist.ntok(pi), ti + 2); const tk = dist.read(pi, a, b), oo = dist.readOri(pi, a, b)
      for (let k = 0; k + 1 < tk.length; k++) {
        const x = tk[k], y = tk[k + 1]; const g = a + k; if (g !== ti && g + 1 !== ti) continue
        let dir = 0; if (x === ds && y === dt) dir = 1; else if (x === dt && y === ds) dir = -1; else continue
        if (ds === dt && dir === -1) continue   // 自己ループは 1 回だけ
        const key = pid + ':' + g; if (seen.has(key)) continue; seen.add(key)
        if (dir > 0) fwd++; else rev++; pass.push({ pid, ti: g, dir, o: `${sg(oo[k] ? 1 : -1)}${sg(oo[k + 1] ? 1 : -1)}` })
      }
      void me
    }
    for (const a of A) look(a.pid, a.ti, ds)
    for (const b of B) look(b.pid, b.ti, dt)
    per.push({ hap: h, count: fwd + rev, fwd, rev, pass: pass.slice(0, 50), paths: [...new Set(pass.map(p => t.paths[p.pid]?.path ?? ''))].slice(0, 10) })
  }
  const notes: string[] = []
  if (io.over) notes.push('1 要求で継ぎ目を探す上限（128 回・3 秒・100 万トークン）に達したので、一部の株は数えていない')
  const zero = per.filter(p => p.count === 0).length; if (zero) notes.push(`${zero} 株は横軸の位置の近くでこの辺を通る通過が見つからない（冗長として外したコンティグか、離れた所での通過）`)
  return { per, notes, io: { fbTok: io.fbTok, tiles: io.tiles, ms: Date.now() - T0 } }
}
/** 通過ごとのコンティグの座標（「座標を見る」を押したときだけ）。上限 200 件・3 秒。越えた分は skipped */
export function edgeCoords(t: Trav, q: Record<string, any>): any {
  const items: { hap: string; pid: number; ti: number; dir: number }[] = Array.isArray(q.items) ? q.items : []
  ioReset(); const T0 = Date.now(); const out: any[] = []; let skipped = 0
  for (const it of items) {
    if (out.length >= 200 || Date.now() - T0 > 3000) { skipped++; continue }
    const bp = bpOfToken(t, Number(it.pid), Number(it.ti)) ; const p = t.paths[Number(it.pid)]?.path ?? ''
    out.push({ hap: it.hap, path: p, pid: it.pid, ti: it.ti, dir: it.dir, bp })
  }
  return { items: out, skipped, ms: Date.now() - T0 }
}

// ---- メインスレッド側 ----
const hapNamesCache = new WeakMap<Db, string[]>()
function hapNames(d: Db): string[] {   // .ncov の株の番号 → 名前（contig_dict を (sample, haplotype) の順にまとめた番号。hapidx.ts の contigToHap と同じ規則）
  const c = hapNamesCache.get(d); if (c) return c
  const rows = d.prepare('SELECT sample, haplotype FROM contig_dict ORDER BY contig_id').all() as { sample: string; haplotype: string }[]
  const out: string[] = []; let last: string | null = null
  for (const r of rows) { const k = (r.sample ?? '') + '\x01' + (r.haplotype ?? ''); if (k !== last) { out.push(r.haplotype || r.sample); last = k } }
  hapNamesCache.set(d, out); return out
}
const maxLayerCache = new WeakMap<Db, number>()
const leafLayer = (d: Db) => { let v = maxLayerCache.get(d); if (v == null) { v = (d.prepare('SELECT MAX(layer_index) AS m FROM nodes').get() as { m: number }).m; maxLayerCache.set(d, v) } return v }
const readsDbs = new Map<string, Db | null>()
function readsDb(db: string): Db | null {
  if (readsDbs.has(db)) return readsDbs.get(db)!
  let r: Db | null = null
  try { const base = path.join(getDbDir(), path.basename(db)); const cands = [base + '.reads']; try { cands.push(fs.realpathSync(base) + '.reads') } catch { /* */ }
    const f = cands.find(c => fs.existsSync(c)); if (f) r = new Database(f, { readonly: true, fileMustExist: true }) } catch { r = null }
  readsDbs.set(db, r); return r
}

/** 上の層の辺（A, B）がまとめる葉の辺: 両端の子孫の葉（nodes.parent_name をたどる。各端 3,000 ノードまで）の間の葉の層の辺（索引で 1 葉 1 回、3,000 回まで） */
function leafEdgesUnder(d: Db, layer: number, A: string, B: string): { n: number; sample: string[]; capped: boolean } | null {
  const L = leafLayer(d); if (layer >= L) return null
  const kids = d.prepare('SELECT node_name, layer_index FROM nodes WHERE parent_name = ?')
  const leaves = (root: string): { set: Set<string>; capped: boolean } => {
    const set = new Set<string>(); let q = [root]; let seen = 0; const vis = new Set<string>([root])
    while (q.length && seen < 3000) { const nq: string[] = []
      for (const nm of q) { for (const r of kids.all(nm) as { node_name: string; layer_index: number }[]) { if (vis.has(r.node_name)) { if (r.layer_index === L) set.add(r.node_name); continue } vis.add(r.node_name); seen++; if (r.layer_index === L) set.add(r.node_name); nq.push(r.node_name) } if (seen >= 3000) break }
      q = nq }
    if (/^n\d+$/.test(root)) set.add(root)
    return { set, capped: seen >= 3000 }
  }
  const a = leaves(A), b = leaves(B); const out: string[] = []; let n = 0; let looks = 0
  const st = d.prepare('SELECT target, src_sign, tgt_sign FROM edges WHERE layer_index = ? AND source = ?')
  const fmt = (x: string, sx: number, y: string, sy: number) => `${x}(${sx >= 0 ? '+' : '−'}) → ${y}(${sy >= 0 ? '+' : '−'})`
  for (const [P, Q] of [[a.set, b.set], [b.set, a.set]] as const) for (const x of P) { if (looks++ >= 3000) break
    for (const r of st.all(L, x) as { target: string; src_sign: number; tgt_sign: number }[]) if (Q.has(r.target)) { n++; if (out.length < 20) out.push(fmt(x, r.src_sign, r.target, r.tgt_sign)) } }
  return { n, sample: out, capped: a.capped || b.capped || looks >= 3000 }
}

/** GET /api/edge_info?db&layer&source&target */
export function edgeInfo(d: Db, db: string, q: Record<string, any>): any {
  const layer = Number(q.layer), s = String(q.source || ''), t = String(q.target || '')
  let row = d.prepare('SELECT rowid AS eid, source, target, src_sign, tgt_sign FROM edges WHERE layer_index = ? AND source = ? AND target = ?').get(layer, s, t) as any
  if (!row) row = d.prepare('SELECT rowid AS eid, source, target, src_sign, tgt_sign FROM edges WHERE layer_index = ? AND source = ? AND target = ?').get(layer, t, s) as any
  if (!row) return { error: `層 ${layer} に辺 ${s} — ${t} が無い` }
  const nid = d.prepare('SELECT rowid AS id, size, kind FROM nodes WHERE node_name = ? AND layer_index = ?')
  const ns = nid.get(row.source, layer) as any, nt = nid.get(row.target, layer) as any
  const out: any = { eid: row.eid, layer, leafLayer: leafLayer(d), source: row.source, target: row.target, ss: row.src_sign ?? 1, ts: row.tgt_sign ?? 1,
    ends: [{ name: row.source, bp: ns?.size ?? null, id: ns?.id ?? null }, { name: row.target, bp: nt?.size ?? null, id: nt?.id ?? null }] }
  // 通る株（厳密）
  const k = covKind(d)
  if (k === 'hapcov1' && ns && nt) {
    const ends = new Map<number, [number, number]>([[row.eid, [ns.id, nt.id]]])
    const hs = edgeHapSets(d, [row.eid], ends).get(row.eid) ?? []
    const H = covNHap(d); const exc = !!d.prepare('SELECT 1 FROM ec.ecov WHERE edge_rowid = ?').get(row.eid)
    const both = (() => { const r = d.prepare('SELECT node_rowid AS k, hs FROM nc.ncov WHERE node_rowid IN (?, ?)').all(ns.id, nt.id) as { k: number; hs: Buffer }[]; if (r.length < 2) return 0; const a = new Set(decodeHs(r[0].hs, H)); return decodeHs(r[1].hs, H).filter(x => a.has(x)).length })()
    const names = hapNames(d); out.haps = hs.map(h => names[h] ?? `#${h}`); out.exc = exc; out.nEnds = both; out.available = true
  } else if (k === 'f0') {
    const r = d.prepare('SELECT blob FROM edge_contig_cov WHERE edge_rowid = ?').get(row.eid) as { blob: Buffer } | undefined
    const ids = r ? listAll(covFmt(d), Buffer.isBuffer(r.blob) ? r.blob : Buffer.from(r.blob), true).ids : []
    const c2h = contigToHap(d); const names = hapNames(d); out.haps = [...new Set(ids.map(c => names[c2h[c]] ?? `#${c}`))]; out.available = true
  } else { out.haps = []; out.available = false }
  // 上の層の辺がまとめる葉の辺
  if (layer < leafLayer(d)) { const T0 = Date.now(); out.leafEdges = leafEdgesUnder(d, layer, row.source, row.target); out.leafEdgesMs = Date.now() - T0 }
  // リード（葉の辺だけ。edge_reads は a<b の葉の GFA id）
  const rd = readsDb(db); const m1 = /^n(\d+)$/.exec(row.source), m2 = /^n(\d+)$/.exec(row.target)
  if (rd && m1 && m2) {
    const a = Math.min(+m1[1], +m2[1]), b = Math.max(+m1[1], +m2[1])
    try { const r = rd.prepare('SELECT support FROM edge_reads WHERE a = ? AND b = ?').get(a, b) as { support: number } | undefined; out.reads = { n: r?.support ?? 0 }
      // サンプル別: 両端の葉の転置索引の整列 id の積（20 万件で打ち切る）
      const RS = readsSourceFor(path.join(getDbDir(), path.basename(db)))
      if (RS) { const A = RS.nodeAlnIds(+m1[1]); if (A.length <= 200_000) { const sa = new Set(A); const by: Record<string, number> = {}; let n = 0
        for (const x of RS.nodeAlnIds(+m2[1])) { if (!sa.has(x)) continue; n++; const sn = RS.sampleOf(x); const k = RS.sampleName.get(sn) ?? `#${sn}`; by[k] = (by[k] || 0) + 1 }
        out.reads.bySample = by; out.reads.both = n } else out.reads.note = '端の葉のリードが多すぎる（20 万件）のでサンプル別は数えない' } }
    catch { try { const r = rd.prepare('SELECT support FROM edge_read_support WHERE source = ? AND target = ?').get(row.source, row.target) as { support: number } | undefined; out.reads = { n: r?.support ?? 0 } } catch { out.reads = null } }
  } else out.reads = rd ? { leaf: false } : null
  return out
}
