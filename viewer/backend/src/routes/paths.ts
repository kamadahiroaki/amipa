import { Router } from 'express'
import { getDb, getWritableDb, dbBytes, HUGE_DB_BYTES, hasTiledXInv, tiledXInvWords } from '../db'
import { edgeXYSelect, EDGE_NODE_JOIN } from '../edgeGeom'
// contig_id→hap_id の採番は hap 絞り込みと同一定義を使う（重複実装で採番がズレるのを防ぐ）
import { contigToHap, buildSelection, maskWhere, type Selection } from '../hapidx'
import { spatialSource } from '../spatial'
import { tiledInfo, tiledProblem, morton, zranges, rangesParams, buildTiledEdgesSql } from '../tiled'
import { covFmt, rangeMaxFn, rangeSumFn, listAll } from '../covBlob'
import { covKind, hasEdgeCov, covNHap, decodeHs, hapcovRibbonBest, hapcovFilterEdges, hapcovPartialHits, nodeContigs } from '../covStore'

import { sendBg } from '../bgClient'
import { openAnc, ancOf, ancCode, ancSlice } from '../anc'
import { openTravX, arrByIds, arrSlice8 } from '../travx'
import { openDistill } from '../distill'
import { distillFor } from './bubbleMsa'
import { getDbDir } from '../db'
import path from 'path'
import { callTrav } from '../travClient'
import { readsSourceFor } from '../msaReads'
import { edgeInfo } from '../edgeinfo'
import { compare } from '../compare'

export const pathsRouter = Router()

// UTG positions and edge-aligned step coords for a CTG path
pathsRouter.get('/ctg_path', (req, res) => {
  const { db, name } = req.query as Record<string, string>
  if (!db || !name) { res.status(400).json({ error: 'Missing db or name' }); return }

  try {
    const row = getDb(db)
      .prepare('SELECT ctg_name, haplotype, total_len, utg_count, steps FROM ctg_paths WHERE ctg_name = ?')
      .get(name) as { ctg_name: string; haplotype: number; total_len: number; utg_count: number; steps: string } | undefined
    if (!row) { res.status(404).json({ error: 'CTG not found' }); return }

    const edgePairs: [number, number][] = JSON.parse(row.steps)
    if (edgePairs.length === 0) {
      res.json({ ctg_name: row.ctg_name, haplotype: row.haplotype, total_len: row.total_len, nodes: [], steps: [] })
      return
    }

    const uniqueIds = [...new Set(edgePairs.flat())]
    const ph = uniqueIds.map(() => '?').join(',')
    const nodes = getDb(db)
      .prepare(`SELECT rowid AS id, node_name, xCoord, yCoord, angle, radius FROM nodes WHERE rowid IN (${ph}) AND layer_index = 1`)
      .all(...uniqueIds) as { id: number; node_name: string; xCoord: number; yCoord: number; angle: number; radius: number }[]

    const nodeById = new Map(nodes.map(n => [n.id, n]))
    const nodeNameToId = new Map(nodes.map(n => [n.node_name, n.id]))
    const nodeNames = nodes.map(n => n.node_name)
    const ph2 = nodeNames.map(() => '?').join(',')

    type EdgeRow = { source: string; target: string; start_x: number; start_y: number; end_x: number; end_y: number; startc_x: number; startc_y: number; endc_x: number; endc_y: number }
    const dd = getDb(db)
    // edges は座標を持たない（signed スキーマ）ので nodes(ns/nt)を JOIN して SQL で端点復元する。
    const edgeSql = `SELECT e.source, e.target, ${edgeXYSelect(true)} FROM edges e ${EDGE_NODE_JOIN}
         WHERE e.layer_index = 1 AND e.source IN (${ph2}) AND e.target IN (${ph2})`
    const edgeRows = dd.prepare(edgeSql).all(...nodeNames, ...nodeNames) as EdgeRow[]

    const edgeMap = new Map<string, EdgeRow>()
    for (const e of edgeRows) {
      const sid = nodeNameToId.get(e.source)
      const tid = nodeNameToId.get(e.target)
      if (sid === undefined || tid === undefined) continue
      const key = `${Math.min(sid, tid)}_${Math.max(sid, tid)}`
      if (!edgeMap.has(key)) edgeMap.set(key, e)
    }

    const steps = []
    for (const [id1, id2] of edgePairs) {
      const n1 = nodeById.get(id1)
      const n2 = nodeById.get(id2)
      if (!n1 || !n2) continue
      const key = `${Math.min(id1, id2)}_${Math.max(id1, id2)}`
      const e = edgeMap.get(key)
      if (e) {
        if (e.source === n1.node_name) {
          steps.push({ from_id: id1, to_id: id2, from_x: e.start_x, from_y: e.start_y, from_cx: e.startc_x, from_cy: e.startc_y, to_x: e.end_x, to_y: e.end_y, to_cx: e.endc_x, to_cy: e.endc_y })
        } else {
          steps.push({ from_id: id1, to_id: id2, from_x: e.end_x, from_y: e.end_y, from_cx: e.endc_x, from_cy: e.endc_y, to_x: e.start_x, to_y: e.start_y, to_cx: e.startc_x, to_cy: e.startc_y })
        }
      } else {
        steps.push({ from_id: id1, to_id: id2, from_x: n1.xCoord, from_y: n1.yCoord, from_cx: n1.xCoord, from_cy: n1.yCoord, to_x: n2.xCoord, to_y: n2.yCoord, to_cx: n2.xCoord, to_cy: n2.yCoord })
      }
    }

    res.json({ ctg_name: row.ctg_name, haplotype: row.haplotype, total_len: row.total_len, nodes, steps })
  } catch (e) { res.status(500).json({ error: String(e) }) }
})

// hapcov スキーマの有無を確認（hapcov_meta テーブルが存在すれば hapcov DB）。
function hasHapcovSchema(d: ReturnType<typeof getDb>): boolean {
  try { d.prepare('SELECT n_hap FROM hapcov_meta LIMIT 1').get(); return true }
  catch { return false }
}

// エッジ×ハプロ通過ビットセット（edge_hap_cov）の有無。
// 有→エッジは mask の bit で忠実に描く（偽エッジ排除）。無→旧DB用に両端被覆ヒューリスティックへフォールバック。
function hasEdgeHapCov(d: ReturnType<typeof getDb>): boolean {
  try { d.prepare('SELECT edge_rowid FROM edge_hap_cov LIMIT 1').get(); return true }
  catch { return false }
}

// contig 前向き索引スキーマ（contigcov_meta）の有無。有→sample/hap/contig の全リボンを contig 索引で賄う
// （hap 索引の置換）。node/edge は「実際に通る contig の疎リスト BLOB」を持ち、選択レベルを [lo,hi] レンジで照合。
function hasContigcovSchema(d: ReturnType<typeof getDb>): boolean {
  try { d.prepare('SELECT n_contig FROM contigcov_meta LIMIT 1').get(); return true }
  catch { return false }
}
function hasEdgeContigCov(d: ReturnType<typeof getDb>): boolean {
  if (covKind(d) !== 'f0') return false            // 11-22 hapcov1 は下の hapcov の分岐で
  try { d.prepare('SELECT edge_rowid FROM edge_contig_cov LIMIT 1').get(); return true }
  catch { return false }
}
// 逆位(inversion)索引の有無。node_contig_inv は edge_contig_cov と同じ blob 形式
// ([u32 count][count×u32 contig_id 昇順]・cov なし) なので covBlob の rangeMax(...,false)>=0 で範囲照合可能。
function hasNodeContigInv(d: ReturnType<typeof getDb>): boolean {
  try { d.prepare('SELECT node_rowid FROM node_contig_inv LIMIT 1').get(); return true }
  catch { return false }
}

// contig 索引 BLOB のレンジ照合。contig_id が [lo,hi] に入る要素のうち最大 cov を返す
// （cov 配列を持たない edge_contig_cov は在れば 255）。-1 = レンジ内に該当 contig 無し
// （=この group はこのノード/エッジを通過しない）。
// BLOB の形式（現行 f0 / 縮小形式 f1・f2）と復号は covBlob.ts に集約した。
// ★形式判定は DB ごとに 1 回。行ごとのループの外で rangeMaxFn(covFmt(d)) を取ること。

// A-2 CNV(per-haplotype コピー数)索引 node_hap_mult の有無。blob=[u32 count][u32 hap_id 昇順][u8 cn]。
function hasNodeHapMult(d: ReturnType<typeof getDb>): boolean {
  try { d.prepare('SELECT node_rowid FROM node_hap_mult LIMIT 1').get(); return true }
  catch { return false }
}
function hasLeafSeq(d: ReturnType<typeof getDb>): boolean {
  try { d.prepare('SELECT leaf_id FROM leaf_seq LIMIT 1').get(); return true }
  catch { return false }
}
// 11-21 seqio x9: node_hap_mult に格納した cn の下限（db_meta.hap_mult_min_cn）。2 = cn>1 の hap だけ格納し、
// cn 1 の hap は node_contig_cov に載る contig の hap から導く（葉と flubble＝kind 0/2 のノードだけ）。db_meta に無ければ 1（以前の形＝通る全 hap）。
const multMinCnCache = new WeakMap<object, number>()
export function multMinCn(d: ReturnType<typeof getDb>): number {
  let v = multMinCnCache.get(d)
  if (v != null) return v
  v = 1
  try {
    const r = d.prepare("SELECT value FROM db_meta WHERE key = 'hap_mult_min_cn'").get() as { value: string } | undefined
    if (r) v = Number(r.value) || 1
  } catch { /* db_meta 無し */ }
  multMinCnCache.set(d, v)
  return v
}
// 疎な形から、ノードを通る hap（昇順）とその cn を作る。ncc = node_contig_cov の blob、nhm = node_hap_mult の blob（無ければ null）
function hapCnOf(fmt: ReturnType<typeof covFmt>, ncc: Buffer, nhm: Buffer | null, c2h: Int32Array): { haps: number[]; cns: number[] } {
  const { ids } = listAll(fmt, ncc, true)
  const haps: number[] = []
  for (const c of ids) { const h = c < c2h.length ? c2h[c] : -1; if (h >= 0 && (haps.length === 0 || haps[haps.length - 1] !== h)) haps.push(h) }
  haps.sort((a, b) => a - b)
  const st = nhm ? listAll(fmt, nhm, true) : null
  const m = new Map<number, number>()
  if (st) st.ids.forEach((h, i) => m.set(h, st.vals[i]))
  return { haps, cns: haps.map(h => m.get(h) ?? 1) }
}
// node_hap_mult blob の hap レンジ [hlo,hhi] の cn 合計(=そのユニット=サンプル/ハプロタイプ のコピー数)。
// 該当 hap 無し=0(=非通過)。復号は covBlob.ts の rangeSumFn（形式 f0/f1/f2 を吸収）。

// パスリボン: 群一覧（level=sample|haplotype|contig で roll-up）。
// hapcov DB は hap_dict 由来（sample / haplotype の 2 粒度）。
// 旧 DB は path_groups テーブル由来（sample / haplotype / contig の 3 粒度）。
// レスポンス shape は共通: { key, label, n_contigs, total_cov, gids }
// hapcov 時の gids = hap_id の配列（旧 DB は group_id の配列）。
pathsRouter.get('/path_groups', (req, res) => {
  const { db } = req.query as Record<string, string>
  const level = (req.query.level as string) || 'sample'
  if (!db) { res.status(400).json({ error: 'Missing db' }); return }
  try {
    const d = getDb(db)
    if (hasContigcovSchema(d)) {
      // contig 索引: contig_id は (sample,hap,contig) 昇順 → hap/sample は連続レンジ。
      //  contig level → gids=[contig_id]（単一）。sample/haplotype level → gids=[lo,hi]（MIN/MAX で範囲）。
      if (level === 'contig') {
        const rows = d.prepare(
          `SELECT contig_id, key, contig, total_cov
           FROM contig_dict ORDER BY total_cov DESC`).all() as any[]
        res.json(rows.map(r => ({ key: r.key, label: r.contig || r.key, n_contigs: 1,
                                  total_cov: r.total_cov, gids: [r.contig_id] })))
      } else {
        const col = level === 'haplotype' ? 'haplotype' : 'sample'
        const rows = d.prepare(
          `SELECT ${col} AS key, ${col} AS label, COUNT(*) AS n_contigs,
                  SUM(total_cov) AS total_cov, MIN(contig_id) AS lo, MAX(contig_id) AS hi
           FROM contig_dict GROUP BY ${col} ORDER BY total_cov DESC`).all() as any[]
        res.json(rows.map(r => ({ key: r.key, label: r.label, n_contigs: r.n_contigs,
                                  total_cov: r.total_cov, gids: [r.lo, r.hi] })))
      }
      return
    }
    if (hasHapcovSchema(d)) {
      if (level === 'haplotype') {
        const rows = d.prepare(
          `SELECT key, key AS label, n_paths AS n_contigs, total_cov, hap_id
           FROM hap_dict ORDER BY total_cov DESC`).all() as any[]
        res.json(rows.map(r => ({ key: r.key, label: r.label, n_contigs: r.n_contigs, total_cov: r.total_cov, gids: [r.hap_id] })))
      } else {
        // sample（デフォルト）: GROUP BY sample、hap_id を集約
        const rows = d.prepare(
          `SELECT sample AS key, sample AS label, COUNT(*) AS n_contigs,
                  SUM(total_cov) AS total_cov, GROUP_CONCAT(hap_id) AS gids
           FROM hap_dict GROUP BY sample ORDER BY total_cov DESC`).all() as any[]
        res.json(rows.map(r => ({ ...r, gids: String(r.gids).split(',').map(Number) })))
      }
      return
    }
    // 旧スキーマ（path_groups テーブル）
    const col = level === 'contig' ? 'contig' : level === 'haplotype' ? 'haplotype' : 'sample'
    const rows = d.prepare(
      `SELECT ${col} AS key, ${col} AS label, COUNT(*) AS n_contigs,
              SUM(total_cov) AS total_cov, GROUP_CONCAT(group_id) AS gids
       FROM path_groups GROUP BY ${col} ORDER BY total_cov DESC`).all() as any[]
    res.json(rows.map(r => ({ ...r, gids: String(r.gids).split(',').map(Number) })))
  } catch { res.json([]) }
})

// パスリボン: 指定群(gids の union)が layer で「通過」する super-node と、その間の実エッジを返す。
// hapcov DB: gids = hap_id[] / θ判定 = cov[hap_id] >= max(1, round(θ*255)) を JS で実施。
// 旧 DB:     gids = group_id[] / θ判定 = Σcovered_bp >= θ * nodes.size を SQL で実施。
// nodes: ノード本体を端→端で貫くため中心(x,y)・角度 a・半長 r を返す。id=node rowid。
// edges: hapcov DB は edge_hap_cov の bit=1（実通過）かつ両端θ通過の辺のみ（偽エッジ排除, spec §4b）。
//        edge_hap_cov 無しの旧/未再生成DBは「両端ともオンノード」ヒューリスティックにフォールバック。
//        su/tv=source/target rowid。編集モードのノード移動・回転にリボンを追従させるため（selectedIds と照合）。
// bbox(x1,y1,x2,y2): 指定時は空間索引（.tiled）で層 L ∩ 矩形に絞る（深層で全層走査を回避）。
//   viewer は現ビューポートを FETCH_MARGIN 拡張した矩形を渡し、パン settle 毎に再取得する（陳腐化防止）。
//   無指定なら層全体（minimap 等の後方互換）。

// コンティグ単位のリボン（11-12）。使えない条件なら null（呼び手は従来の経路）
function ribbonByContigs(d: any, db: string, L: number, rect: { x1: number; x2: number; y1: number; y2: number }, lo: number, hi: number): any | null {
  if (hi - lo + 1 > 8) return null
  const ti = tiledInfo(d); if (!ti || L >= ti.g.length || !ti.edgeCols) return null
  const dbPath = path.join(getDbDir(), path.basename(db)); const A = openAnc(dbPath); if (!A) return null
  const dir = distillFor(dbPath); if (!dir) return null; const dist = openDistill(dir); if (!dist.identity()) return null
  const kr = d.prepare('SELECT key, ref_baseline AS b FROM contig_dict WHERE contig_id BETWEEN ? AND ?').all(lo, hi) as { key: string; b: number | null }[]
  if (!kr.length) return null; const keys = kr.map(r => r.key); const baseOf = new Map(kr.map(r => [r.key, r.b ?? 0]))
  // 逆位は本体の emit.py と同じ定義: 参照と共有する葉のステップだけ、rel ＝ 向き XOR 参照の向き（.travx.arr の refori）、
  //   コンティグの基準（contig_dict.ref_baseline）から外れた bp の割合を祖先ごとに合算し、round(255·割合) ≥ 128 を逆位
  const TX = openTravX(dbPath + '.trav'); if (!TX || !TX.arr?.hdr.refori) return null
  const sp = spatialSource(d, L, rect)
  const rows = d.prepare(`SELECT rt.rowid AS id, rt.nm AS name, rt.cx AS x, rt.cy AS y, rt.ang AS a, rt.rad AS r FROM ${sp.from}`).all(...sp.params) as { id: number; name: string; x: number; y: number; a: number; r: number }[]
  const byCode = new Map<number, number>(); rows.forEach((r, i) => { const c = ancCode(r.name); if (c >= 0) byCode.set(c, i) })
  const okb = new Float64Array(rows.length), devb = new Float64Array(rows.length); const hit = new Uint8Array(rows.length); const pairs = new Set<string>()
  for (const key of keys) for (const pid of dist.pidsOf(key)) {
    const nt = dist.ntok(pid); if (!nt) continue
    const tok = dist.read(pid, 0, nt), ori = dist.readOri(pid, 0, nt); const ids = tok as unknown as number[]
    const base = baseOf.get(key) ?? 0
    let lo2 = Infinity, hi2 = -1; for (let i = 0; i < nt; i++) { const t = tok[i]; if (t < lo2) lo2 = t; if (t > hi2) hi2 = t }
    const dense = hi2 - lo2 <= 8_000_000   // 番号がまとまっていれば範囲の型付き配列で（Map を作らない）。散っていれば番号の塊ごとの Map
    const bpr = dense ? dist.bpRange(lo2, hi2) : null
    const aS = dense ? ancSlice(A, L, lo2, hi2) : null, rS = dense ? arrSlice8(TX, 'refori', lo2, hi2) : null
    const am = dense ? null : ancOf(A, L, ids), ro = dense ? null : (arrByIds(TX, 'refori', ids) ?? new Map<number, number>())
    const ancAt = (t: number) => { if (aS) { const v = aS[t - lo2]; return v === 0xFFFFFFFF ? undefined : v } if (dense && L >= A.maxlayer) return t; return am!.get(t) }
    const roAt = (t: number) => rS ? rS[t - lo2] : ro!.get(t)
    let prev = -1
    for (let i = 0; i < nt; i++) { const t = tok[i]; const c = ancAt(t); const k = c === undefined ? undefined : byCode.get(c)
      if (k === undefined) { prev = -1; continue }
      hit[k] = 1
      const r0 = roAt(t); if (r0 !== undefined && r0 >= 0) { const bp = Math.max(1, bpr ? bpr[t - lo2] : 1); if (((ori[i] ? 1 : 0) ^ r0) !== base) devb[k] += bp; else okb[k] += bp }
      if (prev >= 0 && prev !== k) pairs.add(prev < k ? prev + ',' + k : k + ',' + prev)
      prev = k }
  }
  const idx = new Map<number, number>(); const nodes: any[] = []
  rows.forEach((r, i) => { if (!hit[i]) return; idx.set(r.id, i); const tot = okb[i] + devb[i]; const inv = tot > 0 && Math.round(255 * devb[i] / tot) >= 128
    nodes.push({ id: r.id, name: r.name, x: r.x, y: r.y, a: r.a, r: r.r, frac: 1, inv }) })
  // 辺: タイルの edges_t（矩形）のうち、コンティグが続けて通った組だけ。端点は rodAxisExpr と同じ式
  const rg = zranges(rect.x1, rect.x2, rect.y1, rect.y2, ti.g[L]); const seen = new Set<number>(); const edges: any[] = []
  const end = (P: { x: number; y: number; r: number; a: number }, sign: number, Q: { x: number; y: number }): [number, number] => {
    if (sign === 0) { const dx = Q.x - P.x, dy = Q.y - P.y; const dd = Math.sqrt(dx * dx + dy * dy) || 1; return [P.x + P.r * dx / dd, P.y + P.r * dy / dd] }
    return [P.x + sign * P.r * Math.cos(P.a), P.y + sign * P.r * Math.sin(P.a)] }
  const invOf = new Map(nodes.map(n => [n.id, n.inv]))
  for (const e of d.prepare(buildTiledEdgesSql(rg.length, '', '', '', '', false)).all(...rangesParams(rg), L, rect.x1, rect.x2, rect.y1, rect.y2) as any[]) {
    if (seen.has(e.id)) continue; seen.add(e.id); const i = idx.get(e.src_id), j = idx.get(e.tgt_id); if (i === undefined || j === undefined) continue
    if (!pairs.has(i < j ? i + ',' + j : j + ',' + i)) continue
    const P = rows[i], Q = rows[j]; const [sx, sy] = end(P, e.src_sign, Q), [ex, ey] = end(Q, e.tgt_sign, P)
    const o: any = { su: P.id, tv: Q.id, sx, sy, ex, ey }; if (invOf.get(P.id) && invOf.get(Q.id)) o.inv = true; edges.push(o)
  }
  const anyInv = nodes.some(n => n.inv)
  return { nodes, edges: anyInv ? edges.map(e => ({ ...e, inv: !!e.inv })) : edges }
}

export function ribbonHandler(req: { query: any }, res: any): void {
  const { db, layer, groups } = req.query as Record<string, string>
  if (!db || layer == null || !groups) { res.status(400).json({ error: 'Missing params' }); return }
  const gids = String(groups).split(',').map(Number).filter(n => Number.isFinite(n))
  if (gids.length === 0) { res.json({ nodes: [], edges: [] }); return }
  // 既定 0 = 「少しでも通れば通過」で、表示フィルタ(graph.ts の sel=)の判定と一致する。
  // θ>0 は混雑抑制用の任意設定。分母が super-node の総塩基なので、バブルでは 1 ハプロタイプが
  // 1/アリル数しか覆えず、上げるとリボンが落ちやすい点に注意。
  const theta = Math.max(0, Math.min(1, Number(req.query.theta ?? 0)))
  const L = Number(layer)
  // bbox（任意）。4 値そろって数値のときだけ有効。空間索引の矩形重なり判定に使う。
  const bx = ['x1', 'y1', 'x2', 'y2'].map(k => Number(req.query[k as keyof typeof req.query]))
  const hasBbox = bx.every(v => Number.isFinite(v))
  const [x1, y1, x2, y2] = bx
  const rect = { x1, x2, y1, y2 }
  try {
    const d = getDb(db)
    // 空間ソース（.tiled）。層・矩形（・マスク）を内包した部分問い合わせ `rt` を返す。
    // bbox 無しなら層全体（従来どおり nodes.layer_index で）。
    const spOf = (sel: Selection | null = null) => spatialSource(d, L, rect, sel)
    // 対象エッジ集合: 可視/被覆ノード名の集合を種に source 枝を PK probe し、nodes を JOIN して
    // 端点を SQL 復元（件数は集合サイズに有界）。両端在は後段 filterEdges で担保。
    const relevantEdges = (names: string[]): any[] => {
      if (names.length === 0) return []
      const ph = names.map(() => '?').join(',')
      return d.prepare(
        `SELECT e.source, e.target, ${edgeXYSelect(false)}
         FROM edges e ${EDGE_NODE_JOIN}
         WHERE e.layer_index = ? AND e.source IN (${ph})`).all(L, ...names) as any[]
    }
    const filterEdges = (erows: any[], idByName: Map<string, number>) => erows
      .filter((e: any) => idByName.has(e.source) && idByName.has(e.target))
      .map((e: any) => ({ su: idByName.get(e.source)!, tv: idByName.get(e.target)!,
                   sx: e.start_x, sy: e.start_y, ex: e.end_x, ey: e.end_y }))

    if (hasContigcovSchema(d)) {
      // contig 索引: group を [lo,hi] レンジにして各ノード/エッジの疎 contig-id リストへレンジ照合。
      //  gids は path_groups が返した [lo,hi]（contig level は [id]）。min/max で範囲復元（連続採番ゆえ正確）。
      const lo = Math.min(...gids), hi = Math.max(...gids)
      const t = Math.max(1, Math.round(theta * 255))
      const rangeMaxCov = rangeMaxFn(covFmt(d))   // blob 形式の判定はここで 1 回だけ
      type CRow = { id: number; name: string; x: number; y: number; a: number; r: number; blob: Buffer }

      // ── マスク経路（θ=0 かつ hap 単位選択のとき blob を 1 バイトも読まない）──────────
      //
      // なぜ効くか（cold の実測, functions/covpack/RESULTS.md §12）:
      //   `node_contig_cov` は **195 B/行**（blob が 186 B）で、これを rowid 点引きするのは
      //   ビューポート内の行数ぶんのランダム 4KB 読みになる。WG cold では `nodes`(94 B/行) を
      //   引くだけで既に 0.206 秒/2,000 行かかっており、それより太い表を足すと更に重い。
      //   一方 **hap マスクは空間索引（.tiled）の列(hm0..)に載っている**ので、矩形走査のついでに
      //   ほぼ無料で読める（実測 0.029 秒/2,000 行、読みバイト 0）。
      //
      // いつ厳密か: `hapidx.ts buildSelection` の `exact` が **false** のとき
      //   = mode=exact かつ選択が hap 境界にそろっている（= その hap の contig を全部選んでいる）。
      //   このときマスクは上位集合ではなく厳密なので、blob による再確認は要らない。
      //   リボンはほぼサンプル/ハプロタイプ選択なので、実運用ではここに入る。
      // θ>0 は cov の値そのものが必要なので従来経路（blob を読む）に落ちる。
      // AMIPA_RIBBON_NO_MASK=1 で旧経路（blob を読む）に固定できる。同一リクエストで
      // マスク経路と blob 経路の応答が完全一致することを確かめるための逃げ道。
      const TP: [string, number][] = []; let tp = Date.now(); const lap = (k: string) => { const n = Date.now(); TP.push([k, n - tp]); tp = n }   // 11-12: 段ごとの時間（遅いときログ）
      const rsel = (theta === 0 && process.env.AMIPA_RIBBON_NO_MASK !== '1') ? (() => {
        try { return buildSelection(d, `${lo}-${hi}`) } catch { return null }
      })() : null
      const useMask = !!rsel && !rsel.exact
      // ── コンティグ単位の選択（hap の一部だけ）の速い経路（11-12）────────────
      //   hap マスクでは厳密に絞れないので、従来は本体の node_contig_cov・node_contig_inv・edges をノードごとに引いていた（全ゲノム層 16 で初回 3 秒）。
      //   /route と同じく、コンティグのトークンを葉 → 祖先の配列（<db>.anc）で層 L のノードに写し、矩形の中で通ったノード・続けて通った組（辺）・
      //   逆向きに通った bp の割合（逆位）を出す。本体を読まない。θ=0・矩形あり・タイル経路・dense＝id・コンティグ 8 本まで
      if (theta === 0 && hasBbox && !useMask && (process.env.AMIPA_RIBBON_CONTIG ?? '1') !== '0') {
        const fast = ribbonByContigs(d, db, L, rect, lo, hi); if (fast) { res.json(fast); return }
      }
      let covered: { id: number; name: string; x: number; y: number; a: number; r: number; frac: number }[] = []
      const hsOfId = new Map<number, Buffer>()     // 11-22 hapcov1: 読んだノードの hs（辺を両端から見るとき再び引かない）
      const xOfId = new Map<number, Buffer | null>() // 同じく 2 本目以降の contig（ncov.x）
      let invByMask = false; const invMask = new Set<number>()   // 11-12: tiledx の逆位マスクで決めた逆位のノード
      if (useMask && rsel) {
        // bbox 無し（層全体）はマスク付きの nodes_t / nodes_big を層だけで走査する
        const rows = (hasBbox
          ? (() => { const sp = spOf(rsel)
            // 11-12: 部分問い合わせは中心・半径・角度・名前を持つ。本体の nodes を行ごとに引かない（WG cold で 3,838 ノード 6 秒の主因）
            // 逆位: tiledx の hap 単位の逆位マスク（im0, im1）があれば、選んだ hap のビットで判定（64 bit なので SQL の中で）
            if (hasTiledXInv(d)) { invByMask = true; const mk = rsel.mask; const IW = tiledXInvWords(d)   // 11-20: 語数は DB による（464 hap なら 8 語）
              const terms = Array.from({ length: IW }, (_, i) => `(rt.im${i} & ?) != 0`).join(' OR ')
              return d.prepare(`SELECT rt.rowid AS id, rt.nm AS name, rt.cx AS x, rt.cy AS y, rt.ang AS a, rt.rad AS r,
              CASE WHEN rt.im0 IS NULL THEN 0 WHEN ${terms} THEN 1 ELSE 0 END AS iv FROM ${sp.from}`).all(...Array.from({ length: IW }, (_, i) => mk[i] ?? 0n), ...sp.params) }
            return d.prepare(`SELECT rt.rowid AS id, rt.nm AS name, rt.cx AS x, rt.cy AS y, rt.ang AS a, rt.rad AS r FROM ${sp.from}`).all(...sp.params) })()
          : (() => {
            const mw = maskWhere('rt', rsel)
            return d.prepare(
              `SELECT rt.id AS id, rt.name AS name, rt.x AS x, rt.y AS y, rt.ang AS a, rt.r AS r
               FROM tl.nodes_t rt WHERE rt.layer = ?${mw.sql}
               UNION ALL
               SELECT rt.id AS id, rt.name AS name, rt.x AS x, rt.y AS y, rt.ang AS a, rt.r AS r
               FROM tl.nodes_big rt WHERE rt.layer = ?${mw.sql}`).all(L, ...mw.params, L, ...mw.params)
          })()) as CRow[]
        // θ=0 の通過判定なので frac は「通る」の 1 でよい（frac は frontend の描画では未使用）。
        covered = rows.map(r => ({ id: r.id, name: r.name, x: r.x, y: r.y, a: r.a, r: r.r, frac: 1 }))
        if (invByMask) for (const r of rows as any[]) if (r.iv) invMask.add(r.id)
        lap('nodes')
      } else if (covKind(d) === 'hapcov1') {
        // 11-22 hapcov1: hap 集合＋hap ごとの q（最頻値＋例外）。選択の contig レンジを hap のレンジに直して最大の q を見る
        //   （hap の一部の contig だけを選んだ θ>0 は hap の q で近似。以前は contig の q）
        const H = covNHap(d)
        type HRow = { id: number; name: string; x: number; y: number; a: number; r: number; hs: Buffer; q: Buffer | null; xb: Buffer | null }
        // 11-24: hap の一部だけの選択で .anc が使えるときは、矩形の行（.tiled の番号と名前だけ）から先に contig が通る行を決め、
        //   その行だけ本体の nodes と ncov を引く（矩形の全行を引かない）。並びは矩形の行の順のまま
        const pre = hasBbox ? (() => { const sp = spOf(); const r0 = d.prepare(`SELECT rt.rowid AS id, rt.nm AS name FROM ${sp.from}`).all(...sp.params) as { id: number; name: string }[]
          const hit = hapcovPartialHits(d, [[lo, hi]], r0.map(r => r.id), { layer: L, names: new Map(r0.map(r => [r.id, r.name])) })
          return hit ? r0.filter(r => hit.has(r.id)).map(r => r.id) : null })() : null
        const hrows = (pre
          ? (() => { const by = new Map<number, HRow>(); const CH = 900
            for (let i = 0; i < pre.length; i += CH) { const ch = pre.slice(i, i + CH)
              for (const r of d.prepare(`SELECT n.rowid AS id, n.node_name AS name, n.xCoord AS x, n.yCoord AS y,
                    n.angle AS a, n.radius AS r, ncc.hs AS hs, ncc.q AS q, ncc.x AS xb
                 FROM nodes n JOIN nc.ncov ncc ON ncc.node_rowid = n.rowid WHERE n.rowid IN (${ch.map(() => '?').join(',')})`).all(...ch) as HRow[]) by.set(r.id, r) }
            return pre.map(id => by.get(id)).filter((r): r is HRow => !!r) })()
          : hasBbox
          ? (() => { const sp = spOf(); return d.prepare(
            `SELECT n.rowid AS id, n.node_name AS name, n.xCoord AS x, n.yCoord AS y,
                    n.angle AS a, n.radius AS r, ncc.hs AS hs, ncc.q AS q, ncc.x AS xb
             FROM ${sp.from}
             CROSS JOIN nodes n ON n.rowid = rt.rowid
             JOIN nc.ncov ncc ON ncc.node_rowid = rt.rowid`).all(...sp.params) })()
          : d.prepare(
            `SELECT n.rowid AS id, n.node_name AS name, n.xCoord AS x, n.yCoord AS y,
                    n.angle AS a, n.radius AS r, ncc.hs AS hs, ncc.q AS q, ncc.x AS xb
             FROM nodes n JOIN nc.ncov ncc ON ncc.node_rowid = n.rowid
             WHERE n.layer_index = ?`).all(L)) as HRow[]
        const dec = hrows.map(row => ({ id: row.id, hs: row.hs, q: row.q, x: row.xb }))   // 11-24: hs は復号しない（選んだ hap だけ hsHas で探す）
        const bestOf = hapcovRibbonBest(d, dec, lo, hi, { layer: L, names: new Map(hrows.map(r => [r.id, r.name])) })
        hrows.forEach((row, i) => {
          const best = bestOf.get(row.id) ?? -1
          if (best >= t) { covered.push({ id: row.id, name: row.name, x: row.x, y: row.y, a: row.a, r: row.r, frac: best / 255 }); hsOfId.set(row.id, row.hs); xOfId.set(row.id, row.xb) }
        })
      } else {
      const allRows = (hasBbox
        ? (() => { const sp = spOf(); return d.prepare(
          `SELECT n.rowid AS id, n.node_name AS name, n.xCoord AS x, n.yCoord AS y,
                  n.angle AS a, n.radius AS r, ncc.blob
           FROM ${sp.from}
           CROSS JOIN nodes n ON n.rowid = rt.rowid
           JOIN node_contig_cov ncc ON ncc.node_rowid = rt.rowid`).all(...sp.params) })()
        : d.prepare(
          `SELECT n.rowid AS id, n.node_name AS name, n.xCoord AS x, n.yCoord AS y,
                  n.angle AS a, n.radius AS r, ncc.blob
           FROM nodes n JOIN node_contig_cov ncc ON ncc.node_rowid = n.rowid
           WHERE n.layer_index = ?`).all(L)) as CRow[]
      for (const row of allRows) {
        const b = Buffer.isBuffer(row.blob) ? row.blob : Buffer.from(row.blob)
        const best = rangeMaxCov(b, lo, hi, true)
        if (best >= t) covered.push({ id: row.id, name: row.name, x: row.x, y: row.y, a: row.a, r: row.r, frac: best / 255 })
      }
      }
      // 逆位: 可視ノードのうち [lo,hi] レンジの contig が逆位のものを集める(node_contig_inv, 疎)。
      //  エッジ逆位は「両端ノードが逆位=逆位区間内の辺」として下で導出(別テーブル不要)。
      const invIds = new Set<number>()
      // 逆位判定: blob=[count][ids][invfrac(0-255=逆位bp割合)]。範囲内 contig の invfrac 最大が閾値以上を逆位とする。
      // 閾値は emit でなくここで掛ける＝再ビルド不要で可変(既定 0.5=128)。
      const INV_THRESH = 128
      if (invByMask) { for (const id of invMask) invIds.add(id) }
      else if (hasNodeContigInv(d) && covered.length) {
        const coveredIds = new Set(covered.map(c => c.id))
        const irows = (hasBbox
          ? (() => { const sp = spOf(); return d.prepare(
            `SELECT nci.node_rowid AS id, nci.blob FROM ${sp.from}
             CROSS JOIN node_contig_inv nci ON nci.node_rowid = rt.rowid`).all(...sp.params) })()
          : d.prepare(
            `SELECT nci.node_rowid AS id, nci.blob FROM node_contig_inv nci
             JOIN nodes n ON n.rowid = nci.node_rowid WHERE n.layer_index = ?`).all(L)) as any[]
        for (const ir of irows) {
          if (!coveredIds.has(ir.id)) continue
          const b = Buffer.isBuffer(ir.blob) ? ir.blob : Buffer.from(ir.blob)
          if (rangeMaxCov(b, lo, hi, true) >= INV_THRESH) invIds.add(ir.id)
        }
      }
      lap('inv'); const idByName = new Map<string, number>(covered.map(r => [r.name, r.id]))
      let edges: any[]
      if (idByName.size === 0) {
        edges = []
      } else if (useMask && rsel && hasBbox && rsel.tiledEdges && (() => { const ti = tiledInfo(d); return !!ti && L < ti.g.length && ti.edgeCols.has('hm0') })()) {
        // 11-12: タイルの edges_t（辺ごとの hap マスク hm0.. を持つ）を矩形とマスクで引く。端点はノードの位置から（edgeGeom の rodAxisExpr と同じ式）。
        //   以前は被覆ノードの名前で本体の edges と edge_contig_cov を引いていた（1 辺ごとのランダム読み）
        const ti = tiledInfo(d)!; const rg = zranges(x1, x2, y1, y2, ti.g[L]); const em = maskWhere('e', rsel)
        const byId = new Map(covered.map(c => [c.id, c])); const seen = new Set<number>(); edges = []
        const end = (A: { x: number; y: number; r: number; a: number }, sign: number, B: { x: number; y: number }): [number, number] => {
          if (sign === 0) { const dx = B.x - A.x, dy = B.y - A.y; const dd = Math.sqrt(dx * dx + dy * dy) || 1; return [A.x + A.r * dx / dd, A.y + A.r * dy / dd] }
          return [A.x + sign * A.r * Math.cos(A.a), A.y + sign * A.r * Math.sin(A.a)] }
        for (const e of d.prepare(buildTiledEdgesSql(rg.length, '', '', '', em.sql, false)).all(...rangesParams(rg), L, x1, x2, y1, y2, ...em.params) as any[]) {
          if (seen.has(e.id)) continue; seen.add(e.id); const A = byId.get(e.src_id), B = byId.get(e.tgt_id); if (!A || !B) continue
          const [sx, sy] = end(A, e.src_sign, B), [ex, ey] = end(B, e.tgt_sign, A); edges.push({ su: A.id, tv: B.id, sx, sy, ex, ey })
        }
      } else if (covKind(d) === 'hapcov1' && hasEdgeCov(d)) {
        // 11-22 hapcov1: 被覆ノードの名前を種に辺を引き、辺の hap 集合（ecov にあればそれ、無ければ両端の積）が選択の hap レンジに掛かるもの
        const covNames = [...idByName.keys()]
        const CH = 800
        const erows: any[] = []
        for (let i = 0; i < covNames.length; i += CH) {
          const chunk = covNames.slice(i, i + CH)
          erows.push(...d.prepare(
            `SELECT e.rowid AS eid, e.source, e.target, ${edgeXYSelect(false)}
             FROM edges e ${EDGE_NODE_JOIN}
             WHERE e.layer_index = ? AND e.source IN (${chunk.map(() => '?').join(',')})`).all(L, ...chunk) as any[])
        }
        const keepRows = erows.filter((e: any) => idByName.has(e.source) && idByName.has(e.target))
        const ends = new Map<number, [number, number]>(keepRows.map((e: any) => [e.eid as number, [idByName.get(e.source)!, idByName.get(e.target)!] as [number, number]]))
        const pass = hapcovFilterEdges(d, keepRows.map((e: any) => e.eid as number), [[lo, hi]], ends, hsOfId, xOfId,
          { layer: L, names: new Map([...idByName].map(([nm, id]) => [id, nm])) })
        edges = keepRows
          .filter((e: any) => pass.has(e.eid))
          .map((e: any) => ({ su: idByName.get(e.source)!, tv: idByName.get(e.target)!,
                       sx: e.start_x, sy: e.start_y, ex: e.end_x, ey: e.end_y }))
      } else if (hasEdgeContigCov(d)) {
        const covNames = [...idByName.keys()]
        // 被覆ノード名を種に source 枝 probe→nodes JOIN で端点復元。
        // ★`source IN (...)` は SQLite のパラメタ上限(既定 999)を超えると
        //   `too many SQL variables` で失敗する（chr22 の layer>=8 で実際に発生していた既存バグ）。
        //   分割して回す。
        const CH = 800
        const erows: any[] = []
        for (let i = 0; i < covNames.length; i += CH) {
          const chunk = covNames.slice(i, i + CH)
          const ph = chunk.map(() => '?').join(',')
          erows.push(...d.prepare(
            `SELECT e.source, e.target, ${edgeXYSelect(false)}, ecc.blob
             FROM edges e ${EDGE_NODE_JOIN}
             JOIN edge_contig_cov ecc ON ecc.edge_rowid = e.rowid
             WHERE e.layer_index = ? AND e.source IN (${ph})`).all(L, ...chunk) as any[])
        }
        edges = erows
          .filter((e: any) => {
            if (!idByName.has(e.source) || !idByName.has(e.target)) return false
            const b = Buffer.isBuffer(e.blob) ? e.blob : Buffer.from(e.blob)
            return rangeMaxCov(b, lo, hi, false) >= 0
          })
          .map((e: any) => ({ su: idByName.get(e.source)!, tv: idByName.get(e.target)!,
                       sx: e.start_x, sy: e.start_y, ex: e.end_x, ey: e.end_y }))
      } else {
        edges = filterEdges(relevantEdges([...idByName.keys()]), idByName)
      }
      lap('edges'); { const tot = TP.reduce((a, b) => a + b[1], 0); if (tot > 1000) console.log(`[ribbon] L${L} ${covered.length} nodes ${edges.length} edges ${tot} ms ` + TP.map(([k, v]) => `${k}=${v}`).join(' ')) }
      const nodes = covered.map(r => ({ id: r.id, name: r.name, x: r.x, y: r.y, a: r.a, r: r.r, frac: r.frac,
                                        inv: invIds.has(r.id) }))
      // エッジ逆位 = 両端ノードとも逆位(逆位区間内の辺)。invIds が空なら全 false。
      const edgesInv = invIds.size ? edges.map((e: any) => ({ ...e, inv: invIds.has(e.su) && invIds.has(e.tv) }))
                                   : edges
      res.json({ nodes, edges: edgesInv })
      return
    }
    if (hasHapcovSchema(d)) {
      const meta = d.prepare('SELECT n_hap FROM hapcov_meta').get() as { n_hap: number }
      const nHap = meta.n_hap
      const t = Math.max(1, Math.round(theta * 255))
      const validHaps = gids.filter(h => h >= 0 && h < nHap)
      type HapRow = { id: number; name: string; x: number; y: number; a: number; r: number; cov: Buffer }
      // bbox 有→空間索引で層 L ∩ 矩形のノードだけ、無→層全体。cov BLOB を JS で θ 判定。
      const allRows = (hasBbox
        ? (() => { const sp = spOf(); return d.prepare(
          `SELECT n.rowid AS id, n.node_name AS name, n.xCoord AS x, n.yCoord AS y,
                  n.angle AS a, n.radius AS r, nhc.cov
           FROM ${sp.from}
           CROSS JOIN nodes n ON n.rowid = rt.rowid
           JOIN node_hap_cov nhc ON nhc.node_rowid = rt.rowid`).all(...sp.params) })()
        : d.prepare(
          `SELECT n.rowid AS id, n.node_name AS name, n.xCoord AS x, n.yCoord AS y,
                  n.angle AS a, n.radius AS r, nhc.cov
           FROM nodes n JOIN node_hap_cov nhc ON nhc.node_rowid = n.rowid
           WHERE n.layer_index = ?`).all(L)) as HapRow[]
      const covered = allRows.filter(row => {
        const b = Buffer.isBuffer(row.cov) ? row.cov : Buffer.from(row.cov)
        return validHaps.some(h => b[h] >= t)
      })
      const idByName = new Map<string, number>(covered.map(r => [r.name, r.id]))
      // エッジ選択:
      //  edge_hap_cov 有 → mask で「実際に通過した辺」だけ（bit(mask,h)==1）＋両端がθを通過（idByName）。
      //    両端被覆ヒューリスティックが出す偽エッジ（chrY葉層 GRCh38 で 7.0%）を排除。spec §4b/§6.1。
      //  edge_hap_cov 無（未再生成DB）→ 従来の両端被覆ヒューリスティックにフォールバック。
      let edges: any[]
      if (idByName.size === 0) {
        edges = []
      } else if (hasEdgeHapCov(d)) {
        const covNames = [...idByName.keys()]
        const ph = covNames.map(() => '?').join(',')
        const erows: any[] = covNames.length === 0 ? [] : d.prepare(
          `SELECT e.source, e.target, ${edgeXYSelect(false)}, ehc.mask
           FROM edges e ${EDGE_NODE_JOIN}
           JOIN edge_hap_cov ehc ON ehc.edge_rowid = e.rowid
           WHERE e.layer_index = ? AND e.source IN (${ph})`).all(L, ...covNames) as any[]
        edges = erows
          .filter((e: any) => {
            if (!idByName.has(e.source) || !idByName.has(e.target)) return false   // θで消えた端点への辺は落とす
            const m = Buffer.isBuffer(e.mask) ? e.mask : Buffer.from(e.mask)
            return validHaps.some(h => (m[h >> 3] >> (h & 7)) & 1)                 // 実通過（bit=1）のみ
          })
          .map((e: any) => ({ su: idByName.get(e.source)!, tv: idByName.get(e.target)!,
                       sx: e.start_x, sy: e.start_y, ex: e.end_x, ey: e.end_y }))
      } else {
        edges = filterEdges(relevantEdges([...idByName.keys()]), idByName)
      }
      const nodes = covered.map(row => {
        const b = Buffer.isBuffer(row.cov) ? row.cov : Buffer.from(row.cov)
        const maxCov = validHaps.length > 0 ? Math.max(...validHaps.map(h => b[h])) : 0
        return { id: row.id, name: row.name, x: row.x, y: row.y, a: row.a, r: row.r, frac: maxCov / 255 }
      })
      res.json({ nodes, edges })
      return
    }
    // 旧スキーマ（node_group_cov テーブル。emit --path-groups の非既定出力）。bbox 有→空間索引で矩形に絞る。
    const ph = gids.map(() => '?').join(',')
    const nrows = (hasBbox
      ? (() => { const sp = spOf(); return d.prepare(
        `SELECT c.node_rowid AS id, n.node_name AS name, n.xCoord AS x, n.yCoord AS y,
                n.angle AS a, n.radius AS r, n.size AS bp, SUM(c.covered_bp) AS cov
         FROM ${sp.from}
         CROSS JOIN node_group_cov c ON c.node_rowid = rt.rowid
         JOIN nodes n ON n.rowid = c.node_rowid
         WHERE c.layer_index = ? AND c.group_id IN (${ph})
         GROUP BY c.node_rowid
         HAVING cov >= ? * bp`).all(...sp.params, L, ...gids, theta) })()
      : d.prepare(
        `SELECT c.node_rowid AS id, n.node_name AS name, n.xCoord AS x, n.yCoord AS y,
                n.angle AS a, n.radius AS r, n.size AS bp, SUM(c.covered_bp) AS cov
         FROM node_group_cov c JOIN nodes n ON n.rowid = c.node_rowid
         WHERE c.layer_index = ? AND c.group_id IN (${ph})
         GROUP BY c.node_rowid
         HAVING cov >= ? * bp`).all(L, ...gids, theta)) as any[]
    const idByName = new Map<string, number>(nrows.map(r => [r.name, r.id]))
    const edges = idByName.size === 0 ? [] : filterEdges(relevantEdges([...idByName.keys()]), idByName)
    const nodes = nrows.map((r: any) => ({
      id: r.id, name: r.name, x: r.x, y: r.y, a: r.a, r: r.r,
      frac: r.bp ? Math.min(1, r.cov / r.bp) : 0,
    }))
    res.json({ nodes, edges })
  } catch (e) { res.status(500).json({ error: String(e) }) }
}
pathsRouter.get('/ribbon', (req, res) => sendBg(req, res, 'ribbon'))   // 11-10: 専用の worker で（bgClient.ts）

// A-2 CNV: 選択ユニット(サンプル/ハプロタイプ)ごとの per-node コピー数を返す。
//   units=「lo:hi」(=各ユニットの contig_id レンジ, path_groups の gids min/max)をカンマ区切りで受ける。
//   各ユニットの contig レンジ→hap レンジへ写し(連続)、可視ノードの node_hap_mult blob から cn 合計
//   (サンプル=構成ハプロタイプの合計)。返り値 nodes=[{id,name,x,y,cns:[ユニット順の cn]}](cns 全0 のノードは除外)。
//   node_hap_mult は葉+flubble のみ格納なのでクラスタ層では自然に空。
export function cnvHandler(req: { query: any }, res: any): void {
  const { db, layer, units } = req.query as Record<string, string>
  if (!db || layer == null || !units) { res.status(400).json({ error: 'Missing params' }); return }
  const L = Number(layer)
  const unitRanges = String(units).split(',')
    .map(u => u.split(':').map(Number))
    .filter(a => a.length === 2 && a.every(Number.isFinite))
  if (unitRanges.length === 0) { res.json({ nodes: [], available: true }); return }
  const bx = ['x1', 'y1', 'x2', 'y2'].map(k => Number(req.query[k as keyof typeof req.query]))
  const hasBbox = bx.every(v => Number.isFinite(v))
  const [x1, y1, x2, y2] = bx
  try {
    const d = getDb(db)
    if (!hasNodeHapMult(d)) { res.json({ nodes: [], available: false }); return }
    const sp = hasBbox ? spatialSource(d, L, { x1, x2, y1, y2 }) : null
    const hapOf = contigToHap(d)
    const maxHapId = hapOf.length - 1
    const uHap = unitRanges.map(([lo, hi]) => {
      const clamp = (c: number) => (c >= 0 && c < hapOf.length ? hapOf[c] : (c < 0 ? 0 : maxHapId))
      return [clamp(Math.min(lo, hi)), clamp(Math.max(lo, hi))] as [number, number]
    })
    const nodes: { id: number; name: string; x: number; y: number; cns: number[] }[] = []
    if (multMinCn(d) > 1 && covKind(d) === 'hapcov1') {
      // 11-22 hapcov1: 通る hap は nc.ncov の hap 集合から（contig を経ない）、cn は node_hap_mult に無ければ 1
      const rows = (sp
        ? d.prepare(
          `SELECT n.rowid AS id, n.node_name AS name, n.xCoord AS x, n.yCoord AS y, ncc.hs AS hs, nhm.blob AS mb
           FROM ${sp.from} CROSS JOIN nodes n ON n.rowid = rt.rowid
           JOIN nc.ncov ncc ON ncc.node_rowid = rt.rowid
           LEFT JOIN node_hap_mult nhm ON nhm.node_rowid = rt.rowid
           WHERE n.kind IN (0, 2)`).all(...sp.params)
        : d.prepare(
          `SELECT n.rowid AS id, n.node_name AS name, n.xCoord AS x, n.yCoord AS y, ncc.hs AS hs, nhm.blob AS mb
           FROM nodes n JOIN nc.ncov ncc ON ncc.node_rowid = n.rowid
           LEFT JOIN node_hap_mult nhm ON nhm.node_rowid = n.rowid
           WHERE n.layer_index = ? AND n.kind IN (0, 2)`).all(L)) as any[]
      const fmt = covFmt(d); const H = covNHap(d)
      for (const r of rows) {
        const haps = decodeHs(r.hs, H)
        const st = r.mb == null ? null : listAll(fmt, Buffer.isBuffer(r.mb) ? r.mb : Buffer.from(r.mb), true)
        const m = new Map<number, number>(); if (st) st.ids.forEach((h, i) => m.set(h, st.vals[i]))
        const cns = uHap.map(([hlo, hhi]) => { let s = 0; for (const h of haps) if (h >= hlo && h <= hhi) s += m.get(h) ?? 1; return s })
        if (cns.some(c => c > 0)) nodes.push({ id: r.id, name: r.name, x: r.x, y: r.y, cns })
      }
      res.json({ nodes, available: true })
      return
    }
    if (multMinCn(d) > 1) {
      // 疎な形（11-21 x9）: 通る hap は node_contig_cov から、cn は node_hap_mult に無ければ 1。葉と flubble（kind 0/2）だけ
      const rows = (sp
        ? d.prepare(
          `SELECT n.rowid AS id, n.node_name AS name, n.xCoord AS x, n.yCoord AS y, ncc.blob AS cb, nhm.blob AS mb
           FROM ${sp.from} CROSS JOIN nodes n ON n.rowid = rt.rowid
           JOIN node_contig_cov ncc ON ncc.node_rowid = rt.rowid
           LEFT JOIN node_hap_mult nhm ON nhm.node_rowid = rt.rowid
           WHERE n.kind IN (0, 2)`).all(...sp.params)
        : d.prepare(
          `SELECT n.rowid AS id, n.node_name AS name, n.xCoord AS x, n.yCoord AS y, ncc.blob AS cb, nhm.blob AS mb
           FROM nodes n JOIN node_contig_cov ncc ON ncc.node_rowid = n.rowid
           LEFT JOIN node_hap_mult nhm ON nhm.node_rowid = n.rowid
           WHERE n.layer_index = ? AND n.kind IN (0, 2)`).all(L)) as any[]
      const fmt = covFmt(d)
      for (const r of rows) {
        const cb = Buffer.isBuffer(r.cb) ? r.cb : Buffer.from(r.cb)
        const mb = r.mb == null ? null : (Buffer.isBuffer(r.mb) ? r.mb : Buffer.from(r.mb))
        const { haps, cns: hc } = hapCnOf(fmt, cb, mb, hapOf)
        const cns = uHap.map(([hlo, hhi]) => { let s = 0; for (let i = 0; i < haps.length; i++) if (haps[i] >= hlo && haps[i] <= hhi) s += hc[i]; return s })
        if (cns.some(c => c > 0)) nodes.push({ id: r.id, name: r.name, x: r.x, y: r.y, cns })
      }
      res.json({ nodes, available: true })
      return
    }
    const rows = (sp
      ? d.prepare(
        `SELECT n.rowid AS id, n.node_name AS name, n.xCoord AS x, n.yCoord AS y, nhm.blob
         FROM ${sp.from} CROSS JOIN nodes n ON n.rowid = rt.rowid
         JOIN node_hap_mult nhm ON nhm.node_rowid = rt.rowid`).all(...sp.params)
      : d.prepare(
        `SELECT n.rowid AS id, n.node_name AS name, n.xCoord AS x, n.yCoord AS y, nhm.blob
         FROM node_hap_mult nhm JOIN nodes n ON n.rowid = nhm.node_rowid
         WHERE n.layer_index = ?`).all(L)) as any[]
    const rangeSumCn = rangeSumFn(covFmt(d))    // blob 形式の判定はループの外で 1 回
    for (const r of rows) {
      const b = Buffer.isBuffer(r.blob) ? r.blob : Buffer.from(r.blob)
      const cns = uHap.map(([hlo, hhi]) => rangeSumCn(b, hlo, hhi))
      if (cns.some(c => c > 0)) nodes.push({ id: r.id, name: r.name, x: r.x, y: r.y, cns })
    }
    res.json({ nodes, available: true })
  } catch (e) { res.status(500).json({ error: String(e) }) }
}
pathsRouter.get('/cnv', (req, res) => sendBg(req, res, 'cnv'))

// 配列表示モード: viewport 内の小さい葉(size<=maxsize bp)の塩基をノード内描画用に返す。
// 葉は nodes.size==配列長(bp)なので size で絞れる。maxsize=1 なら 1bp 葉のみ=base 1 文字。
// leaf_seq 無し DB は available=false。多すぎる場合は CAP で打ち切り(capped=true)。
pathsRouter.get('/leaf_bases', (req, res) => {
  const { db, layer, x1, y1, x2, y2, maxsize } = req.query as Record<string, string>
  if (!db || layer === undefined) { res.status(400).json({ error: 'Missing db or layer' }); return }
  const L = Number(layer)
  const ms = Math.max(1, Number(maxsize) || 1)
  const bx = [x1, y1, x2, y2].map(Number)
  const hasBbox = bx.every(v => Number.isFinite(v))
  const CAP = 4000
  try {
    const d = getDb(db)
    if (!hasLeafSeq(d)) { res.json({ bases: [], available: false }); return }
    const rows = (hasBbox
      ? (() => { const sp = spatialSource(d, L, { x1: bx[0], y1: bx[1], x2: bx[2], y2: bx[3] }); return d.prepare(
        `SELECT n.node_name AS name, ls.seq AS base
         FROM ${sp.from} CROSS JOIN nodes n ON n.rowid = rt.rowid
         JOIN leaf_seq ls ON ls.leaf_id = CAST(SUBSTR(n.node_name, 2) AS INTEGER)
         WHERE n.node_name LIKE 'n%' AND n.size <= ? LIMIT ?`)
        .all(...sp.params, ms, CAP + 1) })()
      : d.prepare(
        `SELECT n.node_name AS name, ls.seq AS base
         FROM nodes n JOIN leaf_seq ls ON ls.leaf_id = CAST(SUBSTR(n.node_name, 2) AS INTEGER)
         WHERE n.layer_index = ? AND n.node_name LIKE 'n%' AND n.size <= ? LIMIT ?`)
        .all(L, ms, CAP + 1)) as { name: string; base: string }[]
    const capped = rows.length > CAP
    res.json({ bases: (capped ? rows.slice(0, CAP) : rows), available: true, capped })
  } catch (e) { res.status(500).json({ error: String(e) }) }
})

// 参照座標(ref_bp)トラックのメタ: アンカーした参照キーと、そのコンティグ一覧(表示名・長さ)。
// contig_id は nodes.ref_contig_id と同じ空間。frontend は id→name/length で bp ラベルを整形する。
pathsRouter.get('/ref_contigs', (req, res) => {
  const { db } = req.query as Record<string, string>
  if (!db) { res.status(400).json({ error: 'Missing db' }); return }
  try {
    const d = getDb(db)
    const meta = d.prepare('SELECT ref_key, is_default FROM ref_meta LIMIT 1').get() as
      { ref_key: string; is_default: number } | undefined
    const contigs = d.prepare(
      'SELECT contig_id, ref_key, name, length_bp FROM ref_contigs ORDER BY contig_id').all() as any[]
    res.json({ ref_key: meta?.ref_key ?? null, contigs })
  } catch { res.json({ ref_key: null, contigs: [] }) }
})

// アノテーション辞書(band/region/track)を1回で返す。annotate.py 産の任意表。無い表は空配列(=graceful)。
// frontend は起動時に1回取得し、node_attr.band_id/region_class を色・名前へ解決する。
// アノテ辞書の所在（サイドカー `<db>.annot` 優先 → 主 DB）。
// ★node_annot の band_id / gene_cnt / region_class は **辞書の id** を指す。片方だけ差し替わると
//   黙って違う色・違う名前になる（split-brain）ので、id と辞書は同じ所から読む。
//   annotate は辞書をサイドカーへ同梱するので、在ればそちらが正。
function annotQual(d: any): string {
  for (const schema of ['an', '']) {
    try {
      d.prepare(`SELECT 1 FROM ${schema ? schema + '.' : ''}band_dict LIMIT 1`).get()
      return schema ? schema + '.' : ''
    } catch { /* 次 */ }
  }
  for (const schema of ['an', '']) {
    try {
      d.prepare(`SELECT 1 FROM ${schema ? schema + '.' : ''}region_dict LIMIT 1`).get()
      return schema ? schema + '.' : ''
    } catch { /* 次 */ }
  }
  return ''
}
pathsRouter.get('/annot_dicts', (req, res) => {
  const { db } = req.query as Record<string, string>
  if (!db) { res.status(400).json({ error: 'Missing db' }); return }
  const d = getDb(db)
  const q = (sql: string) => { try { return d.prepare(sql).all() as any[] } catch { return [] } }
  const one = (sql: string) => { try { return d.prepare(sql).get() as any } catch { return null } }
  // region_dict は新フォーマットで cx/cy/layer(goto 代表位置)を持つ。無い旧 DB は基本列にフォールバック。
  const AQ = annotQual(d)
  let regions = q(`SELECT region_id, name, ref_key, cx, cy, layer FROM ${AQ}region_dict ORDER BY region_id`)
  if (!regions.length) regions = q(`SELECT region_id, name, ref_key FROM ${AQ}region_dict ORDER BY region_id`)
  // annot_meta.max_gene_cnt があれば即返す(annotate が拡張時に書く)。無い旧 DB のみ MAX へフォールバック
  // するが、巨大 DB では node_annot 全走査(索引なし)が同期でイベントループを塞ぐ(stats.ts の maxima と同じ理由)
  // ため省略し 0(frontend は maxGeneCount<=1 を graceful に既定スケール扱い)。
  const metaGC = one(`SELECT value AS m FROM ${AQ}annot_meta WHERE key='max_gene_cnt'`)?.m
  const maxGeneCount = metaGC
    ?? (dbBytes(db) > HUGE_DB_BYTES ? 0 : (one(`SELECT MAX(gene_cnt) AS m FROM ${AQ}node_annot`)?.m ?? 0))
  res.json({
    bands: q(`SELECT band_id, contig_id, name, gie_stain FROM ${AQ}band_dict ORDER BY band_id`),
    regions,
    tracks: q(`SELECT track_id, kind, name, ref_key, source FROM ${AQ}track_dict ORDER BY track_id`),
    maxGeneCount,
  })
})

// 選択ノードの遺伝子特徴(サイドバー詳細)。新フォーマットは node_annot.gene_blob(per-node 詰め込み)を
// デコードして feature_dict と結合。旧レスポンス形状(feature_id/seg_start/seg_end/exonic/name/attrs/kind)を維持。
// blob = [u32 count] + count×(u32 fid, u32 seg_start, u32 seg_end, u8 exonic) (LE)。
pathsRouter.get('/node_features', (req, res) => {
  const { db, node } = req.query as Record<string, string>
  if (!db || !node) { res.status(400).json({ error: 'Missing db or node' }); return }
  try {
    const d = getDb(db)
    const row = d.prepare(
      'SELECT na.gene_blob AS blob FROM node_annot na JOIN nodes n ON n.rowid = na.node_rowid ' +
      'WHERE n.node_name = ? AND na.gene_blob IS NOT NULL LIMIT 1').get(node) as { blob: Buffer } | undefined
    if (!row || !row.blob || row.blob.length < 4) { res.json({ features: [] }); return }
    const buf = row.blob
    const cnt = buf.readUInt32LE(0)
    const feats: any[] = []
    let off = 4
    for (let i = 0; i < cnt && off + 13 <= buf.length; i++) {
      feats.push({
        feature_id: buf.readUInt32LE(off), seg_start: buf.readUInt32LE(off + 4),
        seg_end: buf.readUInt32LE(off + 8), exonic: buf.readUInt8(off + 12),
      })
      off += 13
    }
    const AQ = annotQual(d)
    const t = d.prepare(`SELECT track_id FROM ${AQ}track_dict WHERE kind='gene' LIMIT 1`).get() as { track_id: number } | undefined
    const tid = t ? t.track_id : null
    if (tid != null && feats.length) {
      const ph = feats.map(() => '?').join(',')
      const frows = d.prepare(
        `SELECT feature_id, name, attrs FROM ${AQ}feature_dict WHERE track_id=? AND feature_id IN (${ph})`
      ).all(tid, ...feats.map(f => f.feature_id)) as any[]
      const fmap = new Map(frows.map(r => [r.feature_id, r]))
      for (const f of feats) {
        const fr = fmap.get(f.feature_id)
        f.track_id = tid; f.name = fr?.name ?? String(f.feature_id); f.attrs = fr?.attrs ?? '{}'; f.kind = 'gene'
      }
    }
    feats.sort((a, b) => a.seg_start - b.seg_start)
    res.json({ features: feats })
  } catch { res.json({ features: [] }) }
})

// 遺伝子トラックの特徴一覧(名前＋参照座標 start/end/strand)。起動時に1回取得し、graph 上で ref_bp に
// 吸着して遺伝子名ラベルを重畳する(attrs JSON から座標を展開)。無い DB では空。
pathsRouter.get('/gene_features', (req, res) => {
  const { db } = req.query as Record<string, string>
  if (!db) { res.status(400).json({ error: 'Missing db' }); return }
  try {
    const d = getDb(db)
    const AQ = annotQual(d)
    // cx/cy/layer は新フォーマットの goto 代表レイアウト位置(ref_bp を全スキャンせず遺伝子へ移動する用)。
    // 無い旧 DB は基本列にフォールバック。
    let rows: any[]
    try {
      rows = d.prepare(
        `SELECT f.name, f.attrs, f.cx, f.cy, f.layer FROM ${AQ}feature_dict f ` +
        `JOIN ${AQ}track_dict t ON t.track_id = f.track_id WHERE t.kind = 'gene'`).all() as any[]
    } catch {
      rows = d.prepare(
        `SELECT f.name, f.attrs FROM ${AQ}feature_dict f ` +
        `JOIN ${AQ}track_dict t ON t.track_id = f.track_id WHERE t.kind = 'gene'`).all() as any[]
    }
    const genes = rows.map(r => {
      let a: any = {}; try { a = JSON.parse(r.attrs || '{}') } catch { /* skip */ }
      return { name: r.name, start: a.start, end: a.end, strand: a.strand, gtype: a.gene_type,
               chrom: a.chrom, cx: r.cx ?? null, cy: r.cy ?? null, layer: r.layer ?? null }
    }).filter(g => g.start != null && g.end != null)
    res.json({ genes })
  } catch { res.json({ genes: [] }) }
})

// 遺伝子名 → マージ exon 区間(番号付き, ref 座標)。viewer の exon/intron 塗り分け・番号・ジャンクション判定用。
pathsRouter.get('/gene_exons', (req, res) => {
  const { db, gene } = req.query as Record<string, string>
  if (!db || !gene) { res.status(400).json({ error: 'Missing db or gene' }); return }
  try {
    const _d = getDb(db)
    const AQ = annotQual(_d)
    const rows = _d.prepare(
      `SELECT ge.exon_no, ge.start, ge.end FROM ${AQ}gene_exons ge ` +
      `JOIN ${AQ}feature_dict f ON f.feature_id = ge.feature_id AND f.track_id = ge.track_id ` +
      `JOIN ${AQ}track_dict t ON t.track_id = ge.track_id ` +
      `WHERE t.kind = 'gene' AND f.name = ? ORDER BY ge.exon_no`).all(gene) as any[]
    res.json({ exons: rows })
  } catch { res.json({ exons: [] }) }
})

// ノード編集の DB 反映。body = { db, gestures: [{ names, cos, sin, tx, ty, dAngle }, ...] }（適用順）。
// 各 gesture は剛体変換 T: 点 p → (cos*px - sin*py + tx, sin*px + cos*py + ty)、angle += dAngle。
// names（選択したルート）を parent_name で子孫展開し、nodes(全層)・edges(境界考慮)・両R-tree を
// 1トランザクションで更新。radius/size/被覆は不変。DB は parent_name 列を持つもののみ編集可。
pathsRouter.post('/save_edits', (req, res) => {
  const { db, gestures } = req.body as { db?: string; gestures?: any[] }
  if (!db || !Array.isArray(gestures)) { res.status(400).json({ error: 'Missing db or gestures' }); return }
  if (gestures.length === 0) { res.json({ ok: true, nodes: 0 }); return }
  // 編集可能判定（parent_name 列の有無）
  try {
    getDb(db).prepare('SELECT parent_name FROM nodes LIMIT 1').get()
  } catch {
    res.status(409).json({ error: 'このDBは編集非対応です（nodes.parent_name が無い。emitter で再生成が必要）' }); return
  }

  let w: ReturnType<typeof getWritableDb> | null = null
  try {
    w = getWritableDb(db)
    // edges は座標を持たない（signed スキーマ）ので一切書き戻さない: ノードの中心/角度を剛体変換すれば
    // 端点(center ± r·(cosθ,sinθ) / 相手中心方向)は符号不変のまま自動追従する(T の適用と数式上一致)。
    // 空間索引（<db>.tiled）は書き戻す（下）。使える .tiled が無い DB は表示もできないので断る。
    const ti = tiledInfo(w)
    if (!ti) { res.status(409).json({ error: tiledProblem(w) ?? '.tiled が使えない' }); return }
    // 子孫展開の再帰を速くする索引（無ければ作成・冪等）
    w.exec('CREATE INDEX IF NOT EXISTS idx_nodes_parent ON nodes(parent_name)')
    w.exec('CREATE TEMP TABLE IF NOT EXISTS _edit_names(name TEXT PRIMARY KEY)')

    const clearNames = w.prepare('DELETE FROM _edit_names')
    // seed 名（JSON配列）から parent_name を辿って子孫名を集める（UNION で永続ノードの自己参照ループを終端）
    const fillNames = w.prepare(`
      WITH RECURSIVE dd(name) AS (
        SELECT value FROM json_each(?)
        UNION
        SELECT n.node_name FROM nodes n JOIN dd ON n.parent_name = dd.name)
      INSERT OR IGNORE INTO _edit_names(name) SELECT name FROM dd`)
    // nodes 幾何（xCoord/yCoord の RHS は SQLite が旧値で評価するので相互参照でも正しい）
    const updNodes = w.prepare(`
      UPDATE nodes SET
        xCoord = :cos*xCoord - :sin*yCoord + :tx,
        yCoord = :sin*xCoord + :cos*yCoord + :ty,
        angle  = angle + :dAngle
      WHERE node_name IN (SELECT name FROM _edit_names)`)
    // ── タイル索引（<db>.tiled）の書き戻し ──
    // nodes_t / edges_t は (layer, mkey, …) が主キーの clustered 表で、mkey は中心座標のタイル。
    // ノードが動くとタイルも変わりうるので、旧座標から旧 mkey を出し、その行を新 mkey・新座標で書き換える
    // （WITHOUT ROWID 表の PK 列の UPDATE は SQLite が消して入れ直す）。辺の端点行は端点ノードの
    // タイルに置いてあり (ex,ey)=端点ノードの中心なので、同じ旧タイルから引いて同様に書き換える。
    // 半径は不変なので nodes_big の所属は変わらない。
    const oldGeom = w.prepare(`
      SELECT n.rowid AS id, n.layer_index AS L, n.xCoord AS x, n.yCoord AS y, n.radius AS r
      FROM nodes n WHERE n.node_name IN (SELECT name FROM _edit_names)`)
    const updTiledNode = w.prepare(`
      UPDATE tl.nodes_t SET mkey = :nk,
        x = (SELECT xCoord FROM nodes WHERE rowid = :id), y = (SELECT yCoord FROM nodes WHERE rowid = :id),
        ang = (SELECT angle FROM nodes WHERE rowid = :id)
      WHERE layer = :L AND mkey = :ok AND id = :id`)
    const updTiledBig = w.prepare(`
      UPDATE tl.nodes_big SET
        x = (SELECT xCoord FROM nodes WHERE rowid = :id), y = (SELECT yCoord FROM nodes WHERE rowid = :id),
        ang = (SELECT angle FROM nodes WHERE rowid = :id)
      WHERE layer = :L AND id = :id`)
    const updTiledEdges = w.prepare(`
      UPDATE tl.edges_t SET mkey = :nk,
        ex = (SELECT xCoord FROM nodes WHERE rowid = :id), ey = (SELECT yCoord FROM nodes WHERE rowid = :id)
      WHERE layer = :L AND mkey = :ok AND ((side = 0 AND src_id = :id) OR (side = 1 AND tgt_id = :id))`)
    const tileKey = (L: number, x: number, y: number): bigint => {
      const g = ti.g[L], n = 1 << g
      const cl = (v: number) => Math.max(0, Math.min(n - 1, Math.floor(v * n)))
      return morton(cl(x), cl(y))
    }
    let totalNodes = 0
    const apply = w.transaction((gs: any[]) => {
      for (const g of gs) {
        const names: string[] = Array.isArray(g?.names) ? g.names.filter((s: any) => typeof s === 'string') : []
        const p = { cos: Number(g?.cos), sin: Number(g?.sin), tx: Number(g?.tx), ty: Number(g?.ty), dAngle: Number(g?.dAngle) }
        if (names.length === 0) continue
        if (![p.cos, p.sin, p.tx, p.ty, p.dAngle].every(Number.isFinite)) continue
        clearNames.run()
        fillNames.run(JSON.stringify(names))
        // ★タイル索引は旧座標が要るので、nodes を書き換える**前**に旧幾何を読み、書き換え後に適用する
        const olds = oldGeom.all() as { id: number; L: number; x: number; y: number; r: number }[]
        totalNodes += updNodes.run(p).changes
        for (const o of olds) {
          if (o.L < 0 || o.L >= ti.g.length) continue
          const nx = p.cos * o.x - p.sin * o.y + p.tx, ny = p.sin * o.x + p.cos * o.y + p.ty
          const ok = tileKey(o.L, o.x, o.y), nk = tileKey(o.L, nx, ny)
          const tw = 1 / (1 << ti.g[o.L])
          if (o.r > tw / 2) updTiledBig.run({ id: o.id, L: o.L })
          else updTiledNode.run({ id: o.id, L: o.L, ok, nk })
          updTiledEdges.run({ id: o.id, L: o.L, ok, nk })
        }
      }
    })
    apply(gestures)
    res.json({ ok: true, nodes: totalNodes })
  } catch (e) {
    res.status(500).json({ error: String(e) })
  } finally {
    if (w) { try { w.close() } catch {} }
  }
})

// 葉(base 節点)の塩基配列。node_name 'n<id>' の id で leaf_seq を直引き(層非依存 1葉1行)。
// 巨大配列(chrY 最大 2.77Mbp)対策で既定は先頭 SEQ_CAP まで返し、full=1 で全長。
// leaf_seq 表の無い DB(--emit-seq 未指定)や葉でない node は available/seq=null で graceful。
const SEQ_CAP = 100000
pathsRouter.get('/leaf_seq', (req, res) => {
  const { db, name, full } = req.query as Record<string, string>
  if (!db || !name) { res.status(400).json({ error: 'Missing db or name' }); return }
  try {
    const d = getDb(db)
    if (!hasLeafSeq(d)) { res.json({ available: false, name, seq: null }); return }
    // 葉のみ配列を持つ。node_name は 'n<original_id>' (S/G クラスタは配列なし)。
    const m = /^n(\d+)$/.exec(name)
    if (!m) { res.json({ available: true, name, leaf: false, seq: null }); return }
    const leafId = Number(m[1])
    const row = d.prepare('SELECT seq FROM leaf_seq WHERE leaf_id = ?').get(leafId) as { seq: string } | undefined
    if (!row) { res.json({ available: true, name, leaf: true, leaf_id: leafId, len: 0, seq: null }); return }
    const len = row.seq.length
    const truncated = full !== '1' && len > SEQ_CAP
    res.json({
      available: true, name, leaf: true, leaf_id: leafId, len,
      seq: truncated ? row.seq.slice(0, SEQ_CAP) : row.seq,
      truncated,
    })
  } catch (e) { res.status(500).json({ error: String(e) }) }
})

// ノードを通るパスの一覧（11-11。右パネルのノードの詳細）: node_contig_cov の blob から contig を取り出し、ハプロタイプごとにまとめる。
//   copies は node_hap_mult があればそのハプロタイプの通過回数。GET /api/node_paths?db&id=<node rowid>
// 11-25（api_level 4）: &ori=1 で株ごとの通過の向き（travNodeOri、.trav・.xtiles。無い DB は ori を出さない）、&reads=1 でリードの本数とサンプル別の内訳（.reads の転置索引。葉だけ）
pathsRouter.get('/node_paths', async (req, res) => {
  const { db, id, ori, reads } = req.query as Record<string, string>
  const rid = Number(id)
  if (!db || !Number.isFinite(rid)) { res.status(400).json({ error: 'Missing db/id' }); return }
  try {
    const d = getDb(db)
    if (!hasContigcovSchema(d) || !covKind(d)) { res.json({ haps: [], total: 0, available: false }); return }
    // 11-25: パスの無いグラフ（ecoli50np）は索引の表はあっても contig_dict が空。通る株の節を出さないので available=false
    try { if (!d.prepare('SELECT 1 FROM contig_dict LIMIT 1').get()) { res.json({ haps: [], total: 0, available: false }); return } } catch { /* 表が無ければ下で例外 */ }
    const fmt = covFmt(d)
    let ids: number[]
    if (covKind(d) === 'hapcov1') {
      // 11-22 hapcov1: hap 集合と、通る hap ごとの区間表（主 contig）＋2 本目以降の contig
      ids = nodeContigs(d, rid)
      if (!ids.length && !d.prepare('SELECT 1 FROM nc.ncov WHERE node_rowid = ?').get(rid)) { res.json({ haps: [], total: 0, available: true }); return }
    } else {
      const row = d.prepare('SELECT blob FROM node_contig_cov WHERE node_rowid = ?').get(rid) as { blob: Buffer } | undefined
      if (!row) { res.json({ haps: [], total: 0, available: true }); return }
      ids = listAll(fmt, Buffer.isBuffer(row.blob) ? row.blob : Buffer.from(row.blob), true).ids
    }
    const dict = new Map<number, { sample: string; haplotype: string; contig: string }>()
    if (ids.length) {
      const st = d.prepare('SELECT contig_id AS id, sample, haplotype, contig FROM contig_dict WHERE contig_id = ?')
      for (const cid of ids.slice(0, 5000)) { const r = st.get(cid) as any; if (r) dict.set(cid, r) }
    }
    let mult: Map<number, number> | null = null
    try {
      const m = d.prepare('SELECT blob FROM node_hap_mult WHERE node_rowid = ?').get(rid) as { blob: Buffer } | undefined
      if (m) { const L = listAll(fmt, Buffer.isBuffer(m.blob) ? m.blob : Buffer.from(m.blob), true); mult = new Map(L.ids.map((h, i) => [h, L.vals[i]])) }
    } catch { /* node_hap_mult 無し */ }
    const c2h = contigToHap(d)
    // 疎な形（11-21 x9）: 葉と flubble のノードでは、格納の無い通る hap の cn は 1
    let multDefault = 0
    if (multMinCn(d) > 1) {
      const k = d.prepare('SELECT kind FROM nodes WHERE rowid = ?').get(rid) as { kind: number } | undefined
      if (k && (k.kind === 0 || k.kind === 2)) { multDefault = 1; if (!mult) mult = new Map() }
    }
    const by = new Map<string, { hap: string; sample: string; contigs: string[]; copies?: number }>()
    for (const cid of ids) {
      const r = dict.get(cid); if (!r) continue
      const key = r.haplotype || r.sample
      let e = by.get(key); if (!e) { e = { hap: key, sample: r.sample, contigs: [] }; by.set(key, e)
        const h = cid < c2h.length ? c2h[cid] : -1; if (mult && h >= 0 && mult.has(h)) e.copies = mult.get(h)
        else if (mult && h >= 0 && multDefault) e.copies = multDefault }
      e.contigs.push(r.contig)
    }
    const haps: any[] = [...by.values()].sort((a, b) => a.hap.localeCompare(b.hap))
    const out: any = { haps, total: ids.length, available: true }
    const nm = (ori === '1' || reads === '1') ? (d.prepare('SELECT node_name FROM nodes WHERE rowid = ?').get(rid) as { node_name: string } | undefined)?.node_name : undefined
    if (nm) out.name = nm
    if (ori === '1' && nm) {
      const r = await callTrav('nodeori', { db, name: nm })
      if (r.status === 200 && r.json && Array.isArray(r.json.haps)) {
        // .trav の株の名前（GRCh38#0）と contig_dict の名前（GRCh38）を同じ規則で突き合わせる（frontend/src/components/hapKey.ts と同じ候補）
        const cands = (h: string) => { const noHap = h.replace(/#\d+$/, ''), sample = h.split('#')[0]; return [...new Set([h, noHap, sample, sample.replace(/\.\d+$/, '')])] }
        const keyOf = new Map<string, any>(); for (const h of haps) keyOf.set(h.hap, h)
        for (const o of r.json.haps as { hap: string; ori: number[] }[]) { const c = cands(o.hap).find(k => keyOf.has(k)); if (c) { const e = keyOf.get(c); if (!e.ori) e.ori = o.ori; else e.ori = e.ori.concat(o.ori) } }
        out.oriKind = r.json.kind; if (r.json.note) out.oriNote = r.json.note
      } else out.oriNote = r.json?.error ? String(r.json.error) : '向きを出せない'
    }
    if (reads === '1') {
      const m = nm ? /^n(\d+)$/.exec(nm) : null
      const RS = m ? readsSourceFor(path.join(getDbDir(), path.basename(db))) : null
      if (!nm) out.reads = null
      else if (!m) out.reads = { leaf: false }
      else if (!RS) out.reads = null
      else {
        const al = RS.nodeAlnIds(Number(m[1])); const by: Record<string, number> = {}
        for (const a of al) { const sn = RS.sampleOf(a); const k = RS.sampleName.get(sn) ?? (sn >= 0 ? `#${sn}` : '?'); by[k] = (by[k] || 0) + 1 }
        out.reads = { leaf: true, n: al.length, bySample: by }
      }
    }
    res.json(out)
  } catch (e) { res.status(500).json({ error: String(e) }) }
})

// 11-26（段階 3、api_level 6）: 辺を調べる。GET /api/edge_info?db&layer&source&target（両端の名前と層。rowid は DB を作り直すと変わるので使わない）
pathsRouter.get('/edge_info', (req, res) => {
  const q = req.query as Record<string, string>; if (!q.db || !q.source || !q.target || q.layer == null) { res.status(400).json({ error: 'db・layer・source・target が要る' }); return }
  try { const T0 = Date.now(); const r = edgeInfo(getDb(q.db), q.db, q); if (r.error) { res.status(404).json(r); return } r.ms = Date.now() - T0; res.json(r) } catch (e) { res.status(500).json({ error: String(e) }) }
})

// 11-26（段階 4、api_level 7）: 2 つの配列の比較（minimap2）。POST /api/compare { db, a, b, orient, shared }
pathsRouter.post('/compare', async (req, res) => {
  try { const r = await compare(req.body); res.status(r.status).json(r.json) } catch (e) { res.status(500).json({ error: String(e) }) }
})

