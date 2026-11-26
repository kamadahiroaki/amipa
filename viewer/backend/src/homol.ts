// 相同な組のサイドカー `<db>.homol`（prep/amipa_prep/homol.py 産、形式 homol-v4。db.ts が hm として ATTACH）。
//
// 画面の Homology（既定 OFF）が、いま描いている層の、画面に端点がある組だけを引く。
//   links_t(layer, mkey, lid, side, ...) は 1 本を両端のタイルにそれぞれ 1 行（side 0/1）持ち、主キー順に clustered。
//   mkey は .tiled と同じ格子 g_L の Morton キーなので、矩形 → Z-order の範囲（tiled.ts の zranges）→ CROSS JOIN で
//   範囲ごとに 1 回の索引降下＋順読みで済む（.tiled の edges_t と同じ形。1 要求の読みは範囲の本数と行の上限で抑える）。
//   端点は点（半径なし）なので余白のタイルは要らない（margin 0）。
//
// 使わない条件（/api/homol は available:false と理由を返し、画面はボタンを押せない形にする）:
//   ・<db>.homol が無い / 開けない / meta.format が homol-v4 でない
//   ・meta.tiled_size が今の <db>.tiled の大きさと違う（.tiled を作り直した後で、mkey・座標が合わない）
import fs from 'fs'
import type Database from 'better-sqlite3'
import { zranges, rangesCte, rangesParams } from './tiled'
import type { JobCtx, JobResult } from './dbJobs'

export const HOMOL_FORMAT = 'homol-v4'
export const HOMOL_REBUILD_HINT = '相同な組の索引を作り直してください: amipa prep upgrade --only homol --out <バンドル>'

export interface HomolInfo {
  ok: boolean
  reason?: string                         // ok=false のときの理由（画面のツールチップに出す）
  why?: 'none' | 'broken' | 'stale'
  k?: number
  minScore?: number
  links?: number
  layers?: Record<number, { g: number; links: number }>
}

const cache = new WeakMap<object, HomolInfo>()

function attachedFile(d: Database.Database, name: string): string | null {
  try {
    const r = d.prepare('SELECT file FROM pragma_database_list WHERE name=?').get(name) as { file: string } | undefined
    return r?.file || null
  } catch { return null }
}

/** この接続で .homol が使えるか（接続ごとに 1 回だけ調べる） */
export function homolInfo(d: Database.Database): HomolInfo {
  const hit = cache.get(d); if (hit) return hit
  let info: HomolInfo
  const file = attachedFile(d, 'hm')
  if (!file) info = { ok: false, why: 'none', reason: 'この DB には相同な組の索引（<db>.homol）が無い。DB を作るときに --homol を渡すか、あとから amipa prep upgrade --only homol で足せる' }
  else {
    try {
      const meta = new Map<string, any>()
      for (const r of d.prepare('SELECT key, value FROM hm.meta').all() as { key: string; value: string }[]) {
        try { meta.set(r.key, JSON.parse(r.value)) } catch { meta.set(r.key, r.value) }
      }
      const fmt = meta.get('format')
      if (fmt !== HOMOL_FORMAT) info = { ok: false, why: 'broken', reason: `相同な組の索引 <db>.homol の形式が違う（${fmt ?? '不明'}。この viewer は ${HOMOL_FORMAT} だけを読む）。${HOMOL_REBUILD_HINT}` }
      else {
        const tf = attachedFile(d, 'tl')
        let tsize = -1; try { if (tf) tsize = fs.statSync(tf).size } catch { /* */ }
        const want = Number(meta.get('tiled_size'))
        if (!tf || tsize < 0) info = { ok: false, why: 'broken', reason: '空間索引（<db>.tiled）が無いので相同な組を表示できない' }
        else if (!(want === tsize)) info = { ok: false, why: 'stale', reason: `相同な組の索引 <db>.homol が今の空間索引 <db>.tiled と合わない（作った時の .tiled は ${want} バイト、今は ${tsize} バイト）。${HOMOL_REBUILD_HINT}` }
        else {
          const layers: Record<number, { g: number; links: number }> = {}
          for (const r of d.prepare('SELECT layer, g, links FROM hm.layers').all() as { layer: number; g: number; links: number }[])
            layers[r.layer] = { g: r.g, links: r.links }
          info = { ok: true, k: Number(meta.get('k')), minScore: Number(meta.get('min_score')), links: Number(meta.get('links')), layers }
        }
      }
    } catch (e) {
      info = { ok: false, why: 'broken', reason: `相同な組の索引 <db>.homol が読めない（${String((e as Error).message ?? e)}）。${HOMOL_REBUILD_HINT}` }
    }
  }
  cache.set(d, info)
  return info
}

// 1 要求の上限。cap = 返す本数（強い順）。scan = 読む生の行の上限（1 本は両端で最大 2 行）。
export const HOMOL_CAP_DEFAULT = 2000
export const HOMOL_CAP_MAX = 20000
export const HOMOL_SCAN_MAX = (() => {
  const v = Number(process.env.AMIPA_HOMOL_SCAN)
  return Number.isFinite(v) && v > 0 ? v : 60000
})()

export interface HomolJob {
  kind: 'homol'
  db: string
  layer: number
  x1: number; x2: number; y1: number; y2: number
  cap: number
}

// 返す 1 本（a = side 0 の端、b = side 1 の端に揃える）。短い鍵で送る
export interface HomolLink {
  lid: number
  a: number; b: number           // 本体の rowid
  an: string; bn: string         // 名前
  ax: number; ay: number; bx: number; by: number
  ori: number                    // 0 同じ向き、1 逆相補
  best: number; up: number       // best と、それが何層下から来たか
  score: number; m: number; frac: number
}

const SEL = 'h.lid AS lid, h.side AS side, h.id AS id, h.oid AS oid, h.x AS x, h.y AS y, h.ox AS ox, h.oy AS oy, ' +
  'h.name AS name, h.oname AS oname, h.ori AS ori, h.best AS best, h.best_up AS up, h.score AS score, h.m AS m, h.frac AS frac'

export function buildHomolSql(nRanges: number): string {
  return `${rangesCte(nRanges)}
  SELECT ${SEL}
  FROM rg CROSS JOIN hm.links_t h ON h.layer=? AND h.mkey BETWEEN rg.a AND rg.b
  WHERE h.x>=? AND h.x<=? AND h.y>=? AND h.y<=?`
}

export function homolViewport(d: Database.Database, job: HomolJob, ctx: JobCtx): JobResult {
  const t0 = process.hrtime.bigint()
  const info = homolInfo(d)
  if (!info.ok) return { payload: { available: false, reason: info.reason, why: info.why }, rows: 0, layer: job.layer }
  const L = job.layer
  const cap = Math.max(1, Math.min(HOMOL_CAP_MAX, Math.floor(job.cap) || HOMOL_CAP_DEFAULT))
  const lay = info.layers?.[L]
  const base = { available: true, layer: L, cap, min_score: info.minScore }
  if (!lay || lay.links === 0) return { payload: { ...base, links: [], seen: 0, thinned: false, partial: false }, rows: 0, layer: L }
  const rg = zranges(job.x1, job.x2, job.y1, job.y2, lay.g, 0)
  const stmt = d.prepare(buildHomolSql(rg.length))
  const params = [...rangesParams(rg), L, job.x1, job.x2, job.y1, job.y2]
  // 行を流して lid で重複を除く（SQL で ORDER BY / GROUP BY すると 1 行目の前に全部終わり、中断が効かない）
  const byLid = new Map<number, HomolLink>()
  ctx.setPhase?.(1)
  const g = ctx.fold(stmt, params, (r: any) => {
    if (byLid.has(r.lid)) return
    const s0 = r.side === 0
    byLid.set(r.lid, {
      lid: r.lid,
      a: s0 ? r.id : r.oid, b: s0 ? r.oid : r.id,
      an: s0 ? r.name : r.oname, bn: s0 ? r.oname : r.name,
      ax: s0 ? r.x : r.ox, ay: s0 ? r.y : r.oy, bx: s0 ? r.ox : r.x, by: s0 ? r.oy : r.y,
      ori: r.ori, best: r.best, up: r.up, score: r.score, m: r.m, frac: r.frac,
    })
  }, { rawCap: HOMOL_SCAN_MAX, exemptTime: false })
  let links = [...byLid.values()]
  const seen = links.length
  const thinned = seen > cap
  if (thinned) { links.sort((p, q) => q.best - p.best); links = links.slice(0, cap) }
  const partial = g.truncated && g.reason === 'rows'   // 読む行の上限に当たった（強い順は読めた範囲の中で）
  const ms = Number(process.hrtime.bigint() - t0) / 1e6
  return {
    payload: { ...base, links, seen, thinned: thinned || partial, partial, ranges: rg.length, rows: g.rows, ms: +ms.toFixed(1) },
    rows: g.rows, ms, layer: L,
    truncated: g.truncated && g.reason !== 'rows' ? g.reason : null,   // cancel / time は不完全（画面は採用しない）
  }
}
