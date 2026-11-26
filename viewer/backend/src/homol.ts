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

// 1 要求の上限。cap = 返す本数（強い順）。scan = 1 回目に読む行（＝組）の上限。
// 11-27: 全ゲノムの粗い層は 1 層 10 万本近く（L0 99,592 本・次数の中央値 208）になったので、全景が全部読める 200,000 に。
//   以前は 60,000 で、1 本 2 行を数えていたため全景の L0〜L4 が毎回上限に当たり、Z-order で先に来る場所の組だけから選んでいた
export const HOMOL_CAP_DEFAULT = 2000
export const HOMOL_CAP_MAX = 20000
export const HOMOL_SCAN_MAX = (() => {
  const v = Number(process.env.AMIPA_HOMOL_SCAN)
  return Number.isFinite(v) && v > 0 ? v : 200000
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

// 1 本は両端のタイルに 1 行ずつある。矩形に入る行のうち、side 0 の行と「相手の端が矩形の外にある」side 1 の行だけを返すと、
// 矩形に端がある組がちょうど 1 行ずつになる（JS で重複を除かなくてよく、読む行の上限も組の数で効く）
const ONE_ROW = 'AND (h.side=0 OR NOT (h.ox>=? AND h.ox<=? AND h.oy>=? AND h.oy<=?))'
// 1 回目: best と鍵だけ（強い順の閾値を決める）。2 回目: best が閾値以上の行だけ全部の欄を（SQLite の中で絞るので JS に来るのは cap 本前後）
const SEL_FULL = 'h.lid, h.side, h.id, h.oid, h.x, h.y, h.ox, h.oy, h.name, h.oname, h.ori, h.best, h.best_up, h.score, h.m, h.frac'

export function buildHomolSql(nRanges: number, sel: string, extra = ''): string {
  return `${rangesCte(nRanges)}
  SELECT ${sel}
  FROM rg CROSS JOIN hm.links_t h ON h.layer=? AND h.mkey BETWEEN rg.a AND rg.b
  WHERE h.x>=? AND h.x<=? AND h.y>=? AND h.y<=? ${ONE_ROW}${extra}`
}

/** 配列の k 番目に大きい値（k は 1 から）。並べ替えずに選ぶ（quickselect） */
function kthLargest(a: Float64Array, k: number): number {
  let lo = 0, hi = a.length - 1; const t = k - 1
  while (lo < hi) {
    const piv = a[(lo + hi) >> 1]; let i = lo, j = hi
    while (i <= j) { while (a[i] > piv) i++; while (a[j] < piv) j--; if (i <= j) { const x = a[i]; a[i] = a[j]; a[j] = x; i++; j-- } }
    if (t <= j) hi = j; else if (t >= i) lo = i; else return a[t]
  }
  return a[t]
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
  const rect = [job.x1, job.x2, job.y1, job.y2]
  const params = [...rangesParams(rg), L, ...rect, ...rect]
  const done = (links: HomolLink[], seen: number, thinned: boolean, partial: boolean, rows: number, truncated: string | null) => {
    const ms = Number(process.hrtime.bigint() - t0) / 1e6
    return { payload: { ...base, links, seen, thinned: thinned || partial, partial, ranges: rg.length, rows, ms: +ms.toFixed(1) }, rows, ms, layer: L, truncated }
  }
  // 1 回目: 矩形の組の best と鍵だけを流す（SQL で ORDER BY すると 1 行目の前に全部終わり、中断が効かない）
  ctx.setPhase?.(1)
  const s1 = d.prepare(buildHomolSql(rg.length, 'h.best, h.mkey')).raw(true).safeIntegers(true)
  let bests = new Float64Array(1024); let n = 0; let lastKey = 0n
  const g1 = ctx.fold(s1, params, (r: [number, bigint]) => {
    if (n === bests.length) { const x = new Float64Array(n * 2); x.set(bests); bests = x }
    bests[n++] = Number(r[0]); lastKey = r[1]
  }, { rawCap: HOMOL_SCAN_MAX })
  if (g1.truncated && g1.reason !== 'rows') return done([], n, false, true, g1.rows, g1.reason)   // cancel / time は不完全（画面は採用しない）
  const partial = g1.truncated   // 読む行の上限に当たった（強い順は読めた範囲の中で）
  const seen = n
  const thinned = seen > cap
  const thr = thinned ? kthLargest(bests.subarray(0, n), cap) : -Infinity
  // 2 回目: 閾値以上の行だけ全部の欄を。範囲は昇順に流れるので、partial のときは 1 回目が読んだ所（mkey <= 最後の鍵）までに止める
  //   （止めないと、閾値で絞って返る行が少ないまま矩形の残りを全部読みに行く＝読みの上限が効かない）
  ctx.setPhase?.(2)
  const extra = (thinned ? ' AND h.best>=?' : '') + (partial ? ' AND h.mkey<=?' : '')
  const p2: any[] = [...params]; if (thinned) p2.push(thr); if (partial) p2.push(lastKey)
  const s2 = d.prepare(buildHomolSql(rg.length, SEL_FULL, extra)).raw(true)
  let links: HomolLink[] = []
  const g2 = ctx.fold(s2, p2, (r: any[]) => {
    const s0 = r[1] === 0
    links.push({
      lid: r[0],
      a: s0 ? r[2] : r[3], b: s0 ? r[3] : r[2],
      an: s0 ? r[8] : r[9], bn: s0 ? r[9] : r[8],
      ax: s0 ? r[4] : r[6], ay: s0 ? r[5] : r[7], bx: s0 ? r[6] : r[4], by: s0 ? r[7] : r[5],
      ori: r[10], best: r[11], up: r[12], score: r[13], m: r[14], frac: r[15],
    })
  }, { rawCap: Math.max(cap * 4, 1000) })   // 閾値と同じ値が多いときの歯止め（足りない分は強い順の外側の同値）
  if (g2.truncated && g2.reason !== 'rows') return done([], seen, thinned, true, g1.rows + g2.rows, g2.reason)
  if (links.length > cap) { links.sort((p, q) => q.best - p.best); links = links.slice(0, cap) }   // 閾値と同じ値の組・partial のとき
  return done(links, seen, thinned, partial, g1.rows + g2.rows, null)
}
