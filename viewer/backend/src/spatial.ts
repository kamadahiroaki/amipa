// 空間索引の**共通の入口**。「層 L・矩形 rect（・hap 絞り込み sel）に重なるノード集合」を
// 1 つの部分問い合わせ `(...) rt` として返し、呼び側は `rt.rowid` で nodes や被覆表を引く。
//
// 実体は `<db>.tiled`（tl）の Z-order clustered 表 nodes_t/nodes_big。矩形 → Z 範囲（数十本）→ 順読み。
// hap マスク hm0.. も辺の hb/rs もこの表に焼き込み済み（v4）。（11-17: 旧 DB 用の nodes_rtree 経路は外した）
// 部分問い合わせが返す列:
//   rowid, min_layer, max_layer, min_x, max_x, min_y, max_y, cx, cy, rad, ang, nm, tx, tk, tf, ta, tb, im0, im1
//
// ★呼び側は必ず `FROM ${sp.from} CROSS JOIN nodes n ON n.rowid = rt.rowid` の向きで書く。
//   CROSS JOIN で結合順を固定しないと WG（nodes 2 億行）でプランナが nodes を外側に選び 10 分超になる
//   （nodeQuery.ts rtreeFrom 時代の実測）。tiled の部分問い合わせは UNION ALL の複合なのでコルーチンとして
//   外側で走り、`LIMIT` は行を引き出した分で止まる（＝件数プローブの早期終了もそのまま効く）。
import type Database from 'better-sqlite3'
import { tiledInfo, zranges, rangesCte, rangesParams, tiledProblem, type TiledInfo } from './tiled'
import { maskWhere, type Selection } from './hapidx'
import { hasTiledX, hasTiledXInv, tiledXInvWords } from './db'

export interface Rect { x1: number; x2: number; y1: number; y2: number }
export interface SpatialSource {
  /** `FROM ${from}` に置く。別名は rt（引数 alias で変更可） */
  from: string
  params: any[]
}

/** この層でタイル経路が使えるか（サイドカーがあり、層の格子が定義されている） */
export function tiledFor(d: Database.Database, L: number): TiledInfo | null {
  const ti = tiledInfo(d)
  return ti && L >= 0 && L < ti.g.length ? ti : null
}

const T_COLS = (a: string) =>
  `${a}.id AS rowid, ${a}.layer AS min_layer, ${a}.layer AS max_layer,
   ${a}.x-${a}.r AS min_x, ${a}.x+${a}.r AS max_x, ${a}.y-${a}.r AS min_y, ${a}.y+${a}.r AS max_y,
   ${a}.x AS cx, ${a}.y AS cy, ${a}.r AS rad, ${a}.ang AS ang, ${a}.name AS nm`
const T_RECT = (a: string) => `${a}.x+${a}.r>=? AND ${a}.x-${a}.r<=? AND ${a}.y+${a}.r>=? AND ${a}.y-${a}.r<=?`

/**
 * 層 L・矩形 rect・絞り込み sel に重なるノードの部分問い合わせ。
 * 使える `.tiled` が無い DB・格子の無い層では例外（黙って別の経路に落ちない）。
 * sel のマスク語は `.tiled` の meta から組むので（hapidx.ts buildSelection）、語数は必ず揃う。
 */
export function spatialSource(d: Database.Database, L: number, rect: Rect,
                              sel: Selection | null = null, alias = 'rt'): SpatialSource {
  const ti = tiledFor(d, L)
  if (!ti) throw new Error(tiledInfo(d) ? `層 ${L} は .tiled の格子に無い（0..${tiledInfo(d)!.g.length - 1}）` : (tiledProblem(d) ?? '.tiled が使えない'))
  const rg = zranges(rect.x1, rect.x2, rect.y1, rect.y2, ti.g[L])
  const mw = sel ? maskWhere('n', sel) : { sql: '', params: [] as bigint[] }
  // 11-12: <db>.tiledx（tq）があれば合意座標の列も（同じ鍵の連続した読み）。無ければ NULL
  const tx = hasTiledX(d)
  const inv = tx && hasTiledXInv(d)
  const xs = (tx ? ', q.tx AS tx, q.tk AS tk, q.tf AS tf, q.ta AS ta, q.tb AS tb' : ', NULL AS tx, NULL AS tk, NULL AS tf, NULL AS ta, NULL AS tb') + (inv ? Array.from({ length: Math.max(2, tiledXInvWords(d)) }, (_, i) => `, q.im${i} AS im${i}`).join('') : ', NULL AS im0, NULL AS im1')   // 11-20: 語数は DB による
  const xj = (mk: string) => tx ? ` LEFT JOIN tq.nx q ON q.layer=n.layer AND q.mkey=${mk} AND q.id=n.id` : ''
  const from = `(${rangesCte(rg.length)}
    SELECT ${T_COLS('n')}, n.mkey AS mk${xs}
    FROM rg CROSS JOIN tl.nodes_t n ON n.layer=? AND n.mkey BETWEEN rg.a AND rg.b${xj('n.mkey')}
    WHERE ${T_RECT('n')}${mw.sql}
    UNION ALL
    SELECT ${T_COLS('n')}, -1 AS mk${xs}
    FROM tl.nodes_big n${xj('-1')}
    WHERE n.layer=? AND ${T_RECT('n')}${mw.sql}) ${alias}`
  const rp = [rect.x1, rect.x2, rect.y1, rect.y2]
  return { from, params: [...rangesParams(rg), L, ...rp, ...mw.params, L, ...rp, ...mw.params] }
}

/**
 * 打ち切りカウント（pick_layer / node_count / 進捗の分母）。`LIMIT cap` が部分問い合わせから行を
 * 引き出す量を有界にするので、密度に依らずコストは cap 行ぶんで一定。
 */
export function spatialCount(d: Database.Database, L: number, rect: Rect, sel: Selection | null, cap: number): number {
  const sp = spatialSource(d, L, rect, sel)
  const row = d.prepare(`SELECT COUNT(*) AS n FROM (SELECT 1 FROM ${sp.from} LIMIT ?)`)
    .get(...sp.params, cap) as { n: number } | undefined
  return row?.n ?? 0
}

/** 可視ノード名を流す SQL（signed エッジ経路の phase 1）。nm を持つので nodes を触らない */
export function visibleNamesSql(sp: SpatialSource): string {
  return `SELECT rt.nm AS node_name FROM ${sp.from}`
}
