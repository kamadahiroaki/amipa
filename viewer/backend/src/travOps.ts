// Traversals の API の中身（11-04 に routes/trav.ts から移した）。worker（travWorker.ts）の中で走らせ、メインスレッドのイベントループを空けておく。
//   以前はメインで同期に計算していたので、遺伝子密度の初回（全ゲノム 74 秒）などの間、グラフの描画（/nodes・/edges）を含む全要求が待たされた。
//   ここの関数はどれも「要求のパラメータ → { status, json }」で、Express に触らない（worker からも、AMIPA_TRAV_WORKER=0 のときはメインからも呼べる）
import path from 'path'
import fs from 'fs'
import { getDbDir } from './db'
import { TravCancelled, TravTimedOut } from './travCancel'
import { travInterval, travSpanBp, pathSeq, sharedNodes, pathPos } from './interval'
import { edgePasses, edgeCoords } from './edgeinfo'
import { dataAvail } from './availability'
import { insannPathOf } from './insann'
import { travContigPair } from './contigPair'
import Database from 'better-sqlite3'
import { isRawObj, rawClose } from './msaNative'
import { genesPathOf } from './trav'
import { travGeneList, travGeneFocus } from './geneList'
import { cnvOf, cnvWhy, travCnv, travCnvAt, xpassInRange } from './cnv'
import { loadTrav, travRoot, travRange, travOfPath, repsOfRange, travAtomStats, travAtomStatsRaw, nodeNamesForRange, travCols, travGenes, travNodeSet, travLocate, travFindGene, travGeneDensity, travReads, travReadName, travNLeaf, travReadSamples, travGeneLof, travMsa, travReadTally, travChroms, travRefX, travGeneSplit, travRefPts, travPathBp, type Trav, travNodeOri, redundInRange, effFloor, txRowsAny } from './trav'

export interface OpResult { status: number; json: any }
type Q = Record<string, any>

export function annPathOf(db: string): string | null { const base = path.join(getDbDir(), path.basename(db)); const cands = [base + '.ann']; try { cands.push(fs.realpathSync(base) + '.ann') } catch { /* ignore */ } return cands.find(c => { try { return fs.existsSync(c) } catch { return false } }) ?? null }

const bad = (m: string): OpResult => ({ status: 400, json: { error: m } })
function withT(q: Q, f: (t: Trav) => any): OpResult {
  if (!q.db) return bad('Missing db')
  const t = loadTrav(String(q.db)); if (!t) return { status: 404, json: { error: 'no .trav sidecar' } }
  return { status: 200, json: f(t) }
}
function range(q: Q): [number, number] | null { const x0 = Number(q.x0), x1 = Number(q.x1); return Number.isFinite(x0) && Number.isFinite(x1) && x1 >= x0 ? [x0, x1] : null }
const minanch = (q: Q) => (q.minanch != null ? Number(q.minanch) : 50)


// 11-26（v2-bugs）: 遺伝子の索引（.genex・.gsearch）が .genes と合わない（作り直しが要る）とき、viewer は黙って遅い経路で引いていた
//   （ヒト v2 の demo-2612b: upgrade の ANALYZE で .genes の大きさが変わり、genelof が 1,004 s、その後ろで他の要求が 893 s 待った）。
//   遅い経路は上限と検査点で有界にしたうえで、応答に stale（使えなかった索引と理由）を付け、画面が状態の行に出す
const staleCache = new Map<string, { key: string; v: string[] }>()
export function staleIdx(t: { dbFile: string } & Record<string, any>): string[] {
  const gp = genesPathOf(t as any); if (!gp) return []
  let sz = 0; try { sz = fs.statSync(gp).size } catch { return [] }
  const c = staleCache.get(gp); if (c && c.key === String(sz)) return c.v
  const out: string[] = []
  for (const ext of ['.genex', '.gsearch']) { const f = gp.replace(/\.genes$/, ext); if (!fs.existsSync(f)) continue
    try { const d = new Database(f, { readonly: true, fileMustExist: true }); const r = d.prepare("SELECT value FROM meta WHERE key='genes_size'").get() as { value: string } | undefined; d.close()
      if (!r || r.value !== String(sz)) out.push(`${ext} が .genes と合わない（作り直しが要る。analyze で目印だけずれたなら amipa prep upgrade --only restamp）`) } catch (e) { out.push(`${ext} を開けない（${String(e)}）`) } }
  staleCache.set(gp, { key: String(sz), v: out }); return out
}
const withStale = (r: OpResult, q: Q): OpResult => { if (r.status === 200 && r.json && typeof r.json === 'object' && !r.json.__raw) { try { const t = loadTrav(String(q.db)); const st = t ? staleIdx(t as any) : []; if (st.length) r.json.stale = st } catch { /* */ } } return r }

export const OPS: Record<string, (q: Q) => OpResult> = {
  root: q => { const T0 = Date.now(); return withT(q, t => {
    const T1 = Date.now(); const r: any = travRoot(t); const T2 = Date.now()
    try { const base = path.join(getDbDir(), path.basename(String(q.db))); r.hasReads = fs.existsSync(base + '.reads') || (() => { try { return fs.existsSync(fs.realpathSync(base) + '.reads') } catch { return false } })(); r.hasAnn = !!annPathOf(String(q.db)); r.hasInsann = !!insannPathOf(String(q.db)); if (r.hasReads) r.readSamples = travReadSamples(t) } catch { /* */ }
    try { r.avail = dataAvail(String(q.db)); if (r.hasReads && !r.avail.reads.ok) r.hasReads = false } catch { /* 無くても従来どおり */ }
    try { const C = cnvOf(t); r.hasCnv = !!C; if (C) r.cnv = { W0: C.W0, nlev: C.nlev, T: C.T }; else r.cnvWhy = cnvWhy(t) } catch { /* 12-14: 無ければコピー数の帯を出さない */ }
    const T3 = Date.now(); if (T3 - T0 > 500) console.log(`[trav/root] ${q.db} 開く ${T1 - T0} ms・根 ${T2 - T1} ms・付属の確認 ${T3 - T2} ms`)   // 11-25: cold の内訳
    return r
  }) },
  range: q => { const r = range(q); if (!r) return bad('bad x0/x1'); return withT(q, t => { const hid = q.hid != null && q.hid !== '' ? Number(q.hid) : undefined
    const o = travRange(t, Math.floor(r[0]), Math.floor(r[1]), { minOverlap: Number(q.min) || 0, minAnchors: minanch(q), hid, dups: q.dups === '1', pxw: q.pxw != null ? Number(q.pxw) : undefined, bx: q.bx ? String(q.bx).split(',').map(Number).filter(Number.isFinite) : null, lod: q.lod !== '0' })
    // 11-27（linear-redmark）: 行頭の印の材料（範囲に掛かる冗長コンティグ。.excl から 1 ms 未満）
    if (o && hid == null) { try { o.redund = redundInRange(t, Math.floor(r[0]), Math.floor(r[1])) } catch (e) { console.warn('[trav/range] redund', e) } }
    // 12-14（cnv-linear）: コピーを展開するとき、範囲に掛かる除外コンティグの通過（.cnv の xpass。行の床と同じ錨の床）
    if (o && q.xp === '1') { try { o.xpass = xpassInRange(t, Math.floor(r[0]), Math.floor(r[1]), effFloor(minanch(q), Math.floor(r[0]), Math.floor(r[1])), hid) } catch (e) { console.warn('[trav/range] xpass', e) } }
    return o }) },
  path: q => withT(q, t => { const pid = Number(q.pid); return { path: t.paths[pid], trav: travOfPath(t, pid), reps: repsOfRange(t, [pid]) } }),
  atoms: q => withT(q, t => { const raw = travAtomStatsRaw(t, minanch(q)); return raw != null ? { __raw: raw } : travAtomStats(t, minanch(q)) }),   // 11-25: 前計算があれば文字列のまま
  pathbp: q => { const it = Array.isArray(q.items) ? (q.items as unknown[]).filter((v): v is [number, number] => Array.isArray(v) && v.length === 2 && v.every(Number.isFinite)) : []; return withT(q, t => ({ items: travPathBp(t, it, Number(q.x0) || 0, Number(q.x1) || 0) })) },
  genesplit: q => withT(q, t => travGeneSplit(t, String(q.gids || '').split(',').map(Number).filter(Number.isInteger))),   // 12-16: 遺伝子検索の結果で、範囲が離れた塊に割れる遺伝子
  refx: q => { const a = Number(q.start), b = Number(q.end); if (!Number.isFinite(a) || !Number.isFinite(b)) return bad('bad start/end'); return withT(q, t => travRefX(t, { ref: q.ref ? String(q.ref) : undefined, chrom: q.chrom ? String(q.chrom) : undefined, path: q.path ? String(q.path) : undefined, start: a, end: b })) },
  // rel-fixes: 参照の行の (x, bp) の点（Linear の見出しの参照位置）。ids＝.trav の行 id（カンマ区切り）、x0/x1、n＝1 行あたりの点の上限
  refpts: q => { const r = range(q); if (!r) return bad('bad x0/x1'); const ids = String(q.ids || '').split(',').map(Number).filter(Number.isInteger); return withT(q, t => travRefPts(t, ids, r[0], r[1], Math.max(16, Math.min(8192, Number(q.n) || 2048)))) },
  chroms: q => withT(q, t => { const t0 = Date.now(); const bands = travChroms(t); return { bands, ms: Date.now() - t0 } }),
  nodes: q => withT(q, t => ({ names: nodeNamesForRange(t, Math.floor(Number(q.x0)), Math.floor(Number(q.x1)), Number(q.max) || 5000) })),
  cols: q => { const r = range(q); if (!r) return bad('bad x0/x1'); return withT(q, t => { const o: any = travCols(t, r[0], r[1], Number(q.ncol) || 1000, minanch(q), q.xp === '1'); if (o.nleaf == null) o.nleaf = travNLeaf(t, r[0], r[1]); return o }) },
  nleaf: q => withT(q, t => ({ nleaf: travNLeaf(t, Number(q.x0), Number(q.x1)) })),
  // 12-14（cnv-linear）: コピー数の帯（株ごと・ビンごと）と、株の区間のコピー数の内訳
  cnv: q => { const r = range(q); if (!r) return bad('bad x0/x1'); return withT(q, t => travCnv(t, r[0], r[1], Number(q.ncol) || 1000)) },
  cnvat: q => { const r = range(q); if (!r) return bad('bad x0/x1'); const hid = Number(q.hid); if (!Number.isInteger(hid)) return bad('bad hid'); return withT(q, t => travCnvAt(t, hid, Math.floor(r[0]), Math.ceil(r[1]), (a, b, h) => txRowsAny(t, a, b, h))) },
  reads: q => { const r = range(q); if (!r) return bad('bad x0/x1'); return withT(q, t => travReads(t, Math.floor(r[0]), Math.floor(r[1]), Number(q.ncol) || 600, Number(q.max) || 4000, q.samples ? String(q.samples).split(',').filter(Boolean) : null)) },
  genes: q => { const r = range(q); if (!r) return bad('bad x0/x1'); return withStale(withT(q, t => travGenes(t, r[0], r[1], minanch(q), q.nodes === '1', q.gset || 'annot')), q) },
  nodeset: q => { const r = range(q); if (!r) return bad('bad x0/x1'); return withT(q, t => travNodeSet(t, r[0], r[1], minanch(q), Math.max(100, Math.min(120000, Number(q.max) || 20000)))) },
  locate: q => withT(q, t => travLocate(t, Array.isArray(q.names) ? (q.names as unknown[]).filter(x => typeof x === 'string') as string[] : String(q.names || '').split(',').filter(x => x))),
  nodeori: q => withT(q, t => travNodeOri(t, String(q.name || ''))),
  // 11-25（段階 2）: 株の区間を決める（mode=nodes|x|path|ref）と、区間の配列（JSON。1 Mb まで、越えたら 413）
  interval: q => withT(q, t => travInterval(t, q)),
  // 12-11: 範囲の長さ（株ごとの両端の間の bp。反復の回数の違いの目安）
  spanbp: q => { const r = range(q); if (!r) return bad('bad x0/x1'); return withT(q, t => travSpanBp(t, r[0], r[1], q.slow === '1')) },
  // 11-26（段階 3）: 葉の辺の株ごとの通過（回数・向き）と、通過ごとの座標（押したときだけ、200 件・3 秒）
  edgepasses: q => withT(q, t => edgePasses(t, q)),
  // 11-26（段階 4）: 比較の注記（共有するノードの区間）と、区間の位置 → ノード・合意座標
  sharednodes: q => withT(q, t => sharedNodes(t, q)),
  pathpos: q => withT(q, t => pathPos(t, q)),
  edgecoords: q => withT(q, t => edgeCoords(t, q)),
  seqpath: q => { if (!q.db) return bad('Missing db'); const t = loadTrav(String(q.db)); if (!t) return { status: 404, json: { error: 'no .trav sidecar' } }; return pathSeq(t, q) },
  findgene: q => withStale(withT(q, t => travFindGene(t, String(q.q || ''), Math.max(1, Math.min(300, Number(q.limit) || 60)))), q),
  msa: q => withT(q, t => { const t0 = Date.now(); const o: any = travMsa(t, q.req || {}, { label: q.label, flank: q.flank != null ? Number(q.flank) : 0, cap: q.cap != null ? Number(q.cap) : null, maxLeaves: q.maxLeaves != null ? Number(q.maxLeaves) : null, maxTokens: q.maxTokens ? Number(q.maxTokens) : undefined, raw: true })
    if (isRawObj(o)) return { __raw: rawClose(o, [['ms', Date.now() - t0]]) }   // Rust 版（msaNative.ts）: JSON のバイト列のまま（worker からメインへもそのまま渡して送る）
    if (o && !o.error) o.ms = Date.now() - t0; return o }),
  // 12-18（read-strand）: 列ごとの全リードの鎖別の本数
  readtally: q => { const ncol = Math.floor(Number(q.ncol)); const segs = Array.isArray(q.segs) ? q.segs as unknown[] : []; if (!(ncol >= 1 && ncol <= 2_000_000) || !segs.length || segs.length % 5 || !segs.every(Number.isInteger)) return bad('bad segs/ncol')
    return withT(q, t => travReadTally(t, segs as number[], ncol, Array.isArray(q.samples) && q.samples.length ? (q.samples as unknown[]).map(String) : null)) },
  readname: q => withT(q, t => travReadName(t, Number(q.a))),
  // 11-23: 2 本の直接の対応（共有ノードの対角線。contigPair.ts）。tgt=path:<コンティグ>|hap:<株>、par=ref|hap:<株>|path:<コンティグ>、x0/x1＝窓、win=1＝コンティグも窓の中だけ
  pair: q => withT(q, t => { if (!q.tgt) return { error: 'tgt が要る' }; const n = (v: any) => v != null && v !== '' && Number.isFinite(Number(v)) ? Number(v) : undefined
    return travContigPair(t, { tgt: String(q.tgt), par: q.par ? String(q.par) : undefined, wx0: n(q.x0), wx1: n(q.x1), win: q.win === '1', gap: n(q.gap), minrun: n(q.minrun), rchrom: q.rchrom ? String(q.rchrom) : undefined, rs: n(q.rs), re: n(q.re) }) }),
  // 12-11: 表示範囲の遺伝子の一覧（株ごとの写しを遺伝子ごとに束ねた 1 行ずつ。geneList.ts）
  genelist: q => { const r = range(q); if (!r) return bad('bad x0/x1'); return withStale(withT(q, t => travGeneList(t, r[0], r[1], q.gset ? String(q.gset) : 'annot', minanch(q))), q) },
  genefocus: q => { const r = range(q); if (!r) return bad('bad x0/x1'); return withT(q, t => travGeneFocus(t, r[0], r[1], String(q.gids || '').split(',').map(Number).filter(Number.isInteger).slice(0, 12))) },
  genelof: q => withT(q, t => travGeneLof(t, (Array.isArray(q.gids) ? q.gids : []).filter((x: unknown) => Number.isInteger(x)))),
  genedensity: q => withT(q, t => travGeneDensity(t, Number(q.x0) || 0, Number(q.x1) || 1e12, Number(q.nbin) || 300, minanch(q), q.gset ? String(q.gset) : 'annot')),
}

export function runTravOp(op: string, q: Q): OpResult {
  const f = OPS[op]; if (!f) return { status: 404, json: { error: 'unknown op ' + op } }
  try { return f(q) } catch (err) {
    if (err instanceof TravCancelled) return { status: 499, json: { error: 'cancelled' } }
    if (err instanceof TravTimedOut) return { status: 503, json: { error: `計算が ${Math.round(err.ms / 1000)} 秒の上限を超えたので止めた（範囲を狭めると速い）`, timeout: true, op } }   // 11-26: 要求ごとの時間の上限
    return { status: 500, json: { error: String(err) } } }
}
