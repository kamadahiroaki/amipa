// 通過（traversal）のサイドカー `<db>.trav`（prep の trav 段 trav_build.py が作る、SQLite）を読む。
// 設計: amipa-lab/plans/anchor2-traversals.md。錨の座標 x（多数決順の順位）、通過 trav（コンティグ × 座標区間 × 向き × コピー番号）、
// コピー copies（同じコンティグの通過の座標の重なり）、境界 bounds（支持・持続度）、原子 atoms、反復 reps（出現単位）。
// 古い木（.synteny）と Blocks パネルは 11-02 に外した。作るのは prep の trav 段（prep/amipa_prep/trav_build.py ほか）。
import { contigOf, sampleOf } from './pathNames'
import Database from 'better-sqlite3'
import zlib from 'zlib'
import fs from 'fs'
import { spawn } from 'child_process'
import path from 'path'
import { getDbDir, getDb } from './db'
import { distillFor } from './routes/bubbleMsa'
import { openDistill, Distill } from './distill'
import { checkCancel } from './travCancel'
import { openTravX, binQuery, bpAt, nleafX, denseSlice, arrByIds, xcolAt, type TravX } from './travx'
import { openXTiles, readTiles, rowTokens, forEachRowToken, type XTiles, type RowToks } from './xtiles'
import { openGeneX, genexCount, genexRows, genexChildren } from './genex'
import { bubbleMsaRanges } from './msa'
import { isRawObj } from './msaNative'
import { readsSourceFor } from './msaReads'
import { readTally } from './readTally'
import { openNodeReads, type NodeReadsIdx } from './nodeReads'
import { GffStore } from './gffStore'
import { FeatStore } from './featStore'
import { summarize, SUM_MIN, bpOfXAtoms } from './travSummary'
import { lodRange, linlodRoot, linlodCacheBytes } from './travLod'
import { sharedArray, onEvict } from './sharedState'
import { xpassInRange } from './cnv'

export const TRAV_SUFFIX = '.trav'

export function travPath(dbFile: string): string | null {
  const base = path.join(getDbDir(), path.basename(dbFile))
  try { if (fs.existsSync(base + TRAV_SUFFIX)) return base + TRAV_SUFFIX } catch { /* ignore */ }
  try { const rp = fs.realpathSync(base) + TRAV_SUFFIX; if (fs.existsSync(rp)) return rp } catch { /* ignore */ }
  return null
}

export interface TravPath { pid: number; path: string; hid: number; orient: number; relation: number; excluded: number; ntok: number; bp: number }
export interface TravAtom { id: number; x0: number; x1: number; bp: number; nhap: number; ntangle?: number }
export interface TravBound { x: number; support: number; persistence: number }
export interface TravRow { id: number; pid: number; hid: number; i0: number; i1: number; x0: number; x1: number; dir: number; copy: number; nanch: number; bp: number; bp0?: number }
export interface CopyRow { id: number; pid: number; hid: number; x0: number; x1: number; ia0: number; ia1: number; ib0: number; ib1: number; bpa: number; bpb: number }

export interface Trav {
  file: string; mtime: number; db: Database.Database
  meta: Record<string, any>; H: number; R: number
  haps: string[]; paths: TravPath[]; atoms: TravAtom[]; bounds: TravBound[]
  xbp: Float64Array                                   // 座標 → 累積 bp（長さ R+1）
  hapPaths: number[][]                                 // hid → pid の一覧
  dbFile: string
  genesDb?: Database.Database | null   // <db>.genes（遺伝子レーン用。無ければ null）
  xOfDense?: Int32Array; kindOfDense?: Uint8Array; bpOfDense?: Int32Array; dist?: Distill | null   // 錨の列（travCols）用。初回に読む
  xt?: XTiles | null  // 11-12: 通過のトークンのタイル <db>.xtiles（あれば cols・nodeset は配列を引かずにこれを読む）
  tx?: TravX | null   // 11-12: 範囲の索引 <db>.travx（あれば xbp を読み込まず、/range・/root・/nleaf・/nodes はこれを引く）
}

const cache = new Map<string, Trav>()
// demo-workers: 台帳（sharedState.ts）がこの DB を捨てたら、この isolate の Trav（SQLite の接続・配列への参照・付属の写し）も捨てる
onEvict(group => { for (const [f, t] of [...cache]) if (path.basename(t.dbFile) === group) { cache.delete(f); try { t.db.close() } catch { /* */ } try { t.genesDb?.close() } catch { /* */ } } })

// arrays 表の 1 配列（11-03）: 大きな配列は name, name#1, name#2, … の行に分けてある（prep の trav_arrays.py）。better-sqlite3 は 1 値を約 537 MB までしか
//   読めない（Node の文字列の上限に合わせて SQLITE_LIMIT_LENGTH を下げている）ため、全ゲノムの id_map（651 MB）で "string or blob too big" になった
export function arrRow(db: Database.Database, name: string): { blob: Buffer } | undefined {
  const rows = db.prepare('SELECT name, blob FROM arrays WHERE name = ? OR name GLOB ?').all(name, name + '#*') as { name: string; blob: Buffer }[]
  if (!rows.length) return undefined
  if (rows.length === 1) return { blob: rows[0].blob }
  const part = (r: { name: string }) => r.name === name ? 0 : Number(r.name.slice(r.name.lastIndexOf('#') + 1))
  rows.sort((a, b) => part(a) - part(b))
  return { blob: Buffer.concat(rows.map(r => r.blob)) }
}


// 11-04: 小さなサイドカー（.trav・.genes。既定 1 GB 以下、AMIPA_SIDECAR_MEM_MAX で変える。0 で無効）はメモリに読み込んで開く。
//   ページキャッシュから押し出されると、窓ごとの SQLite のページ読みが Lustre のランダム読みになる（ショウジョウバエで 2〜5 秒）
const SIDECAR_MEM_MAX = (() => { const v = Number(process.env.AMIPA_SIDECAR_MEM_MAX); return Number.isFinite(v) && v >= 0 ? v : 1e9 })()
function openSidecar(f: string): Database.Database {
  try { const sz = fs.statSync(f).size; if (SIDECAR_MEM_MAX && sz <= SIDECAR_MEM_MAX) return new Database(fs.readFileSync(f)) } catch { /* 読めなければ普通に開く */ }
  return new Database(f, { readonly: true })
}
// 大きな .trav（メモリに読まないもの）は、開く前に頭から順に読み流してページキャッシュに載せる（11-11）。
//   計算ノードで初めて開くと、全体表示の通過の取得（SQLite の表を広く引く）が Lustre の 4 KB ランダム読みになり、ヒトで 34 秒かかった（2 回目は 3 秒）。
//   順読みは 1.7〜2.4 GB/s 出るので、6.6 GB を数秒で読み、その後のランダム読みはキャッシュに当たる（reference_hpc_storage.md）。AMIPA_TRAV_PREWARM=0 で止める
function prewarmSeq(f: string): void {
  if ((process.env.AMIPA_TRAV_PREWARM ?? '1') === '0') return
  try {
    const sz = fs.statSync(f).size; if (sz <= SIDECAR_MEM_MAX) return
    // 別プロセス（cat）で裏で読み流す。worker は待たない（キャッシュに載っていれば読み流しは無駄になるだけで、要求は遅れない）
    const t0 = Date.now(); const ch = spawn('cat', [f], { stdio: ['ignore', 'ignore', 'ignore'] })
    ch.on('exit', () => console.log(`[trav] 先読み ${path.basename(f)} ${(sz / 1e9).toFixed(1)} GB ${Date.now() - t0} ms`)); ch.on('error', () => { /* 無くても開ける */ })
  } catch { /* 先読みできなくても開ける */ }
}
export function loadTrav(dbFile: string): Trav | null {
  const p = travPath(dbFile)
  if (!p) return null
  let mtime = 0
  try { mtime = fs.statSync(p).mtimeMs } catch { /* ignore */ }
  const c = cache.get(p)
  if (c && c.mtime === mtime) return c
  if (c) { try { c.db.close() } catch { /* ignore */ } }
  const tm: [string, number][] = []; let tl = Date.now(); const lap = (k: string) => { const n = Date.now(); tm.push([k, n - tl]); tl = n }   // 11-26: 開くときの内訳（遅いときだけログ）
  const tx = openTravX(p); lap('travx')
  if (!tx) prewarmSeq(p)   // 11-12: 索引があれば .trav（全ゲノム 6.6 GB）を読み流さない
  const db = openSidecar(p); lap('open')
  const meta: Record<string, any> = {}; let builtRaw = ''
  for (const r of db.prepare('SELECT key, value FROM meta').all() as { key: string; value: string }[]) { if (r.key === 'built') builtRaw = r.value; try { meta[r.key] = JSON.parse(r.value) } catch { meta[r.key] = r.value } }
  lap('meta')
  // 11-26: haps・paths・atoms・bounds は .linlod の写し（連続した 1 塊）があればそれを読む（.trav の中で散らばり cold で 1〜3 秒）。無い・合わなければ .trav の表
  const rc = linlodRoot(p, builtRaw)
  let haps: string[], paths: TravPath[], atoms: TravAtom[], bounds: TravBound[]
  if (rc) { haps = rc.haps; paths = rc.paths; atoms = rc.atoms; bounds = rc.bounds; lap('linlod-root') }
  else {
    haps = (db.prepare('SELECT hid, hap FROM haps ORDER BY hid').all() as { hid: number; hap: string }[]).map(r => r.hap)
    lap('haps'); paths = db.prepare('SELECT pid, path, hid, orient, relation, excluded, ntok, bp FROM paths ORDER BY pid').all() as TravPath[]; lap('paths')
    atoms = db.prepare('SELECT * FROM atoms ORDER BY x0').all() as TravAtom[]   // ntangle は version 3 から
    lap('atoms'); bounds = db.prepare('SELECT x, support, persistence FROM bounds ORDER BY x').all() as TravBound[]; lap('bounds')
  }
  const xb = tx ? undefined : arrRow(db, 'xbp')   // 11-12: 索引があれば 531 MB の xbp は読まず、2 値を位置で読む
  let xbp = new Float64Array(0)
  if (xb) { const big = new BigInt64Array(xb.blob.buffer, xb.blob.byteOffset, xb.blob.byteLength / 8); xbp = new Float64Array(big.length); for (let i = 0; i < big.length; i++) xbp[i] = Number(big[i]) }
  const hapPaths: number[][] = haps.map(() => []); for (const r of paths) hapPaths[r.hid].push(r.pid)
  const t: Trav = { file: p, mtime, db, meta, H: haps.length, R: Number(meta.R ?? xbp.length - 1), haps, paths, atoms, bounds, xbp, hapPaths, dbFile, tx, xt: tx ? openXTiles(p) : null }
  lap('xtiles'); const tot = tm.reduce((a, b) => a + b[1], 0); if (tot > 500) console.log(`[trav/open] ${path.basename(p)} ${tot}ms ` + tm.map(([k, v]) => `${k}=${v}`).join(' '))
  cache.set(p, t)
  return t
}

// 座標 x の累積 bp（11-12: 索引があれば配列ファイルから 1 値）
export function bpOf(t: Trav, x: number): number { if (t.tx) return bpAt(t.tx, x) ?? 0; return t.xbp.length ? t.xbp[Math.max(0, Math.min(t.xbp.length - 1, x))] : 0 }
// 根: メタ・ハプロタイプ・原子・境界（持続度つき）・コンティグの関係の要約
export function travRoot(t: Trav): any {
  const perHap = t.haps.map((hap, hid) => { const ps = t.hapPaths[hid]; return { hid, hap, ncontig: ps.length, nexcl: ps.filter(pid => t.paths[pid].excluded).length, bp: ps.reduce((a, pid) => a + t.paths[pid].bp, 0) } })
  const refHid = refHidOf(t)
  return { meta: t.meta, H: t.H, R: t.R, total_bp: bpOf(t, t.R), haps: perHap, atoms: t.atoms, bounds: t.bounds, refHid, refHap: refHid >= 0 ? t.haps[refHid] : null, cdir: contigDirs(t) }
}

// コンティグの主な向き（11-05）: pid → +1/−1。同じ株・同じパス名の断片（minigraph-cactus はクリップした区間でコンティグを W 行の断片に切る。fly16 の A2#0#3R は 26 本）を
//   合わせ、全通過の向きを bp で重み付けした和の符号。以前は画面側が「表示範囲に入っている通過」だけで断片ごとに決めていたため、逆位が断片の多数になる所
//   （A2 の 3R の 8 Mb 逆位）や、逆位の近くだけを表示したときに、逆位の片に印が付かなかった
export function contigDirs(t: Trav): number[] {
  const c = (t as any).__cdir; if (c) return c
  if (t.tx) { (t as any).__cdir = t.tx.cdir; return t.tx.cdir }   // 11-12: 前計算
  const sum = new Float64Array(t.paths.length)
  for (const r of t.db.prepare('SELECT pid, dir, bp FROM trav').raw().iterate() as Iterable<[number, number, number]>) sum[r[0]] += r[1] * r[2]
  const byKey = new Map<string, number>(); t.paths.forEach((p, pid) => { const k = p.hid + '\t' + p.path; byKey.set(k, (byKey.get(k) || 0) + sum[pid]) })
  const out = t.paths.map(p => (byKey.get(p.hid + '\t' + p.path) || 0) >= 0 ? 1 : -1); (t as any).__cdir = out; return out
}

// 参照（座標の種）のハプロタイプ（11-05）: 前処理が記録した --seed-ref（meta.params.seed_ref、パス名の頭）に当たるパスの株。無ければ先頭のパスの株
//   （trav_build.py と同じ規則）。以前は閲覧側が GRCh38/CHM13 を決め打ちしていて、ショウジョウバエ（dm6）・大腸菌で参照の位置が出なかった
export function refHidOf(t: Trav): number {
  const c = (t as any).__refHid; if (c != null) return c
  const pre = String(t.meta?.params?.seed_ref ?? '')
  const p = (pre ? t.paths.find(q => q.path.startsWith(pre)) : null) ?? t.paths[0]
  const h = p ? p.hid : -1; (t as any).__refHid = h; return h
}

// 染色体の区切り（11-05、Traversals の全体図）: 合意座標を原子ごとに名前で塗り、同じ名前の連なりを 1 区間にする。名前の決め方は
//   (1) 参照（種）のパスが通っていれば、そのパス名のコンティグ部分（最後の # の後。例 chr3R）
//   (2) 参照が通らない所は、通る通過（錨 1,000 以上）のコンティグ名の多数決（chr を除き小文字で比べる。過半数のときだけ）
//   (3) どちらも無ければ空（画面側で「区間 k」）。参照の無い短い隙間（全長の 0.2% 未満）で同じ名前に挟まれたものは前後に吸収する
type RefX = { db: Database.Database; below: Database.Statement; above: Database.Statement; inside: Database.Statement; step: number; xPerBp: number; byTi: Database.Statement | null }
/** <db>.refx（prep trav_refx.py）。無い・.trav と合わない（作った時の大きさが違う）ときは null（呼び手は通過の行で粗く写す） */
export function refxOf(t: Trav): RefX | null {
  if ((t as any).__refx !== undefined) return (t as any).__refx
  let r: RefX | null = null
  try {
    const base = path.join(getDbDir(), path.basename(t.dbFile)); const cands = [base + '.refx']; try { cands.push(fs.realpathSync(base) + '.refx') } catch { /* */ }
    const f = cands.find(c => fs.existsSync(c))
    if (f) { const d = openSidecar(f); const m = Object.fromEntries((d.prepare('SELECT key, value FROM meta').all() as any[]).map(o => [o.key, o.value]))
      if (Number(m.trav_size) === fs.statSync(t.file).size) {
        const refBp = t.paths.filter(p => p.hid === refHidOf(t)).reduce((s0, p) => s0 + (p.bp || 0), 0)
        r = { db: d, below: d.prepare('SELECT bp, x FROM refx WHERE pid = ? AND bp <= ? ORDER BY bp DESC LIMIT 1'), above: d.prepare('SELECT bp, x FROM refx WHERE pid = ? AND bp >= ? ORDER BY bp LIMIT 1'),
          inside: d.prepare('SELECT MIN(x) AS a, MAX(x) AS b, COUNT(*) AS n FROM refx WHERE pid = ? AND bp >= ? AND bp < ?'), step: Number(m.other_step) || 16384, xPerBp: refBp > 0 ? t.R / refBp : 0.03,
          byTi: Number(m.format) >= 2 ? d.prepare('SELECT bp, x, ti FROM refx WHERE pid = ? AND ti <= ? ORDER BY ti DESC LIMIT 1') : null }
      } else console.warn(`[refx] ${f} は今の .trav と合わない（作り直す）`) }
  } catch (e) { console.warn('[refx]', e) }
  ;(t as any).__refx = r; return r
}
/** 区間 [a, b) の x の範囲。端は前後の点を線形に補う（点の間の x の差が bp の差に釣り合わない＝再編成をまたぐときは近い方の点に寄せる） */
function refxRange(t: Trav, R: RefX, pid: number, a: number, b: number): { x0: number; x1: number; gap?: boolean; gapBp?: number; split?: { x0: number; x1: number; frac: number }[] } | null {
  const at = (pos: number): { x: number; d: number } | null => {
    const lo = R.below.get(pid, pos) as { bp: number; x: number } | undefined, hi = R.above.get(pid, pos) as { bp: number; x: number } | undefined
    if (!lo && !hi) return null; if (!lo) return { x: hi!.x, d: hi!.bp - pos }; if (!hi) return { x: lo.x, d: pos - lo.bp }
    if (hi.bp === lo.bp) return { x: lo.x, d: 0 }
    const f = (pos - lo.bp) / (hi.bp - lo.bp); const ok = Math.abs(hi.x - lo.x) <= Math.max(64, 4 * R.xPerBp * (hi.bp - lo.bp))
    if (ok) return { x: Math.round(lo.x + f * (hi.x - lo.x)), d: 0 }
    return f < 0.5 ? { x: lo.x, d: pos - lo.bp } : { x: hi.x, d: hi.bp - pos }
  }
  const p = at(a), q = at(Math.max(a, b - 1)); if (!p || !q) return null
  const ins = R.inside.get(pid, a, b) as { a: number | null; b: number | null; n: number }
  const xs = [p.x, q.x]; if (ins && ins.n) xs.push(ins.a!, ins.b!)
  const gapBp = ins && ins.n ? 0 : Math.min(p.d, q.d)
  let x0 = Math.min(...xs), x1 = Math.max(...xs)
  // 11-23: 区間の中で x が大きく飛ぶ（参照のこの区間の一部が合意座標の離れた所に置かれている）ときは、点を x で塊に分け、点の多い塊を返す（ほかの塊は split に）。
  //   以前は最小〜最大を返し、chr17:45.3–46.7 Mb（MAPT の逆位）で、間の別の染色体（chr18 の頭）まで含む範囲を開いていた
  let split: { x0: number; x1: number; frac: number }[] | undefined
  const expect = Math.max(2000, (b - a) * R.xPerBp)
  if (x1 - x0 > 4 * expect && ins && ins.n) {
    const st = (R as any).__pts || ((R as any).__pts = R.db.prepare('SELECT x FROM refx WHERE pid = ? AND bp >= ? AND bp < ? LIMIT 200000'))
    const px = (st.raw(true).all(pid, a, b) as [number][]).map(r => r[0]).sort((u, v) => u - v)
    if (px.length >= 2) { const G = Math.max(2000, expect * 0.2); const cl: { x0: number; x1: number; n: number }[] = []
      for (const v of px) { const c = cl[cl.length - 1]; if (c && v - c.x1 <= G) { c.x1 = v; c.n++ } else cl.push({ x0: v, x1: v, n: 1 }) }
      if (cl.length > 1) { cl.sort((u, v) => v.n - u.n); x0 = cl[0].x0; x1 = cl[0].x1; split = cl.map(c => ({ x0: c.x0, x1: c.x1, frac: Math.round(100 * c.n / px.length) / 100 })) }
      else if (cl[0].x1 > cl[0].x0) { x0 = cl[0].x0; x1 = cl[0].x1 } }   // 12-16: 中の点は 1 つの塊で、区間の端の補間の点だけが遠い（v2 の HIC2）
  }
  return { x0, x1, ...(split ? { split } : {}), ...(gapBp > 4 * R.step ? { gap: true, gapBp } : {}) }
}
/** パスのトークン番号 → コンティグ上の位置（11-16、Linear の BED の書き出し）。items＝[pid, ti]。x0..x1＝そのトークンが入っている窓（合意座標）。
 *  手前の最寄りの .refx の点（同じ通過の中、参照 256 bp・その他 16 kb 以内）の bp に、その点から ti の手前までのトークンの bp を .xtiles から足す。
 *  読むのは点 1 つ（索引）と、点と窓の間のタイル（上限 64 枚）。届かないときは exact=false で、点からの線形の見積もり */
export function travPathBp(t: Trav, items: [number, number][], x0: number, x1: number): { bp: number; len: number; exact: boolean }[] | { error: string } {
  const R = refxOf(t); if (!R || !R.byTi) return { error: '索引 .refx（format 2）が無い' }
  const xt = t.xt; const useD = !xt && ensureCols(t); if (!xt && !useD) return { error: '.xtiles も distill も無い' }
  const rowOf = t.db.prepare('SELECT id, i0, i1 FROM trav WHERE pid = ? AND i0 <= ? ORDER BY i0 DESC LIMIT 1')
  const out: { bp: number; len: number; exact: boolean }[] = []
  for (const [pid, ti] of items.slice(0, 20000)) {
    const pt = R.byTi.get(pid, ti) as { bp: number; x: number; ti: number } | undefined; const row = rowOf.get(pid, ti) as { id: number; i0: number; i1: number } | undefined
    if (!pt || !row || ti > row.i1) { out.push({ bp: -1, len: 0, exact: false }); continue }
    if (!xt) {   // .xtiles の無い DB: distill のトークン列を点から ti まで読んで足す（点から 16 kb 以内）
      const pi = (t.dist!.names[pid] === t.paths[pid].path) ? pid : t.dist!.pidx.get(t.paths[pid].path)
      if (pi == null || ti - pt.ti > 2_000_000) { out.push({ bp: pt.bp, len: 0, exact: false }); continue }
      const tk = t.dist!.read(pi, pt.ti, ti + 1); let sum = 0; for (let k = 0; k < tk.length - 1; k++) sum += t.bpOfDense![tk[k]]
      out.push({ bp: pt.bp + sum, len: tk.length ? t.bpOfDense![tk[tk.length - 1]] : 0, exact: tk.length === ti - pt.ti + 1 }); continue }
    const tA = Math.max(0, Math.min(pt.x, x0) >> xt.S), tB = Math.min(xt.ntile - 1, Math.max(pt.x, x1) >> xt.S)
    let sum = 0, cnt = 0, len = 0, ok = pt.ti >= row.i0 && tB - tA <= 64
    if (ok) { const T = rowTokens(xt, readTiles(xt, tA, tB), tA, row.id)
      for (let k = 0; k < T.n; k++) { const q = T.ti[k]; if (q >= pt.ti && q < ti) { sum += T.bp[k]; cnt++ } else if (q === ti) len = T.bp[k] }
      ok = cnt === ti - pt.ti }
    out.push(ok ? { bp: pt.bp + sum, len, exact: true } : { bp: pt.bp, len: 0, exact: false })
  }
  return out
}

/** 参照の通過の行の中の (x, bp) の点（.refx の参照の点、256 bp ごと）。Linear の見出しの参照位置を x から引くのに使う（rel-fixes）。
 *  以前の画面は行の両端から直線で補っていて、行が長い（GRCh38 chr22 は 1 行 25 Mb）と最大で約 0.8 Mb ずれた（CYP2D6 でグラフ 42.13 Mb・Linear 41.33 Mb）。
 *  行ごとに点を bp の順（主キー＝ファイルの並び）に読み、x の順に並べてキャッシュ。返すのは [x0, x1] の中を n 個以下に間引いたもの */
type RowPts = { x: Int32Array; bp: Float64Array }
const ROWPTS_MAX = 8_000_000   // キャッシュする点の総数の上限（約 100 MB）
// 11-28（linear-speed）: 間引いた点 <db>.refx.thin（prep の trav_refx_thin.py）。meta の refx_size が今の .refx と合うときだけ
function refxThinOf(R: RefX): Database.Database | null {
  const c = (R as any).__thin; if (c !== undefined) return c
  let d: Database.Database | null = null
  try { const f = R.db.name + '.thin'
    if (process.env.AMIPA_REFX_THIN !== '0' && fs.existsSync(f)) { const db = openSidecar(f); const m = Object.fromEntries((db.prepare('SELECT key, value FROM meta').all() as any[]).map(o => [o.key, o.value]))
      if (m.format === '1' && Number(m.refx_size) === fs.statSync(R.db.name).size) d = db; else console.warn(`[refx] ${f} は今の .refx と合わない（作り直す）`) } } catch (e) { console.warn('[refx.thin]', e) }
  ;(R as any).__thin = d; return d
}
function refRowPts(t: Trav, R: RefX, id: number, thin = false): RowPts | null {
  const C: Map<number | string, RowPts> = (t as any).__rowPts || ((t as any).__rowPts = new Map())
  const key: number | string = thin ? 't' + id : id
  const hit = C.get(key); if (hit) { C.delete(key); C.set(key, hit); return hit }
  const TD = thin ? refxThinOf(R) : null; if (thin && !TD) return null
  const row = t.db.prepare('SELECT pid, i0, i1, hid FROM trav WHERE id = ?').get(id) as { pid: number; i0: number; i1: number; hid: number } | undefined
  if (!row || row.hid !== refHidOf(t)) return null
  const S: any = (R as any).__rp || ((R as any).__rp = {
    first: R.db.prepare('SELECT bp FROM refx WHERE pid = ? AND ti >= ? ORDER BY ti LIMIT 1'),
    last: R.db.prepare('SELECT bp FROM refx WHERE pid = ? AND ti <= ? ORDER BY ti DESC LIMIT 1'),
    span: R.db.prepare('SELECT x, bp, ti FROM refx WHERE pid = ? AND bp >= ? AND bp <= ?') })
  const span = TD ? ((R as any).__rpt || ((R as any).__rpt = TD.prepare('SELECT x, bp, ti FROM refx WHERE pid = ? AND bp >= ? AND bp <= ?'))) : S.span
  const a = S.first.get(row.pid, row.i0) as { bp: number } | undefined, b = S.last.get(row.pid, row.i1) as { bp: number } | undefined
  if (!a || !b || b.bp < a.bp) return null
  // 11-26: 行を流しながら 8,192 行ごとに取り消し・時間の上限を見る（全体表示で 1 行 数百万点、cold で 10 s。以前は .all() の中で止められなかった）
  const raw: [number, number, number][] = []; let nIt = 0
  for (const r of span.raw(true).iterate(row.pid, a.bp, b.bp) as Iterable<[number, number, number]>) { if ((++nIt & 8191) === 0) checkCancel(); if (r[2] >= row.i0 && r[2] <= row.i1) raw.push(r) }
  raw.sort((u, v) => u[0] - v[0] || u[1] - v[1])
  const P: RowPts = { x: new Int32Array(raw.length), bp: new Float64Array(raw.length) }; raw.forEach((r, i) => { P.x[i] = r[0]; P.bp[i] = r[1] })
  C.set(key, P); let tot = 0; for (const v of C.values()) tot += v.x.length
  for (const k of [...C.keys()]) { if (tot <= ROWPTS_MAX || k === key) break; tot -= C.get(k)!.x.length; C.delete(k) }
  return P
}
export function travRefPts(t: Trav, ids: number[], x0: number, x1: number, n: number): any {
  const R = refxOf(t); if (!R) return { error: '索引 .refx が無い' }
  const out: { id: number; x: number[]; bp: number[] }[] = []
  for (const id of ids.slice(0, 64)) {
    checkCancel()
    const cnt = (Q: RowPts): [number, number] => { let lo = 0, hi = Q.x.length; while (lo < hi) { const m = (lo + hi) >> 1; if (Q.x[m] < x0) lo = m + 1; else hi = m }
      let e = lo, h2 = Q.x.length; while (e < h2) { const m = (e + h2) >> 1; if (Q.x[m] <= x1) e = m + 1; else h2 = m } return [lo, e] }
    // 11-28: 間引いた点だけで 1 行 n 点が足りる広い範囲（全体表示など）は間引いた点から選ぶ（読む点が 1/64）。狭い範囲は従来どおり全部の点から（同じ点）
    let P: RowPts | null = null; const PT = refxThinOf(R) ? refRowPts(t, R, id, true) : null
    if (PT && PT.x.length) { const [l0, e0] = cnt(PT); if (e0 - l0 >= n) P = PT }
    if (!P) P = refRowPts(t, R, id); if (!P || !P.x.length) continue
    const [lo, e] = cnt(P)
    const s = Math.max(0, lo - 1), en = Math.min(P.x.length, e + 1)   // 範囲の外の点も 1 つずつ（端の補間用）
    const step = Math.max(1, Math.ceil((en - s) / n))
    const xs: number[] = [], bs: number[] = []
    for (let i = s; i < en; i += step) { xs.push(P.x[i]); bs.push(P.bp[i]) }
    if (en > s && xs[xs.length - 1] !== P.x[en - 1]) { xs.push(P.x[en - 1]); bs.push(P.bp[en - 1]) }
    out.push({ id, x: xs, bp: bs })
  }
  return { rows: out }
}

/** 参照（または任意のパス）の座標 → 合意座標（11-16、地点の一覧の go 用）。
 *  start/end は 0 始まり・終端を含まない。そのパスの通過（trav 行: パス上の bp0..bp0+bp ↔ 合意座標 x0..x1、向き dir）のうち区間に掛かるものを線形に写す。
 *  読むのはそのパスの trav 行だけ（索引 idx_trav_pid、1 本のパスで数十〜数千行）。精度は通過の中の挿入・欠失の分だけ粗い（approx）。
 *  区間がどの通過にも掛からない（錨の無い所）ときは、いちばん近い通過の端を返す（gap=true）。 */
export function travRefX(t: Trav, q: { ref?: string; chrom?: string; path?: string; start: number; end: number }): any {
  const norm = (c: string) => c.replace(/^chr/i, '').toLowerCase()
  const contig = (p: string) => { const c = contigOf(p); const smp = sampleOf(p); return c.startsWith(smp + '.') ? c.slice(smp.length + 1) : c.replace(/^[A-Za-z0-9]+\.(?=chr)/, '') }   // 11-18: pathNames の規則（4 項目の PanSN・GRCh38.chrN）
  let cand: number[] = []
  if (q.path) { cand = t.paths.map((p, i) => p.path === q.path ? i : -1).filter(i => i >= 0) }
  else if (q.chrom) {
    let hids: number[]
    if (q.ref) { const r = q.ref.toLowerCase(); hids = t.haps.map((h, i) => { const hl = h.toLowerCase(); return hl === r || hl.split('#')[0] === r ? i : -1 }).filter(i => i >= 0) }
    else hids = [refHidOf(t)]
    const want = norm(q.chrom); for (const h of hids) for (const pid of t.hapPaths[h] || []) if (norm(contig(t.paths[pid].path)) === want) cand.push(pid)
    if (!cand.length && !q.ref) t.paths.forEach((p, i) => { if (norm(contig(p.path)) === want) cand.push(i) })   // 参照に無い名前（細菌のアクセッションなど）は全株のパスから
  }
  if (!cand.length) return { ok: false, reason: q.path ? `パス ${q.path} が無い` : `参照 ${q.ref || t.haps[refHidOf(t)] || '?'} に ${q.chrom} が無い` }
  const a = Math.min(q.start, q.end), b = Math.max(q.start, q.end)
  const rx = refxOf(t)
  if (rx) {   // 索引 <db>.refx: 前後の点を補う（参照 256 bp・その他 16 kb ごと）
    const out: any[] = []
    for (const pid of cand) { const r = refxRange(t, rx, pid, a, b); if (r) out.push({ pid, path: t.paths[pid].path, ...r }) }
    if (!out.length) return { ok: false, reason: 'そのパスに索引の点が無い' }
    out.sort((p, q2) => (p.gap ? 1 : 0) - (q2.gap ? 1 : 0) || (q2.x1 - q2.x0) - (p.x1 - p.x0))
    return { ok: true, index: 'refx', ...out[0], alts: out.length > 1 ? out.slice(1).map(o => ({ path: o.path, x0: o.x0, x1: o.x1, gap: !!o.gap })) : undefined }
  }
  const st = t.db.prepare('SELECT x0, x1, dir, bp, bp0 FROM trav WHERE pid = ? ORDER BY i0')
  const out: any[] = []
  for (const pid of cand) {
    const rows = st.all(pid) as { x0: number; x1: number; dir: number; bp: number; bp0: number }[]
    const xAt = (r: typeof rows[number], pos: number) => { const f = r.bp > 0 ? Math.max(0, Math.min(1, (pos - r.bp0) / r.bp)) : 0; return Math.round(r.dir >= 0 ? r.x0 + f * (r.x1 - r.x0) : r.x1 - f * (r.x1 - r.x0)) }
    const pieces: [number, number][] = []
    for (const r of rows) { if (r.bp0 + r.bp <= a || r.bp0 >= b) continue; const u = xAt(r, Math.max(a, r.bp0)), v = xAt(r, Math.min(b, r.bp0 + r.bp)); pieces.push([Math.min(u, v), Math.max(u, v)]) }
    if (pieces.length) { out.push({ pid, path: t.paths[pid].path, x0: Math.min(...pieces.map(p => p[0])), x1: Math.max(...pieces.map(p => p[1])), pieces: pieces.length > 50 ? pieces.slice(0, 50) : pieces, npieces: pieces.length }); continue }
    let best: { d: number; x: number } | null = null
    for (const r of rows) { const d = a >= r.bp0 + r.bp ? a - (r.bp0 + r.bp) : r.bp0 - b; const x = a >= r.bp0 + r.bp ? xAt(r, r.bp0 + r.bp) : xAt(r, r.bp0); if (d >= 0 && (!best || d < best.d)) best = { d, x } }
    if (best) out.push({ pid, path: t.paths[pid].path, x0: best.x, x1: best.x, gap: true, gapBp: best.d })
  }
  if (!out.length) return { ok: false, reason: 'そのパスに通過が無い' }
  out.sort((p, q2) => (p.gap ? 1 : 0) - (q2.gap ? 1 : 0) || (q2.x1 - q2.x0) - (p.x1 - p.x0))
  return { ok: true, approx: true, ...out[0], alts: out.length > 1 ? out.slice(1).map(o => ({ path: o.path, x0: o.x0, x1: o.x1, gap: !!o.gap })) : undefined }
}

export function travChroms(t: Trav): { x0: number; x1: number; name: string; ref: boolean }[] {
  const c = (t as any).__chroms; if (c) return c
  if (t.tx) { const o = (t.tx.q.chroms.all() as any[]).map(r => ({ x0: r.x0, x1: r.x1, name: r.name, ref: !!r.ref })); (t as any).__chroms = o; return o }   // 11-12: 前計算
  // コンティグ名＝最後の # の後。頭にサンプル名が付く形（GRCh38#0#GRCh38.chr1）はそれを外す
  //   （# の無い参照のパス名 GRCh38.chr1 も、株の名前 GRCh38#0 のサンプル部分を頭から外す）
  const contig = (p: string) => { const c = contigOf(p); const smp = sampleOf(p); if (c.startsWith(smp + '.')) return c.slice(smp.length + 1); if (!p.includes('#') && c === p) { const d = c.indexOf('.'); if (d > 0 && t.haps.some(h => h.split('#')[0] === c.slice(0, d))) return c.slice(d + 1) } return c }   // 11-18: pathNames の規則
  const key = (p: string) => contig(p).replace(/^chr/i, '').toLowerCase()
  const refHid = refHidOf(t)
  let rows = t.db.prepare('SELECT pid, hid, x0, x1, nanch FROM trav WHERE nanch >= 1000 ORDER BY x0').all() as { pid: number; hid: number; x0: number; x1: number; nanch: number }[]
  if (!rows.length) rows = t.db.prepare('SELECT pid, hid, x0, x1, nanch FROM trav WHERE nanch >= 10 ORDER BY x0').all() as any[]
  const lab: { name: string; ref: boolean }[] = []; let k = 0; let act: typeof rows = []
  for (const a of t.atoms) {
    const m = (a.x0 + a.x1) / 2
    while (k < rows.length && rows[k].x0 <= m) act.push(rows[k++])
    act = act.filter(r => r.x1 >= m)
    let best: (typeof rows)[number] | null = null
    for (const r of act) if (r.hid === refHid && (!best || r.nanch > best.nanch)) best = r
    if (best) { lab.push({ name: contig(t.paths[best.pid].path), ref: true }); continue }
    const cnt = new Map<string, number>(), show = new Map<string, string>()
    for (const r of act) { const p = t.paths[r.pid].path; const kk = key(p); cnt.set(kk, (cnt.get(kk) || 0) + 1); if (!show.has(kk)) show.set(kk, contig(p)) }
    let top = '', n = 0; for (const [kk, v] of cnt) if (v > n) { top = kk; n = v }
    lab.push({ name: n >= 3 && n * 2 > act.length && top ? show.get(top)! : '', ref: false })   // 3 本以上かつ過半数（株ごとに名前が違うアセンブリのコンティグ名が 1 本だけで選ばれないように）
  }
  const out: { x0: number; x1: number; name: string; ref: boolean }[] = []
  t.atoms.forEach((a, i) => { const L = lab[i]; const last = out[out.length - 1]
    const same = last && (last.name === L.name || key(last.name) === key(L.name)) && !!last.name === !!L.name
    if (same) { last.x1 = a.x1; if (L.ref && !last.ref) last.name = L.name; last.ref = last.ref || L.ref } else out.push({ x0: a.x0, x1: a.x1, name: L.name, ref: L.ref }) })   // 名前は参照のもの（chrX）を優先
  // 参照に無い挿入（名前の無い区間）が同じ名前に挟まれていれば、その染色体の一部として吸収する（大腸菌で 1 本の染色体が挿入ごとに 24 区間に割れた）。
  // 両端の名前の無い短い区間（全長の 1% 未満）も隣に吸収する
  for (let i = 1; i + 1 < out.length; i++) if (!out[i].name && out[i - 1].name && key(out[i - 1].name) === key(out[i + 1].name)) { out[i - 1].x1 = out[i + 1].x1; out[i - 1].ref = out[i - 1].ref || out[i + 1].ref; out.splice(i, 2); i-- }
  const tiny = Math.max(1, t.R * 0.002)   // 染色体の継ぎ目の名前の無い小片（数〜数百座標）は前の区間に付ける
  for (let i = 1; i < out.length; i++) if (!out[i].name && out[i].x1 - out[i].x0 < tiny) { out[i - 1].x1 = out[i].x1; out.splice(i, 1); i-- }
  const small = Math.max(1, t.R * 0.01)
  if (out.length > 1 && !out[0].name && out[0].x1 - out[0].x0 < small) { out[1].x0 = out[0].x0; out.shift() }
  if (out.length > 1 && !out[out.length - 1].name && out[out.length - 1].x1 - out[out.length - 1].x0 < small) { out[out.length - 2].x1 = out[out.length - 1].x1; out.pop() }
  ;(t as any).__chroms = out; return out
}

// 座標区間 [x0, x1] に重なる通過とコピー。ハプロタイプごとの通過数（×n の材料）も返す
// 錨の床を表示範囲の幅に合わせる（11-02）: 床は広い範囲で硬い領域のかけら（50 錨未満の断片）を隠すためのもの。狭い範囲では短い通過片も範囲の大きな部分を
// 占めるので、床を範囲の座標数の 1 割（下限は構築の最小 10）まで下げる。chr202122v2 x 1,085,725–1,085,925 で、HG03492#1 の 2 回目の通過（錨 48）が隠れ、
// その株にだけあるノードがグラフの絞り込みからも漏れた
export function effFloor(minAnchors: number, x0: number, x1: number): number { return Math.min(minAnchors, Math.max(10, Math.floor((x1 - x0 + 1) * 0.1))) }
export function travRange(t: Trav, x0: number, x1: number, opts: { minOverlap?: number; minAnchors?: number; hid?: number; dups?: boolean; pxw?: number; bx?: number[] | null; lod?: boolean } = {}): any {
  const tm: [string, number][] = []; let tl = Date.now(); const lap = (k: string) => { const n = Date.now(); tm.push([k, n - tl]); tl = n }   // 段ごとの時間（遅いときだけログ）
  // hid を指定したらその株の通過だけ（11-11: 画面が参照の株の通過だけを要るのに全株・全ゲノムを取り、ヒトで 27 MB の応答になっていた）。反復・コピー・重なりも付けない
  if (opts.hid != null && Number.isFinite(opts.hid)) {
    const ma0 = effFloor(opts.minAnchors ?? 0, x0, x1)
    const one = (t.tx ? txRows(t, x0, x1, opts.hid, ma0).sort((a, b) => a.pid - b.pid || a.i0 - b.i0) : t.db.prepare('SELECT * FROM trav WHERE hid = ? AND x0 <= ? AND x1 >= ? ORDER BY pid, i0').all(opts.hid, x1, x0) as TravRow[]).filter(r => r.nanch >= ma0)
    return { x0, x1, bp0: bpOf(t, x0), bp1: bpOf(t, x1 + 1), trav: one, copies: [], reps: [], perHap: { [opts.hid]: one.length }, dups: [] }
  }
  if (t.tx) return travRangeX(t, x0, x1, opts)
  const rows = t.db.prepare('SELECT * FROM trav WHERE x0 <= ? AND x1 >= ? ORDER BY hid, pid, i0').all(x1, x0) as TravRow[]
  const mo = opts.minOverlap ?? 0; const ma = effFloor(opts.minAnchors ?? 0, x0, x1)   // 錨が少ない断片（硬い領域のかけら）は既定で出さない。ヒト v2 は 50 錨未満が 8,964 本で、x≈1.52M の 1 か所に 5,298 本集中
  const out = rows.filter(r => r.nanch >= ma && (mo <= 0 || Math.min(r.x1, x1) - Math.max(r.x0, x0) + 1 >= mo))
  const colsScan = colsScanOf(rows.filter(r => r.nanch >= ma), x0, x1)   // travCols と同じ通過（床だけで絞る）で
  lap('rows'); try { markRepeats(t, out) } catch (e) { console.warn('[trav/range] markRepeats', e) }
  lap('markRepeats'); const copies = t.db.prepare('SELECT id, pid, hid, x0, x1, ia0, ia1, ib0, ib1, bpa, bpb FROM copies WHERE x0 <= ? AND x1 >= ? ORDER BY hid, pid').all(x1, x0) as CopyRow[]
  const perHap: Record<number, number> = {}
  for (const r of out) perHap[r.hid] = (perHap[r.hid] || 0) + 1
  // 反復（出現単位: その株で 2 回以上出るノードの連なり）。トークン範囲しか持たないので、同じコンティグの通過の中の位置から座標を補間する
  const reps = t.db.prepare('SELECT r.id, r.pid, r.hid, r.i0, r.i1, r.bp, t.x0 AS tx0, t.x1 AS tx1, t.i0 AS ti0, t.i1 AS ti1, t.dir FROM reps r JOIN trav t ON t.pid = r.pid AND t.i0 <= r.i1 AND t.i1 >= r.i0 WHERE t.x0 <= ? AND t.x1 >= ? AND t.nanch >= ?').all(x1, x0, ma) as any[]
  const repsOut = reps.map(r => { const L = Math.max(1, r.ti1 - r.ti0); const f0 = Math.max(0, Math.min(1, (r.i0 - r.ti0) / L)), f1 = Math.max(0, Math.min(1, (r.i1 - r.ti0) / L)); const [a0, a1] = r.dir >= 0 ? [f0, f1] : [1 - f1, 1 - f0]
    return { id: r.id, pid: r.pid, hid: r.hid, i0: r.i0, i1: r.i1, bp: r.bp, x0: Math.round(r.tx0 + a0 * (r.tx1 - r.tx0)), x1: Math.round(r.tx0 + a1 * (r.tx1 - r.tx0)) } }).filter(r => r.x1 >= x0 && r.x0 <= x1)   // 反復自体が区間に掛かるものだけ（通過が掛かるだけでは不足）
  lap('copies+reps'); try { addContigInfo(t, out) } catch (e) { console.warn('[trav/range] contig info', e) }
  lap('contigInfo'); let dups: Dup[] = []
  // 行に出ない 2 回目（紫）は求められたときだけ（11-11: 冗長コンティグのトークンを全部読むので、ヒトの初回で 23 秒かかっていた）
  if (opts.dups) try { const rs = redundSpans(t); lap('redund'); dups = [...rs.filter(d => d.x1 >= x0 && d.x0 <= x1), ...pieceOverlaps(out.filter(r => r.nanch >= 50 && !(r as any).fill))] } catch (e) { console.warn('[trav/range] dups', e) }
  lap('overlaps'); const tot = tm.reduce((a, b) => a + b[1], 0); if (tot > 2000) console.log(`[trav/range] ${x0}-${x1} rows ${out.length} ${tot}ms ` + tm.map(([k, v]) => `${k}=${v}`).join(' '))
  return { x0, x1, bp0: bpOf(t, x0), bp1: bpOf(t, x1 + 1), trav: out, copies, reps: repsOut, perHap, dups, colsScan }
}
// 11-12: 索引 <db>.travx から。反復の判定・trim・コンティグの情報は前計算の列（trav_xindex.py）。窓に依らない（以前は表示範囲に入った行だけで判定していた）
export function txRows(t: Trav, x0: number, x1: number, hid?: number, minNanch = 0): TravRow[] {
  // 行は新しい物に詰め替える（delete で列を消すと V8 の遅い形の物になり、全体表示の 10 万行で 2 倍遅かった）
  // 11-25: 床（nanch >= minNanch）は SQL で掛け、行は配列で受けて 1 回だけ物にする（全ゲノムのヒト v2 の全体表示で 17 秒 → 下の NOTES）
  const X = t.tx!; const C = X.tcols; const ix = (n: string) => C.indexOf(n)
  const I = { id: ix('id'), pid: ix('pid'), hid: ix('hid'), i0: ix('i0'), i1: ix('i1'), x0: ix('x0'), x1: ix('x1'), dir: ix('dir'), copy: ix('copy'), nanch: ix('nanch'), bp: ix('bp'), bp0: ix('bp0'), fill: ix('fill'),
    rep: ix('rep'), trim0: ix('trim0'), trim1: ix('trim1'), cs: ix('cs'), ce: ix('ce'), fs: ix('fs'), fe: ix('fe'), cs0: ix('cs0'), ceL: ix('ceL') }
  const raw = minNanch > 0 ? (hid != null ? binQuery<any[]>(X, X.q.travHidRaw, x0, x1, minNanch, hid) : binQuery<any[]>(X, X.q.travRaw, x0, x1, minNanch))
    : (hid != null ? binQuery<any[]>(X, X.q.travHidAllRaw, x0, x1, hid) : binQuery<any[]>(X, X.q.travAllRaw, x0, x1))   // 床なし（MSA の窓）は NULL の nanch も従来どおり含める
  const out: TravRow[] = new Array(raw.length)
  for (let k = 0; k < raw.length; k++) {
    const r = raw[k]; const p = t.paths[r[I.pid]]; const rep = r[I.rep]
    const o: any = { id: r[I.id], pid: r[I.pid], hid: r[I.hid], i0: r[I.i0], i1: r[I.i1], x0: r[I.x0], x1: r[I.x1], dir: r[I.dir], copy: r[I.copy], nanch: r[I.nanch], bp: r[I.bp], bp0: r[I.bp0], fill: r[I.fill],
      rep: rep < 0 ? undefined : rep === 1, pn: p ? p.path : '', cs: r[I.cs], ce: r[I.ce], fs: !!r[I.fs], fe: !!r[I.fe], cs0: !!r[I.cs0], ce1: false, ceL: !!r[I.ceL] }
    if (r[I.trim0] >= 0) o.trim = [r[I.trim0], r[I.trim1]]
    out[k] = o as TravRow
  }
  return out
}
function travRangeX(t: Trav, x0: number, x1: number, opts: { minOverlap?: number; minAnchors?: number; dups?: boolean; pxw?: number; bx?: number[] | null; lod?: boolean }): any {
  const mo = opts.minOverlap ?? 0; const ma = effFloor(opts.minAnchors ?? 0, x0, x1)
  // 11-26: 広い窓は詳細度の段（<db>.linlod、travLod.ts）から。窓の全行を読まない。使えなければ下のその場の要約へ
  if (opts.pxw && opts.pxw > 0 && opts.lod !== false) {
    const S = lodRange(t, x0, x1, { minAnchors: opts.minAnchors ?? 0, minOverlap: mo, dups: !!opts.dups, pxw: opts.pxw, bx: opts.bx ?? null, sumMin: SUM_MIN, cdir: contigDirs(t) }, x => bpOf(t, x))
    if (S) { S.colsScan.max = COLS_SCAN_MAX; return S }
  }
  const floored = txRows(t, x0, x1, undefined, ma); const colsScan = colsScanOf(floored, x0, x1)   // travCols と同じ通過（床だけで絞る）で
  const out = floored.filter(r => mo <= 0 || Math.min(r.x1, x1) - Math.max(r.x0, x0) + 1 >= mo)
    .sort((a, b) => a.hid - b.hid || a.pid - b.pid || a.i0 - b.i0)
  const CC = t.tx!.ccols; const copies = binQuery<any[]>(t.tx!, t.tx!.q.copiesRaw, x0, x1).map(v => { const o: any = {}; for (let k = 0; k < CC.length; k++) o[CC[k]] = v[k]; return o as CopyRow }).sort((a, b) => a.hid - b.hid || a.pid - b.pid || a.id - b.id)
  const perHap: Record<number, number> = {}; for (const r of out) perHap[r.hid] = (perHap[r.hid] || 0) + 1
  const reps = binQuery<any[]>(t.tx!, t.tx!.q.repsRaw, x0, x1).filter(r => r[8] >= ma).map(r => ({ id: r[0], pid: r[1], hid: r[2], i0: r[3], i1: r[4], bp: r[5], x0: r[6], x1: r[7] }))
  let dups: Dup[] = []
  if (opts.dups) try { dups = [...redundSpans(t).filter(d => d.x1 >= x0 && d.x0 <= x1), ...pieceOverlaps(out.filter(r => r.nanch >= 50 && !(r as any).fill))] } catch (e) { console.warn('[trav/range] dups', e) }
  // 11-25: 広い窓（行が SUM_MIN を超え、画面が幅 pxw を渡したとき）は細い行を株×画素の列の要約にする（travSummary.ts）
  if (opts.pxw && opts.pxw > 0 && out.length > SUM_MIN) {
    const refHid = refHidOf(t); const refTrav: TravRow[] = (t as any).__refTrav ?? ((t as any).__refTrav = refHid >= 0 ? txRows(t, 0, t.R, refHid, effFloor(1000, 0, t.R)).sort((a, b) => a.pid - b.pid || a.i0 - b.i0) : [])   // 画面の loadRefTrav と同じ（窓に依らないので覚える）
    const S = summarize(t, out, copies, reps, x0, x1, opts.pxw, opts.bx ?? null, refHid, refTrav, contigDirs(t))
    return { x0, x1, bp0: bpOf(t, x0), bp1: bpOf(t, x1 + 1), trav: S.rows, copies: S.copies, reps: S.reps, perHap, dups, colsScan, ntrav: out.length, ncopies: copies.length, sum: S.sum, bstate: S.bstate }
  }
  return { x0, x1, bp0: bpOf(t, x0), bp1: bpOf(t, x1 + 1), trav: out, copies, reps, perHap, dups, colsScan }
}

// 通過にコンティグの情報を付ける（11-10。構造変異を見るのにコンティグの切れ目と向きが要る）:
//   pn  … パス名（= コンティグ名。同じ名前の断片が複数ありうる）
//   cs, ce … 通過のコンティグ上の位置（bp。断片の開始 p_start ＋ 断片の中の位置）。p_start が無い DB では断片の中の位置
//   fs, fe … 断片（パス）の先頭・末尾まで通過が届いているか（＝断片の切れ目に接する）
//   cs0, ce1 … 通過が接しているのがコンティグの本当の端か（同じ名前の断片のうち最初の始まり・最後の終わり）
function addContigInfo(t: Trav, rows: TravRow[]) {
  const pst = ensureCols(t) ? t.dist!.pStart() : null
  let ext = (t as any).__cext as Map<string, [number, number]> | undefined
  if (!ext) { ext = new Map(); for (const p of t.paths) { const k = p.hid + '\t' + p.path; const a = pst ? pst[p.pid] ?? 0 : 0; const e = ext.get(k); if (!e) ext.set(k, [a, a + p.bp]); else { e[0] = Math.min(e[0], a); e[1] = Math.max(e[1], a + p.bp) } } (t as any).__cext = ext }
  for (const r of rows as any[]) {
    const p = t.paths[r.pid]; if (!p) continue
    const a = pst ? pst[r.pid] ?? 0 : 0; const b0 = r.bp0 ?? 0
    r.pn = p.path; r.cs = a + b0; r.ce = a + b0 + r.bp
    r.fs = r.i0 <= 1; r.fe = r.i1 >= p.ntok - 2
    // 本当のコンティグの端（11-10 改）: 始まりは W 行の start が 0 のときだけ（minigraph-cactus は整列しない端を切るので、最初の断片の始まりでも
    //   start > 0 ならクリップ。fly16 では 2,527 本中 346 本）。終わりはコンティグの長さが GFA に無いので分からない → ce1 は付けず、最後の断片の終わりを ceL に
    const e = ext.get(p.hid + '\t' + p.path)!; r.cs0 = r.fs && a === 0; r.ce1 = false; r.ceL = r.fe && a + p.bp >= e[1]
  }
}

// 同じ株がその座標を 2 回以上持つのに、通過の行では見えない所（11-10。fly16 A2 の chr3R 逆位の切れ目で、グラフの CNV は ×2〜3 なのに
//   Traversals は 1 回に見えた）:
//   redund  … prep が「冗長」として除いたコンティグ（同じ株のほかのコンティグと 9 割以上を共有。paths.excluded=1）。行を作らないので、
//             そのトークンの合意座標の張りを区間にして印だけ出す（隔たり 0.1% 超で区間を分ける）
//   overlap … 同じ株の 2 つの通過（別コンティグ、または同じコンティグの離れた区間）が合意座標で重なる所。同じ行に重ねて描くので見えなかった
export interface Dup { kind: 'redund' | 'overlap'; hid: number; x0: number; x1: number; pid: number; pid2?: number; path: string; bp: number; n: number }
function redundSpans(t: Trav): Dup[] {
  const c = (t as any).__redund as Dup[] | undefined; if (c) return c
  const out: Dup[] = []
  if (ensureCols(t)) {
    const X = t.xOfDense!, dist = t.dist!; const gap = Math.max(200, Math.floor(t.R * 0.001))
    for (const p of t.paths) {
      if (!p.excluded) continue
      const pi = dist.names[p.pid] === p.path ? p.pid : dist.pidx.get(p.path); if (pi == null) continue
      const tk = dist.read(pi, 0, dist.ntok(pi)); const xs: number[] = []
      for (let i = 0; i < tk.length; i++) { const x = X[tk[i]]; if (x >= 0) xs.push(x) }
      if (!xs.length) continue
      xs.sort((a, b) => a - b); let a = xs[0], n = 1
      const push = (b: number) => { if (n >= 20) out.push({ kind: 'redund', hid: p.hid, x0: a, x1: b, pid: p.pid, path: p.path, bp: p.bp, n }) }
      for (let i = 1; i < xs.length; i++) { if (xs[i] - xs[i - 1] > gap) { push(xs[i - 1]); a = xs[i]; n = 0 } n++ }
      push(xs[xs.length - 1])
    }
  }
  out.sort((p, q) => p.x0 - q.x0); (t as any).__redund = out; return out
}
export { redundSpans }

// 11-27（linear-redmark）: 行頭の印「この株の冗長コンティグが今の範囲に掛かる」の材料。prep の trav 段が作る <db>.excl（trav_excl.py。
//   除外コンティグごとの合意座標の区間とコンティグ上の位置）を丸ごと覚えて範囲で切る。全ゲノム v2 でも 1 万行・0.4 MB。
//   以前の行頭の「+n冗長」はゲノム全体の数で、範囲に関係なく全行に出ていた。.excl が無い・.trav と合わない DB は、紫の印（dups=1）で
//   redundSpans を一度でも求めた後だけ、その結果から出す（redundSpans の初回は除外パスのトークンを全部読むので、ここでは呼ばない）
type ExclRow = { pid: number; hid: number; x0: number; x1: number; c0: number; c1: number; dir: number; n: number }
function exclRows(t: Trav): ExclRow[] | null {
  const c = (t as any).__excl as ExclRow[] | null | undefined; if (c !== undefined) return c
  let out: ExclRow[] | null = null
  try {
    const base = path.join(getDbDir(), path.basename(t.dbFile)); const cands = [base + '.excl']; try { cands.push(fs.realpathSync(base) + '.excl') } catch { /* */ }
    const f = cands.find(p => { try { return fs.existsSync(p) } catch { return false } })
    if (f) { const d = new Database(f, { readonly: true, fileMustExist: true })
      try { const m = d.prepare("SELECT value FROM meta WHERE key = 'trav_size'").get() as { value: string } | undefined; const tsz = fs.statSync(t.file).size
        if (m && Number(m.value) === tsz) out = (d.prepare('SELECT pid, hid, x0, x1, c0, c1, dir, nanch AS n FROM excl').all() as ExclRow[]).sort((a, b) => a.x0 - b.x0)
        else console.log(`[trav/redund] ${path.basename(f)} が .trav と合わない（trav_size ${m?.value} ≠ ${tsz}）。使わない`)
      } finally { d.close() } }
  } catch (e) { console.warn('[trav/redund] .excl', e); out = null }
  ;(t as any).__excl = out; return out
}
export type RedundItem = { pid: number; path: string; x0: number; x1: number; c0?: number; c1?: number; dir?: number; bp: number }
// 範囲 [x0, x1] に掛かる冗長コンティグを株ごとに。items は合意座標で長い順に最大 per 本（ツールチップ用）、n はコンティグの数
export function redundInRange(t: Trav, x0: number, x1: number, per = 4): { hid: number; n: number; items: RedundItem[] }[] {
  const ex = exclRows(t)
  const by = new Map<number, Map<number, RedundItem>>()
  const add = (hid: number, it: RedundItem) => { let m = by.get(hid); if (!m) by.set(hid, m = new Map())
    const o = m.get(it.pid); if (!o || it.x1 - it.x0 > o.x1 - o.x0) m.set(it.pid, it) }   // 同じコンティグの区間が複数掛かるときは長い方
  if (ex) { for (const r of ex) { if (r.x0 > x1) break; if (r.x1 < x0) continue; const p = t.paths[r.pid]; if (!p) continue
      add(r.hid, { pid: r.pid, path: p.path, x0: r.x0, x1: r.x1, c0: r.c0, c1: r.c1, dir: r.dir, bp: p.bp }) } }
  else { const rs = (t as any).__redund as Dup[] | undefined; if (rs) for (const d of rs) { if (d.x0 > x1) break; if (d.x1 < x0) continue; add(d.hid, { pid: d.pid, path: d.path, x0: d.x0, x1: d.x1, bp: d.bp }) } }
  const out: { hid: number; n: number; items: RedundItem[] }[] = []
  for (const [hid, m] of by) { const its = [...m.values()].sort((a, b) => (b.x1 - b.x0) - (a.x1 - a.x0)); out.push({ hid, n: its.length, items: its.slice(0, per) }) }
  return out.sort((a, b) => a.hid - b.hid)
}
function pieceOverlaps(rows: TravRow[]): Dup[] {
  const byHap = new Map<number, TravRow[]>(); for (const r of rows) { if (!byHap.has(r.hid)) byHap.set(r.hid, []); byHap.get(r.hid)!.push(r) }
  const out: Dup[] = []
  for (const [hid, rs] of byHap) {
    rs.sort((a, b) => a.x0 - b.x0)
    for (let i = 0; i < rs.length; i++) for (let j = i + 1; j < rs.length && rs[j].x0 <= rs[i].x1; j++) {
      const a = rs[i], b = rs[j]; const o0 = Math.max(a.x0, b.x0), o1 = Math.min(a.x1, b.x1); if (o1 < o0) continue
      out.push({ kind: 'overlap', hid, x0: o0, x1: o1, pid: a.pid, pid2: b.pid, path: '', bp: 0, n: 0 })
    }
  }
  return out
}

// 錨でないトークンも含めた「このコンティグのトークン区間 [i0, i1] が座標のどこに当たるか」は trav 表から引く
// 12-14（cnv-linear）: 株 hid の範囲に掛かる行（床なし）。索引 .travx があればそれを、無ければ .trav の表を引く
export function txRowsAny(t: Trav, x0: number, x1: number, hid: number): TravRow[] {
  if (t.tx) return txRows(t, x0, x1, hid, 0)
  return t.db.prepare('SELECT * FROM trav WHERE x0 <= ? AND x1 >= ? AND hid = ?').all(x1, x0, hid) as TravRow[]
}
export function travOfPath(t: Trav, pid: number): TravRow[] {
  return t.db.prepare('SELECT * FROM trav WHERE pid = ? ORDER BY i0').all(pid) as TravRow[]
}

export function repsOfRange(t: Trav, pids: number[]): any[] {
  if (!pids.length) return []
  const q = `SELECT id, pid, hid, i0, i1, bp FROM reps WHERE pid IN (${pids.map(() => '?').join(',')}) ORDER BY pid, i0`
  return t.db.prepare(q).all(...pids)
}

// 反復（出現単位）を座標に写したもの（hid ごと、x0 順）。×n の裏付けに使う
function repsByHap(t: Trav): Map<number, [number, number][]> {
  const c = (t as any).__repsByHap; if (c) return c
  const rows = t.db.prepare('SELECT r.hid, r.i0, r.i1, t.x0 AS tx0, t.x1 AS tx1, t.i0 AS ti0, t.i1 AS ti1, t.dir FROM reps r JOIN trav t ON t.pid = r.pid AND t.i0 <= r.i1 AND t.i1 >= r.i0').all() as any[]
  const m = new Map<number, [number, number][]>()
  for (const r of rows) { const L = Math.max(1, r.ti1 - r.ti0); const f0 = Math.max(0, Math.min(1, (r.i0 - r.ti0) / L)), f1 = Math.max(0, Math.min(1, (r.i1 - r.ti0) / L)); const [a0, a1] = r.dir >= 0 ? [f0, f1] : [1 - f1, 1 - f0]
    if (!m.has(r.hid)) m.set(r.hid, []); m.get(r.hid)!.push([Math.round(r.tx0 + a0 * (r.tx1 - r.tx0)), Math.round(r.tx0 + a1 * (r.tx1 - r.tx0))]) }
  for (const v of m.values()) v.sort((a, b) => a[0] - b[0])
  ;(t as any).__repsByHap = m; return m
}
// 原子 × ハプロタイプの通過数（ブロックの段の ×n）。座標の再訪だけでは信用できない（試作で untangle の重複の +1% しか拾えず、もつれで偽が出る）ので、
// ×n はその株の反復（2 回以上出るノードの連なり）がその原子に掛かるときだけ数える。通過が原子の半分以上を覆うか、通過が原子に収まる（原子の内側の小さな通過）ものを数える
// 単調性の違反の切断を持つハプロタイプが通る株の 3 割を超える原子は「もつれ」（順序が線形にならない硬い領域）とし、×n を数えない
// 11-25: prep が .travx に前計算した応答（atom_stats、trav_atoms.py）。minanch が一致すれば JSON の文字列のまま返す（無ければ null で従来の計算）
export function travAtomStatsRaw(t: Trav, minAnchors = 50): string | null {
  const X = t.tx; if (!X) return null
  try { const row = X.db.prepare("SELECT z FROM atom_stats WHERE minanch = ?").get(minAnchors) as { z: Buffer } | undefined; return row ? zlib.inflateSync(row.z).toString('utf8') : null }
  catch { return null }   // 表が無い（古い .travx）
}
export function travAtomStats(t: Trav, minAnchors = 50): { atoms: { id: number; nhap: number; nhap2: number; tangled: boolean; counts: Record<number, number> }[] } {
  const key = `atoms:${minAnchors}`; const c = (t as any)[key]; if (c) return c
  // 11-25: 行は配列で受け、8,192 行ごとに取り消しを見る（以前は .all() の間は止められなかった）
  const rows: { hid: number; x0: number; x1: number; nanch: number }[] = []; let nIt = 0
  for (const v of t.db.prepare('SELECT hid, x0, x1, nanch FROM trav WHERE nanch >= ? ORDER BY x0').raw().iterate(minAnchors) as Iterable<[number, number, number, number]>) { if ((++nIt & 8191) === 0) checkCancel(); rows.push({ hid: v[0], x0: v[1], x1: v[2], nanch: v[3] }) }
  const out = t.atoms.map(a => ({ id: a.id, nhap: 0, nhap2: 0, tangled: false, counts: {} as Record<number, number> }))
  const RB = repsByHap(t); const hasRep = (hid: number, a: TravAtom) => { const v = RB.get(hid); if (!v) return false; for (const [r0, r1] of v) { if (r0 > a.x1) break; if (r1 >= a.x0) return true } return false }
  let j = 0
  for (let ai = 0; ai < t.atoms.length; ai++) {
    const a = t.atoms[ai]; const o = out[ai]
    while (j < rows.length && rows[j].x1 < a.x0) j++
    // ハプロタイプごとに、原子に関わる通過を x の順に見て、既に数えた範囲と 50% 以上重なるものだけを「もう 1 回」と数える
    // （共線な断片が並んでいるだけなら 1 回。硬い領域の細切れを ×n にしない）
    const seen: Record<number, [number, number][]> = {}
    for (let k = j; k < rows.length && rows[k].x0 <= a.x1; k++) {
      const r = rows[k]; const ov = Math.min(r.x1, a.x1) - Math.max(r.x0, a.x0) + 1
      if (!(ov >= 0.5 * (a.x1 - a.x0 + 1) || (r.x0 >= a.x0 && r.x1 <= a.x1))) continue
      const rs = seen[r.hid] || (seen[r.hid] = []); let dup = false
      for (const [s0, s1] of rs) { const o2 = Math.min(s1, r.x1) - Math.max(s0, r.x0) + 1; if (o2 >= 0.5 * Math.min(s1 - s0 + 1, r.x1 - r.x0 + 1)) { dup = true; break } }
      if (dup || rs.length === 0) o.counts[r.hid] = (o.counts[r.hid] || 0) + 1
      rs.push([r.x0, r.x1])
    }
    for (const h of Object.keys(o.counts)) { const hid = Number(h); if (o.counts[hid] >= 2 && !hasRep(hid, a)) o.counts[hid] = 1 }   // 反復の裏付けが無い再訪は 1 回に
    const v = Object.values(o.counts); o.nhap = v.length; o.tangled = (a.ntangle || 0) > 0.3 * Math.max(1, o.nhap); o.nhap2 = o.tangled ? 0 : v.filter(n => n >= 2).length
  }
  const res = { atoms: out }; (t as any)[key] = res; return res
}

// 座標区間の錨のノード名（グラフの強調用）。dense_of_x と id_map から n{元 id}
export function nodeNamesForRange(t: Trav, x0: number, x1: number, max = 5000): string[] {
  // 11-04: 以前は要求ごとに dense_of_x と id_map（全ゲノムで計 0.9 GB）を SQLite から読み直していた。読み込み済みの配列を使う
  if (t.tx && t.tx.arr?.hdr.dense_of_x) {   // 11-12: 配列ファイルから。広い範囲は 64 か所の連続した塊を読む（位置ごとの点読みにしない）
    const idf = idOf(t); const a = Math.max(0, x0), b = Math.min(t.R - 1, x1); const n = b - a + 1; if (n <= 0) return []
    const out: string[] = []
    // 11-26: idf は id_map.npy を 64 KB ずつ読む（cold の Lustre で 1 回 10 ms 前後）。広く散った 1,500 個で 20 秒を超え、取り消しが止まらなかったので 64 個ごとに検査点
    if (n <= max) { const d = denseSlice(t.tx, a, b)!; for (let k = 0; k < d.length; k++) { if ((k & 63) === 63) checkCancel(); if (d[k] >= 1) out.push('n' + idf(d[k])) } return out }
    const NB = 64, per = Math.ceil(max / NB)
    for (let k = 0; k < NB; k++) { checkCancel(); const s0 = a + Math.floor(k * n / NB); const d = denseSlice(t.tx, s0, Math.min(b, s0 + per - 1))!; for (let i = 0; i < d.length; i++) { if ((i & 63) === 63) checkCancel(); if (d[i] >= 1) out.push('n' + idf(d[i])) } }
    return out
  }
  const dense = denseOfX(t); if (!dense.length) return []; const idf = idOf(t)
  const a = Math.max(0, x0), b = Math.min(dense.length - 1, x1); const n = b - a + 1; if (n <= 0) return []
  const step = n > max ? n / max : 1; const out: string[] = []
  for (let k = 0; k < Math.min(n, max); k++) { if ((k & 63) === 63) checkCancel(); const x = a + Math.floor(k * step); const d = dense[x]; if (d >= 1) out.push('n' + idf(d)) }
  return out
}

// ---- 錨の列（ブロックと塩基の間の段） ----
// 表示範囲 [x0, x1] を ncol 列に等分し、各通過（行）について列ごとに
//   pres = その列の錨（座標を持つノード）のうち行が持つ割合、cls = 行がその列で持つトークン列（錨も錨でないノードも、合意の向きで）のアレル番号
//   （同じトークン列＝同じ番号。0 ＝最多、255 ＝その列に掛からない）、ins = 錨でないノードの bp（挿入の長さ）
// を返す。トークンは distill の p_tok を通過の範囲だけ読む。走査が COLS_SCAN_MAX トークンを超える範囲は tooBig で断る（画面はブロックの段のまま）。
const COLS_SCAN_MAX = Number(process.env.AMIPA_TRAV_COLS_MAX) || 30_000_000
// 錨の列の走査量の見積もり: 通過のうち窓に掛かる割合（x が錨の番号に比例するとして）× トークン数 ＋ 余白。ヒトは 1 通過が 100 万トークンなので全長で数えると小さな窓でも断ってしまう。
// travCols・travNodeSet が断る判定と、travRange が画面に返す colsScan（Anchors の段を押せるか）は必ずこの 1 つを使う（判定がずれると「押せるのに開けない」が起きる）
function colsScanTok(rows: { x0: number; x1: number; i0: number; i1: number }[], x0: number, x1: number): number {
  let ntok = 0; for (const r of rows) { const span = Math.max(1, r.x1 - r.x0 + 1); const ov = Math.max(0, Math.min(r.x1, x1) - Math.max(r.x0, x0) + 1); ntok += Math.ceil((r.i1 - r.i0 + 1) * Math.min(1, ov / span) * 1.2) + 1000 }
  return ntok
}
/** 画面向け: この範囲で錨の列を開けるか（ntok > max なら断られる）。rows は travCols と同じ床（effFloor）で絞った通過 */
function colsScanOf(rows: { x0: number; x1: number; i0: number; i1: number }[], x0: number, x1: number) { return { ntok: colsScanTok(rows, x0, x1), max: COLS_SCAN_MAX, nrows: rows.length } }
function b64(buf: ArrayBufferView): string { return Buffer.from(buf.buffer, buf.byteOffset, buf.byteLength).toString('base64') }
export function ensureCols(t: Trav): boolean {
  if (t.xOfDense && t.kindOfDense && t.bpOfDense && t.dist) return true
  if (t.dist === null) return false
  const dir = distillFor(path.join(getDbDir(), path.basename(t.dbFile)))
  if (!dir) { t.dist = null; return false }
  // demo-workers（11-26）: 3 つの配列は SharedArrayBuffer に置き、Linear の worker の間で 1 つだけ持つ（sharedState.ts）。
  //   ヒト v2 で x_of_dense 544 MB＋kind 136 MB＋bp 544 MB。以前は worker ごと（＝1 本しか置けなかった）
  const group = path.basename(t.dbFile); const pre = group + ':' + t.mtime + ':'
  const blobInto = (name: string) => sharedArray(pre + name, group, alloc => { const r = arrRow(t.db, name); if (!r) return null
    const sab = alloc(r.blob.byteLength); Buffer.from(sab).set(r.blob); return { sab, meta: { n: r.blob.byteLength } } })
  const xd = blobInto('x_of_dense'); const kd = blobInto('kind')
  if (!xd || !kd) { t.dist = null; return false }
  t.xOfDense = new Int32Array(xd.sab)
  t.kindOfDense = new Uint8Array(kd.sab)
  t.dist = openDistill(dir)
  const N = t.xOfDense.length
  // ノードの bp: 前処理（trav_build）が .trav に bp（dense → bp、int32）を入れていればそれを使う。無ければ distill の s_bp を s_id で並べ直す
  //   （s_bp は S 行のファイル順。全ゲノムで各 650 MB の Float64 に展開）
  const bpe = sharedArray(pre + 'bp', group, alloc => {
    const bpa = arrRow(t.db, 'bp')
    if (bpa && bpa.blob.byteLength === N * 4) { const sab = alloc(N * 4); Buffer.from(sab).set(bpa.blob); return { sab, meta: { src: 'trav' } } }
    const sab = alloc(N * 4); const bp = new Int32Array(sab)
    const rd = (f: string) => { const fd = fs.openSync(path.join(dir, f), 'r'); const head = Buffer.alloc(128); fs.readSync(fd, head, 0, 128, 0); const major = head[6]; const hlen = major === 1 ? head.readUInt16LE(8) : head.readUInt32LE(8); const off = (major === 1 ? 10 : 12) + hlen
      const hb = Buffer.alloc(hlen); fs.readSync(fd, hb, 0, hlen, major === 1 ? 10 : 12); const m = /'descr':\s*'[<|=]?([iu])(\d)'/.exec(hb.toString('latin1')); const w = m ? Number(m[2]) : 4
      const sz = fs.fstatSync(fd).size - off; const buf = Buffer.alloc(sz); fs.readSync(fd, buf, 0, sz, off); fs.closeSync(fd)
      const n = sz / w; const out = new Float64Array(n)
      if (w === 8) { const v = new BigInt64Array(buf.buffer, buf.byteOffset, n); for (let i = 0; i < n; i++) out[i] = Number(v[i]) } else { const v = new Int32Array(buf.buffer, buf.byteOffset, n); out.set(v) }
      return out }
    try { const sid = rd('s_id.npy'), sbp = rd('s_bp.npy'); for (let i = 0; i < sid.length; i++) { const d = sid[i]; if (d >= 0 && d < N) bp[d] = sbp[i] } } catch (e) { console.log('[trav] s_bp read failed: ' + String(e)) }
    return { sab, meta: { src: 'distill' } } })
  t.bpOfDense = bpe ? new Int32Array(bpe.sab) : new Int32Array(N)
  return true
}
// demo-workers（11-26）: .trav の arrays 表の配列を台帳（sharedState.ts）で共有して読む。無ければ null。
//   ヒト v2 で id_map 1.1 GB・x_fill 544 MB・合意の並び 1.1 GB・元の id の索引 1.6 GB。以前は Linear の worker ごとに持った
function sharedBlob(t: Trav, name: string): SharedArrayBuffer | null {
  const group = path.basename(t.dbFile)
  const e = sharedArray(group + ':' + t.mtime + ':' + name, group, alloc => { const r = arrRow(t.db, name); if (!r) return null; const sab = alloc(r.blob.byteLength); Buffer.from(sab).set(r.blob); return { sab, meta: {} } })
  return e ? e.sab : null
}
const xfillOf = (t: Trav): Int32Array | null => { const c = (t as any).__xfill; if (c !== undefined) return c; const sab = sharedBlob(t, 'x_fill'); const v = sab ? new Int32Array(sab) : null; (t as any).__xfill = v; return v }
// 通過 r の、窓 [x0, x1] に当たるトークン区間を distill から読む。はみ出す通過は（x が錨の番号に比例するとして）区間を見積もり、読んだ端の錨が窓の中なら広げて読み直す
function windowTokens(t: Trav, r: TravRow, pi: number, x0: number, x1: number): { toks: Float64Array; s0: number; nread: number; tRead: number } {
  const X = t.xOfDense!, K = t.kindOfDense!, dist = t.dist!
  const Lt = r.i1 - r.i0 + 1; const span = Math.max(1, r.x1 - r.x0); let s0 = r.i0, e0 = r.i1 + 1
  if (r.x0 < x0 || r.x1 > x1) {
    const wx0 = Math.max(x0, r.x0), wx1 = Math.min(x1, r.x1)
    const fa = r.dir >= 0 ? (wx0 - r.x0) / span : (r.x1 - wx1) / span, fb = r.dir >= 0 ? (wx1 - r.x0) / span : (r.x1 - wx0) / span
    const pad = Math.max(500, 0.1 * (fb - fa) * Lt + 0.02 * Lt); s0 = Math.max(r.i0, Math.floor(r.i0 + fa * Lt - pad)); e0 = Math.min(r.i1 + 1, Math.ceil(r.i0 + fb * Lt + pad))
  }
  let toks: Float64Array; let nread = 0, tRead = 0
  for (;;) {
    const tr0 = Date.now(); toks = dist.read(pi, s0, e0); tRead += Date.now() - tr0; nread += toks.length
    let lo = -1, hi = -1
    for (let k = 0; k < toks.length; k++) { const d = toks[k]; const kd = K[d]; if ((kd === 1 || kd === 2) && X[d] >= 0) { lo = X[d]; break } }
    for (let k = toks.length - 1; k >= 0; k--) { const d = toks[k]; const kd = K[d]; if ((kd === 1 || kd === 2) && X[d] >= 0) { hi = X[d]; break } }
    // 読んだ区間の端の錨が窓の端を越えていなければ広げる（11-02）。以前は「端の錨が窓の中なら」で、見積もり（トークンを x に比例で置く）が窓を
    // 飛び越えたとき（端の錨が窓の外）に広げず、窓の手前のトークンを取りこぼした（chr202122v2 x 2,639,602 の n76136864。片の中のトークンの密度が一様でない）
    const fwd = r.dir >= 0, none = lo < 0 || hi < 0
    const cutLo = s0 > r.i0 && (none || (fwd ? lo > x0 : lo < x1)), cutHi = e0 < r.i1 + 1 && (none || (fwd ? hi < x1 : hi > x0))
    if (!cutLo && !cutHi) break
    const grow = Math.max(1000, e0 - s0); if (cutLo) s0 = Math.max(r.i0, s0 - grow); if (cutHi) e0 = Math.min(r.i1 + 1, e0 + grow)
  }
  return { toks, s0, nread, tRead }
}
// 窓 [x0, x1] に当たるトークンを合意の向きに歩く（dir<0 なら逆から）。錨（kind 1/2、x が窓の中）はその x で、錨でないノードは直前の錨の x で fn に渡す
// （窓の最初の錨より前の錨でないノードは次の錨に付ける＝窓の縁をまたぐ錨の間の配列）。窓の外の錨を見たら「外」に戻り、そこから先の錨でないノードは捨てる。ti = 錨のトークン番号（錨でないときは -1）
function forEachWindowToken(r: TravRow, toks: Float64Array, s0: number, x0: number, x1: number, X: Int32Array, K: Uint8Array, fn: (d: number, isAnchor: boolean, xa: number, ti: number) => void) {
  const n = toks.length; const step = r.dir >= 0 ? 1 : -1; let k = r.dir >= 0 ? 0 : n - 1; let curX = -1; let pend: number[] = []
  for (; k >= 0 && k < n; k += step) {
    const d = toks[k]; const kd = K[d]
    if (kd === 1 || kd === 2) {
      const x = X[d]
      if (x >= x0 && x <= x1) { if (pend.length) { for (const q of pend) fn(q, false, x, -1); pend = [] } curX = x; fn(d, true, x, s0 + k) }
      else { curX = -1; pend = [] }
    } else if (curX >= 0) fn(d, false, curX, -1)
    else pend.push(d)
  }
}
// 同じコンティグの通過どうしの x の重なりが「同じ座標の再訪（反復＝×k）」か「向きの変わり目・接合部の乱れ（1 回の通過が割れただけ）」かを、
// 重なりの中の錨の数で判定して rep に書く（2026-10-26）。逆位の片は隣の通過の x 範囲に収まるが、隣の通過はその範囲に錨を持たない（DDTL: 17 錨 対 121 錨）。
// 反復は両方が重なりの中に錨を持つ（ecoli 原子 365: 198 錨の 2 回目）。判定の読みは 1 要求あたり 400 回まで。それを超えた分と distill が無いときは重なりだけで true（従来）
function markRepeats(t: Trav, rows: TravRow[]): void {
  const ok = ensureCols(t); const byPid = new Map<number, TravRow[]>(); let budget = 400
  for (const r of rows) { (r as any).rep = undefined; if (!byPid.has(r.pid)) byPid.set(r.pid, []); byPid.get(r.pid)!.push(r) }
  // 11-23: 重なりの中の錨のノードの集合（null＝読めない・上限超え＝従来どおり重なりだけで判定）。反復は同じ錨のノードを両方が通るときだけ（prep の trav_xindex と同じ規則）
  const anchorsIn = (r: TravRow, a: number, b: number): Set<number> | null => {
    if (!ok || budget <= 0) return null
    const pi = (t.dist!.names[r.pid] === t.paths[r.pid].path) ? r.pid : t.dist!.pidx.get(t.paths[r.pid].path); if (pi == null) return null
    budget--; const wt = windowTokens(t, r, pi, a, b); const st = new Set<number>()
    forEachWindowToken(r, wt.toks, wt.s0, a, b, t.xOfDense!, t.kindOfDense!, (d, isA) => { if (isA) st.add(d) })
    return st }
  for (const trs of byPid.values()) {
    if (trs.length < 2) continue
    trs.sort((p, q) => p.i0 - q.i0)
    let gx0 = trs[0].x0, gx1 = trs[0].x1, members: TravRow[] = [trs[0]]
    for (let i = 1; i < trs.length; i++) { const r = trs[i]
      const ov = Math.min(gx1, r.x1) - Math.max(gx0, r.x0) + 1
      if (ov >= 0.5 * Math.min(gx1 - gx0 + 1, r.x1 - r.x0 + 1)) {
        const a = Math.max(gx0, r.x0), b = Math.min(gx1, r.x1); const need = 10
        const rs = anchorsIn(r, a, b); const nr = rs ? rs.size : Infinity; let ng = 0, nsh = 0
        if (nr >= need) for (const m of members) { const ms = anchorsIn(m, a, b); if (!rs || !ms) { ng = nsh = Infinity; break } ng += ms.size; for (const d of rs) if (ms.has(d)) nsh++; if (nsh >= need) break }
        const rep = nr >= need && nsh >= need; (r as any).rep = rep
        if (rep) { gx0 = Math.min(gx0, r.x0); gx1 = Math.max(gx1, r.x1); members.push(r); continue }
        // 反復でない重なり（逆位の片・接合部の乱れ）: 重なりの中に錨を持たない側の x 範囲からその区間を除く（trim）。通過の x0/x1 は錨の最小・最大なので、
        // ε で吸われた 1〜2 個の錨のせいで両側の通過が反転ブロックの座標まで食い込み、各行の並びで同じブロックが 2 度描かれて連結線が乱れた（DDTL）
        if (nr < need) (r as any).trim = [a, b]; else if (ng < need) (members[members.length - 1] as any).trim = [a, b]
      }
      gx0 = r.x0; gx1 = r.x1; members = [r]
    }
  }
}
// dense → 元の GFA id（11-04）: .trav の meta.id_identity（trav_build が書く。id_map が 1..N の連番）なら配列を持たずに d そのもの。
//   全ゲノム MC は連番で、id_map（651 MB）を読み込まずに済む
export function idOf(t: Trav): (d: number) => number {
  if (t.meta.id_identity === true || t.meta.id_identity === 'true' || t.meta.id_identity === 1) return d => d
  // 11-25: distill の id_map.npy を位置で読む（64 KB の塊、直近 256 塊を覚える）。以前は .trav の id_map（ヒト v2 で int64 × 1.36 億 = 1.09 GB）を
  //   丸ごと読み込み、狭い範囲の遺伝子（/genes）の初回が cold で 12 秒・930 MB の読みになった。窓のノードの id は近いので数回の読みで済む
  const rd = idMapNpy(t); if (rd) return rd
  const im = idMapOf(t); return d => Number(im[d - 1])
}
const ID_BLK = 8192
function idMapNpy(t: Trav): ((d: number) => number) | null {
  const c = (t as any).__idnpy; if (c !== undefined) return c
  let r: ((d: number) => number) | null = null
  try {
    const dir = distillFor(path.join(getDbDir(), path.basename(t.dbFile))); const f = dir ? path.join(dir, 'id_map.npy') : ''
    if (f && fs.existsSync(f)) {
      const fd = fs.openSync(f, 'r'); const h = Buffer.alloc(256); fs.readSync(fd, h, 0, 256, 0)
      const major = h[6]; const hlen = major === 1 ? h.readUInt16LE(8) : h.readUInt32LE(8); const off = (major === 1 ? 10 : 12) + hlen
      const hdr = h.toString('latin1', major === 1 ? 10 : 12, off); const n = (fs.fstatSync(fd).size - off) / 8
      const N = t.xOfDense ? t.xOfDense.length - 1 : n
      if (/'descr':\s*'<i8'/.test(hdr) && n === N) {
        const blocks = new Map<number, BigInt64Array>()
        r = (d: number) => { const i = d - 1; if (i < 0 || i >= n) return NaN; const b = Math.floor(i / ID_BLK); let a = blocks.get(b)
          if (!a) { const len = Math.min(ID_BLK, n - b * ID_BLK); const buf = Buffer.alloc(len * 8); fs.readSync(fd, buf, 0, buf.length, off + b * ID_BLK * 8)
            a = new BigInt64Array(buf.buffer, buf.byteOffset, len); blocks.set(b, a); if (blocks.size > 256) blocks.delete(blocks.keys().next().value as number) }
          return Number(a[i - b * ID_BLK]) }
      } else fs.closeSync(fd)
    }
  } catch (e) { console.log('[trav] id_map.npy: ' + String(e)); r = null }
  ;(t as any).__idnpy = r; return r
}
// 元の id → dense（無ければ -1）
export function denseOf(t: Trav): (v: number) => number {
  const N = t.xOfDense ? t.xOfDense.length - 1 : 0
  if (t.meta.id_identity === true || t.meta.id_identity === 'true' || t.meta.id_identity === 1) return v => (v >= 1 && v <= N ? v : -1)
  const { ids, order } = origIndex(t)
  return v => { let lo = 0, hi = order.length - 1; while (lo <= hi) { const mid = (lo + hi) >> 1; const vv = ids[order[mid]]; if (vv === v) return order[mid] + 1; if (vv < v) lo = mid + 1; else hi = mid - 1 } return -1 }
}
function idMapOf(t: Trav): BigInt64Array {
  const c = (t as any).__idmap as BigInt64Array | undefined; if (c) return c
  const sab = sharedBlob(t, 'id_map')
  const arr = sab ? new BigInt64Array(sab) : new BigInt64Array(0)
  ;(t as any).__idmap = arr; return arr
}
// 窓の通過と、通過ごとの窓のトークンの読み手（11-12）。タイル（.xtiles）と索引（.travx）があればそれを、無ければ distill と全ゲノムの配列（従来）
type TokFn = (d: number, isA: boolean, xa: number, ti: number, bp: number) => void
interface WinSrc { rows: TravRow[]; each: (r: TravRow, fn: TokFn) => number; leafKey: (d: number) => number }
function windowSource(t: Trav, x0: number, x1: number, minAnchors: number): WinSrc | { error: string } {
  const floor = effFloor(minAnchors, x0, x1)
  if (t.tx && t.xt) {
    const rows = txRows(t, x0, x1, undefined, floor).sort((a, b) => a.hid - b.hid || a.pid - b.pid || a.i0 - b.i0)
    const xt = t.xt; const tA = x0 >> xt.S; let tiles: ReturnType<typeof readTiles> | null = null
    return { rows, leafKey: d => d, each: (r, fn) => { if (!tiles) tiles = readTiles(xt, tA, x1 >> xt.S); const T = rowTokens(xt, tiles, tA, r.id); forEachRowToken(T, r.dir, x0, x1, fn); return T.n } }
  }
  if (!ensureCols(t)) return { error: 'distill か x_of_dense が無い' }
  const X = t.xOfDense!, K = t.kindOfDense!, BP = t.bpOfDense!, dist = t.dist!
  const rows = t.db.prepare('SELECT * FROM trav WHERE x0 <= ? AND x1 >= ? AND nanch >= ? ORDER BY hid, pid, i0').all(x1, x0, floor) as TravRow[]
  try { markRepeats(t, rows) } catch (e) { console.warn('[trav/cols] markRepeats', e) }
  return { rows, leafKey: d => d, each: (r, fn) => {
    // distill のパス番号: .trav の pid は distill の p_names の順（構築器が同じ順で読む）。名前で引くと重複した名前（ヒト v2 の分割された W 行）で別のパスに当たる
    const pi = (dist.names[r.pid] === t.paths[r.pid].path) ? r.pid : dist.pidx.get(t.paths[r.pid].path); if (pi == null) return 0
    const wt = windowTokens(t, r, pi, x0, x1); forEachWindowToken(r, wt.toks, wt.s0, x0, x1, X, K, (d, isA, xa, ti) => fn(d, isA, xa, ti, BP[d])); return wt.nread } }
}
// 12-14（cnv-linear）: 除外コンティグの通過（<db>.cnv の xpass）の窓のトークン。.xtiles があれば、窓のタイルの全トークン（.trav の行のもの）から
//   ノード → 座標・錨か・bp の表を作り、除外コンティグのトークン（distill の p_tok を区間だけ読む）をそれで歩く（全ゲノムの配列を載せない）。
//   除外コンティグは同じ株のほかのコンティグと 9 割以上を共有するので、ほとんどのノードは表にある。表に無いノードは錨でない（bp 0）として扱う
type EachFn = (r: TravRow, fn: (d: number, isA: boolean, xa: number, ti: number, bpd: number) => void) => number
function xpassEach(t: Trav, x0: number, x1: number): EachFn | null {
  const dir = distillFor(path.join(getDbDir(), path.basename(t.dbFile))); if (!dir) return null
  const pidx = (dist: Distill, r: TravRow) => (dist.names[r.pid] === t.paths[r.pid].path) ? r.pid : dist.pidx.get(t.paths[r.pid].path)
  const MAXTOK = 2_000_000
  if (!t.xt) { if (!ensureCols(t)) return null
    const X = t.xOfDense!, K = t.kindOfDense!, BP = t.bpOfDense!, dist = t.dist!
    return (r, fn) => { const pi = pidx(dist, r); if (pi == null) return 0; const wt = windowTokens(t, r, pi, x0, x1); forEachWindowToken(r, wt.toks, wt.s0, x0, x1, X, K, (d, isA, xa, ti) => fn(d, isA, xa, ti, BP[d])); return wt.nread } }
  const xt = t.xt; const dist = t.dist ?? openDistill(dir); const mask = (1 << xt.S) - 1
  let mx: Map<number, number> | null = null, mb: Map<number, number> | null = null
  const build = () => { mx = new Map(); mb = new Map(); const tA = x0 >> xt.S; readTiles(xt, tA, x1 >> xt.S).forEach((T, k) => { const tb = (tA + k) << xt.S
    for (let j = 0; j < T.d.length; j++) { const d = T.d[j], f = T.xf[j]; if ((f >> 13) & 1) mx!.set(d, tb + (f & mask)); else if (!mx!.has(d)) mx!.set(d, -1); mb!.set(d, T.bp[j]) } }) }
  return (r, fn) => {
    const pi = pidx(dist, r); if (pi == null || r.i1 - r.i0 + 1 > MAXTOK) return 0
    if (!mx) build(); const MX = mx!, MB = mb!
    const toks = dist.read(pi, r.i0, r.i1 + 1); const n = toks.length; const step = r.dir >= 0 ? 1 : -1; let k = r.dir >= 0 ? 0 : n - 1; let curX = -1; let pend: number[] = []
    for (; k >= 0 && k < n; k += step) { const d = toks[k]; const xx = MX.get(d) ?? -1; const bpd = MB.get(d) ?? 0
      if (xx >= 0) { if (xx >= x0 && xx <= x1) { if (pend.length) { for (const q of pend) fn(q, false, xx, -1, MB.get(q) ?? 0); pend = [] } curX = xx; fn(d, true, xx, r.i0 + k, bpd) } else { curX = -1; pend = [] } }
      else if (curX >= 0) fn(d, false, curX, -1, bpd); else pend.push(d) }
    return n }
}
// 12-18（axis-allele-cols）: 対立の列。横軸はノード 1 個に x を 1 つ与えるので、SNP の対立ノードも別の x になる。prep の trav_build（3g）が、
//   1 本のパスが 2 つとも通ることが無い・同じ長さ・同じ両脇の続く x を 1 つの列にまとめた番号 xcol を書く（.trav の arrays と .travx.arr）。
//   colSpans は窓の x ごとに、その列の x の範囲 [lo, hi] を返す（xcol が無い古い出力なら null＝x ごとの列のまま）
const XCOL_PAD = 8   // 1 列の x の数の上限（prep の trav_cols.MAXRUN）
let xcolWarned = false
function xcolSlice(t: Trav, a: number, n: number): Int32Array | null {
  if (t.tx) { const v = xcolAt(t.tx, a, n); if (v) return v; if (t.tx.arr?.hdr.xcol) return null }
  const T = t as any
  if (T.xcolAll === undefined) { const r = arrRow(t.db, 'xcol'); T.xcolAll = r ? new Int32Array(r.blob.buffer.slice(r.blob.byteOffset, r.blob.byteOffset + r.blob.byteLength)) : null
    if (!T.xcolAll && !xcolWarned) { xcolWarned = true; console.log('[trav] xcol が無い出力（12-18 より前）: 対立の列はまとめない') } }
  const all: Int32Array | null = T.xcolAll; if (!all) return null
  return all.subarray(Math.max(0, a), Math.min(all.length, a + n))
}
export function colSpans(t: Trav, x0: number, x1: number): { lo: Int32Array; hi: Int32Array; base: number } | null {
  const a = Math.max(0, x0 - XCOL_PAD), b = Math.min(t.R - 1, x1 + XCOL_PAD); const n = b - a + 1; if (n <= 0) return null
  const c = xcolSlice(t, a, n); if (!c || c.length !== n) return null
  const lo = new Int32Array(n), hi = new Int32Array(n); let any = false
  for (let i = 0; i < n; i++) lo[i] = i > 0 && c[i] === c[i - 1] ? lo[i - 1] : a + i
  for (let i = n - 1; i >= 0; i--) { hi[i] = i + 1 < n && c[i] === c[i + 1] ? hi[i + 1] : a + i; if (hi[i] !== lo[i]) any = true }
  return any ? { lo, hi, base: a } : null
}
export function travCols(t: Trav, x0: number, x1: number, ncol: number, minAnchors = 50, xp = false): any {
  const T00 = Date.now()
  x0 = Math.max(0, Math.floor(x0)); x1 = Math.min(t.R - 1, Math.floor(x1)); const W = x1 - x0 + 1; if (W <= 0) return { error: 'empty' }
  ncol = Math.max(1, Math.min(W, Math.floor(ncol) || 1))
  const src0 = windowSource(t, x0, x1, minAnchors); if ('error' in src0) return { error: src0.error }
  const src = src0; let rows = src.rows; let each: EachFn = src.each
  if (xp) { const xr = xpassInRange(t, x0, x1, effFloor(minAnchors, x0, x1)); const xe = xr.length ? xpassEach(t, x0, x1) : null
    if (xe) { rows = [...rows, ...xr]; const base = src.each; each = (r, fn) => (r as any).xp ? xe(r, fn) : base(r, fn) } }
  const ntok = colsScanTok(rows, x0, x1)
  if (ntok > COLS_SCAN_MAX) return { tooBig: true, ntok, max: COLS_SCAN_MAX, x0, x1 }
  const colOf = (x: number) => Math.min(ncol - 1, Math.floor((x - x0) * ncol / W))
  const nanch = new Uint16Array(ncol); for (let c = 0; c < ncol; c++) { const a = Math.ceil(c * W / ncol), b = Math.ceil((c + 1) * W / ncol); nanch[c] = Math.min(65535, Math.max(0, b - a)) }
  type RowOut = { id: number; pid: number; hid: number; dir: number; copy: number; rep?: boolean; xp?: number; tw0: number; tw1: number; pres: Uint8Array; cls: Uint8Array; ins: Uint16Array; bpc: Uint32Array; h1: Uint32Array; h2: Uint32Array; has: Uint8Array; frq: Uint8Array }
  const outs: RowOut[] = []
  const span = colSpans(t, x0, x1)   // 12-18: 対立の列（無ければ null）
  const T0 = Date.now(); const tRead = 0; let tMix = 0, nread = 0
  const leafSeen = new Set<number>(); let nleafW = 0
  for (const r of rows) {
    const pres = new Uint8Array(ncol), cls = new Uint8Array(ncol).fill(255), ins = new Uint16Array(ncol), h1 = new Uint32Array(ncol), h2 = new Uint32Array(ncol), has = new Uint8Array(ncol); const cnt = new Uint16Array(ncol); const insb = new Float64Array(ncol); const bpcf = new Float64Array(ncol)   // bpcf = この行のトークンの bp の合計（錨も錨でないノードも。各行の並びの幅）
    let tw0 = -1, tw1 = -1
    const tm0 = Date.now()
    nread += each(r, (d, isA, xa, ti, bpd) => {
      if (!leafSeen.has(d)) { leafSeen.add(d); nleafW++ }   // 窓の中で通過が通る異なるノード＝塩基の段が集める葉（段の自動切替に使う）
      const c = Math.min(ncol - 1, Math.floor((xa - x0) * ncol / W)); has[c] = 1
      h1[c] = Math.imul(h1[c] ^ d, 0x01000193) >>> 0; h2[c] = (Math.imul(h2[c], 0x9E3779B1) + d + 1) >>> 0
      bpcf[c] += bpd
      if (isA) { cnt[c]++; if (tw0 < 0 || ti < tw0) tw0 = ti; if (ti > tw1) tw1 = ti } else insb[c] += bpd
      // 12-18: 対立の列にまとめた錨は、列の他の x（その行が通らない対立）の区画も同じノードで埋める（以前は 1 列おきに抜けた。v2 CTRB の SNP）
      if (isA && span) { const i = xa - span.base; const lo = span.lo[i], hi = span.hi[i]
        if (lo !== hi) for (let y = Math.max(x0, lo); y <= Math.min(x1, hi); y++) { if (y === xa) continue; const c2 = Math.min(ncol - 1, Math.floor((y - x0) * ncol / W)); cnt[c2]++
          if (c2 !== c) { has[c2] = 1; h1[c2] = Math.imul(h1[c2] ^ d, 0x01000193) >>> 0; h2[c2] = (Math.imul(h2[c2], 0x9E3779B1) + d + 1) >>> 0 } } }
    })
    tMix += Date.now() - tm0
    const bpc = new Uint32Array(ncol); for (let c = 0; c < ncol; c++) { pres[c] = nanch[c] ? Math.min(255, Math.round(255 * cnt[c] / nanch[c])) : 0; ins[c] = Math.min(65535, Math.round(insb[c])); bpc[c] = Math.min(0xffffffff, Math.round(bpcf[c])) }
    outs.push({ id: r.id, pid: r.pid, hid: r.hid, dir: r.dir, copy: r.copy, rep: (r as any).rep, xp: (r as any).xp, tw0, tw1, pres, cls, ins, bpc, h1, h2, has, frq: new Uint8Array(ncol) })
  }
  // 列ごとにトークン列（ハッシュ）の種類を数え、多い順に番号を振る
  const ncls = new Uint8Array(ncol), nrow = new Uint16Array(ncol), major = new Uint16Array(ncol)
  for (let c = 0; c < ncol; c++) {
    const m = new Map<string, number>(); for (const o of outs) if (o.has[c]) { const key = o.h1[c] + ':' + o.h2[c]; m.set(key, (m.get(key) || 0) + 1) }
    const ranked = [...m.entries()].sort((a, b) => b[1] - a[1]); const idx = new Map(ranked.map((e, i) => [e[0], i]))
    const tot = ranked.reduce((a, e) => a + e[1], 0)
    for (const o of outs) if (o.has[c]) { const key = o.h1[c] + ':' + o.h2[c]; o.cls[c] = Math.min(254, idx.get(key)!); o.frq[c] = Math.min(255, Math.round(255 * (m.get(key) || 0) / Math.max(1, tot))) }   // frq = この行のアレルを持つ行の割合（粗い段の塗り）
    ncls[c] = Math.min(255, ranked.length); nrow[c] = m.size ? ranked.reduce((a, e) => a + e[1], 0) : 0; major[c] = ranked.length ? ranked[0][1] : 0
  }
  const ms = Date.now() - T0; if (ms > 2000) console.log(`[trav/cols] ${rows.length} rows, read ${nread} tok (${tRead} ms), mix ${tMix} ms, total ${ms} ms`)
  return { x0, x1, ncol, ntok, nread, nleaf: nleafW, xcol: !!span, ms, msPre: T0 - T00, msRead: tRead, nrows: rows.length, cols: { nanch: b64(nanch), ncls: b64(ncls), nrow: b64(nrow), major: b64(major) },
    rows: outs.map(o => ({ id: o.id, pid: o.pid, hid: o.hid, dir: o.dir, copy: o.copy, rep: o.rep, xp: o.xp, tw0: o.tw0, tw1: o.tw1, pres: b64(o.pres), cls: b64(o.cls), ins: b64(o.ins), bpc: b64(o.bpc), frq: b64(o.frq) })) }
}

// ---- 遺伝子レーン: 表示範囲に掛かる通過ごとに、その株の遺伝子（<db>.genes の gene × gene_tok）を座標 x に写す ----
// 遺伝子の x は両端のトークン（各 256 個まで）の中の錨の x の最小・最大。錨が無い遺伝子（島の中など）は通過の中の位置から補間
export function genesPathOf(t: Trav): string | null { const base = path.join(getDbDir(), path.basename(t.dbFile)); const cands = [base + '.genes']; try { cands.push(fs.realpathSync(base) + '.genes') } catch { /* ignore */ } return cands.find(c => { try { return fs.existsSync(c) } catch { return false } }) || null }
function genesDbOf(t: Trav): Database.Database | null {
  if (t.genesDb !== undefined) return t.genesDb
  const base = path.join(getDbDir(), path.basename(t.dbFile)); const cands = [base + '.genes']
  try { cands.push(fs.realpathSync(base) + '.genes') } catch { /* ignore */ }
  const f = cands.find(c => { try { return fs.existsSync(c) } catch { return false } })
  t.genesDb = f ? openSidecar(f) : null
  return t.genesDb
}
const GENES_MAX = Number(process.env.AMIPA_TRAV_GENES_MAX) || 30_000
// 11-28（ui-fix）: 遺伝子の子（エキソン・CDS・UTR）を返す通過の本数の上限。400 だと v2（464 株）の BRCA1 などで子が返らず、行の遺伝子が細い線だけになった
const GENE_CHILD_ROWS = Number(process.env.AMIPA_TRAV_GENE_CHILD_ROWS) || 2000
export function travGenes(t: Trav, x0: number, x1: number, minAnchors = 50, withNodes = false, gset = 'annot'): any {
  { const gx = t.tx && t.xt ? openGeneX(t.file, genesPathOf(t)) : null; if (gx) return travGenesX(t, gx, x0, x1, minAnchors, withNodes, gset) }
  const gdb = genesDbOf(t); if (!gdb) return { error: 'この DB には .genes サイドカーが無い', genes: [] }
  if (!ensureCols(t)) return { error: 'distill か x_of_dense が無い', genes: [] }
  const X = t.xOfDense!, K = t.kindOfDense!, dist = t.dist!
  x0 = Math.max(0, Math.floor(x0)); x1 = Math.min(t.R - 1, Math.floor(x1))
  const rows = t.db.prepare('SELECT * FROM trav WHERE x0 <= ? AND x1 >= ? AND nanch >= ? ORDER BY hid, pid, i0').all(x1, x0, effFloor(minAnchors, x0, x1)) as TravRow[]
  const gcols = new Set((gdb.prepare('PRAGMA table_info(gene)').all() as { name: string }[]).map(c => c.name)); const hasProj = gcols.has('proj')   // 参照の注釈を写した遺伝子（genes_project.py）: proj＝元の gid、frac＝一致率
  // 11-18: orth ＝ ハプロタイプ別の注釈（HPRC の CAT など）の遺伝子が対応する参照の遺伝子の gid（genes_build.py）。写しでなく株自身の注釈だが、株の間で束ねるときは proj と同じに使う
  const SELG = `SELECT g.gid, g.pid, g.start, g.end, g.strand, g.type, g.name, g.locus, g.product, g.pseudo, k.s0, k.e0${hasProj ? ', g.proj, g.frac' : ''}${gcols.has('orth') ? ', g.orth' : ''}${gcols.has('gset') ? ', g.gset' : ''} FROM gene g JOIN gene_tok k ON k.gid = g.gid`
  // 11-20: 遺伝子の組（genex の無い経路）。gset 2 ＝ 注釈のある株への写し（Projection の組だけ）。それ以外は gsOf の既定（写し 3・注釈 orth あり 1・他 3）
  const GS = gsetMask(gset); const gsRow = (g: any) => g.gset === 2 ? 2 : gsOf({ proj: g.proj, orth: g.orth })
  const fst = FeatStore.isV6(gdb) ? new FeatStore(gdb) : null
  const idmapG = withNodes ? idOf(t) : null
  const out: any[] = []; let n = 0; const T0 = Date.now()
  // まず件数だけ数え、多すぎる範囲（全景など）はトークンを読まずに断る
  // 11-26（v2-bugs）: 数えるのも読むのも行を流して 256 行ごとに検査点（count(*)・.all() の中では止められず、.genex の無いヒト v2 では 1 本の通過に
  //   75 秒を超えることがあり、上限と取り消しが効かなかった。パスの遺伝子を全部たどり gene_tok を 1 行ずつ引くため）
  //   トークンの区間で引く索引が無いので、どちらも「パスの遺伝子を全部たどる」。当たりが少ないと 1 行返るまでの 1 歩でパスを全部なめてしまうため、
  //   パスの遺伝子を (start, gid) の順に 512 行ずつ区切って読み（idx_gene_pid の順。並べ替え無し）、区間の判定は JS で
  const PAGE = 512
  const qB = gdb.prepare(`${SELG} WHERE g.pid = ? AND g.start > ? ORDER BY g.start, g.gid LIMIT ${PAGE}`), qA = gdb.prepare(`${SELG} WHERE g.pid = ? AND g.start = ? AND g.gid > ? ORDER BY g.gid LIMIT ${PAGE}`)
  const eachGene = (pid: number, fn: (g: any) => boolean | void): void => {   // fn が true を返したら止める
    let ls = -Number.MAX_SAFE_INTEGER, lg = -1
    for (;;) { checkCancel()
      const tie = lg >= 0 ? qA.all(pid, ls, lg) as any[] : []
      const page = tie.length >= PAGE ? tie : tie.concat(qB.all(pid, ls) as any[])
      if (!page.length) return
      for (const g of page) { if (fn(g)) return }
      const z = page[page.length - 1]; ls = z.start; lg = z.gid
      if (tie.length < PAGE && page.length - tie.length < PAGE) return   // 最後の頁
    } }
  const countUpTo = (pid: number, a: number, b: number, cap: number): number => { let n = 0; eachGene(pid, g => { if (g.e0 > a && g.s0 < b) n++; return n >= cap }); return n }
  const allOf = (pid: number, a: number, b: number): any[] => { const out: any[] = []; eachGene(pid, g => { if (g.e0 > a && g.s0 < b) out.push(g) }); return out }
  const winOf = (r: TravRow): [number, number] => { const Lt = r.i1 - r.i0 + 1; const span = Math.max(1, r.x1 - r.x0); const wx0 = Math.max(x0, r.x0), wx1 = Math.min(x1, r.x1)
    const fa = r.dir >= 0 ? (wx0 - r.x0) / span : (r.x1 - wx1) / span, fb = r.dir >= 0 ? (wx1 - r.x0) / span : (r.x1 - wx0) / span
    const pad = Math.max(2000, 0.2 * (fb - fa) * Lt + 0.02 * Lt); return [Math.max(r.i0, Math.floor(r.i0 + fa * Lt - pad)), Math.min(r.i1 + 1, Math.ceil(r.i0 + fb * Lt + pad))] }
  let est = 0; for (const r of rows) { checkCancel(); const [ta, tb] = winOf(r); est += countUpTo(r.pid, ta, tb, GENES_MAX - est + 1); if (est > GENES_MAX) return { tooMany: true, n: est, max: GENES_MAX, genes: [] } }
  // トークン [a, b) の中の錨: x の最小・最大と錨の dense id（オルソログ群＝ノード共有の材料）
  const anchorsIn = (rd: (a: number, b: number) => ArrayLike<number>, a: number, b: number, acc: number[]): [number, number] => {
    const toks = rd(a, b); let lo = 1e18, hi = -1
    for (let k = 0; k < toks.length; k++) { const d = toks[k]; const kd = K[d]; if ((kd === 1 || kd === 2) && X[d] >= 0) { const x = X[d]; if (x < lo) lo = x; if (x > hi) hi = x; acc.push(d) } }
    return hi < 0 ? [-1, -1] : [lo, hi]
  }
  const geneAnch: number[][] = []   // 遺伝子ごとの錨（両端 1,500 トークンまで）
  for (const r of rows) {
    checkCancel()   // 11-26: 通過ごとに取り消し・時間の上限を見る（.genex の無い経路。ヒト v2 で 1 本 0.2 秒、取り消しても 15 秒以上止まらなかった）
    const pi = (dist.names[r.pid] === t.paths[r.pid].path) ? r.pid : dist.pidx.get(t.paths[r.pid].path); if (pi == null) continue
    // 窓に当たるトークン区間の見積もり（x が錨の番号に比例）。余白を広めに取り、遺伝子ごとの x で絞る
    const Lt = r.i1 - r.i0 + 1; const span = Math.max(1, r.x1 - r.x0); const [ta, tb] = winOf(r)
    const gs = allOf(r.pid, ta, tb)
    // 11-04: この通過の遺伝子が掛かるトークンを 1 回で読み、遺伝子ごとの読み（錨・子の位置・ノード名で 3 回）はその切り出しにする（cold の Lustre ではランダム読みの回数が時間）
    let cLo = Infinity, cHi = -1; for (const g of gs) { if (g.s0 < cLo) cLo = g.s0; if (g.e0 > cHi) cHi = g.e0 }
    const cache = gs.length > 1 && cHi > cLo && cHi - cLo <= 3_000_000 ? { lo: cLo, toks: dist.read(pi, cLo, cHi) } : null
    const rd = (a: number, b: number): ArrayLike<number> => (cache && a >= cache.lo && b <= cache.lo + cache.toks.length ? cache.toks.subarray(a - cache.lo, b - cache.lo) : dist.read(pi, a, b))
    // 子（エキソン・CDS・UTR）もこの通過の遺伝子の分をまとめて引く（以前は遺伝子ごとに 1 回）
    const chMap = new Map<number, any[]>()
    if (rows.length <= GENE_CHILD_ROWS && gs.length && fst) {   // genes-v3 format 6: 子は fcol の塊から（gid ごと。並びは (gid, s0, fid)）
      const KT = new Set(['CDS', 'cds', 'exon', 'five_prime_UTR', 'three_prime_UTR', 'UTR'])
      const rs = fst.rowsForGids(gs.map(g => g.gid)).filter(c => c.has && c.type != null && KT.has(c.type)).sort((a, b) => a.gid! - b.gid! || a.s0 - b.s0 || a.fid - b.fid)
      for (const c of rs) { const a = chMap.get(c.gid!); if (a) a.push(c); else chMap.set(c.gid!, [c]) }
    } else if (rows.length <= GENE_CHILD_ROWS && gs.length) { const ids = gs.map(g => g.gid); for (let i = 0; i < ids.length; i += 900) { const part = ids.slice(i, i + 900)
      for (const c of gdb.prepare(`SELECT f.gid, f.type, f.phase, f.strand, f.parent, f.start, f.end, t.s0, t.e0, t.so, t.eo FROM feature f JOIN feature_tok t ON t.fid = f.fid WHERE f.gid IN (${part.map(() => '?').join(',')}) AND f.type IN ('CDS','cds','exon','five_prime_UTR','three_prime_UTR','UTR') ORDER BY f.gid, t.s0`).all(...part) as any[]) { const a = chMap.get(c.gid); if (a) a.push(c); else chMap.set(c.gid, [c]) } } }
    for (const g of gs) {
      if (++n > GENES_MAX) return { tooMany: true, n, max: GENES_MAX, genes: [] }
      const s0 = Math.max(r.i0, g.s0), e0 = Math.min(r.i1 + 1, g.e0); if (e0 <= s0) continue
      const acc: number[] = []; const A = anchorsIn(rd, s0, Math.min(e0, s0 + 1500), acc); const B = e0 > s0 + 1500 ? anchorsIn(rd, Math.max(s0 + 1500, e0 - 1500), e0, acc) : [-1, -1]   // 11-20: 1,500〜3,000 トークンの遺伝子は後ろの端を見ていなかった（GRCh38 の APP が通過の切れ目で短く描かれた）
      let gx0 = Math.min(A[0] < 0 ? 1e18 : A[0], B[0] < 0 ? 1e18 : B[0]), gx1 = Math.max(A[1], B[1])
      if (gx1 < 0) {   // 錨が無い: 通過の中の位置から補間
        const f0 = (s0 - r.i0) / Lt, f1 = (e0 - r.i0) / Lt; const [u0, u1] = r.dir >= 0 ? [f0, f1] : [1 - f1, 1 - f0]; gx0 = Math.round(r.x0 + u0 * span); gx1 = Math.round(r.x0 + u1 * span)
      }
      if (gx1 < x0 || gx0 > x1) continue
      // 子（エキソン・CDS・UTR）: 遺伝子のトークン範囲の中の位置を座標に比例で写す（転写産物が複数なら種類ごとに併合）。遺伝子が多い範囲（5,000 超）では省く
      let ch: [string, number, number][] | undefined; let nodesOut: any; let vx: number[][] | undefined
      if (rows.length <= GENE_CHILD_ROWS && n <= 20000) {
        const L = Math.max(1, g.e0 - g.s0); const span2 = gx1 - gx0; const rev = r.dir < 0
        // 子の位置は、遺伝子のトークンを読んで各トークンの錨の座標（錨でなければ直前の錨、前に無ければ次の錨）で引く（10-27: トークン数の比例だと、
        // 株固有の挿入・欠失のある遺伝子でエキソンが別の座標に描かれ、欠失した株の空白の中にエキソンが出た。FAM227A の 5.6 kb の挿入）
        const propX = (tok: number) => { const f = Math.max(0, Math.min(1, (tok - g.s0) / L)); return rev ? gx1 - f * span2 : gx0 + f * span2 }
        let xAt: Float64Array | null = null
        if (L <= 200000) { const tk = rd(g.s0, g.e0); xAt = new Float64Array(tk.length).fill(-1); let last = -1
          for (let k = 0; k < tk.length; k++) { const d = tk[k]; const kd = K[d]; if ((kd === 1 || kd === 2) && X[d] >= 0) last = X[d]; xAt[k] = last }
          let nxt = -1; for (let k = tk.length - 1; k >= 0; k--) { if (xAt[k] >= 0 && (k === 0 || xAt[k] !== xAt[k - 1] || nxt < 0)) { /* keep */ } if (xAt[k] < 0) xAt[k] = nxt; else nxt = xAt[k] } }
        const toX = (tok: number) => { if (xAt) { const k = Math.max(0, Math.min(xAt.length - 1, tok - g.s0)); if (xAt[k] >= 0) return xAt[k] } return propX(tok) }
        const per = new Map<string, [number, number][]>()
        const chs = (chMap.get(g.gid) ?? []) as { type: string; phase: string; strand: string; parent: number | null; start: number; end: number; s0: number; e0: number; so: number; eo: number }[]
        for (const c of chs) { const cs0 = Math.max(s0, c.s0), ce0 = Math.min(e0, c.e0); if (ce0 <= cs0) continue;   /* 12-18: 子はこの通過のトークンの範囲で切る（同じコンティグの別の通過にある子が、窓の外の仮の座標で片の端までの太い箱になっていた。CTRB1/2） */ const kind = /cds/i.test(c.type) ? 'cds' : /utr/i.test(c.type) ? 'utr' : 'exon'; const a = toX(cs0), b = toX(ce0); const lo = Math.round(Math.min(a, b)), hi = Math.round(Math.max(a, b)); if (!per.has(kind)) per.set(kind, []); per.get(kind)!.push([lo, hi]) }
        // 塩基の段用: 遺伝子（と CDS の片）のトークンのノード名。窓に当たる分だけ（通過のトークン区間の中）、1 遺伝子 6,000 個まで
        if (withNodes && idmapG && out.length < 5000) {
          const ta = Math.max(s0, g.s0), tb = Math.min(e0, g.e0); const toks = rd(ta, Math.min(tb, ta + 6000)); const names: string[] = []; for (let k = 0; k < toks.length; k++) names.push('n' + idmapG(toks[k]))
          // CDS の片は転写産物 1 本（親 parent ごとに合計 bp が最大のもの）に絞る。GENCODE は転写産物が複数あり、混ぜると読み枠が壊れて全行が変異・終止になる（APOBEC3B は 4 転写産物 28 片）
          const byParent = new Map<string, { len: number; parts: typeof chs }>(); for (const c of chs) { if (!/cds/i.test(c.type)) continue; const k = c.parent == null ? '' : String(c.parent); const e = byParent.get(k) || { len: 0, parts: [] }; e.len += Math.max(0, c.end - c.start + 1); e.parts.push(c); byParent.set(k, e) }
          let bestP: typeof chs = []; let bestLen = -1; for (const e of byParent.values()) if (e.len > bestLen) { bestLen = e.len; bestP = e.parts }
          const cds = bestP.map(c => ({ s0: Math.max(ta, c.s0), e0: Math.min(ta + toks.length, c.e0), phase: Number(c.phase) || 0, strand: c.strand, so: c.so, eo: c.eo, gs0: c.s0 })).filter(c => c.e0 > c.s0).map(c => ({ names: names.slice(c.s0 - ta, c.e0 - ta), phase: c.phase, strand: c.strand, so: c.so, eo: c.eo, first: c.gs0 === g.s0 }))
          const exon = chs.filter(c => !/cds/i.test(c.type) && !/utr/i.test(c.type)).map(c => names.slice(Math.max(ta, c.s0) - ta, Math.min(ta + toks.length, c.e0) - ta))
          nodesOut = { names, cds, exon, t0: ta, t1: Math.min(tb, ta + 6000) }
        }
        // 11-20: 配列の違いの事象 → 座標（トークン → x。子と同じ toX）。[種類, x, 参照のアミノ酸位置, ref, alt, 印]
        const ev = decodeVev(g.vev); if (ev) { vx = []; for (let i = 0; i + 5 < ev.length && vx.length < VEV_MAX; i += 6) { const tk = ev[i + 4]; if (tk < g.s0 - 2 || tk > g.e0 + 2) continue; vx.push([ev[i], Math.round(toX(tk)), ev[i + 1], ev[i + 2], ev[i + 3], ev[i + 5]]) } }
        if (per.size) { ch = []; for (const [kind, iv] of per) { iv.sort((u, v) => u[0] - v[0]); let cur: [number, number] | null = null; for (const [lo, hi] of iv) { if (cur && lo <= cur[1] + 1) cur[1] = Math.max(cur[1], hi); else { if (cur) ch.push([kind, cur[0], cur[1]]); cur = [lo, hi] } } if (cur) ch.push([kind, cur[0], cur[1]]) } }
      }
      out.push({ proj: g.proj ?? null, orth: g.orth ?? null, frac: g.frac ?? 1, gid: g.gid, pid: g.pid, hid: r.hid, tr: r.id, x0: gx0, x1: gx1, s0: g.s0, e0: g.e0, start: g.start, end: g.end, strand: g.strand, fwd: ((g.strand === '-' ? -1 : 1) * (r.dir >= 0 ? 1 : -1)) > 0, type: g.type, name: g.name, locus: g.locus, product: g.product, pseudo: !!g.pseudo, anchored: A[1] >= 0 || B[1] >= 0, og: -1, ch, nodes: nodesOut, gs: gsRow(g) })
      geneAnch.push(acc)
    }
  }
  const T1 = Date.now()
  { const keep = out.map((g, i) => GS.keep(g) ? i : -1).filter(i => i >= 0); const pi = keep.filter(i => GS.primary(out[i]))
    if (keep.length !== out.length || pi.length !== keep.length) { const res = genesGroups(pi.map(i => out[i]), pi.map(i => geneAnch[i]), rows, hasProj, x0, x1, T0, T1); return { ...res, n: keep.length, genes: keep.map(i => out[i]) } } }
  return genesGroups(out, geneAnch, rows, hasProj, x0, x1, T0, T1)
}

// 11-12: 索引 <db>.genex とタイル <db>.xtiles から（.genes・distill・全ゲノムの配列を読まない）。遺伝子の座標は前計算（gene_x: 両端 1,500 トークンの錨）、
//   オルソログ群の材料（遺伝子の錨）・子の座標・ノード名は窓のタイルのトークンから。窓の外のトークンは無いので、子の座標はそこだけ比例で補う
const LOF_ST = ['ok', 'fs', 'trunc', 'nostart', 'nocds', 'partial', 'refdiff']   // genex_build.py と同じ並び（11-17 に partial・refdiff を後ろへ足した）
// 11-20: 遺伝子の組（genex の gs のビット。1 = Annotation の組、2 = Projection の組）。gs の無い古い genex は 写し 3・注釈 orth あり 1・それ以外 3
export const gsOf = (g: any): number => g.gs != null ? g.gs : (g.proj != null || g.orth == null ? 3 : 1)
export function gsetMask(gset: string): { keep: (g: any) => boolean; primary: (g: any) => boolean } {
  if (gset === 'proj') return { keep: g => (gsOf(g) & 2) !== 0, primary: g => (gsOf(g) & 2) !== 0 }
  if (gset === 'both') return { keep: g => true, primary: g => (gsOf(g) & 1) !== 0 }
  if (gset === 'gff') return { keep: g => (gsOf(g) & 1) !== 0 && g.proj == null, primary: g => true }
  return { keep: g => (gsOf(g) & 1) !== 0, primary: g => true }
}
// 11-20: 配列の違いの効果（genevar_build.py → genex の va・vb・vcnt・vcat・vev）。種類の並びは genevar_build.py の EV と同じ
const VEV_TY = ['syn', 'mis', 'stop_gained', 'stop_lost', 'start_lost', 'ins', 'del', 'fs']
const VA_ST = ['', 'ok', 'lof', 'partial', 'refdiff', 'unaligned', 'nosrc']   // 11-21: nosrc＝注釈の転写産物の写した元が参照に無い（判定しない。事象はホバーだけ）
const VB_ST = ['', 'ok', 'exondiff', 'trunc', 'nostart', 'nostop', 'nomult3', '', 'partial']
const VCUT = ['', 'end', 'gap', 'del', 'unanch']   // 12-21: 写しの CDS が一部しか無い理由（コンティグの端・アセンブリのギャップ・コンティグは続くのに欠ける・端が決まらない）
const VEV_MAX = 400   // 1 遺伝子で返す事象の上限（多いものは位置の順に先頭から）
function decodeVev(blob: Buffer | null): Int32Array | null { if (!blob) return null; const u = zlib.inflateSync(blob); return new Int32Array(u.buffer.slice(u.byteOffset, u.byteOffset + u.byteLength)) }
function travGenesX(t: Trav, G: ReturnType<typeof openGeneX> & object, x0: number, x1: number, minAnchors: number, withNodes: boolean, gset = 'annot'): any {
  x0 = Math.max(0, Math.floor(x0)); x1 = Math.min(t.R - 1, Math.floor(x1))
  const est = genexCount(G, x0, x1, GENES_MAX); if (est > GENES_MAX) return { tooMany: true, n: est, max: GENES_MAX, genes: [] }   // 通過を読む前に断る
  const src = windowSource(t, x0, x1, minAnchors); if ('error' in src) return { error: src.error, genes: [] }
  const rows = src.rows; const T0 = Date.now(); const GS = gsetMask(gset)
  const byPid = new Map<number, any[]>(); for (const g of genexRows(G, x0, x1)) { if (!GS.keep(g)) continue; const a = byPid.get(g.pid); if (a) a.push(g); else byPid.set(g.pid, [g]) }
  for (const a of byPid.values()) a.sort((p, q) => p.s0 - q.s0)
  const idf = idOf(t); const xt = t.xt!; const tA = x0 >> xt.S; let tiles: ReturnType<typeof readTiles> | null = null
  const out: any[] = []; const geneAnch: number[][] = []; let n = 0
  for (const r of rows) {
    const gs = byPid.get(r.pid); if (!gs) continue
    let T: RowToks | null = null
    const tok = () => { if (!T) { if (!tiles) tiles = readTiles(xt, tA, x1 >> xt.S); T = rowTokens(xt, tiles, tA, r.id) } return T }
    const lb = (v: number) => { const A = tok(); let lo = 0, hi = A.n; while (lo < hi) { const m = (lo + hi) >> 1; if (A.ti[m] < v) lo = m + 1; else hi = m } return lo }
    for (const g of gs) {
      const s0 = Math.max(r.i0, g.s0), e0 = Math.min(r.i1 + 1, g.e0); if (e0 <= s0) continue
      if (++n > GENES_MAX) return { tooMany: true, n, max: GENES_MAX, genes: [] }
      // 遺伝子の錨（オルソログ群の材料）: 両端 1,500 トークンのうち窓のタイルにあるもの
      const A = tok(); const acc: number[] = []; let lo = Infinity, hi = -1
      const take = (a: number, b: number) => { for (let k = lb(a); k < A.n && A.ti[k] < b; k++) if (A.anchor[k]) { acc.push(A.d[k]); if (A.x[k] < lo) lo = A.x[k]; if (A.x[k] > hi) hi = A.x[k] } }
      take(s0, Math.min(e0, s0 + 1500)); if (e0 > s0 + 1500) take(Math.max(s0 + 1500, e0 - 1500), e0)   // 11-20: 同上
      // 座標: 遺伝子が通過に収まれば前計算（gene_x）。通過の端で切れる遺伝子（逆位の境界など）は、従来どおり切った範囲の両端の錨から（窓のタイルにあれば）、無ければ通過の座標の範囲に切る
      let gx0 = g.x0, gx1 = g.x1
      if (g.s0 < r.i0 || g.e0 > r.i1 + 1) { if (hi >= 0) { gx0 = lo; gx1 = hi } else { gx0 = Math.max(g.x0, r.x0); gx1 = Math.min(g.x1, r.x1); if (gx1 < gx0) { gx0 = r.x0; gx1 = r.x1 } } }
      if (gx1 < x0 || gx0 > x1) continue
      let ch: [string, number, number][] | undefined; let nodesOut: any; let vx: any[][] | undefined
      if (rows.length <= GENE_CHILD_ROWS && n <= 20000) {
        const L = Math.max(1, g.e0 - g.s0); const span2 = gx1 - gx0; const rev = r.dir < 0
        const propX = (tk: number) => { const f = Math.max(0, Math.min(1, (tk - g.s0) / L)); return rev ? gx1 - f * span2 : gx0 + f * span2 }
        // 遺伝子のトークンの座標（錨はその座標、錨でなければ直前の錨、前に無ければ次の錨）。窓のタイルにあるトークンだけ
        const k0 = lb(g.s0), k1 = lb(g.e0); const xs = new Float64Array(Math.max(0, k1 - k0)).fill(-1); let last = -1
        for (let k = k0; k < k1; k++) { if (A.anchor[k]) last = A.x[k]; xs[k - k0] = last }
        let nxt = -1; for (let k = xs.length - 1; k >= 0; k--) { if (xs[k] < 0) xs[k] = nxt; else nxt = xs[k] }
        // 窓のタイルに無いトークン: 遺伝子の中で窓の前・後ろなら窓の外の座標（読んだタイルの外）、途中の抜けは比例で
        const xOut0 = (tA << xt.S) - 1, xOut1 = ((x1 >> xt.S) + 1) << xt.S
        const toX = (tk0: number) => { const tk = Math.max(g.s0, Math.min(g.e0 - 1, tk0)); if (xs.length) { let lo2 = k0, hi2 = k1; while (lo2 < hi2) { const m = (lo2 + hi2) >> 1; if (A.ti[m] < tk) lo2 = m + 1; else hi2 = m } const k = Math.min(k1 - 1, lo2) - k0; if (k >= 0 && A.ti[k + k0] === tk && xs[k] >= 0) return xs[k]
            if (tk < A.ti[k0]) return rev ? xOut1 : xOut0; if (tk > A.ti[k1 - 1]) return rev ? xOut0 : xOut1 } return propX(tk) }
        const chs = genexChildren(g.ch)
        const per = new Map<string, [number, number][]>()
        for (const c of chs) { const cs0 = Math.max(s0, c.s0), ce0 = Math.min(e0, c.e0); if (ce0 <= cs0) continue;   /* 12-18: 子はこの通過のトークンの範囲で切る（同じコンティグの別の通過にある子が、窓の外の仮の座標で片の端までの太い箱になっていた。CTRB1/2） */ const kind = /cds/i.test(c.type) ? 'cds' : /utr/i.test(c.type) ? 'utr' : 'exon'; const a = toX(cs0), b = toX(ce0); const lo = Math.round(Math.min(a, b)), hi = Math.round(Math.max(a, b)); if (!per.has(kind)) per.set(kind, []); per.get(kind)!.push([lo, hi]) }
        if (withNodes && out.length < 5000) {
          const ta = Math.max(s0, g.s0), tb = Math.min(e0, g.e0), tc = Math.min(tb, ta + 6000); const names: string[] = new Array(tc - ta).fill('')
          for (let k = lb(ta); k < A.n && A.ti[k] < tc; k++) names[A.ti[k] - ta] = 'n' + idf(A.d[k])
          const byParent = new Map<string, { len: number; parts: typeof chs }>(); for (const c of chs) { if (!/cds/i.test(c.type)) continue; const k = c.parent == null ? '' : String(c.parent); const e = byParent.get(k) || { len: 0, parts: [] }; e.len += Math.max(0, c.end - c.start + 1); e.parts.push(c); byParent.set(k, e) }
          let bestP: typeof chs = []; let bestLen = -1; for (const e of byParent.values()) if (e.len > bestLen) { bestLen = e.len; bestP = e.parts }
          const cds = bestP.map(c => ({ s0: Math.max(ta, c.s0), e0: Math.min(tc, c.e0), phase: Number(c.phase) || 0, strand: c.strand, so: c.so, eo: c.eo, gs0: c.s0 })).filter(c => c.e0 > c.s0).map(c => ({ names: names.slice(c.s0 - ta, c.e0 - ta), phase: c.phase, strand: c.strand, so: c.so, eo: c.eo, first: c.gs0 === g.s0 }))
          const exon = chs.filter(c => !/cds/i.test(c.type) && !/utr/i.test(c.type)).map(c => names.slice(Math.max(ta, c.s0) - ta, Math.min(tc, c.e0) - ta))
          nodesOut = { names, cds, exon, t0: ta, t1: tc }
        }
        // 11-20: 配列の違いの事象 → 座標（トークン → x。子と同じ toX）。[種類, x, 参照のアミノ酸位置, ref, alt, 印]
        // 11-28: nodes=1 のときは 7 番目に原因のノード名（そのトークンのノード。names の範囲＝t0..t1 の外なら null）。塩基の段で事象の列に印を描き、寄せるため
        // 12-15（lof-cause-fix）: 開始喪失の原因を遺伝子の外（上流の欠失の継ぎ目・パスの端）に置いた事象（印 2・4・8、genevar_build.py の stl_fix）は、
        //   遺伝子の範囲の外のトークンを持つ。窓のタイルにある行のトークンのうち、そのトークン（行に入っていなければ遺伝子の側へ最も近いもの）の座標とノード名で返す
        const outTok = (tk: number): { x: number; name: string } | null => {
          let k = lb(tk); if (tk >= g.e0) { if (k >= A.n || A.ti[k] !== tk) k-- } if (k < 0 || k >= A.n) return null
          if (Math.abs(A.ti[k] - tk) > 64) return null
          let x = -1; for (let j = k; j >= 0 && j > k - 4096 && x < 0; j--) if (A.anchor[j]) x = A.x[j]
          for (let j = k + 1; j < A.n && j < k + 4096 && x < 0; j++) if (A.anchor[j]) x = A.x[j]
          return x < 0 ? null : { x, name: 'n' + idf(A.d[k]) } }
        const ev = decodeVev(g.vev); if (ev) { vx = []; for (let i = 0; i + 5 < ev.length && vx.length < VEV_MAX; i += 6) { const tk = ev[i + 4]
            const ot = (tk < g.s0 - 2 || tk > g.e0 + 2) ? ((ev[i + 5] & 14) ? outTok(tk) : null) : null; if ((tk < g.s0 - 2 || tk > g.e0 + 2) && !ot) continue
            const e6: any[] = [ev[i], Math.round(ot ? ot.x : toX(tk)), ev[i + 1], ev[i + 2], ev[i + 3], ev[i + 5]]
            if (nodesOut) e6.push(ot ? ot.name : tk >= nodesOut.t0 && tk < nodesOut.t1 ? (nodesOut.names[tk - nodesOut.t0] || null) : null)
            vx.push(e6) } }
        if (per.size) { ch = []; for (const [kind, iv] of per) { iv.sort((u, v) => u[0] - v[0]); let cur: [number, number] | null = null; for (const [lo, hi] of iv) { if (cur && lo <= cur[1] + 1) cur[1] = Math.max(cur[1], hi); else { if (cur) ch.push([kind, cur[0], cur[1]]); cur = [lo, hi] } } if (cur) ch.push([kind, cur[0], cur[1]]) } }
      }
      // 機能喪失の目安（前計算、genelof_build.py）。/genelof と同じ形 { st, aa, ref, src }
      const lof = g.lof_st != null ? { st: LOF_ST[g.lof_st] ?? 'ok', aa: g.lof_aa ?? undefined, ref: g.lof_ref ?? null, src: g.proj ?? g.orth ?? null } : undefined
      // 11-20: A（参照の転写産物に対する配列の違い）と B（株自身の注釈の妥当性）。11-21: A・事象は行ごとに自分の CDS のもの（注釈の遺伝子は注釈自身の CDS。genevar_build.py）
      const vpart = ((g.va ?? 0) & 15) === 3   // 12-21: 判定しない行の上位 4 ビットは機能喪失の種類でなく、切れた理由（genevar の CUT_*）
      const vfx = (g.va != null || g.vb != null) ? { a: VA_ST[(g.va ?? 0) & 15] || '', aty: !vpart && g.va != null && g.va >> 4 ? VEV_TY[g.va >> 4] : null, cut: vpart ? VCUT[(g.va ?? 0) >> 4] || null : null, aaa: g.va_aa ?? 0, b: VB_ST[g.vb ?? 0] || '', baa: g.vb_aa ?? 0, ref: g.v_ref ?? 0,
        cnt: g.vcnt ? String(g.vcnt).split(',').map(Number) : null, cat: g.vcat || null, pair: g.pair ?? null, ev: vx } : undefined
      out.push({ proj: g.proj ?? null, orth: g.orth ?? null, frac: g.frac ?? 1, gid: g.gid, pid: g.pid, hid: r.hid, tr: r.id, x0: gx0, x1: gx1, s0: g.s0, e0: g.e0, start: g.start, end: g.end, strand: g.strand, fwd: ((g.strand === '-' ? -1 : 1) * (r.dir >= 0 ? 1 : -1)) > 0, type: g.type, name: g.name, locus: g.locus, product: g.product, pseudo: !!g.pseudo, anchored: !!g.anchored, og: -1, ch, nodes: nodesOut, lof, gs: gsOf(g), vfx })
      geneAnch.push(acc)
    }
  }
  // 11-20: 群・有無は主の組だけで数える（Both で同じ株の注釈と写しを二重に数えない）。主の組でない遺伝子は群を持たない（og = -1）
  const pi = out.map((g, i) => GS.primary(g) ? i : -1).filter(i => i >= 0)
  if (pi.length === out.length) return { ...genesGroups(out, geneAnch, rows, G.hasProj, x0, x1, T0, Date.now()), gsets: G.gsets }
  const res = genesGroups(pi.map(i => out[i]), pi.map(i => geneAnch[i]), rows, G.hasProj, x0, x1, T0, Date.now())
  return { ...res, n: out.length, genes: out, gsets: G.gsets }
}
// 窓の遺伝子（通過ごとに集めたもの）から、オルソログ群・有無とコピー数・旁系を作って返す（11-12: 従来の経路とタイルの経路で共有するため切り出した）
// 入れ子の遺伝子の印（genesGroups 用）: 同じパスの上で、全長の 9 割以上がもっと長い別の遺伝子の区間に入るもの。
//   パスごとに start の順になめ、まだ終わっていない遺伝子（end >= いまの start）だけを候補に持つ（窓に遺伝子が多くても候補は重なりの数だけ）。
//   最後に元の遺伝子（proj、無ければ名前）ごとに多数決で揃える
export function nestedGenes(out: { pid: number; start: number; end: number; proj?: number | null; name?: string; locus?: string }[]): boolean[] {
  const res: boolean[] = new Array(out.length).fill(false)
  const byPid = new Map<number, number[]>(); out.forEach((g, i) => { if (!Number.isFinite(g.start) || !Number.isFinite(g.end)) return; const a = byPid.get(g.pid); if (a) a.push(i); else byPid.set(g.pid, [i]) })
  for (const idx of byPid.values()) { if (idx.length < 2) continue
    idx.sort((a, b) => out[a].start - out[b].start || out[b].end - out[a].end || a - b)
    let act: number[] = []
    for (let q = 0; q < idx.length; q++) { const i = idx[q], g = out[i]; const L = g.end - g.start + 1
      act = act.filter(k => out[k].end >= g.start)
      const covers = (k: number) => { const h = out[k]; const hl = h.end - h.start + 1; if (k === i || hl <= L) return false; const ov = Math.min(h.end, g.end) - Math.max(h.start, g.start) + 1; return ov >= 0.9 * L }
      if (act.some(covers)) res[i] = true
      else for (let r = q + 1; r < idx.length && out[idx[r]].start <= g.start + 0.1 * L; r++) if (covers(idx[r])) { res[i] = true; break }
      act.push(i) } }
  const keyOf = (g: { proj?: number | null; name?: string; locus?: string }) => g.proj != null ? 'p' + g.proj : (g.name || g.locus) ? 'n' + (g.name || g.locus) : null
  const vote = new Map<string, number>(); out.forEach((g, i) => { const k = keyOf(g); if (k != null) vote.set(k, (vote.get(k) || 0) + (res[i] ? 1 : -1)) })
  out.forEach((g, i) => { const k = keyOf(g); if (k != null) res[i] = vote.get(k)! > 0 })
  return res
}
function genesGroups(out: any[], geneAnch: number[][], rows: TravRow[], hasProj: boolean, x0: number, x1: number, T0: number, T1: number): any {
  // オルソログ群: 同じ種類（タンパク質コード＋擬似／RNA／その他）の遺伝子で、錨（ノード）を 2 個以上、または小さい方の 10% 以上共有するものを結ぶ（連結成分）
  const kindOf = (g: any) => (g.pseudo || /pseudo/i.test(g.type)) ? 'cds' : /^(cds|gene|mrna|protein_coding|protein-coding)$/i.test(g.type) ? 'cds' : /rna/i.test(g.type) ? 'rna' : 'other'
  const par = out.map((_, i) => i); const find = (i: number): number => { while (par[i] !== i) { par[i] = par[par[i]]; i = par[i] } return i }
  const byNode = new Map<number, number[]>(); out.forEach((g, i) => { for (const d of geneAnch[i]) { const a = byNode.get(d); if (a) a.push(i); else byNode.set(d, [i]) } })
  // 11-04: 組ごとの共有数を文字列のキーで全部数えてから結んでいた（全ゲノムの広い窓 2 万遺伝子で 48〜56 秒）。数値のキーにし、すでに同じ群の組は数えない。
  //   結ぶ条件（共有 2 以上、または小さい方の錨の 10% 以上）は共有数について単調なので、閾値に届いた時点で結んでも最終の群は同じ
  const NG = out.length; const kinds = out.map(kindOf); const nA = geneAnch.map(a => a.length)
  // 12-11: 入れ子の遺伝子（全長の 9 割以上が、同じパスの上のもっと長い別の遺伝子の内側にある。例: MAPT のイントロンの中の STH）は、
  //   外側の遺伝子と錨を共有しても結ばない（以前は MAPT と STH が 1 つの群の矢印に束ねられ、STH が見えなかった）。
  //   入れ子かどうかは元の遺伝子（proj、無ければ名前）ごとに多数決で揃える（外側の遺伝子が切れた株だけ STH の群が割れないように）
  const nested = nestedGenes(out)
  const shared = new Map<number, number>()   // i * NG + j（i < j）→ 共有する錨の数
  // 12-11: 1 ノードの遺伝子が多すぎるときは数えない（反復に掛かる遺伝子で組が爆発しないように）。以前は 400 で固定で、株が 464 ある v2 では
  //   どの遺伝子のノードも（全株の写し＋重なる遺伝子で）400 を超え、偽遺伝子や STH が株ごとに別の群になっていた。上限を株の数の 3 倍まで上げ、
  //   400 を超えるノードでは同じ元の遺伝子（proj、無ければ名前）の写しどうしだけを結ぶ（別の遺伝子どうしの結び付きは以前と同じ範囲に留める）
  const nHapRows = new Set(rows.map(r => r.hid)).size; const PER_NODE_MAX = Math.max(400, 3 * nHapRows)
  const idKey = out.map((g, i) => g.proj != null ? 'p' + g.proj : (g.name || g.locus) ? 'n' + (g.name || g.locus) : 'g' + i)
  for (const lst of byNode.values()) { if (lst.length < 2 || lst.length > PER_NODE_MAX) continue
    const sameOnly = lst.length > 400
    // 11-12: このノードを持つ遺伝子がもう全部同じ群なら、組を数えない（同じ群の組は数えても結果が変わらない。1 ノードに 90 株の写しが並ぶと 4,000 組をなめていた）
    { const r0 = find(lst[0]); let all = true; for (let q = 1; q < lst.length; q++) if (find(lst[q]) !== r0) { all = false; break } if (all) continue }
    // 11-28: 種類ごと・今の群ごとに分け、別の群どうしの組だけをなめる（種類の違う組と同じ群の組は以前も数えていない。CDS と RNA が同じノードに並ぶと
    //   「全部同じ群」にならず、毎回すべての組をなめていた: MAPT の逆位 v2 で 2.8 s）。結ぶ条件は共有数について単調なので、なめる順が変わっても最終の群は同じ
    const byK = new Map<string, number[]>(); for (const i of lst) { const k = sameOnly ? kinds[i] + '|' + idKey[i] : kinds[i]; const a = byK.get(k); if (a) a.push(i); else byK.set(k, [i]) }
    for (const sub of byK.values()) { if (sub.length < 2) continue
      const byR = new Map<number, number[]>(); for (const i of sub) { const r = find(i); const a = byR.get(r); if (a) a.push(i); else byR.set(r, [i]) } if (byR.size < 2) continue
      const gl = [...byR.values()]
      for (let x = 0; x < gl.length; x++) for (let y = x + 1; y < gl.length; y++) for (const i0 of gl[x]) for (const j0 of gl[y]) { let i = i0, j = j0; if (i === j || out[i].hid === out[j].hid && out[i].tr === out[j].tr || nested[i] !== nested[j]) continue
        const ri = find(i), rj = find(j); if (ri === rj) continue
        if (i > j) { const tmp = i; i = j; j = tmp } const key = i * NG + j; const n = (shared.get(key) || 0) + 1; shared.set(key, n)
        if (n >= 2 || n >= 0.1 * Math.min(nA[i], nA[j])) par[ri] = rj } } }
  const groups = new Map<number, { og: number; x0: number; x1: number; n: number; haps: Set<number>; names: Map<string, number>; namesNP: Map<string, number>; fwd: number; npseudo: number; kind: string; members: number[] }>()
  out.forEach((g, i) => { const r = find(i); let G = groups.get(r); if (!G) { G = { og: groups.size, x0: g.x0, x1: g.x1, n: 0, haps: new Set(), names: new Map(), namesNP: new Map(), fwd: 0, npseudo: 0, kind: kindOf(g), members: [] }; groups.set(r, G) }
    G.x0 = Math.min(G.x0, g.x0); G.x1 = Math.max(G.x1, g.x1); G.n++; G.haps.add(g.hid); if (g.name) { G.names.set(g.name, (G.names.get(g.name) || 0) + 1); if (!g.pseudo) G.namesNP.set(g.name, (G.namesNP.get(g.name) || 0) + 1) } if (g.fwd) G.fwd++; if (g.pseudo) G.npseudo++; G.members.push(g.gid); g.og = G.og })
  // 有無とコピー数（10-27）: 群の座標範囲を通る株（通過が掛かる株）ごとに、その群の遺伝子の数と最大の一致率。通らない株は「範囲外」で数えない
  // 参照を写した注釈（proj）があるときは、群でなく「元の遺伝子」ごとに数える（群は重なる別の遺伝子を結ぶので、POLR2F と SOX10 が 1 群になり全株 2 コピーに見えた）
  const srcOf = (g: any) => hasProj ? (g.proj ?? g.orth ?? g.gid) : null
  // 11-28: 群・元遺伝子ごとに out 全体をなめていた（MAPT の逆位 v2 で 28,490 遺伝子、群分け 16.5 s）。gid・元遺伝子 → out の添字の索引を先に作り、
  //   その添字だけを out の順に見る（なめる対象と順序は以前と同じなので、結果も同じ）
  const idxByGid = new Map<number, number[]>(), idxBySrc = new Map<number, number[]>()
  out.forEach((g, i) => { const a = idxByGid.get(g.gid); if (a) a.push(i); else idxByGid.set(g.gid, [i]); if (hasProj) { const k = srcOf(g); if (k != null) { const b = idxBySrc.get(k); if (b) b.push(i); else idxBySrc.set(k, [i]) } } })
  let maxHid = 0; for (const r of rows) if (r.hid > maxHid) maxHid = r.hid; const stamp = new Int32Array(maxHid + 1); let stampGen = 0
  const NR = rows.length, rX0 = new Float64Array(NR), rX1 = new Float64Array(NR), rH = new Int32Array(NR); rows.forEach((r, k) => { rX0[k] = r.x0; rX1[k] = r.x1; rH[k] = r.hid })   // 群ごとに行をなめるので型付きの配列に
  const idxOfMembers = (members: number[]): number[] => { const u = new Set<number>(); for (const gid of members) for (const i of idxByGid.get(gid) ?? []) u.add(i); return [...u].sort((a, b) => a - b) }
  const presOf = (G: { x0: number; x1: number; members: number[]; src?: number | null; idx?: number[] }) => { const per = new Map<number, { n: number; f: number }>()
    const ii = G.src != null ? (idxBySrc.get(G.src) ?? []) : (G.idx ?? idxOfMembers(G.members))
    const seenG = new Set<number>(); for (const i of ii) { const g = out[i]; if (seenG.has(g.gid)) continue; { seenG.add(g.gid); const e = per.get(g.hid) || { n: 0, f: 0 }; e.n++; e.f = Math.max(e.f, g.frac ?? 1); per.set(g.hid, e) } }   // 同じ遺伝子が 2 本の通過に掛かると 2 回出るので gid で数える
    stampGen++; const cover: number[] = []; for (let k = 0; k < NR; k++) if (rX0[k] <= G.x1 && rX1[k] >= G.x0 && stamp[rH[k]] !== stampGen) { stamp[rH[k]] = stampGen; cover.push(rH[k]) }   // 11-28: Set の代わりに印（並びは行の順で以前と同じ）
    let n0 = 0, n1 = 0, n2 = 0, part = 0; const absent: number[] = [], multi: number[] = [], partial: number[] = []
    for (const h of cover) { const e = per.get(h); if (!e) { n0++; absent.push(h) } else { if (e.n >= 2) { n2++; multi.push(h) } else n1++; if (e.f < 0.8) { part++; partial.push(h) } } }
    return { cover: cover.length, n0, n1, n2, part, absent, multi, partial } }
  // 群の名前（12-11）: 偽遺伝子でない写しの多い名前を先に（KANSL1 の群が、写しの数の多い偽遺伝子 MAPK8IP1P2 の名前で出ないように）。同数なら写しの総数
  const topName = (G: { names: Map<string, number>; namesNP: Map<string, number> }) => [...G.names.entries()].sort((a, b) => ((G.namesNP.get(b[0]) || 0) - (G.namesNP.get(a[0]) || 0)) || (b[1] - a[1]))[0]?.[0]
  // 群の代表の元遺伝子＝群の名前を持つ参照の遺伝子（無ければ群の最初）
  const srcRep = (G: { names: Map<string, number>; namesNP: Map<string, number>; idx: number[] }) => { if (!hasProj) return null; const nm = topName(G); const ii = G.idx; let gi = ii.find(i => out[i].name === nm); if (gi == null) gi = ii[0]; return gi != null ? srcOf(out[gi]) : null }
  const srcList: any[] = []
  if (hasProj) { const bySrc = new Map<number, any>(); for (const g of out) { const k = srcOf(g); if (k == null) continue; const e = bySrc.get(k); if (!e) bySrc.set(k, { src: k, name: g.name || g.locus || '', type: g.type, x0: g.x0, x1: g.x1, members: [g.gid] }); else { e.x0 = Math.min(e.x0, g.x0); e.x1 = Math.max(e.x1, g.x1); e.members.push(g.gid) } }
    for (const e of bySrc.values()) { const P = presOf(e); if (P.n0 || P.n2 || P.part) srcList.push({ name: e.name, type: e.type, x0: e.x0, x1: e.x1, pres: P }) } }
  // 旁系（4）: 1 群に別の元遺伝子（名前）が 2 つ以上あり、かつ同じ株の同じ通過にそれらが並ぶ（＝別の座位が錨の共有で結ばれた）とき、その名前を para に
  //   重なり合う遺伝子（POLR2F と SOX10 のように同じ座位で重なる）は旁系でない: 同じ通過の上で座標が重ならない別名の組があるときだけ
  const paraOf = (G: { idx: number[] }) => { const byTr = new Map<number, any[]>()
    for (const i of G.idx) { const g = out[i]; if (!(g.name || g.locus)) continue; if (!byTr.has(g.tr)) byTr.set(g.tr, []); byTr.get(g.tr)!.push(g) }
    const names = new Set<string>()
    for (const gs of byTr.values()) for (let i = 0; i < gs.length; i++) for (let j = i + 1; j < gs.length; j++) { const A = gs[i], B = gs[j]; const na = A.name || A.locus, nb = B.name || B.locus
      if (na !== nb && (A.x1 < B.x0 || B.x1 < A.x0)) { names.add(na); names.add(nb) } }
    return names.size >= 2 ? [...names].slice(0, 6) : null }
  const ogs = [...groups.values()].map(G0 => { const G = { ...G0, idx: idxOfMembers(G0.members) }; return G }).map(G => ({ para: paraOf(G), pres: presOf({ ...G, src: srcRep(G) }), og: G.og, x0: G.x0, x1: G.x1, n: G.n, nhap: G.haps.size, name: topName(G) || '', fwd: G.fwd, npseudo: G.npseudo, kind: G.kind })).sort((a, b) => a.x0 - b.x0)
  return { x0, x1, n: out.length, ms: Date.now() - T0, msScan: T1 - T0, msGroup: Date.now() - T1, nrows: rows.length, genes: out, groups: ogs, srcPres: hasProj ? srcList : null }
}

// ---- 窓のノード集合（グラフをこの範囲に絞る用）: 窓に当たる錨と、その錨に付く錨でないノードの名前（葉）。最大 max 個 ----
export function travNodeSet(t: Trav, x0: number, x1: number, minAnchors = 50, max = 20000): any {
  x0 = Math.max(0, Math.floor(x0)); x1 = Math.min(t.R - 1, Math.floor(x1)); if (x1 < x0) return { error: 'empty', names: [] }
  const src = windowSource(t, x0, x1, minAnchors); if ('error' in src) return { error: src.error, names: [] }
  const rows = src.rows; const idf = idOf(t)
  const ntok = colsScanTok(rows, x0, x1)
  if (ntok > COLS_SCAN_MAX) return { tooBig: true, ntok, max: COLS_SCAN_MAX, names: [] }
  const seen = new Set<number>(); const names: string[] = []; const xs: number[] = []; let truncated = false; const T0 = Date.now()
  for (const r of rows) {
    let full = false
    src.each(r, (d, _isA, xa) => { if (full || seen.has(d)) return; seen.add(d); if (names.length >= max) { truncated = true; full = true; return } names.push('n' + idf(d)); xs.push(xa) })   // xs = 付いている錨の座標（塗り分け用）
    if (full) break
  }
  return { x0, x1, n: names.length, truncated, ms: Date.now() - T0, names, xs }
}
// ---- ノード名 → 座標（グラフ → パネル）: n<元 id> を id_map の逆引きで dense に、x_of_dense で座標に。錨でないノードは x=-1 ----
function origIndex(t: Trav): { ids: Float64Array; order: Uint32Array } {
  const c = (t as any).__origIdx; if (c) return c
  // demo-workers: ids（Float64）と order（Uint32）を 1 つの SharedArrayBuffer に並べて台帳で共有する（ヒト v2 で 1.6 GB）
  const group = path.basename(t.dbFile); let built: { ids: Float64Array; order: Uint32Array } | null = null
  const e = sharedArray(group + ':' + t.mtime + ':origIdx', group, alloc => { const im = idMapOf(t); const n = im.length; const sab = alloc(n * 12); const ids = new Float64Array(sab, 0, n); const order = new Uint32Array(sab, n * 8, n)
    for (let i = 0; i < n; i++) ids[i] = Number(im[i]); origSort(ids, order); built = { ids, order }; return { sab, meta: { n } } })
  if (built) { (t as any).__origIdx = built; return built }
  const n = Number(e!.meta.n); const r0 = { ids: new Float64Array(e!.sab, 0, n), order: new Uint32Array(e!.sab, n * 8, n) }; (t as any).__origIdx = r0; return r0
}
function origSort(ids: Float64Array, order: Uint32Array): void {
  const n = ids.length
  for (let i = 0; i < n; i++) order[i] = i
  let sorted = true; for (let i = 1; i < n; i++) if (ids[i] < ids[i - 1]) { sorted = false; break }
  if (!sorted) {   // (id, 添字) を 1 つの数に詰めて比較関数なしで並べる（4.8M 個で 1 s 未満。比較関数つきだと 20 s 超）。id が大きすぎて詰められないときだけ比較関数
    let maxId = 0; for (let i = 0; i < n; i++) if (ids[i] > maxId) maxId = ids[i]
    const SH = 8388608   // 2^23
    if (n < SH && maxId < 536870912) { const keys = new Float64Array(n); for (let i = 0; i < n; i++) keys[i] = ids[i] * SH + i; keys.sort(); for (let k = 0; k < n; k++) order[k] = keys[k] % SH }
    else { const arr = Array.from(order); arr.sort((a, b) => ids[a] - ids[b]); order.set(arr) }
  }
}
export function travLocate(t: Trav, names: string[]): any {
  if (!ensureCols(t)) return { error: 'distill か x_of_dense が無い', nodes: [] }
  const dof = denseOf(t); const X = t.xOfDense!, K = t.kindOfDense!
  // スーパーノード（上の層の名前）: super 表（super_build.py が足す。子孫の葉のうち bp 合計が最大の派閥の x）
  const hasSuper = (() => { const c = (t as any).__hasSuper; if (c != null) return c; const r = t.db.prepare("SELECT count(*) AS n FROM sqlite_master WHERE type='table' AND name='super'").get() as { n: number }; (t as any).__hasSuper = r.n > 0; return r.n > 0 })()
  const qs = hasSuper ? t.db.prepare('SELECT x, frac, bp, xmin, xmax FROM super WHERE name = ?') : null
  // 錨でない葉の座標（x_fill: 同じパスで直前の錨の x の bp 多数決。xfill_build.py が足す）
  const XF: Int32Array | null = xfillOf(t)
  // 上限は画面側の送る上限（120,000）と同じに（11-05: 5,000 で切っていたため、見えているノードが多い広い表示で 6 割が灰色のままだった。fly16 全体 12,303 個）
  // 11-12: スーパーノードの座標は super 表を名前で 1 件ずつ引く（初回 1 件 1〜7 ms）。1 要求で 1.5 秒を超えたら残りは「まだ」（kind −3）で返し、
  //   画面が次の問い合わせで引き直す（列を数十秒ふさがない）。本来の直し方は合意座標をグラフのタイルに持たせること（plans/viewer-cold-bounded.md ①）
  const T0 = Date.now(); let late = 0
  const nodes = names.slice(0, 120000).map((nm, i) => {
    if ((i & 1023) === 0) checkCancel()   // 11-12: 取り消されたら途中で抜ける
    const m = /^n(\d+)$/.exec(nm)
    if (!m && qs && (late > 0 || ((i & 63) === 0 && Date.now() - T0 > 1500))) { late++; return { name: nm, x: -1, kind: -3 } }
    if (!m) { const r = qs ? (qs.get(nm) as { x: number; frac: number; bp: number; xmin: number; xmax: number } | undefined) : undefined; return r ? { name: nm, x: r.x, kind: -2, frac: r.frac, bp: r.bp, xmin: r.xmin, xmax: r.xmax } : { name: nm, x: -1, kind: -1 } }
    const d = dof(Number(m[1]))
    if (d < 0) return { name: nm, x: -1, kind: -1 }
    if (X[d] >= 0) return { name: nm, x: X[d], kind: K[d] }; if (XF && XF[d] >= 0) return { name: nm, x: XF[d], kind: 6 }; return { name: nm, x: -1, kind: K[d] }   // kind 6 ＝ 錨でない葉に直前の錨の座標を与えたもの
  })
  if (late) console.log(`[trav/locate] ${late} 件は時間切れ（${Date.now() - T0} ms）。次の問い合わせで引き直す`)
  return { nodes, R: t.R, hasSuper, hasFill: !!XF, late }
}

// ---- ノードの通過の向き（11-25、inspector の「通る株」。設計 amipa-lab/plans/selection-inspector.md §7.1）----
//   葉: 合意座標 x（錨の x か x_fill）→ .xtiles のその x のタイルと前後 1 枚（連続した 1 回の読み）から、その葉のトークンを全部拾う。
//       向きはトークンの rev（＝distill の p_ori が 0）。株ごとに通過の順（パス番号・トークン番号）で並べる。x から 2 タイルより離れた所での通過は拾えない（partial）
//   上の層（スーパーノード）: super 表の xmin–xmax に掛かる .trav の行の dir（合意座標の向きに対して逆なら -1）を株ごとに。葉の向きではないので kind='trav'
//   1 要求の読み: タイル 3 枚＋.travx のビン数回（葉）／super 表 1 行＋.travx のビン（上の層）
export function travNodeOri(t: Trav, name: string): any {
  const out = (kind: string, per: Map<number, { ori: number[]; pid: number[]; ti: number[] }>, extra: any = {}) => ({
    kind, ...extra,
    haps: [...per.entries()].map(([hid, v]) => ({ hid, hap: t.haps[hid], ori: v.ori, pid: v.pid, ti: v.ti, paths: [...new Set(v.pid.map(p => t.paths[p]?.path ?? ''))] })),
  })
  const rowsIn = (x0: number, x1: number): TravRow[] => t.tx ? txRows(t, x0, x1) : t.db.prepare('SELECT * FROM trav WHERE x0 <= ? AND x1 >= ?').all(x1, x0) as TravRow[]
  const m = /^n(\d+)$/.exec(name)
  if (!m) {
    const hasSuper = !!(t.db.prepare("SELECT 1 FROM sqlite_master WHERE type='table' AND name='super'").get())
    const r = hasSuper ? t.db.prepare('SELECT x, xmin, xmax FROM super WHERE name = ?').get(name) as { x: number; xmin: number; xmax: number } | undefined : undefined
    if (!r || r.x < 0) return { kind: 'none', note: '横軸の位置の無いノード', haps: [] }
    const a = Math.min(r.xmin ?? r.x, r.x), b = Math.max(r.xmax ?? r.x, r.x)
    const per = new Map<number, { ori: number[]; pid: number[]; ti: number[] }>()
    for (const row of rowsIn(r.x, r.x).sort((p, q) => p.hid - q.hid || p.pid - q.pid || p.i0 - q.i0)) {
      let e = per.get(row.hid); if (!e) { e = { ori: [], pid: [], ti: [] }; per.set(row.hid, e) }
      e.ori.push(row.dir >= 0 ? 1 : -1); e.pid.push(row.pid); e.ti.push(row.i0)
    }
    return out('trav', per, { x: r.x, xmin: a, xmax: b })
  }
  if (!t.xt) return { kind: 'none', note: '.xtiles の無い DB では向きを出さない', haps: [] }
  if (!ensureCols(t)) return { kind: 'none', note: 'distill か x_of_dense が無い', haps: [] }
  const d = denseOf(t)(Number(m[1])); if (d < 0) return { kind: 'none', note: '.trav に無い葉', haps: [] }
  const X = t.xOfDense!; let x = X[d]
  if (x < 0) {   // 11-26: x_fill は 1 回だけ読む（以前は呼ぶたびに配列を丸ごと読み直していた。全ゲノムで 1 回 約 250 ms・326 MB）
    const XF = xfillOf(t)
    if (XF && XF[d] >= 0) x = XF[d] }
  if (x < 0) return { kind: 'none', note: '横軸の位置の無いノード', haps: [] }
  const xt = t.xt; const tc = x >> xt.S; const t0 = Math.max(0, tc - 1), t1 = Math.min(xt.ntile - 1, tc + 1)
  const tiles = readTiles(xt, t0, t1)
  const hits = new Map<string, { row: number; ti: number; rev: number }>()
  for (const T of tiles) for (let i = 0; i < T.nseg; i++) { const st = T.start[i]; for (let k = 0; k < T.n[i]; k++) if (T.d[st + k] === d) { const ti = T.ti[i] + k; const key = T.row[i] + ':' + ti; if (!hits.has(key)) hits.set(key, { row: T.row[i], ti, rev: (T.xf[st + k] >> 14) & 1 }) } }
  const rows = new Map<number, TravRow>(); for (const r of rowsIn(t0 << xt.S, ((t1 + 1) << xt.S) - 1)) rows.set(r.id, r)
  const seen = new Set<string>(); const list: { hid: number; pid: number; ti: number; rev: number }[] = []
  for (const h of hits.values()) { const r = rows.get(h.row); if (!r) continue; const k = r.pid + ':' + h.ti; if (seen.has(k)) continue; seen.add(k); list.push({ hid: r.hid, pid: r.pid, ti: h.ti, rev: h.rev }) }
  list.sort((a, b) => a.hid - b.hid || a.pid - b.pid || a.ti - b.ti)
  const per = new Map<number, { ori: number[]; pid: number[]; ti: number[] }>()
  for (const v of list) { let e = per.get(v.hid); if (!e) { e = { ori: [], pid: [], ti: [] }; per.set(v.hid, e) } e.ori.push(v.rev ? -1 : 1); e.pid.push(v.pid); e.ti.push(v.ti) }
  return out('leaf', per, { x, tiles: [t0, t1] })
}

/** 遺伝子の範囲が合意座標の上で離れた塊に割れるか（12-16）。合意座標の並びが遺伝子の途中で切れている所（v2 の SNTG2: chr2 の先頭 1.2 Mb が別の場所にある）や、
 *  端の少しのノードだけが遠くにある遺伝子では、gene_x の最小〜最大が無関係な範囲まで含む。遺伝子のパス上の区間の .refx の点を塊に分けて返す（点の割合の多い順。5% 未満は捨てる） */
export function travGeneSplit(t: Trav, gids: number[]): any {
  const gdb = genesDbOf(t); const R = refxOf(t); const parts: Record<string, { x0: number; x1: number; frac: number }[]> = {}; if (!gdb || !R) return { parts }
  const st = gdb.prepare('SELECT pid, start, end FROM gene WHERE gid = ?')
  for (const gid of gids.slice(0, 24)) { checkCancel(); const g = st.get(gid) as { pid: number; start: number; end: number } | undefined; if (!g || !(g.end > g.start)) continue
    const r = refxRange(t, R, g.pid, g.start, g.end); if (!r || r.gap) continue
    const big = r.split ? r.split.filter(c => c.frac >= 0.05) : [{ x0: r.x0, x1: r.x1, frac: 1 }]; if (big.length) parts[gid] = big }
  return { parts }
}

// ---- 遺伝子名の検索（Traversals パネルの検索欄）: 名前・locus の前方一致、産物の部分一致。見つかった遺伝子ごとに座標（両端 1,500 トークンの錨の x）----
export function travFindGene(t: Trav, q: string, limit = 60): any {
  const gdb = genesDbOf(t); if (!gdb) return { error: 'この DB には .genes サイドカーが無い', hits: [] }
  if (!ensureCols(t)) return { error: 'distill か x_of_dense が無い', hits: [] }
  const X = t.xOfDense!, K = t.kindOfDense!, dist = t.dist!
  const qq = q.trim(); if (!qq) return { hits: [] }
  // 11-04: 前処理の gene_name（参照の注釈だけの名前の表）と gene_x（座標）があれば、それで引く。以前は写しを含む全行（全ゲノム 547 万）を LIKE でなめ、
  //   当たった遺伝子ごとに distill を読んで座標を出していた（38 秒）
  if (gdb.prepare("SELECT 1 FROM sqlite_master WHERE type='table' AND name='gene_name'").get() && gdb.prepare("SELECT 1 FROM sqlite_master WHERE type='table' AND name='gene_x'").get()) {
    const T0 = Date.now(); const hidOf = new Map(t.paths.map(p => [p.pid, p.hid]))
    const hasProj = (gdb.prepare('PRAGMA table_info(gene)').all() as { name: string }[]).some(c => c.name === 'proj')
    // 11-26（v2-bugs）: ORDER BY … LIMIT は 1 行目の前に表を全部なめて並べる（.gsearch の無いヒト v2 で 27〜52 秒、取り消しも上限も効かず worker の
    //   作り直しになった）。並べずに流し、8,192 行ごとに検査点を見ながら、同じ順（名前の前方一致が先・name・pid）の上位 limit 件を JS で保つ（結果は同じ）
    type CH = [number, string | null, number, number]   // gid, name, pid, 前方一致
    const cmpC = (a: CH, b: CH) => (b[3] - a[3]) || (a[1] === b[1] ? 0 : a[1] == null ? -1 : b[1] == null ? 1 : a[1] < b[1] ? -1 : 1) || (a[2] - b[2])
    //   当たりが少ないと 1 行返るまでの 1 歩で表をなめてしまい検査点に来ないので、rowid の区間（262,144 行）ごとに区切って問い合わせる
    const top: CH[] = []; let nIt = 0
    const stF = gdb.prepare("SELECT gid, name, pid, (name LIKE ? COLLATE NOCASE) AS pre FROM gene_name WHERE rowid >= ? AND rowid < ? AND (name LIKE ? COLLATE NOCASE OR locus LIKE ? COLLATE NOCASE OR product LIKE ? COLLATE NOCASE)").raw()
    const maxRow = Number((gdb.prepare('SELECT max(rowid) AS m FROM gene_name').get() as { m: number | null })?.m ?? 0); const CH_ROWS = 262_144
    for (let lo = 0; lo <= maxRow; lo += CH_ROWS) { checkCancel()
      for (const r of stF.iterate(qq + '%', lo, lo + CH_ROWS, qq + '%', qq + '%', '%' + qq + '%') as Iterable<CH>) { if ((++nIt & 8191) === 0) checkCancel(); r[3] = r[3] ? 1 : 0; top.push(r); if (top.length > 8 * limit) { top.sort(cmpC); top.length = limit } } }
    top.sort(cmpC); if (top.length > limit) top.length = limit
    const canon = top.map(r => [r[0]] as [number])
    const one = gdb.prepare('SELECT g.gid, g.pid, g.start, g.end, g.strand, g.type, g.name, g.locus, g.product, g.pseudo, x.x0, x.x1 FROM gene g JOIN gene_x x ON x.gid = g.gid WHERE g.gid = ?')
    const hasOrth = (gdb.prepare('PRAGMA table_info(gene)').all() as { name: string }[]).some(c => c.name === 'orth')
    const copies = hasProj ? gdb.prepare(`SELECT g.gid, g.pid, g.start, g.end, g.strand, g.type, g.name, g.locus, g.product, g.pseudo, x.x0, x.x1 FROM gene g JOIN gene_x x ON x.gid = g.gid WHERE ${hasOrth ? 'g.gid IN (SELECT gid FROM gene WHERE proj = ? UNION SELECT gid FROM gene WHERE orth = ?)' : 'g.proj = ?'}${(gdb.prepare('PRAGMA table_info(gene)').all() as { name: string }[]).some(c => c.name === 'gset') ? ' AND coalesce(g.gset, 0) != 2' : ''} ORDER BY g.pid`) : null   /* 11-20: 注釈のあるパスへの写し（gset 2）は数えない */
    const rows2: any[] = []
    for (const [gid] of canon) { if (rows2.length >= limit) break; const r = one.get(gid); if (r) rows2.push(r); if (copies) for (const c of (hasOrth ? copies.all(gid, gid) : copies.all(gid)) as any[]) { if (rows2.length >= limit) break; rows2.push(c) } }
    const hits = rows2.map(g => ({ gid: g.gid, pid: g.pid, hid: hidOf.get(g.pid), hap: t.haps[hidOf.get(g.pid) ?? 0], path: t.paths[g.pid].path, start: g.start, end: g.end, strand: g.strand, type: g.type, name: g.name, locus: g.locus, product: g.product, pseudo: !!g.pseudo, x0: g.x0, x1: g.x1 }))
    return { q: qq, n: hits.length, truncated: canon.length >= limit || rows2.length >= limit, ms: Date.now() - T0, hits }
  }
  const rows = gdb.prepare("SELECT g.gid, g.pid, g.start, g.end, g.strand, g.type, g.name, g.locus, g.product, g.pseudo, k.s0, k.e0 FROM gene g JOIN gene_tok k ON k.gid = g.gid WHERE g.name LIKE ? COLLATE NOCASE OR g.locus LIKE ? COLLATE NOCASE OR g.product LIKE ? COLLATE NOCASE ORDER BY (g.name LIKE ? COLLATE NOCASE) DESC, g.name, g.pid LIMIT ?")
    .all(qq + '%', qq + '%', '%' + qq + '%', qq + '%', limit) as any[]
  const hidOf = new Map(t.paths.map(p => [p.pid, p.hid])); const T0 = Date.now()
  const hits = rows.map(g => {
    const pi = (dist.names[g.pid] === t.paths[g.pid].path) ? g.pid : dist.pidx.get(t.paths[g.pid].path); let x0 = -1, x1 = -1
    if (pi != null) { const rd = (a: number, b: number) => { const toks = dist.read(pi, a, b); for (let k = 0; k < toks.length; k++) { const d = toks[k]; const kd = K[d]; if ((kd === 1 || kd === 2) && X[d] >= 0) { const x = X[d]; if (x0 < 0 || x < x0) x0 = x; if (x > x1) x1 = x } } }
      rd(g.s0, Math.min(g.e0, g.s0 + 1500)); if (g.e0 - 1500 > g.s0 + 1500) rd(Math.max(g.s0, g.e0 - 1500), g.e0) }
    return { gid: g.gid, pid: g.pid, hid: hidOf.get(g.pid), hap: t.haps[hidOf.get(g.pid) ?? 0], path: t.paths[g.pid].path, start: g.start, end: g.end, strand: g.strand, type: g.type, name: g.name, locus: g.locus, product: g.product, pseudo: !!g.pseudo, x0, x1 }
  })
  return { q: qq, n: hits.length, truncated: rows.length >= limit, ms: Date.now() - T0, hits }
}


// ---- 遺伝子の密度（3）: 全景など遺伝子を個別に出せない範囲向け。元の注釈（写しでない遺伝子）ごとに座標（遺伝子の先頭 300 トークンの最初の錨）を一度だけ求めて
// キャッシュし、表示範囲を nbin に分けて「1 株あたりの遺伝子数」と「株で有無・コピー数が違う遺伝子数」（写しがあるときだけ）を返す ----
type GeneDens = { x: Float64Array; nPerHap: number; varFlag: Uint8Array; onlyHid?: number }
const GDENS_ALL_MAX = (() => { const v = Number(process.env.AMIPA_GDENS_ALL_MAX); return Number.isFinite(v) && v > 0 ? v : 2_000_000 })()
// 11-26（v2-bugs）: 遺伝子の密度の前計算 <db>.gdens（prep gene_density.py）。合意座標の bp の区間ごとの 1 株あたりの遺伝子数のピラミッド。
//   窓に掛かる区間だけを、要求の区間の数（nbin）の 4 倍以下になる段から読み、画面の座標（x）の等分の区間へ配り直す。
//   無い・目印（genes_size・trav_size）が合わない・床（minanch）が違うときは理由を返し、呼び手は参照の株だけの経路へ
type GDens = { db: Database.Database; W0: number; nlev: number; minanch: number; q: Database.Statement }
const gdensCache = new Map<string, GDens | string>()
function gdensOf(t: Trav): GDens | string {
  const gp = genesPathOf(t); const f = t.file.replace(/\.trav$/, '') + '.gdens'
  let key = f; try { key = f + '|' + fs.statSync(f).mtimeMs + '|' + (gp ? fs.statSync(gp).size : 0) } catch { return '.gdens が無い（amipa prep upgrade --only gdens で作れる）' }
  const c = gdensCache.get(key); if (c) return c
  let r: GDens | string
  try {
    const db = new Database(f, { readonly: true, fileMustExist: true })
    const m = Object.fromEntries((db.prepare('SELECT key, value FROM meta').all() as { key: string; value: string }[]).map(x => [x.key, x.value]))
    if (gp && String(fs.statSync(gp).size) !== m.genes_size) { db.close(); r = '.gdens が .genes と合わない（作り直しが要る。analyze で目印だけずれたなら amipa prep upgrade --only restamp）' }
    else if (String(fs.statSync(t.file).size) !== m.trav_size) { db.close(); r = '.gdens が .trav と合わない（作り直しが要る）' }
    else r = { db, W0: Number(m.W0), nlev: Number(m.nlev), minanch: Number(m.minanch), q: db.prepare('SELECT b, na, va, np, vp FROM gd WHERE L = ? AND b BETWEEN ? AND ?').raw() }
  } catch (e) { r = `.gdens を開けない（${String(e)}）` }
  gdensCache.set(key, r); return r
}
/** bp（原子の bp を足し上げた軸）→ 合意座標 x（bpOfXAtoms の逆） */
function xOfBpAtoms(t: Trav, bp: number): number {
  const A = t.atoms; if (!A.length) return bp
  const C = (t as any).__gdAcum as Float64Array | undefined ?? ((t as any).__gdAcum = (() => { const a = new Float64Array(A.length); let s = 0; A.forEach((x, i) => { a[i] = s; s += x.bp }); return a })())
  let lo = 0, hi = A.length - 1; while (lo < hi) { const m = (lo + hi + 1) >> 1; if (C[m] <= bp) lo = m; else hi = m - 1 }
  const a = A[lo]; const f = a.bp > 0 ? Math.max(0, Math.min(1, (bp - C[lo]) / a.bp)) : 0; return a.x0 + f * (a.x1 - a.x0 + 1)
}
function gdensRead(t: Trav, G: GDens, x0: number, x1: number, nbin: number, gset: string): any {
  const b0 = bpOfXAtoms(t, x0), b1 = bpOfXAtoms(t, x1 + 1); const span = Math.max(1, b1 - b0)
  let L = 0; while (L < G.nlev - 1 && span / (G.W0 * 2 ** L) > 4 * nbin) L++
  const W = G.W0 * 2 ** L; const i0 = Math.floor(b0 / W), i1 = Math.floor(Math.max(b0, b1 - 1) / W)
  const n = new Float64Array(nbin), v = new Float64Array(nbin); const Wx = x1 - x0 + 1; const proj = gset === 'proj'
  let nread = 0
  for (const r of G.q.iterate(L, i0, i1) as Iterable<[number, number, number, number, number]>) {
    if ((++nread & 4095) === 0) checkCancel()
    const [b, na, va, np_, vp] = r; const val = proj ? np_ : na, vv = proj ? vp : va; if (!val && !vv) continue
    const ba = Math.max(b * W, b0), bb = Math.min((b + 1) * W, b1); if (bb <= ba) continue
    const fr = (bb - ba) / W   // 区間のうち窓に入る割合
    const xa = xOfBpAtoms(t, ba), xb = Math.max(xa + 1e-9, xOfBpAtoms(t, bb))
    // [xa, xb) を等分の区間へ x の重なりの割合で配る
    const ka = Math.max(0, Math.floor((xa - x0) * nbin / Wx)), kb = Math.min(nbin - 1, Math.floor((xb - x0) * nbin / Wx))
    for (let k = ka; k <= kb; k++) { const ca = x0 + k * Wx / nbin, cb = x0 + (k + 1) * Wx / nbin; const ov = (Math.min(cb, xb) - Math.max(ca, xa)) / (xb - xa); if (ov <= 0) continue; n[k] += val * fr * ov; v[k] += vv * fr * ov }
  }
  // 1 株あたりの数は区間ごとに小さい（狭い窓では 0.01 未満）ので、0.1 に丸めると和が崩れた（旧の経路は全株の数で 0.1 に丸めていた）。有効数字で丸める
  const r4 = (z: number) => z === 0 ? 0 : Number(z.toPrecision(4))
  return { x0, x1, nbin, n: Array.from(n, r4), v: Array.from(v, r4), hasVar: v.some(z => z > 0), src: 'gdens', level: L, nread }
}

export function travGeneDensity(t: Trav, x0: number, x1: number, nbin: number, minAnchors = 50, gset = 'annot'): any {
  const gdb = genesDbOf(t); if (!gdb) return { error: 'この DB には .genes サイドカーが無い' }
  { const T0 = Date.now(); const G = gdensOf(t); const T1 = Date.now(); const xa = Math.max(0, Math.floor(x0)), xb = Math.min(t.R - 1, Math.floor(x1)); const nb = Math.max(1, Math.min(2000, Math.floor(nbin) || 300))
    if (typeof G !== 'string' && G.minanch === minAnchors) { const r = gdensRead(t, G, xa, xb, nb, gset); const T2 = Date.now(); if (T2 - T0 > 300) console.log(`[trav/genedensity] .gdens 開く ${T1 - T0} ms・読み ${T2 - T1} ms（段 ${r.level}・${r.nread} 行）`); return r }
    const r = travGeneDensityOld(t, x0, x1, nbin, minAnchors); if (r && !r.error) r.stale = [typeof G === 'string' ? G : `.gdens の床（${G.minanch}）が要求（${minAnchors}）と違う`]; return r }
}
function travGeneDensityOld(t: Trav, x0: number, x1: number, nbin: number, minAnchors = 50): any {
  const gdb = genesDbOf(t); if (!gdb) return { error: 'この DB には .genes サイドカーが無い' }
  let D = (t as any).__gdens as GeneDens | undefined   // 11-25: gene_x の経路は distill・.trav の配列（ヒト v2 で 1.2 GB）を読まないので、ensureCols は前計算が無いときだけ
  // 11-04: 前処理（genes_index.py）が gene_x に密度の位置と印を前計算していればそれを読む（全ゲノムで 74〜81 秒 → 1 秒未満）
  if (!D && gdb.prepare("SELECT 1 FROM sqlite_master WHERE type='table' AND name='gene_x'").get()) {
    const meta = Object.fromEntries((gdb.prepare("SELECT key, value FROM meta WHERE key LIKE 'gene_x_%'").all() as { key: string; value: string }[]).map(r => [r.key, r.value]))
    if (Number(meta.gene_x_minanch) === minAnchors) {
      const T0 = Date.now(); const gc = new Set((gdb.prepare('PRAGMA table_info(gene)').all() as { name: string }[]).map(c => c.name)); const hasProj = gc.has('proj')
      // 11-25: 全部 NULL の列の条件は外す。統計（ANALYZE）が無いと SQLite は orth の索引を選び、ヒト v2（orth が全行 NULL、proj が NULL は 63,086 行）で
      //   2,833 万行の索引と gene の表を引いて cold 168 秒・60 万回の読みになった（proj の索引なら 1,612 回・0.04 秒）。v1 は逆（proj が全行 NULL、orth が 86,707 行）
      const used = (c: string) => gc.has(c) && !!gdb.prepare(`SELECT 1 FROM gene WHERE ${c} IS NOT NULL LIMIT 1`).get()
      const conds = hasProj ? ['proj', 'orth'].filter(used).map(c => `g.${c} IS NULL`) : []
      // 11-26（v2-bugs）: 株ごとの注釈（HPRC v2 の CAT 462 本）を持つ DB は、写しでない遺伝子が全株ぶんある（v2 で 3,654 万行、全部 proj IS NULL）。
      //   全部を読むと Lustre の cold で 900 秒を超え、画面が止まった（読めても密度は株の数倍に膨らむ）。gene_x が GDENS_ALL_MAX 行を超えたら、
      //   参照の株（無ければ最初の遺伝子の株）の遺伝子だけを索引（idx_gene_pid）で読む。棒の高さ＝1 株あたりの遺伝子数、赤＝株で違う遺伝子（var は前計算）
      const maxGid = Number((gdb.prepare('SELECT max(gid) AS m FROM gene_x').get() as { m: number | null })?.m ?? 0)
      const xs0: number[] = [], vf0: number[] = []; let nIt = 0   // 11-25: 8,192 行ごとに取り消しを見る
      let onlyHid = -1
      if (maxGid > GDENS_ALL_MAX) {
        onlyHid = refHidOf(t); if (onlyHid < 0) { const r0 = gdb.prepare('SELECT pid FROM gene ORDER BY gid LIMIT 1').get() as { pid: number } | undefined; onlyHid = r0 ? t.paths[r0.pid]?.hid ?? -1 : -1 }
        // 条件の列は単項の + で索引を使わせない（統計があっても orth の索引が「orth = NULL は少ない」と見積もられ、v1 で 520 万行をなめて 120 s を超えた）
        const st = gdb.prepare(`SELECT x.xd, x.var FROM gene g JOIN gene_x x ON x.gid = g.gid WHERE g.pid = ?${conds.length ? ' AND ' + conds.map(c => '+' + c).join(' AND ') : ''}`).raw()
        for (const p of t.paths) { if (p.hid !== onlyHid) continue; checkCancel()
          for (const v of st.iterate(p.pid) as Iterable<[number, number]>) { if ((++nIt & 8191) === 0) checkCancel(); xs0.push(v[0]); vf0.push(v[1]) } }
      } else {
        for (const v of gdb.prepare(`SELECT x.xd, x.var FROM gene_x x JOIN gene g ON g.gid = x.gid${conds.length ? ' WHERE ' + conds.join(' AND ') : ''}`).raw().iterate() as Iterable<[number, number]>) { if ((++nIt & 8191) === 0) checkCancel(); xs0.push(v[0]); vf0.push(v[1]) }
      }
      const xs = Float64Array.from(xs0), vf = Uint8Array.from(vf0)
      D = { x: xs, nPerHap: hasProj || onlyHid >= 0 ? 1 : Math.max(1, Number(meta.gene_x_nperhap) || 1), varFlag: vf, onlyHid }; (t as any).__gdens = D
      console.log(`[trav/genedensity] gene_x から ${xs.length} 遺伝子${onlyHid >= 0 ? `（株 ${t.haps[onlyHid] ?? onlyHid} だけ。gene_x ${maxGid} 行）` : ''} ${Date.now() - T0} ms`)
    }
  }
  if (!D) {
    if (!ensureCols(t)) return { error: 'distill か x_of_dense が無い' }
    const T0 = Date.now(); const X = t.xOfDense!, K = t.kindOfDense!, dist = t.dist!
    const gc = new Set((gdb.prepare('PRAGMA table_info(gene)').all() as { name: string }[]).map(c => c.name)); const hasProj = gc.has('proj'); const SRC = gc.has('orth') ? 'coalesce(proj, orth)' : 'proj'
    const gs = gdb.prepare(`SELECT g.gid, g.pid, k.s0, k.e0 FROM gene g JOIN gene_tok k ON k.gid = g.gid${hasProj ? ' WHERE g.proj IS NULL' + (gc.has('orth') ? ' AND g.orth IS NULL' : '') : ''} ORDER BY g.pid, k.s0`).all()   /* パスの前から読む（distill のランダム読みを減らす） */ as { gid: number; pid: number; s0: number; e0: number }[]
    const xs = new Float64Array(gs.length).fill(-1)
    gs.forEach((g, i) => { const pi = (dist.names[g.pid] === t.paths[g.pid]?.path) ? g.pid : dist.pidx.get(t.paths[g.pid]?.path); if (pi == null) return
      const tk = dist.read(pi, g.s0, Math.min(g.e0, g.s0 + 300)); for (let k = 0; k < tk.length; k++) { const d = tk[k]; const kd = K[d]; if ((kd === 1 || kd === 2) && X[d] >= 0) { xs[i] = X[d]; break } } })
    const nPaths = new Set(gs.map(g => t.paths[g.pid]?.hid)).size || 1
    const varFlag = new Uint8Array(gs.length)
    if (hasProj) {
      const cnt = new Map<number, Map<number, number>>(); const part = new Set<number>()
      for (const r of gdb.prepare(`SELECT ${SRC} AS proj, pid, coalesce(frac, 1.0) AS frac FROM gene WHERE ${SRC} IS NOT NULL${gc.has('gset') ? ' AND coalesce(gset, 0) != 2' : ''}`).iterate() as Iterable<{ proj: number; pid: number; frac: number }>) {
        const h = t.paths[r.pid]?.hid; if (h == null) continue; let m = cnt.get(r.proj); if (!m) { m = new Map(); cnt.set(r.proj, m) } m.set(h, (m.get(h) || 0) + 1); if (r.frac < 0.8) part.add(r.proj) }
      // 座標 x を覆うハプロタイプ（11-03）: 以前は遺伝子ごとに SELECT DISTINCT hid FROM trav WHERE x0 <= x AND x1 >= x を投げ、索引が x0 側しか絞れず
      //   1 回に最大 23 万行をなめた（全ゲノム 6.3 万遺伝子で 360 秒）。ハプロタイプごとに x0 順の区間と x1 の累積最大を持ち、二分探索で引く（結果は同じ）
      const byH = new Map<number, { x0: Float64Array; mx: Float64Array }>()
      { const rows = t.db.prepare('SELECT hid, x0, x1 FROM trav WHERE nanch >= ? ORDER BY hid, x0').all(minAnchors) as { hid: number; x0: number; x1: number }[]
        for (let a = 0; a < rows.length;) { let b = a; while (b < rows.length && rows[b].hid === rows[a].hid) b++
          const x0s = new Float64Array(b - a), mx = new Float64Array(b - a); let m = -Infinity
          for (let k = a; k < b; k++) { x0s[k - a] = rows[k].x0; m = Math.max(m, rows[k].x1); mx[k - a] = m }
          byH.set(rows[a].hid, { x0: x0s, mx }); a = b } }
      const coverOf = (x: number): number[] => { const out: number[] = []
        for (const [h, I] of byH) { let lo = 0, hi = I.x0.length; while (lo < hi) { const md = (lo + hi) >> 1; if (I.x0[md] <= x) lo = md + 1; else hi = md } if (lo > 0 && I.mx[lo - 1] >= x) out.push(h) }
        return out }
      gs.forEach((g, i) => { if (xs[i] < 0) return; const m = cnt.get(g.gid) || new Map(); const self = t.paths[g.pid]?.hid; const cover = coverOf(xs[i])
        let v = part.has(g.gid); for (const h of cover) { const c = (m.get(h) || 0) + (h === self ? 1 : 0); if (c !== 1) { v = true; break } } varFlag[i] = v ? 1 : 0 })
    }
    D = { x: xs, nPerHap: hasProj ? 1 : nPaths, varFlag }; (t as any).__gdens = D
    console.log(`[trav/genedensity] ${gs.length} genes ${Date.now() - T0} ms`)
  }
  x0 = Math.max(0, Math.floor(x0)); x1 = Math.min(t.R - 1, Math.floor(x1)); nbin = Math.max(1, Math.min(2000, Math.floor(nbin) || 300)); const W = x1 - x0 + 1
  const n = new Float64Array(nbin), v = new Float64Array(nbin)
  for (let i = 0; i < D.x.length; i++) { const x = D.x[i]; if (x < x0 || x > x1) continue; const b = Math.min(nbin - 1, Math.floor((x - x0) * nbin / W)); n[b] += 1 / D.nPerHap; if (D.varFlag[i]) v[b] += 1 / D.nPerHap }
  return { x0, x1, nbin, n: Array.from(n, z => Math.round(z * 10) / 10), v: Array.from(v, z => Math.round(z * 10) / 10), hasVar: D.varFlag.some(f => f), ...(D.onlyHid != null && D.onlyHid >= 0 ? { hap: t.haps[D.onlyHid] ?? null } : {}) }
}

// ---- ブロック・錨の列の段のリード（10-29） ----
// 範囲 [x0, x1] を ncol 列に切り、列ごとに錨のノードを 1 個標本して <db>.reads の転置索引（node_reads: ノード → 整列 id、サンプルごとのチャンク）を引く。
// 返すもの: サンプルごとの列の深さ（そのノードを通る整列の数）と、整列ごとの「掛かる列の片」（標本の列が GAP 列以上抜けたら次の片）。GAF は読まない。
// 整列が maxReads を超えたら片は返さず深さだけ（overflow）。画面は詰めた段が多すぎるときも深さだけにする
interface ReadsDb { db: Database.Database; chunk: Map<number, { sn: number; base: number }>; samples: string[]; nr: NodeReadsIdx }
const readsCache = new Map<string, ReadsDb | null>()
function readsDbOf(t: Trav): ReadsDb | null {
  if (readsCache.has(t.file)) return readsCache.get(t.file)!
  const base = path.join(getDbDir(), path.basename(t.dbFile)); let p = base + '.reads'
  if (!fs.existsSync(p)) { try { p = fs.realpathSync(base) + '.reads' } catch { p = '' } }
  let r: ReadsDb | null = null
  if (p && fs.existsSync(p)) {
    const db = new Database(p, { readonly: true })
    const chunk = new Map<number, { sn: number; base: number }>(); for (const c of db.prepare('SELECT chunk_no, sample_no, base_aln_id FROM read_chunk').all() as any[]) chunk.set(c.chunk_no, { sn: c.sample_no, base: c.base_aln_id })
    const samples: string[] = []; for (const s of db.prepare('SELECT sample_no, sample_id FROM read_src ORDER BY sample_no').all() as any[]) samples[s.sample_no] = s.sample_id
    const nr = openNodeReads(db)   // 12-11: 形式 2（node_reads）と形式 3（node_reads_blk）の両方（nodeReads.ts）
    if (nr) r = { db, chunk, samples, nr }; else db.close()
  }
  readsCache.set(t.file, r); return r
}
function denseOfX(t: Trav): Int32Array {
  const c = (t as any).__dox as Int32Array | undefined; if (c) return c
  const sab = sharedBlob(t, 'dense_of_x')
  const arr = sab ? new Int32Array(sab) : new Int32Array(0)
  ;(t as any).__dox = arr; return arr
}
// 座標ごとの深さ <db>.xdepth（prep/amipa_prep/reads_xdepth.py）: 段 L（1・64・4096 座標）の区画の平均と深さ 0 の割合を、ブロック（4096 区画）× サンプルの zlib で持つ
interface XDepth { db: Database.Database; R: number; samples: string[]; levels: number[]; block: number; stmt: Database.Statement }
const xdepthCache = new Map<string, XDepth | null>()
function xdepthOf(t: Trav): XDepth | null {
  if (xdepthCache.has(t.file)) return xdepthCache.get(t.file)!
  const base = path.join(getDbDir(), path.basename(t.dbFile)); let p = base + '.xdepth'
  if (!fs.existsSync(p)) { try { p = fs.realpathSync(base) + '.xdepth' } catch { p = '' } }
  let r: XDepth | null = null
  if (p && fs.existsSync(p)) { try {
    const db = new Database(p, { readonly: true }); const m: Record<string, string> = {}; for (const row of db.prepare('SELECT key, value FROM meta').all() as any[]) m[row.key] = row.value
    if (Number(m.R) === t.R || Number(m.R) === denseOfX(t).length) r = { db, R: Number(m.R), samples: JSON.parse(m.samples), levels: m.levels.split(',').map(Number).sort((a, b) => a - b), block: Number(m.block), stmt: db.prepare('SELECT b, s, mean, zero FROM depth WHERE level=? AND b BETWEEN ? AND ?') }
    else db.close()   // 座標の数が .trav と合わない（.trav を作り直した）なら使わない
  } catch { r = null } }
  xdepthCache.set(t.file, r); return r
}
// 列ごとの深さ（平均）と深さ 0 の座標の割合（×255）を xdepth から。段は 1 列に区画が 1 個以上入る最も粗いもの
function xdepthCols(X: XDepth, x0: number, x1: number, ncol: number): { dep: Uint16Array[]; zf: Uint8Array[]; level: number } {
  const W = x1 - x0 + 1; let L = X.levels[0]; for (const l of X.levels) if (W / l >= ncol) L = l
  const i0 = Math.floor(x0 / L), i1 = Math.floor(x1 / L); const S = X.samples.length; const nb = i1 - i0 + 1
  const mean = Array.from({ length: S }, () => new Uint16Array(nb)), zero = Array.from({ length: S }, () => new Uint8Array(nb))
  for (const row of X.stmt.all(L, Math.floor(i0 / X.block), Math.floor(i1 / X.block)) as { b: number; s: number; mean: Buffer; zero: Buffer | null }[]) {
    const mb = zlib.inflateSync(row.mean); const m = new Uint16Array(mb.buffer, mb.byteOffset, mb.byteLength / 2); const z = row.zero ? zlib.inflateSync(row.zero) : null
    const off = row.b * X.block; for (let k = 0; k < m.length; k++) { const i = off + k; if (i < i0 || i > i1) continue; mean[row.s][i - i0] = m[k]; zero[row.s][i - i0] = z ? z[k] : (m[k] ? 0 : 255) } }
  const dep = Array.from({ length: S }, () => new Uint16Array(ncol)), zf = Array.from({ length: S }, () => new Uint8Array(ncol))
  for (let c = 0; c < ncol; c++) { const xa = Math.floor(x0 + c * W / ncol), xb = Math.max(xa, Math.floor(x0 + (c + 1) * W / ncol) - 1); const a = Math.floor(xa / L) - i0, b = Math.floor(xb / L) - i0
    for (let s = 0; s < S; s++) { let sm = 0, sz = 0; for (let i = a; i <= b; i++) { sm += mean[s][i]; sz += zero[s][i] } const n = b - a + 1; dep[s][c] = Math.round(sm / n); zf[s][c] = Math.round(sz / n) } }
  return { dep, zf, level: L }
}
const PIECE_MAX_W = Number(process.env.AMIPA_TRAV_READS_PIECE_W) || 50_000   // これより広い範囲はリードの片を作らない（索引を引かない）
export function travReadName(t: Trav, aln: number): any { const R = readsDbOf(t); if (!R) return { error: 'no .reads sidecar' }; const r = R.db.prepare('SELECT read_name FROM read_aln WHERE aln_id = ?').get(aln) as { read_name: string } | undefined; return { a: aln, n: r ? r.read_name : '' } }
export function travReadSamples(t: Trav): string[] { const R = readsDbOf(t); return R ? R.samples.filter(Boolean) : [] }
export function travReads(t: Trav, x0: number, x1: number, ncol: number, maxReads = 4000, only: string[] | null = null): any {
  const R = readsDbOf(t); if (!R) return { error: 'no .reads sidecar' }
  const want = only && only.length ? new Set(only) : null   // 選んだサンプルだけ（10-30）。null＝全部
  const keep = (sn: number) => !want || want.has(R.samples[sn])
  const XD = xdepthOf(t)
  const W = x1 - x0 + 1
  // 11-12: 索引があれば、窓の dense_of_x だけを 1 回で読む（以前は 266 MB を丸ごと読み込んでいた）。doxAt(x) は窓の外で -1
  const doxW = t.tx && W <= PIECE_MAX_W + 1 ? denseSlice(t.tx, Math.max(0, x0), Math.min(t.R - 1, x1)) : null
  const dox0 = doxW ? null : (t.tx && W > PIECE_MAX_W ? new Int32Array(0) : denseOfX(t))
  const doxLen = doxW ? Math.min(t.R, x1 + 1) : dox0!.length
  const doxAt = (x: number) => doxW ? (x - Math.max(0, x0) < doxW.length && x >= Math.max(0, x0) ? doxW[x - Math.max(0, x0)] : -1) : dox0![x]
  const idf = idOf(t), NX = t.xOfDense ? t.xOfDense.length : Infinity; ncol = Math.max(4, Math.min(1500, Math.floor(ncol), W))
  const GAP = 3; const S = R.samples.length; const dep = Array.from({ length: S }, () => new Uint16Array(ncol))
  const pieces = new Map<number, number[]>(); let overflow = false; const t0 = Date.now()
  const wide = !!XD && W > PIECE_MAX_W; if (wide) overflow = true
  // 列ごとの代表のノード（列の中央に近い錨）を先に決め、その整列を id の範囲 1 回で引く（11-12: 以前は列ごとに 1 件ずつ、2 Mb で 2,328 回）
  const colNode = new Int32Array(ncol).fill(-1)
  for (let c = 0; c < ncol && !wide; c++) {
    const xa = Math.floor(x0 + c * W / ncol), xb = Math.max(xa, Math.floor(x0 + (c + 1) * W / ncol) - 1); const mid = (xa + xb) >> 1
    let d = -1; for (let k = 0; k <= Math.min(16, xb - xa); k++) { for (const x of [mid + k, mid - k]) { if (x < xa || x > xb || x < 0 || x >= doxLen) continue; const v = doxAt(x); if (v >= 1) { d = v; break } } if (d >= 1) break }
    if (d >= 1 && d < NX) colNode[c] = idf(d)
  }
  const wantG = new Set<number>(); for (const g of colNode) if (g >= 0) wantG.add(g)
  const post = new Map<number, { chunk_no: number; postings: Buffer }[]>()   // 形式 3 では postings は塊の行の一部
  if (wantG.size) {
    // 11-28（ui-fix）: 使う id だけを索引 (gfa_id, chunk_no) の等号で引く（id を昇順に 500 個ずつ IN）。以前は id の最小〜最大（隣との差 65,536 以下を 1 塊）を範囲で読み、
    //   ヒト v2 の SMN1 では 576 id のために 8.3 万 id・168 万行・30 MB を読んで使うのは 0.2%（warm 4 s、cold 74 s）。塩基の段（msa.ts）は 11-22 に塊の差を 256 に詰めて直していたが、ここが残っていた。
    //   サンプルを絞る（samples=）ときは chunk_no も SQL で絞る（以前は読んでから捨てていた）。返す内容は同じ
    const ids = [...wantG].sort((a, b) => a - b)
    const chunkF = want ? [...R.chunk].filter(([, c]) => keep(c.sn)).map(([k]) => k).sort((a, b) => a - b) : null
    if (!chunkF || chunkF.length) for (const r0 of R.nr.rowsIn(ids, chunkF)) { const r = { chunk_no: r0.chunk_no as number, postings: r0.postings }; const a = post.get(r0.gfa_id); if (a) a.push(r); else post.set(r0.gfa_id, [r]) }
  }
  for (let c = 0; c < ncol && !wide; c++) {
    checkCancel()
    const g = colNode[c]; if (g < 0) continue
    for (const row of (post.get(g) ?? []).sort((p, q) => p.chunk_no - q.chunk_no)) {
      const ch = R.chunk.get(row.chunk_no); if (!ch || !keep(ch.sn)) continue; const buf = row.postings; let shift = 0, cur = 0, prev = ch.base, n = 0
      for (let i = 0; i < buf.length; i++) { const b = buf[i]; cur += (b & 0x7f) * 2 ** shift; if (b & 0x80) { shift += 7; continue } prev += cur; cur = 0; shift = 0; n++
        if (overflow) continue
        const p = pieces.get(prev); if (!p) { if (pieces.size >= maxReads) { overflow = true; continue } pieces.set(prev, [ch.sn, c, c]) } else if (c - p[p.length - 1] <= GAP) p[p.length - 1] = c; else p.push(c, c) }
      dep[ch.sn][c] = Math.min(65535, dep[ch.sn][c] + n)
    }
  }
  let reads: any[] | null = null
  if (!overflow) {
    // 名前は返さない（11-12: 最大 4,000 本の名前を read_aln から 1 件ずつ引いていた。画面はホバーしたリードだけ /trav/readname で引く）
    reads = [...pieces.keys()].map(a => { const p = pieces.get(a)!; return { a, s: p[0], n: '', p: p.slice(1) } })
  }
  const idx = R.samples.map((_, s) => s).filter(keep)   // 返すサンプル（reads の s はこの並びの番号に付け直す）
  const remap = new Map(idx.map((s, i) => [s, i])); if (reads) for (const r of reads) r.s = remap.get(r.s) ?? r.s
  if (XD) { const xc = xdepthCols(XD, x0, x1, ncol); const xi = idx.map(s => XD.samples.indexOf(R.samples[s])); return { x0, x1, ncol, samples: idx.map(s => R.samples[s]), dep: xi.map(i => b64(i >= 0 ? xc.dep[i] : new Uint16Array(ncol))), zf: xi.map(i => b64(i >= 0 ? xc.zf[i] : new Uint8Array(ncol))), src: 'xdepth', level: xc.level, reads, overflow, wide, ms: Date.now() - t0 } }
  return { x0, x1, ncol, samples: idx.map(s => R.samples[s]), dep: idx.map(s => b64(dep[s])), src: 'sample', reads, overflow, ms: Date.now() - t0 }
}

// 範囲 [x0, x1] の葉（ノード）の数: x_fill（錨はその座標、錨でない葉は直前の錨の座標）が範囲に入るノードを、並べた x_fill の二分探索で数える（10-30）。
// 段の自動切替（ノード段に降りてよいか）に使う。塩基の段が実際に集める葉（通過のトークンのノード）とほぼ同じ
export function travNLeaf(t: Trav, x0: number, x1: number): number | null {
  if (t.tx) { const v = nleafX(t.tx, x0, x1); if (v != null) return v }   // 11-12: 累積の 2 値（以前は x_fill 326 MB を読み込んで並べ替えていた）
  let s = (t as any).__xfs as Int32Array | null | undefined
  if (s === undefined) { const r = arrRow(t.db, 'x_fill')
    if (!r) s = null; else { const a = new Int32Array(r.blob.buffer.slice(r.blob.byteOffset, r.blob.byteOffset + r.blob.byteLength)); s = a.filter(v => v >= 0).sort() }
    ;(t as any).__xfs = s }
  if (!s) return null
  const lb = (v: number) => { let lo = 0, hi = s!.length; while (lo < hi) { const m = (lo + hi) >> 1; if (s![m] < v) lo = m + 1; else hi = m } return lo }
  return lb(Math.floor(x1) + 1) - lb(Math.floor(x0))
}

// ---- 機能喪失の目安（11-04 に viewer/scripts/gene_lof.py から移した。常駐の python と違い、読み込み済みの配列と distill の読み手を共有する）----
// 遺伝子の写し（またはその株の注釈）ごとに、CDS を株の配列から組み立てて翻訳し、状態を返す:
//   ok / trunc（参照の 9 割未満で止まる）/ fs（CDS の長さが 3 の剰余で参照と違う）/ nostart（開始コドンが無い・参照にはある）/ nocds（CDS が写っていない）
// CDS は遺伝子ごとに CDS の合計 bp が最大の転写産物（親）の片をウォークの順に並べ、先頭の片はノード内オフセット so、末尾は eo で切る。鎖が − なら逆相補にしてから読む
const COMP: Record<string, string> = { A: 'T', C: 'G', G: 'C', T: 'A', N: 'N', a: 't', c: 'g', g: 'c', t: 'a', n: 'n' }
const rcSeq = (s: string) => { let o = ''; for (let i = s.length - 1; i >= 0; i--) o += COMP[s[i]] ?? s[i]; return o }
const CODON: Record<string, string> = (() => { const b = 'TCAG', aas = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'; const m: Record<string, string> = {}
  for (let i = 0; i < 4; i++) for (let j = 0; j < 4; j++) for (let k = 0; k < 4; k++) m[b[i] + b[j] + b[k]] = aas[16 * i + 4 * j + k]; return m })()
// 11-17: 転写産物の選び方・判定しない注釈・セレノシステイン・代替開始は prep/amipa_prep/cds_rules.py と同じ規則。状態は genex_build.py と同じ:
//   partial（写しの CDS の片が元より少ない・端を決められない gene_qc.unanch・元の注釈が pseudo。元の注釈の遺伝子は pseudo・partial／cds_*_NF。元が partial の写しは nostart だけ判定しない）、
//   refdiff（元と違うが、判定できる写しの 9 割以上（5 本以上）が同じ違い＝参照の側が外れ値の見込み）
const kvAttr = (at: string, key: string) => { const m = new RegExp(`(?:^|;)${key}=([^;]*)`).exec(at || ''); return m ? m[1] : '' }
function txRank(at: string): [boolean, number] {
  const tt = kvAttr(at, 'transcript_type'); const tags = at ? kvAttr(at, 'tag').split(',') : []
  const excl = tt === 'protein_coding_LoF' || tt === 'nonsense_mediated_decay' || tags.includes('cds_start_NF') || tags.includes('cds_end_NF')
  return [excl, tags.includes('MANE_Select') ? 2 : tags.includes('Ensembl_canonical') ? 1 : 0]
}
function pickParent(order: string[], cdsBp: Map<string, number>, attrsOf: (p: string) => string): string | null {
  if (!order.length) return null
  const rk = new Map(order.map(p => [p, txRank(attrsOf(p))] as const)); let cand = order.filter(p => !rk.get(p)![0]); if (!cand.length) cand = order
  let best: string | null = null; let bk: [number, number] | null = null
  for (const p of cand) { const k: [number, number] = [rk.get(p)![1], cdsBp.get(p) ?? 0]; if (!bk || k[0] > bk[0] || (k[0] === bk[0] && k[1] > bk[1])) { best = p; bk = k } }
  return best
}
function annFlags(at: string, genePseudo: boolean): [number, boolean, boolean] {   // qc のビット 1 pseudo・4 partial、Sec か、transl_table 11 か
  const tags = at ? kvAttr(at, 'tag').split(',') : []
  const pseudo = genePseudo || kvAttr(at, 'pseudo') === 'true'
  const partial = kvAttr(at, 'partial') === 'true' || !!kvAttr(at, 'start_range') || !!kvAttr(at, 'end_range') || tags.includes('cds_start_NF') || tags.includes('cds_end_NF')
  return [(pseudo ? 1 : 0) | (partial ? 4 : 0), kvAttr(at, 'transl_except').includes('Sec') || tags.includes('selenocysteine'), kvAttr(at, 'transl_table') === '11']
}
const STARTS = ['ATG', 'GTG', 'TTG'], STARTS11 = ['ATG', 'GTG', 'TTG', 'CTG', 'ATT', 'ATC', 'ATA']
const projCopies = new WeakMap<object, Map<number, number[]>>()   // .genes ごと: 元の遺伝子 → 写しの gid（refdiff の分母）
export function travGeneLof(t: Trav, gids: number[]): any {
  const gdb = genesDbOf(t); if (!gdb) return { error: 'この DB には .genes サイドカーが無い' }
  if (!ensureCols(t)) return { error: 'distill か x_of_dense が無い' }
  const dist = t.dist!; const idf = idOf(t); const mdb = getDb(t.dbFile)
  const hasProj = (gdb.prepare('PRAGMA table_info(gene)').all() as { name: string }[]).some(c => c.name === 'proj')
  const hasQc = !!gdb.prepare("SELECT 1 FROM sqlite_master WHERE name = 'gene_qc'").get()
  // genes-v3 .genes format 6: feature の VIEW は無い。gid の行は fcol の塊から（下の 3 つの問い合わせと同じ行・並び）
  const fst = FeatStore.isV6(gdb) ? new FeatStore(gdb) : null
  const fcache = new Map<number, ReturnType<FeatStore['rowsGidRange']>>()
  const frows = (gid: number) => { let v = fcache.get(gid); if (!v) { v = fst!.rowsGidRange(gid, gid).sort((a, b) => a.fid - b.fid); if (fcache.size > 4096) fcache.clear(); fcache.set(gid, v) } return v }
  const isCds = (t: string | null) => t === 'CDS' || t === 'cds'
  const qParts = fst ? { all: (gid: number) => frows(gid).filter(r => isCds(r.type) && r.has).map(r => ({ parent: r.parent, pid: r.pid, s0: r.s0, e0: r.e0, so: r.so, eo: r.eo, start: r.start, end: r.end })) }
    : gdb.prepare("SELECT f.parent, f.pid, t.s0, t.e0, t.so, t.eo, f.start, f.end FROM feature f JOIN feature_tok t ON t.fid = f.fid WHERE f.gid = ? AND f.type IN ('CDS','cds') ORDER BY f.fid")
  // 11-24 .genes format 5: attrs は GFF の行の塊（gffStore.ts）。親ごとに最初の CDS の行だけ伸長して引く
  const gst = GffStore.isV5(gdb) ? new GffStore(gdb) : null
  const qAttrs = fst ? { all: (gid: number) => frows(gid).filter(r => isCds(r.type)).map(r => ({ parent: r.parent, fid: r.fid, lineno: r.lineno })) }
    : gst ? gdb.prepare("SELECT parent, fid FROM feature WHERE gid = ? AND type IN ('CDS','cds') ORDER BY fid") : gdb.prepare("SELECT parent, attrs FROM feature WHERE gid = ? AND type IN ('CDS','cds') ORDER BY fid")
  const qSec = fst ? { get: (gid: number, par: number) => frows(gid).some(r => (r.parent ?? -1) === par && r.type === 'stop_codon_redefined_as_selenocysteine') ? 1 : undefined }
    : gdb.prepare("SELECT 1 FROM feature WHERE gid = ? AND coalesce(parent, -1) = ? AND type = 'stop_codon_redefined_as_selenocysteine' LIMIT 1")
  const hasOrth = (gdb.prepare('PRAGMA table_info(gene)').all() as { name: string }[]).some(c => c.name === 'orth')
  const qGene = gdb.prepare(`SELECT gid, strand, pseudo${hasProj ? ', proj' : ', NULL AS proj'}${hasOrth ? ', orth' : ', NULL AS orth'} FROM gene WHERE gid = ?`)
  const qQc = hasQc ? gdb.prepare('SELECT unanch FROM gene_qc WHERE gid = ?') : null
  const piOf = (pid: number) => (dist.names[pid] === t.paths[pid]?.path ? pid : dist.pidx.get(t.paths[pid]?.path ?? ''))
  const ginfo = new Map<number, { strand: string; pseudo: boolean; proj: number | null; orth: number | null }>()
  const gi = (gid: number) => { let v = ginfo.get(gid); if (!v) { const r = qGene.get(gid) as any; if (!r) return null; v = { strand: r.strand, pseudo: !!r.pseudo, proj: r.proj ?? null, orth: r.orth ?? null }; ginfo.set(gid, v) } return v }
  const attrCache = new Map<number, Map<string, string>>()
  const attrsOf = (gid: number) => { let m = attrCache.get(gid); if (!m) { m = new Map(); for (const r of qAttrs.all(gid) as any[]) { const k = String(r.parent); if (!m.has(k)) m.set(k, (gst ? gst.attrsOf(r.fid, r.lineno) : r.attrs) || '') } attrCache.set(gid, m) } return m }
  const flagsOf = (src: number, par: string): [number, boolean, boolean] => { const f = annFlags(attrsOf(src).get(par) ?? '', !!gi(src)?.pseudo); return [f[0], f[1] || !!qSec.get(src, par === 'null' ? -1 : Number(par)), f[2]] }
  // CDS を組み立てる（parent を指定しなければ規則で選ぶ）
  const assemble = (gid: number, strand: string, wantPar: string | null): { cds: string; npiece: number; par: string } | null => {
    const rows = qParts.all(gid) as any[]; if (!rows.length) return null
    const by = new Map<string, any[]>(); const order: string[] = []; const bp = new Map<string, number>()
    for (const r of rows) { const k = String(r.parent); const a = by.get(k); if (a) a.push(r); else { by.set(k, [r]); order.push(k) } bp.set(k, (bp.get(k) ?? 0) + r.end - r.start + 1) }
    const src = gi(gid)?.proj ?? gid
    const par = wantPar != null && by.has(wantPar) ? wantPar : pickParent(order, bp, p => attrsOf(src).get(p) ?? ''); if (par == null) return null
    const best = by.get(par)!
    const pi = piOf(best[0].pid); if (pi == null) return null
    const segs = best.map(r => ({ s0: r.s0 as number, tk: dist.read(pi, r.s0, r.e0), oo: dist.readOri(pi, r.s0, r.e0), so: r.so as number, eo: r.eo as number }))
    const need = new Set<number>(); for (const s of segs) for (let i = 0; i < s.tk.length; i++) need.add(idf(s.tk[i]))
    const seq = new Map<number, string>(); const ids = [...need]
    for (let i = 0; i < ids.length; i += 500) { const ch = ids.slice(i, i + 500); for (const r of mdb.prepare(`SELECT leaf_id, seq FROM leaf_seq WHERE leaf_id IN (${ch.map(() => '?').join(',')})`).all(...ch) as { leaf_id: number; seq: any }[]) seq.set(Number(r.leaf_id), typeof r.seq === 'string' ? r.seq : Buffer.from(r.seq).toString('latin1')) }
    // 片をパスの上の順に並べる。11-17: 開始トークンだけで並べていたので、隣のエキソンが同じ長いノードに入ると同点になり、逆向きのパスで順が入れ替わった
    //   （FCGR2B: 逆向きの 48 株すべてで最後の 2 エキソンが入れ替わって偽の trunc）。同点は、そのノードの中で片が始まる位置（ノードの向きを考えた位置）で決める
    const posIn = (sg: { tk: Float64Array; oo: Uint8Array; so: number }) => { if (!sg.tk.length) return 0; const L0 = (seq.get(idf(sg.tk[0])) ?? 'N').length; return sg.oo[0] ? (sg.so || 0) : L0 - 1 - (sg.so || 0) }
    segs.sort((a, b) => a.s0 - b.s0 || posIn(a) - posIn(b))
    const out: string[] = []
    for (const sg of segs) {
      const L = (d: number) => (seq.get(idf(d)) ?? '').length
      let so = sg.so, eo = sg.eo
      if (sg.tk.length) { so = sg.oo[0] ? so : L(sg.tk[0]) - 1 - so; eo = sg.oo[sg.tk.length - 1] ? eo : L(sg.tk[sg.tk.length - 1]) - 1 - eo }
      const ss: string[] = []; for (let i = 0; i < sg.tk.length; i++) { const s = seq.get(idf(sg.tk[i])) ?? 'N'; ss.push(sg.oo[i] ? s : rcSeq(s)) }
      if (!ss.length) continue
      ss[ss.length - 1] = ss[ss.length - 1].slice(0, Math.max(0, eo) + 1)
      ss[0] = ss.length > 1 ? ss[0].slice(Math.max(0, so || 0)) : ss[0].slice(Math.max(0, so || 0), Math.max(0, eo) + 1)
      const piece = ss.join(''); if (piece.length) out.push(piece)
    }
    if (!out.length) return null
    const cds = out.join('').toUpperCase(); return { cds: strand === '-' ? rcSeq(cds) : cds, npiece: out.length, par }
  }
  type Summ = { L: number; aa: number; stop: boolean; start: boolean; npiece: number; qc: number; par: string }
  const cache = new Map<string, Summ | null>()
  const summary = (gid: number, wantPar: string | null): Summ | null => {
    const key = gid + ':' + (wantPar ?? ''); if (cache.has(key)) return cache.get(key)!
    const inf = gi(gid); let r: Summ | null = null
    if (inf) {
      let a: ReturnType<typeof assemble> = null; try { a = assemble(gid, inf.strand, wantPar) } catch { a = null }
      if (a) {
        const src = inf.proj ?? gid; const [skip, sec, t11] = flagsOf(src, a.par)
        let aa = 0, stop = false; for (let i = 0; i + 2 < a.cds.length; i += 3) { const cd = a.cds.slice(i, i + 3); const x = sec && cd === 'TGA' ? 'U' : (CODON[cd] ?? 'X'); if (x === '*') { stop = true; break } aa++ }
        const un = qQc ? ((qQc.get(gid) as any)?.unanch ?? 0) : 0
        r = { L: a.cds.length, aa, stop, start: (t11 ? STARTS11 : STARTS).includes(a.cds.slice(0, 3)), npiece: a.npiece, qc: skip | (un > 0 ? 2 : 0), par: a.par }
      }
    }
    cache.set(key, r); return r
  }
  // 状態と、refdiff を決めるための違いの印
  const raw = (gid: number): { st: string; aa?: number; ref: number | null; src: number | null; sig: string | null } => {
    const inf = gi(gid); if (!inf) return { st: 'nocds', ref: null, src: null, sig: null }
    const s = summary(gid, null); const src = inf.proj ?? inf.orth
    if (!s) return { st: 'nocds', ref: null, src, sig: null }
    // 11-18: orth（株自身の注釈で、参照の遺伝子に対応するもの）は親の番号が参照と違うので、参照の選んだ親と比べる。自分の注釈の pseudo・partial も判定しない（genex_build.py と同じ）
    const own = inf.proj == null && inf.orth != null ? s.qc : 0
    const ref = src != null ? ((inf.proj != null ? summary(src, s.par) : null) ?? summary(src, null)) : null
    if (ref) {
      if ((s.qc & 2) || (own & 1) || (ref.qc & 1) || s.npiece < ref.npiece) return { st: 'partial', aa: s.aa, ref: ref.aa, src, sig: null }
      if ((((s.L - ref.L) % 3) + 3) % 3 !== 0) return { st: 'fs', aa: s.aa, ref: ref.aa, src, sig: 'fs:' + (s.L - ref.L) }
      if (s.aa < 0.9 * ref.aa) return { st: 'trunc', aa: s.aa, ref: ref.aa, src, sig: 'trunc:' + s.aa }
      if (ref.start && !s.start && !(ref.qc & 4) && !(own & 4)) return { st: 'nostart', aa: s.aa, ref: ref.aa, src, sig: 'nostart:' + (s.L - ref.L) }
      return { st: 'ok', aa: s.aa, ref: ref.aa, src, sig: null }
    }
    if (s.qc & 5) return { st: 'partial', aa: s.aa, ref: null, src, sig: null }
    const exp = Math.floor(s.L / 3) - 1
    return { st: !s.start ? 'nostart' : s.aa < 0.9 * exp ? 'trunc' : 'ok', aa: s.aa, ref: null, src, sig: null }
  }
  let pc = projCopies.get(gdb)
  const list = gids.slice(0, 5000); const res: Record<number, any> = {}
  for (const gid of list) {
    checkCancel()   // 11-26: 遺伝子ごとに取り消し・時間の上限を見る
    const r = raw(gid); if (!gi(gid)) continue
    if (r.sig && r.src != null) {
      // refdiff: 同じ元の遺伝子の写し全部（判定できるもの）のうち 9 割以上が同じ違いなら、参照の側が外れ値
      // 11-26（v2-bugs）: coalesce(proj, orth) IS NOT NULL は索引を使えず gene を全部なめた（ヒト v2 は 3,654 万行・どちらも全行 NULL で結果は空なのに、
      //   cold で上限を超え、取り消しても止まらず worker の作り直しになった）。proj・orth それぞれの索引で引く 2 つに分ける（結果は同じ）。8,192 行ごとに検査点
      if (!pc) { pc = new Map(); let nIt = 0
        const hasIx = (n: string) => !!gdb.prepare("SELECT 1 FROM sqlite_master WHERE type='index' AND name=?").get(n)
        const sql = 'SELECT gid, proj FROM gene WHERE proj IS NOT NULL' + (hasOrth ? ` UNION ALL SELECT gid, orth AS proj FROM gene${hasIx('idx_gene_orth') ? ' INDEXED BY idx_gene_orth' : ''} WHERE orth IS NOT NULL AND +proj IS NULL` : '')
        if (hasProj) for (const x of gdb.prepare(sql).iterate() as Iterable<any>) { if ((++nIt & 8191) === 0) checkCancel(); const a = pc.get(x.proj); if (a) a.push(x.gid); else pc.set(x.proj, [x.gid]) } projCopies.set(gdb, pc) }
      const cs = pc.get(r.src) ?? []; let nj = 0, same = 0
      if (cs.length <= 2000) for (const c of cs) { const q = c === gid ? r : raw(c); if (q.st === 'ok' || q.st === 'fs' || q.st === 'trunc' || q.st === 'nostart') { nj++; if (q.sig === r.sig) same++ } }
      if (nj >= 5 && same >= 0.9 * nj) r.st = 'refdiff'
    }
    res[gid] = r.st === 'nocds' ? { st: 'nocds', src: r.src } : { st: r.st, aa: r.aa, ref: r.ref, src: r.src }
  }
  return { genes: res, n: Object.keys(res).length }
}

// ---- 塩基の段（11-04 に bubble_msa.py の範囲モードから移した。msa.ts）----
// 11-12（手順 4c）: 窓の合意座標 xwin が要求にあれば、通過のトークン・向きは窓のタイル（前後 1 タイルの余白）から、塩基は distill の s_seq を id の塊で、
//   参照座標と合意の並びは .travx.arr を id の塊で引く。全ゲノムの配列（x_of_dense・kind・bp・x_fill の並べ直し）と本体 DB の leaf_seq・nodes を読まない。
//   タイルに無いトークン（窓から遠く延びる泡の端など）だけ distill を読む。dense id が元の id と同じ DB（id_identity）だけ
// dense id ＝ 元の GFA id か（.trav の meta.id_identity、古い .trav は distill の meta.json の dense_identity）
function isIdentity(t: Trav): boolean {
  if (t.meta.id_identity === true || t.meta.id_identity === 'true' || t.meta.id_identity === 1) return true
  const c = (t as any).__ident; if (c != null) return c
  let v = false; try { const dir = distillFor(path.join(getDbDir(), path.basename(t.dbFile))); if (dir) v = !!JSON.parse(fs.readFileSync(path.join(dir, 'meta.json'), 'utf8')).dense_identity } catch { /* */ }
  ;(t as any).__ident = v; return v
}
function travMsaX(t: Trav, req: any, opt: { label?: string; flank?: number; cap?: number | null; maxLeaves?: number | null; maxTokens?: number; raw?: boolean }, x0: number, x1: number): any {
  const xt = t.xt!, tx = t.tx!; const dir = distillFor(path.join(getDbDir(), path.basename(t.dbFile))); if (!dir) return null
  const dist = t.dist ?? openDistill(dir); const PADT = 1
  const tA = Math.max(0, (x0 >> xt.S) - PADT), tB = Math.min(xt.ntile - 1, (x1 >> xt.S) + PADT); const tiles = readTiles(xt, tA, tB)
  const xa = tA << xt.S, xb = Math.min(t.R - 1, ((tB + 1) << xt.S) - 1)
  // パスごとに、窓のタイルにあるトークンを番号の順に（同じパスの通過をまとめる）
  const byPid = new Map<number, { ti: Int32Array; d: Int32Array; rev: Uint8Array; n: number }>()
  { const rows = txRows(t, xa, xb); const per = new Map<number, RowToks[]>(); for (const r of rows) { const T = rowTokens(xt, tiles, tA, r.id); if (!T.n) continue; const a = per.get(r.pid); if (a) a.push(T); else per.set(r.pid, [T]) }
    for (const [pid, Ts] of per) {
      // 11-27（linear-speed）: 並べ替えが要らない（番号が既に昇順）ことが多いので、そのときは組を作らずに写す（同じ番号は先のものを残す。以前の安定な並べ替えと同じ）
      { let tot = 0; for (const T of Ts) tot += T.n; let sorted = true, prev = -Infinity; for (const T of Ts) { for (let k = 0; k < T.n && sorted; k++) { if (T.ti[k] < prev) sorted = false; prev = T.ti[k] } if (!sorted) break }
        if (sorted) { const ti = new Int32Array(tot), d = new Int32Array(tot), rev = new Uint8Array(tot); let n = 0; for (const T of Ts) for (let k = 0; k < T.n; k++) { const a = T.ti[k]; if (n && ti[n - 1] === a) continue; ti[n] = a; d[n] = T.d[k]; rev[n] = T.rev[k]; n++ }
          byPid.set(pid, { ti, d, rev, n }); continue } }
      const all: [number, number, number][] = []; for (const T of Ts) for (let k = 0; k < T.n; k++) all.push([T.ti[k], T.d[k], T.rev[k]]); all.sort((p, q) => p[0] - q[0])
      const ti = new Int32Array(all.length), d = new Int32Array(all.length), rev = new Uint8Array(all.length); let n = 0; for (const [a, b, c] of all) { if (n && ti[n - 1] === a) continue; ti[n] = a; d[n] = b; rev[n] = c; n++ }
      byPid.set(pid, { ti, d, rev, n }) } }
  let nHit = 0, nMiss = 0
  const find = (pi: number, a: number, b: number): [ReturnType<typeof byPid.get>, number] | null => {
    const m = byPid.get(pi); if (!m || b <= a) return null; let lo = 0, hi = m.n; while (lo < hi) { const md = (lo + hi) >> 1; if (m.ti[md] < a) lo = md + 1; else hi = md }
    const k = lo; if (k + (b - a) > m.n || m.ti[k] !== a || m.ti[k + (b - a) - 1] !== b - 1) return null; return [m, k] }
  const tok = {
    read: (pi: number, a: number, b: number) => { const f = find(pi, a, b); if (!f) { if (b > a) nMiss++; return dist.read(pi, a, b) } nHit++; const [m, k] = f; const out = new Float64Array(b - a); for (let i = 0; i < b - a; i++) out[i] = m!.d[k + i]; return out },
    ori: (pi: number, a: number, b: number) => { const f = find(pi, a, b); if (!f) { if (b > a) nMiss++; return dist.readOri(pi, a, b) } const [m, k] = f; const out = new Uint8Array(b - a); for (let i = 0; i < b - a; i++) out[i] = m!.rev[k + i] ? 0 : 1; return out },
  }
  const nodeInfo = (ids: number[]) => { const seq = dist.seqByDense(ids); if (!seq) return null; const rb = arrByIds(tx, 'refbp', ids), rc = arrByIds(tx, 'refcid', ids); if (!rb || !rc) return null
    const refbp = new Map<number, number>(); for (const [k, v] of rb) if (v >= 0) refbp.set(k, v); return { seq, refbp, refcid: rc } }
  if (!tx.arr?.hdr.order || !tx.arr?.hdr.refbp) return null
  const reads = req && req.reads ? readsSourceFor(path.join(getDbDir(), path.basename(t.dbFile))) : null
  const N = Number(t.meta.N) || Infinity
  // 11-27（linear-speed）: dense id が GFA の id と違う DB（ヒト v2 など）でも、トークンは窓のタイルから読む（以前はこの経路に入らず、パスごとに p_tok（v2 で 153 GB）を
  //   読んでいた。cold で 13〜18 s）。id の写しは従来の経路と同じ idOf・denseOf、ノードの塩基と参照座標は従来どおり本体 DB から（nodeInfo を使わない）
  const ident = isIdentity(t)
  const o = bubbleMsaRanges({ dbFile: t.dbFile, dist, idOf: ident ? (d => d) : idOf(t), denseOf: ident ? (v => (v >= 1 && v <= N ? v : -1)) : denseOf(t), order: null, reads, tok, nodeInfo: ident ? nodeInfo : null, orderOf: ds => arrByIds(tx, 'order', ds) ?? new Map() }, req, opt)
  if (isRawObj(o)) { if (ident) o.__rawParts.push(',"tiles":' + JSON.stringify({ hit: nHit, miss: nMiss })) }   // Rust 版（msaNative.ts）は JSON のバイト列で返る
  else if (o && !o.error && ident) { o.tiles = { hit: nHit, miss: nMiss } }   // 診断（以前から identity の DB だけ付けていたので、それ以外には付けない＝応答は従来の経路と同じ）
  if (nMiss > 20) console.log(`[trav/msa] タイルに無いトークンの読み ${nMiss} 回（${x0}-${x1}）`)
  return o
}
// 12-18（read-strand）: 塩基の段の列ごとの、全リードの鎖別の本数（readTally.ts）。segs・ncol は画面が持つ列から
export function travReadTally(t: Trav, segs: number[], ncol: number, samples: string[] | null): any {
  const dbPath = path.join(getDbDir(), path.basename(t.dbFile)); const RS = readsSourceFor(dbPath); if (!RS) return { error: 'no .reads sidecar' }
  const dir = distillFor(dbPath); const dist = t.dist ?? (dir ? openDistill(dir) : null)
  const seqOf = (ids: number[]) => { const m = isIdentity(t) && dist ? dist.seqByDense(ids) : null; if (m) return m
    const con = new Database(dbPath, { readonly: true }); const o = new Map<number, string>()
    try { for (let i = 0; i < ids.length; i += 400) { checkCancel(); const ch = ids.slice(i, i + 400); for (const [lid, s] of con.prepare(`SELECT leaf_id, seq FROM leaf_seq WHERE leaf_id IN (${ch.map(() => '?').join(',')})`).raw().all(...ch) as any[][]) o.set(Number(lid), typeof s === 'string' ? s : Buffer.from(s).toString('latin1')) } } finally { con.close() }
    return o }
  return readTally(RS, seqOf, segs, ncol, samples)
}
// 合意の並び（python 版の _order_array と同じ）: 錨は x_of_dense、錨でない葉は x_fill
function orderArray(t: Trav): Float64Array | null {
  const c = (t as any).__order; if (c !== undefined) return c
  if (!ensureCols(t)) { (t as any).__order = null; return null }
  const X = t.xOfDense!; const group = path.basename(t.dbFile)
  const e = sharedArray(group + ':' + t.mtime + ':order', group, alloc => { const XF = xfillOf(t)
    const o = new Float64Array(alloc(X.length * 8)); for (let i = 0; i < X.length; i++) { const x = X[i]; o[i] = x < 0 && XF && i < XF.length && XF[i] >= 0 ? XF[i] : x }
    return { sab: o.buffer as SharedArrayBuffer, meta: {} } })
  const o = e ? new Float64Array(e.sab) : null
  ;(t as any).__order = o; return o
}
export function travMsa(t: Trav, req: any, opt: { label?: string; flank?: number; cap?: number | null; maxLeaves?: number | null; maxTokens?: number; raw?: boolean }): any {
  const xw = Array.isArray(req?.xwin) && req.xwin.length === 2 ? [Math.floor(Number(req.xwin[0])), Math.floor(Number(req.xwin[1]))] : null
  // 12-18: 窓の端を対立の列の端に揃える（端が 2 つの対立の x の間に落ちると、片方の対立だけが窓に入って列が割れた）
  if (xw && Number.isFinite(xw[0]) && Number.isFinite(xw[1]) && xw[1] >= xw[0]) { const sp = colSpans(t, xw[0], xw[1]); if (sp) { const i0 = xw[0] - sp.base, i1 = xw[1] - sp.base; if (i0 >= 0 && i0 < sp.lo.length) xw[0] = sp.lo[i0]; if (i1 >= 0 && i1 < sp.hi.length) xw[1] = sp.hi[i1] } }
  if (xw && t.tx && t.xt && (isIdentity(t) || process.env.AMIPA_MSA_TILES_NONIDENT !== '0') && Number.isFinite(xw[0]) && Number.isFinite(xw[1]) && xw[1] >= xw[0]) {
    const o = travMsaX(t, req, opt, xw[0], xw[1]); if (o) return o
  }
  if (!ensureCols(t)) return { error: 'distill か x_of_dense が無い' }
  const reads = req && req.reads ? readsSourceFor(path.join(getDbDir(), path.basename(t.dbFile))) : null
  return bubbleMsaRanges({ dbFile: t.dbFile, dist: t.dist!, idOf: idOf(t), denseOf: denseOf(t), order: orderArray(t), reads }, req, opt)
}

// demo-workers（11-26）: この isolate が抱える DB ごとの状態の大きさ（/api/admin/mem 用）。配列は byteLength、メモリに読んだサイドカーはファイルの大きさ
const abBytes = (a: any) => (a && typeof a.byteLength === 'number' ? a.byteLength : 0)
function deepBytes(o: any, depth = 4, seen = new Set<any>()): number {
  if (!o || typeof o !== 'object' || seen.has(o)) return 0; seen.add(o)
  const n = abBytes(o); if (n) return n
  if (depth <= 0) return 0
  let s = 0; const vals = o instanceof Map ? [...o.values()] : Array.isArray(o) ? (o.length > 2000 ? [] : o) : Object.values(o)
  for (const v of vals) s += deepBytes(v, depth - 1, seen)
  return s
}
export function travMemReport(): any[] {
  const out: any[] = []
  const g: Record<string, number> = {}; for (const [k, v] of gdensCache) { const n = deepBytes(v); if (n >= 1e6) g[k.slice(-60)] = n }
  if (Object.keys(g).length) out.push({ db: '(gdensCache)', arrays: g, sidecarInMem: {}, xtilesCache: 0 })
  try { const lod = linlodCacheBytes(); if (lod) out.push({ db: '(linlod)', arrays: lod, sidecarInMem: {}, xtilesCache: 0 }) } catch { /* */ }
  for (const [f, t] of cache) {
    const d: any = t.dist || null
    const inMem = (file: string | null | undefined) => { try { return file && SIDECAR_MEM_MAX && fs.statSync(file).size <= SIDECAR_MEM_MAX ? fs.statSync(file).size : 0 } catch { return 0 } }
    const gp = (() => { try { return genesPathOf(t) } catch { return null } })()
    const arrays: Record<string, number> = {}
    for (const [k, v] of Object.entries(t as any)) { const n = abBytes(v); if (n >= 1e6) arrays[k] = n }   // 配列の欄（__dox など後から付く物も）
    for (const [k, v] of Object.entries((t.tx as any) || {})) { const n = abBytes(v); if (n >= 1e6) arrays['tx.' + k] = n }
    out.push({ db: path.basename(t.dbFile), arrays,
      distill: d && typeof d.memBytes === 'function' ? d.memBytes() : null,
      sidecarInMem: { trav: inMem(f), genes: t.genesDb ? inMem(gp) : 0, refx: (t as any).__refx ? inMem(f.replace(/\.trav$/, '.refx')) : 0 },
      xtilesCache: t.xt ? t.xt.cacheBytes : 0 })
  }
  return out
}
