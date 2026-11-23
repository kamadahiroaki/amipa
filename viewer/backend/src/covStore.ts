// 被覆（どの hap・contig がノード・辺を通るか）の読み手を、形の違いを吸収して 1 か所に（11-22 seqio next）。
//
// 形は db_meta.cov_format で決まる（DB ごとに 1 回だけ判定）:
//   'f0'      … 本体の node_contig_cov(node_rowid, blob=[u32 n][n×u32 contig][n×u8 q], hb)・edge_contig_cov（以前の形）
//   'hapcov1' … サイドカー `<db>.ncov`（nc として ATTACH）・`<db>.ecov`（ec）。emit_core/src/hapcov.rs が書く:
//       nc.ncov(node_rowid PK, hb, hs, q, x) hs = hap 集合（先頭 1 B が形: 0 u16 配列／1 補集合／2 bitset／3 全 hap）
//                                           q  = hap ごとの cov。NULL＝全部 255、それ以外は [最頻値 u8][(hap u16, q u8)…]
//       nc.nctg(hap, lo, contig)            hap ごとに rowid の順で主 contig（その hap の最小の contig）が替わる所
//                                           x  = 同じ hap の 2 本目以降の contig（u32 LE の列、無ければ NULL。11-22 (b)）
//       ec.ecov(edge_rowid PK, hs)          辺の hap 集合が両端ノードの hap 集合の積と違う辺だけ
//   null      … 被覆が無い DB
// 新しい形は行が細い（v2 で 1 行 2 KB → 平均 30 B）。読みの回数は以前と同じか少なく、増えるのは
//   ・コンティグ単位の選択（hap の一部の contig だけ）のときの区間表の点引き（行 × 部分選択の hap）
//   ・辺の hap 集合を両端から作るときの、両端ノードの行（画面内なら既に読んだ行）と ecov の点引き
import type { Database } from 'better-sqlite3'
import fs from 'fs'
import path from 'path'
import { openAnc, ancOf, ancSlice, ancCode } from './anc'
import { openDistill, type Distill } from './distill'

export type CovKind = 'hapcov1' | 'f0' | null

const kindCache = new WeakMap<object, CovKind>()
export function covKind(d: Database): CovKind {
  const hit = kindCache.get(d)
  if (hit !== undefined) return hit
  let k: CovKind = null
  try {
    const v = (d.prepare("SELECT value FROM db_meta WHERE key='cov_format'").get() as { value?: string } | undefined)?.value
    if (v === 'hapcov1') {
      k = d.prepare("SELECT 1 FROM pragma_database_list WHERE name='nc'").get() ? 'hapcov1' : null
      if (!k) console.warn('cov_format=hapcov1 だが <db>.ncov が ATTACH されていない（被覆の機能は無効）')
    }
  } catch { /* db_meta 無し */ }
  if (k === null) {
    try { if (d.prepare("SELECT 1 FROM sqlite_master WHERE type='table' AND name='node_contig_cov'").get()) k = 'f0' } catch { /* */ }
  }
  kindCache.set(d, k)
  return k
}
/** 辺の被覆があるか（f0 なら edge_contig_cov、hapcov1 なら ec.ecov） */
export function hasEdgeCov(d: Database): boolean {
  const k = covKind(d)
  if (k === 'hapcov1') { try { return !!d.prepare("SELECT 1 FROM pragma_database_list WHERE name='ec'").get() } catch { return false } }
  if (k === 'f0') { try { return !!d.prepare("SELECT 1 FROM sqlite_master WHERE type='table' AND name='edge_contig_cov'").get() } catch { return false } }
  return false
}

// contig_id → hap_id（distinct (sample, haplotype) を contig_id 昇順で採番。hapidx.contigToHap と同じ）
const c2hCache = new WeakMap<object, Int32Array>()
export function covContigToHap(d: Database): Int32Array {
  const c = c2hCache.get(d); if (c) return c
  const rows = d.prepare('SELECT contig_id, sample, haplotype FROM contig_dict ORDER BY contig_id').all() as { contig_id: number; sample: string; haplotype: string }[]
  let maxId = -1; for (const r of rows) if (r.contig_id > maxId) maxId = r.contig_id
  const arr = new Int32Array(maxId + 1); let last: string | null = null, hid = -1
  for (const r of rows) { const key = (r.sample ?? '') + '\x01' + (r.haplotype ?? ''); if (key !== last) { hid++; last = key } arr[r.contig_id] = hid }
  c2hCache.set(d, arr); return arr
}

const nHapCache = new WeakMap<object, number>()
export function covNHap(d: Database): number {
  const c = nHapCache.get(d); if (c != null) return c
  let n = 0
  try { n = Number((d.prepare("SELECT value FROM nc.meta WHERE key='n_hap'").get() as { value: string }).value) || 0 } catch { /* */ }
  if (!n) { const a = covContigToHap(d); for (let i = 0; i < a.length; i++) if (a[i] + 1 > n) n = a[i] + 1 }
  nHapCache.set(d, n); return n
}

/** hs を hap の昇順列に */
export function decodeHs(b: Buffer | null | undefined, H: number): number[] {
  const out: number[] = []
  if (!b || b.length === 0) return out
  const t = b[0]
  if (t === 0) { for (let o = 1; o + 1 < b.length; o += 2) out.push(b[o] | (b[o + 1] << 8)) }
  else if (t === 1) {
    const n = (b.length - 1) >> 1; let j = 0
    for (let x = 0; x < H; x++) { if (j < n && (b[1 + 2 * j] | (b[2 + 2 * j] << 8)) === x) { j++; continue } out.push(x) }
  } else if (t === 2) {
    for (let i = 1; i < b.length; i++) { let v = b[i]; while (v) { const tz = 31 - Math.clz32(v & -v); const x = (i - 1) * 8 + tz; if (x < H) out.push(x); v &= v - 1 } }
  } else if (t === 3) { for (let x = 0; x < H; x++) out.push(x) }
  return out
}
/** hs を復号せずに hap h が入るかを見る（11-24）。0 = u16 昇順配列（二分探索）、1 = 補集合（二分探索して無ければ入る）、2 = bitset、3 = 全 hap。
 *  選んだ hap が少ないとき、行の hap 集合（上の層で 400 余り）を丸ごと復号するより桁で安い */
export function hsHas(b: Buffer | null | undefined, h: number, H: number): boolean {
  if (!b || b.length === 0 || h < 0 || h >= H) return false
  const t = b[0]
  if (t === 3) return true
  if (t === 2) { const i = 1 + (h >> 3); return i < b.length && (b[i] & (1 << (h & 7))) !== 0 }
  const n = (b.length - 1) >> 1; let a = 0, e = n
  while (a < e) { const m = (a + e) >> 1; const v = b[1 + 2 * m] | (b[2 + 2 * m] << 8); if (v < h) a = m + 1; else e = m }
  const found = a < n && (b[1 + 2 * a] | (b[2 + 2 * a] << 8)) === h
  return t === 0 ? found : t === 1 ? !found : false
}
/** q blob から hap の cov（0..255）。NULL は全部 255 */
export function qOfHap(q: Buffer | null | undefined, hap: number): number {
  if (!q || q.length === 0) return 255
  for (let o = 1; o + 2 < q.length + 0; o += 3) if ((q[o] | (q[o + 1] << 8)) === hap) return q[o + 2]
  return q[0]
}

function sortedIntersect(a: number[], b: number[]): number[] {
  const out: number[] = []; let i = 0, j = 0
  while (i < a.length && j < b.length) { if (a[i] < b[j]) i++; else if (a[i] > b[j]) j++; else { out.push(a[i]); i++; j++ } }
  return out
}

// ── 選択（contig_id のレンジ列）を hap の単位に ──────────────────────────────
export interface CovPlan {
  /** hap の contig を全部選んでいる hap（hap 集合だけで判定できる） */
  full: Set<number>
  /** hap の contig を一部だけ選んでいる hap → 選んだ contig */
  partial: Map<number, Set<number>>
}
const hapSizeCache = new WeakMap<object, Int32Array>()
export function covPlan(d: Database, ranges: [number, number][]): CovPlan {
  const c2h = covContigToHap(d)
  let cnt = hapSizeCache.get(d)
  if (!cnt) { let m = -1; for (let i = 0; i < c2h.length; i++) if (c2h[i] > m) m = c2h[i]; cnt = new Int32Array(m + 1); for (let i = 0; i < c2h.length; i++) cnt[c2h[i]]++; hapSizeCache.set(d, cnt) }
  const picked = new Map<number, Set<number>>()
  for (const [lo, hi] of ranges) {
    const a = Math.max(0, lo), b = Math.min(c2h.length - 1, hi)
    for (let c = a; c <= b; c++) { const h = c2h[c]; let s = picked.get(h); if (!s) { s = new Set(); picked.set(h, s) } s.add(c) }
  }
  const full = new Set<number>(), partial = new Map<number, Set<number>>()
  for (const [h, s] of picked) { if (s.size >= (cnt[h] ?? 0)) full.add(h); else partial.set(h, s) }
  return { full, partial }
}

// ── (node, hap) → contig ─────────────────────────────────────────────────────
const stmtCache = new WeakMap<object, { prim: any }>()
function stmts(d: Database) {
  let s = stmtCache.get(d)
  if (!s) {
    s = { prim: d.prepare('SELECT contig FROM nc.nctg WHERE hap = ? AND lo <= ? ORDER BY lo DESC LIMIT 1') }
    stmtCache.set(d, s)
  }
  return s
}
/** ncov.x（u32 LE の列）を contig の列に */
export function decodeX(x: Buffer | null | undefined): number[] {
  const out: number[] = []
  if (x) for (let o = 0; o + 3 < x.length; o += 4) out.push(x.readUInt32LE(o))
  return out
}
/** ノードを通る contig の全部（昇順）。/node_paths 用（1 ノード） */
export function nodeContigs(d: Database, rowid: number): number[] {
  const k = covKind(d)
  if (k === 'hapcov1') {
    const r = d.prepare('SELECT hs, x FROM nc.ncov WHERE node_rowid = ?').get(rowid) as { hs: Buffer; x: Buffer | null } | undefined
    if (!r) return []
    const H = covNHap(d); const haps = decodeHs(r.hs, H)
    const ex = decodeX(r.x)
    const s = stmts(d); const out: number[] = []
    for (const h of haps) { const p = s.prim.get(h, rowid) as { contig: number } | undefined; if (p) out.push(p.contig) }
    out.push(...ex)
    return out.sort((a, b) => a - b)
  }
  return []
}
/** ノードを通る hap（昇順）。hapcov1 のみ */
export function nodeHapsFromHs(d: Database, hs: Buffer | null | undefined): number[] { return decodeHs(hs, covNHap(d)) }

// ── 部分選択の hap の contig を、要求ごとにまとめて引く ────────────────────────
// 行ごとに区間表を点引きすると、画面の行数ぶんの問い合わせになる（v2 chr20 でコンティグ選択が以前の 1.5〜3 倍遅かった）。
// 部分選択の hap ごとに、対象の rowid を近いものどうしの塊に分け、塊ごとに掛かる区間を 1 回で取る（塊の間の区間は読まない。
//   WG の GRCh38 のように区間の多い hap で、画面の行の rowid が層の中で散っていても読む量が増えない）。
// 2 本目以降の contig は ncov の行の x（呼び手が行と一緒に読んだもの。無ければ rowid の IN で塊ごとに 1 回）
const CLUSTER_GAP = 4096, CLUSTER_MAX = 64
const PROF = process.env.AMIPA_COV_PROF === '1'
const now = () => Number(process.hrtime.bigint()) / 1e6
class ContigResolver {
  private iv = new Map<number, { lo: Float64Array; c: Int32Array }>()
  private ex = new Map<number, number[]>()
  constructor(private d: Database, haps: Iterable<number>, rowids: number[], xs?: Map<number, Buffer | null>) {
    if (!rowids.length) return
    const t0 = PROF ? now() : 0; let nivr = 0
    const u = [...new Set(rowids)].sort((a, b) => a - b)
    // rowid の塊（隙間 CLUSTER_GAP 以下でつなぐ。塊が多すぎれば隙間の小さい所から順に併せる）
    let cl: [number, number][] = []
    for (const r of u) { const l = cl[cl.length - 1]; if (l && r - l[1] <= CLUSTER_GAP) l[1] = r; else cl.push([r, r]) }
    while (cl.length > CLUSTER_MAX) {
      let bi = 0, bg = Infinity
      for (let i = 0; i + 1 < cl.length; i++) { const g = cl[i + 1][0] - cl[i][1]; if (g < bg) { bg = g; bi = i } }
      cl[bi][1] = cl[bi + 1][1]; cl.splice(bi + 1, 1)
    }
    // ★better-sqlite3 は番号付きの ?1 を同じ番号で 2 回使うと引数の数を数え違える（Too many parameter values）。? を並べて同じ値を渡す
    const st = d.prepare(`SELECT lo, contig FROM nc.nctg WHERE hap = ?
      AND lo >= COALESCE((SELECT MAX(lo) FROM nc.nctg WHERE hap = ? AND lo <= ?), ?) AND lo <= ? ORDER BY lo`)
    for (const h of haps) {
      const lo: number[] = [], c: number[] = []
      for (const [a, b] of cl) for (const r of st.all(h, h, a, a, b) as { lo: number; contig: number }[]) {
        if (lo.length && r.lo <= lo[lo.length - 1]) continue     // 塊の境目で同じ区間を 2 回取ったもの
        lo.push(r.lo); c.push(r.contig); nivr++
      }
      this.iv.set(h, { lo: Float64Array.from(lo), c: Int32Array.from(c) })
    }
    if (PROF) console.error(`[cov-prof] resolver rows=${u.length} clusters=${cl.length} interval_rows=${nivr} ${(now() - t0).toFixed(1)}ms`)
    if (xs) { for (const r of u) { const x = xs.get(r); if (x) this.ex.set(r, decodeX(x)) } }
    else {
      const CH = 900
      for (let i = 0; i < u.length; i += CH) {
        const chunk = u.slice(i, i + CH)
        for (const r of d.prepare(`SELECT node_rowid AS k, x FROM nc.ncov WHERE node_rowid IN (${chunk.map(() => '?').join(',')}) AND x IS NOT NULL`).all(...chunk) as { k: number; x: Buffer }[])
          this.ex.set(r.k, decodeX(r.x))
      }
    }
  }
  /** ノードで hap が通る contig（hap がノードを通ると分かっているとき） */
  at(rowid: number, hap: number): number[] {
    const out: number[] = []
    const t = this.iv.get(hap)
    if (t && t.lo.length) {
      let a = 0, b = t.lo.length                    // lo ≤ rowid の最後
      while (a < b) { const m = (a + b) >> 1; if (t.lo[m] <= rowid) a = m + 1; else b = m }
      if (a > 0) out.push(t.c[a - 1])
    }
    const ex = this.ex.get(rowid)
    if (ex) { const c2h = covContigToHap(this.d); for (const c of ex) if (c < c2h.length && c2h[c] === hap) out.push(c) }
    return out
  }
}


// ── 部分選択の hap の contig を .anc で（11-24、§11.5 案 (a)）─────────────────
// 区間表（nctg）と ncov.x を要求ごとに引く代わりに、選んだ contig のトークン（distill の p_tok、葉の番号の列）を
// 葉 → 層 L の祖先の配列（<db>.anc）で層 L のノードに写し、対象の行に当たったものを「その contig が通る」とする。
// コンティグ単位のリボン（paths.ts ribbonByContigs）・/route と同じ経路。被覆の表の (node, contig) と同じ集合になる
// （層 L のノードを contig が通る ⇔ その contig のパスの葉のどれかの祖先がそのノード）。
// 読みは選んだ contig のトークン（連続 1 回）と .anc の層 L の範囲（連続 1 回）。行の数・hap の区間の数に依らないが、contig の長さに比例する。
// dense_identity でない DB は id_map の範囲も 1 回読む。
// 使えない（.anc・distill が無い、トークンが ANC_MAX_TOK を超える、名前が n/G/S でない）ときは null → 区間表で引く
interface Member { at(rowid: number, hap: number): number[] }
const ANC_ON = (process.env.AMIPA_COV_ANC ?? '1') !== '0'
// トークンの数の上限。写すのは 1 トークン約 0.1 µs（v2 chr20 の 185 万トークンの contig で 1 要求 200〜300 ms、warm）で、
//   区間表（hs を復号せずに選んだ hap だけ探す形で 1〜5 ms）より遅くなる。短い contig（全ゲノムの GRCh38 の断片・デコイなど、
//   hap の区間が多く区間表が重いもの）だけ .anc で引く
const ANC_MAX_TOK = (() => { const v = Number(process.env.AMIPA_COV_ANC_MAX_TOK); return Number.isFinite(v) && v >= 0 ? v : 100_000 })()
/** 呼び手が既に持っている行の名前（rowid → node_name）と層。無い行は nodes から引く */
export interface NameHint { layer: number; names: Map<number, string> }
const distDirCache = new Map<string, string | null>()
function distillDirOf(dbPath: string): string | null {
  if (distDirCache.has(dbPath)) return distDirCache.get(dbPath)!
  const cands = [dbPath + '.distill']; try { const rp = fs.realpathSync(dbPath); if (rp !== dbPath) cands.push(rp + '.distill') } catch { /* */ }
  const f = cands.find(c => { try { return fs.existsSync(path.join(c, 'p_tok.npy')) } catch { return false } }) ?? null
  distDirCache.set(dbPath, f); return f
}
const pidsCache = new WeakMap<Distill, Map<string, number[]>>()
function pidsByName(dist: Distill): Map<string, number[]> {
  let m = pidsCache.get(dist)
  if (!m) { m = new Map(); dist.names.forEach((nm, i) => { let a = m!.get(nm); if (!a) { a = []; m!.set(nm, a) } a.push(i) }); pidsCache.set(dist, m) }
  return m
}
class AncMember implements Member {
  constructor(private c2h: Int32Array, private hit: Map<number, number[]>) {}
  at(rowid: number, hap: number): number[] { const h = this.hit.get(rowid); return h ? h.filter(c => this.c2h[c] === hap) : [] }
  /** 選んだ contig のどれかが通るか */
  any(rowid: number): boolean { return this.hit.has(rowid) }
  contigs(rowid: number): number[] { return this.hit.get(rowid) ?? [] }
}
function ancMember(d: Database, plan: CovPlan, rowids: number[], hint?: NameHint): AncMember | null {
  if (!ANC_ON || !ANC_MAX_TOK || !plan.partial.size) return null
  const dbPath = (d as unknown as { name?: string }).name; if (!dbPath) return null
  const A = openAnc(dbPath); if (!A) return null
  const dir = distillDirOf(dbPath); if (!dir) return null
  let dist: Distill; try { dist = openDistill(dir) } catch { return null }
  const ident = dist.identity()
  const contigs: number[] = []; for (const s of plan.partial.values()) for (const c of s) contigs.push(c)
  const keyOf = new Map<number, string>(); const CH = 900
  for (let i = 0; i < contigs.length; i += CH) {
    const ch = contigs.slice(i, i + CH)
    for (const r of d.prepare(`SELECT contig_id AS c, key FROM contig_dict WHERE contig_id IN (${ch.map(() => '?').join(',')})`).all(...ch) as { c: number; key: string }[]) keyOf.set(r.c, r.key)
  }
  const pmap = pidsByName(dist); const work: [number, number][] = []; let tot = 0
  for (const c of contigs) {
    const k = keyOf.get(c); const ps = k == null ? undefined : pmap.get(k); if (!ps) return null   // パスが見つからない contig は区間表に任せる
    for (const p of ps) { work.push([c, p]); tot += dist.ntok(p) }
  }
  if (tot > ANC_MAX_TOK) return null
  // 対象の行 → (層, 名前の符号)
  const u = [...new Set(rowids)]; const byLayer = new Map<number, Map<number, number>>()
  const put = (rid: number, L: number, nm: string): boolean => { const code = ancCode(nm); if (code < 0) return false
    let m = byLayer.get(L); if (!m) { m = new Map(); byLayer.set(L, m) } m.set(code, rid); return true }
  const miss: number[] = []
  for (const r of u) { const nm = hint?.names.get(r); if (nm != null) { if (!put(r, hint!.layer, nm)) return null } else miss.push(r) }
  for (let i = 0; i < miss.length; i += CH) {
    const ch = miss.slice(i, i + CH)
    for (const r of d.prepare(`SELECT rowid AS k, node_name AS nm, layer_index AS L FROM nodes WHERE rowid IN (${ch.map(() => '?').join(',')})`).all(...ch) as { k: number; nm: string; L: number }[])
      if (!put(r.k, r.L, r.nm)) return null
  }
  const hit = new Map<number, number[]>()
  const mark = (rid: number, c: number) => { const a = hit.get(rid); if (!a) hit.set(rid, [c]); else if (a[a.length - 1] !== c && !a.includes(c)) a.push(c) }
  for (const [c, p] of work) {
    const nt = dist.ntok(p); if (!nt) continue
    let tok = dist.read(p, 0, nt)
    let lo = Infinity, hi = -1; for (let i = 0; i < nt; i++) { const t = tok[i]; if (t < lo) lo = t; if (t > hi) hi = t }
    if (!ident) {   // dense → 元の id（.anc の添字・葉の名前 n<id> は元の id）。dense の範囲の id_map を 1 回で読む
      if (hi - lo > 64_000_000) return null
      const im = dist.idMapRange(lo, hi); if (!im) return null
      const g = new Float64Array(nt); let glo = Infinity, ghi = -1
      for (let i = 0; i < nt; i++) { const v = im[tok[i] - lo]; g[i] = v; if (v < glo) glo = v; if (v > ghi) ghi = v }
      tok = g; lo = glo; hi = ghi
    }
    for (const [L, byCode] of byLayer) {
      if (L >= A.maxlayer) { for (let i = 0; i < nt; i++) { const r = byCode.get(tok[i]); if (r !== undefined) mark(r, c) } continue }
      if (hi - lo <= 8_000_000) {
        const aS = ancSlice(A, L, lo, hi); if (!aS) continue
        for (let i = 0; i < nt; i++) { const v = aS[tok[i] - lo]; if (v === 0xFFFFFFFF) continue; const r = byCode.get(v); if (r !== undefined) mark(r, c) }
      } else {
        const am = ancOf(A, L, tok as unknown as number[])
        for (let i = 0; i < nt; i++) { const v = am.get(tok[i]); if (v === undefined) continue; const r = byCode.get(v); if (r !== undefined) mark(r, c) }
      }
    }
  }
  return new AncMember(covContigToHap(d), hit)
}

// ── 厳密判定（選択と交差するか）──────────────────────────────────────────────
/** hap の一部だけの選択（全部選んだ hap が無い）で .anc が使えるとき、rowids のうち選んだ contig が通るもの。使えなければ null */
export function hapcovPartialHits(d: Database, ranges: [number, number][], rowids: number[], hint?: NameHint): Set<number> | null {
  const plan = covPlan(d, ranges); if (plan.full.size || !plan.partial.size) return null
  const am = ancMember(d, plan, rowids, hint); if (!am) return null
  return new Set(rowids.filter(r => am.any(r)))
}

/** ノードの厳密判定（hapcov1）。rowids のうち選択と交差するもの */
export function hapcovFilterNodes(d: Database, rowids: number[], ranges: [number, number][], hint?: NameHint): Set<number> {
  const keep = new Set<number>(); if (!rowids.length) return keep
  const t0 = PROF ? now() : 0
  const plan = covPlan(d, ranges); const H = covNHap(d)
  // hap の一部だけの選択（全部選んだ hap が無い）: .anc だけで決まる。ncov を読まない
  if (plan.full.size === 0 && plan.partial.size) {
    const am = ancMember(d, plan, rowids, hint)
    if (am) { for (const r of rowids) if (am.any(r)) keep.add(r)
      if (PROF) console.error(`[cov-prof] nodes(anc) rowids=${rowids.length} ${(now() - t0).toFixed(1)}ms keep=${keep.size}`)
      return keep }
  }
  // hs は丸ごと復号せず、選んだ hap だけを探す（hsHas）
  const CH = 900; const full = [...plan.full], part = [...plan.partial.keys()]
  const pend: { k: number; hp: number[] }[] = []; const xs = new Map<number, Buffer | null>()
  for (let i = 0; i < rowids.length; i += CH) {
    const chunk = rowids.slice(i, i + CH)
    const rows = d.prepare(`SELECT node_rowid AS k, hs, x FROM nc.ncov WHERE node_rowid IN (${chunk.map(() => '?').join(',')})`).all(...chunk) as { k: number; hs: Buffer; x: Buffer | null }[]
    for (const r of rows) {
      if (full.some(h => hsHas(r.hs, h, H))) { keep.add(r.k); continue }
      if (!part.length) continue
      const hp = part.filter(h => hsHas(r.hs, h, H)); if (hp.length) { pend.push({ k: r.k, hp }); if (r.x) xs.set(r.k, r.x) }
    }
  }
  // 部分選択の hap が通る行だけ contig を引く（まとめて）
  const need = pend.map(p => p.k)
  const t1 = PROF ? now() : 0
  const cr: Member | null = need.length ? (ancMember(d, plan, need, hint) ?? new ContigResolver(d, plan.partial.keys(), need, xs)) : null
  const t2 = PROF ? now() : 0
  if (cr) for (const { k, hp } of pend) if (hp.some(h => { const sel = plan.partial.get(h)!; return cr.at(k, h).some(c => sel.has(c)) })) keep.add(k)
  if (PROF) console.error(`[cov-prof] nodes rowids=${rowids.length} need=${need.length} read+decode=${(t1 - t0).toFixed(1)}ms resolver=${(t2 - t1).toFixed(1)}ms hits=${(now() - t2).toFixed(1)}ms keep=${keep.size}`)
  return keep
}

/** 辺の端点のノード rowid（edges を名前で nodes に引く）。tiled の行が src_id/tgt_id を持つときは使わない */
export function edgeEnds(d: Database, eids: number[]): Map<number, [number, number]> {
  const out = new Map<number, [number, number]>()
  const CH = 900
  for (let i = 0; i < eids.length; i += CH) {
    const chunk = eids.slice(i, i + CH)
    const rows = d.prepare(
      `SELECT e.rowid AS id, ns.rowid AS s, nt.rowid AS t FROM edges e
       JOIN nodes ns ON ns.layer_index = e.layer_index AND ns.node_name = e.source
       JOIN nodes nt ON nt.layer_index = e.layer_index AND nt.node_name = e.target
       WHERE e.rowid IN (${chunk.map(() => '?').join(',')})`).all(...chunk) as { id: number; s: number; t: number }[]
    for (const r of rows) out.set(r.id, [r.s, r.t])
  }
  return out
}

/** 辺の hap 集合（hapcov1）。ecov にあればそれ、無ければ両端ノードの hap 集合の積。nodeHs は既に読んだノードの hap 集合（無ければ引く） */
export function edgeHapSets(d: Database, eids: number[], ends: Map<number, [number, number]>,
                            nodeHs?: Map<number, number[]>, xsOut?: Map<number, Buffer | null>): Map<number, number[]> {
  const H = covNHap(d); const out = new Map<number, number[]>()
  const need = new Set<number>()
  for (const id of eids) { const e = ends.get(id); if (!e) continue; for (const n of e) if (!nodeHs?.has(n)) need.add(n) }
  const hs = new Map<number, number[]>(nodeHs ?? [])
  const nl = [...need]; const CH = 900
  for (let i = 0; i < nl.length; i += CH) {
    const chunk = nl.slice(i, i + CH)
    for (const r of d.prepare(`SELECT node_rowid AS k, hs, x FROM nc.ncov WHERE node_rowid IN (${chunk.map(() => '?').join(',')})`).all(...chunk) as { k: number; hs: Buffer; x: Buffer | null }[]) {
      hs.set(r.k, decodeHs(r.hs, H)); if (xsOut) xsOut.set(r.k, r.x)
    }
  }
  const exc = new Map<number, number[]>()
  if (hasEdgeCov(d)) {
    for (let i = 0; i < eids.length; i += CH) {
      const chunk = eids.slice(i, i + CH)
      for (const r of d.prepare(`SELECT edge_rowid AS k, hs FROM ec.ecov WHERE edge_rowid IN (${chunk.map(() => '?').join(',')})`).all(...chunk) as { k: number; hs: Buffer }[])
        exc.set(r.k, decodeHs(r.hs, H))
    }
  }
  for (const id of eids) {
    const x = exc.get(id); if (x) { out.set(id, x); continue }
    const e = ends.get(id); if (!e) continue
    out.set(id, sortedIntersect(hs.get(e[0]) ?? [], hs.get(e[1]) ?? []))
  }
  return out
}

/** 辺の厳密判定（hapcov1）。ends が無ければ edges から引く */
export function hapcovFilterEdges(d: Database, eids: number[], ranges: [number, number][],
                                  ends?: Map<number, [number, number]>, nodeHs?: Map<number, Buffer>,
                                  nodeXs?: Map<number, Buffer | null>, hint?: NameHint): Set<number> {
  const keep = new Set<number>(); if (!eids.length) return keep
  const en = ends ?? edgeEnds(d, eids)
  const plan = covPlan(d, ranges)
  // hap の一部だけの選択: 両端を同じ選んだ contig が通る辺（.anc）。辺の hap 集合が両端の積と違う辺（ecov にある辺）だけ、
  //   その contig の hap が辺の hap 集合に入るかも見る（積と同じ辺では、両端を通る hap は辺も通る）。ncov を読まない
  if (plan.full.size === 0 && plan.partial.size) {
    const t0 = PROF ? now() : 0
    const ends2: number[] = []; for (const id of eids) { const e = en.get(id); if (e) ends2.push(e[0], e[1]) }
    const am = ancMember(d, plan, ends2, hint)
    if (am) {
      const c2h = covContigToHap(d); const H = covNHap(d)
      const cand = eids.filter(id => { const e = en.get(id); return !!e && am.any(e[0]) && am.any(e[1]) })
      const exc = new Map<number, number[]>()
      if (cand.length && hasEdgeCov(d)) {
        const CH = 900
        for (let i = 0; i < cand.length; i += CH) {
          const chunk = cand.slice(i, i + CH)
          for (const r of d.prepare(`SELECT edge_rowid AS k, hs FROM ec.ecov WHERE edge_rowid IN (${chunk.map(() => '?').join(',')})`).all(...chunk) as { k: number; hs: Buffer }[])
            exc.set(r.k, decodeHs(r.hs, H))
        }
      }
      for (const id of cand) {
        const e = en.get(id)!; const cb = am.contigs(e[1]); const x = exc.get(id)
        if (am.contigs(e[0]).some(c => cb.includes(c) && (!x || x.includes(c2h[c])))) keep.add(id)
      }
      if (PROF) console.error(`[cov-prof] edges(anc) eids=${eids.length} cand=${cand.length} ${(now() - t0).toFixed(1)}ms keep=${keep.size}`)
      return keep
    }
  }
  // 辺の hap 集合を作らない。選んだ hap ごとに「ecov にあればその hs、無ければ両端の hs の両方」に入るかを見る（hsHas）
  const H = covNHap(d); const CH = 900
  const xs = new Map<number, Buffer | null>(nodeXs ?? [])
  const hsB = new Map<number, Buffer>(nodeHs ?? [])
  const needN = new Set<number>()
  for (const id of eids) { const e = en.get(id); if (!e) continue; for (const n of e) if (!hsB.has(n)) needN.add(n) }
  const nl = [...needN]
  for (let i = 0; i < nl.length; i += CH) {
    const chunk = nl.slice(i, i + CH)
    for (const r of d.prepare(`SELECT node_rowid AS k, hs, x FROM nc.ncov WHERE node_rowid IN (${chunk.map(() => '?').join(',')})`).all(...chunk) as { k: number; hs: Buffer; x: Buffer | null }[]) {
      hsB.set(r.k, r.hs); xs.set(r.k, r.x)
    }
  }
  const exc = new Map<number, Buffer>()
  if (hasEdgeCov(d)) {
    for (let i = 0; i < eids.length; i += CH) {
      const chunk = eids.slice(i, i + CH)
      for (const r of d.prepare(`SELECT edge_rowid AS k, hs FROM ec.ecov WHERE edge_rowid IN (${chunk.map(() => '?').join(',')})`).all(...chunk) as { k: number; hs: Buffer }[])
        exc.set(r.k, r.hs)
    }
  }
  const full = [...plan.full], part = [...plan.partial.keys()]
  const has = (id: number, e: [number, number], h: number) => { const x = exc.get(id); return x ? hsHas(x, h, H) : (hsHas(hsB.get(e[0]), h, H) && hsHas(hsB.get(e[1]), h, H)) }
  const pend: { id: number; e: [number, number]; hp: number[] }[] = []
  for (const id of eids) {
    const e = en.get(id); if (!e) continue
    if (full.some(h => has(id, e, h))) { keep.add(id); continue }
    if (!part.length) continue
    const hp = part.filter(h => has(id, e, h)); if (hp.length) pend.push({ id, e, hp })
  }
  if (pend.length) {
    const need: number[] = []; for (const p of pend) need.push(p.e[0], p.e[1])
    // 端点の x は上で読んだもの（＋呼び手が渡したもの）。nodeHs で渡されて読まなかった端点は x が無い → その分だけ引く
    const cr: Member = ancMember(d, plan, need, hint) ?? new ContigResolver(d, plan.partial.keys(), need, need.every(n => xs.has(n)) ? xs : undefined)
    // 両端で同じ contig が通る（以前の辺の contig 列と同じ意味の近似。同じ hap が 2 本で両端を跨ぐ稀な場合だけ違う）
    for (const { id, e, hp } of pend) if (hp.some(h => { const sel = plan.partial.get(h)!; const cb = cr.at(e[1], h); return cr.at(e[0], h).some(c => sel.has(c) && cb.includes(c)) })) keep.add(id)
  }
  return keep
}

/** θ の帯（hapcov1）: 行ごとに、選択の contig レンジ [lo,hi] に掛かる hap の q の最大（-1 = 通らない）。
 *  hap の contig を全部選んだ hap はそのまま、一部だけ選んだ hap はその contig がノードを通るときだけ数える（q は hap の値＝その hap の contig の q の最大） */
export function hapcovRibbonBest(d: Database, rows: { id: number; hs: Buffer; q: Buffer | null; x?: Buffer | null }[], lo: number, hi: number, hint?: NameHint): Map<number, number> {
  const plan = covPlan(d, [[lo, hi]]); const out = new Map<number, number>(); const H = covNHap(d)
  const full = [...plan.full], partK = [...plan.partial.keys()]
  const pend: { r: typeof rows[number]; best: number; hp: number[] }[] = []
  for (const r of rows) {
    // 選んだ hap だけを hs の中で探す（丸ごと復号しない）
    let best = -1
    for (const h of full) if (hsHas(r.hs, h, H)) { const q = qOfHap(r.q, h); if (q > best) best = q }
    out.set(r.id, best)
    if (partK.length) { const hp = partK.filter(h => hsHas(r.hs, h, H)); if (hp.length) pend.push({ r, best, hp }) }
  }
  if (pend.length) {
    const ids = pend.map(p => p.r.id)
    const cr: Member = ancMember(d, plan, ids, hint) ?? new ContigResolver(d, plan.partial.keys(), ids, new Map(pend.map(p => [p.r.id, p.r.x ?? null])))
    for (const { r, best, hp } of pend) {
      let b = best
      for (const h of hp) {
        const sel = plan.partial.get(h)!
        const q = qOfHap(r.q, h); if (q <= b) continue
        if (cr.at(r.id, h).some(c => sel.has(c))) b = q
      }
      out.set(r.id, b)
    }
  }
  return out
}
