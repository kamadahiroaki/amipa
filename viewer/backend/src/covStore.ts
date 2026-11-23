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
class ContigResolver {
  private iv = new Map<number, { lo: Float64Array; c: Int32Array }>()
  private ex = new Map<number, number[]>()
  constructor(private d: Database, haps: Iterable<number>, rowids: number[], xs?: Map<number, Buffer | null>) {
    if (!rowids.length) return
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
        lo.push(r.lo); c.push(r.contig)
      }
      this.iv.set(h, { lo: Float64Array.from(lo), c: Int32Array.from(c) })
    }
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

// ── 厳密判定（選択と交差するか）──────────────────────────────────────────────
function hapsHit(cr: ContigResolver | null, rowidForContig: number | null, haps: number[], plan: CovPlan, endB?: number | null): boolean {
  for (const h of haps) if (plan.full.has(h)) return true
  if (plan.partial.size === 0 || rowidForContig == null || !cr) return false
  for (const h of haps) {
    const sel = plan.partial.get(h); if (!sel) continue
    const ca = cr.at(rowidForContig, h)
    if (endB == null) { if (ca.some(c => sel.has(c))) return true; continue }
    // 辺: 両端で同じ contig が通る（以前の辺の contig 列と同じ意味の近似。同じ hap が 2 本で両端を跨ぐ稀な場合だけ違う）
    const cb = cr.at(endB, h)
    if (ca.some(c => sel.has(c) && cb.includes(c))) return true
  }
  return false
}

/** ノードの厳密判定（hapcov1）。rowids のうち選択と交差するもの */
export function hapcovFilterNodes(d: Database, rowids: number[], ranges: [number, number][]): Set<number> {
  const keep = new Set<number>(); if (!rowids.length) return keep
  const plan = covPlan(d, ranges); const H = covNHap(d)
  const CH = 900
  const all: { k: number; haps: number[] }[] = []; const xs = new Map<number, Buffer | null>()
  for (let i = 0; i < rowids.length; i += CH) {
    const chunk = rowids.slice(i, i + CH)
    const rows = d.prepare(`SELECT node_rowid AS k, hs, x FROM nc.ncov WHERE node_rowid IN (${chunk.map(() => '?').join(',')})`).all(...chunk) as { k: number; hs: Buffer; x: Buffer | null }[]
    for (const r of rows) { all.push({ k: r.k, haps: decodeHs(r.hs, H) }); if (r.x) xs.set(r.k, r.x) }
  }
  // 部分選択の hap が通る行だけ contig を引く（まとめて）
  const need = plan.partial.size ? all.filter(r => !r.haps.some(h => plan.full.has(h)) && r.haps.some(h => plan.partial.has(h))).map(r => r.k) : []
  const cr = need.length ? new ContigResolver(d, plan.partial.keys(), need, xs) : null
  for (const r of all) if (hapsHit(cr, r.k, r.haps, plan)) keep.add(r.k)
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
                                  ends?: Map<number, [number, number]>, nodeHs?: Map<number, number[]>,
                                  nodeXs?: Map<number, Buffer | null>): Set<number> {
  const keep = new Set<number>(); if (!eids.length) return keep
  const en = ends ?? edgeEnds(d, eids)
  const plan = covPlan(d, ranges)
  const xs = new Map<number, Buffer | null>(nodeXs ?? [])
  const sets = edgeHapSets(d, eids, en, nodeHs, xs)
  let cr: ContigResolver | null = null
  if (plan.partial.size) {
    const need: number[] = []
    for (const id of eids) {
      const s = sets.get(id); const e = en.get(id)
      if (s && e && !s.some(h => plan.full.has(h)) && s.some(h => plan.partial.has(h))) need.push(e[0], e[1])
    }
    // 端点の x は edgeHapSets で読んだもの（＋呼び手が渡したもの）。nodeHs で渡されて読まなかった端点は x が無い → その分だけ引く
    if (need.length) cr = new ContigResolver(d, plan.partial.keys(), need, need.every(n => xs.has(n)) ? xs : undefined)
  }
  for (const id of eids) {
    const s = sets.get(id); if (!s || !s.length) continue
    const e = en.get(id)
    if (hapsHit(cr, e ? e[0] : null, s, plan, e ? e[1] : null)) keep.add(id)
  }
  return keep
}

/** θ の帯（hapcov1）: 行ごとに、選択の contig レンジ [lo,hi] に掛かる hap の q の最大（-1 = 通らない）。
 *  hap の contig を全部選んだ hap はそのまま、一部だけ選んだ hap はその contig がノードを通るときだけ数える（q は hap の値＝その hap の contig の q の最大） */
export function hapcovRibbonBest(d: Database, rows: { id: number; haps: number[]; q: Buffer | null; x?: Buffer | null }[], lo: number, hi: number): Map<number, number> {
  const plan = covPlan(d, [[lo, hi]]); const out = new Map<number, number>()
  const pend: { r: typeof rows[number]; best: number }[] = []
  for (const r of rows) {
    let best = -1, part = false
    for (const h of r.haps) {
      if (plan.full.has(h)) { const q = qOfHap(r.q, h); if (q > best) best = q }
      else if (plan.partial.has(h)) part = true
    }
    out.set(r.id, best)
    if (part) pend.push({ r, best })
  }
  if (pend.length) {
    const cr = new ContigResolver(d, plan.partial.keys(), pend.map(p => p.r.id), new Map(pend.map(p => [p.r.id, p.r.x ?? null])))
    for (const { r, best } of pend) {
      let b = best
      for (const h of r.haps) {
        const sel = plan.partial.get(h); if (!sel) continue
        const q = qOfHap(r.q, h); if (q <= b) continue
        if (cr.at(r.id, h).some(c => sel.has(c))) b = q
      }
      out.set(r.id, b)
    }
  }
  return out
}
