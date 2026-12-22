// 塩基の段（Traversals パネルの「範囲」モードの MSA）。11-04 に viewer/scripts/bubble_msa.py の --ranges-stdin から移した。
//   python 版は常駐の別プロセスで、.trav の配列や distill を自分で読み直し、1 文字ずつのループ（全ゲノムの窓で warm 9 秒）だった。
//   ここは Traversals の worker の中で、読み込み済みの配列と distill の読み手を共有する。規則は python 版の各所の注記（日付つき）をそのまま移した。
//   出力は python 版と同じ JSON（tests: functions/travspeed の cmp_msa_ts）。ノードを選ぶモード（Bubble MSA パネル）は python 版に残す
import { splitPath } from './pathNames'
import type Database from 'better-sqlite3'
import { getDb } from './db'
import type { Distill } from './distill'
import { parseGafLine, type ReadsSource } from './msaReads'
import { msaNative, type RawObj } from './msaNative'

const HEAD = 7, TAIL = 3, MAX_ROWS = 600, MAX_COLS = 320
const COMP: Record<string, string> = { A: 'T', C: 'G', G: 'C', T: 'A', N: 'N', a: 't', c: 'g', g: 'c', t: 'a', n: 'n' }
const rcSlow = (s: string): string => { let o = ''; for (let i = s.length - 1; i >= 0; i--) { const c = s[i]; o += COMP[c] ?? c } return o }
// 11-27（linear-speed）: 1 バイトの文字だけの文字列はバイトの表で（結果は rcSlow と同じ。それ以外の文字を含めば rcSlow）
const COMPB = (() => { const t = new Uint8Array(256); for (let i = 0; i < 256; i++) t[i] = i; for (const [k, v] of Object.entries(COMP)) t[k.charCodeAt(0)] = v.charCodeAt(0); return t })()
export const rc = (s: string): string => { const n = s.length; if (n < 16) return rcSlow(s); const b = Buffer.allocUnsafe(n); for (let i = 0; i < n; i++) { const c = s.charCodeAt(n - 1 - i); if (c > 255) return rcSlow(s); b[i] = COMPB[c] } return b.toString('latin1') }
const idn = (n: string) => Number(n.slice(1))
// Python の値の並び（数・文字列・配列）
function cmpPy(a: any, b: any): number {
  if (Array.isArray(a) && Array.isArray(b)) { for (let i = 0; i < Math.min(a.length, b.length); i++) { const c = cmpPy(a[i], b[i]); if (c) return c } return a.length - b.length }
  if (typeof a === 'string' && typeof b === 'string') return a < b ? -1 : a > b ? 1 : 0
  if (typeof a === 'boolean') a = a ? 1 : 0; if (typeof b === 'boolean') b = b ? 1 : 0
  return a < b ? -1 : a > b ? 1 : 0
}
function bisectLeft(a: number[], x: number): number { let lo = 0, hi = a.length; while (lo < hi) { const m = (lo + hi) >> 1; if (a[m] < x) lo = m + 1; else hi = m } return lo }
const signSum = (v: number[]) => { let s = 0; for (let i = 1; i < v.length; i++) s += Math.sign(v[i] - v[i - 1]); return s }
// 狭義増加の最長部分列（patience。同じ長さのものが複数あれば、各長さの末尾を最後に更新した要素から辿る）。選んだ添字を昇順で返す。Rust 版の lis_idx と同じ手順
function lisIdx(v: number[]): number[] {
  const tv: number[] = [], ti: number[] = [], prev: number[] = new Array(v.length)
  for (let i = 0; i < v.length; i++) { const p = bisectLeft(tv, v[i]); prev[i] = p > 0 ? ti[p - 1] : -1; tv[p] = v[i]; ti[p] = i }
  const out: number[] = []; let j = tv.length ? ti[tv.length - 1] : -1; while (j >= 0) { out.push(j); j = prev[j] } return out.reverse()
}
// numpy.interp（xp は昇順）
function interp(x: number, xp: number[], fp: number[]): number {
  const n = xp.length; if (x <= xp[0]) return x === xp[0] ? fp[0] : fp[0]; if (x >= xp[n - 1]) return fp[n - 1]
  let lo = 0, hi = n; while (lo < hi) { const m = (lo + hi) >> 1; if (xp[m] <= x) lo = m + 1; else hi = m } const j = lo - 1
  const slope = (fp[j + 1] - fp[j]) / (xp[j + 1] - xp[j]); return slope * (x - xp[j]) + fp[j]
}
class Heap<T> { a: T[] = []; constructor(private lt: (x: T, y: T) => boolean) {}
  push(x: T) { const a = this.a; a.push(x); let i = a.length - 1; while (i > 0) { const p = (i - 1) >> 1; if (this.lt(a[i], a[p])) { [a[i], a[p]] = [a[p], a[i]]; i = p } else break } }
  pop(): T { const a = this.a; const top = a[0]; const last = a.pop()!; if (a.length) { a[0] = last; let i = 0; for (;;) { const l = 2 * i + 1, r = l + 1; let m = i; if (l < a.length && this.lt(a[l], a[m])) m = l; if (r < a.length && this.lt(a[r], a[m])) m = r; if (m === i) break; [a[i], a[m]] = [a[m], a[i]]; i = m } } return top }
  get size() { return this.a.length } }

export interface MsaCtx {
  dbFile: string
  dist: Distill
  idOf: (d: number) => number           // dense → 元 id
  denseOf: (v: number) => number        // 元 id → dense（無ければ -1）
  order: ArrayLike<number> | null       // dense → 合意の並び（.trav の x、錨でない葉は x_fill。無ければ -1）
  reads?: ReadsSource | null            // <db>.reads（msaReads.ts）。無ければリードの行は出さない
  // 11-12（設計 plans/viewer-cold-bounded.md 4c）: 窓のタイル・配列ファイル・distill の配列から引く口。無ければ従来（distill のパスごとの読み・本体 DB の leaf_seq と nodes）
  tok?: { read: (pi: number, a: number, b: number) => Float64Array; ori: (pi: number, a: number, b: number) => Uint8Array } | null
  nodeInfo?: ((ids: number[]) => { seq: Map<number, string>; refbp: Map<number, number>; refcid: Map<number, number> } | null) | null
  orderOf?: ((denses: number[]) => Map<number, number>) | null
}
function bisectRight(a: number[], x: number, lo: number, hi: number): number { while (lo < hi) { const m = (lo + hi) >> 1; if (x < a[m]) hi = m; else lo = m + 1 } return lo }

export function bubbleMsaRanges(C: MsaCtx, req: any, opt: { label?: string; flank?: number; cap?: number | null; maxLeaves?: number | null; maxTokens?: number; raw?: boolean }): any {
  const PROF = process.env.AMIPA_MSA_PROF === '1'; let tP = Date.now(); const prof = (m: string) => { if (PROF) { const n = Date.now(); console.error(`[msa] ${m} ${n - tP} ms`); tP = n } }
  const dist = C.dist; const p_names = dist.names; const flank = opt.flank ?? 4
  const CAP = opt.cap != null ? (opt.cap > 0 ? opt.cap : 1e9) : 12
  const MAX_LEAVES = opt.maxLeaves ? Math.max(1, Math.floor(opt.maxLeaves)) : 400
  const maxTokens = opt.maxTokens || 800_000_000
  const off = (pi: number) => Number(dist.off[pi]); const ntok = (pi: number) => dist.ntok(pi)
  const tokRange = (pi: number, a: number, b: number) => C.tok ? C.tok.read(pi, a, b) : dist.read(pi, a, b)
  const oriRange = (pi: number, a: number, b: number) => C.tok ? C.tok.ori(pi, a, b) : dist.readOri(pi, a, b)
  const nname = (t: number) => 'n' + C.idOf(t)
  const con: Database.Database = getDb(C.dbFile); prof('開く（getDb）')
  // ---- 範囲 ----
  const RNG = new Map<number, [number, number][]>(); const RDIR = new Map<number, number>()
  for (const r of (req.ranges || [])) {
    const pi = (typeof r[0] === 'number' && Number.isInteger(r[0]) && r[0] >= 0 && r[0] < p_names.length) ? r[0] : dist.pidx.get(String(r[0]))
    if (pi == null) continue
    const n_ = ntok(pi); const s0 = Math.max(0, Math.min(n_, Math.trunc(Number(r[1])))); const e0 = Math.max(s0, Math.min(n_, Math.trunc(Number(r[2]))))
    if (e0 > s0) { if (!RNG.has(pi)) RNG.set(pi, []); RNG.get(pi)!.push([s0, e0]) }
    if (r.length > 3 && r[3] != null && Math.trunc(Number(r[3])) !== 0) RDIR.set(pi, Math.trunc(Number(r[3])) > 0 ? 1 : -1)
  }
  if (!RNG.size) return { error: '範囲が空です（パス名が distill と一致しません）' }
  const EXT = 20000, GAPMAX = 64, STEP = 512
  const unionOf = () => { const s = new Set<number>(); for (const [pi, rs] of RNG) for (const [s0, e0] of rs) { const t = tokRange(pi, s0, e0); for (let i = 0; i < t.length; i++) s.add(t[i]) } return s }
  prof('範囲'); let Sall = unionOf(); prof('窓のトークン')
  for (let pass = 0; pass < 2; pass++) {
    let grew = false
    for (const [pi, rs] of RNG) {
      const n_ = ntok(pi); const out_: [number, number][] = []
      for (const [s0, e0] of rs) {
        let ns0 = s0, miss = 0, pos = s0; let lim = Math.max(0, s0 - EXT)
        while (pos > lim && miss <= GAPMAX) { const lo = Math.max(lim, pos - STEP); const seg = tokRange(pi, lo, pos)
          for (let k = seg.length - 1; k >= 0; k--) { if (Sall.has(seg[k])) { ns0 = lo + k; miss = 0 } else { miss++; if (miss > GAPMAX) break } } pos = lo }
        let ne0 = e0; miss = 0; pos = e0; lim = Math.min(n_, e0 + EXT)
        while (pos < lim && miss <= GAPMAX) { const hi = Math.min(lim, pos + STEP); const seg = tokRange(pi, pos, hi)
          for (let k = 0; k < seg.length; k++) { if (Sall.has(seg[k])) { ne0 = pos + k + 1; miss = 0 } else { miss++; if (miss > GAPMAX) break } } pos = hi }
        if (ns0 !== s0 || ne0 !== e0) grew = true
        out_.push([ns0, ne0])
      }
      RNG.set(pi, out_)
    }
    if (!grew) break
    Sall = unionOf()
  }
  prof('両側へ伸ばす'); const RG = new Map<number, [number, number][][]>()
  for (const [pi, rs] of RNG) {
    const out_: [number, number][] = []
    for (const [s0, e0] of [...rs].sort((a, b) => a[0] - b[0] || a[1] - b[1])) { if (out_.length && s0 <= out_[out_.length - 1][1] + 2) out_[out_.length - 1] = [out_[out_.length - 1][0], Math.max(out_[out_.length - 1][1], e0)]; else out_.push([s0, e0]) }
    const JOIN = 20000; const grp_: [number, number][][] = []
    for (const [s0, e0] of out_) { if (grp_.length && s0 - grp_[grp_.length - 1][grp_[grp_.length - 1].length - 1][1] <= JOIN) grp_[grp_.length - 1].push([s0, e0]); else grp_.push([[s0, e0]]) }
    RG.set(pi, grp_)
  }
  const label = opt.label || String(req.label || 'Blocks')
  // ---- S と葉 ----
  const Sdense = new Set<number>()
  for (const [pi, rs] of RG) for (const grp of rs) for (const [s0, e0] of grp) { const t = tokRange(pi, s0, e0); for (let i = 0; i < t.length; i++) Sdense.add(t[i]) }
  if (Sdense.size > MAX_LEAVES) return { error: `この範囲は葉が ${Sdense.size} 個あり、塩基レベル MSA の上限 ${MAX_LEAVES} を超えます。Blocks でさらに内側へ降りてください。`, leaves: Sdense.size, maxLeaves: MAX_LEAVES }   // rel-fixes: 数も返す（画面が自分の言葉で言い換える）
  const leaves = [...new Set([...Sdense].map(nname))].sort((a, b) => idn(a) - idn(b))
  if (!Sdense.size) return { error: '葉を distill の dense id に対応づけできません(グラフ不一致?)' }
  prof('葉'); // ---- 参照 ----
  const refpref = new Set(['grch38', 'chm13'])
  try { for (const r of con.prepare('SELECT DISTINCT ref_key FROM ref_contigs').raw().all() as any[][]) if (r[0]) refpref.add(String(r[0]).toLowerCase()) } catch { /* */ }
  const isrefPi = (pi: number) => { const low = p_names[pi].toLowerCase(); for (const p of refpref) if (low === p || low.startsWith(p + '#') || low.startsWith(p + '.')) return true; return false }
  const pis = [...new Set(RG.keys())].sort((a, b) => (Number(!isrefPi(a)) - Number(!isrefPi(b))) || a - b)
  let ntokAll = 0; for (const pi of pis) for (const grp of RG.get(pi)!) for (const [s0, e0] of grp) ntokAll += e0 - s0
  if (ntokAll > maxTokens) return { error: `走査対象が大きすぎます(${pis.length} contig / ${(ntokAll / 1e6).toFixed(1)}M token)。対象サンプル/ハプロタイプを絞ってください。` }
  prof('参照'); // ---- 行（通過）----
  const labelsOf = (pi: number): [string, string, string, string] => { const full = p_names[pi]; const base = full.replace(/\[[^\]]*\]$/, ''); const sp = splitPath(full); return [sp.sample, sp.hap != null ? `${sp.sample}#${sp.hap}` : base, sp.hap != null ? sp.contig : '', full] }   // 11-18: pathNames の規則（4 項目の PanSN も）
  const runs: any[] = []
  outer: for (const pi of pis) {
    const [samp, lab, ctg, full] = labelsOf(pi); const isref = isrefPi(pi); const nb = ntok(pi); if (nb <= 0) continue
    const rr: { ids: number[]; ors: number[]; cend: [boolean, boolean]; brk: [number, number][] }[] = []
    for (const grp of RG.get(pi)!) {
      const tk: number[] = [], oo: number[] = [], brks: [number, number][] = []
      grp.forEach(([s0, e0], gi) => {
        const lo = gi === 0 ? Math.max(0, s0 - flank) : s0; const hi = gi === grp.length - 1 ? Math.min(nb, e0 + flank) : e0
        if (gi > 0) brks.push([tk.length, s0 - grp[gi - 1][1]])
        const t = tokRange(pi, lo, hi), o = oriRange(pi, lo, hi); for (let i = 0; i < t.length; i++) { tk.push(t[i]); oo.push(o[i]) }
      })
      const lo0 = Math.max(0, grp[0][0] - flank), hi1 = Math.min(nb, grp[grp.length - 1][1] + flank)
      const cuts = [0]; let seen = new Set<number>()
      for (let k = 0; k < tk.length; k++) { const t_ = tk[k]
        if (seen.has(t_)) { const look = tk.slice(k, k + 16); let c = 0; for (const q of look) if (seen.has(q)) c++; if (c >= Math.min(8, look.length)) { cuts.push(k); seen = new Set() } }
        seen.add(t_) }
      cuts.push(tk.length)
      for (let i = 0; i + 1 < cuts.length; i++) { const ca = cuts[i], cb = cuts[i + 1]; if (cb <= ca) continue
        rr.push({ ids: tk.slice(ca, cb), ors: oo.slice(ca, cb), cend: [lo0 === 0 && ca === 0, hi1 === nb && cb === tk.length], brk: brks.filter(([j]) => ca < j && j < cb).map(([j, n]) => [j - ca, n]) }) }
    }
    rr.forEach((x, k) => { runs.push({ samp, lab, ctg, path: full, isref, ids: x.ids, ors: x.ors, pi, brk: x.brk, k: rr.length === 1 ? 0 : k + 1, cend: x.cend }) })
    if (runs.length >= MAX_ROWS) { runs.length = Math.min(runs.length, MAX_ROWS); break outer }
  }
  if (!runs.length) return { error: '選択サンプル/参照がこの bubble を通っていません' }
  const npath = new Map<string, Set<string>>(); for (const r of runs) { if (!npath.has(r.lab)) npath.set(r.lab, new Set()); npath.get(r.lab)!.add(r.path) }
  for (const r of runs) { let lab = r.lab; if (npath.get(lab)!.size > 1 && r.ctg) lab += ':' + r.ctg.slice(-8); r.label = lab + (!r.k ? '' : ` ·${r.k}`) }
  // ---- リード（10-28）: 要求に reads があり <db>.reads があれば、窓のノード（Sall）を通るリードを行として足す ----
  //   各リードの GAF の path を窓のノードの連なりで切り、ノードごとに cs から「格納向きの文字列」を作る（一致＝ノードの塩基、置換＝リードの塩基、欠失＝'-'、掛からない所＝'.'）
  prof('範囲・行'); const rq = req.reads || null
  if (rq && C.reads) { try {
    const RS = C.reads; const maxr = Math.trunc(Number(rq.max ?? 60)); const want = new Set<string>(rq.samples || [])
    const win_ids = new Set([...Sall].map(t => C.idOf(t))); const wsorted = [...win_ids].sort((a, b) => a - b)
    // 窓全体から選ぶ（10-29）: 窓のノードを最大 200 個標本し、標本を順に回って、まだ選んでいないリードを 1 本ずつ取る（サンプルごとに上限まで）
    const step = Math.max(1, Math.floor(win_ids.size / 200)); const probe = wsorted.filter((_, i) => i % step === 0)
    const cand = new Map<number, number>(); let plist: number[][] = []
    // 11-12: 標本のノードの整列を、id の範囲 1 回で引く（以前は標本 200 個を 1 件ずつ）。サンプルは整列 id の範囲から（read_aln を読むのは選んだ整列だけ）
    // 11-22: 標本の id を「隣との差が PROBE_GAP 以下」の塊に分け、塊ごとに範囲で引く（離れた 1 個は 1 件で引く）。窓に離れた id のノード（挿入・別の場所の写し）が
    //   混じると、最小〜最大の 1 範囲では数百万行を読み、全ゲノム v1 の 52 kb の窓で 31〜113 秒かかっていた。読む行は 標本数 × PROBE_GAP 以下に収まる
    // 11-28（ui-fix）: 標本の id だけを索引の等号で引く（塊の範囲だと、塊の中の標本でない id の行も読んでいた）。出力は同じ
    const pmap = RS.nodeAlnIdsMany(probe)
    // 12-11（reads-robust）: 1 標本あたり 2,000 本に絞る方法を「先頭 2,000 本」から「選んだサンプルに絞ってから、整列 id のハッシュで一様に間引く」に変えた。
    //   整列 id はサンプルごとに連続（チャンクはサンプルの中で閉じる）なので、先頭で切ると深い所（反復・多サンプル・ショートリード）では
    //   後ろのサンプルが 1 本も出ず、サンプルを選んでいても 0 本になりえた。ハッシュは標本をまたいで同じリードを残す（長く掛かるリードの数え方が揃う）。
    //   2,000 本以下の標本は以前と同じ
    const PROBE_CAP = 2000
    const okS = (aid: number) => { const sn = RS.sampleOf(aid); return sn >= 0 && (!want.size || want.has(RS.sampleName.get(sn) as string)) }
    const hsh = (a: number) => { let h = (a % 4294967296) ^ Math.floor(a / 4294967296); h = Math.imul(h ^ (h >>> 16), 0x45d9f3b); h = Math.imul(h ^ (h >>> 16), 0x45d9f3b); return (h ^ (h >>> 16)) >>> 0 }
    const thin = (al: number[]) => { const thr = Math.floor(PROBE_CAP / al.length * 4294967296); return al.filter(a => hsh(a) < thr) }
    for (const gid of probe) { let al_ = pmap.get(gid) ?? []
      if (al_.length > PROBE_CAP) { if (want.size) al_ = al_.filter(okS); if (al_.length > PROBE_CAP) al_ = thin(al_) }
      plist.push(al_); for (const aid of al_) cand.set(aid, (cand.get(aid) ?? 0) + 1) }
    const snOf = new Map<number, number>()
    for (const aid of cand.keys()) { const sn = RS.sampleOf(aid); if (sn < 0) continue; if (want.size && !want.has(RS.sampleName.get(sn) as string)) continue; snOf.set(aid, sn) }
    // 12-11（reads-format3）: 掛かる標本の数が同じリードの間はハッシュの順に。以前は整列 id の順（安定ソート）で、整列 id が Linear の横軸の位置の順に
    //   なった形式（read_meta.sorted=linear）では、窓の左で始まるリードばかり選ばれる。ハッシュなら整列 id の付け方によらずサンプルの中で一様
    plist = plist.map(al_ => al_.filter(a => snOf.has(a)).sort((a, b) => cand.get(b)! - cand.get(a)! || hsh(a) - hsh(b)))
    const got = new Map<number, number>(), chosen = new Set<number>(), pick0: [number, number][] = []; const pos_ = plist.map(() => 0); let more = true
    while (more) { more = false
      for (let pi_ = 0; pi_ < plist.length; pi_++) { const al_ = plist[pi_]
        while (pos_[pi_] < al_.length) { const a = al_[pos_[pi_]]; pos_[pi_]++; if (chosen.has(a)) continue; const sn = snOf.get(a)!; if ((got.get(sn) ?? 0) >= maxr) continue
          chosen.add(a); got.set(sn, (got.get(sn) ?? 0) + 1); pick0.push([sn, a]); more = true; break } } }
    // 11-17: 検索で選んだリード（include の整列 id）は、サンプルの上限や標本に関わらず必ず入れる
    for (const a of (Array.isArray(rq.include) ? rq.include : []).map(Number).filter(Number.isFinite)) { if (chosen.has(a)) continue; const sn = RS.sampleOf(a); if (sn < 0) continue; chosen.add(a); pick0.unshift([sn, a]) }
    const info = RS.alnVoff(pick0.map(p => p[1])) ?? RS.alnInfo(pick0.map(p => p[1])); const pick: [number, number, number, string][] = []
    for (const [sn, a] of pick0) { const v = info.get(a); if (v) pick.push([sn, a, v[1], v[2]]) }
    const labs = RS.labeled ? RS.labelOf(pick.map(p => p[1])) : null
    prof('リード: 標本と選択'); const lines = RS.fetchLines(pick.map(([sn, a, vo]) => [sn, a, vo] as [number, number, number]))
    prof('リード: GAF の行の取り出し'); const read_meta: any[] = []
    pick.forEach(([sn, aid], i) => {
      const d = parseGafLine(lines[i]); if (!d || !d.cs) return
      const toks: [number, boolean][] = [...String(d.path).matchAll(/([<>])(\d+)/g)].map(m => [Number(m[2]), m[1] === '>'])
      const inw: number[] = []; toks.forEach(([gid], j) => { if (win_ids.has(gid)) inw.push(j) }); if (!inw.length) return
      const cl: number[][] = [[inw[0]]]; for (const i_ of inw.slice(1)) { const last = cl[cl.length - 1]; if (i_ - last[last.length - 1] > 50) cl.push([i_]); else last.push(i_) }
      const JOINR = 2000; const mg: number[][] = [[...cl[0]]]; for (const c_ of cl.slice(1)) { const last = mg[mg.length - 1]; if (c_[0] - last[last.length - 1] <= JOINR) last.push(...c_); else mg.push([...c_]) }
      let best_ = mg[0]; for (const m of mg) if (m.length > best_.length) best_ = m
      read_meta.push({ sn, aln: aid, sample: RS.sampleName.get(sn) ?? String(sn), group: RS.labeled?.has(sn) ? (labs!.get(aid) ?? 'no label') : undefined, name: d.read_name, mapq: d.mapq, toks, i0: best_[0], i1: best_[best_.length - 1], d })
    })
    if (read_meta.length) {
      const dmap = new Map<number, number>(); for (const rm of read_meta) for (const [gid] of rm.toks) if (!dmap.has(gid)) { const dd = C.denseOf(gid); if (dd >= 1) dmap.set(gid, dd) }
      for (const rm of read_meta) {
        const ids_: number[] = [], ors_: number[] = [], tix_: number[] = []
        for (let t_i = rm.i0; t_i <= rm.i1; t_i++) { const [gid, o] = rm.toks[t_i]; const dd = dmap.get(gid); if (dd != null) { ids_.push(dd); ors_.push(o ? 1 : 0); tix_.push(t_i) } }
        if (!ids_.length) continue
        const nm: string = rm.name; const short = (nm.match(/\//g) || []).length >= 2 ? nm.split('/')[1] : nm.slice(-10)
        const tagS = rm.sample + (rm.group != null ? '·' + rm.group : '')
        runs.push({ label: '▸' + tagS + ':' + short, samp: rm.sample, lab: '▸' + tagS + ':' + short, ctg: '', path: nm, isref: false, ids: ids_, ors: ors_, pi: null, brk: [], k: 0, cend: [false, false], rd: rm, tix: tix_ })
      }
    }
  } catch (e) { console.error('[msa] reads: ' + String(e)) } }
  prof('リード: 行の切り出し'); // ---- 塩基と参照位置 ----
  const needSet = new Set<string>(); for (const r of runs) for (const t of r.ids) needSet.add(nname(t)); for (const r of runs) if (r.rd) for (const [gid] of r.rd.toks) needSet.add('n' + gid)
  const need = [...needSet].sort((a, b) => idn(a) - idn(b))
  const seqleaf = new Map<string, string>(), refbp = new Map<string, number>(), refcid = new Map<string, number>()
  const ni = C.nodeInfo ? C.nodeInfo(need.map(idn)) : null
  if (ni) { for (const [id, sq] of ni.seq) seqleaf.set('n' + id, sq); for (const [id, rb] of ni.refbp) { refbp.set('n' + id, rb); const c = ni.refcid.get(id); if (c != null && c >= 0) refcid.set('n' + id, c) } }
  else for (let i = 0; i < need.length; i += 400) { const ch = need.slice(i, i + 400); const ph = ch.map(() => '?').join(',')
    for (const [lid, s] of con.prepare(`SELECT leaf_id, seq FROM leaf_seq WHERE leaf_id IN (${ph})`).raw().all(...ch.map(idn)) as any[][]) seqleaf.set('n' + lid, typeof s === 'string' ? s : Buffer.from(s).toString('latin1'))
    for (const [nm, rb, rcid] of con.prepare(`SELECT node_name, MIN(ref_bp), ref_contig_id FROM nodes WHERE node_name IN (${ph}) AND ref_bp IS NOT NULL GROUP BY node_name`).raw().all(...ch) as any[][]) { refbp.set(nm, Number(rb)); if (rcid != null) refcid.set(nm, Number(rcid)) } }
  const L = (n: string) => (seqleaf.get(n) ?? '').length
  prof('塩基と参照位置')
  // 11-27（msa-rust）: ここから先（cs を歩く〜応答の JSON）は Rust 版（msaNative.ts）で計算できる。出力は同じバイト列。
  //   opt.raw（OPS.msa）のときだけ。応答は JSON のバイト列のまま返す（msaNative.ts の RawObj）。Rust 版が null を返したら下の JS 版で続ける
  if (opt.raw) { const nat = msaNative(); if (nat) { const o = nativeTail(nat, C, con, runs, seqleaf, refbp, refcid, leaves, RDIR, { label, nContigs: pis.length, ntokAll, cap: CAP, maxCols: opt.cap === 0 ? 0 : MAX_COLS, prof: PROF, readsOnly: !!(req.readsOnly && req.reads) }); prof('Rust 版'); if (o != null) return o } }
  // リードの行のノードごとの文字列（格納向き）。パス座標で cs を歩き、ノード [off, off+seg) に一致・置換・欠失・挿入を落とす
  for (const r of runs) {
    const rm = r.rd; if (!rm) continue
    const d = rm.d; const ps = d.path_start; const toks: [number, boolean][] = rm.toks
    const offs: [number, boolean, number, number][] = []; let off2 = 0; for (const [gid, o] of toks) { const L_ = L('n' + gid); offs.push([gid, o, off2, L_]); off2 += L_ }
    const lo_ = offs[rm.i0][2], hi_ = offs[rm.i1][2] + offs[rm.i1][3]
    const buf = new Map<string, string[]>(); const ins = new Map<number, number>(); const rins: [string, number, string, number][] = []
    for (let t_i = rm.i0; t_i <= rm.i1; t_i++) { const [gid, , of_, L_] = offs[t_i]; buf.set(gid + '|' + of_, new Array(L_).fill('.')) }
    const starts_ = offs.map(x => x[2])
    const tokAt = (pos: number) => { const t_i = bisectRight(starts_, pos, rm.i0, rm.i1 + 1) - 1; if (t_i < rm.i0) return -1; const [, , of_, L_] = offs[t_i]; return of_ <= pos && pos < of_ + L_ ? t_i : -1 }
    // 11-04: トークンごとの置き場と向きを揃えた配列を一度だけ作る（以前は 1 塩基ごとにノードの配列全体の逆相補とキーの文字列を作り直し、全ゲノムの窓で 11〜14 秒）
    const tbuf: (string[] | undefined)[] = [], tbase: (string | undefined)[] = []
    const put = (pos: number, ch: string | null) => { const t_i = tokAt(pos); if (t_i < 0) return; const [gid, o, of_] = offs[t_i]
      let bf = tbuf[t_i]; if (!bf) { bf = buf.get(gid + '|' + of_)!; tbuf[t_i] = bf }
      if (ch == null) { let base = tbase[t_i]; if (base === undefined) { const sq = seqleaf.get('n' + gid) ?? ''; base = o ? sq : rc(sq); tbase[t_i] = base } bf[pos - of_] = base[pos - of_] } else bf[pos - of_] = ch }
    let pos = ps
    for (const m_ of String(d.cs).toLowerCase().matchAll(/(:\d+)|(\*[a-z][a-z])|(-[a-z]+)|(\+[a-z]+)/g)) {
      const t = m_[0]
      if (t[0] === ':') { const Lc = Number(t.slice(1)); for (let q = Math.max(pos, lo_); q < Math.min(pos + Lc, hi_); q++) put(q, null); pos += Lc }
      else if (t[0] === '*') { if (lo_ <= pos && pos < hi_) put(pos, t[2].toUpperCase()); pos += 1 }
      else if (t[0] === '-') { for (let q = Math.max(pos, lo_); q < Math.min(pos + t.length - 1, hi_); q++) put(q, '-'); pos += t.length - 1 }
      else { if (lo_ <= pos && pos < hi_) { ins.set(pos, (ins.get(pos) ?? 0) + t.length - 1); const t_i = tokAt(pos)
          if (t_i >= 0) { const [gid, o, of_, L_] = offs[t_i]; const k_ = pos - of_; const sq_ = t.slice(1).toUpperCase(); rins.push(['n' + gid, o ? k_ : L_ - k_, o ? sq_ : rc(sq_), t_i]) } } }
      if (pos >= hi_) break
    }
    const rdt = new Map<number, string>(); for (let t_i = rm.i0; t_i <= rm.i1; t_i++) { const [gid, o, of_] = offs[t_i]; const w = buf.get(gid + '|' + of_)!.join(''); rdt.set(t_i, o ? w : rc(w)) }
    const tpos = new Map<number, number>(); (r.tix as number[]).forEach((t_, k_) => tpos.set(t_, k_))
    r.rdocc = (r.tix as number[]).map(t_ => rdt.get(t_)!); let ni = 0; for (const v of ins.values()) ni += v; r.nins = ni
    r.rins = rins.filter(x => tpos.has(x[3])).map(([n_, k_, q_, t_]) => [n_, k_, q_, tpos.get(t_)!])
  }
  prof('リード: cs を歩く'); // ---- 行の向き ----
  // 合意の並び: 窓の行のノードだけ引く（11-12: 配列ファイルから。以前は全ゲノムの配列を丸ごと作った）
  const dcache: ArrayLike<number> | null = C.orderOf ? (() => { const ds: number[] = []; for (const r of runs) for (const t of r.ids as number[]) ds.push(t); const m = C.orderOf!(ds)
    return new Proxy({ length: Number.MAX_SAFE_INTEGER } as any, { get: (o, k) => (k === 'length' ? o.length : (m.get(Number(k)) ?? -1)) }) as ArrayLike<number> })() : C.order
  const dense_of_name = new Map<string, number>()
  const pre: { r: any; nodes: string[]; ors: number[]; rev: boolean; cflip?: boolean; base?: boolean }[] = []
  for (const r of runs) { const nodes = (r.ids as number[]).map(nname); let wp = 0, wm = 0; nodes.forEach((n, i) => { if (r.ors[i]) wp += L(n); else wm += L(n) })
    pre.push({ r, nodes, ors: r.ors, rev: wm > wp }); r.ids.forEach((t: number, i: number) => { if (!dense_of_name.has(nodes[i])) dense_of_name.set(nodes[i], t) }) }
  const disp = (p: { nodes: string[]; rev: boolean }) => (p.rev ? [...p.nodes].reverse() : p.nodes)
  let bi = pre.findIndex(p => p.r.isref); if (bi < 0) bi = 0
  const fixed = new Set<number>()
  if (pre.length) { const refdir = RDIR.get(pre[bi].r.pi); pre.forEach((p, k) => { const d = p.r.pi == null ? undefined : RDIR.get(p.r.pi); if (d == null) return; p.rev = refdir != null ? d !== refdir : d < 0; fixed.add(k) }) }
  // 基準の行（向きの判定と骨格の順の元）は、合意の並び（Linear の横軸）に最もよく沿う行（12-18）。以前は参照の行で、
  //   参照が少数派の向きの逆位（v2 CTRB1/2 の 17 kb、464 本中 GRCh38・CHM13 など 28 本）では多数派の 436 本の逆位の区間が写しの列に回り、
  //   主の列から 1.7 万列が欠け、参照の行に逆位の帯が 23 本並んだ。沿い方 = 行のノード（初出・合意の値あり）の合意の値の最長単調部分列の長さ。
  //   単調部分列で測るので、合意の値がずれた錨が 1 つあっても行の選び方は変わらない。向き（増加・減少）は行の多数決、同点は参照の行
  if (pre.length && dcache) {
    const sp: number[] = [], sm: number[] = []; let vp = 0, vm = 0
    pre.forEach(p => { if (p.r.rd) { sp.push(-1); sm.push(-1); return } const seen = new Set<string>(); const cs: number[] = []
      for (const n of disp(p)) { if (seen.has(n)) continue; seen.add(n); const d = dense_of_name.get(n); if (d != null && d >= 0 && d < dcache.length && dcache[d] >= 0) cs.push(Number(dcache[d])) }
      const a = lisIdx(cs).length, b = lisIdx(cs.map(x => -x)).length; sp.push(a); sm.push(b); if (a > b) vp++; else if (b > a) vm++ })
    const sc = vm > vp ? sm : sp; let best = bi; for (let k = 0; k < pre.length; k++) if (sc[k] > sc[best]) best = k
    bi = best
  }
  if (pre.length) pre[bi].base = true
  if (pre.length) {
    const bseq = disp(pre[bi]); const bpos = new Map<string, number>(); bseq.forEach((n, k) => { if (!bpos.has(n)) bpos.set(n, k) })
    const ctrend = (seq: string[]) => { if (!dcache) return 0; const cs: number[] = []; for (const n of seq) { const d = dense_of_name.get(n); if (d != null && d >= 0 && d < dcache.length && dcache[d] >= 0) cs.push(dcache[d]) } return cs.length >= 2 ? signSum(cs) : 0 }
    const btrend = ctrend(bseq)
    pre.forEach((p, k) => { if (k === bi) return; const sq = disp(p); const sh: number[] = []; for (const n of sq) { const b = bpos.get(n); if (b != null) sh.push(b) }
      let t = sh.length >= 2 ? signSum(sh) : 0
      // コンティグの主な向きで決めた行（fixed）も、この窓で基準の行と共有するノードの順がはっきり逆なら裏返す（11-11）。
      //   逆位の通過は主な向きだと合意と逆順になり、全ノードが「列の順と違う位置」＝写しの列に回って、参照型の行と 1 列もそろわなかった
      //   （HPRC chr10:79.5–80.2 Mb の 710 kb 逆位の 5 本）。裏返せば合意の列に入り、向きの違いは逆位の印（inv）で出る
      if (fixed.has(k)) { if (sh.length >= 4 && -t >= Math.max(3, 0.3 * (sh.length - 1))) { p.rev = !p.rev; p.cflip = true } return }   // cflip ＝コンティグの主な向きと逆に通る（逆位）。行全体に紫の帯
      if (t === 0 && btrend !== 0) t = ctrend(sq) * (btrend > 0 ? 1 : -1); if (t < 0) p.rev = !p.rev })
  }
  const has_h = pre.some(p => !p.r.rd)
  const rc_votes = new Map<string, number>(); const raw: any[] = []
  for (const { r, nodes, ors, rev, cflip, base } of pre) {
    const cells = new Map<string, string>(); const inv: string[] = []; let occ: string[] = [], occ_inv: boolean[] = [], occ_st: string[] = []; const rdo: string[] | undefined = r.rdocc; const vote = !(rdo && has_h)
    nodes.forEach((n, k_) => { const o = ors[k_]; const st_ = rdo ? rdo[k_] : (seqleaf.get(n) ?? '?'); const iv_ = (!o) !== rev; const s = iv_ ? rc(st_) : st_
      occ.push(s); occ_inv.push(iv_); occ_st.push(st_); if (cells.has(n)) return; if (iv_) inv.push(n); if (vote) rc_votes.set(n, (rc_votes.get(n) ?? 0) + (iv_ ? 1 : -1)); cells.set(n, s) })
    if (rev) { occ = occ.reverse(); occ_inv = occ_inv.reverse(); occ_st = occ_st.reverse() }
    const rins_ = (r.rins || []).map(([n_, k_, q_, i_]: any[]) => [n_, k_, q_, rev ? nodes.length - 1 - i_ : i_])
    const ce = r.cend || [false, false]
    const brk_ = (r.brk || []).filter(([i]: number[]) => 0 < i && i < nodes.length).map(([i, n_]: number[]) => [nodes[i - 1], nodes[i], Math.trunc(n_)])
    let hseq_ = nodes.map((n_, i) => (ors[i] ? (seqleaf.get(n_) ?? 'N') : rc(seqleaf.get(n_) ?? 'N'))).join('')
    if (rdo) hseq_ = rdo.map((st_, i) => (ors[i] ? st_ : rc(st_))).join('').replace(/-/g, '').replace(/\./g, '')
    raw.push({ rdinfo: r.rd ? { aln: r.rd.aln, sample: r.rd.sample, ...(r.rd.group != null ? { group: r.rd.group } : {}), name: r.rd.name, mapq: r.rd.mapq, nins: r.nins ?? 0 } : null, rins: rins_, occ, occ_inv, occ_st, seqn: rev ? [...nodes].reverse() : nodes, hseq: hseq_, pi: r.pi ?? null, samp: r.samp, label: r.label, path: r.path,
      strand: rev ? '-' : '+', cells, inv, ends: rev ? [ce[1], ce[0]] : [ce[0], ce[1]], nodes: new Set(nodes), seq: rev ? [...nodes].reverse() : nodes, isref: r.isref, isbase: !!base, brk: brk_, cflip: !!cflip })
  }
  const normRow = (r: any) => { const seqn: string[] = r.seq, oi: boolean[] = r.occ_inv, ost: string[] = r.occ_st; const occ: string[] = r.occ = [...r.occ0]
    let i = 0
    while (i < seqn.length) { if (!oi[i]) { i++; continue } let j = i; while (j < seqn.length && oi[j]) j++
      let sum = 0, big = false; for (let q = i; q < j; q++) { const l = L(seqn[q]); sum += l; if (l > 3) big = true }
      if (sum >= 10 || big) for (let q = i; q < j; q++) occ[q] = (rc_votes.get(seqn[q]) ?? 0) > 0 ? rc(ost[q]) : ost[q]
      i = j }
    seqn.forEach((n, q) => { if (!oi[q] && (rc_votes.get(n) ?? 0) > 0 && L(n) > 3) occ[q] = rc(ost[q]) }) }
  for (const r of raw) { r.occ0 = [...r.occ]; normRow(r) }
  prof('行の向き・文字'); // ---- 列 ----
  let craw = raw.filter(r => !r.rdinfo); if (!craw.length) craw = raw
  const allnSet = new Set<string>(); for (const r of craw) for (const n of r.nodes) allnSet.add(n)
  const alln = [...allnSet].sort((a, b) => idn(a) - idn(b))
  const present = new Map<string, Set<number>>(); for (const n of alln) present.set(n, new Set()); craw.forEach((r, i) => { for (const n of r.nodes) present.get(n)!.add(i) })
  const colof = dcache ? (() => { const m = new Map<string, number>(); for (const [n, d] of dense_of_name) m.set(n, d >= 0 && d < dcache.length ? Number(dcache[d]) : -1); return m })() : null
  let invNodes: Set<string>; const seg_pos = new Map<string, number>()
  const baseRow = craw.find(r => r.isbase) ?? craw.find(r => r.isref) ?? craw[0]
  if (colof && colof.size) {
    const succ = new Map<string, Set<string>>()
    for (const r of craw) { const sq: string[] = r.seq; for (let i = 0; i + 1 < sq.length; i++) { if (!succ.has(sq[i])) succ.set(sq[i], new Set()); succ.get(sq[i])!.add(sq[i + 1]) } }
    const paired = new Set<string>()
    for (const [, sset] of succ) { const S_ = [...sset].filter(n => (succ.get(n)?.size ?? 0) > 0); if (S_.length < 2 || S_.length > 16) continue
      for (let ia = 0; ia < S_.length; ia++) for (let ib = ia + 1; ib < S_.length; ib++) { const a_ = S_[ia], b_ = S_[ib]; const sa = succ.get(a_)!, sb = succ.get(b_)!
        let inter = false; for (const x of sa) if (sb.has(x)) { inter = true; break } if (!inter) continue
        let disj = true; for (const x of present.get(a_)!) if (present.get(b_)!.has(x)) { disj = false; break } if (disj) { paired.add(a_); paired.add(b_) } } }
    const need_ = Math.max(2, Math.floor((craw.length + 3) / 4))
    invNodes = new Set(alln.filter(n => !paired.has(n) && present.get(n)!.size >= need_ && (colof.get(n) ?? -1) >= 0))
    const bposf = new Map<string, number>(); (baseRow.seq as string[]).forEach((n, k) => { if (invNodes.has(n) && !bposf.has(n)) bposf.set(n, k) })
    const prio = new Map<string, [number, number]>(); for (const n of invNodes) prio.set(n, bposf.has(n) ? [0, bposf.get(n)!] : [1, colof.get(n) ?? 0])
    const outs = new Map<string, Set<string>>(), indeg = new Map<string, number>(); for (const n of invNodes) { outs.set(n, new Set()); indeg.set(n, 0) }
    for (const r of craw) { const sq_ = (r.seq as string[]).filter(n => invNodes.has(n)); for (let i = 0; i + 1 < sq_.length; i++) { const a_ = sq_[i], b_ = sq_[i + 1]; if (a_ !== b_ && !outs.get(a_)!.has(b_)) { outs.get(a_)!.add(b_); indeg.set(b_, indeg.get(b_)! + 1) } } }
    let bl = [...bposf].map(([n, k]) => [colof.get(n)!, k] as [number, number]).sort((a, b) => cmpPy(a, b))
    // 補間の表は基準の行の位置が合意の値について単調な点だけ（12-18。合意の値のずれた錨 1 つで表が折れ、基準の行に無いノードの順位が飛ばないように）
    if (bl.length) { const ip = lisIdx(bl.map(x => x[1])), im = lisIdx(bl.map(x => -x[1])); bl = (im.length > ip.length ? im : ip).map(i => bl[i]) }
    if (bl.length) { const xs_ = bl.map(x => x[0]), ys_ = bl.map(x => x[1]); for (const n of invNodes) if (!bposf.has(n)) prio.set(n, [0, interp(colof.get(n)!, xs_, ys_) + 1e-3]) }
    const lt = (x: [[number, number], string], y: [[number, number], string]) => cmpPy([x[0][0], x[0][1], x[1]], [y[0][0], y[0][1], y[1]]) < 0
    const heap = new Heap<[[number, number], string]>(lt); for (const n of invNodes) if (indeg.get(n) === 0) heap.push([prio.get(n)!, n])
    const order_: string[] = []; const done_ = new Set<string>()
    while (order_.length < invNodes.size) {
      if (!heap.size) { let m_: string | null = null; for (const n of invNodes) { if (done_.has(n)) continue; if (m_ == null || cmpPy([...prio.get(n)!, idn(n)], [...prio.get(m_)!, idn(m_)]) < 0) m_ = n } indeg.set(m_!, 0); heap.push([prio.get(m_!)!, m_!]) }
      const [, n] = heap.pop(); if (done_.has(n)) continue
      done_.add(n); order_.push(n)
      for (const m_ of outs.get(n)!) { indeg.set(m_, indeg.get(m_)! - 1); if (indeg.get(m_) === 0 && !done_.has(m_)) heap.push([prio.get(m_)!, m_]) }
    }
    order_.forEach((n, k) => seg_pos.set(n, k))
  } else {
    invNodes = new Set(alln.filter(n => present.get(n)!.size === craw.length))
    ;(baseRow.seq as string[]).forEach((n, i) => { if (invNodes.has(n) && !seg_pos.has(n)) seg_pos.set(n, i) })
    let nseg = seg_pos.size; for (const r of craw) for (const n of r.seq) if (invNodes.has(n) && !seg_pos.has(n)) seg_pos.set(n, nseg++)
  }
  // 列の鍵 =（骨格の位置, 相, 枝の順位, 骨格からの bp）。相 0 = 最初の骨格より前、1 = 骨格のノード、2 = 骨格の後ろ（12-11）。
  //   骨格でない連なり（行の中で、隣り合う骨格の間）を、ノードを共有する連なりどうしで 1 つの枝にまとめ、枝ごとに続けて置く
  //   （以前は鍵が（骨格, bp）だけで、別々の経路のノードが bp で交互に並んだ）。枝の中は以前と同じく bp の順。
  //   どの行でも同じノード列（＝長さの並びも同じ）の枝どうしは 1 つの組にして列を分け合う（SNP など同じ長さの置き換えが 1 列に揃う）。
  //   組の順は 通る行の数の多い順 → 最小の行番号 → 組の番号。骨格のノードの相対順は変えない。Rust 版（native/msa_core）と同じ手順
  const keyof = new Map<string, [number, number, number]>(); const krun = new Map<string, number>()
  // 骨格の後ろ（相 2）の鍵は、そのノードを通る行のうち一番後ろの骨格の後ろに置く（12-18）。以前は最初に通った行の骨格で決まり、
  //   ある行では骨格 A の直後、別の行では A の後ろの骨格 B の後ろに来るノードが A の直後に置かれて、B を通る行で写しの列に回った（v2 8p23.1 CTSB の 1 bp）
  const setk = (n: string, v: [number, number, number], run: number) => { const o = keyof.get(n)
    if (!o || (run >= 0 && o[1] === 2 && v[1] === 2 && v[0] > o[0])) { keyof.set(n, v); if (run >= 0) krun.set(n, run) } }
  const runRows: number[] = [], runSeg: [number, number][] = [], runNodes: string[][] = []
  craw.forEach((r, ci) => {
    const sq: string[] = r.seq
    if (colof && colof.size) {
      const addRun = (ns: string[], seg: [number, number]) => { runRows.push(ci); runSeg.push(seg); runNodes.push(ns); return runNodes.length - 1 }
      const first = sq.findIndex(n => invNodes.has(n))
      if (first > 0) { const sp = seg_pos.get(sq[first])!; const run = addRun(sq.slice(0, first).reverse(), [sp, 0]); let back = 0; for (let i = first - 1; i >= 0; i--) { back += L(sq[i]); setk(sq[i], [sp, 0, -1 - back], run) } }
      const sidx: number[] = []; sq.forEach((n, i) => { if (invNodes.has(n)) sidx.push(i) })
      for (const i of sidx) setk(sq[i], [seg_pos.get(sq[i])!, 1, -1], -1)
      for (let z = 0; z + 1 < sidx.length; z++) { const a_ = sidx[z], b_ = sidx[z + 1]; const mid = sq.slice(a_ + 1, b_); if (!mid.length) continue
        const A_ = sq[a_], B_ = sq[b_]; let base_: string, seq_: string[]; if (seg_pos.get(A_)! <= seg_pos.get(B_)!) { base_ = A_; seq_ = mid } else { base_ = B_; seq_ = [...mid].reverse() }
        const sp = seg_pos.get(base_)!; const run = addRun(seq_, [sp, 2]); let off2 = L(base_); for (const n of seq_) { setk(n, [sp, 2, off2], run); off2 += L(n) } }
      if (sidx.length) { const last = sidx[sidx.length - 1]; if (last + 1 < sq.length) { const seg = seg_pos.get(sq[last])!; const ns = sq.slice(last + 1); const run = addRun(ns, [seg, 2]); let off2 = L(sq[last]); for (const n of ns) { setk(n, [seg, 2, off2], run); off2 += L(n) } } }
      else if (sq.length) { const run = addRun([...sq], [-1, 2]); let off2 = 0; for (const n of sq) { setk(n, [-1, 2, off2], run); off2 += L(n) } }
      return
    }
    let seg = -1, off2 = 0
    for (const n of sq) { const l = L(n); if (invNodes.has(n)) { seg = seg_pos.get(n)!; off2 = 0; setk(n, [seg, 0, -1], -1); off2 += l; continue } setk(n, [seg, 0, off2], -1); off2 += l }
  })
  // 骨格の後ろの連なりのノードの bp は、連なりをつないだ有向グラフの最長路で決め直す（12-11）。行ごとに入り口が違う 1 本の鎖
  //   （例: 長さの違う単純反復）でも、鎖の順に並ぶ（以前は入った行の bp で決まり、鎖の途中のノードが先頭に来て交互に並んだ）。閉路は (bp, id) の小さいノードで切る
  { const is2 = (n: string) => krun.has(n) && keyof.get(n)![1] === 2
    const inn = new Set<string>(), nodes2: string[] = [], outs2 = new Map<string, string[]>(), indeg2 = new Map<string, number>(), eset2 = new Set<string>()
    runNodes.forEach((ns, k) => { if (runSeg[k][1] !== 2) return
      for (const n of ns) if (is2(n) && !inn.has(n)) { inn.add(n); nodes2.push(n); outs2.set(n, []); indeg2.set(n, 0) }
      for (let i = 0; i + 1 < ns.length; i++) { const a = ns[i], b = ns[i + 1]; const e = a + '>' + b; if (a !== b && inn.has(a) && inn.has(b) && !eset2.has(e)) { eset2.add(e); outs2.get(a)!.push(b); indeg2.set(b, indeg2.get(b)! + 1) } } })
    const off = new Map<string, number>(); for (const n of nodes2) off.set(n, keyof.get(n)![2])
    const done = new Set<string>(); const st = nodes2.filter(n => indeg2.get(n) === 0).reverse()
    while (done.size < nodes2.length) {
      if (!st.length) { let mm: string | null = null; for (const n of nodes2) { if (done.has(n)) continue; if (mm == null || off.get(n)! < off.get(mm)! || (off.get(n)! === off.get(mm)! && idn(n) < idn(mm))) mm = n } st.push(mm!) }
      const u = st.pop()!; if (done.has(u)) continue; done.add(u)
      const ou = off.get(u)! + L(u)
      for (const v of outs2.get(u)!) { if (done.has(v)) continue; if (ou > off.get(v)!) off.set(v, ou); indeg2.set(v, indeg2.get(v)! - 1); if (indeg2.get(v) === 0) st.push(v) }
    }
    for (const n of nodes2) keyof.get(n)![2] = off.get(n)! }
  // 枝 = ノードを共有する連なりの集まり（union-find）→ 組 → 順位
  const crank: number[] = new Array(runNodes.length).fill(0)
  if (runNodes.length) {
    const par = new Map<string, string>(); const find = (x: string): string => { let r = x; while (par.get(r) !== r) r = par.get(r)!; let y = x; while (par.get(y) !== r) { const nx = par.get(y)!; par.set(y, r); y = nx } return r }
    for (const ns of runNodes) for (const n of ns) if (!par.has(n)) par.set(n, n)
    for (const ns of runNodes) for (let i = 0; i + 1 < ns.length; i++) { const a = find(ns[i]), b = find(ns[i + 1]); if (a !== b) par.set(b, a) }
    const compOfRun: string[] = [], cfirst = new Map<string, number>(), cuni = new Map<string, boolean>()
    const sameSeq = (a: string[], b: string[]) => a.length === b.length && a.every((x, i) => x === b[i])
    runNodes.forEach((ns, k) => { const c = find(ns[0]); compOfRun.push(c); const f = cfirst.get(c); if (f == null) { cfirst.set(c, k); cuni.set(c, true) } else if (!sameSeq(runNodes[f], ns)) cuni.set(c, false) })
    const clsKey = new Map<string, number>(), clsOfComp = new Map<string, number>(); let ncls = 0
    runNodes.forEach((_, k) => { const c = compOfRun[k]; if (clsOfComp.has(c)) return; const f = cfirst.get(c)!
      let id: number; if (cuni.get(c)) { const key = runSeg[f][0] + '|' + runSeg[f][1] + '|' + runNodes[f].map(n => L(n)).join(','); const v = clsKey.get(key); if (v != null) id = v; else { id = ncls++; clsKey.set(key, id) } } else id = ncls++
      clsOfComp.set(c, id) })
    const crow: Set<number>[] = Array.from({ length: ncls }, () => new Set<number>()); const cmin: number[] = new Array(ncls).fill(Infinity)
    runNodes.forEach((_, k) => { const cl = clsOfComp.get(compOfRun[k])!; crow[cl].add(runRows[k]); cmin[cl] = Math.min(cmin[cl], runRows[k]) })
    const ord = Array.from({ length: ncls }, (_, i) => i).sort((a, b) => (crow[b].size - crow[a].size) || (cmin[a] - cmin[b]) || (a - b))
    const rank: number[] = new Array(ncls).fill(0); ord.forEach((cl, r) => { rank[cl] = r })
    runNodes.forEach((_, k) => { crank[k] = rank[clsOfComp.get(compOfRun[k])!] })
  }
  const bykey = new Map<string, { key: number[]; ns: string[] }>()
  for (const n of alln) { const k3 = keyof.get(n); const key = k3 ? [k3[0], k3[1], krun.has(n) ? crank[krun.get(n)!] : 0, k3[2]] : [-2, 0, 0, idn(n)]; const ks = key.join('|'); if (!bykey.has(ks)) bykey.set(ks, { key, ns: [] }); bykey.get(ks)!.ns.push(n) }
  const groups: string[][] = []
  for (const { ns } of [...bykey.values()].sort((a, b) => cmpPy(a.key, b.key))) {
    const members = [...ns].sort((a, b) => present.get(b)!.size - present.get(a)!.size)
    const pools: [string[], Set<number>][] = []
    for (const n of members) { let put = false
      for (const pl of pools) { let dis = true; for (const x of present.get(n)!) if (pl[1].has(x)) { dis = false; break }
        if (dis && L(n) === L(pl[0][0])) { pl[0].push(n); for (const x of present.get(n)!) pl[1].add(x); put = true; break } }
      if (!put) pools.push([[n], new Set(present.get(n)!)]) }
    for (const pl of pools) groups.push(pl[0])
  }
  const gidx = new Map<string, number>(); groups.forEach((g_, gi_) => { for (const n_ of g_) if (!gidx.has(n_)) gidx.set(n_, gi_) })
  const copies_after = new Map<number, [number, string][]>()
  const lisLen = (v: number[]) => { const t_: number[] = []; for (const x of v) { const k_ = bisectLeft(t_, x); if (k_ === t_.length) t_.push(x); else t_[k_] = x } return t_.length }
  // 列の組の並び g（d＝多数派と逆向きの出現、w＝bp）を foldInv と同じ規則で折り返した後の LIS の長さ（12-22。リードの向きの選択用）
  const foldLis = (g: number[], d: boolean[], w: number[]) => { const v = g.slice(); let s = 0
    while (s < g.length) { let e = s; while (e + 1 < g.length && g[e + 1] < g[e]) e++
      if (e > s) { let fb = 0, tb = 0; for (let q = s; q <= e; q++) { tb += w[q]; if (d[q]) fb += w[q] } if (2 * fb > tb) for (let q = s; q <= e; q++) v[q] = g[s + e - q] }
      s = e + 1 }
    return lisLen(v) }
  if (craw !== raw) for (const r of raw) {
    if (!r.rdinfo) continue
    // リードの向き（12-22）: 両方の向きで foldInv と同じ折り返し（列の組が減り続ける区間のうち多数派と逆向きの塩基が過半のものを裏返す）をしてみて、
    //   折り返した後の列の組の LIS が長い向きを選ぶ。以前は折り返す前の全出現の LIS で比べたので、逆位を持つ株のリードで逆位の中が両側より長いと
    //   逆位の中が昇順になる向きが選ばれ、両側の共通の区間が骨格と逆順のまま残って（折り返しても前後が入れ替わったまま）列に置けずに落ちた
    //   （v2 CTRB1/2: 参照の並びが少数派。HG004・HG00235 のリードが逆位の端で切れ、全リードの鎖別の本数と合わない列が 15%）
    const sq_ = r.seq as string[]; const g_: number[] = [], d_: boolean[] = [], w_: number[] = []
    sq_.forEach((n_, k_) => { const gi = gidx.get(n_); if (gi == null) return; g_.push(gi); d_.push(r.occ_inv[k_] !== ((rc_votes.get(n_) ?? 0) > 0)); w_.push(L(n_)) })
    if (foldLis([...g_].reverse(), [...d_].reverse().map(x => !x), [...w_].reverse()) <= foldLis(g_, d_, w_)) continue
    const L_ = r.seq.length; r.seq = [...r.seq].reverse(); r.seqn = [...r.seqn].reverse(); r.occ_st = [...r.occ_st].reverse()
    r.occ_inv = [...r.occ_inv].reverse().map((x: boolean) => !x); r.occ0 = [...r.occ0].reverse().map((x: string) => rc(x)); normRow(r)
    r.strand = r.strand === '-' ? '+' : '-'; r.ends = [...r.ends].reverse()
    if (r.rins) r.rins = r.rins.map(([n_, k_, q_, i_]: any[]) => [n_, k_, q_, L_ - 1 - i_])
    const fo = new Map<string, number>(); (r.seq as string[]).forEach((n_, q) => { if (!fo.has(n_)) fo.set(n_, q) })
    r.inv = [...fo].filter(([, q]) => r.occ_inv[q]).map(([n_]) => n_)
  }
  // 行の中の逆位の区間を主の列に重ねる（12-18）。列の組の番号が隣どうしで減り続ける区間（骨格と逆の順に通る）のうち、塩基の過半が多数派と逆向きのものを、
  //   その区間だけ裏返して（順を逆に・各出現を相補鎖に）主の列に置き、逆位の帯を付ける（occ_flip）。
  //   以前はこの区間が写しの列（cp）に回り、行の文字が写しの列に散って逆位の帯と欠けが細かく入れ替わった（v2 CTRB1/2 の 17 kb 逆位の少数派 28 本）。Rust 版の fold_inv と同じ手順
  const foldInv = (r: any) => {
    const sq: string[] = r.seq; const n = sq.length; const fl = new Int32Array(n); r.occ_flip = fl   // 裏返した区間の番号（1 から。0 ＝裏返していない）
    const si: number[] = []; for (let k = 0; k < n; k++) if (gidx.has(sq[k])) si.push(k)
    const segs: [number, number][] = []; let s = 0
    while (s < si.length) { let e = s; while (e + 1 < si.length && gidx.get(sq[si[e + 1]])! < gidx.get(sq[si[e]])!) e++
      if (e > s) { let fb = 0, tb = 0; for (let q = s; q <= e; q++) { const k = si[q]; const l = L(sq[k]); tb += l; if (r.occ_inv[k] !== ((rc_votes.get(sq[k]) ?? 0) > 0)) fb += l } if (2 * fb > tb) segs.push([si[s], si[e]]) }
      s = e + 1 }
    if (!segs.length) return
    const seq2 = [...sq], st2 = [...r.occ_st], oi2 = [...r.occ_inv], o02 = [...r.occ0]
    segs.forEach(([a, b], z) => { for (let k = a; k <= b; k++) { const m = a + b - k; seq2[k] = sq[m]; st2[k] = r.occ_st[m]; oi2[k] = !r.occ_inv[m]; o02[k] = rc(r.occ0[m]); fl[k] = z + 1 } })
    r.seq = seq2; r.seqn = [...seq2]; r.occ_st = st2; r.occ_inv = oi2; r.occ0 = o02; normRow(r)
    r.rins = (r.rins || []).map(([n_, k_, q_, i_]: any[]) => { for (const [a, b] of segs) if (i_ >= a && i_ <= b) return [n_, k_, q_, a + b - i_]; return [n_, k_, q_, i_] })
  }
  const cset = new Set(craw)
  for (const r of [...raw.filter(r => cset.has(r)), ...raw.filter(r => !cset.has(r))]) {
    const mk = cset.has(r)
    foldInv(r)
    const seqi: number[] = []; (r.seq as string[]).forEach((n_, k_) => { if (gidx.has(n_)) seqi.push(k_) }); const seqr = seqi.map(k_ => r.seq[k_] as string); const gl = seqr.map(n_ => gidx.get(n_)!)
    r.occ_at = new Map<string, number>()
    const tails: number[] = [], tidx: number[] = [], prev = new Array(gl.length).fill(-1)
    gl.forEach((v, i_) => { const k_ = bisectLeft(tails, v); if (k_ > 0) prev[i_] = tidx[k_ - 1]; if (k_ === tails.length) { tails.push(v); tidx.push(i_) } else { tails[k_] = v; tidx[k_] = i_ } })
    const keep = new Set<number>(); let k_ = tidx.length ? tidx[tidx.length - 1] : -1; while (k_ >= 0) { keep.add(k_); k_ = prev[k_] }
    r.skip = new Set(); r.cps = new Set(); let anchor = -1, j_ = 0; const kept_g = new Set([...keep].map(q => gl[q]))
    for (let i_ = 0; i_ < seqr.length; i_++) { const n_ = seqr[i_]
      if (keep.has(i_)) { anchor = gl[i_]; j_ = 0; r.occ_at.set('g|' + gl[i_], seqi[i_]); continue }
      const key = `${anchor}|${j_}|${n_}`; j_++
      if (!copies_after.has(anchor)) copies_after.set(anchor, []); const lst = copies_after.get(anchor)!
      if (!lst.some(([a, b]) => a === j_ - 1 && b === n_)) { if (!mk) continue; lst.push([j_ - 1, n_]) }
      r.occ_at.set('c|' + key, seqi[i_]); r.cps.add(key); if (!kept_g.has(gl[i_])) r.skip.add(gl[i_]) }
  }
  const sortCp = (a: [number, string][]) => [...a].sort((x, y) => cmpPy(x, y))
  const final: [string[], string | null, number][] = []
  for (const c_ of sortCp(copies_after.get(-1) ?? [])) final.push([[c_[1]], `-1|${c_[0]}|${c_[1]}`, -1])
  const used_g = new Set<number>(); for (const r of raw) for (const k of r.occ_at.keys()) if (k.startsWith('g|')) used_g.add(Number(k.slice(2)))
  groups.forEach((g_, gi_) => { if (used_g.has(gi_)) final.push([g_, null, gi_]); for (const c_ of sortCp(copies_after.get(gi_) ?? [])) final.push([[c_[1]], `${gi_}|${c_[0]}|${c_[1]}`, gi_]) })
  let cols: any[] = []
  for (const [g, cpkey, gorig] of final) {
    const ri = g.findIndex(n => refbp.has(n)); const rb = ri >= 0 ? refbp.get(g[ri])! : null
    let w = 0; for (const n of g) w = Math.max(w, L(n)); if (w === 0) continue
    const meta = { nodes: g, rb, ri: ri >= 0 ? ri : null, nl: w, _cp: cpkey, _g: gorig, cp: cpkey != null ? 1 : 0 }
    const soffs = (k: number) => g.map(n => { const L_ = L(n); return k >= L_ ? -1 : ((rc_votes.get(n) ?? 0) > 0 ? L_ - 1 - k : k) })
    if (w <= CAP) for (let k = 0; k < w; k++) cols.push({ kind: 'base', off: k, so: soffs(k), ...meta })
    else { for (let k = 0; k < HEAD; k++) cols.push({ kind: 'base', off: k, so: soffs(k), ...meta }); cols.push({ kind: 'ell', bp: w, ...meta }); for (let k = w - TAIL; k < w; k++) cols.push({ kind: 'base', off: k, so: soffs(k), ...meta }) }
  }
  prof('列'); for (const c of cols) c._k = c._cp != null ? 'c|' + c._cp : 'g|' + c._g
  const cellchar = (r: any, c: any, which: string, k_: number | undefined): string => { if (k_ == null) return '-'; const s: string = r[which][k_]; if (c.kind === 'ell') return '~'; const k = c.off; return k < s.length ? s[k] : '-' }
  const firstNon = (s: string) => { for (let i = 0; i < s.length; i++) if (s[i] !== '-' && s[i] !== '~') return i; return -1 }
  const lastNon = (s: string) => { for (let i = s.length - 1; i >= 0; i--) if (s[i] !== '-' && s[i] !== '~') return i; return -1 }
  // 11-12: 行ごと・列ごとに文字列のキーで occ_at を引いていた（210 行 × 3 万列 × 2 回、全ゲノム BRCA2 1 kb で 1.2 秒）。
  //   列のキー → 列番号の表を 1 回作り、行ごとには持っている出現だけを列に配る
  const colsOfKey = new Map<string, number[]>(); cols.forEach((c, ci) => { const a = colsOfKey.get(c._k); if (a) a.push(ci); else colsOfKey.set(c._k, [ci]) })
  const nC = cols.length; const isEll = new Uint8Array(nC), offOf = new Int32Array(nC); cols.forEach((c, ci) => { isEll[ci] = c.kind === 'ell' ? 1 : 0; offOf[ci] = c.off ?? 0 })
  const rowStr = (occ: string[], oc: Int32Array) => { const buf = Buffer.allocUnsafe(nC)
    for (let ci = 0; ci < nC; ci++) { const k = oc[ci]; if (k < 0) { buf[ci] = 45; continue } if (isEll[ci]) { buf[ci] = 126; continue } const s0 = occ[k]; const o = offOf[ci]; buf[ci] = o < s0.length ? s0.charCodeAt(o) : 45 }
    return buf.toString('latin1') }
  const padDots = (sq: string) => { const i0 = firstNon(sq); if (i0 < 0) return '.'.repeat(sq.length); const i1 = lastNon(sq); return '.'.repeat(i0) + sq.slice(i0, i1 + 1) + '.'.repeat(sq.length - i1 - 1) }
  // 逆位の中で終わるリードの折り返しの継ぎ目（12-22）。foldInv で裏返した区間 [a,b] は、元の並びでは a の手前の出現が b に、b の後ろの出現が a に
  //   つながっている。リードが逆位の中で終わる（b が最後の出現）と、a の手前（逆位の外）と a（リードが逆位の奥で途切れた所）の間の列は
  //   リードが読んでいないのに '-'（欠失）で埋まり、全リードの鎖別の本数と合わず（v2 CTRB の逆位を持つ株で深さが 1.6 倍）、欠失にも見えた。
  //   その列を '.'（掛からない）にする。逆位の中で始まる（a が最初の出現）リードの b と b の後ろの間も同じ。逆位を貫くリードは継ぎ目に隙間が無い
  const foldGaps = (r: any, oc: Int32Array): [number, number][] => { const fl: Int32Array | undefined = r.occ_flip; if (!r.rdinfo || !fl) return []
    const n = fl.length; const ed: [number, number][] = []
    for (let a = 0; a < n;) { if (!fl[a]) { a++; continue } let b = a; while (b + 1 < n && fl[b + 1] === fl[a]) b++
      if (b === n - 1 && a > 0) ed.push([a - 1, a]); if (a === 0 && b < n - 1) ed.push([b, b + 1]); a = b + 1 }
    if (!ed.length) return []
    const lastC = new Map<number, number>(), firstC = new Map<number, number>(); for (let ci = 0; ci < oc.length; ci++) { const k = oc[ci]; if (k < 0) continue; lastC.set(k, ci); if (!firstC.has(k)) firstC.set(k, ci) }
    const out: [number, number][] = []; for (const [p, q] of ed) { const cl = lastC.get(p), cr = firstC.get(q); if (cl != null && cr != null && cr > cl + 1) out.push([cl + 1, cr - 1]) }
    return out }
  const undel = (sq: string, c0: number, c1: number) => sq.slice(0, c0) + sq.slice(c0, c1 + 1).replace(/-/g, '.') + sq.slice(c1 + 1)
  for (const r of raw) {
    const oc = new Int32Array(nC).fill(-1); for (const [k, v] of r.occ_at as Map<string, number>) { const cs = colsOfKey.get(k); if (cs) for (const ci of cs) oc[ci] = v }
    r._ocA = oc; r.seq = padDots(rowStr(r.occ, oc)); const o0: string[] = r.occ0, o1: string[] = r.occ; let same = o0.length === o1.length; for (let q = 0; same && q < o0.length; q++) if (o0[q] !== o1[q]) same = false
    r.seqt = same ? r.seq : padDots(rowStr(r.occ0, oc))   // 11-27: 向きを直していない行は同じ文字列（以前は 2 回作った）
    for (const [c0, c1] of foldGaps(r, oc)) { r.seq = undel(r.seq, c0, c1); r.seqt = undel(r.seqt, c0, c1) }
  }
  let ocShift = 0
  prof('行の文字列'); if (cols.length) {
    let t0 = 0; const hraw = raw.filter(r => !r.rdinfo)
    while (t0 < Math.min(40, cols.length - 1) && hraw.some(r => r.seq[t0] === '.' && !r.ends[0])) t0++
    let t1 = cols.length
    while (t1 - 1 > t0 && cols.length - t1 < 40 && hraw.some(r => r.seq[t1 - 1] === '.' && !r.ends[1])) t1--
    if (t0 || t1 < cols.length) { cols = cols.slice(t0, t1); ocShift += t0; for (const r of raw) { r.seq = r.seq.slice(t0, t1); r.seqt = r.seqt.slice(t0, t1) } }
  }
  const leafset = new Set(leaves)
  const isVar = (ci: number) => { const vals = new Set<string>(); for (const r of raw) if (!r.rdinfo) vals.add(r.seq[ci]); vals.delete('~'); vals.delete('.'); return vals.size > 1 }
  const intidx: number[] = []; cols.forEach((c, ci) => { if ((c.nodes as string[]).some(n => leafset.has(n))) intidx.push(ci) })
  let a: number, b: number
  // intidx・varidx は列の順に積むので先頭が最小・末尾が最大（11-12: Math.min(...a) は列が十数万を超えると呼び出しの段数あふれで落ちた。全ゲノム BRCA2 の 2 kb 窓）
  if (intidx.length) { a = Math.max(0, intidx[0] - 3); b = Math.min(cols.length, intidx[intidx.length - 1] + 4) }
  else { const varidx: number[] = []; cols.forEach((c, ci) => { if (c.variant || isVar(ci)) varidx.push(ci) }); [a, b] = varidx.length ? [Math.max(0, varidx[0] - 3), Math.min(cols.length, varidx[varidx.length - 1] + 4)] : [0, cols.length] }
  const max_cols = opt.cap === 0 ? 0 : MAX_COLS
  if (max_cols && b - a > max_cols) b = a + max_cols
  cols = cols.slice(a, b); ocShift += a; for (const r of raw) { r.seq = r.seq.slice(a, b); r.seqt = r.seqt.slice(a, b) }
  { const hr = raw.filter(r => !r.rdinfo); cols.forEach((c, ci) => { if (c.variant) { c.variant = true; return } let have = false, v0: string | undefined, nv = false   // 11-27: 2 種類目の文字が出たら止める（以前は列ごとに Set。値は同じ）
    for (const r of hr) { const ch = r.seq[ci]; if (ch === '~' || ch === '.') continue; if (!have) { have = true; v0 = ch } else if (ch !== v0) { nv = true; break } } c.variant = nv }) }
  prof('切り詰め'); for (const r of raw) { const A = r._ocA as Int32Array; r._oc = A.subarray(ocShift, ocShift + cols.length); r._ocA = undefined }   // 11-27（linear-speed）: 列ごとの出現の番号（−1＝無い）。以前は undefined 入りの配列に写していた（行 × 列、chr1 の窓で 1 秒）
  prof('_oc')
  // リードの、列に置かれなかった通過（株より多い周回・株に無い経路）を連なりごとに 1 つの印にする（10-29）
  for (const r of raw) {
    if (!r.rdinfo) continue
    const placed = new Map<number, [number, number]>()   // 出現 → 置かれた列の最初と最後。11-27: 全列をなめず、出現の列の鍵から（列は鍵ごとに 1 つなので同じ）
    { const lo0 = ocShift, hi0 = ocShift + cols.length; for (const [k, v] of r.occ_at as Map<string, number>) { const cs = colsOfKey.get(k); if (!cs) continue
        for (const c0 of cs) { if (c0 < lo0 || c0 >= hi0) continue; const ci = c0 - lo0; const e = placed.get(v); if (!e) placed.set(v, [ci, ci]); else { if (ci < e[0]) e[0] = ci; if (ci > e[1]) e[1] = ci } } } }
    const sq_: string[] = r.seqn; let i = 0; const ext: any[] = []
    if (!placed.size) continue
    const pk = [...placed.keys()].sort((x, y) => x - y); const lo_k = pk[0], hi_k = pk[pk.length - 1]
    while (i < sq_.length) {
      if (placed.has(i) || i < lo_k || i > hi_k) { i++; continue }
      let j = i; while (j < sq_.length && !placed.has(j)) j++
      const bases = (r.occ0 as string[]).slice(i, j).join('').replace(/-/g, '').replace(/\./g, '')
      if (bases) { let prv: number | null = null, nxt: number | null = null; { const lo = bisectLeft(pk, i); if (lo > 0) prv = pk[lo - 1]; const hi = bisectLeft(pk, j); if (hi < pk.length) nxt = pk[hi] }   // 11-27: 並べた鍵を二分探索（以前は切れ目ごとに全部の鍵をなめた。値は同じ）
        const [ci, side] = prv != null ? [placed.get(prv)![1], 1] : [placed.get(nxt!)![0], 0]
        const nn = sq_.slice(i, j); const kind = nn.every(n => gidx.has(n)) ? '株より多い周回' : '株に無い経路'
        ext.push([ci, side, bases, `${kind}（ノード ${nn.length} 個: ${nn.slice(0, 4).join(' ')}${nn.length > 4 ? ' …' : ''}）`]) }
      i = j
    }
    r.rext = ext
  }
  prof('リードの印'); // リードだけの挿入を列に対応させる: 格納向きの塩基 k-1 と k の間 → その 2 列の境界。片方しか無いときはある方の列の端
  if (raw.some(r => r.rins && r.rins.length)) for (const r of raw) {
    if (!r.rins || !r.rins.length) continue
    const so_at = new Map<string, number>(); const qset = new Set((r.rins as any[]).map(x => x[3]))   // 11-12: 挿入のある出現の列だけ（以前は全列 × 全ノード、0.8 秒）
    // 11-27（linear-speed）: 後で引く鍵（挿入ごとに 塩基 k-2..k+1 と ell）だけを置く。引く鍵の値は以前と同じ（ell は最初の列、他は最後の列）
    const want = new Map<number, Map<string, Set<number>>>(); for (const [n0, k, , q_] of r.rins as [string, number, string, number][]) { let m = want.get(q_); if (!m) want.set(q_, m = new Map()); let st = m.get(n0); if (!st) m.set(n0, st = new Set()); for (let d = -2; d <= 1; d++) st.add(k + d) }
    cols.forEach((c, ci) => { const q_ = r._oc[ci]; if (q_ < 0 || !qset.has(q_)) return; const wq = want.get(q_)!;
      (c.nodes as string[]).forEach((n, j) => { const ws = wq.get(n); if (!ws) return; const so_ = c.so; const v = so_ && j < so_.length ? so_[j] : null
        if (c.kind === 'ell') { const k = `${q_}|${n}|ell`; if (!so_at.has(k)) so_at.set(k, ci) } else if (v != null && v >= 0 && ws.has(v)) so_at.set(`${q_}|${n}|${v}`, ci) }) })
    const out_: any[] = []
    for (const [n0, k, sq_, q_] of r.rins as [string, number, string, number][]) {
      const g = (kk: number | string) => so_at.get(`${q_}|${n0}|${kk}`)
      const a_ = g(k - 1), b_ = g(k); let ci: number, side: number
      if (a_ != null && b_ != null) { ci = Math.max(a_, b_); side = 0 }
      else if (b_ != null) { ci = b_; side = (g(k + 1) ?? b_ + 1) > b_ ? 0 : 1 }
      else if (a_ != null) { ci = a_; side = (g(k - 2) ?? a_ - 1) < a_ ? 1 : 0 }
      else if (g('ell') != null) { ci = g('ell')!; side = 2 }
      else continue
      if (r.seq[ci] === '.') continue
      out_.push([ci, side, sq_])
    }
    r.rins = out_
  }
  prof('リードの挿入'); let gseq = -1; let lastKey: string | null = null
  for (const c of cols) { const key = JSON.stringify(c.nodes); if (lastKey !== key) { gseq++; lastKey = key } c.g = gseq }
  const invcols = (r: any) => { const out_: number[][] = []; let st_: number | null = null
    // 11-27（linear-speed）: 出現ごとの「逆向き」を先に 1 回だけ求める（以前は列ごとに Map を引いた。行 × 列）。値は同じ
    // 12-18: 裏返して主の列に重ねた区間（occ_flip）は丸ごと逆位。同じ区間の中の欠け（行に出現の無い列）では帯を切らない
    const O = r._oc as Int32Array; const FS: Int32Array = r.occ_flip; const fq = (k_: number) => (FS[k_] > 0) || (r.occ_inv[k_] !== ((rc_votes.get(r.seqn[k_]) ?? 0) > 0)); const nO = Math.max(r.occ_inv.length, r.seqn.length); const F = new Uint8Array(nO); for (let k = 0; k < nO; k++) F[k] = fq(k) ? 1 : 0
    let pend = -1, lseg = 0
    for (let ci = 0; ci < cols.length; ci++) { const k_ = O[ci]
      if (k_ < 0) { if (st_ != null) { if (lseg > 0) { if (pend < 0) pend = ci } else { out_.push([st_, ci - 1]); st_ = null } } continue }
      const f_ = k_ < nO ? F[k_] === 1 : fq(k_); const sg = f_ ? (FS[k_] ?? 0) : 0
      if (st_ != null && pend >= 0 && !(f_ && sg === lseg)) { out_.push([st_, pend - 1]); st_ = null }
      pend = -1
      if (f_) { if (st_ == null) st_ = ci; lseg = sg } else if (st_ != null) { out_.push([st_, ci - 1]); st_ = null } }
    if (st_ != null) out_.push([st_, (pend >= 0 ? pend : cols.length) - 1]); return out_ }
  // コンティグの主な向きと逆に通る行（cflip）: 行が塩基を持つ列の最初から最後までを 1 本の逆位の帯に
  const ctgInvCols = (r: any) => { let a = -1, b = -1; cols.forEach((_c, ci) => { if (r._oc[ci] >= 0) { if (a < 0) a = ci; b = ci } }); return a >= 0 ? [[a, b]] : [] }
  const invmaj = (r: any) => { const iv = new Set(r.inv); return [...r.cells.keys()].filter((n: string) => iv.has(n) !== ((rc_votes.get(n) ?? 0) > 0)) }
  prof('群の番号'); const ord = raw.map((_, i) => i).sort((i, j) => cmpPy([!raw[i].isref, raw[i].seq, raw[i].label], [!raw[j].isref, raw[j].seq, raw[j].label]) || i - j)
  const rows2 = ord.map(i => raw[i])
  const aid = new Map<string, number>(); let nu = 0; for (const r of rows2) { if (!aid.has(r.seq)) aid.set(r.seq, nu++); r.allele = aid.get(r.seq) }
  const anc = cols.filter(c => c.rb).map(c => [c.rb, c.nodes]); let refname: string | null = null; let minA: any = null
  for (const x of anc) if (minA == null || cmpPy(x, minA) < 0) minA = x
  if (minA) { const n_ = (minA[1] as string[]).find(n => refcid.has(n)); if (n_ != null) { const rr = con.prepare('SELECT name FROM ref_contigs WHERE contig_id=?').get(refcid.get(n_)) as { name: string } | undefined; refname = rr ? rr.name : null } }
  prof('並べ替え・アレル'); const pick = (c: any) => { const o: any = {}; for (const k of ['kind', 'nodes', 'g', 'rb', 'variant', 'off', 'bp', 'so', 'nl', 'cp', 'ri']) if (k in c) o[k] = c[k]; return o }
  // 12-15（mem）: 列の署名 colsig（列の JSON の FNV-1a 64、Rust 版と同じ式）と、readsOnly（リードの行だけ。列と株の行を省く）
  const colsOut = cols.map(pick); const colsig = fnv64hex(JSON.stringify(colsOut).slice(1, -1)); const RO = !!(req.readsOnly && req.reads)
  return { name: label, bp: minA ? minA[0] : null, refname, nrow: rows2.length, nallele: nu, scan: { leaves: leaves.length, contigs: pis.length, tokens: ntokAll },
    ncol: colsOut.length, colsig, ...(RO ? { readsOnly: true, zr: rows2.flatMap((r, z) => (r.rdinfo ? [z] : [])), ha: rows2.filter(r => !r.rdinfo).map(r => r.allele) } : {}),
    ...(RO ? {} : { rcn: (() => { const s = new Set<string>(); for (const c of colsOut) for (const n of c.nodes as string[]) if ((rc_votes.get(n) ?? 0) > 0) s.add(n); return [...s].map(idn) })() }),   // 12-18: 逆相補で並べたノード（readtally の裏返し）
    cols: RO ? [] : colsOut,
    rows: (RO ? rows2.filter(r => r.rdinfo) : rows2).map(r => ({ pi: r.pi ?? null, samp: r.samp, label: r.label, path: r.path, strand: r.strand, seq: r.seq, isref: r.isref, allele: r.allele, inv: invmaj(r), invc: r.cflip ? ctgInvCols(r) : invcols(r), cinv: !!r.cflip, hseq: r.hseq ?? '', read: r.rdinfo,
      rins: r.rdinfo ? (((r.rins || []).concat(r.rext || [])).length ? (r.rins || []).concat(r.rext || []) : null) : null, seqt: r.seqt !== r.seq ? r.seqt : null, ends: r.ends ?? [false, false], brk: r.brk ?? [] })) }
}

/** FNV-1a 64（UTF-8 のバイト列）を 16 桁の 16 進で。Rust 版（msa_core の colsig）と同じ値 */
export function fnv64hex(str: string): string {
  const b = Buffer.from(str, 'utf8'); let lo = 0x84222325, hi = 0xcbf29ce4
  for (let i = 0; i < b.length; i++) { lo = (lo ^ b[i]) >>> 0; const a = lo * 0x1b3; const nlo = a >>> 0; const carry = Math.floor(a / 4294967296); hi = (Math.imul(hi, 0x1b3) + carry + ((lo << 8) >>> 0)) >>> 0; lo = nlo }
  return hi.toString(16).padStart(8, '0') + lo.toString(16).padStart(8, '0')
}
// Rust 版に渡す材料を作り、結果の JSON を組み立てる。材料が想定外（型が違う等）なら null（JS 版で続ける）
function nativeTail(nat: NonNullable<ReturnType<typeof msaNative>>, C: MsaCtx, con: Database.Database, runs: any[], seqleaf: Map<string, string>, refbp: Map<string, number>, refcid: Map<string, number>, leaves: string[], RDIR: Map<number, number>,
  o: { label: string; nContigs: number; ntokAll: number; cap: number; maxCols: number; prof: boolean; readsOnly: boolean }): RawObj | null {
  const t0 = Date.now(); const isInt = (x: unknown) => typeof x === 'number' && Number.isSafeInteger(x)
  let n = 0; for (const r of runs) n += r.ids.length
  const gid = new Float64Array(n), ordv = new Float64Array(n), ors = new Uint8Array(n)
  // 合意の並び（JS 版の dcache と同じ値。-1 ＝無い）
  let ordOf: ((d: number) => number) | null = null
  if (C.orderOf) { const ds: number[] = []; for (const r of runs) for (const t of r.ids as number[]) ds.push(t); const m = C.orderOf(ds); ordOf = d => (d >= 0 ? Number(m.get(d) ?? -1) : -1) }
  else if (C.order) { const A = C.order; ordOf = d => (d >= 0 && d < A.length ? Number(A[d]) : -1) }
  let p = 0; const mr: any[] = []
  for (const r of runs) {
    if (typeof r.label !== 'string' || typeof r.samp !== 'string' || typeof r.path !== 'string' || typeof r.isref !== 'boolean' || !(r.pi == null || typeof r.pi === 'number')) return null
    const ids = r.ids as number[], oo = r.ors as ArrayLike<number>
    for (let i = 0; i < ids.length; i++) { gid[p] = C.idOf(ids[i]); ordv[p] = ordOf ? ordOf(ids[i]) : -1; ors[p] = oo[i] ? 1 : 0; p++ }
    let rd: any = null
    if (r.rd) { const m = r.rd, d = m.d
      if (!isInt(m.aln) || typeof m.sample !== 'string' || !(m.group === undefined || typeof m.group === 'string') || typeof m.name !== 'string' || !(m.mapq === null || typeof m.mapq === 'number') || !isInt(d.path_start) || typeof d.cs !== 'string') return null
      const tg: number[] = [], to: number[] = []; for (const [g, b] of m.toks as [number, boolean][]) { if (!isInt(g)) return null; tg.push(g); to.push(b ? 1 : 0) }
      rd = { aln: m.aln, sample: m.sample, ...(m.group !== undefined ? { group: m.group } : {}), name: m.name, mapq: m.mapq, ps: d.path_start, cs: d.cs, tg, to, i0: m.i0, i1: m.i1, tix: r.tix } }
    mr.push({ label: r.label, samp: r.samp, path: r.path, isref: r.isref, pi: r.pi ?? null, dir: r.pi == null ? null : (RDIR.get(r.pi) ?? null), n: ids.length, brk: r.brk, cend: r.cend, rd })
  }
  const seqIds: number[] = [], seqs: string[] = []; for (const [k, v] of seqleaf) { if (typeof v !== 'string') return null; seqIds.push(idn(k)); seqs.push(v) }
  const rbIds: number[] = [], rbV: number[] = []; for (const [k, v] of refbp) { rbIds.push(idn(k)); rbV.push(v) }
  const meta = { label: o.label, nLeaves: leaves.length, nContigs: o.nContigs, ntokAll: o.ntokAll, cap: o.cap, maxCols: o.maxCols, hasOrder: !!(C.orderOf || C.order), leaves: leaves.map(idn),
    runs: mr, seqIds, seqs, rbIds, rbV, rcIds: [...refcid.keys()].map(idn), prof: o.prof, readsOnly: o.readsOnly }
  const tA = Date.now(); const ms = JSON.stringify(meta); const tB = Date.now()
  const out = nat.msaCompute(ms, gid, ordv, ors); if (o.prof) console.error(`[msa] Rust 版: 材料 ${tB - t0} ms（うち JSON ${tB - tA} ms、${ms.length} 字）・呼び出し ${Date.now() - tB} ms`); if (!out) return null
  let refname: string | null = null
  if (out.refNode != null) { const c = refcid.get('n' + out.refNode); const rr = con.prepare('SELECT name FROM ref_contigs WHERE contig_id=?').get(c) as { name: string } | undefined; refname = rr ? rr.name : null }
  return { __rawParts: [out.head + JSON.stringify(refname), out.tail] }
}
