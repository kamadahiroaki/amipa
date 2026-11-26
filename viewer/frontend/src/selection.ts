// 選択の一本化（11-25、段階 1。設計 amipa-lab/plans/selection-inspector.md §3）。
//   選択は 2 種類だけ: 「いま調べているもの」（focus、1 個）と「選んだ株」（strains、ハプロタイプの集合）。
//   App（React）と Linear（travRender.ts、素の DOM）の両方が読み書きするので、React の state ではなくこの小さな外部ストアに置く。
//   App は useSyncExternalStore で、Linear は subscribe で読む。
//   比較の枠（cmp、段階 4）: 枠 A・B と向き。「比べる」で run が増え、App が結果の窓（ComparePanel.tsx）を開く。
import { contigOf, splitPath } from './pathNames'

export const PATH_COLORS = [
  0xe03131, 0x2f9e44, 0x1971c2, 0xe67700,
  0x7048e8, 0x099268, 0xc2255c, 0x5c7cfa,
  0x862e9c, 0x66a80f, 0xe8590c, 0x0c8599,
]

export type Focus =
  | { kind: 'node'; name: string; layer?: number }
  | { kind: 'edge'; eid?: number; layer: number; source: string; target: string }
  | { kind: 'interval'; hap: string; path: string; start: number; end: number   // 0 始まり・終端を含まない、パスの座標
      pid?: number; t0?: number; t1?: number; x0?: number; x1?: number; dir?: number
      origin: 'graph' | 'linear' | 'typed' | 'insertion' | 'route'; note?: string }
  | { kind: 'read'; aln: number; name?: string }
export type Slot = Focus | { kind: 'typed-seq'; name: string; seq: string } | null
export interface Strain { name: string; color: number }
export interface SelState {
  focus: Focus | null
  strains: Map<string, Strain>          // 鍵は株の名前の正規形（strainKey）。挿入の順を保つ（チップの並び）
  cmp: { a: Slot; b: Slot; orient: 'auto' | 'fwd' | 'rcB'; shared: boolean; run: number }   // run: 「比べる」を押した回数（App が結果の窓を開く）
  pendingStart: Focus | null
}

/** 株の名前の正規形。Linear の行（GRCh38#0）とパス群（GRCh38）で同じ株を同じ鍵にする（末尾の #0 だけ落とす） */
export const strainKey = (name: string): string => name.replace(/#0$/, '')

let st: SelState = { focus: null, strains: new Map(), cmp: { a: null, b: null, orient: 'auto', shared: false, run: 0 }, pendingStart: null }
const subs = new Set<() => void>()
function set(next: Partial<SelState>) { st = { ...st, ...next }; for (const f of [...subs]) f() }

export const sel = {
  get: (): SelState => st,
  subscribe(fn: () => void): () => void { subs.add(fn); return () => { subs.delete(fn) } },

  setFocus(f: Focus | null) { if (f === st.focus) return; set({ focus: f, pendingStart: null }) },
  clearFocus() { if (st.focus || st.pendingStart) set({ focus: null, pendingStart: null }) },

  /** 選んだ株の中から name に当たるものの鍵（無ければ null）。ハプロタイプ番号の無い鍵（ecoli の GCF_x と GCF_x#1）も同じ株とみなす */
  find(name: string): string | null {
    if (!st.strains.size) return null
    const k = strainKey(name); if (st.strains.has(k)) return k
    const b = k.replace(/#\d+$/, ''); if (b !== k && st.strains.has(b)) return b
    for (const key of st.strains.keys()) if (key.replace(/#\d+$/, '') === k) return key
    return null
  },
  /** 株の色（選んでいなければ undefined）。名前は Linear の行の名前でもパス群の鍵でもよい */
  colorOf(name: string): number | undefined { const k = sel.find(name); return k ? st.strains.get(k)!.color : undefined },
  has(name: string): boolean { return sel.find(name) != null },
  names(): string[] { return [...st.strains.values()].map(s => s.name) },

  /** 株を足す・外す。足すときは使われていない色から順に。on 省略は切り替え */
  toggle(name: string, on?: boolean) { sel.setMany([name], on ?? !sel.has(name)) },
  setMany(names: string[], on: boolean) {
    const m = new Map(st.strains); let changed = false
    const used = new Set([...m.values()].map(v => v.color)); let i = m.size
    for (const n of names) {
      const k = strainKey(n)
      const hit = sel.find(n)
      if (!on) { if (hit && m.delete(hit)) changed = true; continue }
      if (hit || m.has(k)) continue
      const color = PATH_COLORS.find(c => !used.has(c)) ?? PATH_COLORS[i % PATH_COLORS.length]
      used.add(color); i++; m.set(k, { name: n, color }); changed = true
    }
    if (changed) set({ strains: m })
  },
  /** 選んだ株をこの並びに置き換える（色は並び順で割り当て直す） */
  replace(names: string[]) {
    const m = new Map<string, Strain>(); names.forEach((n, i) => { const k = strainKey(n); if (!m.has(k)) m.set(k, { name: n, color: PATH_COLORS[i % PATH_COLORS.length] }) })
    set({ strains: m })
  },
  clearStrains() { if (st.strains.size) set({ strains: new Map() }) },

  // 比較の枠（11-26、段階 4）
  setCmp(which: 'a' | 'b', v: Slot) { set({ cmp: { ...st.cmp, [which]: v } }) },
  swapCmp() { set({ cmp: { ...st.cmp, a: st.cmp.b, b: st.cmp.a } }) },
  setCmpOpt(o: Partial<Pick<SelState['cmp'], 'orient' | 'shared'>>) { set({ cmp: { ...st.cmp, ...o } }) },
  runCompare(a?: Slot, b?: Slot) { set({ cmp: { ...st.cmp, ...(a !== undefined ? { a } : {}), ...(b !== undefined ? { b } : {}), run: st.cmp.run + 1 } }) },
}

// ---- URL（共有・再現。§3.2）: focus=n:<名前> / e:<source>,<target>@<層> / i:<パス名>:<start>-<end> / r:<aln>、haps=株,株 ----
export function focusToParam(f: Focus | null): string | null {
  if (!f) return null
  if (f.kind === 'node') return 'n:' + f.name
  if (f.kind === 'edge') return `e:${f.source},${f.target}@${f.layer}`
  if (f.kind === 'interval') return `i:${f.path}:${f.start}-${f.end}`
  if (f.kind === 'read') return 'r:' + f.aln
  return null
}
export function focusFromParam(v: string | null): Focus | null {
  if (!v) return null
  if (v.startsWith('n:') && v.length > 2) return { kind: 'node', name: v.slice(2) }
  let m = /^e:([^,]+),([^@]+)@(\d+)$/.exec(v); if (m) return { kind: 'edge', source: m[1], target: m[2], layer: Number(m[3]) }
  m = /^i:(.+):(\d+)-(\d+)$/.exec(v)
  if (m) { const path = m[1]; const sp = splitPath(path); const hap = sp.hap != null ? `${sp.sample}#${sp.hap}` : sp.sample; return { kind: 'interval', hap, path, start: Number(m[2]), end: Number(m[3]), origin: 'typed' } }
  m = /^r:(\d+)$/.exec(v); if (m) return { kind: 'read', aln: Number(m[1]) }
  return null
}

/** 区間の見出し: コンティグ名と 1 始まり・両端を含む範囲（中は 0 始まり・終端を含まない）。表示の前で 1 を足すのはここだけ */
export function intervalLabel(f: { path: string; start: number; end: number }): { ctg: string; range: string; len: number } {
  const ctg = contigOf(f.path)   // PanSN の株の部分・vg の #0・部分範囲 [a-b] を落とす（pathNames.ts）
  return { ctg, range: `${(f.start + 1).toLocaleString()}–${f.end.toLocaleString()}`, len: Math.max(0, f.end - f.start) }
}

/** 比較の枠の表示名 */
export function slotLabel(v: Slot): string {
  if (!v) return '（空）'
  if (v.kind === 'typed-seq') return `貼り付け ${v.name}（${v.seq.length.toLocaleString()} bp）`
  if (v.kind === 'node') return `ノード ${v.name}`
  if (v.kind === 'interval') { const iv = intervalLabel(v); return `${v.hap} ${iv.ctg}:${iv.range}（${iv.len.toLocaleString()} bp）` }
  if (v.kind === 'edge') return `辺 ${v.source}—${v.target}`
  return `リード ${v.aln}`
}
/** URL の cmpA・cmpB（貼り付けた配列は載せない） */
export const slotToParam = (v: Slot): string | null => v && v.kind !== 'typed-seq' ? focusToParam(v) : null

