// 樹形図の枝の折りたたみ（12-17）。木（travTree.ts の Clade）と規則から、行に出す株の並びと、畳んだまとまりを決める。描画も DOM も持たない。
//   優先の順: 1 必ず出す株（always＝固定・抜き出し、soft＝選んだ株） → 2 手で開閉した枝（rules。後のものが勝つ） → 3 高さの閾値（cut）
//   畳む枝の中に違いのある株（label が違う）がいるときは、値ごとに 1 行ずつに分ける（見たい違いが隠れないように）
import type { Clade } from './travTree'

/** close＝s に含まれる枝を畳む、open＝s に当たる枝を 1 段だけ開く（子は閾値か外側の close に従う）、all＝s に含まれる枝をすべて開く。s は株の番号（木が作り直されても意味を持つように、枝でなく株の集合で持つ） */
export type FoldRule = { m: 'close' | 'open' | 'all'; s: Set<number> }
export type FoldOpt = {
  cut: number                                   // この高さ以下の枝を畳む（-1＝畳まない）
  rules: FoldRule[]
  always: Set<number>; soft: Set<number>        // soft は、枝の株が全部 soft なら効かない（枝ごと選んでから畳めるように）
  label: (h: number) => string
  expand?: (h: number) => number[]              // 葉が代表の株のとき、そのまとまりの株
  pick?: (cand: number[], all: number[]) => number   // 代表の選び方（無ければ先頭。行数を数えるだけのとき）
}
export type FoldOut = { rows: number[]; groups: Map<number, number[]>; cladeOf: Map<number, Clade> }

const inside = (c: Clade, s: Set<number>) => { if (c.leaves.length > s.size) return false; for (const h of c.leaves) if (!s.has(h)) return false; return true }

/** open の規則が指す枝: s との重なり（Jaccard）が最も大きい枝。半分も重ならなければ無し。その枝と祖先を返す（祖先も開かないと見えない） */
function openPath(tops: Clade[], s: Set<number>): Set<Clade> {
  const out = new Set<Clade>(); let best = 0.5, at = -1; const chain: Clade[] = []
  const cnt = (c: Clade) => { let n = 0; for (const h of c.leaves) if (s.has(h)) n++; return n }
  let level = tops
  while (level.length) { let c: Clade | null = null, n = 0; for (const k of level) { const m = cnt(k); if (m > n) { n = m; c = k } }
    if (!c) break; chain.push(c); const j = n / (c.leaves.length + s.size - n); if (j > best) { best = j; at = chain.length - 1 } level = c.kids }
  for (let i = 0; i <= at; i++) out.add(chain[i])
  return out
}

export function foldTree(tops: Clade[], o: FoldOpt): FoldOut {
  const rows: number[] = [], groups = new Map<number, number[]>(), cladeOf = new Map<number, Clade>()
  const paths = o.rules.map(r => r.m === 'open' ? openPath(tops, r.s) : null); const dry = !o.pick
  const visit = (c: Clade) => {
    if (!dry) { c.rep = undefined; c.reps = undefined; c.collapsed = false }
    let shut = c.h <= o.cut && c.kids.length > 0
    for (let i = 0; i < o.rules.length; i++) { const r = o.rules[i]; if (r.m === 'open') { if (paths[i]!.has(c)) shut = false } else if (inside(c, r.s)) shut = r.m === 'close' }
    const leaf = !c.kids.length; if (!leaf && !shut) { c.kids.forEach(visit); return }
    const mem = o.expand ? c.leaves.flatMap(h => o.expand!(h)) : c.leaves
    if (mem.length === 1) { rows.push(mem[0]); if (!dry) c.rep = mem[0]; return }
    const nsoft = mem.reduce((n, h) => n + (o.soft.has(h) ? 1 : 0), 0); const softOn = nsoft > 0 && nsoft < mem.length
    const cls = new Map<string, number[]>(), single: number[] = []
    for (const h of mem) { if (o.always.has(h) || (softOn && o.soft.has(h))) { single.push(h); continue } const k = o.label(h); const a = cls.get(k); if (a) a.push(h); else cls.set(k, [h]) }
    const n = cls.size + single.length
    if (n === mem.length && !leaf) { c.kids.forEach(visit); return }   // 1 株ずつに分かれるなら畳む意味が無い（ふつうの枝として描く）
    if (dry) { for (let i = 0; i < n; i++) rows.push(-1); return }
    const lv = new Set(c.leaves); const reps: number[] = []
    for (const a of [...cls.values()].sort((p, q) => q.length - p.length)) { const cand = a.filter(h => lv.has(h)); const rep = a.length === 1 ? a[0] : cand.length ? o.pick!(cand, cand) : a[0]
      reps.push(rep); if (a.length > 1) groups.set(rep, [rep, ...a.filter(h => h !== rep)]) }
    reps.push(...single); c.collapsed = true; c.rep = reps[0]; c.reps = reps; for (const r of reps) cladeOf.set(r, c); rows.push(...reps)
  }
  tops.forEach(visit); return { rows, groups, cladeOf }
}

/** 行数が n 以下になる最も低い閾値（高さ）。畳まない株・手で開いた枝のために届かないときは、いちばん畳んだときの閾値と行数を返す */
export function cutForRows(tops: Clade[], o: Omit<FoldOpt, 'cut' | 'pick'>, n: number): { cut: number; rows: number } {
  const hs = new Set<number>(); const walk = (c: Clade) => { if (c.kids.length) { hs.add(c.h); c.kids.forEach(walk) } }; tops.forEach(walk)
  const v = [-1, ...[...hs].sort((a, b) => a - b)]; const cnt = (i: number) => foldTree(tops, { ...o, cut: v[i] }).rows.length
  let lo = 0, hi = v.length - 1; const nh = cnt(hi); if (nh > n) return { cut: v[hi], rows: nh }
  while (lo < hi) { const m = (lo + hi) >> 1; if (cnt(m) <= n) hi = m; else lo = m + 1 }
  return { cut: v[lo], rows: cnt(lo) }
}

/** 木を keep の株だけに刈る（固定した木を、絞り込みや群ごとに使う）。高さは元のまま */
export function pruneTree(c: Clade, keep: Set<number>): Clade | null {
  if (!c.kids.length) return keep.has(c.leaves[0]) ? { leaves: c.leaves.slice(), size: c.size, h: c.h, kids: [] } : null
  const ks = c.kids.map(k => pruneTree(k, keep)).filter((k): k is Clade => !!k)
  if (!ks.length) return null; if (ks.length === 1) return ks[0]
  return { leaves: ks.flatMap(k => k.leaves), size: ks.reduce((a, k) => a + k.size, 0), h: c.h, kids: ks }
}

/** 株の名前の検索語（カンマ・読点・空白・改行区切り）。名前の一部、または属性表の値（完全一致）。大文字小文字は見ない */
export function parseHapQuery(q: string): string[] { return [...new Set(q.toLowerCase().split(/[,、，;\s]+/).filter(Boolean))] }
