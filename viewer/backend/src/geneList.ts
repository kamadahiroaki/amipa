// 表示範囲の遺伝子の一覧（Linear の Genes パネル、12-11）。GET /api/trav/genelist?db&x0&x1&gset
//   遺伝子のモデル（/trav/genes）は株ごとの写しを全部返すので、ヒト v2（464 株）では数十遺伝子の窓で上限（3 万）を超える。一覧は株ごとの写しを
//   サーバで「同じ遺伝子」ごとに束ね、1 遺伝子 1 行（名前・種類・範囲・向き・株の数・違いのある株）だけを返す。
//   束ね方: 参照の注釈を写したもの（proj）と株の注釈の対応（orth）は、その元の遺伝子（gid）で。どちらも無い注釈は名前で、座標の重なる塊ごとに。
//   読むのは .genex の窓のビン（遺伝子のモデルと同じ索引）の必要な列だけ（子・事象の blob は読まない）。.genex の無い DB は /trav/genes の結果を束ねる。
//   有界: 写しの行数の上限（AMIPA_GENELIST_ROWS、既定 800,000）を先に数えて断る・2,048 行ごとに取り消しと時間の上限（travCancel）
import { checkCancel } from './travCancel'
import { openGeneX, genexCount, type GeneX } from './genex'
import { contigOf } from './pathNames'
import { type Trav, type TravRow, genesPathOf, gsetMask, travGenes, txRows, effFloor, refHidOf, bpOf } from './trav'
import { openGeneFunc, funcOf, type FuncRow } from './geneFunc'

const ROWS_MAX = Number(process.env.AMIPA_GENELIST_ROWS) || 800_000
const GROUPS_MAX = Number(process.env.AMIPA_GENELIST_GROUPS) || 20_000
const LOF_ST = ['ok', 'fs', 'trunc', 'nostart', 'nocds', 'partial', 'refdiff']   // genex_build.py と同じ並び（trav.ts の LOF_ST）
const VA_ST = ['', 'ok', 'lof', 'partial', 'refdiff', 'unaligned', 'nosrc']      // trav.ts の VA_ST

type Inst = { gid: number; hid: number; pid: number; x0: number; x1: number; name: string | null; locus: string | null; type: string | null; product: string | null; strand: string | null; start: number; end: number
  pseudo: number | boolean | null; proj: number | null; orth: number | null; frac: number | null; gs?: number | null; lof_st?: number | null; va?: number | null; vb?: number | null; lof?: any; vfx?: any }

/** 機能喪失の目安の分類（画面の lofKind と同じ規則）: 'lof'（赤枠・点線の枠）・'refdiff'（参照が外れ値）・null。kind は fs/trunc/nostart/start_lost/stop_gained… */
function lofOf(g: Inst): { st: 'lof' | 'refdiff' | null; kind?: string } {
  let a = '', aty: string | null = null
  if (g.vfx) { a = g.vfx.a || ''; aty = g.vfx.aty || null }
  else if (g.va != null || g.vb != null) { a = VA_ST[(g.va ?? 0) & 15] || ''; const k = g.va != null ? g.va >> 4 : 0; aty = k ? ['syn', 'mis', 'stop_gained', 'stop_lost', 'start_lost', 'ins', 'del', 'fs'][k] ?? null : null }
  const cut = g.vfx ? g.vfx.cut : a === 'partial' && g.va != null ? ['', 'end', 'gap', 'del', 'unanch'][g.va >> 4] : null
  if (a === 'partial' && cut === 'del') return { st: 'lof', kind: 'partial_del' }   // 12-21: コンティグは続くのに CDS の一部が無い＝機能喪失に数える（画面の lofKind の cutdel）
  const hasV = !!g.vfx || g.va != null || g.vb != null
  if (hasV && a === 'nosrc') return { st: null }
  if (a === 'lof') return { st: 'lof', kind: aty || 'lof' }
  if (a === 'refdiff') return { st: 'refdiff' }
  if (a === 'ok') return { st: null }
  const st = g.lof ? g.lof.st : g.lof_st != null ? LOF_ST[g.lof_st] : null
  if (st === 'fs' || st === 'trunc' || st === 'nostart') return { st: 'lof', kind: st }
  if (st === 'refdiff') return { st: 'refdiff' }
  return { st: null }
}

/** 株の集合を base64 のビット列に（hid → ビット） */
function bits(hids: Iterable<number>, H: number): string { const a = new Uint8Array((H + 7) >> 3); for (const h of hids) if (h >= 0 && h < H) a[h >> 3] |= 1 << (h & 7); return Buffer.from(a).toString('base64') }

/** 選んだ遺伝子の、窓に掛かる写しの位置（12-17）。通過の錨の数で間引かない: SMN1 のように錨の少ない配列に載る遺伝子は、その通過（錨 50 個未満）が行に出ず、/api/trav/genes にも出ない。
 *  コンティグ上の位置（start・end）も返し、画面は前後の片の間に置く。gids は元の遺伝子の番号（写しは orth が指す） */
export function travGeneFocus(t: Trav, x0: number, x1: number, gids: number[]): any {
  x0 = Math.max(0, Math.floor(x0)); x1 = Math.min(t.R - 1, Math.floor(x1)); const G: GeneX | null = t.tx && t.xt ? openGeneX(t.file, genesPathOf(t)) : null
  if (!G || !gids.length) return { error: 'no .genex', rows: [] }
  const MAXN = 600_000; const est = genexCount(G, x0, x1, MAXN); if (est > MAXN) return { tooMany: true, n: est, max: MAXN, rows: [] }
  const has = new Set((G.db.prepare('PRAGMA table_info(g_b)').all() as { name: string }[]).map(c => c.name)); const want = new Set(gids); const oc = has.has('orth') ? 'orth' : 'NULL'
  const q = G.db.prepare(`SELECT gid, ${oc} AS orth, hid, pid, x0, x1, start, "end" AS e, strand, pseudo, name FROM g_b WHERE bin BETWEEN ? AND ? AND x0 <= ? AND x1 >= ? AND (gid IN (${gids.map(() => '?').join(',')})${has.has('orth') ? ` OR orth IN (${gids.map(() => '?').join(',')})` : ''})`)
  const rows: any[] = []; const par = has.has('orth') ? [...gids, ...gids] : gids
  for (let L = 0; L < G.shifts.length; L++) { const s = G.shifts[L], o = G.offsets[L]; checkCancel()
    for (const r of q.iterate(o + (x0 >> s), o + (x1 >> s), x1, x0, ...par) as IterableIterator<any>) { const P = t.paths[r.pid]
      rows.push([want.has(r.orth) ? r.orth : r.gid, r.gid, r.hid, r.x0, r.x1, r.start, r.e, (r.strand === '-' ? -1 : 1) * ((P?.orient ?? 1) < 0 ? -1 : 1), P?.path ?? '', P?.excluded ? 1 : 0]) } }
  return { x0, x1, rows }   // [元の遺伝子, 写し, 株, x0, x1, コンティグ上の始まり, 終わり, 向き（コンティグの主な向きに対して）, パス名, 冗長なコンティグ]
}

export function travGeneList(t: Trav, x0: number, x1: number, gset = 'annot', minAnchors = 50): any {
  const T0 = Date.now()
  x0 = Math.max(0, Math.floor(x0)); x1 = Math.min(t.R - 1, Math.floor(x1))
  const GS = gsetMask(gset)
  const insts: Inst[] = []
  const G: GeneX | null = t.tx && t.xt ? openGeneX(t.file, genesPathOf(t)) : null
  let source = 'genex'
  if (G) {
    const est = genexCount(G, x0, x1, ROWS_MAX); if (est > ROWS_MAX) return { tooMany: true, n: est, max: ROWS_MAX, x0, x1, genes: [] }
    const cols = 'gid, hid, pid, x0, x1, name, locus, type, product, strand, start, "end", pseudo, proj, orth, frac, gs, lof_st, va, vb'
    const has = new Set((G.db.prepare('PRAGMA table_info(g_b)').all() as { name: string }[]).map(c => c.name))
    const sel = cols.split(',').map(s => s.trim()).map(c => has.has(c.replace(/"/g, '')) ? c : `NULL AS ${c}`).join(', ')
    const q = G.db.prepare(`SELECT ${sel} FROM g_b WHERE bin BETWEEN ? AND ? AND x0 <= ? AND x1 >= ?`)
    let k = 0
    for (let L = 0; L < G.shifts.length; L++) { const s = G.shifts[L], o = G.offsets[L]
      for (const r of q.iterate(o + (x0 >> s), o + (x1 >> s), x1, x0) as IterableIterator<Inst>) { if ((++k & 2047) === 0) checkCancel(); if (GS.keep(r) && GS.primary(r) && !t.paths[r.pid]?.excluded) insts.push(r) } }   // 冗長なコンティグ（excluded。Linear の行にしない）の写しは数えない（同じ株の 2 コピーに見えた: v2 NA20762#2）
  } else {
    source = 'genes'
    const r = travGenes(t, x0, x1, minAnchors, false, gset); if (r.tooMany) return { tooMany: true, n: r.n, max: r.max, x0, x1, genes: [] }
    if (r.error) return { error: r.error, x0, x1, genes: [] }
    for (const g of r.genes as Inst[]) if (GS.primary(g)) insts.push(g)
  }
  const T1 = Date.now()
  // 範囲を通る株（遺伝子の座標範囲にコンティグの通過が掛かる株）の材料: 窓の通過
  let rows: TravRow[] = []
  try { rows = t.tx ? txRows(t, x0, x1, undefined, effFloor(minAnchors, x0, x1)) : t.db.prepare('SELECT * FROM trav WHERE x0 <= ? AND x1 >= ? AND nanch >= ?').all(x1, x0, effFloor(minAnchors, x0, x1)) as TravRow[] } catch { rows = [] }
  checkCancel()
  // 束ねる: 元の遺伝子（proj・orth）か、名前＋座標の重なり
  const refHid = refHidOf(t)
  const byKey = new Map<string, Inst[]>()
  const srcIds = new Set<number>(); for (const g of insts) { const sid = g.proj ?? g.orth; if (sid != null) srcIds.add(sid) }   // 元の遺伝子そのもの（参照の注釈。proj・orth は空）も同じ群に
  for (const g of insts) { const src = g.proj ?? g.orth ?? (srcIds.has(g.gid) ? g.gid : null); const key = src != null ? 's' + src : 'n' + (g.name || g.locus || '#' + g.gid); const a = byKey.get(key); if (a) a.push(g); else byKey.set(key, [g]) }
  const groups: { key: string; src: number | null; m: Inst[] }[] = []
  for (const [key, m] of byKey) {
    if (key[0] === 's') { groups.push({ key, src: Number(key.slice(1)), m }); continue }
    m.sort((a, b) => a.x0 - b.x0); let cur: Inst[] = []; let end = -Infinity; let part = 0   // 名前だけで束ねるものは座標の重なる塊ごとに（同じ名前の別の座位を分ける）
    for (const g of m) { if (cur.length && g.x0 > end) { groups.push({ key: key + '@' + part++, src: null, m: cur }); cur = []; end = -Infinity } cur.push(g); end = Math.max(end, g.x1) }
    if (cur.length) groups.push({ key: key + '@' + part, src: null, m: cur })
  }
  if (groups.length > GROUPS_MAX) return { tooMany: true, n: groups.length, max: GROUPS_MAX, unit: 'genes', x0, x1, genes: [] }
  // 通過を x の順に（群ごとに掛かる行を二分探索で絞る）
  const NR = rows.length; const ord = rows.map((_, i) => i).sort((a, b) => rows[a].x0 - rows[b].x0); const rx0 = ord.map(i => rows[i].x0); let maxW = 0; for (const r of rows) maxW = Math.max(maxW, r.x1 - r.x0)
  const coverOf = (a: number, b: number): number[] => { const hs = new Set<number>(); let lo = 0, hi = NR; const lim = a - maxW; while (lo < hi) { const m = (lo + hi) >> 1; if (rx0[m] < lim) lo = m + 1; else hi = m }
    for (let k = lo; k < NR && rx0[k] <= b; k++) { const r = rows[ord[k]]; if (r.x1 >= a) hs.add(r.hid) } return [...hs].sort((p, q) => p - q) }
  const H = t.H; const coverDict = new Map<string, number>(); const covers: string[] = []
  const hl = (a: number[]): number[] | string => a.length > 24 ? bits(a, H) : a   // 株の一覧: 短ければ hid の配列、長ければビット列（base64）
  const out: any[] = []; let gi = 0
  // 12-11: 正式名と機能の分類（<db>.gfunc。無ければ付けない）。鍵は代表の locus → 名前 → 群の他の写しの名前
  const GF = openGeneFunc(t.dbFile); const fmemo = new Map<number, FuncRow | null>()
  for (const G0 of groups) { if ((++gi & 255) === 0) checkCancel()
    const m = G0.m
    // 代表（名前・種類・向き・参照の座標）: 元の遺伝子そのもの → 参照の株の写し → 最初
    const rep = (G0.src != null ? m.find(g => g.gid === G0.src) : undefined) ?? m.find(g => g.hid === refHid) ?? m[0]
    // 範囲: 写しの両端の中央値（1 株の写しが合意座標の離れた所に掛かっても列の位置は動かない。v2 の SNTG2 は 1 株の写しが 4,900 万にわたった）
    let gx0 = rep.x0, gx1 = rep.x1
    if (m.length > 2) { const a = m.map(g => g.x0).sort((p, q) => p - q), b = m.map(g => g.x1).sort((p, q) => p - q); gx0 = a[a.length >> 1]; gx1 = b[b.length >> 1]; if (gx1 < gx0) gx1 = gx0 }
    if (gx1 < x0 || gx0 > x1) continue   // 写しの一部だけが窓に掛かる遺伝子（多くの株では窓の外）は出さない
    // 広がり: 合意座標での幅が遺伝子の長さより桁で長い（端の錨が合意座標の離れた所に置かれた）。そのような遺伝子は端が窓に入るときだけ出す
    //   （v2 の SNTG2 は多くの株で x 4,900 万にわたり、chr2〜chr6 のどの窓の一覧にも出た）
    const glen = Math.max(1, Math.abs((rep.end ?? 0) - (rep.start ?? 0)) + 1); const bspan = bpOf(t, gx1) - bpOf(t, gx0)
    const spread = bspan > Math.max(10 * glen, glen + 2_000_000)
    if (spread && !(gx0 >= x0 && gx0 <= x1) && !(gx1 >= x0 && gx1 <= x1)) continue
    const per = new Map<number, { n: number; f: number }>(); const seen = new Set<number>()
    const lofH = new Set<number>(), refdH = new Set<number>(); const lofK = new Map<string, number>()
    let other = 0   // 代表の範囲から離れた写し（同じ遺伝子が別の場所にもある株）
    for (const g of m) { if (seen.has(g.gid)) continue; seen.add(g.gid)
      const e = per.get(g.hid) || { n: 0, f: 0 }; e.n++; e.f = Math.max(e.f, g.frac ?? 1); per.set(g.hid, e)
      if (g.x1 < gx0 - (gx1 - gx0) - 1000 || g.x0 > gx1 + (gx1 - gx0) + 1000) other++
      const L = lofOf(g); if (L.st === 'lof') { if (!lofH.has(g.hid)) { lofH.add(g.hid); lofK.set(L.kind!, (lofK.get(L.kind!) || 0) + 1) } } else if (L.st === 'refdiff') refdH.add(g.hid) }
    const cover = coverOf(gx0, gx1); const cset = new Set(cover)
    const absent: number[] = [], multi: number[] = [], partial: number[] = [], extra: number[] = []
    for (const h of cover) { const e = per.get(h); if (!e) absent.push(h); else { if (e.n >= 2) multi.push(h); if (e.f < 0.8) partial.push(h) } }
    for (const h of per.keys()) if (!cset.has(h)) extra.push(h)   // 写しはあるが窓の通過では範囲に掛からない株（行にしていないコンティグなど）
    const cb = bits(cover, H); let ci = coverDict.get(cb); if (ci == null) { ci = covers.length; covers.push(cb); coverDict.set(cb, ci) }
    const path = t.paths[rep.pid]?.path || ''
    const pseudo = m.some(g => !!g.pseudo) && m.every(g => !!g.pseudo)
    let fx: FuncRow | null = null
    if (GF) { const ks = new Set<string>([rep.locus || '', rep.name || '']); for (const g of m) { if (ks.size >= 8) break; if (g.locus) ks.add(g.locus); if (g.name) ks.add(g.name) } ks.delete(''); fx = funcOf(GF, [...ks], fmemo) }   // 名前の違う写し（株の注釈の別名）も 8 個まで
    out.push({ k: G0.key, name: rep.name || rep.locus || '', locus: rep.locus && rep.locus !== rep.name ? rep.locus : undefined, type: rep.type || '', product: rep.product || undefined, pseudo: pseudo || undefined,
      x0: gx0, x1: gx1, strand: rep.strand || '.', ref: { hid: rep.hid, path, chrom: contigOf(path), start: rep.start, end: rep.end },
      nhap: per.size, n: seen.size, ci, absent: hl(absent), multi: hl(multi), partial: hl(partial), extra: hl(extra), lof: hl([...lofH].sort((p, q) => p - q)), lofk: lofK.size ? Object.fromEntries(lofK) : undefined, refdiff: refdH.size ? hl([...refdH].sort((p, q) => p - q)) : undefined,
      linked: G0.src != null, other: other || undefined, spread: spread || undefined,
      ...(fx ? { fn: fx.fn || undefined, cat: fx.cat ?? undefined, cats: fx.cats ?? undefined, eid: fx.eid, fsym: fx.sym !== (rep.name || '') ? fx.sym : undefined } : {}) })
  }
  out.sort((a, b) => a.x0 - b.x0 || a.x1 - b.x1)
  const func = GF ? { taxon: GF.taxon, cats: GF.cats.map(c => ({ key: c.key, label: c.label })), sources: GF.sources.map(x => ({ name: x.name, version: x.version, mtime: x.mtime, license: x.license, url: x.url })) } : undefined
  return { x0, x1, source, n: insts.length, ng: out.length, H, refHid, covers, genes: out, func, ms: Date.now() - T0, msRead: T1 - T0 }
}
