// 株の区間（11-25、段階 2。設計 amipa-lab/plans/selection-inspector.md §7.3・§7.4）。trav の worker で動く（travOps.ts の interval・seqpath）。
//   区間＝1 本のパス（pid）の上の範囲。start/end はコンティグの座標（0 始まり・終端を含まない。W 行の start を含む。.refx の bp・.trav の cs/ce と同じ）
import { type Trav, type TravRow, refxOf, txRows, idOf, denseOf, ensureCols, travRefX, travPathBp, travNodeOri, travLocate } from './trav'
import { getDb } from './db'
import { readTiles, rowTokens } from './xtiles'

export interface Cand { path: string; pid: number; hap: string; start: number; end: number; t0?: number; t1?: number; x0: number; x1: number; dir: number; exact: boolean; occ?: number; note?: string }
const MAXC = 20

const pStartOf = (t: Trav, pid: number): number => { if (!ensureCols(t)) return 0; const ps = t.dist!.pStart(); return ps ? ps[pid] ?? 0 : 0 }
/** パスの名前 → pid（11-26）。同じ名前の断片が並ぶ DB（fly16 の W 行: A2#0#3R が 26 本、座標は p_start ＋ 断片の中）では、[start, end) と最も重なる断片を選ぶ。
 *  URL から開いた区間（pid を持たない）で、名前の最初の断片を取って「その範囲はこのパスに無い」になっていた */
export function pidByName(t: Trav, path: string, start?: number, end?: number): number {
  let best = -1, bestOv = -1
  for (let i = 0; i < t.paths.length; i++) { if (t.paths[i].path !== path) continue
    if (best < 0) best = i
    if (start == null || !Number.isFinite(start)) return i
    const a = pStartOf(t, i), b = a + (t.paths[i].bp || 0); const e = end != null && Number.isFinite(end) ? end : start + 1
    const ov = Math.min(b, e) - Math.max(a, start); if (ov > bestOv) { bestOv = ov; best = i } }
  return best
}
export function hidOfHap(t: Trav, hap: string): number {
  const k = (h: string) => h.replace(/#0$/, '')
  let i = t.haps.findIndex(h => h === hap); if (i < 0) i = t.haps.findIndex(h => k(h) === k(hap)); if (i < 0) i = t.haps.findIndex(h => k(h).replace(/#\d+$/, '') === k(hap)); return i
}
function rowsOfHap(t: Trav, hid: number, x0: number, x1: number): TravRow[] {
  return (t.tx ? txRows(t, x0, x1, hid) : t.db.prepare('SELECT * FROM trav WHERE hid = ? AND x0 <= ? AND x1 >= ?').all(hid, x1, x0) as TravRow[])
}
/** 通過の行の中で合意座標 x → コンティグの位置（行の両端の間の線形。行の dir を考える）。近似 */
function bpAtX(t: Trav, r: TravRow, x: number): number {
  const pst = pStartOf(t, r.pid); const f = r.x1 > r.x0 ? Math.max(0, Math.min(1, (x - r.x0) / (r.x1 - r.x0))) : 0
  const off = (r.bp0 ?? 0) + (r.dir >= 0 ? f : 1 - f) * r.bp; return Math.round(pst + off)
}

// 11-26: 1 要求の読みの上限（設計 §7.3）。distill を直接読むのは、.xtiles に載らないトークン（通過の行の間の継ぎ目）を探すときと、トークンの位置を bp に直すときだけ。
//   どちらも合意座標の近くの狭い窓だけを読み、要求ごとの合計に上限を置く（越えたら「遠すぎる」と答える）。io に読んだトークンの数を返す
const FB_WINS = [256, 4096, 32768]    // 11-26: 3 段目を足した（chr20-22 の逆位の端の辺で、錨から 4,096 トークンより離れた通過があった）。 継ぎ目を探す窓: 近くの錨のトークンの前後 256、無ければ 4096（その株のパスごと）。全ゲノム v1 の報告例は錨から 10 トークン
const BP_MAX = 65_536          // bp に直すとき .refx の点から歩くトークンの上限（他の株の点は 16 kb ごと）
const FB_SEARCH_MAX = 128       // 継ぎ目を探す回数（株×端）の上限。冷えたノードで 1 回 約 20 ms（全ゲノム v2、446 株×2 端を強制で探すと 20.7 秒だった）
const FB_MS_MAX = 3000          // 継ぎ目を探す時間の上限（ミリ秒、1 要求）
const REQ_TOK_MAX = 1_048_576  // 1 要求で distill から読むトークンの合計の上限（p_tok の int32 で 4 MB。株をまとめた要求も含めて）
type Io = { fbTok: number; bpTok: number; tiles: number; over: boolean; tm?: Record<string, number>; forceFb?: boolean; fbN?: number; fbMs?: number }
export let io: Io = { fbTok: 0, bpTok: 0, tiles: 0, over: false }
export function ioReset(fb = false) { io = { fbTok: 0, bpTok: 0, tiles: 0, over: false, forceFb: fb } }
const ioLeft = () => REQ_TOK_MAX - io.fbTok - io.bpTok
/** パス pid のトークン ti のコンティグの位置（ti の手前まで）。.refx の点（ti つき）から distill の bp を足す。通過の行に入っていないトークン（行の間の継ぎ目）でも引ける */
export function bpOfToken(t: Trav, pid: number, ti: number): number | null {
  if (!ensureCols(t)) return null; const R = refxOf(t); const dist = t.dist!, BP = t.bpOfDense!
  const pi = dist.names[pid] === t.paths[pid].path ? pid : dist.pidx.get(t.paths[pid].path); if (pi == null) return null
  let t0 = 0, pos = pStartOf(t, pid)
  if (R) { const p = R.db.prepare('SELECT bp, ti FROM refx WHERE pid = ? AND ti <= ? ORDER BY ti DESC LIMIT 1').get(pid, ti) as { bp: number; ti: number } | undefined; if (p && p.ti != null) { t0 = p.ti; pos = p.bp } }
  const n = ti - t0; if (n > BP_MAX || n > ioLeft()) { io.over = true; return null }
  io.bpTok += n
  for (let k = t0; k < ti; k += 65536) { const tk = dist.read(pi, k, Math.min(ti, k + 65536)); for (let i = 0; i < tk.length; i++) pos += BP[tk[i]] || 0 }
  return pos
}
/** 葉 name のその株の通過のトークン。.xtiles（travNodeOri）で拾えないとき（通過の行の間の継ぎ目にあるトークン）は、
 *  x の前後のタイルにあるその株の通過の行の錨のうち x に最も近いもののトークン番号の前後 FB_WIN だけを distill で探す（パス全体・行全体は読まない） */
export function nodeToks(t: Trav, hid: number, name: string, ori: any): { pid: number; ti: number; ori: number }[] {
  const h = io.forceFb ? null : (ori.haps || []).find((x: any) => x.hid === hid)   // forceFb: 計測用（.xtiles で見つかっても distill の窓で探す）
  if (h) return h.pid.map((pid: number, i: number) => ({ pid, ti: h.ti[i], ori: h.ori[i] }))
  const x = Number(ori.x); const xt = t.xt; if (!Number.isFinite(x) || x < 0 || !xt || !ensureCols(t)) return []
  if ((io.fbN ?? 0) >= FB_SEARCH_MAX || (io.fbMs ?? 0) >= FB_MS_MAX) { io.over = true; return [] }
  io.fbN = (io.fbN ?? 0) + 1; const tf0 = Date.now()
  const m = /^n(\d+)$/.exec(name); if (!m) return []
  const dense = denseOf(t)(Number(m[1])); if (dense < 0) return []
  const dist = t.dist!; const out: { pid: number; ti: number; ori: number }[] = []
  const tc = Math.max(0, Math.min(xt.ntile - 1, x >> xt.S)); const tA = Math.max(0, tc - 1), tB = Math.min(xt.ntile - 1, tc + 1)
  const tiles = readTiles(xt, tA, tB); io.tiles += tB - tA + 1
  const near = new Map<number, number>()   // pid → x に最も近い錨のトークン番号
  const best = new Map<number, number>()
  for (const r of rowsOfHap(t, hid, x - 64, x + 64)) {
    const T = rowTokens(xt, tiles, tA, r.id)
    for (let k = 0; k < T.n; k++) if (T.anchor[k]) { const d = Math.abs(T.x[k] - x); if (d < (best.get(r.pid) ?? Infinity)) { best.set(r.pid, d); near.set(r.pid, T.ti[k]) } }
  }
  for (const [pid, ti0] of near) {
    const pi = dist.names[pid] === t.paths[pid].path ? pid : dist.pidx.get(t.paths[pid].path); if (pi == null) continue
    let done = -1
    for (const w of FB_WINS) {   // 狭い窓で見つからなければ広げる（広げた分だけ読む）
      const a = Math.max(0, ti0 - w), b = Math.min(dist.ntok(pi), ti0 + w + 1); const a2 = done < 0 ? a : Math.max(a, 0), n0 = out.length
      const need = b - a; if (need > ioLeft()) { io.over = true; break }
      io.fbTok += need
      const tk = dist.read(pi, a2, b); for (let i = 0; i < tk.length; i++) if (tk[i] === dense && !out.some(o => o.pid === pid && o.ti === a2 + i)) out.push({ pid, ti: a2 + i, ori: dist.readOri(pi, a2 + i, a2 + i + 1)[0] ? 1 : -1 })
      done = b - a; if (out.length > n0) break
    }
  }
  io.fbMs = (io.fbMs ?? 0) + Date.now() - tf0
  return out
}
/** 株 hid が葉 a・b の両方を同じパスの上で通る組 → 候補。向き（a が後ろでも）・何回目（2 回以上通る）を扱う */
/** 同じパスの上の組（パス番号・トークン番号の範囲）だけ。bp に直さない（株をまとめた問い合わせの一覧用。株ごとの読みはタイルと継ぎ目の窓だけ） */
function pairsOf(t: Trav, hid: number, a: string, b: string, oa: any, ob: any): { pairs: { pid: number; t0: number; t1: number }[]; note?: string } {
  const ta = nodeToks(t, hid, a, oa), tb = nodeToks(t, hid, b, ob)
  if (!ta.length || !tb.length) return { pairs: [], note: io.over ? `1 要求で継ぎ目を探す上限（${FB_SEARCH_MAX} 回・${FB_MS_MAX / 1000} 秒・${REQ_TOK_MAX.toLocaleString()} トークン）に達したので調べていない（株を絞ってもう一度）` : `${t.haps[hid]} の通過に ${!ta.length ? a : b} が見つからない（合意座標の近くでは）` }
  const pairs: { pid: number; t0: number; t1: number }[] = []
  for (const x of ta) { let best: { pid: number; ti: number } | null = null, bd = Infinity
    for (const y of tb) if (y.pid === x.pid) { const dd = Math.abs(y.ti - x.ti); if (dd < bd) { bd = dd; best = y } }
    if (best) pairs.push({ pid: x.pid, t0: Math.min(x.ti, best.ti), t1: Math.max(x.ti, best.ti) }) }
  const uniq = [...new Map(pairs.map(p => [`${p.pid}:${p.t0}:${p.t1}`, p])).values()]
  return uniq.length ? { pairs: uniq } : { pairs: [], note: '両方を通るが、同じコンティグ（パス）の上に無い' }
}
function nodesPair(t: Trav, hid: number, a: string, b: string, oa: any, ob: any): { cands: Cand[]; notes: string[] } {
  const tq1 = Date.now(); const ta = nodeToks(t, hid, a, oa), tb = nodeToks(t, hid, b, ob); if (io.tm) io.tm.toks = (io.tm.toks || 0) + Date.now() - tq1; const tq2 = Date.now()
  if (!ta.length || !tb.length) return { cands: [], notes: [io.over ? `読みの上限（1 要求 ${REQ_TOK_MAX.toLocaleString()} トークン）に達したので ${t.haps[hid]} は調べていない` : `${t.haps[hid]} の通過に ${!ta.length ? a : b} が見つからない（合意座標の近くでは）`] }
  const pairs: { pid: number; t0: number; t1: number }[] = []
  for (const x of ta) { let best: { pid: number; ti: number } | null = null, bd = Infinity
    for (const y of tb) if (y.pid === x.pid) { const dd = Math.abs(y.ti - x.ti); if (dd < bd) { bd = dd; best = y } }
    if (best) pairs.push({ pid: x.pid, t0: Math.min(x.ti, best.ti), t1: Math.max(x.ti, best.ti) }) }
  const uniq = [...new Map(pairs.map(p => [`${p.pid}:${p.t0}:${p.t1}`, p])).values()]
  if (!uniq.length) return { cands: [], notes: ['両方を通るが、同じコンティグ（パス）の上に無い'] }
  const BP = t.bpOfDense!; const dist = t.dist!
  const out: Cand[] = []
  uniq.slice(0, MAXC).forEach((p, k) => {
    const s0 = bpOfToken(t, p.pid, p.t0), s1 = bpOfToken(t, p.pid, p.t1); if (s0 == null || s1 == null) return
    const pi = dist.names[p.pid] === t.paths[p.pid].path ? p.pid : dist.pidx.get(t.paths[p.pid].path)
    const lastLen = pi != null ? BP[dist.read(pi, p.t1, p.t1 + 1)[0]] || 1 : 1
    const c: Cand = { path: t.paths[p.pid].path, pid: p.pid, hap: t.haps[hid], start: s0, end: s1 + lastLen, t0: p.t0, t1: p.t1, x0: -1, x1: -1, dir: 1, exact: true, occ: k + 1 }
    const r: any = travRefX(t, { path: c.path, start: c.start, end: c.end }); if (r.ok) { c.x0 = r.x0; c.x1 = r.x1 }
    const row = t.db.prepare('SELECT dir FROM trav WHERE pid = ? AND i0 <= ? ORDER BY i0 DESC LIMIT 1').get(p.pid, p.t1) as { dir: number } | undefined; if (row) c.dir = row.dir
    out.push(c)
  })
  if (io.tm) io.tm.bp = (io.tm.bp || 0) + Date.now() - tq2
  if (!out.length) return { cands: [], notes: [io.over ? `読みの上限（1 要求 ${REQ_TOK_MAX.toLocaleString()} トークン・.refx の点から ${BP_MAX.toLocaleString()} トークン）を越えるので区間にしない` : '位置を bp に直せない'] }
  return { cands: out, notes: uniq.length > 1 ? [`この株は 2 か所以上で両方を通る（${uniq.length} 通り）。何回目かを選ぶ`] : [] }
}

/** GET /api/trav/interval?db&hap&mode=nodes|x|path|ref … → { cands, notes } */
export function travInterval(t: Trav, q: Record<string, any>): any {
  io = { fbTok: 0, bpTok: 0, tiles: 0, over: false, forceFb: q.fb === '1' }; const T0 = Date.now()
  const notes: string[] = []; const mode = String(q.mode || '')
  const hap = q.hap ? String(q.hap) : ''
  const hid = hap ? hidOfHap(t, hap) : -1
  if (mode !== 'path' && !(mode === 'nodes' && q.haps != null) && hid < 0) return { cands: [], notes: [`株 ${hap || '（無し）'} が .trav に無い`] }
  // 端を bp の精度に: x の前後のタイル（.xtiles）からその通過の錨のうち x に最も近いものを取り、そのトークンのコンティグの位置（travPathBp、.refx の点から足す）
  const exactAt = (r: TravRow, x: number): { bp: number } | null => {
    const xt = t.xt; if (!xt) return null
    const tc = Math.max(0, Math.min(xt.ntile - 1, x >> xt.S)); const tA = Math.max(0, tc - 1), tB = Math.min(xt.ntile - 1, tc + 1)
    const T = rowTokens(xt, readTiles(xt, tA, tB), tA, r.id); let best = -1, bd = Infinity
    for (let k = 0; k < T.n; k++) if (T.anchor[k]) { const d = Math.abs(T.x[k] - x); if (d < bd) { bd = d; best = k } }
    if (best < 0 || bd > 64) return null
    const res: any = travPathBp(t, [[r.pid, T.ti[best]]], Math.min(x, T.x[best]), Math.max(x, T.x[best])); if (!Array.isArray(res) || res[0].bp < 0 || !res[0].exact) return null
    return { bp: res[0].bp }
  }
  const fromX = (x0: number, x1: number, row?: number): Cand[] => {
    let rows = rowsOfHap(t, hid, x0, x1); if (row != null && Number.isFinite(row)) { const r = rows.filter(r => r.id === row); if (r.length) rows = r }
    const out: Cand[] = []
    for (const r of rows) {
      const a = Math.max(x0, r.x0), b = Math.min(x1, r.x1); if (b < a) continue
      const pa = exactAt(r, a), pb = exactAt(r, b)
      const p = pa ? pa.bp : bpAtX(t, r, a), e = pb ? pb.bp : bpAtX(t, r, b); const s = Math.min(p, e), en = Math.max(p, e)
      out.push({ path: t.paths[r.pid].path, pid: r.pid, hap: t.haps[r.hid], start: s, end: Math.max(s + 1, en), x0: a, x1: b, dir: r.dir, exact: !!(pa && pb) })
    }
    out.sort((u, v) => (v.x1 - v.x0) - (u.x1 - u.x0)); return out.slice(0, MAXC)
  }
  if (mode === 'x') {
    const x0 = Math.floor(Number(q.x0)), x1 = Math.ceil(Number(q.x1)); if (!Number.isFinite(x0) || !Number.isFinite(x1)) return { cands: [], notes: ['x0・x1 が要る'] }
    const c = fromX(Math.min(x0, x1), Math.max(x0, x1), q.row != null && q.row !== '' ? Number(q.row) : undefined)
    if (!c.length) notes.push('その範囲をこの株が通らない'); else if (c.some(x => !x.exact)) notes.push('端の一部は通過の行の中の線形の見積もり（錨が近くに無い）')
    return { cands: c, notes }
  }
  if (mode === 'path') {
    const start = Number(q.start), end = Number(q.end); if (!Number.isFinite(start) || !Number.isFinite(end) || end <= start) return { cands: [], notes: ['start < end が要る（0 始まり・終端を含まない）'] }
    let pids: number[] = []
    if (q.path) pids = t.paths.map((p, i) => p.path === String(q.path) ? i : -1).filter(i => i >= 0)
    else if (q.contig && hid >= 0) { const c = String(q.contig); pids = (t.hapPaths[hid] || []).filter(pid => { const pn = t.paths[pid].path; const ctg = pn.replace(/\[\d+[-:]\d+\]$/, '').split('#'); const last = ctg.length >= 4 && /^\d+$/.test(ctg[ctg.length - 1]) ? ctg[ctg.length - 2] : ctg[ctg.length - 1]; return last === c || pn === c }) }
    if (!pids.length) return { cands: [], notes: [q.path ? `パス ${q.path} が無い` : `株 ${hap} にコンティグ ${q.contig} が無い`] }
    const out: Cand[] = []
    for (const pid of pids) {   // コンティグが W 行の断片に分かれていれば、範囲に掛かる断片ごと
      const pst = pStartOf(t, pid), len = t.paths[pid].bp; const a = Math.max(start, pst), b = Math.min(end, pst + len); if (b <= a) continue
      const r: any = travRefX(t, { path: t.paths[pid].path, start: a, end: b })
      out.push({ path: t.paths[pid].path, pid, hap: t.haps[t.paths[pid].hid], start: a, end: b, x0: r.ok ? r.x0 : -1, x1: r.ok ? r.x1 : -1, dir: 1, exact: true, ...(a !== start || b !== end ? { note: 'コンティグの断片（W 行）で切った' } : {}) })
    }
    if (!out.length) notes.push('その範囲はこのコンティグのパスに無い（構築でクリップされた所かもしれない）')
    return { cands: out.slice(0, MAXC), notes }
  }
  if (mode === 'ref') {
    const rs = Number(q.rs), re = Number(q.re); if (!q.rchrom || !Number.isFinite(rs) || !Number.isFinite(re) || re <= rs) return { cands: [], notes: ['rchrom・rs < re が要る'] }
    const r: any = travRefX(t, { ref: q.ref ? String(q.ref) : undefined, chrom: String(q.rchrom), start: rs, end: re })
    if (!r.ok) return { cands: [], notes: [r.reason || '参照の座標を写せない'] }
    if (r.gap && r.x0 === r.x1) return { cands: [], notes: [`参照のその範囲には索引の点が無い（参照のギャップか、グラフに入っていない所。いちばん近い点から ${(r.gapBp ?? 0).toLocaleString()} bp）`] }
    const c = fromX(r.x0, r.x1); notes.push(`参照 ${q.rchrom}:${(rs + 1).toLocaleString()}-${re.toLocaleString()} → 合意座標 ${r.x0}–${r.x1}${r.gap ? '（索引の点から離れた所。近似）' : ''}`)
    if (r.split) notes.push('参照のこの範囲は合意座標の何か所かに分かれて置かれている。点の多い塊を使った')
    if (!c.length) notes.push('その範囲をこの株が通らない')
    // 端を bp の精度に直す: 株の区間の端に当たる参照の位置へ、同じ株の通過を合わせる（contigPair の端の直し方は段階 4 で。ここは線形の見積もり）
    return { cands: c, notes, x0: r.x0, x1: r.x1 }
  }
  if (mode === 'nodes') {
    const a = String(q.a || ''), b = String(q.b || ''); if (!a || !b) return { cands: [], notes: ['a・b（ノード名）が要る'] }
    const leaf = (n: string) => /^n\d+$/.test(n)
    if (leaf(a) && leaf(b)) {   // 葉どうし: 両端のトークン（パス番号・トークン番号）を拾い、同じパスの組を作る
      const tq0 = Date.now(); const oa: any = travNodeOri(t, a), ob: any = travNodeOri(t, b); io.tm = { nodeori: Date.now() - tq0 }
      // 11-25 改: haps＝株の一覧（カンマ区切り）を渡すと株ごとの候補をまとめて返す（グラフの 2 ノードの手順は、候補の出る株だけを出す）
      if (q.haps != null) {
        const by: Record<string, number> = {}; const why: Record<string, string> = {}
        // 11-26: まとめた問い合わせは組の数だけを返す（bp に直すのは株を選んだときの 1 株の問い合わせで。全ゲノム v2 の 446 株で bp に直すと冷えたノードで 20 秒かかった）
        for (const h of String(q.haps).split(',').filter(Boolean).slice(0, 2000)) { const hd = hidOfHap(t, h); if (hd < 0) { why[h] = '.trav に無い株'; continue }
          const r = pairsOf(t, hd, a, b, oa, ob); if (r.pairs.length) by[h] = r.pairs.length as any; else why[h] = r.note ?? '' }
        return { byHap: by, why, cands: [], notes, io: { ...io, ms: Date.now() - T0 } }
      }
      const r = nodesPair(t, hid, a, b, oa, ob); return { cands: r.cands, notes: [...notes, ...r.notes], io: { ...io, ms: Date.now() - T0 } }
    }
    // 上の層のノードを含む: 合意座標（super 表の x）の間を、その株の通過で
    const loc: any = travLocate(t, [a, b]); const xs = (loc.nodes || []).map((n: any) => n.x).filter((x: number) => x >= 0)
    if (xs.length < 2) return { cands: [], notes: ['合意座標の無いノード'] }
    const c = fromX(Math.min(...xs), Math.max(...xs)); notes.push('上の層のノードを含むので、合意座標の間を通過の行で写した（端は近似）')
    return { cands: c, notes }
  }
  return { cands: [], notes: ['mode は nodes・x・path・ref'] }
}

// ---- 区間の配列（§7.4）: distill の p_tok・p_ori を区間の分だけ読み、葉の配列をつなぐ（逆向きのトークンは逆相補）----
const SEQ_MAX = Number(process.env.AMIPA_SEQ_MAX_BP || 1_000_000), TOK_MAX = 300_000
const COMP: Record<string, string> = { A: 'T', C: 'G', G: 'C', T: 'A', N: 'N', a: 't', c: 'g', g: 'c', t: 'a', n: 'n' }
const rc = (s: string) => { let o = ''; for (let i = s.length - 1; i >= 0; i--) o += COMP[s[i]] ?? 'N'; return o }
export function pathSeq(t: Trav, q: Record<string, any>): { status: number; json: any } {
  if (!ensureCols(t)) return { status: 404, json: { error: 'distill が無い' } }
  const dist = t.dist!, BP = t.bpOfDense!
  let pid = q.pid != null && q.pid !== '' ? Number(q.pid) : -1
  if (pid < 0 && q.path) pid = pidByName(t, String(q.path), Number(q.start), Number(q.end))
  if (!(pid >= 0 && pid < t.paths.length)) return { status: 400, json: { error: 'pid か path が要る' } }
  const pi = dist.names[pid] === t.paths[pid].path ? pid : dist.pidx.get(t.paths[pid].path); if (pi == null) return { status: 404, json: { error: 'distill にそのパスが無い' } }
  const pst = pStartOf(t, pid), ntok = dist.ntok(pi)
  let start = Number(q.start), end = Number(q.end)
  if (!Number.isFinite(start) || !Number.isFinite(end) || end <= start) return { status: 400, json: { error: 'start < end が要る（コンティグの座標、0 始まり・終端を含まない）' } }
  if (end - start > SEQ_MAX) return { status: 413, json: { error: `区間が長すぎる（${(end - start).toLocaleString()} bp。上限 ${SEQ_MAX.toLocaleString()} bp）`, max: SEQ_MAX } }
  // 区間の始まりのトークン: .refx の点（format 2、ti つき）のうち start 以前で最も近いものから歩く。無ければパスの頭から
  let ti = 0, pos = pst
  const R = refxOf(t)
  if (R) { const p = R.db.prepare('SELECT bp, ti FROM refx WHERE pid = ? AND bp <= ? ORDER BY bp DESC LIMIT 1').get(pid, start) as { bp: number; ti: number | null } | undefined; if (p && p.ti != null) { ti = p.ti; pos = p.bp } }
  const toks: number[] = [], oris: number[] = []; let first = -1, cut0 = 0; let walked = 0
  const CH = 4096
  outer: while (ti < ntok) {
    const tk = dist.read(pi, ti, Math.min(ntok, ti + CH)), oo = dist.readOri(pi, ti, Math.min(ntok, ti + CH))
    for (let k = 0; k < tk.length; k++) {
      const L = BP[tk[k]] || 0
      if (pos + L > start && pos < end) { if (first < 0) { first = ti + k; cut0 = start - pos } toks.push(tk[k]); oris.push(oo[k]) }
      pos += L; walked++
      if (pos >= end) { ti += k + 1; break outer }
      if (toks.length > TOK_MAX || walked > TOK_MAX * 2) return { status: 413, json: { error: `トークンが多すぎる（${TOK_MAX.toLocaleString()} を超える）` } }
    }
    ti += tk.length
  }
  if (!toks.length) return { status: 404, json: { error: 'その範囲はこのパスに無い' } }
  // 葉の配列: distill の s_seq（dense_identity のとき）か、本体 DB の leaf_seq（元の id で 500 件ずつ）
  let seqs = dist.seqByDenseAny(toks); let src = 'distill'
  if (!seqs) {
    const bpSum = toks.reduce((s, d) => s + (BP[d] || 0), 0); if (bpSum > 100_000 + (BP[toks[0]] || 0) + (BP[toks[toks.length - 1]] || 0)) return { status: 413, json: { error: 'この DB は葉の配列を本体 DB から 1 つずつ引くので、上限は 100 kb', max: 100_000 } }
    const idf = idOf(t); const mdb = getDb(t.dbFile); const ids = [...new Set(toks.map(idf))]; const m = new Map<number, string>()
    for (let i = 0; i < ids.length; i += 500) { const ch = ids.slice(i, i + 500); for (const r of mdb.prepare(`SELECT leaf_id, seq FROM leaf_seq WHERE leaf_id IN (${ch.map(() => '?').join(',')})`).all(...ch) as { leaf_id: number; seq: any }[]) m.set(Number(r.leaf_id), typeof r.seq === 'string' ? r.seq : Buffer.from(r.seq).toString('latin1')) }
    seqs = new Map(toks.map(d => [d, m.get(idf(d)) ?? ''])); src = 'leaf_seq'
  }
  let s = ''; let missing = 0
  for (let k = 0; k < toks.length; k++) { let x = seqs.get(toks[k]); if (x == null || (!x && (BP[toks[k]] || 0) > 0)) { missing++; x = 'N'.repeat(BP[toks[k]] || 0) } s += oris[k] ? x : rc(x) }
  s = s.slice(cut0, cut0 + (end - start))
  const pn = t.paths[pid].path
  return { status: 200, json: { name: `${pn}:${start + 1}-${end}`, path: pn, pid, start, end, len: s.length, seq: s, t0: first, t1: first + toks.length - 1, exact: missing === 0 && s.length === end - start, src, ...(missing ? { note: `${missing} 個の葉の配列が無い（N で埋めた）` } : {}) } }
}

// ---- 11-26（段階 4）: 区間のトークンと位置（比較の注記・違いの位置からノードへ）----
/** パス pid のコンティグの座標 [start, end) に掛かるトークン（dense）と、各トークンの区間の中の始まり（bp、start からの差）。.refx の点から歩く。30 万トークンまで */
function tokensIn(t: Trav, pid: number, start: number, end: number): { toks: number[]; off: number[]; ti0: number } | null {
  if (!ensureCols(t)) return null; const dist = t.dist!, BP = t.bpOfDense!
  const pi = dist.names[pid] === t.paths[pid].path ? pid : dist.pidx.get(t.paths[pid].path); if (pi == null) return null
  let ti = 0, pos = pStartOf(t, pid); const R = refxOf(t)
  if (R) { const p = R.db.prepare('SELECT bp, ti FROM refx WHERE pid = ? AND bp <= ? ORDER BY bp DESC LIMIT 1').get(pid, start) as { bp: number; ti: number | null } | undefined; if (p && p.ti != null) { ti = p.ti; pos = p.bp } }
  const toks: number[] = [], off: number[] = []; let ti0 = -1; const ntok = dist.ntok(pi); let walked = 0
  while (ti < ntok && pos < end && walked < 600_000) {
    const tk = dist.read(pi, ti, Math.min(ntok, ti + 4096))
    for (let k = 0; k < tk.length; k++) { const L = BP[tk[k]] || 0; if (pos + L > start && pos < end) { if (ti0 < 0) ti0 = ti + k; toks.push(tk[k]); off.push(pos - start) } pos += L; walked++; if (pos >= end || toks.length > 300_000) break }
    ti += tk.length; if (toks.length > 300_000) return null
  }
  return { toks, off, ti0 }
}
/** 比較の注記: A・B の区間が共有するノードの区間（同じ dense のトークンが続く所を 1 本に）。rcB なら B の位置を逆にする */
export function sharedNodes(t: Trav, q: Record<string, any>): any {
  const a = q.a, b = q.b; const pidOf = (s: any) => s.pid != null ? Number(s.pid) : pidByName(t, s.path, Number(s.start), Number(s.end))
  const A = tokensIn(t, pidOf(a), a.start, a.end), B = tokensIn(t, pidOf(b), b.start, b.end)
  if (!A || !B) return { error: '区間のトークンが多すぎる（30 万）か、パスが無い' }
  const BP = t.bpOfDense!; const lenB = b.end - b.start
  const at = new Map<number, number>(); B.toks.forEach((d, i) => { if (!at.has(d)) at.set(d, i) })
  const segs: { a0: number; a1: number; b0: number; b1: number; strand: number; n: number }[] = []; let cur: any = null
  A.toks.forEach((d, i) => { const j = at.get(d); if (j == null) { cur = null; return }
    const L = BP[d] || 0; const a0 = Math.max(0, A.off[i]), a1 = A.off[i] + L; let b0 = Math.max(0, B.off[j]), b1 = B.off[j] + L
    if (q.rcB) { const x = lenB - b1, y = lenB - b0; b0 = x; b1 = y }
    if (cur && (j === cur.j + 1 || j === cur.j - 1) && (cur.dir === 0 || cur.dir === j - cur.j)) { cur.s.a1 = a1; if (j > cur.j === !q.rcB) cur.s.b1 = b1; else cur.s.b0 = b0; cur.dir = j - cur.j; cur.j = j; cur.s.n++; cur.s.strand = (cur.dir > 0) === !q.rcB ? 1 : -1 }
    else { const s = { a0, a1, b0, b1, strand: 1, n: 1 }; segs.push(s); cur = { s, j, dir: 0 } } })
  const big = segs.filter(s => s.a1 - s.a0 >= 20 || s.n >= 3)
  return { segs: big.slice(0, 5000), nTokA: A.toks.length, nTokB: B.toks.length, sharedBp: big.reduce((s, x) => s + x.a1 - x.a0, 0) }
}
/** 区間の位置 → その位置のノード（葉の名前）と合意座標（違いのクリックでグラフ・Linear を寄せる）。.refx の点から 65,536 トークンまで歩く */
export function pathPos(t: Trav, q: Record<string, any>): any {
  const pid = q.pid != null && q.pid !== '' ? Number(q.pid) : pidByName(t, String(q.path), Number(q.pos), Number(q.pos) + 1); const pos = Number(q.pos)
  if (!(pid >= 0) || !Number.isFinite(pos)) return { error: 'pid（か path）と pos が要る' }
  const T = tokensIn(t, pid, pos, pos + 1); if (!T || !T.toks.length) return { error: 'その位置のトークンが無い' }
  const d = T.toks[0]; const name = 'n' + idOf(t)(d)
  const r: any = travRefX(t, { path: t.paths[pid].path, start: pos, end: pos + 1 })
  return { node: name, ti: T.ti0, x: r.ok ? r.x0 : null }
}
