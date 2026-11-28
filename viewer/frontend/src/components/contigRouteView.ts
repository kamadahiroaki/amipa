// コンティグの道筋（11-22、11-23 に作り直し）: Linear の片のクリックで横のパネルに出す。/api/trav/pair（contigPair.ts）の結果を
//   ドットプロット（X＝株の窓の中のコンティグを並べたもの、Y＝参照・合意座標・ほかの株）と区間の表で見せる。
//   対応は共有するノードで直接つないだもの。両軸のコンティグは合意座標の向きに揃える。主な対応と重複の写しを分け、逆位の印は主な対応だけに付ける
export interface CRAxis { kind: 'ref' | 'hap' | 'cons'; hid: number; label: string }
export interface CREvent { kind: 'SNP' | '挿入' | '欠失'; at: number; len: number; ref: string; alt: string }
export interface CRSide { path: string; pid: number; hap: string; start: number; end: number }   // コンティグの座標（0 始まり・終端を含まない）
export const CMP_MAX_BP = 1_000_000   // 比較の 1 本の上限（backend compare.ts と同じ）
export interface CRCtx {
  goX(x0: number, x1: number): void                                   // Linear（とグラフ）をその合意座標の範囲へ
  diff(x0: number, x1: number, pids: number[], axis: CRAxis): Promise<{ error?: string; tooMany?: boolean; events?: CREvent[]; nsnp?: number; nins?: number; ndel?: number; insBp?: number; delBp?: number; cols?: number; note?: string }>
  close(): void
  haps: string[]; axis: string                                        // 選べる株（窓の行に出ている株）と今の Y（ref・cons・hap:<株>）
  setAxis(a: string): void; setUnit(hap: string | null): void          // Y を変える・X の株を変える
  refLabel(x: number): string
  compare?(a: CRSide, b: CRSide, orient: 'fwd' | 'rcB'): void        // 11-26（段階 4）: 表の「比べる」→ inspector の比較（minimap2）の結果の窓
  diffSpan(x0: number, x1: number): number                            // 差分の範囲の広さ（合意座標の bp）。差分の可否はこれと DIFF_MAX_BP で決める（ボタンもサーバ側の判定も同じ値）
}

const fmt = (n: number) => Math.round(n).toLocaleString('en-US')
const kb = (n: number) => n >= 1e6 ? (n / 1e6).toFixed(2) + ' Mb' : n >= 1e3 ? (n / 1e3).toFixed(1) + ' kb' : Math.round(n) + ' bp'
// コンティグの短い名前（backend contigPair.ts の tail と同じ規則）。「株#hap#コンティグ#0[a-b]」（vg の部分パス）はコンティグ名＋範囲に。
//   以前は最後の # の後だけを取り、chrY の見出しが「HG02055#1（0）」になっていた
export const contigShort = (p: string) => { const a = p.split('#'); const z = a[a.length - 1]
  if (a.length >= 4 && /^\d+(\[\d+-\d+\])?$/.test(z)) { const m = z.match(/\[\d+-\d+\]$/); return a[a.length - 2] + (m ? m[0] : '') }
  return z }
const esc = (s: string) => s.replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]!))
import { DOT_FWD, DOT_REV, dotSeg } from './dotplot'
const FWD = DOT_FWD, REV = DOT_REV, JUMP = '#d97706', DUP = '#bf8700', HL = 'rgba(255,212,0,.18)'
export const DIFF_MAX_BP = 50_000   // 差分を出す範囲の上限（塩基段と同じく 1 要求の量を抑える）。測るのは合意座標の bp（ほかの株の挿入も含む）で、対象のコンティグの長さではない

/** 差分: 2 行（このコンティグと参照）の塩基 MSA の列を比べて SNP・挿入・欠失を拾う。pos[i]＝列 i の参照の位置（1 始まり。参照の塩基が無い列は直前の位置） */
export function diffEvents(refSeq: string, altSeq: string, pos: Float64Array): { events: CREvent[]; nsnp: number; nins: number; ndel: number; insBp: number; delBp: number } {
  const ev: CREvent[] = []; let nsnp = 0, nins = 0, ndel = 0, insBp = 0, delBp = 0
  let i = 0; const n = Math.min(refSeq.length, altSeq.length)
  while (i < n) {
    const a = refSeq[i], b = altSeq[i]
    if (a === '.' || b === '.' || a === '~' || b === '~') { i++; continue }
    if (a === '-' && b !== '-') { let j = i; while (j < n && refSeq[j] === '-' && altSeq[j] !== '-' && altSeq[j] !== '.') j++; ev.push({ kind: '挿入', at: pos[i], len: j - i, ref: '', alt: altSeq.slice(i, Math.min(j, i + 20)) }); nins++; insBp += j - i; i = j; continue }
    if (a !== '-' && b === '-') { let j = i; while (j < n && altSeq[j] === '-' && refSeq[j] !== '-' && refSeq[j] !== '.') j++; ev.push({ kind: '欠失', at: pos[i], len: j - i, ref: refSeq.slice(i, Math.min(j, i + 20)), alt: '' }); ndel++; delBp += j - i; i = j; continue }
    if (a !== '-' && b !== '-' && a.toUpperCase() !== b.toUpperCase()) { ev.push({ kind: 'SNP', at: pos[i], len: 1, ref: a.toUpperCase(), alt: b.toUpperCase() }); nsnp++ }
    i++
  }
  return { events: ev, nsnp, nins, ndel, insBp, delBp }
}

// ---- 2 本の直接の対応（11-23）: /api/trav/pair。横＝対象（コンティグ、または株の窓の中のコンティグを並べたもの）、縦＝相手。共有するノードで連ねた対角線 ----
export interface PSeg { pid: number; name: string; short: string; hap: string; c0: number; c1: number; off: number; len: number; whole: boolean; trimmed?: boolean; excl?: boolean; flip?: boolean; cons?: boolean; cx0?: number; cx1?: number }
export interface PRun { k: number; ts: number; ps: number; s: number; x0: number; x1: number; y0: number; y1: number; tc0: number; tc1: number; pc0: number; pc1: number; mbp: number; xa: number | null; xb: number | null; flags: string[]; primary: boolean; parent: number | null; copies: number[] }
export interface PYGap { ps: number; y0: number; y1: number; pc0: number; pc1: number }
export interface PGap { ts: number; x0: number; x1: number; tc0: number; tc1: number; xa: number | null; xb: number | null }
export interface PResp { error?: string; consApprox?: boolean; target: { kind: string; label: string; hid: number }; partner: { kind: string; label: string; hid: number }; whole: boolean; refWin?: { name: string; c0: number; c1: number }[] | null; xsegs: PSeg[]; ysegs: PSeg[]; X: number; Y: number; runs: PRun[]; gaps: PGap[]; ygaps?: PYGap[]; win?: [number, number] | null
  stats: { ntokT: number; ntokP: number; nmatch: number; dropped: number; droppedBp: number; repBp: number; matchedX: number; gapParam: number; minrun: number; maxocc: number }; notes: string[]; truncated: string | null; ms: number }
export interface PCtx extends CRCtx { win: boolean; gap: number; unitHap: string | null; hl: string | null; refHap: string | null; setWin(w: boolean): void; setGap(g: number): void }

function pairCtl(ctx: PCtx, d: PResp | null, ownHap: string): string {
  const opt = (v: string, t: string, on: boolean) => `<option value="${esc(v)}"${on ? ' selected' : ''}>${esc(t)}</option>`
  const ax = ctx.axis || 'ref', rh = ctx.refHap
  // X・Y とも同じ株の一覧（窓の行に出ている株）。Y には合意座標も。参照の株は Reference として先頭に
  const xh = ctx.unitHap || ownHap
  // 並び: Consensus と Reference を先頭に、残りは Linear の行の順（系統樹の順）
  const rest = ctx.haps.filter(x => x !== rh)
  let h = `<div class="cr-ctl"><label title="横軸: この株の、窓の中のコンティグを並べる（Consensus なら窓の合意座標の列）">X axis <select class="cr-unit">${opt('__cons', 'Consensus', xh === '__cons')}${rh ? opt(rh, `Reference (${rh})`, xh === rh) : ''}${rest.map(x => opt(x, x, x === xh)).join('')}</select></label>`
  h += `<label title="縦軸に並べる相手">Y axis <select class="cr-axis">${opt('ref', `Reference${rh ? ' (' + rh + ')' : ''}`, ax === 'ref' || (rh != null && ax === 'hap:' + rh))}${opt('cons', d?.consApprox ? 'Consensus (approx.)' : 'Consensus', ax === 'cons')}` +
    `${rest.map(x => opt('hap:' + x, x, ax === 'hap:' + x)).join('')}</select></label></div><div class="cr-ctl">`
  const winOn = ctx.win
  h += `<label title="窓の中（参照の窓のノードを通る部分）か、そのコンティグ全体か">Range <select class="cr-win">${opt('1', 'In window', winOn)}${opt('0', 'Whole contigs', !winOn)}</select></label>`
  h += `<label title="この長さまでの挿入・欠失は 1 つの区間の中に含める（超えると区間を分ける）">Merge gaps ≤ <select class="cr-gap">${([[500, '500 bp'], [2000, '2 kb'], [10000, '10 kb'], [100000, '100 kb']] as [number, string][]).map(([g, t]) => opt(String(g), t, ctx.gap === g)).join('')}</select></label>`
  h += `<label class="cr-muted" title="重複の写しを図に描く"><input type="checkbox" class="cr-showcp" checked> Show copies</label></div>`
  return h
}
function wirePairCtl(el: HTMLElement, ctx: PCtx) {
  el.querySelector('.cr-axis')?.addEventListener('change', e => ctx.setAxis((e.target as HTMLSelectElement).value))
  el.querySelector('.cr-unit')?.addEventListener('change', e => { const v = (e.target as HTMLSelectElement).value; ctx.setUnit(v || null) })
  el.querySelector('.cr-win')?.addEventListener('change', e => ctx.setWin((e.target as HTMLSelectElement).value === '1'))
  el.querySelector('.cr-gap')?.addEventListener('change', e => ctx.setGap(Number((e.target as HTMLSelectElement).value)))
}

export function renderPair(el: HTMLElement, d: PResp, ctx: PCtx, title: string, ownHap: string) {
  const head = `<div class="cr-head"><b>X: ${esc(title)}${ctx.hl ? `<span class="cr-muted" style="font-weight:400">（${esc(contigShort(ctx.hl))}）</span>` : ''}</b>${d.error ? '' : `<span class="cr-muted">${kb(d.X)}</span>`}<button class="cr-x" title="閉じる">×</button></div>`
  if (d.error) { el.innerHTML = head + pairCtl(ctx, null, ownHap) + `<div class="cr-note">${esc(d.error)}</div>`; el.querySelector('.cr-x')!.addEventListener('click', () => ctx.close()); wirePairCtl(el, ctx); return }
  const runs = d.runs, xs = d.xsegs, ys = d.ysegs
  const prims = runs.filter(r => r.primary), cps = runs.filter(r => !r.primary); const byK = new Map(runs.map(r => [r.k, r]))
  const nInv = prims.filter(r => r.flags.includes('逆位')).length, nRevAll = prims.filter(r => r.flags.includes('向き逆')).length
  const gapBp = d.gaps.reduce((a, g) => a + g.x1 - g.x0, 0)
  const multiX = xs.length > 1 && new Set(xs.map(s => s.name)).size > 1, multiY = new Set(ys.map(s => s.name)).size > 1
  // 短い名前: 同じ軸のコンティグ名に共通の頭を …で省く（JAHEPD010000033.1・JAHEPD010000283.1 → …033.1・…283.1）
  const abbr = (segs: PSeg[]) => { const u = [...new Set(segs.map(s => s.short))]; if (u.length < 2) return; let k = 0; while (u.every(n => n.length > k + 3 && n[k] === u[0][k])) k++; while (k > 0 && /[A-Za-z0-9]/.test(u[0][k - 1]) && /[A-Za-z]/.test(u[0][k - 1])) k--; if (k >= 4) for (const s of segs) s.short = '…' + s.short.slice(k) }   // 英字の途中で切らない（GRCh38.chr8 → …hr8 にしない）
  abbr(xs); abbr(ys)
  for (const y of ys) if (y.cons) { y.short = `x ${((y.cx0 ?? 0) / 1e6).toFixed(2)}–${((y.cx1 ?? 0) / 1e6).toFixed(2)}M`; y.whole = true }   // 合意座標の塊は列の番号で名前を付ける
  const hlT = new Set(xs.map((s, i) => s.name === ctx.hl ? i : -1).filter(i => i >= 0))   // クリックしたコンティグ
  let html = head + pairCtl(ctx, d, ownHap)
  html += `<div class="cr-note">相手 <b>${esc(d.partner.label)}</b>。共有するノードで直接つないだ対応（bp の精度）。対応 ${(100 * d.stats.matchedX / Math.max(1, d.X)).toFixed(1)}%・主な区間 ${prims.length}・逆位 ${nInv}${nRevAll ? `・向き逆（コンティグ全体） ${nRevAll}` : ''}・重複の写し ${cps.length}（${kb(cps.reduce((a, r) => a + r.mbp, 0))}）・対応なし ${d.gaps.length}（${kb(gapBp)}）</div>`
  for (const n of d.notes) html += `<div class="cr-note">${esc(n)}</div>`
  if (d.truncated) html += `<div class="cr-note" style="color:#9a6700">${esc(d.truncated)}</div>`
  html += `<div class="cr-key"><span title="両軸とも、コンティグの向きを合意座標の向きに揃えてある（逆なら逆相補で表示）"><i style="background:${FWD}"></i>同じ向き</span><span title="揃えた後で向きが逆の区間。同じコンティグに同じ向きの区間もあれば「逆位」、全部逆なら「向き逆（コンティグ全体）」"><i style="background:${REV}"></i>逆向き</span><span title="軸の上で別のコンティグに替わる所"><i style="background:#8c959f;width:2px"></i>別のコンティグへ</span><span title="軸の上で同じコンティグの途中を省いた所。窓の外へ出て戻る・構築時に切られた断片など、その間のコンティグの範囲は軸に無い。前後の範囲は軸の札とホバーで"><b style="color:${JUMP};font-weight:700">≈</b> 同じコンティグの途中を省略</span><span title="主な対応（横の順につながる鎖）と横か縦で重なる別の対応。分節重複の写しなど。逆位の印は付けない"><i style="background:${FWD};opacity:.4"></i>重複の写し（薄い）</span><span title="横軸の下辺＝X だけ、縦軸の左辺＝Y だけにある範囲"><i style="background:#8c959f;height:6px"></i>対応なし</span></div>`
  { const fl = [...new Set([...xs, ...ys].filter(s => s.flip).map(s => s.short))]; if (fl.length) html += `<div class="cr-muted">逆相補で表示（合意座標と向きを揃えた）: ${fl.map(esc).join('・')}</div>` }
  if (d.win || d.refWin) html += `<div class="cr-muted">窓＝Linear の表示範囲${d.win ? `（合意座標 x ${fmt(d.win[0])}–${fmt(d.win[1])}）` : ''}${d.refWin && d.refWin.length ? `。参照では ${d.refWin.map(w => `${esc(contigShort(w.name))}:${fmt(w.c0)}–${fmt(w.c1)}`).join('・')}（go の参照区間も含む）` : ''}。この範囲のノードを通る部分を並べる。Linear の桃色の縦線は go の地点の印</div>`
  html += `<svg class="cr-dot" viewBox="0 0 420 356" width="100%"></svg>`
  html += `<div class="cr-sub">区間（横の順）</div><table class="cr-tbl"><thead><tr><th>#</th><th></th><th>対象</th><th>相手${ys[0]?.cons ? ' Consensus（累積 bp）' : multiY ? '' : ` ${esc(ys[0]?.short ?? '')}`}</th><th>長さ</th><th></th></tr></thead><tbody></tbody></table>`
  { const yg = (d.ygaps || []).filter(g => g.y1 - g.y0 >= 10_000).sort((a, b) => (b.y1 - b.y0) - (a.y1 - a.y0)).slice(0, 30)
    if (yg.length) html += `<div class="cr-sub">縦だけにある範囲（X に無い・10 kb 以上・長い順）</div><table class="cr-tbl"><tbody>${yg.map(g => `<tr><td class="num">${esc(ys[g.ps].short)}:${fmt(g.pc0)}–${fmt(g.pc1)}</td><td class="num">${kb(g.y1 - g.y0)}</td></tr>`).join('')}</tbody></table>` }
  if (d.stats.repBp > 0) html += `<div class="cr-note">相手に ${d.stats.maxocc} 回より多く出るノード（反復）は使っていない（対象で ${kb(d.stats.repBp)}）</div>`
  el.innerHTML = html
  el.querySelector('.cr-x')!.addEventListener('click', () => ctx.close()); wirePairCtl(el, ctx)
  const NS = 'http://www.w3.org/2000/svg'
  const svg = el.querySelector('.cr-dot')!
  const mk = (tag: string, a: Record<string, string | number>, txt?: string, parent: Element = svg) => { const e = document.createElementNS(NS, tag); for (const k in a) e.setAttribute(k, String(a[k])); if (txt != null) e.textContent = txt; parent.appendChild(e); return e }
  const L = 58, T = 8, W = 350, H = 300
  const X = (v: number) => L + v / Math.max(1, d.X) * W, Y = (v: number) => T + H - v / Math.max(1, d.Y) * H
  mk('rect', { x: L, y: T, width: W, height: H, fill: 'none', stroke: '#d0d7de' })
  // コンティグの境目と名前（横は下、縦は左）
  // 11-29: 軸の札は区間ごとに「コンティグ名」と「bp の範囲」の 2 段（入らなければ片方、それも入らなければホバーだけ）。範囲は軸の向き（左→右・下→上）の順に書く（逆相補なら大きい方から）
  const rng = (s: PSeg) => { if (s.whole && s.cons) return ''; const a = s.flip ? s.c1 : s.c0, b = s.flip ? s.c0 : s.c1, n = Math.abs(b - a)
    if (n < 2e5) return `${fmt(a)}–${fmt(b)} bp`   // 200 kb 未満は bp まで
    const dg = n >= 2e6 ? 2 : 3; return `${(a / 1e6).toFixed(dg)}–${(b / 1e6).toFixed(dg)} Mb` }
  const nm = (s: PSeg) => s.short + (s.flip ? '（逆相補）' : '')
  const tipOf = (s: PSeg) => `${s.name} ${s.flip ? `${fmt(s.c1)}→${fmt(s.c0)}（逆相補で表示: コンティグ全体の向きが合意座標と逆）` : `${fmt(s.c0)}–${fmt(s.c1)}`}${s.excl ? '（冗長なコンティグ）' : ''}`
  const CW = 5.0   // 9 px の字の幅の目安
  const labels = (s: PSeg, room: number): string[] => { const a = nm(s), b = rng(s); const fit = (t: string) => t.length * CW <= room
    if (b && fit(a) && fit(b)) return [a, b]; if (b && fit(`${a} ${b}`)) return [`${a} ${b}`]; if (fit(a)) return [a]; if (b && fit(b)) return [b]; return [] }
  // 境目: 別のコンティグなら灰の実線。同じコンティグの途中を省いた所（窓の外へ出て戻る・切られた断片）は薄い線と軸の上の ≈（軸を省略した印）。以前は橙の破線と「跳び」の札で、コンティグの切れ目に見えた
  const skipTip = (a: PSeg, b: PSeg) => { const e = a.flip ? a.c0 : a.c1, st = b.flip ? b.c1 : b.c0; return `同じコンティグ ${a.name} の途中を省略: ${fmt(e)} から ${fmt(st)} へ（間の ${kb(Math.abs(st - e))} はこの軸に無い）` }
  const bound = (segs: PSeg[], i: number, horiz: boolean) => { const a = segs[i - 1], b = segs[i]; const same = a.name === b.name
    const at = horiz ? Y(b.off) : X(b.off); const ln = mk('line', horiz ? { x1: L, x2: L + W, y1: at, y2: at } : { x1: at, x2: at, y1: T, y2: T + H }, undefined)
    ln.setAttribute('stroke', same ? '#e5e9ee' : '#8c959f'); ln.setAttribute('stroke-width', same ? '1' : '1.2')
    if (same) { mk('title', {}, skipTip(a, b), ln)
      mk('title', {}, skipTip(a, b), mk('text', horiz ? { x: L, y: at + 4, 'text-anchor': 'middle', 'font-size': 12, 'font-weight': 700, fill: JUMP, style: 'cursor:help' } : { x: at, y: T + H + 4, 'text-anchor': 'middle', 'font-size': 12, 'font-weight': 700, fill: JUMP, style: 'cursor:help' }, '≈')) } else mk('title', {}, `${a.name} → ${b.name}（別のコンティグ）`, ln) }
  xs.forEach((s, i) => { if (i) bound(xs, i, false)
    const w = X(s.off + s.len) - X(s.off); const t = labels(s, w - 4); const cx = X(s.off + s.len / 2)
    t.forEach((txt, j) => mk('title', {}, tipOf(s), mk('text', { x: cx, y: T + H + 13 + 10 * j, 'font-size': 9, fill: j ? '#57606a' : '#24292f', 'text-anchor': 'middle' }, txt))) })
  ys.forEach((s, i) => { if (i) bound(ys, i, true)
    const h = Y(s.off) - Y(s.off + s.len); const t = labels(s, h - 4); const cy = Y(s.off + s.len / 2)
    t.forEach((txt, j) => { const x = L - 6 - 10 * (t.length - 1 - j); mk('title', {}, tipOf(s), mk('text', { x, y: cy, 'font-size': 9, fill: j ? '#57606a' : '#24292f', 'text-anchor': 'middle', transform: `rotate(-90 ${x} ${cy})` }, txt)) }) })
  for (const i of hlT) { const s = xs[i]; mk('title', {}, `${s.name}（クリックしたコンティグ）`, mk('rect', { x: X(s.off), y: T, width: Math.max(1, X(s.off + s.len) - X(s.off)), height: H, fill: HL })) }
  for (const g of d.ygaps || []) mk('title', {}, `縦だけ（X に無い）: ${ys[g.ps].short}:${fmt(g.pc0)}–${fmt(g.pc1)}（${kb(Math.abs(g.pc1 - g.pc0))}）`, mk('rect', { x: L, y: Y(g.y1), width: 4, height: Math.max(1, Y(g.y0) - Y(g.y1)), fill: '#8c959f' }))
  for (const g of d.gaps) mk('rect', { x: X(g.x0), y: T + H - 4, width: Math.max(1, X(g.x1) - X(g.x0)), height: 4, fill: '#8c959f' })
  const lines = new Map<number, Element>()
  // 写しを先に（薄く細く）、主な区間を上に描く
  const frame = { X: d.X, Y: d.Y, L, T, W, H }   // 11-26: 対角線は比較の結果の窓と同じ描き方（dotplot.ts）
  for (const r of [...cps, ...prims]) { const ln = dotSeg(svg, frame, { x0: r.x0, x1: r.x1, y0: r.y0, y1: r.y1, s: r.s, width: r.primary ? 2 : 1.2, ...(r.primary ? {} : { opacity: 0.4, cls: 'cr-cpl' }) })
    mk('title', {}, `#${r.k} ${r.primary ? '' : '重複の写し・'}${r.s > 0 ? '同じ向き' : r.flags.includes('向き逆') ? '逆向き（コンティグ全体・逆位かは決まらない）' : '逆向き'}  対象 ${fmt(r.tc0)}–${fmt(r.tc1)}  相手 ${ys[r.ps].short}:${fmt(r.pc0)}→${fmt(r.pc1)}${r.flags.length ? '  ' + r.flags.join('・') : ''}${r.parent ? `（#${r.parent} の写し）` : ''}`, ln); lines.set(r.k, ln) }
  el.querySelector('.cr-showcp')?.addEventListener('change', e => { const on = (e.target as HTMLInputElement).checked; svg.querySelectorAll('.cr-cpl').forEach(x => (x as SVGElement).style.display = on ? '' : 'none') })
  mk('text', { x: L + W / 2, y: T + H + 40, 'text-anchor': 'middle', 'font-size': 10, fill: '#24292f' }, `横: ${d.target.label}（${kb(d.X)}）`)
  mk('text', { x: 12, y: T + H / 2, 'text-anchor': 'middle', 'font-size': 10, fill: '#24292f', transform: `rotate(-90 12 ${T + H / 2})` }, `縦: ${d.partner.label}（${kb(d.Y)}）`)
  // 表: 区間と対応なしを横の順に
  const tb = el.querySelector('.cr-tbl tbody')!
  const items: ({ r: PRun } | { g: PGap })[] = [...prims.map(r => ({ r })), ...cps.filter(r => !r.parent || !byK.has(r.parent)).map(r => ({ r })), ...d.gaps.map(g => ({ g }))].sort((a, b) => ('r' in a ? a.r.x0 : a.g.x0) - ('r' in b ? b.r.x0 : b.g.x0))
  const tName = (ts: number) => multiX ? esc(xs[ts].short) + ':' : ''
  const chip = (f: string) => { const tip: Record<string, string> = { '逆位': '向きを揃えた後で逆向き。同じコンティグに同じ向きの区間もある（切れ目が見えている）', '向き逆': 'このコンティグの対応はすべて逆向き（コンティグ全体）。切れ目が見えないので、逆位かどうかはここからは決まらない', '入れ子の逆位': '主な区間の中の同じ所にある、向きの逆な短い区間', '重複の写し（順）': '主な対応と横か縦で重なる別の対応（分節重複の写しなど）。同じ向き', '重複の写し（逆）': '主な対応と横か縦で重なる別の対応（分節重複の写しなど）。逆向き。逆位ではない' }
    const col = f.startsWith('重複の写し') ? '#8c959f' : f.includes('逆位') ? REV : f === '向き逆' ? '#57606a' : DUP; return `<span class="cr-chip" style="border-color:${col};color:${col};background:transparent" title="${esc(tip[f] || f)}">${esc(f === '向き逆' ? '向き逆（コンティグ全体）' : f)}</span>` }
  const MAXROW = 600; let nrow = 0; let firstHl: HTMLTableRowElement | null = null
  for (const it of items) {
    if (nrow++ >= MAXROW) { const tr = document.createElement('tr'); tr.innerHTML = `<td colspan="6" class="cr-muted">ほか ${items.length - MAXROW} 行（まとめる差を大きくすると減る）</td>`; tb.appendChild(tr); break }
    const tr = document.createElement('tr')
    if ('g' in it) { const g = it.g
      tr.innerHTML = `<td></td><td></td><td class="num">${tName(g.ts)}${fmt(g.tc0)}–${fmt(g.tc1)}</td><td class="cr-muted">対応なし</td><td class="num">${kb(g.x1 - g.x0)}</td><td>${g.xa != null ? '<button class="cr-go" data-act="go" title="Linear でこの範囲へ">移動</button>' : ''}</td>`
      tr.addEventListener('click', e => { if ((e.target as HTMLElement).dataset?.act === 'go' && g.xa != null && g.xb != null) ctx.goX(g.xa, g.xb) })
      tb.appendChild(tr); continue }
    addRun(it.r, tr, false)
  }
  if (firstHl) { const row = firstHl as HTMLTableRowElement; setTimeout(() => { const box = el.closest('.tv-route') as HTMLElement | null ?? el; box.scrollTop = Math.max(0, row.offsetTop - 120) }, 0) }   // クリックしたコンティグの最初の行まで
  function addRun(r: PRun, tr: HTMLTableRowElement, sub: boolean) {
    const len = r.x1 - r.x0
    // rel-fixes: 可否は差分の処理（routeDiff）と同じ「合意座標の bp」で測る。以前は対象のコンティグの長さで測り、32.1 kb の区間で押せて「範囲 70.9 kb は広すぎます」と断られた
    // 11-26（段階 4）: 「比べる」は inspector の比較（2 本の配列を minimap2 で整列）に渡す。範囲は両方のコンティグの座標で、それぞれ 1 Mb まで
    const tsg = xs[r.ts], psg = ys[r.ps]
    const sideT: CRSide | null = tsg && tsg.pid >= 0 ? { path: tsg.name, pid: tsg.pid, hap: tsg.hap, start: Math.min(r.tc0, r.tc1), end: Math.max(r.tc0, r.tc1) } : null
    const sideP: CRSide | null = psg && psg.pid >= 0 && !psg.cons ? { path: psg.name, pid: psg.pid, hap: psg.hap, start: Math.min(r.pc0, r.pc1), end: Math.max(r.pc0, r.pc1) } : null
    const useCmp = !!ctx.compare
    const span = useCmp ? Math.max(sideT ? sideT.end - sideT.start : Infinity, sideP ? sideP.end - sideP.start : Infinity) : r.xa != null && r.xb != null ? ctx.diffSpan(r.xa, r.xb) : Infinity
    const lim = useCmp ? CMP_MAX_BP : DIFF_MAX_BP
    const canDiff = span <= lim && d.partner.kind !== 'cons' && (!useCmp || (!!sideT && !!sideP))
    const noDiff = d.partner.kind === 'cons' ? '合意座標が相手のときは比べない（配列が無い）' : useCmp ? (!sideT || !sideP ? '片方が合意座標の列で、配列が無い' : `${kb(span)} は比べる上限 ${kb(lim)} を超える`) : r.xa == null ? 'この区間は合意座標の範囲が決まらない' : `合意座標で ${kb(span)}（ほかの株の挿入を含む）。差分は ${kb(DIFF_MAX_BP)} 以下の範囲だけ`
    const cpBtn = r.copies.length ? `<button class="cr-go" data-act="cp" title="この区間と重なる重複の写しを下に開く">写し ${r.copies.length} ▸</button>` : ''
    if (sub) { tr.style.display = 'none'; tr.style.opacity = '0.75' }
    if (hlT.has(r.ts)) { tr.style.background = '#fff8c5'; if (!firstHl && !sub) firstHl = tr }
    tr.innerHTML = `<td>${sub ? '└' : ''}#${r.k}</td><td style="color:${r.s > 0 ? FWD : REV};font-weight:700;${r.primary ? '' : 'opacity:.5'}" title="${r.s > 0 ? '同じ向き' : '逆向き'}">${r.s > 0 ? '→' : '←'}</td><td class="num">${tName(r.ts)}${fmt(r.tc0)}–${fmt(r.tc1)}</td><td class="num">${multiY ? esc(ys[r.ps].short) + ':' : ''}${fmt(r.pc0)}→${fmt(r.pc1)}</td><td class="num">${kb(len)}</td>` +
      `<td>${r.flags.map(chip).join('')}${cpBtn}${r.xa != null ? '<button class="cr-go" data-act="go" title="Linear でこの範囲へ">移動</button>' : ''}<button class="cr-go" data-act="diff" ${canDiff ? (useCmp ? 'title="この区間の 2 本の配列を minimap2 で整列して、結果の窓に出す（inspector の比較）"' : '') : `disabled title="${esc(noDiff)}"`}>${useCmp ? '比べる' : '差分'}</button></td>`
    tb.appendChild(tr)
    const tr2 = document.createElement('tr'); tr2.className = 'cr-sub2'; const td = document.createElement('td'); td.colSpan = 6; td.innerHTML = '<div class="cr-diffbox"></div>'; tr2.appendChild(td); tb.appendChild(tr2)
    const subRows: HTMLTableRowElement[] = []
    if (!sub) for (const c of r.copies) { const cr = byK.get(c); if (!cr) continue; const t2 = document.createElement('tr'); addRun(cr, t2, true); subRows.push(t2) }
    tr.addEventListener('mouseenter', () => lines.get(r.k)?.setAttribute('stroke-width', '5')); tr.addEventListener('mouseleave', () => lines.get(r.k)?.setAttribute('stroke-width', r.primary ? '2' : '1.2'))
    tr.addEventListener('click', e => { const tg = e.target as HTMLElement; const act = tg.dataset?.act; if (act === 'go' && r.xa != null && r.xb != null) ctx.goX(r.xa, r.xb)
      else if (act === 'diff' && useCmp && sideT && sideP) ctx.compare!(sideT, sideP, r.s < 0 ? 'rcB' : 'fwd')
      else if (act === 'diff' && r.xa != null && r.xb != null) diffPair(td.querySelector('.cr-diffbox') as HTMLElement, ctx, d, r, tg)
      else if (act === 'cp') { const open = subRows[0]?.style.display === 'none'; for (const x of subRows) x.style.display = open ? '' : 'none'; tg.textContent = `写し ${r.copies.length} ${open ? '▾' : '▸'}` } })
  }
}
function diffPair(box: HTMLElement, ctx: PCtx, d: PResp, r: PRun, btn?: HTMLElement) {
  box.innerHTML = `<div class="cr-muted">差分を計算中…</div>`
  const axis = { kind: d.partner.kind === 'ref' ? 'ref' : 'hap', hid: d.partner.hid, label: d.partner.label } as CRAxis
  void ctx.diff(r.xa!, r.xb!, [d.xsegs[r.ts].pid], axis).then(o => {
    // rel-fixes: グラフの片が多すぎて比べられないときは、ボタンのすぐ下（その行の直下の全幅の枠）に理由と次の手を出し、ボタンにも同じ文を付ける。
    //   ボタンの右に足すと、表が道筋のパネルより広いときに見えない所に出た
    if (o.error && o.tooMany) { const pw = (box.closest('.tv-route') as HTMLElement | null)?.clientWidth   // 表がパネルより広いので、パネルの幅に収めて左に留める
      box.innerHTML = `<div class="cr-note cr-diffmsg" style="color:#9a6700;border-left:3px solid #d4a72c;padding-left:6px;white-space:normal;position:sticky;left:0;${pw ? `max-width:${pw - 28}px` : ''}">#${r.k}: ${esc(o.error)}</div>`
      if (btn) { btn.title = o.error; btn.style.borderColor = '#d4a72c'; btn.style.color = '#9a6700' } return }
    if (o.error) { box.innerHTML = `<div class="cr-note">差分: ${esc(o.error)}</div>`; return }
    const ev = o.events || []
    box.innerHTML = `<div><b>差分</b> #${r.k}: SNP ${o.nsnp}・挿入 ${o.nins}（${kb(o.insBp || 0)}）・欠失 ${o.ndel}（${kb(o.delBp || 0)}）</div>` +
      (ev.length ? `<table class="cr-tbl cr-diff"><tbody>${ev.slice(0, 40).map(e => `<tr><td>${e.kind}</td><td class="num">${Number.isFinite(e.at) ? fmt(e.at) : '?'}</td><td>${e.kind === 'SNP' ? `${e.ref}&gt;${e.alt}` : kb(e.len)}</td></tr>`).join('')}</tbody></table>${ev.length > 40 ? `<div class="cr-muted">ほか ${ev.length - 40}</div>` : ''}` : '<div class="cr-muted">違いなし</div>')
  })
}
