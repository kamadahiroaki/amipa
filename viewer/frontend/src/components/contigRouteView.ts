// コンティグの道筋（11-22）: Linear の片のクリックで横のパネルに出す。11-23 から相手が参照・株・コンティグのときは renderPair（/api/trav/pair、共有ノードの直接の対応）。
// 以下の renderContigRoute・renderHapRoute は相手が合意座標（近似）のときだけ使う。/api/trav/contig の要約から
//   1. ドットプロット（横＝コンティグ上の位置、縦＝参照座標。順向き青・逆向き赤・2 回通る区間は黄の帯・断片の境目は破線）
//   2. 2 回通る区間の拡大（参照の軸の上に、その区間を通る区間を矢印で）
//   3. 道筋の表（参照座標の連続区間。2 回・クリップの印、内訳、移動、差分）
//   4. 差分（選んだ範囲で、この株の配列が参照とどこで違うか: SNP・挿入・欠失）。塩基段と同じ /api/bubble_msa/ranges を 2 行だけで
export interface CRFine { r0: number; r1: number; c0: number; c1: number; x0: number; x1: number; dir: number; tdir: number }
export interface CRSeg { k: number; pid: number; frag: number; dir: number; chrom: string; r0: number; r1: number; c0: number; c1: number; x0: number; x1: number; nanch: number; fine: CRFine[] }
export interface CRExcl { path: string; chrom: string; r0: number; r1: number; c0: number; c1: number; dir: number; nanch: number }
export interface CRAxis { kind: 'ref' | 'hap' | 'cons'; hid: number; label: string }
export interface CRResp { axis?: CRAxis; exactEnds?: [number, number]; unmapped?: number; excl?: CRExcl[] | null; path: string; hap: string; refHap: string; refHid: number; ctgLen: number; frags: { pid: number; c0: number; c1: number }[]; segs: CRSeg[]; dups: { a: number; b: number; chrom: string; r0: number; r1: number }[]; clips: { after: number; c0: number; c1: number }[]; truncated?: boolean; ms?: number; error?: string }
export interface CRCtx {
  goX(x0: number, x1: number): void                                   // Linear（とグラフ）をその合意座標の範囲へ
  fine(k: number, path?: string): Promise<{ error?: string; runs?: { r0: number; r1: number; c0: number; c1: number; n: number }[] }>   // 区間 k の細かい内訳（.xtiles）
  diff(x0: number, x1: number, pids: number[], axis: CRAxis): Promise<{ error?: string; events?: CREvent[]; nsnp?: number; nins?: number; ndel?: number; insBp?: number; delBp?: number; cols?: number; note?: string }>
  close(): void
  haps: string[]; axis: string                                        // 比較相手の選択肢（株の一覧）と今の相手（ref・cons・hap:<株>）
  setAxis(a: string): void; setUnit(hap: string | null): void          // 相手を変える・株単位にする（null＝このコンティグ）
  refLabel(x: number): string                                         // 合意座標 → 参照の位置の文字（合意座標が軸のときの目盛り）
}
export interface CREvent { kind: 'SNP' | '挿入' | '欠失'; at: number; len: number; ref: string; alt: string }

const fmt = (n: number) => Math.round(n).toLocaleString('en-US')
const kb = (n: number) => n >= 1e6 ? (n / 1e6).toFixed(2) + ' Mb' : n >= 1e3 ? (n / 1e3).toFixed(1) + ' kb' : Math.round(n) + ' bp'
const esc = (s: string) => s.replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]!))
const FWD = '#1f6feb', REV = '#d1242f', JUMP = '#d97706', DUP = '#bf8700', DUPBG = 'rgba(191,135,0,.18)', CLIP = '#8c959f', EXCL = '#8250df'
const DIFF_MAX_BP = 50_000   // 差分を出す範囲の上限（塩基段と同じく 1 要求の量を抑える）

/** fine の中で参照座標 r に当たる合意座標 x（道の向きに沿って線形） */
function xAtRef(f: CRFine, r: number): number { const xs = f.tdir >= 0 ? f.x0 : f.x1, xe = f.tdir >= 0 ? f.x1 : f.x0; const t = (r - f.r0) / ((f.r1 - f.r0) || 1); return xs + Math.max(0, Math.min(1, t)) * (xe - xs) }
function xRangeOfRef(s: CRSeg, a: number, b: number): [number, number] | null {
  let lo = Infinity, hi = -Infinity
  for (const f of s.fine) { const fl = Math.min(f.r0, f.r1), fh = Math.max(f.r0, f.r1); const l = Math.max(fl, a), h = Math.min(fh, b); if (h < l) continue; for (const r of [l, h]) { const x = xAtRef(f, r); lo = Math.min(lo, x); hi = Math.max(hi, x) } }
  return lo <= hi ? [Math.floor(lo), Math.ceil(hi)] : null
}

/** 見出しの選択（相手・単位）。unitHap＝株単位のときその株 */
function headCtl(ctx: CRCtx, ownHap: string, unitHap: string | null): string {
  const opt = (v: string, t: string, on: boolean) => `<option value="${esc(v)}"${on ? ' selected' : ''}>${esc(t)}</option>`
  const ax = ctx.axis || 'ref'
  return `<div class="cr-ctl"><label>相手 <select class="cr-axis">${opt('ref', '参照', ax === 'ref')}${opt('cons', '合意座標', ax === 'cons')}${ctx.haps.map(h => opt('hap:' + h, h, ax === 'hap:' + h)).join('')}</select></label>` +
    `<label>単位 <select class="cr-unit">${opt('', 'コンティグ', !unitHap)}${[ownHap, ...ctx.haps.filter(h => h !== ownHap)].filter(Boolean).map(h => opt(h, '株 ' + h + '（窓の中）', unitHap === h)).join('')}</select></label></div>`
}
function wireCtl(el: HTMLElement, ctx: CRCtx) {
  el.querySelector('.cr-axis')?.addEventListener('change', e => ctx.setAxis((e.target as HTMLSelectElement).value))
  el.querySelector('.cr-unit')?.addEventListener('change', e => { const v = (e.target as HTMLSelectElement).value; ctx.setUnit(v || null) })
}
const axisName = (a?: CRAxis) => !a || a.kind === 'ref' ? '参照' : a.kind === 'cons' ? '合意座標' : a.label
const axisUnit = (a?: CRAxis) => a && a.kind === 'cons' ? 'x' : 'Mb'

export function renderContigRoute(el: HTMLElement, d: CRResp, ctx: CRCtx) {
  if (d.error) { el.innerHTML = `<div class="cr-head"><b>コンティグの道筋</b><button class="cr-x" title="閉じる">×</button></div><div class="cr-note">${esc(d.error)}</div>`; el.querySelector('.cr-x')!.addEventListener('click', () => ctx.close()); return }
  const segs = d.segs; const byK = new Map(segs.map(s => [s.k, s]))
  // 縦軸の染色体: 区間の bp の合計が最も多い染色体（ほかの染色体の区間は表にだけ出す）
  const chromBp = new Map<string, number>(); for (const s of segs) chromBp.set(s.chrom, (chromBp.get(s.chrom) || 0) + Math.abs(s.c1 - s.c0))
  const chrom = [...chromBp].sort((a, b) => b[1] - a[1])[0]?.[0] ?? ''
  const dupsOf = (k: number) => d.dups.filter(u => u.a === k || u.b === k)
  const short = (c: string) => d.axis && d.axis.kind === 'hap' ? c : c.replace(/^.*\./, '')   // 参照の染色体名（GRCh38.chr17）は頭を落とす。ほかの株のコンティグ名はそのまま
  const short2 = (p: string) => p.includes('#') ? p.slice(p.lastIndexOf('#') + 1) : p
  let html = `<div class="cr-head"><b>${esc(d.path)}</b><span class="cr-muted">${kb(d.ctgLen)}</span><button class="cr-x" title="閉じる">×</button></div>` + headCtl(ctx, d.hap, null)
  if (d.exactEnds && d.exactEnds[1]) html += `<div class="cr-note">端の位置 ${d.exactEnds[0]}/${d.exactEnds[1]} が bp の精度（ほかは補間）${d.unmapped ? `・${esc(axisName(d.axis))} に対応の無い通過 ${d.unmapped} 本は出さない` : ''}</div>`
  html += `<div class="cr-key"><span><i style="background:${FWD}"></i>順</span><span><i style="background:${REV}"></i>逆</span><span><i style="background:${DUP}"></i>2 回通る</span><span><i style="border-top:2px dashed ${CLIP};height:0"></i>断片の境目</span>${d.excl && d.excl.length ? `<span><i style="background:${EXCL}"></i>除外コンティグ</span>` : ''}</div>`
  html += `<svg class="cr-dot" viewBox="0 0 420 300" width="100%"></svg>`
  if (d.excl === null || d.excl === undefined) html += `<div class="cr-note">除外コンティグの重なりはこの DB では出せない（.excl が無い）</div>`
  if (d.dups.length) html += `<div class="cr-sub">2 回通る区間</div><div class="cr-bps"></div>`
  html += `<div class="cr-sub">道筋（${esc(axisName(d.axis))}で 50 kb 未満の飛びはまとめる）</div><table class="cr-tbl"><thead><tr><th>#</th><th></th><th>${esc(axisName(d.axis))}</th><th>長さ</th><th>コンティグ</th><th></th></tr></thead><tbody></tbody></table>`
  if (d.truncated) html += `<div class="cr-note">通過が多いので先頭の一部だけ</div>`
  el.innerHTML = html
  el.querySelector('.cr-x')!.addEventListener('click', () => ctx.close()); wireCtl(el, ctx)
  const NS = 'http://www.w3.org/2000/svg'
  const mk = (svg: Element, tag: string, a: Record<string, string | number>, txt?: string) => { const e = document.createElementNS(NS, tag); for (const k in a) e.setAttribute(k, String(a[k])); if (txt != null) e.textContent = txt; svg.appendChild(e); return e }
  // 1. ドットプロット
  { const svg = el.querySelector('.cr-dot')!; const L = 54, T = 8, W = 356, H = 250
    const onC = segs.filter(s => s.chrom === chrom); const rs = onC.flatMap(s => [s.r0, s.r1]); const y0 = Math.min(...rs), y1 = Math.max(...rs); const x0 = 0, x1 = Math.max(1, d.ctgLen)
    const X = (v: number) => L + (v - x0) / (x1 - x0) * W, Y = (v: number) => T + H - (v - y0) / Math.max(1, y1 - y0) * H
    mk(svg, 'rect', { x: L, y: T, width: W, height: H, fill: 'none', stroke: '#d0d7de' })
    for (const u of d.dups) { if (u.chrom !== chrom) continue; const m = (u.r0 + u.r1) / 2; mk(svg, 'rect', { x: L, y: Y(m) - 3, width: W, height: 6, fill: DUPBG }); mk(svg, 'line', { x1: L, x2: L + W, y1: Y(m), y2: Y(m), stroke: DUP, 'stroke-dasharray': '4 3' }) }
    for (const c of d.clips) mk(svg, 'line', { x1: X(c.c0), x2: X(c.c0), y1: T, y2: T + H, stroke: CLIP, 'stroke-dasharray': '3 3' })
    // 1 本の通過の中で参照が大きく跳ぶもの（分節重複が合意座標でまとまり、通過が写しの間を渡る所。8p23.1 の逆位の切れ目など）は、線でなく細い灰の破線で（内訳で細かく見られる）
    const jump = (f: CRFine) => Math.abs(f.r1 - f.r0) > 3 * Math.abs(f.c1 - f.c0) + 50_000
    for (const s of onC) for (const f of s.fine) mk(svg, 'line', jump(f) ? { x1: X(f.c0), x2: X(f.c1), y1: Y(f.r0), y2: Y(f.r1), stroke: '#8c959f', 'stroke-width': 1, 'stroke-dasharray': '3 3' } : { x1: X(f.c0), x2: X(f.c1), y1: Y(f.r0), y2: Y(f.r1), stroke: f.dir > 0 ? FWD : REV, 'stroke-width': 2.5, 'stroke-linecap': 'round' })
    for (const s of onC) { if (Math.abs(X(s.c1) - X(s.c0)) < 14 && Math.abs(Y(s.r1) - Y(s.r0)) < 14 && segs.length > 12) continue; const cx = (X(s.c0) + X(s.c1)) / 2, cy = (Y(s.r0) + Y(s.r1)) / 2; mk(svg, 'text', { x: cx + 4, y: cy - 4, 'font-size': 10, fill: '#57606a' }, '#' + s.k) }
    const isC = d.axis?.kind === 'cons'; const ty = (v: number) => isC ? (v / 1e6).toFixed(2) + 'M' : (v / 1e6).toFixed(v >= 1e7 ? 1 : 2)
    mk(svg, 'text', { x: L - 4, y: T + 10, 'text-anchor': 'end', 'font-size': 10, fill: '#57606a' }, ty(y1)); mk(svg, 'text', { x: L - 4, y: T + H, 'text-anchor': 'end', 'font-size': 10, fill: '#57606a' }, ty(y0))
    if (isC) { mk(svg, 'text', { x: L + 2, y: T + 10, 'font-size': 9, fill: '#8c959f' }, ctx.refLabel(y1)); mk(svg, 'text', { x: L + 2, y: T + H - 3, 'font-size': 9, fill: '#8c959f' }, ctx.refLabel(y0)) }   // 合意座標が軸のときは参照の位置も添える
    mk(svg, 'text', { x: 10, y: T + H / 2, 'text-anchor': 'middle', 'font-size': 10, fill: '#57606a', transform: `rotate(-90 10 ${T + H / 2})` }, isC ? '合意座標 x' : `${short(chrom)}（${axisUnit(d.axis)}）`)
    mk(svg, 'text', { x: L, y: T + H + 14, 'font-size': 10, fill: '#57606a' }, '0'); mk(svg, 'text', { x: L + W, y: T + H + 14, 'text-anchor': 'end', 'font-size': 10, fill: '#57606a' }, kb(d.ctgLen))
    mk(svg, 'text', { x: L + W / 2, y: T + H + 14, 'text-anchor': 'middle', 'font-size': 10, fill: '#57606a' }, 'コンティグ上の位置')
  }
  // 差分の表示（各所から使う）
  const diffInto = (box: HTMLElement, x0: number, x1: number, label: string) => {
    box.innerHTML = `<div class="cr-muted">差分を計算中…（${esc(label)}）</div>`
    void ctx.diff(x0, x1, d.frags.map(f => f.pid), d.axis ?? { kind: 'ref', hid: d.refHid, label: d.refHap }).then(r => {
      if (r.error) { box.innerHTML = `<div class="cr-note">差分: ${esc(r.error)}</div>`; return }
      const ev = r.events || []
      box.innerHTML = (r.note ? `<div class="cr-note">${esc(r.note)}</div>` : `<div class="cr-muted">相手: ${esc(axisName(d.axis))}</div>`) + `<div><b>差分</b> ${esc(label)}: SNP ${r.nsnp}・挿入 ${r.nins}（${kb(r.insBp || 0)}）・欠失 ${r.ndel}（${kb(r.delBp || 0)}）</div>` +
        (ev.length ? `<table class="cr-tbl cr-diff"><tbody>${ev.slice(0, 40).map(e => `<tr><td>${e.kind}</td><td class="num">${Number.isFinite(e.at) ? fmt(e.at) : "?"}</td><td>${e.kind === 'SNP' ? `${e.ref}&gt;${e.alt}` : kb(e.len)}</td></tr>`).join('')}</tbody></table>${ev.length > 40 ? `<div class="cr-muted">ほか ${ev.length - 40}</div>` : ''}` : '<div class="cr-muted">違いなし</div>')
    })
  }
  // 2. 2 回通る区間の拡大
  const bps = el.querySelector('.cr-bps') as HTMLElement | null
  if (bps) for (const u of d.dups.slice(0, 6)) {
    const len = u.r1 - u.r0, pad = Math.max(len, 3000); const lo = u.r0 - pad, hi = u.r1 + pad
    const box = document.createElement('div'); box.className = 'cr-bp'
    const A = byK.get(u.a)!, B = byK.get(u.b)!
    const ex = (d.excl || []).filter(e => e.chrom === u.chrom && Math.max(e.r0, e.r1) >= u.r0 && Math.min(e.r0, e.r1) <= u.r1)   // この区間に重なる除外コンティグ（3 回目以降）
    const nl = 2 + ex.length
    box.innerHTML = `<div class="cr-muted">#${u.a} と #${u.b}${ex.length ? ` と除外 ${ex.map(e => esc(short2(e.path))).join('・')}` : ''}: ${short(u.chrom)}:${fmt(u.r0)}–${fmt(u.r1)}（${d.axis?.kind === 'cons' ? fmt(len) + ' x' : kb(len)}）<button class="cr-go" data-act="go">移動</button><button class="cr-go" data-act="diff">差分</button></div><svg viewBox="0 0 420 ${34 + 24 * nl}" width="100%"></svg><div class="cr-diffbox"></div>`
    const svg = box.querySelector('svg')!; const L = 10, W = 400; const X = (v: number) => L + (v - lo) / (hi - lo) * W
    const AX = 18 + 24 * nl
    mk(svg, 'rect', { x: X(u.r0), y: 4, width: Math.max(1, X(u.r1) - X(u.r0)), height: AX - 6, fill: DUPBG, stroke: DUP, 'stroke-dasharray': '3 2' })
    mk(svg, 'line', { x1: L, x2: L + W, y1: AX, y2: AX, stroke: '#8c959f' })
    ;([[lo, 'start'], [u.r0, 'end'], [u.r1, 'start'], [hi, 'end']] as [number, string][]).forEach(([v, an]) => mk(svg, 'text', { x: X(v) + (an === 'start' ? 2 : -2), y: AX + 12, 'text-anchor': an, 'font-size': 9, fill: '#57606a' }, fmt(v)))
    ;[A, B].forEach((s, i) => { const y = 20 + i * 24
      for (const f of s.fine) { const fl = Math.min(f.r0, f.r1), fh = Math.max(f.r0, f.r1); if (fh < lo || fl > hi) continue
        const a = Math.max(lo, Math.min(hi, f.r0)), b = Math.max(lo, Math.min(hi, f.r1)); const col = f.dir > 0 ? FWD : REV
        mk(svg, 'line', { x1: X(a), x2: X(b), y1: y, y2: y, stroke: col, 'stroke-width': 4 })
        const dd = Math.sign(b - a) * 6; if (dd) mk(svg, 'path', { d: `M${X(b)} ${y} l${-dd} -5 l0 10 z`, fill: col }) }
      mk(svg, 'text', { x: L + 2, y: y - 6, 'font-size': 10, fill: '#24292f' }, `#${s.k} ${s.dir > 0 ? '順' : '逆'}`) })
    ex.forEach((e, i) => { const y = 20 + (2 + i) * 24; const a = Math.max(lo, Math.min(hi, e.r0)), b = Math.max(lo, Math.min(hi, e.r1))
      mk(svg, 'line', { x1: X(a), x2: X(b), y1: y, y2: y, stroke: EXCL, 'stroke-width': 4 }); const dd = Math.sign(b - a) * 6; if (dd) mk(svg, 'path', { d: `M${X(b)} ${y} l${-dd} -5 l0 10 z`, fill: EXCL })
      mk(svg, 'text', { x: L + 2, y: y - 6, 'font-size': 10, fill: EXCL }, `${short2(e.path)} ${e.dir > 0 ? '順' : '逆'}（除外コンティグ）`) })
    box.addEventListener('click', e => { const act = (e.target as HTMLElement).dataset?.act; if (!act) return
      const xr = xRangeOfRef(A, u.r0, u.r1) ?? [A.x0, A.x1]
      if (act === 'go') ctx.goX(xr[0], xr[1]); else diffInto(box.querySelector('.cr-diffbox') as HTMLElement, xr[0], xr[1], `#${u.a} の ${kb(len)}`) })
    bps.appendChild(box)
  }
  // 3. 表
  const tb = el.querySelector('.cr-tbl tbody')!
  segs.forEach((s, i) => {
    if (i > 0 && segs[i - 1].frag !== s.frag) { const c = d.clips.find(c => c.after === segs[i - 1].frag); const tr = document.createElement('tr'); tr.className = 'cr-clip'; tr.innerHTML = `<td></td><td></td><td colspan="4">断片の境目（クリップ${c ? `・コンティグ ${fmt(c.c0)}–${fmt(c.c1)}` : ''}）</td>`; tb.appendChild(tr) }
    const ds = dupsOf(s.k); const span = Math.abs(s.r1 - s.r0)
    const jumps = s.fine.filter(f => Math.abs(f.r1 - f.r0) > 3 * Math.abs(f.c1 - f.c0) + 50_000).length
    const marks = (jumps ? `<span class="cr-chip" style="border-color:#8c959f;color:#57606a;background:#f6f8fa" title="1 本の通過の中で${esc(axisName(d.axis))}の位置が大きく跳ぶ（重複の写しの間を渡る所）。内訳で細かく見られる">跳び ${jumps}</span>` : '') + ds.map(u => `<span class="cr-chip" title="${short(u.chrom)}:${fmt(u.r0)}–${fmt(u.r1)} を #${u.a === s.k ? u.b : u.a} でも通る">2 回 ${kb(u.r1 - u.r0)}</span>`).join('')
    const tr = document.createElement('tr')
    tr.innerHTML = `<td>#${s.k}</td><td style="color:${s.dir > 0 ? FWD : REV};font-weight:700">${s.dir > 0 ? '→' : '←'}</td><td class="num">${s.chrom !== chrom ? esc(short(s.chrom)) + ':' : ''}${fmt(s.r0)} → ${fmt(s.r1)}</td><td class="num">${kb(span)}</td><td class="num">${fmt(s.c0)}–${fmt(s.c1)}</td><td>${marks}<button class="cr-go" data-act="go">移動</button><button class="cr-go" data-act="diff" ${span > DIFF_MAX_BP ? `disabled title="${kb(DIFF_MAX_BP)} を超える区間は、2 回通る区間か狭い区間で"` : ''}>差分</button></td>`
    tb.appendChild(tr)
    const tr2 = document.createElement('tr'); tr2.className = 'cr-sub2'; const td = document.createElement('td'); td.colSpan = 6
    td.innerHTML = `<details><summary>内訳</summary><div class="cr-fine cr-muted">読み込み中…</div></details><div class="cr-diffbox"></div>`
    const det = td.querySelector('details')!; let loaded = false
    det.addEventListener('toggle', () => { if (!det.open || loaded) return; loaded = true; const box = td.querySelector('.cr-fine') as HTMLElement
      void ctx.fine(s.k, d.path).then(r => { const runs = r.runs && r.runs.length ? r.runs : s.fine.map(f => ({ r0: f.r0, r1: f.r1, c0: f.c0, c1: f.c1, n: 0 }))
        box.classList.remove('cr-muted'); box.innerHTML = `${r.error ? `<div class="cr-note">${esc(r.error)}（通過の単位で出す）</div>` : ''}<table class="cr-tbl"><tbody>${runs.map(f => `<tr><td class="num">${fmt(f.r0)} → ${fmt(f.r1)}</td><td class="num">${kb(Math.abs(f.r1 - f.r0))}</td><td class="num">コンティグ ${fmt(f.c0)}–${fmt(f.c1)}</td></tr>`).join('')}</tbody></table>` }) })
    tr2.appendChild(td); tb.appendChild(tr2)
    tr.addEventListener('click', e => { const act = (e.target as HTMLElement).dataset?.act; if (act === 'go') ctx.goX(s.x0, s.x1); else if (act === 'diff') diffInto(td.querySelector('.cr-diffbox') as HTMLElement, s.x0, s.x1, `#${s.k}`) })
  })
}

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

/** 株単位（11-23）: 窓を通るその株のコンティグを全部。図は横＝相手の位置、縦＝コンティグを積んだもの（コンティグごとの色）。表はコンティグごと */
export function renderHapRoute(el: HTMLElement, d: any, ctx: CRCtx) {
  if (d.error) { el.innerHTML = `<div class="cr-head"><b>株の道筋</b><button class="cr-x" title="閉じる">×</button></div><div class="cr-note">${esc(d.error)}</div>`; el.querySelector('.cr-x')!.addEventListener('click', () => ctx.close()); return }
  const C: CRResp[] = d.contigs || []; const PAL = ['#1f6feb', '#d1242f', '#2da44e', '#8250df', '#bf8700', '#0a7ea4', '#cf222e', '#6e7781']
  let html = `<div class="cr-head"><b>${esc(d.hap)}</b><span class="cr-muted">窓の中のコンティグ ${C.length}${d.ncontig > C.length ? `/${d.ncontig}` : ''}</span><button class="cr-x" title="閉じる">×</button></div>` + headCtl(ctx, d.hap, d.hap)
  if (d.truncated) html += `<div class="cr-note">${esc(d.truncated)}</div>`
  html += `<div class="cr-key">${C.slice(0, 8).map((c, i) => `<span><i style="background:${PAL[i % PAL.length]}"></i>${esc(c.path.split('#').pop() || c.path)}</span>`).join('')}</div><svg class="cr-dot" viewBox="0 0 420 300" width="100%"></svg><div class="cr-tabs"></div>`
  el.innerHTML = html; el.querySelector('.cr-x')!.addEventListener('click', () => ctx.close()); wireCtl(el, ctx)
  const NS = 'http://www.w3.org/2000/svg'; const svg = el.querySelector('.cr-dot')!
  const mk = (tag: string, a: Record<string, string | number>, txt?: string) => { const e = document.createElementNS(NS, tag); for (const k in a) e.setAttribute(k, String(a[k])); if (txt != null) e.textContent = txt; svg.appendChild(e); return e }
  // 横＝相手の位置（相手の染色体／コンティグは bp の多いもの 1 つ）、縦＝コンティグを積む（窓に掛かる区間のコンティグ上の範囲を、長さに比例した帯に）
  const chromBp = new Map<string, number>(); for (const c of C) for (const s of c.segs) chromBp.set(s.chrom, (chromBp.get(s.chrom) || 0) + Math.abs(s.c1 - s.c0))
  const chrom = [...chromBp].sort((a, b) => b[1] - a[1])[0]?.[0] ?? ''
  const rs = C.flatMap(c => c.segs.filter(s => s.chrom === chrom).flatMap(s => [s.r0, s.r1])); const r0 = Math.min(...rs), r1 = Math.max(...rs)
  const L = 54, T = 8, W = 356, H = 250; const X = (v: number) => L + (v - r0) / Math.max(1, r1 - r0) * W
  const spans = C.map(c => { const cs = c.segs.flatMap(s => [s.c0, s.c1]); return [Math.min(...cs), Math.max(...cs)] }); const tot = spans.reduce((a, [p, q]) => a + Math.max(1, q - p), 0) || 1
  let yy = T; const band = spans.map(([p, q]) => { const h = Math.max(6, H * Math.max(1, q - p) / tot); const b = { y: yy, h, p, q }; yy += h; return b })
  mk('rect', { x: L, y: T, width: W, height: Math.max(H, yy - T), fill: 'none', stroke: '#d0d7de' })
  C.forEach((c, i) => { const b = band[i]; const col = PAL[i % PAL.length]; const Y = (v: number) => b.y + b.h - (v - b.p) / Math.max(1, b.q - b.p) * b.h
    if (i) mk('line', { x1: L, x2: L + W, y1: b.y, y2: b.y, stroke: '#eaeef2' })
    for (const s of c.segs) { if (s.chrom !== chrom) continue; for (const f of s.fine) mk('line', { x1: X(f.r0), x2: X(f.r1), y1: Y(f.c0), y2: Y(f.c1), stroke: col, 'stroke-width': 2.5, 'stroke-linecap': 'round', 'stroke-dasharray': f.dir > 0 ? '' : '5 3' }) } })
  const isC = d.axis?.kind === 'cons'; const tx = (v: number) => isC ? (v / 1e6).toFixed(2) + 'M' : (v / 1e6).toFixed(2)
  mk('text', { x: L, y: T + Math.max(H, yy - T) + 14, 'font-size': 10, fill: '#57606a' }, tx(r0)); mk('text', { x: L + W, y: T + Math.max(H, yy - T) + 14, 'text-anchor': 'end', 'font-size': 10, fill: '#57606a' }, tx(r1))
  mk('text', { x: L + W / 2, y: T + Math.max(H, yy - T) + 14, 'text-anchor': 'middle', 'font-size': 10, fill: '#57606a' }, isC ? '合意座標 x' : `${axisName(d.axis)} ${d.axis?.kind === 'hap' ? chrom : chrom.replace(/^.*\./, '')}（Mb）`)
  mk('text', { x: 10, y: T + H / 2, 'text-anchor': 'middle', 'font-size': 10, fill: '#57606a', transform: `rotate(-90 10 ${T + H / 2})` }, 'コンティグ（積み重ね）')
  ;(svg as SVGElement).setAttribute('viewBox', `0 0 420 ${Math.max(H, yy - T) + 30}`)
  // 表: コンティグごと（区間・2 回・移動・差分）。内訳は 1 本のときと同じ
  const tabs = el.querySelector('.cr-tabs')!
  C.forEach((c, i) => { const box = document.createElement('div'); box.className = 'cr-ctgbox'; box.innerHTML = `<div class="cr-sub" style="color:${PAL[i % PAL.length]}">${esc(c.path)}<span class="cr-muted">（${kb(c.ctgLen)}、${c.dups.length ? `2 回 ${c.dups.length} か所` : '2 回なし'}）</span></div><div class="cr-one"></div>`; tabs.appendChild(box)
    const one = box.querySelector('.cr-one') as HTMLElement
    renderContigRoute(one, c, { ...ctx, close: () => ctx.close() })
    one.querySelector('.cr-head')?.remove(); one.querySelector('.cr-ctl')?.remove(); one.querySelector('.cr-dot')?.remove(); one.querySelector('.cr-key')?.remove() })
}

// ---- 2 本の直接の対応（11-23）: /api/trav/pair。横＝対象（コンティグ、または株の窓の中のコンティグを並べたもの）、縦＝相手。共有するノードで連ねた対角線 ----
export interface PSeg { pid: number; name: string; short: string; hap: string; c0: number; c1: number; off: number; len: number; whole: boolean; trimmed?: boolean; excl?: boolean; flip?: boolean }
export interface PRun { k: number; ts: number; ps: number; s: number; x0: number; x1: number; y0: number; y1: number; tc0: number; tc1: number; pc0: number; pc1: number; mbp: number; xa: number | null; xb: number | null; flags: string[]; primary: boolean; parent: number | null; copies: number[] }
export interface PGap { ts: number; x0: number; x1: number; tc0: number; tc1: number; xa: number | null; xb: number | null }
export interface PResp { error?: string; target: { kind: string; label: string; hid: number }; partner: { kind: string; label: string; hid: number }; whole: boolean; refWin?: { name: string; c0: number; c1: number } | null; xsegs: PSeg[]; ysegs: PSeg[]; X: number; Y: number; runs: PRun[]; gaps: PGap[]
  stats: { ntokT: number; ntokP: number; nmatch: number; dropped: number; droppedBp: number; repBp: number; matchedX: number; gapParam: number; minrun: number; maxocc: number }; notes: string[]; truncated: string | null; ms: number }
export interface PCtx extends CRCtx { win: boolean; gap: number; unitHap: string | null; setWin(w: boolean): void; setGap(g: number): void }

function pairCtl(ctx: PCtx, d: PResp | null, ownHap: string): string {
  const opt = (v: string, t: string, on: boolean) => `<option value="${esc(v)}"${on ? ' selected' : ''}>${esc(t)}</option>`
  const ax = ctx.axis || 'ref'
  // 11-23: 左に X axis（クリックした側＝対象）、右に Y axis（相手）。ほかの設定はその後
  const ctgs = d && d.partner.kind !== 'path' ? [...new Set(d.ysegs.map(s => s.name))] : []
  const cur = ax.startsWith('path:') ? [ax.slice(5)] : []
  let h = `<div class="cr-ctl"><label title="横軸に並べるもの（クリックした側）">X axis <select class="cr-unit">${opt('', 'This contig', !ctx.unitHap)}${[ownHap, ...ctx.haps.filter(x => x !== ownHap)].filter(Boolean).map(x => opt(x, 'Haplotype ' + x + ' (window)', ctx.unitHap === x)).join('')}</select></label>`
  h += `<label title="縦軸に並べる相手">Y axis <select class="cr-axis">${opt('ref', 'Reference', ax === 'ref')}${opt('cons', 'Consensus (approx.)', ax === 'cons')}` +
    `<optgroup label="Haplotypes">${ctx.haps.map(x => opt('hap:' + x, x, ax === 'hap:' + x)).join('')}</optgroup>` +
    (ctgs.length || cur.length ? `<optgroup label="Contigs">${[...new Set([...cur, ...ctgs])].map(c => opt('path:' + c, c, ax === 'path:' + c)).join('')}</optgroup>` : '') + `</select></label></div><div class="cr-ctl">`
  const winOn = ctx.win || !!(d && !d.whole)   // 長いコンティグは窓の中に切り替わる
  if (!ctx.unitHap) h += `<label title="コンティグ全体か、参照の窓のノードを通る部分だけか">Range <select class="cr-win">${opt('0', 'Whole contig', !winOn)}${opt('1', 'In window', winOn)}</select></label>`
  h += `<label title="この長さまでの挿入・欠失は 1 つの区間の中に含める（超えると区間を分ける）">Merge gaps ≤ <select class="cr-gap">${([[500, '500 bp'], [2000, '2 kb'], [10000, '10 kb'], [100000, '100 kb']] as [number, string][]).map(([g, t]) => opt(String(g), t, ctx.gap === g)).join('')}</select></label></div>`
  return h
}
function wirePairCtl(el: HTMLElement, ctx: PCtx) {
  el.querySelector('.cr-axis')?.addEventListener('change', e => ctx.setAxis((e.target as HTMLSelectElement).value))
  el.querySelector('.cr-unit')?.addEventListener('change', e => { const v = (e.target as HTMLSelectElement).value; ctx.setUnit(v || null) })
  el.querySelector('.cr-win')?.addEventListener('change', e => ctx.setWin((e.target as HTMLSelectElement).value === '1'))
  el.querySelector('.cr-gap')?.addEventListener('change', e => ctx.setGap(Number((e.target as HTMLSelectElement).value)))
}

export function renderPair(el: HTMLElement, d: PResp, ctx: PCtx, title: string, ownHap: string) {
  const head = `<div class="cr-head"><b>${esc(title)}</b>${d.error ? '' : `<span class="cr-muted">${kb(d.X)}</span>`}<button class="cr-x" title="閉じる">×</button></div>`
  if (d.error) { el.innerHTML = head + pairCtl(ctx, null, ownHap) + `<div class="cr-note">${esc(d.error)}</div>`; el.querySelector('.cr-x')!.addEventListener('click', () => ctx.close()); wirePairCtl(el, ctx); return }
  const runs = d.runs, xs = d.xsegs, ys = d.ysegs
  const prims = runs.filter(r => r.primary), cps = runs.filter(r => !r.primary); const byK = new Map(runs.map(r => [r.k, r]))
  const nInv = prims.filter(r => r.flags.includes('逆位')).length, nRevAll = prims.filter(r => r.flags.includes('向き逆')).length
  const gapBp = d.gaps.reduce((a, g) => a + g.x1 - g.x0, 0)
  const multiX = xs.length > 1 && new Set(xs.map(s => s.name)).size > 1, multiY = new Set(ys.map(s => s.name)).size > 1
  // 短い名前: 同じ軸のコンティグ名に共通の頭を …で省く（JAHEPD010000033.1・JAHEPD010000283.1 → …033.1・…283.1）
  const abbr = (segs: PSeg[]) => { const u = [...new Set(segs.map(s => s.short))]; if (u.length < 2) return; let k = 0; while (u.every(n => n.length > k + 3 && n[k] === u[0][k])) k++; if (k >= 4) for (const s of segs) s.short = '…' + s.short.slice(k) }
  abbr(xs); abbr(ys)
  let html = head + pairCtl(ctx, d, ownHap)
  html += `<div class="cr-note">相手 <b>${esc(d.partner.label)}</b>。共有するノードで直接つないだ対応（bp の精度）。対応 ${(100 * d.stats.matchedX / Math.max(1, d.X)).toFixed(1)}%・主な区間 ${prims.length}・逆位 ${nInv}${nRevAll ? `・向き逆（コンティグ全体） ${nRevAll}` : ''}・重複の写し ${cps.length}（${kb(cps.reduce((a, r) => a + r.mbp, 0))}）・対応なし ${d.gaps.length}（${kb(gapBp)}）</div>`
  for (const n of d.notes) html += `<div class="cr-note">${esc(n)}</div>`
  if (d.truncated) html += `<div class="cr-note" style="color:#9a6700">${esc(d.truncated)}</div>`
  html += `<div class="cr-key"><span title="両軸とも、コンティグの向きを合意座標の向きに揃えてある（逆なら逆相補で表示）"><i style="background:${FWD}"></i>同じ向き</span><span title="揃えた後で向きが逆の区間。同じコンティグに同じ向きの区間もあれば「逆位」、全部逆なら「向き逆（コンティグ全体）」"><i style="background:${REV}"></i>逆向き</span><span><i style="background:#d0d7de"></i>コンティグの端</span><span title="同じコンティグが 2 つの範囲に分かれる所（クリップされた断片など）"><i style="border-top:2px dashed ${JUMP};height:0"></i>同じコンティグの跳び</span><span title="主な対応（横の順につながる鎖）と横か縦で重なる別の対応。分節重複の写しなど。逆位の印は付けない"><i style="background:${FWD};opacity:.4"></i>重複の写し（薄い）</span><span><i style="background:#8c959f;height:6px"></i>対応なし</span></div><label class="cr-muted" title="重複の写しを図に描く"><input type="checkbox" class="cr-showcp" checked> Show copies</label>`
  { const fl = [...new Set([...xs, ...ys].filter(s => s.flip).map(s => s.short))]; if (fl.length) html += `<div class="cr-muted">逆相補で表示（合意座標と向きを揃えた）: ${fl.map(esc).join('・')}</div>` }
  if (d.refWin) html += `<div class="cr-muted">参照の窓 ${esc(String(d.refWin.name).replace(/^.*#/, ''))}:${fmt(d.refWin.c0)}–${fmt(d.refWin.c1)}（この区間のノードを通る部分を並べる）</div>`
  html += `<svg class="cr-dot" viewBox="0 0 420 380" width="100%"></svg>`
  html += `<div class="cr-sub">区間（横の順）</div><table class="cr-tbl"><thead><tr><th>#</th><th></th><th>対象</th><th>相手${multiY ? '' : ` ${esc(ys[0]?.short ?? '')}`}</th><th>長さ</th><th></th></tr></thead><tbody></tbody></table>`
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
  // 名前（入るときだけ。範囲はホバーで）。1 本だけなら範囲も
  const lab = (s: PSeg, one: boolean) => s.short + (s.flip ? '（逆相補）' : '') + (one && !s.whole ? ` ${((s.flip ? s.c1 : s.c0) / 1e6).toFixed(2)}–${((s.flip ? s.c0 : s.c1) / 1e6).toFixed(2)} Mb` : '')
  const tipOf = (s: PSeg) => `${s.name} ${s.flip ? `${fmt(s.c1)}→${fmt(s.c0)}（逆相補で表示: コンティグ全体の向きが合意座標と逆）` : `${fmt(s.c0)}–${fmt(s.c1)}`}${s.excl ? '（冗長なコンティグ）' : ''}`
  // 境目: 別のコンティグなら灰の実線（コンティグの端）。同じコンティグが 2 つの範囲に分かれる（クリップされた断片・窓の外へ出て戻る）なら橙の破線と「跳び」の札
  const jumpTip = (a: PSeg, b: PSeg) => { const e = a.flip ? a.c0 : a.c1, st = b.flip ? b.c1 : b.c0; return `同じコンティグ ${a.name} の跳び: ${fmt(e)} → ${fmt(st)}（${kb(Math.abs(st - e))}）` }
  const bound = (segs: PSeg[], i: number, horiz: boolean) => { const a = segs[i - 1], b = segs[i]; const same = a.name === b.name
    const at = horiz ? Y(b.off) : X(b.off); const ln = mk('line', horiz ? { x1: L, x2: L + W, y1: at, y2: at } : { x1: at, x2: at, y1: T, y2: T + H }, undefined)
    ln.setAttribute('stroke', same ? JUMP : '#d0d7de'); if (same) { ln.setAttribute('stroke-dasharray', '4 3'); mk('title', {}, jumpTip(a, b), ln)
      mk('title', {}, jumpTip(a, b), mk('text', horiz ? { x: L + W - 2, y: at - 2, 'text-anchor': 'end', 'font-size': 9, fill: JUMP } : { x: at + 2, y: T + 9, 'font-size': 9, fill: JUMP }, '跳び')) } }
  xs.forEach((s, i) => { if (i) bound(xs, i, false)
    const w = X(s.off + s.len) - X(s.off); const txt = lab(s, xs.length === 1); if (w >= txt.length * 5.2) mk('title', {}, tipOf(s), mk('text', { x: X(s.off) + 2, y: T + H + 12, 'font-size': 9, fill: '#57606a' }, txt)) })
  ys.forEach((s, i) => { if (i) bound(ys, i, true)
    const h = Y(s.off) - Y(s.off + s.len); const txt = lab(s, ys.length === 1); const cy = Y(s.off + s.len / 2)
    if (h >= txt.length * 5.2) mk('title', {}, tipOf(s), mk('text', { x: L - 4, y: cy, 'font-size': 9, fill: '#57606a', 'text-anchor': 'middle', transform: `rotate(-90 ${L - 4} ${cy})` }, txt)) })
  for (const g of d.gaps) mk('rect', { x: X(g.x0), y: T + H - 4, width: Math.max(1, X(g.x1) - X(g.x0)), height: 4, fill: '#8c959f' })
  const lines = new Map<number, Element>()
  // 写しを先に（薄く細く）、主な区間を上に描く
  for (const r of [...cps, ...prims]) { const ln = mk('line', { x1: X(r.x0), x2: X(r.x1), y1: Y(r.y0), y2: Y(r.y1), stroke: r.s > 0 ? FWD : REV, 'stroke-width': r.primary ? 2 : 1.2, 'stroke-linecap': 'round', ...(r.primary ? {} : { 'stroke-opacity': 0.4, class: 'cr-cpl' }) })
    mk('title', {}, `#${r.k} ${r.primary ? '' : '重複の写し・'}${r.s > 0 ? '同じ向き' : r.flags.includes('向き逆') ? '逆向き（コンティグ全体・逆位かは決まらない）' : '逆向き'}  対象 ${fmt(r.tc0)}–${fmt(r.tc1)}  相手 ${ys[r.ps].short}:${fmt(r.pc0)}→${fmt(r.pc1)}${r.flags.length ? '  ' + r.flags.join('・') : ''}${r.parent ? `（#${r.parent} の写し）` : ''}`, ln); lines.set(r.k, ln) }
  el.querySelector('.cr-showcp')?.addEventListener('change', e => { const on = (e.target as HTMLInputElement).checked; svg.querySelectorAll('.cr-cpl').forEach(x => (x as SVGElement).style.display = on ? '' : 'none') })
  mk('text', { x: L + W / 2, y: T + H + 26, 'text-anchor': 'middle', 'font-size': 10, fill: '#24292f' }, `${d.target.label}（${kb(d.X)}）`)
  mk('text', { x: 14, y: T + H / 2, 'text-anchor': 'middle', 'font-size': 10, fill: '#24292f', transform: `rotate(-90 14 ${T + H / 2})` }, `${d.partner.label}（${kb(d.Y)}）`)
  // 表: 区間と対応なしを横の順に
  const tb = el.querySelector('.cr-tbl tbody')!
  const items: ({ r: PRun } | { g: PGap })[] = [...prims.map(r => ({ r })), ...cps.filter(r => !r.parent || !byK.has(r.parent)).map(r => ({ r })), ...d.gaps.map(g => ({ g }))].sort((a, b) => ('r' in a ? a.r.x0 : a.g.x0) - ('r' in b ? b.r.x0 : b.g.x0))
  const tName = (ts: number) => multiX ? esc(xs[ts].short) + ':' : ''
  const chip = (f: string) => { const tip: Record<string, string> = { '逆位': '向きを揃えた後で逆向き。同じコンティグに同じ向きの区間もある（切れ目が見えている）', '向き逆': 'このコンティグの対応はすべて逆向き（コンティグ全体）。切れ目が見えないので、逆位かどうかはここからは決まらない', '入れ子の逆位': '主な区間の中の同じ所にある、向きの逆な短い区間', '重複の写し（順）': '主な対応と横か縦で重なる別の対応（分節重複の写しなど）。同じ向き', '重複の写し（逆）': '主な対応と横か縦で重なる別の対応（分節重複の写しなど）。逆向き。逆位ではない' }
    const col = f.startsWith('重複の写し') ? '#8c959f' : f.includes('逆位') ? REV : f === '向き逆' ? '#57606a' : DUP; return `<span class="cr-chip" style="border-color:${col};color:${col};background:transparent" title="${esc(tip[f] || f)}">${esc(f === '向き逆' ? '向き逆（コンティグ全体）' : f)}</span>` }
  const MAXROW = 600; let nrow = 0
  for (const it of items) {
    if (nrow++ >= MAXROW) { const tr = document.createElement('tr'); tr.innerHTML = `<td colspan="6" class="cr-muted">ほか ${items.length - MAXROW} 行（まとめる差を大きくすると減る）</td>`; tb.appendChild(tr); break }
    const tr = document.createElement('tr')
    if ('g' in it) { const g = it.g
      tr.innerHTML = `<td></td><td></td><td class="num">${tName(g.ts)}${fmt(g.tc0)}–${fmt(g.tc1)}</td><td class="cr-muted">対応なし</td><td class="num">${kb(g.x1 - g.x0)}</td><td>${g.xa != null ? '<button class="cr-go" data-act="go" title="Linear でこの範囲へ">移動</button>' : ''}</td>`
      tr.addEventListener('click', e => { if ((e.target as HTMLElement).dataset?.act === 'go' && g.xa != null && g.xb != null) ctx.goX(g.xa, g.xb) })
      tb.appendChild(tr); continue }
    addRun(it.r, tr, false)
  }
  function addRun(r: PRun, tr: HTMLTableRowElement, sub: boolean) {
    const len = r.x1 - r.x0
    const canDiff = r.xa != null && r.xb != null && len <= DIFF_MAX_BP && d.partner.kind !== 'cons'
    const cpBtn = r.copies.length ? `<button class="cr-go" data-act="cp" title="この区間と重なる重複の写しを下に開く">写し ${r.copies.length} ▸</button>` : ''
    if (sub) { tr.style.display = 'none'; tr.style.opacity = '0.75' }
    tr.innerHTML = `<td>${sub ? '└' : ''}#${r.k}</td><td style="color:${r.s > 0 ? FWD : REV};font-weight:700;${r.primary ? '' : 'opacity:.5'}" title="${r.s > 0 ? '同じ向き' : '逆向き'}">${r.s > 0 ? '→' : '←'}</td><td class="num">${tName(r.ts)}${fmt(r.tc0)}–${fmt(r.tc1)}</td><td class="num">${multiY ? esc(ys[r.ps].short) + ':' : ''}${fmt(r.pc0)}→${fmt(r.pc1)}</td><td class="num">${kb(len)}</td>` +
      `<td>${r.flags.map(chip).join('')}${cpBtn}${r.xa != null ? '<button class="cr-go" data-act="go" title="Linear でこの範囲へ">移動</button>' : ''}<button class="cr-go" data-act="diff" ${canDiff ? '' : `disabled title="${kb(DIFF_MAX_BP)} 以下の区間だけ"`}>差分</button></td>`
    tb.appendChild(tr)
    const tr2 = document.createElement('tr'); tr2.className = 'cr-sub2'; const td = document.createElement('td'); td.colSpan = 6; td.innerHTML = '<div class="cr-diffbox"></div>'; tr2.appendChild(td); tb.appendChild(tr2)
    const subRows: HTMLTableRowElement[] = []
    if (!sub) for (const c of r.copies) { const cr = byK.get(c); if (!cr) continue; const t2 = document.createElement('tr'); addRun(cr, t2, true); subRows.push(t2) }
    tr.addEventListener('mouseenter', () => lines.get(r.k)?.setAttribute('stroke-width', '5')); tr.addEventListener('mouseleave', () => lines.get(r.k)?.setAttribute('stroke-width', r.primary ? '2' : '1.2'))
    tr.addEventListener('click', e => { const tg = e.target as HTMLElement; const act = tg.dataset?.act; if (act === 'go' && r.xa != null && r.xb != null) ctx.goX(r.xa, r.xb)
      else if (act === 'diff' && r.xa != null && r.xb != null) diffPair(td.querySelector('.cr-diffbox') as HTMLElement, ctx, d, r)
      else if (act === 'cp') { const open = subRows[0]?.style.display === 'none'; for (const x of subRows) x.style.display = open ? '' : 'none'; tg.textContent = `写し ${r.copies.length} ${open ? '▾' : '▸'}` } })
  }
}
function diffPair(box: HTMLElement, ctx: PCtx, d: PResp, r: PRun) {
  box.innerHTML = `<div class="cr-muted">差分を計算中…</div>`
  const axis = { kind: d.partner.kind === 'ref' ? 'ref' : 'hap', hid: d.partner.hid, label: d.partner.label } as CRAxis
  void ctx.diff(r.xa!, r.xb!, [d.xsegs[r.ts].pid], axis).then(o => {
    if (o.error) { box.innerHTML = `<div class="cr-note">差分: ${esc(o.error)}</div>`; return }
    const ev = o.events || []
    box.innerHTML = `<div><b>差分</b> #${r.k}: SNP ${o.nsnp}・挿入 ${o.nins}（${kb(o.insBp || 0)}）・欠失 ${o.ndel}（${kb(o.delBp || 0)}）</div>` +
      (ev.length ? `<table class="cr-tbl cr-diff"><tbody>${ev.slice(0, 40).map(e => `<tr><td>${e.kind}</td><td class="num">${Number.isFinite(e.at) ? fmt(e.at) : '?'}</td><td>${e.kind === 'SNP' ? `${e.ref}&gt;${e.alt}` : kb(e.len)}</td></tr>`).join('')}</tbody></table>${ev.length > 40 ? `<div class="cr-muted">ほか ${ev.length - 40}</div>` : ''}` : '<div class="cr-muted">違いなし</div>')
  })
}
