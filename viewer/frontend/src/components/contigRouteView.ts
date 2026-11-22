// コンティグの道筋（11-22）: Linear の片のクリックで横のパネルに出す。/api/trav/contig の要約から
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
const FWD = '#1f6feb', REV = '#d1242f', DUP = '#bf8700', DUPBG = 'rgba(191,135,0,.18)', CLIP = '#8c959f', EXCL = '#8250df'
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
