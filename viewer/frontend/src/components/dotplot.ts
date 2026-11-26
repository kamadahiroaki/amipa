// ドットプロットの描き方（11-26、段階 4）。比較の結果の窓と、コンティグの道筋のパネル（contigRouteView.ts の renderPair）が使う。
//   横＝A（または対象）、縦＝B（または相手）。同じ向きは青、逆向きは赤。下から上へ（縦の 0 が下）
export const DOT_FWD = '#1f6feb', DOT_REV = '#d1242f'
export interface DotSeg { x0: number; x1: number; y0: number; y1: number; s: number; title?: string; width?: number; opacity?: number; cls?: string; color?: string }
export interface DotFrame { X: number; Y: number; L: number; T: number; W: number; H: number }
const NS = 'http://www.w3.org/2000/svg'
export function svgEl(svg: Element, tag: string, a: Record<string, string | number>, txt?: string, parent: Element = svg): Element {
  const e = document.createElementNS(NS, tag); for (const k in a) e.setAttribute(k, String(a[k])); if (txt != null) e.textContent = txt; parent.appendChild(e); return e
}
export const dotX = (f: DotFrame, v: number) => f.L + v / Math.max(1, f.X) * f.W
export const dotY = (f: DotFrame, v: number) => f.T + f.H - v / Math.max(1, f.Y) * f.H
/** 対角線 1 本（x0→x1 が y0→y1 に対応。逆向きは y0>y1 で渡す） */
export function dotSeg(svg: Element, f: DotFrame, r: DotSeg): Element {
  const ln = svgEl(svg, 'line', { x1: dotX(f, r.x0), x2: dotX(f, r.x1), y1: dotY(f, r.y0), y2: dotY(f, r.y1), stroke: r.color ?? (r.s > 0 ? DOT_FWD : DOT_REV), 'stroke-width': r.width ?? 2, 'stroke-linecap': 'round',
    ...(r.opacity != null ? { 'stroke-opacity': r.opacity } : {}), ...(r.cls ? { class: r.cls } : {}) })
  if (r.title) svgEl(svg, 'title', {}, r.title, ln)
  return ln
}
/** 枠と軸の名前と対角線をまとめて描く（比較の結果の窓）。shade＝下に敷く帯（共有するノードの区間などの注記） */
export function drawDotplot(svg: SVGSVGElement, o: { X: number; Y: number; segs: DotSeg[]; xlab: string; ylab: string; shade?: DotSeg[]; ticks?: boolean }): DotFrame {
  while (svg.firstChild) svg.removeChild(svg.firstChild)
  const f: DotFrame = { X: o.X, Y: o.Y, L: 58, T: 8, W: 350, H: 300 }
  svg.setAttribute('viewBox', '0 0 420 350')
  svgEl(svg, 'rect', { x: f.L, y: f.T, width: f.W, height: f.H, fill: 'none', stroke: '#d0d7de' })
  const kb = (n: number) => n >= 1e6 ? (n / 1e6).toFixed(2) + ' Mb' : n >= 1e3 ? (n / 1e3).toFixed(1) + ' kb' : Math.round(n) + ' bp'
  if (o.ticks !== false) for (const t of [0, 0.5, 1]) {
    svgEl(svg, 'text', { x: dotX(f, t * o.X), y: f.T + f.H + 12, 'font-size': 9, fill: '#57606a', 'text-anchor': t === 0 ? 'start' : t === 1 ? 'end' : 'middle' }, kb(t * o.X))
    svgEl(svg, 'text', { x: f.L - 4, y: dotY(f, t * o.Y) + 3, 'font-size': 9, fill: '#57606a', 'text-anchor': 'end' }, kb(t * o.Y))
  }
  for (const r of o.shade || []) dotSeg(svg, f, { ...r, width: r.width ?? 7, color: r.color ?? '#f0a500', opacity: r.opacity ?? 0.35 })
  for (const r of o.segs) dotSeg(svg, f, r)
  svgEl(svg, 'text', { x: f.L + f.W / 2, y: f.T + f.H + 26, 'text-anchor': 'middle', 'font-size': 10, fill: '#24292f' }, o.xlab)
  svgEl(svg, 'text', { x: 12, y: f.T + f.H / 2, 'text-anchor': 'middle', 'font-size': 10, fill: '#24292f', transform: `rotate(-90 12 ${f.T + f.H / 2})` }, o.ylab)
  return f
}
