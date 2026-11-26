// 浮いた箱（ホバーの吹き出し・浮いた窓）を画面の中に収める共通の置き方（11-25）。
//   既定はカーソルの右下。右か下に収まらなければ、その向きだけカーソルの左・上へ返す。それでも収まらなければ端に寄せる。
//   画面より高い箱は max-height を画面の高さに抑えて中をスクロールさせる。
//   「見える下端」はブラウザの表示域と、画面の使える領域（Windows のタスクバーを除く）の小さい方（Linear のメニューの fitPop と同じ）。
const MARGIN = 4

/** 画面で実際に見えている下端（clientY）。タスクバーの裏に回り込む分を除く */
export function visibleBottom(): number {
  const sc = window.screen as any
  const chrome = Math.max(0, window.outerHeight - window.innerHeight)
  const availBottom = sc && sc.availHeight ? (sc.availTop ?? 0) + sc.availHeight - window.screenY - chrome : window.innerHeight
  // タスクバーの分（ふつう 30〜80 px）だけを引く。差が大きいとき（画面なしのブラウザの既定の 800×600 の画面、別の画面にまたがる窓）は使わない
  const cut = window.innerHeight - availBottom
  return cut > 0 && cut < 120 ? availBottom : window.innerHeight
}

/** el（position:fixed、表示済み・中身を入れた後）を (clientX, clientY) の近くに、画面の中に収めて置く */
export function placeNear(el: HTMLElement, clientX: number, clientY: number, gap = 12): void {
  const vw = window.innerWidth, vb = visibleBottom()
  el.style.maxHeight = Math.max(60, vb - 2 * MARGIN) + 'px'
  if (!el.style.overflowY) el.style.overflowY = 'auto'
  el.style.left = '0px'; el.style.top = '0px'   // 幅の測り直し（前の位置で右端に押されて折り返した幅を引きずらない）
  const r = el.getBoundingClientRect()
  let x = clientX + gap
  if (x + r.width > vw - MARGIN) x = clientX - gap - r.width
  x = Math.max(MARGIN, Math.min(vw - MARGIN - r.width, x))
  let y = clientY + gap
  if (y + r.height > vb - MARGIN) y = clientY - gap - r.height
  y = Math.max(MARGIN, Math.min(vb - MARGIN - r.height, y))
  el.style.left = Math.round(x) + 'px'; el.style.top = Math.round(y) + 'px'
}

/** 中身を入れる前に呼べる版: 同期の処理（中身の差し替え）が終わった後で置く。同じ el に何度呼んでも最後の位置で 1 回だけ */
const pending = new WeakMap<HTMLElement, { x: number; y: number }>()
export function placeNearSoon(el: HTMLElement, clientX: number, clientY: number, gap = 12): void {
  const had = pending.has(el); pending.set(el, { x: clientX, y: clientY })
  if (had) return
  queueMicrotask(() => { const p = pending.get(el); pending.delete(el); if (p && el.style.display !== 'none') placeNear(el, p.x, p.y, gap) })
}

/** 開くメニュー（上端は決まっている）の下端を見える所に収める。収まらなければ中をスクロール */
export function fitDown(el: HTMLElement, minH = 160): void {
  const top = el.getBoundingClientRect().top
  el.style.maxHeight = Math.max(minH, visibleBottom() - top - 12) + 'px'; el.style.overflowY = 'auto'
}
