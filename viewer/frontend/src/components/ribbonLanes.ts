// リボンのずらし（11-22）: 複数のリボンが同じノードを通る所だけ、ノードの法線の向きへ画面 px で一定の間隔で横に並べる。
//   ・どのリボンも同じ規則（サンプル・ハプロタイプのリボンも、コンティグの道筋も）。共有しない所はずらさない（ノードの上を通る）
//   ・並び順はリボンの順番（選んだ順）で固定。共有する本数が変わる所の跳びは、リボンの中の隣のノードと平均してならす
//   ・コンティグの道筋は同じノードを 2 回以上通ることがあるので、本数でなく「通る回数」で枠を数える（1 本が k 回なら k 枠続けて取る）
//   ・法線は「向きの場」から取る: 画面を約 24 px のマスに切り、全リボンの辺（道筋はステップの間）の向きを、向きの正負を問わない形（角度を 2 倍した
//     ベクトル）でマスごとに平均する。マスの向きの正負は隣のマスとそろえて伝える（縦に走る所で x の正負で決めると、マスごとに側が入れ替わって重なった）。
//     全リボンで同じ場を使うので、どのリボンもノードの同じ側を「+」とみなす（逆向きに通るリボンも同じ側に並ぶ）。
//     小さなノードの軸や 1 本の辺の向きはばらつく（全ゲノムで 0.2 px のノードが四方へつながる）ので使わない
import type { RibbonData } from './GraphCanvas'

export const RIB_GAP_PX = 5   // 隣のリボンとの間隔（画面 px）

export interface RibSlot { start: number; total: number }
export interface RibLayout {
  /** ri 番目のリボンがノード name で取る枠。共有していない（そのノードを通る回数の合計が 1）なら null */
  slotOf(ri: number, name: string): RibSlot | null
  /** ri 番目のリボン（道筋で描かないもの）のノード id → ずらし（枠の単位。world 単位にするには × RIB_GAP_PX / zoom） */
  nodeOff: (Map<number, [number, number]> | null)[]
  /** world の点 (x, y) での法線（単位ベクトル）。道筋のずらしにも使う */
  normalAt(x: number, y: number): [number, number]
}
const CELL_PX = 24
/** 向きの場: segs＝[x1, y1, x2, y2, …]（world）。S＝マスの大きさ（world） */
function orientField(segs: number[], S: number): (x: number, y: number) => [number, number] {
  // 11-30: マスの鍵を 2 段の Map にした。以前は ix*73856093 ^ iy*19349663 を 32 ビットに切り詰めた鍵で、深く拡大して ix・iy が大きいと衝突が頻発し、
  //   衝突のたびに全マスを総なめしていた（O(n²)。HPRC v2 で ACTN3 に haps= 付きで開くとページが止まった）
  const cells = new Map<number, Map<number, number>>(); const acc: number[] = []   // マス (ix, iy) → 番号。acc＝[c, s, w, ix, iy] × マス
  const cellOf = (ix: number, iy: number, make: boolean): number => {
    let row = cells.get(ix); const i = row?.get(iy); if (i != null) return i
    if (!make) return -1
    if (!row) { row = new Map(); cells.set(ix, row) }
    const n = acc.length / 5; acc.push(0, 0, 0, ix, iy); row.set(iy, n); return n
  }
  // 11-30: 標本の数に上限。粗い層のリボン（長い辺）を深い拡大のマスで刻むと、1 本で数百万マスになった。
  //   全体の予算を超えるときは、辺ごとの標本を長さに比例して間引く（画面の外の長い辺が大半なので、見えている所の向きはほぼ変わらない）
  const BUDGET = 400_000; let want = 0
  for (let q = 0; q + 3 < segs.length; q += 4) want += Math.max(1, Math.ceil(Math.hypot(segs[q + 2] - segs[q], segs[q + 3] - segs[q + 1]) / S))
  const thin = want > BUDGET ? BUDGET / want : 1
  for (let q = 0; q + 3 < segs.length; q += 4) {
    const x1 = segs[q], y1 = segs[q + 1], x2 = segs[q + 2], y2 = segs[q + 3]; const dx = x2 - x1, dy = y2 - y1; const L = Math.hypot(dx, dy); if (L < 1e-15) continue
    const c = (dx * dx - dy * dy) / L, sn = 2 * dx * dy / L   // 角度を 2 倍した向き × 長さ
    const m = Math.max(1, Math.ceil(Math.ceil(L / S) * thin)); for (let t = 0; t < m; t++) {   // 長い辺はマスごとに標本（予算を超えたら間引く）
      const f = (t + 0.5) / m; const i = cellOf(Math.floor((x1 + dx * f) / S), Math.floor((y1 + dy * f) / S), true); acc[5 * i] += c / m; acc[5 * i + 1] += sn / m; acc[5 * i + 2] += L / m }
  }
  const n = acc.length / 5; const dir = new Float64Array(2 * n); const done = new Uint8Array(n)
  for (let i = 0; i < n; i++) { const th = Math.atan2(acc[5 * i + 1], acc[5 * i]) / 2; dir[2 * i] = Math.cos(th); dir[2 * i + 1] = Math.sin(th) }
  // 正負を隣のマスとそろえる（幅優先。始まりのマスは x が正の向き）
  for (let s0 = 0; s0 < n; s0++) {
    if (done[s0]) continue; done[s0] = 1; if (dir[2 * s0] < 0) { dir[2 * s0] = -dir[2 * s0]; dir[2 * s0 + 1] = -dir[2 * s0 + 1] }
    const qu = [s0]
    for (let h = 0; h < qu.length; h++) { const i = qu[h]; const ix = acc[5 * i + 3], iy = acc[5 * i + 4]
      for (let ddx = -1; ddx <= 1; ddx++) for (let ddy = -1; ddy <= 1; ddy++) { if (!ddx && !ddy) continue; const j = cellOf(ix + ddx, iy + ddy, false); if (j < 0 || done[j]) continue
        done[j] = 1; if (dir[2 * i] * dir[2 * j] + dir[2 * i + 1] * dir[2 * j + 1] < 0) { dir[2 * j] = -dir[2 * j]; dir[2 * j + 1] = -dir[2 * j + 1] } qu.push(j) } }
  }
  return (x, y) => {
    const ix = Math.floor(x / S), iy = Math.floor(y / S); let i = cellOf(ix, iy, false); let tx = 0, ty = 0
    if (i >= 0) { tx = dir[2 * i]; ty = dir[2 * i + 1] }
    // 3×3 の近所で重みつき平均（自分のマスの向きにそろえてから足す）。マスの境目で法線が跳ばないように
    let sx = 0, sy = 0
    for (let ddx = -1; ddx <= 1; ddx++) for (let ddy = -1; ddy <= 1; ddy++) { const j = cellOf(ix + ddx, iy + ddy, false); if (j < 0) continue; let ux = dir[2 * j], uy = dir[2 * j + 1]; if (i >= 0 && ux * tx + uy * ty < 0) { ux = -ux; uy = -uy } if (i < 0 && sx * ux + sy * uy < 0) { ux = -ux; uy = -uy } const w = acc[5 * j + 2]; sx += ux * w; sy += uy * w }
    const L = Math.hypot(sx, sy); if (L > 1e-15) { tx = sx / L; ty = sy / L } else if (i < 0) { tx = 1; ty = 0 }
    return [-ty, tx]
  }
}
// 11-22: 描き直し（パン・ズームのたび）に毎回作り直さない。リボンの配列・ノードの倍率・ズームの段（2 倍ごと）が同じなら前の結果を使う
//   （ズームは向きの場のマスの大きさにしか効かないので 2 倍刻みで足りる）
let cache: { ribs: RibbonData[]; key: string; lay: RibLayout } | null = null
export function ribbonLayoutCached(ribs: RibbonData[], useRoute: (ri: number) => boolean, zoom: number, scale: number): RibLayout {
  const key = `${scale}|${Math.round(Math.log2(Math.max(1e-12, zoom)))}|${ribs.map((_, i) => useRoute(i) ? 1 : 0).join('')}`
  if (cache && cache.ribs === ribs && cache.key === key) return cache.lay
  const t0 = performance.now(); const lay = ribbonLayout(ribs, useRoute, zoom, scale); cache = { ribs, key, lay }; try { (globalThis as any).__amipaRibLay = { lay, ribs, zoom, scale } } catch { /* */ }   // 検証用
  try { const w = globalThis as any; (w.__amipaRibLayMs || (w.__amipaRibLayMs = [])).push(performance.now() - t0) } catch { /* */ }   // 計測用
  return lay
}

/** useRoute(ri)＝そのリボンを道筋（drawRoute）で描くか。zoom＝world→画面の倍率、scale＝ノードの大きさの倍率 */
export function ribbonLayout(ribs: RibbonData[], useRoute: (ri: number) => boolean, zoom: number, scale: number): RibLayout {
  // ノード名 → [ri, 回数] の並び（ri の昇順）
  // 道筋のリボンが無ければノード id（数）を鍵にする（名前の文字列の Map は全ゲノムの俯瞰で 1 回 10〜20 ms かかった）。道筋のノードは名前しか持たない
  const anyRoute = ribs.some((r, ri) => useRoute(ri) && !!r.route)
  const nameId = new Map<string, number>()
  const keyOf = (name: string, id?: number): number => { if (!anyRoute && id != null) return id; let k = nameId.get(name); if (k == null) { k = nameId.size; nameId.set(name, k) } return k }
  const cnt = new Map<number, [number, number][]>()
  const add = (name: number, ri: number, c: number) => { let a = cnt.get(name); if (!a) cnt.set(name, a = []); const last = a[a.length - 1]; if (last && last[0] === ri) last[1] += c; else a.push([ri, c]) }
  ribs.forEach((rib, ri) => {
    if (useRoute(ri) && rib.route) { const nm = rib.route.nodes; const ks = nm.map(n => keyOf(n.name)); for (const run of rib.route.runs) for (const i of run.s) add(ks[i], ri, 1) }
    else for (const n of rib.nodes || []) add(keyOf(n.name, n.id), ri, 1)
  })
  const slotK = (ri: number, k: number): RibSlot | null => {
    const a = cnt.get(k); if (!a) return null; let total = 0, start = -1
    for (const [r, c] of a) { if (r === ri) start = total; total += c }
    return total > 1 && start >= 0 ? { start, total } : null
  }
  const slotOf = (ri: number, name: string): RibSlot | null => { const k = nameId.get(name); return k == null ? null : slotK(ri, k) }   // 道筋から（名前で）
  // 向きの場（全リボンの辺と道筋のステップ）。マスはズームの段（2 倍刻み）での 24 px
  const zb = Math.pow(2, Math.round(Math.log2(Math.max(1e-12, zoom)))); const segs: number[] = []
  ribs.forEach((rib, ri) => {
    if (useRoute(ri) && rib.route) { const nm = rib.route.nodes; for (const run of rib.route.runs) for (let j = 1; j < run.s.length; j++) { const a = nm[run.s[j - 1]], b = nm[run.s[j]]; segs.push(a.x, a.y, b.x, b.y) } }
    else { for (const e of rib.edges || []) segs.push(e.sx, e.sy, e.ex, e.ey); for (const n of rib.nodes || []) { const h = n.r * scale; if (2 * h * zb >= 4) segs.push(n.x - Math.cos(n.a) * h, n.y - Math.sin(n.a) * h, n.x + Math.cos(n.a) * h, n.y + Math.sin(n.a) * h) } }
  })
  const normalAt = orientField(segs, CELL_PX / zb)
  const nodeOff = ribs.map((rib, ri) => {
    if (useRoute(ri) || !rib.nodes || !rib.nodes.length) return null
    const N = rib.nodes.length; const idx = new Map<number, number>(); rib.nodes.forEach((n, i) => idx.set(n.id, i))
    let lane = new Float64Array(N); let any = false
    rib.nodes.forEach((n, i) => { const s = slotK(ri, keyOf(n.name, n.id)); if (s) { lane[i] = s.start - (s.total - 1) / 2; any = true } })
    if (!any) return new Map<number, [number, number]>()
    // 隣（このリボンの辺でつながるノード）と 6 回平均して跳びをならす（俯瞰では小さなノードごとに共有する本数が変わり、2 回では波打った）。
    //   隣の表は CSR（配列の配列を作ると全ゲノムの俯瞰で遅かった）
    const E = rib.edges || []; const ea = new Int32Array(E.length), eb = new Int32Array(E.length); const deg = new Int32Array(N + 1)
    for (let q = 0; q < E.length; q++) {
      const e = E[q]; const a = idx.get(e.su) ?? -1, b = idx.get(e.tv) ?? -1; ea[q] = a; eb[q] = b
      if (a >= 0 && b >= 0 && a !== b) { deg[a + 1]++; deg[b + 1]++ }
    }
    for (let i = 0; i < N; i++) deg[i + 1] += deg[i]
    const adj = new Int32Array(deg[N]); const fill = deg.slice(0, N)
    for (let q = 0; q < E.length; q++) { const a = ea[q], b = eb[q]; if (a >= 0 && b >= 0 && a !== b) { adj[fill[a]++] = b; adj[fill[b]++] = a } }
    let nx = new Float64Array(N)
    for (let it = 0; it < 6; it++) { for (let i = 0; i < N; i++) { let sm = 2 * lane[i], c = 2; for (let t = deg[i]; t < deg[i + 1]; t++) { sm += lane[adj[t]]; c++ } nx[i] = sm / c } const tmp = lane; lane = nx; nx = tmp }
    const out = new Map<number, [number, number]>()
    rib.nodes.forEach((n, i) => {
      const l = lane[i]; if (Math.abs(l) < 1e-6) return
      const [nx2, ny2] = normalAt(n.x, n.y); out.set(n.id, [nx2 * l, ny2 * l])
    })
    return out
  })
  return { slotOf, nodeOff, normalAt }
}
