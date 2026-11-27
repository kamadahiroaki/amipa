// trav.html のヘッドレス煙試験: 読み込み → 範囲 → 各行の並び＋連結線 → 表示範囲の木、で例外が出ないこと
import { JSDOM, VirtualConsole } from 'jsdom'; import fs from 'fs'; import path from 'path'
const BASE = process.env.AMIPA_BASE, DIST = process.env.AMIPA_DIST; const errors = []
const vc = new VirtualConsole(); vc.on('jsdomError', e => errors.push('jsdomError: ' + (e && e.message))); vc.sendTo(console, { omitJSDOMErrors: true })
const html = fs.readFileSync(path.join(DIST, 'trav.html'), 'utf8').replace(/<script[^>]*src="[^"]*"[^>]*><\/script>/, '')
const dom = new JSDOM(html, { url: 'http://localhost/?db=' + (process.env.AMIPA_DB || 'ecoli50.db'), pretendToBeVisual: true, virtualConsole: vc }); const W = dom.window
for (const k of ['window', 'document', 'navigator', 'HTMLElement', 'HTMLCanvasElement', 'HTMLSelectElement', 'HTMLInputElement', 'Element', 'Node', 'requestAnimationFrame', 'MouseEvent', 'Event', 'history', 'location', 'MutationObserver']) { try { if (!(k in globalThis)) globalThis[k] = W[k] } catch { /* */ } }
globalThis.ResizeObserver = W.ResizeObserver = class { observe(){} unobserve(){} disconnect(){} }; globalThis.getComputedStyle = W.getComputedStyle.bind(W); globalThis.WheelEvent = W.WheelEvent
globalThis.devicePixelRatio = 1; W.devicePixelRatio = 1
Object.defineProperty(W.HTMLElement.prototype, 'clientWidth', { get(){ return 1200 }, configurable: true })
const mkCtx = () => new Proxy({ _p: {} }, { get(t, k){ if (k === 'measureText') return s => ({ width: String(s).length * 6 }); if (k in t._p) return t._p[k]; return () => {} }, set(t, k, v){ t._p[k] = v; return true } })
W.HTMLCanvasElement.prototype.getContext = function(){ if (!this._ctx) this._ctx = mkCtx(); return this._ctx }
let inflight = 0, lastNet = Date.now()   // 11-26: 画面の要求が止むのを待つ（idle）ため
const realFetch = globalThis.fetch; globalThis.fetch = (u, o) => { inflight++; lastNet = Date.now(); const p = realFetch(typeof u === 'string' && u.startsWith('/') ? BASE + u : (typeof u === 'string' && u.startsWith('http://localhost/') ? BASE + u.slice('http://localhost'.length) : u), o); p.finally(() => { inflight--; lastNet = Date.now() }).catch(() => {}); return p }   /* jsdom の絶対 URL（modulepreload の polyfill が引く）も配信先へ */
process.on('uncaughtException', e => errors.push('uncaught: ' + (e && e.stack || e))); process.on('unhandledRejection', e => errors.push('unhandledRejection: ' + (e && e.stack || e)))
// 入口 trav-*.js と、それが import する分割チャンク（travRender-*.js など）を .mjs に複製し、import 先も .mjs に書き換える（Node は .js を CommonJS と見なす）
const assetsDir = path.join(DIST, 'assets'); const entry = fs.readdirSync(assetsDir).find(f => /^trav-.*\.js$/.test(f)); const copies = []
const toMjs = f => { const src = path.join(assetsDir, f); const dst = src.replace(/\.js$/, '.smoke.mjs'); let code = fs.readFileSync(src, 'utf8')
  code = code.replace(/from"\.\/([A-Za-z0-9_-]+)\.js"/g, (m, c) => { if (!copies.includes(c + '.js')) toMjs(c + '.js'); return `from"./${c}.smoke.mjs"` }); fs.writeFileSync(dst, code); copies.push(f); return dst }
const tmp = toMjs(entry)
try { await import(tmp) } catch (e) { errors.push('import: ' + (e && e.stack || e)) } finally { for (const f of copies) { try { fs.unlinkSync(path.join(assetsDir, f.replace(/\.js$/, '.smoke.mjs'))) } catch { /* */ } } }
const sleep = ms => new Promise(r => setTimeout(r, ms)); const $ = id => W.document.getElementById(id === 'db' ? id : 'tv_' + id)   // パネルの要素は tv_ 接頭辞
// 11-26: 待つのは AMIPA_SMOKE_WAIT 秒（既定 300）。以前は 60 秒で黙って先へ進み、ヒト v2（cold）では範囲が出る前に操作して、trav は空のまま OK・pin は「右クリックで株が選ばれない」で落ちた
const WAIT_MS = Number(process.env.AMIPA_SMOKE_WAIT || 300) * 1000
// 11-26: 最後の行まで来ずにプロセスが終わったら NG（待っている Promise が解決しないまま処理が尽きると、Node は終了コード 0 で黙って終わることがあった。ヒト v2 の grp）
let FIN = false; process.on('exit', c => { if (!FIN && c === 0) { console.log('NG: 試験が最後まで進まずに終わった'); process.exitCode = 1 } })
let t = Date.now(); while (Date.now() - t < WAIT_MS && !($('info') && /通過 \d/.test($('info').textContent))) await sleep(300)   // パネルは DB 一覧の後に mount されるので要素が出るまで待つ
if ($('info') && !/通過 \d/.test($('info').textContent)) { console.log(`NG: ${WAIT_MS / 1000} 秒のうちに範囲が出ない（${$('info').textContent.slice(0, 160)}）busy=${$('busy')?.style.display} ${$('busy')?.textContent}`); for (const e of errors.slice(0, 3)) console.log('  ' + String(e).split('\n').slice(0, 6).join('\n    ')); process.exit(1) }   // 11-26: 原因を追えるように例外も出す
if (!$('info')) { console.log('NG: パネルが mount されない（#tv_info が無い）'); for (const e of errors.slice(0, 3)) console.log('  ' + String(e).split('\n').slice(0, 6).join('\n    ')); process.exit(1) }
// 11-26: 行を押す前に、画面の要求が止み Loading… が消えて 2 秒たつまで待つ（ヒト v2 では範囲の後に遺伝子・密度・原子などが続き、その間に行の位置が変わりうる）
{ const t1 = Date.now(); while (Date.now() - t1 < WAIT_MS && !(inflight === 0 && Date.now() - lastNet > 2000 && $('busy').style.display === 'none')) await sleep(200) }
console.log('[root]', $('info').textContent.slice(0, 160))
const cv = $('cv'); const fire = (type, x, y) => cv.dispatchEvent(new W.MouseEvent(type, { bubbles: true, clientX: x, clientY: y }))
// 行の写し（11-25）: 固定は「選んだ株を上に写す」（tv_pinsel）と「参照の株を上に写す」（tv_pinref）から決まる（以前の右クリックの固定は無くした）。
//   行ラベルの右クリック＝左クリックと同じ（選んだ株の切り替え）→ 写しの行が増える。切り替えを外すと写しが消える。見出しの帯の固定（右クリック）はそのまま
const ctx = (x, y) => cv.dispatchEvent(new W.MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: x, clientY: y }))
const pin = $('pin'); const wrap = $('wrap'); const fails = []
const H0 = () => pin.style.display === 'none' ? 0 : parseFloat(pin.style.height)
const at = async sc => { Object.defineProperty(wrap, 'scrollTop', { value: sc, writable: true, configurable: true }); wrap.dispatchEvent(new W.Event('scroll')); await sleep(80); return H0() }
const chk = async (id, on) => { const el = $(id); el.checked = on; el.dispatchEvent(new W.Event('change')); await sleep(150) }
const selinfo = () => $('selinfo').textContent
console.log('[既定] pinsel', $('pinsel').checked, 'pinref', $('pinref').checked, '固定域 scroll 300:', await at(300), selinfo())
if (!$('pinsel').checked || !$('pinref').checked) fails.push('既定で写しの切り替えが入っていない')
const h0 = await at(300)
// release-2612: 押す行は固定の y=200 でなく、行の配置（amipaLinear.layout）から選ぶ。y=200 以下で中心が一番下の株の行のうち、上の行（固定の写し）と同じ株でないもの。
//   株の少ない DB（類人猿 10 本）では行が y=186 で終わり、y=200 は行の外だった（右クリックが何にも当たらず「株が選ばれない」で落ちた）
const ROWY = (() => { const L = W.amipaLinear.layout(); const seen = new Set(); let y = 200, best = null
  for (let k = 0; k < L.rowHids.length; k++) { const top = L.rowTop[k], h = L.rowHgt[k], hid = L.rowHids[k]; if (top == null || hid < 0) continue
    const c = top + h / 2; if (c <= 200 && !seen.has(hid)) best = c; seen.add(hid) }
  return best != null ? best : y })()
console.log('[押す行] y', ROWY)
await at(0); ctx(100, ROWY); await sleep(200)
const h1 = await at(300); console.log('[行ラベルの右クリック＝株を選ぶ] 固定域', h1, selinfo())
if (!/1 selected/.test(selinfo())) fails.push('右クリックで株が選ばれない: ' + selinfo())
if (!(h1 > h0)) fails.push(`選んだ株の写しが出ない（${h0} → ${h1}）`)
await chk('pinsel', false); const h2 = await at(300); console.log('[選んだ株を上に写す を外す] 固定域', h2)
if (!(h2 < h1)) fails.push(`写しが消えない（${h1} → ${h2}）`)
await at(0); ctx(100, ROWY); await sleep(200); console.log('[同じ行をもう一度右クリック＝外す]', selinfo())   // 写しを外したので行の並びは最初と同じ
if (!/None selected/.test(selinfo())) fails.push('右クリックで株が外れない: ' + selinfo())
await chk('pinref', false); const h3 = await at(300); console.log('[参照の株も外す] 固定域', h3)
if (!(h3 < h2)) fails.push(`参照の株の写しが消えない（${h2} → ${h3}）`)
await chk('pinsel', true); await chk('pinref', true)
W.amipaLinear.pin([], true)   // 何にも当たらない呼び出しで例外が出ないこと
await at(0); ctx(100, 5); await sleep(150); console.log('[合意列の固定を外す] scroll 300:', await at(300))
await at(0); ctx(100, 5); await sleep(150); console.log('[合意列を戻す] scroll 300:', await at(300))
for (const t of ['mousemove', 'mousedown', 'click', 'contextmenu']) pin.dispatchEvent(new W.MouseEvent(t, { bubbles: true, cancelable: true, clientX: 300, clientY: 5 }))
await sleep(100)
console.log('[after fwd] pin display', pin.style.display, 'h', pin.style.height)
for (const f of fails) errors.push('期待と違う: ' + f)
console.log(errors.length ? 'NG\n' + errors.slice(0, 5).map(e => String(e).split('\n').slice(0, 5).join('\n  ')).join('\n') : 'OK 例外なし')
FIN = true; process.exit(errors.length ? 1 : 0)
