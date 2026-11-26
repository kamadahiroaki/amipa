// trav.html のヘッドレス煙試験: 読み込み → 範囲 → 各行の並び＋連結線 → 表示範囲の木、で例外が出ないこと
import { JSDOM, VirtualConsole } from 'jsdom'; import fs from 'fs'; import path from 'path'
const BASE = process.env.AMIPA_BASE, DIST = process.env.AMIPA_DIST; const errors = []
const vc = new VirtualConsole(); vc.on('jsdomError', e => errors.push('jsdomError: ' + (e && e.message))); vc.sendTo(console, { omitJSDOMErrors: true })
const html = fs.readFileSync(path.join(DIST, 'trav.html'), 'utf8').replace(/<script[^>]*src="[^"]*"[^>]*><\/script>/, '')
const dom = new JSDOM(html, { url: 'http://localhost/?db=' + (process.env.AMIPA_DB || 'ecoli50.db'), pretendToBeVisual: true, virtualConsole: vc }); const W = dom.window
for (const k of ['window', 'document', 'navigator', 'HTMLElement', 'HTMLCanvasElement', 'HTMLSelectElement', 'HTMLInputElement', 'Element', 'Node', 'requestAnimationFrame', 'MouseEvent', 'Event', 'history', 'location', 'MutationObserver', 'localStorage', 'KeyboardEvent']) { try { if (!(k in globalThis)) globalThis[k] = W[k] } catch { /* */ } }
globalThis.ResizeObserver = W.ResizeObserver = class { observe(){} unobserve(){} disconnect(){} }; globalThis.getComputedStyle = W.getComputedStyle.bind(W); globalThis.WheelEvent = W.WheelEvent
globalThis.devicePixelRatio = 1; W.devicePixelRatio = 1
Object.defineProperty(W.HTMLElement.prototype, 'clientWidth', { get(){ return 1200 }, configurable: true })
const mkCtx = () => new Proxy({ _p: {} }, { get(t, k){ if (k === 'measureText') return s => ({ width: String(s).length * 6 }); if (k in t._p) return t._p[k]; return () => {} }, set(t, k, v){ t._p[k] = v; return true } })
W.HTMLCanvasElement.prototype.getContext = function(){ if (!this._ctx) this._ctx = mkCtx(); return this._ctx }
const realFetch0 = globalThis.fetch; const realFetch = (u, o) => realFetch0(u, o).catch(e => (o && o.signal && o.signal.aborted) ? Promise.reject(e) : realFetch0(u, o))   /* Node の fetch は閉じた keep-alive を使い回して 1 回落ちることがある */
globalThis.fetch = (u, o) => realFetch(typeof u === 'string' && u.startsWith('/') ? BASE + u : (typeof u === 'string' && u.startsWith('http://localhost/') ? BASE + u.slice('http://localhost'.length) : u), o)   /* jsdom の絶対 URL（modulepreload の polyfill が引く）も配信先へ */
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
// tests/worklists/ の各ファイルを変換し、全地点を resolve する（移動はしない）。AMIPA_FILES=空白区切りのファイル名
const A = W.amipaLinear; const dir = path.join(path.dirname(new URL(import.meta.url).pathname), '..', 'worklists')
for (const f of (process.env.AMIPA_FILES || '').split(/\s+/).filter(Boolean)) {
  const { format, records } = A.list.convert(fs.readFileSync(path.join(dir, f), 'utf8'), f); console.log(`== ${f}（${format}）${records.length} 地点`)
  for (const r of records) { const out = []; for (const t of r.targets) { const q = await A.resolve(t); out.push(q.ok ? `x ${q.resolved.x0}–${q.resolved.x1}${q.note ? ' ' + q.note : ''}` : `✗ ${q.reason}`) }
    console.log(`  ${r.status === 'todo' ? '' : '[' + r.status + '] '}${r.label}${r.groups ? ` {${Object.entries(r.groups).map(([k, v]) => k + ':' + v.length).join(' ')}}` : ''} → ${out.join(' | ')}`) } }
FIN = true; process.exit(errors.length ? 1 : 0)
