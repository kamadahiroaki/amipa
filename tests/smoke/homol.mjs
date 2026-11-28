// グラフ画面の Homology（相同な組の線）の煙試験。画面なしの Chromium（WebGL はソフトウェア描画）で index.html を開き、
//   OFF の間は /api/homol を一度も要求しない → ON で線が出る・上の札 → 線に重ねると詳細 → クリックで遠い端へ移る
//   → 上限（?homolcap=5）で間引きの札が出る → OFF に戻すと要求が止まり線が消える、を確かめる。例外（pageerror）が 0 であること。
// .homol の無い DB では、ボタンが押せない形（aria-disabled）で理由のツールチップがあり、要求が 0 であることだけを見る。
//   使い方: AMIPA_BASE=http://host:port AMIPA_DB=x.db [AMIPA_CHROME=/path/chrome] node homol.mjs
import fs from 'fs'
import path from 'path'
import os from 'os'
import puppeteer from 'puppeteer-core'

const BASE = process.env.AMIPA_BASE, DB = process.env.AMIPA_DB
const WAIT_MS = Number(process.env.AMIPA_SMOKE_WAIT || 300) * 1000
const sleep = ms => new Promise(r => setTimeout(r, ms))
function findChrome() {
  if (process.env.AMIPA_CHROME) return process.env.AMIPA_CHROME
  const pw = path.join(os.homedir(), '.cache', 'ms-playwright')
  try { for (const d of fs.readdirSync(pw).filter(d => d.startsWith('chromium-')).sort().reverse()) { const p = path.join(pw, d, 'chrome-linux', 'chrome'); if (fs.existsSync(p)) return p } } catch { /* */ }
  for (const p of ['/usr/bin/chromium', '/usr/bin/chromium-browser', '/usr/bin/google-chrome']) if (fs.existsSync(p)) return p
  return null
}
const chrome = findChrome()
if (!chrome) { console.log('SKIP: Chromium が見つからない（AMIPA_CHROME で指定する）'); process.exit(0) }

const errors = [], fails = []
const ok = (c, msg) => { if (!c) fails.push(msg); console.log(`  ${c ? 'OK' : 'NG'}  ${msg}`) }
const b = await puppeteer.launch({ executablePath: chrome, headless: true, timeout: 180000, protocolTimeout: 600000,
  args: ['--no-sandbox', '--disable-dev-shm-usage', '--use-angle=swiftshader', '--enable-unsafe-swiftshader', '--ignore-gpu-blocklist'] })
const p = await b.newPage(); await p.setViewport({ width: 1280, height: 800 })
p.on('pageerror', e => errors.push(String(e && e.message || e)))
let inflight = 0, lastNet = Date.now(), homolReq = []
p.on('request', r => { inflight++; lastNet = Date.now(); if (r.url().includes('/api/homol')) homolReq.push(r.url()) })
const done = () => { inflight = Math.max(0, inflight - 1); lastNet = Date.now() }
p.on('requestfinished', done); p.on('requestfailed', done)
const idle = async (ms = 1500) => { const t = Date.now(); while (Date.now() - t < WAIT_MS && !(inflight === 0 && Date.now() - lastNet > ms)) await sleep(200) }
const st = () => p.evaluate(() => window.__amipaHomol ? window.__amipaHomol() : null)
const until = async (f, ms = WAIT_MS) => { const t = Date.now(); while (Date.now() - t < ms) { const v = await f(); if (v) return v; await sleep(300) } return null }
// 11-28: Homology は上部バーの Graph ▾ の中の項目（以前は単独のボタン）。メニューが閉じていれば開いてから探す
const btn = async () => { await p.evaluate(() => { const g = [...document.querySelectorAll('button')].find(x => x.textContent.trim() === 'Graph ▾'); if (g && g.getAttribute('aria-expanded') !== 'true') g.click() }); await sleep(200)
  return p.evaluateHandle(() => [...document.querySelectorAll('[role=menuitemcheckbox]')].find(x => /^✓?Homology/.test(x.textContent.trim())) || null) }
const closeMenu = () => p.evaluate(() => { const g = [...document.querySelectorAll('button')].find(x => x.textContent.trim() === 'Graph ▾'); if (g && g.getAttribute('aria-expanded') === 'true') g.click() })   // 開いたメニューが線の上の点を覆わないように
const drag = async (dx, dy) => { await p.mouse.move(640, 450); await p.mouse.down(); for (let i = 1; i <= 8; i++) await p.mouse.move(640 + dx * i / 8, 450 + dy * i / 8); await p.mouse.up() }
const viewReqs = () => homolReq.filter(u => /[?&]layer=/.test(u)).length

async function open(q) {
  await p.goto(`${BASE}/?db=${encodeURIComponent(DB)}${q}`, { waitUntil: 'load', timeout: 300000 })
  await until(() => p.evaluate(() => !!window.__amipaHomol)); await idle(2500)
}

console.log(`[homol smoke] ${BASE} db=${DB}`)
await open('')
const info = await p.evaluate(async db => (await (await fetch('/api/version?db=' + encodeURIComponent(db))).json()).db?.avail?.homol ?? null, DB)
const h0 = await btn()
const meta = await p.evaluate(x => x ? { na: x.getAttribute('aria-disabled'), title: x.title, pressed: x.getAttribute('aria-checked') } : null, h0)
ok(!!meta, 'Homology のボタンがある')
ok(!!(await st()), '__amipaHomol がある（グラフが描けた）')
await drag(-120, 40); await idle(2000)
ok(viewReqs() === 0, `OFF の間は /api/homol を要求しない（${viewReqs()} 件）`)

if (!info?.ok) {
  ok(meta?.na === 'true' && (meta?.title || '').length > 10, `.homol が使えない DB ではボタンが押せない形で理由がある（${(meta?.title || '').slice(0, 60)}…）`)
  await (await btn()).click(); await closeMenu(); await idle(1500)
  ok(viewReqs() === 0, '押せない形のボタンを押しても要求しない')
} else {
  ok(meta?.na !== 'true' && meta?.pressed === 'false', '既定は OFF')
  await (await btn()).click(); await closeMenu()
  const s1 = await until(async () => { const s = await st(); return s && s.layer != null && !s.pending ? s : null })
  ok(!!s1 && viewReqs() > 0, `ON で要求が出て結果が届く（要求 ${viewReqs()} 件、層 ${s1?.layer}、線 ${s1?.shown}/${s1?.seen}）`)
  ok(!!s1 && /Homology/.test(s1.note || ''), `上の札が出る（${(s1?.note || '').slice(0, 100)}）`)
  if (s1 && s1.shown === 0) {   // この画面に組が無いなら全体に寄せ直す（中央に組が無い DB もありうる）
    console.log('  （画面に組が無い。全景で試す）'); await p.evaluate(() => { const u = new URL(location.href); u.searchParams.delete('cx'); u.searchParams.delete('cy'); u.searchParams.delete('vw'); history.replaceState(null, '', u) }); await open('&homol=1')
  }
  const pts = await until(async () => { const v = await p.evaluate(() => window.__amipaHomolOnScreen(5)); return v.length ? v : null }, 20000)
  ok(!!pts, `線の上の点が取れる（${pts?.length ?? 0} 点）`)
  if (pts) {
    await p.mouse.move(pts[0].cx, pts[0].cy); await sleep(400)
    const hv = await st(); const tip = await p.evaluate(() => { const d = document.querySelector('[data-amipa="homol-tip"]'); return d && d.style.display !== 'none' ? d.textContent : '' })
    ok(hv?.hover != null && /↔/.test(tip), `重ねると詳細が出る（lid ${hv?.hover}: ${tip.slice(0, 90)}）`)   // 重なった線では隣の線を拾うことがあるので、どれかに当たればよい
    const u0 = await p.evaluate(() => new URL(location.href).searchParams.get('cx'))
    await p.mouse.click(pts[0].cx, pts[0].cy); await sleep(900)
    const lc = await p.evaluate(() => window.__amipaLastClick), u1 = await p.evaluate(() => new URL(location.href).searchParams.get('cx'))
    ok(lc?.homol != null && lc.homol === hv?.hover && u1 !== u0, `クリックで遠い端へ移る（lid ${lc?.homol}、cx ${u0} → ${u1}）`)
    await idle(2000)
  }
  // 間引き: 上限 5 本
  await open('&homol=1&homolcap=5')
  const s2 = await until(async () => { const s = await st(); return s && s.layer != null && !s.pending ? s : null })
  if (s2 && s2.seen > 5) ok(s2.shown === 5 && s2.thinned && /thinned/.test(s2.note || ''), `上限を超えると強い順に間引いて札に出す（${s2.shown}/${s2.seen}: ${(s2.note || '').slice(0, 120)}）`)
  else console.log(`  SKIP 間引き（画面の組が ${s2?.seen} 本で上限 5 を超えない）`)
  // OFF に戻す
  const h1 = await btn(); await h1.click(); await closeMenu(); await sleep(300)
  const n0 = viewReqs(); await drag(150, -60); await idle(2000)
  const s3 = await st()
  ok(s3 && !s3.on && !s3.visible && viewReqs() === n0, `OFF に戻すと線が消え、パンしても要求しない（${viewReqs() - n0} 件）`)
}
ok(errors.length === 0, `例外なし${errors.length ? ': ' + errors.slice(0, 3).join(' | ') : ''}`)
await b.close()
console.log(fails.length ? `NG ${fails.length} 件` : 'OK 例外なし')
process.exit(fails.length ? 1 : 0)
