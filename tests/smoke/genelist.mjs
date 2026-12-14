// Linear の遺伝子の一覧（Genes パネル）の煙試験。画面なしの Chromium で trav.html を開き、
//   Genes で一覧が出る → 見出しで並べ替え → Show で絞る → 名前で絞る → 行のホバーで Linear に範囲が重なる → クリックでその遺伝子へ移り、一覧が追従する、を確かめる。
//   .genes の無い DB では、一覧が「作れない」理由を出し例外が無いことだけを見る。例外（pageerror）が 0 であること。
//   使い方: AMIPA_BASE=http://host:port AMIPA_DB=x.db [AMIPA_CHROME=/path/chrome] node genelist.mjs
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
const b = await puppeteer.launch({ executablePath: chrome, headless: true, timeout: 180000, protocolTimeout: 600000, args: ['--no-sandbox', '--disable-dev-shm-usage'] })
const p = await b.newPage(); await p.setViewport({ width: 1600, height: 1000 })
p.on('pageerror', e => errors.push(String(e && e.message || e)))
const until = async (js, ms = WAIT_MS) => { const t = Date.now(); while (Date.now() - t < ms) { if (await p.evaluate(js)) return Date.now() - t; await sleep(250) } return -1 }
const st = () => p.evaluate(() => window.__amipaGeneList ? window.__amipaGeneList() : null)
const info = () => p.evaluate(() => document.getElementById('tv_info')?.textContent || '')

console.log(`[genelist smoke] ${BASE} db=${DB}`)
await p.goto(`${BASE}/trav.html?db=${encodeURIComponent(DB)}`, { waitUntil: 'load', timeout: 300000 })
ok(await until(`/座標/.test(document.getElementById('tv_info')?.textContent || '')`) >= 0, 'Linear が範囲を読み込んだ')
// 全体のままだと広すぎる DB があるので、上段の中ほどに絞ってから開く（全体の 1/20、ただし横軸 30 万まで）
const R = await p.evaluate(async db => (await (await fetch('/api/trav/root?db=' + encodeURIComponent(db))).json()).R, DB)
const x0 = Math.floor(R * 0.45), x1 = x0 + Math.floor(Math.min(R * 0.05, 300000))
await p.evaluate((a, c) => window.amipaLinear?.go(`x:${a}-${c}`), x0, x1); await until(`/座標 ${x0.toLocaleString('en-US')}/.test(document.getElementById('tv_info')?.textContent || '')`, 60000)
await p.click('#tv_gpres')
const tOpen = await until(`(()=>{const s=window.__amipaGeneList?.(); return s && s.open && !s.loading && s.note && !/読み込み中/.test(s.note)})()`)
const s1 = await st()
ok(tOpen >= 0 && !!s1?.open, `Genes で一覧が開く（${tOpen} ms: ${s1?.note}）`)
const hasGenes = await p.evaluate(async db => { const r = await (await fetch('/api/version?db=' + encodeURIComponent(db))).json(); return r?.db?.avail?.genes?.ok ?? null }, DB)
if (!s1?.n) {
  ok(/作れない|多すぎる|束ねた/.test(s1?.note || ''), `遺伝子が無い・作れないときは理由を出す（genes=${hasGenes}: ${s1?.note}）`)
} else {
  ok(s1.shown > 0 && s1.rows.length > 0, `行がある（${s1.shown} / ${s1.n} 遺伝子）`)
  await p.evaluate(() => document.querySelector('.gl-th [data-s=lof]').click()); const sl = await st()
  ok(sl.rows.length < 2 || sl.rows[0].lof >= sl.rows[1].lof, `LoF の見出しで多い順（先頭 ${sl.rows[0]?.name} ${sl.rows[0]?.lof}）`)
  await p.evaluate(() => document.querySelector('.gl-th [data-s=pos]').click()); const sp = await st()
  ok(sp.rows.every((r, i) => i === 0 || sp.rows[i - 1].x0 <= r.x0), 'Position の見出しで位置の順')
  await p.select('.gl-show', 'diff'); const sd = await st()
  ok(sd.rows.every(r => r.ndiff > 0), `With differences で違いのある遺伝子だけ（${sd.shown}）`)
  await p.select('.gl-show', 'all')
  // 12-11: 正式名・機能の分類（<db>.gfunc のある DB）と詳細カード（ⓘ。MyGene.info・UniProt にブラウザから問い合わせる。取れなくても例外にしない）
  const sx = await st()
  if (sx.hasCat) {
    ok(/\d/.test(sx.catBar || ''), `分類の内訳が出る（${(sx.catBar || '').slice(0, 80)}）`)
    const lab = await p.evaluate(() => { const a = document.querySelector('.gl-catbar a[data-c]'); const t = a?.textContent || ''; a?.click(); return t.replace(/ \d+$/, '') })
    await sleep(200); const sc = await st()
    ok(sc.shown > 0 && sc.rows.every(r => (r.cat ?? 'No GO annotation') === lab), `内訳のクリックでその分類に絞る（${lab}: ${sc.shown} 行）`)
    await p.evaluate(() => document.querySelector('.gl-catbar a.on')?.click()); await sleep(200)
    ok((await st()).shown === sx.shown, '同じ分類をもう一度クリックで絞り込みを外す')
    await p.evaluate(() => document.querySelector('.gl-th [data-s=cat]').click()); const so = await st()
    ok(so.rows.length > 0, `Class の見出しで並べ替え（先頭 ${so.rows[0]?.name} ${so.rows[0]?.cat}）`)
    await p.evaluate(() => document.querySelector('.gl-th [data-s=pos]').click())
  } else ok(!(await p.evaluate(() => document.querySelector('.gl-catbar')?.offsetParent)), `.gfunc の無い DB では分類の列・内訳を出さない（説明の列 ${sx.hasDesc}）`)
  const infoBefore = await info()
  await p.evaluate(() => document.querySelector('.gl-r .gl-i')?.dispatchEvent(new MouseEvent('click', { bubbles: true })))
  const tCard = await until(`(()=>{const s=window.__amipaGeneList?.(); return s && s.card && !/問い合わせ中/.test(s.card)})()`, 60000); const scd = await st()
  ok(tCard >= 0 && !!scd.card, `ⓘ で詳細カード（${tCard} ms: ${(scd.card || '').slice(0, 90)}）`)
  ok((await info()) === infoBefore, 'ⓘ では Linear は移らない')
  await p.evaluate(() => document.querySelector('.gl-card .gc-x')?.click()); ok(!(await st()).card, 'カードの × で閉じる')
  const name = sp.rows.find(r => r.name && r.x1 > r.x0)?.name || sp.rows[0].name
  await p.type('.gl-q', name); await sleep(300); const sf = await st()
  ok(sf.shown >= 1 && sf.rows.some(r => r.name === name), `名前で絞る（${name}: ${sf.shown} 行）`)
  const row = await p.$('.gl-r'); const bb = await row.boundingBox(); await p.mouse.move(bb.x + 20, bb.y + 8); await sleep(400)
  const lit = await p.evaluate(() => { const c = document.getElementById('tv_ov'); const g = c.getContext('2d'); const d = g.getImageData(0, 0, c.width, Math.min(c.height, 4000)).data; let n = 0; for (let i = 3; i < d.length; i += 4) if (d[i]) n++; return n })
  ok(lit > 0, `ホバーで Linear に範囲が重なる（${lit} 画素）`)
  const before = await info()
  await p.mouse.click(bb.x + 20, bb.y + 8)
  const tGo = await until(`(()=>{const t=document.getElementById('tv_info').textContent; return t !== ${JSON.stringify(before)} && t.startsWith(${JSON.stringify(name + ':')})})()`, 120000)   // goTarget が最後に「名前: 座標 …」を書く（途中は DB 名の行）
  ok(tGo >= 0 && (await info()).startsWith(name), `クリックでその遺伝子へ移る（${tGo} ms: ${(await info()).slice(0, 60)}）`)
  await sleep(600); const tF = await until(`(()=>{const s=window.__amipaGeneList?.(); return s && !s.loading && /束ねた|作れない|多すぎる/.test(s.note)})()`, 120000); const s2 = await st()
  ok(tF >= 0 && s2.n > 0 && s2.n !== s1.n, `一覧が新しい範囲に追従する（${s2.n} 遺伝子、${tF} ms）`)
  await p.click('.gl-x'); ok(!(await st()).open, '× で閉じる')
}
ok(errors.length === 0, `例外なし${errors.length ? ': ' + errors.slice(0, 3).join(' / ') : ''}`)
await b.close()
if (fails.length) { console.log(`NG ${fails.length}: ${fails.join(' / ')}`); process.exit(1) }
console.log('OK 例外なし')
