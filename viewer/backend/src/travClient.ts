// メイン側: Traversals（Linear）の要求を travWorker に渡す（11-04）。AMIPA_TRAV_WORKER=0 ならメインでそのまま計算する（切り分け用）。
//   worker が落ちたら待っていた要求には 503 を返し、次の要求で作り直す
// demo-workers（11-26）: worker を AMIPA_TRAV_WORKERS 本（既定 1）に。DB ごとの大きな配列は sharedState.ts の台帳で共有するので、
//   本数を増やしても配列の写しは増えない。列は 1 本で、空いた worker に「優先度の高い順・同じ優先度の中では利用者を順番に（round-robin）」渡す。
//   以前は 1 本の worker を全員で順に使い、ある人の重い要求（数十秒）の後ろで、他の人の軽い要求（地点の go・locate）も待った
import { Worker } from 'worker_threads'
import path from 'path'
import type { Response } from 'express'
import { runTravOp } from './travOps'
import { askMem, takeMemReply } from './workerMem'
import { attachWorker } from './sharedState'

const USE_WORKER = (process.env.AMIPA_TRAV_WORKER ?? '1') !== '0'
const N_WORKERS = (() => { const v = Number(process.env.AMIPA_TRAV_WORKERS); return Number.isFinite(v) && v >= 1 ? Math.floor(v) : 1 })()
// worker 1 本の V8 ヒープの上限（MB）。超えた worker は ERR_WORKER_OUT_OF_MEMORY で落ち、待っていた要求に 503 を返して作り直す（プロセスは落ちない）。0 で指定しない
const HEAP_MB = (() => { const v = Number(process.env.AMIPA_WORKER_HEAP_MB); return Number.isFinite(v) && v > 0 ? Math.floor(v) : 0 })()
let nextId = 1

// 11-26（v2-bugs）: 要求ごとの時間の上限。worker は検査点（checkCancel）で上限を見て 503 を返す。検査点の無い所（SQL の .all() の中など）で
//   止まらないとき、または画面が取り消したのに猶予の間に止まらないときは、worker を作り直す（代償は .trav の読み直し 2〜5 秒）。
//   以前は上限が無く、ヒト v2 の遺伝子の密度が 900 秒を超えて返らず、その間は後ろの Traversals の要求が全部待った
const envMs = (k: string, d: number) => { const v = Number(process.env[k]); return Number.isFinite(v) && v >= 0 ? v : d }
export const OP_MS = envMs('AMIPA_TRAV_OP_MS', 120_000)        // 通常の要求（0 で上限なし）
export const BG_MS = envMs('AMIPA_TRAV_BG_MS', 120_000)        // 後回しの要求（pri=bg: 全体表示の範囲・原子の集計・遺伝子の密度など）。60 s では worker を作り直した直後（cold）の全体表示の範囲が収まらなかった
const GRACE_MS = envMs('AMIPA_TRAV_GRACE_MS', 15_000)          // 上限・取り消しの後、検査点で止まるのを待つ猶予

// 11-11: 要求をメイン側の列に溜め、worker へは空いた分だけ渡す。軽い要求を先に回し、接続が切れた要求（画面が範囲を変えて取り消した fetch）は計算せずに捨てる
// 11-12: locate（グラフ連動）は範囲の行（range）より後に。初回のスーパーノードの引きが重く、範囲の表示が後ろで待った
const PRIO: Record<string, number> = { root: 0, chroms: 0, atoms: 0, nodes: 1, nleaf: 1, readname: 0, refx: 1, findgene: 1, genesplit: 1, locate: 1, nodeori: 1, range: 2, path: 2, genes: 3.5, genelist: 3.6, genefocus: 2.5, reads: 4, readtally: 4.2 }   // 11-28: 遺伝子のレーンは錨の列（cols・3）の後に。遺伝子の密な窓（MAPT の逆位 v2、28,490 遺伝子）で列が遺伝子の後ろで 18 秒待った   // 無いものは 3。11-28（ui-fix）: Linear のリードの段（reads）は遺伝子・錨の列の後に（v2 の cold で 7〜14 秒かかり、跳んだ後の遺伝子の表示とグラフ連動が後ろで待った）
// 11-25（linear-fast）: 画面が全体図・後回しの要求に pri=bg を付ける（全体表示の範囲・原子の集計・参照の株の通過・遺伝子の密度）。それらは最後に回す
const BG = 5
const prOf = (op: string, q: Record<string, any>) => (q && q.pri === 'bg' ? BG : (PRIO[op] ?? 3))
type TJob = { id: number; op: string; q: Record<string, any>; client: string; db: string; gone: boolean; t0: number; pr: number; alive: () => boolean; done: (status: number, body: string | Uint8Array) => void; fail: (e: unknown) => void; watch?: ReturnType<typeof setTimeout> | null; gwatch?: ReturnType<typeof setTimeout> | null; preempted?: boolean; npre?: number; tick?: ReturnType<typeof setInterval>; t1?: number; slot?: Slot }
interface Slot { idx: number; w: Worker | null; cancel: Int32Array; cancelBuf: SharedArrayBuffer; job: TJob | null; lastDb: string; killReason: string; pending: Map<number, { resolve: (m: any) => void; reject: (e: unknown) => void }>; detach?: () => void; restarts: number }
const slots: Slot[] = []
const tqueue: TJob[] = []
const lastServed = new Map<string, number>()   // 利用者 → 最後に worker を渡した順番（同じ優先度の中で、長く渡していない人から）
let served = 0

function slotAt(i: number): Slot {
  if (!slots[i]) { const cb = new SharedArrayBuffer(4); slots[i] = { idx: i, w: null, cancel: new Int32Array(cb), cancelBuf: cb, job: null, lastDb: '', killReason: '', pending: new Map(), restarts: 0 } }
  return slots[i]
}
function workerOf(s: Slot): Worker {
  if (s.w) return s.w
  const isTs = __filename.endsWith('.ts')
  const sh = attachWorker()
  const nw = new Worker(path.join(__dirname, isTs ? 'travWorker.ts' : 'travWorker.js'), {
    execArgv: isTs ? ['-r', 'ts-node/register/transpile-only'] : [],
    workerData: { cancel: s.cancelBuf, shared: sh.data, slot: s.idx }, transferList: [sh.port],
    ...(HEAP_MB ? { resourceLimits: { maxOldGenerationSizeMb: HEAP_MB } } : {}),
  })
  sh.bind(nw); s.detach = sh.detach
  nw.on('message', (m: any) => { if (takeMemReply(m)) return; const p = s.pending.get(m.id); if (p) { s.pending.delete(m.id); p.resolve(m) } })
  nw.on('error', e => console.error(`[travworker ${s.idx}] error:`, e))
  nw.on('exit', code => {
    console.error(`[travworker ${s.idx}] exit ${code}`); if (s.w === nw) { s.w = null; s.detach?.(); s.detach = undefined }
    const why = s.killReason || ('trav worker exited ' + code); s.killReason = ''
    for (const p of s.pending.values()) p.reject(new Error(why)); s.pending.clear()
  })
  s.w = nw; return nw
}
function killWorker(s: Slot, reason: string): void {
  const cw = s.w; if (!cw) return
  console.error(`[travworker ${s.idx}] 作り直す: ${reason}`); s.killReason = reason; s.w = null; s.restarts++
  s.detach?.(); s.detach = undefined
  cw.terminate().catch(() => { /* すでに死んでいる */ })
}

// 11-26（v2-bugs）: 後回し・重い要求が走っている間に、画面の操作の要求（地点の go の refx・locate・狭い範囲など）が来たら、その要求を検査点で止めて
//   列に戻す（後でやり直す）。同じ要求を戻すのは PREEMPT_MAX 回まで（それを超えたら最後まで走らせる＝必ず進む）
// demo-workers: worker が複数あるときは、空きが無いときだけ、止めてよい要求のうち一番優先度の低い・長く走っているものを止める
const PREEMPT_MAX = 3
function maybePreempt(nj: TJob): void {
  if (slots.some(s => !s.job)) return
  let best: TJob | null = null
  for (const s of slots) { const r = s.job; if (!r || r.preempted || (r.npre ?? 0) >= PREEMPT_MAX) continue
    const ok = (r.pr === BG && nj.pr < BG) || (r.pr >= 3 && nj.pr <= 1 && Date.now() - (r.t1 ?? Date.now()) > 2000); if (!ok) continue
    if (!best || r.pr > best.pr || (r.pr === best.pr && (r.t1 ?? 0) < (best.t1 ?? 0))) best = r }
  if (!best || !best.slot) return
  best.preempted = true; best.npre = (best.npre ?? 0) + 1; Atomics.store(best.slot.cancel, 0, best.id)
}
// demo-workers: 軽い要求（優先度 2 以下: 根・範囲・地点の refx・locate など）のために、worker を RESERVE 本空けておく。重い要求（遺伝子・列・リード・
//   塩基の段・後回し）は N − RESERVE 本までしか同時に走らせない。負荷試験（8 コア・20 人）で、遺伝子のレーン（全ゲノムで 1 本 90 s）と塩基の段が
//   2 本の worker を両方ふさぎ、全体表示の範囲も地点の移動も列（最大 46 本）の後ろで 100 s 以上待った
const RESERVE = (() => { const v = Number(process.env.AMIPA_TRAV_LIGHT_RESERVE); return Number.isFinite(v) && v >= 0 ? Math.min(Math.floor(v), N_WORKERS - 1) : (N_WORKERS > 1 ? 1 : 0) })()
// 重い＝優先度 3（遺伝子のレーン・列・リード・塩基の段など）。後回し（pri=bg: 全体表示の範囲・原子の集計・遺伝子の密度）は数えない。
//   後回しは 1 本ごとの計算は短い（8 コア・20 人で平均 0.0〜1.2 s）のに、重いと数えると空けておいた worker が使われず、列の後ろで 40 s 待った。
//   後回しが空きの worker を使っている間に軽い要求が来たら、先取り（maybePreempt）で止めて列に戻す
const heavy = (j: TJob) => j.pr >= 3 && j.pr < BG
/** 次に渡す要求: 優先度の最も高いもの。同じ優先度の中では、最後に渡してから長く経った利用者のもの（その人の中では古い順）。
 *  重い要求の枠が埋まっていれば重い要求は選ばない（-1 なら渡せる要求が無い） */
function pickNext(): number {
  const heavyRunning = slots.filter(s => s.job && heavy(s.job)).length
  const heavyOk = heavyRunning < N_WORKERS - RESERVE
  let bi = -1
  for (let i = 0; i < tqueue.length; i++) {
    const j = tqueue[i]; if (!heavyOk && heavy(j)) continue
    if (bi < 0) { bi = i; continue }
    const b = tqueue[bi]
    if (j.pr < b.pr) { bi = i; continue }
    if (j.pr === b.pr && j.client !== b.client && (lastServed.get(j.client) ?? 0) < (lastServed.get(b.client) ?? 0)) bi = i
  }
  return bi
}
function tpump(): void {
  for (;;) {
    for (let i = tqueue.length - 1; i >= 0; i--) if (tqueue[i].gone || !tqueue[i].alive()) tqueue.splice(i, 1)   // 接続が切れた要求は計算せずに捨てる
    if (!tqueue.length) return
    const free = slots.filter(s => !s.job); if (!free.length) return
    const bi = pickNext(); if (bi < 0) return
    const j = tqueue.splice(bi, 1)[0]
    // 同じ DB を最後に計算した worker があればそれへ（その worker の SQLite・xtiles の写しが温まっている）
    const s = free.find(x => x.lastDb === j.db) || free.find(x => !x.lastDb) || free[0]
    run(s, j)
  }
}
function run(s: Slot, j: TJob): void {
  const tw = Date.now() - j.t0; s.job = j; j.slot = s; s.lastDb = j.db; j.preempted = false; Atomics.store(s.cancel, 0, 0)   /* 旗は走っている要求の分だけ（戻した要求の番号が残っていると、やり直しがすぐ止まる） */
  lastServed.set(j.client, ++served)
  const budget = j.pr === BG ? BG_MS : OP_MS
  const t1 = Date.now(); j.t1 = t1; j.tick = setInterval(() => console.log(`[travworker ${s.idx}] ${j.op} を計算中 ${Math.round((Date.now() - t1) / 1000)} s（${j.gone ? '取り消し済み' : j.preempted ? '止めて戻す途中' : '待たれている'}、列に ${tqueue.length} 本）`), 30_000)
  j.watch = budget > 0 ? setTimeout(() => { if (s.job === j) killWorker(s, `${j.op} が上限 ${budget} ms＋猶予 ${GRACE_MS} ms を過ぎても止まらない`) }, budget + GRACE_MS) : null
  new Promise<any>((resolve, reject) => { s.pending.set(j.id, { resolve, reject }); workerOf(s).postMessage({ id: j.id, op: j.op, q: j.q, budget }) })
    .then(m => { if (m.status === 499 && j.preempted && !j.gone) { console.log(`[travworker ${s.idx}] ${j.op}（${j.pr === BG ? '後回し' : '重い要求'}）を止めて列に戻した（${j.npre} 回目、計算 ${m.ms} ms）`); tqueue.push(j); return }
      j.done(m.status, m.body); if (m.status === 499) console.log(`[travworker ${s.idx}] ${j.op} 取り消し（待ち ${tw} ms 計算 ${m.ms} ms で止めた）`); else if (m.status === 503) console.log(`[travworker ${s.idx}] ${j.op} 上限 ${budget} ms で止めた（待ち ${tw} ms 計算 ${m.ms} ms）`); else if (tw + (m.ms || 0) > 2000) console.log(`[travworker ${s.idx}] ${j.op} 待ち ${tw} ms 計算 ${m.ms} ms`) })
    .catch(e => j.fail(e))
    .finally(() => { if (j.watch) clearTimeout(j.watch); if (j.gwatch) clearTimeout(j.gwatch); if (j.tick) clearInterval(j.tick); if (s.job === j) s.job = null; tpump() })
}
function clientOfRes(res: Response): string { return String((res.locals as any)?.client || (res.req as any)?.socket?.remoteAddress || '?') }
function enqueue(j: TJob): void { tqueue.push(j); maybePreempt(j); tpump() }

// demo-workers: routeWorker.ts の中では Linear の worker を持たない。計算はメインに頼む（proxy）
type Proxy = (op: string, q: Record<string, any>) => Promise<{ status: number; json: any }>
let proxy: Proxy | null = null
export function setCallTravProxy(p: Proxy): void { proxy = p }
// 11-27: worker の本文は文字列か、バイト列（塩基の段の Rust 版。postMessage で Uint8Array になる）
const asBody = (b: string | Uint8Array): string | Buffer => (typeof b === 'string' ? b : Buffer.isBuffer(b) ? b : Buffer.from(b.buffer, b.byteOffset, b.byteLength))
const bodyText = (b: string | Uint8Array): string => (typeof b === 'string' ? b : asBody(b).toString('utf8'))
export function sendTrav(res: Response, op: string, q: Record<string, any>): void {
  if (proxy) { proxy(op, q).then(r => { if (!(res.writableEnded || res.destroyed)) res.status(r.status).json(r.json) }); return }
  if (!USE_WORKER) { const r = runTravOp(op, q); if (r.json && (typeof r.json.__raw === 'string' || r.json.__raw instanceof Uint8Array)) res.status(r.status).type('application/json').send(asBody(r.json.__raw)); else res.status(r.status).json(r.json); return }
  const j: TJob = { id: nextId++, op, q, client: clientOfRes(res), db: String(q?.db || ''), gone: false, t0: Date.now(), pr: prOf(op, q), alive: () => !res.destroyed,
    done: (st, body) => { if (!(res.writableEnded || res.destroyed)) res.status(st).type('application/json').send(asBody(body)) },
    fail: e => { if (!res.headersSent) res.status(503).json({ error: String((e as any)?.message ?? e), timeout: true, op }) } }
  res.on('close', () => { if (res.writableEnded) return; j.gone = true
    const s = j.slot; if (s && s.job === j) { Atomics.store(s.cancel, 0, j.id); j.gwatch = setTimeout(() => { if (s.job === j) killWorker(s, `取り消した ${j.op} が ${GRACE_MS} ms のうちに止まらない`) }, GRACE_MS) } })
  enqueue(j)
}

/** worker の計算を Promise で受ける（11-25: 別の API の中で Traversals の計算を使う。/api/node_paths?ori=1）。列の順番は sendTrav と同じ */
export function callTrav(op: string, q: Record<string, any>, client = 'internal'): Promise<{ status: number; json: any }> {
  if (proxy) return proxy(op, q)
  if (!USE_WORKER) { const r = runTravOp(op, q); return Promise.resolve(r.json && (typeof r.json.__raw === 'string' || r.json.__raw instanceof Uint8Array) ? { status: r.status, json: JSON.parse(bodyText(r.json.__raw)) } : r) }
  return new Promise(resolve => {
    const j: TJob = { id: nextId++, op, q, client, db: String(q?.db || ''), gone: false, t0: Date.now(), pr: prOf(op, q), alive: () => true,
      done: (st, body) => { try { resolve({ status: st, json: JSON.parse(bodyText(body)) }) } catch (e) { resolve({ status: 500, json: { error: String(e) } }) } },
      fail: e => resolve({ status: 503, json: { error: String((e as any)?.message ?? e), timeout: true } }) }
    enqueue(j)
  })
}

/** demo-workers: Traversals の worker の isolate のメモリ（/api/admin/mem） */
export function travMem(gc = false): Promise<any[]> { return Promise.all(slots.map(s => askMem(s.w, 'trav' + s.idx, 3000, gc))) }
export function travStats() { return { workers: slots.length, reserve: RESERVE, heavy: slots.filter(s => s.job && heavy(s.job)).length, alive: slots.filter(s => s.w).length, busy: slots.filter(s => s.job).length, queued: tqueue.length, restarts: slots.reduce((a, s) => a + s.restarts, 0) } }

/** 起動時に worker を立てておく（初回の要求で ts-node の読み込みを待たないように） */
export function warmTrav(): void { if (USE_WORKER) for (const s of slots) workerOf(s) }
for (let i = 0; i < N_WORKERS; i++) slotAt(i)
