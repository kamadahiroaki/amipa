// メイン側: Traversals の要求を travWorker に渡す（11-04）。AMIPA_TRAV_WORKER=0 ならメインでそのまま計算する（切り分け用）。
//   worker が落ちたら待っていた要求には 500 を返し、次の要求で作り直す
import { Worker } from 'worker_threads'
import path from 'path'
import type { Response } from 'express'
import { runTravOp } from './travOps'
import { askMem, takeMemReply } from './workerMem'

const USE_WORKER = (process.env.AMIPA_TRAV_WORKER ?? '1') !== '0'
let w: Worker | null = null; let nextId = 1
// 11-12: 実行中の要求の取り消し旗（travCancel.ts）。取り消された要求の番号を書くと、worker の重い繰り返しが次の検査点で抜ける
const cancelBuf = new SharedArrayBuffer(4); const cancelFlag = new Int32Array(cancelBuf); let running = 0
const pending = new Map<number, { resolve: (m: any) => void; reject: (e: unknown) => void }>()

function worker(): Worker {
  if (w) return w
  const isTs = __filename.endsWith('.ts')
  const nw = new Worker(path.join(__dirname, isTs ? 'travWorker.ts' : 'travWorker.js'), { execArgv: isTs ? ['-r', 'ts-node/register/transpile-only'] : [], workerData: { cancel: cancelBuf } })
  nw.on('message', (m: any) => { if (takeMemReply(m)) return; const p = pending.get(m.id); if (p) { pending.delete(m.id); p.resolve(m) } })
  nw.on('error', e => console.error('[travworker] error:', e))
  nw.on('exit', code => { console.error(`[travworker] exit ${code}`); if (w === nw) w = null; const why = killReason || ('trav worker exited ' + code); killReason = ''; for (const p of pending.values()) p.reject(new Error(why)); pending.clear() })
  w = nw; return nw
}
// 11-26（v2-bugs）: 要求ごとの時間の上限。worker は検査点（checkCancel）で上限を見て 503 を返す。検査点の無い所（SQL の .all() の中など）で
//   止まらないとき、または画面が取り消したのに猶予の間に止まらないときは、worker を作り直す（代償は .trav の読み直し 2〜5 秒）。
//   以前は上限が無く、ヒト v2 の遺伝子の密度が 900 秒を超えて返らず、その間は後ろの Traversals の要求が全部待った
const envMs = (k: string, d: number) => { const v = Number(process.env[k]); return Number.isFinite(v) && v >= 0 ? v : d }
export const OP_MS = envMs('AMIPA_TRAV_OP_MS', 120_000)        // 通常の要求（0 で上限なし）
export const BG_MS = envMs('AMIPA_TRAV_BG_MS', 120_000)        // 後回しの要求（pri=bg: 全体表示の範囲・原子の集計・遺伝子の密度など）。60 s では worker を作り直した直後（cold）の全体表示の範囲が収まらなかった
const GRACE_MS = envMs('AMIPA_TRAV_GRACE_MS', 15_000)          // 上限・取り消しの後、検査点で止まるのを待つ猶予
let killReason = ''
function killWorker(reason: string): void {
  const cw = w; if (!cw) return
  console.error(`[travworker] 作り直す: ${reason}`); killReason = reason; w = null
  cw.terminate().catch(() => { /* すでに死んでいる */ })
}

// 11-11: 要求をメイン側の列に溜め、worker へは 1 本ずつ渡す。以前は届いた順に worker へ投げていたので、全体図の山（locate・小さく速い）が
//   行・遺伝子・リードなどの重い要求の後ろで数十秒待った。軽い要求を先に回し、接続が切れた要求（画面が範囲を変えて取り消した fetch）は計算せずに捨てる
// 11-12: locate（グラフ連動）は範囲の行（range）より後に。初回のスーパーノードの引きが重く、範囲の表示が後ろで待った
const PRIO: Record<string, number> = { root: 0, chroms: 0, atoms: 0, nodes: 1, nleaf: 1, readname: 0, refx: 1, findgene: 1, locate: 1, nodeori: 1, range: 2, path: 2 }   // 無いものは 3
// 11-25（linear-fast）: 画面が全体図・後回しの要求に pri=bg を付ける（全体表示の範囲・原子の集計・参照の株の通過・遺伝子の密度）。それらは最後に回し、
//   From graph の locate（以前は 3＝範囲の後ろ）や狭い範囲を先にする。走り出した要求は取り消しの検査点（checkCancel）で止まる
const BG = 5
const prOf = (op: string, q: Record<string, any>) => (q && q.pri === 'bg' ? BG : (PRIO[op] ?? 3))
// 11-25（inspector）: 返し先を関数に（Express の応答に書く sendTrav と、Promise で受ける callTrav の両方から使う）
type TJob = { id: number; op: string; q: Record<string, any>; gone: boolean; t0: number; pr: number; alive: () => boolean; done: (status: number, body: string) => void; fail: (e: unknown) => void; watch?: ReturnType<typeof setTimeout> | null; gwatch?: ReturnType<typeof setTimeout> | null; preempted?: boolean; npre?: number; tick?: ReturnType<typeof setInterval>; t1?: number }
const tqueue: TJob[] = []; let tbusy = false; let runningJob: TJob | null = null
// 11-26（v2-bugs）: 後回しの要求（pri=bg）が走っている間に、画面の操作の要求（地点の go の refx・locate・狭い範囲など）が来たら、後回しの要求を検査点で止めて
//   列に戻す（後でやり直す）。以前は走り出した後回しの要求（ヒト v2 の遺伝子の密度は 900 秒超）が終わるまで、操作の要求も待った（煙試験 wl の go が
//   fetch failed＝Node の fetch の 300 秒の時間切れ）。同じ要求を戻すのは PREEMPT_MAX 回まで（それを超えたら最後まで走らせる＝必ず進む）
const PREEMPT_MAX = 3
function maybePreempt(nj: TJob): void {
  // 11-26: 後回しだけでなく、重い要求（pr 3 以上: 遺伝子・genelof・列など）も、操作の要求（pr 1 以下: 地点の refx・locate・nodes・nodeori・findgene など）が
  //   来て 2 秒以上走っていれば止めて戻す。inspector の node_paths（nodeori）が genelof の後ろで 893 s 待った（demo-2612b、.genex が古い）
  const r = runningJob; if (!r || r.preempted || (r.npre ?? 0) >= PREEMPT_MAX) return
  const ok = (r.pr === BG && nj.pr < BG) || (r.pr >= 3 && nj.pr <= 1 && Date.now() - (r.t1 ?? Date.now()) > 2000); if (!ok) return
  r.preempted = true; r.npre = (r.npre ?? 0) + 1; Atomics.store(cancelFlag, 0, r.id)
}
function tpump(): void {
  while (!tbusy && tqueue.length) {
    let bi = 0; for (let i = 1; i < tqueue.length; i++) if (tqueue[i].pr < tqueue[bi].pr) bi = i
    const j = tqueue.splice(bi, 1)[0]
    if (j.gone || !j.alive()) continue
    tbusy = true; const tw = Date.now() - j.t0; running = j.id; runningJob = j; j.preempted = false; Atomics.store(cancelFlag, 0, 0)   /* 旗は走っている要求の分だけ（戻した要求の番号が残っていると、やり直しがすぐ止まる） */
    const budget = j.pr === BG ? BG_MS : OP_MS
    const t1 = Date.now(); j.t1 = t1; j.tick = setInterval(() => console.log(`[travworker] ${j.op} を計算中 ${Math.round((Date.now() - t1) / 1000)} s（${j.gone ? '取り消し済み' : j.preempted ? '止めて戻す途中' : '待たれている'}、列に ${tqueue.length} 本）`), 30_000)
    j.watch = budget > 0 ? setTimeout(() => { if (running === j.id) killWorker(`${j.op} が上限 ${budget} ms＋猶予 ${GRACE_MS} ms を過ぎても止まらない`) }, budget + GRACE_MS) : null
    new Promise<any>((resolve, reject) => { pending.set(j.id, { resolve, reject }); worker().postMessage({ id: j.id, op: j.op, q: j.q, budget }) })
      .then(m => { if (m.status === 499 && j.preempted && !j.gone) { console.log(`[travworker] ${j.op}（${j.pr === BG ? '後回し' : '重い要求'}）を止めて列に戻した（${j.npre} 回目、計算 ${m.ms} ms）`); tqueue.push(j); return }
        j.done(m.status, m.body); if (m.status === 499) console.log(`[travworker] ${j.op} 取り消し（待ち ${tw} ms 計算 ${m.ms} ms で止めた）`); else if (m.status === 503) console.log(`[travworker] ${j.op} 上限 ${budget} ms で止めた（待ち ${tw} ms 計算 ${m.ms} ms）`); else if (tw + (m.ms || 0) > 2000) console.log(`[travworker] ${j.op} 待ち ${tw} ms 計算 ${m.ms} ms`) })
      .catch(e => j.fail(e))
      .finally(() => { if (j.watch) clearTimeout(j.watch); if (j.gwatch) clearTimeout(j.gwatch); if (j.tick) clearInterval(j.tick); tbusy = false; running = 0; runningJob = null; tpump() })
  }
}
export function sendTrav(res: Response, op: string, q: Record<string, any>): void {
  if (!USE_WORKER) { const r = runTravOp(op, q); if (r.json && typeof r.json.__raw === 'string') res.status(r.status).type('application/json').send(r.json.__raw); else res.status(r.status).json(r.json); return }
  const j: TJob = { id: nextId++, op, q, gone: false, t0: Date.now(), pr: prOf(op, q), alive: () => !res.destroyed,
    done: (st, body) => { if (!(res.writableEnded || res.destroyed)) res.status(st).type('application/json').send(body) },
    fail: e => { if (!res.headersSent) res.status(503).json({ error: String((e as any)?.message ?? e), timeout: true, op }) } }
  res.on('close', () => { if (res.writableEnded) return; j.gone = true
    if (running === j.id) { Atomics.store(cancelFlag, 0, j.id); j.gwatch = setTimeout(() => { if (running === j.id) killWorker(`取り消した ${j.op} が ${GRACE_MS} ms のうちに止まらない`) }, GRACE_MS) } })
  tqueue.push(j); maybePreempt(j); tpump()
}

/** worker の計算を Promise で受ける（11-25: 別の API の中で Traversals の計算を使う。/api/node_paths?ori=1）。列の順番は sendTrav と同じ */
export function callTrav(op: string, q: Record<string, any>): Promise<{ status: number; json: any }> {
  if (!USE_WORKER) { const r = runTravOp(op, q); return Promise.resolve(r.json && typeof r.json.__raw === 'string' ? { status: r.status, json: JSON.parse(r.json.__raw) } : r) }
  return new Promise(resolve => {
    const j: TJob = { id: nextId++, op, q, gone: false, t0: Date.now(), pr: prOf(op, q), alive: () => true,
      done: (st, body) => { try { resolve({ status: st, json: JSON.parse(body) }) } catch (e) { resolve({ status: 500, json: { error: String(e) } }) } },
      fail: e => resolve({ status: 503, json: { error: String((e as any)?.message ?? e), timeout: true } }) }
    tqueue.push(j); maybePreempt(j); tpump()
  })
}

/** demo-workers: Traversals の worker の isolate のメモリ（/api/admin/mem） */
export function travMem(): Promise<any[]> { return Promise.all([askMem(w, 'trav0')]) }
export function travStats() { return { workers: w ? 1 : 0, busy: tbusy ? 1 : 0, queued: tqueue.length } }

/** 起動時に worker を立てておく（初回の要求で ts-node の読み込みを待たないように） */
export function warmTrav(): void { if (USE_WORKER) worker() }
