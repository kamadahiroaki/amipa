// demo-workers（11-26）: メイン側。同期に DB を引く GET の API を routeWorker.ts（AMIPA_ROUTE_WORKERS 本、既定 0＝今までどおりメインで）へ渡す。
//   渡すのは ROUTED に挙げた経路だけ。外すもの: すでに worker へ渡している経路（/nodes・/edges・/nodes_grid・Linear・リボン）、子プロセスを起こす経路
//   （/expand_node・/read_alignments・/read_search・/prewarm）、メインの状態を見る経路（/fetch_progress・/admin）、
//   /stats は渡す（DB を開く最初の 1 回が cold で 3.4 s、負荷試験でメインを止めた唯一の経路だった）。開いたときの先読み（AMIPA_PREWARM_ON_OPEN）はメインで起こし、worker では起こさない
//   流して返す経路（/trav/gff・/export/*）、書き込み（POST）
//   列は 1 本。空いた worker へ、利用者ごとに順番に渡す。順番待ちのうちに接続が切れた要求は渡さない。走っている要求の取り消しは worker に伝える
//   （同期の問い合わせは途中で止まらないが、応答は捨てる）
import { Worker } from 'worker_threads'
import path from 'path'
import type { Request, Response, NextFunction } from 'express'
import { attachWorker } from './sharedState'
import { callTrav } from './travClient'
import { askMem, takeMemReply } from './workerMem'
import { startPrewarm, PREWARM_ON_OPEN } from './prewarm'

const N = (() => { const v = Number(process.env.AMIPA_ROUTE_WORKERS); return Number.isFinite(v) && v >= 0 ? Math.floor(v) : 0 })()
const HEAP_MB = Number(process.env.AMIPA_WORKER_HEAP_MB) || 0
export const ROUTED = /^\/(stats|node_paths|edge_info|leaf_bases|leaf_seq|gene_features|gene_exons|node_features|variant_track|annot_dicts|ref_contigs|path_groups|ctg_path|node_info|nodes_by_name|node_sequence|search|goto|segnames|segids|node_count|node_counts|pick_layer|flood|max_coverage|max_hb|max_mult|graph\/ancestors|dbinfo|trav\/(ann|genecopies|insann|insann\/allele|insann\/seq))$/
interface Job { id: number; req: Request; res: Response; client: string; gone: boolean; t0: number }
interface Slot { idx: number; w: Worker | null; job: Job | null; detach?: () => void; restarts: number }
const slots: Slot[] = []
const queue: Job[] = []
const lastServed = new Map<string, number>(); let servedSeq = 0; let nextId = 1

function workerOf(s: Slot): Worker {
  if (s.w) return s.w
  const isTs = __filename.endsWith('.ts')
  const sh = attachWorker()
  const w = new Worker(path.join(__dirname, isTs ? 'routeWorker.ts' : 'routeWorker.js'), {
    execArgv: isTs ? ['-r', 'ts-node/register/transpile-only'] : [], workerData: { shared: sh.data, slot: s.idx }, transferList: [sh.port],
    env: { ...process.env, AMIPA_PREWARM_ON_OPEN: '0' },   // 先読みはメインが起こす（状態をメインの /api/prewarm が見る）
    ...(HEAP_MB > 0 ? { resourceLimits: { maxOldGenerationSizeMb: HEAP_MB } } : {}),
  })
  sh.bind(w); s.detach = sh.detach
  w.on('message', (m: any) => {
    if (takeMemReply(m)) return
    if (m.rpc === 'callTrav') { callTrav(m.op, m.q, 'route').then(v => { try { w.postMessage({ rpcReply: m.id, v }) } catch { /* */ } }); return }
    const j = s.job; if (!j || j.id !== m.id) return
    s.job = null
    if (!j.gone && !j.res.writableEnded && !j.res.destroyed) {
      j.res.status(m.status); for (const [k, v] of Object.entries(m.headers || {})) { try { j.res.setHeader(k, v as any) } catch { /* */ } }
      j.res.end(Buffer.from(m.body as ArrayBuffer))
    }
    pump()
  })
  w.on('error', e => console.error(`[routeworker ${s.idx}] error:`, e))
  w.on('exit', code => {
    console.error(`[routeworker ${s.idx}] exit ${code}`); if (s.w === w) { s.w = null; s.restarts++; s.detach?.() }
    const j = s.job; s.job = null; if (j && !j.res.headersSent) j.res.status(503).json({ error: 'route worker exited ' + code })
    pump()
  })
  s.w = w; return w
}
function pump(): void {
  for (;;) {
    for (let i = queue.length - 1; i >= 0; i--) if (queue[i].gone || queue[i].res.destroyed) queue.splice(i, 1)
    if (!queue.length) return
    const s = slots.find(x => !x.job); if (!s) return
    let bi = 0
    for (let i = 1; i < queue.length; i++) { const c = queue[i].client; if (c !== queue[bi].client && (lastServed.get(c) ?? 0) < (lastServed.get(queue[bi].client) ?? 0)) bi = i }
    const j = queue.splice(bi, 1)[0]; lastServed.set(j.client, ++servedSeq)
    s.job = j
    const ae = String(j.req.headers['accept-encoding'] || '')
    workerOf(s).postMessage({ req: { id: j.id, url: j.req.originalUrl.replace(/^\/api/, '/api'), headers: { host: String(j.req.headers.host || '') }, client: j.client, gzip: /(^|,)\s*(gzip|\*)\s*(;|,|$)/.test(ae) } })
  }
}
/** express の middleware。渡す経路ならここで受け、渡さないなら next() */
export function routeOffload(req: Request, res: Response, next: NextFunction): void {
  if (!N || req.method !== 'GET' || !ROUTED.test(req.path)) { next(); return }
  if (req.path === '/stats' && PREWARM_ON_OPEN && req.query.db) { try { startPrewarm(String(req.query.db)) } catch { /* 温めは失敗しても本処理に影響させない */ } }
  const j: Job = { id: nextId++, req, res, client: String((res.locals as any)?.client || ''), gone: false, t0: Date.now() }
  res.on('close', () => { if (res.writableEnded) return; j.gone = true; const s = slots.find(x => x.job === j); if (s?.w) { try { s.w.postMessage({ cancel: j.id }) } catch { /* */ } } })
  queue.push(j); pump()
}
export function routeStats() { return { workers: slots.length, alive: slots.filter(s => s.w).length, busy: slots.filter(s => s.job).length, queued: queue.length, restarts: slots.reduce((a, s) => a + s.restarts, 0) } }
export function routeMem(gc = false): Promise<any[]> { return Promise.all(slots.map(s => askMem(s.w, 'route' + s.idx, 3000, gc))) }
export function warmRoute(): void { for (const s of slots) workerOf(s) }
for (let i = 0; i < N; i++) slots.push({ idx: i, w: null, job: null, restarts: 0 })
