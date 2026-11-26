// demo-workers（11-26）: メインスレッドで同期に DB を引いていた API（inspector の /node_paths・/edge_info・/leaf_bases・/gene_features など）を
//   worker で走らせる。メインは要求を渡して、返事（状態・ヘッダ・本文）をそのまま返すだけ（routeClient.ts）。
//
//   なぜ: better-sqlite3 は同期なので、メインで重い問い合わせ（ヒト v2 の cold で /node_paths 3.4 s）が走る間、全員のすべての要求
//   （グラフのタイルを worker へ渡すことも含む）が止まった。1 人で使うなら気にならないが、何人も同時に使う配信では、誰かの 1 回の操作が全員を止める。
//
//   仕組み: worker の中に同じ router を載せた express を持ち、渡された URL で app.handle を呼ぶ。応答は ServerResponse の write/end を
//   横取りして集める（ソケットは無い）。本文が 1 KB を超え、画面が gzip を受けるなら、ここで圧縮する（メインのイベントループで deflate しない）。
//   Linear の計算（callTrav）は worker の中から直接呼べない（Linear の worker はメインが持つ）ので、メインに頼む（RPC）
import { parentPort, workerData } from 'worker_threads'
import http from 'http'
import net from 'net'
import zlib from 'zlib'
import express from 'express'
import { initSharedWorker, takeEvict } from './sharedState'
import { setCallTravProxy } from './travClient'
import { isolateMem } from './isolateMem'
import { graphRouter } from './routes/graph'
import { statsRouter } from './routes/stats'
import { databasesRouter } from './routes/databases'
import { pathsRouter } from './routes/paths'
import { travRouter } from './routes/trav'
import { graphSelRouter } from './routes/graphsel'
import { exportRouter } from './routes/exportData'

initSharedWorker(workerData?.shared)
const app = express()
app.use('/api', graphRouter, statsRouter, databasesRouter, pathsRouter, travRouter, graphSelRouter, exportRouter)
app.use((_req, res) => { res.status(404).json({ error: 'not routed in route worker' }) })

// Linear の計算はメインに頼む
let rpcSeq = 1; const rpcWait = new Map<number, (v: any) => void>()
setCallTravProxy((op, q) => new Promise(resolve => { const id = rpcSeq++; rpcWait.set(id, resolve); parentPort!.postMessage({ rpc: 'callTrav', id, op, q }) }))

const live = new Map<number, http.ServerResponse>()
const GZIP_MIN = 1024
parentPort!.on('message', (m: any) => {
  if (takeEvict(m)) return
  if (m.__mem) { parentPort!.postMessage({ __mem: m.__mem, mem: isolateMem({ gc: !!m.gc, kind: 'route' }) }); return }
  if (m.rpcReply) { const f = rpcWait.get(m.rpcReply); if (f) { rpcWait.delete(m.rpcReply); f(m.v) } return }
  if (m.cancel) { const r = live.get(m.cancel); if (r) { live.delete(m.cancel); (r as any).destroyed = true; r.emit('close') } return }
  if (m.req) handle(m.req)
})

function handle(q: { id: number; url: string; headers: Record<string, string>; client: string; gzip: boolean }) {
  const t0 = Date.now()
  const sock = new net.Socket()
  const req = new http.IncomingMessage(sock); req.method = 'GET'; req.url = q.url; req.headers = q.headers
  const res = new http.ServerResponse(req)
  ;(res as any).locals = { client: q.client }
  live.set(q.id, res)
  const chunks: Buffer[] = []
  const push = (c: any, enc?: any) => { if (c == null) return; chunks.push(Buffer.isBuffer(c) ? c : Buffer.from(c, typeof enc === 'string' ? enc as BufferEncoding : 'utf8')) }
  let done = false
  // 応答を送ったかどうか（ソケットが無いので、Node の getter は常に偽のまま）。handler の res.headersSent・res.writableEnded の判定に効かせる
  Object.defineProperty(res, 'writableEnded', { get: () => done, configurable: true })
  Object.defineProperty(res, 'headersSent', { get: () => done, configurable: true })
  const finish = () => {
    if (done) return; done = true; live.delete(q.id)
    let body = Buffer.concat(chunks); const headers: Record<string, any> = { ...res.getHeaders() }
    delete headers['content-length']; delete headers['transfer-encoding']; delete headers['connection']
    if (q.gzip && body.length >= GZIP_MIN && !headers['content-encoding']) { body = zlib.gzipSync(body, { level: 1 }); headers['content-encoding'] = 'gzip'; headers['vary'] = 'Accept-Encoding' }
    const ab = body.buffer.slice(body.byteOffset, body.byteOffset + body.byteLength)
    parentPort!.postMessage({ id: q.id, status: res.statusCode, headers, body: ab, ms: Date.now() - t0 }, [ab as ArrayBuffer])
    res.emit('finish')
  }
  ;(res as any).write = (c: any, enc?: any, cb?: any) => { push(c, enc); if (typeof enc === 'function') enc(); else if (typeof cb === 'function') cb(); return true }
  ;(res as any).end = (c?: any, enc?: any, cb?: any) => { if (typeof c === 'function') { cb = c; c = null } push(c, enc); finish(); if (typeof enc === 'function') enc(); else if (typeof cb === 'function') cb(); return res }
  try {
    (app as any).handle(req, res, (err: unknown) => { if (!done) { res.statusCode = 500; res.setHeader('Content-Type', 'application/json'); (res as any).end(JSON.stringify({ error: String(err ?? 'not found') })) } })
  } catch (e) {
    if (!done) { res.statusCode = 500; res.setHeader('Content-Type', 'application/json'); (res as any).end(JSON.stringify({ error: String(e) })) }
  }
}
