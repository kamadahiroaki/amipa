// Traversals の計算を走らせる worker（11-04）。メインは要求を投げて JSON の文字列を受け取り、そのまま返すだけ（パースも生成もしない）。
//   .trav の大きな配列は SharedArrayBuffer でメインの台帳と共有する（demo-workers、11-26）。worker は AMIPA_TRAV_WORKERS 本
//   11-12: 画面が取り消した要求は、共有の旗（travCancel.ts）で計算の途中で止める
//   11-26: 要求ごとの時間の上限（budget, ms）を受け取り、検査点で過ぎていたら 503 で返す
import { parentPort, workerData } from 'worker_threads'
import { runTravOp } from './travOps'
import { isolateMem } from './isolateMem'
import { travMemReport } from './trav'
import { setCancelBuffer, beginJob, endJob } from './travCancel'
import { initSharedWorker, takeEvict } from './sharedState'

if (workerData?.cancel) setCancelBuffer(workerData.cancel as SharedArrayBuffer)
initSharedWorker(workerData?.shared)   // demo-workers: DB ごとの大きな配列はメインの台帳と共有する（sharedState.ts）
parentPort!.on('message', (m: { id: number; op: string; q: any; budget?: number }) => {
  if (takeEvict(m)) return   // 台帳がこの DB を捨てた: この worker の Trav も捨てる
  if ((m as any).__mem) { parentPort!.postMessage({ __mem: (m as any).__mem, mem: isolateMem({ gc: !!(m as any).gc, kind: 'trav', trav: travMemReport() }) }); return }   // demo-workers: /api/admin/mem
  const t0 = Date.now(); beginJob(m.id, m.budget || 0); let r
  try { r = runTravOp(m.op, m.q) } finally { endJob() }
  let body: string | Uint8Array; let status = r.status
  try { body = r.json && (typeof r.json.__raw === 'string' || r.json.__raw instanceof Uint8Array) ? r.json.__raw : JSON.stringify(r.json) } catch (e) { body = JSON.stringify({ error: String(e) }); status = 500 }   // __raw＝前計算の JSON の文字列（11-25）。11-27: バイト列のこともある（塩基の段の Rust 版）
  parentPort!.postMessage({ id: m.id, status, body, ms: Date.now() - t0 })
})
