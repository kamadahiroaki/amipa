// demo-workers（11-26）: worker に isolateMem を問い合わせる共通の手続き。worker が計算中ならその計算が終わるまで返らないので、待つのは timeoutMs まで
import type { Worker } from 'worker_threads'
let seq = 1
const waiters = new Map<number, (v: any) => void>()
/** worker の 'message' の先頭で呼ぶ。__mem の返事なら受け取って true（呼び手はそれ以上処理しない） */
export function takeMemReply(m: any): boolean {
  if (!m || !m.__mem) return false
  const f = waiters.get(m.__mem); if (f) { waiters.delete(m.__mem); f(m.mem) }
  return true
}
export function askMem(w: Worker | null | undefined, label: string, timeoutMs = 3000, gc = false): Promise<any> {
  if (!w) return Promise.resolve({ label, absent: true })
  const id = seq++
  return new Promise(resolve => {
    const t = setTimeout(() => { waiters.delete(id); resolve({ label, busy: true }) }, timeoutMs)
    waiters.set(id, v => { clearTimeout(t); resolve({ label, ...v }) })
    try { w.postMessage({ __mem: id, gc }) } catch (e) { clearTimeout(t); waiters.delete(id); resolve({ label, error: String(e) }) }
  })
}
