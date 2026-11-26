// demo-workers（11-26）: DB ごとの大きな配列（.trav の x_of_dense・kind・bp、distill の id_map・s_bp など）を、worker の間で 1 つだけ持つ。
//
//   以前は Linear の worker が 1 本で、配列（ヒト v2 で x_of_dense＋kind＋bp ≈ 1.2 GB）をその worker が持っていた。worker を増やすと
//   本数ぶん写しができるので増やせなかった。ここでは配列を SharedArrayBuffer に置き、メインスレッドの台帳（registry）が DB ごとに 1 つだけ覚える。
//
//   ・worker は配列が要るとき、台帳に同期で問い合わせる（MessagePort に要求を書き、Atomics.wait で待ち、receiveMessageOnPort で返事を読む）。
//     計算は同期のまま書けるので、trav.ts の呼び手を変えなくてよい
//   ・台帳に無ければ、問い合わせた worker が自分で読んで（SharedArrayBuffer に直接）台帳に納める。読んでいる最中に別の worker が同じ物を
//     問い合わせたら「待て」を返し、納まるのを待たせる（同じ物を 2 回読まない）
//   ・台帳は DB ごとの使った時刻を覚え、合計が AMIPA_SHARED_MB を超えたら、しばらく使っていない DB から捨てる。捨てるときは全 worker に
//     その DB の状態（Trav・distill の写し）を捨てさせる。走っている計算が握っている配列は、終わるまで GC されない（壊れはしない）
//   ・メインスレッドで呼ばれたとき（AMIPA_TRAV_WORKER=0 や route.ts の一部）は、台帳を直接引く
//
//   台帳が無い（worker が 1 本で台帳に繋がっていない等）ときは、その場で読むだけ（以前と同じ）
import { MessageChannel, MessagePort, receiveMessageOnPort, isMainThread, type Worker } from 'worker_threads'

export interface SharedMeta { [k: string]: number | string | boolean | null }
export interface SharedEntry { sab: SharedArrayBuffer; meta: SharedMeta }
type Make = (alloc: (bytes: number) => SharedArrayBuffer) => SharedEntry | null

const BUDGET = (() => { const v = Number(process.env.AMIPA_SHARED_MB); return Number.isFinite(v) && v > 0 ? v * 1e6 : 0 })()   // 0 = 上限なし

// ---------------- メインスレッド: 台帳 ----------------
interface RegEntry { key: string; group: string; sab: SharedArrayBuffer; meta: SharedMeta; bytes: number }
const reg = new Map<string, RegEntry>()
const groupUsed = new Map<string, number>()      // group（DB）→ 最後に使った時刻
const loading = new Map<string, { by: number; t0: number }>()
const evictHooks: ((group: string) => void)[] = []
const ports: { idx: number; port: MessagePort; notify: Int32Array; w?: Worker }[] = []
let evictedCount = 0
let nextIdx = 1

/** 台帳から捨てたときに呼ぶ（メインスレッドの状態を捨てる）。worker には w.postMessage({ __evict }) が届く */
export function onEvict(f: (group: string) => void): void { evictHooks.push(f) }

function touch(group: string): void { groupUsed.set(group, Date.now()) }
function regBytes(): number { let s = 0; for (const e of reg.values()) s += e.bytes; return s }
function enforce(keep: string): void {
  if (!BUDGET) return
  while (regBytes() > BUDGET) {
    let victim = ''; let oldest = Infinity
    for (const [g, t] of groupUsed) { if (g === keep) continue; if ([...reg.values()].some(e => e.group === g) && t < oldest) { oldest = t; victim = g } }
    if (!victim) return
    const freed = [...reg.values()].filter(e => e.group === victim).reduce((a, e) => a + e.bytes, 0)
    for (const [k, e] of [...reg]) if (e.group === victim) reg.delete(k)
    groupUsed.delete(victim); evictedCount++
    console.log(`[shared] ${victim} を捨てた（${(freed / 1e6).toFixed(0)} MB、上限 ${(BUDGET / 1e6).toFixed(0)} MB）`)
    for (const f of evictHooks) { try { f(victim) } catch { /* */ } }
    for (const p of ports) { try { p.w?.postMessage({ __evict: victim }) } catch { /* */ } }
  }
}
function put(key: string, group: string, sab: SharedArrayBuffer, meta: SharedMeta): void {
  reg.set(key, { key, group, sab, meta, bytes: sab.byteLength }); loading.delete(key); touch(group); enforce(group)
}
function answer(idx: number, m: any): any {
  if (m.get) {
    const e = reg.get(m.get); if (e) { touch(e.group); return { sab: e.sab, meta: e.meta } }
    const l = loading.get(m.get)
    if (l && l.by !== idx && Date.now() - l.t0 < 600_000) return { wait: true }
    loading.set(m.get, { by: idx, t0: Date.now() }); return { miss: true }
  }
  if (m.put) { put(m.put, m.group, m.sab, m.meta || {}); return null }
  if (m.fail) { loading.delete(m.fail); return null }
  return null
}

/** worker を作るときに呼ぶ。返り値の workerData（port を含む）を worker に渡し、port を transferList に入れる */
export function attachWorker(): { data: { port: MessagePort; notify: SharedArrayBuffer; idx: number }; port: MessagePort; bind: (w: Worker) => void; detach: () => void } {
  const ch = new MessageChannel(); const nb = new SharedArrayBuffer(4); const notify = new Int32Array(nb); const idx = nextIdx++
  const ent: { idx: number; port: MessagePort; notify: Int32Array; w?: Worker } = { idx, port: ch.port1, notify }
  ch.port1.on('message', (m: any) => {
    const r = answer(idx, m)
    if (r) { ch.port1.postMessage(r); Atomics.store(notify, 0, 1); Atomics.notify(notify, 0) }
  })
  ch.port1.unref()
  ports.push(ent)
  return { data: { port: ch.port2, notify: nb, idx }, port: ch.port2, bind: (w: Worker) => { ent.w = w },
    detach: () => { const i = ports.indexOf(ent); if (i >= 0) ports.splice(i, 1); for (const [k, l] of [...loading]) if (l.by === idx) loading.delete(k); try { ch.port1.close() } catch { /* */ } } }
}

export function sharedStats(): Record<string, unknown> {
  const byGroup: Record<string, number> = {}; for (const e of reg.values()) byGroup[e.group] = (byGroup[e.group] || 0) + e.bytes
  return { budgetMB: BUDGET / 1e6, totalMB: Math.round(regBytes() / 1e6), groups: Object.fromEntries(Object.entries(byGroup).map(([g, b]) => [g, Math.round(b / 1e6)])), evicted: evictedCount, workers: ports.length }
}

// ---------------- worker の側 ----------------
let wport: MessagePort | null = null; let wnotify: Int32Array | null = null
const sleeper = new Int32Array(new SharedArrayBuffer(4))
/** worker の入口で呼ぶ（workerData.shared を渡す） */
export function initSharedWorker(d: { port: MessagePort; notify: SharedArrayBuffer } | undefined): void {
  if (!d) return; wport = d.port; wnotify = new Int32Array(d.notify)
}
function ask(m: any): any {
  if (!wport || !wnotify) return null
  Atomics.store(wnotify, 0, 0); wport.postMessage(m)
  if (m.put || m.fail) return null
  for (let k = 0; k < 600; k++) {   // メインが別の同期処理で塞がっていると返事が遅れる。最長 10 分
    Atomics.wait(wnotify, 0, 0, 1000)
    const r = receiveMessageOnPort(wport); if (r) return r.message
  }
  return null
}

/**
 * key（DB の中で一意）の配列を返す。台帳にあればそれを、無ければ make で作って台帳に納める。
 * make は alloc(bytes) で SharedArrayBuffer を取り、中身を書いて { sab, meta } を返す（読めなければ null）。
 * group は DB の名前（捨てる単位）
 */
export function sharedArray(key: string, group: string, make: Make): SharedEntry | null {
  const alloc = (n: number) => new SharedArrayBuffer(n)
  if (isMainThread) {
    const e = reg.get(key); if (e) { touch(group); return { sab: e.sab, meta: e.meta } }
    const r = make(alloc); if (r) put(key, group, r.sab, r.meta); return r
  }
  if (!wport) return make(alloc)
  for (let tries = 0; tries < 6000; tries++) {
    const a = ask({ get: key })
    if (!a) return make(alloc)                               // 台帳と話せない: 自分で読む
    if (a.sab) return { sab: a.sab, meta: a.meta || {} }
    if (a.miss) {
      let r: SharedEntry | null = null
      try { r = make(alloc) } catch (e) { ask({ fail: key }); throw e }
      if (r) ask({ put: key, group, sab: r.sab, meta: r.meta }); else ask({ fail: key })
      return r
    }
    Atomics.wait(sleeper, 0, 0, 100)                          // 別の worker が読んでいる: 少し待って問い直す
  }
  return make(alloc)
}

/** worker の parentPort の 'message' の先頭で呼ぶ。__evict なら hooks を呼んで true */
export function takeEvict(m: any): boolean {
  if (!m || !m.__evict) return false
  for (const f of evictHooks) { try { f(String(m.__evict)) } catch { /* */ } }
  return true
}
