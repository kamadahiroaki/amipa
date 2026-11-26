// demo-workers（11-26）: isolate（メインと各 worker）ごとのメモリの内訳。/api/admin/mem が集める。
//   process.memoryUsage() は worker の中では heap・external・arrayBuffers がその isolate の値、rss はプロセス全体（同じ値）。
//   SQLite のページキャッシュ（malloc）は数に入らないので、rss − Σ(heapTotal + external) の残りに出る
import v8 from 'v8'
import { openDbReport } from './db'
import { distillMemReport } from './distill'

export function isolateMem(extra?: Record<string, unknown>): Record<string, unknown> {
  // node を --expose-gc で起動していれば、測る前に GC して「生きている」大きさにする（死んだ ArrayBuffer も回収されるまで RSS に残るので、両方を見る）
  if ((extra as any)?.gc && typeof (globalThis as any).gc === 'function') { try { (globalThis as any).gc() } catch { /* */ } }
  const m = process.memoryUsage(); const h = v8.getHeapStatistics()
  return { heapUsed: m.heapUsed, heapTotal: m.heapTotal, external: m.external, arrayBuffers: m.arrayBuffers, heapLimit: h.heap_size_limit,
    dbs: openDbReport(), distill: distillMemReport(), ...(extra || {}) }
}
