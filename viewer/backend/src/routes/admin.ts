// demo-workers（11-26）: 配信の内側の様子（メモリの内訳・列の長さ・イベントループの遅れ）。負荷試験と運用の監視用。
//   既定では閉じている（AMIPA_ADMIN=1 で開く）。外に見せる配信では開かないか、逆プロキシで /api/admin を塞ぐ
import { Router } from 'express'
import fs from 'fs'
import { monitorEventLoopDelay } from 'perf_hooks'
import { isolateMem } from '../isolateMem'
import { poolMem, poolStats } from '../workerPool'
import { travMem, travStats } from '../travClient'
import { bgMem, bgStats } from '../bgClient'
import { pyRunnerStatus } from '../pyRunner'
import { travMemReport } from '../trav'
import { admissionStats } from '../admission'
import { sharedStats } from '../sharedState'
import { routeStats, routeMem } from '../routeClient'

export const adminRouter = Router()
const OPEN = process.env.AMIPA_ADMIN === '1'
const eld = monitorEventLoopDelay({ resolution: 10 }); eld.enable()

function procStatus(pid: number | 'self'): Record<string, number | string> {
  const o: Record<string, number | string> = {}
  try {
    for (const l of fs.readFileSync(`/proc/${pid}/status`, 'utf8').split('\n')) {
      const m = /^(VmRSS|VmHWM|VmSize|VmPeak|Threads|RssAnon|RssFile|RssShmem):\s+(\d+)/.exec(l); if (m) o[m[1]] = Number(m[2]) * (m[1] === 'Threads' ? 1 : 1024)
    }
    o.cmd = fs.readFileSync(`/proc/${pid}/cmdline`, 'utf8').split('\0').slice(0, 3).join(' ').slice(0, 120)
  } catch { /* 消えた */ }
  return o
}
function childPids(pid: number): number[] {
  const out: number[] = []
  try { for (const t of fs.readdirSync(`/proc/${pid}/task`)) { try { for (const c of fs.readFileSync(`/proc/${pid}/task/${t}/children`, 'utf8').trim().split(/\s+/)) if (c) out.push(Number(c)) } catch { /* */ } } } catch { /* */ }
  return out
}
function descendants(pid: number): number[] { const out: number[] = []; const st = [pid]; while (st.length) { const p = st.pop()!; for (const c of childPids(p)) { out.push(c); st.push(c) } } return out }

adminRouter.use('/admin', (req, res, next) => { if (!OPEN) { res.status(404).json({ error: 'admin is closed (AMIPA_ADMIN=1)' }); return } next() })
adminRouter.get('/admin/stats', (_req, res) => {
  res.json({ t: Date.now(), proc: procStatus('self'), pools: { db: poolStats(), trav: travStats(), bg: bgStats(), route: routeStats(), py: pyRunnerStatus() }, admission: admissionStats(), shared: sharedStats(),
    eventLoop: { p50: eld.percentile(50) / 1e6, p99: eld.percentile(99) / 1e6, max: eld.max / 1e6 } })
  if (_req.query.reset === '1') eld.reset()
})
adminRouter.get('/admin/mem', async (req, res) => {
  const gc = req.query.gc === '1'
  const kids: Record<string, any>[] = descendants(process.pid).map(p => ({ pid: p, ...procStatus(p) }))
  const isolates = [isolateMem({ gc, kind: 'main', trav: travMemReport() }), ...(await poolMem(gc)), ...(await travMem(gc)), ...(await bgMem(gc)), ...(await routeMem(gc))]
  if (gc) await new Promise(r => setTimeout(r, 500))
  res.json({ t: Date.now(), gc, shared: sharedStats(), proc: procStatus('self'), children: kids, childRss: kids.reduce((a, k) => a + (Number(k.VmRSS) || 0), 0), childVm: kids.reduce((a, k) => a + (Number(k.VmSize) || 0), 0), isolates })
})
