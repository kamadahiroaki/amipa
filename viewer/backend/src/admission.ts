// demo-workers（11-26）: 複数の人が同時に使う配信で、1 人の重い操作が他の人を待たせないための入口の制御。
//
//   1. 利用者の見分け: 画面が付ける X-Amipa-Client（タブごとの乱数）。無ければ接続元の IP（逆プロキシの後ろなら AMIPA_TRUST_PROXY=1 で X-Forwarded-For）
//   2. 種類ごとの同時数の上限（1 利用者あたり）: 上限を超えた要求はすぐ 503（X-Amipa-Busy: 1、Retry-After）。画面はそれを見て間を空けてやり直す
//      （main.tsx の fetch の包み）。HTTP/1.1 のブラウザは 1 オリジンに 6 本までだが、HTTP/2 の逆プロキシの後ろでは数十本を同時に投げうる
//   3. 全体の列の上限: worker の列（DB・Traversals・背景）が長すぎるときも 503。列に積んでから待たせるより、早く断ってやり直させる方が、
//      取り消された要求が列に溜まらず、メモリも増えない
//   4. 計測: 経路ごとのメインスレッドの同期時間（better-sqlite3 は同期なので、これが他の要求を止めた時間）・断った数
//
//   AMIPA_ADMIT=0 なら 2・3 を行わない（数えるだけ）。既定は 1（AMIPA_PROFILE で変わる）
import type { Request, Response, NextFunction } from 'express'
import { poolStats } from './workerPool'

const envN = (k: string, d: number) => { const v = Number(process.env[k]); return Number.isFinite(v) && v >= 0 ? v : d }
const ON = (process.env.AMIPA_ADMIT ?? '1') !== '0'
const TRUST_PROXY = process.env.AMIPA_TRUST_PROXY === '1'

export type Kind = 'tile' | 'trav' | 'bg' | 'cmp' | 'py' | 'main'
/** 経路 → 種類（どの worker・資源を使うか） */
export function kindOf(p: string): Kind {
  if (/^\/(nodes|edges|nodes_grid)$/.test(p)) return 'tile'
  if (/^\/(trav\/|seq\/path$|bubble_msa\/ranges$)/.test(p)) return 'trav'
  if (/^\/(ribbon|cnv|route)$/.test(p)) return 'bg'
  if (p === '/compare') return 'cmp'
  if (/^\/(bubble_msa|walks\/msa|expand_node|read_alignments)/.test(p)) return 'py'
  return 'main'
}
// 1 利用者あたりの同時数の上限（種類ごと）。0 は無制限
//   ブラウザの HTTP/1.1 は 1 オリジン 6 本までだが、取り消した要求の接続が閉じたことをサーバが知る前に次の要求が届くので、数え方の上では 6 を超える
//   （負荷試験で Linear が 1 人 8 本に達し、8 本の上限で断った）。上限は HTTP/2 で数十本を一度に投げられたときの歯止めとして、それより上に置く
const PER_CLIENT: Record<Kind, number> = {
  tile: envN('AMIPA_CLIENT_TILE_MAX', 24), trav: envN('AMIPA_CLIENT_TRAV_MAX', 16), bg: envN('AMIPA_CLIENT_BG_MAX', 6),
  cmp: envN('AMIPA_CLIENT_CMP_MAX', 1), py: envN('AMIPA_CLIENT_PY_MAX', 3), main: envN('AMIPA_CLIENT_MAIN_MAX', 24),
}
// 全体の列の上限（worker 1 本あたり）。これを超えて待っている要求があれば、新しい要求は断る
const QUEUE_PER_WORKER = envN('AMIPA_QUEUE_PER_WORKER', 24)
const RETRY_S = envN('AMIPA_RETRY_AFTER_S', 2)

let queueProbe: { trav: () => { workers: number; queued: number }; bg: () => { workers: number; queued: number }; route?: () => { workers: number; queued: number } } | null = null
/** travClient・bgClient の列の長さを読む関数を渡す（循環 import を避けるため server.ts から） */
export function setQueueProbe(p: typeof queueProbe): void { queueProbe = p }

export function clientOf(req: Request): string {
  const h = req.headers['x-amipa-client']
  if (typeof h === 'string' && /^[A-Za-z0-9_-]{4,64}$/.test(h)) return 'c:' + h
  if (TRUST_PROXY) { const f = req.headers['x-forwarded-for']; if (typeof f === 'string' && f) return 'ip:' + f.split(',')[0].trim() }
  return 'ip:' + (req.socket?.remoteAddress || '?')
}

const inflight = new Map<string, number>()   // client\tkind → 本数
let total = 0
const shed: Record<string, number> = {}
const sync = new Map<string, { n: number; ms: number; max: number }>()   // 経路 → メインスレッドの同期時間
function routeKey(p: string): string { return p.replace(/\/\d+$/, '/:id') }

function queueFull(k: Kind): boolean {
  if (k === 'tile') { const s = poolStats(); return s.workers > 0 && s.queued >= QUEUE_PER_WORKER * s.workers }
  if (k === 'trav' && queueProbe) { const s = queueProbe.trav(); return s.queued >= QUEUE_PER_WORKER * Math.max(1, s.workers) }
  if (k === 'bg' && queueProbe) { const s = queueProbe.bg(); return s.queued >= QUEUE_PER_WORKER * Math.max(1, s.workers) }
  if (k === 'main' && queueProbe?.route) { const s = queueProbe.route(); return s.workers > 0 && s.queued >= QUEUE_PER_WORKER * s.workers }
  return false
}

export function admission(req: Request, res: Response, next: NextFunction): void {
  const p = req.path; const k = kindOf(p)
  if (p.startsWith('/admin/') || p === '/version') { next(); return }
  const c = clientOf(req); (res.locals as any).client = c
  const key = c + '\t' + k; const cur = inflight.get(key) || 0
  if (ON && req.method === 'GET') {
    const lim = PER_CLIENT[k]
    const why = lim > 0 && cur >= lim ? 'client' : queueFull(k) ? 'queue' : ''
    if (why) {
      shed[k + ':' + why] = (shed[k + ':' + why] || 0) + 1
      res.set('Retry-After', String(RETRY_S)); res.set('X-Amipa-Busy', '1')
      res.status(503).json({ error: why === 'client' ? `同時の要求が多すぎる（${k} は 1 人 ${lim} 本まで）。少し待ってやり直す` : '混んでいる。少し待ってやり直す', busy: true, kind: k, retryAfter: RETRY_S })
      return
    }
  }
  inflight.set(key, cur + 1); total++
  let done = false
  const fin = () => { if (done) return; done = true; total--; const n = (inflight.get(key) || 1) - 1; if (n <= 0) inflight.delete(key); else inflight.set(key, n) }
  res.once('finish', fin); res.once('close', fin)
  const t0 = performance.now()
  next()
  const dt = performance.now() - t0
  const rk = routeKey(p); const s = sync.get(rk) || { n: 0, ms: 0, max: 0 }; s.n++; s.ms += dt; if (dt > s.max) s.max = dt; sync.set(rk, s)
}

export function admissionStats(): Record<string, unknown> {
  const perKind: Record<string, number> = {}; const clients = new Set<string>()
  for (const [k, n] of inflight) { const [c, kind] = k.split('\t'); clients.add(c); perKind[kind] = (perKind[kind] || 0) + n }
  const top = [...sync.entries()].sort((a, b) => b[1].ms - a[1].ms).slice(0, 25).map(([r, s]) => ({ route: r, n: s.n, ms: Math.round(s.ms), max: Math.round(s.max) }))
  return { on: ON, inflight: total, clients: clients.size, perKind, shed, mainSync: top, limits: { perClient: PER_CLIENT, queuePerWorker: QUEUE_PER_WORKER } }
}
