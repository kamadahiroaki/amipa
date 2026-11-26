// demo-workers（11-26）: 画面のすべての /api の要求に共通の決まり（main.tsx・trav/main.ts の最初に読む）。
//   1. X-Amipa-Client: タブごとの乱数。サーバはこれで利用者を見分け、Linear の列を人ごとに順番に回し、1 人の同時の要求の数を数える
//      （逆プロキシの後ろでは IP が皆同じになるため）。個人を表す値ではなく、タブを閉じれば消える
//   2. サーバが混んでいて断った要求（503 と X-Amipa-Busy: 1）は、Retry-After（秒）に揺らぎを足して待ち、4 回までやり直す。
//      計算の上限で止めた 503（X-Amipa-Busy が無い）はやり直さない（同じ要求はまた上限に当たる）。取り消された要求はやり直さない
const CLIENT = (() => { try { const k = 'amipa_client'; let v = sessionStorage.getItem(k); if (!v) { v = Math.random().toString(36).slice(2, 12) + Date.now().toString(36).slice(-4); sessionStorage.setItem(k, v) } return v } catch { return Math.random().toString(36).slice(2, 14) } })()
const MAX_RETRY = 4
const isApi = (u: string) => u.startsWith('/api/') || u.includes(location.host + '/api/')
const urlOf = (input: RequestInfo | URL) => typeof input === 'string' ? input : input instanceof URL ? input.href : input.url
const wait = (ms: number, signal?: AbortSignal | null) => new Promise<void>((res, rej) => { const t = setTimeout(res, ms); signal?.addEventListener('abort', () => { clearTimeout(t); rej(new DOMException('aborted', 'AbortError')) }, { once: true }) })
let installed = false
export function installFetchPolicy(): void {
  if (installed || typeof window === 'undefined' || !window.fetch) return; installed = true
  const orig = window.fetch.bind(window)
  window.fetch = async (input: RequestInfo | URL, init?: RequestInit) => {
    const u = urlOf(input); if (!isApi(u)) return orig(input, init)
    const headers = new Headers(init?.headers || (input instanceof Request ? input.headers : undefined)); headers.set('X-Amipa-Client', CLIENT)
    const opt: RequestInit = { ...init, headers }
    for (let k = 0; ; k++) {
      const r = await orig(input instanceof Request ? input.url : input, opt)
      if (r.status !== 503 || r.headers.get('X-Amipa-Busy') !== '1' || k >= MAX_RETRY || opt.signal?.aborted) return r
      const s = Number(r.headers.get('Retry-After')) || 2
      await wait(s * 1000 * (0.75 + 0.5 * Math.random()) * (1 + k * 0.5), opt.signal)
    }
  }
}
installFetchPolicy()
