// 塩基の段の列ごとに、窓を通る全リードの塩基を鎖別に数える（12-18、read-strand）。
//   画面に出すリードはサンプルごとに 40 本（既定）までなので、「変異が両方の鎖で支持されているか」を画面の行から数えると本数が足りない。
//   列の並びは画面が持っている（/bubble_msa/ranges の cols と rcn）ので、画面が「ノードの塩基 → 列」の対応 segs を渡し、ここでは GAF の経路と cs だけを歩く。
//   要求 segs: [ノード id, 裏返し(0/1), 最初の列, 最初の列の格納オフセット, 列の数] を平らに並べた数の配列。裏返し＝逆相補で並べたノード（格納オフセットは列と逆に減る）
//   鎖: ＋＝リードの 5'→3' が画面の左→右、−＝その逆（行の strand と同じ）
//   欠失（-）: cs の欠失と、リードの経路がとばした列（同じリードの前後の窓のノードの間）
import type { ReadsSource } from './msaReads'
import { parseGafLine } from './msaReads'
import { spreadPick } from './nodeReads'
import { checkCancel } from './travCancel'

const TALLY_ALL = 60000, TALLY_MIN = 1000   // 歩くリードの上限: 全サンプルで 6 万本を等分（1 サンプル最低 1,000 本）。超えたサンプルは整列 id のハッシュで一様に間引く。ショートリード 4.5 万本で 0.4 s
const CH = 'ACGTN-'
const CODE = (() => { const t = new Uint8Array(256).fill(4); 'ACGT'.split('').forEach((c, i) => { t[c.charCodeAt(0)] = i; t[c.toLowerCase().charCodeAt(0)] = i }); return t })()
const comp = (c: number) => (c < 4 ? 3 - c : c)
const b64 = (a: Uint16Array) => Buffer.from(a.buffer, a.byteOffset, a.byteLength).toString('base64')

export function readTally(RS: ReadsSource, seqOf: (ids: number[]) => Map<number, string>, segs: number[], ncol: number, samples: string[] | null): any {
  const t0 = Date.now(); const want = samples && samples.length ? new Set(samples) : null
  // ノード → 列（格納オフセットの添字）。同じ塩基が 2 列に出るノード（同じノードの写し）は、どちらの通過か分からないので数えない（dup）
  const node = new Map<number, { flip: boolean; col: Int32Array }>(); const dup = new Uint8Array(ncol)
  for (let i = 0; i + 4 < segs.length; i += 5) { const [id, fl, c0, so0, n] = [segs[i], segs[i + 1], segs[i + 2], segs[i + 3], segs[i + 4]]; const flip = fl === 1
    const hi = flip ? so0 : so0 + n - 1; if (n < 1 || c0 < 0 || c0 + n > ncol || so0 < 0 || (flip && so0 - n + 1 < 0)) continue
    let e = node.get(id); if (!e) node.set(id, e = { flip, col: new Int32Array(hi + 1).fill(-1) }); else if (e.col.length <= hi) { const c = new Int32Array(hi + 1).fill(-1); c.set(e.col); e.col = c }
    for (let k = 0; k < n; k++) { const s = flip ? so0 - k : so0 + k; if (e.col[s] >= 0) { dup[e.col[s]] = 1; dup[c0 + k] = 1 } else e.col[s] = c0 + k } }
  for (const e of node.values()) if (e.col.some(c => c >= 0 && dup[c] === 1)) for (const c of e.col) if (c >= 0) dup[c] = 1
  // 窓のノードを通る整列
  const bySn = new Map<number, Set<number>>()
  for (const al of RS.nodeAlnIdsMany([...node.keys()]).values()) for (const a of al) { const sn = RS.sampleOf(a); if (sn < 0) continue; let s = bySn.get(sn); if (!s) { if (want && !want.has(RS.sampleName.get(sn) as string)) continue; bySn.set(sn, s = new Set()) } s.add(a) }
  checkCancel()
  const out: any[] = []; const seen = new Int32Array(ncol); let ep = 0
  const cap = Math.max(TALLY_MIN, Math.floor(TALLY_ALL / Math.max(1, bySn.size)))
  for (const sn of [...bySn.keys()].sort((a, b) => a - b)) {
    const all = [...bySn.get(sn)!]; const ids = spreadPick(all, cap); const info = RS.alnVoff(ids) ?? RS.alnInfo(ids); const al = ids.filter(a => info.has(a))
    const lines = RS.fetchLines(al.map(a => [sn, a, info.get(a)![1]] as [number, number, number])); checkCancel()
    const lab = RS.labeled?.has(sn) ? RS.labelOf(al) : null
    // 経路: 窓の最後のノードまで
    const rd: { g: number[]; o: boolean[]; cs: string; ps: number; a: number }[] = []; const need = new Set<number>()
    lines.forEach((l, i) => { const d = parseGafLine(l); if (!d || !d.cs) return; const g: number[] = [], o: boolean[] = []; const p = String(d.path); let last = -1
      for (let k = 0; k < p.length;) { const f = p.charCodeAt(k) === 62; let v = 0; k++; for (; k < p.length; k++) { const c = p.charCodeAt(k) - 48; if (c < 0 || c > 9) break; v = v * 10 + c } if (node.has(v)) last = g.length; g.push(v); o.push(f) }
      if (last < 0) return; g.length = last + 1; o.length = last + 1; for (const v of g) need.add(v); rd.push({ g, o, cs: d.cs, ps: d.path_start, a: al[i] }) })
    const seq = seqOf([...need]); const len = (g: number) => (seq.get(g) ?? '').length
    const keys = new Map<string, { g: string | null; n: number; np: number; T: Uint16Array }>()
    const sample = RS.sampleName.get(sn) ?? String(sn); let nr = 0
    for (const r of rd) {
      if ((++nr & 255) === 0) checkCancel()
      const grp = lab ? (lab.get(r.a) ?? 'no label') : null; const kk = grp ?? ''; let K = keys.get(kk); if (!K) keys.set(kk, K = { g: grp, n: 0, np: 0, T: new Uint16Array(ncol * 12) }); const T = K.T
      const add = (c: number, code: number, minus: number) => { const i = c * 12 + code * 2 + minus; if (T[i] < 65535) T[i]++ }
      const nt = r.g.length; let ti = 0, tb = 0, tl = len(r.g[0]); let E = node.get(r.g[0]), sq = seq.get(r.g[0]) ?? ''
      const next = () => { tb += tl; ti++; if (ti < nt) { tl = len(r.g[ti]); E = node.get(r.g[ti]); sq = E ? seq.get(r.g[ti]) ?? '' : '' } }
      // 経路がとばした列: 同じ鎖で続く間を 1 区間 [lo, hi] とし、置き終えてから、その中で何も置かなかった列を欠失にする
      //   （列の並びとリードの進む順は、並列のアレルや反復の中で少し前後する。進むたびに間を埋めると同じ列を二重に数える）。同じ列に 2 度掛かったら先のものだけ
      ep++; let lo = -1, hi = -1, pm = -1, pt = -1, any = false, nm = 0, nt2 = 0
      const close = () => { if (lo >= 0) for (let x = lo + 1; x < hi; x++) if (seen[x] !== ep) { seen[x] = ep; if (!dup[x]) add(x, 5, pm) } lo = hi = -1 }
      const at = (k: number, code: number) => { const c = E!.col[k]; if (c === undefined || c < 0) return; const minus = r.o[ti] !== E!.flip ? 0 : 1
        if (pm !== minus || ti - pt > 2000) close()
        if (lo < 0) lo = hi = c; else if (c < lo) lo = c; else if (c > hi) hi = c
        pm = minus; pt = ti; if (seen[c] === ep) return; seen[c] = ep; if (!dup[c]) add(c, code, minus); any = true; nm += minus; nt2++ }
      let pos = r.ps; const cs = r.cs, N = cs.length; let i = 0
      while (i < N && ti < nt) { const op = cs.charCodeAt(i++)
        if (op === 58 || op === 45) {   // ':' 一致、'-' 欠失
          let n = 0; if (op === 58) { for (; i < N; i++) { const c = cs.charCodeAt(i) - 48; if (c < 0 || c > 9) break; n = n * 10 + c } } else { const s = i; while (i < N) { const c = cs.charCodeAt(i); if (c < 65) break; i++ } n = i - s }
          const end = pos + n
          while (pos < end && ti < nt) { while (ti < nt && pos >= tb + tl) next(); if (ti >= nt) break; const e = Math.min(end, tb + tl)
            if (E) { const o = r.o[ti], fl = E.flip; for (let q = pos; q < e; q++) { const k = o ? q - tb : tl - 1 - (q - tb); const b = op === 45 ? 5 : CODE[sq.charCodeAt(k)]; at(k, op === 45 ? 5 : fl ? comp(b) : b) } }
            pos = e }
          pos = end
        } else if (op === 42) {   // '*' 置換（参照、リード）
          const b = CODE[cs.charCodeAt(i + 1)]; i += 2; while (ti < nt && pos >= tb + tl) next()
          if (ti < nt && E) { const o = r.o[ti]; at(o ? pos - tb : tl - 1 - (pos - tb), o !== E.flip ? b : comp(b)) } pos++
        } else if (op === 43) { while (i < N && cs.charCodeAt(i) >= 65) i++ }   // '+' 挿入
        else if (op === 126) { while (i < N && !':*+-~'.includes(cs[i])) i++ } }
      close(); if (any) { K.n++; if (2 * nm <= nt2) K.np++ }
    }
    for (const K of [...keys.entries()].sort((a, b) => (a[0] < b[0] ? -1 : 1)).map(e => e[1])) { if (!K.n) continue
      // 列ごと: 一番多い文字 maj とその本数（＋／−）、深さ（＋／−。欠失を含む）、ほかの文字（2 本以上か深さの 1 割以上）
      const T = K.T; let maj = ''; const mp = new Uint16Array(ncol), mm = new Uint16Array(ncol), dp = new Uint16Array(ncol), dm = new Uint16Array(ncol); const alt: number[] = []
      for (let c = 0; c < ncol; c++) { if (dup[c]) { maj += '?'; continue } let b = -1, bn = 0, p = 0, m = 0
        for (let k = 0; k < 6; k++) { const x = T[c * 12 + 2 * k], y = T[c * 12 + 2 * k + 1]; p += x; m += y; if (x + y > bn) { bn = x + y; b = k } }
        dp[c] = Math.min(65535, p); dm[c] = Math.min(65535, m); if (b < 0) { maj += '.'; continue } maj += CH[b]; mp[c] = T[c * 12 + 2 * b]; mm[c] = T[c * 12 + 2 * b + 1]
        if (bn < p + m) for (let k = 0; k < 6; k++) { if (k === b) continue; const x = T[c * 12 + 2 * k], y = T[c * 12 + 2 * k + 1]; if (x + y >= 2 || (x + y > 0 && 10 * (x + y) >= p + m)) alt.push(c, k, x, y) } }
      out.push({ sample, ...(K.g != null ? { group: K.g } : {}), n: K.n, np: K.np, of: all.length, used: al.length, maj, mp: b64(mp), mm: b64(mm), dp: b64(dp), dm: b64(dm), alt }) }
  }
  return { ncol, keys: out, ms: Date.now() - t0 }
}
