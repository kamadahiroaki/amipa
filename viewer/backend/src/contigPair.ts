// コンティグの道筋の 2 本の対応（11-23）: 対象（コンティグ 1 本、または株の窓の中のコンティグ全部）と相手（参照・ほかの株・コンティグ 1 本）を、
//   共有するグラフのノードで直接突き合わせる。合意座標や .trav の行を経由しないので、行の欠け（錨の少ない分節重複）・写しの取り違え・行の境目での切れが起きない。
//   1. 対象の範囲: コンティグ全体（トークン数が上限以下）か、窓 [wx0, wx1] に掛かる .trav の行のトークン範囲（近いものはつなぐ）。範囲の中の塩基はすべて 1 回ずつ横軸に並ぶ
//   2. 相手の範囲: 対象の行が通る合意座標に掛かる相手の .trav の行のトークン範囲（前後に余白、近いものはつなぐ）。コンティグを指定したときはそのコンティグ全体
//   3. distill の p_tok/p_ori をその範囲だけ読み、ノードの長さ（.trav の bp 配列）で各歩みのコンティグ上の位置を出す。区間の最初の位置は
//      その手前の .refx の点か .trav の行の始まり（どちらも bp の精度）から足して出す
//   4. ノード id で突き合わせ（並べ替えて併合。相手に MAXOCC 回より多く出るノードは使わない＝反復）、対象の順にたどって対角線（順向き・逆向き）に連ねる。
//      連ねる条件: 同じ向き・相手でも前（逆向きなら後ろ）へ進む・対角線のずれが gap 以下・両側の隙間が MAXGAP 以下
//   5. 印: 逆位（その対象コンティグ×相手コンティグの主な向きと逆）、重複（横で 1 kb 以上重なる区間が 2 つ以上＝相手に 2 か所／縦で重なる＝こちらに 2 か所）、
//      対応なし（どの区間にも入らない横の範囲 1 kb 以上）
import fs from 'fs'
import path from 'path'
import Database from 'better-sqlite3'
import { getDbDir } from './db'
import { ensureCols, refHidOf, type Trav } from './trav'
import { checkCancel } from './travCancel'

const CAP_T = 4_000_000, CAP_P = 8_000_000   // 読むトークンの上限（対象・相手）。キーに id·2^23＋番号を使うので 2^23 未満
const WHOLE_MAX = 2_000_000   // これ以下のノード数のコンティグは既定で丸ごと（超えると窓の中だけ）
const MAXOCC = 16           // 相手に何回まで出るノードを使うか
const GT = 4000             // 連ねるときの歩みの番号の飛びの上限
const MERGE_TOK = 20_000, MERGE_P = 150_000, PAD_TOK = 2_000   // 相手は間を広めにつなぐ（ヒトで 150k ノード ≈ 8 Mb。行の無い分節重複の写しを取りこぼさない）
const SH = 8_388_608        // 2^23

type Rows = { pid: Int32Array; i0: Int32Array; i1: Int32Array; x0: Int32Array; x1: Int32Array; bp0: Float64Array; byPid: Map<number, number[]> }
function rowsOf(t: Trav): Rows {
  const c = (t as any).__pairRows as Rows | undefined; if (c) return c
  const all = t.db.prepare('SELECT pid, i0, i1, x0, x1, bp0 FROM trav').raw(true).all() as number[][]; const n = all.length
  const R: Rows = { pid: new Int32Array(n), i0: new Int32Array(n), i1: new Int32Array(n), x0: new Int32Array(n), x1: new Int32Array(n), bp0: new Float64Array(n), byPid: new Map() }
  for (let k = 0; k < n; k++) { const r = all[k]; R.pid[k] = r[0]; R.i0[k] = r[1]; R.i1[k] = r[2]; R.x0[k] = r[3]; R.x1[k] = r[4]; R.bp0[k] = r[5] ?? 0
    let a = R.byPid.get(r[0]); if (!a) R.byPid.set(r[0], a = []); a.push(k) }
  for (const a of R.byPid.values()) a.sort((p, q) => R.i0[p] - R.i0[q])
  ;(t as any).__pairRows = R; return R
}
function sideDb(t: Trav, sfx: string): Database.Database | null {
  const key = '__pairSide' + sfx; const c = (t as any)[key]; if (c !== undefined) return c
  let d: Database.Database | null = null
  try { const base = path.join(getDbDir(), path.basename(t.dbFile)); const cands = [base + sfx]; try { cands.push(fs.realpathSync(base) + sfx) } catch { /* */ }
    const f = cands.find(p => { try { return fs.existsSync(p) } catch { return false } }); if (f) d = new Database(f, { readonly: true, fileMustExist: true }) } catch { d = null }
  ;(t as any)[key] = d; return d
}
const tail = (p: string) => p.includes('#') ? p.slice(p.lastIndexOf('#') + 1) : p

export type PairSide = { kind: 'path' | 'hap' | 'ref' | 'cons'; label: string; hid: number; pids: number[] }
function sideOf(t: Trav, spec: string | undefined, dflt: string): PairSide | { error: string } {
  const s = spec || dflt
  if (s === 'ref') { const h = refHidOf(t); return { kind: 'ref', label: t.haps[h] || '参照', hid: h, pids: t.hapPaths[h] || [] } }
  if (s.startsWith('path:')) { const nm = s.slice(5); const pids = t.paths.filter(p => p.path === nm).map(p => p.pid); if (!pids.length) return { error: `コンティグ ${nm} は無い` }; return { kind: 'path', label: nm, hid: t.paths[pids[0]].hid, pids } }
  if (s.startsWith('hap:') || !s.includes(':')) { const nm = s.startsWith('hap:') ? s.slice(4) : s
    let hid = t.haps.indexOf(nm); if (hid < 0) hid = t.haps.findIndex(h => h.split('#')[0] === nm || h === nm + '#0'); if (hid < 0) return { error: `株 ${nm} は無い` }
    return { kind: hid === refHidOf(t) ? 'ref' : 'hap', label: t.haps[hid], hid, pids: t.hapPaths[hid] || [] } }
  return { error: `相手 ${s} は分からない` }
}

type Slice = { pid: number; name: string; s0: number; e0: number; c0: number; c1: number; off: number; xs: number; xe: number; excl?: boolean; trimmed?: boolean }
type Iv = { pid: number; s0: number; e0: number; xs: number; xe: number; w: number; excl?: boolean }
function mergeIv(ivs: Iv[], gap: number): Iv[] {
  ivs.sort((a, b) => a.pid - b.pid || a.s0 - b.s0); const out: Iv[] = []
  for (const v of ivs) { const o = out[out.length - 1]
    if (o && o.pid === v.pid && v.s0 <= o.e0 + gap) { o.e0 = Math.max(o.e0, v.e0); o.xs = Math.min(o.xs, v.xs); o.xe = Math.max(o.xe, v.xe); o.w += v.w } else out.push({ ...v }) }
  return out
}

export function travContigPair(t: Trav, q: { tgt: string; par?: string; wx0?: number; wx1?: number; win?: boolean; gap?: number; minrun?: number }): any {
  const T0 = Date.now(); const lap: Record<string, number> = {}; let tl = T0; const mark = (k: string) => { const n = Date.now(); lap[k] = n - tl; tl = n }
  const deadline = T0 + 20_000
  if (!ensureCols(t) || !t.dist || !t.bpOfDense) return { error: 'distill（p_tok）か .trav の bp 配列が無いので対応は出せない' }
  const D = t.dist, BP = t.bpOfDense, XD = t.xOfDense!
  const piOf = (pid: number) => { if (D.names[pid] === t.paths[pid].path) return pid; throw new Error(`distill のパス番号が .trav と合わない（${t.paths[pid].path}）`) }
  const pst = D.pStart()
  const SPLIT = Math.max(0, q.gap ?? 2000), MAXGAP = Math.max(50_000, SPLIT * 5), MINRUN = Math.max(0, q.minrun ?? 500), MINGAP = 1000, DUPMIN = 1000
  const tg = sideOf(t, q.tgt, ''); if ('error' in tg) return tg
  const pa = sideOf(t, q.par, 'ref'); if ('error' in pa) return pa
  const R = rowsOf(t); mark('rows')
  const win = q.wx0 != null && q.wx1 != null && Number.isFinite(q.wx0) && Number.isFinite(q.wx1) ? [q.wx0, q.wx1] as [number, number] : null
  const notes: string[] = []; let truncated: string | null = null

  // ---- 1. 対象の範囲 ----
  const rowsIn = (pid: number, x0: number, x1: number, s0 = 0, e0 = Infinity) => (R.byPid.get(pid) || []).filter(k => R.x1[k] >= x0 && R.x0[k] <= x1 && R.i1[k] >= s0 && R.i0[k] < e0)
  let tIv: Iv[] = []
  const tPids = tg.pids.filter(p => !t.paths[p].excluded)
  if (tg.kind === 'path' && !tPids.length) return { error: '冗長なコンティグ（同じ株の別のコンティグに含まれる）なので .trav の行が無く、範囲を決められない' }
  const totTok = tPids.reduce((a, p) => a + t.paths[p].ntok, 0)
  let whole = tg.kind === 'path' && !q.win && totTok <= WHOLE_MAX
  if (tg.kind === 'path' && !q.win && !whole) notes.push(`コンティグが長い（${totTok.toLocaleString()} ノード）ので窓の中だけ`)
  if (whole) tIv = tPids.map(pid => { const ks = R.byPid.get(pid) || []; let xs = Infinity, xe = -Infinity; for (const k of ks) { xs = Math.min(xs, R.x0[k]); xe = Math.max(xe, R.x1[k]) } return { pid, s0: 0, e0: t.paths[pid].ntok, xs, xe, w: t.paths[pid].ntok } })
  else { if (!win) return { error: '窓（x0, x1）が要る' }
    // 窓に掛かる行。行の合意座標の幅が窓をはみ出すときは、その行のトークンを読み、錨の x が窓の中にある最初と最後のトークンまでに詰める
    //   （行の x0..x1 は最小・最大なので、窓の外を長く通る行が窓に掛かって見える。全ゲノムの chr8 で、窓 8.4–12.4 Mb なのに 85–145 Mb まで入っていた）
    for (const pid of tPids) for (const k of rowsIn(pid, win[0], win[1])) {
      let s0 = R.i0[k], e0 = R.i1[k] + 1
      if (R.x0[k] < win[0] || R.x1[k] > win[1]) { const tk = D.read(piOf(pid), s0, e0); let a = -1, b = -1
        for (let i = 0; i < tk.length; i++) { const xd = XD[tk[i]]; if (xd >= win[0] && xd <= win[1]) { if (a < 0) a = i; b = i } }
        if (a < 0) continue; e0 = s0 + b + 1; s0 = s0 + a }
      tIv.push({ pid, s0, e0, xs: Math.max(R.x0[k], win[0]), xe: Math.min(R.x1[k], win[1]), w: e0 - s0 }) }
    tIv = mergeIv(tIv, MERGE_TOK) }
  if (!tIv.length) return { error: '窓の中を通らない' }
  // 対象のコンティグ（断片は p_start の順）・株単位は窓に最初に掛かる合意座標の順
  const startOf = (pid: number) => pst ? pst[piOf(pid)] ?? 0 : 0
  if (tg.kind === 'path') tIv.sort((a, b) => startOf(a.pid) - startOf(b.pid) || a.s0 - b.s0)
  else tIv.sort((a, b) => a.xs - b.xs)
  { let n = 0; const keep: Iv[] = []; for (const v of tIv) { if (n + (v.e0 - v.s0) > CAP_T) { truncated = `対象が多い（上限 ${CAP_T.toLocaleString()} ノード）ので一部だけ。窓を狭めると全部出る`; continue } n += v.e0 - v.s0; keep.push(v) } tIv = keep }

  // ---- 3a. 対象を読む（相手の範囲を決めるのに対象の錨の x も使う） ----
  const RX = sideDb(t, '.refx'); const rxSt = RX ? RX.prepare('SELECT bp, ti FROM refx WHERE pid = ? AND ti <= ? ORDER BY ti DESC LIMIT 1') : null
  // パス pid のトークン s0 のコンティグ上の位置（bp の精度）: 手前のいちばん近い既知の点（.refx の点・.trav の行の始まり・パスの頭）から足す
  const posAt = (pid: number, s0: number): number => {
    const ps = startOf(pid); let ti = 0, bp = ps
    for (const k of R.byPid.get(pid) || []) { if (R.i0[k] <= s0 && R.i0[k] > ti) { ti = R.i0[k]; bp = ps + R.bp0[k] } }
    if (rxSt && s0 > ti) { const r = rxSt.get(pid, s0) as { bp: number; ti: number } | undefined; if (r && r.ti > ti) { ti = r.ti; bp = r.bp } }
    if (s0 > ti) { const tk = D.read(piOf(pid), ti, s0); for (let i = 0; i < tk.length; i++) bp += BP[tk[i]] }
    return bp
  }
  type Side = { id: Int32Array; ori: Uint8Array; pos: Float64Array; len: Int32Array; sl: Int32Array; slices: Slice[]; total: number }
  const load = (ivs: Iv[]): Side => {
    const n = ivs.reduce((a, v) => a + v.e0 - v.s0, 0); const S: Side = { id: new Int32Array(n), ori: new Uint8Array(n), pos: new Float64Array(n), len: new Int32Array(n), sl: new Int32Array(n), slices: [], total: 0 }
    let k = 0, off = 0
    ivs.forEach((v, si) => { const pi = piOf(v.pid); const tk = D.read(pi, v.s0, v.e0); const or = D.readOri(pi, v.s0, v.e0); const c0 = posAt(v.pid, v.s0); let c = c0
      for (let i = 0; i < tk.length; i++) { const d = tk[i]; const L = BP[d] || 0; S.id[k] = d; S.ori[k] = or[i]; S.pos[k] = off + (c - c0); S.len[k] = L; S.sl[k] = si; c += L; k++ }
      S.slices.push({ pid: v.pid, name: t.paths[v.pid].path, s0: v.s0, e0: v.e0, c0, c1: c, off, xs: v.xs, xe: v.xe, excl: v.excl }); off += c - c0 })
    S.total = off; return S
  }
  const A = load(tIv); mark('readT')

  // ---- 2. 相手の範囲 ----
  // 対象の範囲に掛かる対象の行の合意座標（重ねてつなぐ）
  const xiv: [number, number][] = []
  for (const v of tIv) for (const k of R.byPid.get(v.pid) || []) if (R.i1[k] >= v.s0 && R.i0[k] < v.e0) xiv.push([R.x0[k], R.x1[k]])
  // 対象の錨の x も（行に入らない区間の錨。分節重複の所は行が欠けやすい）
  { const xs: number[] = []; for (let i = 0; i < A.id.length; i++) { const xd = XD[A.id[i]]; if (xd >= 0) xs.push(xd) } xs.sort((a, b) => a - b)
    let a = -1, b = -1; for (const v of xs) { if (a >= 0 && v <= b + 2000) b = v; else { if (a >= 0) xiv.push([a, b]); a = b = v } } if (a >= 0) xiv.push([a, b]) }
  xiv.sort((a, b) => a[0] - b[0]); const xm: [number, number][] = []; for (const v of xiv) { const o = xm[xm.length - 1]; if (o && v[0] <= o[1] + 1) o[1] = Math.max(o[1], v[1]); else xm.push([v[0], v[1]]) }
  const xHit = (a: number, b: number) => { let lo = 0, hi = xm.length - 1; while (lo <= hi) { const m = (lo + hi) >> 1; if (xm[m][1] < a) lo = m + 1; else hi = m - 1 } return lo < xm.length && xm[lo][0] <= b }
  let pIv: Iv[] = []
  const pPids = pa.pids
  if (pa.kind === 'path') { for (const pid of pPids) { const ks = R.byPid.get(pid) || []; let xs = Infinity, xe = -Infinity; for (const k of ks) { xs = Math.min(xs, R.x0[k]); xe = Math.max(xe, R.x1[k]) } pIv.push({ pid, s0: 0, e0: t.paths[pid].ntok, xs, xe, w: 1, excl: !!t.paths[pid].excluded }) } }
  else {
    for (const pid of pPids) { if (t.paths[pid].excluded) continue; const nt = t.paths[pid].ntok
      for (const k of R.byPid.get(pid) || []) if (xHit(R.x0[k], R.x1[k])) pIv.push({ pid, s0: Math.max(0, R.i0[k] - PAD_TOK), e0: Math.min(nt, R.i1[k] + 1 + PAD_TOK), xs: R.x0[k], xe: R.x1[k], w: R.i1[k] - R.i0[k] + 1 }) }
    pIv = mergeIv(pIv, MERGE_P)
    // 相手の株の冗長なコンティグ（.trav に行が無い）: <db>.excl の通過が掛かれば、短いもの（30 万ノード以下）は丸ごと
    const E = sideDb(t, '.excl')
    if (E) { try { const st = E.prepare('SELECT pid, x0, x1 FROM excl WHERE hid = ?'); const seen = new Set<number>()
      for (const e of st.all(pa.hid) as { pid: number; x0: number; x1: number }[]) { if (seen.has(e.pid) || !xHit(e.x0, e.x1)) continue; seen.add(e.pid); const p = t.paths[e.pid]; if (!p || p.ntok > 300_000) continue
        pIv.push({ pid: e.pid, s0: 0, e0: p.ntok, xs: e.x0, xe: e.x1, w: p.ntok, excl: true }) } } catch { /* 古い形式は使わない */ } }
  }
  if (!pIv.length) return { error: `${pa.label} はこの範囲を通らない` }
  { const tot = pIv.reduce((a, v) => a + v.e0 - v.s0, 0)
    if (tot > CAP_P) { pIv.sort((a, b) => b.w - a.w); const keep: Iv[] = []; let n = 0; for (const v of pIv) { if (n + v.e0 - v.s0 > CAP_P) continue; n += v.e0 - v.s0; keep.push(v) } pIv = keep
      truncated = (truncated ? truncated + '。' : '') + `相手の範囲が広い（上限 ${CAP_P.toLocaleString()} ノード）ので対象とよく重なる所だけ` } }
  pIv.sort((a, b) => a.xs - b.xs || a.pid - b.pid || a.s0 - b.s0)
  mark('ranges')

  // ---- 3b. 相手を読む ----
  const B = load(pIv); mark('readP')

  // ---- 4. 突き合わせ ----
  const nA = A.id.length, nB = B.id.length
  const kB = new Float64Array(nB); for (let j = 0; j < nB; j++) kB[j] = B.id[j] * SH + j; kB.sort()
  const kA = new Float64Array(nA); for (let i = 0; i < nA; i++) kA[i] = A.id[i] * SH + i; kA.sort(); mark('sort')
  let mI = new Int32Array(1 << 16), mJ = new Int32Array(1 << 16), nm = 0, repBp = 0
  const push = (i: number, j: number) => { if (nm === mI.length) { const a = new Int32Array(nm * 2); a.set(mI); mI = a; const b = new Int32Array(nm * 2); b.set(mJ); mJ = b } mI[nm] = i; mJ[nm] = j; nm++ }
  { let p = 0; let a = 0
    while (a < nA) { const id = Math.floor(kA[a] / SH); let a2 = a; while (a2 < nA && Math.floor(kA[a2] / SH) === id) a2++
      while (p < nB && Math.floor(kB[p] / SH) < id) p++
      let p2 = p; while (p2 < nB && Math.floor(kB[p2] / SH) === id) p2++
      if (p2 > p) { if (p2 - p > MAXOCC) { for (let x = a; x < a2; x++) repBp += A.len[kA[x] - id * SH] }
        else for (let x = a; x < a2; x++) { const i = kA[x] - id * SH; for (let y = p; y < p2; y++) push(i, kB[y] - id * SH) } }
      a = a2; if ((a & 0xffff) === 0) checkCancel() } }
  const mk = new Float64Array(nm); for (let m = 0; m < nm; m++) mk[m] = mI[m] * SH + mJ[m]; mk.sort(); mark('join')

  // ---- 連ねる ----
  type Run = { s: number; ts: number; ps: number; fi: number; li: number; fj: number; lj: number; x0: number; x1: number; yA: number; yB: number; dg: number; mbp: number; n: number; xmin: number; xmax: number }
  const runs: Run[] = []; let act: Run[] = []; let timedOut = false
  for (let m = 0; m < nm; m++) {
    if ((m & 0x3fff) === 0) { checkCancel(); if (Date.now() > deadline) { timedOut = true; break } }
    const i = Math.floor(mk[m] / SH), j = mk[m] - i * SH
    const s = A.ori[i] === B.ori[j] ? 1 : -1; const x = A.pos[i], L = A.len[i], y = B.pos[j]
    const dg = s > 0 ? y - x : y + L + x
    if (act.length > 64 || (m & 0xff) === 0) act = act.filter(r => i - r.li <= GT)
    let best: Run | null = null, bd = Infinity
    for (const r of act) {
      if (r.s !== s || r.ts !== A.sl[i] || r.ps !== B.sl[j] || i <= r.li || i - r.li > GT) continue
      const dj = s > 0 ? j - r.lj : r.lj - j; if (dj <= 0 || dj > GT) continue
      const dd = Math.abs(dg - r.dg); if (dd > SPLIT) continue
      if (x - r.x1 > MAXGAP) continue
      const pg = s > 0 ? y - r.yB : r.yB - (y + L); if (pg > MAXGAP) continue
      if (dd < bd || (dd === bd && best && r.li > best.li)) { bd = dd; best = r }
    }
    const xd = XD[A.id[i]]
    if (best) { const r = best; r.li = i; r.lj = j; r.x1 = x + L; r.yB = s > 0 ? y + L : y; r.dg = dg; r.mbp += L; r.n++; if (xd >= 0) { r.xmin = Math.min(r.xmin, xd); r.xmax = Math.max(r.xmax, xd) } }
    else { const r: Run = { s, ts: A.sl[i], ps: B.sl[j], fi: i, li: i, fj: j, lj: j, x0: x, x1: x + L, yA: s > 0 ? y : y + L, yB: s > 0 ? y + L : y, dg, mbp: L, n: 1, xmin: xd >= 0 ? xd : Infinity, xmax: xd >= 0 ? xd : -Infinity }; runs.push(r); act.push(r) }
  }
  if (timedOut) truncated = (truncated ? truncated + '。' : '') + '時間の上限（20 秒）で途中まで'
  mark('chain')
  let kept = runs.filter(r => r.mbp >= MINRUN); const dropped = runs.length - kept.length, droppedBp = runs.reduce((a, r) => a + (r.mbp < MINRUN ? r.mbp : 0), 0)
  // 別の区間に横も縦も含まれる同じ向きの区間（反復の中で別の歩みにも連なったもの）は外す。長い順に見て、既に残した区間に含まれれば捨てる
  { const lo = (r: Run) => Math.min(r.yA, r.yB), hi = (r: Run) => Math.max(r.yA, r.yB); const keep: Run[] = []; let nIn = 0
    for (const r of [...kept].sort((a, b) => b.mbp - a.mbp)) { if (keep.some(o => o.s === r.s && o.ts === r.ts && o.ps === r.ps && r.x0 >= o.x0 - SPLIT && r.x1 <= o.x1 + SPLIT && lo(r) >= lo(o) - SPLIT && hi(r) <= hi(o) + SPLIT)) { nIn++; continue } keep.push(r) }
    kept = keep; if (nIn) notes.push(`ほかの区間に含まれる同じ向きの短い区間 ${nIn} 個は出さない`) }
  kept.sort((a, b) => a.x0 - b.x0 || a.yA - b.yA)
  const MAXRUN = 5000; if (kept.length > MAXRUN) { kept = [...kept].sort((a, b) => b.mbp - a.mbp).slice(0, MAXRUN).sort((a, b) => a.x0 - b.x0); truncated = (truncated ? truncated + '。' : '') + `区間が多いので長い ${MAXRUN} 個だけ` }

  // 縦軸は対応のある範囲だけにする（相手の範囲は広めに読むので、空の所が縦軸の大半を占める）: 区間の無い相手の範囲は外し、ある範囲は区間の上下 2% の余白まで詰める
  { const lo = new Float64Array(B.slices.length).fill(Infinity), hi = new Float64Array(B.slices.length).fill(-Infinity)
    for (const r of kept) { lo[r.ps] = Math.min(lo[r.ps], r.yA, r.yB); hi[r.ps] = Math.max(hi[r.ps], r.yA, r.yB) }
    const ns: Slice[] = []; const map = new Int32Array(B.slices.length).fill(-1); const shift = new Float64Array(B.slices.length); let off = 0
    B.slices.forEach((sl, si) => { if (!(hi[si] >= lo[si])) return; const len = sl.c1 - sl.c0; const pad = Math.max(2000, (hi[si] - lo[si]) * 0.02)
      const a = Math.round(Math.max(sl.off, lo[si] - pad)), b = Math.round(Math.min(sl.off + len, hi[si] + pad))
      map[si] = ns.length; shift[si] = off - a; ns.push({ ...sl, c0: sl.c0 + (a - sl.off), c1: sl.c0 + (b - sl.off), off, trimmed: a > sl.off || b < sl.off + len } as Slice); off += b - a })
    for (const r of kept) { r.yA += shift[r.ps]; r.yB += shift[r.ps]; r.ps = map[r.ps] }
    B.slices = ns; B.total = off }
  // ---- 5. 印 ----
  const tn = (r: Run) => t.paths[A.slices[r.ts].pid].path, pn = (r: Run) => t.paths[B.slices[r.ps].pid].path
  const orient = new Map<string, number>(); for (const r of kept) { const key = tn(r) + '\t' + pn(r); orient.set(key, (orient.get(key) || 0) + r.s * r.mbp) }
  const flags = kept.map(() => new Set<string>())
  kept.forEach((r, k) => { const o = orient.get(tn(r) + '\t' + pn(r)) || 1; if (r.s !== (o >= 0 ? 1 : -1)) flags[k].add('逆位') })
  const dupWith: number[][] = kept.map(() => [])
  // 横も縦も重なる 2 区間（同じ所の中の向きの違う短い区間）は重複でなく、短い方が入れ子の逆位
  const yOv = (p: Run, r: Run) => p.ps === r.ps ? Math.min(Math.max(p.yA, p.yB), Math.max(r.yA, r.yB)) - Math.max(Math.min(p.yA, p.yB), Math.min(r.yA, r.yB)) : -1
  const nest = (a: number, b: number) => { const p = kept[a], r = kept[b]; if (yOv(p, r) < DUPMIN) return false; if (p.s !== r.s) flags[p.mbp < r.mbp ? a : b].add('入れ子の逆位'); return true }
  for (let a = 0; a < kept.length; a++) for (let b = a + 1; b < kept.length && kept[b].x0 < kept[a].x1 - DUPMIN; b++) { const ov = Math.min(kept[a].x1, kept[b].x1) - kept[b].x0; if (ov >= DUPMIN && !nest(a, b)) { flags[a].add('相手に 2 か所'); flags[b].add('相手に 2 か所'); dupWith[a].push(b); dupWith[b].push(a) } }
  { const byY = kept.map((r, k) => ({ k, lo: Math.min(r.yA, r.yB), hi: Math.max(r.yA, r.yB) })).sort((a, b) => a.lo - b.lo)
    for (let a = 0; a < byY.length; a++) for (let b = a + 1; b < byY.length && byY[b].lo < byY[a].hi - DUPMIN; b++) { const p = kept[byY[a].k], r = kept[byY[b].k]; if (yOv(p, r) < DUPMIN) continue
      const xo = Math.min(p.x1, r.x1) - Math.max(p.x0, r.x0); if (xo >= DUPMIN) continue   // 横も重なる＝上で扱った
      flags[byY[a].k].add('こちらに 2 か所'); flags[byY[b].k].add('こちらに 2 か所') } }
  // 対応なし: 各対象の範囲の中で、どの区間にも入らない横の範囲
  const gaps: any[] = []
  A.slices.forEach((sl, si) => { const iv = kept.filter(r => r.ts === si).map(r => [r.x0, r.x1]).sort((a, b) => a[0] - b[0]); let cur = sl.off; const end = sl.off + (sl.c1 - sl.c0)
    const add = (a: number, b: number) => { if (b - a < MINGAP) return
      // その範囲の合意座標（錨のノードの x）: 歩みを 2 分探索して前後の錨を見る
      let lo = 0, hi = nA; while (lo < hi) { const m = (lo + hi) >> 1; if (A.pos[m] < a) lo = m + 1; else hi = m } let xa = Infinity, xb = -Infinity
      for (let i = Math.max(0, lo - 200); i < nA && A.pos[i] <= b + 1; i++) { if (A.sl[i] !== si) continue; const xd = XD[A.id[i]]; if (xd >= 0) { xa = Math.min(xa, xd); xb = Math.max(xb, xd) } if (i - lo > 200_000) break }
      gaps.push({ ts: si, x0: a, x1: b, tc0: sl.c0 + (a - sl.off), tc1: sl.c0 + (b - sl.off), xa: Number.isFinite(xa) ? xa : null, xb: Number.isFinite(xb) ? xb : null }) }
    for (const [a, b] of iv) { if (a > cur) add(cur, a); cur = Math.max(cur, b) } if (end > cur) add(cur, end) })
  mark('flags')
  const matchedX = (() => { let s = 0; A.slices.forEach((sl, si) => { const iv = kept.filter(r => r.ts === si).map(r => [r.x0, r.x1]).sort((a, b) => a[0] - b[0]); let cur = -Infinity; for (const [a, b] of iv) { const lo = Math.max(a, cur); if (b > lo) s += b - lo; cur = Math.max(cur, b) } }); return s })()
  const out = (S: Side) => S.slices.map(s => ({ pid: s.pid, name: s.name, short: tail(s.name), hap: t.haps[t.paths[s.pid].hid] || '', c0: s.c0, c1: s.c1, off: s.off, len: s.c1 - s.c0, s0: s.s0, e0: s.e0, ntokPath: t.paths[s.pid].ntok, whole: s.s0 === 0 && s.e0 === t.paths[s.pid].ntok && !s.trimmed, trimmed: !!s.trimmed, excl: !!s.excl }))
  return {
    target: { kind: tg.kind, label: tg.label, hid: tg.hid }, partner: { kind: pa.kind, label: pa.label, hid: pa.hid }, whole,
    xsegs: out(A), ysegs: out(B), X: A.total, Y: B.total,
    runs: kept.map((r, k) => { const xs = A.slices[r.ts], ys = B.slices[r.ps]
      return { k: k + 1, ts: r.ts, ps: r.ps, s: r.s, x0: r.x0, x1: r.x1, y0: r.yA, y1: r.yB, tc0: xs.c0 + (r.x0 - xs.off), tc1: xs.c0 + (r.x1 - xs.off), pc0: ys.c0 + (r.yA - ys.off), pc1: ys.c0 + (r.yB - ys.off), mbp: r.mbp, n: r.n,
        xa: Number.isFinite(r.xmin) ? r.xmin : null, xb: Number.isFinite(r.xmax) ? r.xmax : null, flags: [...flags[k]], dupWith: dupWith[k].map(v => v + 1) } }),
    gaps, stats: { ntokT: nA, ntokP: nB, nmatch: nm, nrunAll: runs.length, dropped, droppedBp, repBp, matchedX, gapParam: SPLIT, minrun: MINRUN, maxocc: MAXOCC },
    notes, truncated, ms: Date.now() - T0, lap,
  }
}
