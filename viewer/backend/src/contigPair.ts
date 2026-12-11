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
import { ensureCols, refHidOf, travRefX, type Trav } from './trav'
import { checkCancel } from './travCancel'
import { denseSlice, bpAt } from './travx'

const CAP_T = 4_000_000, CAP_P = 8_000_000   // 読むトークンの上限（対象・相手）。キーに id·2^23＋番号を使うので 2^23 未満
const WHOLE_MAX = 2_000_000   // これ以下のノード数のコンティグは既定で丸ごと（超えると窓の中だけ）
const MAXOCC = 16           // 相手に何回まで出るノードを使うか
const GT = 4000             // 連ねるときの歩みの番号の飛びの上限
const MERGE_TOK = 20_000, MERGE_P = 150_000, PAD_TOK = 2_000   // 相手は間を広めにつなぐ（ヒトで 150k ノード ≈ 8 Mb。行の無い分節重複の写しを取りこぼさない）
const SH = 8_388_608        // 2^23

type Rows = { pid: Int32Array; i0: Int32Array; i1: Int32Array; x0: Int32Array; x1: Int32Array; bp0: Float64Array; byPid: Map<number, number[]>; dirW: Map<number, number> }
function rowsOf(t: Trav): Rows {
  const c = (t as any).__pairRows as Rows | undefined; if (c) return c
  const all = t.db.prepare('SELECT pid, i0, i1, x0, x1, bp0, dir, bp FROM trav').raw(true).all() as number[][]; const n = all.length
  const R: Rows = { pid: new Int32Array(n), i0: new Int32Array(n), i1: new Int32Array(n), x0: new Int32Array(n), x1: new Int32Array(n), bp0: new Float64Array(n), byPid: new Map(), dirW: new Map() }
  for (let k = 0; k < n; k++) { const r = all[k]; R.pid[k] = r[0]; R.i0[k] = r[1]; R.i1[k] = r[2]; R.x0[k] = r[3]; R.x1[k] = r[4]; R.bp0[k] = r[5] ?? 0; R.dirW.set(r[0], (R.dirW.get(r[0]) || 0) + (r[6] >= 0 ? 1 : -1) * (r[7] || 0))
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
// コンティグの短い名前。PanSN の「株#hap#コンティグ」の後に vg の部分パスの印「#0[始まり-終わり]」が付くもの（chrY の MC: HG02055#1#JAHEPK010000106.1#0[0-3985781]）は
//   コンティグ名＋範囲に（以前は最後の # の後だけで「0[0-3985781]」になっていた）
export const tail = (p: string) => { const a = p.split('#'); const z = a[a.length - 1]
  if (a.length >= 4 && /^\d+(\[\d+-\d+\])?$/.test(z)) { const m = z.match(/\[\d+-\d+\]$/); return a[a.length - 2] + (m ? m[0] : '') }
  return z }

export type PairSide = { kind: 'path' | 'hap' | 'ref' | 'cons'; label: string; hid: number; pids: number[] }
function sideOf(t: Trav, spec: string | undefined, dflt: string): PairSide | { error: string } {
  const s = spec || dflt
  if (s === 'cons') return { kind: 'cons', label: 'Consensus', hid: -1, pids: [] }
  if (s === 'ref') { const h = refHidOf(t); return { kind: 'ref', label: t.haps[h] || '参照', hid: h, pids: t.hapPaths[h] || [] } }
  if (s.startsWith('path:')) { const nm = s.slice(5); const pids = t.paths.filter(p => p.path === nm).map(p => p.pid); if (!pids.length) return { error: `コンティグ ${nm} は無い` }; return { kind: 'path', label: nm, hid: t.paths[pids[0]].hid, pids } }
  if (s.startsWith('hap:') || !s.includes(':')) { const nm = s.startsWith('hap:') ? s.slice(4) : s
    let hid = t.haps.indexOf(nm); if (hid < 0) hid = t.haps.findIndex(h => h.split('#')[0] === nm || h === nm + '#0'); if (hid < 0) return { error: `株 ${nm} は無い` }
    return { kind: hid === refHidOf(t) ? 'ref' : 'hap', label: t.haps[hid], hid, pids: t.hapPaths[hid] || [] } }
  return { error: `相手 ${s} は分からない` }
}

type Slice = { pid: number; name: string; s0: number; e0: number; c0: number; c1: number; off: number; xs: number; xe: number; excl?: boolean; trimmed?: boolean; flip?: boolean }
type Iv = { pid: number; s0: number; e0: number; xs: number; xe: number; w: number; excl?: boolean }
function mergeIv(ivs: Iv[], gap: number): Iv[] {
  ivs.sort((a, b) => a.pid - b.pid || a.s0 - b.s0); const out: Iv[] = []
  for (const v of ivs) { const o = out[out.length - 1]
    if (o && o.pid === v.pid && v.s0 <= o.e0 + gap) { o.e0 = Math.max(o.e0, v.e0); o.xs = Math.min(o.xs, v.xs); o.xe = Math.max(o.xe, v.xe); o.w += v.w } else out.push({ ...v }) }
  return out
}

export function travContigPair(t: Trav, q: { tgt: string; par?: string; wx0?: number; wx1?: number; win?: boolean; gap?: number; minrun?: number; rchrom?: string; rs?: number; re?: number }): any {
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

  // ---- 1. 範囲の決め方（11-23 改）: 最後の切り出しは合意座標を使わず、共有するノードで決める ----
  //   窓あり（株単位・「窓の中」・長いコンティグ）: 参照の窓 W＝参照のパスの bp の区間そのもの（go の chr8:6–12.5 Mb。無ければ合意座標の窓から参照の区間を 1 つ見積もる）。
  //     対象・相手（株）は「W のノードを通る部分」。合意座標は候補のコンティグとトークン範囲を探すのにだけ使う（窓の全部の塊の錨の x）
  //   窓なし（コンティグ全体）: 対象＝コンティグ全体、相手（参照・株）は「対象のノードを通る部分」
  const startOf = (pid: number) => pst ? pst[piOf(pid)] ?? 0 : 0
  const RX = sideDb(t, '.refx'); const rxSt = RX ? RX.prepare('SELECT bp, ti FROM refx WHERE pid = ? AND ti <= ? ORDER BY ti DESC LIMIT 1') : null
  const rxBp = RX ? RX.prepare('SELECT bp, ti FROM refx WHERE pid = ? AND bp <= ? ORDER BY bp DESC LIMIT 1') : null
  // パス pid のトークン s0 のコンティグ上の位置（bp の精度）: 手前のいちばん近い既知の点（.refx の点・.trav の行の始まり・パスの頭）から足す
  const posAt = (pid: number, s0: number): number => {
    const ps = startOf(pid); let ti = 0, bp = ps
    for (const k of R.byPid.get(pid) || []) { if (R.i0[k] <= s0 && R.i0[k] > ti) { ti = R.i0[k]; bp = ps + R.bp0[k] } }
    if (rxSt && s0 > ti) { const r = rxSt.get(pid, s0) as { bp: number; ti: number } | undefined; if (r && r.ti > ti) { ti = r.ti; bp = r.bp } }
    if (s0 > ti) { const tk = D.read(piOf(pid), ti, s0); for (let i = 0; i < tk.length; i++) bp += BP[tk[i]] }
    return bp
  }
  // パス pid の bp 区間 [b0, b1)（コンティグ上の位置）に掛かるトークン範囲。手前の既知の点から読み進める
  const tokOfBp = (pid: number, b0: number, b1: number): [number, number] | null => {
    const ps = startOf(pid); let ti = 0, bp = ps
    for (const k of R.byPid.get(pid) || []) { const b = ps + R.bp0[k]; if (b <= b0 && R.i0[k] > ti) { ti = R.i0[k]; bp = b } }
    if (rxBp) { const r = rxBp.get(pid, b0) as { bp: number; ti: number } | undefined; if (r && r.ti > ti) { ti = r.ti; bp = r.bp } }
    const nt = t.paths[pid].ntok; const pi = piOf(pid); let s0 = -1
    for (let a = ti; a < nt; a += 65536) { const tk = D.read(pi, a, Math.min(nt, a + 65536))
      for (let i = 0; i < tk.length; i++) { const L = BP[tk[i]] || 0; if (s0 < 0 && bp + L > b0) s0 = a + i; if (bp >= b1) return s0 < 0 ? null : [s0, a + i]; bp += L } }
    return s0 < 0 ? null : [s0, nt]
  }
  // ノードの集合（dense id のビット集合）と、その集合のノードの x（候補探しの合意座標）
  const N = XD.length; const mkSet = () => new Uint32Array((N >> 5) + 1)
  const has = (S: Uint32Array, d: number) => (S[d >> 5] >>> (d & 31)) & 1
  const xmOf = (ids: Int32Array): [number, number][] => { const xs: number[] = []; for (let i = 0; i < ids.length; i++) { const xd = XD[ids[i]]; if (xd >= 0) xs.push(xd) } xs.sort((a, b) => a - b)
    const out: [number, number][] = []; let a = -1, b = -1; for (const v of xs) { if (a >= 0 && v <= b + 2000) b = v; else { if (a >= 0) out.push([a, b]); a = b = v } } if (a >= 0) out.push([a, b]); return out }
  const xHitIn = (xm: [number, number][], a: number, b: number) => { let lo = 0, hi = xm.length - 1; while (lo <= hi) { const m = (lo + hi) >> 1; if (xm[m][1] < a) lo = m + 1; else hi = m - 1 } return lo < xm.length && xm[lo][0] <= b }
  // pids のうち集合 S のノードを通る部分（トークン範囲）。候補＝xm に掛かる行のトークン範囲（前後に余白・近いものはつなぐ）＋冗長なコンティグ（.excl・短いもの丸ごと）。
  //   候補を読み、S のノードに当たるトークンを、コンティグ上の隙間 gapTol 以下ならつなぎ、当たりの合計が minHit 以上の部分を返す（端は当たりのノード）
  const portions = (pids: number[], hid: number, S: Uint32Array, xm: [number, number][], gapTol: number, minHit: number, cap: number, sPos: (d: number) => number): { ivs: Iv[]; capped: boolean } => {
    let cand: Iv[] = []
    for (const pid of pids) { if (t.paths[pid].excluded) continue; const nt = t.paths[pid].ntok
      for (const k of R.byPid.get(pid) || []) if (xHitIn(xm, R.x0[k], R.x1[k])) cand.push({ pid, s0: Math.max(0, R.i0[k] - PAD_TOK), e0: Math.min(nt, R.i1[k] + 1 + PAD_TOK), xs: R.x0[k], xe: R.x1[k], w: R.i1[k] - R.i0[k] + 1 }) }
    cand = mergeIv(cand, MERGE_P)
    const E = sideDb(t, '.excl')
    if (E && hid >= 0) { try { const st = E.prepare('SELECT pid, x0, x1 FROM excl WHERE hid = ?'); const seen = new Set<number>()
      for (const e of st.all(hid) as { pid: number; x0: number; x1: number }[]) { if (seen.has(e.pid) || !pids.includes(e.pid) || !xHitIn(xm, e.x0, e.x1)) continue; seen.add(e.pid); const p = t.paths[e.pid]; if (!p || p.ntok > 300_000) continue
        cand.push({ pid: e.pid, s0: 0, e0: p.ntok, xs: e.x0, xe: e.x1, w: p.ntok, excl: true }) } } catch { /* 古い形式は使わない */ } }
    let capped = false; { const tot = cand.reduce((a, v) => a + v.e0 - v.s0, 0); if (tot > 3 * cap) { cand.sort((a, b) => b.w - a.w); const keep: Iv[] = []; let n = 0; for (const v of cand) { if (n + v.e0 - v.s0 > 3 * cap) { capped = true; continue } n += v.e0 - v.s0; keep.push(v) } cand = keep } }
    // 当たりの塊: パスごとに [始まりのトークン, 終わりのトークン+1, 始まり bp, 終わり bp, 当たり bp, S での位置の例]
    type Hit = { pid: number; s0: number; e0: number; b0: number; b1: number; hb: number; sp: number[]; excl?: boolean }
    const hits: Hit[] = []
    for (const v of cand) { checkCancel(); const pi = piOf(v.pid); const tk = D.read(pi, v.s0, v.e0); let c = posAt(v.pid, v.s0); let cur: Hit | null = null
      for (let i = 0; i < tk.length; i++) { const d = tk[i]; const L = BP[d] || 0
        if (has(S, d)) { if (cur && c - cur.b1 <= gapTol) { cur.e0 = v.s0 + i + 1; cur.b1 = c + L; cur.hb += L; if (cur.sp.length < 64 && (i & 63) === 0) cur.sp.push(sPos(d)) }
          else { cur = { pid: v.pid, s0: v.s0 + i, e0: v.s0 + i + 1, b0: c, b1: c + L, hb: L, sp: [sPos(d)], excl: v.excl }; hits.push(cur) } }
        c += L } }
    hits.sort((a, b) => a.pid - b.pid || a.b0 - b.b0)
    const merged: Hit[] = []; for (const h of hits) { const o = merged[merged.length - 1]; if (o && o.pid === h.pid && h.b0 - o.b1 <= gapTol) { o.e0 = Math.max(o.e0, h.e0); o.b1 = Math.max(o.b1, h.b1); o.hb += h.hb; o.sp.push(...h.sp.slice(0, 16)) } else merged.push({ ...h, sp: [...h.sp] }) }
    let ivs: Iv[] = merged.filter(h => h.hb >= minHit).map(h => { const sp = h.sp.filter(v => v >= 0).sort((a, b) => a - b); return { pid: h.pid, s0: h.s0, e0: h.e0, xs: sp.length ? sp[sp.length >> 1] : 0, xe: 0, w: h.hb, excl: h.excl } })
    // 上限: 当たりの多い順に
    const tot = ivs.reduce((a, v) => a + v.e0 - v.s0, 0); if (tot > cap) { ivs.sort((a, b) => b.w - a.w); const keep: Iv[] = []; let n = 0; for (const v of ivs) { if (n + v.e0 - v.s0 > cap) { capped = true; continue } n += v.e0 - v.s0; keep.push(v) } ivs = keep }
    ivs.sort((a, b) => a.xs - b.xs)   // xs＝S の中での位置（参照の窓・対象の順）の中央値
    return { ivs, capped }
  }
  // 表示の向き（11-23）: コンティグ（同じ名前の断片を合わせる）の向きを、全体の .trav の行の向き（bp で重み）で合意座標に揃える。逆なら逆相補で表示
  const flipC = new Map<string, boolean>()
  const flipOf = (pid: number): boolean => { const nm = t.paths[pid].path; let f = flipC.get(nm); if (f === undefined) { let w = 0; for (const p of t.paths) if (p.path === nm) w += R.dirW.get(p.pid) || 0; f = w < 0; flipC.set(nm, f) } return f }
  type Side = { id: Int32Array; ori: Uint8Array; pos: Float64Array; len: Int32Array; sl: Int32Array; slices: Slice[]; total: number }
  const load = (ivs: Iv[]): Side => {
    const n = ivs.reduce((a, v) => a + v.e0 - v.s0, 0); const S: Side = { id: new Int32Array(n), ori: new Uint8Array(n), pos: new Float64Array(n), len: new Int32Array(n), sl: new Int32Array(n), slices: [], total: 0 }
    let k = 0, off = 0
    // 逆相補で表示するコンティグ（flipOf）は、トークンを後ろから並べ、向きを反転し、軸の位置を c1 → c0 に（表示の順＝軸の昇順は保つ）
    ivs.forEach((v, si) => { const pi = piOf(v.pid); const tk = D.read(pi, v.s0, v.e0); const or = D.readOri(pi, v.s0, v.e0); const c0 = posAt(v.pid, v.s0); let c = c0
      const fl = flipOf(v.pid)
      if (!fl) for (let i = 0; i < tk.length; i++) { const d = tk[i]; const L = BP[d] || 0; S.id[k] = d; S.ori[k] = or[i]; S.pos[k] = off + (c - c0); S.len[k] = L; S.sl[k] = si; c += L; k++ }
      else { let tot = 0; for (let i = 0; i < tk.length; i++) tot += BP[tk[i]] || 0; c = c0 + tot; let p = 0
        for (let i = tk.length - 1; i >= 0; i--) { const d = tk[i]; const L = BP[d] || 0; S.id[k] = d; S.ori[k] = or[i] ? 0 : 1; S.pos[k] = off + p; S.len[k] = L; S.sl[k] = si; p += L; k++ } }
      S.slices.push({ pid: v.pid, name: t.paths[v.pid].path, s0: v.s0, e0: v.e0, c0, c1: c, off, xs: v.xs, xe: v.xe, excl: v.excl, flip: fl }); off += c - c0 })
    S.total = off; return S
  }
  // 集合 S（Side のトークン）と、id → Side での位置（並べ替えたキーの 2 分探索）
  const setOf = (A: Side) => { const S = mkSet(); for (let i = 0; i < A.id.length; i++) { const d = A.id[i]; S[d >> 5] |= 1 << (d & 31) } return S }
  const posFn = (A: Side) => { const kk = new Float64Array(A.id.length); for (let i = 0; i < A.id.length; i++) kk[i] = A.id[i] * SH + i; kk.sort()
    return (d: number) => { let lo = 0, hi = kk.length; const key = d * SH; while (lo < hi) { const m = (lo + hi) >> 1; if (kk[m] < key) lo = m + 1; else hi = m } return lo < kk.length && Math.floor(kk[lo] / SH) === d ? A.pos[kk[lo] - d * SH] : -1 } }

  // 合意座標を相手に（11-23）: 対象の錨の合意座標 x の塊ごとに、その範囲の列の錨ノード（.travx の dense_of_x、列ごとに 1 つ＝厳密）を順に並べた 1 本の配列とみなす。
  //   縦の位置は錨の bp を足したもの（座標の名前は合意座標の累積 bp）。.travx が無い DB は対象が通る錨だけを x の順に並べる（近似）
  let consApprox = false
  //   11-23: 縦は Linear の窓の列（force）＋窓の外で対象が通る塊（2,000 列の間隔で塊にし、5 kb 以上の塊だけ。まばらな錨が 2,000 万列に広がって縦軸を占めた）
  const loadCons = (A: Side | null, force?: [number, number] | null): Side => {
    const xs: [number, number][] = []; if (A) for (let i = 0; i < A.id.length; i++) { const xd = XD[A.id[i]]; if (xd >= 0) xs.push([xd, A.len[i]]) } xs.sort((a, b) => a[0] - b[0])
    const fine: { a: number; b: number; w: number }[] = []; for (const [x, w] of xs) { const o = fine[fine.length - 1]; if (o && x - o.b <= 2000) { o.b = x; o.w += w } else fine.push({ a: x, b: x, w }) }
    const minW = A ? Math.max(5000, 0.002 * A.total) : Infinity; let kept = fine.filter(c => c.w >= minW); if (force) kept.push({ a: force[0], b: force[1], w: Infinity }); if (!kept.length) kept = fine
    kept.sort((a, b) => a.a - b.a); const keep: { a: number; b: number; w: number }[] = []; for (const c of kept) { const o = keep[keep.length - 1]; if (o && c.a - o.b <= 20_000) { o.b = Math.max(o.b, c.b); o.w += c.w } else keep.push({ ...c }) }
    const tx = t.tx; const n0 = keep.reduce((a, c) => a + c.b - c.a + 1, 0)
    if (!tx || n0 > CAP_P) consApprox = true
    const parts: { a: number; ids: Int32Array }[] = []
    for (const c of keep) { const ids = !consApprox && tx ? denseSlice(tx, c.a, c.b) : null
      if (ids) parts.push({ a: c.a, ids }); else { consApprox = true; const u = [...new Set(xs.filter(([x]) => x >= c.a && x <= c.b).map(([x]) => x))]; parts.push({ a: c.a, ids: Int32Array.from(u.map(x => -x - 2)) }) } }
    const n = parts.reduce((a, p) => a + p.ids.length, 0); const S: Side = { id: new Int32Array(n), ori: new Uint8Array(n).fill(1), pos: new Float64Array(n), len: new Int32Array(n), sl: new Int32Array(n), slices: [], total: 0 }
    // 近似のとき（-x-2 で x を持たせた）: x → 錨のノードは対象のトークンから引く
    const anchorAt = new Map<number, number>(); if (consApprox && A) for (let i = 0; i < A.id.length; i++) { const xd = XD[A.id[i]]; if (xd >= 0) anchorAt.set(xd, A.id[i]) }
    let k = 0, off = 0
    parts.forEach((p, si) => { let c = 0
      for (let i = 0; i < p.ids.length; i++) { let d = p.ids[i]; if (d <= -2) d = anchorAt.get(-d - 2) ?? -1; const L = d >= 0 ? BP[d] || 0 : 0; S.id[k] = d >= 0 ? d : 0; S.pos[k] = off + c; S.len[k] = L; S.sl[k] = si; c += L; k++ }
      const b0 = tx ? bpAt(tx, p.a) ?? 0 : 0
      S.slices.push({ pid: -1, name: 'Consensus', s0: p.a, e0: p.a + p.ids.length, c0: b0, c1: b0 + c, off, xs: p.a, xe: p.a + p.ids.length - 1 }); off += c })
    S.total = off; return S
  }
  const tPids = tg.pids.filter(p => !t.paths[p].excluded)
  // 株単位で「コンティグ全体」: 窓のノードを通るコンティグを丸ごと（上限を超えるなら窓の部分のまま）
  const wholeOf = (ivs: Iv[]): Iv[] => { const seen = new Map<number, Iv>(); for (const v of ivs) if (!seen.has(v.pid)) seen.set(v.pid, { ...v, s0: 0, e0: t.paths[v.pid].ntok })
    const w = [...seen.values()]; if (w.reduce((a, v) => a + v.e0 - v.s0, 0) > CAP_T) { notes.push('コンティグ全体だと上限を超えるので窓の部分だけ'); return ivs } return w }
  if (tg.kind === 'path' && !tPids.length) return { error: '冗長なコンティグ（同じ株の別のコンティグに含まれる）なので .trav の行が無く、範囲を決められない' }
  const totTok = tPids.reduce((a, p) => a + t.paths[p].ntok, 0)
  const whole = tg.kind === 'path' && !q.win && totTok <= WHOLE_MAX
  if (tg.kind === 'path' && !q.win && !whole) notes.push(`コンティグが長い（${totTok.toLocaleString()} ノード）ので窓の中だけ`)
  const refHid = refHidOf(t)
  let A: Side, B: Side, refWin: any = null
  if (!whole) {
    // 参照の窓 W（11-23 改）: Linear の窓 [wx0, wx1] に錨の x が入る参照のトークンの区間（パスごとに、2 万ノード以内の間はつなぐ。錨 50 個未満の区間は捨てる）。
    //   go の参照の区間（rchrom/rs/re）があればそれも足す。W は複数の区間（Y では端から並べる）になりうる。合意座標は「どの参照の区間が窓に見えているか」を決めるのにだけ使う
    const wIvs: Iv[] = []
    if (win) for (const pid of t.hapPaths[refHid] || []) { if (t.paths[pid].excluded) continue; const ivs: Iv[] = []
      for (const k of R.byPid.get(pid) || []) { if (R.x1[k] < win[0] || R.x0[k] > win[1]) continue; const tk = D.read(piOf(pid), R.i0[k], R.i1[k] + 1); let a = -1, b = -1, n = 0
        for (let i = 0; i < tk.length; i++) { const xd = XD[tk[i]]; if (xd >= win[0] && xd <= win[1]) { if (a < 0) a = i; b = i; n++ } }
        if (a >= 0) ivs.push({ pid, s0: R.i0[k] + a, e0: R.i0[k] + b + 1, xs: 0, xe: 0, w: n }) }
      for (const v of mergeIv(ivs, MERGE_TOK)) if (v.w >= 50) wIvs.push(v) }
    if (q.rchrom && q.rs != null && q.re != null) {
      const rx = travRefX(t, { chrom: q.rchrom, start: q.rs, end: q.re }); if (!rx.ok || rx.pid == null) return { error: `参照の窓 ${q.rchrom}:${q.rs}-${q.re} が見つからない（${rx.reason || ''}）` }
      const tr = tokOfBp(rx.pid, q.rs, q.re); if (tr) wIvs.push({ pid: rx.pid, s0: tr[0], e0: tr[1], xs: 0, xe: 0, w: 1 })
    }
    if (!wIvs.length) return { error: win ? '窓に参照が通っていないので窓を決められない（Y を Consensus にするか、参照の通る所で開く）' : '窓（x0, x1）か参照の区間が要る' }
    let wm = mergeIv(wIvs, 0).sort((a, b) => a.pid - b.pid || a.s0 - b.s0)
    { const tot = wm.reduce((a, v) => a + v.e0 - v.s0, 0); if (tot > CAP_P) { wm = [...wm].sort((a, b) => b.w - a.w); const keep: Iv[] = []; let n = 0; for (const v of wm) { if (n + v.e0 - v.s0 > CAP_P) continue; n += v.e0 - v.s0; keep.push(v) } wm = keep.sort((a, b) => a.pid - b.pid || a.s0 - b.s0); truncated = '参照の窓が広いので一部だけ' } }
    const W = load(wm); const WS = setOf(W), wPos = posFn(W), wxm = xmOf(W.id); const wbp = W.total
    refWin = W.slices.map(sl => ({ name: sl.name, c0: sl.c0, c1: sl.c1 }))
    const gapTol = Math.min(5e6, Math.max(2e5, 0.3 * wbp)), minHit = Math.max(5000, 0.002 * wbp)
    mark('refwin')
    // 対象
    if (tg.kind === 'cons') A = loadCons(null, win)
    else if (tg.kind === 'ref' && tPids.length === (t.hapPaths[refHid] || []).length) A = W
    else { const r = portions(tPids, tg.hid, WS, wxm, gapTol, tg.kind === 'path' ? 1000 : minHit, CAP_T, wPos); if (!r.ivs.length) return { error: '参照の窓のノードを通らない' }; if (r.capped) truncated = `対象が多い（上限 ${CAP_T.toLocaleString()} ノード）ので一部だけ`; A = load(q.win || tg.kind !== 'hap' ? r.ivs : wholeOf(r.ivs)) }
    mark('readT')
    // 相手
    if (pa.kind === 'cons') B = tg.kind === 'cons' ? A : loadCons(A, win)
    else if (pa.kind === 'ref') B = W
    else if (pa.kind === 'path' && pa.pids.reduce((a, p) => a + t.paths[p].ntok, 0) <= CAP_P) B = load(pa.pids.map(pid => ({ pid, s0: 0, e0: t.paths[pid].ntok, xs: startOf(pid), xe: 0, w: 1, excl: !!t.paths[pid].excluded })).sort((a, b) => a.xs - b.xs))
    else { const r = portions(pa.pids, pa.hid, WS, wxm, gapTol, minHit, CAP_P, wPos); if (!r.ivs.length) return { error: `${pa.label} は参照の窓のノードを通らない` }; if (r.capped) truncated = (truncated ? truncated + '。' : '') + `相手が多い（上限 ${CAP_P.toLocaleString()} ノード）ので一部だけ`; B = load(r.ivs) }
    mark('readP')
  } else {
    A = load(tPids.map(pid => ({ pid, s0: 0, e0: t.paths[pid].ntok, xs: startOf(pid), xe: 0, w: 1 })).sort((a, b) => a.xs - b.xs)); mark('readT')
    if (pa.kind === 'cons') B = loadCons(A)
    else if (pa.kind === 'path' && pa.pids.reduce((a, p) => a + t.paths[p].ntok, 0) <= CAP_P) B = load(pa.pids.map(pid => ({ pid, s0: 0, e0: t.paths[pid].ntok, xs: startOf(pid), xe: 0, w: 1, excl: !!t.paths[pid].excluded })).sort((a, b) => a.xs - b.xs))
    else { const AS = setOf(A), aPos = posFn(A); const r = portions(pa.pids, pa.hid, AS, xmOf(A.id), Math.min(5e6, Math.max(2e5, 0.3 * A.total)), Math.max(2000, 0.002 * A.total), CAP_P, aPos)
      if (!r.ivs.length) return { error: `${pa.label} はこのコンティグのノードを通らない` }; if (r.capped) truncated = `相手が多い（上限 ${CAP_P.toLocaleString()} ノード）ので一部だけ`; B = load(r.ivs) }
    mark('readP')
  }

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
  if (!(refWin && pa.kind === 'ref')) { const lo = new Float64Array(B.slices.length).fill(Infinity), hi = new Float64Array(B.slices.length).fill(-Infinity)
    for (const r of kept) { lo[r.ps] = Math.min(lo[r.ps], r.yA, r.yB); hi[r.ps] = Math.max(hi[r.ps], r.yA, r.yB) }
    const ns: Slice[] = []; const map = new Int32Array(B.slices.length).fill(-1); const shift = new Float64Array(B.slices.length); let off = 0
    B.slices.forEach((sl, si) => { if (!(hi[si] >= lo[si])) return; const len = sl.c1 - sl.c0; const pad = Math.max(2000, (hi[si] - lo[si]) * 0.02)
      const a = Math.round(Math.max(sl.off, lo[si] - pad)), b = Math.round(Math.min(sl.off + len, hi[si] + pad))
      map[si] = ns.length; shift[si] = off - a; ns.push({ ...sl, c0: sl.flip ? sl.c1 - (b - sl.off) : sl.c0 + (a - sl.off), c1: sl.flip ? sl.c1 - (a - sl.off) : sl.c0 + (b - sl.off), off, trimmed: a > sl.off || b < sl.off + len } as Slice); off += b - a })
    for (const r of kept) { r.yA += shift[r.ps]; r.yB += shift[r.ps]; r.ps = map[r.ps] }
    B.slices = ns; B.total = off }
  const cAt = (sl: Slice, g: number) => sl.flip ? sl.c1 - (g - sl.off) : sl.c0 + (g - sl.off)
  // ---- 5. 印 ----
  const tn = (r: Run) => A.slices[r.ts].name, pn = (r: Run) => B.slices[r.ps].name
  const flags = kept.map(() => new Set<string>())
  // ---- 主な対応（11-23）: 横の順に区間をつなぐ鎖の得点（一致 bp − 0.1×(横の隙間＋縦の跳び)）が最大になる鎖を選ぶ（向きの切り替えは跳びとして数えるだけ）。
  //   鎖に入らず、横も縦も主な区間と重ならない区間は主な区間に足す。残り（主な区間と横か縦で 1 kb 以上重なる）は「重複の写し」で、重なりの最も大きい主な区間に付ける。
  //   自分自身との比較では主な区間は対角線 1 本になり、分節重複の写し（同じノードに合わさった逆向きの写しなど）はすべて写しになる
  const n = kept.length; const ALPHA = 0.1, XPEN = 50_000
  const yS = (r: Run) => r.yA, yE = (r: Run) => r.yB
  const ordX = kept.map((_, k) => k).sort((p, q) => kept[p].x0 - kept[q].x0 || kept[q].mbp - kept[p].mbp)
  const sc = new Float64Array(n), prev = new Int32Array(n).fill(-1)
  for (let ii = 0; ii < n; ii++) { const j = ordX[ii]; const rj = kept[j]; let best = 0, bi = -1
    for (let hh = ii - 1; hh >= 0 && hh >= ii - 400; hh--) { const i = ordX[hh]; const ri = kept[i]; if (ri.x1 > rj.x0 + Math.max(DUPMIN, 0.1 * Math.min(ri.x1 - ri.x0, rj.x1 - rj.x0))) continue
      let pen = 0; if (ri.ts === rj.ts) { pen = ALPHA * (Math.max(0, rj.x0 - ri.x1) + (ri.ps === rj.ps ? Math.abs(yS(rj) - yE(ri)) : XPEN / ALPHA)) }
      const v = sc[i] - pen; if (v > best) { best = v; bi = i } }
    sc[j] = rj.mbp + best; prev[j] = bi }
  const xOv = (p: Run, r: Run) => Math.min(p.x1, r.x1) - Math.max(p.x0, r.x0)
  const yOv = (p: Run, r: Run) => p.ps === r.ps ? Math.min(Math.max(p.yA, p.yB), Math.max(r.yA, r.yB)) - Math.max(Math.min(p.yA, p.yB), Math.min(r.yA, r.yB)) : -1
  // 重なりを「写し」と見る閾値: 1 kb 以上かつ短い方の 1 割以上（切れ目の両側の区間は数 kb 重なることがある。fly の 3R の逆位の端で 7 kb）
  const big = (p: Run, r: Run, ov: number) => ov >= Math.max(DUPMIN, 0.1 * Math.min(p.x1 - p.x0, r.x1 - r.x0))
  const prim = new Uint8Array(n); { let e = -1; for (let k = 0; k < n; k++) if (e < 0 || sc[k] > sc[e]) e = k; while (e >= 0) { prim[e] = 1; e = prev[e] } }
  // 鎖の中でも縦が重なる区間（相手の同じ所に対象の 2 か所が来る）は、大きい方だけ主な区間に残す
  { const acc: number[] = []; for (const k of kept.map((_, k) => k).filter(k => prim[k]).sort((p, q) => kept[q].mbp - kept[p].mbp)) { if (acc.some(m => big(kept[m], kept[k], yOv(kept[m], kept[k])) || big(kept[m], kept[k], xOv(kept[m], kept[k])))) prim[k] = 0; else acc.push(k) } }
  // 鎖の外: 大きい順に、主な区間と重ならなければ主な区間へ
  for (const k of kept.map((_, k) => k).filter(k => !prim[k]).sort((p, q) => kept[q].mbp - kept[p].mbp)) {
    let free = true; for (let m = 0; m < n && free; m++) if (prim[m] && (big(kept[m], kept[k], xOv(kept[m], kept[k])) || big(kept[m], kept[k], yOv(kept[m], kept[k])))) free = false
    if (free) prim[k] = 1 }
  const parent = new Int32Array(n).fill(-1), copies: number[][] = kept.map(() => [])
  for (let k = 0; k < n; k++) { if (prim[k]) continue; const r = kept[k]; let bx = -1, bv = -1, by = -1, bw = -1
    for (let m = 0; m < n; m++) { if (!prim[m]) continue; const xo = xOv(kept[m], r), yo = yOv(kept[m], r); if (xo > bv) { bv = xo; bx = m } if (yo > bw) { bw = yo; by = m } }
    const pm = bv >= DUPMIN ? bx : by
    // 横も縦も同じ主な区間に重なり向きが逆＝その場所の中の短い逆位（自分自身との比較では回文の写しなので写しのまま）
    if (pm >= 0 && xOv(kept[pm], r) >= DUPMIN && yOv(kept[pm], r) >= DUPMIN && kept[pm].s !== r.s && tn(r) !== pn(r)) { prim[k] = 1; flags[k].add('入れ子の逆位'); continue }
    parent[k] = pm; if (pm >= 0) copies[pm].push(k); flags[k].add(r.s > 0 ? '重複の写し（順）' : '重複の写し（逆）') }
  // 向き（主な区間だけ）: 逆向きの主な区間は、その対象コンティグか相手コンティグに同じ向きの主な区間（5 kb 以上）もあれば「逆位」（切れ目が見えている）、無ければ「向き逆」
  const tBlue = new Set<string>(), pBlue = new Set<string>(); for (let k = 0; k < n; k++) { const r = kept[k]; if (prim[k] && r.s > 0 && r.mbp >= 5000) { tBlue.add(tn(r)); pBlue.add(pn(r)) } }
  kept.forEach((r, k) => { if (!prim[k] || r.s > 0 || flags[k].has('入れ子の逆位')) return; flags[k].add(tBlue.has(tn(r)) || pBlue.has(pn(r)) ? '逆位' : '向き逆') })
  // 対応なし: 各対象の範囲の中で、どの区間にも入らない横の範囲
  const gaps: any[] = []
  A.slices.forEach((sl, si) => { const iv = kept.filter(r => r.ts === si).map(r => [r.x0, r.x1]).sort((a, b) => a[0] - b[0]); let cur = sl.off; const end = sl.off + (sl.c1 - sl.c0)
    const add = (a: number, b: number) => { if (b - a < MINGAP) return
      // その範囲の合意座標（錨のノードの x）: 歩みを 2 分探索して前後の錨を見る
      let lo = 0, hi = nA; while (lo < hi) { const m = (lo + hi) >> 1; if (A.pos[m] < a) lo = m + 1; else hi = m } let xa = Infinity, xb = -Infinity
      for (let i = Math.max(0, lo - 200); i < nA && A.pos[i] <= b + 1; i++) { if (A.sl[i] !== si) continue; const xd = XD[A.id[i]]; if (xd >= 0) { xa = Math.min(xa, xd); xb = Math.max(xb, xd) } if (i - lo > 200_000) break }
      gaps.push({ ts: si, x0: a, x1: b, tc0: cAt(sl, a), tc1: cAt(sl, b), xa: Number.isFinite(xa) ? xa : null, xb: Number.isFinite(xb) ? xb : null }) }
    for (const [a, b] of iv) { if (a > cur) add(cur, a); cur = Math.max(cur, b) } if (end > cur) add(cur, end) })
  mark('flags')
  // 縦だけにある範囲（11-23）: 相手の各範囲で、どの主な区間・写しにも入らない縦の範囲（1 kb 以上、最大 500 個）。参照にだけある配列（GRCh38 chr8:12.28–12.35 Mb など）がここに出る
  const ygaps: any[] = []
  B.slices.forEach((sl, si) => { const iv = kept.filter(r => r.ps === si).map(r => [Math.min(r.yA, r.yB), Math.max(r.yA, r.yB)]).sort((a, b) => a[0] - b[0]); let cur = sl.off; const end = sl.off + (sl.c1 - sl.c0)
    const add = (a: number, b: number) => { if (b - a >= MINGAP && ygaps.length < 500) ygaps.push({ ps: si, y0: a, y1: b, pc0: cAt(sl, a), pc1: cAt(sl, b) }) }
    for (const [a, b] of iv) { if (a > cur) add(cur, a); cur = Math.max(cur, b) } if (end > cur) add(cur, end) })
  const matchedX = (() => { let s = 0; A.slices.forEach((sl, si) => { const iv = kept.filter(r => r.ts === si).map(r => [r.x0, r.x1]).sort((a, b) => a[0] - b[0]); let cur = -Infinity; for (const [a, b] of iv) { const lo = Math.max(a, cur); if (b > lo) s += b - lo; cur = Math.max(cur, b) } }); return s })()
  const out = (S: Side) => S.slices.map(s => s.pid < 0 ? { pid: -1, name: s.name, short: 'cons', hap: '', c0: s.c0, c1: s.c1, off: s.off, len: s.c1 - s.c0, s0: s.s0, e0: s.e0, ntokPath: 0, whole: false, trimmed: !!s.trimmed, flip: false, excl: false, cons: true, cx0: s.xs, cx1: s.xe } : ({ pid: s.pid, name: s.name, short: tail(s.name), hap: t.haps[t.paths[s.pid].hid] || '', c0: s.c0, c1: s.c1, off: s.off, len: s.c1 - s.c0, s0: s.s0, e0: s.e0, ntokPath: t.paths[s.pid].ntok, whole: s.s0 === 0 && s.e0 === t.paths[s.pid].ntok && !s.trimmed, trimmed: !!s.trimmed, flip: !!s.flip, excl: !!s.excl }))
  return {
    target: { kind: tg.kind, label: tg.label, hid: tg.hid }, partner: { kind: pa.kind, label: pa.label, hid: pa.hid }, whole, refWin, win,
    xsegs: out(A), ysegs: out(B), X: A.total, Y: B.total,
    runs: kept.map((r, k) => { const xs = A.slices[r.ts], ys = B.slices[r.ps]
      return { k: k + 1, ts: r.ts, ps: r.ps, s: r.s, x0: r.x0, x1: r.x1, y0: r.yA, y1: r.yB, tc0: cAt(xs, r.x0), tc1: cAt(xs, r.x1), pc0: cAt(ys, r.yA), pc1: cAt(ys, r.yB), mbp: r.mbp, n: r.n,
        xa: Number.isFinite(r.xmin) ? r.xmin : null, xb: Number.isFinite(r.xmax) ? r.xmax : null, flags: [...flags[k]], primary: !!prim[k], parent: parent[k] >= 0 ? parent[k] + 1 : null, copies: copies[k].map(v => v + 1) } }),
    gaps, ygaps, stats: { ntokT: nA, ntokP: nB, nmatch: nm, nrunAll: runs.length, dropped, droppedBp, repBp, matchedX, gapParam: SPLIT, minrun: MINRUN, maxocc: MAXOCC },
    consApprox, notes, truncated, ms: Date.now() - T0, lap,
  }
}
