// 2 つの配列の比較（11-26、段階 4。設計 amipa-lab/plans/selection-inspector.md §6・§7.5）。いつも本当の配列の整列（minimap2）。
//   目的は、構築器が別のノード・別の道筋に置いた配列どうしの相同性を確かめること。共有するノードの区間は、整列の結果に重ねる注記だけ（shared=1）
//   A＝問い合わせ（query）、B＝相手（target）。差分の「挿入」は A にあって B に無い塩基、「欠失」は B にあって A に無い塩基
import { spawn } from 'child_process'
import fs from 'fs'
import os from 'os'
import path from 'path'
import { getDb } from './db'
import { callTrav } from './travClient'

export const CMP_MAX_BP = Number(process.env.AMIPA_CMP_MAX_BP || 1_000_000)   // 入力ごとの上限
const TYPED_MAX_BP = 2_000_000                                                // 貼り付けた配列の合計の上限
const TIMEOUT_MS = Number(process.env.AMIPA_CMP_TIMEOUT_MS || 60_000)
const MAX_RUNNING = Number(process.env.AMIPA_CMP_MAX_RUNNING || 2)             // 同時に走らせる minimap2 の数（それ以上は待たせずに「混んでいる」）
const PAF_MAX = 10 * 1024 * 1024
const MM2 = process.env.AMIPA_MINIMAP2 || 'minimap2'
let running = 0
let mm2Version: string | null = null

export type Slot = { kind: 'node'; name: string } | { kind: 'interval'; path: string; pid?: number; start: number; end: number; hap?: string } | { kind: 'typed-seq'; name: string; seq: string }
const COMP: Record<string, string> = { A: 'T', C: 'G', G: 'C', T: 'A', N: 'N', a: 't', c: 'g', g: 'c', t: 'a', n: 'n' }
export const revcomp = (s: string) => { let o = ''; for (let i = s.length - 1; i >= 0; i--) o += COMP[s[i]] ?? 'N'; return o }

async function seqOf(db: string, s: Slot): Promise<{ name: string; seq: string } | { error: string; status?: number }> {
  if (!s || typeof s !== 'object') return { error: '枠が空' }
  if (s.kind === 'typed-seq') { const seq = String(s.seq || '').replace(/^>.*$/gm, '').replace(/[^A-Za-z]/g, ''); return seq ? { name: s.name || 'typed', seq } : { error: '貼り付けた配列が空' } }
  if (s.kind === 'node') {
    const m = /^n(\d+)$/.exec(s.name || ''); if (!m) return { error: `${s.name} は上の層のノード。配列は葉にしか無い（通る株の区間を置く）` }
    const r = getDb(db).prepare('SELECT seq FROM leaf_seq WHERE leaf_id = ?').get(Number(m[1])) as { seq: any } | undefined
    if (!r) return { error: `${s.name} の配列が DB に無い` }
    const seq = typeof r.seq === 'string' ? r.seq : Buffer.from(r.seq).toString('latin1')
    if (seq.length > CMP_MAX_BP) return { error: `${s.name} は ${seq.length.toLocaleString()} bp。上限 ${CMP_MAX_BP.toLocaleString()} bp`, status: 413 }
    return { name: s.name, seq }
  }
  if (s.kind === 'interval') {
    if (s.end - s.start > CMP_MAX_BP) return { error: `区間が ${(s.end - s.start).toLocaleString()} bp。上限 ${CMP_MAX_BP.toLocaleString()} bp`, status: 413 }
    const r = await callTrav('seqpath', { db, pid: s.pid ?? '', path: s.path, start: s.start, end: s.end })
    if (r.status !== 200 || !r.json?.seq) return { error: r.json?.error || '区間の配列を取れない', status: r.status }
    return { name: `${s.path}:${s.start + 1}-${s.end}`, seq: r.json.seq }
  }
  return { error: '枠の種類が分からない' }
}

export interface Diff { kind: 'SNP' | '挿入' | '欠失' | '逆向き' | 'A だけ' | 'B だけ'; a: number; b: number; len: number; ref?: string; alt?: string; blk?: number }
export interface Block { a0: number; a1: number; b0: number; b1: number; strand: 1 | -1; ident: number; nmatch: number; alen: number; tp: string }
/** PAF（-c --cs）から、整列の区間と違いの一覧。A＝query、B＝target */
export function parsePaf(paf: string, lenA: number, lenB: number): { blocks: Block[]; diffs: Diff[]; identity: number; aligned: number; orientB: 1 | -1 } {
  const blocks: Block[] = []; const cs: string[] = []
  for (const line of paf.split('\n')) {
    if (!line) continue; const f = line.split('\t'); if (f.length < 12) continue
    const tp = (f.find(x => x.startsWith('tp:A:')) || 'tp:A:P').slice(5); if (tp === 'S') continue   // 2 番手の当たりは使わない（P＝主、I＝逆位）
    blocks.push({ a0: +f[2], a1: +f[3], b0: +f[7], b1: +f[8], strand: f[4] === '-' ? -1 : 1, nmatch: +f[9], alen: +f[10], ident: +f[10] ? +f[9] / +f[10] : 0, tp })
    cs.push((f.find(x => x.startsWith('cs:Z:')) || 'cs:Z:').slice(5))
  }
  const fw = blocks.filter(b => b.strand > 0).reduce((s, b) => s + b.a1 - b.a0, 0), rv = blocks.filter(b => b.strand < 0).reduce((s, b) => s + b.a1 - b.a0, 0)
  const orientB: 1 | -1 = rv > fw ? -1 : 1
  const diffs: Diff[] = []
  blocks.forEach((bk, k) => {
    if (bk.strand !== orientB) diffs.push({ kind: '逆向き', a: bk.a0, b: bk.b0, len: bk.a1 - bk.a0, blk: k })
    let t = bk.b0, q = bk.strand > 0 ? bk.a0 : bk.a1; const s = cs[k]; let i = 0
    const adv = (n: number) => { q += bk.strand > 0 ? n : -n }
    const qpos = (n: number) => bk.strand > 0 ? q : q - n
    while (i < s.length && diffs.length < 20000) {
      const c = s[i]
      if (c === ':') { let j = i + 1; while (j < s.length && s[j] >= '0' && s[j] <= '9') j++; const n = +s.slice(i + 1, j); t += n; adv(n); i = j }
      else if (c === '*') { const r = s[i + 1], a = s[i + 2]; diffs.push({ kind: 'SNP', a: qpos(1), b: t, len: 1, ref: r.toUpperCase(), alt: (bk.strand > 0 ? a : COMP[a] ?? a).toUpperCase(), blk: k }); t += 1; adv(1); i += 3 }
      else if (c === '+' || c === '-') { let j = i + 1; while (j < s.length && /[a-zA-Z]/.test(s[j])) j++; const sq = s.slice(i + 1, j); const n = sq.length
        if (c === '+') { diffs.push({ kind: '挿入', a: qpos(n), b: t, len: n, alt: (bk.strand > 0 ? sq : revcomp(sq)).toUpperCase().slice(0, 50), blk: k }); adv(n) }
        else { diffs.push({ kind: '欠失', a: qpos(0), b: t, len: n, ref: sq.toUpperCase().slice(0, 50), blk: k }); t += n }
        i = j }
      else if (c === '~') { let j = i + 1; while (j < s.length && s[j] !== '~' && !(s[j] === ':' )) j++; i = j }   // スプライス（使わない）
      else i++
    }
  })
  // どこにも揃わない範囲（50 bp 以上）
  const uncov = (iv: [number, number][], L: number) => { iv.sort((x, y) => x[0] - y[0]); const out: [number, number][] = []; let p = 0; for (const [a, b] of iv) { if (a - p >= 50) out.push([p, a]); p = Math.max(p, b) } if (L - p >= 50) out.push([p, L]); return out }
  for (const [a, b] of uncov(blocks.map(x => [x.a0, x.a1]), lenA)) diffs.push({ kind: 'A だけ', a, b: -1, len: b - a })
  for (const [a, b] of uncov(blocks.map(x => [x.b0, x.b1]), lenB)) diffs.push({ kind: 'B だけ', a: -1, b: a, len: b - a })
  diffs.sort((x, y) => (x.a < 0 ? Infinity : x.a) - (y.a < 0 ? Infinity : y.a) || x.b - y.b)
  const prim = blocks.filter(b => b.tp !== 'S'); const nm = prim.reduce((s, b) => s + b.nmatch, 0), al = prim.reduce((s, b) => s + b.alen, 0)
  return { blocks, diffs, identity: al ? nm / al : 0, aligned: prim.reduce((s, b) => s + b.a1 - b.a0, 0), orientB }
}

function runMm2(a: string, b: string, short: boolean): Promise<{ paf: string; args: string[] } | { error: string }> {
  return new Promise(resolve => {
    const dir = fs.mkdtempSync(path.join(process.env.TMPDIR || os.tmpdir(), 'amipa-cmp-'))
    const fa = path.join(dir, 'A.fa'), fb = path.join(dir, 'B.fa')
    fs.writeFileSync(fa, `>A\n${a}\n`); fs.writeFileSync(fb, `>B\n${b}\n`)
    // asm20（種の間・株の間の違い）。両方 10 kb 未満の短い配列は k と w を小さくして種を増やす（実測で決めた: 1〜5 kb の挿入どうしで asm20 の既定は当たらないことがあった）
    const args = ['-c', '--cs', '-x', 'asm20', '-t', '1', ...(short ? ['-k', '13', '-w', '5'] : []), fb, fa]
    const p = spawn(MM2, args, { stdio: ['ignore', 'pipe', 'pipe'] }); let out = '', err = '', big = false
    const done = (r: any) => { clearTimeout(tm); try { fs.rmSync(dir, { recursive: true, force: true }) } catch { /* */ } resolve(r) }
    const tm = setTimeout(() => { p.kill('SIGKILL'); done({ error: `minimap2 が ${TIMEOUT_MS / 1000} 秒で終わらないので止めた` }) }, TIMEOUT_MS)
    p.stdout.on('data', d => { if (out.length < PAF_MAX) out += d; else big = true })
    p.stderr.on('data', d => { if (err.length < 4000) err += d })
    p.on('error', e => done({ error: `minimap2 を起動できない（${MM2}）: ${e.message}` }))
    p.on('close', code => { if (code !== 0 && code !== null) done({ error: `minimap2 が失敗（${code}）: ${err.split('\n').slice(-3).join(' ')}` }); else done(big ? { error: 'アラインメントの出力が大きすぎる（10 MB）' } : { paf: out, args }) })
  })
}
function version(): string { if (mm2Version != null) return mm2Version; try { mm2Version = require('child_process').execFileSync(MM2, ['--version'], { timeout: 5000 }).toString().trim() } catch { mm2Version = '' } return mm2Version! }

/** POST /api/compare { db, a, b, orient: 'auto'|'fwd'|'rcB', shared? } */
export async function compare(body: any): Promise<{ status: number; json: any }> {
  const T0 = Date.now(); const db = String(body?.db || '')
  if (!db) return { status: 400, json: { error: 'db が要る' } }
  const [A, B] = await Promise.all([seqOf(db, body.a), seqOf(db, body.b)])
  if ('error' in A) return { status: A.status === 413 ? 413 : 400, json: { error: `A: ${A.error}` } }
  if ('error' in B) return { status: B.status === 413 ? 413 : 400, json: { error: `B: ${B.error}` } }
  if (A.seq.length > CMP_MAX_BP || B.seq.length > CMP_MAX_BP) return { status: 413, json: { error: `配列が長すぎる（A ${A.seq.length.toLocaleString()}・B ${B.seq.length.toLocaleString()} bp。各 ${CMP_MAX_BP.toLocaleString()} bp まで）` } }
  if ((body.a?.kind === 'typed-seq' || body.b?.kind === 'typed-seq') && A.seq.length + B.seq.length > TYPED_MAX_BP) return { status: 413, json: { error: '貼り付けを含む比較は合わせて 2 Mb まで' } }
  if (running >= MAX_RUNNING) return { status: 429, json: { error: `いま比較が ${running} 本走っていて混んでいる。少し待ってからもう一度`, busy: true } }
  const orient = body.orient === 'rcB' ? 'rcB' : body.orient === 'fwd' ? 'fwd' : 'auto'
  const bseq = orient === 'rcB' ? revcomp(B.seq) : B.seq
  running++
  let r: Awaited<ReturnType<typeof runMm2>>
  try { r = await runMm2(A.seq, bseq, A.seq.length < 10_000 && B.seq.length < 10_000) } finally { running-- }
  if ('error' in r) return { status: /秒で終わらない/.test(r.error) ? 504 : 500, json: { error: r.error } }
  const p = parsePaf(r.paf, A.seq.length, bseq.length)
  const notes: string[] = []
  if (!p.blocks.length) notes.push('minimap2 で揃う所が無い（相同でないか、短すぎる・違いが大きすぎる）')
  if (orient === 'auto' && p.orientB < 0) notes.push('主な当たりが逆向き（B を逆相補にすると読みやすい）')
  const out: any = { method: 'minimap2', version: version(), args: r.args.slice(0, -2).join(' '), lenA: A.seq.length, lenB: bseq.length, nameA: A.name, nameB: B.name, orient, rcB: orient === 'rcB',
    orientB: p.orientB, blocks: p.blocks, identity: p.identity, aligned: p.aligned, diffs: p.diffs.slice(0, 5000), nDiffs: p.diffs.length, notes, ms: Date.now() - T0 }
  if (p.diffs.length > 5000) out.truncated = `違い ${p.diffs.length.toLocaleString()} 件のうち先頭 5,000 件`
  // 注記: 共有するノードの区間（同じ DB の株の区間どうしのときだけ）
  if (body.shared && body.a?.kind === 'interval' && body.b?.kind === 'interval') {
    const s = await callTrav('sharednodes', { db, a: body.a, b: body.b, rcB: orient === 'rcB' ? '1' : '' })
    out.shared = s.status === 200 ? s.json : { error: s.json?.error }
  }
  return { status: 200, json: out }
}
