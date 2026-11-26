// distill サイドカー（numpy .npy）の部分読み。p_tok（全パスのトークン＝dense id を連結）を、パスとトークン範囲を指定してバイト位置で読む。
// Blocks パネルの「座位ごとのアレル」（錨の間の各株のノード列）を、Ctx も Python も無しに TS で作るため。
import fs from 'fs'
import path from 'path'
import { checkCancel } from './travCancel'
import { sharedArray, onEvict } from './sharedState'

interface Npy { fd: number; dtype: 'int32' | 'int64' | 'uint32'; itemsize: number; dataOffset: number; n: number }

function openNpy(file: string): Npy {
  const fd = fs.openSync(file, 'r')
  const head = Buffer.alloc(128); fs.readSync(fd, head, 0, 128, 0)
  if (head.toString('latin1', 0, 6) !== '\x93NUMPY') throw new Error('not npy: ' + file)
  const major = head[6]; const hlen = major === 1 ? head.readUInt16LE(8) : head.readUInt32LE(8); const hstart = major === 1 ? 10 : 12
  const hbuf = Buffer.alloc(hlen); fs.readSync(fd, hbuf, 0, hlen, hstart); const h = hbuf.toString('latin1')
  const m = /'descr':\s*'([<|=]?)([iu])(\d)'/.exec(h); if (!m) throw new Error('npy descr: ' + h)
  const bytes = Number(m[3]); const dtype = (m[2] === 'u' ? 'uint32' : (bytes === 8 ? 'int64' : 'int32')) as Npy['dtype']
  const sm = /'shape':\s*\((\d+),?\)/.exec(h); const n = sm ? Number(sm[1]) : 0
  if (/'fortran_order':\s*True/.test(h)) throw new Error('fortran order not supported')
  return { fd, dtype, itemsize: bytes, dataOffset: hstart + hlen, n }
}

// demo-workers（11-26）: 配列は SharedArrayBuffer に置いて isolate の間で 1 つだけ持つ（sharedState.ts）。台帳の捨てる単位は DB の名前
const groupOf = (dir: string) => path.basename(dir).replace(/\.distill$/, '')
export class Distill {
  private ori: Npy | null | undefined
  private tokMem: Buffer | null = null; private oriMem: Buffer | null | undefined
  dir: string; tok: Npy; off: BigInt64Array | Int32Array; names: string[]; pidx: Map<string, number>
  constructor(dir: string) {
    this.dir = dir
    this.tok = openNpy(path.join(dir, 'p_tok.npy')); this.tokMem = loadWhole(this.tok, dir, 'p_tok')
    const o = openNpy(path.join(dir, 'p_off.npy')); const ob = Buffer.alloc(o.n * o.itemsize); fs.readSync(o.fd, ob, 0, ob.length, o.dataOffset); fs.closeSync(o.fd)
    this.off = o.itemsize === 8 ? new BigInt64Array(ob.buffer, ob.byteOffset, o.n) : new Int32Array(ob.buffer, ob.byteOffset, o.n)
    this.names = fs.readFileSync(path.join(dir, 'p_names.txt'), 'utf8').split('\n').filter(x => x.length)
    this.pidx = new Map(this.names.map((nm, i) => [nm, i]))
  }
  // パスがコンティグのどこから始まるか（W 行の start。minigraph-cactus はクリップした区間でコンティグを断片に切る）。無ければ null
  private pst: Float64Array | null | undefined
  pStart(): Float64Array | null {
    if (this.pst !== undefined) return this.pst
    try { const n = openNpy(path.join(this.dir, 'p_start.npy')); const b = Buffer.alloc(n.n * n.itemsize); fs.readSync(n.fd, b, 0, b.length, n.dataOffset); fs.closeSync(n.fd)
      const out = new Float64Array(n.n); if (n.itemsize === 8) { const v = new BigInt64Array(b.buffer, b.byteOffset, n.n); for (let i = 0; i < n.n; i++) out[i] = Number(v[i]) } else out.set(new Int32Array(b.buffer, b.byteOffset, n.n)); this.pst = out
    } catch { this.pst = null }
    return this.pst
  }
  // dense（1 始まり）→ 元の GFA id（id_map.npy）と、dense → bp（s_bp を s_id で並べ直す）。コンティグの道筋（route.ts）用。11-10
  private idm: Float64Array | null | undefined; private bpd: Float64Array | null | undefined
  private readAll(f: string): Float64Array | null {
    const e = sharedArray(groupOf(this.dir) + ':' + f + ':f64', groupOf(this.dir), alloc => { const v = this.readAll0(f, alloc); return v ? { sab: v.buffer as SharedArrayBuffer, meta: { n: v.length } } : null })
    return e ? new Float64Array(e.sab) : null
  }
  private readAll0(f: string, alloc: (n: number) => SharedArrayBuffer): Float64Array | null {
    try { const n = openNpy(path.join(this.dir, f)); const b = Buffer.alloc(n.n * n.itemsize); let o = 0; while (o < b.length) { const k = fs.readSync(n.fd, b, o, Math.min(1 << 28, b.length - o), n.dataOffset + o); if (k <= 0) break; o += k } fs.closeSync(n.fd)
      const out = new Float64Array(alloc(n.n * 8)); if (n.itemsize === 8) { const v = new BigInt64Array(b.buffer, b.byteOffset, n.n); for (let i = 0; i < n.n; i++) out[i] = Number(v[i]) } else if (n.dtype === 'uint32') out.set(new Uint32Array(b.buffer, b.byteOffset, n.n)); else out.set(new Int32Array(b.buffer, b.byteOffset, n.n)); return out
    } catch { return null }
  }
  idMap(): Float64Array | null { if (this.idm === undefined) this.idm = this.readAll('id_map.npy'); return this.idm }
  // dense [a, b] → 元の id を 1 回の連続した読みで（id_map[d − 1]。全体を載せない。添字は d − a）。11-24
  private idmNpy: Npy | null | undefined
  idMapRange(a: number, b: number): Float64Array | null {
    if (this.idmNpy === undefined) { try { this.idmNpy = openNpy(path.join(this.dir, 'id_map.npy')) } catch { this.idmNpy = null } }
    const m = this.idmNpy; if (!m || a < 1 || b < a || b > m.n) return null
    const n = b - a + 1; const buf = Buffer.alloc(n * m.itemsize); fs.readSync(m.fd, buf, 0, buf.length, m.dataOffset + (a - 1) * m.itemsize)
    const out = new Float64Array(n)
    if (m.itemsize === 8) { const v = new BigInt64Array(buf.buffer, buf.byteOffset, n); for (let i = 0; i < n; i++) out[i] = Number(v[i]) }
    else if (m.dtype === 'uint32') out.set(new Uint32Array(buf.buffer, buf.byteOffset, n)); else out.set(new Int32Array(buf.buffer, buf.byteOffset, n))
    return out
  }
  bpOfDense(): Float64Array | null {
    if (this.bpd !== undefined) return this.bpd
    const e = sharedArray(groupOf(this.dir) + ':bpOfDense', groupOf(this.dir), alloc => {
      const sid = this.readAll0('s_id.npy', n => new SharedArrayBuffer(n)), sbp = this.readAll0('s_bp.npy', n => new SharedArrayBuffer(n)); if (!sid || !sbp) return null   // 作業用（台帳には納めない）
      let mx = 0; for (let i = 0; i < sid.length; i++) if (sid[i] > mx) mx = sid[i]
      const out = new Float64Array(alloc((mx + 1) * 8)); for (let i = 0; i < sid.length; i++) out[sid[i]] = sbp[i]; return { sab: out.buffer as SharedArrayBuffer, meta: {} } })
    this.bpd = e ? new Float64Array(e.sab) : null; return this.bpd
  }
  // 同じ名前のパス（コンティグの断片）の pid の一覧。pidx は名前→最後の pid なので別に引く
  pidsOf(name: string): number[] { const out: number[] = []; for (let i = 0; i < this.names.length; i++) if (this.names[i] === name) out.push(i); return out }
  ntok(pi: number): number { const a = Number(this.off[pi]); const b = pi + 1 < this.off.length ? Number(this.off[pi + 1]) : this.tok.n; return b - a }
  // パス pi のトークン [s0, e0) を dense id の配列で（Float64Array で返す: int64 も安全に表せる範囲）
  read(pi: number, s0: number, e0: number): Float64Array {
    checkCancel()   // 11-12: 取り消された Traversals の要求はここで抜ける（worker の外では何もしない）
    const base = Number(this.off[pi]); const n = Math.max(0, e0 - s0); const out = new Float64Array(n); if (!n) return out
    let buf: Buffer
    if (this.tokMem) { const a = (base + s0) * this.tok.itemsize; buf = Buffer.from(this.tokMem.subarray(a, a + n * this.tok.itemsize)) }   // 揃った位置の写し（型付き配列の境界のため）
    else { buf = Buffer.alloc(n * this.tok.itemsize); fs.readSync(this.tok.fd, buf, 0, buf.length, this.tok.dataOffset + (base + s0) * this.tok.itemsize) }
    if (this.tok.itemsize === 8) { const v = new BigInt64Array(buf.buffer, buf.byteOffset, n); for (let i = 0; i < n; i++) out[i] = Number(v[i]) }
    else if (this.tok.dtype === 'uint32') { const v = new Uint32Array(buf.buffer, buf.byteOffset, n); out.set(v) }
    else { const v = new Int32Array(buf.buffer, buf.byteOffset, n); out.set(v) }
    return out
  }
  // ノードの塩基配列（11-12）: s_seq.bin を s_seq_off で切る。s_id が 1..N の連番（meta.dense_identity）のときだけ（S 行の番号＝dense id − 1）。
  //   id を近いものの塊にまとめ、塊ごとに s_seq_off と s_seq を 1 回ずつ読む（窓のノードの id はほぼ連続）。使えなければ null（本体 DB の leaf_seq を引く）
  private soff: Npy | null | undefined; private sfd = -1
  seqByDense(ids: Iterable<number>): Map<number, string> | null {
    if (this.soff === undefined) { try { const m = JSON.parse(fs.readFileSync(path.join(this.dir, 'meta.json'), 'utf8')); if (m.dense_identity && m.has_seq) { this.soff = openNpy(path.join(this.dir, 's_seq_off.npy')); this.sfd = fs.openSync(path.join(this.dir, 's_seq.bin'), 'r') } else this.soff = null } catch { this.soff = null } }
    const so = this.soff; if (!so) return null
    const s = [...new Set(ids)].filter(v => v >= 1 && v < so.n).sort((a, b) => a - b); const out = new Map<number, string>(); let i = 0
    while (i < s.length) { let j = i; while (j + 1 < s.length && s[j + 1] - s[j] <= 4096) j++
      const a = s[i], b = s[j]; const ob = Buffer.alloc((b - a + 2) * so.itemsize); fs.readSync(so.fd, ob, 0, ob.length, so.dataOffset + (a - 1) * so.itemsize)
      const at = (k: number) => so.itemsize === 8 ? Number(ob.readBigInt64LE(k * 8)) : ob.readInt32LE(k * 4)
      const base = at(0), end = at(b - a + 1); const sb = Buffer.alloc(end - base); if (sb.length) fs.readSync(this.sfd, sb, 0, sb.length, base)
      for (let k = i; k <= j; k++) { const o = s[k] - a; out.set(s[k], sb.toString('latin1', at(o) - base, at(o + 1) - base)) }
      i = j + 1 }
    return out
  }
  // 11-25: dense id が S 行の順と違う DB（dense_identity が偽）でも s_seq を使う。s_id（S 行 → dense）を逆に引く表を 1 回作る（S 行が 3,000 万以下のときだけ。
  //   ヒト v2 の 1.4 億は表だけで 0.5 GB になるので作らず null＝本体 DB の leaf_seq）。株の区間の配列（/api/seq/path）用
  private inv: Int32Array | null | undefined; private soff2: Npy | null | undefined; private sfd2 = -1
  seqByDenseAny(ids: Iterable<number>): Map<number, string> | null {
    if (this.identity()) return this.seqByDense(ids)
    if (this.inv === undefined) {
      this.inv = null
      try { const m = JSON.parse(fs.readFileSync(path.join(this.dir, 'meta.json'), 'utf8')); const n = openNpy(path.join(this.dir, 's_id.npy'))
        if (m.has_seq && n.n <= Number(process.env.AMIPA_SEQ_INV_MAX || 30_000_000)) { const sid = this.readAll('s_id.npy'); fs.closeSync(n.fd)
          if (sid) { let mx = 0; for (let i = 0; i < sid.length; i++) if (sid[i] > mx) mx = sid[i]; const inv = new Int32Array(mx + 1).fill(-1); for (let i = 0; i < sid.length; i++) inv[sid[i]] = i; this.inv = inv
            this.soff2 = openNpy(path.join(this.dir, 's_seq_off.npy')); this.sfd2 = fs.openSync(path.join(this.dir, 's_seq.bin'), 'r') } } else fs.closeSync(n.fd)
      } catch { this.inv = null }
    }
    const inv = this.inv, so = this.soff2; if (!inv || !so) return null
    const rows = [...new Set(ids)].filter(d => d >= 0 && d < inv.length && inv[d] >= 0).map(d => [inv[d], d] as [number, number]).sort((a, b) => a[0] - b[0])
    const out = new Map<number, string>(); let i = 0
    while (i < rows.length) { let j = i; while (j + 1 < rows.length && rows[j + 1][0] - rows[j][0] <= 4096) j++
      const a = rows[i][0], b = rows[j][0]; const ob = Buffer.alloc((b - a + 2) * so.itemsize); fs.readSync(so.fd, ob, 0, ob.length, so.dataOffset + a * so.itemsize)
      const at = (k: number) => so.itemsize === 8 ? Number(ob.readBigInt64LE(k * 8)) : ob.readInt32LE(k * 4)
      const base = at(0), end = at(b - a + 1); const sb = Buffer.alloc(end - base); if (sb.length) fs.readSync(this.sfd2, sb, 0, sb.length, base)
      for (let k = i; k <= j; k++) { const o = rows[k][0] - a; out.set(rows[k][1], sb.toString('latin1', at(o) - base, at(o + 1) - base)) }
      i = j + 1 }
    return out
  }
  // dense id が元の id と同じか（meta.json の dense_identity）。同じなら id_map を読まなくてよい（11-12）
  private ident: boolean | undefined
  /** demo-workers: 台帳から捨てられたとき、開いているファイルを閉じる */
  close(): void { const fds = [this.tok?.fd, (this.ori as any)?.fd, (this as any).idmNpy?.fd, (this as any).sfd, (this as any).sfd2, (this as any).soff?.fd, (this as any).soff2?.fd]; for (const fd of fds) if (typeof fd === 'number') { try { fs.closeSync(fd) } catch { /* */ } } }
  /** demo-workers: このプロセスのメモリに読んだ配列の大きさ（/api/admin/mem 用） */
  memBytes(): Record<string, number> { const b = (a: any) => (a && typeof a.byteLength === 'number' ? a.byteLength : 0); return { tok: b(this.tokMem), ori: b(this.oriMem), idMap: b(this.idm), bpOfDense: b(this.bpd), off: b(this.off) } }
  identity(): boolean { if (this.ident === undefined) { try { this.ident = !!JSON.parse(fs.readFileSync(path.join(this.dir, 'meta.json'), 'utf8')).dense_identity } catch { this.ident = false } } return this.ident }
  // dense id [a, b] のノードの bp（s_seq_off の差）を 1 回の連続した読みで。dense_identity かつ s_seq_off があるときだけ（無ければ null）。添字は d − a（11-12）
  bpRange(a: number, b: number): Int32Array | null {
    if (!this.identity()) return null
    if (this.soff === undefined) { try { this.soff = openNpy(path.join(this.dir, 's_seq_off.npy')); this.sfd = fs.openSync(path.join(this.dir, 's_seq.bin'), 'r') } catch { this.soff = null } }
    const so = this.soff; if (!so || a < 1 || b < a || b >= so.n) return null
    const n = b - a + 1; const buf = Buffer.alloc((n + 1) * so.itemsize); fs.readSync(so.fd, buf, 0, buf.length, so.dataOffset + (a - 1) * so.itemsize)
    const at = (k: number) => so.itemsize === 8 ? Number(buf.readBigInt64LE(k * 8)) : buf.readInt32LE(k * 4)
    const out = new Int32Array(n); let prev = at(0); for (let k = 0; k < n; k++) { const v = at(k + 1); out[k] = v - prev; prev = v } return out
  }
  // パス pi のトークン [s0, e0) の向き（p_ori.npy、1 = 格納向き）。11-04（gene_lof を TS に移すため）
  readOri(pi: number, s0: number, e0: number): Uint8Array {
    checkCancel()
    if (this.ori === undefined) { try { this.ori = openNpy(path.join(this.dir, 'p_ori.npy')); this.oriMem = loadWhole(this.ori, this.dir, 'p_ori') } catch { this.ori = null } }
    const n = Math.max(0, e0 - s0); const out = new Uint8Array(n); if (!n || !this.ori) return out.fill(1)
    const base = Number(this.off[pi]); const a = (base + s0) * this.ori.itemsize
    if (this.oriMem) { out.set(this.oriMem.subarray(a, a + n)); return out }
    fs.readSync(this.ori.fd, out, 0, n, this.ori.dataOffset + a); return out
  }
}
// 11-04: パスの表（p_tok）と向き（p_ori）が小さければプロセスのメモリに丸ごと読む（既定 2 GB 以下、AMIPA_DISTILL_MEM_MAX で変える。0 で無効）。
//   ショウジョウバエ（333 MB）では、配信ノードのページキャッシュから押し出されると、窓ごとの読み出しが Lustre のランダム読みで 2〜5 秒になった
const MEM_MAX = (() => { const v = Number(process.env.AMIPA_DISTILL_MEM_MAX); return Number.isFinite(v) && v >= 0 ? v : 2e9 })()
function loadWhole(n: Npy, dir: string, name: string): Buffer | null {
  const bytes = n.n * n.itemsize; if (!MEM_MAX || bytes > MEM_MAX) return null
  const e = sharedArray(groupOf(dir) + ':' + name, groupOf(dir), alloc => { const sab = alloc(bytes); const b = Buffer.from(sab); let o = 0; while (o < bytes) { const k = fs.readSync(n.fd, b, o, Math.min(1 << 28, bytes - o), n.dataOffset + o); if (k <= 0) break; o += k } return { sab, meta: {} } })
  return e ? Buffer.from(e.sab) : null
}
const cache = new Map<string, Distill>()
onEvict(group => { for (const [dir, d] of [...cache]) if (groupOf(dir) === group) { cache.delete(dir); d.close() } })
export function distillMemReport(): any[] { return [...cache.entries()].map(([dir, d]) => ({ dir: dir.replace(/^.*\//, ''), ...d.memBytes() })) }
export function openDistill(dir: string): Distill { let d = cache.get(dir); if (!d) { d = new Distill(dir); cache.set(dir, d) } return d }
