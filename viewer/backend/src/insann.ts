// 株の側の挿入配列の分類（<db>.insann、prep の insann_build.py。2026-11-24）。
//   GET /api/trav/insann?db&x0&x1[&max]   → 範囲の挿入（通過・合意座標・分類の札）と出典の表
//   GET /api/trav/insann/allele?db&aid    → アレルの RepeatMasker の当たり・持つ株の一覧
//   GET /api/trav/insann/seq?db&id[&ref=1] → 挿入 1 件の配列（その株の通過の向き。ref=1 で参照の向き）
// どれも手元のサイドカーを読むだけで、外部のサービスには問い合わせない。.trav を作り直して大きさが変わったら（meta.trav_size）使わない
import path from 'path'
import fs from 'fs'
import zlib from 'zlib'
import Database from 'better-sqlite3'
import { getDbDir } from './db'
import { travPath } from './trav'

type Ins = { db: Database.Database; meta: Record<string, string>; ok: boolean; why?: string; file: string; mtime: number }
const cache = new Map<string, Ins | null>()

export function insannPathOf(db: string): string | null {
  const base = path.join(getDbDir(), path.basename(db)); const cands = [base + '.insann']
  try { cands.push(fs.realpathSync(base) + '.insann') } catch { /* ignore */ }
  return cands.find(c => { try { return fs.statSync(c).isFile() } catch { return false } }) ?? null
}

export function insannOf(db: string): Ins | null {
  const f = insannPathOf(db); if (!f) { cache.delete(db); return null }
  const mt = fs.statSync(f).mtimeMs; const c = cache.get(db); if (c && c.file === f && c.mtime === mt) return c
  try {
    const d = new Database(f, { readonly: true })
    const meta = Object.fromEntries((d.prepare('SELECT key, value FROM meta').all() as { key: string; value: string }[]).map(r => [r.key, r.value]))
    const tp = travPath(db); const ok = !!tp && Number(meta.trav_size) === fs.statSync(tp).size
    const o: Ins = { db: d, meta, ok, why: ok ? undefined : '.insann は今の .trav と合わない（作り直す）', file: f, mtime: mt }
    cache.set(db, o); return o
  } catch (e) { console.warn('[insann]', e); return null }
}

export function insannSources(I: Ins): any[] {
  return I.db.prepare('SELECT sid, kind, name, version, detail, date, license, url, citation FROM sources ORDER BY sid').all()
}

export function insannRange(db: string, x0: number, x1: number, max = 4000): any {
  const I = insannOf(db); if (!I) return { status: 404, json: { error: 'no .insann sidecar' } }
  if (!I.ok) return { status: 409, json: { error: I.why } }
  const span = Number(I.meta.maxspan) || 0
  const t0 = Date.now()
  const rows = I.db.prepare(`SELECT i.id, i.x0, i.x1, i.hid, i.pid, i.cs, i.ce, i.aid, i.strand, i.side, i.ref_contig AS rc, i.ref_s AS rs, i.ref_e AS re, i.bp, i.rdir,
      a.kind, a.label, a.rm_name, a.rm_cls, a.rm_div, a.rm_cov, a.rm_n, a.map_chrom, a.map_s, a.map_e, a.map_strand, a.map_ident, a.map_cov, a.map_n, a.n_carrier, a.gc, a.src
    FROM ins i CROSS JOIN allele a ON a.aid = i.aid WHERE i.x0 >= ? AND i.x0 <= ? AND i.x1 >= ? ORDER BY i.bp DESC LIMIT ?`).all(x0 - span, x1, x0, max + 1) as any[]
  const truncated = rows.length > max; if (truncated) rows.length = max
  return { status: 200, json: { items: rows, truncated, max, sources: insannSources(I), meta: { ref_key: I.meta.ref_key, min_bp: Number(I.meta.min_bp), built: I.meta.built, kinds: I.meta.kinds }, ms: Date.now() - t0 } }
}

export function insannAllele(db: string, aid: number): any {
  const I = insannOf(db); if (!I) return { status: 404, json: { error: 'no .insann sidecar' } }
  const al = I.db.prepare('SELECT * FROM allele WHERE aid = ?').get(aid); if (!al) return { status: 404, json: { error: 'no such allele' } }
  const rep = (al as any).rep ?? aid   // 同じ座位の代表のアレルから札を受け継いだもの（当たりは代表の行にだけある）
  const hits = I.db.prepare('SELECT qs, qe, strand, name, cls, div, score FROM rmhit WHERE aid = ? ORDER BY qs LIMIT 500').all(rep)
  const carriers = I.db.prepare('SELECT id, hid, pid, cs, ce, strand, side, ref_contig AS rc, ref_s AS rs, ref_e AS re FROM ins WHERE aid = ? LIMIT 500').all(aid)
  return { status: 200, json: { allele: al, hits, carriers } }
}

const COMP: Record<string, string> = { A: 'T', C: 'G', G: 'C', T: 'A', N: 'N', a: 't', c: 'g', g: 'c', t: 'a', n: 'n' }
export function insannSeq(db: string, id: number, refOrient = false): any {
  const I = insannOf(db); if (!I) return { status: 404, json: { error: 'no .insann sidecar' } }
  const r = I.db.prepare('SELECT aid, strand, rdir, hid, pid, cs, ce, ref_contig AS rc, ref_s AS rs, ref_e AS re, side FROM ins WHERE id = ?').get(id) as any
  if (!r) return { status: 404, json: { error: 'no such insertion' } }
  const z = I.db.prepare('SELECT z FROM seq WHERE aid = ?').get(r.aid) as { z: Buffer } | undefined
  if (!z) return { status: 404, json: { error: 'no sequence' } }
  let s = zlib.inflateSync(z.z).toString('latin1')
  const flip = refOrient ? r.strand * (r.rdir ?? 1) < 0 : r.strand < 0   // 既定はその株の通過の向き、ref=1 で参照の向き
  if (flip) { let o = ''; for (let i = s.length - 1; i >= 0; i--) o += COMP[s[i]] ?? s[i]; s = o }
  let refseq: string | null = null   // 置き換えられた参照の区間の配列（prep が 1 万 bp までを綴ったもの。古いサイドカーには無い）
  if (refOrient && r.re > r.rs) { try { const q = I.db.prepare('SELECT seq FROM refseq WHERE ref_contig = ? AND ref_s = ? AND ref_e = ?').get(r.rc, r.rs, r.re) as { seq: string } | undefined; if (q) refseq = q.seq } catch { /* 表が無い */ } }
  return { status: 200, json: { seq: s, refseq, ...r } }
}
