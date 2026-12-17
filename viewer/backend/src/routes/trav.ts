import path from 'path'
import { getDbDir } from '../db'
// 通過サイドカー `<db>.trav` の API（試作）。GET /api/trav/root?db  /api/trav/range?db&x0&x1[&min]  /api/trav/path?db&pid
import { Router } from 'express'
import fs from 'fs'
import Database from 'better-sqlite3'
import { GffStore } from '../gffStore'
import { sendTrav, callTrav } from '../travClient'
import { annPathOf } from '../travOps'
import { searchGenes, geneCopies } from '../geneSearch'
import { insannRange, insannAllele, insannSeq } from '../insann'

export const travRouter = Router()

// 11-04: 計算は travWorker（travOps.ts）で。メインは要求を渡して返事をそのまま返すだけ
for (const op of ['root', 'range', 'path', 'atoms', 'chroms', 'nodes', 'cols', 'nleaf', 'reads', 'genes', 'nodeset', 'locate', 'genedensity', 'readname', 'refx', 'refpts', 'pair', 'nodeori', 'interval', 'edgepasses', 'pathpos', 'genelist', 'genefocus', 'spanbp', 'cnv', 'cnvat'])
  travRouter.get('/trav/' + op, (req, res) => sendTrav(res, op, req.query as Record<string, string>))
// 11-12: 遺伝子検索は索引 <db>.gsearch をメインスレッドで直接引く（worker の列に並ばない）。索引が無い DB だけ従来どおり worker へ
//   12-16: 範囲の広い当たり（SPLIT_MIN_X 以上）は、合意座標の上で離れた塊に割れていないかを worker で確かめ、割れていれば parts（大きい順）を付け、x0・x1 は一番大きい塊にする
const SPLIT_MIN_X = 20_000
travRouter.get('/trav/findgene', async (req, res) => {
  const q = req.query as Record<string, string>; if (!q.db) { res.status(400).json({ error: 'Missing db' }); return }
  try { const r = searchGenes(q.db, String(q.q || ''), Math.max(1, Math.min(300, Number(q.limit) || 60))); if (r) {
    const wide = r.genes.filter(g => g.x0 >= 0 && !g.places && g.x1 - g.x0 >= SPLIT_MIN_X).slice(0, 24)
    if (wide.length) { try { const s = await callTrav('genesplit', { db: q.db, gids: wide.map(g => g.gid).join(',') }); const P = s.status === 200 ? s.json?.parts : null
      if (P) for (const g of wide) { const p = P[g.gid] as { x0: number; x1: number; frac: number }[] | undefined; if (!p || (p.length === 1 && 4 * (p[0].x1 - p[0].x0) > g.x1 - g.x0)) continue; g.x0 = p[0].x0; g.x1 = p[0].x1; if (p.length > 1) (g as any).parts = p.map(c => [c.x0, c.x1, c.frac]) } } catch (e) { console.log('[genesplit] ' + String(e)) } }
    res.json({ ...r, index: true }); return } }
  catch (e) { console.log('[gsearch] ' + String(e)) }
  sendTrav(res, 'findgene', q)
})
travRouter.get('/trav/genecopies', (req, res) => {
  const q = req.query as Record<string, string>; if (!q.db) { res.status(400).json({ error: 'Missing db' }); return }
  const r = geneCopies(q.db, Number(q.sid)); if (!r) { res.status(404).json({ error: 'no .gsearch' }); return } res.json(r)
})
travRouter.post('/trav/pathbp', (req, res) => { const b = (req.body ?? {}) as Record<string, unknown>; if (!b.db) { res.status(400).json({ error: 'Missing db' }); return } sendTrav(res, 'pathbp', { db: String(b.db), items: b.items as any, x0: String(b.x0 ?? 0), x1: String(b.x1 ?? 0) } as any) })   // 11-16: トークン番号 → コンティグ上の位置
// 12-18（read-strand）: 塩基の段の列ごとに、窓を通る全リードの塩基を鎖別に数える。body {db, ncol, segs: [ノード id, 裏返し, 最初の列, 格納オフセット, 列の数, …], samples?}
travRouter.post('/trav/readtally', (req, res) => { const b = (req.body ?? {}) as Record<string, unknown>; if (!b.db) { res.status(400).json({ error: 'Missing db' }); return } sendTrav(res, 'readtally', { db: String(b.db), ncol: b.ncol, segs: b.segs, samples: b.samples } as any) })
travRouter.post('/trav/edgecoords', (req, res) => { const b = (req.body ?? {}) as Record<string, unknown>; if (!b.db) { res.status(400).json({ error: 'Missing db' }); return } sendTrav(res, 'edgecoords', { db: String(b.db), items: Array.isArray(b.items) ? b.items : [] }) })
travRouter.get('/seq/path', (req, res) => sendTrav(res, 'seqpath', req.query as Record<string, string>))   // 11-25: 株の区間の配列 {name, seq, len, exact}
travRouter.post('/trav/locate', (req, res) => { const b = (req.body ?? {}) as Record<string, unknown>; if (!b.db) { res.status(400).json({ error: 'Missing db' }); return } sendTrav(res, 'locate', { db: String(b.db), names: Array.isArray(b.names) ? b.names : [] }) })

// 11-24: 株の側の挿入配列の分類（<db>.insann。prep の insann_build.py が RepeatMasker（Dfam）と minimap2 で手元で付けたもの）。小さな問い合わせなのでメインで直接引く
travRouter.get('/trav/insann', (req, res) => {
  const q = req.query as Record<string, string>; const x0 = Number(q.x0), x1 = Number(q.x1)
  if (!q.db || !Number.isFinite(x0) || !Number.isFinite(x1) || x1 < x0) { res.status(400).json({ error: 'db, x0, x1 が要る' }); return }
  try { const r = insannRange(q.db, Math.floor(x0), Math.ceil(x1), Math.max(1, Math.min(20000, Number(q.max) || 4000))); res.status(r.status).json(r.json) } catch (e) { res.status(500).json({ error: String(e) }) }
})
travRouter.get('/trav/insann/allele', (req, res) => {
  const q = req.query as Record<string, string>; if (!q.db || !Number.isInteger(Number(q.aid))) { res.status(400).json({ error: 'db, aid が要る' }); return }
  try { const r = insannAllele(q.db, Number(q.aid)); res.status(r.status).json(r.json) } catch (e) { res.status(500).json({ error: String(e) }) }
})
travRouter.get('/trav/insann/seq', (req, res) => {
  const q = req.query as Record<string, string>; if (!q.db || !Number.isInteger(Number(q.id))) { res.status(400).json({ error: 'db, id が要る' }); return }
  try { const r = insannSeq(q.db, Number(q.id), q.ref === '1'); res.status(r.status).json(r.json) } catch (e) { res.status(500).json({ error: String(e) }) }
})

// 撮影・試験用: 指定 ms 待ってから 1×1 の GIF を返す（headless firefox で <img src=…/api/sleep?ms=8000> を置くと load がその分遅れ、非同期の描画を待てる）
travRouter.get('/sleep', (req, res) => {
  const ms = Math.max(0, Math.min(20000, Number((req.query as Record<string, string>).ms) || 0))
  setTimeout(() => { res.type('image/gif').send(Buffer.from('R0lGODlhAQABAIAAAAAAAP///yH5BAEAAAAALAAAAAABAAEAAAIBRAA7', 'base64')) }, ms)
})

// ---- 参照座標の注釈（<db>.ann: RepeatMasker・GIAB の変異とベンチマーク領域。build_ann.py で作る）----
//   GET /api/trav/ann?db&contig&s&e  → 区間 [s, e)（参照の 0 始まり）に掛かる反復・変異・ベンチマーク領域。塩基の段が列の参照位置に写して描く
const annDbs = new Map<string, Database.Database | null>()
function annDbOf(db: string): Database.Database | null { if (!annDbs.has(db)) { const f = annPathOf(db); annDbs.set(db, f ? new Database(f, { readonly: true }) : null) } return annDbs.get(db)! }
// 参照の名前の形の違いを吸収する（11-03）: 注釈の contig は chr1 の形。パス名は PanSN（GRCh38#chr1 → 最後の # の後）か、# の無い P 行（全ゲノム MC の
//   GRCh38.chr1 → 最初の . の後）。そのまま無ければ順に試す
function annContigOf(d: Database.Database, c: string): string {
  const cands = [c, c.slice(c.lastIndexOf('#') + 1)]; if (!c.includes('#') && c.includes('.')) cands.push(c.slice(c.indexOf('.') + 1))
  for (const x of cands) if (d.prepare('SELECT 1 FROM rmsk WHERE contig = ? LIMIT 1').get(x) || d.prepare('SELECT 1 FROM var WHERE contig = ? LIMIT 1').get(x)) return x
  return c
}
travRouter.get('/trav/ann', (req, res) => {
  const q = req.query as Record<string, string>
  if (!q.db || !q.contig) { res.status(400).json({ error: 'Missing db/contig' }); return }
  const d = annDbOf(q.db); if (!d) { res.status(404).json({ error: 'no .ann sidecar' }); return }
  const s = Math.max(0, Number(q.s) || 0), e = Number(q.e) || 0
  if (!(e > s) || e - s > 5_000_000) { res.status(400).json({ error: 'range must be 1 bp – 5 Mb' }); return }
  try {
    const meta = Object.fromEntries((d.prepare('SELECT key, value FROM meta').all() as { key: string; value: string }[]).map(r => [r.key, r.value]))
    const ml = Number(meta.maxlen_rmsk) || 0, mb = Number(meta.maxlen_bench) || 0
    const contig = annContigOf(d, q.contig)
    const rmsk = ml ? d.prepare('SELECT s, e, strand, name, cls, fam, div FROM rmsk WHERE contig = ? AND s >= ? AND s < ? AND e > ? ORDER BY s').all(contig, s - ml, e, s) : []
    const vars = d.prepare('SELECT sample, pos, ref, alt, gt FROM var WHERE contig = ? AND pos >= ? AND pos < ? ORDER BY pos').all(contig, s - 200, e)
    const samples = (d.prepare('SELECT DISTINCT sample FROM bench').all() as { sample: string }[]).map(r => r.sample)
    const bench: Record<string, [number, number][]> = {}
    for (const sm of samples) bench[sm] = (d.prepare('SELECT s, e FROM bench WHERE sample = ? AND contig = ? AND s >= ? AND s < ? AND e > ? ORDER BY s').all(sm, contig, s - mb, e, s) as { s: number; e: number }[]).map(r => [r.s, r.e])
    res.json({ ref: meta.ref_key, contig, s, e, rmsk, vars, bench, samples, src: { rmsk: meta.src_rmsk, vcf: samples.map(sm => meta['src_vcf_' + sm]) } })
  } catch (err) { res.status(500).json({ error: String(err) }) }
})

// ---- 1 株の GFF を入力どおりに書き出す（<db>.genes の gff_header と feature を元の行番号の順に）。11-02 に Blocks の /api/blocks/gff から移した ----
//   GET /api/trav/gff?db&acc   acc = パス名の # の前（GFF のファイル名）、ハプロタイプ別の注釈は sample#hap。写した注釈（genes_project.py、acc が空）は含めない
function genesFileOf(db: string): string | null { const base = path.join(getDbDir(), path.basename(db)); const cands = [base + '.genes']; try { cands.push(fs.realpathSync(base) + '.genes') } catch { /* ignore */ } return cands.find(c => { try { return fs.existsSync(c) } catch { return false } }) ?? null }
travRouter.get('/trav/gff', async (req, res) => {
  const q = req.query as Record<string, string>
  if (!q.db || !q.acc) { res.status(400).json({ error: 'db, acc が要ります' }); return }
  const gp = genesFileOf(q.db); if (!gp) { res.status(404).json({ error: 'この DB には遺伝子サイドカーがありません' }); return }
  const d = new Database(gp, { readonly: true })
  let closed = false; res.on('close', () => { closed = true })
  try {
    // 11-24 format 5: GFF の行は zstd の塊（gffStore.ts）。株の塊を伸長してそのまま流す（format 4 の書き出しと同じバイト列）
    if (GffStore.isV5(d)) {
      const st = new GffStore(d)
      let acc = q.acc; if (!st.hasFeatures(acc)) { const f = acc.split('#'); const cands = acc.includes('#') ? (f.length >= 3 ? [f[0] + '#' + f[1], f[0]] : [f[0]]) : [acc.split('.')[0]]; for (const a2 of cands) if (st.hasFeatures(a2)) { acc = a2; break } }
      if (!st.hasHeaderOnly(acc)) { res.status(404).json({ error: 'その株の GFF がありません: ' + q.acc }); return }
      res.setHeader('Content-Type', 'text/plain; charset=utf-8'); res.setHeader('Content-Disposition', 'attachment; filename="' + acc.replace(/[^A-Za-z0-9._-]/g, '_') + '.gff"')
      for (const chunk of st.exportChunks(acc)) {
        const ok = res.write(chunk)
        if (closed) return
        await new Promise<void>(resolve => { if (ok) setImmediate(resolve); else { res.once('drain', () => resolve()); res.once('close', () => resolve()) } })
        if (closed) return
      }
      res.end(); return
    }
    if (!d.prepare("SELECT 1 FROM sqlite_master WHERE type='table' AND name='feature'").get()) { res.status(404).json({ error: 'この遺伝子サイドカーは GFF の行を持っていません（format 1）' }); return }
    // 株の名前は genes_build.py と同じ規則（# の前。# の無い GRCh38.chr1 は最初の . の前）。パス名をそのまま渡されても引けるように直す（11-03）
    //   11-18: ハプロタイプ別の注釈（genes_build.py）は acc = sample#hap。パス名 sample#hap#contig なら先に sample#hap を試す
    let acc = q.acc; if (!d.prepare('SELECT 1 FROM feature WHERE acc = ? LIMIT 1').get(acc)) { const f = acc.split('#'); const cands = acc.includes('#') ? (f.length >= 3 ? [f[0] + '#' + f[1], f[0]] : [f[0]]) : [acc.split('.')[0]]; for (const a2 of cands) if (d.prepare('SELECT 1 FROM feature WHERE acc = ? LIMIT 1').get(a2)) { acc = a2; break } }
    const hdr = (d.prepare('SELECT lineno, line FROM gff_header WHERE acc=? ORDER BY lineno').all(acc) as { lineno: number; line: string }[])
    if (!hdr.length && !d.prepare('SELECT 1 FROM feature WHERE acc = ? LIMIT 1').get(acc)) { res.status(404).json({ error: 'その株の GFF がありません: ' + q.acc }); return }
    res.setHeader('Content-Type', 'text/plain; charset=utf-8'); res.setHeader('Content-Disposition', 'attachment; filename="' + acc.replace(/[^A-Za-z0-9._-]/g, '_') + '.gff"')
    // 11-03: 全ゲノムの GENCODE は 346 万行・1.6 GB（cold の読み出しに 90 秒）。行番号の順（索引 acc, lineno）に流し、4 MB ごとに書いて event loop に返す。
    //   同期のループで全部読んでから送ると、終わるまで 1 バイトも出ず、他の要求も止まり、5 分で接続が切れた
    const it = (d.prepare('SELECT lineno, seqid, source, type, start, end, score, strand, phase, attrs FROM feature WHERE acc=? ORDER BY lineno').iterate(acc) as IterableIterator<any>)
    let hi = 0, buf: string[] = [], size = 0
    const put = (line: string) => { buf.push(line, '\n'); size += line.length + 1 }
    for (;;) {
      const r = it.next()
      if (r.done) break
      const v = r.value; while (hi < hdr.length && hdr[hi].lineno < v.lineno) put(hdr[hi++].line)
      put([v.seqid, v.source, v.type, v.start, v.end, v.score, v.strand, v.phase, v.attrs].join('\t'))
      if (size > 4 << 20) {
        const ok = res.write(buf.join('')); buf = []; size = 0
        if (closed) { it.return?.(); return }
        await new Promise<void>(resolve => { if (ok) setImmediate(resolve); else { res.once('drain', () => resolve()); res.once('close', () => resolve()) } })
        if (closed) { it.return?.(); return }
      }
    }
    while (hi < hdr.length) put(hdr[hi++].line)
    if (buf.length) res.write(buf.join('')); res.end()
  } catch (err) { if (res.headersSent) res.end(); else res.status(500).json({ error: String(err) }) } finally { d.close() }
})

// 11-24: GFF の 1 行（fid）。format 5 は fid の入る塊を 1 つ伸長、format 4 は feature の行から（写しの行など元の GFF に無い行は null）
//   GET /api/trav/gffline?db&fid → { fid, line, attrs }
travRouter.get('/trav/gffline', (req, res) => {
  const q = req.query as Record<string, string>; const fid = Number(q.fid)
  if (!q.db || !Number.isInteger(fid)) { res.status(400).json({ error: 'db, fid が要ります' }); return }
  const gp = genesFileOf(q.db); if (!gp) { res.status(404).json({ error: 'この DB には遺伝子サイドカーがありません' }); return }
  const d = new Database(gp, { readonly: true })
  try {
    if (GffStore.isV5(d)) { const st = new GffStore(d); res.json({ fid, line: st.lineOf(fid), attrs: st.attrsOf(fid) }); return }
    const v = d.prepare('SELECT seqid, source, type, start, end, score, strand, phase, attrs, acc FROM feature WHERE fid = ?').get(fid) as any
    res.json({ fid, line: v && v.acc != null ? [v.seqid, v.source, v.type, v.start, v.end, v.score, v.strand, v.phase, v.attrs].join('\t') : null, attrs: v && v.acc != null ? (v.attrs ?? '') : null })
  } catch (err) { res.status(500).json({ error: String(err) }) } finally { d.close() }
})

// 機能喪失の目安（5）: 遺伝子（写しを含む）ごとに CDS を株の配列から組み立てて翻訳し、参照と比べる。11-04 に常駐の python（gene_lof.py）から Traversals の worker（trav.ts travGeneLof）へ
travRouter.post('/trav/genelof', (req, res) => {
  const b = (req.body ?? {}) as Record<string, unknown>; const db = typeof b.db === 'string' ? b.db : ''; const gids = Array.isArray(b.gids) ? (b.gids as unknown[]).filter(x => Number.isInteger(x)).slice(0, 5000) : []
  if (!db || !gids.length) { res.status(400).json({ error: 'db と gids が要る' }); return }
  sendTrav(res, 'genelof', { db, gids, ...(b.pri === 'bg' ? { pri: 'bg' } : {}) })   // 11-26: 画面は後回し（pri=bg）で投げる
})
