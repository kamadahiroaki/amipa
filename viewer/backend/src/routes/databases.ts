import { Router } from 'express'
import { covKind } from '../covStore'
import fs from 'fs'
import path from 'path'
import { execSync } from 'child_process'
import { READONLY } from '../config'
import { getDb, getDbDir, readsSchema } from '../db'
import { dataAvail } from '../availability'
import { homolInfo } from '../homol'

export const databasesRouter = Router()

// 画面が要求する backend の API 段階（frontend/src/api/client.ts の API_LEVEL_REQUIRED と合わせて上げる）。
// 古い配信ジョブに新しい画面で繋いだときに、画面側が「backend が古い」と出せるようにする（木の根・接合・genes_cols を使う画面は 3）
export const API_LEVEL = 9   // 9（12-11）: /api/trav/genelist（Linear の遺伝子の一覧）。 8（11-27）: /api/homol（相同な組）と /api/version の db.avail.homol。 7（11-26）: /api/compare（minimap2）・/api/trav/pathpos。 6（11-26）: /api/edge_info・/api/trav/edgepasses・/api/trav/edgecoords（辺）。 4（11-25）: /api/node_paths の ori=1・reads=1（inspector の通る株・リード）。5（11-25）: /api/trav/interval・/api/seq/path（株の区間と配列）

// viewer の版。起動時 1 回だけ解決してキャッシュ。
// ★コンテナには .git も git も無いので、イメージのビルド時に埋めた値を先に見る。
//   git を呼ぶのはリポジトリ直実行のときだけ（stderr も捨てる。無い環境で
//   "fatal: not a git repository" が起動ログに出ると障害に見える）。
const VIEWER_REV = (() => {
  const baked = process.env.AMIPA_COMMIT || process.env.AMIPA_VERSION
  if (baked && baked !== 'unknown' && baked !== 'dev') return baked
  try {
    return execSync('git rev-parse --short HEAD',
                    { cwd: __dirname, encoding: 'utf8', timeout: 3000, stdio: ['ignore', 'pipe', 'ignore'] }).trim()
  } catch { return 'unknown' }
})()

// 上部バー用: viewer 版 + 指定 DB のビルド由来(db_meta)/機能フラグ。
// db_meta の無い旧 DB はファイル mtime にフォールバック。leaf_seq/inv/mult は表存在で検出。
databasesRouter.get('/version', (req, res) => {
  const { db } = req.query as Record<string, string>
  // ★ここが `/api/version` の唯一の実装。以前は server.ts にも同じパスがあって**こちらを覆い隠して**
  //   いたため、画面側は viewer 版も db の機能フラグ(leaf_seq 等)も受け取れていなかった。
  //   配信モード(readonly)と版の刻印も含めた上位集合を返す（配備スクリプトもこれを見る）。
  const out: any = {
    viewer: VIEWER_REV,
    api_level: API_LEVEL,
    name: 'amipa-viewer',
    version: process.env.AMIPA_VERSION ?? 'dev',
    commit: process.env.AMIPA_COMMIT ?? null,
    built_at: process.env.AMIPA_BUILT_AT ?? null,
    node: process.version,
    readonly: READONLY,
    db_dir: getDbDir(),
  }
  if (db) {
    try {
      const d = getDb(db)
      const meta: Record<string, string> = {}
      try {
        for (const r of d.prepare('SELECT key, value FROM db_meta').all() as { key: string; value: string }[])
          meta[r.key] = r.value
      } catch { /* db_meta 無し(旧 DB) */ }
      const has = (t: string) => { try { d.prepare(`SELECT 1 FROM ${t} LIMIT 1`).get(); return true } catch { return false } }
      let mtime: string | null = null
      try { mtime = fs.statSync(`${getDbDir()}/${db.replace(/[^A-Za-z0-9._-]/g, '')}`).mtime.toISOString() } catch { /* */ }
      out.db = {
        name: db,
        built_at: meta.built_at ?? null,
        emitter_rev: meta.emitter_rev ?? null,
        mtime,
        features: {
          seq: has('leaf_seq'),
          inv: has('node_contig_inv'),
          mult: has('node_hap_mult'),
          contigcov: has('node_contig_cov') || covKind(d) === 'hapcov1',
        },
        avail: (() => {
          const v = { ...dataAvail(db) }
          // 旧 DB は本体の中にリード索引・注釈を持つことがある
          if (!v.reads.ok && readsSchema(d) === 'main') v.reads = { ...v.reads, ok: true, why: undefined }
          if (!v.annot.ok && has('node_annot')) v.annot = { ...v.annot, ok: true, why: undefined }
          // 11-27: 相同な組はファイルがあっても形式・.tiled との整合で使えないことがある（homolInfo の判定で上書き）
          if (v.homol?.ok) { const h = homolInfo(d); if (!h.ok) v.homol = { ...v.homol, ok: false, why: 'broken', detail: h.reason } }
          return v
        })(),
      }
    } catch (e) { out.db = { name: db, error: String(e) } }
  }
  res.json(out)
})

// 11-28: 一覧の並び。DB のディレクトリに order.txt（1 行に 1 つ DB のファイル名。# 以降は無視）があれば、その順を先に、
//   書いていない DB はその後ろに名前の順で。無ければ名前の順。初めて開く人には一覧の先頭の DB が出る（App.tsx）
export function orderDbs(files: string[]): string[] {
  const byName = [...files].sort()
  let lines: string[] = []
  try { lines = fs.readFileSync(path.join(getDbDir(), 'order.txt'), 'utf8').split('\n').map(l => l.replace(/#.*/, '').trim()).filter(Boolean) } catch { return byName }
  const have = new Set(byName); const head: string[] = []
  for (const l of lines) { const f = l.endsWith('.db') ? l : l + '.db'; if (have.has(f) && !head.includes(f)) head.push(f) }
  return [...head, ...byName.filter(f => !head.includes(f))]
}
databasesRouter.get('/databases', (_req, res) => {
  const dbDir = getDbDir()
  let files: string[]
  try {
    files = orderDbs(fs.readdirSync(dbDir).filter(f => f.endsWith('.db')))
  } catch (e) {
    res.status(500).json({ error: 'Could not read DB directory' })
    return
  }
  res.json(files)
})

// ── 表示名と出所（manifest.json の label・provenance。prep の relabel / rename で書く）─────────────
// 出力一式のディレクトリの manifest.json を読む。配信用のディレクトリが各出力一式のファイルへのリンクを並べている
// ときは、リンクの先（実体のあるディレクトリ）の manifest.json を見る。manifest の db が開いた DB の名前と合うものだけ使う
// （別の出力一式の manifest を取り違えない）。DB の本体だけをノードローカルへ複製して配るときは、横に <db>.manifest.json
// （出力一式の manifest.json へのリンクか複製）を置けばそれを先に見る。ファイルの更新時刻で覚えておくので、2 回目からは stat 1 回。
type Manifest = { display?: { node_scale?: number }; db?: string; name?: string; label?: string | null; provenance?: any; emitter_rev?: string; db_built_at?: string; total_bytes?: number; files?: unknown[]; manifest_built_at?: string }
const manCache = new Map<string, { mtimeMs: number; man: Manifest | null }>()
function manifestFor(dbFile: string): Manifest | null {
  const dir = getDbDir()
  const p = path.join(dir, dbFile)
  const cands: string[] = [p + '.manifest.json']
  try { cands.push(path.join(path.dirname(fs.realpathSync(p)), 'manifest.json')) } catch { /* */ }
  cands.push(path.join(dir, 'manifest.json'))
  let real = dbFile; try { real = path.basename(fs.realpathSync(p)) } catch { /* */ }
  for (const m of cands) {
    let st: fs.Stats; try { st = fs.statSync(m) } catch { continue }
    let c = manCache.get(m)
    if (!c || c.mtimeMs !== st.mtimeMs) {
      let man: Manifest | null = null
      try { man = JSON.parse(fs.readFileSync(m, 'utf8')) } catch { man = null }
      c = { mtimeMs: st.mtimeMs, man }; manCache.set(m, c)
    }
    if (c.man && (c.man.db === dbFile || c.man.db === real)) return c.man
  }
  return null
}
function listDbFiles(): string[] {
  try { return orderDbs(fs.readdirSync(getDbDir()).filter(f => f.endsWith('.db'))) } catch { return [] }
}
// GET /api/dbinfo         → [{ db, label, builder, reference, n_haplotypes, credit_line, node_scale }]（DB の一覧の表示名と画面の隅の出典の 1 行。manifest が無ければ label は null）
// GET /api/dbinfo?db=X    → { db, name, label, provenance, emitter_rev, built_at, total_bytes, n_files, manifest_built_at }
databasesRouter.get('/dbinfo', (req, res) => {
  const db = typeof req.query.db === 'string' ? req.query.db : ''
  const files = listDbFiles()
  if (!db) {
    res.json(files.map(f => { const m = manifestFor(f); const g = m?.provenance?.graph ?? {}
      return { db: f, label: m?.label || null, builder: g.builder ?? null, reference: g.reference ?? null, n_haplotypes: g.n_haplotypes ?? null,
               credit_line: typeof m?.provenance?.credit_line === 'string' ? m.provenance.credit_line : null,
               node_scale: typeof m?.display?.node_scale === 'number' && m.display.node_scale > 0 ? m.display.node_scale : null } }))   // 11-28: 既定のノードの長さの倍率（密度から。prep が書く）
    return
  }
  if (!files.includes(db)) { res.status(404).json({ error: `DB が無い: ${db}` }); return }
  const m = manifestFor(db)
  if (!m) { res.json({ db, name: db.replace(/\.db$/, ''), label: null, provenance: null, manifest: false }); return }
  res.json({ db, name: m.name ?? db.replace(/\.db$/, ''), label: m.label || null, provenance: m.provenance ?? null, manifest: true,
             emitter_rev: m.emitter_rev ?? null, built_at: m.db_built_at ?? null, total_bytes: m.total_bytes ?? null,
             n_files: Array.isArray(m.files) ? m.files.length : null, manifest_built_at: m.manifest_built_at ?? null })
})
