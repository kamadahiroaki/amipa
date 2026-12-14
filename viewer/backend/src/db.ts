import Database from 'better-sqlite3'
import path from 'path'
import fs from 'fs'

const DB_DIR = process.env.DB_DIR || path.resolve(__dirname, '../../../data/db')

// 巨大 DB(WG 258GB 等)では索引の無い MAX/blob 全走査が同期でイベントループを数十秒〜分塞ぎ、
// サーバー全体が無反応になる。ファイルサイズで巨大判定し、そうした起動時スキャンを飛ばす閾値。
// stats.ts(coverage/hb/mult)と paths.ts(/annot_dicts の gene_cnt MAX)が共通で使う単一定義。
export const HUGE_DB_BYTES = 20e9
const fileSizeCache = new Map<string, number>()
export function dbBytes(filename: string): number {
  const safeName = path.basename(filename)
  if (!fileSizeCache.has(safeName)) {
    let n = 0
    try { n = fs.statSync(path.join(DB_DIR, safeName)).size } catch { /* ignore */ }
    fileSizeCache.set(safeName, n)
  }
  return fileSizeCache.get(safeName)!
}

const cache = new Map<string, Database.Database>()

// C(2026-07-22): 接続ごとの SQLite ページキャッシュを厚くする。backend は DB ごとに readonly 接続を
// 1つキャッシュ(下記 cache)しているので、その接続に大きめ cache_size を与えるとパンで一度読んだ
// ページが backend プロセス内に保持され、OS ページキャッシュが他ユーザの大ジョブで evict されても
// warm(~1ms) を維持できる(WG=Lustre & 共有ノードで効く)。DB ファイルは無改変・接続側ランタイム設定。
// ⚠ 初回 cold の実 I/O は減らない(データは一度 Lustre から読む)。負値=KB(上限、触った分だけ確保)。
// 巨大 DB(WG 等 >HUGE_DB_BYTES)は厚め、それ以外は控えめ。env AMIPA_CACHE_MB で上書き可。
function cacheKbFor(filename: string): number {
  const env = Number(process.env.AMIPA_CACHE_MB)
  if (Number.isFinite(env) && env > 0) return Math.round(env * 1024)
  return dbBytes(filename) >= HUGE_DB_BYTES ? 512 * 1024 : 64 * 1024
}
// mmap は Lustre で効かない/制限される場合があるため既定 off。AMIPA_MMAP_BYTES=<bytes> で有効化し実測して採否。
const MMAP_BYTES = Number(process.env.AMIPA_MMAP_BYTES) || 0

/** demo-workers: この isolate で開いている DB の接続（/api/admin/mem 用） */
export function openDbReport(): { db: string; cacheKb: number }[] { return [...cache.keys()].map(f => ({ db: path.basename(f), cacheKb: cacheKbFor(f) })) }

export function getDb(filename: string): Database.Database {
  const cached = cache.get(filename)
  if (cached) {
    try {
      cached.prepare('SELECT 1').get()
      return cached
    } catch {
      cache.delete(filename)
      try { cached.close() } catch {}
    }
  }

  const safeName = path.basename(filename)
  const dbPath = path.join(DB_DIR, safeName)
  const db = new Database(dbPath, { readonly: true })
  try {
    db.pragma(`cache_size = -${cacheKbFor(filename)}`)
    if (MMAP_BYTES > 0) db.pragma(`mmap_size = ${MMAP_BYTES}`)
  } catch { /* pragma 失敗は致命的でない: 既定設定で続行 */ }
  attachNameTri(db, dbPath)
  attachAnnot(db, dbPath)
  attachReads(db, dbPath)
  attachTiled(db, dbPath)
  attachCov(db, dbPath)
  attachHomol(db, dbPath)
  cache.set(filename, db)
  return db
}

// サイドカーは ATTACH する。readonly 接続に ATTACH した DB は SQLite が同じフラグで開くので書き込み不可のまま
// （SQLITE_READONLY を実測確認済）。URI 形式は better-sqlite3 が SQLITE_USE_URI 無効でビルドされており
// CANTOPEN になるので素のパスで渡す。

// アノテーションのサイドカー `<db>.annot`（prep/amipa_prep/annotate.py 産）を an として ATTACH。
//
// ★なぜサイドカーが要るか（2026-08-10 実測）: 主 DB 内の node_annot は rowid 昇順に書いても
//   **物理配置が散る**。SQLite が新ページを **freelist から再利用**するためで、実測で
//   wgpggb.povu.fin は freelist 14.2GB / mcgrch38.povu.fin は 11.6GB もの穴がある
//   （emitter の hapidx --into-db が旧 R-Tree を drop した跡など）。その結果 node_annot の
//   走査が 4KB ランダム読みになり 0.4 MB/s / CPU 4% まで落ちた（索引作成が 7 時間見込み）。
//   新規ファイルには freelist が無いので追記＝物理連続が保証される。10GB 程度なので
//   順読みプリウォームも 6 秒で済む。主 DB 内で書き直しても再び freelist から取るので直らない。
// 無ければ何もしない（= 主 DB の node_annot にフォールバック、graceful）。
export const ANNOT_SUFFIX = '.annot'
export function annotPath(dbPath: string): string { return dbPath + ANNOT_SUFFIX }
// <db><suffix> を symlink 側と実体側の両方で探す（11-30）。DB_DIR の <名前>.db が出力一式の中の DB への
//   リンクのとき（公開デモの置き方）、サイドカーはリンクの隣には無い。以前は .annot・.reads・.nametri だけ
//   リンクの隣しか見ておらず、デモで Reads の辺の太さ・Read depth・グラフ上の注釈が黙って消えていた
function sidecarOf(dbPath: string, suffix: string): string | null {
  const cands = [dbPath + suffix]
  try { const rp = fs.realpathSync(dbPath); if (rp !== dbPath) cands.push(rp + suffix) } catch { /* */ }
  return cands.find(c => { try { return fs.existsSync(c) } catch { return false } }) ?? null
}
function attachAnnot(db: Database.Database, dbPath: string): void {
  const p = sidecarOf(dbPath, ANNOT_SUFFIX)
  try {
    if (!p) return
    db.prepare('ATTACH DATABASE ? AS an').run(p)
  } catch (e) {
    console.warn('annot sidecar attach failed (主 DB の node_annot で続行):', p, String(e))
  }
}

// リード索引のサイドカー `<db>.reads`（prep/amipa_prep/reads_attach.py 産）を rd として ATTACH。
// 転置索引 node_reads(gfa_id→aln_id blob)・read_aln・read_cov・edge_read_support・read_src を持つ。
// per-visit の read_node は廃止（WG で 73億行に膨張するため）。base の layered DB は改変しない。
// 無ければ何もしない（= リード機能だけ無効で従来動作、graceful）。
// タイル順サイドカー `<db>.tiled`（prep/amipa_prep/tile_index.py 産）を tl として ATTACH。
// viewer の唯一の空間索引（詳細 tiled.ts）。無い・古い DB は /api/stats が incompatible を返す。
// data/db は実体への symlink で運用しているので、symlink 側と実体側の両方を探す。
export const TILED_SUFFIX = '.tiled'
function attachTiled(db: Database.Database, dbPath: string): void {
  const cands = [dbPath + TILED_SUFFIX]
  try { const rp = fs.realpathSync(dbPath); if (rp !== dbPath) cands.push(rp + TILED_SUFFIX) } catch { /* */ }
  for (const p of cands) {
    try {
      if (!fs.existsSync(p)) continue
      db.prepare('ATTACH DATABASE ? AS tl').run(p)
      attachTiledX(db, p)
      attachTiledCn(db, p)
      return
    } catch (e) {
      console.warn('tiled attach failed (この DB は表示できない):', p, String(e))
      return
    }
  }
}

// 11-12: タイルと同じ鍵 (layer, mkey, id) でノードの合意座標を持つサイドカー `<db>.tiledx`（prep/amipa_prep/tiled_x.py）を tq として ATTACH。
//   /nodes（タイル経路）がノードと一緒に合意座標を返すので、Traversals の locate がスーパーノードを名前で 1 件ずつ引かなくてよい。
//   .tiled と大きさが合わない（作り直した）なら付けない。AMIPA_TILEDX=0 で付けない
function attachTiledX(db: Database.Database, tiledPath: string): void {
  if ((process.env.AMIPA_TILEDX ?? '1') === '0') return
  const p = tiledPath.replace(/\.tiled$/, '.tiledx'); if (!fs.existsSync(p)) return
  try {
    db.prepare('ATTACH DATABASE ? AS tq').run(p)
    const m = db.prepare("SELECT value FROM tq.meta WHERE key='tiled_size'").get() as { value: string } | undefined
    if (!m || m.value !== String(fs.statSync(tiledPath).size)) { console.warn('tiledx は .tiled と合わない（作り直しが要る）:', p); db.prepare('DETACH DATABASE tq').run() }
  } catch (e) { console.warn('tiledx attach failed:', p, String(e)) }
}
// 12-14: タイルと同じ鍵 (layer, mkey, id) で「ハプロタイプの間のコピー数のばらつき」を持つサイドカー `<db>.tiledcn`
//   （prep/amipa_prep/cn_var.py）を tc として ATTACH。グラフの Copy number ▸ Variation の塗りに使う。
//   /nodes は nx に 'cn' があるときだけ相乗りさせる（他の表示では読まない）。.tiled と大きさが合わなければ付けない。AMIPA_TILEDCN=0 で付けない
function attachTiledCn(db: Database.Database, tiledPath: string): void {
  if ((process.env.AMIPA_TILEDCN ?? '1') === '0') return
  const p = tiledPath.replace(/\.tiled$/, '.tiledcn'); if (!fs.existsSync(p)) return
  try {
    db.prepare('ATTACH DATABASE ? AS tc').run(p)
    const m = db.prepare("SELECT value FROM tc.meta WHERE key='tiled_size'").get() as { value: string } | undefined
    if (!m || m.value !== String(fs.statSync(tiledPath).size)) { console.warn('tiledcn は .tiled と合わない（作り直しが要る）:', p); db.prepare('DETACH DATABASE tc').run() }
  } catch (e) { console.warn('tiledcn attach failed:', p, String(e)) }
}
export function hasTiledCn(db: Database.Database): boolean {
  try { return !!db.prepare("SELECT 1 FROM pragma_database_list WHERE name='tc'").get() } catch { return false }
}
/** tiledcn の meta（ハプロタイプの数・書いた行の下限など）。無ければ null */
export function tiledCnMeta(db: Database.Database): Record<string, string> | null {
  if (!hasTiledCn(db)) return null
  const c = (db as any).__tcmeta; if (c) return c
  let m: Record<string, string> | null = null
  try { m = Object.fromEntries((db.prepare('SELECT key, value FROM tc.meta').all() as { key: string; value: string }[]).map(r => [r.key, r.value])) } catch { m = null }
  ;(db as any).__tcmeta = m; return m
}
/** tiledx に逆位のマスク（im0, im1）があるか（11-12） */
export function hasTiledXInv(db: Database.Database): boolean {
  if (!hasTiledX(db)) return false
  const c = (db as any).__txinv; if (c != null) return c
  let v = false; let w = 0; try { const cs = (db.prepare('PRAGMA tq.table_info(nx)').all() as { name: string }[]).map(r => r.name); v = cs.includes('im0'); while (cs.includes('im' + w)) w++ } catch { v = false }
  ;(db as any).__txinv = v; (db as any).__txinvW = w; return v
}
/** 逆位マスクの語数（11-20: 64 hap ごとに 1 語。以前は im0・im1 の 2 語固定で 128 hap まで） */
export function tiledXInvWords(db: Database.Database): number { hasTiledXInv(db); return (db as any).__txinvW || 0 }
export function hasTiledX(db: Database.Database): boolean {
  try { return !!db.prepare("SELECT 1 FROM pragma_database_list WHERE name='tq'").get() } catch { return false }
}

// 11-22 被覆のサイドカー（db_meta.cov_format=hapcov1）: `<db>.ncov` を nc、`<db>.ecov` を ec として ATTACH（読み手は covStore.ts）。
// data/db は実体への symlink のことがあるので、symlink 側と実体側の両方を探す。無ければ何もしない（f0 の DB は本体の表を読む）
function attachCov(db: Database.Database, dbPath: string): void {
  const bases = [dbPath]
  try { const rp = fs.realpathSync(dbPath); if (rp !== dbPath) bases.push(rp) } catch { /* */ }
  for (const [ext, al] of [['.ncov', 'nc'], ['.ecov', 'ec']] as const) {
    for (const b of bases) {
      const p = b + ext
      try {
        if (!fs.existsSync(p)) continue
        db.prepare(`ATTACH DATABASE ? AS ${al}`).run(p)
        break
      } catch (e) { console.warn('cov sidecar attach failed:', p, String(e)); break }
    }
  }
}

// 11-27 相同な組のサイドカー `<db>.homol`（prep/amipa_prep/homol.py、形式 homol-v4）を hm として ATTACH（読み手は homol.ts）。
// symlink 側と実体側の両方を探す。形式・.tiled との整合は homolInfo が見る（合わなければ画面の Homology を押せない形にする）
export const HOMOL_SUFFIX = '.homol'
function attachHomol(db: Database.Database, dbPath: string): void {
  if ((process.env.AMIPA_HOMOL ?? '1') === '0') return
  const cands = [dbPath + HOMOL_SUFFIX]
  try { const rp = fs.realpathSync(dbPath); if (rp !== dbPath) cands.push(rp + HOMOL_SUFFIX) } catch { /* */ }
  for (const p of cands) {
    try {
      if (!fs.existsSync(p)) continue
      db.prepare('ATTACH DATABASE ? AS hm').run(p)
      // ATTACH した DB の page cache は既定 2 MB（主 DB の cache_size は効かない）。全ゲノムの全景の層（L0 で約 49 MB）を
      // 同じ接続で読み直すたびに OS から読み直していたので、触った分だけ確保する上限を付ける（AMIPA_HOMOL_CACHE_MB、既定 64）
      try { const mb = Number(process.env.AMIPA_HOMOL_CACHE_MB); db.pragma(`hm.cache_size = -${Math.round((mb > 0 ? mb : 64) * 1024)}`) } catch { /* */ }
      return
    } catch (e) { console.warn('homol attach failed (Homology は無効で続行):', p, String(e)); return }
  }
}

export const READS_SUFFIX = '.reads'
export function readsPath(dbPath: string): string { return dbPath + READS_SUFFIX }
function attachReads(db: Database.Database, dbPath: string): void {
  const p = sidecarOf(dbPath, READS_SUFFIX)
  try {
    if (!p) return
    db.prepare('ATTACH DATABASE ? AS rd').run(p)
  } catch (e) {
    console.warn('reads sidecar attach failed (リード機能は無効で続行):', p, String(e))
  }
}

// この接続でリード索引をどこから引くか。'rd' = サイドカー、'main' = 本体内（レガシー）、null = 無し。
const readsSchemaCache = new WeakMap<Database.Database, string | null>()
export function readsSchema(db: Database.Database): string | null {
  let v = readsSchemaCache.get(db)
  if (v === undefined) {
    v = null
    for (const s of ['rd', 'main']) {
      try {
        // 12-11: 形式 3 の転置索引は node_reads_blk（nodeReads.ts）
        if (db.prepare(`SELECT 1 FROM ${s}.sqlite_master WHERE type='table' AND name IN ('node_reads', 'node_reads_blk')`).get()) {
          v = s
          break
        }
      } catch { /* 未 ATTACH の rd は例外。無しとして次へ */ }
    }
    readsSchemaCache.set(db, v)
  }
  return v
}

// ノード名 trigram 索引（prep/amipa_prep/name_index.py 産）。新しい DB は emitter が **本体内** に
// nmdict/nmfts を作るので ATTACH 不要。旧 DB 向けにサイドカー `<db>.nametri` があれば tri として
// ATTACH する（無ければ何もしない＝部分一致だけ従来の全走査にフォールバック、graceful）。
// 解決順は nameTriSchema() が「本体 → サイドカー → 無し」で判定する。
export const NAMETRI_SUFFIX = '.nametri'
export function nameTriPath(dbPath: string): string { return dbPath + NAMETRI_SUFFIX }
function attachNameTri(db: Database.Database, dbPath: string): void {
  const p = sidecarOf(dbPath, NAMETRI_SUFFIX)
  try {
    if (!p) return
    db.prepare('ATTACH DATABASE ? AS tri').run(p)
  } catch (e) {
    console.warn('nametri attach failed (部分一致は全走査で続行):', p, String(e))
  }
}

// この接続で trigram 索引をどう引けるか。'main' = 本体内 nmfts、'tri' = サイドカー、null = 無し。
const nameTriCache = new WeakMap<Database.Database, string | null>()
export function nameTriSchema(db: Database.Database): string | null {
  let v = nameTriCache.get(db)
  if (v === undefined) {
    v = null
    for (const s of ['main', 'tri']) {
      try {
        if (db.prepare(`SELECT 1 FROM ${s}.sqlite_master WHERE type='table' AND name='nmfts'`).get()) {
          v = s
          break
        }
      } catch { /* 未 ATTACH の tri は例外。無しとして次へ */ }
    }
    nameTriCache.set(db, v)
  }
  return v
}

// 書き込み用に開く（編集の DB 反映専用）。readonly キャッシュとは別に都度開いてクローズする。
// 別コネクションなので、コミット後はキャッシュ済み readonly 接続の次回読み取りに反映される。
export function getWritableDb(filename: string): Database.Database {
  const safeName = path.basename(filename)
  const dbPath = path.join(DB_DIR, safeName)
  const d = new Database(dbPath)
  // 編集の書き戻しはタイル索引（<db>.tiled）にも及ぶ（save_edits が nodes_t / edges_t の行を動かす）
  attachTiled(d, dbPath)
  return d
}

export function getDbDir(): string {
  return DB_DIR
}
