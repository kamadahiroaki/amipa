// .genes format 5（2026-11-24）の GFF の行の塊を読む。書く側は prep/amipa_prep/gffstore.py（形の説明もそちら）。
//   facc(a, acc, f0, f1, nfeat, b0, b1) … 注釈ファイル 1 つ。gffblk(b, a, f0, f1, fo, n, l0, l1, txt, fids) … 書き出しの行を約 4 MiB ごとに zstd（l0・l1 は行番号の範囲）
//   1 株の GFF の書き出しは、その株の塊を b の順に伸長してつなぐだけ（format 4 の書き出しと 1 バイトも違わない）。
//   1 行（属性）の読み出しは、fid の行番号の入る塊を 1 つ（境界なら 2 つ）伸長する（lineOf・attrsOf）。
import type Database from 'better-sqlite3'
import { decompress } from 'fzstd'
import { FeatStore, decodeFids } from './featStore'

type Blk = { lines: string[]; idx: Map<number, number> }

export class GffStore {
  private accs: { f0: number; f1: number; b0: number | null; b1: number | null }[]
  private cache = new Map<number, Blk>()
  private fs: FeatStore | null   // genes-v3 format 6: 行番号は flno、fids は差分
  constructor(private db: Database.Database) {
    this.accs = (db.prepare('SELECT f0, f1, b0, b1 FROM facc WHERE f0 IS NOT NULL ORDER BY f0').all() as any[])
    this.fs = FeatStore.isV6(db) ? new FeatStore(db) : null
  }
  static isV5(db: Database.Database): boolean { return !!db.prepare("SELECT 1 FROM sqlite_master WHERE type='table' AND name='gffblk'").get() }
  /** 注釈ファイル acc の行があるか（format 4 の SELECT 1 FROM feature WHERE acc = ? と同じ意味） */
  hasFeatures(acc: string): boolean { const r = this.db.prepare('SELECT nfeat FROM facc WHERE acc = ?').get(acc) as any; return !!r && r.nfeat > 0 }
  /** 書き出しの塊（伸長したもの）を順に。'#' の行だけの株も含む。無ければ空 */
  *exportChunks(acc: string): Generator<Buffer> {
    const r = this.db.prepare('SELECT b0, b1 FROM facc WHERE acc = ?').get(acc) as any
    if (!r || r.b0 == null) return
    const q = this.db.prepare('SELECT txt FROM gffblk WHERE b = ?')
    for (let b = r.b0; b <= r.b1; b++) yield Buffer.from(decompress((q.get(b) as any).txt))
  }
  hasHeaderOnly(acc: string): boolean { const r = this.db.prepare('SELECT b0 FROM facc WHERE acc = ?').get(acc) as any; return !!r && r.b0 != null }
  private block(b: number): Blk {
    let v = this.cache.get(b)
    if (!v) {
      const r = this.db.prepare('SELECT fo, txt, fids FROM gffblk WHERE b = ?').get(b) as any
      const lines = Buffer.from(decompress(r.txt)).toString('utf8').split('\n'); lines.pop()
      const fb = decompress(r.fids); const f0 = new Int32Array(fb.buffer.slice(fb.byteOffset, fb.byteOffset + fb.byteLength)); const f = this.fs ? decodeFids(f0) : f0
      const idx = new Map<number, number>(); for (let i = 0; i < f.length; i++) if (f[i] > 0) idx.set(f[i] + r.fo, i)
      v = { lines, idx }
      if (this.cache.size > 8) this.cache.clear()
      this.cache.set(b, v)
    }
    return v
  }
  private blocksOf(fid: number, lineno?: number | null): number[] {
    let lo = 0, hi = this.accs.length - 1, k = -1
    while (lo <= hi) { const m = (lo + hi) >> 1; if (this.accs[m].f0 <= fid) { k = m; lo = m + 1 } else hi = m - 1 }
    if (k < 0 || fid > this.accs[k].f1 || this.accs[k].b0 == null) return []
    // 塊は行番号の順（GTF で補った gene の行は fid が後ろでも行番号は前）なので、fid の行番号で引く。境界で同じ行番号が分かれれば 2 つ
    const ln = lineno ?? (this.fs ? this.fs.linenoOf(fid) : ((this.db.prepare('SELECT lineno FROM feat WHERE fid = ?').get(fid) as any)?.lineno ?? null)); if (ln == null) return []
    return (this.db.prepare('SELECT b FROM gffblk WHERE b BETWEEN ? AND ? AND l0 <= ? AND l1 >= ? ORDER BY b').all(this.accs[k].b0, this.accs[k].b1, ln, ln) as any[]).map(x => x.b)
  }
  /** fid の GFF の 1 行（書き出しのとおり）。写しの行など、元の GFF に無い行は null */
  lineOf(fid: number, lineno?: number | null): string | null {
    for (const b of this.blocksOf(fid, lineno)) { const v = this.block(b); const i = v.idx.get(fid); if (i != null) return v.lines[i] }
    return null
  }
  /** fid の第 9 列（属性。第 9 列より後ろに TAB があればそれも含む） */
  attrsOf(fid: number, lineno?: number | null): string | null {
    const l = this.lineOf(fid, lineno); if (l == null) return null
    let p = -1; for (let k = 0; k < 8; k++) { p = l.indexOf('\t', p + 1); if (p < 0) return '' }
    return l.slice(p + 1)
  }
}
