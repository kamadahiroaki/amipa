// 遺伝子の正式名と機能の分類（12-11）: 前処理の <db>.gfunc（prep/amipa_prep/gene_func.py、NCBI Gene の正式名＋GO から決めた大まかな分類）を引く。
//   Linear の Genes パネル（geneList.ts）が 1 遺伝子 1 行に付ける。鍵は遺伝子の名前・locus（小文字、版番号なしも）で、gid では引かない
//   （.genes を作り直しても使える）。ファイルは全ゲノムのヒトで数 MB。1 回の一覧で引くのは遺伝子の数（上限 2 万）× 高々 3 回の主キーの点の問い合わせ。
//   .gfunc の無い DB では null（列を出さない）。
import Database from 'better-sqlite3'
import fs from 'fs'
import path from 'path'
import { getDbDir } from './db'

export type FuncCat = { key: string; label: string; go: string[] }
export type GeneFunc = { db: Database.Database; file: string; mtime: number; taxon: string; cats: FuncCat[]; sources: any[]; built: string
  byKey: Database.Statement; info: Database.Statement }
const cache = new Map<string, GeneFunc | null>()

function fileOf(dbFile: string): string | null {
  const base = path.join(getDbDir(), path.basename(dbFile)); const cands = [base + '.gfunc']; try { cands.push(fs.realpathSync(base) + '.gfunc') } catch { /* ignore */ }
  return cands.find(c => { try { return fs.existsSync(c) } catch { return false } }) ?? null
}

export function openGeneFunc(dbFile: string): GeneFunc | null {
  const f = fileOf(dbFile)
  if (!f) { cache.set(dbFile, null); return null }
  let mt = 0; try { mt = fs.statSync(f).mtimeMs } catch { return null }
  const c = cache.get(dbFile); if (c && c.file === f && c.mtime === mt) return c
  if (c) { try { c.db.close() } catch { /* ignore */ } }
  try {
    const d = new Database(f, { readonly: true, fileMustExist: true })
    const meta = Object.fromEntries((d.prepare('SELECT key, value FROM meta').all() as { key: string; value: string }[]).map(r => [r.key, r.value]))
    if (!String(meta.format || '').startsWith('gfunc-')) { d.close(); cache.set(dbFile, null); return null }
    const g: GeneFunc = { db: d, file: f, mtime: mt, taxon: meta.taxon || '', cats: JSON.parse(meta.categories || '[]'), sources: JSON.parse(meta.sources || '[]'), built: meta.built || '',
      byKey: d.prepare('SELECT geneid FROM gname WHERE key = ?').pluck(), info: d.prepare('SELECT geneid, symbol, full_name, cat, cats FROM info WHERE geneid = ?') }
    cache.set(dbFile, g); return g
  } catch (e) { console.log(`[gfunc] ${f} を開けない: ${(e as Error).message}`); cache.set(dbFile, null); return null }
}

export type FuncRow = { eid: number; sym: string; fn: string; cat: number | null; cats: number | null }
/** 名前の候補（先に当たったもの）。鍵は小文字・locus は版番号を除いた形も試す */
export function funcOf(g: GeneFunc, keys: (string | null | undefined)[], memo?: Map<number, FuncRow | null>): FuncRow | null {
  for (const k0 of keys) {
    if (!k0) continue
    const k = k0.toLowerCase()
    for (const kk of k.includes('.') && /\.\d+$/.test(k) ? [k, k.replace(/\.\d+$/, '')] : [k]) {
      const id = g.byKey.get(kk) as number | undefined
      if (id == null) continue
      if (memo?.has(id)) return memo.get(id)!
      const r = g.info.get(id) as { geneid: number; symbol: string; full_name: string; cat: number | null; cats: number | null } | undefined
      const out = r ? { eid: r.geneid, sym: r.symbol, fn: r.full_name || '', cat: r.cat, cats: r.cats } : null
      memo?.set(id, out); return out
    }
  }
  return null
}
