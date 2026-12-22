// 塩基の段の計算の Rust 版（viewer/native/msa_core、Node の N-API アドオン）を読み込む口（11-27）。
//   置き場は viewer/backend/native/msa_core.node（viewer/native/msa_core/build.sh が作る。イメージでは build-viewer.sh が焼く）。
//   AMIPA_MSA_NATIVE=0 で使わない（JS 版で計算する）。無い・読めないときも黙って JS 版に戻る（起動時に 1 行だけ知らせる）
//   AMIPA_MSA_NATIVE_PATH で別の .node を指せる（試験用）
import fs from 'fs'
import path from 'path'

// 列の並べ方の版。Rust 版の algoVersion() と合わないとき（古い .node が残っている）は JS 版で計算する（12-11。以前は古い .node を黙って使い、並べ方が JS 版と食い違った）
const MSA_ALGO = 4   // 4 = リードの向きを逆位の区間を折り返した後の LIS で決める（12-22）、2 = 基準の行を合意の並びに最もよく沿う行に（12-18）、3 = 相 2 の鍵を一番後ろの骨格で（12-18）
export interface MsaNative {
  algoVersion?(): number
  msaCompute(meta: string, gid: Float64Array, ordv: Float64Array, ors: Uint8Array): { head: string; tail: Buffer; refNode?: number | null } | null
  zstdDecompress(src: Buffer, cap: number): Buffer
}
let mod: MsaNative | null | undefined
export function msaNative(): MsaNative | null {
  if (process.env.AMIPA_MSA_NATIVE === '0') return null
  if (mod !== undefined) return mod
  mod = null
  const cands = [process.env.AMIPA_MSA_NATIVE_PATH, path.join(__dirname, '../native/msa_core.node')].filter((f): f is string => !!f)
  for (const f of cands) {
    if (!fs.existsSync(f)) continue
    try { const m = require(f) as MsaNative; const v = typeof m.algoVersion === 'function' ? m.algoVersion() : 0
      if (v !== MSA_ALGO) { console.warn(`[msa] ${f} は古い（並べ方の版 ${v}、要るのは ${MSA_ALGO}。viewer/native/msa_core/build.sh で焼き直す）。JS 版で計算する`); continue }
      mod = m; console.log(`[msa] Rust 版を使う（${f}）`); return mod } catch (e) { console.warn(`[msa] ${f} を読めない（JS 版で計算する）: ${(e as Error).message}`) }
  }
  console.log('[msa] Rust 版が無い（JS 版で計算する）')
  return mod
}

// 応答の JSON をバイト列の断片で持つ（Rust 版の結果。50 MB 級の文字列を作らずに worker からメインへ渡し、そのまま送る）。
//   parts をつなぐと閉じ括弧の無い JSON。rawClose で欄を足して閉じる
export interface RawObj { __rawParts: (string | Buffer)[] }
export const isRawObj = (o: any): o is RawObj => !!o && Array.isArray(o.__rawParts)
export function rawClose(o: RawObj, extra: [string, unknown][]): Buffer {
  const tail = extra.map(([k, v]) => ',' + JSON.stringify(k) + ':' + JSON.stringify(v)).join('') + '}'
  return Buffer.concat([...o.__rawParts, tail].map(p => (typeof p === 'string' ? Buffer.from(p, 'utf8') : p)))
}
