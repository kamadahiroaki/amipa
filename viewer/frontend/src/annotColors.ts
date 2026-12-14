// アノテーション着色の共有パレット。GraphCanvas の描画と App の凡例で色定義を一元化する。
export const GIE_COLORS: Record<string, number> = {
  gneg: 0xf1f3f5, gpos25: 0xced4da, gpos50: 0x868e96, gpos75: 0x495057, gpos100: 0x212529,
  acen: 0xe03131, gvar: 0x63e6be, stalk: 0x74c0fc,
}
export function stainToColor(stain: string | undefined): number {
  return (stain && GIE_COLORS[stain]) || 0xadb5bd
}
// 遺伝子密度ランプ端点 / exon・intron・exon エッジの代表色（GraphCanvas の描画と一致）。
export const GENE_DENSITY_LOW = 0xd0bfff
export const GENE_DENSITY_HIGH = 0x5f3dc4
export const EXON_COLOR = 0x2b8a3e
export const INTRON_COLOR = 0xd3f9d8
export const hexCss = (c: number) => '#' + (c & 0xffffff).toString(16).padStart(6, '0')

// 12-14: コピー数のばらつき（Copy number ▸ Variation）の色。GraphCanvas の塗りと App の凡例で共有
export const CNV_GAIN = 0xe03131    // 多くのハプロタイプより多い（増）
export const CNV_LOSS = 0x1971c2    // 多くのハプロタイプより少ない（減。その配列を持たないハプロタイプを含む）
export const CNV_BOTH = 0x9c36b5    // 増と減が同じくらい（反復の回数が株ごとに違う所など）
export const CNV_NONE = 0xdee2e6    // ばらつきが書く下限（既定 1%）未満
export const CNV_FAINT = 0xf1f3f5   // 濃さの起点
export const CNV_SAT = 400          // この千分率（40%）で最も濃い
/** cn_h "n<id>|E|最頻|×0,×1,×2,×3,×4+|最大" を読む文に */
export function cnHistText(h: string | null | undefined): { leaf: string; E: number; mode: number; counts: number[]; max: number } | null {
  if (!h) return null
  const p = h.split('|'); if (p.length < 5) return null
  const counts = p[3].split(',').map(Number)
  return { leaf: p[0], E: Number(p[1]), mode: Number(p[2]), counts, max: Number(p[4]) }
}
