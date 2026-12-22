// 通過（traversal）パネルの描画（vanilla、canvas）。試作ページ trav.html と主画面の Traversals パネル（components/TravPanel.tsx）の両方がこれを使う。
// 元は試作ページ `<db>.trav`（functions/anchor2/build/synteny2_build.py）を /api/trav/* で読む。設計: plans/anchor2-traversals.md
// 上段: 表示範囲を持続度の高い境界で K 個のブロックに切る（予算切り。原子をそのまま出すと全景で細かすぎる）。横軸は bp に比例（原子の bp を累積）。
// 行: ハプロタイプ ＞ コンティグ ＞ 通過をブロックごとの片に割り、ブロックの色で塗る（同じ色＝同じブロック＝株間の対応）。
//   合意座標モード: 片はその座標の位置。逆位（コンティグの主な向きと逆）は下段に下げて紫の枠と左向きの三角、転座（コンティグ内の順が合意と違う）は下段に灰の枠。
//   各行の並びモード: 行ごとにコンティグを bp の順に詰める。1 コンティグの株（環状）は、主な向きが逆なら鏡にし、座標の最小の通過が左に来るよう回す。
//   連結線は bp で等間隔に標本し、隣の行の同じ場所を結ぶ（密度が一定）。
type Atom = { id: number; x0: number; x1: number; bp: number; nhap: number }
type Bound = { x: number; support: number; persistence: number }
type Hap = { hid: number; hap: string; ncontig: number; nexcl: number; bp: number }
type Trav = { id: number; pid: number; hid: number; i0: number; i1: number; x0: number; x1: number; dir: number; copy: number; nanch: number; bp: number; bp0?: number; pn?: string; cs?: number; ce?: number; fs?: boolean; fe?: boolean; cs0?: boolean; ce1?: boolean; ceL?: boolean; rep?: boolean; trim?: [number, number]; ox0?: number; ox1?: number; k?: number; members?: Trav[] }   // k, members = 同じ場所を繰り返し通る通過をまとめた片
type Copy = { id: number; pid: number; hid: number; x0: number; x1: number; ia0: number; ia1: number; ib0: number; ib1: number; bpa: number; bpb: number }
type Rep = { id: number; pid: number; hid: number; i0: number; i1: number; bp: number; x0: number; x1: number }
type Dup = { kind: 'redund' | 'overlap'; hid: number; x0: number; x1: number; pid: number; pid2?: number; path: string; bp: number; n: number }   // 行では見えない 2 回目（冗長コンティグ・通過の重なり）
type AtomStat = { id: number; nhap: number; nhap2: number; tangled?: boolean; counts: Record<string, number> }
type Root = { meta: any; H: number; R: number; total_bp: number; haps: Hap[]; atoms: Atom[]; bounds: Bound[] }
type Block = { id: number; x0: number; x1: number; bp: number; a0: number; a1: number; nhap: number; nhap2: number; tangled: boolean }
// 錨の列（ブロックと塩基の間の段）: /api/trav/cols。列＝表示範囲を画面幅で等分した座標区間。行＝通過。pres 錨の有無（0–255）、cls アレル番号（0 多数派、255 掛からない）、ins 挿入 bp
type ColRow = { id: number; pid: number; hid: number; dir: number; copy: number; tw0: number; tw1: number; pres: Uint8Array; cls: Uint8Array; ins: Uint16Array; frq: Uint8Array; bpc: Uint32Array }   // bpc = 列ごとのこの行のトークンの bp（各行の並びの幅）
type Cols = { x0: number; x1: number; ncol: number; ntok: number; nleaf?: number; nanch: Uint16Array; ncls: Uint8Array; nrow: Uint16Array; major: Uint16Array; rows: ColRow[]; byId: Map<number, ColRow>; majIns?: Uint16Array }   // majIns＝列ごとの多数派アレルの行の ins の中央値（挿入は多数派より長い分だけを示す。11-22）
const CLS_COL = ['#c9ced2', '#e67e22', '#2980b9', '#27ae60', '#8e44ad', '#c0392b', '#16a085', '#d35400', '#7f8c8d']   // アレル番号 → 色（0 多数派は灰）
// 色相 → 24 bit の整数（グラフのノード色）
function hslToInt(h: number, sPct: number, lPct: number): number { const sat = sPct / 100, l = lPct / 100; const c = (1 - Math.abs(2 * l - 1)) * sat; const hp = (h % 360) / 60; const x = c * (1 - Math.abs(hp % 2 - 1)); let r = 0, g2 = 0, b = 0; if (hp < 1) { r = c; g2 = x } else if (hp < 2) { r = x; g2 = c } else if (hp < 3) { g2 = c; b = x } else if (hp < 4) { g2 = x; b = c } else if (hp < 5) { r = x; b = c } else { r = c; b = x } const m = l - c / 2; const R = Math.round((r + m) * 255), G = Math.round((g2 + m) * 255), B = Math.round((b + m) * 255); return (R << 16) | (G << 8) | B }
// 11-26: u8 は Uint8Array.from(…, 関数) をやめた（1 バイトごとに呼び出しがあり、v2 の要約で 0.3 秒）
const u8 = (b: string) => { const t = atob(b); const n = t.length; const a = new Uint8Array(n); for (let i = 0; i < n; i++) a[i] = t.charCodeAt(i); return a }; const u16 = (b: string) => { const a = u8(b); return new Uint16Array(a.buffer, a.byteOffset, a.byteLength >> 1) }; const u32 = (b: string) => { const a = u8(b); return new Uint32Array(a.buffer, a.byteOffset, a.byteLength >> 2) }

import { contigOf, sampleOf } from '../pathNames'
import { segName, segSetDb, onSegNames, segIds } from '../segNames'
import { fetchReadTally, fetchBubbleMsaRanges, BubbleMsaResp, MsaCol, MsaRow } from '../api/client'
import { renderPair, diffEvents, DIFF_MAX_BP, type PResp, type CRSide } from './contigRouteView'
import { docsLang } from '../docsLink'
import { matchHapToKey } from './hapKey'
import { SvgContext } from './svgCtx'
import { parseTarget, parseWorklist, targetText, toJsonl, type Target, type WorkRecord, type Status } from './worklist'
import { naReason, naTag, AvailMap } from '../avail'
import { mountOverview, computePeaks, OvBand, OvPoint, OvPeak, OverviewHandle } from './travOverview'
import { buildTree, compareTrees, medoid, Clade, codeDist } from './travTree'
import { foldTree, cutForRows, pruneTree, parseHapQuery, type FoldRule } from './travFold'
import { fitBar } from '../fitBar'
import { placeNearSoon, fitDown } from '../floatPos'
import { sel as selStore, strainKey } from '../selection'
import { mountGeneList, GENE_LIST_CSS } from './geneList'
import { type InsItem, type InsSource, insColor, insLabel, insTooltip, extResults, useSource, usedSources, sourcesText, alnToVcf, CITE, INS_LEGEND, saveFile } from './extAnnot'
type VEvt = [number, number, number, number, number, number, (string | null)?]   // [種類, x, 参照のアミノ酸位置, ref, alt, 印, 原因のノード名（nodes=1 のときだけ。範囲外は null）]（genevar_build.py の事象。種類は VEV_NAME の順）
type Vfx = { a: string; aty: string | null; cut?: string | null; aaa: number; b: string; baa: number; ref: number; cnt: number[] | null; cat: string | null; pair: number | null; ev?: VEvt[] }
type Gene = { gs?: number; vfx?: Vfx; proj?: number | null; orth?: number | null; frac?: number; gid: number; pid: number; hid: number; tr: number; x0: number; x1: number; s0: number; e0: number; start: number; end: number; strand: string; fwd: boolean; type: string; name: string; locus: string; product: string; pseudo: boolean; anchored: boolean; og: number; ch?: [string, number, number][]; nodes?: { names: string[]; cds: { names: string[]; phase: number; strand: string; so: number; eo: number; first: boolean }[]; exon: string[][]; t0: number; t1: number } }   // ch = 子（'cds'|'exon'|'utr', x0, x1）、nodes = 塩基の段用（ノード名）
type Pres = { cover: number; n0: number; n1: number; n2: number; part: number; absent: number[]; multi: number[]; partial: number[] }
type OGroup = { para?: string[] | null; og: number; x0: number; x1: number; n: number; nhap: number; name: string; fwd: number; npseudo: number; kind: string; pres?: Pres }   // 見出しの遺伝子トラック（オルソログ群＝錨の共有で結んだ遺伝子）
// 11-25（段階 2）: Linear で作った株の区間に付ける外部で調べるの材料（挿入の札の説明・VEP の VCF の作り方）
export type IvExt = { title?: string; info?: string[]; name?: string; getSeq?: () => Promise<string>; organism?: string; ucscDb?: string | null; vcf?: () => Promise<{ lines: string[]; keys: string[]; note: string } | null>; resultKey?: string }
export interface TravCallbacks {
  onBaseMsa?: (ranges: number[][], label: string) => void   // 塩基へ: [distill のパス番号, s0, e0, コンティグの主な向き] の列
  onVisible?: (v: { names: string[]; sync: boolean } | null) => void          // 表示範囲の錨のノード名（グラフを寄せる・強調）
  onFilter?: (sel: { names: string[] } | null) => void                         // グラフをこの範囲に絞る（葉の名前の集合）／解除
  onGraphRange?: () => void                                                    // 「グラフの範囲を開く」: 主画面が見えているノード名を openNames に渡す
  onHoverNodes?: (names: string[] | null) => void                              // 塩基の段でホバーしたノード（グラフで強調）
  onRange?: (v: { names: string[]; colors: number[] | null; fit: boolean; hide: boolean; direct?: boolean; fitNames?: string[] } | null) => void   // 表示範囲のノードと色（ブロックの色相）。hide＝範囲外を隠す（集合は葉の名前）。direct＝名前はグラフが描いている層のもの（そのまま薄灰の判定に使う）。fitNames＝寄せる先（葉の名前）
  getVisibleNames?: () => string[]                                             // 主画面のグラフに見えているノード名（広い範囲での塗り分けに使う）
  getVisibleLocs?: () => { name: string; x: number; y: number; loc?: { x: number; kind: number; frac?: number; xmin?: number; xmax?: number } }[]
  getVisibleNodes?: () => { name: string; x: number; y: number; loc?: { x: number; kind: number; frac?: number; xmin?: number; xmax?: number } }[]           // 同じノードの画面上の位置（world 座標。全体図の山とグラフ側の札の位置）
  getGraphViewport?: () => { x1: number; x2: number; y1: number; y2: number } | null   // グラフの表示範囲（world。全体図の「中央を重く」）
  onPeaks?: (peaks: OvPeak[] | null) => void                                   // 全体図の山（文字つき）→ グラフ側の札
  onPeakHover?: (letter: string | null, names: string[] | null, color?: number | null) => void        // 全体図で山にカーソル → グラフでその山のノードを強調（color ＝ブロックの色。11-11）
  onReadFocusClear?: () => void                                               // 強調中のリードを利用者が解除した（Esc・何も無い所のクリック。11-17）
  onPeakPicked?: (peak: OvPeak) => void                                        // 山（全体図・札）を選んだ → グラフをその山の塊に寄せる（塊が画面より十分小さいとき）
}
export interface TravOpts { db: string; params?: URLSearchParams; page?: boolean }   // page: 試作ページ（window のエラー表示、説明を開いたまま、グラフ連動なし）
export interface TravHandle { setDb(db: string): void; destroy(): void; locateNodes(names: string[]): void; openNames(names: string[]): void; openRoute(pn: string): void; revealHap(name: string): boolean; extFor(path: string, start: number, end: number): Promise<IvExt | null>; refHap(): string | null; goTo(t: Target): Promise<boolean>; emphasize(haps: string[] | null, label?: string): number; resetLinks(): void; graphMoved(): void; getState(): any; setState(st: any): void; hoverPeak(letter: string | null): void; goPeak(letter: string): void; setFilter(on: boolean): void; setNBlocks(n: number): void; focusRead(r: { aln: number; name: string; nodes: string[] } | null): Promise<void> }
const BODY = "<div class=\"tv-bar\">\n  <span class=\"ui-seg\"><button id=\"tv_all\" title=\"全体を見る（今の範囲は履歴に残る）\" data-tiny=\"F\">Fit</button><button id=\"tv_back\" title=\"1 つ前の範囲とレベルに戻る\" data-tiny=\"B\">Back</button><button id=\"tv_wide\" title=\"中心を保って範囲を 3 倍に広げる\" data-short=\"Out\" data-tiny=\"O\">Zoom out</button></span>\n  <span class=\"ui-seg\" id=\"tv_modeseg\" role=\"radiogroup\" aria-label=\"並び\"><button data-mode=\"coord\" role=\"radio\" title=\"全株を共通の横軸（錨の並び）に揃えて並べる\" data-short=\"Cons\" data-tiny=\"C\">Consensus</button><button data-mode=\"rows\" role=\"radio\" title=\"各株を自分の並び（コンティグの順）で並べる\" data-short=\"Rows\" data-tiny=\"R\">Per row</button></span><select id=\"tv_mode\" style=\"display:none\"><option value=\"coord\">共通の横軸</option><option value=\"rows\">各行の並び</option></select>\n  <span class=\"tv-nav\" title=\"レベル: Blocks › Anchors › Nodes › Bases。灰色のレベルは今の範囲では開けない（ホバーで理由）\"><button id=\"tv_up\" class=\"ui-btn ui-btn-sm\" aria-label=\"浅く\" title=\"1 レベル浅く\">↑</button><span id=\"tv_crumb\"></span><button id=\"tv_down\" class=\"ui-btn ui-btn-sm\" aria-label=\"深く\" title=\"1 レベル深く\">↓</button></span><select id=\"tv_rung\" style=\"display:none\"><option value=\"auto\">自動</option><option value=\"blocks\">ブロック</option><option value=\"cols\">錨の列</option></select><button id=\"tv_base\" disabled style=\"display:none\">塩基へ ↓</button>\n  <button id=\"tv_graphrange\" class=\"ui-btn ui-btn-sm\" title=\"グラフで今見えているノードが Linear の横軸のどこに当たるかを全体図の山で示す。山が 1 つならそこへ移る。複数なら全体図で選ぶ\" data-short=\"Graph\" data-tiny=\"G\">From graph</button>\n  <span id=\"tv_rng\" class=\"tv-muted fit-opt2\"></span>\n  <span style=\"position:relative\"><input id=\"tv_gfind\" type=\"search\" class=\"ui-input ui-select-sm\" placeholder=\"Gene\" title=\"遺伝子名・locus・別名の前方一致、産物名の部分一致（3 文字以上）。入力中に候補を出す。Enter で 1 件に決まればその範囲へ移る。写しが離れた場所に分かれる遺伝子は場所ごとに選べる\" style=\"width:130px\"><div id=\"tv_gres\"></div></span><span id=\"tv_gfoc\" class=\"tv-gfoc\" style=\"display:none\"></span>\n  <button id=\"tv_gpres\" class=\"ui-btn ui-btn-sm\" title=\"表示範囲の遺伝子の一覧（名前・種類・位置・向き・持つ株の数・有無やコピー数の違い・機能喪失の目安）。並べ替え・絞り込み・TSV。行のクリックでその遺伝子へ\">Genes</button>\n  <span class=\"ui-menu-wrap\"><button class=\"ui-btn ui-btn-sm\" data-pop=\"tv_popsel\" title=\"株の選択・並べ替え・まとめ\" data-short=\"Haps ▾\" data-tiny=\"H ▾\">Haplotypes ▾</button>\n    <div id=\"tv_popsel\" class=\"ui-menu tv-pop\" style=\"display:none;min-width:340px\">\n      <div class=\"ui-menu-title\">Haplotypes</div>\n      <label class=\"ui-menu-row\" title=\"入れると、Linear の行を選んだ株だけに絞る（既定は切る。切っているときは全株を出し、選んだ株は上に写して印を付ける）\"><input id=\"tv_onlysel\" type=\"checkbox\"> 選んだ株だけ（行を絞る）</label>\n      <label class=\"ui-menu-row\" title=\"選んだ株（上部バーのチップ）の行の写しを見出しのすぐ下に置く。本来の位置にも残す\"><input id=\"tv_pinsel\" type=\"checkbox\"> 選んだ株を上に写す</label>\n      <label class=\"ui-menu-row\" title=\"参照の株（種の株と GRCh38・CHM13）の行は、選んだかどうかに関係なく見出しのすぐ下に写す\"><input id=\"tv_pinref\" type=\"checkbox\"> 参照の株を上に写す</label>\n      <div class=\"ui-menu-row\"><span id=\"tv_selinfo\" class=\"tv-muted\"></span><span class=\"tv-spacer\"></span><button id=\"tv_selclear\" class=\"ui-btn ui-btn-sm\" title=\"選んだ株をすべて外す（上部バーの「すべて解除」と同じ）\" disabled>Clear</button></div>\n      <div class=\"ui-menu-row\" title=\"属性表（TSV または CSV）。1 行目は列名、1 列目は sample またはハプロタイプ名（HG00438、HG00438#1 など）。読み込むだけでサーバには送らない\"><span style=\"flex:1;min-width:0;overflow:hidden;text-overflow:ellipsis;white-space:nowrap\" id=\"tv_attrinfo\" class=\"tv-muted\">No attributes</span><button id=\"tv_attrload\" class=\"ui-btn ui-btn-sm\">Load…</button><input id=\"tv_attrfile\" type=\"file\" accept=\".tsv,.txt,.csv,.tab\" style=\"display:none\"></div>\n      <label class=\"ui-menu-row\" title=\"属性表にある株だけを Linear に出す（主画面の選択・リボンは変えない）。参照の株は表に無くても残す\"><input id=\"tv_onlyattr\" type=\"checkbox\" disabled> Only haplotypes in table</label>\n      <div class=\"ui-menu-row\" title=\"株を群に分けて並べる。群の中は下の Order の順（Tree なら群ごとに樹形図を作る）\"><label for=\"tv_grpby\" style=\"flex:1\">Group by</label><select id=\"tv_grpby\" class=\"ui-select ui-select-sm\" style=\"max-width:190px\"><option value=\"\">None</option><option value=\"sel\">Selected first</option></select></div>\n      <div class=\"ui-menu-row\"><label for=\"tv_order\" style=\"flex:1\">Order</label><select id=\"tv_order\" class=\"ui-select ui-select-sm\"><option value=\"tree\">Tree</option><option value=\"name\">Name</option><option value=\"len\" title=\"表示範囲の両端の間の、その株のコンティグの長さ（座位の長さ）の順。重複・欠失の大きさで株が並ぶ\">Locus length</option></select></div>\n      <div class=\"ui-menu-row\" id=\"tv_cutwrap\" title=\"樹形図の高さの閾値。左へ動かすほど多くの枝をまとめる（右端で解除）。まとめた枝は代表 1 株（群の中心＝他との距離の和が最小）だけを出し、行頭に +n、木には三角\"><span style=\"flex:1;white-space:nowrap\">Collapse similar</span><input type=\"range\" id=\"tv_cut\" min=\"0\" max=\"100\" value=\"100\" style=\"width:110px\"><small id=\"tv_cuttxt\" class=\"tv-muted\"></small></div>\n      <div class=\"ui-menu-row\" title=\"行数を決めると、その行数以下になるように閾値を自動で選ぶ（範囲を動かしても保つ）。棒を動かすと外れる\"><label for=\"tv_rowtgt\" style=\"flex:1\">Rows at most</label><input type=\"number\" id=\"tv_rowtgt\" class=\"ui-input ui-select-sm\" min=\"1\" step=\"1\" placeholder=\"—\" style=\"width:70px\"></div>\n      <div class=\"ui-menu-row\" title=\"畳んだ枝の中で、ここで選んだものが違う株を別の行に分ける（値ごとに 1 行）。既定は検索で強調している遺伝子のコピー数\"><label for=\"tv_apart\" style=\"flex:1\">Keep apart</label><select id=\"tv_apart\" class=\"ui-select ui-select-sm\" style=\"max-width:190px\"><option value=\"\">None</option><option value=\"gf\" selected>強調中の遺伝子のコピー数</option><option value=\"gl\">コピー数と機能喪失の目安</option></select></div>\n      <label class=\"ui-menu-row\" title=\"選んだ株と、上に写した（固定した）株は畳まずに行に残す。枝の株を全部選んでいるときは、その枝は畳める\"><input id=\"tv_keepsel\" type=\"checkbox\" checked> 選んだ株・固定した株は畳まない</label>\n      <label class=\"ui-menu-row\" title=\"入れている間、今の樹形図と開閉の状態を、範囲やレベルを変えても作り直さない。切ると今の範囲で作り直す\"><input id=\"tv_keeptree\" type=\"checkbox\"><span>Keep tree<span id=\"tv_keepinfo\" class=\"ui-sub\">範囲を動かしても樹形図を作り直さない</span></span></label>\n      <div class=\"ui-menu-row\"><span id=\"tv_foldinfo\" class=\"tv-muted\" style=\"flex:1\"></span><button id=\"tv_foldreset\" class=\"ui-btn ui-btn-sm\" disabled title=\"手で畳んだ・開いた枝と、抜き出した株を元に戻す（棒と行数の指定は残す）\">Reset</button></div>\n      <div class=\"ui-menu-note\">行の名前のクリックで 1 株、樹形図の枝（縦線）のクリックで畳み、赤い三角か +n のクリックで 1 段開く（Shift で全部）。枝の株をまとめて選ぶ・外すのは右クリックのメニューから。選んだ株はグラフのパスの選択と同じもの</div>\n    </div></span>\n  <span class=\"ui-menu-wrap\"><button id=\"tv_linkbtn\" class=\"ui-btn ui-btn-sm\" data-pop=\"tv_poplink\" title=\"グラフとの連動\" data-tiny=\"K ▾\">Link ▾</button>\n    <div id=\"tv_poplink\" class=\"ui-menu tv-pop\" style=\"display:none;min-width:300px\">\n      <div class=\"ui-menu-title\">Link to graph</div>\n      <label class=\"ui-menu-item\" title=\"グラフに見えているノードを座標（葉＝錨、錨でない葉＝直前の錨、スーパーノード＝子孫の多数派）で引き、表示範囲の中をブロックの色、外を薄灰にする。灰のまま残るのは範囲外と座標の無いノード\"><input id=\"tv_sync\" type=\"checkbox\"><span>Color<span class=\"ui-sub\">範囲のノードをブロックの色、範囲外を薄い灰に</span></span></label>\n      <label class=\"ui-menu-item\" title=\"パネルの範囲を動かすたびに、グラフをその範囲に寄せる。切っていても、全体図の山・帯や遺伝子の検索で場所を選んだときは寄せる\"><input id=\"tv_gfit\" type=\"checkbox\" checked><span>Follow<span class=\"ui-sub\">範囲を動かすたびにグラフをその範囲へ</span></span></label>\n      <label class=\"ui-menu-item\" title=\"グラフに、この表示範囲に属するノード（錨と、錨の間の錨でないノード）だけを描く（薄灰でなく非表示）。複雑な領域でノードが予算を超えて粗い層に落とされたときに使う（グラフの「表示予算超過」の表示から入れられる）。範囲外へ繋がる辺とパスリボンは切れ端になる。範囲が全体のとき・範囲のノードが多すぎるときは絞らない\"><input id=\"tv_gfilter\" type=\"checkbox\"><span>Filter<span class=\"ui-sub\">範囲のノードだけ描く（表示予算を超えるとき）</span></span></label>\n    </div></span>\n  <span class=\"ui-menu-wrap\"><button id=\"tv_wlbtn\" class=\"ui-btn ui-btn-sm\" data-pop=\"tv_popwl\" title=\"地点の一覧（BED・VCF・遺伝子名・座標など）を 1 か所ずつ見る\" data-tiny=\"L ▾\">List ▾</button>\n    <div id=\"tv_popwl\" class=\"ui-menu tv-pop\" style=\"display:none;min-width:380px\">\n      <div class=\"ui-menu-title\">Worklist</div>\n      <div class=\"ui-menu-row\" title=\"BED（0 始まり）・VCF（.gz 可。END・SVLEN・BND、遺伝型から保有株の群）・JSON Lines（書き出した一覧）・1 行 1 項目の文字列。読み込むだけでサーバには送らない\"><span id=\"tv_wlinfo\" class=\"tv-muted\" style=\"flex:1;min-width:0;overflow:hidden;text-overflow:ellipsis;white-space:nowrap\">No list</span><button id=\"tv_wlload\" class=\"ui-btn ui-btn-sm\">Load…</button><button id=\"tv_wlexport\" class=\"ui-btn ui-btn-sm\" disabled title=\"印とメモを付けた一覧を JSON Lines で保存（Load で読み戻せる）\">Export</button><button id=\"tv_wlclear\" class=\"ui-btn ui-btn-sm\" disabled title=\"一覧を外す（印とメモもこのブラウザから消える。残すなら先に Export）\">Unload</button><input id=\"tv_wlfile\" type=\"file\" accept=\".bed,.vcf,.gz,.jsonl,.json,.txt,.tsv,.csv,.list\" style=\"display:none\"></div>\n      <div class=\"ui-menu-row\"><textarea id=\"tv_wlpaste\" class=\"ui-input\" rows=\"3\" placeholder=\"貼り付け: 1 行 1 項目（BRCA2 / chr22:36,253,964-36,266,033 / CHM13#chr22:… / node:123,456 / x:1000-2000）\" style=\"flex:1;min-width:0;font-size:11px\"></textarea><button id=\"tv_wlpastego\" class=\"ui-btn ui-btn-sm\">Use</button></div>\n      <div class=\"ui-menu-row\" title=\"各地点で開くレベル。Auto は範囲の葉が少なければ Nodes レベル（今までどおり）。JSON Lines の stage があればそちらを優先\"><label for=\"tv_wlstage\" style=\"flex:1\">Open</label><select id=\"tv_wlstage\" class=\"ui-select ui-select-sm\"><option value=\"auto\">Auto</option><option value=\"node\">Nodes</option><option value=\"base\">Bases</option></select></div>\n      <div class=\"ui-menu-row\"><label for=\"tv_wlshow\" style=\"flex:1\">Show</label><select id=\"tv_wlshow\" class=\"ui-select ui-select-sm\"><option value=\"todo\">To do</option><option value=\"later\">Later</option><option value=\"skip\">Skipped</option><option value=\"done\">Done</option><option value=\"all\">All</option></select></div>\n      <div id=\"tv_wllist\" style=\"max-height:240px;overflow:auto;font-size:11px;border-top:1px solid #e3e3e3\"></div>\n      <div class=\"ui-menu-note\">◀ ▶ で移る。Later・Skip・Done は印を付けて次へ。印とメモはこのブラウザに残る（DB ごと）。コンソールの amipaLinear.go(\"chr22:1-2000\") や URL の ?go= でも同じ移動</div>\n    </div></span>\n  <span class=\"ui-menu-wrap\"><button id=\"tv_expbtn\" class=\"ui-btn ui-btn-sm\" data-pop=\"tv_popexp\" title=\"図・樹形図・データを書き出す\" data-tiny=\"E ▾\">Export ▾</button>\n    <div id=\"tv_popexp\" class=\"ui-menu tv-pop\" style=\"display:none;min-width:300px\">\n      <div class=\"ui-menu-title\">Figure</div>\n      <button class=\"ui-menu-item\" data-exp=\"svg\" title=\"今のレベル・範囲・並び・固定をそのまま。全行（スクロールで見えていない行も）。Illustrator・Inkscape で編集できる\">SVG (vector, all rows)</button>\n      <button class=\"ui-menu-item\" data-exp=\"png\" title=\"SVG と同じ内容を 3 倍の解像度で（行が多いと canvas の上限で倍率を下げる）\">PNG (3×, all rows)</button>\n      <div class=\"ui-menu-title\">Tree</div>\n      <button class=\"ui-menu-item\" data-exp=\"nwk\" title=\"今の範囲・レベルの距離で作った木（まとめる前の全株）。枝の長さ＝併合の高さの差。FigTree・iTOL・ape などで読める\">Newick (.nwk)</button>\n      <div class=\"ui-menu-title\">Data</div>\n      <button class=\"ui-menu-item\" data-exp=\"rows\" title=\"今の並び（上から）: 株・sample・群・固定・まとめ（代表なら枝の株数）・属性表の列\">Row order + groups (TSV)</button>\n      <button class=\"ui-menu-item\" data-exp=\"bed\" title=\"範囲に掛かる通過を、各株のコンティグの座標で（0 始まり）。名前＝株、ほかの列に横軸の位置・向き・何回目の写しか。bedtools などに\">Traversals (BED, contig coords)</button>\n      <button class=\"ui-menu-item\" data-exp=\"pav\" title=\"ブロック（横軸の区間）× 株: + 順向き、- 逆向き、± 両方、. 無し、数字＝通過の回数（2 以上）\">Blocks × haplotypes (TSV)</button>\n      <button class=\"ui-menu-item\" data-exp=\"srcs\" title=\"この表示で使った外部資源（前処理で手元で使ったもの・このブラウザから問い合わせたもの）と引用。SVG の図には同じ内容を desc に入れる\">External resources + citations (text)</button>\n      <button class=\"ui-menu-item\" data-exp=\"aln\" title=\"Bases レベルのときだけ: 見えているアラインメント（表示の向き）を FASTA で\">Alignment (FASTA, bases stage)</button>\n      <div class=\"ui-menu-note\">The overview strip and hover highlights are not included in figures.</div>\n    </div></span>\n  <span id=\"tv_busy\" style=\"display:none\">Computing…</span><span id=\"tv_info\" class=\"tv-muted fit-opt\" style=\"font-size:11px\"></span>\n  <button id=\"tv_lgd\" class=\"ui-iconbtn\" aria-label=\"説明\" title=\"凡例・説明の表示／非表示\">?</button>\n  <label id=\"tv_minanchL\" class=\"tv-muted\" title=\"ブロックを作る錨の最小数\"><span data-short=\"Min\">Min anchors</span> <input id=\"tv_minanch\" class=\"ui-input ui-select-sm\" type=\"number\" value=\"50\" min=\"0\" step=\"10\" style=\"width:64px\"></label>\n  <label style=\"display:none\">ブロック <input id=\"tv_nblk\" type=\"number\" value=\"30\" min=\"1\" max=\"500\" step=\"5\"></label>\n</div>\n<div id=\"tv_basegrp\" class=\"tv-bar tv-bar2\" style=\"display:none\">\n  <button id=\"tv_bclose\" style=\"display:none\" title=\"Bases レベルを閉じて、ブロック／錨の列に戻る\">↑ 戻る</button>\n  <span class=\"tv-muted fit-opt\">Zoom</span><span class=\"ui-seg\"><button id=\"tv_zout\" title=\"縮小（Ctrl+ホイール下）\">−</button><button id=\"tv_zin\" title=\"拡大（Ctrl+ホイール上。格子のダブルクリックは 2 段）\">＋</button><button id=\"tv_zfit\" title=\"窓全体を画面幅に（俯瞰）\">Fit</button><button id=\"tv_zbase\" style=\"display:none\" title=\"文字が読める 7 px/塩基まで一気に拡大\">Bases</button></span><span id=\"tv_ztxt\" class=\"tv-muted fit-opt2\"></span>\n  <span class=\"ui-divider fit-opt\"></span>\n  <label class=\"tv-muted\" title=\"比較の基準。多数派＝列ごとの最頻の塩基、参照＝参照パスの行（無ければ先頭の行）。列見出しの下段に出る\">Ref <select id=\"tv_cmp\" class=\"ui-select ui-select-sm\"><option value=\"major\">Majority</option><option value=\"ref\">Reference</option></select></label>\n  <label title=\"基準と同じ塩基を · で省き、違う塩基だけ色で出す\"><input id=\"tv_bdiff\" type=\"checkbox\" checked><span data-short=\"Diff\"> Diff only</span></label>\n  <label title=\"CDS の中の塩基の違いを、座位ごとのモデル（最も多くの株が同じ区間に持つ CDS の注釈）の読み枠で全行のコドンに読み、基準（多数派か参照）のコドンと比べる。セルの上辺の色: 灰 同義・橙 非同義・赤 終止獲得／終止喪失／開始喪失／フレームシフト・黄 インフレーム indel・薄い赤 読み枠がずれた区間。注釈の無い行もモデルの枠で読む。ホバーで p.Ala123Thr の形と遺伝子ごとの要約（★機能喪失）\"><input id=\"tv_beff\" type=\"checkbox\" checked><span data-short=\"Eff\"> Effects</span></label>\n  <label title=\"このレベルのアラインメント（ノード・塩基の違い）で樹形図と行の順を作り直す。外す（既定）と、上のレベル（Anchors／Blocks）の樹形図と行の順をそのまま使い、レベルを上り下りしても同じ株が同じ高さに留まる。Order が Tree のときに効く\"><input id=\"tv_brecl\" type=\"checkbox\"><span data-short=\"Recl\"> Re-cluster</span></label>\n  <label style=\"display:none\"><input id=\"tv_bfold\" type=\"checkbox\" checked> 変異の無い群を畳む</label>\n  <span class=\"ui-divider fit-opt\"></span>\n  <label title=\"窓のノードを通るリード（サイドカー <db>.reads）を株の行の下に並べる。サンプルごとに上限の本数まで（窓のノードを多く通るものから）\"><input id=\"tv_breads\" type=\"checkbox\" checked><span data-short=\"Rd\"> Reads</span></label><select id=\"tv_bmode\" class=\"ui-select ui-select-sm\" style=\"width:80px\" title=\"リードの表示。展開＝1 本 1 行（名前つき）、詰める＝サンプルごとに重ならないリードを同じ行に左から詰める（ショートリード・リード長より広い窓）、要約＝サンプルごとに深さ（灰の棒）と基準と違う塩基の割合（色）だけ。自動＝詰めて行が 3 割以上減るなら詰める、行が 120 を超えるなら要約。詰めた行では、サンプルの名前と範囲のリードの本数をそのサンプルの最初の行にだけ書く\"><option value=\"auto\">Auto</option><option value=\"expand\">Expand</option><option value=\"pack\">Pack</option><option value=\"cov\">Summary</option></select><input id=\"tv_breadmax\" class=\"ui-input ui-select-sm\" type=\"number\" value=\"40\" min=\"5\" max=\"300\" step=\"5\" style=\"width:60px\" title=\"サンプルあたりのリードの本数\">\n  <label title=\"参照（GRCh38）座標の注釈（サイドカー <db>.ann）: RepeatMasker の反復と、GIAB ベンチマークの変異（HG002/3/4）を見出しの下に並べる。参照のノードの列にだけ付く\"><input id=\"tv_bann\" type=\"checkbox\" checked><span data-short=\"Rep\"> Repeats · GIAB</span></label>\n  <select id=\"tv_bexp\" class=\"ui-select ui-select-sm\" style=\"width:120px\" title=\"この Bases レベルの配列をテキスト（FASTA）で保存する\"><option value=\"\">Export…</option><option value=\"aln\">Alignment (as shown)</option><option value=\"alnt\">Alignment (own strand)</option><option value=\"seq\">Sequences (unaligned)</option></select><select id=\"tv_bexpw\" class=\"ui-select ui-select-sm\" style=\"width:130px\" title=\"書き出す行\"><option value=\"all\">All rows</option><option value=\"shown\">Visible rows</option><option value=\"marked\">Selected haplotypes</option></select>\n</div>\n<div id=\"tv_wlbar\" class=\"tv-wlbar\" style=\"display:none\"><button id=\"tv_wlprev\" class=\"ui-btn ui-btn-sm\" title=\"前の地点\">◀</button><span id=\"tv_wlcur\" class=\"tv-wlcur\"></span><button id=\"tv_wlnext\" class=\"ui-btn ui-btn-sm\" title=\"次の地点（印は変えない）\">▶</button><button id=\"tv_wlend2\" class=\"ui-btn ui-btn-sm\" style=\"display:none\" title=\"もう一方の端（BND など）\">End 2</button><select id=\"tv_wlalt\" class=\"ui-select ui-select-sm\" style=\"display:none;max-width:220px\" title=\"候補（遺伝子の別の場所など）\"></select><span id=\"tv_wlkeys\" class=\"tv-wlkeys\" title=\"Keys work when no text box has focus\">[N]ext [P]rev [L]ater [S]kip [D]one</span><button id=\"tv_wllater\" class=\"ui-btn ui-btn-sm\" title=\"後で見る印を付けて次へ\">Later</button><button id=\"tv_wlskip\" class=\"ui-btn ui-btn-sm\" title=\"スキップの印を付けて次へ\">Skip</button><button id=\"tv_wldone\" class=\"ui-btn ui-btn-sm\" title=\"済の印を付けて次へ\">Done</button><input id=\"tv_wlnote\" class=\"ui-input ui-select-sm\" placeholder=\"Note\" style=\"width:160px\"></div>\n<div id=\"tv_ovw\"></div>\n<div id=\"tv_key\" class=\"tv-key\"></div>\n<div id=\"tv_legend\" class=\"tv-legend\"><b>上段</b> 四角＝ブロック（高さ＝通る株の割合）。赤い帯＝2 回以上通る株がある。灰と「?」＝もつれ（順序が一直線にならない）。縦線＝ブロックの境界。ダブルクリックでそのブロックへ\n  <b>Blocks</b> 色＝ブロック（同じ色＝株の間で同じ場所）。<span style=\"color:#8e44ad\">紫の枠と ◀</span>＝逆向き（そのコンティグの主な向きと逆＝逆位）。矢印は逆向きの片にだけ付く。黒の破線＝転座。灰の点線＝横軸の置き違い（その範囲の株の 8 割以上が同じ片を同じ所に離して持つ。転座と数えない）。各行の並びの茶の二重線＝同じコンティグの中で参照の位置が大きく跳ぶ所（横軸で隣に置かれた別の区間）。薄い色と上辺の橙＝横軸での位置が定まらない片（共有する株が少なく、錨が横軸の広い範囲に散らばる。転座とは数えない）。白の抜け＝欠失。斜線と ×k＝同じ場所を k 回通る\n  <b>Anchors</b> 片を画面の列に切って塗る。アレル＝列の中でその株が通るノードの並び。淡いブロックの色＝多数派アレル（最も多くの株が持つ）。それ以外は少数派アレル（この株だけのものも含む）: 列が細かいときは橙・青・緑・紫…（同じ色＝同じ配列）、列が広い（20 錨超）ときは灰＝この株だけ、橙→赤＝共有する株が多いほど赤。白＝錨なし（欠失）、薄い＝一部欠失、上辺の黒＝挿入（錨でない配列が多数派アレルより長い分。アレルの別とは独立）。下辺の帯＝ブロックの色\n  <b>遺伝子</b> 見出しの矢印＝遺伝子群（濃い青緑＝9 割以上の株が持つ、紫＝RNA、灰＝擬似）。行の下の帯＝その株の遺伝子（緑＝タンパク質をコード、紫＝RNA、灰＝擬似。向きは線の上の山形と端の矢じり）。赤い枠＝機能喪失の目安、橙の点線＝参照の側が外れ値の見込み\n  <b>行頭</b> n contigs＝範囲を通るコンティグが 2 本以上（1 本のときは書かない）。コンティグの構成は Tracks の Contigs をオンにすると行の下の帯に出る（色＝コンティグの区別、黒の短い棒＝コンティグの端、幅があれば名前）。色の四角の数字＝選んだ遺伝子の、この範囲のコピー数。紫の小さな印＝この範囲に、行にしていない同じ株の別コンティグ（ほぼ同じ所を通るもの）がある。ホバーで中身、Tracks › Hidden copies で行の下に紫の破線\n  <b>Nodes・Bases</b> 各株の配列を列に並べる。· ＝基準（多数派か参照）と同じ。紫＝逆向きに通る区間\n</div>\n<div class=\"tv-body\"><div id=\"tv_hbox\" class=\"tv-hbox\"><input id=\"tv_hfind\" type=\"search\" class=\"ui-input\" placeholder=\"Find haplotype\" autocomplete=\"off\" spellcheck=\"false\" title=\"株の名前の一部か、読み込んだ属性表の値（AFR など）で探す。カンマ・改行区切りで複数。畳まれて見えない株も出る。Enter・↑↓ で移動、Linear の上で Ctrl+F（⌘F）でもここに入る\"><small id=\"tv_hfindn\"></small><div id=\"tv_hres\" class=\"tv-hres\"></div></div><div id=\"tv_wrap\" class=\"tv-wrap\"><canvas id=\"tv_pin\"></canvas><div id=\"tv_sp0\"></div><canvas id=\"tv_cv\"></canvas><canvas id=\"tv_ov\"></canvas><div id=\"tv_sp1\"></div><div id=\"tv_bscroll\" title=\"Bases レベルの横スクロール（格子のドラッグ、横スワイプ・Shift+ホイールでも動く）\"><div></div></div><div id=\"tv_tip\"></div></div>\n<aside id=\"tv_glist\" class=\"tv-glist\" style=\"display:none\"></aside><aside id=\"tv_route\" class=\"tv-route\" style=\"display:none\"></aside><aside id=\"tv_lanes\" class=\"tv-lanes\">\n  <button id=\"tv_lanesbtn\" class=\"tv-lanes-strip\" aria-label=\"表示する帯\" title=\"表示する帯（遺伝子・リード・連結線など）\"><span id=\"tv_lanesarrow\">‹</span><span class=\"tv-vert\">Tracks <span id=\"tv_lanescnt\"></span></span></button>\n  <div class=\"tv-lanes-panel\">\n    <div class=\"tv-lanes-head\"><b>Tracks</b></div>\n    <label title=\"各行の片の下に、その株の遺伝子（.genes サイドカー）を置く。緑＝横軸の向きに +、橙＝−、灰＝擬似。ホバーで名前・産物\"><input id=\"tv_genes\" type=\"checkbox\" checked> Genes</label>\n    <div class=\"tv-sub\"><label for=\"tv_gsrc\">Source</label><select id=\"tv_gsrc\" class=\"ui-select ui-select-sm\" title=\"出す遺伝子の組: Annotation＝各株の GFF の注釈と、注釈の無い株へ参照の注釈をノードの共有で写したもの（prep の genes 工程）。GFF only＝写したものを出さない（行の帯・機能喪失の目安・Bases レベルの帯）。Projection＝全株へ参照の注釈を写したもの（prep の --gene-sets annot,proj のとき、注釈のある株にも写しがある）。Both＝行ごとに注釈（上）と写し（下、注釈のある株だけ）の 2 段。Bases レベルの変異の効果は、GFF の注釈だけでも参照の CDS の読み枠で全行を読む。「遺伝子の有無」の一覧は常に写しで数える\"><option value=\"all\">Annotation</option><option value=\"gff\">GFF only</option><option value=\"proj\">Projection</option><option value=\"both\">Both</option></select></div>\n    <div id=\"tv_lanereads\">\n      <label title=\"株の行の下に、アラインメントしたリード（<db>.reads）を出す。サンプルごとに上が深さ（その位置の錨を通るアラインメントの数）、下がリード（掛かる範囲を詰めて並べる。途切れはリードが錨を外れた所）。リードが多すぎる範囲（4,000 本超、詰めた段が 40 超）は深さだけ。Blocks・Anchors レベルでは Consensus の並びのときだけ。Nodes・Bases レベルではバーの Reads と同じ切り替えで、見せ方（展開・詰める・要約）はバーで選ぶ\"><input id=\"tv_treads\" type=\"checkbox\" checked> Reads</label>\n      <div class=\"tv-sub\" style=\"position:relative\"><span>Samples</span><button id=\"tv_rsamp\" class=\"ui-btn ui-btn-sm\" title=\"出すリードのサンプル（既定は全部）。1 つ以上選ぶとそのサンプルだけを、Blocks・Anchors・Nodes・Bases の各レベルで出す。サンプルが 9 以上で全部のときは、合計の深さ 1 行とリードを混ぜて詰めた表示\">All samples ▾</button><div id=\"tv_rsbox\" style=\"display:none;position:absolute;right:0;top:30px;z-index:30;background:#fff;border:1px solid var(--ui-border);border-radius:8px;box-shadow:var(--ui-shadow);padding:6px;max-height:320px;overflow:auto;font:12px system-ui;min-width:220px\"></div></div>\n    </div>\n    <label><input id=\"tv_showlines\" type=\"checkbox\" checked> Links<span class=\"ui-sub\">隣の行の同じ場所を結ぶ線</span></label>\n    <label><input id=\"tv_showctg\" type=\"checkbox\"> Contigs<span class=\"ui-sub\">行の下の帯＝コンティグの構成（色で区別、黒の棒＝端、名前）、続きを結ぶ弧</span></label>\n    <label><input id=\"tv_showclip\" type=\"checkbox\"> Clips<span class=\"ui-sub\">灰の破線＝構築時にコンティグが切られた所</span></label>\n    <label title=\"株の側の挿入配列（参照に無い 50 bp 以上の配列と、参照だけにある配列）の分類。前処理の insann 工程が手元で RepeatMasker（Dfam の公開ライブラリ）と minimap2（参照への写し）で付けたもの。クリックで配列の保存と、このブラウザから外部（Dfam・VEP・BLAST・BLAT）で調べる窓\"><input id=\"tv_insann\" type=\"checkbox\" checked> Insertions<span class=\"ui-sub\">挿入配列の分類（Dfam・参照の写し）</span></label>\n    <label><input id=\"tv_showdup\" type=\"checkbox\"> Hidden copies<span class=\"ui-sub\">行の下の紫＝行に出していない 2 回目</span></label>\n    <label title=\"株（ハプロタイプ）ごとに、横軸の各区画をその株の全コンティグ（除外コンティグも）が何回通るか。前処理の .cnv（trav 工程、既存の出力一式には amipa prep upgrade --only cnv）\"><input id=\"tv_cnband\" type=\"checkbox\" checked> Copy number<span class=\"ui-sub\">行の下の帯と上の集計（灰＝0 回・青＝2 回・濃い青＝3 回以上）、行頭に座位の長さの差</span></label>\n    <label title=\"同じ株の重なる通過（2 回目以降）と除外コンティグの通過を、株の下の段に分けて描く。段は横軸の始まりの順。株あたり 8 段・全体で 400 段まで\"><input id=\"tv_cnexp\" type=\"checkbox\"> Expand copies<span class=\"ui-sub\">2 回目以降の通過と除外コンティグを株の下の段に</span></label>\n    <label><input id=\"tv_showcopies\" type=\"checkbox\" checked> Copies<span class=\"ui-sub\">2 回以上通る株の赤い帯</span></label>\n    <label><input id=\"tv_showreps\" type=\"checkbox\" checked> Repeats<span class=\"ui-sub\">反復の本体・再訪の印</span></label>\n    <label><input id=\"tv_showbounds\" type=\"checkbox\" checked> Boundaries<span class=\"ui-sub\">ブロックの境界の縦線</span></label>\n  </div>\n</aside></div>\n"
const CSS = ".tvpanel .tv-hbox{position:absolute;left:2px;top:1px;z-index:6;display:flex;align-items:center} .tvpanel .tv-hbox>input{height:18px;padding:0 4px;font-size:11px;width:100%;min-width:0;box-sizing:border-box} .tvpanel .tv-hbox>small{position:absolute;right:18px;top:2px;font-size:10px;color:#666;pointer-events:none;background:#fff} .tv-hres{display:none;position:absolute;left:0;top:20px;width:400px;max-height:340px;overflow:auto;background:#fff;border:1px solid #c8cdd3;border-radius:4px;box-shadow:0 6px 20px rgba(20,30,40,.18);font:11px system-ui} .tv-hres .hd{position:sticky;top:0;padding:4px 8px;background:#f6f7f9;border-bottom:1px solid #e5e5e5;display:flex;gap:6px;align-items:center;color:#555} .tv-hres .it{padding:1px 8px;min-height:20px;cursor:pointer;display:flex;gap:8px;align-items:center;white-space:nowrap} .tv-hres .it b{font-weight:600} .tv-hres .it span{color:#777;overflow:hidden;text-overflow:ellipsis;flex:1} .tv-hres .it.on,.tv-hres .it:hover{background:#e7f1ff} .tv-hres .it>small{padding:0 6px!important;min-height:0!important;height:16px;line-height:14px;font-size:10px;color:#1c7ed6;border:1px solid #adb5bd;border-radius:8px} .tv-hres .hd .ui-btn{height:20px;min-height:0;padding:0 6px;font-size:11px} .tv-hres .it .st-f{color:#b03a2e} .tv-hres .it .st-x{color:#b9770e} .tv-foldmenu{position:fixed;right:auto;top:0;left:0;min-width:190px;z-index:300} .tv-foldband,.tv-hflash{position:absolute;display:none;pointer-events:none;z-index:4} .tv-foldband{background:rgba(176,58,46,.10);border-left:2px solid #b03a2e} .tv-hflash{border:2px solid #f08c00;background:rgba(240,140,0,.18);transition:opacity .6s} .tv-gfoc{align-items:center;gap:4px;font-size:11px} .tv-gf{border:1.5px solid;border-radius:10px;padding:0 6px;white-space:nowrap;font-weight:600} .tv-gf b{cursor:pointer;margin-left:4px} .tv-gfoc label{display:inline-flex;align-items:center;gap:2px} #tv_gres .add{float:right;border:1px solid #adb5bd;border-radius:8px;padding:0 6px;margin-left:8px;color:#1c7ed6} .tvpanel { display:flex; flex-direction:column; height:100%; font:12px/1.4 var(--ui-font, system-ui, sans-serif); color:var(--ui-text, #222); background:#fff; }\n.tvpanel .tv-bar { display:flex; gap:4px; align-items:center; padding:0 6px; --ui-h:18px; --ui-h-sm:18px; line-height:1.2; background:var(--ui-panel, #fff); border-bottom:1px solid var(--ui-border, #ddd); flex-wrap:wrap; flex-shrink:0; font-size:var(--ui-fs, 13px); }\n.tvpanel .tv-bar label { display:inline-flex; align-items:center; gap:4px; white-space:nowrap; } .tvpanel button { font:inherit; }\n.tvpanel .tv-status { display:flex; gap:8px; align-items:center; padding:2px 10px; font-size:11px; color:var(--ui-muted, #555); border-bottom:1px solid var(--ui-border, #eee); flex-shrink:0; min-height:18px; } .tvpanel #tv_info { user-select:text; white-space:nowrap; overflow:hidden; text-overflow:ellipsis; min-width:0; flex:1; } .tvpanel #tv_busy { color:var(--ui-warn, #b45309); font-weight:600; }\n.tvpanel .tv-legend { font-size:11px; color:#444; padding:4px 10px; border-bottom:1px solid #e5e5e5; background:#fdfdfd; line-height:1.5; flex-shrink:0; } .tvpanel .tv-legend b { margin-right:4px; }\n.tvpanel .tv-body { display:flex; flex:1; min-height:0; position:relative; } .tvpanel .tv-wrap { position:relative; flex:1; min-width:0; min-height:0; overflow:auto; overflow-anchor:none; } .tvpanel canvas { display:block; } .tvpanel #tv_ov { position:absolute; left:0; top:0; pointer-events:none; } .tvpanel .tv-bar .ui-input, .tvpanel .tv-bar .ui-select { box-sizing:border-box; padding-top:0; padding-bottom:0; } .tvpanel .tv-wlbar .ui-btn, .tvpanel .tv-wlbar .ui-input, .tvpanel .tv-wlbar .ui-select { box-sizing:border-box; padding-top:0; padding-bottom:0; font-size:10.5px; } .tvpanel .tv-wlbar .ui-btn { padding:0 6px; } .tvpanel .tv-wlbar { display:flex; align-items:center; gap:3px; padding:0 6px; --ui-h:14px; --ui-h-sm:14px; line-height:1.15; min-height:15px; border-bottom:1px solid #e3e3e3; background:#fffbe6; font-size:11px; } .tvpanel .tv-wlkeys { flex:1; min-width:0; overflow:hidden; text-overflow:ellipsis; white-space:pre; text-align:center; color:#8a8a8a; font:10px/1 ui-monospace, Menlo, Consolas, monospace; } .tvpanel .tv-wlcur { max-width:40%; overflow:hidden; text-overflow:ellipsis; white-space:nowrap; } .tvpanel .tv-wlit { padding:1px 6px; cursor:pointer; white-space:nowrap; overflow:hidden; text-overflow:ellipsis; } .tvpanel .tv-wlit:hover { background:#eef3ff; } .tvpanel .tv-wlit.cur { background:#fff0b3; } .tvpanel #tv_pin { position:sticky; top:0; z-index:2; display:none; box-shadow:0 2px 3px rgba(0,0,0,.18); }\n.tvpanel #tv_tip { position:fixed; pointer-events:none; background:rgba(30,30,30,.92); color:#fff; padding:4px 7px; border-radius:3px; font-size:11px; display:none; max-width:min(560px, 90vw); white-space:pre-wrap; overflow-wrap:anywhere; z-index:9; }\n.tvpanel #tv_bscroll { display:none; position:sticky; bottom:0; left:0; height:14px; overflow-x:scroll; overflow-y:hidden; background:#fff; border-top:1px solid #ddd; z-index:3; } .tvpanel #tv_bscroll > div { height:1px; }\n.tvpanel #tv_gres { display:none; position:absolute; left:0; top:22px; z-index:20; max-height:320px; overflow:auto; background:#fff; border:1px solid #c8cdd3; border-radius:4px; box-shadow:0 6px 20px rgba(20,30,40,.14); font:11px system-ui; min-width:360px; } .tvpanel #tv_gres .it { padding:3px 8px; cursor:pointer; white-space:nowrap; } .tvpanel #tv_gres .it:hover { background:#eef6ff; } .tvpanel #tv_gres .k { color:#777; margin-left:6px; } .tvpanel #tv_gres .hd { padding:3px 8px; color:#666; background:#f6f7f9; border-bottom:1px solid #e5e5e5; }\n.tvpanel .tv-bar2 { background:var(--ui-bg, #f7f8fa); }\n.tvpanel .tv-spacer { flex:1 1 0; }\n.tvpanel #tv_ztxt { flex:1 1 0; min-width:40px; overflow:hidden; text-overflow:ellipsis; white-space:nowrap; order:0; }\n.tvpanel #tv_rng { flex:1 1 0; min-width:40px; overflow:hidden; text-overflow:ellipsis; white-space:nowrap; }\n.tvpanel .tv-muted { color:var(--ui-muted, #555); }\n.tvpanel .tv-nav { display:inline-flex; align-items:center; gap:4px; }\n.tvpanel #tv_crumb { display:inline-flex; align-items:center; gap:2px; margin:0 2px; }\n.tvpanel .tv-pop { top:calc(100% + 6px); right:0; }\n.tvpanel .tv-pop label.ui-menu-row, .tvpanel .tv-pop label.ui-menu-item { cursor:pointer; align-items:flex-start; }\n.tvpanel .tv-pop input[type=checkbox] { margin-top:2px; }\n.tvpanel .tv-lanes { flex-shrink:0; display:flex; flex-direction:row-reverse; position:relative; }\n.tvpanel .tv-lanes-strip { width:28px; border:none; border-left:1px solid var(--ui-border, #ddd); background:#fafbfc; color:var(--ui-muted, #555); cursor:pointer; display:flex; flex-direction:column; align-items:center; gap:6px; padding:10px 0; }\n.tvpanel .tv-lanes-strip:hover { background:var(--ui-hover, #f2f4f7); color:var(--ui-text, #222); }\n.tvpanel .tv-vert { writing-mode:vertical-rl; letter-spacing:0.08em; white-space:nowrap; }\n.tvpanel .tv-lanes-panel { display:none; width:240px; flex-direction:column; gap:10px; padding:0 14px 14px; background:#fff; border-left:1px solid var(--ui-border, #ddd); overflow:auto; font-size:var(--ui-fs, 13px); }\n.tvpanel .tv-lanes.is-open .tv-lanes-panel { display:flex; position:static; }\n.tvpanel .tv-lanes.is-pinned .tv-lanes-panel { display:flex; position:static; box-shadow:none; }\n.tvpanel .tv-lanes.is-pinned .tv-lanes-strip { display:none; }\n.tvpanel .tv-lanes-head { display:flex; align-items:center; gap:6px; padding:8px 0; border-bottom:1px solid var(--ui-border, #eee); position:sticky; top:0; background:#fff; }\n.tvpanel .tv-lanes-panel > label, .tvpanel #tv_lanereads > label { display:block; cursor:pointer; }\n.tvpanel .tv-lanes-panel .ui-sub { display:block; margin-left:22px; font-size:11px; color:var(--ui-muted, #555); }\n.tvpanel .tv-sub { display:flex; flex-direction:column; gap:4px; padding-left:22px; font-size:12px; color:var(--ui-muted, #555); margin-top:4px; }\n.tvpanel #tv_lanereads { display:flex; flex-direction:column; gap:4px; }\n.tvpanel .tv-key { display:flex; flex-wrap:wrap; align-items:center; gap:2px 12px; font-size:11px; color:#444; padding:2px 8px; border-bottom:1px solid #eee; flex-shrink:0; min-height:16px; } .tvpanel .tv-key:empty { display:none; } .tvpanel .tv-key.is-min { min-height:0; height:3px; padding:0; border-bottom:none; position:relative; overflow:visible; z-index:7; } .tvpanel .tv-key.is-min .kx { position:absolute; right:4px; top:0; height:14px; opacity:0; background:#fff; border:1px solid #ccd3db; border-radius:3px; box-shadow:0 2px 6px rgba(0,0,0,.15); } .tvpanel .tv-key.is-min:hover .kx, .tvpanel .tv-key.is-min .kx:focus-visible { opacity:1; }\n.tvpanel .tv-key .kx { border:none; background:none; padding:0 2px; margin:0; font:inherit; font-size:10px; color:#667; cursor:pointer; line-height:14px; }\n.tvpanel .tv-key .kx:hover { color:#222; background:#eef1f5; }\n.tvpanel .tv-key .k { white-space:nowrap; } .tvpanel .tv-key .sw { display:inline-block; width:14px; height:9px; margin-right:3px; vertical-align:-1px; box-sizing:border-box; border:1px solid rgba(0,0,0,.3); } .tvpanel .tv-key .kt { color:#888; margin-right:-4px; }\n.tvpanel .tv-route { flex-shrink:0; width:520px; max-width:50%; overflow:auto; border-left:1px solid var(--ui-border, #ddd); background:#fff; padding:0 10px 12px; font-size:12px; }\n.tvpanel .cr-head { display:flex; align-items:center; gap:8px; position:sticky; top:0; background:#fff; padding:6px 0; border-bottom:1px solid #eee; z-index:1; } .tvpanel .cr-head b { overflow:hidden; text-overflow:ellipsis; white-space:nowrap; } .tvpanel .cr-x { margin-left:auto; border:none; background:none; font-size:16px; cursor:pointer; color:#555; }\n.tvpanel .cr-muted { color:#57606a; } .tvpanel .cr-note { color:#57606a; margin:6px 0; } .tvpanel .cr-sub { font-weight:600; margin:10px 0 4px; }\n.tvpanel .cr-key { display:flex; flex-wrap:wrap; gap:2px 12px; color:#57606a; font-size:11px; margin:4px 0; } .tvpanel .cr-key span { white-space:nowrap; } .tvpanel .cr-key i { display:inline-block; width:16px; height:3px; vertical-align:middle; margin-right:3px; }\n.tvpanel .cr-tbl { border-collapse:collapse; width:100%; font-variant-numeric:tabular-nums; } .tvpanel .cr-tbl th, .tvpanel .cr-tbl td { border-bottom:1px solid #eee; padding:2px 4px; text-align:left; white-space:nowrap; } .tvpanel .cr-tbl td.num { text-align:right; font-family:ui-monospace, monospace; font-size:11px; }\n.tvpanel .cr-tbl tr.cr-sub2 td { border-bottom:none; padding:0 4px; white-space:normal; } .tvpanel .cr-tbl tr.cr-clip td { color:#8c959f; font-style:italic; }\n.tvpanel .cr-chip { display:inline-block; font-size:10px; border:1px solid #bf8700; color:#9a6700; background:rgba(191,135,0,.12); border-radius:3px; padding:0 4px; margin-right:4px; }\n.tvpanel .cr-go { font-size:11px; border:1px solid #d0d7de; background:#fff; border-radius:3px; padding:0 5px; margin-left:3px; cursor:pointer; } .tvpanel .cr-go:disabled { color:#aaa; cursor:not-allowed; }\n.tvpanel .cr-bp { border:1px solid #eee; border-radius:4px; padding:4px 6px; margin-bottom:6px; } .tvpanel .cr-diffbox { margin:2px 0 4px; }\n.tvpanel .cr-ctl { display:flex; gap:10px; flex-wrap:wrap; margin:4px 0; color:#57606a; } .tvpanel .cr-ctl select { font-size:11px; max-width:190px; } .tvpanel .cr-ctgbox { border-top:1px solid #eee; margin-top:6px; }"
function injectStyle() { if (document.getElementById('tv-style')) return; const st = document.createElement('style'); st.id = 'tv-style'; st.textContent = CSS + GENE_LIST_CSS; document.head.appendChild(st) }

export function mountTrav(host: HTMLElement, opts: TravOpts, cb: TravCallbacks): TravHandle {
injectStyle(); host.classList.add('tvpanel'); host.innerHTML = BODY
const unfit = Array.from(host.querySelectorAll<HTMLElement>('.tv-bar')).map(b => fitBar(b))   // 11-11: 操作行を折り返さず、幅が足りなければ略称に
const $ = (id: string) => host.querySelector('#tv_' + id) as HTMLElement
const PARAMS = opts.params ?? new URLSearchParams(''); const SYNC = PARAMS.get('sync') === '1'
const glRef: { gl: ReturnType<typeof mountGeneList> | null; hl: [number, number] | null } = { gl: null, hl: null }   // 12-11: 遺伝子の一覧（geneList.ts。下の renderGpres の所で作る）
// 範囲に依る要求（行・列・遺伝子・リードなど）は、範囲を変えたら取り消す（11-11: サーバは順番待ちのうちに取り消された要求を計算せずに捨てる）
let navAC = new AbortController()
const NAV_FREE = /\/api\/trav\/(root|chroms|atoms|locate|ann)\b/
// 11-26（v2-bugs）: 要求ごとの時間の上限（本文を読み終えるまで）。サーバは要求ごとに 120 秒（後回しの要求は 60 秒）で計算を止めて 503 を返すが、
//   返事そのものが来ない（接続が詰まる・worker の作り直し）ときも画面が待ち続けないように、画面の側でも上限を持つ。?reqms= で変えられる
const REQ_MS = Math.max(1000, Number(PARAMS.get('reqms')) || 150_000)
/** fetch に時間の上限を足す。外の signal（範囲を変えたときの取り消し）も効く。時間切れは TimeoutError（name）で投げる */
async function fetchT(url: string, init: RequestInit = {}, ms = REQ_MS): Promise<Response> {
  const ac = new AbortController(); const outer = init.signal; let timedOut = false
  const onOuter = () => ac.abort(); if (outer) { if (outer.aborted) ac.abort(); else outer.addEventListener('abort', onOuter, { once: true }) }
  const tm = setTimeout(() => { timedOut = true; ac.abort() }, ms)
  const done = () => { clearTimeout(tm); outer?.removeEventListener('abort', onOuter) }
  const toErr = (e: unknown) => { if (timedOut) { const te = new Error(`応答が ${Math.round(ms / 1000)} 秒のうちに返らない`); te.name = 'TimeoutError'; return te } return e }
  let r: Response
  // 読むだけの要求は、接続の失敗（サーバが閉じた keep-alive の接続に載った、など。取り消し・時間切れでないもの）なら 1 回だけやり直す
  const idem = !init.method || init.method === 'GET'
  //   11-26: 2 回まで、間を空けて（煙試験で 1 回のやり直しも other side closed になった。接続の池に閉じられた接続が複数残っていると、次もそれに当たる）
  for (let k = 0; ; k++) {
    try { r = await fetch(url, { ...init, signal: ac.signal }); break } catch (e) {
      if (!(k < 2 && idem && !timedOut && !ac.signal.aborted && (e as any)?.name === 'TypeError')) { done(); throw toErr(e) }
      await new Promise(res => setTimeout(res, 300 * (k + 1))) } }
  // 本文を読み終えるまで上限を効かせる（json()・text() を包む）
  const wrap = <T,>(f: () => Promise<T>) => () => f().then(v => { done(); return v }, e => { done(); throw toErr(e) })
  return new Proxy(r, { get(t, k) { if (k === 'json' || k === 'text' || k === 'arrayBuffer') return wrap(() => (t as any)[k]()); const v = (t as any)[k]; return typeof v === 'function' ? v.bind(t) : v } })
}
// free＝範囲を変えても取り消さない（窓に依らない読み: 参照の株の通過など）。11-26: 以前は参照の株の通過（全ゲノム、ヒト v2 で数 MB）が範囲の移動で
//   本文の途中で取り消され、空の応答の .trav に .filter を掛けて unhandledRejection になった（煙試験の trav・不具合 E）。取り消されると参照の札も出ないままだった
async function getJson(url: string, o: { free?: boolean } = {}): Promise<{ ok: boolean; status: number; json: () => Promise<any> }> {
  if (!SYNC) {
    try { const r = await fetchT(url, o.free || NAV_FREE.test(url) ? {} : { signal: navAC.signal }); return { ok: r.ok, status: r.status, json: () => r.json().catch(e => { if ((e as any)?.name === 'AbortError') return {}; if ((e as any)?.name === 'TimeoutError') return { error: String((e as any).message), timeout: true }; throw e }) } }   // 11-16: 本文を読む途中の取り消しも受け止める
    catch (e) { if ((e as any)?.name === 'AbortError') return { ok: false, status: 0, json: async () => ({}) }; if ((e as any)?.name === 'TimeoutError') { const m = String((e as any).message); return { ok: false, status: 504, json: async () => ({ error: m, timeout: true }) } }; throw e }
  }
  const x = new XMLHttpRequest(); x.open('GET', url, false); x.send(null); const txt = x.responseText
  return { ok: x.status >= 200 && x.status < 300, status: x.status, json: async () => JSON.parse(txt) }
}
// リードの名前（11-12）: ブロックの段のリードは名前なしで届く。ホバーしたリードだけ引き、次のホバーから出す
async function readNameOf(r: { a: number; n: string }) { try { const j = await (await fetchT(`/api/trav/readname?db=${encodeURIComponent(db)}&a=${r.a}`)).json(); r.n = j.n || `#${r.a}` } catch { r.n = `#${r.a}` } }
const cv = $('cv') as HTMLCanvasElement; let g = cv.getContext('2d')!; const tip = $('tip'); const ov = $('ov') as HTMLCanvasElement; const og = ov.getContext('2d')!
// 塩基・ノードの段の見出し（11-11 に 70 → 50 px）
// 11-12: 段ごとに見出しの行を決める（setHdr）。ノード段: ノードの箱（7 px）→ 参照／変異の印（4 px）。塩基段: 箱 → 基準の配列（12 px）→ 印。
//   以前は両段とも 箱 12 px・基準 14 px・印 5 px で、ノード段の基準の行は各行の塗り（基準と同じなら灰）と重複していた
const BH_BOX = 6, BH_BOXH = 7, BH_REFH = 12, BH_MARKH = 4
let BH_REF = -1, BH_MARK = 14, BH_A = 19, BH_TOP = BH_A + 11
function setHdr(B: { mode?: string } | null) {
  const node = !B || B.mode === 'node'
  BH_REF = node ? -1 : BH_BOX + BH_BOXH + 1; BH_MARK = (node ? BH_BOX + BH_BOXH : BH_REF + BH_REFH) + 1; BH_A = BH_MARK + BH_MARKH + 1; BH_TOP = BH_A + 11
}
let TOP = 70; const TREEW = 70, BLK = 8; let ROW = 13   // 左に木（TREEW）、ラベル、右に本体。TOP は錨の列の帯を出すとき広げる
// 11-27: ラベル欄の幅（LAB＝木＋ラベル）は境目のつまみのドラッグで変える（80〜600 px、既定 150）。ブラウザに覚える（localStorage が無くても動く）
const LABW_MIN = 80, LABW_MAX = 600, LABW_DEF = 150
const clampLabW = (w: number) => Math.round(Math.max(LABW_MIN, Math.min(LABW_MAX, w)))
let LAB = TREEW + (() => { try { const v = Number(localStorage.getItem('amipa.trav.labw')); if (v > 0) return clampLabW(v) } catch { /* 保存できない環境 */ } return LABW_DEF })()
let labMaxR = 0   // いま描いたラベルの右端の最大（つまみのダブルクリックで欄の幅を合わせる）
let db = '', root: Root | null = null, view: [number, number] = [0, 1], hist: { v: [number, number]; r: string }[] = [], restoreRung: string | null = null   // hist＝範囲とその時の段（戻るで両方を戻す）
let rows: Trav[] = [], copies: Copy[] = [], reps: Rep[] = [], dups: Dup[] = [], perHap: Record<string, number> = {}, loading = 0
// 11-25（linear-fast）: 広い窓の要約（backend travSummary.ts）。細い通過は株 × 画素の列の塗りの濃さ a と印 f（SF）だけで届く。rows は詳細の行（3 画素以上・反復の連なり）だけ
type Summ = { ncopies: number; pxw: number; N: number; byHid: Map<number, { a: Uint8Array; f: Uint8Array; au: Uint8Array; fu: Uint8Array; ca: Uint8Array; ra: Uint8Array }>; ntrav: number; bx: number[] | null; bstate: Uint8Array | null }
let summ: Summ | null = null
const SF = { COV: 1, INV: 2, SPARSE: 4, DISP: 8, COMMON: 16, COPY: 32, REP: 64 }
const NO_SUMM = PARAMS.get('summ') === '0'   // 比較・撮影用: 要約を使わず全行を取る
const NO_LOD = PARAMS.get('lod') === '0'   // 11-26 比較用: 詳細度の段（.linlod）を使わず、その場の要約を取る
let hapOrder: number[] = [], baseOrder: number[] = [], atomStats: AtomStat[] = [], refTrav: Trav[] = []
let treeRoot: Clade | null = null   // 表示範囲の木（描画用）
let atomCum: number[] = []        // 原子 i の開始 bp（root.atoms の順）
let blocks: Block[] = []           // 今の表示範囲のブロック
let cols: Cols | null = null, colsNote = ''   // 錨の列（今の表示範囲）
// 錨の列を開けるか（11-22）: /api/trav/range が返す走査量の見積もり（サーバが /api/trav/cols を断る判定と同じ式）。colsFail＝取りに行って断られた・失敗した理由
let colsScan: { ntok: number; max: number; nrows: number } | null = null, colsFail = ''
let genes: Gene[] = [], genesAll: Gene[] = [], genesNote = ''      // 遺伝子レーン（今の表示範囲、通過ごと）
let gdens: { x0: number; x1: number; nbin: number; n: number[]; v: number[]; hasVar: boolean; hap?: string | null; stale?: string[]; src?: string } | null = null   // 全景の遺伝子の密度（3）
// ブロック・錨の列の段のリード（10-29）: /api/trav/reads。dep＝サンプルごとの列の深さ、reads＝整列ごとの掛かる列の片 [c0, c1, c0, c1, …]（多すぎると null）
type TReads = { depAll?: Uint16Array; key: string; x0: number; x1: number; ncol: number; samples: string[]; dep: Uint16Array[]; zf?: Uint8Array[]; src?: string; level?: number; reads: { a: number; s: number; n: string; p: number[] }[] | null; overflow: boolean }
let treads: TReads | null = null, treadsKey = ''
let readSel: string[] = []   // 出すリードのサンプル（空＝全部。10-30）
const READ_COMBINE = 8   // 全部のとき、サンプルがこれを超えたら合計 1 行にまとめる
// 出すリードのサンプル（11-17）: 株を絞っている（属性表の「表にある株だけ」・「選択した株だけ」）ときは、見えている株のサンプル（属性表なら表の行のサンプルも）に限る。
//   Samples で選んでいればその中で。限った結果が空なら「どれも出さない」（存在しないサンプル名を渡す）
const READ_NONE = '\u0000none'
function readAllow(): Set<string> | null { if (!root || !(onlyAttr() || onlySel())) return null; const s = new Set<string>(); for (const h of orderBase()) s.add(root.haps[h].hap.split('#')[0]); if (onlyAttr() && attrs) for (const k of attrs.rows.keys()) s.add(k.split('#')[0]); return s }   // 絞り込み中は、表示中の株（と属性表）に無いサンプルのリードは出さない（11-20 ユーザ判断: 妥当）
function effReadSel(): string[] { const al = readAllow(); if (!al) return readSel; const all: string[] = ((root as any)?.readSamples || []) as string[]; const out = (readSel.length ? readSel : all).filter(x => al.has(x)); return out.length ? out : [READ_NONE] }
let lastReadSig: string | null = null
function readFilterCheck() { if (!root) return; const sig = effReadSel().join(','); if (sig === lastReadSig) return; lastReadSig = sig; applyReadSel() }   // 株の絞り込みが変わってリードのサンプルが変わったら取り直す
const readSelQ = () => { const e = effReadSel(); return e.length ? `&samples=${encodeURIComponent(e.join(','))}` : '' }
type TRBlock = { s: number; y: number; h: number; depH: number; laneY: number; lanes: number[][]; detail: boolean; nlane: number }
let treadsLay: { y0: number; y1: number; blocks: TRBlock[]; max: number } | null = null
let lof = new Map<number, { st: string; aa: number; ref: number | null; src: number | null }>()   // 機能喪失の目安（5）: gid → 状態
// 11-17: 状態 ok・fs・trunc・nostart・nocds・partial（判定しない）・refdiff（参照と違うが 9 割以上の株が同じ＝参照が外れ値）。機能喪失の目安＝fs・trunc・nostart だけ
const isLof = (st: string | undefined) => st === 'fs' || st === 'trunc' || st === 'nostart'
const LOF_TEXT: Record<string, string> = { trunc: '終止獲得（参照の 9 割未満で止まる）', fs: 'フレームシフト（CDS の長さが参照と 3 の倍数でない差）', nostart: '開始コドンが無い' }
// 11-20: 配列の違いの効果（genevar_build.py）。A＝参照の転写産物を写した CDS と参照の CDS の整列から、B＝株自身の注釈の翻訳の妥当性
const VEV_NAME = ['同義', 'ミスセンス', '終止獲得', '終止喪失', '開始喪失', '読み枠を保つ挿入', '読み枠を保つ欠失', 'フレームシフト']
const VEV_COLOR = ['#8a8a8a', '#e67e22', '#c0392b', '#8e44ad', '#c0392b', '#2471a3', '#2471a3', '#c0392b']
const VB_TEXT: Record<string, string> = { ok: '読み枠は保たれる', exondiff: '読み枠は保たれるが、CDS の境界が参照の写しと違う（注釈がエキソンの境界を動かした）', trunc: '途中に終止（参照の 9 割より前）', nostart: '開始コドンが無い', nostop: '終止コドンが無い', nomult3: 'CDS の長さが 3 の倍数でない', partial: '判定しない（擬似・部分的な注釈）' }
/** 行の遺伝子の枠: 'solid'＝機能喪失の目安（赤の実線）、'dotted'＝配列では機能喪失だが株自身の注釈は読み枠を保つ（赤の点線）、'refdiff'＝参照の側が外れ値（橙の点線）。
 *  11-21: A は行ごとに自分の CDS（写しの行＝参照を写した CDS、注釈の行＝注釈自身の CDS）、B は注釈の妥当性（写しの行には対の注釈の B）。
 *  注釈の行の点線＝注釈の CDS は参照と比べて機能喪失型の違い（読み枠のずれ・開始の喪失など）を持つが、注釈自身の翻訳は読み枠を保つ */
function lofKind(gn: Gene): LofK | null {
  const v = gn.vfx
  if (v && v.a === 'nosrc') return null
  if (v && v.a === 'partial' && v.cut) { if (v.cut === 'del') return 'cutdel'; if (v.cut === 'gap' || v.cut === 'end') return 'cutasm' }   // 12-21: 一部が切れた写し   // 11-21: 別の転写産物どうしの比べ（写した元が参照に無い）は判定しない。枠なし（従来の lof_st にも戻らない）
  if (v && (v.a === 'lof' || v.a === 'refdiff' || v.a === 'ok')) {
    if (v.a === 'refdiff') return 'refdiff'
    if (v.a === 'ok') return null
    return v.b === 'ok' || v.b === 'exondiff' ? 'dotted' : 'solid' }
  const lf = lof.get(gn.gid); if (lf && isLof(lf.st)) return 'solid'; if (lf && lf.st === 'refdiff') return 'refdiff'; return null }
type LofK = 'solid' | 'dotted' | 'cutdel' | 'cutasm' | 'refdiff'
const isBad = (gn: Gene) => { const k = lofKind(gn); return k === 'solid' || k === 'dotted' || k === 'cutdel' }   // 12-21: 一部が欠けた写し（コンティグは続く）も機能喪失に数える
const CUT_TEXT: Record<string, string> = { end: 'コンティグの端で切れている（遺伝子の一部がこのコンティグに無い）', gap: 'アセンブリのギャップ（N の並び）で切れている', del: 'コンティグは続くのに CDS の一部が無い（部分的な欠失の見込み）', unanch: 'CDS の端が決まらない（注釈が部分の印を持つ・配列が参照と大きく違う。長さは足りるので欠けとはみなさない）' }
/** 12-21: 切れた理由の行と、表示中の株のうち同じ遺伝子が切れている株の数 */
function cutLines(gn: Gene): string[] { const c = gn.vfx?.cut; if (!c || gn.vfx?.a !== 'partial') return []
  const src = gn.proj ?? gn.orth ?? gn.gid; const n: Record<string, Set<number>> = { end: new Set(), gap: new Set(), del: new Set(), unanch: new Set() }; const all = new Set<number>()
  for (const g2 of genesAll) { if ((g2.proj ?? g2.orth ?? g2.gid) !== src) continue; all.add(g2.hid); const k = g2.vfx?.a === 'partial' ? g2.vfx.cut : null; if (k && n[k]) n[k].add(g2.hid) }
  const out = [`  ${c === 'unanch' ? '' : '✂ '}${CUT_TEXT[c] ?? c}`]
  const parts = (['gap', 'end', 'del', 'unanch'] as const).filter(k => n[k].size).map(k => `${k === 'gap' ? 'ギャップ' : k === 'end' ? 'コンティグの端' : k === 'del' ? '一部の欠け' : '端が決まらない'} ${n[k].size}`)
  if (all.size) out.push(`    表示中でこの遺伝子を持つ ${all.size} 株のうち: ${parts.join('・')}${c === 'gap' || c === 'end' ? (n[c].size <= Math.max(2, 0.05 * all.size) ? '。少数の株だけなので、構造変異のためにアセンブリが切れた可能性もある（リードの段・コピー数の帯・他の株の同じ場所を見る）' : '。多くの株で切れる（組み立てにくい領域）') : ''}`)
  return out }
/** 事象 1 つを p. の表記に（参照のアミノ酸位置） */
function vevText(e: VEvt): string { const [ty, , pos, r, a] = e; const c = (n: number) => n > 0 ? String.fromCharCode(n) : '?'
  switch (ty) { case 0: return `p.${c(r)}${pos}=`; case 1: return `p.${c(r)}${pos}${c(a)}`; case 2: return `p.${c(r)}${pos}*`; case 3: return `p.*${pos}${c(a)}ext`; case 4: return `p.M1?（${c(a)}）`
    case 5: return `p.${pos}ins${a % 3 === 0 ? `${a / 3}aa` : `${a}nt`}`; case 6: return `p.${pos}del${r % 3 === 0 ? `${r / 3}aa` : `${r}nt`}`; case 7: return `p.${pos}fs${a > 0 ? `*${a}` : ''}（${r > 0 ? '+' : ''}${r} nt）`; default: return '' } }
// 12-15（lof-cause-fix）: 開始喪失の原因の位置の印（genevar の ev_fl のビット 2・4・8）。原因のノードが遺伝子の外（上流の欠失の継ぎ目・パスの端）にあることを添える
function vevWhere(e: VEvt): string { const f = e[5] | 0; return f & 2 ? '（上流の欠失の継ぎ目: 参照の開始コドンを含む区間がこの株に無い）' : f & 4 ? '（上流がこのパスに無い＝判定しない）' : f & 8 ? '（株は参照の開始コドンのノードを通る）' : '' }
function vfxLines(gn: Gene): string[] { const v = gn.vfx; if (!v) return []; const out: string[] = []
  if (v.cnt && v.a && v.a !== 'partial') { const parts = v.cnt.map((n, i) => n ? `${VEV_NAME[i]} ${n}` : '').filter(Boolean)
    out.push(`  参照の転写産物と比べた配列の違い${gn.proj == null ? '（この注釈の CDS で）' : '（参照を写した CDS で）'}: ${parts.length ? parts.join('・') : '違いなし'}${v.ref ? `（参照 ${v.ref} aa）` : ''}`)
    const ev = (v.ev || []).filter(e => e[0] !== 0); const lofFirst = ev.filter(e => e[0] === 2 || e[0] === 4 || e[0] === 7); const show = [...lofFirst, ...ev.filter(e => !lofFirst.includes(e))].slice(0, 6)
    if (show.length) out.push('    ' + show.map(e => vevText(e) + (e[5] & 1 ? '（9 割以上の株が同じ）' : '') + vevWhere(e)).join('  ') + (ev.length > show.length ? `  ほか ${ev.length - show.length}` : '')) }
  if (v.a === 'lof') out.push(`  ★配列では機能喪失: ${v.aty === 'fs' ? 'フレームシフト' : v.aty === 'start_lost' ? '開始喪失' : '終止獲得'}（参照の ${v.aaa} 番目）${v.b === 'ok' || v.b === 'exondiff' ? (gn.proj == null ? '。ただし注釈の CDS は読み枠を保つ（別の indel・エキソンの境界で戻している。点線の枠）' : '。ただし株自身の注釈は読み枠を保つ（点線の枠）') : ''}`)
  else if (v.a === 'refdiff') out.push(`  ☆機能喪失の事象を 9 割以上の株が持つ（参照の側が外れ値の見込み）`)
  else if (v.a === 'partial' && v.cut) out.push(...cutLines(gn))
  else if (v.a === 'partial') out.push('  （配列の違いは判定しない: 写しが部分的・CDS の端が決まらない・参照が擬似／部分）')
  else if (v.a === 'unaligned') out.push('  （配列の違いは判定しない: 参照と長さが大きく違いアラインメントしない）')
  else if (v.a === 'nosrc') out.push('  （機能喪失は判定しない: この注釈の転写産物の写した元が参照の注釈に無く、参照の選んだ別の転写産物と比べた違い。印は行に出さない）')
  if (v.b) out.push(`  株自身の注釈: ${VB_TEXT[v.b] ?? v.b}${v.baa ? `（${v.baa} aa${v.ref ? `／参照 ${v.ref} aa` : ''}）` : ''}${gn.proj != null ? '（同じ株の注釈の遺伝子）' : ''}`)
  if (v.cat) out.push(`  注釈の属性（参考）: ${v.cat.replace(/;/g, ' ')}`)
  return out }
let ogroups: OGroup[] = []; let srcPres: { name: string; type: string; x0: number; x1: number; pres: Pres }[] | null = null   // 参照を写した注釈のとき: 元の遺伝子ごとの有無                  // 見出しの遺伝子トラック
const OGH = 11                              // 見出しの遺伝子トラックの高さ（11-17: 16 → 11。太すぎた）
let treeCut: number | null = null          // 系統樹のまとめ: 併合の高さがこれ（根の高さに対する割合）以下の枝を代表 1 株に（null＝まとめない）
let groupOf = new Map<number, number[]>()  // 代表 hid → まとめた枝の hid 一覧
let cutExpand: Map<number, number[]> | null = null   // 12-15: 代表だけで作った木の葉 → 開いたときのまとまりの株
let located: number[] = []                 // グラフから来た座標（縦線の印）
// 11-28（ui-fix）: 縦線の印は 5 秒で消す（以前は次の検索まで残った）
let locatedTimer: ReturnType<typeof setTimeout> | null = null
function setLocated(xs: number[]) { located = xs; if (locatedTimer) clearTimeout(locatedTimer); locatedTimer = xs.length ? setTimeout(() => { locatedTimer = null; if (located.length) { located = []; try { draw() } catch { /* パネルを閉じた後 */ } } }, 5000) : null }
let goAuto = false
let lastOvwView: [number, number] | null = null   // 全体図を広げる「大きな移動」の判定用
let walkRadius = 1000   // 種の前後の bp（11-17: 10 kb だとノードが細かい ecoli では整列を見るには広すぎた）
let walkMode = false, walkNode: string | null = null, walkPending: string | null = null   // walkPending: 読み込みの前に届いたノード
let stageWant: 'node' | 'base' | null = null, stageNote = ''   // go で開く段（地点の一覧の Open）
let baseAuto = false                       // ?base=1 で一度だけ塩基へを押す
// 11-25: 選んだ株は selection.ts のストア（App と共有）。以前の hapMarks（App から setHapMarks で渡していた）と固定（pinnedHaps）をここに一本化した
const hexOf = (c: number) => '#' + c.toString(16).padStart(6, '0')
// 「選択した株だけ」（10-30）: 並びの出発点を選んだ株に絞る（木も選んだ株だけで作り直す）。選択が無い・どの株にも当たらないときは全部
const onlySel = () => !!(document.getElementById('tv_onlysel') as HTMLInputElement | null)?.checked && selStore.get().strains.size > 0
// 「表にある株だけ」（11-16）: 属性表で Linear の表示だけを絞る（選択と違い主画面・リボンには効かない）。参照の株（refHid）は残す。選択だけと併用可
const onlyAttr = () => !!attrs && !!(document.getElementById('tv_onlyattr') as HTMLInputElement | null)?.checked
const inAttrs = (hid: number) => attrOf(hid, 0) != null || hid === (root as any)?.refHid
function orderBase(): number[] { if (!root) return []; let r = baseOrder.slice()
  if (onlyAttr()) { const t = r.filter(inAttrs); if (t.length) r = t }
  if (onlySel()) { const t = r.filter(h => markOf(root!.haps[h].hap)); if (t.length) r = t }
  if (pulled.size && r.length < baseOrder.length) { const s = new Set(r); r = baseOrder.filter(h => s.has(h) || pulled.has(h)) }   // 12-17: 検索から加えた株は絞り込みの外でも出す
  return r }
// 12-17（tree-fold）: 枝ごとの開閉。規則・切り方は travFold.ts。株の番号で持つので、木が作り直されても意味が残る
let foldRules: FoldRule[] = [], rowTarget: number | null = null
const pulled = new Set<number>()                    // 検索から抜き出した株（畳みも絞り込みも無視して行に出す）
type TreeBase = { root: Clade; h: number; hd: (a: number, b: number) => number; x0: number; x1: number }
let treeBase: TreeBase | null = null, keptTree: TreeBase | null = null
let cladeOf = new Map<number, Clade>()              // 畳んだ行の代表 → 枝
const keepTreeOn = () => chkOn('tv_keeptree')
const isTree = () => ($('order') as HTMLSelectElement).value === 'tree'
function reorder() { hapOrder = orderNow(); readFilterCheck(); glRef.gl?.onShown() }   // 12-11: 遺伝子の一覧の株の数は Linear に出している株で数える
// 並べ方の二段（11-13）: 「群（Group by）」× 群の中の並び（Order）。群の鍵: 選択した株／固定した株を先頭、属性表の列、遺伝子（オルソログ群）の状態
let attrs: { file: string; cols: string[]; rows: Map<string, string[]> } | null = null
let listGroups: Record<string, string[]> | null = null   // 地点の一覧の今の地点の群（VCF の保有株など）。Group by の「List」
let grpKeyOf = new Map<number, string>()          // hid → 群の名前（群に分けていないときは空）
let grpHdrs: { y: number; label: string }[] = []  // 群の見出し（論理座標）
const GH = 14                                       // 群の見出しの高さ
let hapQuery = ''                                   // 株の名前の検索（入力のまま）
let hapHits = new Set<number>()                     // 検索に当たった株（hapSearch が決める）
const grpSpec = () => (document.getElementById('tv_grpby') as HTMLSelectElement | null)?.value || ''
const hapMatch = (hid: number) => hapHits.has(hid)
function attrOf(hid: number, col: number): string | null { if (!attrs || !root) return null; const hap = root.haps[hid].hap; let r = attrs.rows.get(hap); if (!r) { const k = matchHapToKey(hap, attrs.rows.keys()); if (k) r = attrs.rows.get(k) } const v = r ? (r[col] ?? '').trim() : ''; return v === '' ? null : v }
function geneState(og: number, hid: number): string {   // その株のこの群の遺伝子: 欠ける／機能喪失の目安あり／保たれる（コピー数を添える）
  const cp = genesAll.filter(g => g.og === og && g.hid === hid); if (!cp.length) return '欠ける'
  const bad = cp.some(g => isBad(g))
  return (bad ? '機能喪失の目安あり' : '保たれる') + (cp.length > 1 ? `（${cp.length} コピー）` : '') }
/** ids（並びを保つ）を群に分ける。群の並び: 先頭／その他、属性は値の順（全部数なら数の順）で値なしは最後、遺伝子は 保たれる → 目安あり → 欠ける */
function groupIds(ids: number[]): { label: string; ids: number[] }[] {
  const sp = grpSpec(); grpKeyOf = new Map(); if (!sp || !root) return [{ label: '', ids }]
  let key: (h: number) => string; let rank: (k: string) => number | string
  if (sp === 'sel') { const yes = '選択した株'; key = h => markOf(root!.haps[h].hap) ? yes : 'その他'; rank = k => k === yes ? 0 : 1 }
  else if (sp === 'emph') { const yes = emph ? emph.label : '強調した株'; key = h => emph && emph.hids.has(h) ? yes : 'その他'; rank = k => k === yes ? 0 : 1 }
  else if (sp.startsWith('attr:') && attrs) { const c = Number(sp.slice(5)); const nm = attrs.cols[c]; key = h => `${nm} = ${attrOf(h, c) ?? '（値なし）'}`
    const vals = [...new Set(ids.map(h => attrOf(h, c)).filter((v): v is string => v != null))]; const num = vals.length > 0 && vals.every(v => isFinite(Number(v)))
    rank = k => { const v = k.slice(nm.length + 3); return v === '（値なし）' ? (num ? Infinity : '\uffff') : num ? Number(v) : v } }
  else if (sp === 'lg' && listGroups) { const ent = Object.entries(listGroups).map(([k, v]) => [k, new Set(v)] as const)
    key = h => { const hp = root!.haps[h].hap; for (const [k, st] of ent) if (st.has(hp) || matchHapToKey(hp, st) != null) return k; return 'その他' }; rank = k => { const i = ent.findIndex(e => e[0] === k); return i < 0 ? 1e9 : i } }
  else if (sp.startsWith('og:')) { const og = Number(sp.slice(3)); const o = ogroups.find(q => q.og === og); const nm = o?.name || `群 ${og}`; key = h => `${nm}: ${geneState(og, h)}`
    rank = k => k.includes('保たれる') ? 0 + (k.includes('コピー') ? 0.5 : 0) : k.includes('目安') ? 1 : 2 }
  else return [{ label: '', ids }]
  const by = new Map<string, number[]>(); for (const h of ids) { const k = key(h); grpKeyOf.set(h, k); if (!by.has(k)) by.set(k, []); by.get(k)!.push(h) }
  return [...by.entries()].sort((a, b) => { const x = rank(a[0]), y = rank(b[0]); return typeof x === 'number' && typeof y === 'number' ? x - y : String(x).localeCompare(String(y), undefined, { numeric: true }) }).map(([label, v]) => ({ label: `${label}（${v.length}）`, ids: v }))
}
function nameOrder(): number[] { treeRoot = null; return groupIds(orderBase()).flatMap(gq => gq.ids) }
/** 12-21: Order＝Locus length。群の中を座位の長さ（表示範囲の両端の間のコンティグの長さ）の順に。測れない株は後ろ（名前の順） */
function lenOrder(): number[] { treeRoot = null; const L = lenInfo(); if (!L) { ensureSpan(); return nameOrder() }
  return groupIds(orderBase()).flatMap(gq => gq.ids.slice().sort((a, b) => { const u = L.by.get(a)?.len, v = L.by.get(b)?.len; return (u == null ? 1 : 0) - (v == null ? 1 : 0) || (u ?? 0) - (v ?? 0) })) }
function orderNow(): number[] { const v = ($('order') as HTMLSelectElement).value; return v === 'tree' ? treeOrder() : v === 'len' ? lenOrder() : nameOrder() }
/** 群の見出しを置く行（群の境目）。k 番目の行の株が前の行と別の群なら見出し */
function grpLabelAt(hidPrev: number, hid: number): string | null { if (!grpKeyOf.size || hid < 0) return null; const a = grpKeyOf.get(hid); if (a == null) return null; if (hidPrev >= 0 && grpKeyOf.get(hidPrev) === a) return null; const n = [...grpKeyOf.values()].filter(v => v === a).length; return `${a}（${n}）` }
// 11-25 改: 行を選んだ株だけに絞っているときは、バーの Haplotypes に出す（絞っていることが見えないと「行が消えた」に見える）
function onlySelBadge() { const b = document.querySelector('[data-pop=tv_popsel]') as HTMLButtonElement | null; if (!b) return; const on = chkOn('tv_onlysel'); b.classList.toggle('is-on', on)
  const t = on ? 'Haplotypes: 選んだ株だけ ▾' : 'Haplotypes ▾'; if (b.textContent !== t) b.textContent = t; b.title = on ? 'Linear の行を選んだ株だけに絞っている（このメニューの「選んだ株だけ」で戻す）' : '株の選択・並べ替え・まとめ' }
function updateSelInfo() { onlySelBadge(); const n = root ? root.haps.filter(h => markOf(h.hap)).length : 0; const el = document.getElementById('tv_selinfo'); if (el) el.textContent = n ? `${n} selected` : 'None selected'; const b = document.getElementById('tv_selclear') as HTMLButtonElement | null; if (b) b.disabled = !selStore.get().strains.size }
let rangeMode: 'none' | 'set' | 'locate' = 'none'   // グラフ連動の方式: set＝非表示（範囲のノード集合）、locate＝塗り分け（見えているノードを座標に引く）
let userMoved = false                      // ユーザが範囲を動かした（寄せるのはこのときだけ。開いた直後や設定変更では寄せない）
let explicitFit = false                    // 場所を選んだ移動（全体図の帯・遺伝子の検索）。「グラフを寄せる」が切れていても寄せる（11-05）
let graphView: number[] | null = null     // 11-27: グラフから決めた範囲（From graph・山・▼）。Follow でグラフを寄せ直さない（合意座標で幅の無い所では範囲の錨がグラフの画面の外にあり、グラフが跳んだ）
let graphMovedTimer: ReturnType<typeof setTimeout> | null = null
let lastHoverNodes = ''                    // 塩基の段でグラフに送ったホバーのノード（同じなら送らない）
// 主画面のパス群の鍵（サンプル／ハプロタイプ／コンティグの粒度）とハプロタイプ名の照合は Blocks と同じ規則（接頭辞）
// 11-25: いま調べている株の区間のパス（片のクリック・Linear のドラッグ）→ その片の上下に黒い線。以前はコンティグのリボンの色（Paths の Contig 単位は無くした）
const ctgMarkOf = (pn: string | undefined): string | undefined => { const f = selStore.get().focus; return pn && f && f.kind === 'interval' && f.path === pn ? '#111' : undefined }
const markOf = (hap: string): string | undefined => { const c = selStore.colorOf(hap); return c == null ? undefined : hexOf(c) }
const FOLD_W = 28                          // 変異の無い群を畳んだときの幅
// ---- 塩基の段（Blocks の塩基の段と同じ見え方。README 改訂 117 のズーム軸）----
type BGroup = { g: number; from: number; to: number; nodes: string[]; rb?: number | null; hasEll: boolean; n: number; bp: number; variant: boolean; foldable: boolean; x0: number; x1: number }
type BItem = { kind: 'col'; ci: number; g: number } | { kind: 'blk'; ci0: number; ci1: number; n: number; g: number; w: number }
type BaseAnn = { refPos: Int32Array; rep: Int32Array; reps: { s: number; e: number; strand: string; name: string; cls: string; fam: string; div: number }[]; samples: string[]; varAt: Map<string, Map<number, { pos: number; ref: string; alt: string; gt: string; first: boolean }>>; inBench: Map<string, Uint8Array>; contig: string }
type BaseState = { layKey?: string; layGroups?: BGroup[]; layTxt?: string; layZdis?: boolean; mode?: 'node' | 'base'; nw?: number | null; req?: { ranges: number[][]; label: string; keep?: Set<number> | null; grp0?: Map<number, number[]> | null }; ann?: BaseAnn; M: BubbleMsaResp; cols: MsaCol[]; rows: MsaRow[]; groups: BGroup[]; label: string; z: number | null; sx: number; rowsOf: Map<number, number[]>; hidOfRow: Map<number, number>; rowTree: { key: string; root: Clade; order: number[] } | null; lines: { pin?: boolean; hid: number; mi: number; pack?: number[]; cov?: string; sm?: string }[]; readMode?: string; covCache?: Map<string, { bias: number[]; dep: Uint16Array; mis: Uint16Array; del: Uint16Array; top: string[]; n: number }>
  tally?: TallyKey[]; norm: string[]; brk: { ci: number; n: number }[][]; inv: Set<number>[]; refRow: number | null; major?: string[]; blk: Map<number, { per: number[]; n: number; counts: number[] }>; items: BItem[]; xs: Float64Array; colItem: Int32Array; cw: number; zEff: number; fullW: number; vOnly: boolean; autoVar: boolean; hoverCi: number | null; sortCi: number[]
  byNode: Map<string, number[]>; genes: BGene[]; genesByHid: Map<number, BGene[]>; eff?: EffResult | null; lofr?: Map<number, LofRow>; lofNav?: Map<number, number>; flash?: { mi: number; cols: number[] } | null }   // 塩基の段の遺伝子（列に写したもの）、変異の効果。lofr＝行（mi）ごとの機能喪失の目安と事象の列、lofNav＝印のクリックで次に寄せる事象、flash＝寄せた列の一時的な強調
// 11-28: 塩基の段の行ごとの機能喪失の目安（Blocks の lofKind と同じ判定）と、事象の原因のノードの列（その行が通る列だけ）
type LofEv = { e: VEvt; gene: string; node: string | null; cols: number[] }
type LofRow = { kind: LofK; genes: BGene[]; evs: LofEv[] }
type BGene = { g: Gene; c0: number; c1: number; k: Uint8Array; mi: number }   // k＝列 c0..c1 だけの 1 バイト（下位 2 ビット＝種類 1 CDS, 2 エキソン, 3 その他の遺伝子内、4＝この遺伝子が持つ列）、mi＝その株の行。
//   12-15（mem）: 以前は列数ぶんの Uint8Array 2 本（cols・kindOf）を遺伝子 × 行ごとに持ち、v2 の 52.7 kb で 4,640 本・235 MB を確保していた
const gCol = (bg: BGene, ci: number) => ci >= bg.c0 && ci <= bg.c1 && (bg.k[ci - bg.c0] & 4) !== 0
const gKind = (bg: BGene, ci: number) => ci >= bg.c0 && ci <= bg.c1 ? bg.k[ci - bg.c0] & 3 : 0   // cols = この遺伝子が持つ列、kindOf = 列ごとの種類（1 CDS, 2 エキソン, 3 その他の遺伝子内）、mi = その株の行
// ---- 変異の効果（Blocks の computeEffectsCore の移植。座位ごとのモデル＝最も多くの株が同じ区間に持つ CDS の注釈の読み枠で全行のコドンを読み、基準（多数派か参照）のコドンと比べる）----
const AA64 = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'; const NT_IDX: Record<string, number> = { T: 0, C: 1, A: 2, G: 3, U: 0 }
const START_CODONS = new Set(['ATG', 'GTG', 'TTG']); const COMP: Record<string, string> = { A: 'T', C: 'G', G: 'C', T: 'A', N: 'N' }
const COMP_B: Record<string, string> = { A: 'T', C: 'G', G: 'C', T: 'A', N: 'N', a: 't', c: 'g', g: 'c', t: 'a', n: 'n' }
const translate = (c: string) => { if (!c || c.length < 3) return '?'; const a = NT_IDX[c[0]], b = NT_IDX[c[1]], d = NT_IDX[c[2]]; if (a == null || b == null || d == null) return 'X'; return AA64[a * 16 + b * 4 + d] }
const AA3: Record<string, string> = { A: 'Ala', R: 'Arg', N: 'Asn', D: 'Asp', C: 'Cys', Q: 'Gln', E: 'Glu', G: 'Gly', H: 'His', I: 'Ile', L: 'Leu', K: 'Lys', M: 'Met', F: 'Phe', P: 'Pro', S: 'Ser', T: 'Thr', W: 'Trp', Y: 'Tyr', V: 'Val', '*': 'Ter', X: 'Xaa', '?': '?' }
const EFF: Record<number, string> = { 1: '同義', 2: '非同義', 3: '終止獲得', 4: '終止喪失', 5: '開始喪失', 6: 'フレームシフト', 7: 'インフレーム indel', 8: '読み枠がずれた区間', 9: '逆位（向きが逆の区間）' }
const EFF_COL: Record<number, string> = { 1: '#8aa0b4', 2: '#e08a1e', 3: '#c9302c', 4: '#c9302c', 5: '#c9302c', 6: '#c9302c', 7: '#d4b000', 8: 'rgba(201,48,44,.5)', 9: 'rgba(124,58,237,.45)' }
const EFF_RANK: Record<number, number> = { 0: 0, 9: 1, 8: 1, 1: 2, 7: 3, 2: 4, 6: 5, 5: 5, 4: 5, 3: 5 }
type EffInfo = { k: number; cr: string; cc: string; ar: string; ac: string; e: number; gene: string; eff: string; trunc?: boolean }
type EffSummary = { syn: number; mis: number; nonsense: number; stopLost: number; startLost: number; fs: number; inframe: number; aaLen: number | null; modelAa: number; absent: boolean; gene: string; outOfFrame: number; fsNet?: number; trunc?: boolean; lof?: boolean }
type EffLocus = { cA: number; cB: number; members: any[]; rows: Map<number, EffSummary>; model?: any; modelN?: number; name?: string; eff?: string; ncodon?: number; mcols?: number[]; modelStops?: number }
type EffResult = { code: Map<number, Uint8Array>; info: Map<number, Map<number, EffInfo>>; loci: EffLocus[]; byGene: Map<number, EffLocus>; ms: number; error?: string }
function effMaxIn(EC: Uint8Array, a: number, b: number) { let best = 0; for (let c = a; c <= b; c++) { const v = EC[c]; if (v && EFF_RANK[v] > EFF_RANK[best]) best = v } return best }   // sortCi = 並べ替えに使うサイト（列）。クリックで追加、再クリックで外す
let base: BaseState | null = null
const BASE_COLORS: Record<string, [string, string]> = { A: ['#ffffff', '#2e8b57'], C: ['#ffffff', '#2f6fb3'], G: ['#1b1b1b', '#e0a800'], T: ['#ffffff', '#c9302c'], N: ['#ffffff', '#6b7480'] }   // [文字, 塗り]
const SITES_COLORS = ['#c9ced8', '#2f6fb3', '#e08a1e', '#3a9d5d', '#8a5cd6', '#c9302c', '#17a2b8', '#a0522d']
const Z_LADDER = [0.02, 0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1, 1.5, 2, 3, 4, 5, 7, 10, 14]; const BASE_CELL_Z = 3, BASE_LETTER_Z = 7
// 行の固定（11-13）: 見出しの帯（合意列・反復など）と株の行を、行ラベルの右クリックで固定する。固定した帯は縦スクロールで上端に貼り付き、
//   固定した株は見出しのすぐ下に写しの行を置く（本来の位置にも残す）。固定域は本体の canvas の画を写すだけ（描き直さない）
type PinStrip = { id: string; y: number; h: number }
let hdrStrips: PinStrip[] = []; let pinSec: { y: number; h: number } | null = null; let rowHids: number[] = []; let nPinRows = 0
let pinMap: { y: number; h: number; at: number }[] = []
const PIN_SEP = 5
// 行の写し（固定）: 右クリックで固定した株（pinnedHaps）＋参照の株を上に写す（tv_pinref、既定で入れる。参照＝種の株と GRCh38・CHM13）＋選んだ株を上に写す（tv_pinsel、11-28 から既定で切る）。
//   右クリックで外した株（unpinnedHaps）はどれにも優先して写さない。どれもブラウザに覚える
let refHidCur = -1
// 11-25 改: 一時的な強調（Inspector の「Linear で表示」）。選んだ株もリボンも変えず、行を絞りもしない。行の枠と行ラベルの地の色だけ。
//   いま調べているもの が変わると外れる（Esc・×・別のノード）
let emph: { hids: Set<number>; label: string; focusKey: string | null } | null = null
// 11-25（段階 2）: Linear で作った株の区間に付ける外部で調べるの材料（挿入の札の説明・VEP の VCF の作り方）。鍵は パス:start-end
const ivExt = new Map<string, IvExt | Promise<IvExt | null>>()
const ivKey = (path: string, start: number, end: number) => `${path}:${start}-${end}`
const isRefHap = (hap: string, hid?: number) => (hid != null && hid === refHidCur && refHidCur >= 0) || /^(GRCh38|CHM13)([#.]|$)/.test(hap)
const chkOn = (id: string) => !!(document.getElementById(id) as HTMLInputElement | null)?.checked
// 11-28（ui-fix）: 右クリックの固定を戻す。左クリック＝選んだ株（リボン）、右クリック＝固定の切り替え。右クリックで外した株（参照の株を含む）は unpinnedHaps に入れて写さない
const pinnedHaps = new Set<string>(), unpinnedHaps = new Set<string>()
try { const o = JSON.parse(localStorage.getItem('amipa.trav.pins2') || '{}'); for (const h of o.on || []) pinnedHaps.add(h); for (const h of o.off || []) unpinnedHaps.add(h) } catch { /* */ }
const savePins = () => { try { localStorage.setItem('amipa.trav.pins2', JSON.stringify({ on: [...pinnedHaps], off: [...unpinnedHaps] })) } catch { /* */ } }
const isPinned = (hap: string, hid?: number) => !unpinnedHaps.has(hap) && (pinnedHaps.has(hap) || (chkOn('tv_pinref') && isRefHap(hap, hid)) || (chkOn('tv_pinsel') && selStore.has(hap)))
function setPinned(hap: string, on: boolean) { if (on) { unpinnedHaps.delete(hap); pinnedHaps.add(hap) } else { pinnedHaps.delete(hap); unpinnedHaps.add(hap) } }
function loadPins(refHid: number | undefined) { refHidCur = refHid != null ? refHid : -1 }
// 強調するリード（11-17、上部バーの Find → Read）: 塩基の段でそのリードを必ず取り寄せ（include）、リードの先頭に置いて枠で囲む。Esc・何も無い所のクリックで解除
let focusRead: { aln: number; name: string } | null = null
onSegNames(() => { if (root) draw() })   // 11-17: 元のセグメント名が届いたらツールチップ・見出しを描き直す
let focusNav = 0   // リードへ移動している間（時刻）。グラフの寄せから来る graphMoved で Linear を動かさない
let lastStageNote = ''   // 直前の goTarget で段を開けなかった理由（focusRead がリードを絞るかを決める）
const isFocusRead = (mi: number) => !!focusRead && (base?.rows[mi] as any)?.read?.aln === focusRead.aln
function clearFocusRead(user = true) { if (!focusRead) return; $('info').textContent = `リード ${focusRead.name} の強調を解除`; focusRead = null; draw(); if (user) cb.onReadFocusClear?.() }
const pinnedStrips: Set<string> = (() => { try { const v = localStorage.getItem('amipa.trav.pinstrips'); if (v) return new Set<string>(JSON.parse(v)) } catch { /* 保存できない環境 */ } return new Set(['cons', 'coord', 'node', 'ref', 'mark']) })()
const savePinStrips = () => { try { localStorage.setItem('amipa.trav.pinstrips', JSON.stringify([...pinnedStrips])) } catch { /* */ } }
const pinnedHids = (): number[] => root ? hapOrder.filter(h => isPinned(root!.haps[h].hap, h)) : []
let rowTop: number[] = [], rowHgt: number[] = []   // 行の上端と高さ（遺伝子レーンの段数は行ごとに違う）
function rowAt(y: number): number { let lo = 0, hi = rowTop.length - 1; if (!rowTop.length || y < rowTop[0]) return -1; while (lo < hi) { const m = (lo + hi + 1) >> 1; if (rowTop[m] <= y) lo = m; else hi = m - 1 } return y < rowTop[lo] + rowHgt[lo] ? lo : -1 }
const rowsBottom = () => rowTop.length ? rowTop[rowTop.length - 1] + rowHgt[rowTop.length - 1] : TOP
// 11-24: 株の側の挿入配列の分類（<db>.insann）。行の片の下の 1 段に色の箱と札
let insItems: InsItem[] = [], insSources: InsSource[] = [], insNote = ''; let insByHid = new Map<number, InsItem[]>(); let insHits: { a: number; b: number; y: number; it: InsItem }[] = []
const INS_H = 10
const showIns = () => !!(document.getElementById('tv_insann') as HTMLInputElement | null)?.checked && !!(root as any)?.hasInsann
let geneLanesByHid = new Map<number, Map<number, number>>()   // hid → (gid → 段)。段数は行ごと（重なる遺伝子を分ける。最大 3）
const GLH = 8                              // 遺伝子レーン 1 段の高さ
const GNF = '600 8px system-ui'            // 12-18: 行の遺伝子名（7.5 px の細字で種類の色だと薄かった）
const showGenes = () => ($('genes') as HTMLInputElement).checked
// 11-06: 写した遺伝子（proj あり）も出すか。GFF の注釈だけにすると行の帯・機能喪失の目安・塩基の段の帯から写しを外す
const gffOnly = () => ($('gsrc') as HTMLSelectElement).value === 'gff'
const srcOk = (g: { proj?: number | null }) => !gffOnly() || g.proj == null
// 11-20: 遺伝子の組（backend の gset）。Annotation（all）・GFF only（gff）・Projection（proj）・Both（both）
const gsetQ = (forBase = false) => { const v = ($('gsrc') as HTMLSelectElement).value; const m = v === 'gff' ? 'gff' : v === 'proj' ? 'proj' : v === 'both' ? (forBase ? 'annot' : 'both') : 'annot'; return `&gset=${m}` }
const bothSets = () => ($('gsrc') as HTMLSelectElement).value === 'both'
const projLane = (g: Gene) => bothSets() && g.gs === 2   // Both の下の段（注釈のある株への写し）
// 選んだ遺伝子（12-17）: 検索や一覧で選んだ遺伝子を色で示し、株ごとの数を行頭に出す。株ごとの位置は索引（.gsearch の gcopy）から全部取るので、遺伝子が多すぎて
//   行に出せない広い範囲でも、選んだ遺伝子だけは出せる。「Only」で他の遺伝子を隠す
type GFocus = { sid: number; gid: number; name: string; col: string; copies: Map<number, [number, number][]> }
let gfoc: GFocus[] = []; let gfocOnly = false
// 12-17: 機能喪失の赤・ミスセンスの橙と紛れる色は使わない。遺伝子の本体は塗り替えず（種類の色のまま）、背後の薄い帯・名前・行頭の数だけをこの色にする
const GF_COL = ['#1864ab', '#6741d9', '#7b5b3a', '#0b7285', '#343a40', '#5c7cfa']
const gfHalo = (f: GFocus, a: number, b: number, y: number, h: number) => { const al = g.globalAlpha; g.globalAlpha = .2; g.fillStyle = f.col; g.fillRect(Math.max(LAB, a - 3), y, b - Math.max(LAB, a - 3) + 3, h); g.globalAlpha = al }
const focusOf = (gn: Gene): GFocus | undefined => gfoc.length ? gfoc.find(f => gn.gid === f.gid || (gn.orth != null && gn.orth === f.gid) || (!!gn.name && gn.name === f.name)) : undefined
async function addFocus(gs: { sid?: number; gid?: number; name: string; locus: string }[], replace: boolean) {
  const d0 = db; const cur = replace ? [] : gfoc.slice()
  for (const x of gs) { if (x.sid == null || cur.some(f => f.sid === x.sid) || cur.length >= GF_COL.length) continue
    try { const r = await fetchT(`/api/trav/genecopies?db=${encodeURIComponent(db)}&sid=${x.sid}`); if (!r.ok) continue; const j = await r.json(); const m = new Map<number, [number, number][]>(); for (const [h, a, b] of (j.copies || []) as [number, number, number][]) { const l = m.get(h); if (l) l.push([a, b]); else m.set(h, [[a, b]]) }
      cur.push({ sid: x.sid, gid: x.gid ?? -1, name: x.name || x.locus, col: GF_COL.find(c => !cur.some(f => f.col === c)) || GF_COL[0], copies: m }) } catch { /* 強調が出ないだけ */ } }
  if (d0 !== db) return; gfoc = cur; applyGeneSrc(); focusBar(); draw(); void loadFocusRows()
}
function focusBar() { const el = $('gfoc'); el.style.display = gfoc.length ? 'inline-flex' : 'none'
  el.innerHTML = gfoc.map((f, i) => `<span class="tv-gf" style="border-color:${f.col};color:${f.col}" title="${gfEsc(f.name)}: 全体で ${f.copies.size} 株が持つ。行の遺伝子の背後の帯・名前・行頭の数をこの色で示す。遺伝子そのものの色（種類）は変えない">${gfEsc(f.name)}<b data-x="${i}" title="強調をやめる">×</b></span>`).join('') + `<label title="選んだ遺伝子だけを出し、他の遺伝子を隠す"><input type="checkbox"${gfocOnly ? ' checked' : ''}> Only</label>` }
/** この範囲に入るコピーの数・範囲の外のコピーの数 */
function focusCount(f: GFocus, hid: number): [number, number] { let a = 0, b = 0
  if (gfRows.length) { const ids = new Set<number>(); for (const r of gfRows) if (r.f === f && r.hid === hid && r.gid > 0) ids.add(r.gid); for (const gn of genesAll) if (gn.hid === hid && focusOf(gn) === f) ids.add(gn.gid); if (!ids.size) for (const r of gfRows) if (r.f === f && r.hid === hid) ids.add(r.gid); return [ids.size, Math.max(0, (f.copies.get(hid)?.length ?? 0) - ids.size)] }   // 参照の遺伝子などで、索引の位置が 1 点に決まらず窓の外に数えられるものがある → 実際に出ているものを数える
  for (const [x0, x1] of f.copies.get(hid) || []) if (x1 >= view[0] && x0 <= view[1]) a++; else b++; return [a, b] }
function drawFocusCounts(hid: number, x: number, y: number): number { if (!gfoc.length) return x; g.font = 'bold 8px system-ui'
  for (const f of gfoc) { const [n, o] = focusCount(f, hid); const t = n ? String(n) : o ? '外' : '0'; const w = Math.max(9, g.measureText(t).width + 4); x += 3; if (n) { g.fillStyle = f.col; g.fillRect(x, y + 2, w, 9); g.fillStyle = '#fff' } else { g.fillStyle = '#fff'; g.fillRect(x, y + 2, w, 9); g.strokeStyle = f.col; g.lineWidth = 1; g.strokeRect(x + .5, y + 2.5, w - 1, 8); g.fillStyle = f.col } g.fillText(t, x + (w - g.measureText(t).width) / 2, y + 9.5); x += w }
  g.font = '11px system-ui'; return x }
function focusTip(hid: number): string[] { return gfoc.map(f => { const [n, o] = focusCount(f, hid); return `${f.name}: ${n ? `この範囲に ${n} コピー` : 'この範囲に無い'}${o ? `・範囲の外に ${o} コピー（${(f.copies.get(hid) || []).filter(([a, b]) => !(b >= view[0] && a <= view[1])).slice(0, 3).map(c => chromLabel(c[0])).join(', ')}）` : ''}${!n && !o ? '（この株の注釈に無い。配列が無いとは限らない）' : ''}` }) }
// 選んだ遺伝子の、この範囲の写し（/api/trav/genefocus。索引が無い・広すぎるときは検索の索引の位置だけ）。遺伝子の段に出せなかったもの（錨が少なく行に出ない通過に載る・多すぎて省かれた）は、
//   片のすぐ下の専用の段に、Consensus では横軸の位置、Per row ではコンティグ上の位置（前後の片の間）に置く
type FRow = { f: GFocus; gid: number; hid: number; x0: number; x1: number; s: number; e: number; dir: number; ctg: string; ex: boolean }
let gfRows: FRow[] = [], gfKey = ''; let gfMiss = new Map<number, FRow[]>()
async function loadFocusRows() { if (!gfoc.length || !root) { gfRows = []; gfKey = ''; return } const key = `${db}|${Math.floor(view[0])}|${Math.ceil(view[1])}|${gfoc.map(f => f.sid).join(',')}`; if (key === gfKey) return; gfKey = key; const V = [Math.floor(view[0]), Math.ceil(view[1])]
  let rs: FRow[] | null = null
  try { const j = await (await fetchT(`/api/trav/genefocus?db=${encodeURIComponent(db)}&x0=${V[0]}&x1=${V[1]}&gids=${gfoc.map(f => f.gid).join(',')}`)).json()
    if (Array.isArray(j.rows) && !j.error && !j.tooMany) rs = (j.rows as any[][]).map(r => ({ f: gfoc.find(f => f.gid === r[0])!, gid: r[1], hid: r[2], x0: r[3], x1: r[4], s: r[5], e: r[6], dir: r[7], ctg: (contigOf(r[8]) || r[8]).replace(/\[.*$/, ''), ex: !!r[9] })).filter(r => r.f) } catch { /* 下の代わりで */ }
  if (key !== gfKey) return
  { const have = new Set((rs ?? []).map(r => r.f.sid + ':' + r.hid)); rs = rs ?? []; let id = -1   // 番号で引けない写し（別の参照の遺伝子を検索の索引がまとめたものなど）は、検索の索引の位置で補う
    for (const f of gfoc) for (const [hid, cs] of f.copies) if (!have.has(f.sid + ':' + hid)) for (const [x0, x1] of cs) if (x1 >= V[0] && x0 <= V[1]) rs.push({ f, gid: id--, hid, x0, x1, s: -1, e: -1, dir: 0, ctg: '', ex: false }) }
  gfRows = rs; foldRelabel(); draw() }
/** 遺伝子の段に出ていない写しを行ごとに（行の高さを決める前に呼ぶ） */
function focusMissing(merged: Map<number, Trav[]>) { gfMiss = new Map(); if (!gfoc.length || !showGenes()) return; const shown = new Set<number>(); for (const ts of merged.values()) for (const t of ts) shown.add(t.id)
  const ok = new Set<number>(); const okH = new Set<string>(); for (const gn of genes) if (shown.has(gn.tr)) { ok.add(gn.gid); const f = focusOf(gn); if (f) okH.add(f.sid + ':' + gn.hid) }
  for (const r of gfRows) if (!ok.has(r.gid) && !(r.gid < 0 && okH.has(r.f.sid + ':' + r.hid)) && r.x1 >= view[0] && r.x0 <= view[1]) { const a = gfMiss.get(r.hid); if (a) a.push(r); else gfMiss.set(r.hid, [r]) } }
const focusLanes = (hid: number) => gfoc.filter(f => gfMiss.get(hid)?.some(r => r.f === f))   // 遺伝子ごとに 1 段（同じ位置に重なるので分ける）
const focusH = (hid: number) => gfMiss.has(hid) ? GLH * focusLanes(hid).length + 1 : 0
/** Per row: コンティグ上の位置 → 画面。片の中なら比例、片の間なら前後の片の端の間（置けなければ null） */
function pxOfCtg(pcs: Piece[], ctg: string, bp: number): number | null { let lo: [number, number] | null = null, hi: [number, number] | null = null
  for (const p of pcs) { if (p.ca == null || p.cb == null || ctgBase(p.tr) !== ctg) continue; const a = Math.min(p.ca, p.cb), b = Math.max(p.ca, p.cb); const mir = (p.tr.dir >= 0) !== p.fwd; const pa = mir ? p.px1 : p.px0, pb = mir ? p.px0 : p.px1   // a・b の画面の位置（読む向きが裏返っているコンティグは右が小さい）
    if (bp >= a && bp <= b) return pa + (pb - pa) * (bp - a) / Math.max(1, b - a); if (b < bp && (!lo || b > lo[0])) lo = [b, pb]; if (a > bp && (!hi || a < hi[0])) hi = [a, pa] }
  if (lo && hi) return lo[1] + (hi[1] - lo[1]) * (bp - lo[0]) / Math.max(1, hi[0] - lo[0]); return lo ? lo[1] : hi ? hi[1] : null }
let gfHits: { r: FRow; a: number; b: number; y: number }[] = []
function drawFocusLane(hid: number, pcs: Piece[], y0: number, W: number, mode: string) { focusLanes(hid).forEach((f, li) => { let end = -1e9; const y = y0 + li * GLH
  const it = (gfMiss.get(hid) || []).filter(r => r.f === f).map(r => { let a: number | null = null, b: number | null = null
    if (mode === 'coord') { a = X(r.x0); b = X(r.x1 + 1) } else if (r.s >= 0 && !r.ex) { a = pxOfCtg(pcs, r.ctg, r.s); b = pxOfCtg(pcs, r.ctg, r.e) }
    else { const p = pcs.find(q => q.c0 <= r.x1 && q.c1 >= r.x0); if (p) [a, b] = pxInPiece(p, Math.max(p.c0, r.x0), Math.min(p.c1 + 1, r.x1 + 1), mode) }
    if (a == null || b == null) return null; return { r, a: Math.min(a, b), b: Math.max(a, b), rev: (mode === 'rows' && a > b) } }).filter((q): q is NonNullable<typeof q> => !!q && q.b >= LAB && q.a <= W).sort((u, v) => u.a - v.a)
  for (const q of it) { const a = Math.max(LAB, q.a), b = Math.min(W, Math.max(q.b, q.a + 4)); g.fillStyle = q.r.f.col; if (q.r.ex) { g.strokeStyle = q.r.f.col; g.lineWidth = 1; g.strokeRect(a + .5, y + .5, b - a - 1, GLH - 2) } else g.fillRect(a, y, b - a, GLH - 1)
    const right = q.r.dir === 0 ? null : q.r.dir > 0
    g.font = 'bold 7.5px system-ui'; const t = (right === false ? '◂' : '') + q.r.f.name + (right ? '▸' : ''); const tw = g.measureText(t).width; const tx = b + 2 + tw < W ? b + 2 : a - tw - 2; if (tx > end) { g.fillStyle = 'rgba(255,255,255,.85)'; g.fillRect(tx - 1, y, tw + 2, GLH - 1); g.fillStyle = q.r.f.col; g.fillText(t, tx, y + GLH - 1.5); end = tx + tw }
    gfHits.push({ r: q.r, a, b, y }) } }) }
function applyGeneSrc() {
  genes = genesAll.filter(srcOk); if (gfoc.length && gfocOnly) genes = genes.filter(gn => !!focusOf(gn))
  geneLanesByHid = new Map(); { const byHid = new Map<number, Gene[]>(); for (const gn of genes) { if (!byHid.has(gn.hid)) byHid.set(gn.hid, []); byHid.get(gn.hid)!.push(gn) }
    for (const [hid, gs] of byHid) { if (!bothSets()) { geneLanesByHid.set(hid, geneLanes(gs)); continue }
      // Both: 注釈の段（最大 2）の下に写しの段（最大 2）。写しの段は注釈のある株にだけできる
      const A = geneLanes(gs.filter(g => !projLane(g)), 2); let nA = 0; for (const L of A.values()) nA = Math.max(nA, L + 1)
      const P = geneLanes(gs.filter(projLane), 2); for (const [gid, L] of P) A.set(gid, nA + L); geneLanesByHid.set(hid, A) } }
}
const rungSel = () => ($('rung') as HTMLSelectElement).value
// 段の自動切替: ブロックが 3 個以下（表示範囲が原子の中〜数個）か 200 kb 以下なら錨の列
/** 今の範囲で Anchors の段を開けないなら理由（短く）。開けるなら null。判定はサーバが断る条件そのもの（colsScan）か、実際に断られた結果（colsFail） */
function colsWhy(): string | null {
  if (colsFail) return colsFail
  const S = colsScan; if (!S || S.ntok <= S.max) return null
  // 走査量は範囲にほぼ比例（通過ごとの固定分 1,000 を除く）。範囲を狭めると通過も減るので、この見積もりは安全側
  const bp = Math.max(0, bpOfX(view[1] + 1) - bpOfX(view[0])); const fixed = 1000 * S.nrows; const f = S.max > fixed ? (S.max - fixed) / Math.max(1, S.ntok - fixed) : 0
  return f > 0 && bp > 0 ? `範囲が広すぎます（約 ${fmtbp(bp * f)} 以下で開けます）` : '範囲が広すぎます（狭めると開けます）'
}
function wantCols(): boolean { if (!root) return false; const r = rungSel(); if (r === 'blocks' || colsWhy()) return false; if (r === 'cols') return true; return blocks.length <= 3 || (bpOfX(view[1] + 1) - bpOfX(view[0])) <= 200_000 }
const bodyPx = () => Math.max(100, cv.parentElement!.clientWidth - LAB)
const fmt = (n: number) => n.toLocaleString('en-US')
const fmtbp = (n: number) => n >= 1e6 ? (n / 1e6).toFixed(2) + ' Mb' : n >= 1e3 ? (n / 1e3).toFixed(1) + ' kb' : Math.round(n) + ' bp'
function showErr(where: string, e: any) { $('info').textContent = 'エラー ' + `${where}: ${e && (e.stack || e.message || e)}`.slice(0, 400); $('info').style.color = '#c0392b'; $('busy').style.display = 'none'; console.error(where, e) }
const onWinErr = (ev: ErrorEvent) => showErr('window', ev.error || ev.message); const onWinRej = (ev: PromiseRejectionEvent) => showErr('promise', (ev as any).reason)
if (opts.page) { window.addEventListener('error', onWinErr); window.addEventListener('unhandledrejection', onWinRej) }
// HSL → 0xRRGGBB（グラフの強調の色をブロックの色に合わせる）
function hslInt(h: number, s: number, l: number): number { const k = (n: number) => (n + h / 30) % 12, a = s * Math.min(l, 1 - l), f = (n: number) => l - a * Math.max(-1, Math.min(k(n) - 3, Math.min(9 - k(n), 1))); return (Math.round(f(0) * 255) << 16) | (Math.round(f(8) * 255) << 8) | Math.round(f(4) * 255) }
const hue = (i: number) => blocks.length > 1 ? (i / (blocks.length - 1)) * 300 : 200   // ブロック番号 → 色相（左から右へ一方向）
const numOf = (id: string, dflt: number) => { const v = Number(($(id) as HTMLInputElement).value); return Number.isFinite(v) ? v : dflt }

// ---- 座標 ↔ bp ↔ 画面 ----
function atomAt(x: number): number { const A = root!.atoms; let lo = 0, hi = A.length - 1; while (lo < hi) { const m = (lo + hi) >> 1; if (A[m].x1 < x) lo = m + 1; else hi = m } return lo }
function bpOfX(x: number): number { if (!root || !root.atoms.length) return x; const A = root.atoms; const i = Math.max(0, Math.min(A.length - 1, atomAt(x))); const a = A[i]; const f = Math.max(0, Math.min(1, (x - a.x0) / (a.x1 - a.x0 + 1))); return atomCum[i] + f * a.bp }
function xOfBp(bp: number): number { if (!root || !root.atoms.length) return bp; const A = root.atoms; let lo = 0, hi = A.length - 1; while (lo < hi) { const m = (lo + hi) >> 1; if (atomCum[m] + A[m].bp < bp) lo = m + 1; else hi = m } const a = A[lo]; const f = Math.max(0, Math.min(1, (bp - atomCum[lo]) / Math.max(1, a.bp))); return a.x0 + f * (a.x1 - a.x0 + 1) }
const wPx = () => cv.width / devicePixelRatio - LAB
function X(x: number) { const b0 = bpOfX(view[0]), b1 = bpOfX(view[1] + 1); return LAB + (bpOfX(x) - b0) / Math.max(1, b1 - b0) * wPx() }
function xOfPx(px: number) { const b0 = bpOfX(view[0]), b1 = bpOfX(view[1] + 1); return xOfBp(b0 + (px - LAB) / wPx() * (b1 - b0)) }
// コンティグの主な向き（/api/trav/root の cdir。同じ株・同じ名前の断片を合わせ、全通過で決めたもの）。無い古い backend なら undefined（表示範囲で決める）
const cdirOf = (pid: number): number | undefined => { const c = (root as any)?.cdir as number[] | undefined; return c ? c[pid] : undefined }
function refBpAt(x: number): number | null { const r = refAt(x); return r ? r.bp : null }
// 11-27（refpos-fix）: 参照の位置とその名前は同じ参照の行から取る。以前は bp を参照の行から、名前を染色体の帯（bandAt）から取っていて、
//   帯の境目や、参照の行と帯の端が数座標ずれる所で「GRCh38 chrX 25.4 kb」（実際は chrUn_GL000224v1 の 25.4 kb）のように食い違った。
//   名前は表示用のラベルで、行のパス名のコンティグ部分（帯の名前と同じ規則: 頭のサンプル名「GRCh38.」を外す）。行に名前が無ければ帯の名前
function refAt(x: number): { bp: number; name: string } | null {
  const t = refTrav.find(t => t.x0 <= x && t.x1 >= x); if (!t || t.bp0 == null) return null
  const bp = refBpOfRow(t, x); if (bp == null) return null
  return { bp, name: refRowName(t) || (bandAt(x)?.name ?? '') }
}
function refRowName(t: Trav): string {
  if (!t.pn) return ''; const c = contigOf(t.pn), s = sampleOf(t.pn); return c.startsWith(s + '.') ? c.slice(s.length + 1) : c
}
function refBpOfRow(t: Trav, x: number): number | null {   // 参照の行 t の上の、合意座標 x の参照位置（.refx の点があれば点の間を補う）
  if (t.bp0 == null) return null
  const P = refPts.get(t.id)
  if (P && P.x.length && x >= P.x[0] && x <= P.x[P.x.length - 1]) {   // .refx の点（rel-fixes）: 行の両端からの直線の補いは長い行で最大 0.8 Mb ずれた
    let lo = 0, hi = P.x.length - 1; while (lo < hi) { const m = (lo + hi + 1) >> 1; if (P.x[m] <= x) lo = m; else hi = m - 1 }
    const a = lo, b = Math.min(P.x.length - 1, lo + 1); if (a === b || P.x[b] === P.x[a]) return P.bp[a]
    const bpx = t.bp / Math.max(1, t.x1 - t.x0), dx = P.x[b] - P.x[a], db = P.bp[b] - P.bp[a]
    if (Math.abs(db) <= Math.max(2048, 8 * dx * bpx)) return P.bp[a] + (x - P.x[a]) / dx * db   // 点の間が素直につながる
    return x - P.x[a] <= P.x[b] - x ? P.bp[a] : P.bp[b]   // 再編成をまたぐ: 近い方の点
  }
  const f = (x - t.x0) / Math.max(1, t.x1 - t.x0); return t.dir >= 0 ? t.bp0 + f * t.bp : t.bp0 + (1 - f) * t.bp
}
// 参照の行の (x, bp) の点（/api/trav/refpts、.refx）。表示範囲に掛かる参照の行を長い順に、読む点の合計が予算に収まる分だけ（残りは直線の補い）
let refPts = new Map<number, { x: number[]; bp: number[] }>(), refPtsKey = ''
async function loadRefPts() {
  if (!root || !refTrav.length) return
  const v0 = Math.floor(view[0]), v1 = Math.ceil(view[1])
  const cand = refTrav.filter(t => t.x1 >= v0 && t.x0 <= v1).sort((a, b) => b.bp - a.bp); const ids: number[] = []; let bud = 512e6
  for (const t of cand) { if (ids.length >= 64) break; if (t.bp > bud) continue; bud -= t.bp; ids.push(t.id) }
  const key = `${db}|${v0}|${v1}|${ids.join(',')}`; if (key === refPtsKey) return; refPtsKey = key
  if (!ids.length) { refPts = new Map(); return }
  // 11-27（linear-speed）: 全体表示では後回し（全ゲノムの参照の行の点を全部読むので cold で 5 秒。走っている間に範囲を動かすと、その範囲の要求が待っていた）
  const bg = root && v0 <= 0 && v1 >= root.R - 2 ? '&pri=bg' : ''
  try { const r = await getJson(`/api/trav/refpts?db=${encodeURIComponent(db)}&x0=${v0}&x1=${v1}&n=2048&ids=${ids.join(',')}${bg}`); if (!r.ok || key !== refPtsKey) return
    const j = await r.json(); if (!j.rows) return; const m = new Map<number, { x: number[]; bp: number[] }>(); for (const o of j.rows) m.set(o.id, { x: o.x, bp: o.bp }); refPts = m; draw()
  } catch { /* 無ければ直線の補いのまま */ }
}
function refPos(x: number): string {   // 参照（種）の株・染色体・位置（11-05: 染色体名を足し、参照を決め打ちしない）
  const r = refAt(x); if (r == null || !root) return ''
  const rh = (root as any).refHap as string | null
  return `${rh ? rh.split('#')[0] + ' ' : ''}${r.name ? r.name + ' ' : ''}${fmtbp(r.bp)}`
}
// ---- 染色体の区切り（/api/trav/chroms）と全体図 ----
let bands: OvBand[] = []
// 帯は原子と同じ半開区間 [x0, x1)（前の帯の x1 ＝ 次の帯の x0）。11-27（refpos-fix）: 以前は x1 を含めていたので、境目の x が左の帯になった
//   （全体の最後の帯の x1 と、次の帯が続かない x1 だけは含める）
function bandAt(x: number): OvBand | null {
  let lo = 0, hi = bands.length - 1; if (hi < 0 || x < bands[0].x0) return null
  while (lo < hi) { const m = (lo + hi + 1) >> 1; if (bands[m].x0 <= x) lo = m; else hi = m - 1 }
  const b = bands[lo]; const nx = bands[lo + 1]
  return x < b.x1 || (x === b.x1 && (!nx || nx.x0 > x)) ? b : null
}
// 全体図の山の札（11-06）: 染色体と参照の位置で「chr3R:13.7M」。桁は参照の全長の 0.2% 程度の刻み（ハエ 100 kb・ヒト 1 Mb・大腸菌 10 kb）、
//   extra で 1 桁ずつ細かく（同じ札が 2 つできたとき）。参照に無い区間は合意の bp に「~」を付ける。どの解像度でも同じ場所は同じ名前
//   山が染色体の 8 割以上を覆うときは染色体の名前だけ（全体表示で「chr2L」）。山は染色体の境目で切るので、これも 1 つに決まる
function peakTag(x: number, extra: number, x0 = x, x1 = x): string {
  const b = bandAt(x); const nm = b ? (b.name || `区間${bands.indexOf(b) + 1}`) : ''
  if (b && extra === 0 && x1 - x0 >= 0.8 * (b.x1 - b.x0)) return nm
  const ra = refAt(x); const rb = ra ? ra.bp : null; const v = rb != null ? rb : bpOfX(x)
  const nm2 = ra && ra.name ? ra.name : nm
  const tot = root && root.atoms.length ? atomCum[atomCum.length - 1] + root.atoms[root.atoms.length - 1].bp : 1
  const step = Math.pow(10, Math.floor(Math.log10(Math.max(1000, tot * 0.002))) - extra)
  const unit = v >= 1e6 ? 1e6 : v >= 1e3 ? 1e3 : 1; const dec = Math.max(0, Math.ceil(Math.log10(unit / step) - 1e-9))
  const val = (Math.round(v / step) * step / unit).toFixed(dec) + (unit === 1e6 ? 'M' : unit === 1e3 ? 'k' : '')
  return `${nm2}${nm2 ? ':' : ''}${rb != null ? '' : '~'}${val}`
}
function chromLabel(x: number): string {
  const b = bandAt(x); const nm = b ? (b.name || `区間 ${bands.indexOf(b) + 1}`) : `x ${fmt(Math.round(x))}`
  const r = refAt(x); return r != null ? `${r.name || nm} ${fmtbp(r.bp)}` : `${nm}（参照に無い区間、x ${fmt(Math.round(x))}）`
}

// ---- ブロック: 表示範囲の境界を持続度の高い順に K−1 本残す ----
function makeBlocks(): Block[] {
  if (!root) return []
  const [v0, v1] = view; const K = Math.max(1, numOf('nblk', 30))
  const inside = root.bounds.filter(b => b.x > v0 && b.x <= v1).sort((a, b) => b.persistence - a.persistence).slice(0, K - 1).map(b => b.x).sort((a, b) => a - b)
  const edges = [Math.floor(v0), ...inside, Math.floor(v1) + 1]; const out: Block[] = []
  for (let i = 0; i + 1 < edges.length; i++) {
    const x0 = edges[i], x1 = edges[i + 1] - 1; if (x1 < x0) continue
    const a0 = atomAt(x0), a1 = atomAt(x1); let nhap = 0, nhap2 = 0, tbp = 0, abp = 0
    for (let k = a0; k <= a1; k++) { const st = atomStats[k]; const a = root.atoms[k]; nhap = Math.max(nhap, st ? st.nhap : a.nhap); abp += a.bp; if (st) { nhap2 = Math.max(nhap2, st.nhap2); if (st.tangled) tbp += a.bp } }
    out.push({ id: i, x0, x1, bp: bpOfX(x1 + 1) - bpOfX(x0), a0, a1, nhap, nhap2, tangled: tbp >= 0.3 * Math.max(1, abp) })   // もつれた原子が bp の 3 割以上のときだけ
  }
  return out
}
function blockAt(x: number): number { let lo = 0, hi = blocks.length - 1; while (lo < hi) { const m = (lo + hi) >> 1; if (blocks[m].x1 < x) lo = m + 1; else hi = m } return lo }

// ---- 読み込み ----
// この DB に無いデータの操作は隠さず、押せない形で理由を付ける（11-06。取り込み失敗を「機能が無い」と取り違えないため）
const NA_INPUTS: [string, string][] = [['treads', 'reads'], ['rsamp', 'reads'], ['breads', 'reads'], ['breadmax', 'reads'], ['bann', 'ann'], ['genes', 'genes'], ['gsrc', 'genes']]
function applyNA() {
  const av = (root as any)?.avail as AvailMap | undefined
  for (const [id, key] of NA_INPUTS) {
    const el = document.getElementById('tv_' + id) as HTMLInputElement | null; if (!el) continue
    const why = naReason(av, key); const lab = (el.closest('label') as HTMLElement | null) ?? el
    if (lab.dataset.tip == null) lab.dataset.tip = lab.title || ''
    el.disabled = !!why; lab.classList.toggle('is-na', !!why); lab.title = why ?? lab.dataset.tip
    if (el.type === 'checkbox') { if (why && el.checked) { el.checked = false; el.dataset.naOff = '1' } else if (!why && el.dataset.naOff) { el.checked = true; delete el.dataset.naOff } }
    lab.querySelector('.ui-na-tag')?.remove()
    if (why && lab !== el) { const t = document.createElement('span'); t.className = 'ui-na-tag'; t.style.marginLeft = '4px'; t.textContent = naTag(av, key) ?? 'N/A'; lab.appendChild(t) }
  }
}
host.addEventListener('click', e => { const na = (e.target as HTMLElement).closest?.('.is-na') as HTMLElement | null; if (na && na.title) $('info').textContent = na.title })

async function loadRoot() {
  segSetDb(db)
  $('busy').style.display = 'inline'; $('busy').textContent = 'Loading…'   // 11-11: 開いた直後から出す（骨組み・区切り・原子を取る間、何も出ていなかった）
  const r = await getJson(`/api/trav/root?db=${encodeURIComponent(db)}`)
  if (!r.ok) { root = null; walkMode = r.status === 404; walkNode = null; base = null
    $('info').textContent = walkMode ? 'パスの無いグラフ: グラフでノードを選ぶと、そのノードを通るリードから局所的な歩み（代わりのパス）を作り、Bases レベルでリードを見せる' : `${db}: .trav が無い（${r.status}）`
    $('busy').style.display = 'none'; draw(); if (walkMode && walkPending) { const nm = walkPending; walkPending = null; void openWalks(nm) } return }
  walkMode = false; walkPending = null
  root = await r.json(); view = [0, root!.R - 1]; hist = []; applyNA()
  const vq = PARAMS.get('view'); if (vq) { const [a, b] = vq.split('-').map(Number); if (Number.isFinite(a) && Number.isFinite(b)) view = [Math.max(0, a), Math.min(root!.R - 1, b)]; userMoved = true }   /* URL の範囲は寄せる（10-28: 全景のまま絞られて真っ白） */
  atomCum = []; let c = 0; for (const a of root!.atoms) { atomCum.push(c); c += a.bp }
  const refHid = (root as any).refHid as number | undefined   // 参照（種）の株を先頭に（11-05: 以前は GRCh38/CHM13 などの名前で決め打ち）
  const refLike = (hid: number) => (refHid != null && refHid >= 0 ? hid === refHid : /^(GRCh38|CHM13|GCF_000148365)/.test(root!.haps[hid].hap)) ? 0 : 1
  baseOrder = root!.haps.map(h => h.hid).sort((a, b) => refLike(a) - refLike(b) || root!.haps[a].hap.localeCompare(root!.haps[b].hap)); hapOrder = baseOrder.slice()
  hapSearch(); loadPins(refHid); lastReadSig = effReadSel().join(',')   // リードのサンプルの絞り込みの基準（この後の変化で取り直す）
  bands = []; locCache.clear(); lastPeaks = []; lastPts = []; ovw.setMarker(null); ovw.setPoints([], [], '')
  try { const rb = await getJson(`/api/trav/chroms?db=${encodeURIComponent(db)}`); if (rb.ok) bands = (await rb.json()).bands || [] } catch { /* 区切りは無くてもよい */ }
  ovw.setBands(bands)
  atomStats = []
  // 11-25（linear-fast）: URL の地点（?go=）は全ゲノムの範囲を読む前に引き、最初の範囲をそこにする。以前は全体（ヒト v2 で通過 42 万行・応答 172 MB）と
  //   遺伝子の密度を読み終えてから地点へ移っていた。地点を引けなければ従来どおり全体を開き、loadRange の最後の goTarget で案内を出す
  const gq0 = PARAMS.get('go'); let goNote = ''
  if (gq0 && !PARAMS.get('list') && !vq) {
    const tg = parseTarget(gq0); const rr = tg ? await resolveTarget(tg) : null
    if (tg && rr && rr.ok && rr.resolved) { const { x0, x1 } = rr.resolved; const pad = Math.max(200, 0.05 * (x1 - x0 + 1))
      view = [Math.max(0, Math.floor(x0 - pad)), Math.min(root!.R - 1, Math.ceil(x1 + pad))]; setLocated([x0, x1]); userMoved = true; explicitFit = true; goAuto = true
      goRef = tg.kind === 'ref' && !tg.ref ? { chrom: tg.chrom, start: tg.start, end: tg.end, v0: view[0], v1: view[1] } : null
      goNote = `${targetText(tg)}: 座標 ${fmt(x0)}–${fmt(x1)}${rr.note ? '　' + rr.note : ''}` }   // goTarget と同じ案内
  }
  // 原子ごとの株の数（/atoms、ヒト v2 で 37 MB）はブロックの集計と札にだけ使うので、行を出した後で読む（無い間は原子の nhap で代える）
  await loadRange(); $('busy').textContent = 'Computing…'; if (goNote) $('info').textContent = goNote
  void loadAtoms().then(() => { if (root && !base) { blocks = makeBlocks(); draw() } })
  void loadRefTrav()   // 参照の株の通過（参照座標の札に使う）は行を出した後で
}
async function loadAtoms() {
  if (!root) return
  const r = await getJson(`/api/trav/atoms?db=${encodeURIComponent(db)}&minanch=${numOf('minanch', 50)}&pri=bg`); const ja = r.ok ? await r.json() : null; atomStats = Array.isArray(ja?.atoms) ? ja.atoms : []
}
async function loadRefTrav() {
  if (!root) return
  const rh = (root as any).refHid as number | undefined; const refH = rh != null && rh >= 0 ? root.haps[rh] : root.haps.find(h => /^(GRCh38|CHM13)/.test(h.hap)); refTrav = []; refPts = new Map(); refPtsKey = ''
  if (refH) { const R0 = root; const rr = await getJson(`/api/trav/range?db=${encodeURIComponent(db)}&x0=0&x1=${root.R}&minanch=1000&hid=${refH.hid}&pri=bg`, { free: true }); if (!rr.ok) return
    const jr = await rr.json(); if (root !== R0 || !Array.isArray(jr?.trav)) return   // DB を変えた・取り消し・時間切れ
    refTrav = (jr.trav as Trav[]).filter(t => t.hid === refH.hid); refPtsKey = ''; draw(); void loadRefPts() }
}
let rangeTimer: any = null
function scheduleRange(ms = 120) { if (rangeTimer) clearTimeout(rangeTimer); $('busy').style.display = 'inline'; rangeTimer = setTimeout(() => { rangeTimer = null; loadRange() }, ms) }
async function loadTReads() {
  const on = !!(root as any)?.hasReads && (($('treads') as HTMLInputElement | null)?.checked !== false)
  if (!on) { if (treads) { treads = null; treadsKey = ''; draw() } return }
  const x0 = Math.floor(view[0]), x1 = Math.ceil(view[1]); const ncol = Math.max(20, Math.min(800, Math.floor(bodyPx() / 2))); const key = `${db}|${x0}|${x1}|${ncol}|${effReadSel().join(',')}`
  if (key === treadsKey) return; treadsKey = key
  try { const r = await getJson(`/api/trav/reads?db=${encodeURIComponent(db)}&x0=${x0}&x1=${x1}&ncol=${ncol}${readSelQ()}`); const j = await r.json(); if (key !== treadsKey || j.error) return
    const u16 = (b: string) => { const bin = atob(b); const a = new Uint8Array(bin.length); for (let i = 0; i < bin.length; i++) a[i] = bin.charCodeAt(i); return new Uint16Array(a.buffer) }
    const u8 = (b: string) => { const bin = atob(b); const a = new Uint8Array(bin.length); for (let i = 0; i < bin.length; i++) a[i] = bin.charCodeAt(i); return a }
    treads = { key, x0: j.x0, x1: j.x1, ncol: j.ncol, samples: j.samples, dep: j.dep.map(u16), zf: j.zf ? j.zf.map(u8) : undefined, src: j.src, level: j.level, reads: j.reads, overflow: j.overflow }; draw() } catch { /* 出さない */ }
}
async function loadIns(my: number) {
  insItems = []; insByHid = new Map(); insNote = ''
  if (!root || !showIns()) return
  if (bpOfX(view[1] + 1) - bpOfX(view[0]) > 20e6) { insNote = '挿入の分類: 20 Mb 以下に拡大すると出る'; return }   // 全ゲノムの全景で 130 万件を長さの順に並べない
  try {
    const r = await getJson(`/api/trav/insann?db=${encodeURIComponent(db)}&x0=${Math.floor(view[0])}&x1=${Math.ceil(view[1])}&max=3000`); if (my !== loading) return
    const j = await r.json(); if (j.error) { insNote = `挿入の分類: ${j.error}`; draw(); return }
    insItems = j.items as InsItem[]; insSources = j.sources as InsSource[]
    for (const it of insItems) { if (!insByHid.has(it.hid)) insByHid.set(it.hid, []); insByHid.get(it.hid)!.push(it) }
    for (const s0 of insSources) if (s0.kind !== 'reference') useSource({ name: s0.name, version: s0.version, how: `前処理で手元で実行（${db}.insann、外部へは送っていない）`, license: s0.license, url: s0.url, citation: s0.citation, date: s0.date })
    if (j.truncated) insNote = `挿入の分類: 長い順に ${j.max} 件だけ（範囲を狭めると全部）`
    draw()
  } catch (e) { if (my === loading) { insNote = `挿入の分類: ${e}`; draw() } }
}
async function loadRange() {
  if (walkMode) return   // 11-17: パスの無いグラフ（歩みの段）は範囲の読み込みが無い
  { // 11-17: 大きく動いたら全体図を数秒広げる（今の範囲と重ならない所へ飛んだ、または広さが 4 倍以上変わった）
    const pv = lastOvwView, w0 = pv ? pv[1] - pv[0] + 1 : 0, w1 = view[1] - view[0] + 1
    if (pv && (view[1] < pv[0] || view[0] > pv[1] || w1 > 4 * w0 || w0 > 4 * w1)) ovw.flash()
    lastOvwView = [view[0], view[1]] }
  navAC.abort(); navAC = new AbortController()   // 前の範囲の要求を取り消す
  if (!root) return
  void loadRefPts()
  glRef.gl?.onView()   // 12-11: 遺伝子の一覧は範囲に追従（開いているときだけ引く）
  if (navKey && navKey !== viewKey()) { navKey = ''; navNoAuto = false; ($('rung') as HTMLSelectElement).value = 'auto' }   // 範囲が変わった: 段の選択を自動に戻す
  if (restoreRung === 'blocks' || restoreRung === 'cols') { ($('rung') as HTMLSelectElement).value = restoreRung; navKey = viewKey(); navNoAuto = true; restoreRung = null }   // 戻る: 浅い段だったなら自動で降りない
  const my = ++loading; $('busy').style.display = 'inline'
  try {
    // 合意座標の並びでは本体の幅（画素）とブロックの境界を渡し、広い窓なら要約で受ける（各行の並びは片の並べ替えに全行が要るので渡さない）
    const coordMode = ($('mode') as HTMLSelectElement).value === 'coord'; const bk0 = coordMode ? makeBlocks() : []
    const bgq = root && view[0] <= 0 && view[1] >= root.R - 2 ? '&pri=bg' : ''   // 11-25: 全体表示は後回し（From graph・狭い範囲を先に）
    const sq = coordMode && !NO_SUMM && bk0.length ? `&pxw=${bodyPx()}&bx=${[...bk0.map(b => b.x0), bk0[bk0.length - 1].x1 + 1].join(',')}${NO_LOD ? '&lod=0' : ''}` : ''
    let tp = performance.now()   // 11-26: 段ごとの時間（performance.measure の lin:*。計測の道具が読む）
    const r = await getJson(`/api/trav/range?db=${encodeURIComponent(db)}&x0=${Math.floor(view[0])}&x1=${Math.ceil(view[1])}&minanch=${numOf('minanch', 50)}${($('showdup') as HTMLInputElement).checked ? '&dups=1' : ''}${cnExp() ? '&xp=1' : ''}${sq}${bgq}`)
    tp = pmark('lin:range-wait', tp)
    if (my !== loading) return
    const j = await r.json(); if (my !== loading) return   // 11-26: 本文を読む途中で取り消されると {} が返る（次の読み込みが進んでいる）
    tp = pmark('lin:range-body+json', tp)
    if (!j || j.error || !Array.isArray(j.trav)) { $('info').textContent = `範囲を読めない: ${j?.error ?? '応答が空'}`; $('info').style.color = '#c0392b'; $('busy').style.display = 'none'; return }   // 11-17: エラーの応答で落ちていた（地点の一覧の範囲外の地点など）
    rows = j.trav; copies = j.copies; reps = j.reps || []; dups = j.dups || []; perHap = j.perHap; sel = null
    xpassRows = cnExp() ? ((j.xpass || []) as Trav[]) : []; cnvP = loadCnv(); if (cnvOn() || ($('order') as HTMLSelectElement).value === 'len') ensureSpan()   // 12-21: 座位の長さ。12-14: 除外コンティグの通過（展開するとき）とコピー数の帯
    redund = new Map(((j.redund || []) as { hid: number; n: number; items: RedundItem[] }[]).map(o => [o.hid, { n: o.n, items: o.items }]))
    summ = null; if (j.sum) { const S = j.sum; const byHid = new Map<number, { a: Uint8Array; f: Uint8Array; au: Uint8Array; fu: Uint8Array; ca: Uint8Array; ra: Uint8Array }>(); for (const h of S.H) byHid.set(h.hid, { a: u8(h.a), f: u8(h.f), au: u8(h.au), fu: u8(h.fu), ca: u8(h.ca), ra: u8(h.ra) }); summ = { pxw: S.pxw, N: S.N, byHid, ntrav: j.ntrav ?? rows.length, ncopies: j.ncopies ?? copies.length, bx: S.bx, bstate: j.bstate ? u8(j.bstate) : null } }
   ; colsScan = j.colsScan || null; colsFail = ''; $('info').style.color = ''   // 11-28: loadTReads は遺伝子・錨の列の要求を出した後に（下）
    // 反復でない重なり（backend の trim）: 錨を持たない側の通過からその区間を除く。残る側が 2 つに割れたら広い方（ε で吸われた端の数錨は捨てる）
    for (const t of rows as Trav[]) { if (!t.trim) continue; const [a, b] = t.trim; t.ox0 = t.x0; t.ox1 = t.x1; const lo = a - t.x0, hi = t.x1 - b; if (lo >= hi) t.x1 = Math.max(t.x0, a - 1); else t.x0 = Math.min(t.x1, b + 1) }
    tp = pmark('lin:range-post', tp)
    blocks = makeBlocks()
    hapOrder = orderNow()
    tp = pmark('lin:order', tp)
    const nh2 = Object.values(perHap).filter(n => (n as number) >= 2).length
    $('info').textContent = `${db}: 座標 ${fmt(Math.floor(view[0]))}–${fmt(Math.ceil(view[1]))} / ${fmt(root.R)}（${fmtbp(j.bp0)}–${fmtbp(j.bp1)}） ブロック ${blocks.length}（原子 ${root.atoms.length}） 通過 ${fmt(summ ? summ.ntrav : rows.length)} コピー ${fmt(summ ? summ.ncopies : copies.length)} 2 回以上通る株 ${nh2} | 錨 強 ${fmt(root.meta.strong)} 補間 ${fmt(root.meta.interp)}`
    // 11-28（ui-fix）: 遺伝子（と上の帯）を錨の列より先に描く。錨の列の要求は先に出しておき（並行）、遺伝子を描いてから待つ。
    //   以前は 錨の列（v2 の cold で 14 秒）→ 遺伝子 の順に待ち、跳んだ後の遺伝子の表示が 20 秒あまり遅れた
    cols = null; colsNote = ''
    const viewBp = bpOfX(view[1] + 1) - bpOfX(view[0])
    // 11-28（ui-fix）: グラフを寄せる（場所を選んだとき・Fit graph）のは、範囲が出た直後に（以前は遺伝子・錨の列・挿入の後で、跳んでからグラフが動くまで 10 秒かかった）。
    //   寄せるだけの知らせ（direct・名前なし・fitNames）は塗りを変えない。絞る（gfilter）ときは従来どおり最後に
    let earlyFit = false
    { const hide0 = ($('gfilter') as HTMLInputElement).checked && view[1] - view[0] < 0.98 * (root.R - 1); const fg0 = !!graphView && graphView[0] === view[0] && graphView[1] === view[1]
      if (cb.onRange && !hide0 && userMoved && (explicitFit || (!fg0 && ($('gfit') as HTMLInputElement).checked))) { earlyFit = true
        void getJson(`/api/trav/nodes?db=${encodeURIComponent(db)}&x0=${Math.floor(view[0])}&x1=${Math.ceil(view[1])}&max=1500`).then(r => r.json()).then(jn => { if (my !== loading || !jn || !Array.isArray(jn.names)) return; cb.onRange!({ names: [], colors: null, fit: false, hide: false, direct: true, fitNames: jn.names as string[] }) }).catch(() => { /* 取り消し */ }) } }
    const genesP = getJson(`/api/trav/genes?db=${encodeURIComponent(db)}&x0=${Math.floor(view[0])}&x1=${Math.ceil(view[1])}&minanch=${numOf('minanch', 50)}${gsetQ()}`); genesP.catch(() => { /* 同上 */ })
    const colsP = (wantCols() || viewBp <= 2_000_000) && !colsWhy() ? getJson(`/api/trav/cols?db=${encodeURIComponent(db)}&x0=${Math.floor(view[0])}&x1=${Math.ceil(view[1])}&ncol=${Math.floor(bodyPx())}&minanch=${numOf('minanch', 50)}${cnExp() ? '&xp=1' : ''}`) : null
    colsP?.catch(() => { /* 取り消し・失敗は下の await で扱う */ })
    void loadTReads()   // 11-28: リードの段は遺伝子・錨の列の後（サーバの列で後回し: travClient の PRIO reads 4）
    genes = []; genesAll = []; genesNote = ''; ogroups = []; gdens = null; lof = new Map(); void loadFocusRows()
    {   // 遺伝子レーン: 通過ごとの遺伝子を座標に写したもの。11-28: 上の合意の遺伝子の帯は Genes の入り切りに関わらず出すので、いつも取る（行の遺伝子だけ Genes で隠す）
      draw()
      const rg = await genesP
      if (my !== loading) return
      const jg = await rg.json(); if (my !== loading) return
      if (jg.tooMany) genesNote = `遺伝子: 多すぎる（${fmt(jg.n)} > ${fmt(jg.max)}。範囲を狭める）`; else if (jg.error || !Array.isArray(jg.genes)) genesNote = `遺伝子: ${jg.error ?? '応答が空'}`; else { genesAll = jg.genes as Gene[]; applyGeneSrc(); ogroups = (jg.groups || []) as OGroup[]; srcPres = jg.srcPres || null }
      // 11-26（v2-bugs）: 密度は待たない（後回しの要求。返ったら描く）。以前はここで待ち、ヒト v2 で密度が 900 秒を超えて返らず、行の後の要求（ノード・グラフ連動）と
      //   「Loading…」の表示が止まったままになった
      // 密度が来たら遺伝子の帯の高さ（TOP）が変わり行が下へずれるので、帯の場所は先に取っておく（空の密度。11-26: 煙試験 pin で、1 回目と 2 回目の右クリックの間に
      //   密度が届いて行がずれ、別の株を選んだ）
      if (jg.tooMany) gdens = { x0: Math.floor(view[0]), x1: Math.ceil(view[1]), nbin: 0, n: [], v: [], hasVar: false }
      if (jg.tooMany) void (async () => { try { const rd = await getJson(`/api/trav/genedensity?db=${encodeURIComponent(db)}&x0=${Math.floor(view[0])}&x1=${Math.ceil(view[1])}&nbin=400&minanch=${numOf('minanch', 50)}${gsetQ()}&pri=bg`); const jd = await rd.json(); if (my === loading && jd && !jd.error && Array.isArray(jd.n)) { gdens = jd; draw() } } catch { /* 密度は無くてもよい */ } })()
      // 11-12: 遺伝子の返事に機能喪失の目安（前計算）が載っていればそれを使い、/genelof を出さない
      if (genesAll.some(gn => (gn as any).lof)) { lof = new Map(genesAll.filter(gn => (gn as any).lof).map(gn => [gn.gid, (gn as any).lof])) }
      else if (genesAll.length && genesAll.length <= 20000) { const gids = [...new Set(genesAll.filter(gn => geneKind(gn) === 'cds').map(gn => gn.gid))]; if (gids.length) void (async () => { try { const rl = await fetchT('/api/trav/genelof', { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify({ db, gids, pri: 'bg' }), signal: navAC.signal }); const jl = await rl.json(); if (my !== loading || !jl || !jl.genes) return; lof = new Map(Object.entries(jl.genes).map(([k, v]) => [Number(k), v as any])); foldRelabel(); draw() } catch { /* 目安なので失敗は無視 */ } })() }
      if (Array.isArray(jg.stale) && jg.stale.length) { genesNote = (genesNote ? genesNote + '・' : '') + `索引が使えず遅い経路: ${jg.stale.join('・')}`; $('info').style.color = '#b9770e' }   // 11-26: 黙って遅くならないように
      if (genesNote) $('info').textContent += ' | ' + genesNote; else $('info').textContent += ` | 遺伝子 ${fmt(genes.length)}${genes.length < genesAll.length ? `（写し ${fmt(genesAll.length - genes.length)} を除く）` : ''}`
    }
    if (colsP) {   // 錨の列（開けない範囲では取りに行かない）: まずブロックの段を描いてから取りに行く（ブロックの段でも 2 Mb 以下なら読み、欠失の切れ目に使う）
      draw()
      const rc = await colsP
      if (my !== loading) return
      const jc = await rc.json(); if (my !== loading) return
      if (jc.tooBig) { colsScan = { ntok: jc.ntok, max: jc.max, nrows: colsScan?.nrows ?? 0 }; colsNote = `Anchors: ${colsWhy()}` }   // 古い backend（colsScan を返さない）はここで初めて分かる
      else if (jc.error) { colsFail = `開けません（${jc.error}）`; colsNote = `Anchors: ${colsFail}` }
      else { const rc2: ColRow[] = (jc.rows as any[]).map(r => ({ ...r, pres: u8(r.pres), cls: u8(r.cls), ins: u16(r.ins), frq: r.frq ? u8(r.frq) : new Uint8Array(0), bpc: r.bpc ? u32(r.bpc) : new Uint32Array(0) })); cols = { x0: jc.x0, x1: jc.x1, ncol: jc.ncol, ntok: jc.ntok, nleaf: jc.nleaf, nanch: u16(jc.cols.nanch), ncls: u8(jc.cols.ncls), nrow: u16(jc.cols.nrow), major: u16(jc.cols.major), rows: rc2, byId: new Map(rc2.map(r => [r.id, r])) }; cols.majIns = majInsOf(cols) }
      $('info').textContent = (colsNote ? colsNote : `錨の列 ${fmt(jc.ncol)} 列（トークン ${fmt(jc.nread)}・${fmt(jc.ms)} ms）`) + ' | ' + $('info').textContent
      if (cols && ($('order') as HTMLSelectElement).value === 'tree') { if (cnvP) { await Promise.race([cnvP, new Promise(r => setTimeout(r, 3000))]); if (my !== loading) return } hapOrder = treeOrder() }   // 木を錨の列（アレル）で作り直す（12-21: 欠失の判定に .cnv を待つ）
    }
    updateBase()
    await loadIns(my); if (my !== loading) return; if (insNote) $('info').textContent += ' | ' + insNote
    const syncOn = ($('sync') as HTMLInputElement).checked, hideOn = ($('gfilter') as HTMLInputElement).checked && !!root && (view[1] - view[0] < 0.98 * (root.R - 1)); const fromGraph = !!graphView && graphView[0] === view[0] && graphView[1] === view[1]; const fitNow = userMoved && (explicitFit || (!fromGraph && ($('gfit') as HTMLInputElement).checked)); userMoved = false; explicitFit = false; graphView = null   /* 全体を見ているときは絞らない。寄せるのは「グラフを寄せる」か、場所を選んだとき（11-05） */
    if (cb.onRange && !syncOn && !hideOn && fitNow && earlyFit) { rangeMode = 'none' }   // 11-28: 上で寄せ済み
    else if (cb.onRange && !syncOn && !hideOn && fitNow) {   // 塗らず絞らずに寄せるだけ
      const rn = await getJson(`/api/trav/nodes?db=${encodeURIComponent(db)}&x0=${Math.floor(view[0])}&x1=${Math.ceil(view[1])}&max=1500`); if (my !== loading) return
      const jn = await rn.json(); if (my !== loading) return; rangeMode = 'none'; cb.onRange({ names: [], colors: null, fit: false, hide: false, direct: true, fitNames: (jn.names || []) as string[] })
    } else if (cb.onRange && (syncOn || hideOn)) {
      // 塗り分けは常に「グラフに見えているノード」を座標に引く（葉・錨でない葉・スーパーノードのどれでも）。範囲のノード集合は、非表示（絞る）と寄せる先にだけ使う
      let setNames: string[] | null = null; let fitNames: string[] | undefined
      if (fitNow && !(earlyFit && !hideOn)) {   // 寄せる先: 範囲全体から座標で等間隔に標本した錨（範囲のノード集合は株ごと・位置順で先頭に偏り、広い範囲では最初のブロック付近だけに寄っていた）
        const rn = await getJson(`/api/trav/nodes?db=${encodeURIComponent(db)}&x0=${Math.floor(view[0])}&x1=${Math.ceil(view[1])}&max=1500`); if (my !== loading) return
        const jn = await rn.json(); if (my !== loading) return; fitNames = (jn.names || []) as string[]
      }
      if (hideOn) {
        const rf = await getJson(`/api/trav/nodeset?db=${encodeURIComponent(db)}&x0=${Math.floor(view[0])}&x1=${Math.ceil(view[1])}&minanch=${numOf('minanch', 50)}&max=150000`)
        if (my !== loading) return
        const jf = await rf.json(); if (my !== loading) return; if (!(jf.tooBig || jf.error || jf.truncated)) setNames = jf.names as string[]; else if (hideOn) $('info').textContent += ` | グラフを絞る: ${jf.error || `範囲が広すぎるので絞らない（ノード ${fmt(jf.n ?? 0)} 個以上。塗り分けだけ）`}`   /* 11-05: 打ち切った集合で絞ると範囲の先頭だけが残り、残りが消えた（fly16 の chrX 全体） */
      }
      // 絞り（非表示）と塗り分けは別の通り道（10-28: 絞ると塗りが消え、塩基の段の見える範囲を送ると絞りが外れて上の層に戻っていた）
      if (hideOn && setNames) { rangeMode = 'set'; cb.onRange({ names: setNames, colors: null, fit: false, hide: true, fitNames }); await rangeByLocate(my, undefined, navAC.signal) }
      else { rangeMode = 'locate'; cb.onRange({ names: [], colors: null, fit: false, hide: true }); await rangeByLocate(my, fitNames, navAC.signal) }   // hide＋空＝絞りを外す
    } else if (cb.onRange) { rangeMode = 'none'; cb.onRange(null) }
  } catch (e) { showErr('range', e) }
  $('busy').style.display = 'none'; draw(); if (my === loading) void refreshOverview()   // 山の「表示中」を今の範囲に合わせる（座標は覚えてあるので問い合わせは新しい名前だけ）
  // 塩基の段を自動で開くのは、絞り・塗りを送り終えてから（10-28: 途中で開くと loading が進み、範囲の読み込みが絞りを送らずに抜けて、共有 URL の復元で絞り込みが外れた）
  if (my !== loading) return
  if (baseAutoState && !($('base') as HTMLButtonElement).disabled) { baseAutoState = false; const md = pendingMode; setTimeout(() => { pendingMode = md; $('base').click() }, 0) }
  if (stageWant) { const md = stageWant; stageWant = null; if (!base && !($('base') as HTMLButtonElement).disabled) { setTimeout(() => { pendingMode = md; $('base').click() }, 0); return } stageNote = `${md === 'base' ? 'Bases' : 'Nodes'} レベルは開けない: ${rungWhy(md) ?? ''}` }   // 地点の一覧の「開く段」（11-16）
  if (restoreRung === 'node' || restoreRung === 'base') { const r = restoreRung; restoreRung = null; if (!base && !($('base') as HTMLButtonElement).disabled) { setTimeout(() => { pendingMode = r as 'node' | 'base'; $('base').click() }, 0); return } }   // 戻る: ノード段・塩基段だった所へ
  if ((PARAMS.get('go') || PARAMS.get('list')) && !goAuto) { goAuto = true; const gq = PARAMS.get('go'), lq = PARAMS.get('list'); setTimeout(() => { if (lq) wlLoad(lq.split(';').join('\n'), 'URL'); else if (gq) void goTarget(gq) }, 0) }   // URL で地点へ（11-16）
  // 11-23: URL で道筋のパネルまで開く（?route=<コンティグ名>&rax=ref|cons|hap:<株>、株単位は ?rhap=<株>）。go があれば移った後の窓で
  //   11-23: route=<コンティグ> はその株を X にしてコンティグを強調。rax=ref|cons|hap:<株>（Y）、rwin=0＝コンティグ全体、rgap=<bp>＝まとめる差
  if (!routeAuto && (PARAMS.get('route') || PARAMS.get('rhap')) && root && (!PARAMS.get('go') || view[0] > 0 || view[1] < root.R - 1)) { routeAuto = true; const rp = PARAMS.get('route'), rh = PARAMS.get('rhap'), ra = PARAMS.get('rax') || undefined; routeWin = PARAMS.get('rwin') !== '0'; if (Number(PARAMS.get('rgap')) > 0) routeGap = Number(PARAMS.get('rgap')); setTimeout(() => { if (rh) void openHapRoute(rh === 'cons' ? CONS_X : rh, ra); else if (rp) void openRoute(rp, ra) }, 0) }
  if (PARAMS.get('base') === '1' && !baseAuto && !($('base') as HTMLButtonElement).disabled) { baseAuto = true; setTimeout(() => $('base').click(), 0) }   // URL で塩基 MSA まで開く（撮影・再現用）
  // 11-17: 葉が軽ければノード段へ自動で降りるのはやめた（錨の列の段で見ていても範囲を読むたびに勝手に切り替わった）。段は操作したときだけ変わる
  // 11-22: 戻した。ただし「狭めて閾値を越えた時」だけ降りる（閾値の内側で動かしても、浅くした段のままにする）。閾値は計測から（notes: 葉 600・25 kb で
  //   全ゲノム v1 の応答が warm 約 1 秒・cold 2〜5 秒）。リードの標本が離れた id の範囲を丸ごと読んでいた不具合（31〜113 秒）を直したのが前提
  const elig = autoNodeOk(); const was = autoPrevElig; autoPrevElig = elig
  if (elig && !was && !base && !navNoAuto && rungSel() === 'auto' && !walkMode && !($('base') as HTMLButtonElement).disabled) setTimeout(() => { if (!base && autoNodeOk()) { pendingMode = 'node'; $('base').click() } }, 0)
}
let autoPrevElig = false
function autoNodeOk(): boolean { if (!root || !cols || cols.nleaf == null) return false; const bp = bpOfX(view[1] + 1) - bpOfX(view[0]); return cols.nleaf <= NODE_AUTO && bp <= NODE_AUTO_BP && !rungWhy('node') }

// 塗り分け: 主画面に見えているノード（≤5,000）の座標を引き（葉＝錨の x、錨でない葉＝直前の錨の x、スーパーノード＝子孫の bp 多数派）、表示範囲の中をブロックの色、外を薄灰に。
// 見えているノードが 0 のとき（タイル読み込み中）は前の塗りを保つ。fitNames があればそこへ寄せる
// ---- 見えているノードの座標（11-05）: 名前 → 座標の結果を覚えておき、グラフを動かすたびに新しく見えた名前だけを問い合わせる ----
type LocNode = { name: string; x: number; kind: number; frac?: number; xmin?: number; xmax?: number; bp?: number }
const locCache = new Map<string, LocNode>(); let locHasFill = false
// 11-12: 問い合わせ中の名前（名前 → その要求の Promise）。全体図の山（refreshOverview）とグラフ連動（rangeByLocate）が同じ名前を同時に投げ、
//   サーバの 1 本の列に同じ計算が 2 本積まれていた。問い合わせ中の名前は投げずにその返事を待つ
const locInflight = new Map<string, Promise<void>>()
// 11-12: グラフの /nodes に合意座標が載っていれば（<db>.tiledx）、問い合わせずに覚える。locate はそれが無い名前だけ
function prefillLoc(vis?: { name: string; loc?: { x: number; kind: number; frac?: number; xmin?: number; xmax?: number } }[]) {
  const v = vis ?? cb.getVisibleLocs?.() ?? cb.getVisibleNodes?.() ?? []; for (const n of v) if (n.loc && !locCache.has(n.name)) { locCache.set(n.name, { name: n.name, ...n.loc }); if (n.loc.kind === 6) locHasFill = true }
}
// グラフを動かすたびの問い合わせは、次に動かした時点で取り消す（サーバも実行中の計算を止める）。検索・名前で開くなどの 1 回きりの問い合わせは取り消さない
let locAC = new AbortController()
async function locateMany(names: string[], signal?: AbortSignal): Promise<{ nodes: LocNode[]; hasFill: boolean } | null> {
  const tried = new Set<string>()   // この呼び出しで自分が問い合わせた名前（時間切れで埋まらなくても、この呼び出しの中では引き直さない）
  for (let round = 0; round < 2; round++) {   // 2 回目: 待っていた他人の要求が取り消されて埋まらなかった名前を自分で引き直す
    const need: string[] = []; const waits = new Set<Promise<void>>()
    for (const n of names) { if (locCache.has(n) || tried.has(n)) continue; const p = locInflight.get(n); if (p) waits.add(p); else need.push(n) }
    if (need.length) {
      if (locCache.size + need.length > 400000) locCache.clear()
      const batch = need.slice(0, 120000); for (const n of batch) tried.add(n)
      let p: Promise<void> | null = null
      p = (async () => {
        try {
          const r = await fetchT('/api/trav/locate', { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify({ db, names: batch }), signal }); const j = await r.json()
          for (const n of (j.nodes || []) as LocNode[]) if (n.kind !== -3) locCache.set(n.name, n); if (j.hasFill != null) locHasFill = !!j.hasFill   // −3＝サーバの時間切れ（覚えず、次に引き直す）
        } catch { /* 取り消し・失敗: 名前は埋まらないまま（次に引き直す） */ }
        finally { for (const n of batch) if (locInflight.get(n) === p) locInflight.delete(n) }
      })()
      for (const n of batch) locInflight.set(n, p); waits.add(p)
    }
    if (!waits.size) break
    await Promise.all(waits)
    if (signal?.aborted) return null
    if (names.every(n => locCache.has(n) || tried.has(n))) break
  }
  return { nodes: names.map(n => locCache.get(n) ?? { name: n, x: -1, kind: -1 }), hasFill: locHasFill }
}
// ---- 全体図（travOverview.ts）----
// 状態の文（11-10 から道具の行の右端の 1 行。長いと省略されるので、全文はホバーで）
{ const ie = $('info'); new MutationObserver(() => { ie.title = ie.textContent || '' }).observe(ie, { childList: true, characterData: true, subtree: true }) }
let lastPeaks: OvPeak[] = []
let lastPts: OvPoint[] = []   // グラフに見えているノードの合意座標（全体図の点。ブロック・錨の列のホバーでグラフを光らせるのに使う）
const ovw: OverviewHandle = mountOverview($('ovw'), LAB, {
  R: () => root ? root.R : 1, bpOfX, xOfBp,
  totalBp: () => root && root.atoms.length ? atomCum[atomCum.length - 1] + root.atoms[root.atoms.length - 1].bp : 1,
  labelOf: chromLabel, view: () => view,
  stripe: () => base ? [] : blocks.map(b => ({ x0: b.x0, x1: b.x1, color: `hsl(${hue(b.id)}, 70%, 46%)` })),
  onGo: (x0, x1, fit) => goRange(x0, x1, fit),
  onGoPeak: q => goPeakQ(q),
  onHoverPeak: q => cb.onPeakHover?.(q ? q.letter : null, q ? q.names : null),
  target: () => { if (base) return null; const r = cv.getBoundingClientRect(); return r.width ? [r.left + LAB, r.left + LAB + wPx()] : null },
  onShown: () => draw(),   // 11-29: 畳んだ全体図からは線を引かない（以前は見えない 3 px の帯の枠から黒線が残った）
}, () => { void refreshOverview() })
// 11-25: 張り（子孫の座標の xmin–xmax）が中身より桁で広いスーパーノード。逆位などの接合部の片は両側の座標を持ち、数百 bp で間の 0.8 Mb を張る
//   （全ゲノム v1 の chr7:5.88/6.80 Mb の S68903099 は 222 bp で x 27,425,288–27,452,100）。判定: 塩基が分かれば張りの合意 bp が自分の 20 倍（かつ 20 kb）超。
//   グラフの /nodes から来た座標（bp なし）では frac（最大の 1,000 錨の桶の bp の割合）で: 張りが 4,000 錨を超えるのに半分以上が 1 つの桶にある
function sparseSpan(n: { xmin?: number; xmax?: number; bp?: number; frac?: number }): boolean {
  if (n.xmin == null || n.xmax == null) return false
  if (n.bp != null) return bpOfX(n.xmax + 1) - bpOfX(n.xmin) > Math.max(20 * n.bp, 20e3)
  return (n.frac ?? 0) >= 0.5 && n.xmax - n.xmin > 4000
}
// 全体図の山を引き直す。見えているノードを座標に引き、山（文字つき）を全体図とグラフ側の札（onPeaks）に送る
let ovReq = 0
async function refreshOverview(signal?: AbortSignal): Promise<OvPeak[]> {
  if (!root || !cb.getVisibleNodes) return []
  const my = ++ovReq; const vis = cb.getVisibleNodes(); if (!vis.length) { lastPeaks = []; ovw.setPoints([], [], 'グラフに見えているノードが無い'); cb.onPeaks?.(null); return [] }
  prefillLoc(); prefillLoc(vis); const j = await locateMany(vis.map(v => v.name), signal); if (!j || my !== ovReq) return lastPeaks
  const vp = ovw.centerWeighted() && cb.getGraphViewport ? cb.getGraphViewport() : null
  const cx = vp ? (vp.x1 + vp.x2) / 2 : 0, cy = vp ? (vp.y1 + vp.y2) / 2 : 0, hw = vp ? Math.max(1e-12, (vp.x2 - vp.x1) / 2) : 1, hh = vp ? Math.max(1e-12, (vp.y2 - vp.y1) / 2) : 1
  const pts: OvPoint[] = []; let nNo = 0, nWide = 0
  j.nodes.forEach((n, i) => {
    if (n.x < 0) { nNo++; return }
    // スーパーノードは子孫の座標の張り（xmin–xmax）の区間として数える（11-05: 多数派が過半でないものを除いていたら、全体表示（layer 0）で 835 個中 673 個が落ち、
    //   残りの疎な点で染色体が数十の山に割れた）。張りが全長の 2% を超えるもの（染色体をまたぐなど）だけ除く
    let a: number | undefined, b: number | undefined, x = n.x
    if (n.kind === -2 && n.xmin != null && n.xmax != null && n.xmax >= n.xmin) { if (n.xmax - n.xmin > 0.02 * root!.R) { nWide++; return }
      // 11-25: 張りが自分の塩基より桁で広いスーパーノード（逆位などの接合部: 両側の座標を持つ数百 bp の片が、間の 0.8 Mb を張る。全ゲノム v1 の chr7:5.88/6.80 Mb の
      //   S68903099 は 222 bp で x 27,425,288–27,452,100）は区間として数えない。区間にすると、その間のどのブロックのホバーでも同じ小さな接合部が光り、山も広がった。
      //   その場合は端の 2 点（多数派の座標と、もう一方の端）を点として数える
      const sparse = sparseSpan(n)
      if (sparse) { const o = Math.abs(n.x - n.xmin) <= Math.abs(n.x - n.xmax) ? n.xmax : n.xmin; const v = vis[i]; pts.push({ x: o, w: (vp ? Math.exp(-2 * (((v.x - cx) / hw) ** 2 + ((v.y - cy) / hh) ** 2)) : 1) * 0.5, name: n.name, wx: v.x, wy: v.y }) }
      else { a = n.xmin; b = n.xmax; if ((n.frac ?? 1) < 0.5) x = Math.round((a + b) / 2) } }
    const v = vis[i]; const w = vp ? Math.exp(-2 * (((v.x - cx) / hw) ** 2 + ((v.y - cy) / hh) ** 2)) : 1
    pts.push({ x, a, b, w, name: n.name, wx: v.x, wy: v.y })
  })
  const peaks = computePeaks(pts, root.R, chromLabel, view, x => { const b = bandAt(x); return b ? bands.indexOf(b) : -1 }, peakTag); lastPeaks = peaks
  const lettered = peaks.filter(p => p.letter).sort((a, b) => a.xm - b.xm)
  const note = `見えている ${fmt(vis.length)}・山 ${lettered.length}${peaks.length > lettered.length ? `（ほか小さな ${peaks.length - lettered.length}）` : ''}${nNo ? `・座標なし ${fmt(nNo)}` : ''}${nWide ? `・張りが広い ${fmt(nWide)}` : ''}`
  lastPts = pts; ovw.setPoints(pts, peaks, note); cb.onPeaks?.(lettered.length ? lettered : null)
  return peaks
}
// 山へ（全体図・札のクリック）: パネルは山の範囲へ（グラフの範囲の寄せはしない）。グラフは App が山の塊の外接箱に寄せる（11-05: 全体を見ているとき札をクリックしても
//   グラフが全体のまま、絞り込みで他が消えるだけだった）
function goPeakQ(q: OvPeak) {   // 余白は山の染色体の中に留める（11-05: 5% の余白で隣の chr4 まで開いた）
  if (!root) return; const pad = Math.max(50, Math.round((q.x1 - q.x0) * 0.05)); const b0 = bandAt(q.x0), b1 = bandAt(q.x1)
  goRange(Math.max(b0 ? b0.x0 : 0, q.x0 - pad), Math.min(b1 ? b1.x1 : root.R - 1, q.x1 + pad), false); cb.onPeakPicked?.(q) }
// 全体図・札からの移動。fit＝グラフをその範囲に寄せる（帯のドラッグ・クリックは寄せる。山・印は既にグラフに見えている所なので寄せない）
function goRange(x0: number, x1: number, fit: boolean) {
  if (!root) return; if (base) { base = null; $('basegrp').style.display = 'none'; $('bscroll').style.display = 'none' }
  if (x1 - x0 < 50) { const x = (x0 + x1) / 2; const a = root.atoms[atomAt(x)]; x0 = Math.max(a.x0, x - 3000); x1 = Math.min(a.x1, x + 3000); setLocated([Math.round(x)]) } else setLocated([])
  pushHist(); view = [Math.max(0, Math.floor(x0)), Math.min(root.R - 1, Math.ceil(x1))]; userMoved = true; explicitFit = fit; graphView = fit ? null : [view[0], view[1]]; loadRange()
}
async function rangeByLocate(my: number, fitNames?: string[], signal?: AbortSignal) {
  if (!cb.onRange || !root) return
  const names = cb.getVisibleNames ? cb.getVisibleNames() : []
  if (!names.length) { if (fitNames) cb.onRange({ names: [], colors: [], fit: false, hide: false, direct: true, fitNames }); return }
  prefillLoc(); const j = await locateMany(names.slice(0, 120000), signal)
  if (!j || my !== loading) return
  // スーパーノード（kind −2）は、多数派の座標が範囲の外でも、子孫の座標の張り（xmin–xmax）が範囲に掛かれば、範囲に寄せた座標の色で塗る
  // （10-28: 範囲の祖先として絞り込みに入るのに、多数派が隣の区間にあるだけで 4 割が灰になった。ecoli 原子 149–155）
  const nodes0 = (j.nodes || []) as { name: string; x: number; kind: number; xmin?: number; xmax?: number; bp?: number }[]
  // 11-25: 張りが自分の塩基より桁で広い（接合部の）スーパーノードは寄せない（refreshOverview と同じ判定）
  const nodes = nodes0.map(n => (n.kind === -2 && n.x >= 0 && (n.x < view[0] || n.x > view[1]) && n.xmin != null && n.xmax != null && n.xmin <= view[1] && n.xmax >= view[0] && !sparseSpan(n)) ? { ...n, x: Math.max(view[0], Math.min(view[1], n.x)) } : n)
  const inR = nodes.filter(n => n.x >= view[0] && n.x <= view[1]); const withX = nodes.filter(n => n.x >= 0).length
  $('info').textContent = $('info').textContent.replace(/ \| グラフ連動:[^|]*$/, '') + ` | グラフ連動: 見えている ${fmt(nodes.length)}（座標あり ${fmt(withX)}、範囲内 ${fmt(inR.length)}${!j.hasFill ? '、錨でない葉は座標なし' : ''}）`
  cb.onRange({ names: inR.map(n => n.name), colors: inR.map(n => hslToInt(hue(blockAt(n.x)), 70, 46)), fit: false, hide: false, direct: true, fitNames })
}
// ---- コンティグの道筋（11-22）: 片のクリックで横のパネルに（contigRouteView.ts）。リボンのトグルと一緒に開閉する ----
let routePn: string | null = null, routeReq = 0, routeAxis = 'ref', routeHap: string | null = null, routeAuto = false, routeWin = true, routeGap = 2000, routeHl: string | null = null
function closeRoute() { routePn = null; routeHap = null; routeHl = null; routeReq++; const el = $('route'); el.style.display = 'none'; el.innerHTML = '' }
// 差分の位置: 列の参照位置＝rb + so[ri]（塩基段の注釈と同じ。0 始まり → 1 始まりに）。参照の塩基があるのに位置の無い列は直前から数え、塩基の無い列は直前の位置
function refPosCols(m: BubbleMsaResp, rs: string): Float64Array {
  const n = m.cols!.length; const pos = new Float64Array(n); let last = NaN
  for (let i = 0; i < n; i++) { const c = m.cols![i] as any; const ch = rs[i]; let p = NaN
    if (c.kind === 'base' && c.rb != null && c.ri != null && Array.isArray(c.so) && c.so[c.ri] != null && c.so[c.ri] >= 0) p = c.rb + c.so[c.ri] + 1
    if (!Number.isFinite(p) && ch && ch !== '-' && ch !== '.' && Number.isFinite(last)) p = last + 1
    if (Number.isFinite(p) && ch && ch !== '-' && ch !== '.') last = p
    pos[i] = Number.isFinite(p) ? p : last }
  return pos
}
/** 差分（11-23）: 相手＝参照（参照の行）・ほかの株（その株の行。位置はその株のコンティグ上の位置）・合意座標（窓の全株の行の列ごとの多数派をつないだ配列） */
/** 葉（グラフの最小の片）が多すぎて塩基の MSA を作れないときの断り（rel-fixes）。前もって数える要求はしない（ユーザの判断）。断られたら、何が多すぎるかと次の手を短く */
function tooManyLeaves(m: any): { error: string; tooMany: true } | null {
  if (!m || m.maxLeaves == null || m.leaves == null) return null
  const ja = docsLang() === 'ja'
  return { tooMany: true, error: ja
    ? `比べられない: この範囲はグラフの片が ${fmt(m.leaves)} 個あり、一度に比べられる ${fmt(m.maxLeaves)} 個を超える。短い区間の行で押すか、Linear で拡大してから押す`
    : `Cannot compare: this range has ${fmt(m.leaves)} graph pieces, more than the ${fmt(m.maxLeaves)} that can be compared at once. Use a shorter row, or zoom in on Linear and try again` }
}
/** 差分の範囲の広さ（合意座標の bp）。表のボタンの可否（contigRouteView の diffSpan）と同じ式 */
const diffSpanBp = (x0: number, x1: number) => bpOfX(x1 + 1) - bpOfX(x0)
async function routeDiff(x0: number, x1: number, pids: number[], axis: { kind: string; hid: number; label: string }) {
  if (!root) return { error: '読み込み中' }
  const bp = diffSpanBp(x0, x1); if (bp > DIFF_MAX_BP) return { error: `範囲 ${fmtbp(bp)} は広すぎます（${fmtbp(DIFF_MAX_BP)} 以下）` }
  const rc = await getJson(`/api/trav/cols?db=${encodeURIComponent(db)}&x0=${Math.floor(x0)}&x1=${Math.ceil(x1)}&ncol=200&minanch=10`); const jc = await rc.json()
  if (jc.tooBig || jc.error || !Array.isArray(jc.rows)) return { error: jc.error || (jc.tooBig ? '範囲が広すぎます' : '応答が空（取り消された）') }
  const okRows = (jc.rows as any[]).filter(r => r.tw0 >= 0)
  const pick = (f: (r: any) => boolean) => okRows.filter(f).sort((a, b) => (b.tw1 - b.tw0) - (a.tw1 - a.tw0))[0]
  const alt = pick(r => pids.includes(r.pid)); if (!alt) return { error: 'この範囲をこのコンティグが通らない' }
  const dirOf = (r: any) => (cdirOf(r.pid) ?? r.dir) >= 0 ? 1 : -1
  const xw: [number, number] = [Math.floor(x0), Math.ceil(x1)]
  if (axis.kind === 'cons') {   // 多数派の配列: 窓を通る全株の行（各株の最長の通過 1 本）で MSA を作り、列ごとに最も多い文字（欠け「-」も 1 つの文字）をつなぐ
    const byHap = new Map<number, any>(); for (const r of okRows) { const q = byHap.get(r.hid); if (!q || (r.tw1 - r.tw0) > (q.tw1 - q.tw0)) byHap.set(r.hid, r) }
    if (byHap.get(alt.hid) !== alt) byHap.set(-999, alt)
    const ranges = [...byHap.values()].map(r => [r.pid, r.tw0, r.tw1 + 1, dirOf(r)])
    const m = await fetchBubbleMsaRanges(db, ranges, '多数派', 0, 0, 3000, undefined, xw)
    { const tm = tooManyLeaves(m); if (tm) return tm }
    if (m.error || !m.rows || !m.cols) return { error: m.error || '配列が取れない' }
    const ar = m.rows.find(r => (r as any).pi === alt.pid) ?? m.rows.find(r => r.label.startsWith(root!.haps[alt.hid].hap)) ?? m.rows[0]   // pi＝distill のパス番号（＝.trav の pid）
    const n = m.cols.length; let maj = ''; const cnt = new Map<string, number>()
    for (let i = 0; i < n; i++) { cnt.clear(); for (const r of m.rows) { if ((r as any).read) continue; const ch = (r.seq[i] || '.').toUpperCase(); if (ch === '.' || ch === '~') continue; cnt.set(ch, (cnt.get(ch) || 0) + 1) }
      let best = '.', bn = 0; for (const [ch, c] of cnt) if (c > bn) { bn = c; best = ch } maj += best }
    // 位置: 多数派の配列の中の何塩基目か（窓の始まりから。実在の配列ではないので座標系は無い）
    const pos = new Float64Array(n); let k = 0; for (let i = 0; i < n; i++) { if (maj[i] !== '-' && maj[i] !== '.') k++; pos[i] = Math.max(1, k) }
    return { ...diffEvents(maj, ar.seq, pos), cols: n, note: '多数派の配列（実在の配列ではない）と比べる。位置は窓の始まりからの塩基の数' }
  }
  const part = pick(r => r.hid === axis.hid); if (!part) return { error: `この範囲を ${axis.label} が通らない` }
  const m = await fetchBubbleMsaRanges(db, [[part.pid, part.tw0, part.tw1 + 1, dirOf(part)], [alt.pid, alt.tw0, alt.tw1 + 1, dirOf(alt)]], '差分', 0, 0, 3000, undefined, xw)
  { const tm = tooManyLeaves(m); if (tm) return tm }
  if (m.error || !m.rows || m.rows.length < 2) return { error: m.error || '配列が取れない' }
  if (axis.kind === 'ref') { const rr = m.rows.find(r => (r as any).isref) ?? m.rows[0]; const ar = m.rows.find(r => r !== rr)!; return { ...diffEvents(rr.seq, ar.seq, refPosCols(m, rr.seq)), cols: m.cols!.length } }
  // ほかの株: 相手の行の塩基を数えて、相手のコンティグ上の位置にする（窓の端のトークンの位置は /trav/pathbp で bp の精度）
  const pr = m.rows.find(r => (r as any).pi === part.pid) ?? m.rows[0]; const ar = m.rows.find(r => r !== pr)!
  let start = NaN; try { const j = await (await fetchT('/api/trav/pathbp', { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify({ db, items: [[part.pid, part.tw0], [part.pid, part.tw1]], x0: xw[0], x1: xw[1] }) })).json()
    const it = j && Array.isArray(j.items) ? j.items : null   // 応答は { items: [{ bp, len, exact }] }
    if (it && it[0] && it[0].bp >= 0) start = dirOf(part) >= 0 ? it[0].bp + 1 : (it[1] && it[1].bp >= 0 ? it[1].bp + it[1].len : NaN) } catch { /* */ }
  const n = m.cols!.length; const pos = new Float64Array(n); const step = dirOf(part) >= 0 ? 1 : -1; let k = -1
  for (let i = 0; i < n; i++) { const ch = pr.seq[i]; if (ch && ch !== '-' && ch !== '.' && ch !== '~') k++; pos[i] = Number.isFinite(start) ? start + step * Math.max(0, k) : NaN }
  return { ...diffEvents(pr.seq, ar.seq, pos), cols: n }
}
// 道筋の X・Y で選べる株（11-23）: 今の窓の行に出ている株（参照を先頭に）。X の株は必ず入れる
const CONS_X = '__cons'   // X axis の Consensus
function routeHaps(extra?: string | null): string[] {
  if (!root) return []; const rh = (root as any).refHap as string | null; const seen = new Set<number>(); for (const r of rows) seen.add(r.hid)
  // 11-23: Linear の行の順（系統樹の順）。参照は呼び手が先頭に置く
  const ord = hapOrder.length ? hapOrder : root.haps.map(h => h.hid)
  const out = ord.filter(h => seen.has(h)).map(h => root!.haps[h].hap); if (extra && extra !== CONS_X && !out.includes(extra)) out.push(extra)
  if (rh) { const i = out.indexOf(rh); if (i > 0) { out.splice(i, 1); out.unshift(rh) } }
  return out
}
function routeCtx() {
  const reopen = () => { if (routeHap) void openHapRoute(routeHap) }
  return {
    close: closeRoute, win: routeWin, gap: routeGap, unitHap: routeHap, hl: routeHl, refHap: (root as any)?.refHap ?? null,
    setWin: (w: boolean) => { routeWin = w; reopen() }, setGap: (g: number) => { routeGap = g; reopen() },
    haps: routeHaps(routeHap), axis: routeAxis,
    setAxis: (a: string) => { routeAxis = a; reopen() },
    setUnit: (u: string | null) => { if (u) { if (routeHl && !routeHl.startsWith(u + '#')) routeHl = null; void openHapRoute(u) } },
    refLabel: (x: number) => refPos(x),
    goX: (x0: number, x1: number) => { if (!root) return; const pad = Math.max(2, Math.round((x1 - x0) * 0.05)); pushHist(); view = [Math.max(0, x0 - pad), Math.min(root.R - 1, x1 + pad)]; userMoved = true; draw(); loadRange() },
    diff: (x0: number, x1: number, pids: number[], axis: any) => routeDiff(x0, x1, pids, axis),
    diffSpan: diffSpanBp,
    // 11-26（段階 4）: 表の「比べる」→ 比較の枠 A・B に両側の区間を置き、向きを決めて結果の窓を開く（App が cmp.run を見て開く）
    compare: (a: CRSide, b: CRSide, orient: 'fwd' | 'rcB') => {
      const iv = (x: CRSide) => ({ kind: 'interval' as const, hap: x.hap || x.path.split('#').slice(0, 2).join('#'), path: x.path, pid: x.pid, start: x.start, end: x.end, origin: 'route' as const })
      selStore.setCmpOpt({ orient }); selStore.runCompare(iv(a), iv(b))
    },
  }
}
// 道筋の参照の窓（11-23）: go で参照の座標へ移ったまま範囲を動かしていなければ、その参照の区間（chr8:6,000,000-12,500,000）を渡す。
//   動かした後はサーバが Linear の窓から参照の区間を 1 つ見積もる
let goRef: { chrom: string; start: number; end: number; v0: number; v1: number } | null = null
function pairUrl(tgt: string): string {
  const rr = goRef && goRef.v0 === view[0] && goRef.v1 === view[1] ? `&rchrom=${encodeURIComponent(goRef.chrom)}&rs=${goRef.start}&re=${goRef.end}` : ''
  return `/api/trav/pair?db=${encodeURIComponent(db)}&tgt=${encodeURIComponent(tgt)}&par=${encodeURIComponent(routeAxis)}&x0=${Math.floor(view[0])}&x1=${Math.ceil(view[1])}&gap=${routeGap}${routeWin ? '&win=1' : ''}${rr}` }
/** 片のクリック（11-23 改）: そのコンティグの株を X にして開き、そのコンティグを強調する */
async function openRoute(pn: string, axis?: string) {
  const hap = root ? (root.haps.map(h => h.hap).filter(h => pn.startsWith(h + '#')).sort((a, b) => b.length - a.length)[0] ?? null) : null
  if (!hap) { const el = $('route'); el.style.display = 'block'; el.innerHTML = `<div class="cr-note">${pn.replace(/[<>&]/g, '')} の株が分からない</div>`; return }
  routeHl = pn; await openHapRoute(hap, axis); routePn = pn
}
/** X＝株（窓の中のコンティグ）、Y＝参照・合意座標・株。どれも同じ 2 本の対応（/api/trav/pair） */
async function openHapRoute(hap: string, axis?: string) {
  if (axis) routeAxis = axis.startsWith('path:') ? axis : axis
  glRef.gl?.hide()   // 12-11: 右のパネルは 1 つ（遺伝子の一覧とドットプロットを並べない）
  const el = $('route'); const my = ++routeReq; routeHap = hap; routePn = null; el.style.display = 'block'; el.innerHTML = `<div class="cr-head"><b>${(hap === CONS_X ? 'Consensus' : hap).replace(/[<>&]/g, '')}</b><span class="cr-muted">読み込み中…</span></div>`
  let d: PResp; try { const r = await getJson(pairUrl(hap === CONS_X ? 'cons' : 'hap:' + hap)); d = await r.json() } catch (e) { d = { error: String(e) } as any }
  if (my !== routeReq) return
  ;(window as any).__amipaRouteMs = d.ms
  renderPair(el, d, routeCtx() as any, hap === CONS_X ? 'Consensus' : hap, hap)
}
// ---- 段の行き来（10-30）: ブロック › 錨の列 › ノード › 塩基。↑ 浅く／深く ↓ と段の名前のクリック。ノード段は葉が NODE_AUTO 以下で自動で降りる。
// 浅くした範囲（navKey）では自動で降りない。表示範囲が変わったら段の選択（tv_rung）を自動に戻す
const RUNG_ORDER = ['blocks', 'cols', 'node', 'base'] as const; type Rung = typeof RUNG_ORDER[number]
const RUNG_NAME: Record<Rung, string> = { blocks: 'Blocks', cols: 'Anchors', node: 'Nodes', base: 'Bases' }
const RUNG_SHORT: Record<Rung, string> = { blocks: 'Blk', cols: 'Anc', node: 'Nod', base: 'Bas' }   // 幅が足りないとき（fitBar）
const NODE_AUTO = 600, NODE_AUTO_BP = 25_000, NODE_MAX = 15000   // NODE_AUTO・NODE_AUTO_BP＝ノード段へ自動で降りる上限（11-22 に計測から。葉 1,500 は 5 秒を超えた）。NODE_MAX は 12-11 に 3,000 → 6,000（下の CELL_MAX の計測）
// 12-15（linear-collapse-base）: NODE_MAX 6,000 → 15,000。株 × bp を 2,300 万前後に揃えて葉だけを増やすと（v2、MAPT の周り、株を選んで）、
//   葉 2,045 → 10,189 → 15,098 → 20,112 で最初の絵まで 1.6 → 1.9 → 2.1 → 2.4 s（CPU 等倍）、サーバ 0.5 → 0.6 → 0.8 → 0.9 s、applyBase は 0.6–0.7 s で変わらない。
//   GC 後のヒープ 131 → 237 → 251 → 323 MB、renderer の RSS の最大 0.8 → 1.0 → 1.1–1.3 → 1.4–1.5 GB。CPU 4 倍遅いと葉 15,098 で 5.0 s・20,112 で 6.0 s。
//   12-11 に受け入れた 2,500 万・葉 2,000（CPU 4 倍で 5.9 s、RSS 1.0–1.1 GB）を超えない所で 15,000 にした。サーバの葉の上限（routes/bubbleMsa.ts）は 20,000
// 株数 × 範囲の bp の上限（11-16）。葉の上限だけでは株数を見ないので、株が増えると同じ範囲でも重くなる。
//   実測（chr202122v2・全ゲノム、90 株、APOL1 の周り）: 100 kb で葉 1,855–2,478・サーバ 1.2 s・応答 30 MB・画面のヒープ +170 MB・開くまで 5.4 s。
//   応答 ≈ bp × (120 + 2 × 株) バイト、ヒープ ≈ 19 バイト／（株 × bp）。900 万 → 1,200 万を上限に
// 12-11（linear-limits）: 画面なし Chromium で画面側を測って 1,200 万 → 2,500 万（v2 の 464 株で約 54 kb）、葉 3,000 → 6,000。
//   画面側の手間は株 × bp にほぼ比例し、葉の数にはほとんど依らない。2,500 万前後で（CPU 等倍）applyBase 0.8 s・転送＋JSON の解釈 0.6 s、
//   GC 後のヒープ 140–160 MB、renderer の RSS の最大 1.0–1.1 GB（v1 90 株・葉 6,700・290 kb でも同程度）。CPU 4 倍遅いと applyBase 3.3 s。
//   描き直しは画面の大きさで決まり範囲の幅に依らない。数値と台本は functions/base-limit/（NOTES.md）
const CELL_MAX = 25e6
/** 表にある株だけ・選択した株だけで絞っているときはその株（遺伝子の一覧の数え方にも使う。畳みは見ない） */
function filterHidSet(): Set<number> | null { return root && (onlyAttr() || onlySel()) ? new Set(orderBase()) : null }
// 12-15（linear-collapse-base）: Collapse similar で畳んでいるときは、塩基段に送る株を行に出す株（各まとまりの代表と畳まれていない株）にする。
//   以前は見た目だけをまとめ、サーバには全株を頼み、上限（CELL_MAX）も全株で数えていた（v2 の 464 株で MAPT の全体が開けなかった）。
//   行に出す株（hapOrder）は orderBase() から作るので、表にある株だけ・選んだ株だけの絞り込みとの積になる。参照の株は畳まれていても足す（基準の行・VEP に使う。行には出さない）
const collapsedNow = () => !!root && ($('order') as HTMLSelectElement).value === 'tree' && [...groupOf.values()].some(g => g.length > 1)
/** 塩基段に送る株（null＝全株） */
function baseHidSet(): Set<number> | null {
  if (!root) return null
  if (collapsedNow()) { const s = new Set(hapOrder); const rh = (root as any).refHid as number | undefined; if (rh != null && rh >= 0 && orderBase().includes(rh)) s.add(rh); return s }
  return filterHidSet() }
function baseCells(): { H: number; bp: number; cells: number } {
  if (!root || !cols) return { H: 0, bp: 0, cells: 0 }; const keep = baseHidSet()
  const H = new Set(cols.rows.filter(r => r.tw0 >= 0 && (!keep || keep.has(r.hid))).map(r => r.hid)).size; const bp = Math.max(0, bpOfX(view[1] + 1) - bpOfX(view[0]))
  return { H, bp, cells: H * bp } }
const cellsWhy = () => { const c = baseCells(); return c.cells > CELL_MAX ? `株 × 範囲が上限を超えます（株 ${fmt(c.H)}。約 ${fmtbp(CELL_MAX / Math.max(1, c.H))} 以下に狭めるか、Haplotypes で株を絞るか、Order を Tree にして Collapse similar で似た株を畳むと開けます。畳むと代表の株だけを読みます）` : null }
let pendingMode: 'node' | 'base' = 'node', navKey = '', navNoAuto = false
const viewKey = () => `${db}|${Math.floor(view[0])}:${Math.ceil(view[1])}`
function curRung(): Rung { if (base) return base.mode === 'base' ? 'base' : 'node'; return (cols && wantCols()) ? 'cols' : 'blocks' }
function rungWhy(r: Rung): string | null {
  if (!root) return '読み込み中'; if (r === 'blocks' || base) return null
  { const w = colsWhy(); if (w) return w }   // Nodes・Bases も錨の列から開くので、同じ理由で開けない
  if (r === 'cols') return null
  if (!cols) return $('busy').style.display !== 'none' ? '読み込み中' : 'Anchors レベルを開ける範囲まで狭めてください'
  const bp = Math.max(0, bpOfX(view[1] + 1) - bpOfX(view[0]))
  if (cols.nleaf != null && cols.nleaf > NODE_MAX) return `範囲が広すぎます（ノード ${fmt(cols.nleaf)} 個。約 ${fmtbp(bp * NODE_MAX / cols.nleaf)} 以下で開けます。ノードの数は株を絞っても畳んでも減りません）`
  { const w = cellsWhy(); if (w) return w }
  if (!cols.rows.some(r2 => r2.tw0 >= 0)) return '範囲に通過がありません'
  return null
}
function pushHist() {   // 範囲を変える前に、今の範囲と段を履歴へ。塩基の段は閉じる（範囲が変わると古い窓のまま残った）
  hist.push({ v: [view[0], view[1]], r: curRung() }); if (hist.length > 200) hist.shift()
  if (base) { base = null; $('basegrp').style.display = 'none'; $('bscroll').style.display = 'none'; sendHover(null) }
}
// 道具の行の範囲の表示（11-25）。以前は合意座標の bp（全染色体を通した累積。例「1793.965–1794.781 Mb」）だけを出していて、参照のどこかが読めなかった。
//   参照の行（refTrav）を範囲で切り、染色体ごとに参照の位置の最小・最大と覆う長さを集める。主に覆う染色体の範囲と幅、合意座標での幅（錨の塩基の和）を出す
function fmtRefRange(lo: number, hi: number): string {
  const w = hi - lo
  if (w < 100e3) return `${fmt(Math.round(lo) + 1)}–${fmt(Math.round(hi))}`
  const d = w < 10e6 ? 3 : 2; return `${(lo / 1e6).toFixed(d)}–${(hi / 1e6).toFixed(d)} Mb`
}
function viewRangeText(): { text: string; title: string; short: string } {
  if (!root) return { text: '', title: '', short: '' }
  const v0 = view[0], v1 = view[1]; const full = v0 <= 0 && v1 >= root.R - 1
  const c0 = bpOfX(v0), c1 = bpOfX(v1 + 1); const cons = Math.max(0, c1 - c0)
  const leaf = cols?.nleaf != null && wantCols() ? `、葉 ${fmt(cols.nleaf)}` : ''
  const rh = ((root as any).refHap as string | null) ?? null; const refName = rh ? rh.split('#')[0] : '参照'
  const consLine = `横軸 x ${fmt(Math.floor(v0))}–${fmt(Math.ceil(v1))}、幅 ${fmtbp(cons)}（錨の塩基の和。参照に無い配列を含み、錨でない配列を含まない）`
  if (full) return { text: `All（横軸 ${fmtbp(cons)}）`, short: 'All', title: `全体を表示中。${consLine}` }
  const by = new Map<string, { lo: number; hi: number; cov: number }>()
  for (const t of refTrav) {
    if (t.x1 < v0 || t.x0 > v1 || t.bp0 == null || (t as any).fill) continue
    const a = Math.max(v0, t.x0), b = Math.min(v1, t.x1); const pa = refBpOfRow(t, a), pb = refBpOfRow(t, b); if (pa == null || pb == null) continue
    const nm = refRowName(t) || bandAt((a + b) / 2)?.name || '?'   // 11-27: 行の名前を先に（帯の名前は境目で隣の染色体になりうる）
    const lo = Math.min(pa, pb), hi = Math.max(pa, pb); const e = by.get(nm)
    if (e) { e.lo = Math.min(e.lo, lo); e.hi = Math.max(e.hi, hi); e.cov += hi - lo } else by.set(nm, { lo, hi, cov: hi - lo })
  }
  const es = [...by.entries()].sort((p, q) => q[1].cov - p[1].cov)
  if (!es.length) return { text: `${refName} に無い区間（横軸 ${fmtbp(cons)}${leaf}）`, short: `${refName} に無い区間（横軸 ${fmtbp(cons)}）`, title: `この範囲には参照（${refName}）の行が無い。\n${consLine}` }
  const [nm, e] = es[0]; const more = es.length > 1 ? ` ほか ${es.length - 1} か所` : ''
  const text = `${nm}:${fmtRefRange(e.lo, e.hi)}（${fmtbp(e.hi - e.lo)}${more}・横軸 ${fmtbp(cons)}${leaf}）`
  const lines = es.slice(0, 8).map(([n, r]) => `  ${n}:${fmtRefRange(r.lo, r.hi)}（${fmtbp(r.hi - r.lo)}）`)
  const title = `参照（${refName}）の位置: 範囲に掛かる参照の行の最小と最大（染色体ごと、主に覆う順）\n${lines.join('\n')}${es.length > 8 ? `\n  ほか ${es.length - 8} か所` : ''}\n${consLine}` +
    (e.hi - e.lo > 1.5 * cons + 50e3 ? `\n参照の幅が横軸の幅より大きい: 範囲の中で参照の行が跳ぶ（参照だけの配列・横軸の置き違い・逆位など）` : '')
  return { text, title, short: `${nm}:${fmtRefRange(e.lo, e.hi)}（${fmtbp(e.hi - e.lo)}${more}）` }
}
function updateNav() {
  const el = document.getElementById('tv_crumb'); if (!el) return; const cur = curRung()
  el.innerHTML = RUNG_ORDER.filter(r => !walkMode || r === 'node' || r === 'base').map(r => {   // 歩みの段（パスの無いグラフ）は範囲の段が無い
 const why = r === cur ? null : rungWhy(r); const st = r === cur ? 'background:#dbeafe;color:#1e3a8a;font-weight:600' : why ? 'color:#b4b4b4;cursor:not-allowed' : 'color:#1d4ed8;cursor:pointer;text-decoration:underline dotted'
    const tip = r === cur ? '今のレベル' : why ? why : `${RUNG_NAME[r]} レベルへ`; return `<span data-r="${r}" style="padding:1px 5px;border-radius:3px;${st}" title="${tip}"${why ? ' aria-disabled="true"' : ''} data-short="${RUNG_SHORT[r] || RUNG_NAME[r]}">${RUNG_NAME[r]}</span>` }).join('<span style="color:#999"> › </span>')
  const i = RUNG_ORDER.indexOf(cur); const up = $('up') as HTMLButtonElement, dn = $('down') as HTMLButtonElement
  up.disabled = i <= 0; up.title = i > 0 ? `${RUNG_NAME[RUNG_ORDER[i - 1]]} レベルへ` : 'いちばん浅いレベル'
  const nx = RUNG_ORDER[i + 1]; const why = nx ? rungWhy(nx) : 'いちばん深いレベル'; dn.disabled = !!why; dn.title = why ? why : `${RUNG_NAME[nx]} レベルへ`
  if (root) { const rg = document.getElementById('tv_rng'); if (rg) { const t = viewRangeText(); rg.textContent = t.short; rg.title = `${t.text}\n${t.title}` } }
  ;($('back') as HTMLButtonElement).disabled = !hist.length && !base; ($('wide') as HTMLButtonElement).disabled = !!root && view[0] <= 0 && view[1] >= root.R - 1
}
function goRung(t: Rung) {
  const cur = curRung(); if (t === cur) return; const shallower = RUNG_ORDER.indexOf(t) < RUNG_ORDER.indexOf(cur)
  if (shallower) { navKey = viewKey(); navNoAuto = true }
  if (t === 'cols') { const w = colsWhy(); if (w) { $('info').textContent = `Anchors: ${w}`; return } }
  if (t === 'blocks' || t === 'cols') { ($('rung') as HTMLSelectElement).value = t; navKey = viewKey(); if (base) closeBase(); else if (t === 'cols' && !cols) loadRange(); else draw(); return }
  if (base) { const ci = baseCenterCi(); base.mode = t; if (t === 'base') base.z = BASE_LETTER_Z; else base.nw = null; baseCenterOn(ci); draw(); return }
  const why = rungWhy(t); if (why) { $('info').textContent = why; return }
  if (!wantCols()) { ($('rung') as HTMLSelectElement).value = 'cols'; navKey = viewKey() }
  pendingMode = t; if (cols) { ($('base') as HTMLButtonElement).disabled = false; $('base').click() } else loadRange()
}
// 塩基の段を同じ範囲・同じ段・同じ位置で取り直す（リードの有無・本数を変えたとき）
function reopenBase() { if (walkMode && walkNode) { void openWalks(walkNode); return } const B = base; if (!B || !B.req) return; const ci = baseCenterCi(); void openBase(B.req.ranges, B.req.label, B.mode || 'node', ci, B.req.keep) }
// ---- 塩基へ: 錨の列の各行（通過）の窓の中のトークン範囲を塩基レベル MSA に渡す。葉（ノード）の見積もり＝範囲の bp ÷ ノードあたりの bp ----
const bpPerNode = () => (root && root.meta && root.meta.N) ? Math.max(1, root.total_bp / Number(root.meta.N)) : 10
function updateBase() {
  const b = $('base') as HTMLButtonElement
  if (!root || !cols) { b.disabled = true; b.title = 'Anchors レベルで使える（表示範囲を狭めるか、レベルを Anchors に）'; return }
  const est = cols.nleaf ?? Math.round((bpOfX(view[1] + 1) - bpOfX(view[0])) / bpPerNode()); const nr = cols.rows.filter(r => r.tw0 >= 0).length
  const cw = cellsWhy(); b.disabled = !(nr && est <= NODE_MAX && !cw); b.title = cw ?? (est <= NODE_MAX ? `この範囲（葉 ${fmt(est)}、行 ${nr}）の各通過を塩基レベル MSA へ` : `葉 ${fmt(est)} は上限 ${fmt(NODE_MAX)} を超える。範囲を狭める`)
}
$('base').addEventListener('click', () => {
  if (!root || !cols) return
  // 4 つ目＝コンティグの主な向き（通過の dir を錨数で重み付け）。bubble_msa はこれで行の表示の向きを決める（窓が反転ブロックに偏っても両側配列が逆向きにならない）
  const keep = baseHidSet(); const ranges = baseRanges(keep); const label = `通過 ${fmt(Math.floor(view[0]))}–${fmt(Math.ceil(view[1]))}`
  const md = pendingMode; pendingMode = 'node'; void openBase(ranges, label, md, null, keep); cb.onBaseMsa?.(ranges, label)
})
function baseRanges(keep: Set<number> | null): number[][] {
  if (!cols) return []
  const domOf = new Map<number, number>(); for (const r of rows) domOf.set(r.pid, (domOf.get(r.pid) || 0) + r.dir * r.nanch)
  return cols.rows.filter(r => r.tw0 >= 0 && (!keep || keep.has(r.hid))).map(r => [r.pid, r.tw0, r.tw1 + 1, (cdirOf(r.pid) ?? domOf.get(r.pid) ?? r.dir) >= 0 ? 1 : -1] as number[])
}
// 12-15: 畳み方・並び・絞り込みを変えた後、塩基段に無い株を行に出すことになったら開き直す（同じ段・同じ列を中央に）。
//   要る株が開いたときの株に含まれるなら開き直さない（行を減らすだけ）。開き直すと上限を超えるときは今の行のまま理由を出す
function baseLack(): { lack: number; why: string | null; need: Set<number> | null } | null {
  const B = base; if (!B || !B.req || walkMode || !cols || !root) return null
  const have = B.req.keep; if (!have) return null
  const need = baseHidSet(); const inRange = new Set(cols.rows.filter(r => r.tw0 >= 0).map(r => r.hid))
  const lack = need ? [...need].filter(h => inRange.has(h) && !have.has(h)).length : [...inRange].filter(h => !have.has(h)).length
  return lack ? { lack, why: cellsWhy() || rungWhy('node') || null, need } : null
}
function ensureBaseRows() {
  const L = baseLack(); if (!L) return; const B = base!, need = L.need, have = B.req!.keep!
  if (L.why) { $('info').textContent = `Nodes・Bases は開いたときの株 ${fmt(have.size)} だけを出しています（足りない株 ${fmt(L.lack)}）: ${L.why}`; return }
  const ci = baseCenterCi(); const nm = B.cols[ci]?.nodes?.[0]; const off = B.cols[ci]?.off
  void openBase(baseRanges(need), B.req!.label, B.mode || 'node', nm ? { node: nm, off } : ci, need)
}
// ---- 塩基の段 ----
async function openBase(ranges: number[][], label: string, mode: 'node' | 'base' = 'node', centerAt: number | { node: string; off?: number } | null = null, keep: Set<number> | null = null) {
  if (!root) return
  const my = ++loading; $('busy').style.display = 'inline'; baseJson.clear()
  const wantReads = !!(root as any)?.hasReads && (($('breads') as HTMLInputElement | null)?.checked !== false)
  const rq = wantReads ? { max: numOf('breadmax', 40), ...(effReadSel().length ? { samples: effReadSel() } : {}), ...(focusRead ? { include: [focusRead.aln] } : {}) } : undefined
  // xwin＝今の範囲（11-12）: サーバは通過のトークンをこの範囲のタイルから読む（範囲の外のトークンは distill を読むので、ずれていても結果は同じ）
  const xw: [number, number] = [Math.floor(view[0]), Math.ceil(view[1])]
  // 11-28（linear-speed）: リードの行は後から。先にリード無しで計算して描き（リードの標本・GAF の行の読みが cold で 10 秒を超える）、続けてリード込みで取り直して差し替える。
  //   差し替えた後の画面は、以前の 1 回で取っていたときと同じ（間に操作が無ければ同じ引数で反映する）。リードの行と列は株の行の列に載るので、列は 2 回で同じ
  const tq = performance.now(); const d = await fetchBubbleMsaRanges(db, ranges, label, 0, 0, NODE_MAX, undefined, xw)   // cap 0＝畳まない（画面側で畳む）、葉の上限は NODE_MAX
  if (my !== loading) return
  if (!wantReads || d.error) $('busy').style.display = 'none'
  // 中央に置く列: 株の組を変えて開き直したときは列の番号がずれるので、前の中央の列のノード（と位置）で引き直す
  let centerCi: number | null = typeof centerAt === 'number' ? centerAt : null
  if (centerAt && typeof centerAt === 'object' && d.cols) { const { node, off } = centerAt; let best = -1; d.cols.forEach((c, i) => { if (c.nodes?.includes(node) && (best < 0 || (off != null && c.off === off))) best = i }); centerCi = best >= 0 ? best : null }
  const t1 = performance.now(); dropBaseHeavy(d); applyBase(d, ranges, label, mode, centerCi, keep); const t2 = performance.now()
  // 計測用（11-22）: 要求から画面までの内訳。fetch＝サーバの計算＋転送＋JSON の解釈、apply＝applyBase（描画 1 回を含む）。d.ms＝サーバの計算時間。reads＝リードを後から取るか
  try { (window as any).__amipaBaseTiming = { fetch: Math.round(t1 - tq), server: (d as any).ms ?? null, apply: Math.round(t2 - t1), rows: d.rows?.length ?? 0, cols: d.cols?.length ?? 0, reads: !!(wantReads && !d.error), haps: keep ? keep.size : (root?.haps.length ?? 0), ranges: ranges.length } } catch { /* */ }
  if (!wantReads || d.error || !base) return
  const B0 = base; const snap = () => JSON.stringify([B0.mode, B0.z, B0.nw ?? null, B0.sx, B0.sortCi, ($('order') as HTMLSelectElement).value]); const s0 = snap()
  // 12-15（mem）: リードの行だけを頼み、今の段の株の行に足す。列は 1 回目と同じはず（リードの行は株の行の列に載る）なので、列の署名（colsig）と数で確かめ、
  //   違えば全部を受け直す。応じないサーバ（python 版・古い版）は readsOnly を付けずに全部を返すので、そのまま全部として使う。
  //   以前は株の行も全部受け直していた（v2 の 52.7 kb で 8,420 万文字。解釈前の文字列・解釈後・前の段が重なって renderer の最大が 800 MB を超えた）
  const t3 = performance.now(); let d2 = await fetchBubbleMsaRanges(db, ranges, label, 0, 0, NODE_MAX, rq, xw, true)
  if (my !== loading || base !== B0) return
  let merged = false
  if (!d2.error && d2.readsOnly && d2.rows) {
    const hr = B0.rows.filter(r => !(r as any).read), zr = d2.zr, ha = d2.ha
    if (d2.colsig && d2.colsig === B0.M.colsig && d2.ncol === B0.cols.length && zr && ha && zr.length === d2.rows.length && ha.length === hr.length && d2.nrow === hr.length + zr.length) {
      // 全部を受けたときと同じ並びに組み直す（株の行どうしの順は変わらない。アレル番号はリードも数えて振り直したもの）
      const all: MsaRow[] = new Array(d2.nrow); zr.forEach((z, k) => { all[z] = d2.rows![k] }); let k = 0
      for (let z = 0; z < all.length; z++) if (!all[z]) { all[z] = { ...hr[k], allele: ha[k] } as MsaRow; k++ }
      const { readsOnly: _ro, zr: _zr, ha: _ha, ...hd } = d2; d2 = { ...hd, cols: B0.cols, rows: all }; merged = k === hr.length }
    if (merged) { /* そのまま */ }
    else { d2 = await fetchBubbleMsaRanges(db, ranges, label, 0, 0, NODE_MAX, rq, xw); if (my !== loading || base !== B0) return }
  }
  $('busy').style.display = 'none'
  if (d2.error || !d2.cols || !d2.rows) { $('info').textContent = `リードの行: ${d2.error || '応答が空'}`; return }
  const t4 = performance.now()
  const same = snap() === s0; const ciNow = same ? 0 : baseCenterCi()   // 中央の列は捨てる前に（捨てると列の配置が無い）
  if (!d2.rcn) d2.rcn = d.rcn
  dropBaseHeavy(d2)
  if (same) applyBase(d2, ranges, label, mode, centerCi, keep)   // 間に操作が無い: 以前と同じ引数で
  else { const ci = ciNow; const z = B0.z, nw = B0.nw, sortCi = B0.sortCi; applyBase(d2, ranges, label, B0.mode || 'node', ci, keep); if (base && base !== B0) { base.z = z; base.nw = nw; base.sortCi = sortCi.filter(c => c < base!.cols.length); baseCenterOn(Math.min(ci, base.cols.length - 1)); draw() } }
  try { (window as any).__amipaBaseTimingReads = { fetch: Math.round(t4 - t3), server: (d2 as any).ms ?? null, apply: Math.round(performance.now() - t4), rows: d2.rows?.length ?? 0, cols: d2.cols?.length ?? 0, total: Math.round(performance.now() - tq), merged } } catch { /* */ }
  if (base && my === loading) void loadTally(base)
}
// 12-15（mem）: 新しい応答を反映する直前に、今の段の重い派生物（遺伝子・効果・正規化した配列・列の配置・ホバーの写しなど）を捨てる。
//   applyBase は新しい段を作り直すので、前の段と新しい段が同時に生きる時間を短くする（開き直し・リード込みの取り直しの最大を下げる）。
//   応答が使えない（エラー・列が無い）ときは捨てない（前の段の表示を残す）。前の段の行・列の配列そのものは、足し合わせた応答が参照していれば残る
function dropBaseHeavy(d: BubbleMsaResp) {
  const B = base; if (!B || d.error || !d.cols || !d.rows || !d.cols.length) return
  hoverSnaps.length = 0
  B.genes = []; B.genesByHid = new Map(); B.eff = null; B.lofr = undefined; B.lofNav = undefined; B.norm = []; B.inv = []; B.brk = []; B.blk = new Map(); B.byNode = new Map()
  B.items = []; B.xs = new Float64Array(0); B.colItem = new Int32Array(0); B.layKey = undefined; B.lines = []; B.rowTree = null; B.covCache = undefined; B.ann = undefined; B.groups = []
  B.rows = []; B.cols = []; B.rowsOf = new Map(); B.hidOfRow = new Map(); B.M = { cols: [], rows: [] }
}
// 11-28: 塩基の段の遺伝子・注釈の応答を、同じ範囲を開いている間は使い回す（リードの行を後から差し替えるとき、同じ要求をもう一度出さない）
const baseJson = new Map<string, Promise<any>>()
function baseJsonGet(url: string): Promise<any> { let p = baseJson.get(url); if (!p) { p = getJson(url).then(r => r.json()); p.catch(() => baseJson.delete(url)); baseJson.set(url, p) } return p }
/** 塩基段の応答を画面に反映（11-17: パスの無いグラフの歩みの段からも使う） */
function applyBase(d: BubbleMsaResp, ranges: number[][], label: string, mode: 'node' | 'base' = 'node', centerCi: number | null = null, keep: Set<number> | null = null) {
  if (!root) return
  if (d.error || !d.cols || !d.rows || !d.cols.length) { $('info').textContent = `Bases レベル: ${d.error || '列が無い'}`; $('info').style.color = '#c0392b'; return }
  const hidOf = new Map(root.haps.map(h => [h.hap, h.hid])); const rowsOf = new Map<number, number[]>()
  const bySample = new Map<string, number[]>(); for (const h of root.haps) { const sm = h.hap.split('#')[0]; if (!bySample.has(sm)) bySample.set(sm, []); bySample.get(sm)!.push(h.hid) }
  // 11-18: パス番号（distill の pid＝通過の pid）→ 株 を先に引く。名前の照合だけだと PanSN でないパス名（全ゲノム MC の GRCh38.chr17）が株に結び付かず、行ごと消えていた
  const hidOfPid = new Map<number, number>(); for (const t of rows) hidOfPid.set(t.pid, t.hid); for (const t of refTrav) hidOfPid.set(t.pid, t.hid); for (const t of xpassRows) hidOfPid.set(t.pid, t.hid)
  d.rows.forEach((r, mi) => { const nm = r.label.replace(/ ·\d+$/, ''); let hid = (r as any).pi != null ? hidOfPid.get((r as any).pi) : undefined; if (hid == null) hid = hidOf.get(nm)
    if (hid == null) { const sm = sampleOf(r.path || nm); const c = bySample.get(sm); if (c && c.length === 1) hid = c[0] }   // 参照は 'GRCh38#chr22'（パスが sample#contig の 2 区切り）で .trav の 'GRCh38#0' と合わない → サンプルで引く
    if (hid == null) return; if (!rowsOf.has(hid)) rowsOf.set(hid, []); rowsOf.get(hid)!.push(mi) })
  const byNode = new Map<string, number[]>(); d.cols.forEach((c, i) => { for (const nm of (c.nodes || [])) { const a = byNode.get(nm); if (a) a.push(i); else byNode.set(nm, [i]) } })
  baseGenesReq = ++baseGenesSeq
  const inv = d.rows.map(r => { const st = new Set<number>(); if ((r as any).invc) { for (const [a, b] of (r as any).invc as [number, number][]) for (let i = a; i <= b; i++) st.add(i) } else for (const n of (r.inv || [])) for (const i of (byNode.get(n) || [])) st.add(i); return st })   // invc＝通過ごとの逆向きの列（10-29。無ければノード名から）
  // 逆位のノードの文字は bubble_msa が列の多数の向きに揃えて返す（同じノードなら他の行と同じ文字。孤立した 3 bp 以下は逆相補のまま＝向きで実現した SNP）。
  // 画面側は inv（紫の帯）で逆向きを示すだけ。norm は比較・多数派・並べ替え・効果に使う配列（＝seq）
  const norm = d.rows.map(r => r.seq)
  // 継ぎ目: 同じコンティグの離れた範囲を 1 行に繋いだ所（間のトークンは窓の外）。右側のノードの最初の列の左端に印
  const brk = d.rows.map(r => { const out: { ci: number; n: number }[] = []; for (const b of (r.brk || [])) { const ca = byNode.get(b[0]), cb = byNode.get(b[1]); if (!ca || !cb) continue; const right = ca[0] < cb[0] ? cb : ca; out.push({ ci: right[0], n: b[2] }) } return out })
  const ri = d.rows.findIndex(r => r.isref)
  const hidOfRow = new Map<number, number>(); for (const [h, ms] of rowsOf) for (const m of ms) hidOfRow.set(m, h)
  base = { M: d, cols: d.cols, rows: d.rows, groups: baseGroups(d.cols, d.rows), label, z: null, sx: 0, rowsOf, hidOfRow, rowTree: null, lines: [], norm, brk, inv, refRow: ri >= 0 ? ri : (d.rows.length ? 0 : null), blk: new Map(), items: [], xs: new Float64Array(0), colItem: new Int32Array(0), cw: 0, zEff: 0, fullW: 0, vOnly: false, autoVar: false, hoverCi: null, sortCi: [], byNode, genes: [], genesByHid: new Map() }
  if (showGenes()) void loadBaseGenes(base)
  if ((root as any)?.hasAnn && annOn()) void loadBaseAnn(base)
  base.req = { ranges, label, keep, grp0: keep ? new Map(groupOf) : null }   // 12-15: keep＝頼んだ株（null＝全株）、grp0＝開いたときのまとまり（代表だけで木を作り直すときに広げる）
  if (($('order') as HTMLSelectElement).value === 'tree' && reclusterOn()) hapOrder = treeOrder()   // 木を塩基の違いで作り直す（11-28: Re-cluster のときだけ。既定は上の段の木と行の順のまま）
  base.mode = mode; base.nw = null; if (mode === 'base') base.z = BASE_LETTER_Z
  { const bz = Number(PARAMS.get('bz')); if (bz > 0) { base.z = bz; base.mode = 'base' } }   // URL で倍率まで再現（撮影用）
  if (centerCi != null) baseCenterOn(Math.min(centerCi, base.cols.length - 1)); else if (mode === 'base') baseCenterOn(Math.floor(base.cols.length / 2))
  $('basegrp').style.display = ''; $('info').style.color = ''; draw()
}
let baseGenesSeq = 0, baseGenesReq = 0
// 11-27（linear-speed）: 塩基の段の遺伝子・注釈が届いたときの描き直しを次の画面の更新にまとめる。開いた直後の描画（v1 の 50 kb 窓で 1 秒）の間に
//   両方が届くと、以前は全部の描き直しを 2 回続けていた。描く中身は同じ（まとめた後の状態で 1 回描く）
let drawSoonRaf = 0
function drawSoon(B: BaseState) { if (drawSoonRaf) return; drawSoonRaf = requestAnimationFrame(() => { drawSoonRaf = 0; if (base === B) draw() }) }
// ---- 参照座標の注釈（10-28）: 列の参照位置 = rb + so[ri]（参照のノードの格納向きのオフセット。ref_bp は 0 始まり）。参照を通らない列（挿入・株固有のアレル）には付かない ----
const annOn = () => (($('bann') as HTMLInputElement | null)?.checked !== false)
const REP_COL: Record<string, string> = { SINE: '#e8890c', LINE: '#c92a2a', LTR: '#862e9c', DNA: '#1971c2', Simple_repeat: '#0ca678', Low_complexity: '#868e96', Satellite: '#d9480f', Retroposon: '#a61e4d', RC: '#5c940d' }
const repColor = (cls: string) => REP_COL[cls] || '#adb5bd'
const ANN_REP_H = 10, ANN_VAR_H = 8
const annH = (B: BaseState) => (B.ann && annOn()) ? ANN_REP_H + ANN_VAR_H * B.ann.samples.length + 2 : 0
async function loadBaseAnn(B: BaseState) {
  const n = B.cols.length; const refPos = new Int32Array(n).fill(-1); let lo = Infinity, hi = -Infinity
  B.cols.forEach((c, i) => { const cc = c as any; if (c.kind !== 'base' || c.rb == null || cc.ri == null || !c.so || cc.cp) return; const o = c.so[cc.ri]; if (o == null || o < 0) return; const p = c.rb + o; refPos[i] = p; if (p < lo) lo = p; if (p > hi) hi = p })
  const contig = B.M.refname; if (!contig || !(hi >= lo)) return
  const j = await baseJsonGet(`/api/trav/ann?db=${encodeURIComponent(db)}&contig=${encodeURIComponent(contig)}&s=${lo}&e=${hi + 1}`); if (base !== B || j.error) return
  const colOf = new Map<number, number>(); refPos.forEach((p, i) => { if (p >= 0 && !colOf.has(p)) colOf.set(p, i) })
  const rep = new Int32Array(n).fill(-1); (j.rmsk as BaseAnn['reps']).forEach((rp, k) => { for (let p = Math.max(rp.s, lo); p < Math.min(rp.e, hi + 1); p++) { const ci = colOf.get(p); if (ci != null) rep[ci] = k } })
  const varAt = new Map<string, Map<number, any>>(); for (const sm of j.samples as string[]) varAt.set(sm, new Map())
  for (const v of j.vars as { sample: string; pos: number; ref: string; alt: string; gt: string }[]) { const m = varAt.get(v.sample); if (!m) continue; const L = Math.max(1, v.ref.length)
    for (let p = v.pos; p < v.pos + L; p++) { const ci = colOf.get(p); if (ci != null && !m.has(ci)) m.set(ci, { ...v, first: p === v.pos }) } }
  const inBench = new Map<string, Uint8Array>(); for (const sm of j.samples as string[]) { const u = new Uint8Array(n); for (const [s0, e0] of (j.bench[sm] || []) as [number, number][]) for (let p = Math.max(s0, lo); p < Math.min(e0, hi + 1); p++) { const ci = colOf.get(p); if (ci != null) u[ci] = 1 } inBench.set(sm, u) }
  B.ann = { refPos, rep, reps: j.rmsk, samples: j.samples, varAt, inBench, contig }
  if (j.src?.rmsk) useSource({ name: 'UCSC RepeatMasker track (rmsk)', version: String(j.src.rmsk), how: `前処理で取り込んだ表（${db}.ann）`, url: 'https://genome.ucsc.edu/', citation: CITE.ucsc })
  if ((j.samples || []).length) useSource({ name: 'GIAB benchmark (VCF/BED)', version: (j.src?.vcf || []).filter(Boolean).join(', '), how: `前処理で取り込んだ表（${db}.ann）`, url: 'https://www.nist.gov/programs-projects/genome-bottle', citation: CITE.giab })
  drawSoon(B)
}
// 塩基の段の遺伝子: 範囲の遺伝子のノード名を列に写す（CDS＝1、エキソン＝2、他＝3）。見出しのトラックと行の下の帯、変異の効果の材料
async function loadBaseGenes(B: BaseState) {
  const my = baseGenesReq
  const j = await baseJsonGet(`/api/trav/genes?db=${encodeURIComponent(db)}&x0=${Math.floor(view[0])}&x1=${Math.ceil(view[1])}&minanch=${numOf('minanch', 50)}&nodes=1${gsetQ(true)}`)
  if (my !== baseGenesReq || base !== B || !Array.isArray(j.genes)) return
  const ncol = B.cols.length; const out: BGene[] = []
  const cols = new Uint8Array(ncol), kindOf = new Uint8Array(ncol)
  for (const g of j.genes as Gene[]) { if (!g.nodes || !srcOk(g)) continue; let c0 = ncol, c1 = -1, t0 = ncol, t1 = -1; const tch = (ci: number) => { if (ci < t0) t0 = ci; if (ci > t1) t1 = ci }
    if (t1 >= 0) { cols.fill(0, t0, t1 + 1); kindOf.fill(0, t0, t1 + 1) }
    for (const nm of g.nodes.names) for (const ci of (B.byNode.get(nm) || [])) { cols[ci] = 1; kindOf[ci] = 3; if (ci < c0) c0 = ci; if (ci > c1) c1 = ci; tch(ci) }
    for (const ex of g.nodes.exon) for (const nm of ex) for (const ci of (B.byNode.get(nm) || [])) { kindOf[ci] = 2; tch(ci) }
    for (const cd of g.nodes.cds) for (const nm of cd.names) for (const ci of (B.byNode.get(nm) || [])) { kindOf[ci] = 1; tch(ci) }
    const reset = () => { if (t1 >= 0) { cols.fill(0, t0, t1 + 1); kindOf.fill(0, t0, t1 + 1) } }
    if (c1 < 0) { reset(); continue } let mi = -1, best = -1; for (const m2 of (B.rowsOf.get(g.hid) || [])) { let cnt = 0; const sq = B.rows[m2].seq; for (let ci = c0; ci <= c1; ci++) if (cols[ci] && sq[ci] && sq[ci] !== '-' && sq[ci] !== '.' && sq[ci] !== '~') cnt++; if (cnt > best) { best = cnt; mi = m2 } }
    if (mi < 0) { reset(); continue } const k = new Uint8Array(c1 - c0 + 1); for (let ci = c0; ci <= c1; ci++) k[ci - c0] = kindOf[ci] | (cols[ci] ? 4 : 0); reset(); out.push({ g, c0, c1, k, mi }) }
  B.eff = undefined
  B.genes = out; B.genesByHid = new Map(); for (const bg of out) { if (!B.genesByHid.has(bg.g.hid)) B.genesByHid.set(bg.g.hid, []); B.genesByHid.get(bg.g.hid)!.push(bg) }
  B.lofr = baseLofRows(B); B.lofNav = new Map(); B.flash = null
  drawSoon(B)
}
// 11-28: 行（その遺伝子を持つ行 bg.mi）ごとの機能喪失の目安（lofKind。実線 > 点線 > 参照が外れ値）と、事象（同義を除く）の原因のノードの列。
//   列は B.byNode のうちその行が塩基を持つもの（2 回目の通過の写しの列も入る）。ノード名が無い（遺伝子のトークンが 6,000 を超えた先）・窓に無いノードは cols が空
const LOF_RANK = { solid: 5, cutdel: 4, dotted: 3, cutasm: 2, refdiff: 1 } as const
const VEV_LOF = (ty: number) => ty === 2 || ty === 3 || ty === 4 || ty === 7   // 終止獲得・終止喪失・開始喪失・フレームシフト
function baseLofRows(B: BaseState): Map<number, LofRow> {
  const out = new Map<number, LofRow>()
  for (const bg of B.genes) { const k = lofKind(bg.g); if (!k) continue
    let r = out.get(bg.mi); if (!r) { r = { kind: k, genes: [], evs: [] }; out.set(bg.mi, r) } else if (LOF_RANK[k] > LOF_RANK[r.kind]) r.kind = k
    r.genes.push(bg); const seq = B.rows[bg.mi].seq || ''; const gname = bg.g.name || bg.g.locus || ('#' + bg.g.gid)
    for (const e of (bg.g.vfx?.ev || [])) { if (e[0] === 0) continue; const nm = e[6] ?? null; const cs = nm ? (B.byNode.get(nm) || []) : []
      const own = cs.filter(ci => { const ch = seq[ci]; return !!ch && ch !== '-' && ch !== '.' && ch !== '~' })
      r.evs.push({ e, gene: gname, node: nm, cols: own.length ? own : cs }) } }
  // 事象は列の順に（寄せる順）。機能喪失の種類を先に寄せるのは baseLofNext で
  for (const r of out.values()) r.evs.sort((a, b) => (a.cols[0] ?? 1e9) - (b.cols[0] ?? 1e9))
  return out
}
/** 印のクリック: その行の機能喪失の種類の事象（無ければ同義以外の事象）を列の順に 1 つずつ中央へ寄せる（循環） */
function baseLofNext(B: BaseState, mi: number): string {
  const r = B.lofr?.get(mi); if (!r) return ''
  const lofEv = r.evs.filter(v => VEV_LOF(v.e[0]) && v.cols.length); const list = lofEv.length ? lofEv : r.evs.filter(v => v.cols.length)
  const lab = B.rows[mi].label
  if (!list.length) return `${lab}: 原因のノードがこの範囲に無い（${r.evs.length ? r.evs.slice(0, 3).map(v => `${v.gene} ${vevText(v.e)}${v.node ? ` ${segName(v.node)}` : ''}`).join('・') : '事象の記録が無い'}）`
  const i = (B.lofNav!.get(mi) ?? -1) + 1; const k = i % list.length; B.lofNav!.set(mi, k); const v = list[k]
  // 寄せる先: ノードの中に変異の効果（Effects）の赤の種類の列があればそこ（長いノードの中の 1 塩基）、無ければノードの列の中ほど
  const EC = VEV_LOF(v.e[0]) ? ensureEffects()?.code.get(mi) : null; const red = EC ? v.cols.filter(ci => { const c = EC[ci]; return c === 3 || c === 4 || c === 5 || c === 6 }) : []
  const tgt = red.length ? red : v.cols; baseCenterOn(tgt[Math.floor(tgt.length / 2)]); B.flash = { mi, cols: tgt }; const F = B.flash
  setTimeout(() => { if (base === B && B.flash === F) { B.flash = null; draw() } }, 2500)
  draw()
  return `${lab}: ${v.gene} ${vevText(v.e)}（${VEV_NAME[v.e[0]]}）· 原因のノード ${v.node ? segName(v.node) : '?'}${vevWhere(v.e)}（${k + 1}/${list.length}${lofEv.length ? '' : '・機能喪失の種類の事象は範囲に無いので他の事象'}）`
}
let baseLofMarks: { x0: number; x1: number; y0: number; y1: number; mi: number }[] = []
;(window as any).__amipaLofMarks = () => baseLofMarks.map(m => ({ label: base?.rows[m.mi]?.label, kind: base?.lofr?.get(m.mi)?.kind, evs: (base?.lofr?.get(m.mi)?.evs || []).map(v => [v.gene, vevText(v.e), v.node, v.cols.length]), x: (m.x0 + m.x1) / 2, y: (m.y0 + m.y1) / 2 - winTop }))   // 撮影・検証用（offset 座標）   // 12-15（mem）: 以前は drawBaseCore の中で定義していて、その関数の文脈（const B）ごと、閉じた後の塩基段を持ち続けた（v2 の 52.7 kb で閉じた後も renderer 約 180 MB）
const baseLofMarkAt = (px: number, py: number) => !base || px >= LAB ? undefined : baseLofMarks.find(m => px >= m.x0 && px <= m.x1 && py >= m.y0 && py <= m.y1)
const LOF_MARK_TEXT = { solid: '機能喪失の目安（赤の実線の枠）', dotted: '配列では機能喪失・株自身の注釈は読み枠を保つ（赤の点線の枠）', cutdel: '一部が欠けている（赤の長い破線の枠。機能喪失に数える）', cutasm: 'アセンブリで切れている（灰の長い破線の枠。機能喪失に数えない）', refdiff: '参照の側が外れ値の見込み（橙の点線の枠）' } as const
function baseLofTip(B: BaseState, mi: number): string[] { const r = B.lofr?.get(mi); if (!r) return []; const out: string[] = []
  for (const bg of r.genes) { const k = lofKind(bg.g)!; out.push(`遺伝子 ${bg.g.name || bg.g.locus}: ${LOF_MARK_TEXT[k]}`); for (const l of vfxLines(bg.g)) out.push(l) }
  const ev = r.evs.filter(v => VEV_LOF(v.e[0])); if (ev.length) out.push(`  原因のノード: ${ev.slice(0, 6).map(v => `${vevText(v.e)} → ${v.node ? segName(v.node) : '（範囲外）'}${v.node && !v.cols.length ? '（この窓に無い）' : ''}${vevWhere(v.e)}`).join('  ')}${ev.length > 6 ? `  ほか ${ev.length - 6}` : ''}`)
  return out }
function baseUngapped(B: BaseState, mi: number): { posOf: Int32Array; colOf: number[] } { const seq = B.rows[mi].seq || ''; const n = seq.length; const posOf = new Int32Array(n).fill(-1); const colOf: number[] = []; for (let i = 0; i < n; i++) { const ch = seq[i]; if (ch && ch !== '-' && ch !== '~' && ch !== '.') { posOf[i] = colOf.length; colOf.push(i) } } return { posOf, colOf } }
// ノード名と（格納向きの）オフセット → 列。列に off があればそれで、無ければノードの列の並びの中の位置で
function colOfNodeOff(B: BaseState, name: string, off: number): number {
  const cs = B.byNode.get(name); if (!cs || !cs.length) return -1
  // 列の so（格納向きのオフセット。逆相補で表示したノードは L-1-k）を優先、無ければ off。±3 まで許す（Blocks と同じ）
  const offOf = (ci: number): number | null => { const c = B.cols[ci] as any; const j = (c.nodes || []).indexOf(name); const so = Array.isArray(c.so) ? c.so[j] : null; return so != null ? so : (c.off != null ? c.off : null) }
  for (let d = 0; d <= 3; d++) for (const ci of cs) { const o = offOf(ci); if (o != null && Math.abs(o - off) === d) return ci }
  return cs[Math.max(0, Math.min(cs.length - 1, off))]
}
function computeEffects(B: BaseState): EffResult {
  const t0 = Date.now(); const ncol = B.cols.length; const rows = B.rows; const cmp = baseCmpSeq(); const cmpSeq: ArrayLike<string> = cmp.seq || []
  const code = new Map<number, Uint8Array>(), info = new Map<number, Map<number, EffInfo>>(); rows.forEach((r, mi) => { if (!(r as any).read) code.set(mi, new Uint8Array(ncol)); info.set(mi, new Map()) })   // 12-15（mem）: リードの行は効果を読まないので確保しない（読む側は無いとき何も描かない）
  const refRow = B.refRow
  // 候補: CDS の片を持つ遺伝子（列の区間）。転写の向きは注釈の開始の列と終了の列の大小で決める（strand に頼らない）
  const cands: any[] = []
  for (const bg of B.genes) { const nd = bg.g.nodes; if (!nd || !nd.cds.length) continue
    const segs = nd.cds.map(c => { const i0 = colOfNodeOff(B, c.names[0], c.so || 0), i1 = colOfNodeOff(B, c.names[c.names.length - 1], c.eo || 0); return { i0, i1, phase: c.phase || 0, first: c.first } }).filter(sg => sg.i0 >= 0 && sg.i1 >= 0)
    if (!segs.length) continue; const cA = Math.min(...segs.map(sg => Math.min(sg.i0, sg.i1))), cB = Math.max(...segs.map(sg => Math.max(sg.i0, sg.i1)))
    const up = segs[0].i0 <= segs[0].i1; const eff = (bg.g.strand === '+') === up ? '+' : '-'
    cands.push({ bg, mi: bg.mi, gid: bg.g.gid, segs, cA, cB, eff, pseudo: bg.g.pseudo, name: bg.g.name || bg.g.locus || ('#' + bg.g.gid) }) }
  cands.sort((a, b) => a.cA - b.cA || b.cB - a.cB); const loci: EffLocus[] = []; const byGene = new Map<number, EffLocus>()
  for (const c of cands) { let L: EffLocus | null = null; for (let i = loci.length - 1; i >= 0 && i >= loci.length - 6; i--) { const l = loci[i]; const ov = Math.min(l.cB, c.cB) - Math.max(l.cA, c.cA) + 1; if (ov >= 0.5 * Math.min(l.cB - l.cA + 1, c.cB - c.cA + 1)) { L = l; break } }
    if (!L) { L = { cA: c.cA, cB: c.cB, members: [], rows: new Map() }; loci.push(L) } L.members.push(c); L.cA = Math.min(L.cA, c.cA); L.cB = Math.max(L.cB, c.cB); byGene.set(c.gid, L) }
  for (const L of loci) {
    const sig = new Map<string, { n: number; first: any; ref: any }>(); for (const c of L.members) { if (c.pseudo) continue; const k = c.cA + ':' + c.cB + ':' + c.eff; const e = sig.get(k) || { n: 0, first: c, ref: null }; e.n++; if (refRow != null && c.mi === refRow) e.ref = c; sig.set(k, e) }
    let best: { n: number; first: any; ref: any } | null = null; for (const e of sig.values()) if (!best || e.n > best.n) best = e
    if (!best) { const longest = L.members.slice().sort((a, b) => (b.cB - b.cA) - (a.cB - a.cA))[0]; best = { n: 0, first: longest, ref: null } }
    const model = best.ref || best.first; L.model = model; L.modelN = best.n; L.name = model.name; L.eff = model.eff
    const mrow = { seq: B.norm[model.mi] || rows[model.mi].seq }; const U = baseUngapped(B, model.mi); const dirUp = model.eff === '+'
    const segs = model.segs.slice().sort((a: any, b: any) => dirUp ? Math.min(a.i0, a.i1) - Math.min(b.i0, b.i1) : Math.max(b.i0, b.i1) - Math.max(a.i0, a.i1))
    const mcols: number[] = []; const ranges: { lo: number; hi: number }[] = []; let first = true
    for (const sg of segs) { const lo = Math.min(sg.i0, sg.i1), hi = Math.max(sg.i0, sg.i1); const pa = U.posOf[lo], pb = U.posOf[hi]; if (pa < 0 || pb < 0) continue; const cs: number[] = []; if (dirUp) { for (let q = pa; q <= pb; q++) cs.push(U.colOf[q]) } else { for (let q = pb; q >= pa; q--) cs.push(U.colOf[q]) } const skip = first ? (sg.phase || 0) : 0; first = false; for (let i = skip; i < cs.length; i++) mcols.push(cs[i]); ranges.push({ lo, hi }) }
    L.mcols = mcols; L.ncodon = Math.floor(mcols.length / 3); if (L.ncodon < 2) continue
    { const rdm = (c: number) => { const ch = mrow.seq[c]; const u = ch ? ch.toUpperCase() : 'N'; return dirUp ? u : (COMP[u] || 'N') }; let stops = 0; for (let k = 0; k < L.ncodon - 1; k++) if (translate(rdm(mcols[3 * k]) + rdm(mcols[3 * k + 1]) + rdm(mcols[3 * k + 2])) === '*') stops++; L.modelStops = stops }
    const isM = new Uint8Array(ncol); for (const c of mcols) isM[c] = 1; const codonOfCol = new Int32Array(ncol).fill(-1); mcols.forEach((c, i) => { codonOfCol[c] = Math.floor(i / 3) })
    const rd = (seq: ArrayLike<string>, c: number): string | null => { const ch = seq[c]; if (!ch || ch === '-' || ch === '~' || ch === '.') return null; const u = ch.toUpperCase(); return dirUp ? u : (COMP[u] || 'N') }
    const cmpCodon = (k: number) => { const a = rd(cmpSeq, mcols[3 * k]), b = rd(cmpSeq, mcols[3 * k + 1]), d = rd(cmpSeq, mcols[3 * k + 2]); if (a && b && d) return a + b + d; return (rd(mrow.seq, mcols[3 * k]) || 'N') + (rd(mrow.seq, mcols[3 * k + 1]) || 'N') + (rd(mrow.seq, mcols[3 * k + 2]) || 'N') }
    const ccache = new Map<number, string>(); const CC = (k: number) => { let v = ccache.get(k); if (v === undefined) { v = cmpCodon(k); ccache.set(k, v) } return v }
    const allCols: number[] = []; for (const rg of ranges) { if (dirUp) { for (let c = rg.lo; c <= rg.hi; c++) allCols.push(c) } else { for (let c = rg.hi; c >= rg.lo; c--) allCols.push(c) } }
    const firstM = mcols[0]; let startIdx = allCols.indexOf(firstM); if (startIdx < 0) startIdx = 0
    rows.forEach((r, mi) => { if ((r as any).read) return; /* リードの行は効果を読まない（10-29: ホモポリマーの読み取りエラーがインフレーム indel・フレームシフトに見えるだけ） */ const seq = B.norm[mi] || r.seq || ''; const EC = code.get(mi)!; const EI = info.get(mi)!; const S: EffSummary = { syn: 0, mis: 0, nonsense: 0, stopLost: 0, startLost: 0, fs: 0, inframe: 0, aaLen: null, modelAa: L.ncodon!, absent: false, gene: L.name!, outOfFrame: 0 }
      let present = 0; const shiftBefore = new Int32Array(ncol); let shift = 0; let run: { cols: number[]; ins: number; del: number } | null = null
      const flush = () => { if (!run) return; const net = run.ins - run.del; const fsh = ((net % 3) + 3) % 3 !== 0; for (const c of run.cols) EC[c] = fsh ? 6 : 7; if (fsh) S.fs++; else S.inframe++; shift = ((shift + net) % 3 + 3) % 3; run = null }
      for (let i = startIdx; i < allCols.length; i++) { const c = allCols[i]; const m = isM[c] === 1; const b = rd(seq, c) != null; if (b) present++; shiftBefore[c] = shift
        if (m && b) { flush() } else if (m && !b) { if (!run) run = { cols: [], ins: 0, del: 0 }; run.cols.push(c); run.del++ } else if (!m && b) { if (!run) run = { cols: [], ins: 0, del: 0 }; run.cols.push(c); run.ins++ } }
      flush()
      if (!present) { S.absent = true; L.rows.set(mi, S); return }
      { const iv = B.inv[mi]; if (iv && iv.size) for (const c of mcols) if (iv.has(c) && !EC[c]) EC[c] = 9 }   // 逆向きに通った区間（逆位）。塩基は向きを揃えて比べるので差は出ないが、区間として示す
      for (let k = 0; k < L.ncodon!; k++) { const c1 = mcols[3 * k], c2 = mcols[3 * k + 1], c3 = mcols[3 * k + 2]; if (EC[c1] === 6 || EC[c1] === 7 || EC[c2] === 6 || EC[c2] === 7 || EC[c3] === 6 || EC[c3] === 7) continue
        const a = rd(seq, c1), b = rd(seq, c2), d = rd(seq, c3); if (!a || !b || !d) continue
        if (shiftBefore[c1] !== 0) { EC[c1] = EC[c1] || 8; EC[c2] = EC[c2] || 8; EC[c3] = EC[c3] || 8; S.outOfFrame++; continue }
        const cr = a + b + d; const cc = CC(k); if (cr === cc) continue; const ar = translate(cr), ac = translate(cc); let e: number
        if (ar === ac) e = 1; else if (ar === '*') e = 3; else if (ac === '*') e = 4; else if (k === 0 && START_CODONS.has(cc) && !START_CODONS.has(cr)) e = 5; else e = 2
        if (e === 1) S.syn++; else if (e === 2) S.mis++; else if (e === 3) S.nonsense++; else if (e === 4) S.stopLost++; else if (e === 5) S.startLost++
        const ii: EffInfo = { k, cr, cc, ar, ac, e, gene: L.name!, eff: L.eff! }; for (const c of [c1, c2, c3]) if (rd(seq, c) !== rd(cmpSeq, c) || !rd(cmpSeq, c)) { EC[c] = e; EI.set(c, ii) } }
      const own: string[] = []; const ownCol: number[] = []; for (let i = startIdx; i < allCols.length; i++) { const c = allCols[i]; const b = rd(seq, c); if (b) { own.push(b); ownCol.push(c) } }
      let stopAt = -1; for (let j = 0; j + 2 < own.length; j += 3) { if (translate(own[j] + own[j + 1] + own[j + 2]) === '*') { stopAt = j / 3; break } }
      S.aaLen = stopAt >= 0 ? stopAt : Math.floor(own.length / 3)
      if (stopAt >= 0 && stopAt < L.ncodon! - 1) { const cs = [ownCol[3 * stopAt], ownCol[3 * stopAt + 1], ownCol[3 * stopAt + 2]]; if (EC[cs[0]] !== 3) { for (const c of cs) { EC[c] = 3; EI.set(c, { k: stopAt, cr: own[3 * stopAt] + own[3 * stopAt + 1] + own[3 * stopAt + 2], cc: CC(Math.min(L.ncodon! - 1, codonOfCol[c] >= 0 ? codonOfCol[c] : stopAt)), ar: '*', ac: '?', e: 3, gene: L.name!, eff: L.eff!, trunc: true }) } S.nonsense++ } }
      else if (stopAt < 0 && translate(CC(L.ncodon! - 1)) === '*' && shift !== 0) { const k = L.ncodon! - 1; for (const c of [mcols[3 * k], mcols[3 * k + 1], mcols[3 * k + 2]]) if (!EC[c]) { EC[c] = 4; EI.set(c, { k, cr: '', cc: CC(k), ar: '?', ac: '*', e: 4, gene: L.name!, eff: L.eff! }) } S.stopLost++ }
      S.fsNet = shift; S.trunc = S.aaLen != null && S.aaLen < 0.9 * L.ncodon!; S.lof = !!(S.startLost || S.stopLost || S.trunc || (S.fs && shift !== 0))
      L.rows.set(mi, S) })
  }
  return { code, info, loci, byGene, ms: Date.now() - t0 }
}
function ensureEffects(): EffResult | null {
  if (!base || !base.genes.length || !($('beff') as HTMLInputElement).checked) return null
  if (base.eff === undefined || base.eff === null) { try { base.eff = computeEffects(base) } catch (e) { console.warn('effects', e); base.eff = { code: new Map(), info: new Map(), loci: [], byGene: new Map(), ms: 0, error: String(e) } } }
  return base.eff
}
// 11-28: Nodes/Bases 段で系統樹を作り直すか（既定は作り直さない＝上の段の木と行の順を引き継ぐ）。localStorage に覚える
const reclusterOn = () => !!(document.getElementById('tv_brecl') as HTMLInputElement | null)?.checked && !keepTreeOn()   // 12-17: 樹形図を固定している間は塩基で作り直さない
{ const el = $('brecl') as HTMLInputElement; try { el.checked = localStorage.getItem('amipa.trav.brecl') === '1' } catch { /* 保存できない環境 */ }
  el.addEventListener('change', () => { try { localStorage.setItem('amipa.trav.brecl', el.checked ? '1' : '0') } catch { /* */ }
    if (base && ($('order') as HTMLSelectElement).value === 'tree') { base.rowTree = null; hapOrder = treeOrder(); draw() } }) }
// 撮影・検証用（11-28）: 今の段の行の株の並び（固定の写し・リードの行を除く。塩基の段は同じ株の 2 本目以降も 1 回だけ）
;(window as any).__amipaRowOrder = () => { if (!root) return null; if (base) { const seen = new Set<number>(); const out: string[] = []; for (const ln of base.lines) { if (ln.pin || ln.cov || ln.pack || ln.hid < 0 || (base.rows[ln.mi] as any)?.read || seen.has(ln.hid)) continue; seen.add(ln.hid); out.push(root.haps[ln.hid].hap) } return { rung: base.mode || 'node', haps: out } }
  const seen = new Set<number>(); return { rung: curRung(), haps: rowHids.slice(nPinRows).filter(h => !seen.has(h) && (seen.add(h), true)).map(h => root!.haps[h].hap) } }
function closeBase() { if (!base) return; base = null; if (reclusterOn() && ($('order') as HTMLSelectElement).value === 'tree') hapOrder = treeOrder();   /* 11-28: この段で作り直した木を上の段の木に戻す */ $('basegrp').style.display = 'none'; $('bscroll').style.display = 'none'; sendHover(null); draw(); if (cb.onVisible) loadRange() }
function sendHover(names: string[] | null) { const key = names ? names.join(',') : ''; if (key === lastHoverNodes) return; lastHoverNodes = key; cb.onHoverNodes?.(names) }
function baseGroups(cols: MsaCol[], rows: MsaRow[]): BGroup[] {
  const groups: BGroup[] = []
  cols.forEach((c, i) => { const last = groups[groups.length - 1]; if (last && last.g === c.g) last.to = i; else groups.push({ g: c.g, from: i, to: i, nodes: c.nodes, rb: c.rb, hasEll: false, n: 1, bp: 1, variant: false, foldable: false, x0: 0, x1: 0 }) })
  for (const gr of groups) { const cs = cols.slice(gr.from, gr.to + 1); const ell = cs.find(c => c.kind === 'ell'); gr.hasEll = !!ell; gr.n = gr.to - gr.from + 1; gr.bp = ell ? ((ell as any).bp || gr.n) : gr.n; gr.variant = cs.some(c => c.variant) || gr.nodes.length > 1; (gr as any).cp = !!(cs[0] as any).cp
    // 畳める群: 変異が無く、範囲の中にいる全行が持つ（'-' の行が無い）1 ノードの群
    gr.foldable = !gr.variant && gr.nodes.length === 1 && rows.every(r => { const ch = r.seq[gr.from]; return ch !== '-' && ch !== undefined }) }
  return groups
}
const foldOn = () => false   // 10-30: 変異の無い群を畳む代わりにノード段（全ノードを 1 区画ずつ）
const baseGroupWidth = (gr: BGroup, z: number, gmin: number) => (foldOn() && gr.foldable) ? Math.min(FOLD_W, Math.max(gmin, z * gr.n)) : (z >= BASE_CELL_Z && !gr.hasEll) ? gr.n * Math.floor(z) : Math.max(gmin, z * gr.n)
function baseFitZ(groups: BGroup[], W: number) { let lo = 0, hi = 14; for (let it = 0; it < 40; it++) { const m = (lo + hi) / 2; let sum = 0; for (const gr of groups) sum += baseGroupWidth(gr, m, 1); if (sum <= W) lo = m; else hi = m } return lo }
// 配置: 見せる群（変異のある群だけ: 手動か、全群が 1 px ずつでも入らないときは自動）、z（無ければ画面に収まる最大）、項目（セルの列か 1 区画）、x 位置
function baseLayout(W: number) {
  const B = base!; const groups = B.groups; const bvar = false   // 11-12: 手動の「変異のある列だけ」は廃止（塩基段は群が画面の幅を超えるとき自動で変異の列だけ: autoVar）
  // 12-15（linear-scroll）: 入力（幅・段・倍率・畳み・群）が前と同じなら配置を作り直さない（横に動かすたびに列数ぶんの配列を作っていた）。sx の丸めだけ
  const lkey = `${W}|${B.mode}|${B.nw}|${B.z}|${foldOn()}`
  if (B.layKey === lkey && B.layGroups === groups && B.items.length) { B.sx = Math.max(0, Math.min(B.sx, Math.max(0, B.fullW - W))); $('ztxt').textContent = B.layTxt ?? ''; ($('zbase') as HTMLButtonElement).disabled = !!B.layZdis; return }
  B.layKey = lkey; B.layGroups = groups
  if (B.mode === 'node') {   // ノード段（10-30）: 見せる群（ノード）を 1 区画ずつ同じ幅で。幅 nw は既定で画面に収まる幅（1〜28 px）、収まらなければ横に動かす
    const shown = bvar ? groups.filter(gr => gr.variant) : groups; const nw = B.nw ?? Math.max(1, Math.min(28, W / Math.max(1, shown.length)))
    const items: BItem[] = shown.map(gr => ({ kind: 'blk', ci0: gr.from, ci1: gr.to, n: gr.bp, g: gr.g, w: nw }))
    const xs = new Float64Array(items.length + 1); let x = 0; const colItem = new Int32Array(B.cols.length).fill(-1)
    items.forEach((it, k) => { xs[k] = x; x += nw; if (it.kind === 'blk') for (let i = it.ci0; i <= it.ci1; i++) colItem[i] = k }); xs[items.length] = x
    const gOf = new Map(groups.map(g2 => [g2.g, g2])); for (const gr of groups) { gr.x0 = 0; gr.x1 = 0 } items.forEach((it, k) => { const gr = gOf.get(it.g); if (gr) { gr.x0 = xs[k]; gr.x1 = xs[k + 1] } })
    B.items = items; B.xs = xs; B.colItem = colItem; B.cw = 0; B.zEff = 0; B.fullW = x; B.vOnly = bvar; B.autoVar = false
    B.sx = Math.max(0, Math.min(B.sx, Math.max(0, B.fullW - W)))
    $('ztxt').textContent = B.layTxt = `Nodes レベル ${fmt(shown.length)} ノード · ${nw >= 2 ? Math.round(nw) : nw.toFixed(1)} px/ノード${bvar ? ' · 変異のあるノードだけ' : ''} · 列 ${fmt(B.cols.length)}`; B.layZdis = ($('zbase') as HTMLButtonElement).disabled; return
  }
  // 11-22: 「変異のある群だけ」に自動で絞るのはやめた（ユーザ要望: 変異の無い群も含めて全部を出す）。群が画面に 1 px ずつでも入らないときは 1 px で並べて横に動かす
  const autoVar = false; const vOnly = bvar; const shown = groups
  let gmin = 1; let z = B.z; if (z == null) { z = baseFitZ(shown, W); if (shown.length * gmin > W) z = 0 }
  const cw = z >= BASE_CELL_Z ? Math.floor(z) : 0; const items: BItem[] = []
  for (const gr of shown) { if (cw && !gr.hasEll && !(foldOn() && gr.foldable)) { for (let i = gr.from; i <= gr.to; i++) items.push({ kind: 'col', ci: i, g: gr.g }) } else items.push({ kind: 'blk', ci0: gr.from, ci1: gr.to, n: gr.bp, g: gr.g, w: baseGroupWidth(gr, z, gmin) }) }
  const xs = new Float64Array(items.length + 1); let x = 0; const colItem = new Int32Array(B.cols.length).fill(-1)
  items.forEach((it, k) => { xs[k] = x; x += (it.kind === 'blk' ? it.w : cw); if (it.kind === 'col') colItem[it.ci] = k; else for (let i = it.ci0; i <= it.ci1; i++) colItem[i] = k }); xs[items.length] = x
  const gx = new Map<number, { x0: number; x1: number }>(); items.forEach((it, k) => { const e = gx.get(it.g) || { x0: xs[k], x1: xs[k + 1] }; e.x1 = xs[k + 1]; gx.set(it.g, e) }); for (const gr of groups) { const e = gx.get(gr.g); gr.x0 = e ? e.x0 : 0; gr.x1 = e ? e.x1 : 0 }
  B.items = items; B.xs = xs; B.colItem = colItem; B.cw = cw; B.zEff = z; B.fullW = x; B.vOnly = vOnly; B.autoVar = autoVar
  B.sx = Math.max(0, Math.min(B.sx, Math.max(0, B.fullW - W)))
  $('ztxt').textContent = B.layTxt = (z >= BASE_LETTER_Z ? `${cw} px/塩基（文字）` : z >= BASE_CELL_Z ? `${cw} px/塩基` : z > 0 ? `俯瞰 ${z.toFixed(2)} px/塩基` : '俯瞰（群ごとに 1 px・横に動かす）') + (vOnly ? (autoVar ? ' · 変異のある群だけ（自動）' : ' · 変異のある群だけ') : '') + ` · 列 ${fmt(B.cols.length)} ノード ${fmt(groups.length)}`
  ;($('zbase') as HTMLButtonElement).disabled = B.layZdis = z >= BASE_LETTER_Z
}
// 比較の基準: 多数派（列ごとの最頻）か参照パスの行（無ければ先頭の行）
function baseCmpSeq(): { seq: string[] | string | null; row: number | null } {
  const B = base!
  if (($('cmp') as HTMLSelectElement).value === 'major') { if (!B.major) { const n = B.cols.length; const out = new Array<string>(n).fill('-'); for (let i = 0; i < n; i++) { const cnt = new Map<string, number>(); for (let mi = 0; mi < B.rows.length; mi++) { if ((B.rows[mi] as any).read) continue; const ch = (B.norm[mi] || B.rows[mi].seq)[i]; if (!ch || ch === '-' || ch === '~' || ch === '.') continue; cnt.set(ch, (cnt.get(ch) || 0) + 1) } let best = '-', bn = 0; for (const [ch, c] of cnt) if (c > bn) { bn = c; best = ch } out[i] = best } B.major = out } return { seq: B.major, row: null } }
  const rr = B.refRow != null ? B.rows[B.refRow] : null; return rr ? { seq: B.norm[B.refRow!] || rr.seq, row: B.refRow } : { seq: null, row: null }
}
const baseFontPx = (cw: number, h: number) => Math.max(0, Math.min(13, h - 2, Math.floor(cw / 0.62)))
// 区画（畳んだ群）の中でのこの行のアレル番号（0 ＝多数派、持たない行は −1）
function baseBlkAllele(it: { ci0: number; ci1: number }, mi: number): number {
  const B = base!; let e = B.blk.get(it.ci0)
  // アレルは株の行だけで数える（10-29）。リードは窓の途中で始まり終わるので、群の一部しか覆わない配列が別のアレル（青・橙）に見えていた。
  // リードの行は覆っている列だけを各アレルの代表の行と比べ、一致したアレルの番号、どれとも違えば −3（読み取りエラーか新しい配列）
  if (!e) { const isRd = (mi: number) => !!(B.rows[mi] as any).read; const sq = (mi: number) => B.norm[mi] || B.rows[mi].seq; const cnt = new Map<string, number>(); const rep = new Map<string, number>(); const keys: string[] = []
    for (let mi = 0; mi < B.rows.length; mi++) { const k = sq(mi).slice(it.ci0, it.ci1 + 1).replace(/[-.]/g, ''); keys.push(k); if (k && !isRd(mi)) { cnt.set(k, (cnt.get(k) || 0) + 1); if (!rep.has(k)) rep.set(k, mi) } }
    const order = [...cnt.entries()].sort((u, v) => v[1] - u[1] || (u[0] < v[0] ? -1 : 1)).map(([k]) => k); const idx = new Map(order.map((k, i) => [k, i]))
    const readAllele = (mi: number) => { const s = sq(mi); let cov = 0; let nb = 0; for (let i = it.ci0; i <= it.ci1; i++) if (s[i] && s[i] !== '.') { cov++; if (s[i] !== '-') nb++ } if (!cov || !nb) return -1   /* 覆っている所が全部欠失＝株の欠失と同じ（持たない） */
      for (let a = 0; a < order.length; a++) { const r = sq(rep.get(order[a])!); let ok = true; for (let i = it.ci0; i <= it.ci1 && ok; i++) { const ch = s[i]; if (ch && ch !== '.' && ch !== r[i]) ok = false } if (ok) return a } return -3 }
    e = { per: keys.map((k, mi) => (isRd(mi) ? readAllele(mi) : k ? idx.get(k)! : -1)), n: order.length, counts: order.map(k => cnt.get(k)!) }; B.blk.set(it.ci0, e) }
  return mi < e.per.length ? e.per[mi] : -1
}
const baseBlkCmp = (it: { ci0: number; ci1: number }) => { const c = baseCmpSeq(); return c.row != null ? baseBlkAllele(it, c.row) : 0 }
function baseItemAt(px: number): number | null { const xs = base!.xs; if (xs.length < 2 || px < xs[0] || px >= xs[xs.length - 1]) return null; let lo = 0, hi = xs.length - 2; while (lo < hi) { const m = (lo + hi + 1) >> 1; if (xs[m] <= px) lo = m; else hi = m - 1 } return lo }
function baseVisible(W: number): [number, number] { const B = base!; const xs = B.xs; const n = B.items.length; if (!n) return [0, -1]; let lo = 0, hi = n; while (lo < hi) { const m = (lo + hi) >> 1; if (xs[m + 1] <= B.sx) lo = m + 1; else hi = m } const k0 = lo; hi = n; while (lo < hi) { const m = (lo + hi) >> 1; if (xs[m] < B.sx + W) lo = m + 1; else hi = m } return [k0, lo - 1] }
function baseCenterCi(): number { const B = base!; const W = bodyPx(); const k = baseItemAt(W / 2 + B.sx); return k != null ? (B.items[k].kind === 'col' ? (B.items[k] as any).ci : (B.items[k] as any).ci0) : Math.floor(B.cols.length / 2) }
function baseCenterOn(ci: number) { const B = base!; const W = bodyPx(); baseLayout(W); const kk = B.colItem[ci]; if (kk >= 0) B.sx = Math.max(0, Math.min(B.xs[kk] - W / 2, Math.max(0, B.fullW - W))) }
function baseSetZoom(z: number | null, anchorPx: number | null) {
  const B = base!; const W = bodyPx(); const ax = anchorPx != null ? anchorPx : W / 2;
  if (B.mode === 'node') { const k = baseItemAt(ax + B.sx); const ci = k != null ? (B.items[k] as any).ci0 : 0; B.nw = z; baseLayout(W); const kk = B.colItem[ci]; if (kk >= 0) B.sx = Math.max(0, Math.min(B.xs[kk] - ax, Math.max(0, B.fullW - W))); draw(); return } const k = baseItemAt(ax + B.sx); const ciBase = k != null ? (B.items[k].kind === 'col' ? (B.items[k] as any).ci : (B.items[k] as any).ci0) : Math.floor(B.cols.length / 2)
  B.z = z; baseLayout(W); const kk = B.colItem[ciBase]; if (kk >= 0) B.sx = Math.max(0, Math.min(B.xs[kk] - ax, Math.max(0, B.fullW - W))); draw()
}
function baseZoomStep(dir: number, anchorPx: number | null) {
  if (base!.mode === 'node') { const W = bodyPx(); const cur = base!.nw ?? Math.max(1, Math.min(28, W / Math.max(1, base!.items.length))); const nw = Math.max(0.5, Math.min(60, dir > 0 ? cur * 1.5 : cur / 1.5)); baseSetZoom(nw, anchorPx); return }
  const z = base!.zEff; let nz: number | null
  if (dir > 0) { nz = Z_LADDER.find(v => v > z + 1e-9) ?? Z_LADDER[Z_LADDER.length - 1]; if (dir > 1) { const i = Z_LADDER.indexOf(nz); nz = Z_LADDER[Math.min(Z_LADDER.length - 1, i + dir - 1)] } }
  else { const below = Z_LADDER.filter(v => v < z - 1e-9); nz = below.length ? below[below.length - 1] : null }
  if (nz === z) return; baseSetZoom(nz, anchorPx)
}
function baseZoomToCols(i0: number, i1: number) { const B = base!; const W = bodyPx(); const groups = (B.vOnly ? B.groups.filter(gr => gr.variant) : B.groups).filter(gr => gr.to >= i0 && gr.from <= i1); if (!groups.length) return; let z = baseFitZ(groups, W); if (z >= BASE_LETTER_Z) z = Math.min(14, Math.floor(z)); else if (z >= BASE_CELL_Z) z = Math.floor(z); B.z = z; baseLayout(W); const k = B.colItem[i0]; if (k >= 0) B.sx = Math.max(0, Math.min(B.xs[k], Math.max(0, B.fullW - W))); draw() }
let baseVisKey = ''
// 12-15（linear-scroll）: 内容の座標 a..b に掛かる項目（xs[k+1] ≥ a かつ xs[k] ≤ b）の番号の範囲。無ければ [0, −1]
function baseItemsIn(a: number, b: number): [number, number] { const B = base!; const xs = B.xs; const n = B.items.length; if (!n || b < a) return [0, -1]; let lo = 0, hi = n; while (lo < hi) { const m = (lo + hi) >> 1; if (xs[m + 1] < a) lo = m + 1; else hi = m } const k0 = lo; hi = n; while (lo < hi) { const m = (lo + hi) >> 1; if (xs[m] <= b) lo = m + 1; else hi = m } return [k0, lo - 1] }
// 項目 kA..kB が持つ列の範囲（項目は列の順に並ぶ）
function baseItemCols(kA: number, kB: number): [number, number] { const B = base!; if (kB < kA) return [1, 0]; const a = B.items[kA], b = B.items[kB]; return [a.kind === 'col' ? a.ci : a.ci0, b.kind === 'col' ? b.ci : b.ci1] }
// 遺伝子の見出しの端（列の配置 xs ごと）
const spanCaches = new WeakMap<Float64Array, Map<BGene, [number, number] | null>>()
function baseSpanCache(B: BaseState) { let m = spanCaches.get(B.xs); if (!m) { m = new Map(); spanCaches.set(B.xs, m) } return m }
function baseEmitVisible(W: number) {
  if (!(cb.onVisible || cb.onRange) || !base || !($('sync') as HTMLInputElement).checked) return
  const [k0, k1] = baseVisible(W); if (k1 < k0) return; const set = new Set<string>(); for (let k = k0; k <= k1; k++) { const it = base.items[k]; const c = base.cols[it.kind === 'col' ? it.ci : it.ci0]; for (const n of (c.nodes || [])) set.add(n) }
  // 11-17: 以前は 600 個に等間隔で間引いていて、ノードの段（1 画面に 1,000 ノード超）でグラフの塗りが飛び飛びになった。グラフ側は層の名前に直して塗るだけなので 2 万まで送る
  let names = [...set]; if (names.length > 20000) { const step = names.length / 20000; names = Array.from({ length: 20000 }, (_, i) => names[Math.floor(i * step)]) }
  const key = `${k0}:${k1}:${names.length}`; if (key === baseVisKey) return; baseVisKey = key; if (cb.onRange) cb.onRange({ names, colors: null, fit: false, hide: false }); else cb.onVisible?.({ names, sync: true })
}
// 要約の 1 行: 灰の棒＝深さ（塩基を持つリード。サンプルの最大で正規化）、色＝基準と違う塩基の割合（最も多い違う文字の色。2 割未満は薄く）、
// 黒＝欠失の割合（その列に塩基を持つリードもいるときだけ。棒の上に積む）
function drawReadCov(B: BaseState, sm: string, y: number, h: number, k0: number, k1: number, letters: boolean) {
  const C = readCov(B, sm); let mx = 1; for (let i = 0; i < C.dep.length; i++) if (C.dep[i] > mx) mx = C.dep[i]
  for (let kk = k0; kk <= k1; kk++) { const it = B.items[kk]; const x = B.xs[kk], w = Math.max(1, B.xs[kk + 1] - B.xs[kk] - (B.cw >= 8 ? 1 : 0)); const i0 = it.kind === 'col' ? it.ci : it.ci0, i1 = it.kind === 'col' ? it.ci : it.ci1
    let d = 0, m = 0, ch = '', dl = 0; for (let i = i0; i <= i1; i++) { if (C.dep[i] > d) d = C.dep[i]; if (C.dep[i] && C.del[i] > dl) dl = C.del[i]; if (C.dep[i] && C.mis[i] / C.dep[i] > (m && d ? m / d : 0)) { m = C.mis[i]; ch = C.top[i] } }
    if (!d) continue; const bh = Math.max(1, h * d / mx); g.fillStyle = '#c3ccd5'; g.fillRect(x, y + h - bh, w, bh)
    if (dl) { const fd = dl / (d + dl); g.globalAlpha = fd >= 0.2 ? 1 : 0.35; g.fillStyle = '#222'; g.fillRect(x, y + h - bh - Math.max(1, h * fd * 0.5), w, Math.max(1, h * fd * 0.5)); g.globalAlpha = 1 }
    if (m) { const f = m / d; const col = BASE_COLORS[ch.toUpperCase()] || BASE_COLORS.N; g.globalAlpha = f >= 0.2 ? 1 : 0.35; g.fillStyle = col[1]; g.fillRect(x, y + h - bh, w, Math.max(1, bh * f)); g.globalAlpha = 1
      if (letters && f >= 0.2) { g.fillStyle = col[0]; g.fillText(ch, x + w / 2, y + h / 2 + 1) } } }
  for (const ci of C.bias) { const kk = B.colItem[ci]; if (kk < k0 || kk > k1) continue; const x = (B.xs[kk] + B.xs[kk + 1]) / 2; g.fillStyle = '#fff'; g.beginPath(); g.moveTo(x - 5.5, y - 4); g.lineTo(x + 5.5, y - 4); g.lineTo(x, y + 3); g.fill(); g.fillStyle = BIAS_COL; g.beginPath(); g.moveTo(x - 4, y - 3.5); g.lineTo(x + 4, y - 3.5); g.lineTo(x, y + 1.5); g.fill() }   // 12-18: 変異の支持が片方の鎖に偏る列
}
// リードの行（10-29）: 展開＝1 本 1 行、詰める＝サンプルごとに列の範囲が重ならないリードを同じ行へ（貪欲、間は 4 列空ける）、要約＝サンプルごとに 1 行
// ---- 鎖別の本数（12-18）: 画面のリード（サンプルごとに 40 本まで）でなく、範囲を通る全リードを数えたもの（サーバの readTally.ts）----
interface TallyKey { key: string; n: number; np: number; of: number; used: number; maj: string; mp: Uint16Array; mm: Uint16Array; dp: Uint16Array; dm: Uint16Array; alt: number[]; at: Map<number, number>; mis: number[] }
type SBias = { ch: string; p: number; m: number; rp: number; rm: number }
const TCH = 'ACGTN-'
const REV_BG = '#e9e2f7', REV_LINE = '#b7a3de', BIAS_COL = '#5f3dc4'   // 逆鎖のリードの地・線（薄い紫。変異の色より前に出ない濃さ）と、鎖の偏りの印
let tallyAbort: AbortController | null = null
function tallySegs(cols: MsaCol[], rcn: number[]): number[] {
  const rc = new Set(rcn), out: number[] = []; let open = new Map<string, number>()   // ノード → out の中の今の連なりの位置
  cols.forEach((c, ci) => { const nx = new Map<string, number>(); if (c.kind === 'base' && c.so) c.nodes.forEach((n, j) => { const s = c.so![j]; if (s == null || s < 0) return; const id = Number(n.slice(1)); const fl = rc.has(id) ? 1 : 0; const o = open.get(n)
    if (o != null && out[o + 2] + out[o + 4] === ci && (fl ? out[o + 3] - out[o + 4] : out[o + 3] + out[o + 4]) === s) { out[o + 4]++; nx.set(n, o) } else { nx.set(n, out.length); out.push(id, fl, ci, s, 1) } })
    open = nx })
  return out
}
async function loadTally(B: BaseState) {
  tallyAbort?.abort(); const rcn = B.M.rcn; if (!rcn || !B.rows.some(r => (r as any).read)) return   // 古いサーバ（rcn が無い）では数えない
  const ac = tallyAbort = new AbortController(); const segs = tallySegs(B.cols, rcn); if (!segs.length) return
  const r = await fetchReadTally(db, B.cols.length, segs, effReadSel(), ac.signal); if (base !== B || ac.signal.aborted || r.error || !r.keys) return
  B.tally = r.keys.map(k => { const at = new Map<number, number>(); for (let i = 0; i < k.alt.length; i += 4) if (!at.has(k.alt[i])) at.set(k.alt[i], i); return { key: rkey(k), n: k.n, np: k.np, of: k.of, used: k.used, maj: k.maj, mp: u16(k.mp), mm: u16(k.mm), dp: u16(k.dp), dm: u16(k.dm), alt: k.alt, at, mis: B.rows.flatMap((r, mi) => ((r as any).read && rkey((r as any).read) === rkey(k) ? [mi] : [])) } })
  B.covCache = undefined; draw()
}
// 列 ci の文字ごとの本数 [＋, −]（sm='*' は全部の合計）。画面のリードは全リードの一部なので、画面の本数の方が多い列は、行の置き方と集計の数え方が違う列
//   （同じリードが同じノードを 2 度通る反復・窓の端のとばし・同じノードの写しの列）。そのサンプルはその列だけ画面のリードで数える（shown＝true）
interface TallyCol { by: Map<string, [number, number]>; p: number; m: number; shown: boolean }
function tallyAt(B: BaseState, sm: string, ci: number): TallyCol | null {
  if (!B.tally) return null; const by = new Map<string, [number, number]>(); let p = 0, m = 0, any = false, shown = false; const one = new Int32Array(12), sh = new Int32Array(12)
  for (const t of B.tally) { if (sm !== '*' && t.key !== sm) continue; any = true
    one.fill(0); sh.fill(0); const mj = t.maj[ci]; const add = (a: Int32Array, ch: string, x: number, y: number) => { let k = TCH.indexOf(ch); if (k < 0) k = 4; a[2 * k] += x; a[2 * k + 1] += y }
    if (mj !== '?' && mj !== '.') { add(one, mj, t.mp[ci], t.mm[ci]); const i0 = t.at.get(ci); if (i0 != null) for (let i = i0; i < t.alt.length && t.alt[i] === ci; i += 4) add(one, TCH[t.alt[i + 1]], t.alt[i + 2], t.alt[i + 3]) }
    let ns = 0; for (const mi of t.mis) { const r = B.rows[mi]; if (!r) continue; const ch = r.seq[ci]; if (!ch || ch === '.' || ch === '~') continue; ns++; const mn = r.strand === '-'; add(sh, ch.toUpperCase(), mn ? 0 : 1, mn ? 1 : 0) }
    let bad = mj === '?' && ns > 0; const na = t.dp[ci] + t.dm[ci]
    // 本数の少ない文字（1 本・深さの 1 割未満）は応答に無いので 2 本まで許す。間引いて数えたときは部分集合と限らないので割合で
    for (let k = 0; k < 6 && !bad; k++) { const a = one[2 * k] + one[2 * k + 1], b = sh[2 * k] + sh[2 * k + 1]; const slack = Math.max(2, 0.1 * na); if (t.used < t.of ? ns >= 5 && b / ns - (na ? a / na : 0) > 0.5 : b > a + slack) bad = true }
    const u = bad ? sh : one; if (bad) shown = true
    for (let k = 0; k < 6; k++) if (u[2 * k] || u[2 * k + 1]) { const e = by.get(TCH[k]); if (e) { e[0] += u[2 * k]; e[1] += u[2 * k + 1] } else by.set(TCH[k], [u[2 * k], u[2 * k + 1]]) }
    if (bad) { for (let k = 0; k < 6; k++) { p += sh[2 * k]; m += sh[2 * k + 1] } } else { p += t.dp[ci]; m += t.dm[ci] } }
  return any ? { by, p, m, shown } : null
}
// 鎖の偏り: 変異（基準と違う文字）を支持するリードが 5 本以上・深さの 2 割以上で、9 割以上が片方の鎖。かつ偶然では起きにくい（P < 0.001:
//   ほかのリードが 4 本以上あればフィッシャーの正確検定＝ほかのリードも同じように偏っていれば印を付けない、無ければ両方の鎖が半々のときの二項検定）
const LF: number[] = [0]; const lfact = (n: number) => { while (LF.length <= n) LF.push(LF[LF.length - 1] + Math.log(LF.length)); return LF[n] }
function strandP(p: number, m: number, rp: number, rm: number): number {
  const n = p + m, r = rp + rm
  if (r < 4) { let s = 0; for (let k = 0; k <= Math.min(p, m); k++) s += Math.exp(lfact(n) - lfact(k) - lfact(n - k) - n * Math.LN2); return Math.min(1, 2 * s) }
  const P = p + rp, N = n + r; const lp = (a: number) => lfact(P) - lfact(a) - lfact(P - a) + lfact(N - P) - lfact(n - a) - lfact(N - P - n + a) - lfact(N) + lfact(n) + lfact(r)
  const l0 = lp(p); let s = 0; for (let a = Math.max(0, n - (N - P)); a <= Math.min(n, P); a++) { const l = lp(a); if (l <= l0 + 1e-9) s += Math.exp(l) } return Math.min(1, s)
}
function strandBias(t: TallyCol | null, ref: string | null | undefined): SBias | null {
  if (!t || t.shown || !ref || ref === '.' || ref === '~') return null; let best: SBias | null = null
  for (const [ch, [p, m]] of t.by) { const n = p + m; if (ch === ref || ch === 'N' || n < 5 || n < 0.2 * (t.p + t.m) || Math.min(p, m) > 0.1 * n) continue
    if (strandP(p, m, t.p - p, t.m - m) < 0.001 && (!best || n > best.p + best.m)) best = { ch, p, m, rp: t.p - p, rm: t.m - m } }
  return best
}
function tallyLines(B: BaseState, sm: string, ci: number): string[] {
  const nm = sm === '*' ? '全サンプル' : sm; const t = tallyAt(B, sm, ci); if (!t || !B.tally) return []
  if (!(t.p + t.m)) return []; const cmp = baseCmpSeq(); const ks = B.tally.filter(k => sm === '*' || k.key === sm); const thin = ks.some(k => k.used < k.of)
  const L = [`${nm} この列の${t.shown ? '画面のリード（反復や窓の端の列なので、全リードでは数えない）' : thin ? 'リード（間引いて数えた）' : '全リード'} ${fmt(t.p + t.m)} 本（＋${fmt(t.p)}／−${fmt(t.m)}）: ` + [...t.by].sort((a, b) => b[1][0] + b[1][1] - a[1][0] - a[1][1]).map(([ch, [p, m]]) => `${ch === '-' ? '欠失' : ch} ${fmt(p + m)}（＋${fmt(p)}／−${fmt(m)}）`).join('  ')]
  const b = strandBias(t, cmp.seq ? cmp.seq[ci] : null); if (b) L.push(`  ▼ ${b.ch === '-' ? '欠失' : b.ch} を支持するリードが${b.p > b.m ? '＋' : '−'}の鎖に偏っている`)
  return L
}
const spanMemo = new WeakMap<object, [number, number]>()   // 11-27: 行（応答の行のオブジェクト）ごとに 1 回だけ数える（描くたびに 11.7 万列を両端からなめていた）
const firstMemo = new WeakMap<object, [number, string]>()   // 12-15（linear-scroll）: リードの行の最初の塩基の列（描くたびに 14 万列をなめていた）
function readSpan(B: BaseState, mi: number): [number, number] { const row = B.rows[mi]; const hit = spanMemo.get(row); if (hit && (hit as any).s === row.seq) return [hit[0], hit[1]]
  const sq = row.seq; let a = 0, b = sq.length - 1; while (a <= b && sq[a] === '.') a++; while (b >= a && sq[b] === '.') b--; const v: [number, number] = [a, b]; (v as any).s = sq; spanMemo.set(row, v); return [a, b] }
// リードのまとまりの鍵（11-17）: サンプル、ラベル（<db>.rlabel。例: 父由来・母由来）があれば「サンプル · ラベル」
const rkey = (rd: any): string => rd.group != null ? `${rd.sample} · ${rd.group}` : rd.sample
function readLines(B: BaseState, mis: number[]): BaseState['lines'] {
  const nsamp = new Set(mis.map(mi => rkey((B.rows[mi] as any).read))).size; const comb = !effReadSel().length && nsamp > READ_COMBINE   // 全部・サンプルが多い: '*'＝全サンプルを 1 まとまりに
  const bySamp = new Map<string, number[]>(); for (const mi of mis) { const sm = comb ? '*' : rkey((B.rows[mi] as any).read); if (!bySamp.has(sm)) bySamp.set(sm, []); bySamp.get(sm)!.push(mi) }
  const packOf = (lst: number[]) => { const lanes: { end: number; mis: number[] }[] = []; for (const mi of lst) { const [a, b] = readSpan(B, mi); const ln = lanes.find(l => l.end + 4 < a); if (ln) { ln.mis.push(mi); ln.end = b } else lanes.push({ end: b, mis: [mi] }) } return lanes.map(l => l.mis) }
  const packed = [...bySamp.values()].map(packOf); const nPack = packed.reduce((t, l) => t + l.length, 0)
  let mode = ($('bmode') as HTMLSelectElement | null)?.value || 'auto'
  if (mode === 'auto') mode = nPack > 120 ? (focusRead && mis.some(isFocusRead) ? 'pack' : 'cov') : nPack <= 0.7 * mis.length ? 'pack' : 'expand'   // 強調するリードがあるときは要約にしない（行が見えなくなる）
  B.readMode = mode; (B as any).readStat = { n: mis.length, nPack, mode, auto: (($('bmode') as HTMLSelectElement | null)?.value || 'auto') === 'auto' }
  { // 11-25: 自動で選んだ見せ方とその理由をバーの選択欄に出す（自動＝詰めた行が 120 を超えると要約、詰めて 3 割以上減るなら詰める、それ以外は展開。10-29 からの規則）
    const sl = $('bmode') as HTMLSelectElement | null; const op = sl?.querySelector('option[value=auto]') as HTMLOptionElement | null
    if (sl && op) { const nm: Record<string, string> = { cov: 'Summary', pack: 'Pack', expand: 'Expand' }; const auto = sl.value === 'auto'
      op.textContent = auto ? `Auto: ${nm[mode] ?? mode}` : 'Auto'; sl.style.width = auto ? '128px' : '80px'
      sl.title = `リードの表示（今 ${mis.length.toLocaleString()} 本、サンプルごとに詰めると ${nPack.toLocaleString()} 行）。` + (auto ? (mode === 'cov' ? '自動: 詰めても 120 行を超えるので要約（サンプルごとに 1 行）。1 本ずつ見るには Expand か Pack を選ぶ' : mode === 'pack' ? '自動: 詰めると行が 3 割以上減るので詰める' : '自動: 1 本 1 行') : '展開＝1 本 1 行、詰める＝重ならないリードを同じ行に、要約＝サンプルごとに深さと違う塩基の割合') } }
  if (mode === 'cov') return [...bySamp.keys()].map(sm => ({ hid: -1, mi: bySamp.get(sm)![0], cov: sm }))
  const sms = [...bySamp.keys()]
  if (mode === 'pack') return packed.flatMap((lanes, k) => lanes.map(l => ({ hid: -1, mi: l[0], pack: l, sm: sms[k] })))
  return mis.map(mi => ({ hid: -1, mi }))
}
// 要約の集計: サンプルの全リードについて、列ごとの深さ（塩基を持つリード）・基準と違う塩基の数と最も多い文字・欠失（-）の数。
// 欠失は「その列に塩基を持つリードがいる」ときだけ意味がある（リードの範囲の内側でも、株に無い経路を通って列を持たないだけのことが多い）
function readCov(B: BaseState, sm: string) {
  const cmp = baseCmpSeq(); const key = sm + '|' + (cmp.row ?? 'major'); if (!B.covCache) B.covCache = new Map(); const hit = B.covCache.get(key); if (hit) return hit
  const n = B.cols.length; const dep = new Uint16Array(n), mis = new Uint16Array(n), del = new Uint16Array(n); const cnt: Map<string, number>[] = new Array(n); let nr = 0
  B.rows.forEach((r, mi) => { const rd = (r as any).read; if (!rd || (sm !== '*' && rkey(rd) !== sm)) return; nr++; const sq = B.norm[mi] || r.seq; const [a, b] = readSpan(B, mi)
    for (let i = a; i <= b; i++) { const ch = sq[i]; if (!ch || ch === '.' || ch === '~') continue; if (ch === '-') { del[i]++; continue } dep[i]++; const ref = cmp.seq ? cmp.seq[i] : null; if (ref && ref !== '-' && ch !== ref) { mis[i]++; if (!cnt[i]) cnt[i] = new Map(); cnt[i].set(ch, (cnt[i].get(ch) || 0) + 1) } } })
  const top = Array.from({ length: n }, (_, i) => { const m = cnt[i]; if (!m) return ''; let best = '', bn = 0; for (const [ch, c] of m) if (c > bn) { bn = c; best = ch } return best })
  // 12-18: 全リードの集計が届いていれば、画面のリードでなくそれで描く（写しの列はそのまま）。bias＝鎖の偏りの印を付ける列
  const bias: number[] = []; let pb = ''
  if (B.tally) { const ks = B.tally.filter(t => sm === '*' || t.key === sm); if (ks.length) { nr = ks.reduce((s, t) => s + t.n, 0)
    for (let i = 0; i < n; i++) { const t = tallyAt(B, sm, i); if (!t || !(t.p + t.m)) continue; const dl = t.by.get('-'); del[i] = dl ? dl[0] + dl[1] : 0; dep[i] = t.p + t.m - del[i]; const ref = cmp.seq ? cmp.seq[i] : null; mis[i] = 0; top[i] = ''
      if (ref && ref !== '-') { let bn = 0; for (const [ch, [p, m]] of t.by) { if (ch === ref || ch === '-') continue; mis[i] += p + m; if (p + m > bn) { bn = p + m; top[i] = ch } } }
      const b = strandBias(t, ref); if (b && !(b.ch === '-' && i && pb === '-')) bias.push(i); pb = b ? b.ch : '' } } }   // 続く欠失の列は先頭にだけ付ける
  const res = { dep, mis, del, top, n: nr, bias }; B.covCache.set(key, res); return res
}
function readItemSpan(B: BaseState, mi: number, k0: number, k1: number): [number, number] { const [a, b] = readSpan(B, mi); if (b < a) return [1, 0]; return [Math.max(k0, B.colItem[a]), Math.min(k1, B.colItem[b])] }
// 描画（塩基の段）: 上段＝ノードの箱と基準の配列、行＝通過（木の順、同じ株の ·2 は続けて）、セル＝塩基（基準と同じなら ·）、区画＝アレル色
function drawBaseCore() {
  const B = base!; setHdr(B); const W = cv.parentElement!.clientWidth; const gOn = B.genes.length > 0 && showGenes(); const AH = annH(B); TOP = (gOn ? BH_TOP + OGH + 2 : BH_TOP) + AH; ROW = gOn ? 17 : 13
  // 11-17: 系統樹の順では、木の葉を株でなく通過の行（·k の写しも 1 本ずつ）にする（baseRowTree）。何回目の通過かを問わず合意に近い行が上、
  //   ほとんど欠けた行（縦列反復の端の写しなど）は下にまとまる。名前の順では従来どおり株の下に続けて
  B.lines = []; const rt = ($('order') as HTMLSelectElement).value === 'tree' && reclusterOn() ? baseRowTree(B) : null
  if (rt) for (const mi of rt.order) B.lines.push({ hid: B.hidOfRow.get(mi)!, mi })
  else { for (const hid of hapOrder) for (const mi of (B.rowsOf.get(hid) || [])) B.lines.push({ hid, mi })   // 11-28: 既定は上の段の行の順（同じ株の 2 本目以降の行はその株のすぐ下）
    // 上の段に無い株の行は末尾に（まとめた枝の株は代表の行で表すので出さない＝上の段と同じ）
    const inOrd = new Set(hapOrder); for (const ms of groupOf.values()) for (const h of ms) inOrd.add(h)
    for (const [hid, ms] of B.rowsOf) if (!inOrd.has(hid)) for (const mi of ms) B.lines.push({ hid, mi }) }
  { const rr = B.rows.map((r, mi) => ({ r, mi })).filter(e => (e.r as any).read); const first = (sq: string) => { for (let i = 0; i < sq.length; i++) if (sq[i] !== '.' && sq[i] !== '-') return i; return 1e9 }
    const fst = new Map<number, number>(); for (const e of rr) { const hit = firstMemo.get(e.r); if (hit && hit[1] === e.r.seq) fst.set(e.mi, hit[0]); else { const v = first(e.r.seq); firstMemo.set(e.r, [v, e.r.seq]); fst.set(e.mi, v) } }   // 12-15: 行ごとに 1 回だけ数える   // 11-27: 比較のたびに配列をなめていた（窓 11.7 万列・リード 200 本で 0.5 秒）
    rr.sort((a, b) => (isFocusRead(b.mi) ? 1 : 0) - (isFocusRead(a.mi) ? 1 : 0) || (rkey((a.r as any).read) < rkey((b.r as any).read) ? -1 : rkey((a.r as any).read) > rkey((b.r as any).read) ? 1 : 0) || fst.get(a.mi)! - fst.get(b.mi)!)
    if (($('breads') as HTMLInputElement | null)?.checked !== false && rr.length) B.lines.push(...readLines(B, rr.map(e => e.mi))) }   // リード（10-28）: 株の行の下に、サンプル・開始位置の順。10-29: 展開・詰める・要約
  if (B.sortCi.length) {   // 選んだサイトの塩基で並べ替え（複数なら先のサイトを優先。塩基の順は A, C, G, T, その他, 欠け。木の順を基準に安定）
    const rank = (ch: string | undefined) => ch === 'A' ? 0 : ch === 'C' ? 1 : ch === 'G' ? 2 : ch === 'T' ? 3 : (!ch || ch === '-' || ch === '.' || ch === '~') ? 5 : 4
    const gIdx = new Map<string, number>(); for (const h of hapOrder) { const kk = grpKeyOf.get(h); if (kk != null && !gIdx.has(kk)) gIdx.set(kk, gIdx.size) } const gi = (ln: BaseState['lines'][number]) => gIdx.get(grpKeyOf.get(ln.hid) ?? '') ?? 1e9
    B.lines = B.lines.map((ln, k) => ({ ln, k })).sort((p, q) => { if (gIdx.size) { const d0 = gi(p.ln) - gi(q.ln); if (d0) return d0 } for (const ci of B.sortCi) { const d = rank((B.norm[p.ln.mi] || B.rows[p.ln.mi].seq)[ci]?.toUpperCase()) - rank((B.norm[q.ln.mi] || B.rows[q.ln.mi].seq)[ci]?.toUpperCase()); if (d) return d } return p.k - q.k }).map(e => e.ln)
  }
  { const pl: BaseState['lines'] = []; for (const hid of pinnedHids()) for (const mi of (B.rowsOf.get(hid) || [])) pl.push({ hid, mi, pin: true }); nPinRows = pl.length; if (pl.length) B.lines = [...pl, ...B.lines] }   // 固定した株の写し
  // 行の高さ（11-11）: 株の行は ROW、リードの行は余白なし（セルの高さだけ。文字が読める倍率なら 11 px、それ以外は 7 px）。要約の行は ROW
  const Wb = W - LAB - 4; baseLayout(Wb)
  const RRH = B.cw >= 5 ? 11 : 7; const isRead = (ln: BaseState['lines'][number]) => !ln.cov && (ln.hid < 0 || !!(B.rows[ln.mi] as any).read)
  rowTop = []; rowHgt = []; pinSec = null; grpHdrs = []; { let yy = TOP; let prevH = -1; B.lines.forEach((ln, k) => { if (!ln.pin && !isRead(ln) && ln.hid >= 0) { const lb = grpLabelAt(prevH, ln.hid); if (lb) { grpHdrs.push({ y: yy, label: lb }); yy += GH } prevH = ln.hid } const h = isRead(ln) ? RRH : ROW; rowTop.push(yy); rowHgt.push(h); yy += h; if (k === nPinRows - 1) { yy += PIN_SEP; pinSec = { y: TOP, h: yy - TOP } } }) }
  { const AHx = AH; hdrStrips = []; const add = (id: string, a: number, b: number) => { if (b > a) hdrStrips.push({ id, y: a, h: b - a }) }
    add('node', 0, BH_REF >= 0 ? BH_REF : BH_MARK); if (BH_REF >= 0) add('ref', BH_REF, BH_MARK); add('mark', BH_MARK, BH_A)
    if (AHx && B.ann) { add('rep', BH_A, BH_A + ANN_REP_H); B.ann.samples.forEach((sm, si) => add('giab:' + sm, BH_A + ANN_REP_H + si * ANN_VAR_H, si === B.ann!.samples.length - 1 ? BH_A + AHx : BH_A + ANN_REP_H + (si + 1) * ANN_VAR_H)) }
    const gy = BH_A + AHx; if (gOn) add('genes', gy, gy + OGH + 2); add('info', gOn ? gy + OGH + 2 : gy, TOP) }
  const H = rowsBottom() + 20
  surface(W, H)
  const cmp = baseCmpSeq(); const cw = B.cw
  const baseTf = g.getTransform()   // 11-27（linear-speed）: ホバーの強調だけを描き直すときに同じ変換に戻す
  // 12-15（linear-scroll）: 背景から行・注釈までを閉包 body にし、横スクロールでは新しく見えた帯だけをこれで描く（baseScrollPaint）。
  //   vx0..vx1＝描く横の範囲（内容の座標）。全部を描くときは −∞..∞。帯のときは外側を clip で切るので、範囲の外の項目を省いても画素は変わらない
  //   （項目の範囲は帯より 8 px 広く取る。項目の箱より外へはみ出して描くもの＝挿入・継ぎ目・VEP・機能喪失の枠は、範囲で絞らない）
  const body = (vx0: number, vx1: number) => {
  g.fillStyle = '#fafafa'; g.fillRect(0, 0, W, H)
  let [k0, k1] = baseVisible(Wb); if (vx0 > -Infinity) { const [a, b] = baseItemsIn(vx0 - 8, vx1 + 8); k0 = Math.max(k0, a); k1 = Math.min(k1, b) }
  const lo0 = Math.max(B.sx, vx0 - 8), hi0 = Math.min(B.sx + Wb, vx1 + 8)   // 見えている範囲（以前の B.sx..B.sx+Wb）と帯の重なり
  g.fillStyle = '#666'; g.font = '10px system-ui'; const htxt = (`Bases レベル ${B.label} · 行 ${B.lines.length}（通過）· 基準 ${cmp.row != null ? ('参照 ' + B.rows[cmp.row].label) : '多数派'}` + (B.sortCi.length ? ` · 並べ替え: サイト ${B.sortCi.map(ci => (B.cols[ci].nodes || [])[0] || ci).join(', ')}（列見出しのクリックで追加／解除）` : ' · 列見出しのクリック＝そのサイトで並べ替え')); g.fillText(htxt, LAB + 2, TOP - CNT - 2); if (vx0 === -Infinity) baseHdrW = g.measureText(htxt).width
  g.save(); g.beginPath(); g.rect(LAB, 0, W - LAB, H); g.clip(); g.translate(LAB - B.sx, 0)
  // 上段（11-11 に詰めた）: ノードの箱（BH_BOX..+12）、基準の配列（BH_REF..+14）、底の印（BH_MARK..+5）
  // 見出し（11-12）: ノードの箱（区画の濃淡と境目。複数ノードを重ねた群＝濃い、写しの列＝薄い橙、畳んだ群＝灰みの青。名前と bp はホバーで）、
  //   参照／変異の印（上半分 青緑＝参照が通る、下半分 橙＝行間で違う）
  B.groups.forEach((gr, k) => { if (gr.x1 <= gr.x0 || gr.x1 < lo0 || gr.x0 > hi0) return; const w = gr.x1 - gr.x0; const folded = foldOn() && gr.foldable && B.zEff * gr.n > w + 1
    g.fillStyle = (gr as any).cp ? '#fbe3c4' : gr.nodes.length > 1 ? '#b9c7d1' : folded ? '#d8e0e6' : (k % 2 ? '#e7ecf0' : '#eef2f5'); g.fillRect(gr.x0, BH_BOX, w, BH_BOXH)
    if (w >= 3) { g.fillStyle = '#d3dbe1'; g.fillRect(gr.x0, BH_BOX, 1, BH_BOXH) }
    if (gr.rb) { g.fillStyle = '#0d9488'; g.fillRect(gr.x0, BH_MARK, w, 2) }
    if (gr.variant) { g.fillStyle = '#d98200'; g.fillRect(gr.x0 + (w >= 3 ? 1 : 0), BH_MARK + 2, Math.max(1, w - (w >= 3 ? 2 : 0)), 2) } })
  for (const ci of B.sortCi) { const k = B.colItem[ci]; if (k < 0) continue; const x = B.xs[k], w = Math.max(2, B.xs[k + 1] - B.xs[k]); g.fillStyle = 'rgba(255,20,147,.9)'; g.fillRect(x, 4, w, 3); g.beginPath(); g.moveTo(x + w / 2 - 4, 0); g.lineTo(x + w / 2 + 4, 0); g.lineTo(x + w / 2, 5); g.fill() }   // 並べ替えに使うサイト（マゼンタ）
  if (cmp.seq && BH_REF >= 0) { const y = BH_REF, h = BH_REFH; const fpx = baseFontPx(cw, h); g.font = `bold ${fpx}px ui-monospace, monospace`; g.textAlign = 'center'; g.textBaseline = 'middle'
    for (let k = k0; k <= k1; k++) { const it = B.items[k]; const x = B.xs[k], w = B.xs[k + 1] - B.xs[k] - (cw >= 8 ? 1 : 0)
      if (it.kind === 'blk') { const a = baseBlkCmp(it); g.fillStyle = a >= 0 ? SITES_COLORS[Math.min(a, SITES_COLORS.length - 1)] : '#eef2f5'; g.fillRect(x, y + 1, w, h - 2); if (w >= 26) { g.fillStyle = a >= 0 ? '#fff' : '#64707c'; g.font = `bold ${Math.min(fpx, 10)}px ui-monospace, monospace`; g.fillText(fmtBpShort(it.n), x + w / 2, y + h / 2 + 1); g.font = `bold ${fpx}px ui-monospace, monospace` } continue }
      const ch = cmp.seq[it.ci]; if (!ch || ch === '-' || ch === '.') { g.fillStyle = '#eef2f5'; g.fillRect(x, y + 1, w, h - 2); continue } if (ch === '~') { g.fillStyle = '#d3dbe1'; g.fillRect(x, y + 1, w, h - 2); continue }
      const col = BASE_COLORS[ch.toUpperCase()] || BASE_COLORS.N; g.fillStyle = col[1]; g.fillRect(x, y, w, h); if (cw >= 5 && fpx >= 8) { g.fillStyle = col[0]; g.fillText(ch, x + w / 2, y + h / 2 + 1) } }
    g.textBaseline = 'alphabetic'; g.textAlign = 'left' }
  // 行
  const hcell = gOn ? 12 : ROW - 2; const fpx = baseFontPx(cw, hcell); const letters = cw >= 5 && fpx >= 8; const diff = ($('bdiff') as HTMLInputElement).checked; const BE = gOn ? ensureEffects() : null
  B.lines.forEach((ln, k) => { if (rowTop[k] + rowHgt[k] < curOff - 40 || rowTop[k] > curY1 + 40) return; const rd = rowHgt[k] !== ROW || (isRead(ln) && RRH === ROW); const y = rd ? rowTop[k] : rowTop[k] + 1, h = rd ? rowHgt[k] : hcell
    g.fillStyle = k % 2 ? 'rgba(0,0,0,.03)' : 'rgba(0,0,0,0)'; g.fillRect(B.sx, rowTop[k], Wb, rowHgt[k])
    g.font = `bold ${fpx}px ui-monospace, monospace`; g.textAlign = 'center'; g.textBaseline = 'middle'
    if (ln.cov) { drawReadCov(B, ln.cov, y, h, k0, k1, letters); g.textAlign = 'left'; g.textBaseline = 'alphabetic'; return }
    for (const mi of (ln.pack || [ln.mi])) { const row = B.rows[mi]; const inv = B.inv[mi]; const rd_ = !!(row as any).read; const rv = rd_ && row.strand === '-'; const sameBg = rv ? REV_BG : '#e7ecf0'; const nseq = B.norm[mi] || row.seq; const [ka, kb] = ln.pack ? readItemSpan(B, mi, k0, k1) : [k0, k1]; if (kb < ka) continue
      if (ln.pack) { const xa = B.xs[ka], xb = B.xs[kb + 1]; g.fillStyle = rv ? REV_LINE : '#a7b4c1'; g.fillRect(xa, y + h / 2 - 0.5, Math.max(1, xb - xa), 1); g.fillStyle = '#16325c'; const [ra, rb] = readSpan(B, mi); if (B.colItem[ra] === ka) g.fillRect(xa, y, 1, h); if (B.colItem[rb] === kb) g.fillRect(xb - 1, y, 1, h) }   // 詰めた行: リードの範囲に細い線と両端の印（中の欠失は線の上の空白、別のリードとの間は線の無い空白）
    for (let kk = ka; kk <= kb; kk++) { const it = B.items[kk]; const x = B.xs[kk], w = B.xs[kk + 1] - B.xs[kk] - (cw >= 8 ? 1 : 0)
      if (it.kind === 'blk') { const a = baseBlkAllele(it, mi); if (a === -3) { g.fillStyle = '#f4cccc'; g.fillRect(x, y + 1, w, h - 2); continue } if (a < 0) continue; const same = diff && baseBlkCmp(it) === a; g.fillStyle = same ? sameBg : SITES_COLORS[Math.min(a, SITES_COLORS.length - 1)]; g.fillRect(x, y + 1, w, h - 2)
        if (inv.size) for (let i = it.ci0; i <= it.ci1; i++) if (inv.has(i)) { g.fillStyle = '#7c3aed'; g.fillRect(x, y, w, 2); break } continue }
      const ch = nseq[it.ci]; if (ch === '-' || ch === undefined) continue
      if (ch === '.') { g.fillStyle = '#e7ecf0'; g.fillRect(x + Math.max(0, w / 2 - 1), y + h / 2 - 1, Math.min(2, w), 2); continue }
      if (ch === '~') { g.fillStyle = '#d3dbe1'; g.fillRect(x, y + 2, w, h - 4); continue }
      // 12-22: リードの行の逆位の帯の中は、列の向きに対するリードの向きが行の鎖と逆（全リードの鎖別の本数と同じ数え方）。地と下辺の線をその向きで
      const isInv = inv.has(it.ci), rvc = rd_ ? rv !== isInv : rv
      if (diff && cmp.seq && cmp.seq[it.ci] === ch) { g.fillStyle = rd_ ? (rvc ? REV_BG : '#e7ecf0') : isInv ? '#e4dbf7' : sameBg; g.fillRect(x, y, w, h); if (letters) { g.fillStyle = isInv ? '#7c3aed' : '#64707c'; g.fillText('·', x + w / 2, y + h / 2 + 1) } if (isInv) { g.fillStyle = '#7c3aed'; g.fillRect(x, y, w, 2) } continue }   // 逆向きに通った同じノード＝一致だが紫の帯で逆位と示す
      const col = BASE_COLORS[ch.toUpperCase()] || BASE_COLORS.N; g.fillStyle = col[1]; g.fillRect(x, y, w, h); if (letters) { g.fillStyle = col[0]; g.fillText(ch, x + w / 2, y + h / 2 + 1) }
      if (rvc && !diff) { g.fillStyle = REV_LINE; g.fillRect(x, y + h - 2, w, 2) }   // 全部の塩基に色を塗る見せ方では地が見えないので、下辺の線で
      if (inv.has(it.ci)) { g.fillStyle = '#7c3aed'; g.fillRect(x, y, w, 2) } }
    { const vm = baseVep.get(mi); if (vm) for (const [ci, t] of vm) { const kk = B.colItem[ci]; if (kk < 0) continue; const x = B.xs[kk]; if (x < B.sx - 2 || x > B.sx + Wb + 2) continue   // 11-24: このブラウザで問い合わせた VEP の結果
      g.fillStyle = '#0b5394'; g.beginPath(); g.moveTo(x - 3, y - 1); g.lineTo(x + 3, y - 1); g.lineTo(x, y + 3); g.fill(); g.font = '8px system-ui'; g.fillText(t, x + 4, y + 6) } }
    for (const b of (B.brk[mi] || [])) { const kk = B.colItem[b.ci]; if (kk < 0) continue; const x = B.xs[kk]; if (x < B.sx - 2 || x > B.sx + Wb + 2) continue; g.fillStyle = '#111'; g.fillRect(x - 1, y - 1, 2, h + 2) }   // 継ぎ目（同じコンティグの離れた範囲を繋いだ所）
    for (const [ci, side, isq, lab] of ((row as any).rins || []) as [number, number, string, string?][]) { const x = baseInsX(ci, side); if (x == null || x < B.sx - 4 || x > B.sx + Wb + 4) continue; const lw = isq.length >= 10 ? 3 : 2; g.fillStyle = lab ? '#d35400' : '#e11d74'; g.fillRect(x - lw / 2, y - 1, lw, h + 2); g.beginPath(); g.moveTo(x - 3.5, y - 1); g.lineTo(x + 3.5, y - 1); g.lineTo(x, y + 3); g.fill() }   // リードだけの挿入（10-29。列が無いので列の境界に印。太い＝10 bp 以上）
    const EC = BE ? BE.code.get(mi) : null; if (EC) for (let kk = ka; kk <= kb; kk++) { const it = B.items[kk]; const ec = it.kind === 'col' ? EC[it.ci] : effMaxIn(EC, it.ci0, it.ci1); if (!ec) continue; g.fillStyle = EFF_COL[ec]; g.fillRect(B.xs[kk], y + h - (ec === 8 ? 1 : 3), Math.max(1, B.xs[kk + 1] - B.xs[kk] - (cw >= 8 ? 1 : 0)), ec === 8 ? 1 : 3) }   // 変異の効果（下辺。その行の遺伝子帯のすぐ上に。10-28: 上辺だと上の行の遺伝子帯と組に見えた）
    }
    g.textAlign = 'left'; g.textBaseline = 'alphabetic' })
  // 遺伝子: 見出しのトラック（遺伝子ごとに矢印、CDS の列は濃く）と、行の下の帯（その株の遺伝子: CDS 濃い・エキソン薄い・他は細い線）
  if (gOn) {
    const y0 = BH_A + AH; const xOfCol = (ci: number): [number, number] | null => { const kk = B.colItem[ci]; if (kk < 0) return null; return [B.xs[kk], B.xs[kk + 1]] }
    const spanC = baseSpanCache(B)   // 12-15: 遺伝子の端（列の配置が同じなら同じ）を描くたびに数え直さない
    const span = (bg: BGene): [number, number] | null => { const hit = spanC.get(bg); if (hit !== undefined) return hit; let lo = Infinity, hi = -Infinity; for (let ci = bg.c0; ci <= bg.c1; ci++) { if (!gCol(bg, ci)) continue; const r = xOfCol(ci); if (!r) continue; if (r[0] < lo) lo = r[0]; if (r[1] > hi) hi = r[1] } const v: [number, number] | null = hi > lo ? [lo, hi] : null; spanC.set(bg, v); return v }
    // 12-15: 列ごとの繰り返しは、見える（clip の内側に掛かる）項目の列だけ。以前は遺伝子の全長（MAPT で 13 万列）を毎回なめていた。省いた列は画面の外なので画素は同じ
    const [hA, hB] = baseItemsIn(Math.max(B.sx - 1, vx0 - 8), Math.min(B.sx + Wb + 5, vx1 + 8)); const [hc0, hc1] = baseItemCols(hA, hB)
    g.fillStyle = '#f3f6f7'; g.fillRect(B.sx, y0, Wb, OGH)
    const seen = new Set<number>()
    for (const bg of B.genes) { if (seen.has(bg.g.gid)) continue; seen.add(bg.g.gid); const sp = span(bg); if (!sp || sp[1] < lo0 || sp[0] > hi0) continue; const col = geneColor(bg.g); const right = bg.g.fwd
      g.fillStyle = col; g.globalAlpha = .45; g.fillRect(sp[0], y0 + 3, sp[1] - sp[0], OGH - 6); g.globalAlpha = 1
      // 11-28（linear-speed）: 区画（ノード段ではノード）ごとに列の数だけ同じ矩形を描いていた（v1 の 50 kb 窓で 1 回の描画に 160 万回）。
      //   同じ矩形が続き、矩形の左右の端が装置の画素の境に乗る（どの画素も全部覆う）とき、不透明（CDS、alpha 1）は 2 回目以降を、半透明（エキソン、alpha 0.7）は
      //   9 回目以降を省く。不透明は重ねても画素が変わらず、alpha 0.7 は 1 回ごとに色との差が 0.3 倍になり、8 回で 255 × 0.3^8 ＝ 0.002 未満（8 ビットでは色そのもの）。
      //   端が画素の途中にある（ノードの幅が 1.6 px など）ときは、端の画素は一部しか覆わず重ねるたびに少しずつ変わるので、従来どおり全部描く
      const tf = g.getTransform(); const fullPx = (a0: number, b0: number) => { const u = tf.a * a0 + tf.e, v = tf.a * b0 + tf.e; return tf.b === 0 && tf.c === 0 && Number.isInteger(tf.d) && Number.isInteger(tf.f) && Number.isInteger(y0) && Math.abs(u - Math.round(u)) < 1e-9 && Math.abs(v - Math.round(v)) < 1e-9 }
      let lastK = -1, lastKd = 0, run = 0; const busy: [number, number][] = []
      for (let ci = Math.max(bg.c0, hc0); ci <= Math.min(bg.c1, hc1); ci++) { const kd = gKind(bg, ci); if (kd !== 1 && kd !== 2) { lastK = -1; continue } const kk = B.colItem[ci]; const r = xOfCol(ci); if (!r) { lastK = -1; continue }
        { const q = busy[busy.length - 1]; if (q && r[0] <= q[1] + 1) { if (r[1] > q[1]) q[1] = r[1] } else busy.push([r[0], r[1]]) }
        if (kk === lastK && kd === lastKd) { run++; if (fullPx(r[0], r[1]) && (kd === 1 || run >= 8)) continue } else { lastK = kk; lastKd = kd; run = 0 }
        g.fillStyle = col; g.globalAlpha = kd === 1 ? 1 : .7; g.fillRect(r[0], y0 + (kd === 1 ? 1 : 4), Math.max(1, r[1] - r[0]), kd === 1 ? OGH - 2 : OGH - 8); g.globalAlpha = 1 }
      chevrons(sp[0], Math.max(sp[0], lo0), Math.min(sp[1], hi0), y0 + OGH / 2, 3.5, right, col, busy)
      const w = sp[1] - sp[0]; if (w >= 10) { g.fillStyle = '#fff'; g.beginPath(); if (right) { g.moveTo(sp[1] - 5, y0 + 2); g.lineTo(sp[1] - 1, y0 + OGH / 2); g.lineTo(sp[1] - 5, y0 + OGH - 2) } else { g.moveTo(sp[0] + 5, y0 + 2); g.lineTo(sp[0] + 1, y0 + OGH / 2); g.lineTo(sp[0] + 5, y0 + OGH - 2) } g.fill() }
      const nm = bg.g.name || bg.g.locus || ''; g.font = '8px system-ui'; const tw = g.measureText(nm).width; if (nm && w >= tw + 12) { g.fillStyle = '#111'; g.fillText(nm, sp[0] + (right ? 3 : 7), y0 + OGH - 3) } }
    const [rA, rB] = baseItemsIn(lo0, hi0); const [rc0, rc1] = baseItemCols(rA, rB)   // 12-15: 行の遺伝子の帯も見える項目の列だけ（以前は遺伝子の全長 × 行）
    B.lines.forEach((ln, k) => { if (rowTop[k] + rowHgt[k] < curOff - 40 || rowTop[k] > curY1 + 40) return; const gs = B.genesByHid.get(ln.hid); if (!gs || isRead(ln)) return; const y = rowTop[k] + ROW - 4
      // 1 つの区画（畳んだ群・俯瞰の群）に複数の列が入るので、区画ごとに 1 回だけ、区画の中で最も強い種類（CDS > エキソン > イントロン）で描く
      // （10-28: 列ごとに同じ区画を重ね塗りしていたので、変異の無い群＝区画だけ濃く（以前は太く）見えた）
      for (const bg of gs) { const col = geneColor(bg.g); const best = new Map<number, number>()
        for (let ci = Math.max(bg.c0, rc0); ci <= Math.min(bg.c1, rc1); ci++) { if (!gCol(bg, ci)) continue; const kk = B.colItem[ci]; if (kk < 0) continue; const kd = gKind(bg, ci) || 3; const cur = best.get(kk); if (cur == null || kd < cur) best.set(kk, kd) }
        for (const [kk, kd] of best) { const x0 = B.xs[kk], x1 = B.xs[kk + 1]; if (x1 < lo0 || x0 > hi0) continue
          g.fillStyle = col; g.globalAlpha = kd === 1 ? 1 : kd === 2 ? .55 : .25; g.fillRect(x0, y + (kd === 1 ? 0 : kd === 2 ? .5 : 1), Math.max(1, x1 - x0), kd === 1 ? 3 : kd === 2 ? 2 : 1) } }   // CDS 3 px・エキソン 2 px・イントロン 1 px
      g.globalAlpha = 1
      // 11-28: 機能喪失の目安の枠（Blocks と同じ色・線種）。その遺伝子を持つ行（bg.mi）にだけ
      for (const bg of gs) { if (bg.mi !== ln.mi) continue; const lk = lofKind(bg.g); if (!lk) continue; let lo = Infinity, hi = -Infinity
        for (let ci = bg.c0; ci <= bg.c1; ci++) { if (!gCol(bg, ci)) continue; const kk = B.colItem[ci]; if (kk < 0) continue; if (B.xs[kk] < lo) lo = B.xs[kk]; if (B.xs[kk + 1] > hi) hi = B.xs[kk + 1] }
        if (!(hi > lo) || hi < B.sx || lo > B.sx + Wb) continue; const a = Math.max(lo, B.sx - 4), b = Math.min(hi, B.sx + Wb + 4)
        g.strokeStyle = lk === 'refdiff' ? '#f39c12' : lk === 'cutasm' ? '#6c757d' : '#d62728'; g.lineWidth = lk === 'refdiff' ? 1 : 1.2; if (lk === 'cutdel' || lk === 'cutasm') g.setLineDash([5, 2]); else if (lk !== 'solid') g.setLineDash([2, 2]); g.strokeRect(a + .5, y - 1.5, Math.max(2, b - a - 1), 6); g.setLineDash([]); g.lineWidth = 1 } })
    // 11-28: 事象の原因のノードの列に印（機能喪失の目安を持つ行だけ）。終止獲得・終止喪失・開始喪失・フレームシフト＝赤、ミスセンス＝橙、読み枠を保つ indel＝青。
    //   9 割以上の株が同じ事象（参照が外れ値）は薄く。ノードの中に変異の効果（Effects）の赤の種類の列があればそこを太い枠で、無ければノードの列の範囲を枠で
    if (B.lofr && B.lofr.size) { const ECOL = (ty: number) => VEV_COLOR[ty] ?? '#c0392b'   // 11-28: Blocks・Anchors と同じ色（終止喪失は紫）
      B.lines.forEach((ln, k) => { if (ln.cov || ln.pack || isRead(ln) || rowTop[k] + rowHgt[k] < curOff - 40 || rowTop[k] > curY1 + 40) return; const r = B.lofr!.get(ln.mi); if (!r) return
        const y = rowTop[k] + 1, h = hcell; const EC = BE ? BE.code.get(ln.mi) : null
        for (const v of r.evs) { if (!v.cols.length) continue; let lo = Infinity, hi = -Infinity; for (const ci of v.cols) { const kk = B.colItem[ci]; if (kk < 0) continue; if (B.xs[kk] < lo) lo = B.xs[kk]; if (B.xs[kk + 1] > hi) hi = B.xs[kk + 1] }
          if (!(hi > lo) || hi < B.sx - 6 || lo > B.sx + Wb + 6) continue; const col = ECOL(v.e[0]); const big = VEV_LOF(v.e[0]); g.globalAlpha = v.e[5] & 1 ? 0.45 : 1
          const red = EC && big ? v.cols.filter(ci => { const c = EC[ci]; return c === 3 || c === 4 || c === 5 || c === 6 }) : []
          g.strokeStyle = col; g.lineWidth = big ? 2 : 1.5
          if (red.length) { const ks = [...new Set(red.map(ci => B.colItem[ci]).filter(kk => kk >= 0))].sort((p2, q2) => p2 - q2); let i = 0
            while (i < ks.length) { let j = i; while (j + 1 < ks.length && ks[j + 1] === ks[j] + 1) j++; const xa = B.xs[ks[i]], xb = B.xs[ks[j] + 1]; g.lineWidth = 2.5; g.strokeRect(xa - 1, y - 1.5, Math.max(2, xb - xa) + 2, h + 3); i = j + 1 }
            if (hi - lo > 8) { g.lineWidth = 1; g.setLineDash([2, 2]); g.strokeRect(lo + .5, y - .5, Math.max(2, hi - lo - 1), h + 1); g.setLineDash([]) } }
          else g.strokeRect(lo - .5, y - 1, Math.max(2, hi - lo) + 1, h + 2)
          const cx = (lo + hi) / 2; g.fillStyle = col; g.beginPath(); g.moveTo(cx - 3.5, rowTop[k] - 2.5); g.lineTo(cx + 3.5, rowTop[k] - 2.5); g.lineTo(cx, rowTop[k] + 2); g.fill()   // 列の上の小さな三角（俯瞰でも見つかるように）
          g.globalAlpha = 1; g.lineWidth = 1 } }) }
    if (B.flash) { const F = B.flash; const k = B.lines.findIndex(ln => ln.mi === F.mi && !ln.pack && !ln.cov); let lo = Infinity, hi = -Infinity
      for (const ci of F.cols) { const kk = B.colItem[ci]; if (kk < 0) continue; if (B.xs[kk] < lo) lo = B.xs[kk]; if (B.xs[kk + 1] > hi) hi = B.xs[kk + 1] }
      if (hi > lo) { const w = Math.max(4, hi - lo), xa = (lo + hi) / 2 - w / 2; g.fillStyle = 'rgba(255,212,59,.18)'; g.fillRect(xa, TOP, w, rowsBottom() - TOP); if (k >= 0) { g.strokeStyle = '#f08c00'; g.lineWidth = 2; g.strokeRect(xa - 3, rowTop[k] - 3, w + 6, rowHgt[k] + 6); g.lineWidth = 1 } } }
  }
  if (AH && B.ann) { const A = B.ann; const y0 = BH_A   // 注釈の帯: 反復（種類の色）、GIAB のサンプルごとの行（ベンチマーク領域の外は灰、ヘテロ＝橙・ホモ＝赤）
    for (let kk = k0; kk <= k1; kk++) { const it = B.items[kk]; const x = B.xs[kk], w = Math.max(1, B.xs[kk + 1] - B.xs[kk] - (cw >= 8 ? 1 : 0)); const c0 = it.kind === 'col' ? it.ci : it.ci0, c1 = it.kind === 'col' ? it.ci : it.ci1
      let rk = -1; for (let ci = c0; ci <= c1 && rk < 0; ci++) rk = A.rep[ci]; if (rk >= 0) { g.fillStyle = repColor(A.reps[rk].cls); g.globalAlpha = .85; g.fillRect(x, y0 + 1, w, ANN_REP_H - 2); g.globalAlpha = 1 }
      A.samples.forEach((sm, si) => { const yy = y0 + ANN_REP_H + si * ANN_VAR_H; let inb = 0, v: any = null; const m = A.varAt.get(sm)!; const ib = A.inBench.get(sm)!; let anyRef = false
        for (let ci = c0; ci <= c1; ci++) { if (A.refPos[ci] >= 0) anyRef = true; if (ib[ci]) inb = 1; if (!v) v = m.get(ci) || null }
        if (!anyRef) return; g.fillStyle = inb ? '#edf5ee' : '#dee2e6'; g.fillRect(x, yy + 1, w, ANN_VAR_H - 2)
        if (v) { const hom = /^1[/|]1$/.test(v.gt); g.fillStyle = hom ? '#c2255c' : '#f08c00'; g.fillRect(x, yy + (v.first ? 0 : 2), Math.max(2, w), v.first ? ANN_VAR_H : ANN_VAR_H - 4) } }) } }
  }   // body の終わり（clip と translate の save は開いたまま。呼んだ側が restore する）
  body(-Infinity, Infinity)
  if (!exportPass && !headPass) baseBodyLast = { B, body, tf: baseTf, W, H, Wb }
  // 11-27（linear-speed）: ホバーの列の強調は、強調の直前の画の写し（hoverSnaps）から描き直せるようにする。以前はホバーの列が変わるたびに
  //   塩基の段を全部描き直していた（全ゲノム v1 の 50 kb 窓で 1 回 1.1 秒。ホイールで縦に動かす間に指が少しでも動くと毎回）
  const hl = () => { if (B.hoverCi != null && B.colItem[B.hoverCi] >= 0) { const kk = B.colItem[B.hoverCi]; g.fillStyle = 'rgba(13,148,136,.10)'; g.fillRect(B.xs[kk], 0, B.xs[kk + 1] - B.xs[kk], H) } }
  if (!exportPass) hoverSnapTake(B, baseTf, W, H, hl)
  hl()
  g.restore()
  const post = () => {   // 強調の後に描くもの（ラベル欄・木・リードの枠）。ホバーの描き直しでも同じ順に描く
  baseLofMarks = []; rowBtns = [];
  { g.font = '8px system-ui'; g.fillStyle = '#495057'; g.textAlign = 'right'; g.textBaseline = 'middle'
    g.fillText('ノード', LAB - 4, BH_BOX + BH_BOXH / 2 + 0.5); if (BH_REF >= 0) g.fillText('基準', LAB - 4, BH_REF + BH_REFH / 2 + 0.5); g.fillText('参照／変異', LAB - 4, BH_MARK + BH_MARKH / 2 + 0.5)
    g.textBaseline = 'alphabetic'; g.textAlign = 'left' }
  if (AH && B.ann) { g.font = '9px system-ui'; g.fillStyle = '#495057'; g.textAlign = 'right'; g.fillText('反復（RepeatMasker）', LAB - 4, BH_A + ANN_REP_H - 2)
    B.ann.samples.forEach((sm, si) => g.fillText(`GIAB ${sm}`, LAB - 4, BH_A + ANN_REP_H + si * ANN_VAR_H + ANN_VAR_H - 1)); g.textAlign = 'left' }
  // 行ラベル・木
  // 11-27: 詰めた行（Pack）はサンプルのまとまりの最初の行にだけ名前と本数を書き、続きの行は空にする（以前は各行に「詰め n 本」）。まとまりはラベル欄の薄い地と上の線で示す
  const packN = new Map<string, number>(), packIx = new Map<string, number>(); for (const ln of B.lines) if (ln.pack) { const sm = ln.sm ?? ''; packN.set(sm, (packN.get(sm) || 0) + ln.pack.length); if (!packIx.has(sm)) packIx.set(sm, packIx.size) }
  const smName = (sm: string) => sm === '*' ? '全サンプル' : sm
  // 名前（濃い色）と後ろの補い（薄い色。欄に入らなければ出さない）
  const nameAndNote = (nm: string, note: string, x: number, y: number) => { g.fillText(nm, x, y); const w0 = g.measureText(nm).width; labMaxR = Math.max(labMaxR, x + w0); const sep = nm.includes(' · ') ? '  ' : ' · '; const w1 = g.measureText(sep + note).width
    if (x + w0 + w1 <= LAB - 3) { g.fillStyle = '#8a98a5'; g.fillText(sep + note, x + w0, y) } labMaxR = Math.max(labMaxR, x + w0 + w1) }
  B.lines.forEach((ln, k) => { if (!ln.pack || rowTop[k] + rowHgt[k] < curOff - 40 || rowTop[k] > curY1 + 40) return; const sm = ln.sm ?? ''; const p = B.lines[k - 1]   // まとまりの地（名前が続きの行へはみ出すので先に塗る）
    g.fillStyle = (packIx.get(sm) || 0) % 2 ? '#e9f0f4' : '#f2f6f8'; g.fillRect(TREEW, rowTop[k], LAB - TREEW, rowHgt[k]); if (!p || !p.pack || (p.sm ?? '') !== sm) { g.fillStyle = '#b7c7d3'; g.fillRect(TREEW, rowTop[k], LAB - TREEW, 1) } })
  B.lines.forEach((ln, k) => { if (rowTop[k] + rowHgt[k] < curOff - 40 || rowTop[k] > curY1 + 40) return; const y = rowTop[k], small = rowHgt[k] < ROW; const row = B.rows[ln.mi]; const grp = ln.hid >= 0 ? groupOf.get(ln.hid) : undefined; const mk = ln.hid >= 0 ? markOf(root!.haps[ln.hid].hap) : undefined; const rdi = (row as any).read; if (mk) { g.fillStyle = mk; g.beginPath(); g.arc(TREEW + 7, y + 7, 3.5, 0, Math.PI * 2); g.fill() }
    // 11-28: 機能喪失の目安を持つ行は名前の左に「!」の印（実線＝赤の地、点線＝赤の縁、参照が外れ値＝橙の縁）。クリックで原因のノードへ寄せる
    const lr = !ln.cov && !ln.pack && !rdi && ln.hid >= 0 ? B.lofr?.get(ln.mi) : undefined; let lofW = 0
    if (lr && !small) { const mx = TREEW + (mk ? 13 : 4), cy = y + 7, rc = lr.kind === 'refdiff' ? '#f39c12' : lr.kind === 'cutasm' ? '#6c757d' : '#d62728'; g.save(); g.beginPath(); g.arc(mx + 5, cy, 5, 0, Math.PI * 2)
      if (lr.kind === 'solid') { g.fillStyle = rc; g.fill() } else { g.fillStyle = '#fff'; g.fill(); g.strokeStyle = rc; g.lineWidth = 1.5; g.setLineDash([2, 1.5]); g.stroke(); g.setLineDash([]) }
      g.fillStyle = lr.kind === 'solid' ? '#fff' : rc; g.font = 'bold 9px system-ui'; g.textAlign = 'center'; g.textBaseline = 'middle'; g.fillText('!', mx + 5, cy + 0.5); g.restore()
      baseLofMarks.push({ x0: mx - 1, x1: mx + 11, y0: y, y1: y + rowHgt[k], mi: ln.mi }); lofW = 13 }
    g.fillStyle = rdi ? '#1c6e8c' : row.isref ? '#7a4b00' : '#333'; g.font = small ? `${Math.max(6, rowHgt[k] - 1)}px system-ui` : rdi ? '10px system-ui' : '11px system-ui'; const tx = TREEW + (mk ? 13 : 4) + lofW, ty = small ? y + rowHgt[k] - 1 : y + 10
    // 詰めた行のまとまりの最初の行: 続きの行は空なので、まとまりの高さまで使って読める大きさ（10 px）で書く
    let clipH = rowHgt[k], packHead = false; if (ln.pack) { const sm = ln.sm ?? ''; const p = B.lines[k - 1]; packHead = !p || !p.pack || (p.sm ?? '') !== sm
      if (packHead) { let j = k + 1; while (j < B.lines.length && B.lines[j].pack && (B.lines[j].sm ?? '') === sm && !B.lines[j].pin) j++; clipH = rowTop[j - 1] + rowHgt[j - 1] - y; if (clipH >= 11) g.font = '10px system-ui' } }
    g.save(); g.beginPath(); g.rect(TREEW, y - 1, LAB - TREEW - 3, clipH + 2); g.clip()
    if (ln.cov) nameAndNote(`▸${smName(ln.cov)}`, 'depth', tx, ty)   // 要約の行。本数はホバーで
    else if (ln.pack) { if (packHead) nameAndNote(`▸${smName(ln.sm ?? '')}`, `${fmt(packN.get(ln.sm ?? '') || 0)} reads`, tx, clipH >= 11 ? y + 10 : ty) }
    else { const t = rdi ? `${row.label}  q${rdi.mapq ?? '?'}${rdi.nins ? ` +${rdi.nins}ins` : ''}  ${row.strand}` : `${row.label}${grp && grp.length > 1 ? ` +${grp.length - 1}` : ''}  ${row.strand}`; g.fillText(t, tx, ty); let xr = tx + g.measureText(t).width; if (!rdi && !small && ln.hid >= 0 && !ln.pin) { const pn = grp && grp.length > 1 ? `+${grp.length - 1}` : ''; xr = foldMarks(ln.hid, tx + g.measureText(`${row.label} `).width, pn ? g.measureText(pn).width : 0, xr, ty) } labMaxR = Math.max(labMaxR, xr) }
    g.restore()   /* 11-17: 長いリード名が整列に被った → ラベル欄で切る */ })
  if (focusRead) { const k = B.lines.findIndex(ln => !ln.cov && (ln.pack ? ln.pack.some(isFocusRead) : isFocusRead(ln.mi)))   // 強調するリードの行を橙の枠で囲む
    if (k >= 0) { g.save(); g.strokeStyle = '#f08c00'; g.lineWidth = 2; g.strokeRect(1, rowTop[k] - 1, W - 2, rowHgt[k] + 2); g.fillStyle = 'rgba(255,212,59,.18)'; g.fillRect(TREEW, rowTop[k], LAB - TREEW, rowHgt[k]); g.restore() } }
  if (rt) { const rowOf = new Map<number, number>(); B.lines.forEach((ln, k) => { if (!ln.pin && ln.hid >= 0 && !rowOf.has(ln.mi)) rowOf.set(ln.mi, k) }); drawTree(rowOf, rt.root, mi => B.hidOfRow.get(mi)!) }
  else { const rowOf = new Map<number, number>(); B.lines.forEach((ln, k) => { if (!ln.pin && !rowOf.has(ln.hid)) rowOf.set(ln.hid, k) }); drawTree(rowOf) }
  }
  post(); if (!exportPass) hoverSnapPost(post)
  baseScrollSync(Wb)
  baseEmitVisible(Wb)
}
// 横スクロールバー（本物の DOM。掴んで大きく動かせる）: 内側の幅＝全体の幅＋ラベル欄、scrollLeft ＝ sx
function baseScrollSync(Wb: number) {
  const el = $('bscroll'); const B = base; const on = !!B && B.fullW > Wb; el.style.display = on ? 'block' : 'none'
  if (on && B) { el.style.marginLeft = LAB + 'px'; el.style.width = `calc(100% - ${LAB}px)`; (el.firstElementChild as HTMLElement).style.width = (B.fullW + 4) + 'px'; if (Math.abs(el.scrollLeft - B.sx) > 0.5) { el.scrollLeft = B.sx; bscrollSet = el.scrollLeft } }   // 木とラベルの欄には掛けない
}
// 12-15（linear-scroll）: baseScrollSync が合わせた位置への scroll イベント（非同期に来る）は無視する。描き直しを 1 フレームにまとめたので、
//   その間に進んだホイールの分を、遅れて来たこのイベントが古い位置へ戻していた（ホイール 10 回のうち 1〜4 回分が消えた）
let bscrollSet = -1
$('bscroll').addEventListener('scroll', () => { const el = $('bscroll'); if (Math.abs(el.scrollLeft - bscrollSet) < 0.5) { bscrollSet = -1; return } bscrollSet = -1; if (base && Math.abs(el.scrollLeft - base.sx) > 0.5) { base.sx = baseSnapSx(Math.max(0, Math.min(el.scrollLeft, Math.max(0, base.fullW - bodyPx() + 4)))); baseScrollDraw() } })
const fmtBpShort = (n: number) => n >= 1e6 ? (n / 1e6).toFixed(1) + 'M' : n >= 1e4 ? Math.round(n / 1e3) + 'k' : n >= 1e3 ? (n / 1e3).toFixed(1) + 'k' : String(n)
// ---- 表示範囲の木（UPGMA）: 段ごとの距離 dist(i, j) を作り、travTree.ts の buildTree で木にする（株が多いと二段＝n√n） ----
const isBaseCh = (c: string | undefined) => !!c && c !== '-' && c !== '.' && c !== '~' && c !== ' '
function rowFill(B: BaseState, mi: number): number { const sq = B.norm[mi] || B.rows[mi].seq; let n = 0; for (let i = 0; i < sq.length; i++) if (isBaseCh(sq[i])) n++; return n }
/** 塩基の段の通過ごとの木（11-17）: 葉＝行（株の ·k の写しも別の葉）。距離＝行どうしで違う列（どちらかが塩基を持つ列のうち、塩基の違い・片方だけ欠け・向きの違い）の割合。
 *  子の並びは塩基を多く持つ（合意に近い）方を上に。属性などの群があれば群ごとに木を作って群の順に並べる。対象は hapOrder の株（まとめた枝は代表だけ）の行 */
function baseRowTree(B: BaseState): { root: Clade; order: number[] } | null {
  const key = hapOrder.join(',') + '|' + [...grpKeyOf.entries()].join(';')
  if (B.rowTree && B.rowTree.key === key) return B.rowTree
  const mis: number[] = []; for (const hid of hapOrder) for (const mi of (B.rowsOf.get(hid) || [])) mis.push(mi)
  if (!mis.length) return null
  const seqs = mis.map(mi => B.norm[mi] || B.rows[mi].seq), invs = mis.map(mi => B.inv[mi])
  // 対象の列: 行で文字（欠けを含む）が揃っていない列。多ければ等間隔に 4,000 列まで
  // 11-27（linear-speed）: 向きの違いは「逆向きの行の数が 0 でも全部でもない列」と同じ（以前は列ごとに全行の Set を引いた）。選ぶ列・距離の値は以前と同じ
  const nInv = new Int32Array(B.cols.length); for (const st of invs) for (const c of st) if (c >= 0 && c < nInv.length) nInv[c]++
  let vc: number[] = []; for (let c = 0; c < B.cols.length; c++) { if (nInv[c] > 0 && nInv[c] < seqs.length) { vc.push(c); continue } const c0 = seqs[0][c]; const b0 = isBaseCh(c0); let v = false
    for (let i = 0; i < seqs.length && !v; i++) { const x = seqs[i][c]; if (isBaseCh(x) !== b0 || (b0 && x !== c0)) v = true } if (v) vc.push(c) }
  if (vc.length > 4000) { const st = vc.length / 4000; vc = Array.from({ length: 4000 }, (_, k) => vc[Math.floor(k * st)]) }
  const VC = vc.length; const dist = codeDist(seqs.map((a, i) => { const u = new Int32Array(VC); const iv = invs[i]; for (let k = 0; k < VC; k++) { const c = vc[k]; const x = a[c]; if (isBaseCh(x)) u[k] = (x.charCodeAt(0) + 1) | (iv.has(c) ? 1 << 20 : 0) } return u }), VC, 'any')
  const fill = mis.map(mi => rowFill(B, mi))
  const orient = (c: Clade): number => { if (!c.kids.length) return fill[c.leaves[0]]; const fs = c.kids.map(orient); const ord = c.kids.map((k, i) => ({ k, f: fs[i] })).sort((p, q) => q.f - p.f); c.kids = ord.map(e => e.k); c.leaves = c.kids.flatMap(k => k.leaves); void fs; return c.leaves.reduce((t, l) => t + fill[l], 0) / c.leaves.length }
  // 群（属性・選択など）: hapOrder の群の順に、群ごとの木
  const gKeys: string[] = []; const byG = new Map<string, number[]>(); mis.forEach((mi, i) => { const k = grpKeyOf.get(B.hidOfRow.get(mi)!) ?? ''; if (!byG.has(k)) { byG.set(k, []); gKeys.push(k) } byG.get(k)!.push(i) })
  const kids: Clade[] = []
  for (const k of gKeys) { const sub = byG.get(k)!; const T = buildTree(sub.length, (a, b) => dist(sub[a], sub[b])); const mapL = (c: Clade) => { c.leaves = c.leaves.map(i => sub[i]); c.kids.forEach(mapL) }; mapL(T.root); orient(T.root); kids.push(T.root) }
  const mapMi = (c: Clade) => { c.leaves = c.leaves.map(i => mis[i]); c.kids.forEach(mapMi) }
  let rootC: Clade
  if (kids.length === 1) rootC = kids[0]
  else rootC = { leaves: kids.flatMap(c => c.leaves), size: mis.length, h: Math.max(1e-9, ...kids.map(c => c.h)), kids, virt: true } as Clade
  mapMi(rootC)
  B.rowTree = { key, root: rootC, order: rootC.leaves.slice() }; return B.rowTree
}
/** 12-21: 株 hid が横軸 [xa, xb] を「欠失」しているか（樹形図の距離で欠失を 1 つのアレルとして数えるため）。
 *  .cnv があれば帯と同じ判定（区画の半分以上が欠失。コンティグが届いていない区画は欠失にしない）。無ければ、その株の通過が範囲を覆っているのに錨・塩基が無いこと */
function delTester(): (hid: number, xa: number, xb: number) => boolean {
  if ((window as any).__amipaTreeNoDel) return () => false   // 試験用: 以前の距離（欠失を数えない）
  const D = cnvD
  if (D && D.key === cnvKey()) return (h, xa, xb) => { if (h < 0 || h >= D.H) return false; const j0 = Math.max(0, Math.floor(xa / D.W) - D.k0), j1 = Math.min(D.nb - 1, Math.floor(xb / D.W) - D.k0); let n = 0, z = 0
    for (let j = j0; j <= j1; j++) { n++; if (cnOfRec(D.rec[(h * D.nb + j) * 2], D.rec[(h * D.nb + j) * 2 + 1]) === 0) z++ } return z > 0 && 2 * z >= n }
  const byH = new Map<number, [number, number][]>(); for (const r of rows) { const a = byH.get(r.hid); if (a) a.push([r.x0, r.x1]); else byH.set(r.hid, [[r.x0, r.x1]]) }
  return (h, xa, xb) => (byH.get(h) || []).some(([a, b]) => a <= xa && b >= xb)
}
const DEL_ST = 30000, DEL_CODE = 1 << 22   // 欠失のアレル（錨の列の状態・塩基の符号）。ほかの値と重ならない
let treeDist: ((i: number, j: number) => number) | null = null, treeIds: number[] = []   // 検証用（__amipaTreeCmp）
function treeOrder(): number[] {
  treeRoot = null
  if (!root || !blocks.length) return nameOrder()
  const H = root.haps.length, nb = blocks.length
  let ids = orderBase(); cutExpand = null
  if (keepTreeOn() && keptTree) {   // 12-17: 固定した木を、今の絞り込み・群に合わせて刈って使う。木に無い株が行に出ることになったら作り直す
    const K = keptTree; const has = new Set(K.root.leaves)
    if (ids.every(h => has.has(h))) { const gs = groupIds(ids); const kids = gs.map(gq => pruneTree(K.root, new Set(gq.ids))).filter((c): c is Clade => !!c)
      treeRoot = kids.length === 1 ? kids[0] : { leaves: kids.flatMap(c => c.leaves), size: ids.length, h: K.h, kids, virt: true } as Clade
      treeBase = { ...K, root: treeRoot }; return cutTree(true) }
    keptTree = null }
  const keepIt = (r: number[]) => { if (keepTreeOn() && treeBase) keptTree = treeBase; return r }
  // 12-15: 代表の株だけで開いた塩基段で木を作り直すときは、行のある株だけで作り、まとめは開いたときのまとまり（grp0）で広げる
  if (base && reclusterOn() && base.req?.keep) { const B = base; const t = ids.filter(h => B.rowsOf.has(h)); if (t.length) { ids = t; cutExpand = B.req!.grp0 ?? null } }
  const n = ids.length
  let dist: (i: number, j: number) => number
  if (base && reclusterOn()) {   // 塩基の段（11-28: Re-cluster のときだけ。既定は上の段と同じ木＝下の錨の列・ブロックの距離）: 変異のある列（行で塩基が違う列）の塩基の不一致率（ハミング）。株の代表は最初の行。両方が塩基を持つ列だけ数える（12-21: 行の中の欠けは「欠失」のアレルとして数える）
    // 向き（10-27）: 逆向きに通った列（inv）も「塩基が違う」と同じく 1 列として数える（逆位の株どうしがまとまるように）。対象の列＝変異のある列 ∪ どれかの行が逆向きの列
    const B = base; const anyInv = new Uint8Array(B.cols.length); for (const st of B.inv) for (const c of st) anyInv[c] = 1
    const vcols: number[] = []; for (let c = 0; c < B.cols.length; c++) if (B.cols[c].variant || anyInv[c]) vcols.push(c)
    const miOf = (hid: number): number => { const ms = B.rowsOf.get(hid); if (!ms || !ms.length) return -1; let best = ms[0], bf = -1; for (const m of ms) { const f = rowFill(B, m); if (f > bf) { bf = f; best = m } } return best }   // 株の代表は範囲を最も埋める通過（11-17）
    const mis = ids.map(miOf)
    // 11-27（linear-speed）: 値は以前の式（両方が塩基・欠けでない列のうち、文字か向きが違う列の割合）と同じ。行を数の列にして codeDist で（ヒト v2 の 464 株で 10 万対）
    // 12-21: 行の中の欠け（'-'）は「欠失」のアレルとして数える。行の外（'.'＝コンティグが届いていない）と畳んだ列（'~'）は数えない。
    //   窓の全体が欠失の中にあって行の無い株は、.cnv（無ければ通過）で欠失なら全列を欠失にする
    const isDel = delTester(); const V = vcols.length; const codes = ids.map((hid, ii) => { const mi = mis[ii]; const u = new Int32Array(V)
      if (mi < 0) { if (!isDel(hid, Math.floor(view[0]), Math.ceil(view[1]))) return null; u.fill(DEL_CODE); return u }
      const a = B.norm[mi] || B.rows[mi].seq, ia = B.inv[mi]
      for (let k = 0; k < V; k++) { const c = vcols[k]; const x = a[c]; if (!x || x === '.' || x === '~') continue; u[k] = x === '-' ? DEL_CODE : (x.charCodeAt(0) + 1) | (ia.has(c) ? 1 << 20 : 0) } return u })
    dist = codeDist(codes, V, 'both')
  } else if (cols && wantCols()) {   // 錨の列の段: ハプロタイプごとの列のアレル番号（複数の通過は先のもの）。距離＝両方が持つ列のうちアレルが違う列の割合
    // 向き（10-27）: 列の状態＝アレル番号 ＋ 向き（その通過がコンティグの主な向きと逆なら +1000）。同じ株の複数の通過は、その列の錨が多い方を採る
    // （以前は先の通過。逆位の片と両側の通過が同じ列に掛かると、錨の無い両側の方を拾って逆位が消えた）
    const C = cols; const st = new Int16Array(H * C.ncol).fill(-1); const bestP = new Uint8Array(H * C.ncol)
    const domC = new Map<number, number>(); for (const r of rows) domC.set(r.pid, (domC.get(r.pid) || 0) + r.dir * r.nanch)
    for (const r of C.rows) { const base = r.hid * C.ncol; const invd = ((domC.get(r.pid) ?? r.dir) >= 0 ? 1 : -1) !== (r.dir >= 0 ? 1 : -1)
      for (let c = 0; c < C.ncol; c++) { const k = r.cls[c]; if (k === 255) continue; if (st[base + c] < 0 || r.pres[c] > bestP[base + c]) { st[base + c] = k + (invd ? 1000 : 0); bestP[base + c] = r.pres[c] } } }
    { const isDel = delTester(); const Wc = C.x1 - C.x0 + 1   // 12-21: 錨の無い列のうち、欠失と判定される所は「欠失」のアレル（以前は両方が持つ列だけ数え、UGT2B17 の欠失株が同じ枝にまとまらなかった）
      for (const h of ids) { const b0 = h * C.ncol; for (let c = 0; c < C.ncol; c++) if (st[b0 + c] < 0) { const xa = Math.floor(C.x0 + c * Wc / C.ncol), xb = Math.max(xa, Math.floor(C.x0 + (c + 1) * Wc / C.ncol) - 1); if (isDel(h, xa, xb)) st[b0 + c] = DEL_ST } } }
    dist = (i, j) => { let diff = 0, both = 0; const bi = ids[i] * C.ncol, bj = ids[j] * C.ncol; for (let c = 0; c < C.ncol; c++) { const a = st[bi + c], b = st[bj + c]; if (a >= 0 && b >= 0) { both++; if (a !== b) diff++ } } return both ? diff / both : 1 }
  } else {   // ブロックの段: ブロックごとの状態（無し/順/逆/両方）の bp 重み不一致率
    const state = new Uint8Array(H * nb)
    // 11-25: 要約で受けた窓は、全行から backend が作った状態（同じ規則、ブロックの境界も同じとき）
    const sbx = summ?.bstate && summ.bx && summ.bx.length === nb + 1 && blocks.every((b, i) => b.x0 === summ!.bx![i]) && blocks[nb - 1].x1 + 1 === summ.bx[nb] ? summ.bstate : null
    if (sbx && sbx.length === H * nb) state.set(sbx)
    else { const dom = new Map<number, number>(); for (const r of rows) dom.set(r.pid, cdirOf(r.pid) ?? ((dom.get(r.pid) || 0) + r.dir * r.nanch))
    for (const r of rows) { const d = (dom.get(r.pid) || 0) >= 0 ? r.dir : -r.dir; for (let bi = blockAt(r.x0); bi < nb && blocks[bi].x0 <= r.x1; bi++) { const k = r.hid * nb + bi; const nv = d >= 0 ? 1 : 2; state[k] = state[k] === 0 ? nv : (state[k] === nv ? nv : 3) } } }
    const w = blocks.map(b => Math.max(1, b.bp)); const wsum = w.reduce((a, b) => a + b, 0)
    dist = (i, j) => { let dsum = 0; const si = ids[i] * nb, sj = ids[j] * nb; for (let k = 0; k < nb; k++) { const a = state[si + k], b = state[sj + k]; if (a !== b) dsum += w[k] * (a === 0 || b === 0 ? 1 : 0.5) } return dsum / wsum }
  }
  treeDist = dist; treeIds = ids
  const groups = groupIds(ids)
  if (groups.length > 1) {   // 群ごとに木を作り、まとめの根（描かない）の下に並べる
    const idxOf = new Map(ids.map((h, i) => [h, i])); const kids: Clade[] = []
    for (const gq of groups) { const sub = gq.ids.map(h => idxOf.get(h)!); const T = buildTree(sub.length, (a, b) => dist(sub[a], sub[b])); const mapL = (c: Clade) => { c.leaves = c.leaves.map(i => gq.ids[i]); c.kids.forEach(mapL) }; mapL(T.root); kids.push(T.root) }
    const hTop = Math.max(1e-9, ...kids.map(c => c.h))   // まとめの閾値は全体の木の高さに対する割合（群の木ごとにしない）
    treeRoot = { leaves: kids.flatMap(c => c.leaves), size: ids.length, h: hTop, kids, virt: true } as Clade
    treeBase = { root: treeRoot, h: hTop, hd: (a, b) => dist(idxOf.get(a)!, idxOf.get(b)!), x0: view[0], x1: view[1] }
    return keepIt(cutTree(true)) }
  const t0 = performance.now(); const T = buildTree(n, dist); treeRoot = T.root
  const ms = performance.now() - t0; if (ms > 200) console.info(`[trav] tree ${n} haps ${T.how} ${ms.toFixed(0)} ms`)
  const mapLeaf = (c: Clade) => { c.leaves = c.leaves.map(i => ids[i]); c.kids.forEach(mapLeaf) }; mapLeaf(treeRoot)
  const idxOf = new Map(ids.map((h, i) => [h, i]))
  treeBase = { root: treeRoot, h: Math.max(1e-9, treeRoot.h), hd: (a, b) => dist(idxOf.get(a)!, idxOf.get(b)!), x0: view[0], x1: view[1] }
  return keepIt(cutTree(true))
}
/** 強調中の遺伝子の、株ごとのコピー数（範囲の外も含む全体。範囲を動かしても分け方が変わらないように） */
function focusTotals(f: GFocus): Map<number, number> { const ids = new Map<number, Set<number>>(); const add = (h: number, g: number) => { const a = ids.get(h); if (a) a.add(g); else ids.set(h, new Set([g])) }
  for (const r of gfRows) if (r.f === f && r.gid > 0) add(r.hid, r.gid); for (const gn of genesAll) if (focusOf(gn) === f) add(gn.hid, gn.gid)
  const out = new Map<number, number>(); for (const [h, c] of f.copies) out.set(h, c.length); for (const [h, a] of ids) out.set(h, Math.max(out.get(h) ?? 0, a.size)); return out }
/** Keep apart: 畳んだ枝の中で分ける鍵 */
function apartLabel(): (h: number) => string { const v = ($('apart') as HTMLSelectElement).value
  if (v.startsWith('attr:') && attrs) { const c = Number(v.slice(5)); return h => attrOf(h, c) ?? '' }
  if ((v === 'gf' || v === 'gl') && gfoc.length) { const T = gfoc.map(focusTotals); const bad = new Map<number, Set<number>>()
    if (v === 'gl') for (const gn of genesAll) { const f = focusOf(gn); if (!f || !isBad(gn)) continue; const i = gfoc.indexOf(f); const a = bad.get(gn.hid); if (a) a.add(i); else bad.set(gn.hid, new Set([i])) }
    return h => gfoc.map((f, i) => `${f.name} ${T[i].get(h) ?? 0}${bad.get(h)?.has(i) ? '（機能喪失の目安）' : ''}`).join('・') }
  return () => '' }
let apartOf: (h: number) => string = () => ''
/** 今の木（作り直さない）を、棒・行数の指定・手の開閉・畳まない株で切り、行に出す株の並びを返す */
function cutTree(refit = false): number[] {   // refit＝行数の指定に合わせて閾値を選び直す（範囲が変わった・指定を変えたとき。枝の開閉や抜き出しでは閾値を動かさない。動かすと他の枝まで組み替わる）
  groupOf = new Map(); cladeOf = new Map(); if (!treeRoot || !treeBase || !root) return nameOrder()
  const tops = (treeRoot as any).virt ? treeRoot.kids : [treeRoot]; const H = Math.max(1e-9, treeBase.h); const hd = treeBase.hd
  const always = new Set(pulled), soft = new Set<number>()
  if (chkOn('tv_keepsel')) for (const h of treeRoot.leaves) { const hp = root.haps[h].hap; if (!unpinnedHaps.has(hp) && (pinnedHaps.has(hp) || (chkOn('tv_pinref') && isRefHap(hp, h)))) always.add(h); if (selStore.has(hp)) soft.add(h) }
  const noFold = treeCut == null && rowTarget == null && !foldRules.length; apartOf = noFold ? () => '' : apartLabel()
  const expand = cutExpand ? (h: number) => cutExpand!.get(h) ?? [h] : undefined; const opt = { rules: foldRules, always, soft, label: apartOf, expand }
  if (rowTarget != null && refit) { const r = cutForRows(tops, opt, rowTarget); treeCut = r.cut < 0 ? null : r.cut / H; ($('cut') as HTMLInputElement).value = String(treeCut == null ? 100 : Math.max(0, Math.min(99, Math.round(100 * (1 - Math.sqrt(treeCut)))))) ; rowsShort = r.rows > rowTarget ? r.rows : 0 } else if (rowTarget == null) rowsShort = 0
  const B = base; const inBase = B && B.req?.keep ? (h: number) => B.rowsOf.has(h) : null
  const out = foldTree(tops, { ...opt, cut: treeCut == null ? -1 : treeCut * H * (1 + 1e-12), pick: (cand, all) => {
    let c = cand.filter(h => (perHap[h] || 0) > 0); if (!c.length) c = cand   // 代表はこの範囲に通過を持つ株から（持たない株が代表になると行が空）
    if (inBase) { const t = c.filter(inBase); if (t.length) c = t }   // 12-15: 代表だけで開いた塩基段があるときは、その段に行のある株から選ぶ
    return c.length === 1 ? c[0] : medoid(c, all, hd) } })
  groupOf = out.groups; cladeOf = out.cladeOf; return out.rows
}
let rowsShort = 0   // 行数の指定に届かないときの、いちばん畳んだ行数
function foldInfo() { const n = foldRules.length, p = pulled.size; $('foldinfo').textContent = [n ? `手で開閉した枝 ${n}` : '', p ? `抜き出した株 ${p}` : '', rowsShort ? `これ以上畳めない（${rowsShort} 行）` : ''].filter(Boolean).join('・'); ($('foldreset') as HTMLButtonElement).disabled = !n && !p
  const K = keepTreeOn() ? keptTree : null; $('keepinfo').textContent = K ? `樹形図を作った範囲: 座標 ${fmt(Math.floor(K.x0))}–${fmt(Math.ceil(K.x1))}` : '範囲を動かしても樹形図を作り直さない' }
/** 開閉・抜き出しを変える。塩基の段で、要る株を読むと上限を超えるときは変える前に戻して理由を出す。変えられたら true */
function applyFold(fn: () => void, rebuild = false, refit = false): boolean {
  if (!root) return false; const sv = { r: foldRules.slice(), p: [...pulled], t: rowTarget, c: treeCut }
  const run = () => { if (rebuild || !treeBase || !isTree()) reorder(); else { hapOrder = cutTree(refit); readFilterCheck(); glRef.gl?.onShown() } }
  fn(); run()
  const L = baseLack(); if (L?.why) { foldRules = sv.r; pulled.clear(); for (const h of sv.p) pulled.add(h); rowTarget = sv.t; treeCut = sv.c; run(); draw(); $('info').textContent = `開けません（足りない株 ${fmt(L.lack)}）: ${L.why}`; $('info').style.color = '#c0392b'; return false }
  draw(); updateNav(); if (L) ensureBaseRows(); return true }
const cladeHids = (c: Clade): Set<number> => { const s = new Set<number>(); for (const h of c.leaves) { s.add(h); for (const m of cutExpand?.get(h) ?? groupOf.get(h) ?? []) s.add(m) } return s }
const subsetOf = (a: Set<number>, b: Set<number>) => { if (a.size > b.size) return false; for (const h of a) if (!b.has(h)) return false; return true }
function foldClose(c: Clade) { const s = cladeHids(c); if (s.size < 2) return; applyFold(() => { const prev = foldRules; foldRules = [...foldRules.filter(r => !subsetOf(r.s, s)), { m: 'close', s }]; foldUndo = { now: foldRules[foldRules.length - 1], prev, s } }) }
let foldUndo: { now: FoldRule; prev: FoldRule[]; s: Set<number> } | null = null   // 12-17: 畳んだ直後に同じ枝を開いたら、中の開閉も含めて畳む前に戻す（クリックの押し間違いをもう一度のクリックで戻せるように）
function foldOpen(c: Clade, all: boolean) { const s = cladeHids(c); applyFold(() => { const u = foldUndo; foldUndo = null
  if (!all && u && foldRules[foldRules.length - 1] === u.now && u.s.size === s.size && subsetOf(u.s, s)) { foldRules = u.prev; return }
   if (all) foldRules = foldRules.filter(r => !subsetOf(r.s, s)); foldRules.push({ m: all ? 'all' : 'open', s }) }) }
/** 遺伝子・機能喪失が届いて Keep apart の分け方が変わったら切り直す */
function foldRelabel() { if (!root || !isTree() || !treeBase || !cladeOf.size || !($('apart') as HTMLSelectElement).value) return; const a = hapOrder.join(); hapOrder = cutTree(true); if (hapOrder.join() !== a) ensureBaseRows() }
// 検証用: 今の段の距離で、厳密な UPGMA と二段の木を比べる（11-11）
;(window as any).__amipaTreeCmp = () => treeDist ? { stage: base ? 'bases' : (cols && wantCols()) ? 'anchors' : 'blocks', ...compareTrees(treeIds.length, treeDist) } : null

// ---- 描画 ----
// コンティグの印（11-10）: 片の中の向きの山形、通過の端の切れ目（黒＝コンティグの端、灰の破線＝クリップした断片の切れ目）、名前と区間、
//   合意座標の並びでは同じコンティグの続き（コンティグ上の位置の順で次の通過）へ結ぶ弧。構造変異（逆位のつなぎ目など）をコンティグで追うため
// 逆向きの片の矢印（11-22）: 左向きの紫の三角に白の縁。ブロックの段（濃い色）でも錨の列の段（淡い色）でも見えるように
function invArrow(x: number, yy: number, hh: number) {
  g.beginPath(); g.moveTo(x + 7, yy + 1); g.lineTo(x + 1.5, yy + hh / 2); g.lineTo(x + 7, yy + hh - 1); g.closePath()
  g.fillStyle = '#6c2a8c'; g.fill(); g.strokeStyle = '#fff'; g.lineWidth = 1; g.stroke()
}
function drawContigMarks(g: CanvasRenderingContext2D, hid: number, pcs: Piece[], y: number, W: number, mode: string, cellsMode: boolean) {
  void hid
  const yy = y + 2, hh = BLK
  const ctgOn = ($('showctg') as HTMLInputElement).checked   // 11-29: Clips は Contigs を切っていても出す（以前は Contigs の中でしか描かず、Clips だけ入れても何も出なかった）
  const byRow = new Map<Trav, Piece[]>(); for (const p of pcs) { if (!byRow.has(p.tr)) byRow.set(p.tr, []); byRow.get(p.tr)!.push(p) }
  type Span = { r: Trav; lo: number; hi: number; fwd: boolean }
  const spans: Span[] = []
  const spansAll = [...byRow].map(([r, ps]) => ({ r, lo: Math.min(...ps.map(p => Math.min(p.px0, p.px1))), hi: Math.max(...ps.map(p => Math.max(p.px0, p.px1))) }))
  for (const [r, ps] of byRow) {
    const lo = Math.min(...ps.map(p => Math.min(p.px0, p.px1))), hi = Math.max(...ps.map(p => Math.max(p.px0, p.px1))); const fwd = ps[0].fwd
    spans.push({ r, lo, hi, fwd })
    // 端: 通過の i0 側（コンティグ上で前）は fwd なら左。コンティグの端＝黒の太線、断片の切れ目（クリップ）＝灰の破線
    const ends: [boolean | undefined, boolean | undefined, number][] = [[r.fs, r.cs0, fwd ? lo : hi], [r.fe, r.ce1, fwd ? hi : lo]]
    for (const [atFrag, atCtg, px] of ends) {
      if (!atFrag || px < LAB - 1 || px > W + 1) continue
      // 同じ行の別の片（別コンティグ・同じコンティグの別の通過）がその点を覆っていれば、その株の並びはそこで切れていないので描かない（11-10:
      //   ヘテロの別アレルの小さなコンティグが 3R の上に何十本も重なり、その端の黒線で 3R が切れているように見えた）
      if (spansAll.some(o => o.r !== r && o.lo - 2 <= px && o.hi + 2 >= px)) continue
      if (atCtg) continue   // 12-18: コンティグの端は行の下のコンティグの帯に描く（ブロックの境の枠と紛れないように）
      if (($('showclip') as HTMLInputElement).checked) { g.strokeStyle = '#777'; g.lineWidth = 1.5; g.setLineDash([2, 2]); g.beginPath(); g.moveTo(px, yy - 3); g.lineTo(px, yy + hh + 3); g.stroke(); g.setLineDash([]) }
    }
    // 12-18: 名前と区間は行の下のコンティグの帯へ移した
  }
  if (mode !== 'coord' || !ctgOn) return
  // 同じコンティグの続きを結ぶ弧（コンティグ上の位置の順に隣り合う通過）。行の上に描く。別の断片へ（クリップをまたぐ）は破線
  const byCtg = new Map<string, Span[]>(); for (const s of spans) { if (!s.r.pn || s.r.cs == null) continue; if (!byCtg.has(s.r.pn)) byCtg.set(s.r.pn, []); byCtg.get(s.r.pn)!.push(s) }
  for (const ss of byCtg.values()) {
    if (ss.length < 2) continue; ss.sort((a, b) => a.r.cs! - b.r.cs!)
    for (let i = 0; i + 1 < ss.length; i++) {
      const A = ss[i], B = ss[i + 1]; const xa = A.fwd ? A.hi : A.lo, xb = B.fwd ? B.lo : B.hi
      if (Math.abs(xa - xb) < 4) continue
      const clip = A.r.pid !== B.r.pid
      const top = yy - 4 - Math.min(18, 4 + Math.abs(xa - xb) / 25)
      g.strokeStyle = clip ? 'rgba(60,60,60,.55)' : 'rgba(20,20,20,.8)'; g.lineWidth = 1.2; g.setLineDash(clip ? [3, 2] : [])
      g.beginPath(); g.moveTo(xa, yy); g.bezierCurveTo(xa, top, xb, top, xb, yy); g.stroke(); g.setLineDash([])
    }
  }
}
// 行の中のコンティグ（12-17）: 同じコンティグの区間を細い線で結び（線が続く＝同じコンティグ）、2 本以上ある行はコンティグごとに色と番号を付け、Per row では境に黒い縦線を引く。
//   行頭の数もこの本数（以前の「(n)」は、横軸の上で途切れた通過の数で、コンティグの数と紛れた。SMN1 の窓では「(8)」でも 1 本）。クリップで切れた断片は同じコンティグとして数える
type RowCtg = { name: string; n: number; frag: number; bp0: number; bp1: number; bp: number }
let ctgOfHid = new Map<number, RowCtg[]>()
const ctgBase = (r: Trav) => (r.pn ? (contigOf(r.pn) || r.pn).replace(/\[.*$/, '') : '#' + r.pid)
function rowContigs(ts: Trav[]): RowCtg[] { const m = new Map<string, RowCtg & { pids: Set<number> }>()
  for (const t of ts) for (const r of t.members || [t]) { if ((r as any).xp) continue; const k = ctgBase(r); let e = m.get(k); if (!e) m.set(k, e = { name: k, n: 0, frag: 0, bp0: Infinity, bp1: -Infinity, bp: 0, pids: new Set() }); e.n++; e.bp += r.bp; e.pids.add(r.pid); if (r.cs != null) e.bp0 = Math.min(e.bp0, r.cs); if (r.ce != null) e.bp1 = Math.max(e.bp1, r.ce) }
  return [...m.values()].map(e => ({ ...e, frag: e.pids.size })).sort((a, b) => b.bp - a.bp) }
function ctgTip(hid: number): string { const cs = ctgOfHid.get(hid); const nm = root!.haps[hid].hap; if (!cs || !cs.length) return `${nm}: この範囲を通るコンティグは無い`
  return [`${nm}: この範囲を通るコンティグ ${cs.length} 本`, ...cs.slice(0, 8).map(c => `  ${c.name}${Number.isFinite(c.bp0) && c.bp1 > c.bp0 ? ` ${fmtbp(c.bp0)}–${fmtbp(c.bp1)}` : ''}（横軸の上で ${c.n} 区間に分かれる${c.frag > 1 ? `・グラフを作るときに ${c.frag} 断片に切られた` : ''}）`), ...(cs.length > 8 ? [`  ほか ${cs.length - 8}`] : [])].join('\n') }
// 12-18: コンティグの帯（Tracks の Contigs をオンにしたときだけ）。行の下に高さ CSH の帯を足し、片ごとにその片のコンティグの色で塗る。
//   以前は行の中に色付きの線・番号・縦線を常に出していたが、番号は長さの順で分かりにくく、縦線はブロックの境の枠と紛れ、Consensus では
//   全株を合意の順に並べるのでコンティグの範囲とずれた。帯は片の位置にそのまま描くので、Consensus でも Per row でも行と食い違わない。
//   色は左から現れた順に 4 色を回す（隣り合う別のコンティグは色が違う）。同じ場所に別のコンティグが重なる所は下半分に描く。
//   黒い縦の短い棒＝コンティグの本当の端。名前は幅があれば帯の中に。ポインタを重ねるとコンティグの名前と位置
const CSH = 9
const CTG_COL = ['#495057', '#9aa3ab', '#4f7a94', '#a07d5a']
const ctgStripOn = () => chkOn('tv_showctg')
let ctgHits: { hid: number; a: number; b: number; y: number; name: string }[] = []
function drawContigStrip(hid: number, pcs: Piece[], y0: number, W: number) {
  const cs = ctgOfHid.get(hid); if (!cs || !cs.length) return
  const segs = new Map<string, [number, number][]>(); const first = new Map<string, number>(); const ends: number[] = []
  for (const p of pcs) { if ((p.tr as any).xp) continue; const k = ctgBase(p.tr); const a = Math.max(LAB, Math.min(p.px0, p.px1)), b = Math.min(W, Math.max(p.px0, p.px1)); if (b <= a - 0.5) continue
    if (!segs.has(k)) segs.set(k, []); segs.get(k)!.push([a, b]); first.set(k, Math.min(first.get(k) ?? Infinity, a)) }
  const order = [...segs.keys()].sort((u, v) => first.get(u)! - first.get(v)!); const colOf = new Map(order.map((k, i) => [k, CTG_COL[i % CTG_COL.length]]))
  g.fillStyle = 'rgba(0,0,0,.05)'; g.fillRect(LAB, y0, W - LAB, CSH)
  const painted: [number, number][] = []; const big = new Map<string, [number, number]>()
  const bySize = order.slice().sort((u, v) => (cs.find(c => c.name === v)?.bp ?? 0) - (cs.find(c => c.name === u)?.bp ?? 0))
  for (const k of bySize) { const col = colOf.get(k)!
    const iv = segs.get(k)!.sort((u, v) => u[0] - v[0]); const mg: [number, number][] = []; for (const [a, b] of iv) { const l = mg[mg.length - 1]; if (l && a <= l[1] + 1) l[1] = Math.max(l[1], b); else mg.push([a, b]) }
    const lo = mg[0][0], hi = mg[mg.length - 1][1]; g.fillStyle = col; g.fillRect(lo, y0 + CSH / 2 - .5, hi - lo, 1)   // 同じコンティグの続き（間の片が無い所）
    for (const [a, b] of mg) { const over = painted.some(([c, d]) => a < d - .5 && b > c + .5); const w = Math.max(1, b - a - 1)
      g.fillStyle = col; if (over) { g.fillStyle = '#fff'; g.fillRect(a, y0 + CSH / 2, w, 1); g.fillStyle = col; g.fillRect(a, y0 + CSH / 2 + 1, w, CSH / 2 - 1) } else g.fillRect(a, y0, w, CSH)
      ctgHits.push({ hid, a, b, y: y0, name: k }); if (!over) { const bb = big.get(k); if (!bb || bb[1] - bb[0] < b - a) big.set(k, [a, b]) } }
    painted.push(...mg) }
  { const byTr = new Map<Trav, Piece[]>(); for (const p of pcs) { if ((p.tr as any).xp) continue; if (!byTr.has(p.tr)) byTr.set(p.tr, []); byTr.get(p.tr)!.push(p) }   // 端は通過ごと（片ごとではない）。同じ行の別の通過が覆う点は切れていないので描かない（drawContigMarks と同じ規則）
    const sp = [...byTr].map(([r, ps]) => ({ r, lo: Math.min(...ps.map(p => Math.min(p.px0, p.px1))), hi: Math.max(...ps.map(p => Math.max(p.px0, p.px1))), fwd: ps[0].fwd }))
    for (const o of sp) for (const [at, x] of [[o.r.fs && o.r.cs0, o.fwd ? o.lo : o.hi], [o.r.fe && o.r.ce1, o.fwd ? o.hi : o.lo]] as [boolean | undefined, number][])
      if (at && !sp.some(q => q.r !== o.r && q.lo - 2 <= x && q.hi + 2 >= x)) ends.push(x) }
  g.fillStyle = '#111'; for (const x of ends) if (x >= LAB - 1 && x <= W + 1) g.fillRect(x - 1, y0 - 1, 2, CSH + 2)
  g.font = 'bold 7.5px system-ui'
  for (const [k, [a, b]] of big) { const t = contigOf(k) || k; const tw = g.measureText(t).width; if (tw + 6 > b - a) continue; const col = colOf.get(k)!
    g.fillStyle = col === '#9aa3ab' ? '#111' : '#fff'; g.fillText(t, a + 3, y0 + CSH - 1.5) }
}
function ctgStripTip(hid: number, x: number, y: number): string | null {
  const h = ctgHits.find(q => q.hid === hid && x >= q.a - 1 && x <= q.b + 1 && y >= q.y - 1 && y <= q.y + CSH + 1); if (!h) return null
  const c = ctgOfHid.get(hid)?.find(c => c.name === h.name); const nm = contigOf(h.name) || h.name
  return `${root!.haps[hid].hap}: コンティグ ${nm}${c && Number.isFinite(c.bp0) && c.bp1 > c.bp0 ? ` ${fmtbp(c.bp0)}–${fmtbp(c.bp1)}（この範囲）` : ''}${c && c.frag > 1 ? `・グラフを作るときに ${c.frag} 断片に切られた` : ''}\n  帯の色はコンティグの区別（左から現れた順）。黒い短い棒はコンティグの端`
}
type Piece = { blk: number; px0: number; px1: number; tr: Trav; inv: boolean; disp: boolean; sparse?: boolean; common?: [number, number] | null; ca?: number; cb?: number; fwd: boolean; c0: number; c1: number; cum?: Float64Array; k0?: number }   // cum＝錨の列ごとの累積の割合（各行の並びで欠失の列にも幅を取る）
// 片の中の座標 x → 片の中の割合（0〜1、合意の向き）。cum があれば錨の列ごとの幅で、無ければ座標に比例
function fracOf(p: Piece, x: number): number { x = Math.max(p.c0, Math.min(p.c1 + 1, x)); if (!p.cum || !cols) return (x - p.c0) / Math.max(1, p.c1 + 1 - p.c0)
  const C = cols; const cw = (C.x1 - C.x0 + 1) / C.ncol; const fc = (x - C.x0) / cw; let c = Math.floor(fc); const k = Math.max(0, Math.min(p.cum.length - 2, c - p.k0!)); const t = Math.max(0, Math.min(1, fc - (p.k0! + k)))
  return p.cum[k] + t * (p.cum[k + 1] - p.cum[k]) }
let rowColPx: Float64Array | null = null   // 各行の並びの列の画面位置（上段の描画用）
// 11-27（linear-redmark）: 今の範囲に掛かる冗長コンティグ（/api/trav/range の redund。株 → 本数と長い順の数本）と、行頭に描いた印の位置（ホバー用）
type RedundItem = { pid: number; path: string; x0: number; x1: number; c0?: number; c1?: number; dir?: number; bp: number }
let redund = new Map<number, { n: number; items: RedundItem[] }>()
let redMarks: { hid: number; x0: number; y0: number; x1: number; y1: number }[] = []
;(window as any).__amipaRedMarks = () => redMarks.map(m => ({ hap: root?.haps[m.hid]?.hap, n: redund.get(m.hid)?.n ?? 0, x: (m.x0 + m.x1) / 2, y: (m.y0 + m.y1) / 2 - winTop }))   // 撮影・検証用（offset 座標）。12-15: 描く関数の外で 1 回だけ定義（関数の文脈を握らない）
const redMarkAt = (px: number, py: number) => base || px >= LAB ? undefined : redMarks.find(m => px >= m.x0 && px <= m.x1 && py >= m.y0 && py <= m.y1)
let rowBreaks = new Map<number, { px: number; text: string }[]>()   // 各行の並びの「同じコンティグの跳び」（11-23）
let lastPieces = new Map<number, Piece[]>(); let mrowsByHap = new Map<number, Trav[]>()   // 表示用（繰り返し通過をまとめた通過）
let ogHits: { o: OGroup; pa: number; pb: number; ly: number; lh: number }[] = []
// 11-20: 見出しの遺伝子帯で重なる群（APP の中の lncRNA など）を段に分ける（最大 3 段）。ogTH＝帯の高さ
const OGL = OGH; let ogTH = OGH; let ogLane = new Map<number, number>()
// 11-28（ui-fix）: 1 株にしか無い群（nhap=1。v2 では RNU2・U2 snRNA・lncRNA が多い）は株が多い DB（20 株以上）では 1 本の段に畳む（最下段・最背面）。
//   段は core（株の 9 割以上）→ その他 の順に割り当て、描くのは 畳んだ群 → その他 → core の順（core が最前面）
const ogSingle = (o: OGroup) => !!root && root.H >= 20 && o.nhap <= 1
const ogCore = (o: OGroup) => !!root && o.nhap >= 0.9 * root.H
let ogOrder: OGroup[] = []
/** 表示中の株（固定の行を除く）の、この範囲を通るコンティグの本数の内訳 */
function ctgSummary(): string { if (summ || !rows.length) return ''; const m = new Map<number, Set<string>>(); for (const r of rows) { let a = m.get(r.hid); if (!a) m.set(r.hid, a = new Set()); a.add(ctgBase(r)) }
  let n1 = 0, n2 = 0; for (const a of m.values()) if (a.size > 1) n2++; else n1++; return `　コンティグ 1 本 ${n1} 株${n2 ? `・2 本以上 ${n2} 株` : ''}` }
function ogLayout() { ogLane = new Map(); const vis = ogroups.filter(o => o.x1 >= view[0] && o.x0 <= view[1] && !(gfocOnly && gfoc.length && !gfoc.some(f => f.name === o.name || (o.para || []).includes(f.name))))
  const byX = (a: OGroup, b: OGroup) => a.x0 - b.x0 || (b.x1 - b.x0) - (a.x1 - a.x0)
  const core = vis.filter(o => !ogSingle(o) && ogCore(o)).sort(byX), rest = vis.filter(o => !ogSingle(o) && !ogCore(o)).sort(byX), single = vis.filter(ogSingle)
  const maxL = single.length ? 2 : 3; const ends: number[] = []
  for (const o of [...core, ...rest]) { let L = ends.findIndex(e => e < o.x0); if (L < 0) { if (ends.length < maxL) { L = ends.length; ends.push(o.x1) } else { L = maxL - 1; ends[L] = Math.max(ends[L], o.x1) } } else ends[L] = o.x1; ogLane.set(o.og, L) }
  if (single.length) { const L = ends.length; ends.push(0); for (const o of single) ogLane.set(o.og, L) }
  ogOrder = [...single, ...rest, ...core]
  ogTH = ends.length > 1 ? 1 + ends.length * OGL : OGH }   // 見出しの遺伝子トラックの当たり
// 段の凡例（11-22）: パネルの上に 1 行。今の段で使っている色と印だけを短い語で（長い説明は ? の中）
let lastKey = ''
function insHitAt(px: number, py: number): InsItem | null {
  let best: InsItem | null = null, bd = 1e9
  for (const h of insHits) { if (py < h.y - 1 || py > h.y + INS_H + 1) continue; const d = px < h.a ? h.a - px : px > h.b ? px - h.b : 0; if (d <= 3 && d < bd) { bd = d; best = h.it } }
  return best
}
// 挿入 1 件の窓: 配列（サーバの手元の .insann から）・Dfam・VEP（GRCh38 の純粋な挿入と参照だけの配列）・BLAST・BLAT
// 11-25（段階 2）: 挿入の札のクリックは Inspector の株の区間に（浮いた窓は無くした）。説明・RepeatMasker の当たり・配列・VEP の VCF の作り方はここから Inspector へ渡す
async function insExt(it: InsItem): Promise<IvExt | null> {
  if (!root) return null
  const hap = root.haps[it.hid]?.hap ?? '?'; const pn = rows.find(r => r.pid === it.pid)?.pn ?? ''; const ctg = contigOf(pn) || pn
  const ref = String((root as any).meta?.params?.seed_ref || 'GRCh38'); const human = /grch38|hg38|chm13/i.test(ref); const fly = /dm6|dmel/i.test(ref)
  const name = `${hap.replace(/#/g, '_')}_${ctg}_${it.cs}-${it.ce}`
  const seqOf = async (refOrient: boolean) => { const r = await fetchT(`/api/trav/insann/seq?db=${encodeURIComponent(db)}&id=${it.id}${refOrient ? '&ref=1' : ''}`); const j = await r.json(); if (j.error) throw new Error(j.error); return j.seq as string }
  const info = insTooltip(it, hap, ctg, insSources, extResults.get('ins:' + it.id)).slice(0, -1)
  { const used = new Set(it.src.split(',').filter(Boolean).map(Number)); for (const s0 of insSources) if (used.has(s0.sid) && s0.citation) info.push(`  引用（${s0.name}）: ${s0.citation}${s0.license ? `　ライセンス: ${s0.license}` : ''}`) }
  const single = !it.rc.includes('|')
  const vcf = /^grch38$/i.test(ref) && single ? async () => {
    const chr = it.rc.replace(/^chr/, '')
    if (it.side === 'alt' && it.re === it.rs) { const s0 = await seqOf(true); if (s0.length > 5000) return { lines: [], keys: [], note: `挿入が ${s0.length.toLocaleString()} bp と長いので VEP には送らない（5,000 bp まで）` }
      return { lines: [`${chr} ${it.rs + 1} ${it.rs} -/${s0.toUpperCase()} +`], keys: ['ins:' + it.id], note: `挿入（Ensembl の形式 ${chr} ${it.rs + 1} ${it.rs} -/…）` } }
    if (it.side === 'ref') { const s0 = await seqOf(true); if (s0.length > 5000) return { lines: [], keys: [], note: `参照だけの配列が ${s0.length.toLocaleString()} bp と長いので VEP には送らない（5,000 bp まで）` }
      return { lines: [`${chr} ${it.rs + 1} ${it.re} ${s0.toUpperCase()}/- +`], keys: ['ins:' + it.id], note: '参照だけの配列を、ほかの株での欠失として' } }
    if (it.side === 'alt' && it.re > it.rs) { const j = await (await fetchT(`/api/trav/insann/seq?db=${encodeURIComponent(db)}&id=${it.id}&ref=1`)).json(); if (j.error) throw new Error(j.error)
      if (!j.refseq) return { lines: [], keys: [], note: '置き換えられた参照の配列がサイドカーに無い（1 万 bp を超えるか、古い形式）。Bases レベルの VEP を使う' }
      if (j.refseq.length > 5000 || j.seq.length > 5000) return { lines: [], keys: [], note: `長すぎるので VEP には送らない（参照 ${j.refseq.length.toLocaleString()} bp・挿入 ${j.seq.length.toLocaleString()} bp、各 5,000 bp まで）` }
      return { lines: [`${chr} ${it.rs + 1} ${it.re} ${j.refseq.toUpperCase()}/${j.seq.toUpperCase()} +`], keys: ['ins:' + it.id], note: `参照の ${it.re - it.rs} bp を ${j.seq.length} bp で置き換える（Ensembl の形式 ${chr} ${it.rs + 1} ${it.re} REF/ALT）` } }
    return { lines: [], keys: [], note: '継ぎ目の挿入は VEP に送れない' }
  } : undefined
  let hits: string[] = []
  try { const j = await (await fetchT(`/api/trav/insann/allele?db=${encodeURIComponent(db)}&aid=${it.aid}`)).json(); if (j.hits?.length) hits = [`RepeatMasker の当たり ${j.hits.length}${j.allele?.rep != null && j.allele.rep !== it.aid ? '（同じ座位の代表のアレルのもの）' : ''}:`, ...(j.hits as any[]).slice(0, 8).map(h => `  ${h.qs + 1}–${h.qe}  ${h.name}（${h.cls}）${h.strand}  分岐 ${Number(h.div).toFixed(1)}%`), ...(j.hits.length > 8 ? [`  ほか ${j.hits.length - 8}`] : [])] } catch { /* 無くてもよい */ }
  return { title: `${hap} ${insLabel(it) || '挿入'}`, info: [...info, ...hits], name, getSeq: () => seqOf(false), organism: human ? 'Homo sapiens' : fly ? 'Drosophila melanogaster' : ref,
    ucscDb: /^grch38$/i.test(ref) ? 'hg38' : fly ? 'dm6' : /chm13/i.test(ref) ? 'hs1' : null, vcf, resultKey: 'ins:' + it.id }
}
// 塩基の段: 選んだ行（主画面で選んだ株の最初の行、無ければ最後にホバーした行）の見えている列を外部で調べる窓
let baseLastMi = -1
// 塩基の段で参照（seed_ref、例 GRCh38）の株の行。列の参照位置（rb + so[ri]）はこの株のノードの位置なので、VCF の REF はこの行から取る（B.refRow は比べる基準の行で、参照とは限らない）
function refSeqRow(B: BaseState): number | null { if (!root) return null; const rh = (root as any).refHid as number | undefined; const pre = String((root as any).meta?.params?.seed_ref || 'GRCh38')
  for (const ln of B.lines) if (ln.hid >= 0 && ln.hid === rh && !ln.cov) return ln.mi
  const i = B.rows.findIndex(r => r.label === pre || r.label.startsWith(pre + '#') || r.label.startsWith(pre + '.') || r.label.startsWith(pre + ' ')); return i >= 0 ? i : null }
const baseVep = new Map<number, Map<number, string>>()   // 塩基の段: 行 mi → 列 → VEP の札（このブラウザで問い合わせたもの）
// 11-25（段階 2）: 塩基の段の 1 行の列 c0..c1 と参照の違いを VCF の行に（Shift＋ドラッグで作った株の区間の「外部で調べる ▾」の VEP）。以前の External… の中身
function baseVcfFor(mi: number, c0: number, c1: number): IvExt['vcf'] {
  const B = base; if (!B || !root) return undefined
  const ref = String((root as any).meta?.params?.seed_ref || 'GRCh38'); const refRow = refSeqRow(B); const row = B.rows[mi]; const A = B.ann
  if (!/^grch38$/i.test(ref) || refRow == null || mi === refRow || !row) return undefined
  const refSeq = B.rows[refRow].seq || '', altSeq = row.seq || ''; const name = B.M.refname || ''
  let rp = A?.refPos; if (!rp) { rp = new Int32Array(B.cols.length).fill(-1); B.cols.forEach((c, i) => { const cc = c as any; if (c.kind !== 'base' || c.rb == null || cc.ri == null || !c.so || cc.cp) return; const o = c.so[cc.ri]; if (o != null && o >= 0) rp![i] = c.rb + o }) }
  const rpp = rp
  return async () => { const v = alnToVcf(refSeq, altSeq, rpp, c0, c1, name); return { lines: v.lines, keys: v.keys, note: `${row.label} と参照の違い（Bases レベルの ${c1 - c0 + 1} 列）${v.skipped ? `。${v.skipped} 件は参照の位置が取れないか長すぎるので除いた` : ''}` } }
}
// 検証用（11-24）: 塩基の段の 1 行（ラベルの先頭一致）と参照の違いを VCF の行に（全列）
;(window as any).__amipaBaseVcf = (label: string) => { const B = base; const RR = B ? refSeqRow(B) : null; if (!B || RR == null) return null; const mi = B.rows.findIndex(r => r.label.startsWith(label)); if (mi < 0) return null
  const rp = new Int32Array(B.cols.length).fill(-1); B.cols.forEach((c, i) => { const cc = c as any; if (c.kind !== 'base' || c.rb == null || cc.ri == null || !c.so || cc.cp) return; const o = c.so[cc.ri]; if (o != null && o >= 0) rp[i] = c.rb + o })
  return { ref: B.rows[RR].label, row: B.rows[mi].label, refname: B.M.refname, ...alnToVcf(B.rows[RR].seq || '', B.rows[mi].seq || '', rp, 0, B.cols.length - 1, B.M.refname || '') } }
;(window as any).__amipaVcfRoundtrip = (label: string) => { const v = (window as any).__amipaBaseVcf(label); const B = base; const RR = B ? refSeqRow(B) : null; if (!v || !B || RR == null) return null
  const isB = (ch: string) => !!ch && ch !== '-' && ch !== '.' && ch !== '~'
  const rs = (B.rows[RR].seq || '').toUpperCase(), as = (B.rows.find(r => r.label.startsWith(label))!.seq || '').toUpperCase()
  const rp = new Int32Array(B.cols.length).fill(-1); B.cols.forEach((c, i) => { const cc = c as any; if (c.kind !== 'base' || c.rb == null || cc.ri == null || !c.so || cc.cp) return; const o = c.so[cc.ri]; if (o != null && o >= 0) rp[i] = c.rb + o })
  // 参照の行の塩基（位置 → 塩基）と、両端の列
  const refAt = new Map<number, string>(); let cA = -1, cB = -1; for (let c = 0; c < rs.length; c++) if (isB(rs[c]) && rp[c] >= 0) { refAt.set(rp[c], rs[c]); if (cA < 0) cA = c; cB = c }
  const p0 = rp[cA], p1 = rp[cB]; let out = '', p = p0; let refMis = 0
  const vs = (v.lines as string[]).map(l => l.split(' ')).map(f => ({ pos: Number(f[1]) - 1, ref: f[3], alt: f[4] })).filter(x => x.pos >= p0 && x.pos <= p1).sort((a, b) => a.pos - b.pos)
  for (const x of vs) { while (p < x.pos) { out += refAt.get(p) ?? 'N'; p++ } for (let k = 0; k < x.ref.length; k++) if (refAt.get(x.pos + k) !== x.ref[k]) refMis++; out += x.alt; p = x.pos + x.ref.length }
  while (p <= p1) { out += refAt.get(p) ?? 'N'; p++ }
  let want = ''; for (let c = cA; c <= cB; c++) if (isB(as[c])) want += as[c]
  return { row: label, nvar: vs.length, skipped: v.skipped, refMismatch: refMis, len: [out.length, want.length], same: out === want, firstDiff: (() => { for (let i = 0; i < Math.min(out.length, want.length); i++) if (out[i] !== want[i]) return i; return out.length === want.length ? -1 : Math.min(out.length, want.length) })() } }
function updateKey() {
  const el = document.getElementById('tv_key'); if (!el) return
  const sw = (bg: string, extra = '') => `<span class="sw" style="background:${bg};${extra}"></span>`
  const k = (swatch: string, label: string, tip = '') => `<span class="k"${tip ? ` title="${tip}"` : ''}>${swatch}${label}</span>`
  const inv = k('<svg width="16" height="11" style="margin-right:3px;vertical-align:-1px"><rect x="1" y="1" width="14" height="9" fill="hsl(200,70%,46%)" stroke="#8e44ad" stroke-width="2"/><path d="M8.5 1.5 L2.5 5.5 L8.5 9.5 Z" fill="#6c2a8c" stroke="#fff" stroke-width="1"/></svg>', '逆向き（逆位）', 'そのコンティグの主な向きと逆に通る片。矢印は逆向きの片にだけ付く')
  let html = ''
  if (root && !base && !walkMode) {
    if (curRung() === 'cols' && cols) {
      const coarse = (cols.x1 - cols.x0 + 1) / cols.ncol > 20
      const maj = k(sw('linear-gradient(90deg, hsl(0,45%,78%), hsl(120,45%,78%), hsl(240,45%,78%))'), '多数派アレル', '最も多くの株が持つ配列。淡い色はブロックの色')
      const minor = coarse
        ? `<span class="k" title="多数派以外の配列。この株だけのもの（灰）と、ほかの株と共有するもの（橙→赤、共有する株が多いほど赤）">少数派アレル: ${sw(SOLO_COL)}この株だけ ${sw(`linear-gradient(90deg, ${shareColor(2, 90)}, ${shareColor(90, 90)})`)}共有（赤いほど多くの株）</span>`
        : k(CLS_COL.slice(1, 5).map(c => sw(c, 'width:7px;margin-right:0')).join('') + '<span style="margin-right:3px"></span>', '少数派アレル（同じ色＝同じ配列）', '多数派以外の配列。この株だけのものも含む')
      html = `<span class="kt">Anchors</span>${maj}${minor}${k(sw('#fff'), '錨なし（欠失）')}${k(sw('linear-gradient(#141414 0 3px, #fff 3px)'), '挿入（多数派より長い）', 'アレルの別とは独立。錨でない配列が多数派アレルの行より長い分')}${inv}`
    } else if (curRung() === 'blocks') {
      html = `<span class="kt">Blocks</span>${k(sw('linear-gradient(90deg, hsl(0,70%,46%), hsl(100,70%,46%), hsl(200,70%,46%), hsl(300,70%,46%))'), 'ブロック（同じ色＝同じ場所）')}${inv}${cols ? k(sw('#fff', 'border:1px dashed rgba(192,57,43,.9)'), '欠失') : ''}${k(sw('#fff', 'border:1px dashed #333'), '転座')}${k(sw('rgba(120,160,200,.45)', 'border:none;border-top:2px solid #e67e22'), '位置の定まらない片')}${k(sw('#fff', 'border:1px dotted #9aa0a6'), '置き違い（全株共通）')}${chkOn('tv_showctg') ? k(sw('linear-gradient(90deg,#495057 0 55%,#fff 55% 60%,#9aa3ab 60%)', 'border:none;height:6px'), '行の下の帯＝コンティグ（色で区別、黒の棒＝端）') : ''}${k(sw('#fff', 'border:none;border-left:3px double #b45309'), 'コンティグ内の不連続')}${k(sw('repeating-linear-gradient(135deg, hsl(200,70%,46%) 0 3px, rgba(255,255,255,.7) 3px 4px)'), '同じ場所を複数回')}`
    }
  }
  else if (root && base && !walkMode && base.rows.some(r => (r as any).read)) {   // 12-18: 塩基の段にリードがあるときだけ
    html = `<span class="kt">Reads</span>${k(sw('#e7ecf0'), '＋の鎖', 'リードの 5′→3′ が画面の左→右')}${k(sw(REV_BG, `border-bottom:2px solid ${REV_LINE}`), '−の鎖', 'リードの 5′→3′ が画面の右→左。逆位の帯（上辺の紫）の中では向きが入れ替わる。変異・欠失・挿入の色は鎖によらず同じ')}${k(`<span style="color:${BIAS_COL};margin-right:3px">▼</span>`, '変異の支持が片方の鎖に偏る', '要約（Summary）の行に付く印。範囲を通る全リードで、基準と違う塩基を支持するリードが 5 本以上・深さの 2 割以上あり、その 9 割以上が片方の鎖で、偶然では起きにくい（P < 0.001）列。列にカーソルを置くと鎖ごとの本数が出る')}${k(sw('#e4dbf7', 'border-top:2px solid #7c3aed'), '逆位（株・リードの逆向きの区間）')}`
  }
  if (html && insItems.length && showIns() && !base) html += `<span class="kt">Insertions</span>` + INS_LEGEND.map(([l, c]) => k(sw(c), l)).join('') + k(sw('#fff', 'border:1px dashed #111'), '参照だけ')
  // 11-27: 凡例の行は隠せる（右端の ▾、11-29 に左端から移した＝隠したときの「Legend ▸」と同じ側。隠すと細い「Legend ▸」だけ残る）。状態はブラウザに覚える。行の高さが変わるので描き直す（draw → 縦の窓・固定域）
  if (html) html = keyHidden ? `<button class="kx" type="button" title="凡例を出す">Legend ▸</button>` : html + `<button class="kx" type="button" title="凡例を隠す" style="margin-left:auto">▾</button>`
  el.classList.toggle('is-min', !!html && keyHidden)
  if (html !== lastKey) { el.innerHTML = html; lastKey = html }
}
let keyHidden = (() => { try { return localStorage.getItem('amipa.trav.keyHidden') === '1' } catch { return false } })()
$('key').addEventListener('click', e => { if (!(e.target as HTMLElement).closest('.kx')) return; keyHidden = !keyHidden; try { localStorage.setItem('amipa.trav.keyHidden', keyHidden ? '1' : '0') } catch { /* 保存できない環境 */ } updateKey(); draw() })
function pmark(name: string, t0: number): number { const t1 = performance.now(); try { performance.measure(name, { start: t0, end: t1 }) } catch { /* 古いブラウザ */ } return t1 }
function draw() { const t0 = performance.now(); drawInner(); pmark('lin:draw', t0); if (glRef.hl) glHover(glRef.hl) }   // 12-11: 描き直すと重ね（ov）が消えるので、遺伝子の一覧のホバーを描き直す
function drawInner() { try { grpSync(); paintAll(); paintPins(); hboxW(); hbox.style.display = root && !walkMode ? '' : 'none'; hfindCount(); goTry() } catch (e) { showErr('draw', e) } try { updateNav(); updateKey(); updateSelInfo(); uiSync() } catch { /* */ } try { ovw.setHidden(walkMode); ovw.draw() } catch   /* 11-17: ブロックの段で強制的に広げるのはやめた（ボタンで選んだ状態が効かず、重ねた帯がブロックを隠した） */ { /* */ } }
// リードの区画の配置: サンプルごとに 見出し＋深さ（12 px）＋詰めたリード（1 段 3 px、同じ段のリードの間は 6 px 以上空ける）。段は 64 まで（超えた分は出さず見出しに書く）。
// 片が無い（リードが多すぎる・範囲が広すぎる）ときは深さだけ（10-30: 以前は 64 段を超えると深さだけにしていて、深さ 100 前後の ecoli では錨の列の段でリードが出なかった）
const TR_DEP = 12, TR_LANE = 3, TR_MAXLANE = 64
function trColX(T: TReads, c: number) { return T.x0 + c * (T.x1 - T.x0 + 1) / T.ncol }
function layoutTReads(y0: number, W: number, mode: string): number {
  treadsLay = null; const T = treads; if (!T || mode !== 'coord' || (($('treads') as HTMLInputElement | null)?.checked === false)) return 0
  let max = 1; for (const d of T.dep) for (let i = 0; i < d.length; i++) if (d[i] > max) max = d[i]
  const blocks: TRBlock[] = []; let y = y0 + 14
  const comb = !effReadSel().length && T.samples.length > READ_COMBINE   // 全部・サンプルが多い: 合計 1 行（s = -1）
  if (comb && !T.depAll) { T.depAll = new Uint16Array(T.ncol); for (const d of T.dep) for (let i = 0; i < d.length; i++) T.depAll[i] = Math.min(65535, T.depAll[i] + d[i]) }
  if (comb) { max = 1; for (let i = 0; i < T.ncol; i++) if (T.depAll![i] > max) max = T.depAll![i] }
  const sIdx = comb ? [-1] : T.samples.map((_, s) => s)
  const lanesOf = sIdx.map(s => {
    let lanes: number[][] = []
    if (T.reads) { const rs = T.reads.map((r, i) => ({ i, a: Math.max(LAB, X(trColX(T, r.p[0]))), b: Math.min(W, X(trColX(T, r.p[r.p.length - 1] + 1))) })).filter((r, k) => (s < 0 || T.reads![r.i].s === s) && r.b > LAB && r.a < W).sort((p, q) => p.a - q.a)
      const ends: number[] = []; for (const r of rs) { let l = ends.findIndex(e => e + 6 < r.a); if (l < 0) { l = ends.length; ends.push(0); lanes.push([]) } ends[l] = r.b; lanes[l].push(r.i) }
    }
    return lanes })
  const detail = !!T.reads && lanesOf.some(l => l.length > 0)
  sIdx.forEach((s, k) => { const lanes = detail ? lanesOf[k].slice(0, TR_MAXLANE) : []; const h = 12 + TR_DEP + (detail ? lanes.length * TR_LANE + 2 : 0) + 4; blocks.push({ s, y, h, depH: TR_DEP, laneY: y + 12 + TR_DEP + 2, lanes, detail, nlane: lanesOf[k].length }); y += h })
  treadsLay = { y0, y1: y, blocks, max }; return y - y0
}
function drawTReads(W: number) {
  const T = treads, L = treadsLay; if (!T || !L) return
  g.fillStyle = '#d6dde3'; g.fillRect(LAB, L.y0 + 6, W - LAB, 1); g.fillStyle = '#556'; g.font = '10px system-ui'; g.textAlign = 'left'
  g.fillText(`リード（深さの最大 ${L.max}・${T.src === 'xdepth' ? `またぐリードの数${(T.level || 1) > 1 ? `（${T.level} 座標の平均）` : ''}` : '1 列 1 錨を通るアラインメントの数（標本）'}${T.overflow ? '・リードが多すぎる範囲なので深さだけ' : ''}）`, LAB + 2, L.y0 + 12)
  for (const B of L.blocks) {
    g.fillStyle = '#1c6e8c'; g.font = '10px system-ui'; g.fillText(`▸${B.s < 0 ? `全サンプル（${T.samples.length}）` : T.samples[B.s]}${B.detail ? `  ${B.lanes.reduce((t, l) => t + l.length, 0)} 本${B.nlane > B.lanes.length ? `（${B.nlane} 段中 ${B.lanes.length} 段）` : ''}` : ''}`, TREEW + 4, B.y + 10 + TR_DEP / 2)
    const dep = B.s < 0 ? T.depAll! : T.dep[B.s]; const yb = B.y + 12 + B.depH
    for (let c = 0; c < T.ncol; c++) { const v = dep[c]; if (!v) continue; const a = Math.max(LAB, X(trColX(T, c))), b = Math.min(W, X(trColX(T, c + 1))); if (b <= LAB || a >= W) continue; const hh = Math.max(1, B.depH * v / L.max); g.fillStyle = '#9fb3c8'; g.fillRect(a, yb - hh, Math.max(1, b - a), hh) }
    if (!B.detail || !T.reads) continue
    B.lanes.forEach((lane, li) => { const yy = B.laneY + li * TR_LANE
      for (const i of lane) { const r = T.reads![i]; let prevB = -1
        for (let k = 0; k < r.p.length; k += 2) { const a = Math.max(LAB, X(trColX(T, r.p[k]))), b = Math.min(W, X(trColX(T, r.p[k + 1] + 1))); if (b <= a) continue
          if (prevB >= 0 && a > prevB) { g.fillStyle = '#b8c4cf'; g.fillRect(prevB, yy + 1, a - prevB, 1) }   // 片の間（錨を外れた所）は細い線
          g.fillStyle = '#4a6fa5'; g.fillRect(a, yy, Math.max(1, b - a), TR_LANE - 1); prevB = b }
        { const a = Math.max(LAB, X(trColX(T, r.p[0]))), b = Math.min(W, X(trColX(T, r.p[r.p.length - 1] + 1))); g.fillStyle = '#16325c'; if (a > LAB) g.fillRect(a, yy - 1, 1, TR_LANE + 1); if (b < W) g.fillRect(b - 1, yy - 1, 1, TR_LANE + 1) } } })   // リードの両端の印（同じ段の別のリードと、リードの中の切れ目を見分ける）
  }
}
// ホバー: リードの区画ならサンプル・深さ・その段のリード名
function treadsHover(e: MouseEvent): boolean {
  const T = treads, L = treadsLay; if (!T || !L || oy(e) < L.y0 || oy(e) >= L.y1 || e.offsetX < LAB) return false
  const B = L.blocks.find(b => oy(e) >= b.y && oy(e) < b.y + b.h); if (!B) { tip.style.display = 'none'; return true }
  const x = xOfPx(e.offsetX); const c = Math.floor((x - T.x0) / (T.x1 - T.x0 + 1) * T.ncol); const ok = c >= 0 && c < T.ncol; const lines = [`${B.s < 0 ? '全サンプル' : T.samples[B.s]}  座標 ${fmt(Math.floor(x))}  深さ ${ok ? (B.s < 0 ? T.depAll![c] : T.dep[B.s][c]) : 0}（${T.src === 'xdepth' ? 'この列をまたぐリードの数' : 'この列で標本した錨 1 個を通るアラインメントの数'}）${T.zf && ok && B.s >= 0 ? `  リードが通らない錨 ${Math.round(100 * T.zf[B.s][c] / 255)}%（そのサンプルに無いアレルなど）` : ''}`]
  if (B.detail && T.reads && oy(e) >= B.laneY) { const li = Math.floor((oy(e) - B.laneY) / TR_LANE); const lane = B.lanes[li]
    if (lane) for (const i of lane) { const r = T.reads[i]; if (c >= r.p[0] - 1 && c <= r.p[r.p.length - 1] + 1) { if (!r.n) { r.n = '…'; void readNameOf(r) } lines.push(`リード ${r.n}（${T.samples[r.s] ?? ''}・アラインメント #${r.a}）  座標 ${fmt(Math.floor(trColX(T, r.p[0])))}–${fmt(Math.floor(trColX(T, r.p[r.p.length - 1] + 1)))}${r.p.length > 2 ? `  ${r.p.length / 2} 片（間は錨を外れた所）` : ''}`); break } } }
  tip.style.display = 'block'; placeNearSoon(tip, e.clientX, e.clientY); tip.textContent = lines.join('\n'); return true
}
// 11-25: 要約（細い通過）の列を描く。part＝fill（塗りと片の印）・rep（反復の帯）・copy（コピーの線）。各列は従来の 1 画素幅の片と同じ形で描く
//   塗りは同じ色の矩形を重ねた合成（backend が 1−Π(1−aᵢ) を出す）、印は列ごと（逆位＝紫の枠、位置の定まらない片だけの列＝白く薄め＋橙の線、転座・置き違い＝破線）
function paintSumm(hid: number, y: number, part: 'under' | 'fill' | 'rep' | 'copy', colBlk: Int32Array | null) {
  const S = summ?.byHid.get(hid); if (!S || !summ) return
  const sx = wPx() / summ.pxw; const yy = y + 2, hh = BLK; const N = S.a.length
  const runs = (A: Uint8Array, key: (c: number) => number, fn: (c0: number, c1: number, v: number) => void) => { for (let c = 0; c < N;) { const v = A[c]; if (!v) { c++; continue } const k = key(c); let e = c; while (e + 1 < N && A[e + 1] === v && key(e + 1) === k) e++; fn(c, e, v); c = e + 1 } }
  if (part === 'fill' || part === 'under') {   // under＝詳細の片の前に描く層（その列に後から詳細の片が掛かる細い片）、fill＝後に描く層
    const Aa = part === 'fill' ? S.a : S.au, Ff = part === 'fill' ? S.f : S.fu
    runs(Aa, c => (Ff[c] & SF.INV) ? -1 : colBlk ? colBlk[c] : 0, (c0, c1, v) => { if (Ff[c0] & SF.INV) return; g.globalAlpha = v / 255; g.fillStyle = `hsla(${hue(colBlk ? colBlk[c0] : 0)}, 70%, 46%, 1)`; g.fillRect(LAB + c0 * sx, yy, (c1 - c0 + 1) * sx, hh) }); g.globalAlpha = 1
    for (let c = 0; c < N; c++) { const f = Ff[c]; if (!(f & (SF.COV | SF.SPARSE | SF.INV))) continue; const px0 = LAB + c * sx   // 印＝その列で最後に描いた細い片のもの（従来の 1 画素の片と同じ形）
      if (f & SF.SPARSE) { g.fillStyle = 'rgba(255,255,255,.6)'; g.fillRect(px0, yy, sx, hh); g.fillStyle = '#e67e22'; g.fillRect(px0, yy, sx, 2) }
      if (f & SF.INV) { g.fillStyle = '#8e44ad'; g.fillRect(px0, yy, sx, hh) }   // 細い逆位の片の紫の枠（線幅 2）は 3 画素の紫の帯に見える。backend が枠の覆う列に印を付ける
      else if (f & SF.COMMON) { g.strokeStyle = '#9aa0a6'; g.lineWidth = 1; g.setLineDash([1, 2]); g.strokeRect(px0 + .5, yy + .5, Math.max(0, sx - 1), hh - 1); g.setLineDash([]) }
      else if (f & SF.DISP) { g.strokeStyle = '#333'; g.lineWidth = 1; g.setLineDash([3, 2]); g.strokeRect(px0 + .5, yy + .5, Math.max(0, sx - 1), hh - 1); g.setLineDash([]) } }
  } else if (part === 'rep') { runs(S.ra, () => 0, (c0, c1, v) => { g.globalAlpha = v / 255; g.fillStyle = 'rgb(120,20,20)'; g.fillRect(LAB + c0 * sx, y + 1, (c1 - c0 + 1) * sx, 2) }); g.globalAlpha = 1 }
  else { runs(S.ca, () => 0, (c0, c1, v) => { g.globalAlpha = v / 255; g.strokeStyle = '#c0392b'; g.lineWidth = 2; g.beginPath(); g.moveTo(LAB + c0 * sx, y + BLK + 3); g.lineTo(LAB + (c1 + 1) * sx, y + BLK + 3); g.stroke() }); g.globalAlpha = 1 }
}
// ---- 12-14（cnv-linear）: コピー数 ----
// L1＝各行の下の細い帯（その株がこの区画を何回通るか。株の全コンティグ、除外コンティグも数える）。L2＝見出しの集計の帯（区画ごとの 0／2／3+ の株の割合）。
// 材料は prep の <db>.cnv（/api/trav/cnv。範囲のビンの数が画面の幅以下になる最も細かいレベル）。1 ビンのレコードの読み方は prep/amipa_prep/trav_cnv.py。
// L3＝コピーを展開（Tracks › Expand copies）: 同じ株の重なる通過（2 回目以降と除外コンティグ）を株の下の段に。段は横軸の始まりの順に詰める（最少の段数＝重なりの深さ）
type CnvData = { key: string; W: number; k0: number; nb: number; H: number; rec: Uint8Array; lv: number }
let cnvD: CnvData | null = null; let cnvP: Promise<void> | null = null; let xpassRows: Trav[] = []; let cnvReq = 0; let cnCapped = 0; let lastLaneOf: Map<Trav, number> | null = null; let lastNLane = new Map<number, number>()
const CNH = 5, L2H = 20; let CNT = 0
const CN_LANE_MAX = 8, CN_EXTRA_MAX = 400   // 株あたりの段の上限・全株で足す段の上限
const cnvOn = () => !!(root as any)?.hasCnv && chkOn('tv_cnband') && !base
const cnExp = () => chkOn('tv_cnexp') && ($('mode') as HTMLSelectElement).value === 'coord'
const cnvKey = () => `${db}|${Math.floor(view[0])}:${Math.ceil(view[1])}|${Math.floor(bodyPx())}`
// 1 ビンのレコード → 回数の目安（0＝欠失、1、2 以上は cnhi、CN_NODATA＝その株のコンティグが届いていない）。
//   2 回以上は「ビンの bp の 1/7 を超えて 2 回以上」かつ cnhi。欠失はビンの半分以上か、ビンの中に 7 レベル下で欠失のビンがある（dl）。
//   届いていないはビンの半分以上がそうであるとき
const CN_NODATA = 16
function cnOfRec(b0: number, b1: number): number { const qd = b0 >> 6, u2 = (b0 >> 3) & 7, u3 = b0 & 7, dl = b1 >> 7, qn = (b1 >> 4) & 7, hi = b1 & 15
  if (hi >= 3 && u3 >= 2) return hi; if (hi >= 2 && u2 >= 2) return 2; return qd >= 2 || dl ? 0 : qn >= 4 ? CN_NODATA : 1 }
async function loadCnv() {
  if (!root || !(root as any).hasCnv) { cnvD = null; return }   // 12-21: 帯を出さないときも取る（樹形図の距離が欠失を数えるのに使う。帯の描画は cnvOn で切る）
  const key = cnvKey(); if (cnvD && cnvD.key === key) return
  const my = ++cnvReq
  try { const r = await getJson(`/api/trav/cnv?db=${encodeURIComponent(db)}&x0=${Math.floor(view[0])}&x1=${Math.ceil(view[1])}&ncol=${Math.floor(bodyPx())}`); const j = await r.json()
    if (my !== cnvReq || !j || j.error || !j.rec) { if (j?.error) console.warn('[trav/cnv]', j.error); return }
    cnvD = { key, W: j.W, k0: j.k0, nb: j.nb, H: j.H, rec: u8(j.rec), lv: j.lv }; cnvColsMemo = null; draw() } catch (e) { console.warn('[trav/cnv]', e) }
}
// 画面の列ごとの回数（株ごとに必要になったときだけ作る）。複数のビンが 1 列に入れば 2 回以上の最大、無ければ欠失のビンが半分以上なら 0
let cnvColsMemo: { key: string; pa: Int32Array; pb: Int32Array; n: number; by: Map<number, Uint8Array> } | null = null
function cnvCols(hid: number): Uint8Array | null {
  const D = cnvD; if (!D || !root || hid < 0 || hid >= D.H) return null
  const n = Math.max(1, Math.ceil(wPx())); const key = D.key + '|' + n + '|' + view[0] + ':' + view[1]
  if (!cnvColsMemo || cnvColsMemo.key !== key) { const pa = new Int32Array(D.nb), pb = new Int32Array(D.nb)
    for (let j = 0; j < D.nb; j++) { const a = Math.max(view[0], (D.k0 + j) * D.W), b = Math.min(view[1] + 1, (D.k0 + j + 1) * D.W); if (b <= a) { pa[j] = 1; pb[j] = 0; continue }
      pa[j] = Math.max(0, Math.floor(X(a) - LAB)); pb[j] = Math.min(n - 1, Math.max(pa[j], Math.ceil(X(b) - LAB) - 1)) }
    cnvColsMemo = { key, pa, pb, n, by: new Map() } }
  const M = cnvColsMemo; const got = M.by.get(hid); if (got) return got
  const v = new Uint8Array(M.n).fill(255), nd = new Uint16Array(M.n), nz = new Uint16Array(M.n), nn = new Uint16Array(M.n); const off = hid * D.nb * 2
  for (let j = 0; j < D.nb; j++) { if (M.pb[j] < M.pa[j]) continue; const c = cnOfRec(D.rec[off + 2 * j], D.rec[off + 2 * j + 1])
    for (let k = M.pa[j]; k <= M.pb[j]; k++) { nn[k]++; if (c === 0) nd[k]++; else if (c === CN_NODATA) nz[k]++; else if (c >= 2) { if (v[k] === 255 || v[k] < c) v[k] = c } } }
  for (let k = 0; k < M.n; k++) if (v[k] === 255 && nn[k]) v[k] = nd[k] * 2 >= nn[k] ? 0 : (nd[k] + nz[k]) * 2 >= nn[k] ? CN_NODATA : 1
  M.by.set(hid, v); return v
}
const cnColor = (c: number) => c === CN_NODATA ? '#e4e4e4' : c === 0 ? '#9a9a9a' : c === 2 ? '#5b9bd5' : c === 3 ? '#2f6db5' : c === 4 ? '#1f4e8c' : '#0d2c5a'
function paintCnStrip(hid: number, y0: number) {
  const v = cnvCols(hid); if (!v) return
  for (let c = 0; c < v.length;) { const a = v[c]; if (a === 1 || a === 255) { c++; continue } let e = c; while (e + 1 < v.length && v[e + 1] === a) e++
    g.fillStyle = cnColor(a); g.fillRect(LAB + c, y0, e - c + 1, CNH - 1); c = e + 1 }
}
// L2: 列ごとに 欠失／2 回／3 回以上 の株の割合（表示中の株＝絞り込み後。各株の帯 cnvCols を数える）
let l2Cnt: { f0: Float32Array; f2: Float32Array; f3: Float32Array; nh: number } | null = null
function paintL2(y0: number, W: number) {
  l2Cnt = null; if (!cnvD || !root) return
  const hs = [...new Set(rowHids)].filter(h => h >= 0); if (!hs.length) return
  const n = Math.max(1, Math.ceil(wPx())); const f0 = new Float32Array(n), f2 = new Float32Array(n), f3 = new Float32Array(n)
  for (const h of hs) { const v = cnvCols(h); if (!v) continue; for (let c = 0; c < n && c < v.length; c++) { const a = v[c]; if (a === 0) f0[c]++; else if (a === 2) f2[c]++; else if (a >= 3 && a !== 255 && a !== CN_NODATA) f3[c]++ } }
  for (let c = 0; c < n; c++) { f0[c] /= hs.length; f2[c] /= hs.length; f3[c] /= hs.length }
  l2Cnt = { f0, f2, f3, nh: hs.length }
  g.fillStyle = '#f4f6f9'; g.fillRect(LAB, y0, W - LAB, L2H - 2); const hh = L2H - 4
  // 高さは割合の平方根（1 割でも 3 割ほどの高さ。小さな山も見えるように）。中の積み上げは割合に比例
  for (let c = 0; c < n; c++) { const tot = f0[c] + f2[c] + f3[c]; if (tot <= 0) continue; const sc = hh * Math.sqrt(Math.min(1, tot)) / tot; let yb = y0 + L2H - 2; const seg = (k: number, col: string) => { if (k <= 0) return; const h = Math.min(yb - y0 - 1, Math.max(1, sc * k)); g.fillStyle = col; g.fillRect(LAB + c, yb - h, 1, h); yb -= h }
    seg(f3[c], cnColor(3)); seg(f2[c], cnColor(2)); seg(f0[c], cnColor(0)) }
  g.fillStyle = '#666'; g.font = '10px system-ui'; const lbl = 'コピー数'; g.fillText(lbl, LAB - g.measureText(lbl).width - 4, y0 + 12)
}
const pct = (f: number) => `${Math.round(f * 100)}%`
function l2Tip(px: number): string | null {
  const L = l2Cnt; if (!L) return null; const c = Math.floor(px - LAB); if (c < 0 || c >= L.f0.length) return null
  const ls = lenSummary()
  return `${ls ? ls + '\n' : ''}コピー数（表示中の ${L.nh} 株）: 欠失 ${pct(L.f0[c])}・2 回 ${pct(L.f2[c])}・3 回以上 ${pct(L.f3[c])}\n灰＝欠失、青＝2 回、濃い青＝3 回以上（帯の高さは割合の平方根）。区画は ${fmt(cnvD!.W)} 座標ずつ${cnvD!.lv ? '（粗いレベル: 2 回以上は区画の中の最も多い回数、欠失は区画の 1/128 ほどより大きいもの）' : ''}\nクリック: この山の区間へ`
}
// L2 のクリック: その列を含む「2 回以上か欠失の株がいる」列の連なりへ（両側に 2 割の余白）
function l2Go(px: number): boolean {
  const L = l2Cnt; if (!L) return false; const n = L.f0.length; const c = Math.floor(px - LAB); if (c < 0 || c >= n) return false
  const th = 1 / Math.max(1, L.nh) - 1e-6
  const hot = (k: number) => L.f2[k] + L.f3[k] >= th; const hotDel = (k: number) => L.f0[k] >= th
  const f = hot(c) ? hot : hotDel(c) ? hotDel : null; if (!f) return false
  let a = c, b = c; while (a > 0 && f(a - 1)) a--; while (b < n - 1 && f(b + 1)) b++
  const x0 = xOfPx(LAB + a), x1 = xOfPx(LAB + b + 1); const pad = Math.max(2, (x1 - x0) * 0.2); goRange(x0 - pad, x1 + pad, false); return true
}
// 株の区間の内訳（ホバー）。同じ所を続けて聞かないよう覚える
const cnAtMemo = new Map<string, string>()
function cnLine(hid: number, px: number, y: number, rowY: number, rowH: number): string[] {
  if (!cnvOn() || !cnvD) return []
  const v = cnvCols(hid); const c = Math.floor(px - LAB); if (!v || c < 0 || c >= v.length || v[c] === 255) return []
  const a = v[c]; const inStrip = y >= rowY + rowH - CNH - 2
  const out = [a === CN_NODATA ? '  コピー数 不明（この区画の半分以上にこの株のコンティグが届いていない）' : `  コピー数 ×${a}${a >= 15 ? '+' : ''}${a === 0 ? '（欠失: この区画の半分以上を、他の株の多くは通るのにこの株は通らない）' : a >= 2 ? '（この区画で 2 回以上通る）' : ''}`]
  if (!inStrip && a === 1) return []
  const x0 = Math.floor(xOfPx(LAB + c)), x1 = Math.ceil(xOfPx(LAB + c + 1)); const k = `${db}|${hid}|${x0}|${x1}`; const got = cnAtMemo.get(k)
  if (got != null) { if (got) out.push(got) } else { cnAtMemo.set(k, ''); void getJson(`/api/trav/cnvat?db=${encodeURIComponent(db)}&hid=${hid}&x0=${x0}&x1=${x1}`, { free: true }).then(r => r.json()).then(j => {
      const cs = (j?.contigs || []) as { path: string; n: number; excl: boolean; c0: number | null; c1: number | null }[]; cnAtMemo.set(k, cs.length ? '  内訳（この区画に掛かる通過）: ' + cs.slice(0, 6).map(q => `${contigOf(q.path) || q.path}${q.c0 != null && q.c1 != null ? ` ${(q.c0 / 1e6).toFixed(2)}–${(q.c1 / 1e6).toFixed(2)} Mb` : ''}${q.n > 1 ? ` ×${q.n}` : ''}${q.excl ? '（除外コンティグ）' : ''}`).join('・') + (cs.length > 6 ? ` ほか ${cs.length - 6}` : '') : '')
      if (cvOver && lastMoveEv && cnAtMemo.get(k)) cv.dispatchEvent(new MouseEvent('mousemove', { clientX: lastMoveEv.clientX, clientY: lastMoveEv.clientY, bubbles: true })) }).catch(() => { cnAtMemo.delete(k) }) }
  return out
}
// 撮影・検証用: 株の行の位置（canvas の offset 座標）と、列ごとのコピー数（L1 の材料）
;(window as any).__amipaRowY = (hap: string) => { if (!root) return null; const h = root.haps.findIndex(x => x.hap === hap); const k = rowHids.indexOf(h); return k < 0 ? null : { y: rowTop[k] - winTop, h: rowHgt[k], lanes: lastNLane.get(h) || 1 } }
;(window as any).__amipaCn = (hap: string) => { if (!root) return null; const h = root.haps.findIndex(x => x.hap === hap); const v = cnvCols(h); if (!v) return null; const out: Record<string, number> = {}; for (const a of v) out[a] = (out[a] || 0) + 1; return { lv: cnvD?.lv, W: cnvD?.W, hist: out } }
// L3: 株ごとの段（横軸の始まりの順に、重なり 2 座標以上の通過を別の段へ）。返り値は通過 → 段、株 → 段の数
function cnLanes(byHap: Map<number, Trav[]>): { laneOf: Map<Trav, number>; nLane: Map<number, number>; capped: number } {
  const laneOf = new Map<Trav, number>(), nLane = new Map<number, number>(); let extra = 0, capped = 0
  for (const [hid, ts] of byHap) { const vis = ts.filter(r => r.x1 >= view[0] && r.x0 <= view[1]).sort((p, q) => p.x0 - q.x0 || Number(!!(p as any).xp) - Number(!!(q as any).xp) || p.copy - q.copy || p.pid - q.pid || p.i0 - q.i0)
    const ends: number[] = []
    for (const r of vis) { let l = ends.findIndex(e => e - r.x0 < 2); if (l < 0) { if (ends.length < CN_LANE_MAX && extra < CN_EXTRA_MAX) { l = ends.length; ends.push(-Infinity); if (l > 0) extra++ } else { l = ends.length - 1; capped++ } }
      ends[l] = Math.max(ends[l], r.x1); laneOf.set(r, l) }
    nLane.set(hid, Math.max(1, ends.length)) }
  return { laneOf, nLane, capped }
}
function drawCore() {
  labMaxR = 0; CNT = 0
  if (base && root) { drawBaseCore(); return }
  const useCols = !!cols && wantCols(); const ogOn = ogroups.length > 0 || !!gdens; ogLayout(); TOP = 36 + (ogOn ? ogTH + 2 : 0)   // 11-10: 合意列（ブロックの帯）は最大 18 px → 11-17: 4〜10 px に細く（ユーザ要望）
  const W = cv.parentElement!.clientWidth; const mode = ($('mode') as HTMLSelectElement).value; ROW = mode === 'rows' ? 22 : 12   // 11-20: 15 → 12（帯 8 px＋上下の余白。縦を詰める）
  CNT = cnvOn() && mode === 'coord' ? L2H : 0; TOP += CNT; const cnH = CNT ? CNH : 0   // 12-14: コピー数の集計の帯（見出しの下端）と各行の帯
  const ctH = ctgStripOn() ? CSH + 2 : 0; ctgHits = []   // 12-18: コンティグの帯
  // 行の高さ: 遺伝子レーンのある行だけ段数ぶん高く（3 + 10 × 段）
  // 繰り返し通過（同じ場所を k 回）: 錨の列の段では k 段の小行に分けて各回のセルを出す（塩基の段の ·2 の行に対応）。ブロックの段は 1 片 ×k のまま
  // 12-14: コピーを展開するときは通過をまとめず（1 通過 1 片）、除外コンティグの通過も足して、株の中の段に分ける（cnLanes）
  const expOn = cnExp(); const mergedByHap = new Map<number, Trav[]>(); for (const r of (expOn ? [...rows, ...xpassRows] : mergePasses(rows))) { if (!mergedByHap.has(r.hid)) mergedByHap.set(r.hid, []); mergedByHap.get(r.hid)!.push(r) }
  const LN = expOn ? cnLanes(mergedByHap) : null; cnCapped = LN ? LN.capped : 0
  const passK = new Map<number, number>(); if (LN) for (const [hid, k] of LN.nLane) passK.set(hid, k); else if (useCols) for (const [hid, ts] of mergedByHap) { let k = 1; for (const r of ts) if ((r.k || 1) > k && r.x1 >= view[0] && r.x0 <= view[1]) k = r.k!; passK.set(hid, k) }
  const laneY = (t: Trav) => LN ? (LN.laneOf.get(t) || 0) * (BLK + 1) : 0; lastLaneOf = LN ? LN.laneOf : null; lastNLane = LN ? LN.nLane : new Map()
  const PH = pinnedHids(); nPinRows = PH.length; rowHids = root ? [...PH, ...hapOrder] : []; pinSec = null
  // 11-20: 遺伝子の段は帯のすぐ下（y+2+BLK+3）から描くので、行の高さは ROW と遺伝子の段の下端の大きい方（以前は ROW に足していて 1 行 7〜12 px 余った）
  focusMissing(mergedByHap); gfHits = []
  rowTop = []; rowHgt = []; insHits = []; const insOn = insItems.length > 0 && showIns(); { let yy = TOP; const gOn = genes.length > 0 && showGenes(); grpHdrs = []; rowHids.forEach((hid, k) => { if (k >= nPinRows) { const lb = grpLabelAt(k > nPinRows ? rowHids[k - 1] : -1, hid); if (lb) { grpHdrs.push({ y: yy, label: lb }); yy += GH } } let nl = 0; if (gOn) { const m = geneLanesByHid.get(hid); if (m) for (const L of m.values()) nl = Math.max(nl, L + 1) } const h = ((passK.get(hid) || 1) - 1) * (BLK + 1) + cnH + ctH + focusH(hid) + (nl ? Math.max(ROW, 2 + BLK + 1 + GLH * nl + 1) : ROW) + (insOn && insByHid.has(hid) ? INS_H + 2 : 0); rowTop.push(yy); rowHgt.push(h); yy += h; if (k === nPinRows - 1) { yy += PIN_SEP; pinSec = { y: TOP, h: yy - TOP } } }) }
  { const og = ogOn ? ogTH + 2 : 0; hdrStrips = []; const add = (id: string, a: number, b: number) => { if (b > a) hdrStrips.push({ id, y: a, h: b - a }) }
    add('cons', 0, TOP - CNT - 12 - og)   // 11-17: 錨の列のアレルの種類数の行は消した（Per row で位置が合わず、下の行と同じ情報）
    if (ogOn) add('genes', TOP - CNT - 12 - og, TOP - CNT - 12); add('coord', TOP - CNT - 12, TOP - CNT); add('cnv', TOP - CNT, TOP) }
  const RH = layoutTReads(rowsBottom(), W, mode); const H = rowsBottom() + RH + 20
  surface(W, H)
  g.fillStyle = '#fafafa'; g.fillRect(0, 0, W, H)
  if (!root) return
  const [v0, v1] = view; const BB = TOP - CNT - 12 - (ogOn ? ogTH + 2 : 0)   // ブロックの帯の底（遺伝子トラックを出すときはその上）
  // 上段: ブロック（色は番号、高さは通るハプロタイプの割合）、×n の赤い帯、もつれの縦縞、境界（支持と持続度）
  const rcp = (mode === 'rows' && rowColPx && rowColPx.length === blocks.length + 1) ? rowColPx : null   // 各行の並び: 上段のブロックを行の列の位置に描く（行と上段の幅を揃える）
  const RT = root; blocks.forEach((b, bi) => {
    const px0 = rcp ? rcp[bi] : Math.max(LAB, X(b.x0)), px1 = rcp ? Math.max(rcp[bi] + 1, rcp[bi + 1]) : Math.min(W, X(b.x1 + 1)); const h = 4 + 6 * Math.min(1, b.nhap / RT.H)
    g.fillStyle = `hsla(${hue(b.id)}, 70%, 50%, .85)`; g.fillRect(px0, BB - h, Math.max(1, px1 - px0), h); g.strokeStyle = 'rgba(0,0,0,.5)'; g.lineWidth = 1; g.strokeRect(px0 + .5, BB - h + .5, Math.max(1, px1 - px0) - 1, h - 1)
    if (b.nhap2 > 0) { g.fillStyle = 'rgba(192,57,43,.9)'; g.fillRect(px0, BB, Math.max(1, px1 - px0), 3) }
    if (b.tangled) { g.fillStyle = 'rgba(120,120,120,.45)'; g.fillRect(px0, BB - h, Math.max(1, px1 - px0), h); if (px1 - px0 > 10 && h >= 8) { g.fillStyle = '#fff'; g.font = 'bold 9px system-ui'; g.fillText('?', (px0 + px1) / 2 - 3, BB - h / 2 + 4) } }
  })
  { // 全体図の枠（開いている範囲）の両端から合意列の両端へ黒線（11-10）。全体図はこのキャンバスの真上にあるので、上端 y=0 から引く
    const vc = ovw.viewClient(); const r = cv.getBoundingClientRect()
    if (vc && r.width && !rcp) { const top = BB - 18; g.strokeStyle = '#111'; g.lineWidth = 1.2; g.beginPath(); g.moveTo(vc[0] - r.left, 0); g.lineTo(LAB, top); g.moveTo(vc[1] - r.left, 0); g.lineTo(W, top); g.stroke() }
  }
  { // 11-29: 札はブロックごとでなく表示範囲全体に 1 つ（以前はブロックごとの「長さ 株数/全株」で、ブロックが多いと前の札と重なるものを省くため一部にだけ付いて見えた）。個々のブロックはホバーで
    const t = viewRangeText(); const nb = blocks.filter(b => b.x1 >= v0 && b.x0 <= v1).length
    const lt = `${t.short === 'All' ? t.text : t.short}　ブロック ${nb.toLocaleString('en-US')}${ctgSummary()}`; g.font = '10px system-ui'; const tw = g.measureText(lt).width
    g.fillStyle = 'rgba(250,250,250,.85)'; g.fillRect(LAB, BB - 21, tw + 6, 11); g.fillStyle = '#333'; g.fillText(lt, LAB + 3, BB - 12)
  }
  if (ogOn) {   // 見出しの遺伝子トラック: 群＝1 本の矢印（濃い青緑＝core 90% 以上、薄い＝accessory、灰＝擬似が多数、紫＝RNA）。向きは群の多数
    const y0 = TOP - CNT - 12 - ogTH; g.fillStyle = '#f3f6f7'; g.fillRect(LAB, y0, W - LAB, ogTH); g.fillStyle = '#666'; g.font = '10px system-ui'; const lbl = '遺伝子群'; g.fillText(lbl, LAB - g.measureText(lbl).width - 4, y0 + OGH - 2)
    ogHits = []
    if (!ogroups.length && gdens && gdens.n.length) {   // 全景: 遺伝子の密度（棒の高さ＝1 株あたりの遺伝子数、赤＝株で有無・コピー数が違う遺伝子）
      const D = gdens; const mx = Math.max(0, ...D.n) || 1;   /* 11-26: 前計算の密度は 1 株あたり（区間ごとに 1 未満がある）ので 1 で頭打ちにしない */ const Wd = D.x1 - D.x0 + 1
      for (let k = 0; k < D.nbin; k++) { if (!D.n[k]) continue; const xa = D.x0 + k * Wd / D.nbin, xb = D.x0 + (k + 1) * Wd / D.nbin; const pa = Math.max(LAB, X(xa)), pb = Math.min(W, X(xb)); if (pb <= pa) continue
        const h = Math.max(1, (OGH - 3) * D.n[k] / mx); g.fillStyle = '#0d7c86'; g.fillRect(pa, y0 + OGH - 1 - h, Math.max(1, pb - pa), h)
        if (D.v[k]) { const hv = Math.max(1, (OGH - 3) * D.v[k] / mx); g.fillStyle = '#d62728'; g.fillRect(pa, y0 + OGH - 1 - hv, Math.max(1, pb - pa), hv) } }
      g.fillStyle = '#555'; g.font = '9px system-ui'; g.fillText(`遺伝子の密度（${D.hap ? `${D.hap} の注釈だけ${D.stale?.length ? `。${D.stale[0]}` : ''}、` : ''}最大 ${mx >= 10 ? mx.toFixed(0) : mx.toPrecision(2)}/区間${D.src === 'gdens' ? '・1 株あたり' : ''}${D.hasVar ? '、赤＝株で有無・コピー数が違う' : ''}。拡大すると個々の遺伝子）`, LAB + 4, y0 + 9)
    }
    for (const o of ogOrder) { if (o.x1 < v0 || o.x0 > v1) continue; const pa = Math.max(LAB, X(o.x0)), pb = Math.min(W, X(o.x1 + 1)); const w = Math.max(2, pb - pa); const core = o.nhap >= 0.9 * root.H; const nlg = ogTH > OGH ? (ogTH - 1) / OGL : 1; const ly = nlg > 1 ? y0 + 1 + (ogLane.get(o.og) || 0) * OGL : y0, lh = nlg > 1 ? OGL : OGH
      const fo = gfoc.find(f => f.name === o.name || (o.para || []).includes(f.name)); if (fo) gfHalo(fo, pa, pa + w, ly, lh); if (gfoc.length && !fo) g.globalAlpha = 0.3
      g.fillStyle = o.npseudo * 2 > o.n ? '#9a9a9a' : o.kind === 'rna' ? (core ? '#6c5ce7' : '#b89be0') : (core ? '#0d7c86' : '#8cc3c8'); const right = o.fwd * 2 >= o.n
      g.beginPath(); if (w >= 8) { if (right) { g.moveTo(pa, ly + 2); g.lineTo(pb - 5, ly + 2); g.lineTo(pb, ly + lh / 2); g.lineTo(pb - 5, ly + lh - 2); g.lineTo(pa, ly + lh - 2) } else { g.moveTo(pb, ly + 2); g.lineTo(pa + 5, ly + 2); g.lineTo(pa, ly + lh / 2); g.lineTo(pa + 5, ly + lh - 2); g.lineTo(pb, ly + lh - 2) } g.closePath(); g.fill() } else g.fillRect(pa, ly + 2, w, lh - 4)
      if (o.name) { g.font = '8px system-ui'; const tw = g.measureText(o.name).width; if (w >= tw + 12) { g.fillStyle = '#fff'; g.fillText(o.name, pa + (right ? 3 : 7), ly + lh - 3) } }
      if (o.para && w >= 4) { g.save(); g.setLineDash([2, 2]); g.strokeStyle = '#111'; g.lineWidth = 1; g.strokeRect(pa + .5, ly + 1.5, w - 1, lh - 3); g.restore() }   // 旁系を含む群＝黒の点線枠
      // 有無・コピー数の印（10-27）: 矢印の下に、欠ける株（赤）・2 コピー以上の株（青）・一部だけの株（橙）の割合を細い帯で。どの株も同じなら印なし
      if (o.pres && o.pres.cover) { const P = o.pres; let xx = pa; const seg = (n: number, col: string) => { if (!n) return; const ww = Math.max(2, w * n / P.cover); g.fillStyle = col; g.fillRect(xx, ly + lh - 2, ww, 3); xx += ww }
        seg(P.n0, '#d62728'); seg(P.n2, '#1f63c6'); seg(P.part, '#f39c12') }
      g.globalAlpha = 1
      ogHits.unshift({ o, pa, pb, ly, lh }) }   // 11-28: 最前面（後に描いた群）を先に当てる
  }
  if (($('showbounds') as HTMLInputElement).checked) for (const b of root.bounds) {
    if (b.x < v0 || b.x > v1) continue
    const px = X(b.x); const h = 6 + 8 * Math.log10(1 + b.persistence / 1000)
    g.strokeStyle = b.support >= root.H * 0.5 ? '#c0392b' : b.support >= 2 ? '#7f8c8d' : '#d0d0d0'; g.lineWidth = 1; g.beginPath(); g.moveTo(px, TOP - CNT - 10); g.lineTo(px, TOP - CNT - 10 + h); g.stroke()
  }
  // 11-25: 両端は参照の位置と合意座標 x（以前は先頭に合意座標の累積 bp「1793.96 Mb」を出していて、参照の位置と紛れた）。間に範囲の参照の幅と合意の幅
  g.fillStyle = '#666'; g.font = '10px system-ui'; const tl = `${refPos(v0)}  x ${fmt(Math.floor(v0))}`, tt = `x ${fmt(Math.ceil(v1))}  ${refPos(v1)}`
  g.fillText(tl, LAB + 2, TOP - CNT - 2); const wt = g.measureText(tt).width; g.fillText(tt, W - wt - 4, TOP - CNT - 2)
  { const mid = viewRangeText().text; const wm = g.measureText(mid).width; const l0 = LAB + 2 + g.measureText(tl).width + 16, r0 = W - wt - 4 - 16
    if (mid && r0 - l0 >= wm) { g.fillStyle = '#333'; g.fillText(mid, Math.max(l0, Math.min(r0 - wm, (LAB + W) / 2 - wm / 2)), TOP - CNT - 2) } }
  if (CNT) paintL2(TOP - CNT + 1, W)   // 12-14: コピー数の集計の帯

  // 行: 通過をブロックごとの片に割る。合意座標モードは片をその座標の位置に、各行の並びモードはコンティグの順に詰める
  const byHap = mergedByHap
  const rawByHap = new Map<number, Trav[]>(); for (const r of rows) { if (!rawByHap.has(r.hid)) rawByHap.set(r.hid, []); rawByHap.get(r.hid)!.push(r) }
  const rawOf = (h: number) => rawByHap.get(h) || []
  const sparseTr = (t: Trav) => (t.members || [t]).every(isSparse)   // まとめた片は全部の通過がまばらなときだけ
  // 転座の前段（11-23）: 通過ごとに、コンティグ上で隣り合う（錨 ≥50 の、位置の定まらない通過を除く）通過のどちらからも x で JFAR 以上離れる通過。
  //   同じ x の組（片の x0・x1 を 1,000 列で丸めたもの）で離れている株が、その範囲を通る株の 8 割以上なら、合意座標の置き違い（全株共通）として転座と呼ばない
  //   （MAPT の窓で 90 株中 89 株が同じ 3.8 kb の片を同じ所に離して持っていた。株のコンティグでは前後と一続き）
  const dispRawAll = new Set<Trav>(), dispCommonRaw = new Set<Trav>(); const dispCommonInfo = new Map<Trav, [number, number]>()
  { const JFAR = 20000
    // 2 回: 1 回目で全株共通の置き違いを見つけ、2 回目はそれを隣に数えずに転座を判定し直す（置き違いの片の隣の片まで「離れている」になっていた。MAPT の 23 kb の片 47 株）
    const pass = (skip: Set<Trav>) => { const byKey = new Map<string, { rows: Trav[]; haps: Set<number>; x0: number; x1: number }>(); const found = new Set<Trav>(); const nbOf = new Map<Trav, Trav[]>()
      for (const [h, rs] of rawByHap) { const byPid = new Map<number, Trav[]>(); for (const r of rs) { if (r.nanch < 50 || isSparse(r) || skip.has(r)) continue; if (!byPid.has(r.pid)) byPid.set(r.pid, []); byPid.get(r.pid)!.push(r) }
        for (const big of byPid.values()) { big.sort((a, b) => a.i0 - b.i0)
          for (let i = 0; i < big.length; i++) { const r = big[i]; const nb = [big[i - 1], big[i + 1]].filter(Boolean) as Trav[]; if (!nb.length) continue
            if (nb.every(q => r.x0 > q.x1 + JFAR || r.x1 < q.x0 - JFAR)) { found.add(r); nbOf.set(r, nb); const k = Math.floor(r.x0 / 1000) + ':' + Math.floor(r.x1 / 1000); const e = byKey.get(k) || { rows: [], haps: new Set<number>(), x0: r.x0, x1: r.x1 }; e.rows.push(r); e.haps.add(h); byKey.set(k, e) } } } }
      return { byKey, found, nbOf } }
    if (summ) {   // 11-25: 要約の窓は細い通過が手元に無いので、backend が全行で同じ規則で出した印（dx・dxi）を使う
      for (const r of rows as (Trav & { dx?: number; dxi?: [number, number] })[]) if (r.dx) { dispRawAll.add(r); if (r.dx === 2) { dispCommonRaw.add(r); dispCommonInfo.set(r, r.dxi ?? [-1, -1]) } }
    } else {
    const p1 = pass(new Set())
    for (const e of p1.byKey.values()) { if (e.haps.size < 3) continue
      const present = new Set<number>(); for (const r of rows) if (r.nanch >= 10 && r.x1 >= e.x0 && r.x0 <= e.x1) present.add(r.hid)
      if (e.haps.size >= 0.8 * present.size) for (const r of e.rows) { dispCommonRaw.add(r); dispCommonInfo.set(r, [e.haps.size, present.size]) } }
    const p2 = dispCommonRaw.size ? pass(dispCommonRaw) : p1
    for (const r of p2.found) dispRawAll.add(r); for (const r of dispCommonRaw) dispRawAll.add(r)
    // 参照では前後と一続きの片（11-23）: 片の端と隣の通過の端を参照の通過で参照の位置に引き、同じ参照のパスで 50 kb 以内なら、横軸の並びだけが離している
    //   （sv-validate で Linear の転座 16 件中 9 件が AMIPA 自身の参照位置でも隣に接していた）。参照の通過は錨 10 以上、x を含むもののうち幅の最も狭いもの
    const refAtX = (x: number): [number, number] | null => { let best: Trav | null = null
      const refHidW = (root as any).refHid as number | undefined; const refRows = refHidW != null && refHidW >= 0 ? [...rawOf(refHidW), ...refTrav] : refTrav
      for (const t of refRows) { if (t.nanch < 10 || t.x0 > x || t.x1 < x || t.bp0 == null) continue; if (!best || t.x1 - t.x0 < best.x1 - best.x0) best = t }
      if (!best) return null; const f = (x - best.x0) / Math.max(1, best.x1 - best.x0); return [best.pid, best.dir >= 0 ? best.bp0! + f * best.bp : best.bp0! + (1 - f) * best.bp] }
    for (const r of p2.found) { if (dispCommonRaw.has(r)) continue; const ends = [refAtX(r.x0), refAtX(r.x1)].filter(Boolean) as [number, number][]; if (!ends.length) continue
      const col = (p2.nbOf.get(r) || []).some(q => [refAtX(q.x0), refAtX(q.x1)].some(e => e && ends.some(f => f[0] === e[0] && Math.abs(f[1] - e[1]) <= 50_000)))
      if (col) { dispCommonRaw.add(r); dispCommonInfo.set(r, [-1, -1]) } } } }
  mrowsByHap = byHap
  const cpByHap = new Map<number, Copy[]>(); for (const c of copies) { if (!cpByHap.has(c.hid)) cpByHap.set(c.hid, []); cpByHap.get(c.hid)!.push(c) }
  const dpByHap = new Map<number, Dup[]>(); for (const c of dups) { if (!dpByHap.has(c.hid)) dpByHap.set(c.hid, []); dpByHap.get(c.hid)!.push(c) }
  const rpByHap = new Map<number, Rep[]>(); for (const c of reps) { if (!rpByHap.has(c.hid)) rpByHap.set(c.hid, []); rpByHap.get(c.hid)!.push(c) }
  const piecesOf = new Map<number, Piece[]>(); const fullView = v0 <= 0 && v1 >= root.R - 2
  type Deferred = { hid: number; raw: { blk: number; tr: Trav; c0: number; c1: number; key: number; wbp: number; fwd: boolean; cum?: Float64Array; k0?: number; ca?: number; cb?: number }[]; gapBp: number; pcs: Piece[]; inv: Set<Trav>; disp: Set<Trav>; common: Set<Trav>; span: number }; const deferred: Deferred[] = []
  for (const hid of hapOrder) {
    const ts = byHap.get(hid) || []
    // コンティグごとの主な向き（錨数で重み）と、コンティグ内の順が合意と合わない通過（転座: 最長単調部分列から外れるもの）
    const pids = [...new Set(ts.map(r => r.pid))]; const inv = new Set<Trav>(), disp = new Set<Trav>(), common = new Set<Trav>(); const domOf = new Map<number, number>(); const firstX = new Map<number, number>()
    for (const pid of pids) {
      const trs = ts.filter(r => r.pid === pid).sort((a, b) => a.i0 - b.i0); const dom = cdirOf(pid) ?? (trs.reduce((t, r) => t + r.dir * r.nanch, 0) >= 0 ? 1 : -1); domOf.set(pid, dom)   // 主な向きはコンティグ全体（断片を合わせる）で（11-05）
      const main = trs.reduce((m, r) => r.nanch > m.nanch ? r : m, trs[0]); firstX.set(pid, main.x0)   // コンティグの順は最大の通過の座標で決める（小さな転座片を基準にすると行が乱れる）
      for (const r of trs) if (r.dir !== dom && !sparseTr(r)) inv.add(r)   // 11-23: 位置の定まらない片は向きも合意と比べられないので逆位にしない
      // 転座: コンティグ上で隣り合う（錨 ≥50 の）通過のどちらからも座標が JFAR 以上離れている通過（局所の重なりや小片は数えない）
      // 11-23: 転座の判定はまとめる前の通過ごと（dispRawAll、下の前段）。全株共通の置き違いは転座でなく弱い印（common）
      for (const m of trs) { const mem = m.members || [m]; if (mem.length === 1 && dispRawAll.has(mem[0])) (dispCommonRaw.has(mem[0]) ? common : disp).add(m) }
    }
    // 片（ブロック × 通過）。各行の並び用に、コンティグ上の bp 位置（読む向きに揃えた鍵）と幅を付ける
    type Raw = { blk: number; tr: Trav; c0: number; c1: number; key: number; wbp: number; fwd: boolean; cum?: Float64Array; k0?: number; ca?: number; cb?: number }
    const raw: Raw[] = []
    for (const r of ts) for (let bi = blockAt(r.x0); bi < blocks.length && blocks[bi].x0 <= r.x1; bi++) {
      const b = blocks[bi]; if (b.x1 < r.x0) continue
      const c0 = Math.max(b.x0, r.x0), c1 = Math.min(b.x1, r.x1); const Lx = Math.max(1, r.x1 - r.x0 + 1); const f0 = (c0 - r.x0) / Lx, f1 = (c1 + 1 - r.x0) / Lx
      const [q0, q1] = r.dir >= 0 ? [f0, f1] : [1 - f1, 1 - f0]; const bpA = (r.bp0 ?? 0) + q0 * r.bp, bpB = (r.bp0 ?? 0) + q1 * r.bp   // コンティグ上の bp 区間（格納向き）
      const mir = domOf.get(r.pid)! < 0; const key = mir ? -bpB : bpA   // 読む向き（主な向き）に並ぶ鍵
      const pc = mode === 'rows' ? pieceCum(r, c0, c1) : null
      const cbase = (r.cs ?? 0) - (r.bp0 ?? 0)   // コンティグ上の位置（断片の開始を含む）＝ cs − bp0 ＋ 断片の中の位置
      raw.push({ blk: bi, tr: r, c0, c1, key, wbp: pc ? pc.wbp : (pieceBp(r, c0, c1) ?? Math.max(1, bpB - bpA)), fwd: (r.dir >= 0) !== mir, cum: pc?.cum, k0: pc?.k0, ca: cbase + bpA, cb: cbase + bpB })
    }
    const pcs: Piece[] = []
    if (mode === 'coord') { for (const q of raw) pcs.push({ blk: q.blk, px0: X(q.c0), px1: X(q.c1 + 1), tr: q.tr, inv: inv.has(q.tr), disp: disp.has(q.tr), sparse: sparseTr(q.tr), common: common.has(q.tr) ? dispCommonInfo.get((q.tr.members || [q.tr])[0]) ?? null : null, fwd: !inv.has(q.tr), c0: q.c0, c1: q.c1 }) }   // 向きはコンティグの主な向きに対する相対
    else {
      const order = pids.slice().sort((a, b) => firstX.get(a)! - firstX.get(b)!); const crank = new Map(order.map((p, i) => [p, i]))
      raw.sort((a, b) => crank.get(a.tr.pid)! - crank.get(b.tr.pid)! || a.key - b.key)
      if (pids.length === 1 && fullView && raw.length) {   // 環状: 錨 1,000 個以上の通過のうち座標最小のものを左端に回す
        const big = raw.filter(q => q.tr.nanch >= 1000); const start = (big.length ? big : raw).reduce((m, q) => q.c0 < m.c0 ? q : m, (big.length ? big : raw)[0]); const k = raw.indexOf(start)
        raw.push(...raw.splice(0, k))
      }
      // 横の尺度は全行で共通（最長の行が幅いっぱい）。行ごとに幅いっぱいへ引き伸ばすと、欠失で短い行だけ尺度が変わり連結線が全部斜めになる（2026-10-26）
      const total = raw.reduce((t, q) => t + q.wbp, 0) + 1; const gapBp = total * 0.004
      deferred.push({ hid, raw, gapBp, pcs, inv, disp, common, span: total + gapBp * Math.max(0, pids.length - 1) })
    }
    piecesOf.set(hid, pcs)
  }
  if (deferred.length) {
    // ブロックの列に揃える（10-27 改）: 並びは各株のコンティグ上の順のまま。空ける場所は欠失だけにする:
    //  ・合意の順に進む片（直前に進んだブロックより後ろ）＝その間の「この株がどこにも持たないブロック」の列幅だけ空けてから置き、片が占める幅は
    //    max(実 bp, 列幅 × 片が覆う座標の割合)（ブロックの一部が欠けた片も列の幅を保つ＝後ろがずれない）
    //  ・順が戻る片（逆位・転座・重複）＝直前の片のすぐ右に詰める（空きを作らない。そのぶん後ろは右へずれるが、全長は欠失の無い株と同程度）
    // 列の幅＝そのブロックの片の bp の中央値（10-27: 最大だと、一部の株だけが長い挿入を持つブロックで他の全株に大きな空白ができた。長い片は列からはみ出し、後ろが右へずれる）
    // 列の幅は「株ごとにそのブロックに持つ bp の合計」の中央値（10-27: 片ごとの中央値だと、1 ブロックを複数の通過で持つ株の片が小さく数えられ、列が狭すぎて行が上段の 1.5 倍に伸びた）
    const colW = new Float64Array(blocks.length); { const per: number[][] = blocks.map(() => []); for (const d of deferred) { const sum = new Map<number, number>(); for (const q of d.raw) sum.set(q.blk, (sum.get(q.blk) || 0) + q.wbp); for (const [k, v] of sum) per[k].push(v) }
      per.forEach((a, i) => { if (!a.length) return; a.sort((u, v) => u - v); colW[i] = a[a.length >> 1] }) }
    // 合意の順に進む片＝その株の片の並びの中で、ブロック番号の最長非減少部分列（LIS）に入る片（10-27: 以前は「直前までの最大より後ろ」で、
    // 先頭近くに右端のブロックの片が 1 つあるだけで以降の全部が「戻る片」扱いになり、列に揃わず左に詰まった）
    const lisOf = (bs: number[]): Set<number> => { const tails: number[] = [], tailIdx: number[] = [], prev = new Int32Array(bs.length).fill(-1)
      for (let i = 0; i < bs.length; i++) { let lo = 0, hi = tails.length; while (lo < hi) { const m = (lo + hi) >> 1; if (tails[m] <= bs[i]) lo = m + 1; else hi = m }
        if (lo > 0) prev[i] = tailIdx[lo - 1]; tails[lo] = bs[i]; tailIdx[lo] = i }
      const out = new Set<number>(); let k = tails.length ? tailIdx[tails.length - 1] : -1; while (k >= 0) { out.add(k); k = prev[k] } return out }
    const placed = deferred.map(d => { let cur = 0, lastPid = -1, lastCol = -1, blkStart = 0; const xs: number[] = []; const have = new Set(d.raw.map(q => q.blk)); const inLis = lisOf(d.raw.map(q => q.blk)); let qi = -1
      // 局所的な並べ替え（10-27）: 片の並びを「ここより前のブロック番号の最大 < ここから後の最小」の所で区切り（区間に分けると整列できる最小単位）、
      // 区間の中が入れ替わっていて、その範囲が 8 ブロック以下なら、空きを作らずその場で並びだけ変える（区間の列幅の合計の中に、株の順で詰める）
      const bl = d.raw.map(q => q.blk); try { const w = window as any; w.__travSeq = w.__travSeq || {}; w.__travSeq[root!.haps[d.hid].hap] = d.raw.map(q => [q.blk, q.tr.pid, Math.round(q.wbp)]); w.__travColW = Array.from(colW) } catch { /* 試験用 */ }
      // 遠い外れ片（LIS に入らず、直前の LIS の片のブロックから 8 ブロック超離れた片＝転座・環状の起点など）は区切りの計算から除く（入れると全体が 1 区間になり局所の入れ替えが見つからない）
      const far = new Uint8Array(bl.length); { let prevL = -1; for (let k = 0; k < bl.length; k++) { if (inLis.has(k)) { prevL = bl[k]; continue } if (prevL < 0 || Math.abs(bl[k] - prevL) > 8) far[k] = 1 } }
      const idx = bl.map((_, k) => k).filter(k => !far[k]); const sufMin = new Array<number>(idx.length + 1).fill(Infinity); for (let k = idx.length - 1; k >= 0; k--) sufMin[k] = Math.min(sufMin[k + 1], bl[idx[k]])
      const localEnd = new Int32Array(bl.length).fill(-1); { let st = 0, mx = -1; for (let k = 0; k < idx.length; k++) { mx = Math.max(mx, bl[idx[k]]); if (mx < sufMin[k + 1] || k === idx.length - 1) {
        let lo = Infinity; let sorted = true; for (let j = st; j <= k; j++) { lo = Math.min(lo, bl[idx[j]]); if (j > st && bl[idx[j]] < bl[idx[j - 1]]) sorted = false }
        const contiguous = idx[k] - idx[st] === k - st   // 区間の中に遠い外れ片が挟まっていない
        if (!sorted && k > st && mx - lo <= 8 && contiguous) localEnd[idx[st]] = idx[k]; st = k + 1; mx = -1 } } }
      // ブロックの中の始まりの位置: ブロックの先頭から片の始まりまでのうち、この株のどの片にも覆われない長さ（＝欠失）だけ。別のコンティグの片が覆う部分は空けない
      // （10-27: コンティグの順でブロックの後半が先に来た株で、ブロックの前半の分の空白ができた。HG03492#1 のブロック 9）
      const ivByBlk = new Map<number, [number, number][]>(); for (const q of d.raw) { if (!ivByBlk.has(q.blk)) ivByBlk.set(q.blk, []); ivByBlk.get(q.blk)!.push([q.c0, q.c1 + 1]) }
      const uncoveredBefore = (k: number): number => { const q = d.raw[k]; const b = blocks[q.blk]; const a0 = b.x0, a1 = q.c0; if (a1 <= a0) return 0
        const iv = (ivByBlk.get(q.blk) || []).map(([u, v]) => [Math.max(u, a0), Math.min(v, a1)] as [number, number]).filter(([u, v]) => v > u).sort((x, y) => x[0] - y[0]); let cov = 0, e = a0
        for (const [u, v] of iv) { if (v <= e) continue; cov += v - Math.max(u, e); e = v } return (a1 - a0) - cov }
      let skipTo = -1
      for (const q of d.raw) { qi++
        if (qi <= skipTo) continue
        if (localEnd[qi] >= 0) { const e = localEnd[qi]; let lo = Infinity, hi = -1; for (let j = qi; j <= e; j++) { lo = Math.min(lo, bl[j]); hi = Math.max(hi, bl[j]) }
          for (let k = lastCol + 1; k < lo; k++) if (!have.has(k)) cur += colW[k]
          let span = 0; for (let k = Math.max(lo, lastCol + 1); k <= hi; k++) if (have.has(k)) span += colW[k];   // 直前までに置いた列（lastCol 以下）は数えない（二重に空いた）
           let sum = 0; const x0 = cur
          for (let j = qi; j <= e; j++) { xs.push(x0 + sum); sum += d.raw[j].wbp }
          cur = x0 + Math.max(sum, span); lastCol = hi; blkStart = cur; lastPid = d.raw[e].tr.pid; skipTo = e; continue }
        // コンティグの変わり目に隙間は足さない（10-27: 0.4% の隙間で後ろのブロックが右に少しずれた。変わり目は片の端の三角で分かる）
        lastPid = q.tr.pid; const b = blocks[q.blk]
        if (inLis.has(qi) && q.blk >= lastCol) {
          if (q.blk > lastCol) { for (let k = lastCol + 1; k < q.blk; k++) if (!have.has(k)) cur += colW[k]; blkStart = cur }
          // ブロックの途中から始まる片（欠失がブロックの途中まで掛かる、1 つのブロックを複数の通過が分けて持つ）は、列の中の位置（始まりの割合 × 列幅）から置き、
          // 占める幅も覆う割合だけにする（10-27: 同じブロックの 2 本目以降を詰めて足していたので、全ゲノムで行が列の合計の 1.6 倍に伸びた）
          const Lb = Math.max(1, b.x1 + 1 - b.x0); const fr = Math.max(0, Math.min(1, uncoveredBefore(qi) / Lb)); const cov = Math.max(0, Math.min(1 - fr, (q.c1 + 1 - q.c0) / Lb))
          const x = Math.max(cur, blkStart + fr * colW[q.blk]); xs.push(x); cur = x + Math.max(q.wbp, colW[q.blk] * cov); lastCol = q.blk }
        else { xs.push(cur); cur += q.wbp } }
      try { const w = window as any; w.__travXs = w.__travXs || {}; w.__travXs[root!.haps[d.hid].hap] = xs.map(Math.round) } catch { /* 試験用 */ }
      return { d, xs, end: cur } })
    const scale = (W - LAB) / Math.max(1, ...placed.map(p => p.end))
    { const cp = new Float64Array(blocks.length + 1); let acc = 0; for (let i = 0; i < blocks.length; i++) { cp[i] = LAB + acc * scale; acc += colW[i] } cp[blocks.length] = LAB + acc * scale
      const changed = !rowColPx || rowColPx.length !== cp.length || cp.some((v, i) => Math.abs(v - rowColPx![i]) > 0.5); rowColPx = cp; if (changed) requestAnimationFrame(() => draw()) }
    for (const { d, xs } of placed) d.raw.forEach((q, i) => { const px0 = LAB + xs[i] * scale, px1 = LAB + (xs[i] + q.wbp) * scale
      d.pcs.push({ blk: q.blk, px0, px1, tr: q.tr, inv: d.inv.has(q.tr), disp: d.disp.has(q.tr), sparse: sparseTr(q.tr), common: d.common.has(q.tr) ? dispCommonInfo.get((q.tr.members || [q.tr])[0]) ?? null : null, ca: q.ca, cb: q.cb, fwd: q.fwd, c0: q.c0, c1: q.c1, cum: q.cum, k0: q.k0 }) })
  }
  lastPieces = piecesOf
  // 11-23: 各行の並びで、同じコンティグの続く片の間でコンティグ上の位置が大きく跳ぶ所（窓の bp の 2 倍か 2 Mb の大きい方を超える）。
  //   合意座標が離れた区間を隣に置いた所（chr8 で 8p23 の塊が q 端の後ろ）。転座の印とは別に、二重線と札で示す
  rowBreaks = new Map()
  if (mode === 'rows') { const TH = Math.max(2e6, 2 * (bpOfX(v1 + 1) - bpOfX(v0)))
    for (const [hid, pcs] of piecesOf) { const ps = pcs.filter(p => p.ca != null && p.cb != null).slice().sort((a, b) => Math.min(a.px0, a.px1) - Math.min(b.px0, b.px1)); const out: { px: number; text: string }[] = []
      for (let i = 1; i < ps.length; i++) { const a = ps[i - 1], b = ps[i]; if (!a.tr.pn || a.tr.pn !== b.tr.pn) continue
        const alo = Math.min(a.ca!, a.cb!), ahi = Math.max(a.ca!, a.cb!), blo = Math.min(b.ca!, b.cb!), bhi = Math.max(b.ca!, b.cb!)
        const gap = Math.max(blo - ahi, alo - bhi); if (gap <= TH) continue
        const ea = blo > ahi ? ahi : alo, sb = blo > ahi ? blo : bhi; const nm = contigOf(a.tr.pn) || a.tr.pn
        out.push({ px: Math.min(b.px0, b.px1), text: `${nm} ${(ea / 1e6).toFixed(2)} → ${(sb / 1e6).toFixed(2)} Mb（横軸で隣に置かれた別の区間。転座ではない）` }) }
      if (out.length) rowBreaks.set(hid, out) } }
  { // 撮影・検証用（11-23）: 見えている片の印の数（通過単位）。window.__amipaPieceStats
    const dsp = new Set<Trav>(), mrg = new Set<Trav>(), spr = new Set<Trav>(), cmn = new Set<Trav>(); const ex: string[] = []
    for (const [hid, pcs] of piecesOf) for (const p of pcs) { if (p.disp && !dsp.has(p.tr)) { dsp.add(p.tr); if (ex.length < 12) ex.push(`${root.haps[hid].hap} ${p.tr.pn ?? ''} ${p.tr.cs ?? ''}-${p.tr.ce ?? ''} x${p.tr.x0}-${p.tr.x1} k${p.tr.k ?? 1}`) } if ((p.tr.k || 1) >= 2) mrg.add(p.tr); if ((p as any).sparse) spr.add(p.tr); if (p.common) cmn.add(p.tr) }
    ;(window as any).__amipaPieces = (hap: string) => { const h = root!.haps.findIndex(x => x.hap === hap); return (piecesOf.get(h) || []).map(p => ({ px0: Math.round(p.px0), px1: Math.round(p.px1), blk: p.blk, pn: p.tr.pn, cs: p.tr.cs, ce: p.tr.ce, x0: p.c0, x1: p.c1, dir: p.tr.dir, inv: p.inv, disp: p.disp, sparse: !!p.sparse })).sort((a, b) => Math.min(a.px0, a.px1) - Math.min(b.px0, b.px1)) }   // 検証用
    ;(window as any).__amipaPieceStats = { disp: dsp.size, merged: mrg.size, sparse: spr.size, common: cmn.size, breaks: [...rowBreaks.values()].reduce((a, b) => a + b.length, 0), breakEx: [...rowBreaks.values()].flat().slice(0, 6).map(b => b.text), dispEx: ex, sparseEx: [...spr].slice(0, 8).map(t => `${root!.haps[t.hid].hap} ${t.pn ?? ''} ${t.cs ?? ''}-${t.ce ?? ''} nanch ${t.nanch} x${t.x0}-${t.x1}`) } }
  const summOn = !!summ && mode === 'coord' && !(useCols && cols)
  let colBlk: Int32Array | null = null
  if (summOn && blocks.length) { const sx = wPx() / summ!.pxw; colBlk = new Int32Array(summ!.N); for (let c = 0; c < summ!.N; c++) colBlk[c] = blocks[blockAt(xOfPx(LAB + (c + .5) * sx))].id }
  ctgOfHid = new Map(); for (const hid of rowHids) ctgOfHid.set(hid, rowContigs(byHap.get(hid) || []))
  const genesByTr = new Map<number, Gene[]>(); if (genes.length && showGenes()) for (const gn of genes) { if (!genesByTr.has(gn.tr)) genesByTr.set(gn.tr, []); genesByTr.get(gn.tr)!.push(gn) }
  redMarks = []; rowBtns = []
  rowHids.forEach((hid, k) => {
    if (rowTop[k] + rowHgt[k] < curOff - 40 || rowTop[k] > curY1 + 40) return   // 窓の外の行は描かない（11-16）
    const y = rowTop[k]; const hap = root!.haps[hid]
    g.fillStyle = k % 2 ? '#f2f2f2' : '#fafafa'; g.fillRect(0, y, W, rowHgt[k])
    const n = perHap[hid] || 0; const oneBlk = blocks.length === 1
    const grp = groupOf.get(hid); const mk = markOf(hap.hap); if (mk) { g.fillStyle = mk; g.beginPath(); g.arc(TREEW + 7, y + 7, 3.5, 0, Math.PI * 2); g.fill() }   // 主画面で選択中のパス群の丸
    g.fillStyle = oneBlk && n >= 2 ? '#b03a2e' : '#333'; g.font = '11px system-ui'
    { const lab = `${hap.hap}${grp && grp.length > 1 ? ` +${grp.length - 1}` : ''}${oneBlk && n >= 2 ? ` ×${n}` : ''}`; const lx = TREEW + (mk ? 13 : 4); g.fillText(lab, lx, y + 10); let lr = lx + g.measureText(lab).width + (redund.has(hid) ? 16 : 0)
      { const w0 = g.measureText(hap.hap + ' ').width, pn = grp && grp.length > 1 ? `+${grp.length - 1}` : ''; const wn = pn ? g.measureText(pn).width : 0; if (pn) { g.fillStyle = k % 2 ? '#f2f2f2' : '#fafafa'; g.fillRect(lx + w0, y, wn, 13); g.fillStyle = '#c0392b'; g.fillText(pn, lx + w0, y + 10) } lr = foldMarks(hid, lx + w0, wn, lr, y + 10) }
      { const nc = ctgOfHid.get(hid)?.length ?? 0; if (nc >= 2 && !summ) { const t = `${nc} contigs`; g.font = '9px system-ui'; g.fillStyle = '#d9480f'; g.fillText(t, lr + 4, y + 10); lr += 4 + g.measureText(t).width; g.font = '11px system-ui' } }   // 12-17
      if (cnvOn()) { const lb = lenBadge(hid); if (lb) { g.font = 'bold 9px system-ui'; g.fillStyle = lb.c; g.fillText(lb.t, lr + 4, y + 10); lr += 4 + g.measureText(lb.t).width; g.font = '11px system-ui' } }   // 12-21: 座位の長さの差・N のギャップ・⇄
      lr = drawFocusCounts(hid, lr, y); labMaxR = Math.max(labMaxR, lr)
      // 11-27: 冗長として行にしていないコンティグがこの範囲に掛かる株だけ、ラベルの後ろに小さな紫の印（中身はホバーで。Hidden copies の紫の破線と同じ色・線）。
      //   以前はゲノム全体の本数「+n冗長」を範囲に関係なく全行に出していた
      if (redund.has(hid)) { const mx = Math.min(LAB - 15, lx + g.measureText(lab).width + 4), my = y + 2
        g.fillStyle = '#f3efff'; g.fillRect(mx, my, 12, 9); g.strokeStyle = '#7c3aed'; g.lineWidth = 1; g.strokeRect(mx + .5, my + .5, 11, 8)
        g.lineWidth = 1.5; g.setLineDash([2, 1.5]); g.beginPath(); g.moveTo(mx + 2, my + 5); g.lineTo(mx + 10.5, my + 5); g.stroke(); g.setLineDash([])
        redMarks.push({ hid, x0: mx - 2, y0: my - 2, x1: mx + 14, y1: my + 11 }) } }
    { const nL = LN ? (passK.get(hid) || 1) : 1; if (nL > 1) { g.font = '9px system-ui'; g.fillStyle = '#5b3c99'   // 12-14: 展開した段の名前「株 copy j/n」（段は横軸の始まりの順）
      for (let j = 1; j < nL; j++) { let t = `${hap.hap} copy ${j + 1}/${nL}`; const room = LAB - TREEW - 10; while (t.length > 6 && g.measureText(t).width > room) t = '…' + t.slice(2); g.fillText(t, TREEW + 8, y + 2 + j * (BLK + 1) + 8) } } }
    const pcs = piecesOf.get(hid) || []
    if (summOn) paintSumm(hid, y, 'under', colBlk)
    // 12-18: 同じ株の片が横軸で重なるとき（置き違いの錨で通過が 2 本に割れた所など）、片ごとに白で塗ると後の片が先の片の中身を隠し、偽の欠失に見えた（CTRB1/2 で多数派 436 株に 16 kb）。
    //   錨の列の段は白地を先に全部の片に敷いてから列を塗る。ブロックの段の欠失の白は、同じ段の他の片がその列に錨を持てば描かない
    const ovl = new Map<Piece, ColRow[]>(); if (cols) { for (const p of pcs) { const o: ColRow[] = []; for (const q of pcs) { if (q === p || laneY(q.tr) !== laneY(p.tr) || q.c1 < p.c0 || q.c0 > p.c1) continue; const cr = cols.byId.get(q.tr.id); if (cr) o.push(cr) } if (o.length) ovl.set(p, o) } }
    if (useCols && cols) for (const p of pcs) { const px0 = Math.max(LAB, Math.min(p.px0, p.px1)), px1 = Math.min(W, Math.max(p.px0, p.px1)); const w = Math.max(1, px1 - px0); const yy = y + 2 + laneY(p.tr), hh = BLK; const kAll = LN ? 1 : (passK.get(hid) || 1)
      g.fillStyle = '#fff'; g.fillRect(px0, yy, w, hh + (kAll - 1) * (BLK + 1) - 2); g.fillStyle = `hsla(${hue(p.blk)}, 70%, 46%, 1)`; g.fillRect(px0, yy + hh + (kAll - 1) * (BLK + 1) - 3, w, 3) }
    for (const p of pcs) {
      const px0 = Math.max(LAB, Math.min(p.px0, p.px1)), px1 = Math.min(W, Math.max(p.px0, p.px1)); const w = Math.max(1, px1 - px0); const yy = y + 2 + laneY(p.tr), hh = BLK
      // 片の中は合意の向きに明→暗。画面上で左が合意の先頭なら明→暗、逆（逆位・逆鎖）なら暗→明
      if (useCols && cols) {   // 錨の列の段: 片の中を列のセルで塗り、ブロックの色は下辺 2 px に残す。同じ場所を k 回通る片は各回を小行に（コンティグ上の順）
        const mem = (p.tr.members && p.tr.members.length > 1) ? p.tr.members.slice().sort((a, b) => a.i0 - b.i0) : [p.tr]; const kAll = LN ? 1 : (passK.get(hid) || 1)
        const C2 = cols; mem.forEach((mtr, j) => { const cr = C2.byId.get(mtr.id); const y2 = yy + j * (BLK + 1); if (cr) drawCells(cr, p, px0, px1, y2, hh - 2, mode); if (mem.length > 1 && w > 14) { g.fillStyle = 'rgba(0,0,0,.55)'; g.font = 'bold 8px system-ui'; g.fillText('·' + (j + 1), px0 + 2, y2 + 7) } })
      } else { g.fillStyle = `hsla(${hue(p.blk)}, 70%, 46%, 1)`; g.fillRect(px0, yy, w, hh)   // コピーの薄塗りはやめた（10-27: 小さな断片が重なるだけで通過全体が薄くなり意味が無かった）
        if (cols) { const cr = cols.byId.get(p.tr.id); if (cr) drawGaps(cr, p, px0, px1, yy, hh, mode, ovl.get(p)) } }   // 欠失（錨の無い連なり）を白い切れ目で
      if (w >= 3) { g.strokeStyle = 'rgba(0,0,0,.45)'; g.lineWidth = 1; g.strokeRect(px0 + .5, yy + .5, w - 1, hh - 1) }   // ブロック境界の枠
      if (mode === 'rows' && !p.fwd) { g.fillStyle = 'rgba(0,0,0,.25)'; g.fillRect(px0, yy + hh - 2, w, 2) }   // 各行の並びで読む向きと逆（逆位）は下辺を暗く
      if ((p.tr.k || 1) >= 2 && w >= 4) { g.save(); g.beginPath(); g.rect(px0, yy, w, hh); g.clip(); g.strokeStyle = 'rgba(255,255,255,.55)'; g.lineWidth = 1; for (let xx = px0 - hh; xx < px1; xx += 5) { g.beginPath(); g.moveTo(xx, yy + hh); g.lineTo(xx + hh, yy); g.stroke() } g.restore() }   // 繰り返し通過＝斜線
      if (p.sparse) { g.fillStyle = 'rgba(255,255,255,.6)'; g.fillRect(px0, yy, w, hh); g.fillStyle = '#e67e22'; g.fillRect(px0, yy, w, 2) }   // 11-23: 位置の定まらない片＝白く薄め、上辺に橙の線
      if (p.inv) { g.strokeStyle = '#8e44ad'; g.lineWidth = 2; g.strokeRect(px0 + 1, yy + 1, Math.max(1, w - 2), hh - 2);   /* 11-05: 1 px だとブロックの色の上で見えなかった */ if (w >= 8) invArrow(px0 + 1, yy, hh) }   // 逆位: 細い紫の枠（ブロックの色は残す）と左向きの矢印
      else if (p.common) { g.strokeStyle = '#9aa0a6'; g.lineWidth = 1; g.setLineDash([1, 2]); g.strokeRect(px0 + .5, yy + .5, w - 1, hh - 1); g.setLineDash([]) }   // 11-23: 合意座標の置き違い（全株共通）＝薄い灰の点線
      else if (p.disp) { g.strokeStyle = '#333'; g.lineWidth = 1; g.setLineDash([3, 2]); g.strokeRect(px0 + .5, yy + .5, w - 1, hh - 1); g.setLineDash([]) }   // 転座（多数派の位置と違う所にある片）は各行の並びでも破線で
      { const mc = ctgMarkOf(p.tr.pn ?? p.tr.members?.find(m => m.pn)?.pn); if (mc) { g.fillStyle = mc; g.fillRect(px0, yy - 2, w, 2); g.fillRect(px0, yy + hh, w, 2) } }   // グラフに出しているコンティグ＝その色の上下の線（11-22）
      if ((p.tr as any).xp) { g.strokeStyle = '#7c3aed'; g.lineWidth = 1.5; g.setLineDash([3, 2]); g.strokeRect(px0 + .75, yy + .75, Math.max(1, w - 1.5), hh - 1.5); g.setLineDash([]) }   // 12-14: 除外コンティグ（冗長として行に出さないもの）の通過＝紫の破線の枠
    }
    if (summOn) paintSumm(hid, y, 'fill', colBlk)
    for (const r of byHap.get(hid) || []) {   // 通過ごとの繰り返しの回数
      const ps = pcs.filter(p => p.tr === r); if (!ps.length) continue
      const lo = Math.max(LAB, Math.min(...ps.map(p => Math.min(p.px0, p.px1)))), hi = Math.min(W, Math.max(...ps.map(p => Math.max(p.px0, p.px1)))); if (hi - lo < 24) continue
      // 11-22: 順向きの通過の右端に付けていた白い三角はやめた（通過の端＝コンティグの端・跳び・画面の右端にだけ出るので、一部のブロックにだけ矢印がある
      //   ように見えた）。向きの矢印は逆向きの片（p.inv）にだけ、片ごとに付ける
      if ((r.k || 1) >= 2 && hi - lo > 18 && !(useCols && cols)) { g.fillStyle = '#fff'; g.font = 'bold 9px system-ui'; const t = '×' + r.k; const tw = g.measureText(t).width; g.fillStyle = 'rgba(0,0,0,.55)'; g.fillRect(lo + (hi - lo) / 2 - tw / 2 - 2, y + 1, tw + 4, 9); g.fillStyle = '#fff'; g.fillText(t, lo + (hi - lo) / 2 - tw / 2, y + 9) }   // 繰り返し通過の回数
      // コピー番号（·n）の表示はやめた（10-27: 判定がゆるく、小さな断片が重なるだけで付いた。薄塗りと同じ理由）
    }
    for (const bk of rowBreaks.get(hid) || []) { const xx = Math.round(bk.px); g.fillStyle = '#fff'; g.fillRect(xx - 2, y, 5, BLK + 4); g.fillStyle = '#b45309'; g.fillRect(xx - 2, y, 1.5, BLK + 4); g.fillRect(xx + 1.5, y, 1.5, BLK + 4) }   // 11-23: 同じコンティグの跳び＝茶の二重線
    if (cnH) paintCnStrip(hid, y + 2 + BLK + ((passK.get(hid) || 1) - 1) * (BLK + 1) + 1)   // 12-14: コピー数の帯（段の下）
    if (ctH) drawContigStrip(hid, pcs, y + 2 + BLK + ((passK.get(hid) || 1) - 1) * (BLK + 1) + cnH + 1, W)   // 12-18
    if (($('showctg') as HTMLInputElement).checked || ($('showclip') as HTMLInputElement).checked) { if (LN && (passK.get(hid) || 1) > 1) { const byL = new Map<number, typeof pcs>(); for (const p of pcs) { const l = LN.laneOf.get(p.tr) || 0; if (!byL.has(l)) byL.set(l, []); byL.get(l)!.push(p) } for (const [l, ps] of byL) drawContigMarks(g, hid, ps, y + l * (BLK + 1), W, mode, !!(useCols && cols)) } else drawContigMarks(g, hid, pcs, y, W, mode, !!(useCols && cols)) }
    if (gfMiss.has(hid)) drawFocusLane(hid, pcs, y + 2 + BLK + 1 + ((passK.get(hid) || 1) - 1) * (BLK + 1) + cnH + ctH, W, mode)
    if (genesByTr.size) {   // 遺伝子レーン: 片の下。種類の色、重なりは段に分ける、山形と矢じり＝向き、幅があれば名前
      const mine: Gene[] = []; for (const p of pcs) for (const gn of (genesByTr.get(p.tr.id) || [])) if (gn.x1 >= p.c0 && gn.x0 <= p.c1) mine.push(gn)
      const lanes = geneLanesByHid.get(hid) || geneLanes(mine); const drawn = new Set<number>()
      // 12-18: 名前は最後にまとめて描く（赤枠や事象の印に隠れないように）。エキソンの無い所に濃い字で、入らなければ遺伝子の横に
      type GLab = { nm: string; x: number; y: number; tw: number; dim: boolean; fo?: GFocus | null; out?: { a: number; b: number; L: number } ; white?: boolean }
      const labs: GLab[] = []; const occ = new Map<number, [number, number][]>()
      for (const p of pcs) for (const gn of (genesByTr.get(p.tr.id) || [])) {
        if (gn.x1 < p.c0 || gn.x0 > p.c1) continue
        const [pa, pb] = pxInPiece(p, Math.max(p.c0, gn.x0), Math.min(p.c1 + 1, gn.x1 + 1), mode); const a = Math.max(LAB, pa), b = Math.min(W, pb); if (b < a) continue
        const L = lanes.get(gn.gid) || 0; const yy0 = y + 2 + BLK + 1 + ((passK.get(hid) || 1) - 1) * (BLK + 1) + cnH + ctH + focusH(hid) + L * GLH; const fo = focusOf(gn); const w = Math.max(fo ? 3 : 1, b - a); const col = geneColor(gn); { const o = occ.get(L); if (o) o.push([a, a + w]); else occ.set(L, [[a, a + w]]) } if (fo) gfHalo(fo, a, a + w, yy0 - 1, GLH + 1); if (gfoc.length && !fo) g.globalAlpha = 0.35
        const hasEx = gn.ch && gn.ch.some(c => c[0] === 'exon' || c[0] === 'utr'); let solid = false
        if (projLane(gn)) { g.fillStyle = '#9aa0a6'; g.fillRect(LAB - 3, yy0, 2, GLH - 1) }   // 11-20: Both の写しの段の印（行の左端の灰の短い棒）
        const right = mode === 'coord' || p.fwd ? gn.fwd : !gn.fwd   // 画面上の向き。gn.fwd は横軸に対する向きなので、裏返すのは片を鏡に描く Per row のときだけ（12-17: Consensus でも逆位の片で裏返していて、矢印が逆だった）
        const xEnd = gn.fwd ? gn.x1 : gn.x0, tip = xEnd >= p.c0 && xEnd <= p.c1 && (right ? pb <= W : pa >= LAB)   // 遺伝子の終わりがこの片の中で画面に入っているときだけ矢じりを付ける
        const busy: [number, number][] = []
        if (w >= 6 && w < 14) { g.fillStyle = col; if (tip) arrowBox(a, a + w, yy0, GLH - 1, right); else g.fillRect(a, yy0, w, GLH - 1) }   // 狭い遺伝子: エキソンは読めないので箱 1 つにして向きを見せる
        else if (hasEx) {   // 子がある: イントロン＝細い線、エキソン＝低い箱、UTR＝さらに低く、CDS＝全高
          g.fillStyle = col; g.fillRect(a, yy0 + Math.floor((GLH - 1) / 2) - 1, w, 2)
          for (const [kind, cx0, cx1] of gn.ch!) { if (cx1 < p.c0 || cx0 > p.c1) continue; const [qa, qb] = pxInPiece(p, Math.max(p.c0, cx0), Math.min(p.c1 + 1, cx1 + 1), mode); const ea = Math.max(a, qa), eb = Math.min(b, qb); if (eb < ea) continue
            const hh2 = kind === 'cds' ? GLH - 1 : kind === 'exon' ? GLH - 4 : GLH - 6; g.fillStyle = kind === 'cds' ? col : (kind === 'exon' ? col : col); const a0 = g.globalAlpha; g.globalAlpha = kind === 'cds' ? a0 : 0.6 * a0; g.fillRect(ea, yy0 + Math.floor((GLH - 1 - hh2) / 2), Math.max(1, eb - ea), hh2); g.globalAlpha = a0; busy.push([ea, eb]) }
          if (!drawn.has(gn.gid)) { const nm = gn.name || gn.locus || ''; g.font = GNF; const tw = g.measureText(nm).width; if (nm) {   // 12-18: エキソンの間の最も広い隙間に（以前は先頭に白地を敷いてエキソンを隠していた）
            const bs = busy.slice().sort((u, v) => u[0] - v[0]); let best: [number, number] | null = null, cur = a + 2
            for (const [u, v] of [...bs, [b - 2, b - 2] as [number, number]]) { if (u - 2 > cur && (!best || u - 2 - cur > best[1] - best[0])) best = [cur, u - 2]; cur = Math.max(cur, v + 2) }
            if (best && best[1] - best[0] >= tw + 3) { const x0 = best[0] + (best[1] - best[0] - tw) / 2; labs.push({ nm, x: x0, y: yy0, tw, dim: gfoc.length > 0 && !fo, fo }); busy.push([x0 - 2, x0 + tw + 2]) }
            else labs.push({ nm, x: 0, y: yy0, tw, dim: gfoc.length > 0 && !fo, fo, out: { a, b: a + w, L } })
            drawn.add(gn.gid) } }
          if (w >= 14) chevrons(pa, a, b, yy0 + (GLH - 1) / 2, 2.5, right, col, busy)
        } else { g.fillStyle = col; if (tip && w >= 6) arrowBox(a, a + w, yy0, GLH - 1, right); else g.fillRect(a, yy0, w, GLH - 1); solid = true }
        g.globalAlpha = 1
        { const lk = lofKind(gn); if (lk === 'solid') { g.strokeStyle = '#d62728'; g.lineWidth = 1.5; g.strokeRect(a + .5, yy0 - .5, Math.max(2, w - 1), GLH); g.lineWidth = 1 }   // 機能喪失の目安＝赤い枠
          else if (lk === 'dotted') { g.strokeStyle = '#d62728'; g.lineWidth = 1.5; g.setLineDash([2, 2]); g.strokeRect(a + .5, yy0 - .5, Math.max(2, w - 1), GLH); g.setLineDash([]); g.lineWidth = 1 }   // 11-20: 配列では機能喪失だが株自身の注釈は読み枠を保つ＝赤の点線
          else if (lk === 'refdiff') { g.strokeStyle = '#f39c12'; g.lineWidth = 1.2; g.setLineDash([2, 2]); g.strokeRect(a + .5, yy0 - .5, Math.max(2, w - 1), GLH); g.setLineDash([]); g.lineWidth = 1 }
          else if (lk === 'cutdel' || lk === 'cutasm') { g.strokeStyle = lk === 'cutdel' ? '#d62728' : '#6c757d'; g.lineWidth = 1.5; g.setLineDash([5, 2]); g.strokeRect(a + .5, yy0 - .5, Math.max(2, w - 1), GLH); g.setLineDash([]); g.lineWidth = 1 } }   // 12-21: 一部が切れた写し＝長い破線（欠け＝赤、アセンブリ＝灰）   // 参照と違うが 9 割以上の株が同じ＝橙の点線
        // 11-20: 配列の違いの事象の印（ミスセンス＝橙、読み枠を保つ indel＝青、終止獲得・フレームシフト・開始喪失＝赤、終止喪失＝紫、同義＝灰の点（1 コドンが 2 px 以上のときだけ））
        if (gn.vfx?.ev?.length && gn.vfx.a !== 'nosrc') { const pxCodon = 3 * (X(view[1] + 1) - X(view[0])) / Math.max(1, bpOfX(view[1] + 1) - bpOfX(view[0]))
          for (const ev of gn.vfx.ev) { const ex = ev[1]; if (ex < p.c0 || ex > p.c1 + 1) continue; const [qa] = pxInPiece(p, ex, ex + 1, mode); if (qa < a - 1 || qa > b + 1) continue
            g.globalAlpha = ev[5] & 1 ? 0.45 : 1
            if (ev[0] === 0) { if (pxCodon >= 2) { g.fillStyle = VEV_COLOR[0]; g.fillRect(qa - 1, yy0 + GLH - 3, 2, 2) } }
            else { g.fillStyle = VEV_COLOR[ev[0]] ?? '#000'; const big = ev[0] === 2 || ev[0] === 4 || ev[0] === 7; g.fillRect(qa - (big ? 1 : 0.75), yy0 - (big ? 1 : 0), big ? 2 : 1.5, GLH + (big ? 1 : 0)) }
            g.globalAlpha = 1 } }
        if (solid && w >= 14) { const nm = drawn.has(gn.gid) ? '' : gn.name || gn.locus || ''; g.font = '7.5px system-ui'; const tw = nm ? g.measureText(nm).width : 0; g.globalAlpha = gfoc.length && !fo ? 0.5 : 1; chevrons(pa, a, b - 2, yy0 + (GLH - 1) / 2, 2, right, 'rgba(255,255,255,.9)', nm && w >= tw + 12 ? [[a, a + 7 + tw]] : [], CHEV * 1.5); g.globalAlpha = 1 }   // エキソンの無い箱（細菌の CDS など）は白い山形
        if (!drawn.has(gn.gid)) { const nm = gn.name || gn.locus || ''; g.font = GNF; const tw = g.measureText(nm).width
          if (nm && solid && w >= tw + 12) { labs.push({ nm, x: a + (right ? 3 : 7), y: yy0, tw, dim: gfoc.length > 0 && !fo, fo, white: geneKind(gn) !== 'pseudo' }); drawn.add(gn.gid) }
          else if (nm && (fo || w >= 14)) { labs.push({ nm, x: 0, y: yy0, tw, dim: gfoc.length > 0 && !fo, fo, out: { a, b: a + w, L } }); drawn.add(gn.gid) } }   // 箱に入らない名前は横に（12-17 は選んだ遺伝子だけ）
      }
      g.font = GNF
      for (const q of labs) { let x = q.x
        if (q.out) { const o = occ.get(q.out.L) || []; const free = (x0: number) => x0 >= LAB && x0 + q.tw <= W && !o.some(([u, v]) => u < x0 + q.tw + 2 && v > x0 - 2)
          if (free(q.out.b + 3)) x = q.out.b + 3; else if (free(q.out.a - 3 - q.tw)) x = q.out.a - 3 - q.tw; else if (!q.fo) continue; else x = q.out.b + 3
          o.push([x - 1, x + q.tw + 1]); occ.set(q.out.L, o) }
        g.globalAlpha = q.dim ? 0.45 : 1
        if (q.white) { g.fillStyle = '#fff'; g.fillText(q.nm, x, q.y + GLH - 1.2) }
        else { g.fillStyle = 'rgba(255,255,255,.92)'; g.fillRect(x - 1, q.y, q.tw + 2, GLH - 1); g.fillStyle = q.fo ? q.fo.col : '#1f2328'; g.fillText(q.nm, x, q.y + GLH - 1.2) }
        g.globalAlpha = 1 }
    }
    if (insOn && insByHid.has(hid)) {   // 11-24: 挿入配列の分類の段（遺伝子レーンの下）
      let nl = 0; if (genesByTr.size) { const m = geneLanesByHid.get(hid); if (m) for (const L of m.values()) nl = Math.max(nl, L + 1) }
      const yy0 = y + 2 + BLK + 3 + ((passK.get(hid) || 1) - 1) * (BLK + 1) + cnH + ctH + focusH(hid) + (nl ? GLH * nl + 1 : 0)
      const placed: { a: number; b: number; it: InsItem }[] = []
      for (const it of insByHid.get(hid)!) {
        const p = pcs.find(q => (q.tr.pid === it.pid || !!q.tr.members?.some(m => m.pid === it.pid)) && it.x1 + 1 >= q.c0 && it.x0 <= q.c1 + 1)
        let pa: number, pb: number
        if (p) [pa, pb] = pxInPiece(p, Math.max(p.c0, it.x0), Math.min(p.c1 + 1, it.x1 + 1), mode); else if (mode === 'coord') { pa = X(it.x0); pb = X(it.x1 + 1) } else continue
        let a = Math.min(pa, pb), b = Math.max(pa, pb); if (b < LAB || a > W) continue; if (b - a < 3) { const c = (a + b) / 2; a = c - 1.5; b = c + 1.5 }
        placed.push({ a, b, it }) }
      placed.sort((u, v) => u.a - v.a)
      placed.forEach((q, i) => { g.fillStyle = insColor(q.it); g.fillRect(Math.max(LAB, q.a), yy0, Math.max(2, Math.min(W, q.b) - Math.max(LAB, q.a)), INS_H - 1)
        if (q.it.side === 'ref') { g.strokeStyle = '#111'; g.lineWidth = 1; g.setLineDash([2, 1]); g.strokeRect(Math.max(LAB, q.a) + .5, yy0 + .5, Math.max(2, Math.min(W, q.b) - Math.max(LAB, q.a)) - 1, INS_H - 2); g.setLineDash([]) }
        const ex = extResults.get('ins:' + q.it.id); const lab = insLabel(q.it, ex); const next = i + 1 < placed.length ? placed[i + 1].a : W
        if (lab) { g.font = '8.5px system-ui'; const room = next - q.b - 3; if (room > 18) { let t = lab; while (t.length > 2 && g.measureText(t).width > room) t = t.slice(0, -2); if (t !== lab) t = t.slice(0, -1) + '…'; g.fillStyle = ex ? '#0b5394' : '#333'; g.fillText(t, q.b + 2, yy0 + INS_H - 2) } }
        insHits.push({ a: q.a, b: q.b, y: yy0, it: q.it }) })
    }
    if (($('showreps') as HTMLInputElement).checked && mode === 'coord') for (const c of (rpByHap.get(hid) || [])) { const px0 = Math.max(LAB, X(c.x0)), px1 = Math.min(W, X(c.x1 + 1)); g.fillStyle = 'rgba(120,20,20,.9)'; g.fillRect(px0, y + 1, Math.max(1, px1 - px0), 2) }
    if (summOn && ($('showreps') as HTMLInputElement).checked) paintSumm(hid, y, 'rep', null)
    if (($('showdup') as HTMLInputElement).checked && mode === 'coord') for (const c of (dpByHap.get(hid) || [])) {   // 行では見えない 2 回目: 冗長コンティグ＝紫の破線、通過の重なり＝紫の実線。狭くても 3 px で出す
      const px0 = Math.max(LAB, X(c.x0)), px1 = Math.min(W, X(c.x1 + 1)); if (px1 < LAB || px0 > W) continue; const w = Math.max(3, px1 - px0), xa = px1 - px0 < 3 ? (px0 + px1) / 2 - 1.5 : px0
      g.strokeStyle = '#7c3aed'; g.lineWidth = 2; g.setLineDash(c.kind === 'redund' ? [3, 2] : []); g.beginPath(); g.moveTo(xa, y + BLK + 3); g.lineTo(xa + w, y + BLK + 3); g.stroke(); g.setLineDash([])
    }
    if (($('showcopies') as HTMLInputElement).checked && mode === 'coord') for (const c of (cpByHap.get(hid) || [])) { const px0 = Math.max(LAB, X(c.x0)), px1 = Math.min(W, X(c.x1 + 1)); g.strokeStyle = '#c0392b'; g.lineWidth = 2; g.beginPath(); g.moveTo(px0, y + BLK + 3); g.lineTo(px1, y + BLK + 3); g.stroke() }
    if (summOn && ($('showcopies') as HTMLInputElement).checked) paintSumm(hid, y, 'copy', null)
  })
  try { const w = window as any; w.__amipaIns = () => insHits.map(h => ({ id: h.it.id, a: Math.round(h.a), b: Math.round(h.b), y: h.y, hap: root!.haps[h.it.hid]?.hap, label: insLabel(h.it, extResults.get('ins:' + h.it.id)), bp: h.it.bp, kind: h.it.kind })); w.__amipaInsOpen = (id: number) => { const it = insItems.find(q => q.id === id); if (it) { const pn = rows.find(r => r.pid === it.pid)?.pn ?? ''; ivExt.set(ivKey(pn, it.cs, it.ce), insExt(it)); selStore.setFocus({ kind: 'interval', hap: root!.haps[it.hid]?.hap ?? '', path: pn, start: it.cs, end: it.ce, pid: it.pid, x0: it.x0, x1: it.x1, origin: 'insertion', note: insLabel(it) || '挿入' }) } }; w.__amipaInsTip = (id: number) => { const it = insItems.find(q => q.id === id); return it ? insTooltip(it, root!.haps[it.hid]?.hap ?? '', contigOf(rows.find(r => r.pid === it.pid)?.pn ?? ''), insSources, extResults.get('ins:' + it.id)).join('\n') : '' } } catch { /* 試験用 */ }   // 11-24: 撮影・検証用
  drawTReads(W)
  drawTree(new Map(hapOrder.map((h, k) => [h, k + nPinRows])))
  if (located.length) { g.strokeStyle = 'rgba(255,20,147,.85)'; g.lineWidth = 1.5; for (const x of located) { if (x < v0 || x > v1) continue; const px = X(x); g.beginPath(); g.moveTo(px, TOP - CNT - 12); g.lineTo(px, rowsBottom()); g.stroke() } g.lineWidth = 1 }   // グラフから来たノードの座標
  if (sel) { g.fillStyle = 'rgba(52,152,219,.15)'; g.fillRect(sel[0], 0, sel[1] - sel[0], H); g.fillStyle = '#c0392b'; g.font = '12px system-ui'; g.fillText('Computing…', sel[0] + 4, 14) }
  drawLines(mode, W)
}
// 系統樹: 根が左、葉が右。枝の長さは不一致率。rowOf = hid → 行番号（塩基の段では同じ株の最初の行）
let treeHits: { x: number; y0: number; y1: number; c: Clade; e0: number; e1: number }[] = []; let triHits: { x: number; y: number; c: Clade; hid: number }[] = []
let rowBtns: { x0: number; x1: number; y0: number; y1: number; hid: number; kind: 'open' | 'unpull' }[] = []   // 行頭の +n（開く）と ×（抜き出しをやめる）
/** 行頭の +n と ×・畳んだ中の検索の当たりの印。x＝名前の右端。書いた右端を返す */
function foldMarks(hid: number, xn: number, wn: number, xr: number, y: number): number { const gm = groupOf.get(hid)
  if (gm && gm.length > 1) { rowBtns.push({ x0: xn - 1, x1: xn + wn + 1, y0: y - 10, y1: y + 3, hid, kind: 'open' }); const nh = hapHits.size ? gm.reduce((n, h) => n + (h !== hid && hapHits.has(h) ? 1 : 0), 0) : 0
    if (nh) { const t = `${nh} 件`; const w = g.measureText(t).width; g.fillStyle = 'rgba(255,214,0,.75)'; g.fillRect(xr + 1, y - 9, w, 11); g.fillStyle = '#7a4b00'; g.fillText(t, xr + 1, y); xr += w + 1 } }
  if (pulled.has(hid)) { g.fillStyle = '#b03a2e'; g.fillText('×', xr + 4, y); rowBtns.push({ x0: xr + 2, x1: xr + 13, y0: y - 10, y1: y + 3, hid, kind: 'unpull' }); xr += 12 }
  return xr }   // 木の枝（縦線）の位置（クリックで畳む）
function drawTree(rowOf: Map<number, number>, tRoot: Clade | null = treeRoot, leafHid: ((leaf: number) => number) | null = null) {
  treeHits = []; triHits = []; let e0 = Infinity, e1 = -Infinity
  if (!root) return
  if (tRoot && ($('order') as HTMLSelectElement).value === 'tree') {
    const hmax = Math.max(1e-9, tRoot.h); g.strokeStyle = '#444'; g.lineWidth = 1
    const xOfH = (h: number) => 4 + (1 - Math.sqrt(Math.max(0, h) / hmax)) * (TREEW - 8)   // 近い株の併合が 0 付近に集まるので平方根で広げる
    const walk = (c: Clade): number => {   // 返り値はこのクレードの中心 y（子の中心の平均）。葉（まとめた枝も）は行の中心
      if ((c as any).virt) { c.kids.forEach(walk); return -1 }   // 群ごとの木をまとめた根（描かない）
      const x = xOfH(c.h)
      if (!c.kids.length || c.collapsed) {
        const ry: number[] = []
        for (const h of c.reps ?? [c.rep ?? c.leaves[0]]) { const k = rowOf.get(h); if (k == null) continue; const y = rowTop[k] + 2 + BLK / 2; ry.push(y); e0 = Math.min(e0, rowTop[k]); e1 = Math.max(e1, rowTop[k] + rowHgt[k]); const gm = groupOf.get(h)
          const x1 = Math.min(x, TREEW - 10)   // ごく低い枝でも三角を押せる大きさに
          if (c.collapsed && gm && gm.length > 1) { const hit = hapHits.size > 0 && gm.some(m => m !== h && hapHits.has(m)); g.fillStyle = hit ? '#f08c00' : '#c0392b'; g.beginPath(); g.moveTo(x1, y); g.lineTo(TREEW - 2, y - 4); g.lineTo(TREEW - 2, y + 4); g.fill(); g.fillStyle = '#333'; triHits.push({ x: x1, y, c, hid: h }) }   // まとめた枝＝三角（検索の当たりが中にあれば橙）
          else { g.beginPath(); g.moveTo(x, y); g.lineTo(TREEW - 2, y); g.stroke() } }
        if (!ry.length) return -1
        if (ry.length > 1) { g.strokeStyle = '#c0392b'; g.beginPath(); g.moveTo(x, ry[0]); g.lineTo(x, ry[ry.length - 1]); g.stroke(); g.strokeStyle = '#444' }   // 1 つの枝から分けて出した行
        return ry.reduce((t, v) => t + v, 0) / ry.length
      }
      const s0 = e0, s1 = e1; e0 = Infinity; e1 = -Infinity; const ys0 = c.kids.map(walk); const me0 = e0, me1 = e1; e0 = Math.min(s0, e0); e1 = Math.max(s1, e1); const ys = ys0.filter(v => v >= 0); if (!ys.length) return -1   // 塩基の段で行の無い株（範囲に無い）は飛ばす
      g.beginPath(); g.moveTo(x, Math.min(...ys)); g.lineTo(x, Math.max(...ys)); g.stroke(); treeHits.push({ x, y0: Math.min(...ys), y1: Math.max(...ys), e0: me0, e1: me1, c: leafHid ? { ...c, leaves: [...new Set(c.leaves.map(leafHid))] } : c })
      c.kids.forEach((k, i) => { if (ys0[i] < 0) return; const xk = xOfH(k.h); g.beginPath(); g.moveTo(x, ys0[i]); g.lineTo(xk, ys0[i]); g.stroke() })
      return ys.reduce((t, v) => t + v, 0) / ys.length
    }
    walk(tRoot)
    if (treeCut != null) { const xc = xOfH(treeCut * hmax); g.strokeStyle = 'rgba(192,57,43,.6)'; g.setLineDash([3, 3]); g.beginPath(); g.moveTo(xc, TOP); g.lineTo(xc, rowsBottom()); g.stroke(); g.setLineDash([]) }   // まとめの閾値
    $('cuttxt').textContent = `${hapOrder.length}/${root.H} rows`
  } else $('cuttxt').textContent = ''
  foldInfo()
}
// 対応帯で結ぶ片の組（12-17）。同じブロックの片どうしを総当たりで結ぶと、両方の行が同じブロックを 2 つ持つ所（SMN1・SMN2 の向かい合う重複など）で、左と右の片の間にも
//   交差した帯が引かれ、同じ並びの株が続いていても逆位があるように見えた。両方に 2 つ以上ある座標の区間では、似た片から順に 1 対 1 で結ぶ
//   （似ている＝通過どうしの重なりが長い・向きが同じ・左右の順が同じ）。余った片（コピー数が違う行の間）は、いちばん似た片へ結ぶ。どちらかが 1 つなら全部と結ぶ
function matchPieces(A: Piece[], B: Piece[]): { pa: Piece; pb: Piece; lo: number; hi: number }[] {
  const out: { pa: Piece; pb: Piece; lo: number; hi: number }[] = []; const wide = (p: Piece) => Math.abs(p.px1 - p.px0) >= 2   // ほぼ丸ごと欠けた片（幅 2 px 未満）には結ばない（一点に集まる三角になった）
  const by = (ps: Piece[]) => { const m = new Map<number, Piece[]>(); for (const p of ps) if (wide(p)) { const a = m.get(p.blk); if (a) a.push(p); else m.set(p.blk, [p]) } return m }
  const MA = by(A), MB = by(B); const mid = (p: Piece) => (p.px0 + p.px1) / 2
  const ovT = new Map<Trav, Map<Trav, number>>()   // 通過どうしの重なり（この窓に見えている片の分の合計）。片ごとでなく通過で比べ、続くブロックが同じ相手に揃うように
  for (const [blk, pas] of MA) for (const pa of pas) for (const pb of MB.get(blk) || []) { const o = Math.min(pa.c1, pb.c1) - Math.max(pa.c0, pb.c0) + 1; if (o <= 0) continue; let m = ovT.get(pa.tr); if (!m) ovT.set(pa.tr, m = new Map()); m.set(pb.tr, (m.get(pb.tr) || 0) + o) }
  for (const [blk, pas] of MA) { const pbs = MB.get(blk); if (!pbs) continue
    if (pas.length < 2 || pbs.length < 2) { for (const pa of pas) for (const pb of pbs) { const lo = Math.max(pa.c0, pb.c0), hi = Math.min(pa.c1, pb.c1); if (hi >= lo) out.push({ pa, pb, lo, hi }) } continue }
    const cut = [...new Set([...pas, ...pbs].flatMap(p => [p.c0, p.c1 + 1]))].sort((a, b) => a - b); const open = new Map<string, { pa: Piece; pb: Piece; lo: number; hi: number }>()
    for (let i = 0; i + 1 < cut.length; i++) { const lo = cut[i], hi = cut[i + 1] - 1
      const a = pas.filter(p => p.c0 <= lo && p.c1 >= hi).sort((u, v) => mid(u) - mid(v)), b = pbs.filter(p => p.c0 <= lo && p.c1 >= hi).sort((u, v) => mid(u) - mid(v)); if (!a.length || !b.length) continue
      const pairs: [Piece, Piece][] = []
      if (a.length < 2 || b.length < 2) { for (const u of a) for (const v of b) pairs.push([u, v]) }
      else { const cand: [number, number, number][] = []
        a.forEach((u, ia) => b.forEach((v, ib) => { const rk = ia === ib || a.length - ia === b.length - ib ? 1.25 : 1; cand.push([(ovT.get(u.tr)?.get(v.tr) || 1) * (u.fwd === v.fwd ? 1.5 : 1) * rk, ia, ib]) }))
        cand.sort((x, y) => y[0] - x[0] || Math.abs(x[1] - x[2]) - Math.abs(y[1] - y[2])); const ua = new Set<number>(), ub = new Set<number>()
        for (const [, ia, ib] of cand) if (!ua.has(ia) && !ub.has(ib)) { ua.add(ia); ub.add(ib); pairs.push([a[ia], b[ib]]) }
        for (const [, ia, ib] of cand) if (!ua.has(ia) || !ub.has(ib)) { ua.add(ia); ub.add(ib); pairs.push([a[ia], b[ib]]) } }
      for (const [u, v] of pairs) { const key = pas.indexOf(u) + ':' + pbs.indexOf(v); const e = open.get(key); if (e && e.hi === lo - 1) e.hi = hi; else { const n = { pa: u, pb: v, lo, hi }; open.set(key, n); out.push(n) } } } }
  return out
}
// 連結線: bp で等間隔に標本し、隣の行でその座標を含む片の中の位置を結ぶ
function drawLines(mode: string, W: number) {
  if (!root) return
  if (mode === 'rows' && ($('showlines') as HTMLInputElement).checked) {
    // 連結のリボン（10-27）: 隣り合う 2 行で同じブロックの片どうしを、共通の座標区間の両端で結ぶ四角形 1 枚にする。ずれ＝斜めの平行四辺形、
    // 逆位（片の向きが違う）＝交差した蝶形、欠失＝その行が錨を持たない列の連なりを除いた区間ごとに分かれる。細い線を多数引くと、行が横に大きくずれた所で
    // 線が数倍に伸びて面のように重なり、どこがどこに繋がるか読めなかった
    const C3 = cols; const useC = !!C3 && wantCols()
    const colOfX = (x: number) => C3 ? Math.floor((x - C3.x0) * C3.ncol / (C3.x1 - C3.x0 + 1)) : -1
    const has = (p: Piece, k: number): boolean => { if (!C3) return true; const cr = C3.byId.get(p.tr.id); if (!cr || k < 0 || k >= C3.ncol) return true; return !(C3.nanch[k] > 0 && cr.pres[k] === 0) }
    const pos = (p: Piece, x: number) => { const f = fracOf(p, x); return p.px0 + (p.fwd ? f : 1 - f) * (p.px1 - p.px0) }
    for (let k = 0; k + 1 < rowHids.length; k++) { if (k === nPinRows - 1) continue
      const A = lastPieces.get(rowHids[k]) || [], B = lastPieces.get(rowHids[k + 1]) || []; const yA = rowTop[k] + 2 + BLK, yB = rowTop[k + 1] + 2
      for (const { pa, pb, lo, hi } of matchPieces(A, B)) {
        const runs: [number, number][] = []   // 両方が錨を持つ列の連なり（錨の列が無ければ区間全体）。短い切れ目（3 列以下）は繋ぐ
        if (C3) { const Wc = C3.x1 - C3.x0 + 1; const k0 = Math.max(0, colOfX(lo)), k1 = Math.min(C3.ncol - 1, colOfX(hi)); let r0 = -1, miss = 0
          for (let c = k0; c <= k1 + 1; c++) { const ok = c <= k1 && has(pa, c) && has(pb, c)
            if (ok) { if (r0 < 0) r0 = c; miss = 0 } else if (r0 >= 0) { miss++; if (miss > 3 || c > k1) { const e = c - miss + 1; const xa = Math.max(lo, C3.x0 + r0 * Wc / C3.ncol), xb = Math.min(hi + 1, C3.x0 + e * Wc / C3.ncol); if (xb > xa) runs.push([xa, xb]); r0 = -1; miss = 0 } } } }
        else runs.push([lo, hi + 1])
        const crossed = pa.fwd !== pb.fwd
        g.fillStyle = `hsla(${hue(pa.blk)}, 60%, 50%, ${useC ? .10 : (crossed ? .32 : .22)})`; g.strokeStyle = `hsla(${hue(pa.blk)}, 60%, 35%, ${useC ? .25 : .55})`; g.lineWidth = 1
        for (const [xa, xb] of runs) {
          const a0 = pos(pa, xa), a1 = pos(pa, xb), b0 = pos(pb, xa), b1 = pos(pb, xb)
          if (Math.max(a0, a1) < LAB || Math.max(b0, b1) < LAB) continue
          g.beginPath(); g.moveTo(a0, yA); g.lineTo(a1, yA); g.lineTo(b1, yB); g.lineTo(b0, yB); g.closePath(); g.fill()
          g.beginPath(); g.moveTo(a0, yA); g.lineTo(b0, yB); g.moveTo(a1, yA); g.lineTo(b1, yB); g.stroke()
        }
      }
    }
  }
}
// 遺伝子の種類: タンパク質をコードする（cds）／RNA 遺伝子／擬似／その他。色は種類
const geneKind = (gn: Gene): 'cds' | 'rna' | 'pseudo' | 'other' => (gn.pseudo || /pseudo/i.test(gn.type)) ? 'pseudo' : /^(cds|gene|mrna|protein_coding|protein-coding)$/i.test(gn.type) ? 'cds' : /rna/i.test(gn.type) ? 'rna' : 'other'
const geneColor = (gn: Gene) => { const k = geneKind(gn); return k === 'pseudo' ? '#9a9a9a' : k === 'cds' ? '#2e8b57' : k === 'rna' ? '#6c5ce7' : '#5d6d7e' }   // 12-17: 色は種類だけ。向きは山形と矢じりで示す（逆向きの橙はミスセンスの印と同じ色で、印が見えなかった）
const CHEV = 24   // 山形の間隔（px）
/** 向きの山形: [a, b] の中に、from を起点に一定の間隔で（横に動かしても遺伝子に付いて動く）。busy（エキソンや名前の画面の範囲）は避ける。描いた数を返す */
function chevrons(from: number, a: number, b: number, yc: number, h: number, right: boolean, col: string, busy: [number, number][], gap = CHEV): number {
  let n = 0; g.save(); g.strokeStyle = col; g.lineWidth = 1.2; g.beginPath()
  for (let x = from + gap / 2 + Math.max(0, Math.ceil((a + 3 - from - gap / 2) / gap)) * gap; x <= b - 3; x += gap) { if (busy.some(q => x >= q[0] - 4 && x <= q[1] + 4)) continue; const d = right ? 1.5 : -1.5; g.moveTo(x - d, yc - h); g.lineTo(x + d, yc); g.lineTo(x - d, yc + h); n++ }
  g.stroke(); g.restore(); return n }
/** 端を矢じりにした箱 */
function arrowBox(a: number, b: number, y: number, h: number, right: boolean) { const t = Math.min(4, (b - a) / 2); g.beginPath(); if (right) { g.moveTo(a, y); g.lineTo(b - t, y); g.lineTo(b, y + h / 2); g.lineTo(b - t, y + h); g.lineTo(a, y + h) } else { g.moveTo(b, y); g.lineTo(a + t, y); g.lineTo(a, y + h / 2); g.lineTo(a + t, y + h); g.lineTo(b, y + h) } g.closePath(); g.fill() }
// 行ごとに重なる遺伝子を段に分ける（x0 の順に、終わりが x0 より手前の段へ。最大 3 段、溢れは最後の段）
// 11-20: 段は「塊（エキソン・CDS・UTR）が重ならないか」で決める。長い遺伝子のイントロンの中にある遺伝子（APP の中の lncRNA・snRNA など）は同じ段に入れて縦を詰める。
// 子の無い遺伝子は全長を塊とみなす。最大 3 段（溢れたら 3 段目に重ねる）
function geneLanes(gs: Gene[], maxL = 3): Map<number, number> {
  const out = new Map<number, number>(); const lanes: [number, number][][] = []
  const solid = (gn: Gene): [number, number][] => { const c = (gn as any).ch as [string, number, number][] | undefined; return c && c.length ? c.map(e => [e[1], e[2]] as [number, number]) : [[gn.x0, gn.x1]] }
  const hit = (L: [number, number][], iv: [number, number][], g0: number, g1: number) => L.some(([a, b]) => b >= g0 && a <= g1 && iv.some(([c, d]) => d >= a && c <= b))
  for (const gn of gs.slice().sort((a, b) => (focusOf(b) ? 1 : 0) - (focusOf(a) ? 1 : 0) || (b.x1 - b.x0) - (a.x1 - a.x0) || a.x0 - b.x0)) {   // 長い遺伝子から置く（短いものがその隙間に入る）
    const iv = solid(gn); const span: [number, number][] = [[gn.x0, gn.x1]]
    // 置ける段: 自分の塊が段の塊に当たらず、段の塊が自分の塊に当たらない（全長同士の交差でなく塊同士）。さらに自分の全長が段の別の遺伝子の塊を覆わない
    let L = lanes.findIndex(ln => !hit(ln, iv, gn.x0, gn.x1) && !ln.some(([a, b]) => span.some(([c, d]) => a >= c && b <= d)))
    if (L < 0) { if (lanes.length < maxL) { L = lanes.length; lanes.push([]) } else L = maxL - 1 }
    lanes[L].push(...iv); out.set(gn.gid, L) }
  return out }
// 同じコンティグの連続する通過で座標の範囲が重なるもの（同じ場所を繰り返し通る＝タンデム反復・もつれ）は 1 つの片にまとめ、回数 k を付ける
// （ヒト chr22 短腕の原子 344–347 では 78 株が 500 座標を 6 回ずつ交互の向きで通り、片ごとに描くと全行が再編成に見えた）
// 片の幅（bp）: 錨の列が読めていれば、片の x 区間に掛かる列ごとに「その株のトークンの bp（錨も錨でないノードも）」を足す（＝その株が実際に持つ配列の長さ）。
// 無ければ通過全体の平均 bp/x × 区間。平均だと短い逆位の通過（局所の実 bp）と長い両側の通過（ゲノム平均）で同じブロックの幅が数倍違い、各行の並びで逆位の株だけ
// ブロックが短く描かれて連結線が乱れた（DDTL、2026-10-26）。錨の有無×合意 bp では、アレルの多い区間で錨を持たない株が短く見えた
// 列ごとの bp の中央値（錨を持つ行だけ）。欠失の列に取る幅
function colMedBp(): Float64Array | null { if (!cols) return null; const C = cols as any; if (C.__med) return C.__med; const out = new Float64Array(cols.ncol)
  for (let k = 0; k < cols.ncol; k++) { const a: number[] = []; for (const r of cols.rows) if (r.pres[k] > 0 && r.bpc.length) a.push(r.bpc[k]); if (a.length) { a.sort((u, v) => u - v); out[k] = a[a.length >> 1] } } C.__med = out; return out }
// 片の列ごとの幅（その株の bp、欠失の列＝その株が錨を持たない列は列の中央値）と累積の割合。錨の列の段の各行の並び用（10-28: ブロックの中の欠失で後ろが左に詰まった。APOBEC3A の融合型欠失）
function pieceCum(r: Trav, c0: number, c1: number): { wbp: number; cum: Float64Array; k0: number } | null {
  if (!cols || !wantCols()) return null; const cr = cols.byId.get(r.id); const med = colMedBp(); if (!cr || !cr.bpc.length || !med) return null
  const C = cols; const cw = (C.x1 - C.x0 + 1) / C.ncol; const k0 = Math.max(0, Math.floor((c0 - C.x0) / cw)), k1 = Math.min(C.ncol - 1, Math.floor((c1 - C.x0) / cw)); if (k1 < k0) return null
  const cum = new Float64Array(k1 - k0 + 2); let acc = 0
  for (let k = k0; k <= k1; k++) { const xa = C.x0 + k * cw; const f = Math.max(0, Math.min(xa + cw, c1 + 1) - Math.max(xa, c0)) / cw; const del = C.nanch[k] > 0 && cr.pres[k] === 0; acc += (del ? med[k] : cr.bpc[k]) * f; cum[k - k0 + 1] = acc }
  if (acc <= 0) return null; for (let i = 0; i < cum.length; i++) cum[i] /= acc; return { wbp: Math.max(1, Math.round(acc)), cum, k0 } }
function pieceBp(r: Trav, c0: number, c1: number): number | null {
  if (!cols) return null; const cr = cols.byId.get(r.id); if (!cr || !cr.bpc.length) return null
  const C = cols; const Wc = C.x1 - C.x0 + 1; const cw = Wc / C.ncol; const k0 = Math.max(0, Math.floor((c0 - C.x0) / cw)), k1 = Math.min(C.ncol - 1, Math.floor((c1 - C.x0) / cw)); if (k1 < k0) return null
  let bp = 0
  for (let k = k0; k <= k1; k++) { const xa = C.x0 + k * cw, xb = xa + cw; const f = Math.max(0, Math.min(xb, c1 + 1) - Math.max(xa, c0)) / cw; bp += cr.bpc[k] * f }   // 端の列は片が覆う割合だけ
  return Math.max(1, Math.round(bp))
}
// 錨の密度＝錨の数 ÷ 合意座標の幅（11-23）。ほぼ全部の通過は 0.3 以上（8p23・MAPT・chr10q22・fly 3R の窓で 4,428 本中 4,418 本）、
//   数株にしか無い配列の通過は錨が合意座標の広い範囲に散らばって 0.001〜0.002（GRCh38 chr8:12.29–12.35 Mb: 1,932 錨 ÷ 102 万列＝0.0019）。間の 0.01 で切る
const SPARSE_DENS = 0.01, SPARSE_SPAN = 20_000
const densOf = (q: Trav) => q.nanch / Math.max(1, q.x1 - q.x0 + 1)
/** 合意座標での位置が定まらない通過: 錨の密度が SPARSE_DENS 未満で、幅が SPARSE_SPAN 列以上 */
const isSparse = (q: Trav) => q.x1 - q.x0 + 1 >= SPARSE_SPAN && densOf(q) < SPARSE_DENS
// 11-26: 描くたびに全行で作り直していた（v2 全体で 1 回 60〜90 ms × 描画の回数）。行の配列が同じなら前の結果を使う（行は範囲を読むときに作り直す）
let mpMemo: { ts: Trav[]; n: number; out: Trav[] } | null = null
function mergePasses(ts: Trav[]): Trav[] {
  if (mpMemo && mpMemo.ts === ts && mpMemo.n === ts.length) return mpMemo.out
  const out = mergePassesRaw(ts); mpMemo = { ts, n: ts.length, out }; return out
}
function mergePassesRaw(ts: Trav[]): Trav[] {
  const byPid = new Map<number, Trav[]>(); for (const r of ts) { if (!byPid.has(r.pid)) byPid.set(r.pid, []); byPid.get(r.pid)!.push(r) }
  const out: Trav[] = []
  for (const trs of byPid.values()) {
    trs.sort((a, b) => a.i0 - b.i0); let cur: Trav | null = null
    for (const r of trs) {
      if (cur) { const c: Trav = cur; const ov = Math.min(c.x1, r.x1) - Math.max(c.x0, r.x0) + 1
        // 反復（同じ座標の再訪）かどうかは backend の rep（重なりの中に両方の通過の錨があるか）に従う。逆位の片は隣の通過の x 範囲に収まるが錨は重ならないので併合しない（2026-10-26）
        // 11-23: rep が無い（ブロックの段）ときは x の重なりに加えて、両方とも重なりの中に錨がありそうか（密度 × 重なり ≥ 5）と、密度が 10 倍以上違わないことを見る。
        //   GRCh38 chr8 で 12.29–12.35 Mb（密度 0.0019）が長腕の通過（0.68）と「同じ場所を 3 回」にまとめられていた
        const cm = (c.members || [c])[0]; const da = densOf(cm), db = densOf(r)
        const denseOk = da * ov >= 5 && db * ov >= 5 && Math.min(da, db) >= 0.1 * Math.max(da, db)
        // 11-23: さらに、続きでなく「戻って」通ること: c の向きに見て r の始まりが c の後半より手前（sv-validate で「同じ場所を k 回」の多くが、参照で 0.7–2.4 kb 先へ続く 2 つの区間だった）
        const back = cm.dir >= 0 ? r.x0 < c.x0 + 0.5 * (c.x1 - c.x0) : r.x1 > c.x1 - 0.5 * (c.x1 - c.x0)
        if (r.rep === true || (r.rep == null && ov >= 0.5 * Math.min(c.x1 - c.x0 + 1, r.x1 - r.x0 + 1) && denseOk && back)) {
          const mem: Trav[] = [...(c.members || [c]), r].sort((a, b) => b.nanch - a.nanch); const main: Trav = mem[0]   // 代表＝錨の多い通過（id・向き）
          const merged: Trav = { ...c, id: main.id, dir: main.dir, x0: Math.min(c.x0, r.x0), x1: Math.max(c.x1, r.x1), i1: Math.max(c.i1, r.i1), nanch: c.nanch + r.nanch, bp: c.bp + r.bp, k: (c.k || 1) + 1, members: mem }
          cur = merged; continue }
        out.push(c) }
      cur = { ...r, k: 1, members: [r] }
    }
    if (cur) out.push(cur)
  }
  return out
}
// 片の中の座標区間 [xa, xb) → 画面の px（合意座標は X()、各行の並びは片の中の比例。向きが逆なら鏡）
function pxInPiece(p: Piece, xa: number, xb: number, mode: string): [number, number] {
  if (mode === 'coord') { const a = X(xa), b = X(xb); return [Math.min(a, b), Math.max(a, b)] }
  const fa = fracOf(p, xa), fb = fracOf(p, xb); const L = p.px1 - p.px0
  const a = p.fwd ? p.px0 + fa * L : p.px0 + (1 - fb) * L, b = p.fwd ? p.px0 + fb * L : p.px0 + (1 - fa) * L; return [Math.min(a, b), Math.max(a, b)]
}
// ブロックの段の切れ目: 錨の列の pres が 0 の列が 20 列以上続く所（＝その株が持たない配列、欠失）を白く抜く。通過は J（2,000 錨）未満の跳びでは切れないので、片の色だけでは欠失が見えない
function drawGaps(cr: ColRow, p: Piece, px0: number, px1: number, yy: number, hh: number, mode: string, others?: ColRow[]) {
  const C = cols!; const Wc = C.x1 - C.x0 + 1
  const c0 = Math.max(0, Math.floor((p.c0 - C.x0) * C.ncol / Wc)), c1 = Math.min(C.ncol - 1, Math.floor((p.c1 - C.x0) * C.ncol / Wc))
  let run0 = -1
  for (let c = c0; c <= c1 + 1; c++) { const zero = c <= c1 && cr.pres[c] === 0 && C.nanch[c] > 0 && !(others && others.some(o => o.pres[c] > 0))   // 片の中で錨を 1 つも持たない列（cls 255 ＝その列に掛からない、も欠失）
    if (zero) { if (run0 < 0) run0 = c; continue }
    if (run0 >= 0) { const n = c - run0; if (n >= 20) { const xa = Math.max(p.c0, C.x0 + run0 * Wc / C.ncol), xb = Math.min(p.c1 + 1, C.x0 + c * Wc / C.ncol); const [pa, pb] = pxInPiece(p, xa, xb, mode); const a = Math.max(px0, pa), b = Math.min(px1, pb); if (b > a) { g.fillStyle = '#fff'; g.fillRect(a, yy + 1, b - a, hh - 2); g.strokeStyle = 'rgba(192,57,43,.8)'; g.lineWidth = 1; g.setLineDash([2, 2]); g.strokeRect(a + .5, yy + 1.5, Math.max(1, b - a - 1), hh - 3); g.setLineDash([]) } } run0 = -1 }
  }
}
// 錨の列のセル: 片（ブロック × 通過）の座標区間に掛かる列を、合意座標モードは X()、各行の並びは片の中の比例で置く。濃さ＝錨の有無、色＝アレル番号、上辺の黒＝挿入 bp（対数）
// 粗い段（1 列が 20 錨超）では、少数派の色をアレル番号でなく「そのアレルを持つ行の割合」で塗る（橙＝多くが持つ少数派 → 赤＝稀）。細かい段では同じ色＝同じ配列
// 共有の大きさ: 2 行だけ（対）は淡い橙、多くの行が共有する少数派ほど濃い赤（対数。ヒトの数 kb の列は対の共有だらけなので、線形だと真っ赤になる）
// 11-22: 用語の整理。アレル＝列（区間）の中でその行が通るノードの並び。多数派アレル＝最も多くの行が持つもの、少数派アレル＝それ以外（この株だけのものも含む）。
//   挿入＝錨でない配列の bp が、その列の多数派アレルの行より長い分（アレルの別とは独立の長さの指標。以前は錨でない配列の bp そのもので、多数派にも黒が付いていた）
function majInsOf(C: Cols): Uint16Array { const out = new Uint16Array(C.ncol); const v: number[] = []
  for (let c = 0; c < C.ncol; c++) { v.length = 0; for (const r of C.rows) if (r.cls[c] === 0) v.push(r.ins[c]); if (v.length) { v.sort((a, b) => a - b); out[c] = v[v.length >> 1] } } return out }
const insOver = (C: Cols, cr: ColRow, c: number) => Math.max(0, cr.ins[c] - (C.majIns ? C.majIns[c] : 0))
/** 列 c で行 cr と同じアレルを持つ行の数 */
function alleleCount(C: Cols, cr: ColRow, c: number): number { const k = cr.cls[c]; let n = 0; for (const o of C.rows) if (o.cls[c] === k) n++; return n }
const SOLO_COL = '#d3d7db'   // 粗い列で「この株だけのアレル」（11-22: ほぼ白の #f4f4f4 だと「錨なし」の白と見分けられなかった）
const shareColor = (cnt: number, nrow: number) => { const t = Math.log(Math.max(2, cnt)) / Math.log(Math.max(3, nrow)); return `hsl(${Math.round(30 - 30 * t)}, 85%, ${Math.round(80 - 35 * t)}%)` }
function drawCells(cr: ColRow, p: Piece, px0: number, px1: number, yy: number, hh: number, mode: string) {
  const C = cols!; const Wc = C.x1 - C.x0 + 1; const coarse = Wc / C.ncol > 20
  const c0 = Math.max(0, Math.floor((p.c0 - C.x0) * C.ncol / Wc)), c1 = Math.min(C.ncol - 1, Math.floor((p.c1 - C.x0) * C.ncol / Wc))
  for (let c = c0; c <= c1; c++) {
    const k = cr.cls[c]; if (k === 255) continue
    const xa = Math.max(p.c0, C.x0 + c * Wc / C.ncol), xb = Math.min(p.c1 + 1, C.x0 + (c + 1) * Wc / C.ncol); if (xb <= xa) continue
    let pa: number, pb: number
    if (mode === 'coord') { pa = X(xa); pb = X(xb) }
    else { const fa = fracOf(p, xa), fb = fracOf(p, xb); const L = p.px1 - p.px0; if (p.fwd) { pa = p.px0 + fa * L; pb = p.px0 + fb * L } else { pa = p.px0 + (1 - fb) * L; pb = p.px0 + (1 - fa) * L } }
    const a = Math.max(px0, Math.min(pa, pb)), b = Math.min(px1, Math.max(pa, pb)); if (b < a) continue; const wc = Math.max(1, b - a)
    // 粗い段: 多数派＝灰、この行だけのアレル＝ごく薄い灰（ヒトの数 kb の列は全行が別アレルになり、番号の色では真っ赤になる）、2 行以上が共有する少数派＝持つ行の割合の色
    let fill = k === 0 ? `hsl(${hue(p.blk)}, 45%, 78%)` : CLS_COL[Math.min(k, CLS_COL.length - 1)]   // 多数派＝ブロックの色の淡色（10-27: 灰だとブロックの順が読めなかった）
    if (k > 0 && coarse && cr.frq.length) { const nr = Math.max(1, C.nrow[c]); const cnt = Math.round(cr.frq[c] / 255 * nr); fill = cnt <= 1 ? SOLO_COL : shareColor(cnt, nr) }
    g.globalAlpha = 0.3 + 0.7 * (cr.pres[c] / 255); g.fillStyle = fill; g.fillRect(a, yy, wc, hh); g.globalAlpha = 1
    const ins = insOver(C, cr, c); if (ins > 0) { const ih = Math.min(hh, 1 + 1.5 * Math.log10(1 + ins)); g.fillStyle = 'rgba(20,20,20,.85)'; g.fillRect(a, yy, wc, ih) }
  }
}
// ---- 操作 ----
let drag: [number, number] | null = null; let sel: [number, number] | null = null
let bDrag: { x: number; sx: number; moved: boolean } | null = null
function branchAt(x: number, y: number): typeof treeHits[number] | null { if (!root || !isTree() || x >= TREEW || y < TOP) return null
  let best: typeof treeHits[number] | null = null; for (const t of treeHits) { if (y < t.y0 - 3 || y > t.y1 + 3 || Math.abs(t.x - x) > 5) continue; if (!best || Math.abs(t.x - x) < Math.abs(best.x - x)) best = t } return best }
const triAt = (x: number, y: number) => x >= TREEW || y < TOP ? null : triHits.find(t => x >= t.x - 4 && Math.abs(y - t.y) <= 6) ?? null
const rowBtnAt = (x: number, y: number) => rowBtns.find(b => x >= b.x0 && x <= b.x1 && y >= b.y0 && y <= b.y1) ?? null
/** 三角・+n のクリック＝その枝を 1 段開く（Shift で全部）、× ＝抜き出しをやめる */
function foldClick(e: MouseEvent): boolean { const b = rowBtnAt(e.offsetX, oy(e)); if (b?.kind === 'unpull') { unpull(b.hid); return true }
  const c = b ? cladeOf.get(b.hid) : triAt(e.offsetX, oy(e))?.c; if (!c) return false; foldHide(); foldOpen(c, e.shiftKey); return true }
function unpull(hid: number) { applyFold(() => { pulled.delete(hid) }, onlyAttr() || onlySel()) }
const foldBand = document.createElement('div'); foldBand.className = 'tv-foldband'; $('wrap').append(foldBand); let foldHov: Clade | null = null
function foldHide() { if (!foldHov) return; foldHov = null; foldBand.style.display = 'none' }
$('wrap').addEventListener('mouseleave', foldHide); $('wrap').addEventListener('scroll', foldHide, { passive: true })
/** 木の上のホバー: 枝の範囲を塗り、− を出す。説明の文を返す */
function treeHoverTip(e: MouseEvent): string { const x = e.offsetX, y = oy(e)
  { const b = rowBtnAt(x, y); if (b) { foldHide(); if (b.kind === 'unpull') return '×: 抜き出しをやめる（元のまとまりへ戻す）'; const gm = groupOf.get(b.hid) || []; return `${gm.length} 株のまとまり${apartOf(b.hid) ? `（${apartOf(b.hid)}）` : ''}\nクリック: この枝を 1 段開く　Shift＋クリック: 全部開く　右クリック: メニュー` } }
  if (x >= TREEW) { foldHide(); return '' }
  const t = triAt(x, y); if (t) { foldHide(); const gm = groupOf.get(t.hid) || []; const nm = gm.slice(0, 8).map(h => root!.haps[h].hap).join(', ') + (gm.length > 8 ? ` ほか ${gm.length - 8}` : ''); return `畳んだ枝 ${gm.length} 株${apartOf(t.hid) ? `（${apartOf(t.hid)}）` : ''}: ${nm}\nクリック: 1 段開く　Shift＋クリック: 全部開く　右クリック: メニュー（まとめて選ぶなど）` }
  const b = branchAt(x, y); if (!b) { foldHide(); return '' }
  if (foldHov !== b.c) { foldHov = b.c; foldBand.style.display = 'block'; foldBand.style.left = b.x + 'px'; foldBand.style.width = (LAB - b.x) + 'px'; foldBand.style.top = b.e0 + 'px'; foldBand.style.height = Math.max(2, b.e1 - b.e0) + 'px' }
  return `枝 ${cladeHids(b.c).size} 株\nクリック: 畳む（もう一度のクリックで戻る）　右クリック: メニュー（まとめて選ぶなど）` }
/** 樹形図の中のクリック: 枝の線＝畳む。線・三角を外したクリックは何もしない（12-17: 以前は枝の線で下の株を全部、外すとその行の株を選んでいて、開くつもりのクリックで大量のリボンが出た。まとめて選ぶのは右クリックのメニューから） */
function treeClick(e: MouseEvent): boolean {
  if (!root || !isTree() || e.offsetX >= TREEW || oy(e) < TOP || oy(e) > rowsBottom() || !treeHits.length) return false
  const b = branchAt(e.offsetX, oy(e)); if (b) { foldHide(); tip.style.display = 'none'; foldClose(b.c) } return true
}
// 枝の右クリックのメニュー。株数を見てから選べるように、まとめて選ぶ・外すはここだけに置く
const foldMenu = document.createElement('div'); foldMenu.className = 'ui-menu tv-foldmenu'; foldMenu.style.display = 'none'; $('wrap').append(foldMenu)
const foldMenuHide = () => { foldMenu.style.display = 'none' }
function foldMenuShow(e: MouseEvent, c: Clade, hids: number[], folded: boolean) {
  const haps = hids.map(h => root!.haps[h].hap), n = haps.length, on = haps.filter(h => markOf(h)).length, total = selStore.names().length
  foldMenu.replaceChildren(); const t = document.createElement('div'); t.className = 'ui-menu-title'; t.textContent = `枝 ${n} 株（選んだ株 ${on}）`; foldMenu.append(t)
  const add = (id: string, label: string, fn: () => void, title = '') => { const b = document.createElement('button'); b.className = 'ui-menu-item'; b.dataset.act = id; b.textContent = label; b.title = title; b.addEventListener('click', () => { foldMenuHide(); fn() }); foldMenu.append(b) }
  if (folded) add('open', '1 段開く', () => foldOpen(c, false)); else add('close', '畳む', () => foldClose(c))
  add('all', '下まで全部開く', () => foldOpen(c, true))
  const sep = document.createElement('div'); sep.className = 'ui-menu-sep'; foldMenu.append(sep)
  if (on < n) add('sel', `この枝の ${n} 株を選ぶ`, () => selStore.setMany(haps, true), 'グラフに選んだ株のリボンが出る')
  if (on) add('unsel', `この枝の ${on} 株の選択を外す`, () => selStore.setMany(haps, false))
  if (total > on || on < n) add('only', `この枝の ${n} 株だけを選ぶ`, () => selStore.replace(haps), '今の選択はこの枝の株に置き換わる')
  foldMenu.style.display = 'flex'; const r = foldMenu.getBoundingClientRect(); foldMenu.style.left = Math.max(4, Math.min(e.clientX + 2, innerWidth - r.width - 4)) + 'px'; foldMenu.style.top = Math.max(4, Math.min(e.clientY + 2, innerHeight - r.height - 4)) + 'px' }
foldMenu.addEventListener('mousedown', e => e.stopPropagation()); foldMenu.addEventListener('contextmenu', e => e.preventDefault())
document.addEventListener('mousedown', e => { if (!foldMenu.contains(e.target as Node)) foldMenuHide() }, true)
document.addEventListener('keydown', e => { if (e.key === 'Escape' && foldMenu.style.display !== 'none') { e.stopPropagation(); foldMenuHide() } }, true)
$('wrap').addEventListener('wheel', foldMenuHide, { passive: true })
// 上段のブロックを画面の x から引く（11-05）: 各行の並びでは上段のブロックを行の列の位置（rowColPx）に描くので、合意座標の xOfPx で引くと
// 左のブロックの情報が出ていた（ホバーの原子・bp、ダブルクリックで開く範囲）
function topBlockAt(px: number): number {
  if (($('mode') as HTMLSelectElement).value === 'rows' && rowColPx && rowColPx.length === blocks.length + 1) {
    if (px < rowColPx[0] || px > rowColPx[blocks.length]) return -1
    let lo = 0, hi = blocks.length - 1; while (lo < hi) { const m = (lo + hi + 1) >> 1; if (rowColPx[m] <= px) lo = m; else hi = m - 1 } return lo
  }
  return blockAt(xOfPx(px))
}
// 11-25（段階 2）: 株の行の上で Shift＋ドラッグ → その株の区間（どの段でも同じ。ふつうのドラッグは各段の今の意味のまま）。
//   Blocks・Anchors: 合意座標の範囲（xOfPx）とドラッグを始めた通過の行 → /api/trav/interval?mode=x。Nodes・Bases: 両端の列の葉のノード → mode=nodes
let ivDrag: { hid: number; k: number; px0: number; px1: number; mi: number } | null = null
const ivBand = document.createElement('div'); ivBand.style.cssText = 'position:absolute;display:none;pointer-events:none;background:rgba(240,140,0,.25);border:1px solid #f08c00;z-index:4'; $('wrap').appendChild(ivBand)
function ivBandDraw() { if (!ivDrag) { ivBand.style.display = 'none'; return } const a = Math.min(ivDrag.px0, ivDrag.px1), b = Math.max(ivDrag.px0, ivDrag.px1)
  ivBand.style.display = 'block'; ivBand.style.left = a + 'px'; ivBand.style.width = Math.max(1, b - a) + 'px'; ivBand.style.top = rowTop[ivDrag.k] + 'px'; ivBand.style.height = rowHgt[ivDrag.k] + 'px' }
function nodeAtCol(B: BaseState, mi: number, ci: number, step: number): string | null {
  const sq = B.rows[mi]?.seq || ''; for (let c = ci, n = 0; c >= 0 && c < B.cols.length && n < 5000; c += step, n++) { const col = B.cols[c]; const ch = sq[c]; if (col.kind === 'base' && ch && ch !== '-' && ch !== '.' && ch !== '~' && col.nodes.length === 1 && /^n\d+$/.test(col.nodes[0])) return col.nodes[0] }
  return null }
async function ivDragEnd() {
  const d = ivDrag; ivDrag = null; ivBandDraw(); if (!d || !root) return
  if (Math.abs(d.px1 - d.px0) < 5) return
  const hap = root.haps[d.hid].hap; const a = Math.min(d.px0, d.px1), b = Math.max(d.px0, d.px1)
  const q = new URLSearchParams({ db, hap }); let extra: IvExt | null = null
  if (base) { const B = base; const ka = baseItemAt(a - LAB + B.sx), kb = baseItemAt(b - LAB + B.sx); if (ka == null || kb == null || d.mi < 0) { $('info').textContent = '株の区間: 列の上でドラッグする'; return }
    const ia = B.items[ka], ib = B.items[kb]; const c0 = ia.kind === 'col' ? ia.ci : ia.ci0, c1 = ib.kind === 'col' ? ib.ci : ib.ci1
    const na = nodeAtCol(B, d.mi, c0, 1), nb = nodeAtCol(B, d.mi, c1, -1); if (!na || !nb) { $('info').textContent = '株の区間: この行の両端に葉のノードが無い'; return }
    q.set('mode', 'nodes'); q.set('a', na); q.set('b', nb); const vcf = baseVcfFor(d.mi, c0, c1); if (vcf) extra = { vcf } }
  else { q.set('mode', 'x'); q.set('x0', String(Math.floor(xOfPx(a)))); q.set('x1', String(Math.ceil(xOfPx(b))))
    const inR = ($('mode') as HTMLSelectElement).value === 'rows'; const tr = inR ? (lastPieces.get(d.hid) || []).find(p => Math.min(p.px0, p.px1) <= d.px0 && Math.max(p.px0, p.px1) >= d.px0)?.tr : (mrowsByHap.get(d.hid) || []).find(r => r.x0 <= xOfPx(d.px0) && r.x1 >= xOfPx(d.px0))
    const t1 = tr && !tr.pn && tr.members ? tr.members.find(m => m.x0 <= xOfPx(d.px0) && m.x1 >= xOfPx(d.px0)) ?? tr.members[0] : tr; if (t1) q.set('row', String(t1.id)) }
  $('info').textContent = `株の区間を決めている… ${hap}`
  try { const j = await (await fetchT('/api/trav/interval?' + q)).json(); const c = j.cands?.[0]
    if (!c) { $('info').textContent = `株の区間: ${(j.notes || []).join(' ') || '候補が無い'}`; return }
    if (extra) ivExt.set(ivKey(c.path, c.start, c.end), extra)
    selStore.setFocus({ kind: 'interval', hap: c.hap, path: c.path, start: c.start, end: c.end, pid: c.pid, t0: c.t0, t1: c.t1, x0: c.x0, x1: c.x1, dir: c.dir, origin: 'linear', note: [base ? `${RUNG_NAME[curRung()]} レベルの Shift＋ドラッグ` : `${RUNG_NAME[curRung()]} レベルの Shift＋ドラッグ`, c.exact ? '' : '端は近似', j.cands.length > 1 ? `候補 ${j.cands.length}（最初のもの）` : ''].filter(Boolean).join('・') })
    $('info').textContent = `株の区間: ${c.hap} ${c.path} ${(c.start + 1).toLocaleString()}–${c.end.toLocaleString()}` } catch (err) { $('info').textContent = '株の区間: ' + String(err) }
}
cv.addEventListener('mousedown', e => {
  if (e.button === 0 && e.shiftKey && root && e.offsetX >= LAB && oy(e) >= TOP) {   // 株の区間の Shift＋ドラッグ（どの段でも最初に見る）
    const k = rowAt(oy(e)); const ln = base ? base.lines[k] : null; const hid = k < 0 ? -1 : base ? (ln && !ln.cov && !(base.rows[ln.mi] as any)?.read ? ln.hid : -1) : rowHids[k] ?? -1
    if (hid >= 0) { e.preventDefault(); e.stopImmediatePropagation(); ivDrag = { hid, k, px0: e.offsetX, px1: e.offsetX, mi: ln ? ln.mi : -1 }; ivBandDraw(); return }
  }
  if (e.button !== 0) return   // 右クリック（固定）・中クリックでパスを選ばない
  if (root && redMarkAt(e.offsetX, oy(e))) return   // 11-27: 行頭の紫の印は押しても何もしない（株の選択も変えない）
  if (foldClick(e)) return
  if (treeClick(e)) return
  if (base) {   // 塩基の段: 上段のドラッグ＝その範囲を画面幅に、行のドラッグ＝横に動かす、行ラベル＝主画面のパス群の選択
    if (oy(e) > rowsBottom()) { if (focusRead) clearFocusRead(); selStore.clearFocus(); return }   // 行の無い所のクリックでリードの強調と、いま調べているもの を外す（11-25）
    { const m = baseLofMarkAt(e.offsetX, oy(e)); if (m) { const t = baseLofNext(base, m.mi); if (t) $('info').textContent = t; return } }   // 11-28: 行頭の「!」＝原因のノードへ寄せる（株の選択は変えない）
    if (e.offsetX < LAB) { if (root && e.offsetX >= TREEW && oy(e) >= TOP) { const k = rowAt(oy(e)); if (k >= 0 && k < base.lines.length && base.lines[k].hid >= 0) selStore.toggle(root.haps[base.lines[k].hid].hap); else if (focusRead && (k < 0 || k >= base.lines.length)) clearFocusRead() } return }
    if (oy(e) < TOP) { drag = [e.offsetX, e.offsetX]; return }
    bDrag = { x: e.offsetX, sx: base.sx, moved: false }; return
  }
  const inRows = ($('mode') as HTMLSelectElement).value === 'rows'
  if (e.offsetX > LAB && oy(e) < TOP) { drag = [e.offsetX, e.offsetX]; return }   // 範囲指定はスケールバー（上段）で始めたときだけ（10-27）
  void inRows
  if (root && e.offsetX >= TREEW && e.offsetX < LAB && oy(e) >= TOP) { const k = rowAt(oy(e)); if (k >= 0 && k < rowHids.length) selStore.toggle(root.haps[rowHids[k]].hap) }   // 行ラベル → 選んだ株の切り替え（11-25: ストアに直接）
  if (root && e.offsetX >= TREEW && oy(e) > rowsBottom()) { selStore.clearFocus(); return }   // 行の無い所のクリック → いま調べているもの を外す（11-25）

  { const ih = root && e.offsetX >= LAB ? insHitAt(e.offsetX, oy(e)) : null; if (ih) { const pn = rows.find(r => r.pid === ih.pid)?.pn ?? ''   // 11-25: 挿入の札 → その挿入を株の区間として Inspector に
      ivExt.set(ivKey(pn, ih.cs, ih.ce), insExt(ih)); selStore.setFocus({ kind: 'interval', hap: root!.haps[ih.hid]?.hap ?? '', path: pn, start: ih.cs, end: ih.ce, pid: ih.pid, x0: ih.x0, x1: ih.x1, origin: 'insertion', note: insLabel(ih, extResults.get('ins:' + ih.id)) || '挿入' }); return } }
  if (root && e.offsetX >= LAB && oy(e) >= TOP) {   // 片 → その通過を株の区間として調べる（11-25、設計 §10 問い 1 の答え）。道筋のパネルは inspector の「道筋を見る」から開く
    const k = rowAt(oy(e)); if (k >= 0 && k < rowHids.length) { const hid = rowHids[k]; const inR = ($('mode') as HTMLSelectElement).value === 'rows'; const x = xOfPx(e.offsetX)
      const r0 = inR ? (lastPieces.get(hid) || []).find(p => Math.min(p.px0, p.px1) <= e.offsetX && Math.max(p.px0, p.px1) >= e.offsetX)?.tr : (mrowsByHap.get(hid) || []).find(r => r.hid === hid && r.x0 <= x && r.x1 >= x)
      const r = r0 && !r0.pn && r0.members ? (r0.members.find(m => m.pn && m.x0 <= x && m.x1 >= x) ?? r0.members.find(m => m.pn)) : r0
      if (r && r.pn) { muteHoverKey = lastHoverNodes; muteAt = [e.offsetX, oy(e)]; sendHover(null)
        const cs = r.cs ?? 0, ce = r.ce ?? (cs + r.bp)
        selStore.setFocus({ kind: 'interval', hap: root.haps[hid].hap, path: r.pn, start: cs, end: ce, pid: r.pid, t0: r.i0, t1: r.i1, x0: r.x0, x1: r.x1, dir: r.dir, origin: 'linear' }) } }
  }
})
// 11-27: 行頭の紫の印のツールチップ。何が隠れているか（コンティグ・長さ・合意座標と参照の位置）と、見る方法（Tracks › Hidden copies）。
//   印を押しても何も切り替えない（チェックを黙って変えると戻し方が分からなくなる、というユーザの判断）
function redundTip(hid: number): string {
  const r = redund.get(hid); if (!r || !root) return ''
  const v0 = Math.floor(view[0]), v1 = Math.ceil(view[1]); const cl = (x: number) => Math.max(v0, Math.min(v1, x))
  const out = [`${root.haps[hid].hap}: 行にしていないコンティグがこの範囲に ${r.n} 本`, '  同じ株の別のコンティグとほぼ同じ所を通るため、行にはしていない']
  for (const it of r.items) {
    const nm = contigOf(it.path) || it.path; const cs = it.c0 != null && it.c1 != null ? `コンティグ上 ${fmtbp(it.c0)}–${fmtbp(it.c1)}` : ''
    const a = cl(it.x0), b = cl(it.x1); const ra = refPos(a), rb = refPos(b); const part = a !== it.x0 || b !== it.x1
    out.push(`  ${nm}（${fmtbp(it.bp)}）${cs ? ': ' + cs : ''}${it.dir === -1 ? '（逆向き）' : ''}`)
    out.push(`    横軸 ${fmtbp(bpOfX(it.x0))}–${fmtbp(bpOfX(it.x1 + 1))}${ra ? `・参照 ${ra}${rb && rb !== ra ? ` 〜 ${refAt(a)?.name === refAt(b)?.name ? fmtbp(refBpAt(b) ?? 0) : rb}` : ''}${part ? '（範囲内の部分）' : ''}` : ''}`)
  }
  if (r.n > r.items.length) out.push(`  ほか ${r.n - r.items.length} 本`)
  out.push(($('showdup') as HTMLInputElement).checked ? 'Tracks › Hidden copies がオン: Consensus の並びで、行の下の紫の破線がその区間' : 'Tracks › Hidden copies をオンにすると、Consensus の並びで行の下に紫の破線で出る')
  return out.join('\n')
}
// 12-11: 範囲の長さ（行のツールチップ）。今の表示範囲の両端の間が、その株のコンティグで何 bp か（/api/trav/spanbp）と、参照との差。
//   閉路の無いグラフでは反復の回数の違い（LPA・AMY1 など）が通過の回数に出ず、区間の長さに出る。単位の長さでは割らない（参照の長さを並べる）。
//   ホバーで初めて引く（範囲ごとに 1 回）。届くまでは「調べている」と出し、届いたら同じ所のツールチップを出し直す
let spanC: { key: string; d: any | null } | null = null; let lastMoveEv: MouseEvent | null = null
let cvOver = false   // 12-18: カーソルが Linear の画布の上にあるか。外に出た後に届いた問い合わせの返事でホバーを出し直さない
function ensureSpan(): any | null {
  if (!root) return null
  const x0 = Math.floor(view[0]), x1 = Math.ceil(view[1]); const key = `${db}|${x0}-${x1}`
  if (!spanC || spanC.key !== key) { const c = { key, d: null as any }; spanC = c; lenMemo = null
    fetchT(`/api/trav/spanbp?db=${encodeURIComponent(db)}&x0=${x0}&x1=${x1}`).then(r => r.ok ? r.json() : { error: String(r.status) }).then(j => { c.d = j; if (spanC !== c) return; lenMemo = null
      if (($('order') as HTMLSelectElement).value === 'len') hapOrder = orderNow()
      if (cnvOn() || ($('order') as HTMLSelectElement).value === 'len') draw()
      if (cvOver && lastMoveEv && tip.style.display !== 'none') cv.dispatchEvent(new MouseEvent('mousemove', lastMoveEv)) }).catch(e => { c.d = { error: String(e) } }) }
  return spanC.d
}
// ---- 12-21: 座位の長さ（コピー数の違い）。閉路の無いグラフでは余分のコピーが同じノードを 2 回通らず、帯（.cnv）には出ない。
//   表示範囲の両端の間の、株ごとのコンティグの長さ（/api/trav/spanbp）を参照と比べ、長さの群（コピー数の段）と 1 段の長さ（単位）を推定する。
//   群: 長さを並べ、隣との差が max(2 kb, 3%) を越える所で切る。単位: 3 群以上で、各群の中心と参照の差が最小の差の整数倍（±15%）に揃うとき。
//   同じ人の 2 本（S#1・S#2）で、片方が短く（または N のギャップを含み）もう片方がほぼ同じだけ長い → 株の取り違え（相の割り当て・足場の誤り）の疑い（NA18944 の TNKS）。
type LenRow = { len: number | null; d: number | null; k: number | null; gap: number; cls: number; why?: string; swap?: number }
type LenInfo = { ref: number | null; refHid: number; by: Map<number, LenRow>; cls: { c: number; n: number }[]; unit: number | null; big: boolean }
let lenMemo: LenInfo | null = null
const LEN_MAX = 5e6   // 参照の長さがこれを越える範囲では行頭に出さない（染色体の全体などの長さの差は意味が薄い）
function lenInfo(): LenInfo | null {
  if (lenMemo) return lenMemo
  const d = spanC?.d; if (!d || d.error || !Array.isArray(d.haps) || !root) return null
  const refRow = d.refHid >= 0 ? d.haps.find((q: any) => q.hid === d.refHid) : null; const ref: number | null = refRow?.len ?? null
  const ls = (d.haps as any[]).filter(q => q.len != null).map(q => q.len as number).sort((a, b) => a - b)
  const base = ref ?? (ls.length ? ls[ls.length >> 1] : null)
  const cls: { c: number; n: number; v: number[] }[] = []
  for (const v of ls) { const c = cls[cls.length - 1]; if (c && v - c.v[c.v.length - 1] <= Math.max(2000, 0.03 * c.v[c.v.length - 1])) c.v.push(v); else cls.push({ c: 0, n: 0, v: [v] }) }
  for (const c of cls) { c.c = c.v[c.v.length >> 1]; c.n = c.v.length }
  let unit: number | null = null
  const nh = ls.length; const big = cls.filter(c => c.n >= Math.max(3, 0.05 * nh))   // 主な群（株の 5% 以上。AMY1 の 214 kb のような少数の中間の長さは単位の推定に使わない）
  if (base != null && big.length >= 3) { let u = Infinity; for (let i = 1; i < big.length; i++) u = Math.min(u, big[i].c - big[i - 1].c)
    if (u >= 1000 && big.every(c => { const r = (c.c - base) / u; return Math.abs(r - Math.round(r)) <= 0.15 })) unit = u }
  const by = new Map<number, LenRow>()
  for (const q of d.haps as any[]) { const len = q.len ?? null; const dd = len != null && base != null ? len - base : null
    const ci = len == null ? -1 : cls.findIndex(c => c.v.includes(len))
    const kf = unit && dd != null ? dd / unit : null; const k = kf != null && Math.abs(kf - Math.round(kf)) <= 0.15 ? Math.round(kf) : null
    by.set(q.hid, { len, d: dd, k, gap: q.gap || 0, cls: ci, why: q.why }) }
  // 同じ人の 2 本
  const sm = new Map<string, number[]>(); for (const hid of by.keys()) { const h = root.haps[hid]?.hap; if (!h) continue; const s = h.replace(/#[^#]*$/, ''); if (s === h) continue; const a = sm.get(s); if (a) a.push(hid); else sm.set(s, [hid]) }
  //   ★長さだけでは本物のコピー数の多型（AMY1 の 1 コピー＋5 コピーの人）と区別できない → 2 本とも珍しい長さ（群の株が 1% 以下）か、N のギャップがあるときだけ
  const th = Math.max(5000, 0.05 * (base ?? 0)); const rare = (r: LenRow) => r.cls >= 0 && cls[r.cls].n <= Math.max(2, 0.01 * nh)
  for (const hs of sm.values()) { if (hs.length !== 2) continue; const [a, b] = hs.map(h => by.get(h)!); if (a.d == null || b.d == null) continue
    const lo = a.d < b.d ? a : b, hi = a.d < b.d ? b : a
    if (lo.d! <= -th && hi.d! >= th && Math.abs(lo.d! + hi.d!) <= 0.25 * Math.max(-lo.d!, hi.d!) && ((rare(lo) && rare(hi)) || lo.gap >= 1000 || hi.gap >= 1000)) { a.swap = hs[1]; b.swap = hs[0] }
    // 片方が N の大きなギャップを含み、もう片方が長い場合も（N の長さが見積もりでなければ短くならない）
    else if (lo.gap >= th && hi.d! >= th) { a.swap = hs[1]; b.swap = hs[0] } }
  lenMemo = { ref, refHid: d.refHid, by, cls: cls.map(c => ({ c: c.c, n: c.n })), unit, big: (base ?? 0) > LEN_MAX }
  return lenMemo
}
/** 行頭の座位の長さの印（文字と色）。差が max(1 kb, 2%) 未満なら出さない */
function lenBadge(hid: number): { t: string; c: string } | null {
  const L = lenInfo(); if (!L || L.big) return null; const r = L.by.get(hid); if (!r) return null
  const out: string[] = []; let c = '#495057'
  if (r.d != null && hid !== L.refHid) { const base = L.ref ?? 0; if (Math.abs(r.d) >= Math.max(1000, 0.02 * base)) {
    out.push(`${r.d > 0 ? '+' : '−'}${fmtbp(Math.abs(r.d)).replace(' ', '')}${r.k ? `(${r.k > 0 ? '+' : '−'}${Math.abs(r.k)})` : ''}`); c = r.d > 0 ? '#1864ab' : '#495057' } }
  if (r.gap >= 1000) { out.push(`N ${fmtbp(r.gap).replace(' ', '')}`); c = '#c2410c' }
  if (r.swap != null) { out.push('⇄'); c = '#9c36b5' }
  return out.length ? { t: out.join(' '), c } : null
}
function lenSummary(): string | null {
  const L = lenInfo(); if (!L || L.big || L.cls.length < 2) return null
  const top = L.cls.filter(c => c.n >= 2).slice(0, 8)
  return `座位の長さ（表示範囲の両端の間）: ${top.map(c => `${fmtbp(c.c)} ${c.n} 株`).join(' / ')}${L.unit ? `。1 段 ≈ ${fmtbp(L.unit)}（長さが揃って増減する 1 単位。単位に含まれる遺伝子の数は注釈で確かめる）` : ''}`
}
function spanLine(hid: number): string | null {
  if (!root) return null
  const d = ensureSpan(); if (!d) return '  表示範囲の長さ: 調べている…'
  if (d.error || !Array.isArray(d.haps)) return null
  const h = d.haps.find((q: any) => q.hid === hid); if (!h) return null
  const ref = d.refHid >= 0 ? d.haps.find((q: any) => q.hid === d.refHid) : null; const refName = d.refHid >= 0 ? root.haps[d.refHid]?.hap.replace(/#0$/, '') : ''
  if (h.len == null) return `  表示範囲の長さ: 出せない（${h.why === 'left' ? 'コンティグが範囲の左端まで届かない' : h.why === 'right' ? 'コンティグが範囲の右端まで届かない' : h.why === 'budget' ? '調べる上限を越えた。範囲を狭める' : '両端が別のコンティグ'}）`
  const exact = h.exact ? '' : '（端は近似）'
  if (hid === d.refHid || !ref || ref.len == null) return `  表示範囲の長さ ${h.len.toLocaleString()} bp${hid === d.refHid ? '（参照）' : ref ? `（参照 ${refName} は${ref.why === 'left' || ref.why === 'right' ? '範囲の端まで届かない' : '測れない'}）` : ''}${exact}`
  const df = h.len - ref.len; const sg = df > 0 ? '+' : df < 0 ? '−' : '±'
  const L = lenInfo(); const r = L?.by.get(hid); const ex: string[] = []
  if (L?.unit && r?.k) ex.push(`    1 段 ≈ ${fmtbp(L.unit)} として ${r.k > 0 ? '+' : ''}${r.k} 段（増減の単位の数）`)
  if (h.gap) ex.push(`    この間に N のギャップ ${fmtbp(h.gap)}（コンティグがグラフに無い区間で分かれている）${Math.abs(df) <= 0.1 * Math.max(h.gap, 1) + 2000 ? '。長さが参照とほぼ同じ＝参照に合わせて長さを見積もったギャップ（組み上がらなかった区間。欠失ではない見込み）' : ''}`)
  if (r?.swap != null) { const o = L!.by.get(r.swap); ex.push(`    ⇄ 同じ人のもう一方 ${root.haps[r.swap]?.hap} は ${o?.d != null ? (o.d > 0 ? '+' : '−') + fmtbp(Math.abs(o.d)) : '?'}。片方が短く片方がほぼ同じだけ長く、どちらも珍しい長さ＝株の取り違え（足場・相の割り当ての誤り）の疑い。リードの深さが前後と同じなら取り違え`) }
  return `  表示範囲の長さ ${h.len.toLocaleString()} bp（参照 ${refName} ${ref.len.toLocaleString()} bp、差 ${sg}${fmtbp(Math.abs(df))}）${exact}${ex.length ? '\n' + ex.join('\n') : ''}`
}
cv.addEventListener('mousemove', e => {
  cvOver = true
  if (bDrag && base) { const dx = e.offsetX - bDrag.x; if (Math.abs(dx) > 2) bDrag.moved = true; base.sx = baseSnapSx(Math.max(0, Math.min(bDrag.sx - dx, Math.max(0, base.fullW - bodyPx() + 4)))); baseScrollDraw(); return }
  if (base) { baseHover(e); return }
  lastMoveEv = e
  if (drag) { drag[1] = e.offsetX; og.clearRect(0, winTop, ov.width, winH); og.fillStyle = 'rgba(52,152,219,.2)'; og.fillRect(Math.min(drag[0], drag[1]), winTop, Math.abs(drag[1] - drag[0]), winH); return }
  if (!root) return
  if (treadsHover(e)) return
  const k = rowAt(oy(e)); const x = xOfPx(e.offsetX)
  { const ih = insHitAt(e.offsetX, oy(e)); if (ih) { const hap = root.haps[ih.hid]?.hap ?? '?'; const pn = rows.find(r => r.pid === ih.pid)?.pn ?? ''
      tip.style.display = 'block'; placeNearSoon(tip, e.clientX, e.clientY); tip.textContent = insTooltip(ih, hap, contigOf(pn) || pn, insSources, extResults.get('ins:' + ih.id)).join('\n'); return } }
  if (oy(e) < TOP && e.offsetX >= LAB) {
    if (CNT && oy(e) >= TOP - CNT) { const t = l2Tip(e.offsetX); if (!t) { tip.style.display = 'none'; return } tip.style.display = 'block'; placeNearSoon(tip, e.clientX, e.clientY); tip.textContent = t; return }   // 12-14: コピー数の集計の帯
    if (ogroups.length && oy(e) >= TOP - CNT - 12 - ogTH && oy(e) < TOP - CNT - 12) {   // 見出しの遺伝子トラック
      const hits = ogHits.filter(h => h.pa <= e.offsetX && h.pb >= e.offsetX && (ogTH === OGH || (oy(e) >= h.ly - 1 && oy(e) < h.ly + h.lh))); if (!hits.length) { tip.style.display = 'none'; return }
      const H2 = root!.H; tip.style.display = 'block'; placeNearSoon(tip, e.clientX, e.clientY)
      tip.textContent = hits.slice(0, 4).map(({ o }) => { const mem = genes.filter(gn => gn.og === o.og); const names = [...new Set(mem.map(gn => gn.name || gn.locus).filter(Boolean))].slice(0, 4).join(' / '); const prod = mem.find(gn => gn.product)?.product || ''
        // 11-22: 1 行目に要点（何株が持つか・違う株の数）、2 行目以降に違う株の名前。座標・向き・遺伝子数は外した
        const P = o.pres; const hn = (hs: number[]) => hs.slice(0, 6).map(h => root!.haps[h].hap).join(', ') + (hs.length > 6 ? ` ほか ${hs.length - 6}` : '')
        const diff = P ? [P.n0 ? `無し ${P.n0}` : '', P.n2 ? `2 コピー以上 ${P.n2}` : '', P.part ? `一部だけ ${P.part}` : ''].filter(Boolean).join('・') : ''
        const out = [`遺伝子群 ${o.name || names}: ${P ? P.cover - P.n0 : o.nhap}/${P ? P.cover : H2} 株が持つ${diff ? `（${diff}）` : ''}${o.npseudo * 2 > o.n ? '・擬似が多数' : ''}`]
        if (prod) out.push(`  ${prod.length > 60 ? prod.slice(0, 60) + '…' : prod}`)
        if (P && P.absent.length) out.push(`  無し: ${hn(P.absent)}`); if (P && P.multi.length) out.push(`  2 コピー以上: ${hn(P.multi)}`); if (P && P.partial.length) out.push(`  一部だけ: ${hn(P.partial)}`)
        if (o.para) out.push(`  別の座位の遺伝子を含む: ${o.para.join(', ')}`)
        return out.join('\n') }).join('\n')
      return
    }
    const b = blocks[topBlockAt(e.offsetX)]; if (!b) { tip.style.display = 'none'; return }
    const multi: string[] = []; for (let a = b.a0; a <= b.a1; a++) { const st = atomStats[a]; if (!st || st.tangled) continue; for (const [h, n] of Object.entries(st.counts)) if (n >= 2) multi.push(`${root!.haps[Number(h)].hap} ×${n}`) }
    tip.style.display = 'block'; placeNearSoon(tip, e.clientX, e.clientY)
    { // 11-22: 1 行目に要点（何株が通るか・もつれ）、2 行目に長さと参照の位置、3 行目以降に 2 回以上通る株
      const miss = root.H - b.nhap; const uniq = [...new Set(multi)]; const dh = [...new Set(dups.filter(d => d.x1 >= b.x0 && d.x0 <= b.x1).map(d => root!.haps[d.hid].hap))]
      const out = [`ブロック ${b.id + 1}/${blocks.length}: ${b.nhap}/${root.H} 株が通る${miss > 0 ? `（${miss} 株に無い）` : ''}${b.tangled ? '・もつれ（順序が一直線にならない）' : ''}`, `  ${fmtbp(b.bp)}${refPos(b.x0) ? `  ${refPos(b.x0)}〜` : ''}`]
      if (uniq.length) out.push(`  2 回以上: ${uniq.slice(0, 6).join(', ')}${uniq.length > 6 ? ` ほか ${uniq.length - 6}` : ''}`)
      if (dh.length) out.push(`  行に出ない 2 回目: ${dh.slice(0, 6).join(', ')}${dh.length > 6 ? ` ほか ${dh.length - 6}` : ''}`)
      tip.textContent = out.join('\n') }
    return
  }
  { const mh = redMarkAt(e.offsetX, oy(e)); if (mh) { tip.style.display = 'block'; placeNearSoon(tip, e.clientX, e.clientY); tip.textContent = redundTip(mh.hid); return } }
  if (k >= 0 && k < rowHids.length && e.offsetX > TREEW && e.offsetX < LAB - 2) { tip.style.display = 'block'; placeNearSoon(tip, e.clientX, e.clientY); tip.textContent = [ctgTip(rowHids[k]), ...focusTip(rowHids[k])].join('\n'); return }   // 12-17: 行頭＝コンティグと選んだ遺伝子
  if (k < 0 || k >= rowHids.length || e.offsetX < LAB) { tip.style.display = 'none'; return }
  { const t = ctgStripTip(rowHids[k], e.offsetX, oy(e)); if (t) { tip.style.display = 'block'; placeNearSoon(tip, e.clientX, e.clientY); tip.textContent = t; return } }   // 12-18
  { const h = gfHits.find(h => e.offsetX >= h.a - 2 && e.offsetX <= h.b + 2 && oy(e) >= h.y - 1 && oy(e) <= h.y + GLH); if (h) { const r = h.r; tip.style.display = 'block'; placeNearSoon(tip, e.clientX, e.clientY)
    tip.textContent = [`${root.haps[r.hid].hap}: ${r.f.name}`, r.s >= 0 ? `  ${r.ctg} ${fmtbp(r.s)}–${fmtbp(r.e)}（${fmtbp(r.e - r.s + 1)}）${r.ex ? '・冗長として行に出していないコンティグ' : ''}` : '', '  この遺伝子の配列は横軸の目印（錨）が少なく、ブロックとしては行に出ていない。コンティグ上の位置から置いている'].filter(Boolean).join('\n'); return } }
  const hid = rowHids[k]; const inRows = ($('mode') as HTMLSelectElement).value === 'rows'
  const laneAt = lastLaneOf && !inRows ? Math.max(0, Math.floor((oy(e) - rowTop[k] - 2) / (BLK + 1))) : -1   // 12-14: 展開した段の上ならその段の通過だけ
  const hit = (inRows ? (lastPieces.get(hid) || []).filter(p => Math.min(p.px0, p.px1) <= e.offsetX && Math.max(p.px0, p.px1) >= e.offsetX).map(p => p.tr).filter((v, i, a) => a.indexOf(v) === i) : (mrowsByHap.get(hid) || []).filter(r => r.hid === hid && r.x0 <= x && r.x1 >= x)).filter(r => laneAt < 0 || laneAt >= (lastNLane.get(hid) || 1) || (lastLaneOf!.get(r) || 0) === laneAt)
  const rhit = inRows ? [] : reps.filter(r => r.hid === hid && r.x0 <= x && r.x1 >= x)
  const pxTol = (view[1] - view[0] + 1) / Math.max(1, bodyPx()) * 2   // 狭い印にも乗れるように 2 px ぶん広げる
  const dhit = inRows || !($('showdup') as HTMLInputElement).checked ? [] : dups.filter(d => d.hid === hid && d.x0 - pxTol <= x && d.x1 + pxTol >= x)
  { const S = !inRows && summ ? summ.byHid.get(hid) : undefined; const c = S ? Math.floor((e.offsetX - LAB) * summ!.pxw / Math.max(1, wPx())) : -1; const f = S && c >= 0 && c < S.f.length ? S.f[c] : 0
    if (!hit.length && f & (SF.COV | SF.SPARSE)) { const ev: string[] = []; if (f & SF.INV) ev.push('逆位を含む'); if (f & SF.DISP) ev.push('転座を含む'); if (f & SF.COMMON) ev.push('横軸の置き違いを含む'); if ((f & SF.SPARSE) && !(f & SF.COV)) ev.push('位置の定まらない片だけ'); if (f & SF.COPY) ev.push('コピーあり'); if (f & SF.REP) ev.push('反復あり')
      tip.style.display = 'block'; placeNearSoon(tip, e.clientX, e.clientY)
      tip.textContent = `${root.haps[hid].hap}: 画面で 1 画素に満たない通過がこの列にある${ev.length ? `（${ev.join('・')}）` : ''}\n広い範囲では細い通過をまとめて描いている。拡大すると 1 本ずつ見られる`; return } }
  if (!hit.length && !rhit.length && !dhit.length) { if (inRows) { tip.style.display = 'none'; return } tip.style.display = 'block'; placeNearSoon(tip, e.clientX, e.clientY); tip.textContent = `${root.haps[hid].hap}: ここを通らない（欠失か、コンティグの切れ目）`; return }
  tip.style.display = 'block'; placeNearSoon(tip, e.clientX, e.clientY)
  // 11-22: 1 行目＝その株のその場所で起きていること（逆位・転座・欠失・挿入・少数派アレル…）。2 行目以降に短い補足（コンティグ・遺伝子）。内部の番号（pid・トークン）は出さない
  let xx = x   // カーソルの座標（各行の並びでは片の中の比例から）
  if (inRows) { const p = (lastPieces.get(hid) || []).find(p => Math.min(p.px0, p.px1) <= e.offsetX && Math.max(p.px0, p.px1) >= e.offsetX); if (p) { const f = (e.offsetX - Math.min(p.px0, p.px1)) / Math.max(1, Math.abs(p.px1 - p.px0)); const ft = p.fwd ? f : 1 - f; let lo = p.c0, hi = p.c1 + 1; for (let it = 0; it < 30; it++) { const m = (lo + hi) / 2; if (fracOf(p, m) < ft) lo = m; else hi = m } xx = lo } }
  const anc = !!cols && wantCols(); const C = cols; let cAt = C ? Math.max(0, Math.min(C.ncol - 1, Math.floor((xx - C.x0) * C.ncol / (C.x1 - C.x0 + 1)))) : -1
  const coarse = !!C && (C.x1 - C.x0 + 1) / C.ncol > 20
  const what = (r: Trav): string[] => {   // その通過のカーソルの所の出来事（重い順）
    const ev: string[] = []; const pc = (lastPieces.get(hid) || []).find(p => p.tr === r && p.c0 <= xx && p.c1 + 1 >= xx) || (lastPieces.get(hid) || []).find(p => p.tr === r)
    if (pc?.sparse) ev.push(`横軸での位置が定まらない片（共有する株が少ない。錨 ${fmt(r.nanch)} 個が ${fmt(r.x1 - r.x0 + 1)} 列に散らばる）`)
    if (pc?.common) ev.push(pc.common[0] < 0 ? '横軸の置き違い（参照の位置では前後の通過と一続き。横軸の並びだけが離している）' : `横軸の置き違い（全株共通: この範囲を通る ${pc.common[1]} 株のうち ${pc.common[0]} 株が同じ片を同じ所に離して持つ。株のコンティグでは前後と一続き）`)
    if ((r as any).xp) ev.push('除外コンティグ（同じ株のほかのコンティグと 9 割以上を共有するので、展開しないときは行に出さない）')
    if (pc?.inv) ev.push('逆位（逆向きに通る）'); if (pc?.disp) ev.push('転座（離れた位置から来た片）'); if ((r.k || 1) >= 2) ev.push(`同じ場所を ${r.k} 回通る`)
    const cr = C && cAt >= 0 ? C.byId.get(r.id) : undefined
    if (cr && cr.cls[cAt] === 255) { for (let d = 1; d <= 3; d++) { if (cAt - d >= 0 && cr.cls[cAt - d] !== 255) { cAt = cAt - d; break } if (cAt + d < C!.ncol && cr.cls[cAt + d] !== 255) { cAt = cAt + d; break } } }   // 1 列が 1 座標の細かい列では列の間に空きがある: 近い列で
    if (cr && cr.cls[cAt] !== 255) {
      const pr = cr.pres[cAt] / 255, k = cr.cls[cAt], ins = cr.ins[cAt]
      if (pr === 0 && C!.nanch[cAt] > 0) ev.push('欠失（この列の錨が無い）')
      else if (anc) {
        if (pr < 0.9) ev.push(`一部欠失（錨 ${Math.round(100 * pr)}%）`)
        const io = insOver(C!, cr, cAt); if (io > 0) ev.push(`挿入 +${fmtbp(io)}（多数派より長い）`)
        if (k > 0) { const cnt = alleleCount(C!, cr, cAt); ev.push(cnt <= 1 ? '少数派アレル（この株だけ）' : `少数派アレル（${cnt}/${C!.nrow[cAt]} 株）`) }
      }
    }
    if (!ev.length) ev.push(anc && cr && cr.cls[cAt] === 0 ? '多数派アレル' : '横軸と同じ並び')
    return ev }
  // 11-23: まとめた片（同じ場所を k 回通る）は通過ごとに出す。以前は最初の通過の範囲に k 個の合計の bp を添えていた（GRCh38 で「12.29–12.35M（59.31Mbp）」）
  const ctg = (r: Trav) => { const one = (q: Trav) => { const nm = contigOf(q.pn || '') || q.pn || ''; return `${nm}${q.cs != null && q.ce != null ? ` ${fmtbp(q.cs)}–${fmtbp(q.ce)}` : ''}（${fmtbp(q.bp)}${q.dir < 0 ? '・逆向き' : ''}）` }
    const mem = r.members && r.members.length > 1 ? r.members.slice().sort((a, b) => a.i0 - b.i0) : null
    if (mem) return `  この片は ${mem.length} 個の通過をまとめたもの（横軸の範囲が重なる）:\n` + mem.slice(0, 4).map(q => '    ' + one(q)).join('\n') + (mem.length > 4 ? `\n    ほか ${mem.length - 4}` : '')
    if (!r.pn) return ''; return `  この通過 ${one(r)}` }
  const lines: string[] = []
  if (inRows) for (const bk of rowBreaks.get(hid) || []) if (Math.abs(e.offsetX - bk.px) <= 4) lines.push(`${root!.haps[hid].hap}: コンティグ内の不連続（参照の位置が離れた区間が隣に並ぶ） ${bk.text}`)
  for (const r of hit) { lines.push(`${root!.haps[r.hid].hap}: ${what(r).join('・')}`); const c = ctg(r); if (c) lines.push(c) }
  if (!hit.length) lines.push(`${root!.haps[hid].hap}`)
  for (const l of cnLine(hid, e.offsetX, oy(e), rowTop[k], rowHgt[k])) lines.push(l)   // 12-14: コピー数（帯の上なら内訳も）
  for (const r of rhit) lines.push(`  反復: この株で 2 回以上出る配列（${fmtbp(r.bp)}）`)
  for (const d of dhit) lines.push(d.kind === 'redund' ? `  行に出ない 2 回目: 冗長コンティグ ${contigOf(d.path) || d.path}（${fmtbp(d.bp)}）` : '  行に出ない 2 回目: 同じ株の 2 つの通過が重なる')
  if (genes.length && showGenes()) for (const gn of genes.filter(gn => gn.hid === hid && gn.x0 <= xx && gn.x1 >= xx).slice(0, 4)) {
    const lf = lof.get(gn.gid); const v = gn.vfx   // release-2612: 配列の違いの判定（varfx）があればそれを、無ければ以前の機能喪失の目安
    const lofTxt = v && v.a === 'lof' ? `  ★機能喪失: ${v.aty === 'fs' ? 'フレームシフト' : v.aty === 'start_lost' ? '開始喪失' : '終止獲得'}${v.b === 'ok' || v.b === 'exondiff' ? '（注釈の CDS は読み枠を保つ）' : ''}`
      : v && v.a === 'refdiff' ? '  ☆機能喪失の事象を 9 割以上の株が持つ'
      : v && v.a ? ''
      : lf && isLof(lf.st) ? `  ★機能喪失の目安: ${LOF_TEXT[lf.st]}` : lf && lf.st === 'refdiff' ? '  ☆参照と違うが 9 割以上の株が同じ' : ''
    lines.push(`  遺伝子 ${gn.name || gn.locus || ('#' + gn.gid)}${gn.pseudo ? '（擬似）' : geneKind(gn) === 'rna' ? '（RNA）' : ''}${lofTxt}${gn.proj != null ? '  ［参照から写した］' : ''}`)
    if (v && (v.a === 'lof' || v.a === 'refdiff')) for (const l of vfxLines(gn)) lines.push('  ' + l)   // 機能喪失の候補だけ事象の内訳を添える（varfx）
    else if (v && v.a === 'partial' && v.cut) for (const l of cutLines(gn)) lines.push('  ' + l) }   // 12-21: 一部が切れた写しは理由と、同じ遺伝子が切れている株の数
  { const sl = spanLine(hid); if (sl) lines.push(sl) }
  { const r0 = hit.find(r => r.pn ?? r.members?.find(m => m.pn)?.pn); if (r0) lines.push('  クリック: この通過を株の区間として右のパネルに') }
  tip.textContent = lines.join('\n')
})
const onWinUp = (e: MouseEvent) => {
  if (bDrag) { bDrag = null; return }
  if (!drag) return; const [a, b] = [Math.min(...drag), Math.max(...drag)]; drag = null; og.clearRect(0, winTop, ov.width, winH)
  { const r = cv.getBoundingClientRect(); const y = e.clientY - r.top + winTop, x = e.clientX - r.left; if (y < 0 || y >= TOP || x < LAB || x > r.width) return }   // スケールバーの外で離したら取り消し（10-27）
  if (b - a < 4 && !base && CNT) { const r = cv.getBoundingClientRect(); const y = e.clientY - r.top + winTop; if (y >= TOP - CNT && y < TOP && l2Go(a)) return }   // 12-14: コピー数の集計の帯のクリック
  if (b - a < 4) { if (base) { const k = baseItemAt(a - LAB + base.sx); if (k != null && base.items[k].kind === 'col') { const ci = (base.items[k] as any).ci as number; const i = base.sortCi.indexOf(ci); if (i >= 0) base.sortCi.splice(i, 1); else base.sortCi.push(ci); draw() } else if (k != null) { const it = base.items[k] as any; const ci = it.ci0 as number; const i = base.sortCi.indexOf(ci); if (i >= 0) base.sortCi.splice(i, 1); else base.sortCi.push(ci); draw() } } return }
  if (base) { const k0 = baseItemAt(a - LAB + base.sx), k1 = baseItemAt(b - LAB + base.sx); if (k0 == null || k1 == null) return; const i0 = base.items[k0].kind === 'col' ? (base.items[k0] as any).ci : (base.items[k0] as any).ci0, i1 = base.items[k1].kind === 'col' ? (base.items[k1] as any).ci : (base.items[k1] as any).ci1; baseZoomToCols(i0, i1); return }
  pushHist(); view = [xOfPx(a), xOfPx(b)]; sel = [a, b]; userMoved = true; draw(); loadRange() }; window.addEventListener('mouseup', onWinUp)
// 11-28（ui-fix、項目 3）: 行ラベル・木の欄（x < LAB）のダブルクリックは何もしない。以前は全体に戻していたため、株の名前を続けて押してリボンを付け外しすると
//   ダブルクリックと見なされ、Linear が全体表示に戻り（まとめの見え方も全体の木に変わる）、グラフ連動でグラフも全体に寄っていた
cv.addEventListener('dblclick', e => { if (!root || e.offsetX < LAB) return; if (base) { if (e.offsetX >= LAB) baseZoomStep(2, e.offsetX - LAB); return } userMoved = true; pushHist(); if (oy(e) < TOP && e.offsetX >= LAB) { const b = blocks[topBlockAt(e.offsetX)]; view = b ? [b.x0, b.x1] : [0, root.R - 1] } else view = [0, root.R - 1]; loadRange() })
// 見えている所だけの canvas（11-16）: 本体と重ね描きの canvas は全体の高さ fullH を持たず、画面の約 3 倍の窓 [winTop, winTop+winH) だけ。
//   上下の空き（tv_sp0/1）で全体の高さを保つのでスクロールの位置は全体の座標のまま。窓から出たら描き直す。マウスの y は oy(e)＝窓の中の y + winTop
//   固定域の画は、窓が先頭から外れたら見出し＋固定した株の写しの所だけを別の canvas（hc）に描いて写す
let winTop = 0, winH = 0, fullH = 0, curOff = 0, curY1 = 0, winRaf = 0, headPass = false, headOK = false
const hc = document.createElement('canvas')
const oy = (e: MouseEvent) => e.offsetY + winTop
let exportPass: { scale: number; png: HTMLCanvasElement | null; W: number; H: number } | null = null   // 図の書き出し（11-16）: 全行を 1 枚に
function surface(W: number, H: number) {
  if (exportPass) { const sc = exportPass.scale; exportPass.W = W; exportPass.H = H
    if (exportPass.png) { exportPass.png.width = Math.ceil(W * sc); exportPass.png.height = Math.ceil(H * sc) } else { (g as any).width = W; (g as any).height = H }
    g.setTransform(sc, 0, 0, sc, 0, 0); curOff = 0; curY1 = H; return }
  const dpr = devicePixelRatio
  if (headPass) { const hh = Math.max(1, Math.min(H, pinSec ? pinSec.y + pinSec.h : TOP)); hc.width = W * dpr; hc.height = Math.ceil(hh * dpr); g.setTransform(dpr, 0, 0, dpr, 0, 0); curOff = 0; curY1 = hh; return }
  const wrap = $('wrap'); const vh = wrap.clientHeight || 800; fullH = H
  winH = Math.min(H, Math.max(3 * vh, 1200), Math.floor(16000 / dpr))
  winTop = Math.max(0, Math.min(H - winH, Math.round(wrap.scrollTop - (winH - vh) / 2)))
  $('sp0').style.height = winTop + 'px'; $('sp1').style.height = (H - winTop - winH) + 'px'
  cv.width = W * dpr; cv.height = Math.ceil(winH * dpr); cv.style.width = W + 'px'; cv.style.height = winH + 'px'; g.setTransform(dpr, 0, 0, dpr, 0, -winTop * dpr); curOff = winTop; curY1 = winTop + winH
  ov.width = cv.width; ov.height = cv.height; ov.style.width = cv.style.width; ov.style.height = cv.style.height; ov.style.top = winTop + 'px'; og.setTransform(dpr, 0, 0, dpr, 0, -winTop * dpr)
}
function paintAll() {
  hoverSnaps.length = 0
  drawCore(); drawPinMarks(); headOK = false
  if (winTop <= 0 || !root || !(pinSec || hdrStrips.some(st => pinnedStrips.has(st.id)))) return
  const main = g; headPass = true; g = hc.getContext('2d')!
  try { drawCore(); drawPinMarks(); headOK = true } finally { g = main; headPass = false; curOff = winTop }
}
// 11-27（linear-speed）: 塩基・ノードの段のホバーの強調だけの描き直し。paintAll の 1 回ごとに、描いた canvas（本体 cv と固定域の hc）ごとに
//   「強調の直前の画の写し」と、その後に描く手順（post と drawPinMarks）を持つ。列が変わったら 写し → 強調 → post → drawPinMarks を同じ状態から描く
//   （全部を描き直したときと同じ画素。tools/hover_cost.mjs で比べる）。描いた後に範囲・幅・横の位置などが変わったら写しは使わず全部を描く
type HoverSnap = { B: BaseState; canvas: HTMLCanvasElement; snap: HTMLCanvasElement; tf: DOMMatrix; W: number; H: number; sx: number; curOff: number; curY1: number; head: boolean; hl: () => void; post: (() => void) | null }
const hoverSnaps: HoverSnap[] = []; const snapPool = new Map<HTMLCanvasElement, HTMLCanvasElement>()
// 12-15（linear-scroll）: 最後に全部を描いた塩基段の body（drawBaseCore の閉包）と、見出しの文字の幅（横に動かしても位置が変わらないので帯で描き直す）
let baseBodyLast: { B: BaseState; body: (vx0: number, vx1: number) => void; tf: DOMMatrix; W: number; H: number; Wb: number } | null = null
let baseHdrW = 0
function hoverSnapTake(B: BaseState, tf: DOMMatrix, W: number, H: number, hl: () => void) {
  const c = g.canvas as HTMLCanvasElement; if (!c.width || !c.height) return; let s = snapPool.get(c); if (!s) { s = document.createElement('canvas'); snapPool.set(c, s) }
  s.width = c.width; s.height = c.height; s.getContext('2d')!.drawImage(c, 0, 0)
  hoverSnaps.push({ B, canvas: c, snap: s, tf, W, H, sx: B.sx, curOff, curY1, head: headPass, hl, post: null })
}
function hoverSnapPost(post: () => void) { const S = hoverSnaps[hoverSnaps.length - 1]; if (S && S.canvas === g.canvas) S.post = post }
function baseHoverRepaint(): boolean {
  const B = base; if (!B || exportPass || !hoverSnaps.length) return false
  for (const S of hoverSnaps) if (S.B !== B || !S.post || S.sx !== B.sx || S.canvas.width !== S.snap.width || S.canvas.height !== S.snap.height) return false
  if (cv.parentElement!.clientWidth !== hoverSnaps[0].W || hoverSnaps.some(S => !S.head && S.curOff !== winTop)) return false
  const main = g, off = curOff, y1 = curY1, hp = headPass
  try {
    for (const S of hoverSnaps) {
      const c = S.canvas; c.width = c.width   // 状態（変換・切り抜き・色）を既定に戻して消す
      const ctx = c.getContext('2d')!; ctx.drawImage(S.snap, 0, 0); ctx.setTransform(S.tf); ctx.fillStyle = '#666'; ctx.font = '10px system-ui'   // drawBaseCore の強調の前の save の時点と同じ状態
      g = ctx; curOff = S.curOff; curY1 = S.curY1; headPass = S.head
      ctx.save(); ctx.beginPath(); ctx.rect(LAB, 0, S.W - LAB, S.H); ctx.clip(); ctx.translate(LAB - B.sx, 0); S.hl(); ctx.restore()
      S.post!(); drawPinMarks()
    }
  } finally { g = main; curOff = off; curY1 = y1; headPass = hp }
  paintPins(); return true
}
// 12-15（linear-scroll）: 塩基・ノードの段の横スクロール。以前は 1 回のホイール・ドラッグごとに全部を描き直していた
//   （MAPT 全体を 100 株で開いた Nodes で 1 回 0.4 s・fillRect 26 万回。CPU 4 倍で 1.6 s）。
//   ここでは、ホバー用の写し（強調の直前の画＝hoverSnaps）を横にずらし（同じ canvas への drawImage）、新しく見えた帯・右端の余白・
//   位置の動かない見出しの文字の帯だけを body で描き足してから、写しから本体を組む（baseHoverRepaint と同じ手順＝強調・ラベル・木・固定の印）。
//   帯の中は全部を描いたときと同じ手順で描く。ただし Skia の塗りは平行移動に対して厳密には不変でなく（座標の浮動小数点の丸め）、
//   ずらした所の斜めの縁（挿入の三角など）が色の値で 1〜十数だけ違うことがある（v2 の MAPT で 1 回 40 px ずらすと 360 万画素のうち 54 画素）。
//   そこで、動かしている間は描き足しで済ませ、止まって 200 ms たったら全部を描き直す（止まった画は全部を描いたものと画素が同じ）。
//   ずらす量が装置の画素の整数でないとき・半画面より大きいときは全部を描く。ホイールやドラッグは requestAnimationFrame で 1 フレーム 1 回にまとめる
let baseScrollRaf = 0, baseSettleTimer = 0
function baseScrollDraw() {
  if (baseScrollRaf) return
  baseScrollRaf = requestAnimationFrame(() => { baseScrollRaf = 0; const t0 = performance.now(); let ok = false; try { ok = baseScrollPaint() } catch { ok = false }
    if (baseSettleTimer) { clearTimeout(baseSettleTimer); baseSettleTimer = 0 }
    if (!ok) { draw(); return }
    pmark('lin:draw', t0); const B = base; baseSettleTimer = window.setTimeout(() => { baseSettleTimer = 0; if (base === B && !baseScrollRaf) draw() }, 200) })
}
// 横の位置を装置の画素に揃える（ずらして描けるように）
const baseSnapSx = (sx: number) => { const d = devicePixelRatio; return Math.round(sx * d) / d }
function baseScrollPaint(): boolean {
  const B = base, L = baseBodyLast; if (!B || !L || L.B !== B || exportPass || !cv.isConnected || hoverSnaps.length !== 1) return false
  const S = hoverSnaps[0]; if (S.B !== B || S.canvas !== cv || S.head || !S.post || S.snap.width !== cv.width || S.snap.height !== cv.height) return false
  const W = cv.parentElement!.clientWidth; if (W !== L.W || W !== S.W || S.curOff !== winTop || S.H !== L.H) return false
  const dpr = devicePixelRatio; if (S.tf.a !== dpr) return false
  baseLayout(L.Wb)   // 配置は前と同じ（作り直さない）。sx を端で止める
  const dx = S.sx - B.sx; const d = dx * dpr; const x0 = LAB * dpr
  if (Math.abs(d - Math.round(d)) > 1e-6 || Math.abs(dx) > L.Wb / 2 || !Number.isInteger(x0)) return false
  if (dx !== 0) {
    const sg = S.snap.getContext('2d')!; const di = Math.round(d), w = S.snap.width - x0, h = S.snap.height
    sg.save(); sg.setTransform(1, 0, 0, 1, 0, 0); sg.globalAlpha = 1; sg.globalCompositeOperation = 'source-over'   // 画は不透明（背景を塗ってある）
    if (di < 0) sg.drawImage(S.snap, x0 - di, 0, w + di, h, x0, 0, w + di, h); else sg.drawImage(S.snap, x0, 0, w - di, h, x0 + di, 0, w - di, h)
    sg.restore()
    // 描き足す帯（canvas の CSS 座標 [x0, x1) × [y0, y1)）: 新しく見えた所、右端（見える範囲の外の 4 px と、そこへずれ込んだ所）、見出しの文字
    const yA = winTop, yB = winTop + winH, Wb = L.Wb; const bands: [number, number, number, number][] = []
    if (dx < 0) bands.push([LAB + Wb + dx - 8, W, yA, yB]); else bands.push([LAB, LAB + dx + 8, yA, yB], [LAB + Wb - 8, W, yA, yB])
    if (baseHdrW > 0) { const ty = TOP - CNT - 2; bands.push([LAB, Math.min(W, LAB + 2 + baseHdrW + 4), ty - 14, ty + 6]) }
    if (dx < 0 && [...baseVep.keys()].some(mi => B.rows[mi])) bands.push([LAB, LAB + 120, yA, yB])   // VEP の文字は印より右へはみ出す。印が左端から外れると全部を描いたときは文字ごと出ないので、左端も描き直す
    const main = g, off = curOff, y1 = curY1
    try {
      g = sg
      for (const [a, b, c, e] of bands) {
        sg.setTransform(L.tf); sg.save(); sg.beginPath(); sg.rect(a, c, b - a, e - c); sg.clip(); curOff = Math.max(off, c); curY1 = Math.min(y1, e)
        try { L.body(B.sx + (a - LAB), B.sx + (b - LAB)); sg.restore() } finally { sg.restore() }
      }
    } finally { g = main; curOff = off; curY1 = y1; sg.setTransform(1, 0, 0, 1, 0, 0) }
    S.sx = B.sx
  }
  if (!baseHoverRepaint()) return false
  baseScrollSync(L.Wb); baseEmitVisible(L.Wb)
  return true
}
;(window as any).__amipaRedraw = () => draw()   // 検証用（ホバーの描き直しと全部の描き直しの画素を比べる）
// 行の固定（11-13）: 印（ラベル欄の左端の青い縦線）、固定域の画（本体の canvas から写す）、固定域の上の操作を本体へ渡す
function drawPinMarks() {
  if (!root) return; g.save(); { const sc = exportPass ? exportPass.scale : devicePixelRatio; g.setTransform(sc, 0, 0, sc, 0, -curOff * sc) } g.fillStyle = '#3b5bdb'
  for (const st of hdrStrips) if (pinnedStrips.has(st.id)) g.fillRect(0, st.y, 3, st.h)
  const hidAt = (k: number) => base ? base.lines[k]?.hid ?? -1 : rowHids[k] ?? -1
  for (let k = 0; k < rowTop.length; k++) { const h = hidAt(k); if (h >= 0 && isPinned(root.haps[h].hap, h)) g.fillRect(0, rowTop[k], 3, rowHgt[k]) }
  { const W = cv.width / devicePixelRatio
    for (const gh of grpHdrs) { g.fillStyle = '#eef1f5'; g.fillRect(0, gh.y, W, GH); g.fillStyle = '#9aa5b1'; g.fillRect(0, gh.y, W, 1); g.fillStyle = '#24313f'; g.font = 'bold 10px system-ui'; g.textBaseline = 'middle'; g.fillText(gh.label, 6, gh.y + GH / 2 + 0.5); g.textBaseline = 'alphabetic' }
    if (hapQuery) { g.fillStyle = 'rgba(255,214,0,.38)'; for (let k = 0; k < rowTop.length; k++) { const h = hidAt(k); if (h >= 0 && hapMatch(h)) g.fillRect(TREEW, rowTop[k], LAB - TREEW, rowHgt[k]) } }
    if (emph) { g.lineWidth = 1.5; for (let k = 0; k < rowTop.length; k++) { const h = hidAt(k); if (h < 0 || !emph.hids.has(h) || (base && base.lines[k] && (base.lines[k].cov || (base.rows[base.lines[k].mi] as any)?.read))) continue
      g.fillStyle = 'rgba(240,140,0,.22)'; g.fillRect(TREEW, rowTop[k], LAB - TREEW, rowHgt[k]); g.strokeStyle = '#f08c00'; g.strokeRect(TREEW + 0.75, rowTop[k] + 0.75, W - TREEW - 1.5, rowHgt[k] - 1.5) } } }
  if (pinSec) { const y = pinSec.y + pinSec.h - PIN_SEP / 2; g.fillStyle = '#9aa5b1'; g.fillRect(0, y - 0.5, cv.width / devicePixelRatio, 1) }
  g.restore()
}
let pinRaf = 0
function paintPins() {
  if (!cv.isConnected) return   // 11-25: パネルを閉じた後に window の mouseup から呼ばれても何もしない（以前は wrap が無くて例外）
  const pc = $('pin') as HTMLCanvasElement; const wrap = $('wrap'); const s = wrap.scrollTop
  const units = hdrStrips.filter(st => pinnedStrips.has(st.id)).map(st => ({ y: st.y, h: st.h }))
  // 11-25 改: 写しの行（選んだ株・参照の株）は、見出しの帯と合わせて見えている高さの 4 割に収まるときだけ上に貼り付ける。
  //   以前は選んだ株が多いと貼り付く部分が見えている高さを超え、下へスクロールしても行が動かないように見えた（写しは本来の位置の上にそのまま残る）
  if (pinSec) { const sh = units.reduce((t, u) => t + u.h, 0); if (sh + pinSec.h <= 0.4 * (wrap.clientHeight || 400)) units.push(pinSec) }
  pinMap = []; let stack = 0
  for (const u of units) { if (root && u.y - s < stack) pinMap.push({ ...u, at: stack }); stack += u.h }
  const H = pinMap.length ? pinMap[pinMap.length - 1].at + pinMap[pinMap.length - 1].h : 0
  if (!H) { pc.style.display = 'none'; return }
  const src = winTop > 0 ? (headOK ? hc : null) : cv; if (!src || !src.width || !src.height || !cv.width) { pc.style.display = 'none'; return }   // 11-27: 大きさ 0 の canvas を drawImage に渡すと例外（Bases の下端までスクロールしたとき）
  const W = cv.width; pc.width = W; pc.height = Math.round(H * devicePixelRatio); pc.style.width = cv.style.width; pc.style.height = H + 'px'; pc.style.marginBottom = -H + 'px'; pc.style.display = 'block'
  const pg = pc.getContext('2d')!; pg.fillStyle = '#fafafa'; pg.fillRect(0, 0, W, pc.height)
  for (const m of pinMap) { const sy = Math.round(m.y * devicePixelRatio), sh = Math.round(m.h * devicePixelRatio), dy = Math.round(m.at * devicePixelRatio); if (sh <= 0) continue; pg.drawImage(src, 0, sy, W, sh, 0, dy, W, sh); if (src === cv && ov.width === W) pg.drawImage(ov, 0, sy, W, sh, 0, dy, W, sh) }
}
const schedulePins = () => { if (!pinRaf) pinRaf = requestAnimationFrame(() => { pinRaf = 0; paintPins() }) }
// 11-28（ui-fix）: .tv-wrap に overflow-anchor:none。窓を描き直すと上の空き（sp0）の高さが変わり、ブラウザのスクロール位置の自動補正（scroll anchoring）が
//   scrollTop を同じだけ足す → また窓の外 → 描き直し…を繰り返して、株が多いとき 1 回のホイールで一気に下端まで滑った
$('wrap').addEventListener('scroll', () => { const w = $('wrap'); const s0 = w.scrollTop, vh = w.clientHeight
  if (winH < fullH && (s0 < winTop || s0 + vh > winTop + winH)) { if (!winRaf) winRaf = requestAnimationFrame(() => { winRaf = 0; try { paintAll(); paintPins() } catch (e) { showErr('draw', e) } }) } else schedulePins() }, { passive: true })
function togglePinAt(y: number) {
  if (!root) return
  if (y < TOP) { const st = hdrStrips.find(t => y >= t.y && y < t.y + t.h); if (!st) return; if (pinnedStrips.has(st.id)) pinnedStrips.delete(st.id); else pinnedStrips.add(st.id); savePinStrips(); draw(); return }
  const k = rowAt(y); if (k < 0) return; const hid = base ? base.lines[k]?.hid ?? -1 : rowHids[k] ?? -1; if (hid < 0) return
  const hp = root.haps[hid].hap; setPinned(hp, !isPinned(hp, hid)); savePins(); draw()   // 11-28: 右クリック＝固定の切り替え（リボンは変えない）
}
cv.addEventListener('contextmenu', e => { if (e.offsetX >= LAB || !root) return; e.preventDefault(); tip.style.display = 'none'; const rb = rowBtnAt(e.offsetX, oy(e)), t = triAt(e.offsetX, oy(e)), fc = rb && rb.kind !== 'unpull' ? cladeOf.get(rb.hid) : t?.c, b = fc ? null : branchAt(e.offsetX, oy(e)); foldHide()
  if (fc || b) { const c = fc ?? b!.c; foldMenuShow(e, c, [...cladeHids(c)], !!fc); return } if (isTree() && e.offsetX < TREEW && treeHits.length && oy(e) >= TOP && oy(e) <= rowsBottom()) return; togglePinAt(oy(e)) })
{ // 固定域の上の操作: 固定域の y を本体の y に直して、同じ座標の合成イベントを本体へ送る（ホバー・クリック・ドラッグ・右クリック・ホイールがそのまま効く）
  const pc = $('pin') as HTMLCanvasElement
  const fwd = (e: MouseEvent) => { const m = pinMap.find(q => e.offsetY >= q.at && e.offsetY < q.at + q.h); if (!m) return; const r = cv.getBoundingClientRect(); const cy = r.top + (m.y - winTop) + (e.offsetY - m.at)
    const init: MouseEventInit = { bubbles: true, cancelable: true, clientX: e.clientX, clientY: cy, screenX: e.screenX, screenY: e.screenY, button: e.button, buttons: e.buttons, detail: e.detail, shiftKey: e.shiftKey, ctrlKey: e.ctrlKey, altKey: e.altKey, metaKey: e.metaKey }
    const ev = e instanceof WheelEvent ? new WheelEvent(e.type, { ...init, deltaX: e.deltaX, deltaY: e.deltaY, deltaZ: e.deltaZ, deltaMode: e.deltaMode }) : new MouseEvent(e.type, init)
    if (!cv.dispatchEvent(ev)) e.preventDefault()
    if (tip.style.display === 'block') placeNearSoon(tip, e.clientX, e.clientY) }   // 吹き出しは指している所に
  for (const t of ['mousedown', 'mousemove', 'click', 'dblclick', 'contextmenu']) pc.addEventListener(t, e => fwd(e as MouseEvent))
  pc.addEventListener('wheel', e => fwd(e), { passive: false })
  pc.addEventListener('mouseleave', () => cv.dispatchEvent(new MouseEvent('mouseleave')))
  cv.addEventListener('mousemove', schedulePins); cv.addEventListener('mouseleave', schedulePins); window.addEventListener('mouseup', schedulePins)
}
{ // ラベル欄のホバー: 固定の操作を示す（ほかの吹き出しの処理の後に走る）
  let lastPinTip = ''
  const NAME: Record<string, string> = { node: 'ノード', ref: '基準', mark: '参照／変異', rep: '反復（RepeatMasker）', genes: '遺伝子', info: '段の説明', cons: '合意列（ブロック）', cols: '錨の列', coord: '座標', cnv: 'コピー数の集計' }
  cv.addEventListener('mousemove', e => { if (!root || e.offsetX >= LAB || drag) { foldHide(); return }
    let t = ''
    if (oy(e) < TOP) { const st = hdrStrips.find(q => oy(e) >= q.y && oy(e) < q.y + q.h); if (st) t = `［${NAME[st.id] ?? (st.id.startsWith('giab:') ? 'GIAB ' + st.id.slice(5) : st.id)}］右クリックで${pinnedStrips.has(st.id) ? '固定を解除' : '固定（縦にスクロールしても上に残る）'}` }
    else if (redMarkAt(e.offsetX, oy(e))) return
    else if ((t = treeHoverTip(e))) { tip.style.display = 'block'; placeNearSoon(tip, e.clientX, e.clientY); tip.textContent = t; lastPinTip = t; return }
    else if (base && baseLofMarkAt(e.offsetX, oy(e))) { const m = baseLofMarkAt(e.offsetX, oy(e))!; t = [`${base.rows[m.mi].label}`, ...baseLofTip(base, m.mi), 'クリック: 原因のノードへ横に寄せる（もう一度で次の事象）'].join('\n') }
    else if (e.offsetX >= TREEW) { const k = rowAt(oy(e)); const hid = k < 0 ? -1 : base ? base.lines[k]?.hid ?? -1 : rowHids[k] ?? -1
      if (hid >= 0) { const hp = root.haps[hid].hap; t = `${hp}\nクリック: ${selStore.has(hp) ? '選んだ株から外す（リボンを消す）' : '選んだ株に足す（上部バーのチップ・グラフのリボン）'}\n右クリック: ${isPinned(hp, hid) ? '固定を解除' : '固定（上に写す）'}`
        const lt = base && base.lines[k] && !base.lines[k].pack && !base.lines[k].cov ? baseLofTip(base, base.lines[k].mi) : []; if (lt.length) t += '\n' + lt.join('\n') + '\n行頭の「!」のクリック: 原因のノードへ寄せる' } }
    if (!t) return; const prev = tip.style.display === 'block' && tip.textContent !== lastPinTip ? tip.textContent : ''   // 前の処理が出した説明があれば、その後ろに足す
    tip.style.display = 'block'; placeNearSoon(tip, e.clientX, e.clientY); tip.textContent = prev ? prev + '\n' + t : t; lastPinTip = tip.textContent })
}
// 群・属性表・株の検索の操作（11-13）
let grpOptSig = '', grpGeneSig = ''
let attrRootSeen: unknown = null
function grpSync() {   // Group by の選択肢を今の属性表・範囲の遺伝子に合わせる。遺伝子で群に分けているとき、範囲の遺伝子が変わったら並べ直す
  if (attrRootSeen !== root) { attrRootSeen = root; attrInfo(); wlRestore() }
  const sel = document.getElementById('tv_grpby') as HTMLSelectElement | null; if (!sel) return
  if (sel.value === 'pin') { if (![...sel.options].some(o => o.value === 'sel')) { const op = document.createElement('option'); op.value = 'sel'; sel.appendChild(op) } sel.value = 'sel' }   // 11-25: Pinned first は無くした（固定＝選んだ株）。前の状態は Selected first に
  const og = ogroups.filter(o => o.name).slice(0, 60); const cur = sel.value
  const opts: [string, string][] = [['', 'None'], ['sel', 'Selected first']]; if (emph || cur === 'emph') opts.push(['emph', 'Emphasized first（強調した株）'])
  if (listGroups) opts.push(['lg', `List: ${Object.keys(listGroups).join(' / ')}`])
  if (attrs) attrs.cols.forEach((c, i) => { if (i > 0) opts.push(['attr:' + i, `属性: ${c}`]) })
  for (const o of og) opts.push(['og:' + o.og, `遺伝子: ${o.name}`])
  if (cur && !opts.some(o => o[0] === cur)) opts.push([cur, cur.startsWith('og:') ? `遺伝子: ${grpKeyOf.size ? [...grpKeyOf.values()][0].split(':')[0] : cur}（範囲外）` : cur])
  const sig = opts.map(o => o.join('\u0001')).join('\u0002'); if (sig !== grpOptSig) { grpOptSig = sig; sel.innerHTML = ''; for (const [v, t] of opts) { const op = document.createElement('option'); op.value = v; op.textContent = t; sel.appendChild(op) } sel.value = cur }
  if (cur.startsWith('og:')) { const gs = genesAll.length + ':' + lof.size + ':' + (genesAll[0]?.gid ?? '') + ':' + (genesAll[genesAll.length - 1]?.gid ?? ''); if (gs !== grpGeneSig) { grpGeneSig = gs; reorder() } }
}
$('grpby').addEventListener('change', () => { grpGeneSig = ''; reorder(); draw() })
function parseAttrs(text: string, file: string) {
  const lines = text.replace(/^﻿/, '').split(/\r?\n/).filter(l => l.trim() && !l.startsWith('##'))
  if (lines.length < 2) throw new Error('列名の行と 1 行以上のデータが要る')
  const sep = lines[0].includes('\t') ? '\t' : ','; const cols = lines[0].replace(/^#/, '').split(sep).map(c => c.trim())
  const rows = new Map<string, string[]>(); for (const l of lines.slice(1)) { const v = l.split(sep); const k = (v[0] || '').trim(); if (k) rows.set(k, v.map(x => x.trim())) }
  attrs = { file, cols, rows }
  const ap = $('apart') as HTMLSelectElement; [...ap.options].filter(o => o.value.startsWith('attr:')).forEach(o => o.remove()); cols.forEach((c, i) => { if (i) { const o = document.createElement('option'); o.value = 'attr:' + i; o.textContent = `属性: ${c}`; ap.appendChild(o) } }); hapSearch()
}
function attrInfo() { const el = $('attrinfo'); const cb = $('onlyattr') as HTMLInputElement; if (!attrs || !root) { el.textContent = 'No attributes'; el.style.color = ''; cb.disabled = true; return } const hit = root.haps.filter(h => attrOf(h.hid, 0) != null).length
  cb.disabled = hit === 0
  el.textContent = hit ? `${attrs.file}: ${attrs.rows.size} 行 × ${attrs.cols.length - 1} 列、株 ${hit}/${root.haps.length} に対応` : `${attrs.file}: 株 0/${root.haps.length} に対応（別の DB 用の表かもしれない）`
  el.style.color = hit ? '' : '#c92a2a'; el.title = attrs.cols.slice(1).join(', ') }
;(window as any).__amipaAttrs = (text: string, name = 'console.tsv') => { parseAttrs(text, name); attrInfo(); grpOptSig = ''; if (onlyAttr() || grpSpec().startsWith('attr:')) reorder(); draw(); return attrs ? { cols: attrs.cols, rows: attrs.rows.size } : null }
$('attrload').addEventListener('click', e => { e.stopPropagation(); ($('attrfile') as HTMLInputElement).click() })
$('attrfile').addEventListener('change', () => { const f = ($('attrfile') as HTMLInputElement).files?.[0]; if (!f) return
  f.text().then(t => { try { parseAttrs(t, f.name); attrInfo(); grpOptSig = ''; if (onlyAttr() || grpSpec().startsWith('attr:')) reorder(); draw() } catch (err) { $('attrinfo').textContent = '読めない: ' + String((err as Error).message || err) } }); ($('attrfile') as HTMLInputElement).value = '' })
// 12-17: 株の検索。畳まれた株・絞り込みで外れた株も候補に出し、選ぶとその株だけを行に抜き出す（pulled）
const hbox = $('hbox'), hres = $('hres'), hfindEl = $('hfind') as HTMLInputElement
let hfList: number[] = [], hfPos = -1, hfOpen = false, hfMiss: string[] = [], goWant: { hid: number; t: number } | null = null
const hfEsc = (t: string) => t.replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' })[c]!)
function hapSearch() { hapQuery = hfindEl.value.trim(); hapHits = new Set(); hfMiss = []; hfList = []; if (!root || !hapQuery) return
  const qs = parseHapQuery(hapQuery); const vals = attrs ? root.haps.map(h => attrs!.cols.map((_, i) => i ? (attrOf(h.hid, i) ?? '').toLowerCase() : '')) : null
  for (const q of qs) { let n = 0; root.haps.forEach((h, i) => { if (h.hap.toLowerCase().includes(q) || vals?.[i].includes(q)) { hapHits.add(h.hid); n++ } }); if (!n) hfMiss.push(q) }
  const at = new Map(hapOrder.map((h, i) => [h, i])); for (const [rep, ms] of groupOf) for (const m of ms) if (!at.has(m)) at.set(m, (at.get(rep) ?? 1e6) + .5)
  hfList = [...hapHits].sort((a, b) => (at.get(a) ?? 1e9) - (at.get(b) ?? 1e9) || root!.haps[a].hap.localeCompare(root!.haps[b].hap)) }   // 行の順
const hapRow = (hid: number): number => base ? base.lines.findIndex(l => !l.pin && l.hid === hid && !l.cov && !l.pack) : rowHids.indexOf(hid, nPinRows)
function hapState(hid: number): { k: 'row' | 'fold' | 'out' | 'load'; t: string } { const none = (perHap[hid] || 0) > 0 || summ ? '' : '・この範囲に片が無い'; const i = hapOrder.indexOf(hid)
  if (i >= 0) return hapRow(hid) >= 0 || !base ? { k: 'row', t: `${i + 1} 行目${none}` } : { k: 'load', t: 'この範囲に配列が無いか、Nodes・Bases に読み込んでいない' }
  for (const [rep, ms] of groupOf) if (ms.includes(hid)) return { k: 'fold', t: `${root!.haps[rep].hap} ほか ${ms.length - 1} 株の中に畳まれている${none}` }
  return { k: 'out', t: onlySel() && !selStore.has(root!.haps[hid].hap) ? '「選んだ株だけ」で隠れている' : onlyAttr() ? '「Only haplotypes in table」で隠れている' : '行に出ていない' } }
function hfRender() { if (!hfOpen || !hapQuery || !root) { hres.style.display = 'none'; return }
  const hid = hfList.filter(h => hapState(h).k === 'fold' || hapState(h).k === 'out').length; const L = hfList.slice(0, 200)
  hres.innerHTML = `<div class="hd"><span style="flex:1">${hfList.length} 株${hfMiss.length ? `・見つからない: ${hfEsc(hfMiss.slice(0, 5).join(', '))}${hfMiss.length > 5 ? ' …' : ''}` : ''}</span>${hid ? `<button class="ui-btn ui-btn-sm" data-a="pull" title="隠れている当たりをすべて行に抜き出す">全部抜き出す（${hid}）</button>` : ''}<button id="tv_hfindpin" class="ui-btn ui-btn-sm" data-a="sel" title="当たった株をすべて選んだ株に足す"${hfList.length ? '' : ' disabled'}>Select all</button></div>`
    + L.map((h, i) => { const st = hapState(h); const act = st.k === 'fold' ? '抜き出す' : st.k === 'out' ? '加える' : ''; return `<div class="it${i === hfPos ? ' on' : ''}" data-i="${i}"><b>${hfEsc(root!.haps[h].hap)}</b><span class="st-${st.k === 'fold' ? 'f' : st.k === 'row' ? 'r' : 'x'}">${hfEsc(st.t)}</span>${act ? `<small>${act}</small>` : ''}</div>` }).join('') + (hfList.length > L.length ? `<div class="it" style="color:#777">ほか ${hfList.length - L.length} 株</div>` : '')
  hres.style.display = 'block'; (hres.querySelector('.it.on') as HTMLElement | null)?.scrollIntoView?.({ block: 'nearest' }) }
function hfindCount() { const n = $('hfindn'); if (!hapQuery || !root) { n.textContent = ''; return } const shown = hfList.filter(h => hapOrder.includes(h)).length
  n.textContent = hfPos >= 0 ? `${hfPos + 1}/${hfList.length}` : shown === hfList.length ? `${shown}` : `${shown}/${hfList.length}`; n.title = '行に出ている株／当たった株' }
/** 株の行へ移る。隠れていれば抜き出す。塩基の段で読み直すときは、行ができてから移る（goTry を描画のたびに呼ぶ） */
function goHap(hid: number): boolean { if (!root) return false; const st = hapState(hid)
  if (st.k === 'fold' || st.k === 'out') { if (!applyFold(() => { pulled.add(hid) }, st.k === 'out')) return false }
  goWant = { hid, t: Date.now() + 30000 }; goTry(); return true }
const hflash = document.createElement('div'); hflash.className = 'tv-hflash'; $('wrap').appendChild(hflash); let hflashT: ReturnType<typeof setTimeout> | null = null
function goTry() { const G = goWant; if (!G) return; if (Date.now() > G.t) { goWant = null; return } const k = hapRow(G.hid); if (k < 0 || rowTop[k] == null) return; goWant = null; setTimeout(hfRender, 0)
  const wrap = $('wrap'); let pinH = 0; for (const st of hdrStrips) if (pinnedStrips.has(st.id)) pinH += st.h; if (pinSec) pinH += pinSec.h
  const s0 = wrap.scrollTop; if (rowTop[k] < s0 + pinH || rowTop[k] + rowHgt[k] > s0 + wrap.clientHeight - 8) wrap.scrollTop = Math.max(0, rowTop[k] - pinH - Math.max(24, (wrap.clientHeight - pinH) * .35))
  hflash.style.cssText += `;display:block;opacity:1;left:${TREEW}px;top:${rowTop[k]}px;width:${Math.max(10, wrap.clientWidth - TREEW - 4)}px;height:${rowHgt[k]}px`; if (hflashT) clearTimeout(hflashT); hflashT = setTimeout(() => { hflash.style.opacity = '0'; hflashT = setTimeout(() => { hflash.style.display = 'none' }, 700) }, 1800) }
function hfStep(d: number) { if (!hfList.length) return; hfPos = hfPos < 0 ? (d > 0 ? 0 : hfList.length - 1) : (hfPos + d + hfList.length) % hfList.length; goHap(hfList[hfPos]); hfindCount(); hfRender() }
hfindEl.addEventListener('input', () => { hapSearch(); hfPos = -1; hfOpen = true; draw(); hfRender() })
hfindEl.addEventListener('focus', () => { hfOpen = true; hfRender() })
hfindEl.addEventListener('paste', e => { const t = e.clipboardData?.getData('text') ?? ''; if (!/[\r\n\t]/.test(t)) return; e.preventDefault(); const a = hfindEl.selectionStart ?? hfindEl.value.length, b = hfindEl.selectionEnd ?? a   // 1 行の欄なので、改行区切りの名前はカンマに直す（そのままだと繋がる）
  hfindEl.value = hfindEl.value.slice(0, a) + t.trim().split(/[\r\n\t]+/).filter(Boolean).join(', ') + hfindEl.value.slice(b); hfindEl.dispatchEvent(new Event('input')) })
hfindEl.addEventListener('keydown', e => { const k = e.key; e.stopPropagation()
  if (k === 'Enter') { e.preventDefault(); hfStep(e.shiftKey ? -1 : 1) } else if (k === 'ArrowDown') { e.preventDefault(); hfStep(1) } else if (k === 'ArrowUp') { e.preventDefault(); hfStep(-1) }
  else if (k === 'Escape') { if (hfOpen && hapQuery) { hfOpen = false; hfRender() } else { hfindEl.value = ''; hfindEl.dispatchEvent(new Event('input')); hfindEl.blur() } } })
hres.addEventListener('mousedown', e => e.preventDefault())   // 欄から抜けない
hres.addEventListener('click', e => { const t = e.target as HTMLElement; const a = (t.closest('[data-a]') as HTMLElement | null)?.dataset.a; if (!root) return
  if (a === 'sel') { selStore.setMany(hfList.map(h => root!.haps[h].hap), true); return }
  if (a === 'pull') { const hs = hfList.filter(h => { const k = hapState(h).k; return k === 'fold' || k === 'out' }); applyFold(() => { for (const h of hs) pulled.add(h) }, onlySel() || onlyAttr()); hfRender(); return }
  const it = t.closest('[data-i]') as HTMLElement | null; if (it) { hfPos = Number(it.dataset.i); goHap(hfList[hfPos]); hfindCount(); hfRender() } })
hfindEl.addEventListener('blur', () => { hfOpen = false; hfRender() })
// Ctrl+F（⌘F）: ポインタが Linear の上にあるときだけ、この欄へ。欄の中でもう一度押すとブラウザの検索
let hostOver = false; host.addEventListener('mouseenter', () => { hostOver = true }); host.addEventListener('mouseleave', () => { hostOver = false })
const onFindKey = (e: KeyboardEvent) => { if (!(e.ctrlKey || e.metaKey) || e.altKey || e.shiftKey || e.key.toLowerCase() !== 'f' || !hostOver || !root || document.activeElement === hfindEl) return; e.preventDefault(); hfindEl.focus(); hfindEl.select() }
document.addEventListener('keydown', onFindKey)
const hboxW = () => { const w = Math.max(90, LAB - 6) + 'px'; if (hbox.style.width !== w) hbox.style.width = w }
cv.addEventListener('wheel', e => {
  if (base && e.offsetX >= LAB) {   // 塩基の段: Ctrl＋ホイール＝拡大縮小、横向きのホイール（横スワイプ・Shift＋ホイール）＝横に動かす、縦のホイール＝ページの縦スクロール（10-30: 他の段と同じに）
    if (e.ctrlKey || e.metaKey) { e.preventDefault(); baseZoomStep(e.deltaY < 0 ? 1 : -1, e.offsetX - LAB); return }
    const d = (Math.abs(e.deltaX) > Math.abs(e.deltaY) ? e.deltaX : (e.shiftKey ? e.deltaY : 0)) * (e.deltaMode === 1 ? 16 : e.deltaMode === 2 ? bodyPx() : 1)   // 11-28: 行・ページ単位のホイールも画素に直す
    if (d) { e.preventDefault(); base.sx = baseSnapSx(Math.max(0, Math.min(base.sx + d, Math.max(0, base.fullW - bodyPx() + 4)))); baseScrollDraw() }
    return
  }
  if (true) return; if (!root || e.offsetX < LAB) return; const inRows = ($('mode') as HTMLSelectElement).value === 'rows'; if (!inRows || oy(e) >= TOP) return; /* ホイールの拡大縮小は無効（ドラッグで） */ e.preventDefault(); const x = xOfPx(e.offsetX); const f = e.deltaY > 0 ? 1.25 : 0.8; const n0 = x - (x - view[0]) * f, n1 = x + (view[1] - x) * f; pushHist(); view = [Math.max(0, n0), Math.min(root!.R - 1, n1)]; draw(); scheduleRange() }, { passive: false })
$('all').addEventListener('click', () => { if (!root) return; pushHist(); view = [0, root.R - 1]; userMoved = true; loadRange() })
$('back').addEventListener('click', () => { const e = hist.pop(); if (!e) { if (base) closeBase(); return }
  if (base) { base = null; $('basegrp').style.display = 'none'; $('bscroll').style.display = 'none' } view = e.v; restoreRung = e.r; userMoved = true; loadRange() })
$('wide').addEventListener('click', () => { if (!root) return; const c = (view[0] + view[1]) / 2, w = (view[1] - view[0] + 1) * 3; pushHist(); view = [Math.max(0, Math.floor(c - w / 2)), Math.min(root.R - 1, Math.ceil(c + w / 2))]; userMoved = true; loadRange() })
$('bclose').addEventListener('click', closeBase)
$('up').addEventListener('click', () => { const i = RUNG_ORDER.indexOf(curRung()); if (i > 0) goRung(RUNG_ORDER[i - 1]) })
$('down').addEventListener('click', () => { const i = RUNG_ORDER.indexOf(curRung()); if (i < RUNG_ORDER.length - 1) goRung(RUNG_ORDER[i + 1]) })
$('crumb').addEventListener('click', e => { const r = (e.target as HTMLElement).dataset?.r as Rung | undefined; if (r && !rungWhy(r)) goRung(r) })
// 遺伝子名の検索（11-12 作り直し）: サーバは索引 <db>.gsearch を引いて 1 遺伝子 1 行で返す（株数・写しの座標の和集合・場所）。
//   入力中に候補を出し（200 ms 待って問い合わせ、前の問い合わせは取り消す）、問い合わせ中は「検索中」を出す。索引の無い DB は従来の株ごとの結果を名前でまとめる
type GHit = { gid: number; hid: number; hap: string; name: string; locus: string; product: string; type: string; pseudo: boolean; x0: number; x1: number; start: number; end: number }
type GGene = { sid?: number; name: string; locus: string; type: string; pseudo: boolean; product: string; nhap: number; ncopy: number; x0: number; x1: number; places: [number, number, number][] | null; parts?: [number, number, number][]; match?: string }
let gfAC: AbortController | null = null; let gfTimer: ReturnType<typeof setTimeout> | null = null; let gfLast: GGene[] = []
function gfEsc(t: string) { return t.replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' } as Record<string, string>)[c]) }
// 「SMN1, SMN2」のように区切って Enter: 最初の遺伝子へ移り、全部を強調する
async function findMany(qs: string[]) { const got: GGene[] = []; const miss: string[] = []
  for (const q of qs.slice(0, GF_COL.length)) { try { const j = await (await fetchT(`/api/trav/findgene?db=${encodeURIComponent(db)}&q=${encodeURIComponent(q)}&limit=20`)).json(); const g0 = ((j.genes || []) as GGene[]).filter(x => x.x0 >= 0).find(x => x.match === 'exact' || (x.name || '').toLowerCase() === q.toLowerCase()); if (g0) got.push(g0); else miss.push(q) } catch { miss.push(q) } }
  if (!got.length) { $('info').textContent = `遺伝子が見つからない: ${miss.join(', ')}`; return }
  const typed = ($('gfind') as HTMLInputElement).value; goGene(got[0], undefined, false); ($('gfind') as HTMLInputElement).value = typed; await addFocus(got, true); if (miss.length) $('info').textContent = `見つからない: ${miss.join(', ')}` }
async function findGene(q: string, enter: boolean) {
  { const qs = q.split(/[,、;\s]+/).filter(Boolean); if (enter && qs.length > 1 && /[,、;]/.test(q)) { $('gres').style.display = 'none'; void findMany(qs); return } }
  const box = $('gres'); if (!q.trim()) { box.style.display = 'none'; gfAC?.abort(); return }
  gfAC?.abort(); const ac = new AbortController(); gfAC = ac
  const t0 = performance.now(); const slow = setTimeout(() => { if (gfAC === ac) { box.innerHTML = `<div class="hd">「${gfEsc(q)}」を検索中…</div>`; box.style.display = 'block' } }, 150)
  let j: any
  try { const r = await fetchT(`/api/trav/findgene?db=${encodeURIComponent(db)}&q=${encodeURIComponent(q)}&limit=${enter ? 200 : 60}`, { signal: ac.signal }); j = await r.json() }
  catch (e) { clearTimeout(slow); if ((e as any)?.name === 'AbortError') return; box.innerHTML = `<div class="hd">検索に失敗: ${gfEsc(String(e))}</div>`; box.style.display = 'block'; return }
  clearTimeout(slow); if (gfAC !== ac) return
  const ms = Math.round(performance.now() - t0)
  let genes: GGene[]
  if (j.genes) genes = (j.genes as GGene[]).filter(g => g.x0 >= 0)
  else {   // 索引の無い DB: 株ごとの結果を名前でまとめる
    const by = new Map<string, GHit[]>(); for (const h of ((j.hits || []) as GHit[]).filter(h => h.x0 >= 0)) { const k = h.name || h.locus; if (!by.has(k)) by.set(k, []); by.get(k)!.push(h) }
    genes = [...by.entries()].sort((a, b) => b[1].length - a[1].length || a[0].localeCompare(b[0])).map(([k, hs]) => ({ name: k, locus: hs[0].locus, type: hs[0].type, pseudo: hs[0].pseudo, product: hs[0].product, nhap: new Set(hs.map(h => h.hid)).size, ncopy: hs.length, x0: Math.min(...hs.map(h => h.x0)), x1: Math.max(...hs.map(h => h.x1)), places: null }))
  }
  gfLast = genes
  if (j.error && !genes.length) { box.innerHTML = `<div class="hd">${gfEsc(j.error)}</div>`; box.style.display = 'block'; return }
  if (!genes.length) { box.innerHTML = `<div class="hd">「${gfEsc(q)}」に合う遺伝子が無い（${ms} ms）</div>`; box.style.display = 'block'; return }
  // Enter: 完全一致が 1 つだけ、または候補が 1 つならそこへ移る
  const exact = genes.filter(g => g.match === 'exact' || (g.name || '').toLowerCase() === q.trim().toLowerCase())
  if (enter && (genes.length === 1 || exact.length === 1)) { const g = exact.length === 1 ? exact[0] : genes[0]; goGene(g); if (!g.parts) { box.style.display = 'none'; return } }   // 12-16: 範囲が離れた塊に割れる遺伝子は、一番大きい塊へ移り、ほかの塊を選べるように一覧は残す
  const row = (g: GGene, i: number) => {
    const pl = g.places && g.places.length > 1 ? g.places : null; const main = pl ? pl.reduce((a, b) => (b[2] > a[2] ? b : a)) : null
    const where = main ? `${chromLabel(main[0])} ほか ${pl!.length - 1} か所` : chromLabel(g.x0)
    let h = `<div class="it" data-i="${i}">${g.sid != null ? `<span class="add" data-add="${i}" title="いまの範囲のまま、この遺伝子の強調を加える">＋強調</span>` : ''}${gfEsc(g.name || g.locus)}${g.pseudo ? '（擬似）' : ''}<span class="k">${g.nhap} 株 · ${gfEsc(g.type || '')} · ${gfEsc(where)}${g.product ? ' · ' + gfEsc(g.product.slice(0, 60)) : ''}${g.match === 'product' ? '（産物名）' : ''}</span></div>`
    if (pl) h += pl.map((p, k) => `<div class="it" data-i="${i}" data-p="${k}" style="padding-left:22px">↳ ${gfEsc(chromLabel(p[0]))}<span class="k">${p[2]} 株 · x ${fmt(p[0])}–${fmt(p[1])}</span></div>`).join('')
    if (g.parts) h += g.parts.map((p, k) => `<div class="it" data-i="${i}" data-p="${k}" style="padding-left:22px">↳ ${gfEsc(chromLabel(p[0]))}<span class="k">遺伝子の ${Math.round(100 * p[2])}% · x ${fmt(p[0])}–${fmt(p[1])}</span></div>`).join('')
    return h
  }
  box.innerHTML = `<div class="hd">「${gfEsc(q)}」 ${genes.length}${j.truncated ? '+' : ''} 遺伝子 · ${ms} ms${j.index ? '' : '（索引なし）'} · クリックで移動</div>` + genes.slice(0, 80).map(row).join('')
  box.style.display = 'block'; fitDown(box, 120)
  box.querySelectorAll('.add').forEach(el => el.addEventListener('click', e => { e.stopPropagation(); const g = gfLast[Number((el as HTMLElement).dataset.add)]; if (g) { void addFocus([g], false); box.style.display = 'none' } }))
  box.querySelectorAll('.it').forEach(el => el.addEventListener('click', () => { const d = (el as HTMLElement).dataset; const g = gfLast[Number(d.i)]; if (!g) return; goGene(g, d.p != null ? Number(d.p) : undefined); box.style.display = 'none' }))
}
function goGene(g: GGene, place?: number, focus = true) {
  if (!root) return; if (focus && !gfoc.some(f => f.sid === g.sid)) void addFocus([g], true)   // 12-17: 移った遺伝子を強調（既に強調している組の中なら、組はそのまま）
  if (base) { base = null; $('basegrp').style.display = 'none' }
  // 場所が分かれる遺伝子は、選んだ場所（指定が無ければ株の多い場所）だけを開く（和集合だと染色体をまたいで広すぎる）
  const pl = g.places && g.places.length > 1 ? (place != null ? g.places[place] : g.places.reduce((a, b) => (b[2] > a[2] ? b : a))) : null
  const pt = !pl && g.parts ? g.parts[place ?? 0] : null   // 12-16: 合意座標の上で離れた塊に割れる遺伝子（指定が無ければ一番大きい塊）
  const x0 = pl ? pl[0] : pt ? pt[0] : g.x0, x1 = pl ? pl[1] : pt ? pt[1] : g.x1; const pad = Math.max(200, 0.05 * (x1 - x0 + 1))   // 11-28: 前後の余白 20% → 5%（BRCA1 全体を Nodes・Bases で開けるように）
  pushHist(); view = [Math.max(0, Math.floor(x0 - pad)), Math.min(root.R - 1, Math.ceil(x1 + pad))]; setLocated([x0, x1]); ($('genes') as HTMLInputElement).checked = true; userMoved = true; explicitFit = true; loadRange()
  { const inp = $('gfind') as HTMLInputElement | null; if (inp && (g.name || g.locus)) inp.value = g.name || g.locus }   // 11-28: 途中まで打った文字を選んだ遺伝子の名前で置き換える
  $('info').textContent = `遺伝子 ${g.name || g.locus}: ${pl ? pl[2] : g.nhap} 株、座標 ${fmt(x0)}–${fmt(x1)}${pt ? `（横軸の ${g.parts!.length} か所に分かれている。ここは遺伝子の ${Math.round(100 * pt[2])}%）` : ''}`
}
$('gfind').addEventListener('keydown', e => { if (e.key === 'Enter') { if (gfTimer) { clearTimeout(gfTimer); gfTimer = null } void findGene(($('gfind') as HTMLInputElement).value, true) } if (e.key === 'Escape') { $('gres').style.display = 'none'; gfAC?.abort() } })
$('gfind').addEventListener('input', () => { if (gfTimer) clearTimeout(gfTimer); const v = ($('gfind') as HTMLInputElement).value; if (v.trim().length < 2) { $('gres').style.display = 'none'; gfAC?.abort(); return } gfTimer = setTimeout(() => { gfTimer = null; void findGene(v, false) }, 200) })
$('gfoc').addEventListener('click', e => { const x = (e.target as HTMLElement).dataset?.x; if (x != null) { gfoc.splice(Number(x), 1); gfRows = gfRows.filter(r => gfoc.includes(r.f)); applyGeneSrc(); focusBar(); foldRelabel(); draw() } })
$('gfoc').addEventListener('change', e => { gfocOnly = (e.target as HTMLInputElement).checked; applyGeneSrc(); draw() })
$('gfind').addEventListener('search', () => { if (!($('gfind') as HTMLInputElement).value) $('gres').style.display = 'none' })
document.addEventListener('mousedown', e => { const b = $('gres'); if (b && b.style.display !== 'none' && !b.contains(e.target as Node) && e.target !== $('gfind')) b.style.display = 'none' })
// ブロック・錨の列のホバー → その合意座標の範囲に入る「グラフに見えているノード」をグラフで光らせる（11-10）。
//   名前はグラフが描いている層のもの（全体図の点）なので祖先を引かない。全体図の点がまだ無いとき（グラフ連動を切っている等）は
//   範囲の錨を間引いて送り、グラフ側で祖先に直す（200 個まで）
let linkHovT: ReturnType<typeof setTimeout> | null = null
let muteAt: [number, number] | null = null   // クリックした点。そこから 60 px 以内ではホバーの強調を出さない（強調中はリボンを消すので、選んだリボンが見えなかった）
let muteHoverKey = ''   // 片のクリックでリボンを選んだ直後は、同じ場所のホバーの強調を止める（強調中はリボンを消すので、選んだリボンが見えなかった）
function linkHover(x0: number, x1: number) {
  const key = `r:${x0}-${x1}`; if (key === lastHoverNodes) return; if (key === muteHoverKey) return; muteHoverKey = ''; lastHoverNodes = key
  if (linkHovT) { clearTimeout(linkHovT); linkHovT = null }
  const xm = (x0 + x1) / 2; const bk = blocks.find(b => b.x0 <= xm && b.x1 >= xm); const col = bk ? hslInt(hue(bk.id), 0.70, 0.46) : null   // 強調はそのブロックの色で（11-11）
  if (lastPts.length) { const names = lastPts.filter(p => p.a != null && p.b != null ? p.a <= x1 && p.b >= x0 : p.x >= x0 && p.x <= x1).map(p => p.name); ;(window as any).__amipaLinkHover = { x0, x1, names }; cb.onPeakHover?.(null, names.length ? names : null, col); return }   // __amipaLinkHover: 試験用（光らせた名前）
  linkHovT = setTimeout(async () => { try { const r = await getJson(`/api/trav/nodes?db=${encodeURIComponent(db)}&x0=${x0}&x1=${x1}&max=200`); const j = await r.json(); if (lastHoverNodes === key) cb.onHoverNodes?.(j.names?.length ? j.names : null) } catch { /* 光らないだけ */ } }, 120)
}
function rowHoverX(e: MouseEvent, hid: number): number | null {
  if (($('mode') as HTMLSelectElement).value !== 'rows') { const x = xOfPx(e.offsetX); return (mrowsByHap.get(hid) || []).some(r => r.hid === hid && r.x0 <= x && r.x1 >= x) ? x : null }
  const p = (lastPieces.get(hid) || []).find(p => Math.min(p.px0, p.px1) <= e.offsetX && Math.max(p.px0, p.px1) >= e.offsetX); if (!p) return null
  const f = (e.offsetX - Math.min(p.px0, p.px1)) / Math.max(1, Math.abs(p.px1 - p.px0)); const ft = p.fwd ? f : 1 - f; let lo = p.c0, hi = p.c1 + 1
  for (let it = 0; it < 30; it++) { const m = (lo + hi) / 2; if (fracOf(p, m) < ft) lo = m; else hi = m } return lo
}
cv.addEventListener('mousemove', e => {
  if (base || drag || bDrag || !root) return
  if (muteAt) { if (Math.hypot(e.offsetX - muteAt[0], oy(e) - muteAt[1]) < 60) { sendHover(null); return } muteAt = null }
  let r: [number, number] | null = null
  if (e.offsetX >= LAB && oy(e) < TOP) { const inGene = ogroups.length && oy(e) >= TOP - CNT - 12 - ogTH && oy(e) < TOP - CNT - 12; const b = inGene ? null : blocks[topBlockAt(e.offsetX)]; if (b) r = [b.x0, b.x1] }
  else if (e.offsetX >= LAB) { const k = rowAt(oy(e)); const x = k >= 0 && k < rowHids.length ? rowHoverX(e, rowHids[k]) : null
    if (x != null) { if (cols && wantCols()) { const C = cols; const Wc = C.x1 - C.x0 + 1; const c = Math.max(0, Math.min(C.ncol - 1, Math.floor((x - C.x0) * C.ncol / Wc))); r = [Math.floor(C.x0 + c * Wc / C.ncol), Math.max(Math.floor(C.x0 + c * Wc / C.ncol), Math.floor(C.x0 + (c + 1) * Wc / C.ncol) - 1)] }
      else { const b = blocks[blockAt(x)]; if (b && b.x0 <= x && b.x1 >= x) r = [b.x0, b.x1] } } }
  if (r) linkHover(r[0], r[1]); else sendHover(null)
})
function clearHover() { cvOver = false; tip.style.display = 'none'; sendHover(null); if (base && base.hoverCi != null) { base.hoverCi = null; if (!baseHoverRepaint()) draw() } }
cv.addEventListener('mouseleave', clearHover)
// 12-18: 画布の外にカーソルがあるのにホバーが残っていたら消す（mouseleave が来ないとき: 画面の取り込みの道具がマウスを取った、窓の外へ速く出た等）
const pinCv = $('pin')
const onWinHoverGuard = (e: PointerEvent) => { if (!cvOver && tip.style.display === 'none' && !lastHoverNodes && !(base && base.hoverCi != null)) return
  const t = e.target as Node | null; if (t && (t === cv || t === pinCv)) return; clearHover() }
const onWinHoverOut = (e: MouseEvent) => { if (!e.relatedTarget) clearHover() }
window.addEventListener('pointermove', onWinHoverGuard, { passive: true }); window.addEventListener('blur', clearHover); document.addEventListener('mouseout', onWinHoverOut)
$('zout').addEventListener('click', () => { if (base) baseZoomStep(-1, null) }); $('zin').addEventListener('click', () => { if (base) baseZoomStep(1, null) })
$('zfit').addEventListener('click', () => { if (base) { base.sx = 0; baseSetZoom(null, null) } }); $('zbase').addEventListener('click', () => { if (base) baseSetZoom(BASE_LETTER_Z, null) })
$('bmode').addEventListener('change', () => { if (base) draw() })
for (const id of ['cmp', 'bdiff', 'bfold', 'beff']) $(id).addEventListener('change', () => { if (base) { if (id === 'bfold') { base.sx = 0; base.z = null } if (id === 'cmp') base.eff = undefined; draw() } })
// リードだけの挿入の印の x: side 0 = 列の左端、1 = 右端、2 = 畳んだ区間（~）の中ほど。列が畳んだ区画（blk）に入っていれば区画の中の比例の位置
function baseInsX(ci: number, side: number): number | null { const B = base!; const kk = B.colItem[ci]; if (kk == null || kk < 0) return null; const it = B.items[kk]; const x0 = B.xs[kk], x1 = B.xs[kk + 1]
  if (it.kind === 'blk') { const n = it.ci1 - it.ci0 + 1; return x0 + (x1 - x0) * (ci - it.ci0 + (side === 0 ? 0 : side === 1 ? 1 : 0.5)) / n } return side === 0 ? x0 : side === 1 ? x1 : (x0 + x1) / 2 }
// 詰めた行はカーソルの列に掛かるリードに読み替える。要約の行は深さと違う塩基の内訳を足して null（行ごとの説明は出さない）
function hoverLine(B: BaseState, ln: BaseState['lines'][number], it: BItem, lines: string[]): BaseState['lines'][number] | null {
  const i0 = it.kind === 'col' ? it.ci : it.ci0, i1 = it.kind === 'col' ? it.ci : it.ci1
  if (ln.cov) { const C = readCov(B, ln.cov); let d = 0, m = 0; const tally = new Map<string, number>()
    B.rows.forEach((r, mi) => { const rd = (r as any).read; if (!rd || (ln.cov !== '*' && rkey(rd) !== ln.cov)) return; const ch = (B.norm[mi] || r.seq)[i0]; if (ch && ch !== '.' && ch !== '~') tally.set(ch, (tally.get(ch) || 0) + 1) })
    for (let i = i0; i <= i1; i++) { if (C.dep[i] > d) d = C.dep[i]; if (C.mis[i] > m) m = C.mis[i] }
    let dl = 0; for (let i = i0; i <= i1; i++) if (C.del[i] > dl) dl = C.del[i]
    const TL = it.kind === 'col' ? tallyLines(B, ln.cov, i0) : []   // 12-18: 全リードの鎖別の本数。あれば画面のリードの内訳の代わりに
    lines.push(`${ln.cov === '*' ? '全サンプル' : ln.cov} 要約（${C.n} 本）  深さ ${d}  欠失 ${dl}  基準と違う ${m}${d ? `（${Math.round(100 * m / d)}%）` : ''}${it.kind === 'col' && !TL.length ? '  内訳 ' + [...tally].sort((a, b) => b[1] - a[1]).map(([ch, c]) => `${ch === '-' ? '欠失' : ch}:${c}`).join(' ') : ''}`, ...TL)
    { const bl = it.kind === 'blk' ? C.bias.filter(c => c >= i0 && c <= i1).length : 0; if (bl) lines.push(`▼ 変異を支持するリードが片方の鎖に偏る列 ${bl}（Bases で列ごとの本数を見る）`) }
    { const rs = (B as any).readStat as { n: number; nPack: number; auto: boolean } | undefined   // 11-25: 要約になっている理由と、1 本ずつ見る方法（選択欄の説明と同じ）
      lines.push(rs && rs.auto ? `要約で出している: リード ${rs.n.toLocaleString()} 本を詰めても ${rs.nPack.toLocaleString()} 行で、120 行を超える（Auto の規則）。1 本ずつ見るには、バーの Reads の選択欄で Expand か Pack を選ぶ` : 'バーの Reads の選択欄で Summary を選んでいる。1 本ずつ見るには Expand か Pack') }
    return null }
  if (ln.pack) { const mi = ln.pack.find(m => { const [a, b] = readSpan(B, m); return i1 >= a && i0 <= b }); if (mi == null) { const sm = ln.sm ?? rkey((B.rows[ln.mi] as any).read); lines.push(`${sm === '*' ? '全サンプル' : sm}: この列に掛かるリードは無い`); return null } return { ...ln, mi } }
  return ln
}
// 塩基の段のホバー: 列（ノード・bp・位置）とその行の塩基・アレル
function baseHover(e: MouseEvent) {
  const B = base!; if (e.offsetX < LAB) { tip.style.display = 'none'; sendHover(null); if (B.hoverCi != null) { B.hoverCi = null; if (!baseHoverRepaint()) draw() } return }
  const px = e.offsetX - LAB + B.sx; const k = baseItemAt(px); if (k == null) { tip.style.display = 'none'; sendHover(null); if (B.hoverCi != null) { B.hoverCi = null; if (!baseHoverRepaint()) draw() } return }
  const it = B.items[k]; const ci = it.kind === 'col' ? it.ci : it.ci0; const gr = B.groups.find(gr => gr.g === it.g); const lines: string[] = [], head: string[] = []   // head＝その行の要点（先頭に出す）
  sendHover(gr ? gr.nodes.filter(n => /^n\d+$/.test(n)) : null)
  if (gr) lines.push(`ノード ${gr.nodes.slice(0, 4).map(segName).join(' / ')}${gr.nodes.length > 4 ? ` ほか ${gr.nodes.length - 4}` : ''}（${fmtbp(gr.bp)}）`)
  setHdr(B)
  if (oy(e) >= BH_BOX && oy(e) < BH_BOX + BH_BOXH) lines.push('ノードの行（濃い＝株で違うノードの群、↻＝2 回目の通過、灰青＝変異の無い群）')
  else if (BH_REF >= 0 && oy(e) >= BH_REF && oy(e) < BH_REF + BH_REFH) lines.push('基準の塩基（各行の · はこれと同じ）')
  else if (oy(e) >= BH_MARK && oy(e) < BH_MARK + BH_MARKH) lines.push('青緑＝参照が通る列、橙＝株で違う列')
  const kr = rowAt(oy(e))
  if (kr >= 0 && kr < B.lines.length && B.lines[kr].mi >= 0 && !B.lines[kr].cov) { baseLastMi = B.lines[kr].mi; const vt = baseVep.get(baseLastMi); if (vt) { for (let c = (it.kind === 'col' ? it.ci : it.ci0); c <= (it.kind === 'col' ? it.ci : it.ci1); c++) { const ks = [...extResults.entries()].find(([kk2, rs]) => kk2.startsWith('var:') && vt.get(c) && rs.some(r => r.service === 'VEP' && r.short === vt.get(c))); if (ks) { head.push(`VEP（このブラウザで問い合わせ）: ${ks[1].find(r => r.service === 'VEP')!.long}`); break } } } }
  { const AH = annH(B); const A = B.ann; if (AH && A && oy(e) >= BH_A && oy(e) < BH_A + AH) {   // 注釈の帯
    const c0 = it.kind === 'col' ? it.ci : it.ci0, c1 = it.kind === 'col' ? it.ci : it.ci1; let rp = -1; for (let c = c0; c <= c1; c++) if (A.refPos[c] >= 0) { rp = A.refPos[c]; break }
    lines.push(rp >= 0 ? `参照 ${A.contig}:${fmt(rp + 1)}` : '参照が通らない列（注釈なし）')
    if (oy(e) < BH_A + ANN_REP_H) { let rk = -1; for (let c = c0; c <= c1 && rk < 0; c++) rk = A.rep[c]; if (rk >= 0) { const r = A.reps[rk]; lines.push(`反復 ${r.name}（${r.cls}、${fmtbp(r.e - r.s)}）`) } else lines.push('反復なし') }
    else { const si = Math.floor((oy(e) - BH_A - ANN_REP_H) / ANN_VAR_H); const sm = A.samples[si]; if (sm) { let v: any = null, inb = false; for (let c = c0; c <= c1; c++) { if (A.inBench.get(sm)![c]) inb = true; if (!v) v = A.varAt.get(sm)!.get(c) || null }
      lines.push(v ? `GIAB ${sm}: ${v.ref.length > 1 && !v.first ? '欠失の範囲' : `${v.ref}>${v.alt}`}（${/^1[/|]1$/.test(v.gt) ? 'ホモ' : 'ヘテロ'}）  ${A.contig}:${fmt(v.pos + 1)}` : (inb ? `GIAB ${sm}: 変異なし` : `GIAB ${sm}: 判定の範囲外`)) } } } }
  if (B.genes.length && showGenes()) {   // 遺伝子: 見出しのトラック（58..58+OGH）か、この行の遺伝子
    const inTrack = oy(e) >= BH_A + annH(B) && oy(e) < BH_A + annH(B) + OGH; const hid = kr >= 0 && kr < B.lines.length ? B.lines[kr].hid : -1
    const gs = inTrack ? B.genes : (B.genesByHid.get(hid) || []); const hit = gs.filter(bg => gCol(bg, ci)); const seenG = new Set<number>()
    for (const bg of hit) { if (seenG.has(bg.g.gid)) continue; seenG.add(bg.g.gid); const kd = gKind(bg, ci); lines.push(`遺伝子 ${bg.g.name || bg.g.locus}${bg.g.pseudo ? '（擬似）' : ''}: ${kd === 1 ? 'CDS' : kd === 2 ? 'エキソン' : 'イントロン・UTR'}  ${root!.haps[bg.g.hid].hap}`)
      if (!inTrack && lofKind(bg.g)) { lines.push(`  ${LOF_MARK_TEXT[lofKind(bg.g)!]}`); for (const l of vfxLines(bg.g)) lines.push(l) } }   // 11-28: 機能喪失の目安の行は内訳（Blocks のホバーと同じ）
  }
  const lnH = kr >= 0 && kr < B.lines.length ? hoverLine(B, B.lines[kr], it, head) : null
  if (lnH) { const ln = lnH; const row = B.rows[ln.mi]
    if (it.kind === 'blk') { const a = baseBlkAllele(it, ln.mi); const e2 = B.blk.get(it.ci0)!; head.push(`${row.label}: ${a === -3 ? 'どの株とも違う配列' : a < 0 ? '欠失（配列なし）' : a === 0 ? `多数派と同じ（${e2.counts[a]} 株）` : `アレル #${a + 1}（${e2.counts[a]} 株）`}`) }
    else { const ch = (B.norm[ln.mi] || row.seq)[it.ci]; const cmp = baseCmpSeq(); const rf = cmp.seq ? cmp.seq[it.ci] : undefined; const isInv = B.inv[ln.mi].has(it.ci)
      // 11-22: 1 行目に変異の種類（SNP A>G・欠失・挿入・逆位）。基準は Ref の選択（多数派か参照）
      const kind = ch === '.' ? '範囲の外' : ch === '~' ? '読んでいない' : !rf || rf === '.' || rf === '~' ? `塩基 ${ch === '-' ? '欠失' : ch}` : ch === rf ? '基準と同じ' : ch === '-' ? `欠失（基準 ${rf}）` : rf === '-' ? `挿入 ${ch}` : `SNP ${rf}>${ch}`
      head.push(`${row.label}: ${kind}${isInv ? '・逆位（逆向きに通る）' : ''}`) }
    { const rd = (row as any).read; if (rd) { head.push(`  リードの向き: ${row.strand === '-' ? '−（右→左。薄い紫の地）' : '＋（左→右）'}`); if (it.kind === 'col') for (const l of tallyLines(B, rkey(rd), it.ci)) head.push('  ' + l) } }
    for (const [ci2, side, isq, lab] of ((row as any).rins || []) as [number, number, string, string?][]) { const x = baseInsX(ci2, side); if (x != null && Math.abs(x - px) <= 4) head.push(lab ? `${lab} ${fmt(isq.length)} bp: ${isq.length > 60 ? isq.slice(0, 60) + '…' : isq}` : `リードだけの挿入 ${fmt(isq.length)} bp: ${isq.length > 60 ? isq.slice(0, 60) + '…' : isq}`) }
    { const cix = it.kind === 'col' ? it.ci : it.ci0; const bk = (B.brk[ln.mi] || []).find(b => Math.abs(b.ci - cix) <= 1); if (bk) head.push('  継ぎ目: 同じコンティグの離れた範囲をここで繋いだ') }
    { const lr = B.lofr?.get(ln.mi); if (lr) { const c0 = it.kind === 'col' ? it.ci : it.ci0, c1 = it.kind === 'col' ? it.ci : it.ci1   // 11-28: 事象の原因のノードの列
      for (const v of lr.evs) if (v.cols.some(c => c >= c0 && c <= c1)) head.push(`  ★${v.gene} ${vevText(v.e)}（${VEV_NAME[v.e[0]]}${v.e[5] & 1 ? '・9 割以上の株が同じ' : ''}）· 原因のノード ${v.node ? segName(v.node) : '?'}${vevWhere(v.e)}`) } }
    const BE = ensureEffects(); if (BE) { const EC = BE.code.get(ln.mi); const ec = EC ? (it.kind === 'col' ? EC[it.ci] : effMaxIn(EC, it.ci0, it.ci1)) : 0; const EI = BE.info.get(ln.mi)?.get(ci)
      if (ec) head.push(`  ${EFF[ec]}${EI ? ` p.${AA3[EI.ac] || EI.ac}${EI.k + 1}${AA3[EI.ar] || EI.ar}（${EI.gene}）` : ''}`)
      for (const L of BE.loci) { if (ci < L.cA || ci > L.cB) continue; const S = L.rows.get(ln.mi); if (!S || S.absent) continue; const cnt = ([['非同義', S.mis], ['終止獲得', S.nonsense], ['終止喪失', S.stopLost], ['開始喪失', S.startLost], ['フレームシフト', S.fs], ['インフレーム indel', S.inframe]] as [string, number][]).filter(([, n]) => n > 0).map(([t, n]) => `${t} ${n}`).join('・'); head.push(`  ${L.name}: ${S.lof ? '★機能喪失の目安・' : ''}${cnt || '同義のみ'}`) } } }
  tip.style.display = 'block'; placeNearSoon(tip, e.clientX, e.clientY); tip.textContent = [...head, ...lines].join('\n')
  if (B.hoverCi !== ci) { B.hoverCi = ci; if (!baseHoverRepaint()) draw() }
}
$('minanch').addEventListener('change', () => { loadAtoms().then(loadRange) }); $('nblk').addEventListener('change', () => { blocks = makeBlocks(); if (($('order') as HTMLSelectElement).value === 'tree') hapOrder = treeOrder(); draw() })
for (const id of ['showcopies', 'showbounds', 'showreps', 'mode', 'showlines', 'showctg', 'showclip']) $(id).addEventListener('change', draw)
$('mode').addEventListener('change', () => { if (summ || ($('mode') as HTMLSelectElement).value === 'coord') scheduleRange(0) })   // 11-25: 要約は合意座標の並びだけ。各行の並びは全行を取り直す
$('showdup').addEventListener('change', () => scheduleRange(0))
$('cnexp').addEventListener('change', () => { if (base) { restoreRung = base.mode || 'node'; closeBase() } scheduleRange(0) })   // 12-14: 除外コンティグの通過を取り直す（Nodes・Bases なら、取り直した列で開き直す）
$('cnband').addEventListener('change', () => { cnvColsMemo = null; if (chkOn('tv_cnband')) void loadCnv().then(() => draw()); else draw() })   // 紫の印はサーバで計算するので取り直す（11-11: 既定では計算しない）
$('order').addEventListener('change', () => { reorder(); draw(); ensureBaseRows() })
$('onlysel').addEventListener('change', () => { onlySelBadge(); reorder(); draw(); ensureBaseRows() }); $('onlyattr').addEventListener('change', () => { reorder(); draw(); ensureBaseRows() })
$('selclear').addEventListener('click', () => selStore.clearStrains())
$('rung').addEventListener('change', () => { if (rungSel() !== 'blocks' && !cols) loadRange(); else draw() })
// 11-29: Tracks の Reads と、塩基の段のバーの Reads は同じ切り替え（片方を変えるともう片方も）。以前は別々で、塩基の段では Tracks の Reads が「出ない」と薄くなっていた
const syncReads = (from: 'treads' | 'breads') => { const v = ($(from) as HTMLInputElement).checked; const o = $(from === 'treads' ? 'breads' : 'treads') as HTMLInputElement | null; if (o && o.checked !== v) { o.checked = v; o.dispatchEvent(new Event('change')) } }
$('treads').addEventListener('change', () => { treadsKey = ''; void loadTReads(); syncReads('treads'); draw() })
// リードのサンプルの選択（10-30）: 名前で絞り込めるチェックの一覧。空＝全部。変えたらブロック・錨の列は取り直し、塩基の段は同じ段・位置で取り直す
function readSelLabel() { const al = readAllow(); const e = effReadSel(); $('rsamp').textContent = `${!readSel.length ? 'All samples' : readSel.length === 1 ? readSel[0] : `${readSel.length} samples`}${al ? ` · ${e[0] === READ_NONE ? 0 : e.length} shown` : ''} ▾`; $('rsamp').title = al ? '株を絞っている（表にある株だけ・選択した株だけ）ので、見えている株のサンプルのリードだけを出している' : '' }
function applyReadSel() { readSelLabel(); treadsKey = ''; void loadTReads(); if (base && (root as any)?.hasReads && ($('breads') as HTMLInputElement).checked) reopenBase(); else draw() }
function renderReadSel() {
  const box = $('rsbox'); const all: string[] = ((root as any)?.readSamples || []) as string[]; const q = ((box.querySelector('input[type=search]') as HTMLInputElement | null)?.value || '').toLowerCase()
  if (!box.querySelector('input[type=search]')) box.innerHTML = '<input type="search" placeholder="サンプル名…" style="width:100%;margin-bottom:4px"><div><button data-a="all">全部</button> <button data-a="none">選択を外す</button></div><div class="tv-rslist"></div>'
  const list = box.querySelector('.tv-rslist') as HTMLElement; const sel = new Set(readSel)
  list.innerHTML = all.filter(sm => !q || sm.toLowerCase().includes(q)).map(sm => `<label style="display:block;white-space:nowrap"><input type="checkbox" data-s="${sm}"${selStore.has(sm) ? ' checked' : ''}> ${sm}</label>`).join('') || '<i>リードが無い</i>'
}
$('rsamp').addEventListener('click', e => { e.stopPropagation(); const box = $('rsbox'); if (box.style.display === 'none') { box.style.display = 'block'; renderReadSel(); fitDown(box, 120) } else box.style.display = 'none' })
$('rsbox').addEventListener('click', e => { e.stopPropagation(); const a = (e.target as HTMLElement).dataset?.a; if (a) { readSel = []; renderReadSel(); applyReadSel() } })
$('rsbox').addEventListener('input', e => { if ((e.target as HTMLElement).matches('input[type=search]')) renderReadSel() })
$('rsbox').addEventListener('change', e => { const el = e.target as HTMLInputElement; const sm = el.dataset?.s; if (!sm) return; const st = new Set(readSel); if (el.checked) st.add(sm); else st.delete(sm); const all: string[] = (root as any)?.readSamples || []; readSel = all.filter(x => st.has(x)); applyReadSel() })
document.addEventListener('click', () => { const box = document.getElementById('tv_rsbox'); if (box) box.style.display = 'none' })
document.addEventListener('keydown', e => { if (e.key === 'Escape' && focusRead) clearFocusRead() })
{ const sel = $('gsrc') as HTMLSelectElement; try { const v = localStorage.getItem('amipa.trav.gsrc'); if (v === 'gff' || v === 'all' || v === 'proj' || v === 'both') sel.value = v } catch { /* 保存できなくてもよい */ }
  let prevSrc = sel.value
  sel.addEventListener('change', () => { try { localStorage.setItem('amipa.trav.gsrc', sel.value) } catch { /* 同上 */ }
    // 11-20: Projection・Both は backend が別の遺伝子の組を返すので取り直す（Annotation ⇄ GFF only は手元で絞るだけ）
    const refetch = !((prevSrc === 'all' || prevSrc === 'gff') && (sel.value === 'all' || sel.value === 'gff')); prevSrc = sel.value
    if (refetch && !base) { loadRange(); return }
    applyGeneSrc(); glRef.gl?.reset()
    if (base) { baseGenesReq = ++baseGenesSeq; base.eff = undefined; void loadBaseGenes(base); return }
    draw() }) }
$('genes').addEventListener('change', () => { if (base) { if (showGenes() && !base.genes.length) { baseGenesReq = ++baseGenesSeq; void loadBaseGenes(base) } else draw(); return } draw() })   // 11-29: 遺伝子は Genes の入り切りに関わらず取っている（loadRange）ので描き直すだけ。以前は遺伝子が届く前や遺伝子の無い範囲で入れると範囲を全部読み直し（前の要求も取り消し）、ヒト v2 で数十秒反映されなかった
$('insann').addEventListener('change', () => { if (!base && showIns() && !insItems.length) void loadIns(loading); else draw() })   // 11-29: 以前は受ける処理が無く、次に描き直すまで反映されなかった（切ったときは描き直す、入れたときは取りに行く）
$('sync').addEventListener('change', () => loadRange())
$('gfilter').addEventListener('change', () => loadRange())
$('cut').addEventListener('input', () => { const v = Number(($('cut') as HTMLInputElement).value); treeCut = v >= 100 ? null : Math.pow(1 - v / 100, 2); rowTarget = null; ($('rowtgt') as HTMLInputElement).value = ''; if (isTree()) { hapOrder = treeBase && treeRoot ? cutTree() : treeOrder(); draw(); updateNav(); updateBase() } })   // 棒の位置は木の横軸（平方根の尺度）
$('rowtgt').addEventListener('change', () => { const v = Math.floor(Number(($('rowtgt') as HTMLInputElement).value)); const on = v >= 1; if (!on) ($('rowtgt') as HTMLInputElement).value = ''
  if (applyFold(() => { rowTarget = on ? v : null; if (!on) { treeCut = null; ($('cut') as HTMLInputElement).value = '100' } }, false, true)) updateBase(); else ($('rowtgt') as HTMLInputElement).value = rowTarget == null ? '' : String(rowTarget) })
$('apart').addEventListener('change', () => applyFold(() => { /* 分け方だけ */ }, false, true)); $('keepsel').addEventListener('change', () => applyFold(() => { /* 同上 */ }, false, true))
$('keeptree').addEventListener('change', () => { if (keepTreeOn()) { keptTree = treeBase && isTree() ? treeBase : null; if (base) base.rowTree = null; if (isTree() && !keptTree) reorder() } else { keptTree = null; if (base) base.rowTree = null; reorder() } draw(); ensureBaseRows() })
$('foldreset').addEventListener('click', e => { e.stopPropagation(); applyFold(() => { foldRules = []; pulled.clear() }, true, true) })
$('cut').addEventListener('change', () => ensureBaseRows())   // 12-15: 棒を離したとき。足りない株があれば塩基段を開き直す
$('graphrange').addEventListener('click', () => { if (cb.onGraphRange) cb.onGraphRange(); else $('info').textContent = 'グラフの範囲を開く: 主画面でだけ使える' })
$('lgd').addEventListener('click', () => { const l = $('legend'); l.style.display = l.style.display === 'none' ? '' : 'none'; draw() })
// ---- 11-06 UI 見直し: バーの開くメニュー（株・グラフ連動）、並びの切り替え、表示する帯の欄 ----
// 11-16: 開いたメニューの下端を画面の見える所に収める（Windows のタスクバーの裏に回り込んで List の下側が隠れた）。
//   見える下端 = ブラウザの表示域と、画面の使える領域（タスクバーを除く）の小さい方。収まらなければメニューの中をスクロール
function fitPop(el: HTMLElement) { fitDown(el) }
for (const b of host.querySelectorAll<HTMLButtonElement>('[data-pop]')) b.addEventListener('click', e => { e.stopPropagation(); const id = b.dataset.pop!; for (const p of host.querySelectorAll<HTMLElement>('.tv-pop')) if (p.id !== id) p.style.display = 'none'; const el = document.getElementById(id)!; el.style.display = el.style.display === 'none' ? 'flex' : 'none'; if (el.style.display !== 'none') fitPop(el) })
const onPopDoc = (e: MouseEvent) => { for (const p of host.querySelectorAll<HTMLElement>('.tv-pop')) if (p.style.display !== 'none' && !p.parentElement!.contains(e.target as Node)) p.style.display = 'none' }
document.addEventListener('mousedown', onPopDoc)
// ホバーで出ている説明（キャンバスの文字は選べないので）を Ctrl+C / ⌘C でコピーする（11-11）。文字を選んでいるとき・入力欄にいるときは普通のコピー
const onCopyKey = (e: KeyboardEvent) => {
  if (!(e.ctrlKey || e.metaKey) || e.key.toLowerCase() !== 'c' || tip.style.display !== 'block') return
  const ae = document.activeElement as HTMLElement | null; if (ae && /^(INPUT|TEXTAREA|SELECT)$/.test(ae.tagName)) return
  if ((window.getSelection()?.toString() ?? '') !== '') return
  const t = tip.textContent ?? ''; if (!t) return
  e.preventDefault(); void navigator.clipboard?.writeText(t).then(() => { const old = $('info').textContent; $('info').textContent = 'Copied tooltip'; setTimeout(() => { if ($('info').textContent === 'Copied tooltip') $('info').textContent = old }, 1500) }).catch(() => { /* */ })
}
document.addEventListener('keydown', onCopyKey)
for (const b of host.querySelectorAll<HTMLButtonElement>('#tv_modeseg button')) b.addEventListener('click', () => { const sel = $('mode') as HTMLSelectElement; if (sel.value !== b.dataset.mode) { sel.value = b.dataset.mode!; sel.dispatchEvent(new Event('change')) } uiSync() })
const LANE_IDS = ['genes', 'treads', 'showctg', 'showclip', 'insann', 'showdup', 'cnband', 'cnexp', 'showlines', 'showcopies', 'showreps', 'showbounds']
// 11-29: 今の段・並びで描かない帯は薄くし、どこで出るかを添える（入れても何も変わらず「反映されない」と見えていた）。チェック自体は切り替えられる（好みは残す）
function laneWhyOff(k: string): string {
  const coord = ($('mode') as HTMLSelectElement).value === 'coord'
  if (base) return k === 'genes' || k === 'treads' || k === 'cnexp' ? '' : 'Nodes・Bases レベルでは出ない（Blocks・Anchors レベルで出る）'   // 11-29: Reads は塩基の段でも出る（上のバーの Reads と同じ切り替え）
  if (k === 'insann' && !(root as any)?.hasInsann) return 'この DB には挿入配列の分類（insann 工程）が無い'
  if (k === 'cnband' && root && !(root as any).hasCnv) return `この DB にはコピー数の索引 .cnv が無い（${(root as any).cnvWhy || 'amipa prep upgrade --only cnv で作れる'}）`
  if ((k === 'cnband' || k === 'cnexp') && !coord) return 'Consensus の並びで出る'
  if (k === 'showlines' && coord) return 'Per row の並びで出る'
  if ((k === 'treads' || k === 'showdup' || k === 'showreps' || k === 'showcopies') && !coord && !(summ && (k === 'showreps' || k === 'showcopies'))) return 'Consensus の並びで出る'
  return ''
}
function uiSync() {
  const mv = ($('mode') as HTMLSelectElement).value
  for (const b of host.querySelectorAll<HTMLButtonElement>('#tv_modeseg button')) { const on = b.dataset.mode === mv; b.classList.toggle('is-on', on); b.setAttribute('aria-checked', String(on)) }
  const link = ['sync', 'gfit', 'gfilter'].filter(k => ($(k) as HTMLInputElement).checked).length; $('linkbtn').classList.toggle('is-on', link > 0)
  for (const k of LANE_IDS) { const inp = $(k) as HTMLInputElement | null; const lb = inp?.closest('label') as HTMLElement | null; if (!lb) continue; const why = laneWhyOff(k)
    if (lb.dataset.t0 == null) lb.dataset.t0 = lb.title || ''; lb.style.opacity = why ? '0.45' : ''; lb.title = why ? `${why}${lb.dataset.t0 ? '\n' + lb.dataset.t0 : ''}` : lb.dataset.t0 }
  const ids = LANE_IDS.filter(k => (k !== 'treads' || $('lanereads').style.display !== 'none') && (k !== 'insann' || !!(root as any)?.hasInsann)); $('lanescnt').textContent = `${ids.filter(k => ($(k) as HTMLInputElement).checked).length}/${ids.length}`
}
for (const k of ['sync', 'gfit', 'gfilter', ...LANE_IDS]) $(k).addEventListener('change', uiSync)
const lanesRedraw = () => { requestAnimationFrame(() => draw()) }
// 表示する帯の欄（11-11）: 縦の帯のクリックで開閉する（開くと矢印が › に）。開いた欄は帯の横に並べる（重ねない）。前回の開閉を覚える
const setLanesOpen = (on: boolean) => { $('lanes').classList.toggle('is-open', on); $('lanesarrow').textContent = on ? '›' : '‹'; try { localStorage.setItem('amipa.trav.lanesOpen', on ? '1' : '0') } catch { /* */ } }
$('lanesbtn').addEventListener('click', () => setLanesOpen(!$('lanes').classList.contains('is-open')))
try { setLanesOpen(localStorage.getItem('amipa.trav.lanesOpen') === '1' || localStorage.getItem('amipa.trav.lanesPinned') === '1') } catch { /* */ }
// 11-11: Tracks の開け閉めなどで描画の枠の幅が変わったら描き直す（以前は窓の resize だけで、閉じても狭いまま空きが残った）
// 11-30: 窓の resize と枠の ResizeObserver の描き直しを 1 つにまとめる。以前は resize のたびに同期で draw し、同じフレームで RO からもう 1 回描いていた。
//   大きさが変わり続けている間は 120 ms に 1 回だけ描き、止まって 200 ms たったら最後に 1 回描く（窓の端のドラッグが重くならないように）
let lastWrapW = -1, lastWrapH = -1, sizeRaf = 0, sizeLastDraw = 0, sizeTail = 0
const sizeDraw = () => {
  sizeRaf = 0; sizeLastDraw = performance.now()
  const w = $('wrap').clientWidth, h = $('wrap').clientHeight
  const wChanged = w !== lastWrapW; lastWrapW = w; lastWrapH = h   // 同じ大きさでも描く（画面の倍率が変わったときなど）
  draw(); if (wChanged && summ && Math.abs(wPx() - summ.pxw) > 2) scheduleRange(300)   // 11-25: 要約は画素の列なので幅が変わったら取り直す
}
const onSizeChange = () => {
  clearTimeout(sizeTail); sizeTail = window.setTimeout(() => { if (!sizeRaf) sizeRaf = requestAnimationFrame(sizeDraw) }, 200)
  if (sizeRaf || performance.now() - sizeLastDraw < 120) return
  sizeRaf = requestAnimationFrame(sizeDraw)
}
window.addEventListener('resize', onSizeChange)
const wrapRO = new ResizeObserver(onSizeChange); wrapRO.observe($('wrap'))
// 11-27: ラベル欄の幅のつまみ（ラベル欄と本体の境目の細い縦帯）。ドラッグで幅を変え、ダブルクリックで見えている名前の最長に合わせる。
//   ドラッグ中は描き直すだけ（rAF、取り直さない）。離したら幅を覚え、要約（画素の列）は窓の幅が変わったときと同じく取り直す
const labGrip = document.createElement('div'); labGrip.title = 'ドラッグでラベル欄の幅を変える。ダブルクリックで見えている名前の長さに合わせる'
labGrip.style.cssText = 'position:absolute;top:0;bottom:0;width:7px;margin-left:-4px;cursor:col-resize;z-index:4'
$('wrap').parentElement!.appendChild(labGrip)
let labDrag: { x: number; w: number } | null = null, labRaf = 0
const paintGrip = (hot: boolean) => { const c = hot ? '#4c6ef5' : '#d5dbe1', w = hot ? 2 : 1; labGrip.style.background = `linear-gradient(to right, transparent 3px, ${c} 3px, ${c} ${3 + w}px, transparent ${3 + w}px)` }
const syncLabDom = () => { labGrip.style.left = LAB + 'px'; const d = $('ovw').querySelector('.ovin')?.firstElementChild as HTMLElement | null; if (d) d.style.width = LAB + 'px' }
function setLabW(w: number, final: boolean) {
  const L = TREEW + clampLabW(w); if (L !== LAB) { LAB = L; syncLabDom(); if (!labRaf) labRaf = requestAnimationFrame(() => { labRaf = 0; draw() }) }
  if (final) { try { localStorage.setItem('amipa.trav.labw', String(LAB - TREEW)) } catch { /* 保存できない環境 */ } if (summ && Math.abs(wPx() - summ.pxw) > 2) scheduleRange(300) }
}
const onLabMove = (e: MouseEvent) => { if (labDrag) setLabW(labDrag.w + e.clientX - labDrag.x, false) }
const onLabUp = (e: MouseEvent) => { window.removeEventListener('mousemove', onLabMove); window.removeEventListener('mouseup', onLabUp); if (!labDrag) return; const d = labDrag; labDrag = null; document.body.style.cursor = ''; paintGrip(false); setLabW(d.w + e.clientX - d.x, true) }
labGrip.addEventListener('mousedown', e => { if (e.button !== 0) return; e.preventDefault(); e.stopPropagation(); tip.style.display = 'none'; labDrag = { x: e.clientX, w: LAB - TREEW }; document.body.style.cursor = 'col-resize'; paintGrip(true)
  window.addEventListener('mousemove', onLabMove); window.addEventListener('mouseup', onLabUp) })
labGrip.addEventListener('dblclick', e => { e.preventDefault(); e.stopPropagation(); if (labMaxR > TREEW) setLabW(labMaxR - TREEW + 8, true) })
labGrip.addEventListener('mouseenter', () => paintGrip(true)); labGrip.addEventListener('mouseleave', () => { if (!labDrag) paintGrip(false) })
paintGrip(false); syncLabDom()
// 11-06: ブロックの数は設定の引き出し（App）から。保存した値を初めに入れる（URL の nblk があればそちらが勝つ）。錨の床は開発用（URL に ?dev=1）
{ try { const v = localStorage.getItem('amipa.trav.nblk'); if (v && Number(v) >= 1) ($('nblk') as HTMLInputElement).value = v } catch { /* 保存できない環境 */ } if (!new URLSearchParams(location.search).has('dev')) ($('minanchL') as HTMLElement).style.display = 'none' }
for (const [k, id] of [['mode', 'mode'], ['order', 'order'], ['nblk', 'nblk'], ['minanch', 'minanch'], ['rung', 'rung'], ['cut', 'cut']] as [string, string][]) { const v = PARAMS.get(k); if (v != null) ($(id) as HTMLInputElement).value = v }
for (const k of ['genes', 'sync', 'gfit', 'gfilter', 'showlines', 'showreps', 'showcopies', 'showbounds']) { const v = PARAMS.get(k); if (v != null) ($(k) as HTMLInputElement).checked = v === '1' }   // URL で再現できるように（撮影用）
{ const v = Number(($('cut') as HTMLInputElement).value); treeCut = v >= 100 ? null : Math.pow(1 - v / 100, 2) }
db = opts.db; if (!opts.page) { ($('sync') as HTMLInputElement).checked = true; $('legend').style.display = 'none' }
loadRoot()
// グラフ → パネル: ノード名を座標に直し、1 個なら前後 3,000 錨（原子の中）に寄る。多数（見えている範囲）なら 10〜90 パーセンタイルの範囲へ
async function locate(names: string[], single: boolean) {
  if (!root || !names.length) return
  // 塩基の段を見ているとき、グラフのクリック（1 ノード）は段を閉じずに、その列へ横に寄せて印を付ける（10-28: クリックで上の段に戻っていた）
  if (base && single) { const B = base; const ci = names.map(n => B.byNode.get(n)?.[0]).find(c => c != null); if (ci != null) { B.hoverCi = ci; const kk = B.colItem[ci]; const Wb = cv.parentElement!.clientWidth - LAB - 4; if (kk >= 0) B.sx = Math.max(0, Math.min(B.fullW - Wb, B.xs[kk] - Wb / 2)); draw() } return }
  // 11-05: グラフ → パネルは「全体図に示して、移るかはユーザが選ぶ」。以前は黙って範囲を移し、グラフも寄せ直していた
  //   （グラフ上で近いが合意座標では遠いノードの所で、クリックするとグラフが縮小した。複数の場所が混ざった画面では最大の連なりを勝手に開いた）
  if (single) {   // グラフでノードをクリック: 全体図に ▼ の印。表示範囲の中ならその位置に縦線、外なら案内だけ（▼ のクリックで移る）
    const j = await locateMany(names.slice(0, 50)); if (!j) return; const xs = j.nodes.filter(n => n.x >= 0 && !(n.kind === -2 && (n.frac ?? 1) < 0.5)).map(n => n.x).sort((a, b) => a - b)
    if (!xs.length) { $('info').textContent = `グラフ → パネル: ${names[0]} は Linear の横軸の位置を持たない（反復などで場所が 1 つに決まらないノード、または粗い層のスーパーノード）`; $('info').style.color = '#c0392b'; ovw.setMarker(null); return }
    const x = xs[Math.floor(xs.length / 2)]; ovw.setMarker(x, `${names[0]}  ${chromLabel(x)}`); setLocated([x])
    const inView = x >= view[0] && x <= view[1]
    $('info').style.color = ''; $('info').textContent = `グラフで選んだ ${names[0]}: ${chromLabel(x)}（x ${fmt(x)}）${inView ? '　表示範囲の中（縦線）' : '　表示範囲の外。全体図の ▼ をクリックするとそこへ移る'}`
    draw(); return
  }
  // 「グラフの範囲を開く」: 全体図の山を引き直し、山が 1 つ（または最大の山が 8 割以上）ならそこへ。複数なら全体図で選んでもらう
  const peaks = await refreshOverview(); const lt = peaks.filter(p => p.letter)
  if (!lt.length) { $('info').textContent = 'グラフ → パネル: 見えているノードに座標を持つものが無い（粗い層なら拡大すると引ける）'; $('info').style.color = '#c0392b'; return }
  if (lt.length === 1 || lt[0].share >= 0.8) { const q = lt[0]; const pad = Math.max(50, Math.round((q.x1 - q.x0) * 0.05)); goRange(Math.max(0, q.x0 - pad), Math.min(root.R - 1, q.x1 + pad), false); return }
  $('info').style.color = ''; $('info').textContent = `グラフに見えているノードは ${lt.length} か所に分かれる（${lt.map(p => `${p.letter} ${Math.round(p.share * 100)}%`).join('・')}）。全体図の山かグラフの札をクリックして選ぶ`
  const el = $('ovw'); el.style.outline = '2px solid #111'; setTimeout(() => { el.style.outline = '' }, 1200)
}
// 遺伝子の一覧（12-11、geneList.ts）: 表示範囲の遺伝子を 1 遺伝子 1 行に（以前の Gene PAV＝有無・コピー数の違う遺伝子群の表は、この一覧の「With differences」に含めた）。
//   右のパネル（ドットプロットと同じ場所。どちらか一方）。範囲を動かすと追従し、行のホバーで Linear の上にその遺伝子の範囲を重ね、クリックでその遺伝子へ移る
function glHover(r: [number, number] | null) {
  glRef.hl = r; if (drag) return
  og.clearRect(0, winTop, ov.width, winH)
  if (!r || !root || base || ($('mode') as HTMLSelectElement).value !== 'coord' || r[1] < view[0] || r[0] > view[1]) return
  const a = Math.max(LAB, X(Math.max(view[0], r[0]))), b = Math.min(LAB + wPx(), X(Math.min(view[1] + 1, r[1] + 1))); const w = Math.max(3, b - a), y0 = Math.max(winTop, TOP - 14 - ogTH), y1 = winTop + winH
  og.fillStyle = 'rgba(255,193,7,.2)'; og.fillRect(a - (w === 3 ? 1 : 0), y0, w, y1 - y0); og.strokeStyle = 'rgba(214,137,16,.9)'; og.lineWidth = 1.5; og.strokeRect(a - (w === 3 ? 1 : 0), y0, w, y1 - y0); og.lineWidth = 1
}
glRef.gl = mountGeneList($('glist'), {
  db: () => db, view: () => [view[0], view[1]], hapName: h => root?.haps[h]?.hap ?? `#${h}`, nHaps: () => root?.haps.length ?? 0, shown: () => filterHidSet(),
  gsetQ: () => gsetQ(), minAnchors: () => numOf('minanch', 50), fetchT: (u, i) => fetchT(u, i), fileBase: () => expBase(),
  go: (x0, x1, label) => { void goTarget({ kind: 'x', x0, x1 }, { label }); void (async () => { try { const j = await (await fetchT(`/api/trav/findgene?db=${encodeURIComponent(db)}&q=${encodeURIComponent(label)}&limit=20`)).json(); const g0 = ((j.genes || []) as GGene[]).find(x => x.name === label || x.locus === label); if (g0 && !gfoc.some(f => f.sid === g0.sid)) void addFocus([g0], true) } catch { /* 強調が出ないだけ */ } })() }, hover: glHover, onToggle: on => { if (on) closeRoute(); $('gpres').classList.toggle('is-on', on) },
})
;(window as any).__amipaGeneList = () => glRef.gl?.state() ?? null   // 試験用
if (PARAMS.get('gpres') === '1' || PARAMS.get('genelist') === '1') setTimeout(() => glRef.gl?.show(), 0)   // URL で一覧を開く（撮影用）
$('gpres').addEventListener('click', () => glRef.gl?.toggle())
// 書き出し（10-28）: FASTA。整列は列のとおり（- 欠失、. 範囲の外。表示の向き＝参照の向き）。実際の向きの整列は逆位の区間を株の向きの文字で。各株の配列はコンティグの向きの本当の配列（整列なし）
function baseExport(kind: string, which: string) {
  const B = base; if (!B) return
  let mis: number[] = which === 'shown' ? B.lines.flatMap(l => l.cov ? B.rows.map((_, i) => i).filter(i => (B.rows[i] as any).read && (l.cov === '*' || rkey((B.rows[i] as any).read) === l.cov)) : (l.pack || [l.mi])) : B.rows.map((_, i) => i)
  if (which === 'marked') { mis = B.rows.map((_, i) => i).filter(i => { const ln = B.lines.find(l => l.mi === i); return (ln && ln.hid >= 0) ? !!markOf(root!.haps[ln.hid].hap) : !!markOf(B.rows[i].label.split(' ')[0]) }); if (!mis.length) { alert('主画面でパス（株）を選んでから'); return } }
  const wrap = (t: string) => t.replace(/(.{80})/g, '$1\n').replace(/\n$/, '')
  const out: string[] = []
  for (const mi of mis) { const r = B.rows[mi] as any
    const hdr = `>${r.label.replace(/\s+/g, '_')} path=${r.path} strand=${r.strand}${(B.inv[mi] && B.inv[mi].size) ? ' inv_cols=' + B.inv[mi].size : ''}`
    const body = kind === 'seq' ? (r.hseq || r.seq.replace(/[-.~]/g, '')) : kind === 'alnt' ? (r.seqt || r.seq) : r.seq
    out.push(hdr + (kind === 'seq' ? ' (contig orientation, unaligned)' : ' (aligned, display orientation)'), wrap(body)) }
  const blob = new Blob([out.join('\n') + '\n'], { type: 'text/plain' }); const a = document.createElement('a'); a.href = URL.createObjectURL(blob)
  a.download = `${db.replace(/\.db$/, '')}_${Math.floor(view[0])}-${Math.ceil(view[1])}_${kind}.fa`; document.body.appendChild(a); a.click(); setTimeout(() => { URL.revokeObjectURL(a.href); a.remove() }, 1000)
}
$('breads').addEventListener('change', () => { syncReads('breads'); if (!base) return; const on = ($('breads') as HTMLInputElement).checked; if (on && (root as any)?.hasReads && !base.rows.some(r => (r as any).read)) reopenBase(); else draw() })   // リードを持たずに開いた段で入れたら取り直す（10-30）
$('breadmax').addEventListener('change', () => { if (base && ($('breads') as HTMLInputElement).checked && (root as any)?.hasReads) reopenBase() })
$('bann').addEventListener('change', () => { if (!base) return; if (annOn() && !base.ann && (root as any)?.hasAnn) void loadBaseAnn(base); else draw() })
$('bexp').addEventListener('change', () => { const el = $('bexp') as HTMLSelectElement; const k = el.value; el.value = ''; if (k) baseExport(k, ($('bexpw') as HTMLSelectElement).value) })
// 状態の書き出し・復元（Share view）: 表示範囲と主な設定。塩基の段は開いているかだけ（開いていれば復元時に開き直す）
const TRAV_SEL = ['mode', 'order', 'nblk', 'minanch', 'rung', 'cut', 'cmp', 'bmode']; const TRAV_CHK = ['onlysel', 'pinsel', 'pinref', 'onlyattr', 'genes', 'sync', 'gfit', 'gfilter', 'showlines', 'showreps', 'showcopies', 'showbounds', 'bdiff', 'bfold', 'treads', 'breads']
// ---- 地点への移動の API と地点の一覧（11-16）。設計 amipa-lab/plans/ui-redesign/trav-rows-worklist.md 3 ----
//   go（地点 → 合意座標 → Linear とグラフの移動）を一覧・コンソール（window.amipaLinear）・URL（?go= / ?list=）から同じに呼ぶ。一覧は go を順に呼ぶだけ
type GoResult = { ok: boolean; target: Target; resolved?: { x0: number; x1: number }; reason?: string; hits?: any[]; note?: string }
async function resolveTarget(t: Target): Promise<GoResult> {
  if (!root) return { ok: false, target: t, reason: 'DB を読み込み中' }
  const enc = encodeURIComponent
  try {
    if (t.kind === 'x') return { ok: true, target: t, resolved: { x0: Math.max(0, t.x0), x1: Math.min(root.R - 1, t.x1) } }
    if (t.kind === 'ref' || t.kind === 'path') {
      const qs = t.kind === 'ref' ? `chrom=${enc(t.chrom)}${t.ref ? '&ref=' + enc(t.ref) : ''}` : `path=${enc(t.path)}`
      const j = await (await fetchT(`/api/trav/refx?db=${enc(db)}&${qs}&start=${t.start}&end=${t.end}`)).json()
      if (!j.ok) return { ok: false, target: t, reason: j.reason || j.error || '見つからない' }
      // 11-23: 参照のこの区間が合意座標で離れた塊に分かれるとき（MAPT の逆位など）は、いちばん大きい塊を開き、ほかの塊は候補に
      const sp = Array.isArray(j.split) && j.split.length > 1 ? (j.split as { x0: number; x1: number; frac: number }[]).filter(c => c.frac >= 0.02) : null
      return { ok: true, target: t, resolved: { x0: j.x0, x1: j.x1 }, note: (j.gap ? `錨の無い所（最寄りの錨まで ${fmtbp(j.gapBp)}）` : '') + (sp && sp.length > 1 ? `横軸で ${sp.length} か所に分かれる（大きい所を開いた）` : '') + (j.index ? '' : '（索引 .refx が無いので粗い）'), hits: sp && sp.length > 1 ? sp.map(c => ({ x0: c.x0, x1: c.x1, name: `${Math.round(c.frac * 100)}%` })) : j.alts }
    }
    if (t.kind === 'gene') {
      const j = await (await fetchT(`/api/trav/findgene?db=${enc(db)}&q=${enc(t.name)}&limit=300`)).json()   // 索引の無い DB は株ごとの当たりなので多めに（60 だと 1 遺伝子の株で埋まった）
      let genes: { name: string; locus?: string; match?: string; x0: number; x1: number; places?: [number, number, number][] | null }[] = []
      if (j.genes) genes = (j.genes as any[]).filter(g => g.x0 >= 0)
      else { const by = new Map<string, any[]>(); for (const h of ((j.hits || []) as any[]).filter(h => h.x0 >= 0)) { const k = h.name || h.locus; if (!by.has(k)) by.set(k, []); by.get(k)!.push(h) }
        genes = [...by.entries()].map(([k, hs]) => ({ name: k, locus: hs[0].locus, x0: Math.min(...hs.map(h => h.x0)), x1: Math.max(...hs.map(h => h.x1)) })) }
      const q = t.name.toLowerCase(); const ex = genes.filter(g => g.match === 'exact' || (g.name || '').toLowerCase() === q || (g.locus || '').toLowerCase() === q)
      const pick = ex.length === 1 ? ex[0] : genes.length === 1 ? genes[0] : null
      if (!pick) return { ok: false, target: t, reason: genes.length ? `候補が ${genes.length} 個（${genes.slice(0, 5).map(g => g.name || g.locus).join(', ')}${genes.length > 5 ? '…' : ''}）` : '遺伝子が見つからない', hits: genes.slice(0, 20).map(g => ({ name: g.name, x0: g.x0, x1: g.x1 })) }
      const pl = pick.places && pick.places.length > 1 ? pick.places.reduce((a, b) => (b[2] > a[2] ? b : a)) : null
      return { ok: true, target: t, resolved: { x0: pl ? pl[0] : pick.x0, x1: pl ? pl[1] : pick.x1 }, note: pl ? `ほかに ${pick.places!.length - 1} か所（株の多い所を開いた）` : '', hits: pl ? pick.places!.map(p => ({ x0: p[0], x1: p[1], nhap: p[2] })) : undefined }
    }
    if (t.kind === 'node') { const ids = (await segIds(t.names)).filter((x): x is string => !!x); if (!ids.length) return { ok: false, target: t, reason: 'そのノード名はこのグラフに無い' }; const r = await locateMany(ids);   // 11-17: 元のセグメント名 → 内部名
      const xs = (r?.nodes || []).filter(n => n.x >= 0).map(n => n.x); if (!xs.length) return { ok: false, target: t, reason: 'ノードに座標が無い' }; return { ok: true, target: t, resolved: { x0: Math.min(...xs), x1: Math.max(...xs) }, note: `${xs.length}/${t.names.length} ノード` } }
  } catch (e) { return { ok: false, target: t, reason: String((e as Error).message || e) } }
  return { ok: false, target: t, reason: '不明な種類' }
}
async function goTarget(tt: Target | string, opt: { pad?: number; label?: string; stage?: 'node' | 'base' | null } = {}): Promise<GoResult> {
  const t = typeof tt === 'string' ? parseTarget(tt) : tt
  if (!t) { $('info').textContent = `読めない地点: ${tt}`; return { ok: false, target: { kind: 'gene', name: String(tt) }, reason: '読めない地点' } }
  const r = await resolveTarget(t); const lab = opt.label || targetText(t)
  if (!r.ok || !r.resolved || !root) { $('info').textContent = `${lab}: ${r.reason}`; draw(); return r }
  const { x0, x1 } = r.resolved; const pad = opt.pad ?? Math.max(200, 0.05 * (x1 - x0 + 1))
  if (base) { base = null; $('basegrp').style.display = 'none' }
  pushHist(); view = [Math.max(0, Math.floor(x0 - pad)), Math.min(root.R - 1, Math.ceil(x1 + pad))]; setLocated([x0, x1]); userMoved = true; explicitFit = true
  goRef = t.kind === 'ref' && !t.ref ? { chrom: t.chrom, start: t.start, end: t.end, v0: view[0], v1: view[1] } : null   // 11-23: 道筋の参照の窓（範囲を動かすまで）
  stageWant = opt.stage ?? null; stageNote = ''
  await loadRange(); stageWant = null; lastStageNote = stageNote
  $('info').textContent = `${lab}: 座標 ${fmt(x0)}–${fmt(x1)}${r.note ? '　' + r.note : ''}${stageNote ? '　' + stageNote : ''}`
  return r
}
function hapsMatching(names: string[]): number[] { if (!root) return []; const st = new Set(names); return root.haps.filter(h => st.has(h.hap) || matchHapToKey(h.hap, st) != null).map(h => h.hid) }
// 11-28: apiPin は右クリックと同じ固定の切り替え（選んだ株・リボンは変えない）
function apiPin(names: string | string[], on = true): number { if (!root) return 0; const ids = hapsMatching(Array.isArray(names) ? names : [names]); for (const h of ids) setPinned(root!.haps[h].hap, on); if (ids.length) { savePins(); draw() } return ids.length }
function apiOrder(spec: { group?: string; order?: 'tree' | 'name' }): boolean {
  if (spec.order) { ($('order') as HTMLSelectElement).value = spec.order }
  if (spec.group != null) { let v = spec.group === 'none' ? '' : spec.group; if (v.startsWith('attr:') && attrs && !/^attr:\d+$/.test(v)) { const i = attrs.cols.indexOf(v.slice(5)); v = i > 0 ? 'attr:' + i : '?' }
    grpSync(); const sl = $('grpby') as HTMLSelectElement; if (![...sl.options].some(o => o.value === v)) return false; sl.value = v; grpGeneSig = '' }
  reorder(); draw(); return true }
function apiSelect(names: string[], on = true): number { if (!root) return 0; const hs = hapsMatching(names).map(h => root!.haps[h].hap); selStore.setMany(hs, on); return hs.length }

type WL = { name: string; format: string; recs: WorkRecord[]; pos: number; show: Status | 'all'; stage?: 'auto' | 'node' | 'base' }
let wl: WL | null = null
const wlKey = () => 'amipa.worklist.' + db
function wlSave() { try { if (wl) localStorage.setItem(wlKey(), JSON.stringify(wl)); else localStorage.removeItem(wlKey()) } catch { /* 保存できない環境 */ } }
function wlRestore() { let w: WL | null = null; try { const v = localStorage.getItem(wlKey()); if (v) w = JSON.parse(v) } catch { /* */ } wl = w && Array.isArray(w.recs) ? w : null; listGroups = null; wlUi() }
function wlLoad(text: string, name: string): number {
  const r = parseWorklist(text, name)
  if (!r.records.length) { $('wlinfo').textContent = `${name}: 地点が読めない（${r.format}）`; return 0 }
  wl = { name, format: r.format, recs: r.records, pos: -1, show: 'todo' }; ($('wlshow') as HTMLSelectElement).value = 'todo'; wlSave(); wlUi(); void wlStep(1); return r.records.length
}
const wlVis = (r: WorkRecord) => !!wl && (wl.show === 'all' || r.status === wl.show)
async function wlStep(dir: 1 | -1): Promise<GoResult | null> {
  if (!wl) return null; const n = wl.recs.length
  for (let i = wl.pos + dir; i >= 0 && i < n; i += dir) if (wlVis(wl.recs[i])) return wlGo(i)
  $('wlcur').textContent = dir > 0 ? `（この先に ${wl.show === 'all' ? '' : wl.show + ' の'}地点は無い）` : '（この前に無い）'; return null
}
async function wlGo(i: number, ti = 0): Promise<GoResult | null> {
  if (!wl || !wl.recs[i]) return null; wl.pos = i; wlSave(); const r = wl.recs[i]
  listGroups = r.groups && Object.keys(r.groups).length ? r.groups : null
  grpSync(); const gs = $('grpby') as HTMLSelectElement
  if (listGroups && (gs.value === '' || gs.value === 'lg')) { gs.value = 'lg'; reorder() } else if (!listGroups && gs.value === 'lg') { gs.value = ''; reorder() } else if (gs.value === 'lg') reorder()
  const stg = r.stage || (wl.stage && wl.stage !== 'auto' ? wl.stage : null)
  wlUi(); const res = await goTarget(r.targets[ti] ?? r.targets[0], { label: `${i + 1}/${wl.recs.length} ${r.label}${r.targets.length > 1 ? ` [端 ${ti + 1}/${r.targets.length}]` : ''}`, stage: stg })
  wlUi(res); return res
}
function wlMark(st: Status) { if (!wl || wl.pos < 0) return; wl.recs[wl.pos].status = st; wl.recs[wl.pos].note = ($('wlnote') as HTMLInputElement).value; wlSave(); void wlStep(1) }
const WL_MARK: Record<Status, string> = { todo: '○', later: '★', skip: '–', done: '✓' }
function wlUi(res?: GoResult) {
  const bar = $('wlbar'); const has = !!wl; $('wlbtn').classList.toggle('is-on', has)   // 一覧を読み込んでいる間は List を青く（Link と同じ）
  bar.style.display = has ? 'flex' : 'none'; ($('wlexport') as HTMLButtonElement).disabled = !has; ($('wlclear') as HTMLButtonElement).disabled = !has
  if (!wl) { $('wlinfo').textContent = 'No list'; $('wllist').innerHTML = ''; ($('wlalt') as HTMLElement).style.display = 'none'; return }
  ($('wlstage') as HTMLSelectElement).value = wl.stage || 'auto'
  const cnt: Record<string, number> = { todo: 0, later: 0, skip: 0, done: 0 }; for (const r of wl.recs) cnt[r.status]++
  $('wlinfo').textContent = `${wl.name}（${wl.format}）${wl.recs.length} 地点: 未 ${cnt.todo}・後で ${cnt.later}・スキップ ${cnt.skip}・済 ${cnt.done}`
  const r = wl.recs[wl.pos]; const cur = $('wlcur')
  cur.textContent = r ? `${WL_MARK[r.status]} ${wl.pos + 1}/${wl.recs.length}  ${r.label}${res && !res.ok ? `　✗ ${res.reason}` : ''}` : `${wl.recs.length} 地点（▶ で始める）`
  cur.title = r ? [r.label, ...r.targets.map(targetText), ...(r.attrs ? Object.entries(r.attrs).map(([k, v]) => `${k}=${v}`) : []), ...(r.groups ? Object.entries(r.groups).map(([k, v]) => `${k}: ${v.length} 株`) : [])].join('\n') : ''
  ;($('wlnote') as HTMLInputElement).value = r ? r.note : ''; ($('wlend2') as HTMLElement).style.display = r && r.targets.length > 1 ? '' : 'none'; $('wlkeys').textContent = '[N]ext [P]rev [L]ater [S]kip [D]one' + (r && r.targets.length > 1 ? ' [E]nd 2' : '')
  const esc = (t: string) => t.replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' } as Record<string, string>)[c])
  if (res) {   // 候補（遺伝子の別の場所・同じ名前の候補・パスの別の断片）: 選ぶとその合意座標へ（11-16）
    const alt = $('wlalt') as HTMLSelectElement; const hs = (res.hits || []).filter((h: any) => Number.isFinite(h.x0) && Number.isFinite(h.x1))
    if (hs.length > (res.ok ? 0 : 0) && (hs.length > 1 || !res.ok)) {
      alt.innerHTML = `<option value="">${res.ok ? `ほかの候補 ${hs.length}` : `候補 ${hs.length} から選ぶ`}</option>` + hs.slice(0, 50).map((h: any, k: number) => `<option value="${h.x0}-${h.x1}">${esc(h.name || h.path || `場所 ${k + 1}`)}  ${chromLabel(h.x0)}${h.nhap ? ` · ${h.nhap} 株` : ''}${h.gap ? ' · 錨なし' : ''}</option>`).join('')
      alt.style.display = '' } else alt.style.display = 'none' }
  const vis = wl.recs.map((q, i) => [q, i] as const).filter(([q]) => wlVis(q)).slice(0, 500)
  $('wllist').innerHTML = vis.map(([q, i]) => `<div class="tv-wlit${i === wl!.pos ? ' cur' : ''}" data-i="${i}" title="${esc(q.targets.map(targetText).join('  ') + (q.note ? '\n' + q.note : ''))}">${WL_MARK[q.status]} ${i + 1}. ${esc(q.label)}${q.note ? ' 📝' : ''}</div>`).join('') || '<div class="tv-muted" style="padding:4px 6px">（この印の地点は無い）</div>'
}
$('wlload').addEventListener('click', e => { e.stopPropagation(); ($('wlfile') as HTMLInputElement).click() })
$('wlfile').addEventListener('change', async () => { const inp = $('wlfile') as HTMLInputElement; const f = inp.files?.[0]; inp.value = ''; if (!f) return
  try { let text: string; const DS = (globalThis as any).DecompressionStream
    if (/\.gz$/i.test(f.name)) { if (!DS) throw new Error('このブラウザは .gz を展開できない'); text = await new Response(f.stream().pipeThrough(new DS('gzip'))).text() } else text = await f.text()
    wlLoad(text, f.name.replace(/\.gz$/i, '')) } catch (err) { $('wlinfo').textContent = '読めない: ' + String((err as Error).message || err) } })
$('wlpastego').addEventListener('click', e => { e.stopPropagation(); const v = ($('wlpaste') as HTMLTextAreaElement).value; if (v.trim()) wlLoad(v, '貼り付け') })
$('wlexport').addEventListener('click', e => { e.stopPropagation(); if (!wl) return; const a = document.createElement('a'); a.href = URL.createObjectURL(new Blob([toJsonl(wl.recs)], { type: 'application/x-ndjson' })); a.download = wl.name.replace(/\.[^.]+$/, '') + '.worklist.jsonl'; document.body.appendChild(a); a.click(); a.remove(); setTimeout(() => URL.revokeObjectURL(a.href), 1000) })
$('wlclear').addEventListener('click', e => { e.stopPropagation(); wl = null; listGroups = null; wlSave(); grpSync(); if (grpSpec() === 'lg') { ($('grpby') as HTMLSelectElement).value = ''; reorder() } wlUi(); draw() })
$('wlstage').addEventListener('change', () => { if (!wl) return; wl.stage = ($('wlstage') as HTMLSelectElement).value as WL['stage']; wlSave() })
$('wlalt').addEventListener('change', () => { const v = ($('wlalt') as HTMLSelectElement).value; if (!v || !wl) return; const [a, b] = v.split('-').map(Number); const r = wl.recs[wl.pos]
  void goTarget({ kind: 'x', x0: a, x1: b }, { label: `${wl.pos + 1}/${wl.recs.length} ${r?.label ?? ''}（候補）`, stage: r?.stage || (wl.stage && wl.stage !== 'auto' ? wl.stage : null) }) })
// キー操作（11-16）: 一覧があるとき、入力欄の外で n/] 次・p/[ 前・l 後で・s スキップ・d 済・e もう一方の端
document.addEventListener('keydown', e => { if (!wl || e.ctrlKey || e.metaKey || e.altKey) return; const t = e.target as HTMLElement | null
  if (t && (t.isContentEditable || /^(INPUT|TEXTAREA|SELECT)$/.test(t.tagName))) return
  const k = e.key; const act = k === 'n' || k === ']' ? () => wlStep(1) : k === 'p' || k === '[' ? () => wlStep(-1) : k === 'l' ? () => wlMark('later') : k === 's' ? () => wlMark('skip') : k === 'd' ? () => wlMark('done') : k === 'e' && wl.pos >= 0 && wl.recs[wl.pos]?.targets.length > 1 ? () => wlGo(wl!.pos, 1) : null
  if (act) { e.preventDefault(); void act() } })
$('wlshow').addEventListener('change', () => { if (!wl) return; wl.show = ($('wlshow') as HTMLSelectElement).value as WL['show']; wlSave(); wlUi() })
$('wllist').addEventListener('click', e => { const el = (e.target as HTMLElement).closest('.tv-wlit') as HTMLElement | null; if (el) void wlGo(Number(el.dataset.i)) })
$('wlprev').addEventListener('click', () => { void wlStep(-1) }); $('wlnext').addEventListener('click', () => { void wlStep(1) })
$('wllater').addEventListener('click', () => wlMark('later')); $('wlskip').addEventListener('click', () => wlMark('skip')); $('wldone').addEventListener('click', () => wlMark('done'))
$('wlend2').addEventListener('click', () => { if (wl && wl.pos >= 0) void wlGo(wl.pos, 1) })
$('wlnote').addEventListener('change', () => { if (!wl || wl.pos < 0) return; wl.recs[wl.pos].note = ($('wlnote') as HTMLInputElement).value; wlSave(); wlUi() })
;(window as any).amipaLinear = {
  layout: () => ({ rowHids, rowTop, rowHgt, curOff, LAB, BLK, W: wPx(), pxw: summ ? summ.pxw : null, view: [view[0], view[1]] }),   // 11-26: 計測用（行の並び・位置。読むだけ）
  walks: (n: string) => openWalks(n),   // 11-17: パスの無いグラフの歩みの段（コンソール・試験用）
  route: (pn: string | null, axis?: string) => pn ? openRoute(pn, axis) : closeRoute(), hapRoute: (hap: string, axis?: string) => openHapRoute(hap, axis),   // 11-22: コンティグの道筋のパネル（コンソール・試験用。リボンは変えない）
  go: goTarget, resolve: (t: Target | string) => { const q = typeof t === 'string' ? parseTarget(t) : t; return q ? resolveTarget(q) : Promise.resolve({ ok: false, reason: '読めない地点' }) }, parse: parseTarget,
  // 11-25: 試験・撮影用。株の行の画面上の点（label＝行ラベル、piece＝その行で最初に見えている片の中央、below＝行の下の何も無い所）。本来の位置の行（写しでない）
  rowClient: (hap: string) => { if (!root) return null; const k0 = strainKey(hap); const hid = root.haps.findIndex(h => h.hap === hap || strainKey(h.hap) === k0); if (hid < 0) return null
    const k = base ? base.lines.findIndex(l => !l.pin && l.hid === hid) : rowHids.indexOf(hid, nPinRows); if (k < 0 || rowTop[k] == null) return null
    const r = cv.getBoundingClientRect(); const y = r.top + rowTop[k] - winTop + rowHgt[k] / 2
    const pcs = (lastPieces.get(hid) || []).slice().sort((a, b) => Math.abs(a.px1 - a.px0) > Math.abs(b.px1 - b.px0) ? -1 : 1)
    const pc = pcs[0]; return { label: { x: r.left + TREEW + 20, y }, piece: pc ? { x: r.left + (pc.px0 + pc.px1) / 2, y, pn: pc.tr.pn } : null, below: { x: r.left + LAB + 40, y: r.top + rowsBottom() - winTop + 12 } } },
  spanBp: () => spanC?.d ?? null,   // 12-11: 試験用（表示範囲の長さの応答）
  state: () => getState(), rung: () => curRung(), emph: () => emph ? emph.hids.size : 0,   // 11-25 改: 試験用
  // 12-15（linear-collapse-base）: 試験・計測用。株の選択を置き換える（名前の並び）、塩基段に送る株の数・株 × bp・畳みの代表数
  selectHaps: (names: string[]) => selStore.replace(names), hapNames: () => root ? root.haps.map(h => h.hap) : [],
  baseInfo: () => ({ cells: baseCells(), keep: baseHidSet()?.size ?? null, reps: hapOrder.length, groups: [...groupOf.values()].filter(g => g.length > 1).length, collapsed: collapsedNow(), open: base ? { haps: base.req?.keep?.size ?? null, rows: base.rows.length, cols: base.cols.length } : null, why: rungWhy('node'), sx: base ? base.sx : null, fullW: base ? base.fullW : null }),
  baseScrollTo: (sx: number) => { if (base) { base.sx = sx; draw() } return base ? base.sx : null },   // 12-15（linear-scroll）: 試験用。その位置で全部を描き直す（横スクロールの描き足しと比べる）
  rowsShown: () => base ? base.lines.filter(l => !l.pin && l.hid >= 0 && !(base!.rows[l.mi] as any)?.read && !l.cov).length : rowHids.length - nPinRows,
  readMode: () => base?.readMode ?? null,
  covRowClient: () => { if (!base) return null; const k = base.lines.findIndex(l => !!l.cov); if (k < 0 || rowTop[k] == null) return null; const w = $('wrap'); w.scrollTop = Math.max(0, rowTop[k] - TOP - 40); const r = cv.getBoundingClientRect(); return { x: r.left + LAB + 60, y: r.top + rowTop[k] - winTop + rowHgt[k] / 2, k } },   // 11-25: 試験用（要約の行）
  dragRow: async (hap: string, fx0: number, fx1: number) => { const rc = (window as any).amipaLinear.rowClient(hap); return rc }, 
  pin: apiPin, order: apiOrder, select: apiSelect, focusRead: (r: { aln: number; name: string; nodes: string[] } | null) => apiFocusRead(r),
  list: { load: wlLoad, next: () => wlStep(1), prev: () => wlStep(-1), goto: (i: number) => wlGo(i), mark: (st: Status) => wlMark(st), get: () => wl, convert: parseWorklist },
}

// ---- 書き出し（11-16）: 図（SVG・PNG）、系統樹（Newick）、データ（並び・通過の BED・ブロック × 株）----
const expBase = () => `${db.replace(/\.db$/, '')}_${Math.floor(view[0])}-${Math.ceil(view[1])}`
function saveBlob(name: string, blob: Blob) { const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = name; document.body.appendChild(a); a.click(); setTimeout(() => { URL.revokeObjectURL(a.href); a.remove() }, 1000) }
const saveText = (name: string, text: string, type = 'text/plain') => saveBlob(name, new Blob([text], { type }))
function exportFigure(kind: 'svg' | 'png') {
  if (!root) return
  const main = g; const png = kind === 'png' ? document.createElement('canvas') : null; const svg = kind === 'svg' ? new SvgContext(1, 1) : null
  const sc = png ? Math.max(1, Math.min(3, Math.floor(30000 / Math.max(1, fullH || 1000)))) : 1
  exportPass = { scale: sc, png, W: 0, H: 0 }; g = (svg ?? png!.getContext('2d')!) as unknown as CanvasRenderingContext2D
  try { drawCore(); drawPinMarks() } catch (e) { showErr('export', e) } finally { g = main; exportPass = null; draw() }
  const stage = curRung(); const name = `${expBase()}_${stage}`
  if (svg) { let txt = svg.serialize(`${db} ${Math.floor(view[0])}-${Math.ceil(view[1])} (${RUNG_NAME[stage]})`)
    if (usedSources.size) { const i = txt.indexOf('>', txt.indexOf('<svg')); const d = sourcesText().replace(/[&<>]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;' } as Record<string, string>)[c]); if (i > 0) txt = txt.slice(0, i + 1) + `<desc>${d}</desc>` + txt.slice(i + 1) }   // 11-24: この表示で使った外部資源と引用
    saveText(name + '.svg', txt, 'image/svg+xml') }
  else png!.toBlob(b => { if (b) saveBlob(name + `@${sc}x.png`, b) }, 'image/png')
  $('info').textContent = `書き出した: ${name}.${kind}${png ? `（${sc} 倍）` : ''}`
}
function exportNewick() {
  if (!root) return
  if (!treeRoot) { $('info').textContent = '樹形図が無い（Haplotypes の Order を Tree に）'; return }
  const q = (t: string) => /[\s(),:;'[\]]/.test(t) ? `'${t.replace(/'/g, "''")}'` : t
  const lab = (h: number) => q(root!.haps[h].hap)
  const rec = (c: Clade, ph: number): string => { const bl = Math.max(0, ph - c.h)
    const body = c.kids.length ? `(${c.kids.map(k => rec(k, c.h)).join(',')})` : c.leaves.length > 1 ? `(${c.leaves.map(h => `${lab(h)}:0`).join(',')})` : lab(c.leaves[0])
    return `${body}:${+bl.toPrecision(6)}` }
  const top = treeRoot; const txt = (top.kids.length ? `(${top.kids.map(k => rec(k, top.h)).join(',')})` : rec(top, top.h)) + ';\n'
  saveText(`${expBase()}_tree.nwk`, txt); $('info').textContent = `書き出した: 樹形図（葉 ${top.leaves.length}、枝の長さ＝併合の高さの差、${base ? '塩基の不一致率' : (cols && wantCols()) ? '錨の列のアレルの不一致率' : 'ブロックの有無・向きの不一致（bp 重み）'}）`
}
function exportRows() {
  if (!root) return; const ac = attrs ? attrs.cols.slice(1) : []
  const out = [['order', 'haplotype', 'sample', 'group', 'pinned', 'collapsed_members', ...ac].join('\t')]
  hapOrder.forEach((h, i) => { const hp = root!.haps[h].hap; const gm = groupOf.get(h); out.push([i + 1, hp, hp.split('#')[0], grpKeyOf.get(h) ?? '', isPinned(hp, h) ? 1 : 0, gm && gm.length > 1 ? gm.map(x => root!.haps[x].hap).join(',') : '', ...ac.map((_, c) => attrOf(h, c + 1) ?? '')].join('\t')) })
  saveText(`${expBase()}_rows.tsv`, out.join('\n') + '\n'); $('info').textContent = `書き出した: 並び ${hapOrder.length} 株`
}
const ctgName = (p: string) => contigOf(p)   // BED の染色体名: パス名の最後の # の後。GRCh38.chr22 のように株名が頭に付いていれば外す
async function exportBed() {
  if (!root) return
  const head = '#chrom\tstart\tend\thaplotype\tscore\tstrand\tpath\tcons_x0\tcons_x1\texact'
  if (cols && wantCols()) {   // 錨の列・塩基の段: 各行の窓の中の最初と最後の錨のトークンを、コンティグ上の位置に（.refx＋.xtiles で正確に）
    const rs = cols.rows.filter(r => r.tw0 >= 0); const items = rs.flatMap(r => [[r.pid, r.tw0], [r.pid, r.tw1]])
    let j: any = null; try { j = await (await fetchT('/api/trav/pathbp', { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify({ db, items, x0: Math.floor(view[0]), x1: Math.ceil(view[1]) }) })).json() } catch (e) { j = { error: String(e) } }
    const it = j && Array.isArray(j.items) ? j.items as { bp: number; len: number; exact: boolean }[] : null
    if (!it) { $('info').textContent = `BED: 位置を引けない（${j?.items?.error || j?.error || '?'}）。範囲を狭めて Anchors レベルで`; return }
    const out = [head]; let ne = 0; const pnOf = new Map<number, string>(); for (const q of rows) if (q.pn) pnOf.set(q.pid, q.pn)
    rs.forEach((r, k) => { const a = it[2 * k], b = it[2 * k + 1]; if (!a || !b || a.bp < 0 || b.bp < 0) return; const p = pnOf.get(r.pid) || String(r.pid)
      const s0 = Math.min(a.bp, b.bp), e0 = Math.max(a.bp + a.len, b.bp + b.len); const ex = a.exact && b.exact; if (!ex) ne++
      out.push([ctgName(p), s0, e0, root!.haps[r.hid].hap, 0, r.dir >= 0 ? '+' : '-', p, Math.floor(view[0]), Math.ceil(view[1]), ex ? 1 : 0].join('\t')) })
    saveText(`${expBase()}_traversals.bed`, out.join('\n') + '\n'); $('info').textContent = `書き出した: 通過 ${out.length - 1} 本（範囲の中の部分、コンティグの座標、0 始まり${ne ? `。${ne} 本は見積もり＝exact 0` : ''}）`; return
  }
  const out = [head]; let n = 0   // ブロックの段（範囲が広い）: 通過全体の座標（範囲で切らない）
  for (const r of rows) { if (!r.pn || r.cs == null || r.ce == null || r.x1 < view[0] || r.x0 > view[1]) continue
    out.push([ctgName(r.pn), Math.round(Math.min(r.cs, r.ce)), Math.round(Math.max(r.cs, r.ce)), root.haps[r.hid].hap, 0, r.dir >= 0 ? '+' : '-', r.pn, r.x0, r.x1, 0].join('\t')); n++ }
  saveText(`${expBase()}_traversals.bed`, out.join('\n') + '\n'); $('info').textContent = `書き出した: 通過 ${n} 本（Blocks レベルなので範囲で切らず通過全体。範囲の部分だけなら Anchors レベルまで狭める）`
}
function exportPav() {
  if (!root) return; const nb = blocks.length; if (!nb) { $('info').textContent = 'ブロックが無い'; return }
  const H = root.haps.length; const st = new Uint8Array(H * nb), cnt = new Uint16Array(H * nb)
  const dom = new Map<number, number>(); for (const r of rows) dom.set(r.pid, cdirOf(r.pid) ?? ((dom.get(r.pid) || 0) + r.dir * r.nanch))
  for (const r of rows) { const d = (dom.get(r.pid) || 0) >= 0 ? r.dir : -r.dir; for (let bi = blockAt(r.x0); bi < nb && blocks[bi].x0 <= r.x1; bi++) { const k = r.hid * nb + bi; const nv = d >= 0 ? 1 : 2; st[k] = st[k] === 0 ? nv : (st[k] === nv ? nv : 3); cnt[k]++ } }
  const out = [['haplotype', ...blocks.map(b => `B${b.id}:${b.x0}-${b.x1}`)].join('\t'), ['#bp', ...blocks.map(b => b.bp)].join('\t')]
  for (const h of hapOrder) out.push([root.haps[h].hap, ...blocks.map((_, bi) => { const k = h * nb + bi; const v = st[k]; return v === 0 ? '.' : (v === 1 ? '+' : v === 2 ? '-' : '±') + (cnt[k] > 1 ? cnt[k] : '') })].join('\t'))
  saveText(`${expBase()}_blocks.tsv`, out.join('\n') + '\n'); $('info').textContent = `書き出した: ブロック ${nb} × 株 ${hapOrder.length}（+ 順・- 逆・± 両方・. 無し・数字＝通過の回数）`
}
for (const b of host.querySelectorAll<HTMLButtonElement>('[data-exp]')) b.addEventListener('click', e => { e.stopPropagation(); ($('popexp') as HTMLElement).style.display = 'none'; const k = b.dataset.exp
  if (k === 'srcs') { saveFile(`${expBase()}_external_resources.txt`, sourcesText()); $('info').textContent = `書き出した: 外部資源 ${usedSources.size} 件と引用`; return }
  if (k === 'svg' || k === 'png') exportFigure(k); else if (k === 'nwk') exportNewick(); else if (k === 'rows') exportRows(); else if (k === 'bed') void exportBed(); else if (k === 'pav') exportPav()
  else if (k === 'aln') { if (!base) { $('info').textContent = 'アラインメントは Bases・Nodes レベルを開いてから'; return } baseExport('aln', (document.getElementById('tv_bexpw') as HTMLSelectElement | null)?.value || '') } })
;(window as any).amipaLinear && Object.assign((window as any).amipaLinear, { exportFigure, exportNewick, exportRows, exportBed, exportPav })

// ---- パスの無いグラフの歩みの段（11-17）: 選んだノードを通るリードから局所的な歩みを作り（/api/walks/msa、サーバの walks.ts）、塩基段に出す ----
//   歩み（合意＋別の道）を株に見立てた仮の root を作り、塩基段の描画（applyBase 以降）をそのまま使う。範囲の段（ブロック・錨の列）は無い
async function openWalks(name: string) {
  const my = ++loading; walkNode = name; $('busy').style.display = 'inline'; $('busy').textContent = 'Reads…'; $('info').style.color = ''; $('info').textContent = `${name}: そこを通るリードから局所的な歩みを作っている…`
  let d: any
  try { d = await (await fetchT('/api/walks/msa', { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify({ db, node: name, radius: walkRadius, reads: { max: numOf('breadmax', 200), ...(readSel.length ? { samples: readSel } : {}) } }) })).json() } catch (e) { d = { error: String(e) } }
  if (my !== loading) return; $('busy').style.display = 'none'
  if (d.error || !d.rows) { $('info').textContent = `${name}: ${d.error || '歩みを作れない'}`; $('info').style.color = '#c0392b'; return }
  const wr = (d.rows as any[]).filter(r => !r.read)
  root = { meta: {}, H: wr.length, R: Math.max(1, d.cols.length), total_bp: d.walks?.consensusBp ?? 0, haps: wr.map((r, i) => ({ hid: i, hap: String(r.label).replace(/ ·\d+$/, ''), ncontig: 1, nexcl: 0, bp: 0 })), atoms: [], bounds: [] }
  ;(root as any).hasReads = true
  baseOrder = root.haps.map(h => h.hid); hapOrder = baseOrder.slice(); view = [0, root.R - 1]; cols = null; rows = []
  const ci = (d.cols as any[]).findIndex(c => (c.nodes || []).includes(name))   // 選んだノードの列を中央に
  applyBase(d, [], `walks ${name}`, 'base', ci >= 0 ? ci : null)
  const w = d.walks || {}
  $('info').innerHTML = `パスの無いグラフ: ${name} を通るリード ${fmt(w.reads ?? 0)} 本から局所的な歩み ${w.nwalks ?? '?'} 本（合意 ${fmtbp(w.consensusBp ?? 0)}・列 ${fmt(d.cols.length)}${ci >= 0 ? `・${name} は列 ${fmt(ci)}` : `・${name} は列に無い`}・別の道 ${w.alleles ?? 0}）· ${fmt(w.msTotal ?? 0)} ms　範囲 前後 ${fmtbp(walkRadius)} <a href="#" data-walk="wide">広げる</a> <a href="#" data-walk="narrow">狭める</a>`
}
$('info').addEventListener('click', e => { const a = (e.target as HTMLElement).closest('[data-walk]') as HTMLElement | null; if (!a || !walkMode || !walkNode) return; e.preventDefault()
  walkRadius = a.dataset.walk === 'wide' ? Math.min(16000, walkRadius * 2) : Math.max(1000, Math.round(walkRadius / 2)); void openWalks(walkNode) })

function getState(): any { const st: any = { db, view: [Math.floor(view[0]), Math.ceil(view[1])], base: !!base, bmode2: base?.mode || null, rsamp: readSel, sel: {}, chk: {}, pins: [...pinnedHaps], fold: { r: foldRules.map(r => [r.m, [...r.s]]), p: [...pulled], n: rowTarget, a: ($('apart') as HTMLSelectElement).value, k: chkOn('tv_keepsel'), t: keepTreeOn() } }
  for (const k of TRAV_SEL) { const el = document.getElementById('tv_' + k) as HTMLInputElement | null; if (el) st.sel[k] = el.value }
  for (const k of TRAV_CHK) { const el = document.getElementById('tv_' + k) as HTMLInputElement | null; if (el) st.chk[k] = el.checked } return st }
function setState(st: any, tries = 0) { if (!st) return; if (!root || (st.db && st.db !== db)) { if (tries < 40) setTimeout(() => setState(st, tries + 1), 500); return }   // パネルが DB を読み終えるまで待つ
  if (Array.isArray(st.pins) && st.pins.length) { for (const h of st.pins) if (typeof h === 'string') setPinned(h, true); savePins() }   // 11-28: 右クリックの固定を戻す
  for (const [k, v] of Object.entries(st.sel || {})) { const el = document.getElementById('tv_' + k) as HTMLInputElement | null; if (el) el.value = String(v) }
  for (const [k, v] of Object.entries(st.chk || {})) { const el = document.getElementById('tv_' + k) as HTMLInputElement | null; if (el) el.checked = !!v }
  if (st.chk && 'treads' in st.chk) { const b = document.getElementById('tv_breads') as HTMLInputElement | null; if (b) b.checked = !!st.chk.treads }   // 11-29: 2 つの Reads は同じ切り替え（古い保存で食い違っていれば Tracks の方に合わせる）
  if (($('cut') as HTMLInputElement).value) $('cut').dispatchEvent(new Event('input'))
  { const f = st.fold; const ok = (a: unknown): number[] => Array.isArray(a) ? a.filter(h => Number.isInteger(h) && h >= 0 && h < root!.haps.length) : []; pulled.clear(); foldRules = []; rowTarget = null; keptTree = null   // 12-17: 枝の開閉。固定した木そのものは保存せず、戻した範囲で作り直す
    if (f) { for (const h of ok(f.p)) pulled.add(h); if (Array.isArray(f.r)) foldRules = f.r.filter((r: any) => ['close', 'open', 'all'].includes(r?.[0])).map((r: any) => ({ m: r[0], s: new Set(ok(r[1])) })); if (Number.isInteger(f.n) && f.n > 0) { rowTarget = f.n; ($('rowtgt') as HTMLInputElement).value = String(f.n) }
      if (typeof f.a === 'string' && [...($('apart') as HTMLSelectElement).options].some(o => o.value === f.a)) ($('apart') as HTMLSelectElement).value = f.a; ($('keepsel') as HTMLInputElement).checked = f.k !== false; ($('keeptree') as HTMLInputElement).checked = !!f.t } }
  if (Array.isArray(st.view) && st.view.length === 2) { view = [Math.max(0, Number(st.view[0])), Math.min(root.R - 1, Number(st.view[1]))]; userMoved = true }
  if (Array.isArray(st.rsamp)) { readSel = st.rsamp.map(String); readSelLabel() }
  if (st.base) { baseAutoState = true; pendingMode = st.bmode2 === 'base' ? 'base' : 'node' } blocks = makeBlocks(); void loadRange() }
let baseAutoState = false
async function apiFocusRead(r: { aln: number; name: string; nodes: string[] } | null) {
  if (!r) { clearFocusRead(false); return }
  focusRead = { aln: r.aln, name: r.name }
  const nodes = r.nodes.filter(n => /^n\d+$/.test(n)); if (!nodes.length) { draw(); return }
  focusNav = Date.now()
  { let idle = 0; for (let i = 0; i < 160 && idle < 3; i++) { await new Promise(ok => setTimeout(ok, 250)); idle = root && $('busy').style.display === 'none' ? idle + 1 : 0 } }   // パネルを開いた直後は最初の読み込みが終わるまで待つ（後から来た最初の範囲で上書きされないように）
  if (!root || !focusRead || focusRead.aln !== r.aln) return
  // リード全体で塩基の段が開けなければ（葉が上限を超える長いリード）、リードの真ん中の半分、4 分の 1 … に絞って開く
  let part = nodes, res: GoResult | null = null, frac = 1
  for (let t = 0; t < 4; t++) {
    const step = Math.max(1, Math.floor(part.length / 300)); const names = part.filter((_, i) => i % step === 0 || i === part.length - 1)   // 位置を引くのは 300 個まで（両端は必ず）
    res = await goTarget({ kind: 'node', names }, { pad: 100, stage: 'base', label: 'read ' + r.name })
    if (!res.ok || !focusRead || !/Bases レベルは開けない/.test(lastStageNote)) break
    const q = Math.floor(part.length / 4); part = part.slice(q, part.length - q); frac /= 2; if (part.length < 2) break
  }
  focusNav = Date.now()   // 終わってから少しの間も、グラフの寄せの後追いを無視する（下の graphMoved）
  if (focusRead) $('info').textContent = `リード ${r.name} を強調（橙の枠）` + (frac < 1 ? `・リードが長いので真ん中の約 ${Math.round(frac * 100)}% の範囲` : '') + '。Esc か、行の無い所のクリックで解除' + (res && !res.ok ? `　${res.reason ?? ''}` : '')
}
const onIvMove = (e: MouseEvent) => { if (!ivDrag) return; const r = cv.getBoundingClientRect(); ivDrag.px1 = Math.max(LAB, Math.min(r.width, e.clientX - r.left)); ivBandDraw() }
const onIvUp = () => { if (ivDrag) void ivDragEnd() }
window.addEventListener('mousemove', onIvMove); window.addEventListener('mouseup', onIvUp)
// 11-25: 行の下の何も無い所（canvas の外の地）のクリックでも いま調べているもの を外す
$('wrap').addEventListener('mousedown', e => { if (e.target === $('wrap') && e.button === 0) { if (focusRead) clearFocusRead(); selStore.clearFocus() } })
// 11-25: 選んだ株・いま調べているもの（selection.ts）の変化で描き直す。選んだ株が変わったら並び（Selected only・Selected first・写し）も
let selPrev = selStore.get()
const unsel = selStore.subscribe(() => { const cur = selStore.get(); const strainsChanged = cur.strains !== selPrev.strains; const focusChanged = cur.focus !== selPrev.focus; selPrev = cur
  if (!root) return
  if (focusChanged && emph) { const fk = cur.focus && cur.focus.kind === 'node' ? cur.focus.name : null; if (fk !== emph.focusKey) { emph = null; if (grpSpec() === 'emph') { ($('grpby') as HTMLSelectElement).value = ''; reorder() } } }
  if (strainsChanged) { updateSelInfo(); if (onlySel() || chkOn('tv_onlysel') || grpSpec() === 'sel') reorder(); else if (isTree() && treeBase && cladeOf.size && chkOn('tv_keepsel')) { hapOrder = cutTree(); ensureBaseRows() } draw() } else if (focusChanged) draw() })
{ // 写しの切り替え（Haplotypes ▾）。既定はどちらも入れる。ブラウザに覚える
  for (const [id, key, def] of [['pinsel', 'amipa.trav.pinsel2', false], ['pinref', 'amipa.trav.pinref', true]] as const) {   // 11-28: 選んだ株の写しは既定で切る（固定は右クリック）。以前の鍵の値は読まない
    const el = $(id) as HTMLInputElement; let v: string | null = null; try { v = localStorage.getItem(key) } catch { /* */ } el.checked = v == null ? def : v !== '0'
    el.addEventListener('change', () => { try { localStorage.setItem(key, el.checked ? '1' : '0') } catch { /* */ } draw() }) }
}
return { focusRead: apiFocusRead, getState, setState, setDb(d: string) { db = d; foldRules = []; pulled.clear(); keptTree = null; treeBase = null; cladeOf = new Map(); hapHits = new Set(); hfList = []; goWant = null; gfoc = []; gfRows = []; gfKey = ''; focusBar(); segSetDb(d); setLocated([]); lastReadSig = null; loadRoot() }, locateNodes(names: string[]) { if (walkMode) { if (names[0]) void openWalks(names[0]); return } if (!root) { walkPending = names[0] ?? null; return } void locate(names, true) }, openNames(names: string[]) { void locate(names, false) }, openRoute(pn: string) { void openRoute(pn) }, async extFor(path: string, start: number, end: number) { const v = ivExt.get(ivKey(path, start, end)); return v ? await v : null }, refHap() { return root ? ((root as any).refHap ?? null) : null }, async goTo(t: Target) {   // 11-25 改: Inspector の「Linear で見る」。その場所へ範囲を移し、今の段（Nodes・Bases）なら同じ段で開く
    const r = curRung(); const res = await goTarget(t, { stage: r === 'node' || r === 'base' ? r : null }); return !!res.ok }, emphasize(haps: string[] | null, label = '強調した株') {   // 11-25 改: 選んだ株を変えずに行を一時的に強調
    if (!root) return 0; if (!haps || !haps.length) { emph = null; draw(); return 0 }
    const keys = new Set(haps.map(h => strainKey(h))); const ks2 = new Set([...keys].map(k => k.replace(/#\d+$/, '')))
    const hids = new Set<number>(); root.haps.forEach((h, i) => { const k = strainKey(h.hap); if (keys.has(k) || ks2.has(k) || keys.has(k.replace(/#\d+$/, ''))) hids.add(i) })
    const f = selStore.get().focus; emph = { hids, label, focusKey: f && f.kind === 'node' ? f.name : null }
    $('info').textContent = `${label}: ${hids.size} 株の行を橙の枠で強調（選んだ株・リボンは変えない。Esc・別のものを調べると外れる。Group by の Emphasized first で先頭に）`
    grpOptSig = ''; draw(); return hids.size }, revealHap(name: string) {   // 11-25: 上部バーのチップ → その株の行へ（写しでなく本来の位置）
    if (!root) return false; const k0 = strainKey(name); const hid = root.haps.findIndex(h => strainKey(h.hap) === k0 || strainKey(h.hap).replace(/#\d+$/, '') === k0); if (hid < 0) return false; if (!goHap(hid)) return false   // 12-17: 畳まれていれば抜き出す
    $('info').textContent = `${root.haps[hid].hap} の行`; return true }, graphMoved() { if (graphMovedTimer) clearTimeout(graphMovedTimer); graphMovedTimer = setTimeout(() => { graphMovedTimer = null; locAC.abort(); locAC = new AbortController(); const sg = locAC.signal; void refreshOverview(sg); if (rangeMode === 'none' || base || Date.now() - focusNav < 3000) return; if (($('sync') as HTMLInputElement).checked) void rangeByLocate(loading, undefined, sg) }, 500) }, hoverPeak(l: string | null) { ovw.setHoverLetter(l) }, setFilter(on: boolean) { const el = $('gfilter') as HTMLInputElement; if (el.checked !== on) { el.checked = on; loadRange() } }, setNBlocks(n: number) { const el = $('nblk') as HTMLInputElement; if (el.value !== String(n)) { el.value = String(n); el.dispatchEvent(new Event('change')) } }, goPeak(l: string) { const q = lastPeaks.find(p => p.letter === l); if (q) goPeakQ(q) }, resetLinks() { ($('sync') as HTMLInputElement).checked = false; ($('gfilter') as HTMLInputElement).checked = false; cb.onRange?.(null); cb.onFilter?.(null); cb.onVisible?.(null) }, destroy() { unsel(); window.removeEventListener('pointermove', onWinHoverGuard); window.removeEventListener('blur', clearHover); document.removeEventListener('mouseout', onWinHoverOut); window.removeEventListener('mousemove', onIvMove); window.removeEventListener('mouseup', onIvUp); window.removeEventListener('mouseup', schedulePins); unfit.forEach(f => f()); wrapRO.disconnect(); loading++; document.removeEventListener('mousedown', onPopDoc); document.removeEventListener('keydown', onCopyKey); document.removeEventListener('keydown', onFindKey); ovw.destroy(); cb.onPeaks?.(null); window.removeEventListener('mouseup', onWinUp); window.removeEventListener('resize', draw); if (opts.page) { window.removeEventListener('error', onWinErr); window.removeEventListener('unhandledrejection', onWinRej) } host.innerHTML = '' } }

}

