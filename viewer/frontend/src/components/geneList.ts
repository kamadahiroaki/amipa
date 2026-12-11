// Linear の遺伝子の一覧（Genes パネル、12-11）。表示範囲の遺伝子を 1 遺伝子 1 行の表に（GET /api/trav/genelist）。
//   遺伝子のモデル（見出しの帯・各行の帯）は株ごとの写しを全部引くので、株の多い DB の広い窓では上限で出ない。一覧は株ごとの写しをサーバで
//   束ねたものだけを受け取るので、数 Mb・数百遺伝子の窓でも出せる。行の数が多いときは見えている行だけを描く（仮想スクロール）。
//   行のクリックでその遺伝子へ移り（Linear の地点の移動と同じ go）、ホバーで Linear の上にその遺伝子の範囲を重ねる。
import { saveFile, useSource, CITE } from './extAnnot'
import { fetchGeneCard, cardHtml, type CardIn, GENE_CARD_CSS } from './geneCard'

export interface GeneListCtx {
  db(): string
  view(): [number, number]
  hapName(hid: number): string
  nHaps(): number
  shown(): Set<number> | null                 // Linear に出している株（全部なら null）
  gsetQ(): string                              // 遺伝子の組（Tracks › Source）の問い合わせ
  minAnchors(): number
  fetchT(url: string, init?: RequestInit): Promise<Response>
  go(x0: number, x1: number, label: string): void
  hover(r: [number, number] | null): void
  fileBase(): string
  onToggle?(open: boolean): void               // 開いた・閉じた（ドットプロットのパネルを閉じる・ボタンの色）
}
type HList = number[] | string   // hid の配列、または base64 のビット列
type GRow = { k: string; name: string; locus?: string; type: string; product?: string; pseudo?: boolean; x0: number; x1: number; strand: string
  ref: { hid: number; path: string; chrom: string; start: number; end: number }; nhap: number; n: number; ci: number
  absent: HList; multi: HList; partial: HList; extra: HList; lof: HList; lofk?: Record<string, number>; refdiff?: HList; linked: boolean; other?: number; spread?: boolean
  fn?: string; cat?: number; cats?: number; eid?: number; fsym?: string }   // 12-11: 正式名・機能の分類（<db>.gfunc のある DB だけ）。cat は func.cats の番号、cats はビット列、eid は NCBI Gene の GeneID
type Func = { taxon: string; cats: { key: string; label: string }[]; sources: { name: string; version?: string; mtime?: string; license?: string; url?: string }[] }
type Resp = { x0: number; x1: number; source?: string; n?: number; ng?: number; H?: number; refHid?: number; covers?: string[]; genes: GRow[]; func?: Func; ms?: number; tooMany?: boolean; max?: number; unit?: string; error?: string; stale?: string[]; timeout?: boolean }
// 表示中の株で数え直した行
type Row = { g: GRow; cover: number; present: number; absent: number[]; multi: number[]; partial: number[]; lof: number[]; ndiff: number; typeKey: string; desc: string; catK: number }   // catK: 分類の番号（無ければ -1）

const ROW_H = 20
const esc = (t: string) => t.replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' } as Record<string, string>)[c])
const fmt = (n: number) => n.toLocaleString('en-US')
function decodeBits(b64: string): number[] { const t = atob(b64); const out: number[] = []; for (let i = 0; i < t.length; i++) { const v = t.charCodeAt(i); if (v) for (let k = 0; k < 8; k++) if (v & (1 << k)) out.push(i * 8 + k) } return out }
const hl = (v: HList | undefined): number[] => v == null ? [] : typeof v === 'string' ? decodeBits(v) : v
/** 種類の表示名（GFF の type・biotype をそのまま。蛋白質コードの別名だけ揃える） */
function typeKey(g: GRow): string { const t = (g.type || '').trim(); if (/^(cds|mrna|protein_coding|protein-coding)$/i.test(t)) return 'protein_coding'; if (!t || /^gene$/i.test(t)) return g.pseudo ? 'pseudogene' : 'gene'; return t }
/** 表の種類の列の略記（絞り込みの選択肢と TSV・ツールチップは元の名前） */
function shortType(t: string): string { if (t === 'protein_coding') return 'coding'; return t.replace(/^transcribed_/, 't_').replace(/^unprocessed_/, 'u_').replace(/^processed_/, 'p_').replace(/_pseudogene$/, '_pseudo') }
const LOFK: Record<string, string> = { fs: 'frameshift', trunc: 'truncated', nostart: 'no start', stop_gained: 'stop gained', start_lost: 'start lost', stop_lost: 'stop lost', lof: 'loss of function' }

export function mountGeneList(el: HTMLElement, ctx: GeneListCtx) {
  el.innerHTML = `<div class="gl-grip" title="ドラッグで一覧の幅を変える（ダブルクリックで既定の幅）"></div><div class="gl-head"><b>Genes</b><span class="gl-cnt"></span><span style="flex:1"></span>` +
    `<button class="ui-btn ui-btn-sm gl-tsv" title="今の絞り込みと並びのまま、表の行を TSV で保存する（株の名前の列つき）">TSV</button><button class="gl-x" title="閉じる" aria-label="閉じる">×</button></div>` +
    `<div class="gl-filt"><input type="search" class="ui-input ui-select-sm gl-q" placeholder="Filter name / description" title="名前・locus・正式名・産物の部分一致（大文字小文字は区別しない）">` +
    `<select class="ui-select ui-select-sm gl-type" title="種類（GFF の type・biotype）"><option value="">All types</option></select>` +
    `<select class="ui-select ui-select-sm gl-show" title="違いのある遺伝子だけに絞る（数えるのは Linear に出している株）"><option value="all">All</option><option value="diff">With differences</option><option value="lof">Loss of function</option></select>` +
    `<select class="ui-select ui-select-sm gl-cat" style="display:none" title="機能の分類（前処理で NCBI Gene と GO から付けた大まかな分類。表示はいちばん特徴的な 1 つ）"><option value="">All classes</option></select></div>` +
    `<div class="gl-catbar" style="display:none"></div>` +
    `<label class="gl-solo" style="display:none" title="ほかの株・参照の遺伝子と対応の無い注釈で、1 株にだけあるもの（株の注釈の新規の遺伝子など）。既定は隠す"><input type="checkbox" class="gl-solo-on"> <span></span></label>` +
    `<div class="gl-note"></div>` +
    `<div class="gl-th"><span></span><span data-s="name">Gene</span><span data-s="desc" class="gl-fxc" title="正式名（NCBI Gene）。無ければ GFF の産物名">Description</span><span data-s="cat" class="gl-fxc gl-catc" title="機能の分類（NCBI Gene の GO の注釈から。前処理で付けた）">Class</span><span data-s="type">Type</span><span data-s="pos">Position</span><span data-s="strand" title="参照（代表）の注釈の向き">Str</span>` +
    `<span data-s="haps" title="持つ株 / 遺伝子の範囲を通る株（Linear に出している株のうち）">Haps</span><span data-s="diff" title="持たない（−）・2 コピー以上（×）・一部だけ（~）の株の数">Diff</span><span data-s="lof" title="機能喪失の目安のある株の数">LoF</span></div>` +
    `<div class="gl-body"><div class="gl-sp"></div><div class="gl-rows"></div></div><div class="gl-card" style="display:none"></div>`
  const q = (s: string) => el.querySelector(s) as HTMLElement
  const body = q('.gl-body'), sp = q('.gl-sp'), rowsEl = q('.gl-rows'), note = q('.gl-note'), cnt = q('.gl-cnt')
  const inQ = q('.gl-q') as HTMLInputElement, selT = q('.gl-type') as HTMLSelectElement, selS = q('.gl-show') as HTMLSelectElement, solo = q('.gl-solo-on') as HTMLInputElement
  const selC = q('.gl-cat') as HTMLSelectElement, catBar = q('.gl-catbar'), card = q('.gl-card')
  let hasDesc = false, hasCat = false, cardAc: AbortController | null = null, cardK: string | null = null
  let open = false, data: Resp | null = null, ac: AbortController | null = null, timer: ReturnType<typeof setTimeout> | null = null, reqKey = '', loading = false
  let sortK = 'pos', sortDir = 1, rows: Row[] = [], shownSig = '', covers: number[][] = [], hoverK: string | null = null
  const H = () => data?.H ?? ctx.nHaps()

  function recount() {   // 表示中の株で数え直す（株の選択・絞り込みが変わったときも）
    if (!data) { rows = []; return }
    const S = ctx.shown(); const inS = (h: number) => !S || S.has(h)
    const cnt1 = (a: number[]) => S ? a.filter(inS) : a
    covers = (data.covers || []).map(decodeBits)
    rows = data.genes.map(g => { const cv = covers[g.ci] || []; const cover = S ? cv.filter(inS).length : cv.length
      const absent = cnt1(hl(g.absent)), multi = cnt1(hl(g.multi)), partial = cnt1(hl(g.partial)), lof = cnt1(hl(g.lof)), extra = cnt1(hl(g.extra))
      return { g, cover, present: cover - absent.length + extra.length, absent, multi, partial, lof, ndiff: absent.length + multi.length + partial.length + lof.length, typeKey: typeKey(g),
        desc: g.fn || g.product || '', catK: g.cat ?? -1 } })
    shownSig = S ? [...S].sort((a, b) => a - b).join(',') : 'all'
  }
  const catLabel = (k: number) => k < 0 ? 'No GO annotation' : (data?.func?.cats[k]?.label ?? `#${k}`)
  function filtered(withCat = true): Row[] {
    const t = inQ.value.trim().toLowerCase(), ty = selT.value, sh = selS.value, showSolo = solo.checked, ck = withCat && hasCat && selC.value !== '' ? Number(selC.value) : null
    const out = rows.filter(r => { const g = r.g
      if (ck != null && r.catK !== ck) return false
      if (!showSolo && isSolo(r)) return false
      if (ty && r.typeKey !== ty) return false
      if (sh === 'diff' && !r.ndiff) return false
      if (sh === 'lof' && !r.lof.length) return false
      if (t && !((g.name || '').toLowerCase().includes(t) || (g.locus || '').toLowerCase().includes(t) || r.desc.toLowerCase().includes(t))) return false
      return true })
    if (!withCat) return out
    const key: Record<string, (r: Row) => number | string> = { pos: r => r.g.x0, name: r => (r.g.name || '').toLowerCase(), type: r => r.typeKey, strand: r => r.g.strand, haps: r => r.present, diff: r => r.ndiff, lof: r => r.lof.length,
      desc: r => r.desc ? r.desc.toLowerCase() : '\uffff', cat: r => r.catK < 0 ? 1e9 : r.catK }   // 説明の無い行・分類の無い行は昇順で後ろに
    const f = key[sortK] || key.pos
    return out.sort((a, b) => { const u = f(a), v = f(b); const c = u < v ? -1 : u > v ? 1 : 0; return c * sortDir || a.g.x0 - b.g.x0 })
  }
  const isSolo = (r: Row) => !r.g.linked && r.g.nhap <= 1 && r.g.ref.hid !== data?.refHid
  let view: Row[] = []
  function hapList(a: number[], n = 8) { return a.slice(0, n).map(h => ctx.hapName(h)).join(', ') + (a.length > n ? ` ほか ${a.length - n}` : '') }
  function tipOf(r: Row): string { const g = r.g; const L: string[] = []
    L.push(`${g.name}${g.locus ? `（${g.locus}）` : ''}  ${g.type}${g.pseudo ? '・擬似' : ''}`)
    if (g.fn) L.push(`${g.fn}${g.fsym ? `（NCBI Gene: ${g.fsym}）` : ''}`)
    if (g.product && g.product !== g.fn) L.push(g.product)
    if (hasCat) L.push(`分類: ${catLabel(r.catK)}${g.cats ? (() => { const o = (data?.func?.cats || []).map((c, i) => (g.cats! >> i) & 1 && i !== r.catK ? c.label : '').filter(Boolean); return o.length ? `（ほかに ${o.join('・')}）` : '' })() : ''}`)
    if (g.ref.chrom) L.push(`${ctx.hapName(g.ref.hid)} ${g.ref.chrom}:${fmt(g.ref.start)}-${fmt(g.ref.end)}（${g.strand}、${fmt(g.ref.end - g.ref.start + 1)} bp）`)
    L.push(`Linear の横軸 ${fmt(g.x0)}–${fmt(g.x1)}${g.spread ? '（端の錨が横軸の離れた所にあり、幅が遺伝子の長さより桁で長い）' : ''}`)
    L.push(`持つ株 ${r.present} / 範囲を通る株 ${r.cover}（写し ${fmt(g.n)}）`)
    if (r.absent.length) L.push(`持たない ${r.absent.length}: ${hapList(r.absent)}`)
    if (r.multi.length) L.push(`2 コピー以上 ${r.multi.length}: ${hapList(r.multi)}`)
    if (r.partial.length) L.push(`一部だけ（参照との一致 80% 未満）${r.partial.length}: ${hapList(r.partial)}`)
    if (r.lof.length) L.push(`機能喪失の目安 ${r.lof.length}${g.lofk ? `（${Object.entries(g.lofk).map(([k, v]) => `${LOFK[k] ?? k} ${v}`).join('・')}）` : ''}: ${hapList(r.lof)}`)
    if (g.refdiff) L.push(`参照の側が外れ値の見込み（9 割以上の株が同じ事象）`)
    if (g.other) L.push(`横軸の離れた所にある写し ${g.other}`)
    if (!g.linked && g.nhap <= 1) L.push('ほかの株・参照の遺伝子と対応の無い注釈')
    L.push('クリックでこの遺伝子へ移る（左の ⓘ で詳細）')
    return L.join('\n') }
  function posText(g: GRow) { return g.ref.chrom ? `${g.ref.chrom}:${fmt(g.ref.start)}` : `x ${fmt(g.x0)}` }
  function paint() {   // 見えている行だけ
    const top = body.scrollTop, h = body.clientHeight || 300; const a = Math.max(0, Math.floor(top / ROW_H) - 5), b = Math.min(view.length, Math.ceil((top + h) / ROW_H) + 5)
    sp.style.height = view.length * ROW_H + 'px'; rowsEl.style.transform = `translateY(${a * ROW_H}px)`
    let html = ''
    for (let i = a; i < b; i++) { const r = view[i], g = r.g
      const dif = (r.absent.length ? `<i class="gl-a">−${r.absent.length}</i>` : '') + (r.multi.length ? `<i class="gl-m">×${r.multi.length}</i>` : '') + (r.partial.length ? `<i class="gl-p">~${r.partial.length}</i>` : '')
      html += `<div class="gl-r${hoverK === g.k ? ' hl' : ''}${cardK === g.k ? ' gl-sel' : ''}" data-i="${i}" title="${esc(tipOf(r))}"><span class="gl-i" title="詳細（MyGene.info・UniProt にこのブラウザから問い合わせる）">ⓘ</span><span class="gl-n${r.typeKey === 'protein_coding' ? ' pc' : ''}${g.pseudo ? ' ps' : ''}">${esc(g.name || '—')}</span>` +
        (hasDesc ? `<span class="gl-d">${esc(r.desc)}</span>` : '') + (hasCat ? `<span class="gl-c${r.catK < 0 ? ' gl-none' : ''}">${r.catK < 0 ? '' : esc(catLabel(r.catK))}</span>` : '') + `<span class="gl-t">${esc(shortType(r.typeKey))}</span><span class="gl-pos">${esc(posText(g))}</span>` +
        `<span>${g.strand === '-' ? '−' : g.strand}</span><span class="gl-h">${r.present}/${r.cover}</span><span>${dif}</span><span class="gl-l">${r.lof.length || ''}</span></div>` }
    rowsEl.innerHTML = html
  }
  function render() {
    if (!open) return
    const S = ctx.shown(); const sig = S ? [...S].sort((a, b) => a - b).join(',') : 'all'; if (sig !== shownSig) recount()
    // 種類の選択肢（数の多い順）
    const tc = new Map<string, number>(); for (const r of rows) if (solo.checked || !isSolo(r)) tc.set(r.typeKey, (tc.get(r.typeKey) || 0) + 1)
    const cur = selT.value; selT.innerHTML = `<option value="">All types</option>` + [...tc.entries()].sort((a, b) => b[1] - a[1]).map(([k, n]) => `<option value="${esc(k)}">${esc(k)} (${n})</option>`).join('')
    if (cur && !tc.has(cur)) { const o = document.createElement('option'); o.value = cur; o.textContent = `${cur} (0)`; selT.appendChild(o) } selT.value = cur
    const nSolo = rows.filter(isSolo).length; const sl = q('.gl-solo'); sl.style.display = nSolo ? '' : 'none'; (sl.querySelector('span') as HTMLElement).textContent = `Single-haplotype annotations without a match (${fmt(nSolo)})`
    if (hasCat) {   // 分類の選択肢と内訳（分類以外の絞り込みを掛けた行で数える。クリックでその分類に絞る）
      const base = filtered(false); const cc = new Map<number, number>(); for (const r of base) cc.set(r.catK, (cc.get(r.catK) || 0) + 1)
      const ord = [...cc.entries()].sort((a, b) => (a[0] < 0 ? 1 : 0) - (b[0] < 0 ? 1 : 0) || b[1] - a[1])
      const curC = selC.value
      selC.innerHTML = `<option value="">All classes</option>` + ord.map(([k, n]) => `<option value="${k}">${esc(catLabel(k))} (${n})</option>`).join('')
      if (curC !== '' && !cc.has(Number(curC))) { const o = document.createElement('option'); o.value = curC; o.textContent = `${catLabel(Number(curC))} (0)`; selC.appendChild(o) } selC.value = curC
      catBar.innerHTML = ord.length ? ord.map(([k, n]) => `<a data-c="${k}" class="${String(k) === curC ? 'on' : ''}" title="${String(k) === curC ? 'もう一度クリックで絞り込みを外す' : 'この分類だけに絞る'}">${esc(catLabel(k))} ${n}</a>`).join(' · ') : ''
    }
    view = filtered()
    for (const s of el.querySelectorAll<HTMLElement>('.gl-th [data-s]')) s.dataset.dir = s.dataset.s === sortK ? (sortDir > 0 ? '▲' : '▼') : ''
    const all = rows.length - (solo.checked ? 0 : nSolo)
    cnt.textContent = data ? (view.length === all ? `${fmt(all)} in view` : `${fmt(view.length)} of ${fmt(all)}`) + (S ? ` · ${S.size} haplotypes shown` : '') : ''
    paint()
  }
  function setNote(t: string, warn = false) { note.textContent = t; note.style.color = warn ? '#b9770e' : '' }
  async function load() {
    if (!open) return
    const [v0, v1] = ctx.view(); const key = `${ctx.db()}|${Math.floor(v0)}|${Math.ceil(v1)}|${ctx.gsetQ()}`
    if (key === reqKey && (data || loading)) { render(); return }
    reqKey = key; ac?.abort(); const my = ac = new AbortController(); loading = true
    setNote('読み込み中…'); const t0 = performance.now()
    try {
      const r = await ctx.fetchT(`/api/trav/genelist?db=${encodeURIComponent(ctx.db())}&x0=${Math.floor(v0)}&x1=${Math.ceil(v1)}&minanch=${ctx.minAnchors()}${ctx.gsetQ()}`, { signal: my.signal })
      const j = await r.json() as Resp; if (my !== ac) return
      loading = false
      if (!j || !Array.isArray(j.genes)) { data = null; rows = []; setNote(`一覧を作れない: ${(j as any)?.error ?? `応答が空（${r.status}）`}`, true); render(); return }
      if (j.tooMany) { data = null; rows = []; setNote(`範囲の遺伝子が多すぎる（${j.unit === 'genes' ? '遺伝子' : '株ごとの写し'} ${fmt(j.n ?? 0)} > ${fmt(j.max ?? 0)}）。範囲を狭める`, true); render(); return }
      if (j.error) { data = null; rows = []; setNote(`一覧を作れない: ${j.error}`, true); render(); return }
      data = j; shownSig = ''; recount(); setFx()
      setNote(`株ごとの写し ${fmt(j.n ?? 0)} を ${fmt(j.genes.length)} 遺伝子に束ねた（${Math.round(performance.now() - t0)} ms）${j.stale?.length ? '　索引が使えず遅い経路: ' + j.stale.join('・') : ''}`, !!j.stale?.length)
      body.scrollTop = 0; render()
    } catch (e) { if (my !== ac) return; loading = false; if ((e as any)?.name === 'AbortError') return; data = null; rows = []; reqKey = ''; setNote(`一覧を作れない: ${String((e as Error).message || e)}`, true); render() }
  }
  /** 正式名・分類の列を出すか（.gfunc のある DB、または GFF に産物名のある DB） */
  function setFx() {
    const d = !!data && (!!data.func || data.genes.some(g => !!g.product)), c = !!data?.func
    if (d !== hasDesc || c !== hasCat) {
      hasDesc = d; hasCat = c; el.classList.toggle('gl-fx', d); el.classList.toggle('gl-fxcat', c)
      let saved = 0; try { saved = Number(localStorage.getItem(W_KEY)) } catch { /* */ } if (!saved) setW(d ? W_DEF_FX : W_DEF)
    }
    selC.style.display = c ? '' : 'none'; catBar.style.display = c ? '' : 'none'; if (!c) selC.value = ''
    if (c) for (const s of data!.func!.sources) useSource({ name: s.name, version: s.version || s.mtime, how: '前処理で遺伝子の正式名・機能の分類を付けた（手元のファイル）', url: s.url, license: s.license,
      citation: /GO|Ontology|gene2go/.test(s.name) ? CITE.go : CITE.ncbigene })
  }
  function cardIn(r: Row): CardIn { const g = r.g; const cs = data?.func?.cats || []
    return { eid: g.eid, symbol: g.fsym || g.name || g.locus || '', taxon: data?.func?.taxon || undefined, fn: g.fn, product: g.product, cat: r.catK >= 0 ? catLabel(r.catK) : undefined,
      cats: g.cats ? cs.map((c, i) => (g.cats! >> i) & 1 ? c.label : '').filter(Boolean) : undefined } }
  async function openCard(r: Row) {
    cardAc?.abort(); const my = cardAc = new AbortController(); cardK = r.g.k; const ci = cardIn(r)
    card.style.display = ''; card.innerHTML = cardHtml(ci, null, true); paint()
    try { const o = await fetchGeneCard(ci, my.signal); if (my !== cardAc) return; card.innerHTML = cardHtml(ci, o, false) }
    catch (e) { if (my !== cardAc || (e as any)?.name === 'AbortError') return; card.innerHTML = cardHtml(ci, { ok: false, err: String((e as Error).message || e), go: { BP: [], MF: [], CC: [] }, diseases: [], at: '' }, false) }
  }
  function closeCard() { cardAc?.abort(); cardAc = null; cardK = null; card.style.display = 'none'; card.innerHTML = ''; paint() }
  function exportTsv() {
    if (!data) return
    const fx = !!data.func
    const head = ['name', 'locus', 'type', 'strand', 'ref_haplotype', 'ref_contig', 'ref_start', 'ref_end', 'x0', 'x1', 'haps_with_gene', 'haps_covering', 'absent', 'copies_2plus', 'partial', 'lof', 'lof_kinds', 'absent_haps', 'copies_2plus_haps', 'partial_haps', 'lof_haps', 'product']
      .concat(fx ? ['full_name', 'class', 'classes_all', 'ncbi_gene_id'] : [])
    const out = [head.join('\t')]
    const nm = (a: number[]) => a.map(h => ctx.hapName(h)).join(',')
    for (const r of view) { const g = r.g
      out.push([g.name, g.locus ?? '', g.type, g.strand, g.ref.chrom ? ctx.hapName(g.ref.hid) : '', g.ref.chrom, g.ref.chrom ? g.ref.start : '', g.ref.chrom ? g.ref.end : '', g.x0, g.x1, r.present, r.cover, r.absent.length, r.multi.length, r.partial.length, r.lof.length,
        g.lofk ? Object.entries(g.lofk).map(([k, v]) => `${k}:${v}`).join(',') : '', nm(r.absent), nm(r.multi), nm(r.partial), nm(r.lof), (g.product ?? '').replace(/[\t\n]/g, ' ')]
        .concat(fx ? [(g.fn ?? '').replace(/[\t\n]/g, ' '), r.catK < 0 ? '' : catLabel(r.catK), (data.func!.cats).map((c, i) => g.cats && (g.cats >> i) & 1 ? c.label : '').filter(Boolean).join(','), g.eid ?? ''] : []).join('\t')) }
    saveFile(`${ctx.fileBase()}_genes.tsv`, out.join('\n') + '\n'); setNote(`書き出した: ${fmt(view.length)} 遺伝子（今の絞り込みと並び。株の数は Linear に出している株で数えた）`)
  }
  // 幅（左端のつまみをドラッグ。ブラウザに残す）
  const W_KEY = 'amipa.genelist.width', W_DEF = 470, W_DEF_FX = 720   // 正式名・分類の列があるときの既定は広く（利用者が幅を変えていればそのまま）
  const setW = (w: number) => { const v = Math.round(Math.max(340, Math.min(Math.max(360, window.innerWidth - 400), w))); el.style.width = v + 'px'; return v }
  try { const w = Number(localStorage.getItem(W_KEY)); if (w) setW(w) } catch { /* 保存できない環境 */ }
  const grip = q('.gl-grip')
  grip.addEventListener('mousedown', e => { e.preventDefault(); const x0 = e.clientX, w0 = el.getBoundingClientRect().width
    const mv = (ev: MouseEvent) => { setW(w0 + (x0 - ev.clientX)) }
    const up = () => { window.removeEventListener('mousemove', mv); window.removeEventListener('mouseup', up); try { localStorage.setItem(W_KEY, String(Math.round(el.getBoundingClientRect().width))) } catch { /* */ } paint() }
    window.addEventListener('mousemove', mv); window.addEventListener('mouseup', up) })
  grip.addEventListener('dblclick', () => { setW(hasDesc ? W_DEF_FX : W_DEF); try { localStorage.removeItem(W_KEY) } catch { /* */ } })
  // 操作
  body.addEventListener('scroll', () => paint())
  rowsEl.addEventListener('mousemove', e => { const d = (e.target as HTMLElement).closest('.gl-r') as HTMLElement | null; const r = d ? view[Number(d.dataset.i)] : null; const k = r ? r.g.k : null
    if (k === hoverK) return; hoverK = k; for (const x of rowsEl.querySelectorAll('.gl-r.hl')) x.classList.remove('hl'); if (d) d.classList.add('hl'); ctx.hover(r ? [r.g.x0, r.g.x1] : null) })
  rowsEl.addEventListener('mouseleave', () => { hoverK = null; for (const x of rowsEl.querySelectorAll('.gl-r.hl')) x.classList.remove('hl'); ctx.hover(null) })
  rowsEl.addEventListener('click', e => { const d = (e.target as HTMLElement).closest('.gl-r') as HTMLElement | null; if (!d) return; const r = view[Number(d.dataset.i)]; if (!r) return
    if ((e.target as HTMLElement).closest('.gl-i')) { void openCard(r); return }   // ⓘ は詳細だけ（移らない）
    ctx.hover(null); hoverK = null
    const g = r.g; ctx.go(g.x0, g.spread ? g.x0 : g.x1, g.name || g.locus || 'gene') })
  for (const s of el.querySelectorAll<HTMLElement>('.gl-th [data-s]')) s.addEventListener('click', () => { const k = s.dataset.s!; if (sortK === k) sortDir = -sortDir; else { sortK = k; sortDir = k === 'pos' || k === 'name' || k === 'type' || k === 'strand' ? 1 : -1 } render() })
  selC.addEventListener('change', () => render())
  catBar.addEventListener('click', e => { const a = (e.target as HTMLElement).closest('a[data-c]') as HTMLElement | null; if (!a) return; selC.value = selC.value === a.dataset.c ? '' : a.dataset.c!; body.scrollTop = 0; render() })
  card.addEventListener('click', e => { if ((e.target as HTMLElement).closest('.gc-x')) closeCard() })
  inQ.addEventListener('input', () => render()); selT.addEventListener('change', () => render()); selS.addEventListener('change', () => render()); solo.addEventListener('change', () => render())
  q('.gl-x').addEventListener('click', () => api.hide()); q('.gl-tsv').addEventListener('click', () => exportTsv())
  const api = {
    isOpen: () => open,
    show() { if (open) return; open = true; el.style.display = 'flex'; ctx.onToggle?.(true); reqKey = ''; void load() },
    hide() { if (!open) return; open = false; el.style.display = 'none'; ac?.abort(); ac = null; loading = false; ctx.hover(null); ctx.onToggle?.(false) },
    toggle() { if (open) api.hide(); else api.show() },
    /** 表示範囲が変わった（Linear の loadRange から）。開いているときだけ、少し待ってから引く（続けて動かすときは最後だけ） */
    onView() { if (!open) return; if (timer) clearTimeout(timer); timer = setTimeout(() => { timer = null; void load() }, 250) },
    /** 株の選択・絞り込みが変わった */
    onShown() { if (open) render() },
    reset() { closeCard(); data = null; rows = []; reqKey = ''; ac?.abort(); ac = null; loading = false; if (open) void load() },
    exportTsv,
    state: () => ({ open, loading, n: rows.length, shown: view.length, note: note.textContent, hasDesc, hasCat, catBar: catBar.textContent, card: card.style.display === 'none' ? null : card.textContent,
      rows: view.slice(0, 50).map(r => ({ name: r.g.name, x0: r.g.x0, x1: r.g.x1, present: r.present, cover: r.cover, ndiff: r.ndiff, lof: r.lof.length, desc: r.desc, cat: r.catK >= 0 ? catLabel(r.catK) : null })) }),
    /** 試験用: i 番目の行の詳細カードを開く */
    openCard: (i: number) => { const r = view[i]; if (r) void openCard(r) },
    setClass: (k: string) => { selC.value = k; render() },
  }
  return api
}
export const GENE_LIST_CSS = `
.tvpanel .tv-glist { flex-shrink:0; width:470px; display:flex; flex-direction:column; position:relative; border-left:1px solid var(--ui-border, #ddd); background:#fff; font:12px system-ui; min-height:0; }
.tvpanel .tv-glist .gl-grip { position:absolute; left:-3px; top:0; bottom:0; width:6px; cursor:ew-resize; z-index:5; }
.tvpanel .tv-glist .gl-grip:hover { background:rgba(31,99,198,.25); }
.tvpanel .tv-glist .gl-head { display:flex; align-items:center; gap:8px; padding:4px 8px; border-bottom:1px solid var(--ui-border, #eee); }
.tvpanel .tv-glist .gl-cnt { color:var(--ui-muted, #666); }
.tvpanel .tv-glist .gl-x { border:none; background:none; font-size:16px; cursor:pointer; color:#666; }
.tvpanel .tv-glist .gl-filt { display:flex; gap:4px; padding:4px 8px; }
.tvpanel .tv-glist .gl-q { flex:1; min-width:0; }
.tvpanel .tv-glist .gl-type { max-width:150px; }
.tvpanel .tv-glist .gl-solo { padding:0 8px 2px; color:var(--ui-muted, #555); cursor:pointer; }
.tvpanel .tv-glist .gl-note { padding:0 8px 4px; color:var(--ui-muted, #666); font-size:11px; min-height:14px; }
.tvpanel .tv-glist .gl-th, .tvpanel .tv-glist .gl-r { display:grid; grid-template-columns: 12px minmax(70px,1fr) 58px 116px 20px 58px 64px 28px; gap:4px; padding:0 8px; align-items:center; }
.tvpanel .tv-glist .gl-fxc { display:none; }
.tvpanel .tv-glist.gl-fx .gl-fxc:not(.gl-catc), .tvpanel .tv-glist.gl-fxcat .gl-catc { display:inline; }
.tvpanel .tv-glist.gl-fx .gl-th, .tvpanel .tv-glist.gl-fx .gl-r { grid-template-columns: 12px minmax(60px,.7fr) minmax(90px,1.6fr) 58px 104px 20px 52px 58px 28px; }
.tvpanel .tv-glist.gl-fx.gl-fxcat .gl-th, .tvpanel .tv-glist.gl-fx.gl-fxcat .gl-r { grid-template-columns: 12px minmax(60px,.7fr) minmax(90px,1.6fr) minmax(70px,.8fr) 58px 104px 20px 52px 58px 28px; }
.tvpanel .tv-glist .gl-i { color:#1f63c6; cursor:pointer; font-size:11px; text-align:center; }
.tvpanel .tv-glist .gl-i:hover { color:#0b3d91; }
.tvpanel .tv-glist .gl-d { color:#333; }
.tvpanel .tv-glist .gl-c { color:#555; }
.tvpanel .tv-glist .gl-r.gl-sel { background:#e8f0fc; }
.tvpanel .tv-glist .gl-cat { max-width:170px; }
.tvpanel .tv-glist .gl-catbar { padding:0 8px 4px; font-size:11px; color:#555; line-height:1.5; }
.tvpanel .tv-glist .gl-catbar a { cursor:pointer; color:#1f63c6; white-space:nowrap; }
.tvpanel .tv-glist .gl-catbar a:hover { text-decoration:underline; }
.tvpanel .tv-glist .gl-catbar a.on { color:#111; font-weight:600; background:#fff4d6; }
.tvpanel .tv-glist .gl-th { border-bottom:1px solid #ccc; font-weight:600; height:20px; }
.tvpanel .tv-glist .gl-th span { cursor:pointer; white-space:nowrap; user-select:none; }
.tvpanel .tv-glist .gl-th span[data-dir]:not([data-dir=""])::after { content:attr(data-dir); font-size:9px; margin-left:2px; }
.tvpanel .tv-glist .gl-body { flex:1; min-height:0; overflow:auto; position:relative; }
.tvpanel .tv-glist .gl-sp { position:absolute; left:0; top:0; width:1px; }
.tvpanel .tv-glist .gl-rows { position:relative; }
.tvpanel .tv-glist .gl-r { height:20px; cursor:pointer; border-bottom:1px solid #f1f1f1; }
.tvpanel .tv-glist .gl-r > span { overflow:hidden; text-overflow:ellipsis; white-space:nowrap; }
.tvpanel .tv-glist .gl-r:hover, .tvpanel .tv-glist .gl-r.hl { background:#fff4d6; }
.tvpanel .tv-glist .gl-n.pc { font-weight:600; }
.tvpanel .tv-glist .gl-n.ps { color:#888; }
.tvpanel .tv-glist .gl-t, .tvpanel .tv-glist .gl-pos { color:#555; }
.tvpanel .tv-glist .gl-h { text-align:right; font-variant-numeric:tabular-nums; }
.tvpanel .tv-glist .gl-r i { font-style:normal; margin-right:5px; font-variant-numeric:tabular-nums; }
.tvpanel .tv-glist .gl-a { color:#d62728; } .tvpanel .tv-glist .gl-m { color:#1f63c6; } .tvpanel .tv-glist .gl-p { color:#d68910; }
.tvpanel .tv-glist .gl-l { color:#8e0000; font-weight:600; text-align:right; }
` + GENE_CARD_CSS
