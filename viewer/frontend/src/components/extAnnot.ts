// 外部の注釈との接続（2026-11-24）。
//  1. 前処理で手元で付けた挿入配列の分類（<db>.insann、RepeatMasker＋Dfam・minimap2）の札・色・ツールチップ
//  2. 利用者のブラウザから直接外部のサービスに問い合わせる窓（サーバは中継しない）
//       ・Dfam の配列検索（https://dfam.org/api/searches、CORS 可）
//       ・Ensembl REST の VEP（https://rest.ensembl.org/vep/homo_sapiens/region、CORS 可、GRCh38 の VCF 行）
//       ・CORS の無いもの（NCBI BLAST・UCSC BLAT）は新しいタブへのフォーム送信だけ。結果のファイル（BLAST の表形式・JSON）は読み込める
//     どれも明示のボタンを押したときだけ。送る前に「N bp を <サービス> へ送る」を出して確かめる。結果はこのブラウザのメモリにだけ置く
//  3. 使った外部資源と引用（この表示で使った外部資源）の一覧
export type InsSource = { sid: number; kind: string; name: string; version: string; detail?: string; date?: string; license?: string; url?: string; citation?: string }
export type InsItem = { id: number; x0: number; x1: number; hid: number; pid: number; cs: number; ce: number; aid: number; strand: number; side: string; rc: string; rs: number; re: number; bp: number
  kind: string; label: string; rm_name: string | null; rm_cls: string | null; rm_div: number | null; rm_cov: number; rm_n: number; map_chrom: string | null; map_s: number | null; map_e: number | null
  map_strand: string | null; map_ident: number | null; map_cov: number | null; map_n: number; n_carrier: number; gc: number; src: string }

const fmtbp = (n: number) => n >= 1e6 ? (n / 1e6).toFixed(2) + ' Mb' : n >= 1e3 ? (n / 1e3).toFixed(1) + ' kb' : Math.round(n) + ' bp'
const fmtPos = (c: string, p: number) => `${c}:${p >= 1e6 ? (p / 1e6).toFixed(2) + 'M' : p >= 1e3 ? (p / 1e3).toFixed(1) + 'k' : p}`

// 種類 → 色（反復は大分類ごと）
const CLS_COLOR: Record<string, string> = { LINE: '#c0392b', SINE: '#e67e22', LTR: '#27ae60', DNA: '#8e44ad', RC: '#8e44ad', Retroposon: '#d35400', Satellite: '#7f8c8d', Simple_repeat: '#95a5a6', Low_complexity: '#bdc3c7', rRNA: '#16a085', tRNA: '#16a085', snRNA: '#16a085', scRNA: '#16a085', Unknown: '#a0522d' }
export function insColor(it: InsItem): string {
  if ((it.kind === 'repeat' || it.kind === 'simple' || it.kind === 'repeat_part') && it.rm_cls) return CLS_COLOR[it.rm_cls.split('/')[0]] ?? '#a0522d'
  return ({ copy: '#1f63c6', tandem: '#0d7c86', multicopy: '#5b6fd6', partial_copy: '#7fa3d9', novel: '#222', large: '#555', unclassified: '#c9ced2' } as Record<string, string>)[it.kind] ?? '#c9ced2'
}
export const INS_LEGEND: [string, string][] = [['LINE', CLS_COLOR.LINE], ['SINE', CLS_COLOR.SINE], ['LTR', CLS_COLOR.LTR], ['DNA', CLS_COLOR.DNA], ['単純反復・サテライト', CLS_COLOR.Satellite], ['参照の写し', '#1f63c6'], ['隣の直列重複', '#0d7c86'], ['参照に写しなし', '#222'], ['未分類（短い）', '#c9ced2']]

/** 札（短い）。ブラウザから得た結果があればそれを後ろに足す */
export function insLabel(it: InsItem, ext?: ExtResult[]): string {
  let s = it.label || (it.kind === 'unclassified' ? '' : it.kind)
  if (it.side === 'ref') s = (s ? s + ' ' : '') + '（参照だけ）'
  for (const r of ext || []) s += ` · ${r.service}: ${r.short}`
  return s
}

/** ツールチップの行（1 行目に要点、出典の行を最後に） */
export function insTooltip(it: InsItem, hap: string, ctg: string, sources: InsSource[], ext?: ExtResult[]): string[] {
  const out: string[] = []
  const what = it.side === 'ref' ? `参照だけにある配列 ${fmtbp(it.bp)}` : it.re > it.rs ? `挿入 ${fmtbp(it.bp)}（参照の ${fmtbp(it.re - it.rs)} を置き換える）` : `挿入 ${fmtbp(it.bp)}`
  out.push(`${hap}: ${what}${it.label ? ' — ' + it.label : ''}`)
  out.push(`  ${ctg} ${it.cs.toLocaleString('en-US')}–${it.ce.toLocaleString('en-US')}　参照 ${it.rc.includes('|') ? it.rc.replace('|', ' と ') + ' の継ぎ目' : fmtPos(it.rc, it.rs)}　同じ配列を持つ通過 ${it.n_carrier}`)
  if (it.rm_name) out.push(`  RepeatMasker: ${it.rm_name}（${it.rm_cls}）コンセンサスとの分岐 ${(it.rm_div ?? 0).toFixed(1)}%、反復が覆う割合 ${Math.round(100 * (it.rm_cov || 0))}%（当たり ${it.rm_n}）`)
  if (it.map_chrom) out.push(`  minimap2: ${fmtPos(it.map_chrom, it.map_s ?? 0)}（${it.map_strand}）一致 ${Math.round(100 * (it.map_ident ?? 0))}%、覆う割合 ${Math.round(100 * (it.map_cov ?? 0))}%${it.map_n > 1 ? `、同程度の写し ${it.map_n} か所` : ''}`)
  else if (it.kind !== 'large') out.push(it.side === 'ref' ? '  minimap2: 参照のほかの場所に当たりなし（自分自身の位置は除く）' : '  minimap2: 参照に当たりなし')
  for (const r of ext || []) out.push(`  ${r.service}（このブラウザで ${r.at} に問い合わせ）: ${r.long}`)
  const used = new Set(it.src.split(',').filter(Boolean).map(Number))
  const srcTxt = sources.filter(s => used.has(s.sid) && s.kind !== 'reference').map(s => `${s.name}${s.version ? ' ' + s.version : ''}`).join('、')
  if (srcTxt) out.push(`  出典: ${srcTxt}（前処理 ${sources[0]?.date ?? ''}、手元で実行）`)
  out.push('  クリック: 配列の保存・外部で調べる')
  return out
}

// ───────── このブラウザでの問い合わせの結果（メモリだけ） ─────────
export type ExtResult = { service: string; short: string; long: string; at: string; raw?: any }
export const extResults = new Map<string, ExtResult[]>()   // 鍵: 'ins:<id>' / 'var:<contig>:<pos>:<ref>:<alt>' / 'seq:<名前>'
export function addResult(key: string, r: ExtResult) { const a = extResults.get(key) || []; const i = a.findIndex(x => x.service === r.service); if (i >= 0) a[i] = r; else a.push(r); extResults.set(key, a) }

// ───────── 使った外部資源（出典と引用） ─────────
export type UsedSource = { name: string; version?: string; how: string; license?: string; url?: string; citation?: string; date?: string }
export const usedSources = new Map<string, UsedSource>()
export function useSource(s: UsedSource) { usedSources.set(s.name + '|' + s.how, { ...usedSources.get(s.name + '|' + s.how), ...s }) }
export const CITE = {
  dfam: 'Storer J, Hubley R, Rosen J, Wheeler TJ, Smit AF. The Dfam community resource of transposable element families, sequence models, and genome annotations. Mob DNA. 2021;12:2. doi:10.1186/s13100-020-00230-y',
  vep: 'McLaren W, Gil L, Hunt SE, Riat HS, Ritchie GRS, Thormann A, Flicek P, Cunningham F. The Ensembl Variant Effect Predictor. Genome Biol. 2016;17:122. doi:10.1186/s13059-016-0974-4',
  ensrest: 'Yates A, Beal K, Keenan S, McLaren W, Pignatelli M, Ritchie GRS, Ruffier M, Taylor K, Vullo A, Flicek P. The Ensembl REST API: Ensembl Data for Any Language. Bioinformatics. 2015;31(1):143-145. doi:10.1093/bioinformatics/btu613',
  blast: 'Altschul SF, Gish W, Miller W, Myers EW, Lipman DJ. Basic local alignment search tool. J Mol Biol. 1990;215(3):403-410. doi:10.1016/S0022-2836(05)80360-2',
  blat: 'Kent WJ. BLAT--the BLAST-like alignment tool. Genome Res. 2002;12(4):656-664. doi:10.1101/gr.229202',
  ucsc: 'Raney BJ, Barber GP, Benet-Pagès A, et al. The UCSC Genome Browser database: 2024 update. Nucleic Acids Res. 2024;52(D1):D1082-D1088. doi:10.1093/nar/gkad987',
  giab: 'Zook JM, McDaniel J, Olson ND, et al. An open resource for accurately benchmarking small variant and reference calls. Nat Biotechnol. 2019;37:561-566. doi:10.1038/s41587-019-0074-6',
}
export function sourcesText(): string {
  const out = ['# この表示で使った外部資源', '']
  for (const s of usedSources.values()) {
    out.push(`- ${s.name}${s.version ? ' ' + s.version : ''}（${s.how}${s.date ? '、' + s.date : ''}）${s.license ? ' ライセンス: ' + s.license : ''}${s.url ? ' ' + s.url : ''}`)
    if (s.citation) out.push(`    引用: ${s.citation}`)
  }
  if (usedSources.size === 0) out.push('（まだ無い）')
  return out.join('\n') + '\n'
}

// ───────── 間隔をあけて送る（サービスごと） ─────────
const lastAt = new Map<string, number>()
async function throttle(service: string, minMs: number) {
  const now = Date.now(); const t = Math.max(now, (lastAt.get(service) || 0) + minMs); lastAt.set(service, t)
  if (t > now) await new Promise(r => setTimeout(r, t - now))
}
export const LIMITS = { dfam: 50_000, vepVars: 200, vepAllele: 5_000, blat: 25_000, blast: 100_000 }

/** Dfam の配列検索（curated の閾値）。結果が出るまで間隔をあけて問い合わせる。onStatus に進み具合 */
export async function dfamSearch(fasta: string, organism: string, onStatus: (s: string) => void, signal?: AbortSignal): Promise<any> {
  await throttle('dfam', 3000)
  const body = new URLSearchParams({ sequence: fasta, organism, cutoff: 'curated' })
  const r = await fetch('https://dfam.org/api/searches', { method: 'POST', body, signal })
  const j = await r.json(); if (!j.id) throw new Error(j.message || `Dfam: ${r.status}`)
  onStatus(`Dfam: 受け付け ${j.id}`)
  for (let k = 0; k < 120; k++) {
    await new Promise(res => setTimeout(res, k < 3 ? 5000 : 15000)); if (signal?.aborted) throw new Error('取り消した')
    await throttle('dfam', 3000)
    const q = await fetch(`https://dfam.org/api/searches/${encodeURIComponent(j.id)}`, { signal }); const jq = await q.json()
    if (q.status === 200 && (jq.results || jq.hits)) return jq
    onStatus(`Dfam: ${jq.message || jq.status || q.status}（${k + 1} 回目の確認）`)
  }
  throw new Error('Dfam: 30 分待っても終わらない')
}
/** Dfam の結果の要約（当たりを bit score の順に） */
export function dfamSummary(j: any): { short: string; long: string } {
  const res = Array.isArray(j.results) ? j.results : [j]
  const hits: any[] = res.flatMap((r: any) => r.hits || [])
  const tr: any[] = res.flatMap((r: any) => r.tandem_repeats || [])
  if (!hits.length && !tr.length) return { short: '当たりなし', long: '当たりなし（curated の閾値）' }
  hits.sort((a, b) => (b.bit_score || 0) - (a.bit_score || 0))
  const top = hits[0]
  const short = top ? `${top.query}` : `${tr[0].type}`
  const long = hits.slice(0, 5).map(h => `${h.query}（${h.accession}、${h.type}、${h.ali_start}–${h.ali_end} ${h.strand}、E ${h.e_value}）`).join('、') + (tr.length ? `／縦列反復 ${tr.length}` : '')
  return { short, long }
}

/** Ensembl REST の版（release）を 1 回だけ引く */
let ensInfo: Promise<string> | null = null
export function ensemblRelease(): Promise<string> {
  if (!ensInfo) ensInfo = (async () => { try { await throttle('ensembl', 1000); const r = await fetch('https://rest.ensembl.org/info/data?content-type=application/json'); const j = await r.json(); return `release ${(j.releases || []).join(',')}` } catch { return '' } })()
  return ensInfo
}
/** VEP（GRCh38）。lines は VCF の 1 行（"8 12210000 . A AT . . ."）。200 行ずつ、1 秒以上あけて送る */
export async function vepRegion(lines: string[], signal?: AbortSignal): Promise<any[]> {
  const out: any[] = []
  for (let i = 0; i < lines.length; i += LIMITS.vepVars) {
    await throttle('ensembl', 1100)
    const req = () => fetch('https://rest.ensembl.org/vep/homo_sapiens/region', { method: 'POST', headers: { 'Content-Type': 'application/json', Accept: 'application/json' }, body: JSON.stringify({ variants: lines.slice(i, i + LIMITS.vepVars) }), signal })
    let r: Response; try { r = await req() } catch (e) { if (signal?.aborted) throw e; await new Promise(res => setTimeout(res, 3000)); await throttle('ensembl', 1100); r = await req() }   // 11-24: 1 回目が Failed to fetch で落ちたことがある。1 度だけやり直す
    const j = await r.json(); if (!r.ok) throw new Error(j.error || `VEP: ${r.status}`)
    out.push(...j)
  }
  return out
}
export function vepSummary(v: any): { short: string; long: string } {
  const tc: any[] = v.transcript_consequences || []
  const genes = [...new Set(tc.map(t => t.gene_symbol).filter(Boolean))]
  const pick = tc.find(t => t.canonical) || tc[0]
  const short = `${v.most_severe_consequence || '?'}${genes.length ? ' ' + genes.slice(0, 2).join('/') : ''}`
  const long = `${v.most_severe_consequence || '?'}${pick ? `（${pick.gene_symbol || pick.gene_id || ''} ${pick.transcript_id || ''} ${(pick.consequence_terms || []).join(',')}${pick.impact ? ' ' + pick.impact : ''}${pick.amino_acids ? ' ' + pick.amino_acids : ''}）` : ''}${v.colocated_variants?.length ? ` 既知 ${v.colocated_variants.map((c: any) => c.id).filter(Boolean).slice(0, 3).join(',')}` : ''}`
  return { short, long }
}

/** CORS の無いサービス: 新しいタブへフォームを POST する（このページは結果を受け取らない） */
export function formPost(url: string, fields: Record<string, string>) {
  const f = document.createElement('form'); f.method = 'POST'; f.action = url; f.target = '_blank'; f.rel = 'noopener'; f.style.display = 'none'
  for (const [k, v] of Object.entries(fields)) { const i = document.createElement('textarea'); i.name = k; i.value = v; f.appendChild(i) }
  document.body.appendChild(f); f.submit(); setTimeout(() => f.remove(), 1000)
}
export const blastPost = (fasta: string) => formPost('https://blast.ncbi.nlm.nih.gov/Blast.cgi', { PAGE_TYPE: 'BlastSearch', PROGRAM: 'blastn', BLAST_PROGRAMS: 'megaBlast', DATABASE: 'core_nt', QUERY: fasta, LINK_LOC: 'blasthome' })
export const blatPost = (fasta: string, ucscDb: string) => formPost('https://genome.ucsc.edu/cgi-bin/hgBlat', { userSeq: fasta, type: 'DNA', db: ucscDb, sort: 'query,score', output: 'hyperlink', Submit: 'submit' })

/** BLAST の結果ファイル（表形式 -outfmt 6/7、または NCBI の JSON（BlastOutput2））から問い合わせごとの最良の当たり */
export function parseBlast(text: string): Map<string, { subject: string; pident: number; len: number; evalue: string; bits: number; title?: string }> {
  const out = new Map<string, any>()
  const t = text.trim()
  if (t.startsWith('{')) {
    const j = JSON.parse(t); const reps = (j.BlastOutput2 || [j]).map((b: any) => b.report || b)
    for (const rp of reps) { const s = rp.results?.search; if (!s) continue; const q = s.query_title || s.query_id
      const h = s.hits?.[0]; if (!h) continue; const hs = h.hsps?.[0] || {}; const d = h.description?.[0] || {}
      out.set(String(q).split(/\s/)[0], { subject: d.accession || d.id, title: d.title, pident: hs.identity && hs.align_len ? 100 * hs.identity / hs.align_len : 0, len: hs.align_len || 0, evalue: String(hs.evalue ?? ''), bits: hs.bit_score || 0 }) }
    return out
  }
  for (const ln of t.split(/\r?\n/)) {
    if (!ln || ln[0] === '#') continue; const f = ln.split('\t'); if (f.length < 12) continue
    const q = f[0]; const bits = Number(f[11]); const cur = out.get(q)
    if (!cur || bits > cur.bits) out.set(q, { subject: f[1], pident: Number(f[2]), len: Number(f[3]), evalue: f[10], bits, title: f[12] })
  }
  return out
}

export const wrap80 = (s: string) => s.replace(/(.{80})/g, '$1\n').replace(/\n$/, '')
export async function copyText(t: string): Promise<boolean> { try { await navigator.clipboard.writeText(t); return true } catch { const ta = document.createElement('textarea'); ta.value = t; document.body.appendChild(ta); ta.select(); let ok = false; try { ok = document.execCommand('copy') } catch { /* */ } ta.remove(); return ok } }
export function saveFile(name: string, text: string) { const a = document.createElement('a'); a.href = URL.createObjectURL(new Blob([text], { type: 'text/plain' })); a.download = name; document.body.appendChild(a); a.click(); setTimeout(() => { URL.revokeObjectURL(a.href); a.remove() }, 1000) }

// ───────── 窓（ポップアップ） ─────────
export type ExtPanelOpts = {
  title: string; info: string[]                     // 見出しと説明（出典を含む）
  name: string                                      // FASTA の名前（保存のファイル名にも）
  getSeq: () => Promise<string>                     // 塩基列（綴りはサーバの手元のサイドカーから）
  organism?: string                                 // Dfam の organism（既定は参照の種から）
  ucscDb?: string | null                            // BLAT の db（hg38・dm6。無ければ BLAT を出さない）
  vcf?: () => Promise<{ lines: string[]; keys: string[]; note: string } | null>   // GRCh38 の VCF 行（VEP 用。無ければ VEP を出さない）
  resultKey: string                                 // 結果の鍵（札に出す）
  onResult: () => void                              // 結果が入ったら描き直す
}
let openPanel: HTMLElement | null = null
export function closeExtPanel() { if (openPanel) { openPanel.remove(); openPanel = null } }
export function openExtPanel(host: HTMLElement, clientX: number, clientY: number, o: ExtPanelOpts) {
  closeExtPanel()
  const el = document.createElement('div'); el.className = 'tv-extpanel'; openPanel = el
  el.style.cssText = 'position:fixed;z-index:60;background:#fff;border:1px solid #bbb;border-radius:6px;box-shadow:0 4px 18px rgba(0,0,0,.18);padding:8px 10px;font:12px/1.45 system-ui,sans-serif;max-width:560px;min-width:360px;max-height:70vh;overflow:auto'
  const esc = (t: string) => t.replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' } as Record<string, string>)[c])
  el.innerHTML = `<div style="display:flex;justify-content:space-between;gap:8px"><b>${esc(o.title)}</b><button data-a="x" class="ui-btn ui-btn-sm" title="閉じる">×</button></div>
    <div style="color:#444;white-space:pre-wrap;margin:4px 0 6px">${esc(o.info.join('\n'))}</div>
    <div style="display:flex;flex-wrap:wrap;gap:4px;margin-bottom:4px"><button data-a="save" class="ui-btn ui-btn-sm">FASTA を保存</button><button data-a="copy" class="ui-btn ui-btn-sm">FASTA をコピー</button></div>
    <div style="color:#666;margin:6px 0 2px">外部で調べる（このブラウザから直接送る。AMIPA のサーバは中継しない。結果はこのブラウザのメモリにだけ残る）</div>
    <div style="display:flex;flex-wrap:wrap;gap:4px"><button data-a="dfam" class="ui-btn ui-btn-sm" title="Dfam の配列検索（dfam.org、HMM、curated の閾値）。結果をこの画面の札に出す">Dfam</button>
      ${o.vcf ? '<button data-a="vep" class="ui-btn ui-btn-sm" title="Ensembl VEP（rest.ensembl.org、GRCh38）。変異の効果を札に出す">VEP（GRCh38）</button>' : ''}
      <button data-a="blast" class="ui-btn ui-btn-sm" title="NCBI BLAST の入力画面を新しいタブで開く（配列を入れた状態。実行はそのタブで）">BLAST（新しいタブ）</button>
      ${o.ucscDb ? `<button data-a="blat" class="ui-btn ui-btn-sm" title="UCSC BLAT（${esc(o.ucscDb)}）を新しいタブで開く">BLAT（新しいタブ）</button>` : ''}
      <button data-a="bload" class="ui-btn ui-btn-sm" title="BLAST の結果（表形式 -outfmt 6/7、または NCBI の JSON）を読み込み、札に出す">BLAST の結果を読む</button><input data-a="bfile" type="file" accept=".txt,.tsv,.json,.out" style="display:none"></div>
    <div data-a="confirm" style="display:none;margin-top:6px;padding:6px;background:#fff8e1;border:1px solid #f0d48a;border-radius:4px"></div>
    <div data-a="status" style="color:#555;margin-top:6px;white-space:pre-wrap"></div>`
  host.appendChild(el)
  const r = el.getBoundingClientRect(); el.style.left = Math.max(4, Math.min(window.innerWidth - r.width - 8, clientX + 8)) + 'px'; el.style.top = Math.max(4, Math.min(window.innerHeight - r.height - 8, clientY + 8)) + 'px'
  const q = (a: string) => el.querySelector(`[data-a="${a}"]`) as HTMLElement
  const status = (t: string) => { q('status').textContent = t }
  let seqP: Promise<string> | null = null; const seq = () => (seqP ??= o.getSeq())
  const fasta = async () => `>${o.name}\n${wrap80(await seq())}\n`
  const confirm = (text: string, go: () => void) => { const c = q('confirm'); c.style.display = ''; c.innerHTML = `${esc(text)}<br><button data-c="ok" class="ui-btn ui-btn-sm">送る</button> <button data-c="no" class="ui-btn ui-btn-sm">やめる</button>`;
    (c.querySelector('[data-c="ok"]') as HTMLElement).onclick = () => { c.style.display = 'none'; go() }; (c.querySelector('[data-c="no"]') as HTMLElement).onclick = () => { c.style.display = 'none' } }
  const ac = new AbortController()
  q('x').onclick = () => { ac.abort(); closeExtPanel() }
  q('save').onclick = async () => { try { saveFile(o.name.replace(/[^A-Za-z0-9._-]+/g, '_') + '.fa', await fasta()); status('保存した') } catch (e) { status(String(e)) } }
  q('copy').onclick = async () => { try { status(await copyText(await fasta()) ? 'コピーした' : 'コピーできない（ブラウザの許可）') } catch (e) { status(String(e)) } }
  q('dfam').onclick = async () => { const s = await seq(); if (s.length > LIMITS.dfam) { status(`Dfam: ${s.length.toLocaleString()} bp は大きすぎる（${LIMITS.dfam.toLocaleString()} bp まで）。FASTA を保存して手元の RepeatMasker で`); return }
    confirm(`${s.length.toLocaleString()} bp を Dfam（dfam.org）へ送る。organism = ${o.organism || 'Homo sapiens'}`, async () => {
      try { status('Dfam: 送った…'); const j = await dfamSearch(await fasta(), o.organism || 'Homo sapiens', status, ac.signal); const sm = dfamSummary(j)
        addResult(o.resultKey, { service: 'Dfam', short: sm.short, long: sm.long, at: new Date().toLocaleTimeString(), raw: j })
        useSource({ name: 'Dfam API', how: 'このブラウザから配列検索', url: 'https://dfam.org/api', license: 'CC0 1.0（データ）', citation: CITE.dfam, date: new Date().toISOString().slice(0, 10) })
        status(`Dfam: ${sm.long}`); o.onResult() } catch (e) { status(String(e)) } }) }
  if (o.vcf) q('vep').onclick = async () => { const v = await o.vcf!(); if (!v || !v.lines.length) { status(v?.note || 'VEP: 送る変異が無い'); return }
    confirm(`${v.lines.length} 件の変異（VCF の行、GRCh38）を Ensembl（rest.ensembl.org）へ送る。${v.note}`, async () => {
      try { status('VEP: 送った…'); const res = await vepRegion(v.lines, ac.signal); const rel = await ensemblRelease()
        const lines: string[] = []
        res.forEach((x, i) => { const sm = vepSummary(x); const key = v.keys[Math.min(i, v.keys.length - 1)]; addResult(key, { service: 'VEP', short: sm.short, long: sm.long, at: new Date().toLocaleTimeString(), raw: x }); lines.push(`${x.input?.split(/\s+/).slice(0, 2).join(':') ?? ''} ${sm.long}`) })
        if (!v.keys.includes(o.resultKey) && res.length) { const top = res.map(x => x.most_severe_consequence).filter(Boolean); addResult(o.resultKey, { service: 'VEP', short: `${res.length} 件`, long: `${res.length} 件（${[...new Set(top)].slice(0, 4).join('、')}）`, at: new Date().toLocaleTimeString() }) }
        useSource({ name: 'Ensembl VEP（REST）', version: rel, how: 'このブラウザから変異の効果を問い合わせ', url: 'https://rest.ensembl.org', license: 'Ensembl のデータは制限なし（https://www.ensembl.org/info/about/legal/）', citation: CITE.vep + ' / ' + CITE.ensrest, date: new Date().toISOString().slice(0, 10) })
        status(`VEP ${res.length} 件:\n` + lines.slice(0, 40).join('\n')); o.onResult() } catch (e) { status(String(e)) } }) }
  q('blast').onclick = async () => { const s = await seq(); if (s.length > LIMITS.blast) { status(`BLAST: ${s.length.toLocaleString()} bp は大きすぎる（${LIMITS.blast.toLocaleString()} bp まで）`); return }
    confirm(`${s.length.toLocaleString()} bp を NCBI BLAST（blast.ncbi.nlm.nih.gov）の入力画面へ新しいタブで送る（実行はそのタブで押す。結果はこの画面に戻らない。結果を保存して「BLAST の結果を読む」で取り込める）`, async () => {
      blastPost(await fasta()); useSource({ name: 'NCBI BLAST', how: '新しいタブで実行（このページは結果を受け取らない）', url: 'https://blast.ncbi.nlm.nih.gov/', citation: CITE.blast, date: new Date().toISOString().slice(0, 10) }); status('BLAST: 新しいタブを開いた') }) }
  if (o.ucscDb) q('blat').onclick = async () => { const s = await seq(); if (s.length > LIMITS.blat) { status(`BLAT: ${s.length.toLocaleString()} bp は大きすぎる（UCSC は ${LIMITS.blat.toLocaleString()} bp まで）`); return }
    confirm(`${s.length.toLocaleString()} bp を UCSC BLAT（genome.ucsc.edu、${o.ucscDb}）へ新しいタブで送る`, async () => {
      blatPost(await fasta(), o.ucscDb!); useSource({ name: 'UCSC BLAT', version: o.ucscDb!, how: '新しいタブで実行（このページは結果を受け取らない）', url: 'https://genome.ucsc.edu/cgi-bin/hgBlat', citation: CITE.blat + ' / ' + CITE.ucsc, date: new Date().toISOString().slice(0, 10) }); status('BLAT: 新しいタブを開いた') }) }
  const fi = q('bfile') as HTMLInputElement
  q('bload').onclick = () => fi.click()
  fi.onchange = async () => { const f = fi.files?.[0]; if (!f) return; try { const m = parseBlast(await f.text()); const want = o.name.split(/\s/)[0]
      const h = m.get(want) ?? (m.size === 1 ? [...m.values()][0] : undefined)
      if (!h) { status(`BLAST の結果に ${want} が無い（問い合わせ ${m.size} 件: ${[...m.keys()].slice(0, 4).join(', ')}）`); return }
      addResult(o.resultKey, { service: 'BLAST', short: `${h.subject} ${h.pident.toFixed(1)}%`, long: `${h.subject}${h.title ? ' ' + h.title : ''}（一致 ${h.pident.toFixed(1)}%、${h.len} bp、E ${h.evalue}、ファイル ${f.name}）`, at: new Date().toLocaleTimeString() })
      useSource({ name: 'NCBI BLAST（結果ファイル）', how: `利用者が読み込んだ ${f.name}`, citation: CITE.blast, date: new Date().toISOString().slice(0, 10) })
      status(`BLAST: ${h.subject} ${h.pident.toFixed(1)}%`); o.onResult() } catch (e) { status('BLAST の結果を読めない: ' + String(e)) } finally { fi.value = '' } }
  const onKey = (e: KeyboardEvent) => { if (e.key === 'Escape') { ac.abort(); closeExtPanel(); window.removeEventListener('keydown', onKey) } }
  window.addEventListener('keydown', onKey)
  return el
}

/** 塩基の段の 2 行（参照・株）の整列の列から GRCh38 の VCF 行を作る。refPos は列ごとの参照の 0 始まりの位置（参照に塩基の無い列は -1） */
export function alnToVcf(refSeq: string, altSeq: string, refPos: Int32Array, c0: number, c1: number, chrom: string): { lines: string[]; keys: string[]; cols: number[]; skipped: number } {
  const isB = (ch: string) => !!ch && ch !== '-' && ch !== '.' && ch !== '~'
  const R = refSeq.toUpperCase(), A = altSeq.toUpperCase(); const lines: string[] = [], keys: string[] = [], cols: number[] = []; let skipped = 0
  const chr = chrom.replace(/^.*[#.](?=chr)/, '').replace(/^chr/, '')
  let lastRef = -1   // 直前の「参照に塩基があり、株と同じ」列
  let c = c0
  while (c <= c1) {
    const r = R[c] || '-', a = A[c] || '-'
    if (a === '.' || a === '~' || r === '.' || r === '~') { c++; continue }   // データの無い列
    if (r === a) { if (isB(r) && refPos[c] >= 0) lastRef = c; c++; continue }
    let e = c; let refs = '', alts = ''
    while (e <= c1) { const r2 = R[e] || '-', a2 = A[e] || '-'; if (r2 === a2 || r2 === '.' || a2 === '.' || r2 === '~' || a2 === '~') break; if (isB(r2)) refs += r2; if (isB(a2)) alts += a2; e++ }
    const firstRefCol = (() => { for (let k = c; k < e; k++) if (isB(R[k]) && refPos[k] >= 0) return k; return -1 })()
    if (refs.length === alts.length && refs.length > 0 && firstRefCol >= 0) {
      lines.push(`${chr} ${refPos[firstRefCol] + 1} . ${refs} ${alts} . . .`); keys.push(`var:${chr}:${refPos[firstRefCol] + 1}:${refs}:${alts}`); cols.push(c)
    } else if (lastRef >= 0 && (refs.length + alts.length) > 0) {
      const pb = R[lastRef]; const REF = pb + refs, ALT = pb + alts
      if (REF.length > LIMITS.vepAllele || ALT.length > LIMITS.vepAllele) skipped++
      else { lines.push(`${chr} ${refPos[lastRef] + 1} . ${REF} ${ALT} . . .`); keys.push(`var:${chr}:${refPos[lastRef] + 1}:${REF}:${ALT}`); cols.push(c) }
    } else skipped++
    c = e
  }
  return { lines, keys, cols, skipped }
}
