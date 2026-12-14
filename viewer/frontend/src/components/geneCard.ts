// 遺伝子の詳細カード（12-11、Linear の Genes パネルの行の ⓘ）。利用者のブラウザから直接 MyGene.info と UniProt に問い合わせる（サーバは中継しない）。
//   ・MyGene.info（https://mygene.info/v3、CORS 可）: 正式名・機能の要約（NCBI Gene の RefSeq summary）・GO の項・Swiss-Prot の番号
//   ・UniProt REST（https://rest.uniprot.org、CORS 可）: Swiss-Prot の機能の記述と関連疾患（DISEASE の注記）
//   問い合わせは ⓘ を押したときだけ。サービスごとに間隔をあける（extAnnot.ts の throttle）。結果はこのブラウザのメモリにだけ置く。
//   オフライン・失敗時は「取得できなかった」と出すだけ（前処理の正式名・分類はそのまま表に出ている）
import { throttle, useSource, CITE } from './extAnnot'

export type CardIn = { eid?: number; symbol: string; taxon?: string; fn?: string; product?: string; cat?: string; cats?: string[] }
export type CardOut = { ok: boolean; err?: string; eid?: number; symbol?: string; name?: string; taxid?: number; summary?: string; func?: string
  go: { BP: string[]; MF: string[]; CC: string[] }; diseases: { name: string; acr?: string; mim?: string }[]; uniprot?: string; uniErr?: string; at: string }

const cache = new Map<string, CardOut>()
const ROOTS = new Set(['GO:0008150', 'GO:0003674', 'GO:0005575'])   // 根の項（ND の注釈。機能が分からない、の意味）は出さない
const EXP = new Set(['EXP', 'IDA', 'IPI', 'IMP', 'IGI', 'IEP', 'HTP', 'HDA', 'HMP', 'HGI', 'HEP', 'TAS', 'IC'])   // 実験・著者の記述の証拠（先に並べる）

function goTop(list: any, n: number): string[] {
  const a: any[] = Array.isArray(list) ? list : list ? [list] : []
  const seen = new Map<string, number>()
  for (const g of a) { if (!g?.term || String(g.qualifier || '').startsWith('NOT') || ROOTS.has(g.id)) continue; const s = (EXP.has(g.evidence) ? 2 : 1); seen.set(g.term, Math.max(seen.get(g.term) || 0, s) + 0.001) }
  return [...seen.entries()].sort((p, q) => q[1] - p[1]).slice(0, n).map(e => e[0])
}

export const LIMITS_CARD = { minMsMyGene: 400, minMsUniProt: 400 }

export async function fetchGeneCard(i: CardIn, signal?: AbortSignal): Promise<CardOut> {
  const key = i.eid ? 'e' + i.eid : `s${i.taxon || ''}:${i.symbol}`
  const hit = cache.get(key); if (hit) return hit
  const at = new Date().toLocaleString()
  const out: CardOut = { ok: false, go: { BP: [], MF: [], CC: [] }, diseases: [], at }
  const fields = 'symbol,name,summary,taxid,go,uniprot.Swiss-Prot,entrezgene'
  try {
    await throttle('mygene', LIMITS_CARD.minMsMyGene)
    let j: any
    if (i.eid) {
      const r = await fetch(`https://mygene.info/v3/gene/${i.eid}?fields=${fields}`, { signal }); if (!r.ok) throw new Error(`MyGene.info ${r.status}`); j = await r.json()
    } else {
      // 生物の分からない DB（.gfunc が無い）では記号だけで問い合わせない（大腸菌の arnT がヒトの ARNT に当たった）
      if (!i.taxon) throw new Error('この DB には生物の指定（前処理の gfunc 工程の --gene-func-taxon）が無いので、遺伝子記号だけでは問い合わせない')
      const sp = `&species=${encodeURIComponent(i.taxon)}`
      const r = await fetch(`https://mygene.info/v3/query?q=${encodeURIComponent('symbol:' + i.symbol)}${sp}&fields=${fields}&size=1`, { signal }); if (!r.ok) throw new Error(`MyGene.info ${r.status}`)
      const q = await r.json(); j = q?.hits?.[0]; if (!j) throw new Error(`MyGene.info に ${i.symbol}${i.taxon ? `（taxon ${i.taxon}）` : ''} が無い`)
    }
    out.ok = true; out.eid = Number(j.entrezgene ?? j._id) || i.eid; out.symbol = j.symbol; out.name = j.name; out.taxid = j.taxid; out.summary = j.summary
    out.go = { BP: goTop(j.go?.BP, 6), MF: goTop(j.go?.MF, 5), CC: goTop(j.go?.CC, 3) }
    const sw = j.uniprot?.['Swiss-Prot']; out.uniprot = Array.isArray(sw) ? sw[0] : sw
    useSource({ name: 'MyGene.info', how: 'このブラウザから遺伝子の詳細を問い合わせ', url: 'https://mygene.info', license: '各データの出典に従う（NCBI Gene・GO など）', citation: CITE.mygene, date: new Date().toISOString().slice(0, 10) })
  } catch (e) { if ((e as any)?.name === 'AbortError') throw e; out.err = String((e as Error).message || e); return out }
  if (out.uniprot) {
    try {
      await throttle('uniprot', LIMITS_CARD.minMsUniProt)
      const r = await fetch(`https://rest.uniprot.org/uniprotkb/${encodeURIComponent(out.uniprot)}?fields=cc_function,cc_disease`, { headers: { Accept: 'application/json' }, signal })
      if (!r.ok) throw new Error(`UniProt ${r.status}`)
      const u = await r.json()
      for (const c of u.comments || []) {
        if (c.commentType === 'FUNCTION' && !out.func) out.func = (c.texts || []).map((t: any) => t.value).join(' ')
        if (c.commentType === 'DISEASE' && c.disease?.diseaseId) out.diseases.push({ name: c.disease.diseaseId, acr: c.disease.acronym, mim: c.disease.diseaseCrossReference?.database === 'MIM' ? c.disease.diseaseCrossReference.id : undefined })
      }
      useSource({ name: 'UniProt（REST）', version: r.headers.get('x-uniprot-release') || undefined, how: 'このブラウザから機能・関連疾患を問い合わせ', url: 'https://rest.uniprot.org', license: 'CC BY 4.0', citation: CITE.uniprot, date: new Date().toISOString().slice(0, 10) })
    } catch (e) { if ((e as any)?.name === 'AbortError') throw e; out.uniErr = String((e as Error).message || e) }
  }
  cache.set(key, out); return out
}

const esc = (t: string) => String(t).replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' } as Record<string, string>)[c])
const clip = (t: string, n: number) => t.length > n ? t.slice(0, n).replace(/\s+\S*$/, '') + ' …' : t
const stripPub = (t: string) => t.replace(/\s*\((?:PubMed|By similarity|ECO)[^)]*\)/g, '').replace(/\s*\{[^}]*\}/g, '')

/** カードの HTML。前処理の値（正式名・分類）は問い合わせの前から出す */
export function cardHtml(i: CardIn, o: CardOut | null, loading: boolean): string {
  const h: string[] = []
  h.push(`<div class="gc-h"><b>${esc(o?.symbol || i.symbol)}</b> <span class="gc-fn">${esc(o?.name || i.fn || i.product || '')}</span><button class="gc-x" title="閉じる" aria-label="閉じる">×</button></div>`)
  if (i.cat) h.push(`<div class="gc-row"><span class="gc-k">Class</span> ${esc(i.cat)}${i.cats && i.cats.length > 1 ? ` <span class="gc-m">(also ${esc(i.cats.filter(c => c !== i.cat).join(', '))})</span>` : ''}</div>`)
  if (loading) { h.push('<div class="gc-m">MyGene.info・UniProt に問い合わせ中…</div>'); return h.join('') }
  if (!o || !o.ok) { h.push(`<div class="gc-m">外部のサービスから取得できなかった${o?.err ? `（${esc(o.err)}）` : ''}。前処理で付けた正式名・分類は表のまま使える</div>`); return h.join('') }
  const txt = o.summary || (o.func ? stripPub(o.func) : '')
  if (txt) h.push(`<div class="gc-sum">${esc(clip(txt, 700))}<span class="gc-m"> — ${o.summary ? 'NCBI Gene (RefSeq summary)' : 'UniProt function'}</span></div>`)
  else h.push('<div class="gc-m">機能の要約は無い</div>')
  const goRow = (k: string, lab: string) => (o.go as any)[k].length ? `<div class="gc-row"><span class="gc-k">${lab}</span> ${(o.go as any)[k].map(esc).join('; ')}</div>` : ''
  h.push(goRow('BP', 'Process'), goRow('MF', 'Function'), goRow('CC', 'Location'))
  if (o.diseases.length) h.push(`<div class="gc-row"><span class="gc-k">Disease</span> ${o.diseases.map(d => `${esc(d.name)}${d.mim ? ` <a href="https://omim.org/entry/${esc(d.mim)}" target="_blank" rel="noopener">MIM ${esc(d.mim)}</a>` : ''}`).join('; ')}</div>`)
  else if (o.uniprot && !o.uniErr) h.push('<div class="gc-row"><span class="gc-k">Disease</span> <span class="gc-m">UniProt に関連疾患の注記なし</span></div>')
  if (o.uniErr) h.push(`<div class="gc-m">UniProt から取得できなかった（${esc(o.uniErr)}）</div>`)
  const links = [o.eid ? `<a href="https://www.ncbi.nlm.nih.gov/gene/${o.eid}" target="_blank" rel="noopener">NCBI Gene ${o.eid}</a>` : '', o.uniprot ? `<a href="https://www.uniprot.org/uniprotkb/${esc(o.uniprot)}" target="_blank" rel="noopener">UniProt ${esc(o.uniprot)}</a>` : ''].filter(Boolean)
  h.push(`<div class="gc-m gc-src">${links.join(' · ')}${o.taxid ? ` · taxon ${o.taxid}` : ''} · このブラウザで ${esc(o.at)} に MyGene.info${o.uniprot ? '・UniProt' : ''} へ問い合わせ</div>`)
  return h.join('')
}

export const GENE_CARD_CSS = `
.tvpanel .tv-glist .gl-card { flex-shrink:0; max-height:45%; overflow:auto; border-top:1px solid #ccc; padding:6px 8px; background:#fcfcfc; font-size:12px; line-height:1.45; }
.tvpanel .tv-glist .gl-card .gc-h { display:flex; gap:6px; align-items:baseline; margin-bottom:3px; }
.tvpanel .tv-glist .gl-card .gc-fn { flex:1; color:#333; }
.tvpanel .tv-glist .gl-card .gc-x { border:none; background:none; font-size:15px; cursor:pointer; color:#666; }
.tvpanel .tv-glist .gl-card .gc-k { display:inline-block; min-width:62px; color:#666; font-weight:600; }
.tvpanel .tv-glist .gl-card .gc-row { margin:2px 0; }
.tvpanel .tv-glist .gl-card .gc-sum { margin:3px 0 5px; }
.tvpanel .tv-glist .gl-card .gc-m { color:#777; font-size:11px; }
.tvpanel .tv-glist .gl-card .gc-src { margin-top:4px; }
`
