// 出典と引用（manifest.json の provenance.credits）。DB の情報の「Sources & citation」と、全 DB の一覧（About the data）で使う。
// 項目の形は prep の provenance.py（normalize_credits）: key, role, name, provider, version, url, accession, license, license_url,
// terms_url, citation[{text, doi}], acknowledgement, notes。どれも無くてよい（古い manifest は credits 自体が無い）。
import { useEffect, useState } from 'react'

export interface CreditCitation { text?: string; doi?: string }
export interface CreditItem {
  key?: string; role?: string; name?: string; provider?: string; version?: string; url?: string; accession?: string
  license?: string; license_url?: string; terms_url?: string; citation?: CreditCitation[]; acknowledgement?: string; notes?: string
}

const ROLE_LABEL: Record<string, string> = {
  graph: 'Graph', assembly: 'Assemblies', annotation: 'Annotation', reads: 'Reads', variants: 'Variants',
  'repeat-library': 'Repeat library', tool: 'Software', other: 'Other',
}
const ROLE_ORDER = ['graph', 'assembly', 'annotation', 'variants', 'reads', 'repeat-library', 'tool', 'other']

const linkStyle = { color: 'var(--ui-accent)', wordBreak: 'break-all' as const }
const isUrl = (s?: string) => !!s && /^https?:\/\//.test(s)

export function citationText(c: CreditCitation): string {
  return [c.text, c.doi ? `https://doi.org/${c.doi}` : ''].filter(Boolean).join(' ')
}

async function copyText(s: string): Promise<boolean> {
  try { await navigator.clipboard.writeText(s); return true } catch { /* http の画面などでは使えない → 下の方法 */ }
  try {
    const ta = document.createElement('textarea'); ta.value = s; ta.style.position = 'fixed'; ta.style.opacity = '0'
    document.body.appendChild(ta); ta.select(); const ok = document.execCommand('copy'); document.body.removeChild(ta); return ok
  } catch { return false }
}

export function CopyButton({ text, label = 'Copy' }: { text: string; label?: string }) {
  const [st, setSt] = useState<'' | 'ok' | 'ng'>('')
  useEffect(() => { if (!st) return; const t = setTimeout(() => setSt(''), 1500); return () => clearTimeout(t) }, [st])
  return (
    <button className="ui-btn ui-btn-ghost ui-btn-sm" style={{ flex: 'none' }} title="Copy to clipboard"
      onClick={async () => setSt((await copyText(text)) ? 'ok' : 'ng')}>
      {st === 'ok' ? 'Copied' : st === 'ng' ? 'Copy failed' : label}
    </button>
  )
}

function CreditCard({ c }: { c: CreditItem }) {
  const meta: string[] = []
  if (c.provider) meta.push(c.provider)
  if (c.version) meta.push(c.version)
  return (
    <div className="credit-item" style={{ display: 'flex', flexDirection: 'column', gap: 3, fontSize: 'var(--ui-fs-sm)', lineHeight: 1.45 }}>
      <div>
        <b style={{ fontWeight: 600 }}>{c.url ? <a href={c.url} target="_blank" rel="noreferrer" style={{ color: 'inherit' }}>{c.name}</a> : c.name}</b>
        {meta.length > 0 && <span style={{ color: 'var(--ui-muted)' }}> · {meta.join(' · ')}</span>}
      </div>
      {c.accession && <div style={{ color: 'var(--ui-muted)' }}>Accession: <span style={{ fontFamily: 'var(--ui-mono)' }}>{c.accession}</span></div>}
      {c.url && <div><a href={c.url} target="_blank" rel="noreferrer" style={linkStyle}>{c.url}</a></div>}
      {(c.license || c.license_url || c.terms_url) && (
        <div style={{ color: 'var(--ui-muted)' }}>
          License / terms: {c.license_url ? <a href={c.license_url} target="_blank" rel="noreferrer" style={linkStyle}>{c.license || c.license_url}</a> : (c.license ?? '')}
          {c.terms_url && <>{(c.license || c.license_url) ? ' · ' : ''}<a href={c.terms_url} target="_blank" rel="noreferrer" style={linkStyle}>{(c.license || c.license_url) ? 'terms of use' : c.terms_url}</a></>}
        </div>
      )}
      {(c.citation ?? []).map((ct, i) => (
        <div key={i} style={{ display: 'flex', gap: 8, alignItems: 'flex-start' }}>
          <div style={{ flex: 1 }}>
            {ct.text}{ct.doi && <> <a href={`https://doi.org/${ct.doi}`} target="_blank" rel="noreferrer" style={linkStyle}>doi:{ct.doi}</a></>}
          </div>
          <CopyButton text={citationText(ct)} />
        </div>
      ))}
      {c.acknowledgement && (
        <div style={{ display: 'flex', gap: 8, alignItems: 'flex-start' }}>
          <div style={{ flex: 1, fontStyle: 'italic' }}>{c.acknowledgement}</div>
          <CopyButton text={c.acknowledgement} />
        </div>
      )}
      {c.notes && <div style={{ color: 'var(--ui-muted)' }}>{isUrl(c.notes) ? <a href={c.notes} target="_blank" rel="noreferrer" style={linkStyle}>{c.notes}</a> : c.notes}</div>}
    </div>
  )
}

/** 出典の一覧（役割ごとにまとめる）。credits が空なら案内の 1 行 */
export function CreditsList({ credits }: { credits: CreditItem[] | null | undefined }) {
  const xs = (credits ?? []).filter(c => c && c.name)
  if (xs.length === 0) return <div style={{ fontSize: 12, color: 'var(--ui-muted)' }}>No source information is recorded for this database.</div>
  const groups = new Map<string, CreditItem[]>()
  for (const c of xs) { const r = c.role && ROLE_LABEL[c.role] ? c.role : 'other'; if (!groups.has(r)) groups.set(r, []); groups.get(r)!.push(c) }
  const roles = [...groups.keys()].sort((a, b) => ROLE_ORDER.indexOf(a) - ROLE_ORDER.indexOf(b))
  const allCites = xs.flatMap(c => c.citation ?? []).map(citationText).filter((s, i, a) => s && a.indexOf(s) === i)
  return (
    <div style={{ display: 'flex', flexDirection: 'column', gap: 14 }}>
      {roles.map(r => (
        <div key={r} style={{ display: 'flex', flexDirection: 'column', gap: 10 }}>
          <div style={{ fontSize: 'var(--ui-fs-xs)', color: 'var(--ui-muted)', fontWeight: 600 }}>{ROLE_LABEL[r]}</div>
          {groups.get(r)!.map((c, i) => <CreditCard key={c.key ?? i} c={c} />)}
        </div>
      ))}
      {allCites.length > 1 && (
        <div style={{ display: 'flex', alignItems: 'center', gap: 8 }}>
          <span style={{ fontSize: 12, color: 'var(--ui-muted)', flex: 1 }}>{allCites.length} references for this database</span>
          <CopyButton text={allCites.join('\n')} label="Copy all references" />
        </div>
      )}
    </div>
  )
}

export const DISCLAIMER = 'The data shown here are provided as is, without warranty of any kind, for research and demonstration purposes. ' +
  'They are derived from the public sources listed for each database, and the terms of those sources apply. ' +
  'Not for clinical or diagnostic use. When you use the data or figures made with this viewer, cite the sources listed for the database.'

interface DbListItem { db: string; label: string | null }

/** 全 DB の出典と条件の一覧（設定の About から開く） */
export function AboutDataDialog({ onClose }: { onClose: () => void }) {
  const [items, setItems] = useState<{ db: string; label: string | null; credits: CreditItem[] | null; manifest: boolean }[] | null>(null)
  const [err, setErr] = useState<string | null>(null)
  useEffect(() => {
    let live = true
    fetch('/api/dbinfo').then(r => { if (!r.ok) throw new Error(`HTTP ${r.status}`); return r.json() as Promise<DbListItem[]> })
      .then(xs => Promise.all((xs ?? []).map(x => fetch(`/api/dbinfo?db=${encodeURIComponent(x.db)}`).then(r => r.ok ? r.json() : null).catch(() => null)
        .then(j => ({ db: x.db, label: x.label, credits: (j?.provenance?.credits ?? null) as CreditItem[] | null, manifest: !!j?.manifest })))))
      .then(v => { if (live) setItems(v) })
      .catch(e => { if (live) setErr(String(e?.message ?? e)) })
    return () => { live = false }
  }, [])
  return (<>
    <div className="ui-drawer-scrim" onClick={onClose} />
    <aside className="ui-drawer" role="dialog" aria-label="About the data" id="about-data-dialog">
      <div className="ui-drawer-head">
        <h2>About the data</h2>
        <button className="ui-iconbtn" aria-label="Close" onClick={onClose}>✕</button>
      </div>
      <div className="ui-drawer-body">
        <section className="ui-section">
          <h3>Terms</h3>
          <div style={{ fontSize: 'var(--ui-fs-sm)', lineHeight: 1.5 }}>{DISCLAIMER}</div>
        </section>
        {err && <div style={{ color: 'var(--ui-danger, #c0392b)' }}>Could not load: {err}</div>}
        {!items && !err && <div style={{ color: 'var(--ui-muted)' }}>Loading…</div>}
        {(items ?? []).map(it => (
          <section className="ui-section" key={it.db}>
            <h3>{it.label || it.db}</h3>
            {it.label && <div style={{ fontSize: 11, color: 'var(--ui-faint)', fontFamily: 'var(--ui-mono)' }}>{it.db}</div>}
            <CreditsList credits={it.credits} />
          </section>
        ))}
      </div>
    </aside>
  </>)
}
