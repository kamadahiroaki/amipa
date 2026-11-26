// DB の情報（どのグラフから・どの注釈とリードで・どの版で作ったか）。中身は manifest.json の label・provenance
// （prep が書き、prep relabel で書き換える）。backend の /api/dbinfo?db= が返す。上部バーの DB の一覧の横の ⓘ と、設定の About から開く。
import { useEffect, useRef, useState, type ReactNode } from 'react'
import { CreditsList, DISCLAIMER } from './Credits'

export interface DbInfo {
  db: string
  name: string
  label: string | null
  manifest?: boolean
  provenance: any | null
  emitter_rev?: string | null
  built_at?: string | null
  total_bytes?: number | null
  n_files?: number | null
  manifest_built_at?: string | null
}

const gb = (n?: number | null) => (n == null ? '—' : n >= 1e9 ? `${(n / 1e9).toFixed(1)} GB` : n >= 1e6 ? `${(n / 1e6).toFixed(1)} MB` : `${(n / 1e3).toFixed(0)} kB`)
const num = (n?: number | null) => (n == null ? '—' : Number(n).toLocaleString())

function Row({ k, v }: { k: string; v: ReactNode }) {
  if (v == null || v === '' || (Array.isArray(v) && v.length === 0)) return null
  return (<><span>{k}</span><b>{v}</b></>)
}

export function DbInfoDialog({ db, onClose, focus, onShowAll }: { db: string; onClose: () => void; focus?: 'credits'; onShowAll?: () => void }) {
  const creditsRef = useRef<HTMLElement | null>(null)
  const [info, setInfo] = useState<DbInfo | null>(null)
  const [err, setErr] = useState<string | null>(null)
  useEffect(() => {
    let live = true
    setInfo(null); setErr(null)
    fetch(`/api/dbinfo?db=${encodeURIComponent(db)}`)
      .then(r => { if (!r.ok) throw new Error(`HTTP ${r.status}`); return r.json() })
      .then(j => { if (live) setInfo(j) })
      .catch(e => { if (live) setErr(String(e?.message ?? e)) })
    return () => { live = false }
  }, [db])
  useEffect(() => { if (info && focus === 'credits') creditsRef.current?.scrollIntoView({ block: 'start' }) }, [info, focus])
  const p = info?.provenance
  const src = p?.source ?? {}
  const g = p?.graph ?? {}
  const prep = p?.prep ?? {}
  const ann = p?.annotations ?? {}
  const reads: any[] = p?.reads ?? []
  const insann: any[] = ann.insann_sources ?? []
  return (<>
    <div className="ui-drawer-scrim" onClick={onClose} />
    <aside className="ui-drawer" role="dialog" aria-label="Database info" id="db-info-dialog">
      <div className="ui-drawer-head">
        <h2>Database info</h2>
        <button className="ui-iconbtn" aria-label="閉じる" onClick={onClose}>✕</button>
      </div>
      <div className="ui-drawer-body">
        {err && <div style={{ color: 'var(--ui-danger, #c0392b)' }}>読めませんでした: {err}</div>}
        {!info && !err && <div style={{ color: 'var(--ui-muted)' }}>読み込み中…</div>}
        {info && (<>
          <section className="ui-section">
            <h3>Name</h3>
            <div className="ui-kv">
              <Row k="label" v={info.label ?? '（なし）'} />
              <Row k="file" v={info.db} />
            </div>
            {!info.manifest && <div style={{ fontSize: 12, color: 'var(--ui-muted)' }}>この DB には manifest.json が無いので、出所は分かりません。</div>}
          </section>
          {p && (<>
            <section className="ui-section" ref={creditsRef} id="db-info-credits">
              <h3>Sources & citation</h3>
              <CreditsList credits={p.credits} />
              <div style={{ fontSize: 11, color: 'var(--ui-faint)', lineHeight: 1.45 }}>{DISCLAIMER}</div>
              {onShowAll && <button className="ui-link" style={{ alignSelf: 'flex-start', fontSize: 12 }} onClick={onShowAll}>Sources and terms of all databases</button>}
            </section>
            <section className="ui-section">
              <h3>Source graph</h3>
              <div className="ui-kv">
                <Row k="GFA" v={src.gfa} />
                <Row k="size" v={src.bytes != null ? `${gb(src.bytes)}（${num(src.bytes)} bytes）` : null} />
                <Row k="modified" v={src.mtime} />
                <Row k="md5" v={src.md5} />
                <Row k="variant" v={src.variant} />
                <Row k="note" v={src.note} />
                <Row k="URL" v={src.url ? <a href={src.url} target="_blank" rel="noreferrer" style={{ color: 'var(--ui-accent)' }}>{src.url}</a> : null} />
                <Row k="header" v={Array.isArray(src.header) ? src.header.join(' / ') : null} />
              </div>
            </section>
            <section className="ui-section">
              <h3>Graph</h3>
              <div className="ui-kv">
                <Row k="builder" v={g.builder ? `${g.builder}${g.builder_basis === 'file name' ? '（ファイル名から推定）' : ''}` : '不明'} />
                <Row k="reference" v={g.reference} />
                <Row k="haplotypes" v={num(g.n_haplotypes)} />
                <Row k="samples" v={num(g.n_samples)} />
                <Row k="paths" v={num(g.n_paths)} />
                <Row k="segments" v={num(g.n_segments)} />
              </div>
            </section>
            <section className="ui-section">
              <h3>Build</h3>
              <div className="ui-kv">
                <Row k="built" v={p.built_at} />
                <Row k="updated" v={p.updated_at} />
                <Row k="prep (emit)" v={prep.emitter_rev} />
                <Row k="prep (stages)" v={(prep.stage_revs ?? []).join(', ')} />
                <Row k="size" v={info.total_bytes != null ? `${gb(info.total_bytes)}・${num(info.n_files)} files` : null} />
                <Row k="renamed from" v={(p.renamed_from ?? []).join(' → ')} />
              </div>
            </section>
            {(Object.keys(ann).length > 0) && (
              <section className="ui-section">
                <h3>Annotations</h3>
                <div className="ui-kv">
                  <Row k="genes (reference)" v={ann.gene} />
                  <Row k="bands" v={ann.band} />
                  <Row k="regions" v={ann.region} />
                  <Row k="genes (per haplotype)" v={ann.gff_index ?? ann.gff_dir} />
                  <Row k="repeats" v={ann.rmsk} />
                  <Row k="variants" v={(ann.vcf ?? []).join(', ')} />
                  <Row k="benchmark regions" v={(ann.bed ?? []).join(', ')} />
                  <Row k="insertions library" v={ann.insann_lib} />
                  {insann.map((t, i) => <Row key={i} k={t.kind} v={`${t.name} ${t.version ?? ''}`} />)}
                </div>
              </section>
            )}
            {reads.length > 0 && (
              <section className="ui-section">
                <h3>Reads</h3>
                <div className="ui-kv">
                  {reads.map((r, i) => <Row key={i} k={r.sample} v={`${num(r.n_reads)} reads${r.inputs?.length ? `（${r.inputs.join(', ')}）` : ''}`} />)}
                </div>
              </section>
            )}
          </>)}
        </>)}
      </div>
    </aside>
  </>)
}
