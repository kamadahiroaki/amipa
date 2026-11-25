import { useEffect, useRef, useState } from 'react'
import { extRun, extResults, LIMITS, type ExtAction, type ExtPanelOpts } from './extAnnot'

// 配列の節の「外部で調べる ▾」（11-25、段階 2。設計 selection-inspector.md §5.4）。問い合わせは extAnnot.ts の extRun（ブラウザから直接送る。サーバは中継しない）。
//   押すとメニューの下に「N bp を〜へ送る。［送る］［やめる］」を出す。結果の札は extResults（resultKey）に入り、ここにも出す
export type ExtOpts = Omit<ExtPanelOpts, 'title' | 'info' | 'onResult'> & { onResult?: () => void; len?: number }
export default function ExtMenu({ o }: { o: ExtOpts }) {
  const [open, setOpen] = useState(false); const [ask, setAsk] = useState<{ text: string; go: () => void } | null>(null)
  const [status, setStatus] = useState(''); const [, bump] = useState(0)
  const wrap = useRef<HTMLDivElement>(null); const file = useRef<HTMLInputElement>(null); const seqCache = useRef<{ p?: Promise<string> }>({}); const ac = useRef<AbortController | null>(null)
  useEffect(() => { seqCache.current = {}; setStatus(''); setAsk(null) }, [o.name])
  useEffect(() => () => ac.current?.abort(), [])
  useEffect(() => { if (!open) return; const f = (e: MouseEvent) => { if (!wrap.current?.contains(e.target as Node)) setOpen(false) }; document.addEventListener('mousedown', f); return () => document.removeEventListener('mousedown', f) }, [open])
  const run = (a: ExtAction, f?: File) => { setOpen(false); setStatus(''); setAsk(null); ac.current ??= new AbortController()
    void extRun(a, { ...o, title: '', info: [], onResult: () => { bump(x => x + 1); o.onResult?.() } }, { confirm: (text, go) => setAsk({ text, go }), status: setStatus, signal: ac.current.signal, file: f }, seqCache.current) }
  const res = extResults.get(o.resultKey) || []
  const big = (n: number) => o.len != null && o.len > n
  const item = (a: ExtAction, label: string, sub: string, lim?: number) => (
    <button key={a} className="ui-menu-item" data-ext={a} onClick={() => run(a)} title={lim && big(lim) ? `${o.len!.toLocaleString()} bp は上限 ${lim.toLocaleString()} bp を超える。FASTA を保存して手元で` : sub}>
      <span>{label}<span className="ui-sub">{sub}{lim ? `（${lim.toLocaleString()} bp まで${big(lim) ? '・超えている' : ''}）` : ''}</span></span></button>)
  return (
    <div ref={wrap} data-testid="ext-menu" style={{ marginTop: 6 }}>
      <div className="ui-menu-wrap" style={{ display: 'inline-block' }}>
        <button className={'ui-btn ui-btn-sm' + (open ? ' is-open' : '')} onClick={() => setOpen(v => !v)} title="このブラウザから外部のサービスに直接問い合わせる（AMIPA のサーバは中継しない。結果はこのブラウザのメモリにだけ残る）">外部で調べる ▾</button>
        {open && (
          <div className="ui-menu ui-menu-left" style={{ minWidth: 300, top: 'calc(100% + 4px)' }}>
            {item('blast', 'BLAST（新しいタブ）', 'NCBI blastn の入力画面に配列を入れて開く', LIMITS.blast)}
            {o.ucscDb && item('blat', `BLAT（新しいタブ、${o.ucscDb}）`, 'UCSC BLAT に配列を入れて開く', LIMITS.blat)}
            {item('dfam', 'Dfam（結果をこの画面に）', '反復配列の HMM 検索（dfam.org）', LIMITS.dfam)}
            {o.vcf && item('vep', 'VEP（GRCh38、結果をこの画面に）', '挿入・欠失を Ensembl VEP に（rest.ensembl.org）')}
            <button className="ui-menu-item" onClick={() => { setOpen(false); file.current?.click() }}><span>BLAST の結果を読む<span className="ui-sub">表形式（-outfmt 6・7）か NCBI の JSON を手元から読む</span></span></button>
          </div>)}
      </div>
      <input ref={file} type="file" accept=".txt,.tsv,.json,.out" style={{ display: 'none' }} onChange={e => { const f = e.target.files?.[0]; if (f) run('bload', f); e.target.value = '' }} />
      {ask && (
        <div data-testid="ext-confirm" style={{ marginTop: 6, padding: 6, background: '#fff8e1', border: '1px solid #f0d48a', borderRadius: 4 }}>
          {ask.text}
          <div style={{ marginTop: 4, display: 'flex', gap: 4 }}><button className="ui-btn ui-btn-sm" onClick={() => { const g = ask.go; setAsk(null); g() }}>送る</button><button className="ui-btn ui-btn-sm" onClick={() => setAsk(null)}>やめる</button></div>
        </div>)}
      {status && <div data-testid="ext-status" style={{ color: 'var(--ui-muted)', marginTop: 4, whiteSpace: 'pre-wrap' }}>{status}</div>}
      {res.length > 0 && <div style={{ marginTop: 4 }}>{res.map(r => <div key={r.service} style={{ fontSize: 11 }}><b>{r.service}</b>（{r.at}）: {r.long}</div>)}</div>}
    </div>)
}

/** 配列の箱: 先頭だけ見せる・コピー・FASTA を保存・外部で調べる ▾ */
export function SeqBox({ name, seq, len, truncated, onLoadAll, ext }: { name: string; seq: string; len: number; truncated?: boolean; onLoadAll?: () => void; ext: ExtOpts }) {
  const [msg, setMsg] = useState('')
  const SHOW = 20_000
  return (
    <div data-testid="seq-box">
      <div style={{ fontFamily: 'monospace', fontSize: 11, lineHeight: 1.4, wordBreak: 'break-all', whiteSpace: 'pre-wrap', maxHeight: 160, overflowY: 'auto', background: '#f8f9fa', border: '1px solid var(--ui-border)', borderRadius: 3, padding: 6, userSelect: 'text' }}>
        {seq.length > SHOW ? seq.slice(0, SHOW) + '…' : seq}
      </div>
      <div style={{ fontSize: 10, color: 'var(--ui-muted)', marginTop: 3 }}>{len.toLocaleString()} bp{seq.length > SHOW ? `（画面には先頭 ${SHOW.toLocaleString()} bp。コピーと保存は全部）` : ''}{truncated ? `。取ったのは先頭 ${seq.length.toLocaleString()} bp` : ''}
        {truncated && onLoadAll && <button className="ui-btn ui-btn-sm" style={{ marginLeft: 6 }} onClick={onLoadAll}>Load all</button>}</div>
      <div style={{ display: 'flex', gap: 4, flexWrap: 'wrap', marginTop: 4, alignItems: 'flex-start' }}>
        <button className="ui-btn ui-btn-sm" onClick={async () => { try { await navigator.clipboard.writeText(seq); setMsg('コピーした') } catch { setMsg('コピーできない（ブラウザの許可）') } }}>コピー</button>
        <button className="ui-btn ui-btn-sm" onClick={() => { const a = document.createElement('a'); a.href = URL.createObjectURL(new Blob([`>${name}\n${seq.replace(/(.{80})/g, '$1\n')}\n`], { type: 'text/plain' })); a.download = name.replace(/[^A-Za-z0-9._-]+/g, '_') + '.fa'; document.body.appendChild(a); a.click(); a.remove(); setMsg('FASTA を保存した') }}>FASTA を保存</button>
        {msg && <span style={{ color: 'var(--ui-muted)', fontSize: 11, alignSelf: 'center' }}>{msg}</span>}
      </div>
      <ExtMenu o={{ ...ext, len }} />
    </div>)
}
