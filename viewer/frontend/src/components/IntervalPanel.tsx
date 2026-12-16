import { useEffect, useState, type ReactNode } from 'react'
import { sel, intervalLabel, type Focus } from '../selection'
import { Section, KV } from './Inspector'
import { SeqBox, type ExtOpts } from './ExtMenu'
import { extResults } from './extAnnot'
import type { IvExt } from './travRender'
import type { RouteResp } from '../api/client'

// 株の区間（11-25、段階 2。設計 selection-inspector.md §4.5・§5.1・§5.3）。Inspector の区間の中身、グラフの 2 ノードから作る手順、入力で作る欄
export type IvFocus = Extract<Focus, { kind: 'interval' }>
export interface Cand { path: string; pid: number; hap: string; start: number; end: number; t0?: number; t1?: number; x0: number; x1: number; dir: number; exact: boolean; occ?: number; note?: string }
// 12-11: 参照との長さの差（反復の回数の違いの目安。単位の長さでは割らない）
const fmtLen = (n: number) => n >= 1e6 ? (n / 1e6).toFixed(2) + ' Mb' : n >= 1e3 ? (n / 1e3).toFixed(1) + ' kb' : Math.round(n) + ' bp'
const SEQ_AUTO = 100_000, SEQ_MAX = 1_000_000
const q = (o: Record<string, string | number | undefined>) => new URLSearchParams(Object.entries(o).filter(([, v]) => v != null && v !== '').map(([k, v]) => [k, String(v)])).toString()
export const candToFocus = (c: Cand, origin: IvFocus['origin'], note?: string): IvFocus => ({ kind: 'interval', hap: c.hap, path: c.path, start: c.start, end: c.end, pid: c.pid, t0: c.t0, t1: c.t1, x0: c.x0, x1: c.x1, dir: c.dir, origin, note: [note, c.exact ? '' : '端は近似', c.note].filter(Boolean).join('・') })
const ORIGIN: Record<string, string> = { linear: 'Linear', graph: 'グラフの 2 ノード', typed: '入力', insertion: 'Linear の挿入の札', route: 'ドットプロット' }
export const refSpecies = (refHap: string | null) => { const r = (refHap || '').toLowerCase(); return { organism: /grch38|chm13|hg38/.test(r) ? 'Homo sapiens' : /dm6/.test(r) ? 'Drosophila melanogaster' : (refHap || 'Homo sapiens'), ucscDb: /grch38/.test(r) ? 'hg38' : /dm6/.test(r) ? 'dm6' : /chm13/.test(r) ? 'hs1' : null } }

/** 株の区間の 概要 と 配列 の節 */
export function IntervalSections({ db, f, refHap, getExt, onGoLinear, onRoute, mid }: { db: string; f: IvFocus; refHap: string | null; getExt: () => Promise<IvExt | null>; onGoLinear?: () => void; onRoute?: () => void; mid?: ReactNode }) {   // mid: 概要と配列の間に置く節（経路）
  const iv = intervalLabel(f)
  const [ref, setRef] = useState<string | null>(null); const [refLen, setRefLen] = useState<number | null>(null); const [genes, setGenes] = useState<string[] | null>(null); const [ext, setExt] = useState<IvExt | null>(null)
  useEffect(() => { let dead = false; setExt(null); void getExt().then(e => { if (!dead) setExt(e) }); return () => { dead = true } }, [f.path, f.start, f.end])   // eslint-disable-line react-hooks/exhaustive-deps
  useEffect(() => {   // 参照の位置: 参照の株で合意座標の同じ範囲を写す（mode=x）。遺伝子: その株の .genes の行で、このパスの遺伝子（範囲が広すぎるときは引かない）
    let dead = false; setRef(null); setRefLen(null); setGenes(null)
    if (f.x0 == null || f.x1 == null || f.x0 < 0) return
    if (refHap && f.hap.replace(/#0$/, '') !== refHap.replace(/#0$/, '')) fetch('/api/trav/interval?' + q({ db, hap: refHap, mode: 'x', x0: f.x0, x1: f.x1 })).then(r => r.json()).then(j => { if (dead) return; const c: Cand | undefined = j.cands?.[0]; setRefLen(c && j.cands.length === 1 ? c.end - c.start : null); setRef(c ? `${intervalLabel(c).ctg}:${intervalLabel(c).range}（${refHap}、${c.exact ? '端は錨' : '近似'}${j.cands.length > 1 ? `、ほか ${j.cands.length - 1} か所` : ''}）` : `—（${(j.notes || []).join(' ') || '参照が通らない'}）`) }).catch(() => { /* 出さない */ })
    if (f.x1 - f.x0 <= 50_000) fetch('/api/trav/genes?' + q({ db, x0: f.x0, x1: f.x1, minanch: 1 })).then(r => r.json()).then(j => { if (dead) return; const names = [...new Set(((j.genes || []) as any[]).filter(g => g.pid === f.pid && (f.start == null || (g.end > f.start && g.start < f.end))).map(g => g.name as string).filter(Boolean))]; setGenes(names) }).catch(() => { /* 出さない */ })
    return () => { dead = true }
  }, [db, f.path, f.start, f.end, f.x0, f.x1, f.hap, f.pid, refHap])
  const sp = refSpecies(refHap)
  const len = iv.len
  return (<>
    <Section id="overview">
      <KV rows={[
        ['作り方', `${ORIGIN[f.origin] ?? f.origin}${f.note ? `（${f.note}）` : ''}`],
        ['株', f.hap, f.hap], ['コンティグ', iv.ctg, iv.ctg], ['範囲', `${iv.range}（1 始まり・両端を含む）`, `${iv.ctg}:${f.start + 1}-${f.end}`], ['長さ', `${len.toLocaleString()} bp${refLen != null ? `（参照 ${refLen.toLocaleString()} bp、差 ${len > refLen ? '+' : len < refLen ? '−' : '±'}${fmtLen(Math.abs(len - refLen))}）` : ''}`],
        ...(f.x0 != null && f.x1 != null && f.x0 >= 0 ? [['Linear の横軸', `${f.x0.toLocaleString()}–${f.x1.toLocaleString()}`, `x:${f.x0}-${f.x1}`] as [string, string, string]] : []),
        ...(ref ? [['参照の位置', ref, ref.replace(/（.*$/, '').replace(/,/g, '')] as [string, string, string]] : []),
        ...(genes && genes.length ? [['遺伝子', genes.slice(0, 20).join('、') + (genes.length > 20 ? ` ほか ${genes.length - 20}` : ''), genes.join(', ')] as [string, string, string]] : []),
      ]} />
      {ext?.info && ext.info.length > 0 && <div data-testid="iv-ins-info" style={{ color: '#444', whiteSpace: 'pre-wrap', fontSize: 11, margin: '4px 0' }}>{ext.info.join('\n')}</div>}
      <div style={{ display: 'flex', gap: 4, flexWrap: 'wrap', marginTop: 8 }}>
        {onGoLinear && <button className="ui-btn ui-btn-sm" onClick={onGoLinear} title="Linear をこの区間の横軸の範囲へ（今のレベルが Nodes・Bases ならそのレベルで）">Linear で見る</button>}
        {onRoute && <button className="ui-btn ui-btn-sm" onClick={onRoute} title="このコンティグのドットプロットを Linear の右に開く（参照・ほかの株との対応）">ドットプロットを見る</button>}
      </div>
    </Section>
    {mid}
    <Section id="seq" extra={`${len.toLocaleString()} bp`}>
      <IntervalSeq db={db} f={f} ext={{ name: ext?.name ?? `${f.hap.replace(/#/g, '_')}_${iv.ctg}_${f.start + 1}-${f.end}`, getSeq: ext?.getSeq ?? (async () => ''), organism: ext?.organism ?? sp.organism, ucscDb: ext?.ucscDb !== undefined ? ext.ucscDb : sp.ucscDb, vcf: ext?.vcf, resultKey: ext?.resultKey ?? `iv:${f.path}:${f.start}-${f.end}` }} useExtSeq={!!ext?.getSeq} />
    </Section>
  </>)
}

/** 12-16: グラフに描く経路（通る順の一筆書き）の節 */
export function RouteSection({ on, setOn, wide, setWide, resp, color, pins, pinned, onPin, onUnpin, onPick }: { on: boolean; setOn: (v: boolean) => void; wide: boolean; setWide: (v: boolean) => void; resp?: RouteResp; color?: number
  pins: { key: string; f: IvFocus; wide: boolean; color: number }[]; pinned: boolean; onPin: () => void; onUnpin: (key: string) => void; onPick: (f: IvFocus) => void }) {
  const hex = (c: number) => '#' + c.toString(16).padStart(6, '0')
  const note = !on ? '' : !resp ? '読み込み中…' : resp.tooBig ? 'グラフの表示範囲が広すぎる。拡大すると描く' : resp.error ? `描けない: ${resp.error}` : !resp.runs.length ? 'この区間はグラフの表示範囲に無い' : resp.truncated ? '長いので途中まで描いている' : ''
  return (
    <Section id="path">
      <label style={{ display: 'flex', gap: 5, alignItems: 'center' }} title="この区間をコンティグが通る順に結んだ線。薄い色から濃い色へ進む。矢羽根は進む向き、数字はコンティグの座標、同じノードを 2 回通る所は平行な 2 本">
        <input type="checkbox" data-testid="route-on" checked={on} onChange={e => setOn(e.target.checked)} />グラフに経路を描く{on && color != null && <span style={{ width: 22, height: 5, borderRadius: 2, background: `linear-gradient(90deg, ${hex(color)}44, ${hex(color)})` }} />}</label>
      {on && (<>
        <label style={{ display: 'flex', gap: 5, alignItems: 'center' }} title="同じコンティグの前後 5 Mb も描く（この区間がどこから来てどこへ続くか）"><input type="checkbox" data-testid="route-wide" checked={wide} onChange={e => setWide(e.target.checked)} />前後 5 Mb も描く</label>
        {note && <div data-testid="route-note" style={{ color: 'var(--ui-muted)', fontSize: 11 }}>{note}</div>}
        {!pinned && <button className="ui-btn ui-btn-sm" data-testid="route-pin" style={{ marginTop: 4 }} onClick={onPin} title="別の区間を選んでも、この経路をグラフに残す（4 本まで）">この経路を残す</button>}
      </>)}
      {pins.map(p => <div key={p.key} style={{ display: 'flex', gap: 5, alignItems: 'center', marginTop: 3 }}>
        <span style={{ width: 10, height: 10, borderRadius: 2, background: hex(p.color), flex: 'none' }} />
        <button className="ui-menu-item" style={{ minHeight: 18, padding: '0 4px', flex: 1 }} onClick={() => onPick(p.f)}>{p.f.hap} {intervalLabel(p.f).ctg}:{intervalLabel(p.f).range}{p.wide ? '（前後も）' : ''}</button>
        <button className="ui-btn ui-btn-sm ui-btn-ghost" onClick={() => onUnpin(p.key)} title="この経路を消す">×</button></div>)}
    </Section>)
}

function IntervalSeq({ db, f, ext, useExtSeq }: { db: string; f: IvFocus; ext: ExtOpts; useExtSeq: boolean }) {
  const len = f.end - f.start
  const [r, setR] = useState<{ seq: string; exact: boolean; note?: string; src?: string } | null>(null); const [err, setErr] = useState<string | null>(null); const [want, setWant] = useState(len <= SEQ_AUTO)
  useEffect(() => { setR(null); setErr(null); setWant(len <= SEQ_AUTO) }, [f.path, f.start, f.end, len])
  useEffect(() => {
    if (!want || len > SEQ_MAX) return; let dead = false
    const p = useExtSeq ? ext.getSeq().then(seq => ({ seq, exact: true, src: 'insann' })) : fetch('/api/seq/path?' + q({ db, pid: f.pid, path: f.pid == null ? f.path : undefined, start: f.start, end: f.end })).then(async x => { const j = await x.json(); if (!x.ok || j.error) throw new Error(j.error || 'HTTP ' + x.status); return j })
    p.then(j => { if (!dead) setR(j) }).catch(e => { if (!dead) setErr(String(e.message ?? e)) })
    return () => { dead = true }
  }, [want, db, f.pid, f.path, f.start, f.end])   // eslint-disable-line react-hooks/exhaustive-deps
  if (len > SEQ_MAX) return <div style={{ color: 'var(--ui-muted)' }}>{len.toLocaleString()} bp は配列を取る上限（{SEQ_MAX.toLocaleString()} bp）を超える。区間を短くする</div>
  if (!want) return <div><button className="ui-btn ui-btn-sm" onClick={() => setWant(true)}>配列を取る（{len.toLocaleString()} bp）</button></div>
  if (err) return <div style={{ color: 'var(--ui-warn, #b45309)' }} data-testid="seq-error">配列を取れない: {err}</div>
  if (!r) return <div style={{ color: 'var(--ui-muted)' }}>配列を取っている…</div>
  return (<>
    {(r.note || !r.exact) && <div style={{ color: 'var(--ui-muted)', fontSize: 11, marginBottom: 3 }}>{r.note ?? '端が近似'}</div>}
    <SeqBox name={ext.name} seq={r.seq} len={r.seq.length} ext={{ ...ext, getSeq: async () => r.seq }} />
  </>)
}

/** グラフで ノード P を調べている間に Q を Shift＋クリック → 両方を通る株 → 株（何回目）→ 区間（§5.1） */
export function PairPick({ db, a, b, onCancel }: { db: string; a: { name: string; id: number }; b: { name: string; id: number }; onCancel: () => void }) {
  // 11-25 改: 両方を通る株（node_paths の積）ごとに区間を先に作ってみて、区間の出る株だけを出す（以前は選んでから「作れない」になることがあった）
  const [haps, setHaps] = useState<{ hap: string; n: number }[] | null>(null); const [busy, setBusy] = useState(''); const [why, setWhy] = useState<Record<string, string>>({})
  const [cands, setCands] = useState<{ hap: string; list: Cand[] } | null>(null); const [showWhy, setShowWhy] = useState(false)
  useEffect(() => {
    let dead = false; setHaps(null); setCands(null); setWhy({})
    Promise.all([a.id, b.id].map(id => fetch(`/api/node_paths?db=${encodeURIComponent(db)}&id=${id}`).then(r => r.json())))
      .then(async ([x, y]) => { const sb = new Set((y.haps || []).map((h: any) => h.hap)); const both = ((x.haps || []) as any[]).map(h => h.hap as string).filter(h => sb.has(h))
        if (!both.length) { if (!dead) setHaps([]); return }
        const j = await (await fetch('/api/trav/interval?' + q({ db, mode: 'nodes', a: a.name, b: b.name, haps: both.join(',') }))).json()
        if (dead) return; const by = j.byHap || {}; setHaps(both.filter(h => by[h] > 0).map(h => ({ hap: h, n: by[h] }))); setWhy(j.why || {}) })
      .catch(() => { if (!dead) setHaps([]) })
    return () => { dead = true }
  }, [db, a.id, b.id, a.name, b.name])
  const pick = async (h: { hap: string; n: number }) => {   // 株を選んだら、その株だけ bp に直した候補を取る
    setBusy(h.hap); try { const j = await (await fetch('/api/trav/interval?' + q({ db, hap: h.hap, mode: 'nodes', a: a.name, b: b.name }))).json(); const list: Cand[] = j.cands || []
      if (list.length === 1) { sel.setFocus(candToFocus(list[0], 'graph', `${a.name} → ${b.name}`)); return }
      setCands({ hap: h.hap, list }); if (!list.length) setWhy(w => ({ ...w, [h.hap]: (j.notes || []).join(' ') || '区間にできない' })) } finally { setBusy('') } }
  const nWhy = Object.keys(why).length
  return (
    <div data-testid="pair-pick" style={{ padding: '8px 14px', userSelect: 'text' }}>
      <div style={{ fontWeight: 600 }}>区間: {a.name} → {b.name}</div>
      <div style={{ color: 'var(--ui-muted)', fontSize: 11, margin: '2px 0 6px' }}>両方を同じコンティグの上で通る株を選ぶ（Esc でやめて {a.name} に戻る）</div>
      {!haps && <div style={{ color: 'var(--ui-muted)' }}>両方を通る株と区間を調べている…</div>}
      {haps && !haps.length && <div style={{ color: 'var(--ui-muted)' }}>両方を同じコンティグの上で通る株が無い</div>}
      {!cands && haps && haps.map(h => <button key={h.hap} className="ui-menu-item" style={{ minHeight: 20, padding: '1px 6px' }} disabled={!!busy} onClick={() => void pick(h)}>{h.hap}{h.n > 1 ? `（${h.n} か所）` : ''}{busy === h.hap ? ' …' : ''}</button>)}
      {!cands && nWhy > 0 && (<div style={{ marginTop: 6, fontSize: 11, color: 'var(--ui-muted)' }}>
        <button className="ui-btn ui-btn-sm ui-btn-ghost" onClick={() => setShowWhy(v => !v)}>{showWhy ? '▼' : '▶'} 除いた株 {nWhy}</button>
        {showWhy && Object.entries(why).slice(0, 100).map(([h, w]) => <div key={h}>{h}: {w}</div>)}</div>)}
      {cands && (<div>
        <div style={{ margin: '4px 0' }}>{cands.hap}: {cands.list.length ? '何回目かを選ぶ' : `区間にできない（${why[cands.hap] ?? ''}）`}</div>
        {cands.list.map((c, i) => <button key={i} className="ui-menu-item" style={{ minHeight: 20, padding: '1px 6px' }} onClick={() => sel.setFocus(candToFocus(c, 'graph', `${a.name} → ${b.name}、${i + 1} 回目`))}>{i + 1} 回目 {intervalLabel(c).ctg}:{intervalLabel(c).range}（{(c.end - c.start).toLocaleString()} bp）</button>)}
        <button className="ui-btn ui-btn-sm" style={{ marginTop: 4 }} onClick={() => setCands(null)}>株を選び直す</button>
      </div>)}
      <div style={{ marginTop: 8 }}><button className="ui-btn ui-btn-sm" onClick={onCancel}>やめる</button></div>
    </div>)
}

/** 入力で作る（§5.3）: 株＋コンティグの座標、または 株＋参照の座標（.refx で写して、写した座標を確かめてから） */
const parseRange = (s: string): { chrom: string; start: number; end: number } | null => {
  const m = /^\s*(\S+?):\s*([\d,._]+)\s*([kKmM]?)\s*(?:-\s*([\d,._]+)\s*([kKmM]?))?\s*$/.exec(s); if (!m) return null
  const num = (v: string, u: string) => { const x = parseFloat(v.replace(/[,_]/g, '')); return Math.round(x * (/m/i.test(u) ? 1e6 : /k/i.test(u) ? 1e3 : 1)) }
  const a = num(m[2], m[3] || m[5] || ''), b = m[4] ? num(m[4], m[5] || '') : a; if (!Number.isFinite(a) || !Number.isFinite(b)) return null
  return { chrom: m[1], start: Math.min(a, b) - 1, end: Math.max(a, b) }   // 入力は 1 始まり・両端を含む → 0 始まり・終端を含まない
}
export function IntervalForm({ db, haps, refHap, onClose }: { db: string; haps: string[]; refHap: string | null; onClose?: () => void }) {
  const chosen = sel.names(); const order = [...chosen, ...haps.filter(h => !chosen.some(c => c.replace(/#0$/, '') === h.replace(/#0$/, ''))).sort()]
  const [hap, setHap] = useState(order[0] ?? ''); const [kind, setKind] = useState<'contig' | 'ref'>('contig'); const [txt, setTxt] = useState('')
  const [res, setRes] = useState<{ list: Cand[]; notes: string[] } | null>(null); const [err, setErr] = useState('')
  const go = async () => {
    setErr(''); setRes(null); const r = parseRange(txt); if (!r) { setErr('読めない座標（例 chr8:8.21M-8.26M、JAHKSE010000012.1:1,203,401-1,251,880）'); return }
    const p = kind === 'contig' ? { db, hap, mode: 'path', contig: r.chrom, start: r.start, end: r.end } : { db, hap, mode: 'ref', rchrom: r.chrom, rs: r.start, re: r.end, ref: refHap ? refHap.split('#')[0] : undefined }
    try { const j = await (await fetch('/api/trav/interval?' + q(p))).json(); const list: Cand[] = j.cands || []
      if (kind === 'contig' && list.length === 1) { sel.setFocus(candToFocus(list[0], 'typed')); onClose?.(); return }
      setRes({ list, notes: j.notes || [] }) } catch (e) { setErr(String(e)) } }
  return (
    <div data-testid="interval-form" style={{ padding: '8px 14px', borderBottom: '1px solid var(--ui-border)' }}>
      <div style={{ fontWeight: 600, marginBottom: 4 }}>区間を入力</div>
      <div style={{ display: 'flex', gap: 6, alignItems: 'center', marginBottom: 4 }}><label style={{ width: 36 }}>株</label>
        <select className="ui-select ui-select-sm" value={hap} onChange={e => setHap(e.target.value)} style={{ flex: 1, minWidth: 0 }}>{order.map(h => <option key={h} value={h}>{h}{chosen.includes(h) ? '（選んだ株）' : ''}</option>)}</select></div>
      <div style={{ display: 'flex', gap: 10, marginBottom: 4 }}>
        <label><input type="radio" checked={kind === 'contig'} onChange={() => setKind('contig')} /> コンティグ</label>
        <label><input type="radio" checked={kind === 'ref'} onChange={() => setKind('ref')} /> 参照{refHap ? `（${refHap}）` : ''}</label></div>
      <div style={{ display: 'flex', gap: 4 }}><input className="ui-input ui-select-sm" style={{ flex: 1, minWidth: 0 }} value={txt} onChange={e => setTxt(e.target.value)} onKeyDown={e => { if (e.key === 'Enter') void go() }}
        placeholder={kind === 'contig' ? 'コンティグ:1,203,401-1,251,880' : 'chr8:8.21M-8.26M'} data-testid="interval-form-coord" />
        <button className="ui-btn ui-btn-sm" onClick={() => void go()}>{kind === 'contig' ? 'この区間にする' : '写す'}</button></div>
      <div style={{ color: 'var(--ui-muted)', fontSize: 11, marginTop: 3 }}>1 始まり・両端を含む。k・M の単位も読む</div>
      {err && <div style={{ color: 'var(--ui-warn, #b45309)', marginTop: 4 }}>{err}</div>}
      {res && (<div style={{ marginTop: 6 }} data-testid="interval-form-result">
        {res.notes.map((n, i) => <div key={i} style={{ color: 'var(--ui-muted)', fontSize: 11 }}>{n}</div>)}
        {!res.list.length && <div>候補なし</div>}
        {res.list.map((c, i) => <div key={i} style={{ display: 'flex', gap: 6, alignItems: 'center', margin: '2px 0' }}><span style={{ flex: 1 }}>{c.hap} {intervalLabel(c).ctg}:{intervalLabel(c).range}（{(c.end - c.start).toLocaleString()} bp{c.exact ? '、端は錨' : '、近似'}）</span>
          <button className="ui-btn ui-btn-sm" onClick={() => { sel.setFocus(candToFocus(c, 'typed', kind === 'ref' ? `参照 ${txt} を写した` : undefined)); onClose?.() }}>この区間にする</button></div>)}
      </div>)}
      {onClose && <div style={{ marginTop: 6 }}><button className="ui-btn ui-btn-sm" onClick={onClose}>閉じる</button></div>}
    </div>)
}
void extResults
