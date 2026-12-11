import { useEffect, useMemo, useRef, useState, useSyncExternalStore } from 'react'
import { sel, slotLabel, intervalLabel, type Slot, type Focus } from '../selection'
import { Section } from './Inspector'
import { drawDotplot, type DotSeg } from './dotplot'
import { formPost } from './extAnnot'

// 比較（11-26、段階 4。設計 amipa-lab/plans/selection-inspector.md §6）。
//   inspector の「比較」の節: 枠 A・B に、いま調べているもの（ノード・株の区間）か貼り付けた配列を置き、「比べる」で minimap2 の整列を結果の窓に出す。
//   結果の窓: 一致率・違いの数・ドットプロット（道筋のパネルと同じ描き方、dotplot.ts）・違いの一覧（クリックでグラフと Linear をそこへ）。
//   共有するノードの区間は、整列の結果とは別の注記として、ドットプロットの下に薄く敷くだけ（設計判断 5）。
const kb = (n: number) => n >= 1e6 ? (n / 1e6).toFixed(2) + ' Mb' : n >= 1e3 ? (n / 1e3).toFixed(1) + ' kb' : Math.round(n) + ' bp'
const fmt = (n: number) => Math.round(n).toLocaleString('en-US')
export const CMP_MAX_BP = 1_000_000, BLAST2_MAX_BP = 100_000
type CmpSlot = Exclude<Slot, null>

/** 枠に置ける形（ノードと株の区間と貼り付け。辺・リードは置けない） */
export const slotable = (f: Focus | null): f is Extract<Focus, { kind: 'node' | 'interval' }> => !!f && (f.kind === 'node' || f.kind === 'interval')
const toBody = (v: CmpSlot) => v.kind === 'node' ? { kind: 'node', name: v.name } : v.kind === 'interval' ? { kind: 'interval', path: v.path, pid: v.pid, start: v.start, end: v.end, hap: v.hap } : v.kind === 'typed-seq' ? { kind: 'typed-seq', name: v.name, seq: v.seq } : null
const slotLen = (v: Slot): number | null => !v ? null : v.kind === 'interval' ? v.end - v.start : v.kind === 'typed-seq' ? v.seq.length : null

/** FASTA か素の配列を読む（最初の 1 本だけ） */
export function parseFasta(text: string, fallback: string): { name: string; seq: string } | { error: string } {
  const lines = text.replace(/\r/g, '').split('\n'); let name = fallback; const out: string[] = []; let seen = false
  for (const l of lines) { if (l.startsWith('>')) { if (seen) break; seen = true; if (!out.length) name = l.slice(1).trim().split(/\s+/)[0] || fallback; continue } out.push(l.replace(/\s+/g, '')) }
  const seq = out.join('').toUpperCase()
  if (!seq) return { error: '配列が空' }
  if (/[^ACGTNRYKMSWBDHV*-]/i.test(seq)) return { error: '塩基でない文字がある（A・C・G・T・N と IUPAC の記号だけ）' }
  return { name, seq: seq.replace(/[*-]/g, '') }
}

/** 枠の配列をブラウザに取る（BLAST の 2 配列の比較のときだけ。minimap2 の比較はサーバが取る） */
async function seqOfSlot(db: string, v: CmpSlot): Promise<{ name: string; seq: string }> {
  if (v.kind === 'typed-seq') return { name: v.name, seq: v.seq }
  if (v.kind === 'node') { const r = await fetch(`/api/leaf_seq?db=${encodeURIComponent(db)}&name=${encodeURIComponent(v.name)}&full=1`).then(x => x.json()); if (!r.seq) throw new Error(`${v.name} の配列が無い（葉のノードだけ）`); return { name: v.name, seq: r.seq } }
  if (v.kind === 'interval') { const p = new URLSearchParams({ db, start: String(v.start), end: String(v.end) }); if (v.pid != null) p.set('pid', String(v.pid)); else p.set('path', v.path)
    const r = await fetch('/api/seq/path?' + p).then(x => x.json()); if (r.error) throw new Error(r.error); const iv = intervalLabel(v); return { name: `${v.hap.replace(/#/g, '_')}_${iv.ctg}_${v.start + 1}-${v.end}`, seq: r.seq } }
  throw new Error('この枠は比べられない')
}
const revcomp = (s: string) => s.split('').reverse().map(c => ({ A: 'T', C: 'G', G: 'C', T: 'A', a: 't', c: 'g', g: 'c', t: 'a' } as Record<string, string>)[c] ?? c).join('')

/** inspector の「比較」の節（ノード・株の区間で出す） */
export function CompareSection({ db, cur }: { db: string; cur: Extract<Focus, { kind: 'node' | 'interval' }> }) {
  const st = useSyncExternalStore(sel.subscribe, sel.get).cmp
  const [paste, setPaste] = useState<'a' | 'b' | null>(null); const [txt, setTxt] = useState(''); const [msg, setMsg] = useState('')
  const lenA = slotLen(st.a), lenB = slotLen(st.b)
  const over = (n: number | null) => n != null && n > CMP_MAX_BP
  const ready = !!st.a && !!st.b && !over(lenA) && !over(lenB)
  const slotRow = (w: 'a' | 'b') => { const v = st[w]
    return (
      <div data-testid={'cmp-slot-' + w} style={{ display: 'flex', alignItems: 'baseline', gap: 4, marginBottom: 4 }}>
        <b style={{ width: 14 }}>{w.toUpperCase()}</b>
        <span style={{ flex: 1, minWidth: 0, wordBreak: 'break-all', color: v ? 'var(--ui-text)' : 'var(--ui-muted)' }}>{slotLabel(v)}{over(slotLen(v)) ? <span style={{ color: '#b45309' }}>（{kb(CMP_MAX_BP)} を超える）</span> : null}</span>
        {v && <button className="ui-btn ui-btn-sm" title={`枠 ${w.toUpperCase()} を空にする`} onClick={() => sel.setCmp(w, null)}>×</button>}
      </div>) }
  const put = (w: 'a' | 'b') => { sel.setCmp(w, { ...cur } as CmpSlot); setMsg('') }
  const blast2 = async () => {
    if (!st.a || !st.b) return; setMsg('配列を取っている…')
    try { const [a, b] = await Promise.all([seqOfSlot(db, st.a), seqOfSlot(db, st.b)])
      if (a.seq.length > BLAST2_MAX_BP || b.seq.length > BLAST2_MAX_BP) { setMsg(`BLAST の 2 配列の比較はそれぞれ ${kb(BLAST2_MAX_BP)} まで（A ${kb(a.seq.length)}・B ${kb(b.seq.length)}）`); return }
      const bs = st.orient === 'rcB' ? revcomp(b.seq) : b.seq
      formPost('https://blast.ncbi.nlm.nih.gov/Blast.cgi', { PAGE_TYPE: 'BlastSearch', PROGRAM: 'blastn', BLAST_SPEC: 'blast2seq', BLAST_PROGRAMS: 'megaBlast', QUERY: `>${a.name}\n${a.seq}\n`, SUBJECTS: `>${b.name}${st.orient === 'rcB' ? '_revcomp' : ''}\n${bs}\n`, LINK_LOC: 'align2seq' })
      setMsg('BLAST の 2 配列の比較を新しいタブで開いた（実行はそのタブで押す）')
    } catch (e) { setMsg(String((e as Error).message ?? e)) }
  }
  return (
    <Section id="cmp" extra={st.a || st.b ? `A ${st.a ? '●' : '○'}・B ${st.b ? '●' : '○'}` : undefined}>
      <div data-testid="cmp-section">
        {slotRow('a')}{slotRow('b')}
        <div style={{ display: 'flex', gap: 4, flexWrap: 'wrap', margin: '4px 0' }}>
          <button className="ui-btn ui-btn-sm" data-testid="cmp-put-a" onClick={() => put('a')} title="いま調べているものを枠 A に置く">A に置く</button>
          <button className="ui-btn ui-btn-sm" data-testid="cmp-put-b" onClick={() => put('b')} title="いま調べているものを枠 B に置く">B に置く</button>
          <button className="ui-btn ui-btn-sm" onClick={() => sel.swapCmp()} disabled={!st.a && !st.b}>入れ替える</button>
          <button className="ui-btn ui-btn-sm" onClick={() => { setPaste(p => p ? null : (st.a ? 'b' : 'a')); setTxt('') }} title="FASTA か配列を貼って枠に置く（手元の配列やほかの DB の配列と比べる）">配列を貼る</button>
        </div>
        {paste && (
          <div style={{ margin: '4px 0' }}>
            <div style={{ display: 'flex', gap: 6, alignItems: 'center', marginBottom: 3 }}>置く枠
              <label><input type="radio" checked={paste === 'a'} onChange={() => setPaste('a')} /> A</label><label><input type="radio" checked={paste === 'b'} onChange={() => setPaste('b')} /> B</label></div>
            <textarea data-testid="cmp-paste" value={txt} onChange={e => setTxt(e.target.value)} rows={4} placeholder=">名前&#10;ACGT…" style={{ width: '100%', fontFamily: 'monospace', fontSize: 11, boxSizing: 'border-box' }} />
            <div style={{ display: 'flex', gap: 4, marginTop: 3 }}>
              <button className="ui-btn ui-btn-sm" onClick={() => { const r = parseFasta(txt, '貼り付け'); if ('error' in r) { setMsg(r.error); return } if (r.seq.length > CMP_MAX_BP) { setMsg(`${kb(r.seq.length)} は ${kb(CMP_MAX_BP)} を超える`); return } sel.setCmp(paste, { kind: 'typed-seq', name: r.name, seq: r.seq }); setPaste(null); setMsg('') }}>置く</button>
              <button className="ui-btn ui-btn-sm" onClick={() => setPaste(null)}>やめる</button></div>
          </div>)}
        <div style={{ display: 'flex', gap: 8, alignItems: 'center', flexWrap: 'wrap', margin: '4px 0' }}>
          <label title="自動: B をそのままアラインメントし、主な当たりが逆向きなら知らせる。順: そのまま。B を逆相補: B を逆相補にしてからアラインメント（A と逆向きの株・逆位の中）">向き <select data-testid="cmp-orient" value={st.orient} onChange={e => sel.setCmpOpt({ orient: e.target.value as 'auto' | 'fwd' | 'rcB' })}>
            <option value="auto">自動</option><option value="fwd">順</option><option value="rcB">B を逆相補</option></select></label>
          <label title="同じ DB の株の区間どうしのとき、2 つが共有するノードの区間をドットプロットに薄く重ねる（アラインメントの結果ではなく、グラフの上の対応の注記）"><input type="checkbox" checked={st.shared} onChange={e => sel.setCmpOpt({ shared: e.target.checked })} /> 共有するノードを重ねる</label>
        </div>
        <div style={{ display: 'flex', gap: 4, flexWrap: 'wrap' }}>
          <button className="ui-btn ui-btn-sm" data-testid="cmp-run" disabled={!ready} onClick={() => sel.runCompare()} title={`サーバで minimap2（-x asm20）を走らせる。各 ${kb(CMP_MAX_BP)} まで`}>比べる（minimap2）</button>
          <button className="ui-btn ui-btn-sm" disabled={!st.a || !st.b} onClick={() => void blast2()} title={`NCBI BLAST の 2 配列の比較（blastn）に A と B を入れて新しいタブで開く。それぞれ ${kb(BLAST2_MAX_BP)} まで。結果はこの画面に戻らない`}>BLAST で 2 配列（新しいタブ）</button>
        </div>
        {msg && <div style={{ color: 'var(--ui-muted)', marginTop: 4 }}>{msg}</div>}
      </div>
    </Section>)
}

// ---- 結果の窓 ----
interface Blk { a0: number; a1: number; b0: number; b1: number; strand: number; ident: number; nmatch: number; alen: number; tp: string }
interface Df { kind: string; a: number; b: number; len: number; ref?: string; alt?: string; blk?: number }
interface CmpResp { error?: string; method: string; version: string; args: string; lenA: number; lenB: number; nameA: string; nameB: string; orient: string; rcB: boolean; orientB: number; blocks: Blk[]; identity: number; aligned: number; diffs: Df[]; nDiffs: number; notes: string[]; ms: number; truncated?: string
  shared?: { segs?: { a0: number; a1: number; b0: number; b1: number; strand: number; n: number }[]; sharedBp?: number; error?: string } }
export interface CmpJump { side: 'a' | 'b'; slot: CmpSlot; pos: number; len: number }   // pos＝その枠の配列の中の 0 始まりの位置（B は元の向き）
const KINDS = ['SNP', '挿入', '欠失', '逆向き', 'A だけ', 'B だけ']
const KIND_TIP: Record<string, string> = { SNP: '1 塩基の置き換え（A の塩基 > B の塩基）', '挿入': 'A にあって B に無い（A の位置から長さ分）', '欠失': 'B にあって A に無い（A ではこの位置の間）', '逆向き': '主な当たりと逆向きに揃った区間（逆位の候補）', 'A だけ': 'A のどこにも揃わなかった範囲（50 bp 以上）', 'B だけ': 'B のどこにも揃わなかった範囲（50 bp 以上）' }

export function CompareWindow({ db, run, a, b, orient, shared, onJump, onClose }: { db: string; run: number; a: CmpSlot; b: CmpSlot; orient: string; shared: boolean; onJump: (j: CmpJump) => void; onClose: () => void }) {
  const [r, setR] = useState<CmpResp | null>(null); const [err, setErr] = useState<string | null>(null); const [kind, setKind] = useState<string>(''); const [pos, setPos] = useState<{ x: number; y: number } | null>(null)
  const svg = useRef<SVGSVGElement>(null); const drag = useRef<{ dx: number; dy: number } | null>(null)
  useEffect(() => {
    let dead = false; setR(null); setErr(null); setKind('')
    fetch('/api/compare', { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify({ db, a: toBody(a), b: toBody(b), orient, shared: shared ? 1 : 0 }) })
      .then(async x => { const j = await x.json(); if (dead) return; if (!x.ok || j.error) setErr(j.error || 'HTTP ' + x.status); else setR(j) }).catch(e => { if (!dead) setErr(String(e)) })
    return () => { dead = true }
  }, [run])   // eslint-disable-line react-hooks/exhaustive-deps
  // B の位置を元の向きへ（B を逆相補にしたときは数え直す）
  const bOrig = (bpos: number, len: number) => r?.rcB ? r.lenB - bpos - len : bpos
  const showA = (p: number) => a.kind === 'interval' ? a.start + p + 1 : p + 1
  const showB = (p: number) => b.kind === 'interval' ? b.start + p + 1 : p + 1
  const segs = useMemo<DotSeg[]>(() => (r?.blocks || []).map(k => ({ x0: k.a0, x1: k.a1, y0: k.strand > 0 ? k.b0 : k.b1, y1: k.strand > 0 ? k.b1 : k.b0, s: k.strand,
    title: `${k.strand > 0 ? '同じ向き' : '逆向き'}${k.tp === 'I' ? '（倒置の当たり）' : ''}  A ${fmt(showA(k.a0))}–${fmt(showA(k.a1 - 1))}  B ${fmt(showB(bOrig(k.b0, k.b1 - k.b0)))}–${fmt(showB(bOrig(k.b0, k.b1 - k.b0) + k.b1 - k.b0 - 1))}  一致 ${(100 * k.ident).toFixed(2)}%` })), [r])   // eslint-disable-line react-hooks/exhaustive-deps
  const shade = useMemo<DotSeg[]>(() => (r?.shared?.segs || []).map(s => ({ x0: s.a0, x1: s.a1, y0: s.strand > 0 ? s.b0 : s.b1, y1: s.strand > 0 ? s.b1 : s.b0, s: s.strand, title: `共有するノードの区間（注記）: ${s.n} ノード、A ${fmt(s.a1 - s.a0)} bp` })), [r])
  useEffect(() => { if (r && svg.current) drawDotplot(svg.current, { X: r.lenA, Y: r.lenB, segs, shade, xlab: `A（${kb(r.lenA)}）`, ylab: `B${r.rcB ? '（逆相補）' : ''}（${kb(r.lenB)}）` }) }, [r, segs, shade])
  const cnt = useMemo(() => { const c: Record<string, { n: number; bp: number }> = {}; for (const k of KINDS) c[k] = { n: 0, bp: 0 }; for (const d of r?.diffs || []) { c[d.kind].n++; c[d.kind].bp += d.len } return c }, [r])
  const rows = (r?.diffs || []).filter(d => !kind || d.kind === kind).sort((x, y) => (x.a < 0 ? 1e15 + x.b : x.a) - (y.a < 0 ? 1e15 + y.b : y.a))
  const SHOW = 1000
  const TD = { padding: '1px 8px 1px 0', verticalAlign: 'top' } as const
  const jump = (d: Df) => {   // A が置ける（ノード・株の区間）なら A で、だめなら B で
    if (d.a >= 0 && a.kind !== 'typed-seq') onJump({ side: 'a', slot: a, pos: d.a, len: Math.max(1, d.kind === '欠失' ? 1 : d.len) })
    else if (d.b >= 0 && b.kind !== 'typed-seq') onJump({ side: 'b', slot: b, pos: bOrig(d.b, d.kind === '挿入' ? 0 : d.len), len: Math.max(1, d.kind === '挿入' ? 1 : d.len) })
  }
  const tsv = () => {
    const head = ['kind', 'A_pos', 'B_pos', 'len', 'A_base', 'B_base'].join('\t')
    const body = (r?.diffs || []).map(d => [d.kind, d.a >= 0 ? showA(d.a) : '', d.b >= 0 ? showB(bOrig(d.b, d.kind === '挿入' ? 0 : d.len)) : '', d.len, d.kind === 'SNP' ? d.ref : d.kind === '挿入' ? d.alt ?? '' : '', d.kind === 'SNP' ? d.alt : d.kind === '欠失' ? d.ref ?? '' : ''].join('\t'))
    const meta = `# A\t${slotLabel(a)}\n# B\t${slotLabel(b)}${r?.rcB ? '（逆相補にしてアラインメント）' : ''}\n# ${r?.method} ${r?.version} ${r?.args}\n# 位置は 1 始まり（株の区間はコンティグの座標、ほかは配列の中の位置）。B の位置は元の向き\n`
    const el = document.createElement('a'); el.href = URL.createObjectURL(new Blob([meta + head + '\n' + body.join('\n') + '\n'], { type: 'text/tab-separated-values' })); el.download = 'amipa_compare.tsv'; document.body.appendChild(el); el.click(); el.remove()
  }
  const onDown = (e: React.MouseEvent) => { const box = (e.currentTarget as HTMLElement).parentElement!.getBoundingClientRect(); drag.current = { dx: e.clientX - box.left, dy: e.clientY - box.top }
    const mv = (ev: MouseEvent) => { if (drag.current) setPos({ x: Math.max(0, ev.clientX - drag.current.dx), y: Math.max(0, ev.clientY - drag.current.dy) }) }
    const up = () => { drag.current = null; window.removeEventListener('mousemove', mv); window.removeEventListener('mouseup', up) }
    window.addEventListener('mousemove', mv); window.addEventListener('mouseup', up) }
  return (
    <div data-testid="cmp-window" style={{ position: 'fixed', ...(pos ? { left: pos.x, top: pos.y } : { right: 340, top: 60 }), width: 560, maxWidth: 'calc(100vw - 16px)', maxHeight: 'calc(100vh - 80px)', overflowY: 'auto', background: '#fff', border: '1px solid var(--ui-border)', borderRadius: 6, boxShadow: '0 6px 24px rgba(0,0,0,0.18)', zIndex: 60, fontSize: 12, userSelect: 'text' }}>
      <div onMouseDown={onDown} style={{ display: 'flex', alignItems: 'center', gap: 6, padding: '6px 10px', borderBottom: '1px solid var(--ui-border)', cursor: 'move', userSelect: 'none', position: 'sticky', top: 0, background: '#fff', zIndex: 1 }}>
        <b style={{ flex: 1 }}>比較（minimap2）</b>
        <button onClick={onClose} aria-label="閉じる" style={{ border: 'none', background: 'none', cursor: 'pointer', fontSize: 18, lineHeight: 1, color: 'var(--ui-muted)' }}>×</button>
      </div>
      <div style={{ padding: '8px 10px' }}>
        <div><b>A</b> {slotLabel(a)}</div>
        <div><b>B</b> {slotLabel(b)}{orient === 'rcB' ? '（逆相補にしてアラインメント）' : ''}</div>
        {err && <div data-testid="cmp-error" style={{ color: '#b45309', marginTop: 6 }}>比べられない: {err}</div>}
        {!r && !err && <div style={{ color: 'var(--ui-muted)', marginTop: 6 }}>minimap2 を走らせている…</div>}
        {r && (<>
          <div data-testid="cmp-summary" style={{ marginTop: 6 }}>
            一致 <b data-testid="cmp-ident">{r.blocks.length ? (100 * r.identity).toFixed(2) + '%' : '—'}</b>（揃った {fmt(r.aligned)} bp。A {kb(r.lenA)}・B {kb(r.lenB)}）
            <div style={{ marginTop: 3 }}>{KINDS.filter(k => cnt[k].n).map(k => <span key={k} title={KIND_TIP[k]} style={{ marginRight: 10 }}>{k} {fmt(cnt[k].n)}{k !== 'SNP' ? `（${kb(cnt[k].bp)}）` : ''}</span>)}{r.diffs.length === 0 && r.blocks.length > 0 && <span>違いなし</span>}</div>
            {r.notes.map((n, i) => <div key={i} style={{ color: '#9a6700' }}>{n}</div>)}
            {r.truncated && <div style={{ color: '#9a6700' }}>{r.truncated}</div>}
          </div>
          <svg ref={svg} data-testid="cmp-dotplot" style={{ width: '100%', maxWidth: 420, display: 'block', margin: '6px 0' }} />
          <div style={{ fontSize: 11, color: 'var(--ui-muted)' }}>
            <span style={{ color: '#1f6feb' }}>━</span> 同じ向き　<span style={{ color: '#d1242f' }}>━</span> 逆向き
            {r.shared && !r.shared.error && <>　<span style={{ color: '#f0a500', opacity: 0.6 }}>▬</span> 共有するノードの区間（注記。アラインメントではない、{kb(r.shared.sharedBp || 0)}）</>}
            {r.shared?.error && <>　共有するノード: {r.shared.error}</>}
          </div>
          <div style={{ display: 'flex', gap: 6, alignItems: 'center', margin: '8px 0 4px' }}>
            <b>違い</b>
            <select value={kind} onChange={e => setKind(e.target.value)}><option value="">すべて（{fmt(r.diffs.length)}）</option>{KINDS.filter(k => cnt[k].n).map(k => <option key={k} value={k}>{k}（{fmt(cnt[k].n)}）</option>)}</select>
            <button className="ui-btn ui-btn-sm" onClick={tsv} disabled={!r.diffs.length}>TSV を保存</button>
            <span style={{ color: 'var(--ui-muted)', fontSize: 11 }}>行をクリックするとグラフと Linear をそこへ</span>
          </div>
          {rows.length > 0 && <table data-testid="cmp-diffs" style={{ width: '100%', borderCollapse: 'collapse', fontVariantNumeric: 'tabular-nums' }}>
            <thead><tr style={{ color: 'var(--ui-muted)', textAlign: 'left' }}><th style={TD}>種類</th><th style={{ ...TD, textAlign: 'right' }}>A の位置</th><th style={{ ...TD, textAlign: 'right' }}>B の位置</th><th style={{ ...TD, textAlign: 'right' }}>長さ</th><th style={TD}>塩基</th></tr></thead>
            <tbody>{rows.slice(0, SHOW).map((d, i) => (
              <tr key={i} className="cmp-diff-row" onClick={() => jump(d)} title={KIND_TIP[d.kind]} style={{ cursor: (d.a >= 0 && a.kind !== 'typed-seq') || (d.b >= 0 && b.kind !== 'typed-seq') ? 'pointer' : 'default', borderTop: '1px solid #f0f0f0' }}>
                <td style={{ ...TD, whiteSpace: 'nowrap', color: d.kind === '逆向き' ? '#d1242f' : undefined }}>{d.kind}</td>
                <td style={{ ...TD, textAlign: 'right', whiteSpace: 'nowrap' }}>{d.a >= 0 ? fmt(showA(d.a)) : ''}</td>
                <td style={{ ...TD, textAlign: 'right', whiteSpace: 'nowrap' }}>{d.b >= 0 ? fmt(showB(bOrig(d.b, d.kind === '挿入' ? 0 : d.len))) : ''}</td>
                <td style={{ ...TD, textAlign: 'right', whiteSpace: 'nowrap' }}>{d.kind === 'SNP' ? '' : kb(d.len)}</td>
                <td style={{ ...TD, fontFamily: 'monospace', wordBreak: 'break-all' }}>{d.kind === 'SNP' ? `${d.ref}>${d.alt}` : d.kind === '挿入' ? d.alt : d.kind === '欠失' ? d.ref : ''}{(d.kind === '挿入' || d.kind === '欠失') && d.len > 50 ? '…' : ''}</td>
              </tr>))}</tbody>
          </table>}
          {rows.length > SHOW && <div style={{ color: 'var(--ui-muted)' }}>ほか {fmt(rows.length - SHOW)} 件（TSV には全部）</div>}
          <div style={{ color: 'var(--ui-muted)', fontSize: 10, marginTop: 6 }}>{r.version ? `minimap2 ${r.version}` : 'minimap2'}　{r.args}（A を問い合わせ、B を参照に。{r.ms} ms）。位置は 1 始まり（株の区間はコンティグの座標）。B の位置は元の向き</div>
        </>)}
      </div>
    </div>)
}
