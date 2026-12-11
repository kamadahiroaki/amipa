import { useEffect, useState, type ReactNode } from 'react'
import { sel, type Strain } from '../selection'

// 右パネルの調べる窓（inspector。11-25、段階 1。設計 amipa-lab/plans/selection-inspector.md §4）。
//   見出し（種類と名前、右に × ＝ いま調べているもの を外す）と、決まった順の節（概要 / 通る株 / リード / 配列 / 比較）。当てはまらない節は出さない。
//   節の見出しは開閉できる（開閉はブラウザに覚える）。閉じた節の中身は描かない＝重い問い合わせは節を開いたときに初めて送る

/** 小さなコピーのボタン（11-25）。押すと text をクリップボードへ、少しの間「✓」 */
export function CopyBtn({ text, title }: { text: string; title?: string }) {
  const [ok, setOk] = useState(false)
  return <button type="button" data-testid="copy-btn" title={title ?? `コピー: ${text.length > 80 ? text.slice(0, 80) + '…' : text}`} aria-label="コピー"
    onClick={async e => { e.stopPropagation(); try { await navigator.clipboard.writeText(text) } catch { const ta = document.createElement('textarea'); ta.value = text; document.body.appendChild(ta); ta.select(); try { document.execCommand('copy') } catch { /* */ } ta.remove() } setOk(true); setTimeout(() => setOk(false), 1200) }}
    style={{ border: 'none', background: 'none', cursor: 'pointer', color: ok ? '#2f9e44' : 'var(--ui-muted)', fontSize: 11, padding: '0 3px', lineHeight: 1, verticalAlign: 'baseline', userSelect: 'none' }}>{ok ? '✓' : '⧉'}</button>
}

export const SECTION_ORDER = ['overview', 'strains', 'reads', 'seq', 'path', 'cmp'] as const
const LABEL: Record<string, string> = { overview: '概要', strains: '通る株', reads: 'リード', seq: '配列', path: '経路', cmp: '比較' }
const openKey = (id: string) => 'amipa.insp.open.' + id
function loadOpen(id: string): boolean { try { const v = localStorage.getItem(openKey(id)); return v == null ? true : v === '1' } catch { return true } }

export default function Inspector({ kind, title, sub, onClear, children, copy }: { kind: string; title: ReactNode; sub?: ReactNode; onClear: () => void; children: ReactNode; copy?: string }) {
  return (
    <div data-testid="inspector" style={{ fontSize: 12, userSelect: 'text', WebkitUserSelect: 'text', cursor: 'text' }}>
      <div style={{ display: 'flex', alignItems: 'flex-start', gap: 6, padding: '10px 10px 8px 14px', borderBottom: '1px solid var(--ui-border)', position: 'sticky', top: 0, background: 'var(--ui-panel)', zIndex: 2 }}>
        <div style={{ flex: 1, minWidth: 0 }}>
          <div style={{ fontSize: 11, color: 'var(--ui-muted)', letterSpacing: '0.04em' }} data-testid="inspector-kind">{kind}</div>
          <div style={{ fontWeight: 700, fontSize: 13, color: 'var(--ui-text)', wordBreak: 'break-all' }}><span data-testid="inspector-title">{title}</span>{copy && <CopyBtn text={copy} />}</div>
          {sub && <div style={{ color: 'var(--ui-muted)', marginTop: 2 }}>{sub}</div>}
        </div>
        <button onClick={onClear} title="いま調べているものを外す（Esc・グラフか Linear の何も無い所のクリックでも外れる）" aria-label="いま調べているものを外す" data-testid="inspector-clear"
          style={{ border: 'none', background: 'none', cursor: 'pointer', color: 'var(--ui-muted)', fontSize: 18, lineHeight: 1, padding: '0 2px', userSelect: 'none' }}>×</button>
      </div>
      {children}
    </div>
  )
}

export function Section({ id, extra, children }: { id: typeof SECTION_ORDER[number]; extra?: ReactNode; children: ReactNode }) {
  const [open, setOpen] = useState(() => loadOpen(id))
  const toggle = () => setOpen(v => { const nv = !v; try { localStorage.setItem(openKey(id), nv ? '1' : '0') } catch { /* 覚えられなくてもよい */ } return nv })
  return (
    <div data-testid={'insp-sec-' + id} style={{ borderBottom: '1px solid var(--ui-border)' }}>
      <button onClick={toggle} aria-expanded={open}
        style={{ display: 'flex', alignItems: 'baseline', gap: 6, width: '100%', border: 'none', background: 'none', cursor: 'pointer', padding: '7px 14px', textAlign: 'left', font: 'inherit', userSelect: 'none' }}>
        <span style={{ color: 'var(--ui-muted)', width: 9, fontSize: 9 }}>{open ? '▼' : '▶'}</span>
        <span style={{ fontWeight: 600, fontSize: 12, color: 'var(--ui-text)' }}>{LABEL[id]}</span>
        {extra && <span style={{ color: 'var(--ui-muted)', fontSize: 11, overflow: 'hidden', textOverflow: 'ellipsis', whiteSpace: 'nowrap' }}>{extra}</span>}
      </button>
      {open && <div style={{ padding: '0 14px 10px' }}>{children}</div>}
    </div>
  )
}

export function KV({ rows }: { rows: ([string, ReactNode] | [string, ReactNode, string])[] }) {
  return (
    <table style={{ width: '100%', borderCollapse: 'collapse' }}><tbody>
      {rows.map(r => { const [k, v] = r; return (
        <tr key={k}>
          <td style={{ color: 'var(--ui-muted)', padding: '0 8px 5px 0', whiteSpace: 'nowrap', verticalAlign: 'top' }}>{k}</td>
          <td style={{ color: 'var(--ui-text)', wordBreak: 'break-all', paddingBottom: 5 }}>{v}{r[2] ? <CopyBtn text={r[2]} /> : null}</td>
        </tr>) })}
    </tbody></table>
  )
}

// ---- 通る株（ノード）: /api/node_paths?ori=1。行ごとに チェック（＝選んだ株に足す・外す）・株・回数・向き ----
export interface NodePathsResp { haps: { hap: string; sample: string; contigs: string[]; copies?: number; ori?: number[] }[]; total: number; available: boolean; oriKind?: string; oriNote?: string; reads?: { leaf: boolean; n?: number; bySample?: Record<string, number> } | null }
const SHOW_MAX = 300
export function NodeStrains({ db, nodeId, strains, onShowPaths, onShowLinear }: {
  db: string; nodeId: number; strains: Map<string, Strain>
  onShowPaths: (haps: string[]) => void; onShowLinear: (haps: string[]) => void
}) {
  const [r, setR] = useState<NodePathsResp | null>(null); const [err, setErr] = useState<string | null>(null)
  useEffect(() => {
    let dead = false; setR(null); setErr(null)
    fetch(`/api/node_paths?db=${encodeURIComponent(db)}&id=${nodeId}&ori=1`).then(x => x.ok ? x.json() : Promise.reject(new Error('HTTP ' + x.status)))
      .then(j => { if (!dead) { if (j.error) setErr(String(j.error)); else setR(j) } }).catch(e => { if (!dead) setErr(String(e)) })
    return () => { dead = true }
  }, [db, nodeId])
  void strains   // 選んだ株が変わったら描き直す（チェックの状態）
  if (err) return <div style={{ color: 'var(--ui-muted)' }}>取得できない: {err}</div>
  if (!r) return <div style={{ color: 'var(--ui-muted)' }}>読み込み中…</div>
  const haps = r.haps.map(h => h.hap)
  const leaf = r.oriKind === 'leaf'
  const arrow = (o: number) => o < 0 ? '←' : '→'
  return (
    <div data-testid="node-strains">
      <div style={{ display: 'flex', gap: 4, flexWrap: 'wrap', marginBottom: 6 }}>
        <button className="ui-btn ui-btn-sm" onClick={() => sel.setMany(haps, true)} title="一覧の株を全部、選んだ株に足す">すべて選ぶ</button>
        <button className="ui-btn ui-btn-sm" onClick={() => onShowPaths(haps)} title="一覧の株を選んだ株にして、左の Paths を開く">Paths で表示</button>
        <span style={{ alignSelf: 'center' }}><CopyBtn text={r.haps.map(h => `${h.hap}\t${h.copies ?? (h.ori ? h.ori.length : 1)}\t${(h.ori || []).map(o => o < 0 ? '-' : '+').join('')}\t${h.contigs.join(',')}`).join('\n')} title="通る株の一覧（株・回数・向き・コンティグ、タブ区切り）をコピー" /></span>
        <button className="ui-btn ui-btn-sm" onClick={() => onShowLinear(haps)} title="Linear をこのノードの位置へ移し、一覧の株の行を橙の枠で強調する（選んだ株・リボン・Linear の行は変えない）">Linear で表示</button>
      </div>
      <div style={{ color: 'var(--ui-muted)', fontSize: 11, marginBottom: 4 }}>
        {r.oriKind === 'trav' ? '向き＝その株がこの横軸の位置を通る通過の向き（上の層のノードなので葉の向きではない）' : leaf ? '向き＝通過ごとのノードの向き（→ 順・← 逆）' : (r.oriNote ? `向き: ${r.oriNote}` : '向き: この DB では出せない')}
      </div>
      <div style={{ maxHeight: 20 * 20, overflowY: 'auto' }}>
        {r.haps.slice(0, SHOW_MAX).map(h => {
          const on = sel.has(h.hap); const c = sel.colorOf(h.hap)
          const n = h.copies ?? (h.ori ? h.ori.length : 1)
          const both = !!h.ori && h.ori.some(o => o > 0) && h.ori.some(o => o < 0)
          const warn = n >= 2 || both
          return (
            <div key={h.hap} data-hap={h.hap} title={`${h.hap}\nコンティグ: ${h.contigs.join(', ')}`}
              style={{ display: 'flex', alignItems: 'center', gap: 6, padding: '1px 0' }}>
              <input type="checkbox" checked={on} onChange={e => sel.toggle(h.hap, e.target.checked)} style={{ margin: 0 }} />
              <span style={{ width: 8, height: 8, borderRadius: '50%', background: c != null ? '#' + c.toString(16).padStart(6, '0') : 'transparent', flex: '0 0 auto' }} />
              <span style={{ fontWeight: 600, whiteSpace: 'nowrap', overflow: 'hidden', textOverflow: 'ellipsis', minWidth: 0, flex: '1 1 auto' }}>{h.hap}</span>
              <span style={{ color: 'var(--ui-muted)', whiteSpace: 'nowrap' }}>{n} 回</span>
              <span style={{ fontFamily: 'ui-monospace, monospace', whiteSpace: 'nowrap', minWidth: 28 }}>{h.ori && h.ori.length ? h.ori.slice(0, 6).map(arrow).join(' ') + (h.ori.length > 6 ? ' …' : '') : '—'}</span>
              <span style={{ color: 'var(--ui-warn, #b45309)', width: 52, whiteSpace: 'nowrap' }} title={both ? '同じ株が両向きに通る' : n >= 2 ? '同じ株が 2 回以上通る' : ''}>{warn ? (both ? '⚠ 両向き' : '⚠') : ''}</span>
            </div>)
        })}
        {r.haps.length > SHOW_MAX && <div style={{ color: 'var(--ui-muted)' }}>ほか {r.haps.length - SHOW_MAX} 株</div>}
        {!r.haps.length && <div style={{ color: 'var(--ui-muted)' }}>通る株なし</div>}
      </div>
    </div>
  )
}

// ---- リード（ノード）: /api/node_paths?reads=1。葉は転置索引の本数とサンプル別の内訳。上の層は「葉を選ぶと数える」----
export function NodeReads({ db, nodeId, onNone }: { db: string; nodeId: number; onNone?: () => void }) {
  const [r, setR] = useState<NodePathsResp['reads'] | undefined>(undefined)
  useEffect(() => {
    let dead = false; setR(undefined)
    fetch(`/api/node_paths?db=${encodeURIComponent(db)}&id=${nodeId}&reads=1`).then(x => x.ok ? x.json() : null).then(j => { if (!dead) { setR(j ? j.reads ?? null : null); if (j && j.reads == null) onNone?.() } }).catch(() => { if (!dead) setR(null) })
    return () => { dead = true }
  }, [db, nodeId])   // eslint-disable-line react-hooks/exhaustive-deps
  if (r === undefined) return <div style={{ color: 'var(--ui-muted)' }}>読み込み中…</div>
  if (r === null) return <div style={{ color: 'var(--ui-muted)' }}>この DB にはリードが無い</div>
  if (!r.leaf) return <div style={{ color: 'var(--ui-muted)' }}>上の層のノードではリードを数えない。葉（n…）を選ぶと数える</div>
  const by = Object.entries(r.bySample ?? {}).sort((a, b) => b[1] - a[1])
  return (
    <div data-testid="node-reads">
      <div><b>{(r.n ?? 0).toLocaleString()}</b> 本（サンプル {by.length}）</div>
      {by.length > 0 && <div style={{ display: 'flex', flexWrap: 'wrap', gap: '2px 12px', marginTop: 4 }}>{by.map(([k, v]) => <span key={k}>{k} <b>{v.toLocaleString()}</b></span>)}</div>}
    </div>
  )
}
