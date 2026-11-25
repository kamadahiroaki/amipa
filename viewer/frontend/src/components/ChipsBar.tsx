import { useEffect, useLayoutEffect, useRef, useState } from 'react'
import { sel, type Strain } from '../selection'
import { CopyBtn } from './Inspector'

// 上部バーの「選んだ株」（11-25、設計 selection-inspector.md §4.1）。チップのクリック＝その株の Linear の行へ、× で 1 つ外す、すべて解除。
//   幅が足りなければ先頭の数個だけ出し、残りは「+k」で一覧を開く（各行に × とクリックで移動）。株が 1 つも無いときは「選んだ株なし」と薄く出す
interface Props {
  strains: Map<string, Strain>
  open: boolean
  setOpen: (v: boolean) => void
  onReveal: (name: string) => void
}
const hex = (c: number) => '#' + c.toString(16).padStart(6, '0')
const CHIP_W = 112   // 1 枚の幅の目安（名前は省略して収める）

export default function ChipsBar({ strains, open, setOpen, onReveal }: Props) {
  const wrapRef = useRef<HTMLDivElement>(null)
  // 出すチップの数は画面の幅から（上部バーは横一列で、足りなければ fitBar が他を詰める。ここは縮めずに数で調整する）
  const fitOf = () => Math.max(1, Math.min(6, Math.floor((window.innerWidth - 1100) / (CHIP_W - 8))))
  const [fit, setFit] = useState(fitOf)
  useLayoutEffect(() => { const f = () => setFit(fitOf()); window.addEventListener('resize', f); return () => window.removeEventListener('resize', f) }, [])
  useEffect(() => {
    if (!open) return
    const onDoc = (e: MouseEvent) => { if (!wrapRef.current?.contains(e.target as Node)) setOpen(false) }
    document.addEventListener('mousedown', onDoc); return () => document.removeEventListener('mousedown', onDoc)
  }, [open, setOpen])
  const list = [...strains.values()]
  const shown = list.length > fit ? list.slice(0, fit) : list
  const more = list.length - shown.length
  const chip = (s: Strain, inList = false) => (
    <span key={s.name} className="amipa-chip" data-testid="strain-chip" data-strain={s.name}
      style={{ display: 'inline-flex', alignItems: 'center', gap: 4, height: 22, padding: '0 4px 0 7px', borderRadius: 11, border: '1px solid var(--ui-border-strong, #c8cdd3)', background: 'var(--ui-surface, #fff)', color: 'var(--ui-text)', fontSize: 12, maxWidth: inList ? 'none' : CHIP_W, flex: '0 0 auto' }}>
      <span style={{ width: 9, height: 9, borderRadius: '50%', background: hex(s.color), flex: '0 0 auto' }} />
      <button onClick={() => { onReveal(s.name); if (inList) setOpen(false) }} title={`${s.name}: Linear のこの株の行へ`}
        style={{ border: 'none', background: 'none', padding: 0, cursor: 'pointer', color: 'inherit', font: 'inherit', overflow: 'hidden', textOverflow: 'ellipsis', whiteSpace: 'nowrap', minWidth: 0 }}>{s.name}</button>
      <button onClick={() => sel.toggle(s.name, false)} title={`${s.name} を選んだ株から外す`} aria-label={`${s.name} を外す`}
        style={{ border: 'none', background: 'none', padding: '0 2px', cursor: 'pointer', color: 'var(--ui-muted)', fontSize: 14, lineHeight: 1 }}>×</button>
    </span>)
  return (
    <div ref={wrapRef} className="ui-menu-wrap" data-testid="strain-chips" style={{ display: 'flex', alignItems: 'center', gap: 4, flex: '0 0 auto' }}>
      <span className="fit-opt" style={{ fontSize: 12, color: 'var(--ui-muted)', whiteSpace: 'nowrap', marginRight: 2 }} title="選んだ株（グラフのリボン・Linear の行の印・Paths の一覧で同じ集合）">選んだ株</span>
      {list.length === 0 && <span style={{ fontSize: 12, color: 'var(--ui-muted)', opacity: 0.7, whiteSpace: 'nowrap' }}>選んだ株なし</span>}
      {shown.map(s => chip(s))}
      {more > 0 && <button className={'ui-btn ui-btn-sm ui-btn-ghost' + (open ? ' is-open' : '')} onClick={() => setOpen(!open)} title="選んだ株の全部の一覧">+{more}</button>}
      {list.length > 0 && <button className="ui-btn ui-btn-sm ui-btn-ghost" onClick={() => { sel.clearStrains(); setOpen(false) }} title="選んだ株をすべて外す" style={{ whiteSpace: 'nowrap' }}>すべて解除</button>}
      {open && (
        <div className="ui-menu" style={{ minWidth: 240, maxHeight: '60vh', overflow: 'auto', top: 'calc(100% + 6px)' }}>
          <div className="ui-menu-title">選んだ株（{list.length}）<CopyBtn text={list.map(x => x.name).join('\n')} title="選んだ株の名前をコピー（1 行に 1 つ）" /></div>
          <div style={{ display: 'flex', flexDirection: 'column', gap: 3, padding: '2px 4px' }}>{list.map(s => chip(s, true))}</div>
        </div>
      )}
    </div>
  )
}
