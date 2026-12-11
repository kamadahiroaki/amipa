import { useEffect, useState } from 'react'
import { sel, type Strain } from '../selection'
import { Section, KV, CopyBtn } from './Inspector'
import { contigOf } from '../pathNames'

// 辺を調べる（11-26、段階 3。設計 selection-inspector.md §4.4）。/api/edge_info（本体）と /api/trav/edgepasses（通る株の節を開いたとき）・/api/trav/edgecoords（「座標を見る」を押したとき）
export interface EdgeInfo { eid: number; layer: number; leafLayer: number; source: string; target: string; ends: { name: string; bp: number | null; id: number | null }[]
  haps: string[]; exc?: boolean; nEnds?: number; available: boolean; leafEdges?: { n: number; sample: string[]; capped: boolean } | null
  reads?: { n?: number; bySample?: Record<string, number>; both?: number; leaf?: boolean; note?: string } | null; error?: string }
interface Pass { pid: number; ti: number; dir: number; o: string }
interface Per { hap: string; count: number; fwd: number; rev: number; pass: Pass[]; paths: string[] }
const enc = encodeURIComponent

export function useEdgeInfo(db: string, layer: number, source: string, target: string) {
  const [r, setR] = useState<EdgeInfo | null>(null)
  useEffect(() => { let dead = false; setR(null)
    fetch(`/api/edge_info?db=${enc(db)}&layer=${layer}&source=${enc(source)}&target=${enc(target)}`).then(x => x.json()).then(j => { if (!dead) setR(j) }).catch(e => { if (!dead) setR({ error: String(e) } as any) })
    return () => { dead = true } }, [db, layer, source, target])
  return r
}

export function EdgeSections({ db, info, strains, label, onNode, onShowPaths, onShowLinear, onGoLinear }: {
  db: string; info: EdgeInfo; strains: Map<string, Strain>; label: (n: string) => string
  onNode: (name: string) => void; onShowPaths: (haps: string[]) => void; onShowLinear: (haps: string[]) => void; onGoLinear?: (haps: string[]) => void
}) {
  const leaf = info.layer >= info.leafLayer
  const [per, setPer] = useState<Per[] | null>(null); const [notes, setNotes] = useState<string[]>([]); const [coords, setCoords] = useState<{ items: any[]; skipped: number } | null>(null)
  useEffect(() => { setPer(null); setCoords(null); setNotes([])
    if (!leaf || !info.haps.length) return; let dead = false
    fetch(`/api/trav/edgepasses?db=${enc(db)}&source=${enc(info.source)}&target=${enc(info.target)}&haps=${enc(info.haps.join(','))}`).then(x => x.json()).then(j => { if (!dead) { setPer(j.per || []); setNotes(j.notes || []) } }).catch(() => { if (!dead) setPer([]) })
    return () => { dead = true } }, [db, info.eid, leaf])   // eslint-disable-line react-hooks/exhaustive-deps
  void strains
  const perOf = new Map((per || []).map(p => [p.hap, p]))
  const twice = (per || []).filter(p => p.count >= 2), both = (per || []).filter(p => p.fwd > 0 && p.rev > 0)
  const shortRet = (per || []).filter(p => { const ts = p.pass.map(x => x.pid + ':' + x.ti); void ts; const by = new Map<number, number[]>(); for (const x of p.pass) { const a = by.get(x.pid) || []; a.push(x.ti); by.set(x.pid, a) } return [...by.values()].some(a => { a.sort((u, v) => u - v); for (let i = 1; i < a.length; i++) if (a[i] - a[i - 1] < 10_000) return true; return false }) })
  const hints = [...twice.slice(0, 5).map(p => `${p.hap} が ${p.count} 回通る`), ...both.slice(0, 5).map(p => `${p.hap} が両向きに通る`), ...shortRet.slice(0, 5).map(p => `${p.hap} が近い所（1 万トークン以内）で同じ辺に戻る`)]
  const oriSum = (() => { const m = new Map<string, number>(); for (const p of per || []) for (const x of p.pass) { const [a, b] = x.dir > 0 ? [info.source, info.target] : [info.target, info.source]; const k = `${label(a)}${x.o[0]} → ${label(b)}${x.o[1]}`; m.set(k, (m.get(k) || 0) + 1) } return [...m.entries()].sort((a, b) => b[1] - a[1]) })()
  const loadCoords = async () => {
    const items = (per || []).flatMap(p => p.pass.map(x => ({ hap: p.hap, pid: x.pid, ti: x.ti, dir: x.dir })))
    const j = await (await fetch('/api/trav/edgecoords', { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify({ db, items }) })).json(); setCoords({ items: j.items || [], skipped: j.skipped || 0 })
  }
  const nH = info.haps.length
  return (<>
    <Section id="overview">
      <KV rows={[
        ['層', `${info.layer}${leaf ? '（葉）' : `（葉は ${info.leafLayer}）`}`],
        ['端', <span>{info.ends.map((e, i) => <span key={i}>{i > 0 ? ' — ' : ''}<button className="ui-btn ui-btn-sm ui-btn-ghost" style={{ padding: '0 4px' }} onClick={() => onNode(e.name)} title="この端のノードを調べる">{label(e.name)}</button>{e.bp != null ? ` ${Number(e.bp).toLocaleString()} bp` : ''}</span>)}</span>, `${info.source}\t${info.target}`],
        ...(leaf && oriSum.length ? [['端の向き', oriSum.slice(0, 4).map(([k, n]) => `${k}（${n} 通過）`).join('、')] as [string, string]] : []),
        ...(!leaf && info.leafEdges ? [['まとめる葉の辺', `${info.leafEdges.n.toLocaleString()} 本${info.leafEdges.capped ? '以上（子孫を 3,000 ノードまで見た）' : ''}${info.leafEdges.sample.length ? '：' + info.leafEdges.sample.slice(0, 6).join('、') : ''}`, info.leafEdges.sample.join('\n')] as [string, string, string]] : []),
        ...(hints.length ? [['閉路の手がかり', hints.join('、')] as [string, string]] : []),
      ]} />
      {onGoLinear && <div style={{ marginTop: 6 }}><button className="ui-btn ui-btn-sm" onClick={() => onGoLinear(info.haps)} title="Linear をこの辺の位置へ移し、この辺を通る株の行を橙の枠で強調する">Linear で見る</button></div>}
      {!leaf && <div style={{ color: 'var(--ui-muted)', fontSize: 11, marginTop: 4 }}>上の層の辺なので、株ごとの通過の回数・向き・座標は数えない（葉の辺を選ぶと数える）</div>}
    </Section>
    {info.available && (
      <Section id="strains" extra={`${nH} 株${info.nEnds != null && info.nEnds !== nH ? `（両端の積から ${info.nEnds - nH} 株少ない）` : ''}`}>
        <div style={{ display: 'flex', gap: 4, flexWrap: 'wrap', marginBottom: 6 }}>
          <button className="ui-btn ui-btn-sm" onClick={() => sel.setMany(info.haps, true)}>すべて選ぶ</button>
          <button className="ui-btn ui-btn-sm" onClick={() => onShowPaths(info.haps)}>Paths で表示</button>
          <button className="ui-btn ui-btn-sm" onClick={() => onShowLinear(info.haps)} title="Linear をこの辺の位置へ移し、通る株の行を強調する（選んだ株・リボンは変えない）">Linear で表示</button>
          <span style={{ alignSelf: 'center' }}><CopyBtn text={info.haps.map(h => { const p = perOf.get(h); return p ? `${h}\t${p.count}\t${p.fwd}\t${p.rev}` : h }).join('\n')} title="株の一覧をコピー（株・回数・順・逆）" /></span>
        </div>
        <div style={{ color: 'var(--ui-muted)', fontSize: 11, marginBottom: 4 }}>{info.exc ? '株は .ecov の行（両端を別の所から通る株を除いたもの）' : '株は両端のノードを通る株の積（.ncov）'}。{leaf ? (per ? '回数・向きは、辺の横軸の位置の近くで同じパスの隣り合う通過を数えたもの（順＝端の 1 つ目→2 つ目）。離れた所の写しは数えないので「? 回」や少なめになることがある' : '回数・向きを数えている…') : ''}</div>
        <div style={{ maxHeight: 400, overflowY: 'auto' }}>
          {info.haps.slice(0, 500).map(h => { const p = perOf.get(h); const c = sel.colorOf(h)
            return (<div key={h} data-hap={h} style={{ display: 'flex', alignItems: 'center', gap: 6, padding: '1px 0' }}>
              <input type="checkbox" checked={sel.has(h)} onChange={e => sel.toggle(h, e.target.checked)} style={{ margin: 0 }} />
              <span style={{ width: 8, height: 8, borderRadius: '50%', background: c != null ? '#' + c.toString(16).padStart(6, '0') : 'transparent', flex: '0 0 auto' }} />
              <span style={{ fontWeight: 600, flex: '1 1 auto', minWidth: 0, overflow: 'hidden', textOverflow: 'ellipsis', whiteSpace: 'nowrap' }}>{h}</span>
              {leaf && <span style={{ color: 'var(--ui-muted)', whiteSpace: 'nowrap' }} title={p && p.count === 0 ? 'この株は辺を通る（.ecov・.ncov で厳密）が、辺の横軸の位置の近くに通過が見つからない（離れた所の写しを通るか、冗長として外したコンティグ）' : ''}>{p ? (p.count ? `${p.count} 回` : '? 回') : '…'}</span>}
              {leaf && <span style={{ fontFamily: 'ui-monospace, monospace', whiteSpace: 'nowrap', minWidth: 36 }}>{p ? `${p.fwd ? '→' : ''}${p.rev ? '←' : ''}` || '—' : ''}</span>}
              <span style={{ color: 'var(--ui-warn, #b45309)', width: 52, whiteSpace: 'nowrap' }}>{p && (p.count >= 2 || (p.fwd && p.rev)) ? (p.fwd && p.rev ? '⚠ 両向き' : '⚠') : ''}</span>
            </div>) })}
        </div>
        {notes.map((n, i) => <div key={i} style={{ color: 'var(--ui-muted)', fontSize: 11, marginTop: 4 }}>{n}</div>)}
        {leaf && per && per.some(p => p.pass.length) && (coords ? (
          <div data-testid="edge-coords" style={{ marginTop: 6, fontSize: 11 }}>
            <div style={{ display: 'flex', alignItems: 'center' }}><b>通過ごとの座標</b><CopyBtn text={coords.items.map(x => `${x.hap}\t${x.path}\t${x.bp ?? ''}\t${x.dir > 0 ? '順' : '逆'}`).join('\n')} /></div>
            {coords.items.map((x, i) => <div key={i}>{x.hap}　{contigOf(x.path)}:{x.bp != null ? (x.bp + 1).toLocaleString() : '?'}（{x.dir > 0 ? '順' : '逆'}）</div>)}
            {coords.skipped > 0 && <div style={{ color: 'var(--ui-muted)' }}>残り {coords.skipped}（200 件・3 秒で打ち切った）</div>}
          </div>) : <button className="ui-btn ui-btn-sm" style={{ marginTop: 6 }} onClick={() => void loadCoords()} title="通過ごとのコンティグの位置を取る（押したときだけ。200 件・3 秒まで）">座標を見る</button>)}
      </Section>)}
    {info.reads != null && (
      <Section id="reads" extra={info.reads.leaf === false ? '（葉だけ）' : undefined}>
        {info.reads.leaf === false ? <div style={{ color: 'var(--ui-muted)' }}>上の層の辺ではリードを数えない</div> : (<div data-testid="edge-reads">
          <div><b>{(info.reads.n ?? 0).toLocaleString()}</b> 本がこの辺をまたぐ（.reads の edge_reads）</div>
          {info.reads.bySample && <div style={{ display: 'flex', flexWrap: 'wrap', gap: '2px 12px', marginTop: 4 }}>{Object.entries(info.reads.bySample).sort((a, b) => b[1] - a[1]).map(([k, v]) => <span key={k}>{k} <b>{v}</b></span>)}</div>}
          {info.reads.bySample && <div style={{ color: 'var(--ui-muted)', fontSize: 11 }}>サンプル別は両端の葉の両方にアラインメントしたリード（{(info.reads.both ?? 0).toLocaleString()} 本）</div>}
          {info.reads.note && <div style={{ color: 'var(--ui-muted)', fontSize: 11 }}>{info.reads.note}</div>}
        </div>)}
      </Section>)}
  </>)
}
