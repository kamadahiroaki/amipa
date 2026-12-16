// 枝の折りたたみの規則（viewer/frontend/src/components/travFold.ts）の単体試験。サーバは要らない
import { createRequire } from 'module'; import fs from 'fs'; import path from 'path'; import { fileURLToPath } from 'url'
const FE = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '../../viewer/frontend'); const req = createRequire(FE + '/package.json')
const js = req('esbuild').transformSync(fs.readFileSync(FE + '/src/components/travFold.ts', 'utf8'), { loader: 'ts', format: 'esm' }).code
const { foldTree, cutForRows, pruneTree, parseHapQuery } = await import('data:text/javascript;base64,' + Buffer.from(js).toString('base64'))
let bad = 0; const eq = (n, a, b) => { const x = JSON.stringify(a), y = JSON.stringify(b); if (x !== y) { bad++; console.log('NG', n, x, '≠', y) } else console.log('ok', n) }
const L = h => ({ leaves: [h], size: 1, h: 0, kids: [] }); const J = (h, ...k) => ({ leaves: k.flatMap(c => c.leaves), size: k.reduce((a, c) => a + c.size, 0), h, kids: k })
// ((0,1)1,(2,3)2)5  ((4,5)1,6)3   根 10
const mk = () => J(10, J(5, J(1, L(0), L(1)), J(2, L(2), L(3))), J(3, J(1.5, L(4), L(5)), L(6)))
const run = (o = {}, t = mk()) => { const r = foldTree([t], { cut: -1, rules: [], always: new Set(), soft: new Set(), label: () => '', pick: c => c[0], ...o }); return { rows: r.rows, g: [...r.groups].map(([k, v]) => [k, v]) } }
const S = (...a) => new Set(a)
eq('畳まない', run(), { rows: [0, 1, 2, 3, 4, 5, 6], g: [] })
eq('閾値', run({ cut: 2 }), { rows: [0, 2, 4, 6], g: [[0, [0, 1]], [2, [2, 3]], [4, [4, 5]]] })
eq('手で畳む', run({ rules: [{ m: 'close', s: S(0, 1, 2, 3) }] }).rows, [0, 4, 5, 6])
eq('1 段開く', run({ rules: [{ m: 'close', s: S(0, 1, 2, 3) }, { m: 'open', s: S(0, 1, 2, 3) }] }).rows, [0, 2, 4, 5, 6])
eq('全部開く', run({ rules: [{ m: 'close', s: S(0, 1, 2, 3) }, { m: 'all', s: S(0, 1, 2, 3) }] }).rows, [0, 1, 2, 3, 4, 5, 6])
eq('棒を強めても開いた枝は残る', run({ cut: 99, rules: [{ m: 'open', s: S(0, 1, 2, 3) }] }).rows, [0, 2, 4])
eq('抜き出し', run({ rules: [{ m: 'close', s: S(0, 1, 2, 3) }], always: S(2) }), { rows: [0, 2, 4, 5, 6], g: [[0, [0, 1, 3]]] })
eq('選んだ株', run({ cut: 5, soft: S(3) }).rows, [0, 3, 4])
eq('枝を全部選んだら畳める', run({ rules: [{ m: 'close', s: S(0, 1) }], soft: S(0, 1) }).rows, [0, 2, 3, 4, 5, 6])
eq('違いで分ける', run({ cut: 99, label: h => h % 2 ? 'b' : 'a' }), { rows: [0, 1], g: [[0, [0, 2, 4, 6]], [1, [1, 3, 5]]] })
eq('全部違えば畳まない', run({ cut: 1, label: h => String(h) }).rows, [0, 1, 2, 3, 4, 5, 6])
// 木が変わったとき: 畳んだ集合 {0,1,2,3} が割れても、その中の枝は畳まれたまま。外の株は巻き込まない
const t2 = J(10, J(5, J(1, L(0), L(1)), J(2, L(2), L(6))), J(3, J(1.5, L(4), L(5)), L(3)))
eq('木が変わった後の手の畳み', run({ rules: [{ m: 'close', s: S(0, 1, 2, 3) }] }, t2).rows, [0, 2, 6, 4, 5, 3])
for (let n = 1; n <= 8; n++) { const r = cutForRows([mk()], { rules: [], always: S(), soft: S(), label: () => '' }, n); const k = run({ cut: r.cut }).rows.length; if (k > n || k !== r.rows) { bad++; console.log('NG rows', n, k, r) } } console.log('ok 行数の指定')
eq('届かない', cutForRows([mk()], { rules: [], always: S(0, 4), soft: S(), label: () => '' }, 2).rows, 3)
eq('刈る', (({ leaves, h, kids }) => [leaves, h, kids.length])(pruneTree(mk(), S(0, 4, 6))), [[0, 4, 6], 10, 2])
eq('群ごとに刈って 1 株', pruneTree(mk(), S(3)).leaves, [3])
eq('代表の葉を広げる', run({ expand: h => h === 0 ? [0, 7, 8] : [h], always: S(8) }), { rows: [0, 8, 1, 2, 3, 4, 5, 6], g: [[0, [0, 7]]] })
eq('検索語', parseHapQuery('HG00438, na21309#1\nAFR、x'), ['hg00438', 'na21309#1', 'afr', 'x'])
console.log(bad ? `NG ${bad}` : 'OK 例外なし'); process.exit(bad ? 1 : 0)
