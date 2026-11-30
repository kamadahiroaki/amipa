# 図とデータを持ち出す

[English](../../en/guide/07-export.md)

論文の図にする、解析に使うデータを取り出す、見ている状態を人に渡す。

## グラフの図と部分グラフ（上部の Export ▾）

![上部の Export メニュー](../../images/guide/menu-export-graph.png)

Current view（今見ている範囲）:

| 項目 | 中身 |
|---|---|
| Figure (SVG) | グラフの図。レイヤ（ノード・辺・リボン・注釈など）に分かれ、幅 180 mm。Illustrator・Inkscape で編集できる |
| Subgraph (GFA) | 見えている範囲の、1 つずつのノード・辺・配列 |
| Node coordinates (BED) | 見えているノードの参照の座標 |

Session（状態の受け渡し）:

| 項目 | 中身 |
|---|---|
| Share link | 状態をサーバに保存して、短い URL にする |
| Copy standalone link | 状態を URL に埋め込む。別のサーバでも同じ DB があれば開ける |
| Save session (JSON) / Open session… | 状態をファイルに保存する・読み込む |

表示の位置と設定は、URL にも入っている。

## Linear の図とデータ（Linear の Export ▾）

![Linear の Export メニュー](../../images/guide/menu-export-linear.png)

| 区分 | 項目 | 中身 |
|---|---|---|
| Figure | SVG (vector, all rows) | 今のレベル・範囲・並び・固定のまま、スクロールで見えていない行も含めた全行 |
| Figure | PNG (3×, all rows) | SVG と同じ内容を 3 倍の解像度で |
| Tree | Newick (.nwk) | 今の範囲・レベルで作った系統樹（まとめる前の全株）。FigTree・iTOL・ape などで開ける |
| Data | Row order + groups (TSV) | 今の行の並び。株・サンプル・群・固定・まとめ・属性表の列 |
| Data | Traversals (BED, contig coords) | 範囲に掛かる[通過](glossary.md#通過)を、各株のコンティグの座標で（0 始まり）。共通の横軸の上の範囲・向き・何回目の写しかの列つき |
| Data | Blocks × haplotypes (TSV) | ブロック × 株の表。`+` 順向き、`-` 逆向き、`±` 両方、`.` 無し、数字は通過の回数 |
| Data | External resources + citations (text) | この表示で使った外部資源と引用（下記） |
| Data | Alignment (FASTA, bases stage) | Bases レベルのとき、見えているアラインメントを FASTA で |

全体図（上段の帯）とカーソルで出る強調は、図に入らない。

### Bases レベルの配列

Bases レベルのバーの Export… で、配列を FASTA で保存する。

- Alignment (as shown): 見えているアラインメントのまま（表示の向き）
- Alignment (own strand): 各株の自分の向きで
- Sequences (unaligned): ギャップを除いた配列

隣の選択欄で、書き出す行（All rows・Visible rows・Selected haplotypes）を選ぶ。

株の区間とノードの配列は、Inspector の配列の節から FASTA で保存・コピーできる（挿入の箱をクリックすると、その挿入が株の区間になる）。

## 外部資源と引用

External resources + citations は、その表示で使った外部の資源を、名前・版・使い方・日付・ライセンス・URL・引用の形で並べたテキストを保存する。中身は次の 2 種類。

- DB を作るときに手元で使ったもの（例: 挿入配列の分類に使った RepeatMasker、Dfam のライブラリ、minimap2）。Insertions の帯を出したときに載る。
- このブラウザから問い合わせたもの（Dfam、Ensembl VEP、NCBI BLAST、UCSC BLAT、読み込んだ BLAST の結果のファイル）。使ったときに載る。

Linear の SVG の図にも、同じ内容が `desc` 要素に入る。図を論文に使うときは、このテキストを見て引用を足す。AMIPA 自体の引用は [引用](../reference/citation.md) にある。
