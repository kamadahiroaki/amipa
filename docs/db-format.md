> この文書は移動した（Moved）: 日本語 [reference/db-format.md](ja/reference/db-format.md) / English [reference/db-format.md](en/reference/db-format.md)

# DB の中身

DB = 1 つのディレクトリ。丸ごとコピーすれば別のマシンでそのまま開ける。

```
graph.amipa/
  manifest.json              版・能力・sha256（何が入っているかの目録）
  graph.db           本体（多層 SQLite）
  graph.db.distill/  任意: 塩基レベルの整列表示に使う中間データ（シンボリックリンクではなく実体）
  graph.db.annot     任意: アノテーション（バンド・遺伝子・領域）
  graph.db.reads     任意: リード整列の索引（チャンク追記型: サンプルを後から足せる）
  graph.db.tiled     必須: 描画用のタイル索引（閲覧側の唯一の空間索引）。ノードとエッジをタイル順に
                     並べ直したもので、ハプロタイプの絞り込み用のマスクも持つ。無い・古い形式（v4 より前）・
                     空のときは閲覧できない（amipa prep add-tiled で作り直す）。
                     エッジの行にはハプロタイプ幅とリード支持も写してあり、線の太さの表示で
                     本体や graph.db.reads を辺ごとに引かずに済む
  graph.db.trav      任意: Linear パネルの通過の索引。錨・合意座標・各コンティグの通過・境界（下記）。パスがあれば既定で作る
  graph.db.travx     任意: .trav と一緒に作る、合意座標の範囲の索引（1 回の表示で読む量を小さくする）
  graph.db.xtiles    任意: .trav と一緒に作る、通過のトークンを合意座標の区画ごとにまとめたもの
  graph.db.anc       任意: .trav と一緒に作る、葉から各層の祖先への対応
  graph.db.refx      任意: .trav と一緒に作る、パスの座標と合意座標の対応点（座標での移動・BED の書き出し）
  graph.db.excl      任意: .trav と一緒に作る、除外コンティグ（冗長として行に出さないもの）の合意座標の区間（コンティグの道筋の重なり）
  graph.db.xdepth    任意: 合意座標ごとのリードの深さ（リードと .trav があるとき）
  graph.db.segnames  任意: 内部の葉の名前 n<整数> と元のセグメント名の対応（整数でない id のグラフだけ）
  graph.db.rlabel    任意: リードのラベル（リード名 → ラベルの表を整列 id に写したもの。例: 父由来・母由来）
  graph.db.genes     任意: 遺伝子サイドカー。株ごとの GFF を欠けなく持つ（下記）
  graph.db.ann       任意: 参照座標の注釈（RepeatMasker の反復、サンプルの変異とベンチマーク領域）
  reads/                     任意: リードの実体（seekable zstd の GAF）
  work/                      中間生成物とログ（部分的なやり直しに使う。配布時は削ってよい）
  state.json                 どの段まで終わったかの記録
```

## 決まりごと

- サイドカーは本体と 1 対 1。ファイル名は `<本体のファイル名>.<種類>` で対応づける。
  別のビルドのものを混ぜると、索引が別の場所を指して黙って壊れる。
  移動するときは DB 単位で丸ごと。
- `manifest.json` に各ファイルの sha256 を記録してあるので、取り違えは検出できる。
- `.distill` はシンボリックリンクではなくディレクトリの実体として置く。
  リンクだと別マシンへ移した時点で切れる。
- リードの実体（`reads/`）は索引から相対的に探すので、DB ごと移動しても追随する。
- リードの実体は入力 GAF そのままではない。行単位で取り出せるように zstd の独立フレームへ
  詰め直し、表示に使わないタグ（既定で塩基クオリティ `bq:Z`）を落としてある。
  何を落としたかは索引の `read_meta.dropped_tags` に記録される。
  `zstd -d` でそのまま伸長できる（末尾のシークテーブルは読み飛ばされる）。

## 遺伝子サイドカー（graph.db.genes）

株ごとの GFF3 をそのまま持ち、閲覧器が行ごとに遺伝子・CDS・エキソンを置くための表。
入力の GFF のうちグラフのパスにある seqid の行と `#` の行は 1 行も落とさず、`GET /api/trav/gff?db=&acc=` で入力どおりに書き出せる（`acc` は GFF のファイル名＝パス名の sample）。グラフに無い seqid の行は読まない。

| 表 | 内容 |
|---|---|
| `feature` | GFF の全データ行。9 列をそのまま（`attrs` は第 9 列の原文）、`id`・`parent`（最初の Parent の行）・`gid`（属する遺伝子）・`lineno` |
| `feature_tok` | 各行のトークン範囲（グラフのパスにある seqid の行だけ） |
| `gff_header` | `#` で始まる行（`##gff-version`、`##sequence-region` など） |
| `gene` / `gene_tok` | 閲覧器が描く単位（gene・pseudogene・RNA など。CDS は gene に併合）とトークン範囲。注釈の無いパスへノードの共有で写した遺伝子は `proj`（写した元）と `frac`（一致率）を持つ |

`meta.format` が 2 以上なら `feature` 以下がある。1 のサイドカーでも遺伝子単位の表示は動く。

写しには `gene_qc(gid, unanch)` が付く（CDS の端を参照に揃えられなかった数。1 以上なら機能喪失の目安は判定しない）。

### 遺伝子レーンの索引（graph.db.genex）と機能喪失の目安

`g_b` の 1 行が遺伝子（写しを含む）1 つ。`lof_st` は機能喪失の目安で、値は `meta.lof_states` の並び
（`ok,fs,trunc,nostart,nocds,partial,refdiff`。後ろの 2 つは後から足したので、古い索引には 0〜4 しか無い）。

| 値 | 名前 | 意味 |
|---|---|---|
| 0 | `ok` | 変わらない |
| 1 | `fs` | CDS の長さの差が 3 の倍数でない（フレームシフト） |
| 2 | `trunc` | 最初の終止までが元の 9 割未満 |
| 3 | `nostart` | 元にある開始コドンが無い |
| 4 | `nocds` | CDS が無い・組み立てられない |
| 5 | `partial` | 判定しない。写しが部分的（CDS の片が元より少ない）、CDS の端を元に揃えられない、元の注釈が擬似遺伝子。元の注釈の遺伝子は擬似・部分（`partial=true`・`cds_start_NF` など）なら |
| 6 | `refdiff` | 元と違う（1〜3 のどれか）が、判定できる写しの 9 割以上（5 本以上）が同じ違いを持つ。元（参照）の側が外れ値の見込み |

写しは、写した元の遺伝子の同じ転写産物と比べる。転写産物は `MANE_Select` ＞ `Ensembl_canonical` ＞ CDS の長さの順で選び、
`protein_coding_LoF`・`nonsense_mediated_decay`・`cds_start_NF`／`cds_end_NF` の転写産物は（他にあれば）使わない。
`transl_except` に Sec があるか `stop_codon_redefined_as_selenocysteine` の行がある転写産物は TGA を終止としない。
`transl_table=11` の遺伝子は CTG・ATT・ATC・ATA も開始コドンとみなす。

## 通過サイドカー（graph.db.trav）

Traversals パネル（ブロック・錨の列・ノード・塩基の段）の材料。distill（パスのウォーク）から作る。

- 錨: ハプロタイプの中で 1 回だけ通り、多くのハプロタイプが同じ順で通るノード。錨の並びが合意座標（x）になる
- 通過: 1 本のコンティグが合意座標の単調な区間を通ること。同じ区間を 2 回通れば通過も 2 つ（重複）
- 境界: 通過の端と、通過するハプロタイプの数が変わる所。境界で切った最小の区間を原子と呼ぶ

| 表 | 内容 |
|---|---|
| `haps` / `paths` | ハプロタイプとパス（コンティグ）。他のコンティグに丸ごと含まれるコンティグは `excluded` |
| `trav` | 通過: パス・トークン範囲（`i0`〜`i1`）・合意座標の範囲（`x0`〜`x1`）・向き・コピー番号・錨の数・bp |
| `copies` / `reps` | 同じコンティグの通過どうしの重なり（重複）と、ハプロタイプの中で 2 回以上出るノードの連なり（反復） |
| `bounds` / `atoms` | 境界（支持するハプロタイプ数・持続度）と原子 |
| `super` | 上の層のノードの合意座標（子孫の葉の多数派） |
| `arrays` | ノード → 合意座標（`x_of_dense`、錨でないノードは `x_fill`）、合意座標 → ノード（`dense_of_x`）、合意座標ごとの累積 bp（`xbp`）など |

合意座標の向きと順は参照パス（`--ref-key`）を手掛かりに決め、複数の染色体は参照の順に並べる。

## セグメント名（graph.db.segnames）

SQLite。`segs(id, name)` が内部の番号（葉の名前 `n<id>` の数字）と元のグラフのセグメント名、`name` に索引。
セグメント id がすべて整数のグラフでは作らない（内部の名前 `n<id>` の `n` を外したものが元の id）。
閲覧側は表示・検索・書き出しのときだけ引く。

## リードのラベル（graph.db.rlabel）

SQLite。`label(lid, sample_no, label)` がサンプルごとのラベルの辞書、`aln_label(aln_id, lid)` が整列 → ラベル。
`meta` の `reads_size` は作ったときの `graph.db.reads` の大きさで、閲覧側は合わなければ（リード索引を作り直した後）このファイルを使わない。
表に無い整列はラベル無しで、ラベルを持つサンプルの中では「no label」として並ぶ。

## 本体（多層 SQLite）に入っているもの

| テーブル | 内容 |
|---|---|
| `nodes` / `edges` | 各解像度層のノードとエッジ（座標・半径・向き・サイズ・被覆） |
| （`nodes_rtree`） | 旧形式の空間索引。現在は本体に持たない。旧 DB に残っていても閲覧側は使わない（空間索引は `graph.db.tiled`） |
| `stats` | 層ごとのノード数と、どのズームでどの層を出すかの較正値 |
| `contig_dict` | コンティグの一覧。どのハプロタイプ・コンティグがどのノードを通るか（被覆）は、2026-11 以降はサイドカー `graph.db.ncov`・`graph.db.ecov`（`db_meta.cov_format=hapcov1`）、それより前は本体の `node_contig_cov`・`edge_contig_cov` |
| `ref_contigs` / `nodes.ref_bp` | 参照座標（座標での検索・座標軸表示） |
| `leaf_seq` | 葉ノードの塩基配列 |
| `db_meta` | 版・作成日時・入っている機能の一覧（`features`） |

閲覧側は `features` と実ファイルの有無を見て、使える機能だけを出す。
足りないものがあっても壊れずに、その機能だけ無効になる。

## 点検

```bash
amipa check                 # DB_DIR の全 DB
amipa check graph.db
```

必須テーブル・空間索引・サイドカーの有無・Python 依存までを、全走査せずに確認する
（巨大な DB でも数秒）。
