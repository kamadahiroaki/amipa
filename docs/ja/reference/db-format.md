# DB の形式

[English](../../en/reference/db-format.md)

AMIPA の DB は 1 つのディレクトリで、本体（多層の SQLite）と、その横に置く付属ファイル（サイドカー）からなる。丸ごとコピーすれば、別のマシンでそのまま開ける。各ファイルを作る工程は [前処理の各工程](pipeline.md) にある。

## ディレクトリの中身

```
graph.amipa/
  manifest.json        目録（版・入っているもの・各ファイルの大きさと sha256・表示名・出所）
  graph.db             本体（多層 SQLite）
  graph.db.tiled       必須: 描画用のタイル索引（閲覧側の唯一の空間の索引）
  graph.db.ncov        被覆: どのハプロタイプ・コンティグがノードを通るか（cov_format=hapcov1 の DB。下記）
  graph.db.ecov        被覆: 辺を通るハプロタイプのうち、両端のノードから導けないもの（同上）
  graph.db.distill/    任意: パスの通り道と塩基配列の中間データ（Linear の Bases レベルの材料）
  graph.db.annot       任意: 参照の注釈をノードに対応付けたもの（染色体バンド・遺伝子・領域）
  graph.db.reads       任意: リードのアラインメントの索引（チャンク追記型。サンプルを後から足せる）
  graph.db.trav        任意: Linear の索引（錨・共通の横軸・通過・境界）。パスがあれば既定で作る
  graph.db.travx       任意: .trav と一緒に作る。共通の横軸の範囲の索引（と配列のファイル .travx.arr）と原子ごとの集計（atom_stats）
  graph.db.linlod      任意: .travx と一緒に作る。Linear の広い範囲を描くための粗い詳細度の表（株 × 共通の横軸のビンの要約を 2 倍ずつ粗く）
  graph.db.xtiles      任意: .trav と一緒に作る。通過を共通の横軸の区画ごとにまとめたもの
  graph.db.anc         任意: .trav と一緒に作る。元のノードから各層の祖先への対応
  graph.db.refx        任意: .trav と一緒に作る。パスの座標と共通の横軸の対応点（座標での移動・BED の書き出し）
  graph.db.excl        任意: .trav と一緒に作る。除外コンティグ（冗長として行に出さないもの）の共通の横軸の区間（ドットプロットのパネルで重なりとして描く）
  graph.db.cnv         任意: .trav と一緒に作る。株ごと・区画ごとのコピー数（Linear のコピー数の帯）と除外コンティグの通過
  graph.db.tiledx      任意: .tiled と同じ並びでノードの共通の横軸の上の位置を持つ（Linear があるとき）
  graph.db.tiledcn     任意: .tiled と同じ並びでハプロタイプの間のコピー数のばらつきを持つ（グラフの Copy number › Color by variation）
  graph.db.xdepth      任意: 共通の横軸の位置ごとのリードの深さ（リードと .trav があるとき）
  graph.db.genes       任意: 株ごとの遺伝子。入力の GFF を欠けなく持つ（下記）
  graph.db.genex       任意: .genes と一緒に作る。遺伝子モデルの索引と機能喪失の目安
  graph.db.gdens       任意: .genes と一緒に作る。遺伝子の密度（Linear の全景の帯）
  graph.db.gsearch     任意: .genes と一緒に作る。遺伝子の検索の索引（参照の遺伝子ごとに 1 項目。参照に対応しない株の遺伝子は、
                       写した元の遺伝子（CAT の source_gene）ごとに 1 項目にまとめる）
  graph.db.gfunc       任意: 遺伝子の正式名と機能の分類（NCBI Gene・GO から。--gene-func-taxon のとき。閲覧の Genes の一覧）
  graph.db.insann      任意: 株の側の挿入配列の分類（RepeatMasker＋Dfam・minimap2、出典つき）
  graph.db.ann         任意: 参照の座標の注釈（RepeatMasker の反復、サンプルの変異とベンチマーク領域）
  graph.db.homol       任意: レイアウトで近い相同なノードの組（層ごと。--homol のとき。閲覧の Homology の線）
  graph.db.segnames    任意: 内部のノード名と元のセグメント名の対応（整数でない id のグラフだけ）
  graph.db.rlabel      任意: リードのラベル（例: 父由来・母由来）
  graph.db.collapse    任意: 畳んだバブルの差分と元のノードとの対応（--collapse のとき）
  graph.db.ncol        任意: 本体のノードの一部の列を行の順に並べた列ファイル（前処理の後の工程が読む。閲覧には使わない）
  reads/               任意: リードの実体（seekable zstd の GAF）
  work/                中間物とログ（再開に使う。配布するときは削ってよい）
  state.json           どの工程まで終わったかの記録
```

用語:

- 層: 解像度の段階。粗い層ほど、1 つのノードが多くの元のノードを代表する。最も細かい層のノード（葉）が元のグラフのセグメントにあたる。
- 錨・共通の横軸・通過: Linear の横軸を作るための概念（[前処理の各工程](pipeline.md#linear-の索引を作る)）。

## 決まりごと

- サイドカーは本体と 1 対 1 で、ファイル名 `<本体のファイル名>.<種類>` で対応づける。別のビルドのものを混ぜると、索引が別の場所を指して黙って壊れる。移すときは DB のディレクトリ単位で丸ごと移す。名前を変えるときはサイドカーも同じ名前に揃える。
- `manifest.json` に各ファイルの sha256 を記録してあるので、取り違えは検出できる（`--hash-limit-gb` を超えるファイルは省く）。
- 名前は `amipa prep rename` で付け替える（ファイル名だけを変えると、`.reads` などが記録している場所と食い違う）。
- `.distill` はシンボリックリンクではなく、ディレクトリの実体として置く。リンクだと別のマシンへ移した時点で切れる。
- リードの実体（`reads/`）は索引から相対的に探すので、DB ごと移しても追随する。
- リードの実体は入力の GAF そのままではない。行単位で取り出せるように zstd の独立した塊へ詰め直し、表示に使わないタグ（既定で塩基クオリティ `bq:Z`）を落としてある。何を落としたかは索引の `read_meta.dropped_tags` に記録される。`zstd -d` でそのまま伸長できる（末尾の位置の表は読み飛ばされる）。行は GAF の順ではなく、Linear の横軸の位置の順に並ぶ（[リードの索引](#リードの索引)）。
- `.tiled` は必須。無い・古い形式（v4 より前）・空のときは閲覧できない（`amipa prep add-tiled` で作り直す）。
- 本体の名前は `<name>.db`。古い DB の `<name>.layered.db` もそのまま読める。

## manifest.json の表示名と出所

`label` は閲覧側の DB の一覧に出す名前（無ければ `null`。一覧にはファイル名を出す）。`provenance` はどのグラフから・何を加えて・どの版で作ったかの記録で、閲覧側の DB の情報（一覧の横の ⓘ）に出る。`amipa prep relabel` で書き換える（DB は作り直さない）。

| 項目 | 中身 | 出どころ |
|---|---|---|
| `source.gfa`・`bytes`・`mtime` | 入力の GFA のファイル名・大きさ・更新時刻（絶対パスは入れない） | `run --gfa` のとき自動。古い DB は `.distill/meta.json` の記録から |
| `source.url`・`md5`・`note`・`variant` | 入手元、md5、自由な記述、グラフの種類（full・clip など） | `--source-url`・`--source-md5`・`--source-note`・`--variant` |
| `source.header` | GFA の H 行（先頭の数行） | 自動 |
| `graph.builder`・`builder_basis` | グラフを作った方法と、その根拠（`given`＝指定、`file name`＝ファイル名から推定） | `--builder` か推定 |
| `graph.reference` | 参照にしたパスの sample | 工程のコマンド行 |
| `graph.n_haplotypes`・`n_samples`・`n_paths` | ハプロタイプ（PanSN の sample と hap の組）・サンプル・パスの数 | `.distill` のパス名 |
| `graph.n_segments`・`n_links` | セグメントと辺の数 | `.distill/meta.json` |
| `prep.emitter_rev`・`stage_revs`・`manifest_rev` | 本体を作った prep の版、各工程を走らせた prep の版、manifest を書いた prep の版 | 自動 |
| `built_at`・`updated_at` | 本体を作った日時、最後の工程を終えた日時 | 自動 |
| `annotations` | 注釈の入力のファイル名（`gene`・`band`・`region`・`gff_index`・`rmsk`・`vcf`・`bed`・`insann_lib`）と、挿入配列の分類に使った道具と版（`insann_sources`） | 工程のコマンド行、`.insann` の `sources` 表 |
| `reads` | リードのサンプル、アラインメントの数、入力の GAF のファイル名 | `.reads`、工程のコマンド行 |
| `renamed_from` | 付け替える前の名前（古い順） | `amipa prep rename` |
| `credits` | データの出典と引用（下記） | prep が分かるもの、続いて `--credits` |
| `credit_line` | グラフの画面の隅に出す 1 行（例 `Data: HPRC, GENCODE, UCSC`） | `--credits`。無ければソフトウェア以外の項目の `provider` から作る |
| `credits_file` | `--credits` のファイルの名前と sha256 | `--credits` |

### 出典と引用（credits）

閲覧側は `credits` を DB の情報の Sources & citation に出す（リンク、ライセンスや利用条件、引用文とコピーのボタン、謝辞の文）。`credit_line` があると、グラフの画面の右下に 1 行の出典が出て、押すとその節が開く。設定の About the data には、サーバにある全 DB の出典と、短い免責の文が並ぶ。

prep が自分で入れる項目は次のとおり: `graph`（入力の GFA と `--source-url`）、`tool:<作り方>`（Minigraph-Cactus・PGGB・Minigraph とその論文）、`.insann` のある DB では `tool:repeatmasker`・`repeat-library:dfam`・`tool:minimap2`。ほかのもの（注釈のファイル、変異、リード、アセンブリ、利用条件）は `--credits` で渡す:

```json
{
  "credit_line": "Data: HPRC, GENCODE",
  "credits": [
    {"key": "graph", "role": "graph", "name": "HPRC Release 1 Minigraph-Cactus graph (v1.0)", "provider": "HPRC",
     "url": "https://...", "license": "Public domain (HPRC data use statement)", "terms_url": "https://humanpangenome.org/data-use/",
     "citation": [{"text": "Liao WW, et al. A draft human pangenome reference. Nature 617, 312-324 (2023).", "doi": "10.1038/s41586-023-05896-x"}],
     "acknowledgement": "We would like to acknowledge the Human Pangenome Reference Consortium ..."},
    {"role": "annotation", "name": "GENCODE release 46", "provider": "GENCODE", "version": "46", "url": "https://..."},
    {"key": "tool:minimap2", "omit": true}
  ]
}
```

| 項目 | 意味 |
|---|---|
| `role` | `graph`・`assembly`・`annotation`・`reads`・`variants`・`repeat-library`・`tool`・`other` のどれか（必須）。閲覧側はこの単位でまとめて出す |
| `name` | 何のデータか（必須） |
| `key` | 重ね合わせに使う名前。prep が入れた項目と同じ key なら、その項目の値を上書きする。`"omit": true` で外す。既定は `<role>:<name>` の小文字 |
| `provider`・`version`・`url`・`accession` | 配布元、版、入手先、アクセッション番号 |
| `license`・`license_url`・`terms_url` | ライセンスや利用条件と、そのページ |
| `citation` | 文字列、`{"text", "doi"}`、またはその配列。`https://doi.org/` の接頭辞は外す |
| `acknowledgement` | 配布元が求める謝辞の文（原文のまま） |
| `notes` | その他（変換の手順など） |

一番外: `credit_line`（任意）、`credits`（配列。配列だけのファイルも受ける）、`replace_defaults`（`true` で prep が入れる項目を使わない）。知らない項目は警告して捨てる。既存の DB は `amipa prep relabel --out DIR --credits FILE` で作り直さずに書き換えられる。`--credits ""` で渡したものを消す。公開されているパンゲノムの例は `examples/credits/` にある。

データを公開の場で配信する前に、各出典の条件を確かめること。項目は配布元の記載を写したもので、閲覧側はそれを表示するだけである。

閲覧側は `GET /api/dbinfo`（一覧の表示名）と `GET /api/dbinfo?db=<ファイル名>`（出所）でこれを返す。配信用のディレクトリが各 DB のファイルへのリンクを並べている場合は、リンクの先のディレクトリの `manifest.json` を読む（`db` の欄が合うものだけ）。本体だけを別の場所へ複製して配るときは、横に `<db のファイル名>.manifest.json`（出力一式の `manifest.json` へのリンクか複製）を置くとそれを先に読む。

## 本体

多層の SQLite。

| 表 | 内容 |
|---|---|
| `nodes` / `edges` | 各層のノードと辺（座標・半径・向き・大きさ・被覆） |
| `stats` | 層ごとのノード数と、どの拡大率でどの層を出すかの較正値 |
| `contig_dict` / `contigcov_meta` | コンティグの一覧（番号はサンプル・ハプロタイプ・コンティグの順） |
| `ref_contigs` / `nodes.ref_bp` | 参照座標（座標での検索・座標の表示） |
| `leaf_seq` | 葉ノードの塩基配列 |
| `db_meta` | 版・作成日時・入っている機能の一覧（`features`） |

`nodes` は行の順（rowid）が層の順・層の中は木の順で、`(layer_index, node_name)` の組は一意（索引 `idx_nodes_pk`）。`edges` は `(layer_index, source, target)` が一意（`idx_edges_pk`）。2026-11 より前の DB ではこれが表の主キー（暗黙の索引）だった。中身と引き方は同じ。

`node_hap_mult`（ハプロタイプごとのコピー数）は、`db_meta` の `hap_mult_min_cn` が 2 のとき cn が 2 以上の hap だけを持つ。葉と flubble（`nodes.kind` 0・2）のノードを通る hap（下の被覆の hap 集合）で行に無いものは cn 1。`hap_mult_min_cn` が無い古い DB は通る全 hap（cn≧1）を持つ。

## 被覆（どのハプロタイプ・コンティグがノードと辺を通るか）

リボンの表示・絞り込み・ノードを通るパスの一覧・コピー数の表示が使う。形は `db_meta` の `cov_format` で決まる。

- `hapcov1`（2026-11 以降の既定）: サイドカー 2 本。
  - `graph.db.ncov`: `ncov(node_rowid, hb, hs, q, x)` は各ノードを通るハプロタイプの集合 `hs`（番号の昇順の配列・その補集合・ビット列・全部、のうち最も短い形。先頭 1 バイトが形）と、その数 `hb`、ハプロタイプごとの被覆の割合 `q`（すべて 255 なら NULL、それ以外は最頻値と、それと違うハプロタイプの組）。どのコンティグが通るかは `nctg(hap, lo, contig)`（ハプロタイプごとに、ノードの行の順で通るコンティグが替わる所）と、行の `x`（同じハプロタイプの 2 本目以降のコンティグ。4 バイトの番号の列）から引く。
  - `graph.db.ecov`: `ecov(edge_rowid, hs)` は、辺を通るハプロタイプの集合が両端のノードの集合の積と違う辺だけを持つ。それ以外の辺の集合は両端の積。
- `f0`（それより前の DB）: 本体の `node_contig_cov`・`edge_contig_cov`。行ごとに通るコンティグの番号と被覆の割合を並べた形。閲覧側はこちらもそのまま読む。

閲覧側は `features` と実際のファイルの有無を見て、使える機能だけを出す。足りないものがあっても全体は壊れず、その機能だけが無効になる。

古い形式の空間の索引（`nodes_rtree`）と、ハプロタイプの絞り込みの索引（`.hapidx`）は使わない。古い DB にあっても閲覧側は読まない。空間の索引は `.tiled` が持つ。

## タイル索引

`graph.db.tiled`。ノードと辺を層ごとにタイル順（Z-order）に並べ直したもの。ハプロタイプの絞り込み用のマスクも持つ。辺の行にはハプロタイプの数とリードの支持も写してあり、線の太さの表示で本体や `.reads` を辺ごとに引かずに済む。`meta` の `schema` が形式の版。

### コピー数のばらつき

`graph.db.tiledcn`（`cnvar` 工程）。表 `cn(layer, mkey, id, g, l, v, h)` は `.tiled` の `nodes_t` と同じ鍵（`nodes_big` の行は `mkey` が −1）で、閲覧側は `/nodes` に `nx=cn` があるときだけ同じ範囲を読む。

- `g`・`l`: 塗る値。最頻値より多い・少ない配列の割合（千分率）。5 kb 以上のノードでは 2 層下（`meta.peak_depth`）までの配下の 5 kb 以上の部分の最大、それより短いノードはそれを含む 5 kb 以上の祖先の値
- `v`: そのノード自身の、1 ハプロタイプあたり最頻値と違う bp（増と減の和）
- `h`: 配下で最もばらつく葉 `n<id>|E|最頻値|×0,×1,×2,×3,×4以上の数|最大`（E は数えたハプロタイプの数）
- `g`・`l` がどちらも `meta.store_min`（既定 10‰）未満のノードは行を持たない
- `meta.tiled_size` が `.tiled` の大きさと合わないと閲覧側は使わない。`meta.skipped` があるもの（コピー数を持たない DB）は空で、閲覧側はその塗りを出さない

## 遺伝子

`graph.db.genes`。株ごとの GFF3 をそのまま持ち、閲覧側が行ごとに遺伝子・CDS・エキソンを置くための表。入力の GFF のうち、グラフのパスにある seqid の行と `#` の行は 1 行も落とさず、`GET /api/trav/gff?db=&acc=` で入力どおりに書き出せる（`acc` は注釈ファイルの名前＝パス名のサンプル、ハプロタイプごとのファイルは `サンプル#hap`）。グラフに無い seqid の行は読まない。`--gff-attrs compact` で作ったとき（`meta.gff_attrs`）は、親のある行の属性が入力より少なく、`--gff-skip-types` の型（`meta.gff_skip_types`）の行は無い。

| 表 | 内容 |
|---|---|
| `feature` | GFF の全データ行。9 列をそのまま（`attrs` は第 9 列の原文）、`id`・`parent`（最初の Parent の行）・`gid`（属する遺伝子）・`lineno` |
| `feature_tok` | 各行のパス上の範囲（グラフのパスにある seqid の行だけ） |
| `gff_header` | `#` で始まる行（`##gff-version`、`##sequence-region` など） |
| `gene` / `gene_tok` | 閲覧側が描く単位（gene・pseudogene・RNA など。CDS は gene に併合）と、そのパス上の範囲。注釈の無いパスへ、ノードの共有を手掛かりに対応付けた遺伝子（写し）は `proj`（写した元）と `frac`（一致率）を持つ。ハプロタイプ自身の注釈で、参照の遺伝子に `source_gene` で結び付いたものは `orth`（参照の遺伝子の `gid`）を持つ |
| `path_gff` | 注釈ファイルのあるパス（`pid`、注釈の名前 `src`、ファイル名 `file`）。ここに無いパスにだけ写しを作る |

`meta.format` が 2 以上なら `feature` 以下がある。4 以上なら `orth` と `path_gff` がある。1 のサイドカーでも遺伝子単位の表示は動く。

`meta.format` が 5 のサイドカー（2026-12〜）は、GFF の行の文字を zstd の塊で持ち、行ごとの表には数値だけを置く。閲覧側は 4・5・6 のどれも読む。

| 表 | 内容（format 5） |
|---|---|
| `gffblk` | 株ごとの書き出しの行（`#` の行を含む、`GET /api/trav/gff` と同じ並び）を約 4 MiB ごとに zstd にしたもの（`txt`）と、各行の `fid`（`fids`、注釈ファイルの中の番号で int32、`#` の行は 0。`fo` を足すと `fid`）。`f0`・`f1`・`l0`・`l1` は塊の中の `fid`・行番号の最小・最大。1 株の書き出しは、その株の塊をつないだもの。1 行の属性は、その行の行番号（`feat.lineno`）の入る塊を 1 つ（境界で同じ行番号が分かれるときは 2 つ）伸長して取る |
| `facc` | 注釈ファイル（`acc`）ごとの `fid` の範囲 `f0`〜`f1`、行の数 `nfeat`、塊の範囲 `b0`〜`b1` |
| `feat` | 行ごとの数値: `pid`、`start`、`end`、`parent`、`gid`、`lineno`、文字の列の番号（`src`・`ty`・`sc`・`st`・`ph`・`sq`。値は `fdict(col, code, val)`、0 は空）。`sq` が空なら seqid はパスのコンティグ（`pcontig`）。`sup` は CAT の `rna_support`・`reference_support`（1 rna True、2 rna False、4 reference True、8 reference False の和） |
| `feature` | `feat` を format 4 と同じ列名に戻す VIEW（`fid, pid, seqid, source, type, start, end, score, strand, phase, parent, gid, lineno`）。`attrs`・`id`・`acc` は無い |
| `feat_id` | 属性の `ID=` と違う `id`（GTF から補った ID など）。他の行の `id` は属性の最後の `ID=` |


format 6（2026-12〜の既定）は format 5 と同じ値を小さな形で持つ。`gffblk`・`facc`・`fdict`・`pcontig`・`feat_id` は format 5 と同じで、`gffblk.fids` だけは差分にしてある（`#` の行は 0、他は直前の 0 でない `fid` との差の zigzag に 1 を足したもの）。`feat`・`feature_tok`・VIEW の `feature`・`feat` の索引の代わりに次の表がある。

| 表 | 内容（format 6） |
|---|---|
| `fcol` | `feat` と `feature_tok` の行を (`gid`, `fid`) の順に並べ、遺伝子の境で約 2,048 行ずつに分けた塊（`b`、`gid` の最小・最大 `g0`・`g1`、行の数 `n`）。`z` は塊の列をまとめた zstd（`fid`・`gid`・`pid`・`start`・`lineno`・`s0` は差分、`end`・`e0` は長さ、NULL は印の列）。遺伝子に属さない行は最後に `fid` の順で、`g0`・`g1` は空。遺伝子 `g` の行は、`g1 >= g` の最初の塊（索引 `idx_fcol_g1`）から `g0 <= g` の間の塊にあるので、1 遺伝子の読みは索引 1 回と塊 1〜2 個で済む |
| `flno` | `fid` ごとの行番号（format 5 の `lineno`）。`fid` 65,536 個ごとに 1 つの zstd（`b` は `fid` >> 16）。`fid` だけ分かる行の `gffblk` の塊を引くときに使う |

塊の様子は `meta.max_fid`・`meta.fcol_rows`・`meta.fcol_blocks`。既存の format 5 は `amipa prep upgrade --only genes6` でその場で変換できる（genes 工程は流し直さない。`.genex`・`.gsearch`・`.gdens` はそのまま使える）。塊の中身の詳しい形は `prep/amipa_prep/featcols.py` に書いてある。

写しには `gene_qc(gid, unanch)` が付く（CDS の端を元に揃えられなかった数。1 以上なら機能喪失の目安は判定しない）。

### 遺伝子の密度

`graph.db.gdens`。共通の横軸の bp（原子の bp を足し上げた軸）を幅 `W0`（`meta.W0`。全長の 20 万分の 1 に近い 2 の冪、下限 1,024）の区間に切ったレベル 0 と、幅を 2 倍ずつにした上のレベル（`meta.nlev` 個）。表 `gd(L, b, na, va, np, vp)` の 1 行がレベル `L` の区間 `b`（`[b·W0·2^L, (b+1)·W0·2^L)`）。

- `na`・`np` は 1 株あたりの遺伝子の数。区間に位置のある遺伝子の数（全株の和）を、区間を覆う株（錨 `meta.minanch` 以上の通過が区間に掛かり、その組の遺伝子を持つ株）の数で割る。レベル 0 で割り、上のレベルは子の和
- `na` は Annotation の組（株自身の注釈と、注釈の無い株への写し）、`np` は Projection の組（参照の株の注釈と写し。株自身の注釈は、参照の遺伝子に対応づかないものでも入れない）。どちらの組も 1 つの遺伝子を 1 回だけ数える
- `va`・`vp` は株で有無・コピー数が違う遺伝子の数を同じ尺度で
- `meta.genes_size`・`meta.trav_size` が `.genes`・`.trav` の大きさと合わないと、閲覧側は使わない（参照の株の注釈だけで数え、その旨を出す）

### 遺伝子モデルの索引と機能喪失の目安

`graph.db.genex`。`g_b` の 1 行が遺伝子（写しを含む）1 つ。`lof_st` は機能喪失の目安で、値は `meta.lof_states` の並び（`ok,fs,trunc,nostart,nocds,partial,refdiff`。古い索引には 0〜4 しか無い）。

新しい索引には次の列もある。`gs` は遺伝子の組のビット（1 = Annotation、2 = Projection）。`va` は参照の転写産物に対する配列の違いの判定（下位 4 ビット: 1 機能喪失なし、2 機能喪失、3 判定しない、4 機能喪失だが大多数の株が同じ、5 アラインメントできない、6 判定しない（注釈の転写産物の写した元が参照の注釈に無く、別の転写産物と比べた。事象は持つ）。上位: 機能喪失の事象の種類）、`vb` は株自身の注釈の判定（1 ok、2 CDS の境界が写しと違う、3 途中に終止、4 開始が無い、5 終止が無い、6 長さが 3 の倍数でない、8 判定しない）、`vcnt` は事象の種類ごとの数（同義、ミスセンス、終止獲得、終止喪失、開始喪失、挿入、欠失、フレームシフトの順）、`vev` は事象の一覧（zlib で圧縮した int32 の 6 列: 種類、参照のアミノ酸位置、参照、代わり、株のパスのトークン、印）、`pair` は同じ株の注釈と写しの対。

| 値 | 名前 | 意味 |
|---|---|---|
| 0 | `ok` | 変わらない |
| 1 | `fs` | CDS の長さの差が 3 の倍数でない（フレームシフト） |
| 2 | `trunc` | 最初の終止コドンまでが元の 9 割未満 |
| 3 | `nostart` | 元にある開始コドンが無い |
| 4 | `nocds` | CDS が無い、または組み立てられない |
| 5 | `partial` | 判定しない。写しが部分的（CDS の片が元より少ない）、CDS の端を元に揃えられない、元の注釈が擬似遺伝子・部分的な遺伝子（`partial=true`、`cds_start_NF` など） |
| 6 | `refdiff` | 元と違う（1〜3 のどれか）が、判定できる写しの 9 割以上（5 本以上）が同じ違いを持つ。元（参照）の側が外れ値と見込まれる |

写しは、写した元の遺伝子の同じ転写産物と比べる。転写産物は `MANE_Select`、`Ensembl_canonical`、CDS の長さの順で選び、`protein_coding_LoF`・`nonsense_mediated_decay`・`cds_start_NF`／`cds_end_NF` の転写産物は（他にあれば）使わない。`transl_except` に Sec があるか `stop_codon_redefined_as_selenocysteine` の行がある転写産物は、TGA を終止としない。`transl_table=11` の遺伝子は CTG・ATT・ATC・ATA も開始コドンとみなす。

### 遺伝子の正式名と機能の分類

`graph.db.gfunc`（`gfunc` 工程）。参照の注釈の遺伝子を NCBI Gene の遺伝子に対応付けたもの。全ゲノムのヒトで数 MB。

| 表 | 列 |
|---|---|
| `info` | `geneid`（NCBI Gene の id、主キー）、`symbol`、`full_name`（正式名。無ければ NCBI Gene の description、それも記号と同じなら空）、`cat`（表示の分類の番号。`meta.categories` の並び。GO の注釈が無ければ NULL）、`cats`（当たったすべての分類のビット列）、`nterm`（GO の注釈の項の数） |
| `gname` | `key`（参照の注釈の遺伝子の名前・locus の小文字。locus は版番号を除いた形も）→ `geneid`。2 つ以上の遺伝子に当たる鍵は入れない |
| `meta` | `format`（`gfunc-1`）、`taxon`、`categories`（JSON。分類の鍵・表示名・GO の項）、`not_in_slim`、`relations`（たどる GO の関係）、`sources`（JSON。使ったファイルの名前・大きさ・日付・版・ライセンス）、`stats`（JSON。対応の数・方法ごとの数・種類ごとの数・分類の内訳）、`built`、`genes_size` |

## Linear の索引

`graph.db.trav`。Linear パネル（Blocks・Anchors・Nodes・Bases の各レベル）の材料。`.distill`（パスの通り道）から作る。

- 錨: ハプロタイプの中で 1 回だけ通り、多くのハプロタイプが同じ順で通るノード。錨の並びが Linear の横軸（全ハプロタイプ共通の横軸）になる。
- 通過: 1 本のコンティグが共通の横軸の単調な区間を通ること。同じ区間を 2 回通れば通過も 2 つ（重複）。
- 境界: 通過の端と、通過するハプロタイプの数が変わる所。境界で切った最小の区間を原子と呼ぶ。

| 表 | 内容 |
|---|---|
| `haps` / `paths` | ハプロタイプとパス（コンティグ）。同じ株の他のコンティグに丸ごと含まれるコンティグは `excluded` |
| `trav` | 通過: パス・パス上の範囲（`i0`〜`i1`）・共通の横軸の範囲（`x0`〜`x1`）・向き・コピー番号・錨の数・bp |
| `copies` / `reps` | 同じコンティグの通過どうしの重なり（重複）と、ハプロタイプの中で 2 回以上出るノードの連なり（反復） |
| `bounds` / `atoms` | 境界（支持するハプロタイプの数・持続度）と原子 |
| `super` | 上の層のノードの、共通の横軸の上の位置（子孫の葉の多数派） |
| `arrays` | ノード → 共通の横軸の上の位置（`x_of_dense`、錨でないノードは `x_fill`）、位置 → ノード（`dense_of_x`）、位置 → 対立の列（`xcol`。1 本のパスが両方を通ることの無い、同じ長さで両脇が同じ続く位置を 1 列にまとめた番号）、位置ごとの累積 bp（`xbp`。列ごとで、同じ列の位置は同じ値）など |

共通の横軸の向きと順は参照のパス（[参照の決まり方](../setup/03-your-data.md#参照の決まり方)）を手掛かりに決め、複数の染色体は参照の順に並べる。

### 広い範囲の詳細度のピラミッド

`graph.db.linlod`。Linear の範囲が広く、ほとんどの通過が画面で 1 画素に満たないとき、画面は通過を 1 本ずつではなく株ごと・画面の列ごとの要約で描く。このファイルはその要約をいくつかの細かさで前計算したもので、広い範囲は範囲の通過の数ではなく（株の数 × 画面の列の数）に比例する量を読むだけで描ける。`.travx` を作る最後に作る（`.trav` を作り直せば作り直される）。既存の DB には `amipa prep upgrade --only linlod` で足す。

横軸は共通の横軸の bp（画面の横軸と同じ）。レベル 0 は `W0` bp のビンに切り（ビンが約 20 万になる 2 の冪、1,024 bp 以上）、レベルが 1 つ上がるごとにビンの幅を 2 倍にして、最後は 1 ビンにする。画面は列 1 つに 4〜8 ビンのレベル（`--sub 2`）を選び、範囲の中のビンだけを読む。画面で 3 画素未満の片は、その場の要約と同じ規則で列の要約に足すので、1 本ずつ描く片はその場の要約と同じになる。

| 表 | 中身 |
|---|---|
| `lod` | レベル・ビンごと: そのビンより前の通過とコピーの数の累積（範囲の数は 2 値の差）と、ビンに細い通過を持つ株ごとの塗りの濃さ・印（逆位・位置の定まらない片・転座・全株共通の置き違い・コピー・反復）・広い片の前に描く層・1 画素未満の片の位置と幅 |
| `det` / `detc` / `detr` | そのレベルで 1 本ずつ描く通過・コピー・反復（幅 `det` ビン以上と、反復の連なり）。そうなる最も粗いレベルを鍵にする。転座・置き違いの判定は全通過で 1 回 |
| `root` | Linear を開くときに読む `.trav` の小さな表（ハプロタイプ・パス・原子・境界）の写し。1 つの圧縮した塊にして、キャッシュに無いときでも 1 回の読みで済ませる。`.trav` の大きさと作成の印が合うときだけ使う |
| `bst` | 持続度の上位 2^k 個の境界で切った区間ごとの株の向きの状態（ブロックで株を並べるため） |
| `meta` | `W0`、レベルの数、錨の床（50、画面の既定）、元にした `.trav` の大きさと `.travx` の作成時刻。合わなければ画面はこのファイルを使わない |

Min anchors を既定から変えたとき、Hidden copies を出すとき、レベル 0 より狭い範囲では、その場で要約を作る。

### コピー数

`graph.db.cnv`。Linear のコピー数の帯（[Linear を見る](../guide/03-linear.md#コピー数を見る)）の材料。trav 工程の最後に作る。既存の出力一式には `amipa prep upgrade --only cnv` で足す（`.trav` を作り直した後も同じ。`meta.trav_size` が `.trav` の大きさと合わないと閲覧側は使わない）。

株ごとに、共通の横軸の各位置（1 位置＝1 ノード）をその株の全コンティグ（除外コンティグを含む）が何回通るかを数え、位置を `W0` 個ずつ（2 の冪、区画が 2^20 個以下になる最小）まとめた区画をレベル 0 とする。レベルが 1 つ上がるごとに区画を 2 つずつまとめ、最後は 1 区画。

レベル 0 の欠失と「届いていない」: 株が区画で通る bp（1 回以上）を P とし、区画にその株の通過の横軸の範囲（`.trav` の行と除外コンティグの通過。同じコンティグの続く 2 つの通過の間も、R·0.001 位置まで）が掛かる株を範囲内とする。範囲内の株の P の中央値を M として、範囲内で P < M/2 なら欠失、範囲外で P < M/2 なら届いていない。M = 0 の区画はどちらにもしない。

1 株・1 区画は 2 バイト:

- 1 バイト目: 上位 2 ビット＝欠失のレベル 0 の区画の割合（4 段、切り捨て）、中 3 ビット＝2 回以上の bp の割合（7 段、切り上げ）、下 3 ビット＝3 回以上の bp の割合（同じ）。bp の割合は位置の bp で重み付ける
- 2 バイト目: 最上位ビット＝この区画の中に、7 レベル下（レベル 0 より下には行かない）の区画で、足りない bp（欠失のレベル 0 の区画の M − P の和）がその区画の M の和の半分以上、かつこの区画の横軸の bp の 128 分の 1 以上のものがある。次の 3 ビット＝届いていないレベル 0 の区画の割合（8 段、切り捨て）。下 4 ビット＝区画の bp の 4 分の 1 以上を k 回以上通る最大の k（0〜15、15 は 15 以上）

粗いレベルは、欠失・届いていないの割合はレベル 0 の区画の数での平均、ほかは子の最大。

| 表 | 中身 |
|---|---|
| `lv` | `id`＝レベル·2^32＋塊の番号。`z`＝zlib（株 × 256 区画 × 2 バイト、株が外側） |
| `xpass` | 除外コンティグの通過（パス・株・トークンの区間 `i0`〜`i1`・共通の横軸の範囲・向き・錨の数・bp・コンティグ上の位置）。`.excl` と同じ切り方。Expand copies で行に描く |
| `meta` | `format`（2）、`W0`、レベルの数、`B`（横軸の bp）、株の数、`R`、`chunk`、閾値 `T`、`dlag`（7）、`trav_size`、作成日時 |

## 挿入配列の分類

`graph.db.insann`。SQLite。prep の `insann` 工程（`insann_build.py`）が作る。`meta` の `trav_size` は作ったときの `graph.db.trav` の大きさで、閲覧側は合わなければこのファイルを使わない。

| 表 | 内容 |
|---|---|
| `ins` | 挿入 1 件 = 1 通過の 1 区間: 前後の端のノードの、共通の横軸の上の位置（`x0`〜`x1`）・株・パス・トークン範囲・コンティグ上の位置（`cs`〜`ce`）・アレル・向き・`side`（`alt` = 参照に無い配列、`ref` = 参照だけの配列）・参照の 0 始まり半開区間（`ref_contig`・`ref_s`〜`ref_e`）・長さ・参照に対する向き（`rdir`） |
| `allele` | 同じノードの並びをまとめたアレル: 長さ・GC・持つ通過の数・札（`kind`・`label`）・RepeatMasker の要約（最も多く覆う家族・分岐度・覆う割合）・minimap2 の最良の当たり（染色体・位置・一致・覆う割合・同程度の当たりの数）・使った出典（`src`）・札を受け継いだ代表のアレル（`rep`。同じ座位で長さが 1 割以内のアレルは代表 1 つだけを分類する） |
| `rmhit` | RepeatMasker の当たり（アレルの 0 始まり半開区間、家族、分岐度、スコア） |
| `seq` | アレルの配列（zlib）。閲覧側の FASTA の書き出しに使う |
| `refseq` | 置き換えられた参照の区間（1 万 bp まで）の配列（参照の向き）。閲覧側が VEP に REF/ALT で渡す |
| `sources` | 使った道具・ライブラリ・参照: 名前・版・詳細（選択肢、ライブラリの md5 と系統）・日付・ライセンス・URL・引用の文 |

## 相同な組

`graph.db.homol`。SQLite。prep の `homol` 工程（`homol.py`。[前処理の各工程](pipeline.md#相同な組を探す)）が作る。`meta` の `format` は `homol-v4`（`meta` の値は JSON）。`meta.tiled_size` は作ったときの `graph.db.tiled` の大きさで、閲覧側は合わなければこのファイルを使わない。

| 表 | 中身 |
|---|---|
| `links_t` | 1 組を両端のタイルに 1 行ずつ（`side` 0 と 1）、`(layer, mkey, lid, side)` の順に持つ。`mkey` はその端の、`.tiled` と同じその層の格子の Morton キー。`id`・`oid` はこの端と相手の端の本体の rowid、`x`・`y`・`ox`・`oy` はそのレイアウトの座標、`name`・`oname` はノードの名前、`ori` は 0 が同じ向き・1 が逆相補、`score` はこの層での組の −log10 p、`best` はこの組と細かい層でその下にある組の値の最大、`best_up` はそれが何層下から来たか、`m` は共有する k-mer の数、`frac` は `m` を小さい方のノードの k-mer の数で割ったもの、`dist` はレイアウトの距離 |
| `links` | 1 組 1 行のビュー（`side` 0 の行） |
| `layers` | 層ごとのノードの間隔、距離の上限、組の数、次数の統計 |
| `kstats`・`dstats` | k の選択の表と、k-mer あたりのノードの数の分布 |

## セグメント名

`graph.db.segnames`。SQLite。`segs(id, name)` が内部の番号（葉の名前 `n<id>` の数字）と元のグラフのセグメント名の対応で、`name` に索引がある。セグメント id がすべて整数のグラフでは作らない（内部の名前 `n<id>` の `n` を外したものが元の id）。閲覧側は表示・検索・書き出しのときだけ引く。

## リードの索引

`graph.db.reads`。SQLite。リードの実体（`reads/<サンプル>.gaf.zst`）の行を引くための索引で、実体そのものは持たない。

| 表 | 中身 |
|---|---|
| `read_src(sample_no, sample_id, path, container, …)` | サンプルと実体のファイル |
| `read_chunk(chunk_no, sample_no, base_aln_id, n_aln, n_visits)` | チャンク（構築のときのメモリの単位。サンプルの中で閉じる）。チャンクのアラインメントの番号は `base_aln_id + 1` から `base_aln_id + n_aln` |
| `read_aln(aln_id, sample_no, voff, read_name)` | アラインメント → 実体の中の行の位置。`read_name` は名前の検索用（`--reads-no-names` では無い） |
| `node_reads_blk(k INTEGER PRIMARY KEY, data BLOB)` | ノード → そのノードを通るアラインメント（形式 3、下記） |
| `edge_reads(a, b, support)`・`leaf_cov(gfa_id, depth, cov_bases)` | 辺ごとのリードの支持、ノードごとの深さ |
| `read_meta(key, value)` | 形式と作り方の記録 |

アラインメントの番号は、サンプルの順、その中では Linear の横軸の位置の順（`read_meta.sorted` が `linear`。Linear の索引が無いときは `leaf`＝ノードの番号の順、以前の形は `input`＝GAF の行の順）。実体の行も同じ順に並ぶ。

ノード → アラインメントの表は、`read_meta.node_reads_format` が形式を表す。

- 形式 3（`node_blk` = B）: 番号の続いた B 個のノード（塊）× チャンクを 1 行にする。`k` = 塊 × 2^20 + チャンクの番号、塊 = ノードの番号 ÷ B（切り捨て）。`data` は塊の中のノードの番号の昇順に、[ノードの番号 − 塊 × B、続く項目のバイト数、項目] を可変長整数（LEB128）で並べたもの。項目は、そのノードを通るチャンクの中のアラインメントの番号（`base_aln_id` からの差）を昇順の差分にして可変長整数で並べたもの。B は 1 行の中身がページの大きさの 16 分の 1 前後になるように決める（`read_meta.blk_bytes`）。ノードの範囲は `k` の範囲 1 回で引ける。
- 形式 2（以前の形）: `node_reads(gfa_id, chunk_no, postings)` とその索引 `idx_node_reads`。ノード × チャンクごとに 1 行で、`postings` は形式 3 の項目と同じ。閲覧側はどちらも読む。`amipa prep upgrade --only reads3` で形式 3 に作り直せる。

## リードのラベル

`graph.db.rlabel`。SQLite。`label(lid, sample_no, label)` がサンプルごとのラベルの辞書、`aln_label(aln_id, lid)` がアラインメント → ラベル。`meta` の `reads_size` は作ったときの `graph.db.reads` の大きさで、閲覧側は合わなければ（リードの索引を作り直した後）このファイルを使わない。表に無いアラインメントはラベル無しで、ラベルを持つサンプルの中では「no label」として並ぶ。

## ノードの列ファイル

`graph.db.ncol`。本体の `nodes` 表のうち、注釈の工程（annotate）と Linear の索引の工程がすべての行を読む列だけを、行の順（rowid の順）に生の配列で並べたもの。
本体の表を SQLite で全行読むより速い（大きな DB では表のページがファイルの中で散っているため）。emit の工程が本体と同時に書く。
閲覧側は使わないので manifest には載らず、配布するときは削ってよい。既存の DB には `python3 prep/amipa_prep/ncol.py build graph.db` で後から作れる（本体を 1 回読む）。
本体と合わないとき（行の数や見本の行の値が違うとき）は使われず、各工程は本体を読む。

形式（版 1）:

- 先頭に 11 バイトの印 `AMIPA-NCOL\n`、見出しの長さ（u32、リトルエンディアン）、見出しの JSON（UTF-8）。ここまでを 4096 バイトの倍数に 0 で埋める。
- 続けて列ごとに、4096 バイトの境界から行の数だけの値（リトルエンディアン）。行 i（0 始まり）は rowid i + 1。
- 見出し: `nrows`（行の数）、`layers`（層ごとの `[層, 最初の rowid, 行の数]`）、`columns`（列ごとの `name`・`dtype`・`offset`・`null`）、`source`（作ったもの）。
  numpy なら `np.fromfile(path, dtype, count=nrows, offset=offset)` で 1 列を読める。

| 列 | 型 | 内容 |
|---|---|---|
| `layer_index` | int16 | 層 |
| `node_name`・`parent_name` | int64 | 名前を整数にしたもの: 種類 × 2^40 ＋ 番号（種類は葉 `n` が 0、`G` が 1、`S` が 2。`n123` は 123、`G45` は 2^40 ＋ 45） |
| `ref_contig_id` | int32 | 参照のコンティグ |
| `ref_bp`・`ref_bp_end` | int64 | 参照の座標 |
| `ref_multi` | int8 | 参照のパスが 2 回以上通る（または複数の参照のコンティグに掛かる）ノードなら 1 |
| `xCoord`・`yCoord` | float64 | 座標 |

値の無い所は整数の列で -1、実数の列で NaN。名前がこの形（`n`・`G`・`S` と整数）でないノードのある DB には作らない。

## 点検

```bash
amipa check                 # DB_DIR の全 DB
amipa check graph.db
```

必須の表、層の数、タイル索引、注釈・リード・セグメント名のサイドカーの有無を、全体を読み通さずに確かめる（大きな DB でも数秒）。

DB の形式の変更は、各リリースのリリースノートに書く。
