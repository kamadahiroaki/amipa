# コマンドと選択肢

[English](../../en/reference/cli.md)

`amipa` コマンドと `amipa prep` の各サブコマンドの選択肢の一覧。`amipa prep <サブコマンド> --help` の内容を整理したもの。使い方の流れは [自分のデータを準備する](../setup/03-your-data.md) と [大きなグラフ](../setup/04-large-graphs.md) にある。

## amipa（コンテナの入口）

どちらのイメージでも、入口は `amipa` コマンド。Docker では `docker run ... <イメージ> <サブコマンド>`、Apptainer では `apptainer exec --cleanenv ... <sif> amipa <サブコマンド>` の形で呼ぶ。

| サブコマンド | イメージ | 内容 |
|---|---|---|
| `amipa prep ...` | amipa-prep | 前処理（GFA → DB）。下記 |
| `amipa serve` | amipa-viewer | 閲覧サーバを起動する（viewer イメージの既定）。設定は [閲覧サーバの設定](viewer-config.md) |
| `amipa check [DB]` | amipa-viewer | DB の点検。引数が無ければ `DB_DIR` の全 DB、あればその DB（名前か、`/` を含むパス）。全体を読み通さないので大きな DB でも数秒。問題が無ければ `RESULT: OK` で終了コード 0、あれば `RESULT: FAIL` で 1 |
| `amipa version` | 両方 | 版の刻印（`version`・`commit`・`runtime`）を JSON で出す |
| `amipa licenses` | 両方 | 同梱物の一覧（NOTICE）と AMIPA 本体のライセンス全文を出す |
| `amipa help` | 両方 | サブコマンドの一覧 |

コンテナを使わないときは `amipa prep` の代わりに `python3 prep/amipa_prep/cli.py` を呼ぶ（引数は同じ）。

## amipa prep のサブコマンド

| サブコマンド | 内容 | 走る工程 |
|---|---|---|
| `run` | GFA から DB を作る。終わった工程は飛ばす | 全工程（`--from`・`--only` で一部） |
| `status --out DIR` | 工程ごとの状態・秒数・終了時刻・最大メモリを表示する | — |
| `plan` | 工程ごとのスロット数・メモリ・時間の目安を出す。何も書き込まない。`--gfa` が必須。`--json` で JSON（標準出力は JSON だけ、ログは標準エラー） | — |
| `add-annot` | 既存の DB に `--band`・`--gene`・`--region` を足す（どれか 1 つは必須） | annot, bundle |
| `add-reads` | 既存の DB にリードを足す（`--reads` 必須）。線の太さに使うので、タイル索引も作り直す | reads, tiled, bundle |
| `add-read-labels` | リードにラベルを付ける（`--read-labels` 必須）。アラインメントは作り直さない | rlabel, bundle |
| `add-tiled` | 描画用のタイル索引を作り直す（本体は作り直さない） | tiled, bundle |
| `relabel --out DIR` | 表示名と出所（`manifest.json` の `label`・`provenance`）だけを書き換える。DB とサイドカーには触らない。`--show` で今の値を表示する | — |
| `rename --out DIR --name NEW` | DB の名前を付け替える（下記） | — |
| `upgrade --out DIR` | 既存の DB に、画面を速くする前計算だけを足す: `.travx` の原子ごとの集計（Linear を開くときの原子の表）、`.genes` の索引の統計（`ANALYZE`）、Linear の広い範囲を描くための粗い詳細度の表 `.linlod`、遺伝子の密度のピラミッド `.gdens`。`--only atoms,analyze,linlod,gdens` のうち選んだものだけ、`--force` でやり直す。`.linlod` は `.trav`・`.travx` と合わなくなっていれば作り直す。`--only restamp` は、`.genex`・`.gsearch` が `.genes` と合わないと判定されて使われていないときに、その目印を付け直す。`--only genes6` は format 5 の `.genes` を format 6 に変換する（中身は同じで大きさは約 6 分の 1。`--tmp DIR` は速い作業場所、`--threads N` は圧縮のスレッド数。既定の組には入らない）。どれも無くても画面は動く（その場で計算する）。`--only homol` は `<db>.homol`（`homol` 工程。既定の組には入らない）を `--threads`・`--homol-rmult`・`--homol-min-score` で作り、`state.json` に記録して `manifest.json` を書き直す。`--only nodescale` は既定のノードの長さを測り（`nodescale` 工程。既定の組には入らない）、`manifest.json` の `display.node_scale` だけを書き直す。`--only reads3` はリードを今の形（Linear の横軸の位置の順に並べた実体と、形式 3 の索引。[DB の形式](db-format.md#リードの索引)）に作り直す。入力は DB の中の実体で、元の GAF は要らない。サンプルごとのアラインメントの数が前と同じことを確かめてから入れ替え、アラインメントの番号を持つ `.rlabel`（記録にあるラベルの表から）と `.reads.aln` も作り直す。リードの深さとタイル索引はそのまま使える。`--threads`・`--tmp` が効く。既定の組には入らない。`--only gfunc` は遺伝子の正式名と機能の分類 `<db>.gfunc`（`gfunc` 工程。既定の組には入らない）を `--gene-func-taxon`・`--gene-info`・`--gene2go`・`--go-obo`・`--goslim` で作り、`manifest.json` を書き直す。`--only cnvar` はグラフの Copy number › Color by variation の材料 `<db>.tiledcn`（`cnvar` 工程。既定の組には入らない）を作る。`--only cnv` は Linear のコピー数の帯の材料 `<db>.cnv` を作る（`.trav` と合わなくなっていれば作り直す。既定の組には入らない）。`--only genevar` は配列の違いの効果（機能喪失の判定と事象の位置）と `<db>.genex` を今の規則で作り直す（`genes` 工程のうち `genevar_build.py` と `genex_build.py` だけ。注釈ファイルは要らず `.genes` から作る。`--threads`・`--tmp` が効く。既定の組には入らない） | homol（`--only homol` のとき）・nodescale（`--only nodescale` のとき）・gfunc（`--only gfunc` のとき）・cnvar（`--only cnvar` のとき） |

`status`・`relabel`・`rename`・`upgrade` 以外のサブコマンドは同じ選択肢の組を受け取る。サブコマンドが走らせる工程に関係しない選択肢は効かない。工程の中身は [前処理の各工程](pipeline.md) にある。

## 選択肢

### 入力と出力

| 選択肢 | 既定 | 意味 |
|---|---|---|
| `--out DIR` | （必須） | 出力のディレクトリ（DB 一式）。既存のものを渡すと続きから |
| `--gfa FILE` | — | 入力の GFA（`.gz`・`.zst` 可）。最初の `run` と `plan` で要る |
| `--name NAME` | GFA のファイル名、または既存の DB の名前 | DB の本体の名前（`<NAME>.db`） |
| `--ref-key SAMPLE` | 自動 | 参照にするパスのサンプル。自動のときは GFA ヘッダの `RS:Z`（複数なら GRCh38、CHM13 の順）→ `GRCh38` → `CHM13` → 先頭のパス。大小は区別しない（[参照の決まり方](../setup/03-your-data.md#参照の決まり方)） |
| `--collapse` | off | 自明なバブルの連鎖（SNP のような 1 塩基の分岐の連なり）を 1 ノードに畳んでから DB を作る。元に戻せる形で記録し、差分と元のノードとの対応は `<db>.collapse` に入る。ノードが 4〜6 倍減る。整数でないセグメント id のグラフでは使えない |

### 注釈

| 選択肢 | 既定 | 意味 |
|---|---|---|
| `--gff-dir DIR` | — | 株ごとの GFF の置き場。ファイル名は `<サンプル>.{gff,gff3,gtf}[.gz,.zst]`、ハプロタイプごとなら `<サンプル>.<hap>[.<語>…].gff3.gz`。`<db>.genes` などを作る（Linear の遺伝子） |
| `--gff-index FILE` | — | 注釈ファイルの索引（HPRC の配布のまま。列 sample・haplotype・reference・file_location など）。ファイルは名前で `--gff-dir`、次に索引の隣から探す |
| `--gff-index-ref NAME` | — | 索引の reference の列がこれの行だけ使う。`--gff-dir` で同じハプロタイプに複数のファイルがあるときは、ファイル名の語で選ぶ |
| `--gff-attrs {full,compact}` | `full` | `compact`: 親のある行から親と同じ属性を落とす（DB が小さくなる。書き出す GFF は入力と同じにならない） |
| `--gff-skip-types LIST` | — | 読まない GFF の型（カンマ区切り。例 `intron,start_codon,stop_codon`） |
| `--gene-sets {annot,annot,proj}` | `annot` | `annot`: 株の注釈、注釈の無い株には参照の注釈を、その株が通るノードに対応付けたもの（写し）。`annot,proj`: 注釈のある株にも写しを作る（viewer の Genes の Source で Annotation・Projection・Both を切り替えられ、株の注釈と写しを比べられる） |
| `--genes-format {5,6}` | 6 | `<db>.genes` の形。6 は GFF の行ごとの数値を遺伝子の順の圧縮した列の塊で持つ（5 の約 6 分の 1）。5 は以前の SQLite の表。中身と画面の結果は同じ。既存の 5 は `upgrade --only genes6` で変換できる |
| `--genes-keep-gcol` | なし | genes 工程の作業ファイル `work/genes.gcol`（遺伝子の列。工程の中でだけ読む）を、工程の終わりに消さずに残す（調べもの用） |
| `--band FILE` | — | 染色体バンド（UCSC の cytoBand 形式、参照の座標） |
| `--gene FILE` | — | 参照の遺伝子（GTF・GFF3、参照の座標。gene 行が要る） |
| `--gene-ref-path SAMPLE` | 参照 | `--gene` をノードに対応付けるときにたどるパスのサンプル |
| `--region FILE` | — | 領域の BED（セントロメアなど） |
| `--region-ref SAMPLE` | `chm13` | `--region` の座標のサンプル |
| `--gene-func-taxon N` | — | 遺伝子の正式名と機能の分類 `<db>.gfunc` を作る生物の NCBI Taxonomy の id（例 9606）。`--gene-info` と組で（[遺伝子の正式名と機能の分類](../setup/03-your-data.md#遺伝子の正式名と機能の分類任意)） |
| `--gene-info FILE` | — | NCBI Gene の `gene_info`（`.gz` 可。全生物のものでも生物ごとのものでもよい） |
| `--gene2go FILE` | — | NCBI Gene の `gene2go`（`.gz` 可）。渡すと機能の分類も付ける（`--go-obo` が要る） |
| `--go-obo FILE` | — | GO の `go-basic.obo` |
| `--goslim FILE` | — | GO slim generic（`goslim_generic.obo`。省略可。分類の項を確かめ、版を記録する） |
| `--ann-rmsk FILE` | — | RepeatMasker の表（UCSC の `rmsk.txt`、参照の座標）。`<db>.ann` に入る |
| `--ann-vcf SAMPLE=VCF` | — | サンプルの変異（参照の座標）。複数可 |
| `--ann-bed SAMPLE=BED` | — | サンプルのベンチマーク領域（この外の変異は判定されていない）。複数可 |
| `--insann-lib FASTA` | — | 株の側の挿入配列を分類する反復ライブラリ（Dfam の curated 版から `insann_lib.py` で作る）。指定したときだけ `<db>.insann` を作る。RepeatMasker と minimap2 が PATH に要る |
| `--insann-rm-chunks N` | 0 | RepeatMasker の入力を分ける塊の数。0 は入力の大きさから決める（2 Mbp に 1 塊、`--insann-rm-procs` の 2〜8 倍）。1 は分けない。走っている塊のどれかが終われば次を始める。結果は塊の数に依らない（塊の切れ目は RepeatMasker のバッチの境） |
| `--insann-min-bp N` | 50 | 分類する挿入の最小の長さ |
| `--insann-ref-fasta FASTA` | グラフの参照パス | minimap2 の参照 |

### リード

| 選択肢 | 既定 | 意味 |
|---|---|---|
| `--reads SAMPLE=GAF[,GAF…]` | — | リードのアラインメント。複数可。同じサンプルの GAF が複数あれば、カンマでつなぐか同じサンプル名で繰り返す（1 つのサンプルにまとまる） |
| `--reads-append` | off | `add-reads` で、既存の索引にサンプルを追記する（`--reads` には新しいサンプルだけを書く）。付けない `add-reads` は列挙したサンプルで作り直す。`run` では使えない |
| `--reads-level N` | 9 | リードの実体の zstd 圧縮レベル。上げると容量は減り、構築は遅くなる（閲覧の速さは変わらない） |
| `--reads-keep-tags` | off | GAF のタグを全部残す（既定は表示に使わない `bq:Z` を捨てる） |
| `--reads-chunk-visits N` | 5 億 | 索引の 1 チャンクあたりのノード通過数。下げると構築時のメモリが減り、チャンクの数が増える |
| `--reads-no-names` | off | リード名の列と検索の索引を作らない。表示は変わらず、名前の検索だけができなくなる |
| `--reads-force-mismatch` | off | 取り込み前の検査（GAF のノード名と DB の一致率）が低くても続ける |
| `--read-labels SAMPLE=TSV` | — | リードのラベル（「リード名<TAB>ラベル」の表）。複数可 |

### 工程の制御

| 選択肢 | 意味 |
|---|---|
| `--from STEP` | その工程から後を作り直す（その工程以降の記録を消してから走る） |
| `--redo STEP` | その工程の記録だけを消してから走る（繰り返し可）。工程の鍵に出ない理由で作り直したいとき。その工程の出力が変われば、それに依る工程だけが続けて走り直す |
| `--only STEP` | その工程だけを走らせる（続けて `bundle` も走る） |
| `--force` | 全工程をやり直す |
| `--dry-run` | 走らせるコマンドを表示するだけ |
| `--no-trav` | Linear の索引（`<db>.trav` など）を作らない。遺伝子の工程も作らない |
| `--no-tiled` | 描画用のタイル索引を作らない。無いと閲覧で開けないので、試験の目的以外では付けない |
| `--homol` | レイアウトで近い相同なノードの組 `<db>.homol`（閲覧の Homology の線）を作る。既定は作らない |
| `--homol-rmult X` | `homol` の距離の上限。各層のノードの典型的な間隔の何倍か（既定 300） |
| `--homol-min-score X` | `homol` で残す組の値（−log10 p）の下限（既定 10） |

`STEP` に書ける工程の名前: `distill`、`collapse`、`decompose`、`lod`、`layout`、`emit`、`trav`、`genes`、`gfunc`、`ann`、`annot`、`reads`、`rlabel`、`xdepth`、`tiled`、`cnvar`、`homol`、`nodescale`、`bundle`（[前処理の各工程](pipeline.md)）。

### 表示名と出所

`run`・`add-*`・`relabel` が受け取る。値は `state.json` に残り、`manifest.json` の `label` と `provenance` に入る。工程の鍵には入らないので、変えてもどの工程もやり直しにならない。値に `""` を渡すと消える。

| 選択肢 | 意味 |
|---|---|
| `--label TEXT` | 閲覧側の DB の一覧に出す名前（例 `HPRC v1.0 · Minigraph-Cactus · GRCh38 · 90 haplotypes`）。URL の `db=` はファイル名のまま。無ければ一覧にはファイル名を出す |
| `--source-url URL` | 入力の GFA の入手元（配布元の URL やリリースのページ） |
| `--source-note TEXT` | 入力についての自由な記述（例 `full graph, not clip`） |
| `--source-md5 HEX` | `--source-url` のファイルの md5（または sha256）。配布物を変換して GFA にした（例 GBZ を `vg convert` で）ときは配布物の値を入れ、変換の手順は `--source-note` に書く。prep は計算しない |
| `--variant TEXT` | グラフの種類（例 `full`・`clip`・`d9`） |
| `--builder TEXT` | グラフを作った方法（例 `Minigraph-Cactus`・`PGGB`・`Minigraph`）。指定しなければファイル名から推定する（GFA のヘッダには書かれていない） |
| `--node-scale X` | DB を開いたときのノードの長さの倍率（`manifest.json` の `display.node_scale`。0.1〜6）。指定しなければ `nodescale` 工程が密度から決める。`auto` で測った値に戻す |
| `--credits FILE` | データの出典と引用（JSON）。閲覧側の Sources & citation に出る。prep が分かるもの（入力のグラフ、グラフを作った道具、挿入配列の分類に使った道具とライブラリ）は自動で入り、ファイルの中の同じ `key` の項目で上書きする。新しいファイルを渡すと前のものは丸ごと置き換わる。書式は [出典と引用](db-format.md#出典と引用credits) |

入力の GFA の名前・大きさ・更新時刻は `run` に `--gfa` を渡したときに自動で記録する（中身のハッシュは計算しない）。記録の無い古い DB には `relabel --gfa FILE` で後から入れられる。

`relabel` だけの選択肢: `--gfa FILE`（上記）、`--show`（書き換えずに表示）。

### 名前の付け替え（rename）

```bash
amipa prep rename --out mc-grch38-v1.amipa --name hprc-v1.0-mc-grch38 [--new-out DIR] [--dry-run]
```

`<旧名>.db*`（`.distill` などのディレクトリも）を `<新名>.db*` に、DB のディレクトリを `--new-out`（既定は、今のディレクトリ名が `<旧名>.amipa` なら `<新名>.amipa`、そうでなければ同じ）に付け替え、名前や絶対パスを記録している場所をすべて書き直す。

- 本体の `db_meta`（作ったときのコマンド行と入力）、`.reads` の `read_src.path`（リードの実体の場所）と `read_meta`、`.tiled`・`.trav` などのメタ表
- `state.json`（工程の出力とコマンド行）と `manifest.json`（名前・ファイル名、書き直したファイルの大きさと sha256）
- `.reads` の大きさが変わったときは `.rlabel` の組の確認（`reads_size`）

付け替えた後の `run`・`add-*` は、どの工程もやり直さない（付け替える前の鍵と照合する。付け替えの記録は `state.json` の `renames`）。別の場所へ丸ごとコピーした DB に `rename` を掛けると、記録の中の古い場所も新しい場所に揃う（同じ名前のままなら `--new-out` に今の場所を渡す）。

閲覧サーバが開いている間は使わない。付け替えた後は URL の `db=` が新しいファイル名になるので、配信用のディレクトリにリンクを並べているなら張り直す。`--dry-run` で書き直す表とファイルの一覧だけを表示する。

### 資源と一時領域

| 選択肢 | 既定 | 意味 |
|---|---|---|
| `--threads N` | 見えている CPU 数 | 並列度。バブル分解とレイアウトに効く。階層を組む工程は再現性のため常に 1 |
| `--par-workers N` | 0 | lod の hap 重みと emit のリボンの走査の子の数をまとめて（0 = lod は min(--threads, 4)、emit は min(--threads, 8)） |
| `--hapw-workers N`・`--ribbon-workers N`・`--cascade-workers N`・`--trav-workers N`・`--genes-readers N`・`--insann-rm-procs N` | 0（各工程の既定） | 工程ごとの子・スレッドの数。出力は変わらず、工程の鍵にも入らない。1 本のジョブで全工程を流すとき、いちばん大きい工程の仮想メモリがジョブの上限（AGE の s_vmem×スロット）に収まるよう、短い工程の並列を絞る。genes 工程の注釈ファイルを読む子の既定は `--threads` で、ジョブの仮想メモリの上限の 6 割（1 本 15 GB、`AMIPA_GENES_READER_VMEM_GB`）、上限が無ければ使えるメモリの 8 割（1 本 10 GB、`AMIPA_GENES_READER_RSS_GB`）に収まる本数まで減らす |
| `--tmp DIR` | 環境変数 `AMIPA_TMP`、無ければ `$TMPDIR` → `/tmp` → `<out>/work/tmp` のうち空きが足りる最初のもの | DB の本体を組む一時領域。ノードローカルの速いディスクが望ましい。出力と別のファイルシステムで空きが足りれば、genes 工程は `.genes` もここで作って読み、最後に 1 回だけ出力へコピーする |
| `--spill DIR` | 環境変数 `AMIPA_SPILL`、無ければ `--tmp` と同じ | リボンなどをディスクに逃がす場所。順次書きなので共有ファイルシステムでもよいが、必要量が DB より桁違いに大きいことがある |
| `--mem-gib N` | 使えるメモリの 60% | レイアウトのメモリ予算 |
| `--ribbon-disk` | off | リボンの計算をディスクに逃がし、メモリをノード数に比例する程度に抑える（大きいグラフ向け） |
| `--hash-limit-gb N` | 2 | `manifest.json` に sha256 を記録するファイルの大きさの上限。これより大きいファイルは省く |

### バブル分解と階層

| 選択肢 | 既定 | 意味 |
|---|---|---|
| `--decomposer {bubblefinder,billi}` | 環境変数 `AMIPA_DECOMPOSER`、無ければ `bubblefinder` | バブル（分岐して再び合流する部分）を見つけるツール。違いは [前処理の各工程](pipeline.md#バブルを見つける) |
| `--bubblefinder PATH` | 環境変数 `AMIPA_BUBBLEFINDER`、無ければ PATH 上の `BubbleFinder` | BubbleFinder の実行ファイル |
| `--billi PATH` | 環境変数 `AMIPA_BILLI`、無ければ PATH 上の `billi` | Billi の実行ファイル（配布イメージには入っていない） |
| `--flood {through,legacy}` | `through` | 階層を組む工程で、バブルの内部のノードを割り当てる方法。`legacy` は以前の動作（内側のバブルより先にある外側のバブルの内部を割り当て損ねる）で、以前の DB を再現するときだけ使う |
| `--min-comp N` | 1000 | これよりノードの少ない連結成分は、階層とレイアウトで小片としてまとめて扱う |

分解器を変えると、バブル分解の工程から後が作り直しになる。どの分解器で作ったかは `manifest.json` の `lod` に記録される。

### レイアウトの調整

通常は既定のままでよい。

| 選択肢 | 既定 | 意味 |
|---|---|---|
| `--layout-init {pmds,path,random}` | `pmds` | 初期配置。`pmds` は PivotMDS、`path` はパスの中の位置で 1 次元に並べる |
| `--epochs N` | 30 | 配置の反復回数 |
| `--seed N` | 1 | 乱数の種 |
| `--pivots N` | 400 | レイアウトの基準点の数（成分ごと）。`--mem-gib` に入らない成分では、入る数まで減る。減った分は、球を複数の大きさにして補う |
| `--ball-coverage K` | 170 | 球（近くのノードだけを拘束する基準点）の数。1 つのノードを覆う球の平均の数で指定する。0 で球を使わない |
| `--ball-levels N` | 0 | 球の大きさの段数。0 は自動（基準点が全部置けた成分は 1 段、減った成分は減った分を埋める段数）。1 は常に 1 段 |
| `--ball-level-ratio X` | 4 | 段ごとの球の半径の比 |
| `--ball-level-coverage K` | 42 | 2 段目以降の球の数（1 つのノードを覆う数） |
| `--ball-mem-gib N` | 8 | 球に使うメモリの上限（成分ごと）。0 で無制限。上限に掛かると球が減り、実際の数がログに出る |
| `--ball-mem-frac F` | 0.4 | 基準点が `--mem-gib` で減った成分では、球の上限を `--mem-gib` のこの割合まで上げる |
| `--layout-edge-len {off,pathmed,framemed,both}` | `off` | 辺の目標の長さの決め方。`pathmed` は辺の両端の間の、パスに沿った距離の中央値にする（近道の辺で遠い領域が重なるのを防ぐ）。`framemed` は一意に通るノードの対の間で同じことをする。`both` は両方 |
| `--layout-edge-len-cap X` | 1000 | `pathmed` の目標の長さの上限 |
| `--layout-edge-len-frame-cap X` | 100000 | `framemed`・`both` の目標の長さの上限 |
| `--layout-path-only` | off | パスに沿った距離だけで配置する |
| `--layout-path-term {hop,bp}` | `hop` | `--layout-path-only` の距離の尺度（ステップ数か塩基数） |
| `--layout-path-pairs N` | 0 | `--layout-path-only` で 1 回の反復あたりに使う対の数（0 で成分内のステップ数） |
| `--layout-node-coord TSV` | — | ノードごとの座標（bp）の表。配置の距離をこの座標の差にする（実験的） |
| `--layout-coord-circular L` | 0 | `--layout-node-coord` の座標が環状なら、その長さ（bp） |
| `--layout-coord-smooth λ` | 1 | `--layout-node-coord` の座標を、隣り合うノードと整合するよう平滑化する強さ（0 で無効） |
| `--layout-coord-gap-min BP` | 20000 | `--layout-node-coord` で、座標の差を目標の長さに使う辺の最小の隙間 |

### その他

| 選択肢 | 既定 | 意味 |
|---|---|---|
| `--python PATH` | `amipa prep` を起動した Python | 各工程を走らせる Python |
| `--template FILE` | 同梱の空のテンプレート（環境変数 `AMIPA_TEMPLATE_DB` で変更可） | DB の表の定義を供給する空の DB |
| `--json` | off | `plan` の出力を JSON にする |
