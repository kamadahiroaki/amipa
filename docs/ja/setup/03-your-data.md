# 自分のデータを準備する

[English](../../en/setup/03-your-data.md)

入力ごとの条件と、合わないときに何が起きるか、どう直すかをまとめる。先に [最初の DB を作る（chrY）](02-first-db.md) を一度通しておくと、どこで問題が起きたかを切り分けやすい。

基本の形は次の 1 行で、注釈やリードは同じコマンドに足していく。

```bash
amipa prep run --gfa graph.gfa.gz --out graph.amipa --threads 16
```

コンテナから呼ぶときは `docker run ... ghcr.io/kamadahiroaki/amipa-prep prep run ...` か `apptainer exec --cleanenv ... amipa-prep.sif amipa prep run ...` の形にする（[導入](01-install.md)）。選択肢の一覧は [コマンドと選択肢](../reference/cli.md) にある。

## グラフ（GFA）

| 条件 | 合わないとどうなるか |
|---|---|
| GFA 1.0 / 1.1（S・L・P・W 行） | 他の行は読み飛ばす |
| `.gz`・`.zst` で圧縮したままでよい | 伸長しておく必要はない |
| 重なりの無い（blunt な）グラフ。L 行の CIGAR が `0M` か `*` | 重なりのある L 行が 1 本でもあると、最初の工程で「重なりのある L 行が N 本ある」と例を示して止まる |
| パス（P・W 行）は無くてもよい | 無いと Linear（画面下の、株ごとの行で並びを比べるパネル）・遺伝子・参照の注釈の工程を飛ばし、グラフの表示だけの DB になる |
| セグメント id は整数でなくてよい | 下記「セグメント名」 |

重なりを無視して通すと、パスの塩基列が継ぎ目ごとに重なりの分だけ重複してしまうので、重なりのあるグラフは受け付けない。Bifrost・Cuttlefish・BCALM などの de Bruijn グラフは、重なりを除いた GFA に変換してから渡す。

minigraph の rGFA が持つ `SN`/`SO` タグ（参照の座標）は使わない。パスの無い rGFA では、参照座標・注釈は付かない。

### パス名の形

パス名から「サンプル（株）」「ハプロタイプ」「コンティグ」を読み取る。サンプル名は参照の選択、`--gff-dir` のファイル名、画面の株の行に使い、コンティグ名は GFF の seqid の照合と座標の表示に使う。

| パス名の例 | 読み方 |
|---|---|
| `HG002#1#chr20` | PanSN（`sample#hap#contig`）。W 行もこの形に直して読む |
| `HG00438#2#MT#0` | PanSN の 4 項目目（位相ブロックの番号）。番号は捨てて `HG00438#2#MT` と同じに扱う |
| `GRCh38#chr20` | 2 項目（`sample#contig`）。ハプロタイプ無し |
| `GRCh38.chr1` | `#` の無い参照の略記（全ゲノムの Minigraph-Cactus グラフ）。`.` の後が `chr` で始まるときだけ `.` で切る。`NC_000913.3` のような版番号付きの名前は切らない |
| `CHM13#chrM[0-15992]` | 末尾の部分範囲 `[a-b]`・`[a:b]` は捨てる |
| `CASBIT01`、`Reference:1_Sequence:1` | 区切りが無い名前は、名前そのものをサンプルとコンティグの両方として扱う |

### セグメント名

セグメント id は整数でなくてよい（minigraph の `s1`、hifiasm・verkko の `utg000001l` など）。整数でない id が 1 つでもあれば、前処理は S 行の順に内部の番号を振り、元の名前を `<db>.segnames` に残す。画面のノード名、ノードの検索、GFA・BED の書き出しは、どちらの場合も元のグラフの名前を使う。リードの GAF も元の名前のまま渡せばよい（取り込むときに内部の番号へ書き換える）。

ただし、自明なバブルの畳み込み（`--collapse`、下記）は整数でない id のグラフには使えない。

## 参照の決まり方

参照座標の表示、座標での移動、Linear の向きと染色体の順、`--band`・`--gene`・`--ann-*` の写し先には、1 本の参照（パス名のサンプル）を使う。既定では次の順に、最初に見つかったものを使う。サンプル名の大小は区別しない（`grch38` と `GRCh38` は同じ）。

1. `--ref-key` で指定したサンプル
2. GFA ヘッダの `RS:Z` タグ（Minigraph-Cactus が参照のサンプルを書く）。`RS:Z:CHM13 GRCh38` のように複数あれば、その中で GRCh38、CHM13、先に書かれたもの、の順
3. `GRCh38`、次に `CHM13`
4. 先頭のパスのサンプル

選んだ参照とその理由は各工程のログに 1 行出る。

```
[amipa ..:..:..] 参照: GRCh38（GFA ヘッダの RS:Z（CHM13 GRCh38）のうち GRCh38）
```

`--ref-key` に当たるパスが無いときは、上の規則で選び直し、その旨をログに書いて続ける。参照座標や座標での移動が画面に出ないときは、まずこの行を見て、意図と違えば、同じ `run` に `--ref-key` でサンプル名を付けて流し直す。参照を使う工程から後だけが走り直す（[途中から再開する](04-large-graphs.md#途中から再開する)）。

## 遺伝子（GFF・GTF）

遺伝子の入れ方は 2 通りある。

| 選択肢 | 入れるもの | 画面での出方 |
|---|---|---|
| `--gff-dir <ディレクトリ>` | 株ごと、またはハプロタイプごとの GFF3・GTF | Linear の各ハプロタイプの行の下に、そのハプロタイプの遺伝子。注釈の無いハプロタイプには、参照の遺伝子をそのハプロタイプが通るノードに対応付けたもの（写し） |
| `--gene <ファイル>` | 参照 1 本の GTF・GFF3 | グラフの上の遺伝子の塗りと名前、遺伝子名での移動 |

両方渡してよい。

### 株ごとの GFF（`--gff-dir`）

```bash
amipa prep run --gfa graph.gfa --out graph.amipa --threads 16 --gff-dir gff/
```

ディレクトリの中のファイル名は、パス名のサンプル（`#` の前）に拡張子 `.gff`・`.gff3`・`.gtf` を付けたもの。`.gz`・`.zst` で圧縮したままでよい。

| パス名 | 探すファイル（どれか 1 つ） |
|---|---|
| `GRCh38#chr20` | `GRCh38.gff3.gz`、`GRCh38.gtf` など |
| `GCF_000148365.1#1#NC_017631.1` | `GCF_000148365.1.gff` など |
| `CASBIT01`（`#` 無し） | `CASBIT01.gff` など |
| `HG00438#1#JAHBCB010000023.1` | `HG00438.1.gff3.gz`（このハプロタイプだけ）か `HG00438.gff3.gz`（このサンプルの全ハプロタイプ） |

ファイルはハプロタイプごとでもよい。サンプルの後にハプロタイプの番号を付けて `<サンプル>.<hap>.gff3.gz` とする。拡張子の前に `.` 区切りの語がさらに付いていてもよいので、HPRC の `HG00438.1.hg38.gff3.gz`・`CHM13.hg38.gff3.gz` は名前を変えずに使える。ハプロタイプのファイルはそのハプロタイプだけに使い、サンプルのファイル（`<サンプル>.gff3.gz` か `<サンプル>.<語>.gff3.gz`）は、そのサンプルのうち自分のファイルが無いハプロタイプに使う。遺伝子はサンプル・ハプロタイプ・seqid の組で照合するので、両方のハプロタイプが同じコンティグ名（`HG002#1#chr1` と `HG002#2#chr1`）でもよい。

同じハプロタイプに当てはまるファイルが 2 つ以上ある（例えば `HG00438.1.hg38.gff3.gz` と `HG00438.1.chm13.gff3.gz`）と、それらを並べて止まる。`--gff-index-ref hg38`（ファイル名に `hg38` の語を含むものを使う）か、索引ファイル（下）で選ぶ。

GFF の seqid（第 1 列）は、パス名のコンティグと一致している必要がある（`GRCh38#chr20` なら `chr20`、`HG00438#2#MT#0` なら `MT`）。

| 状況 | 何が起きるか |
|---|---|
| どのサンプルのファイルも見つからない | 期待したファイル名を表示して止まる。表示された名前に合わせる |
| 一部のサンプル・ハプロタイプだけファイルが無い | ログに名前を出して続ける。そのハプロタイプには、参照の遺伝子を、ノードの共有を手掛かりに、そのハプロタイプが通るノードに対応付ける（参照に注釈が無ければ、注釈のある全パスから） |
| seqid がパス名のコンティグと違う（例: GFF は `NC_001133.9`、パスは `S288C#0#chrI`） | 同じ置き場に `<サンプル>.chromAlias.txt`（1 行に同じ配列の別名をタブ区切りで並べた表。UCSC の `*.chromAlias.txt`・NCBI の `*_assembly_report.txt` をそのまま置ける）があれば、行の中にパス名のコンティグがあるとき他の名前をそれに読み替える。GFF は書き換えない。表の名前とパス名が `chr` の有無や先頭の 0 だけ違うとき（表の `1` とパスの `chr01`）も、その名前が表の 1 行にしか出なければ同じとみなす。表が無ければその株の遺伝子は 0 件になり、ログに「グラフの seqid の行が 1 行も無い」と出る |
| パスがコンティグの一部しか覆わない（minigraph-cactus の clip 版は端を切り落とす） | 開始がパスの覆う範囲の外にある行は捨てる（ログに件数が出る） |
| GFF にグラフに無い seqid の行がある | 読まずに飛ばす。全ゲノムの注釈を染色体 1 本のグラフにそのまま渡してよい（メモリもグラフにある行の分だけで済む） |
| GTF に gene 行が無い（UCSC の `ncbiRefSeq.gtf`・`refGene.gtf` など。transcript・exon・CDS だけ） | 同じ gene_id の転写産物の範囲から gene を補う |
| パスの無いグラフ、または `--no-trav` | 遺伝子の工程を飛ばす（ログに理由が出る） |

入力の GFF は、グラフにある seqid の行と `#` の行を 1 行も落とさずに DB に残る（[DB の形式](../reference/db-format.md#遺伝子)）。

### 索引ファイル（`--gff-index`）

Human Pangenome Reference Consortium（HPRC）の遺伝子注釈のように、ハプロタイプごとのファイルの一覧（索引）が付いて配られるものは、その索引をそのまま渡せる。

```bash
amipa prep run --gfa graph.gfa --out graph.amipa --threads 16 \
    --gff-dir gff/ --gff-index gff/Year1_assemblies_v2_genbank_CAT_genes.index --gff-index-ref hg38
```

索引はタブ区切りでもカンマ区切りでもよい。列は見出しの名前で探す。

| 列 | 見出しの名前 | 値 |
|---|---|---|
| サンプル | `sample`、`sample_id` | パス名のサンプル |
| ハプロタイプ | `haplotype`、`hap` | `1`・`2`・`paternal`・`maternal`・`pat`・`mat`。`-` か空はそのサンプルの全ハプロタイプ |
| 参照（任意） | `reference`、`ref` | `--gff-index-ref` で 1 組のファイルに絞るのに使う |
| ファイル | `file_location`、`location`、`path`、`file` | URL（`s3://…`、`https://…`）かパス |

ファイルはファイル名で `--gff-dir` の中から探し、無ければ索引ファイルと同じディレクトリから探す。先にダウンロードし、名前は変えずに置く。見つからない行はログに並べ、そのハプロタイプには参照から写す。グラフに無いサンプルの行は使わない。索引に参照が 2 種類以上あって `--gff-index-ref` が無いと、それらを並べて止まる。索引の行は `--gff-dir` の中で名前から見つけたファイルより優先する。参照の注釈（例えば `GRCh38.gff3.gz`）は `--gff-dir` に置き、ハプロタイプのファイルは索引から読む、という使い方ができる。

### すべてのハプロタイプに注釈があるとき

ハプロタイプに自分の注釈があれば、Linear にはその注釈を出し、写したものは作らない。gene 行に `source_gene` 属性（HPRC の CAT 注釈が書く、移した元の GENCODE の遺伝子）があり、その遺伝子が参照の注釈にあれば、両者を結び付ける。版番号は無視する（`ENSG00000181404.17` は `ENSG00000181404.14` に当たる）。結び付いた遺伝子は、写した遺伝子と同じく Linear で参照の遺伝子とまとめて扱い、有無・コピー数・機能喪失の目安を参照の遺伝子と比べる。遺伝子の説明（マウスを重ねて出る表示）では、写したものには写したと書き、ハプロタイプ自身の注釈には何も付けない。

写しを作るのは注釈ファイルの無いハプロタイプだけで、写す元は参照（参照に注釈ファイルが無ければ、注釈のある全パス）。

多くのハプロタイプに移された注釈は、転写産物の属性をエキソン・CDS の行ごとに繰り返している。DB を小さく保つ選択肢が 2 つある。

| 選択肢 | 効果 |
|---|---|
| `--gff-attrs compact` | 親のある行から、親と同じ属性を落とす（転写産物の選択に使う `tag`・`transcript_type` などは残す）。HPRC の CAT 注釈、chr20–22 で 1 ハプロタイプの属性が 190 MB から 45 MB になる。DB から書き出した GFF は、その行が入力と違う |
| `--gff-skip-types intron,start_codon,stop_codon` | これらの型の行を読まない |

### 参照の遺伝子（`--gene`）

`--gene` には GTF（GENCODE など）か GFF3（Ensembl・NCBI・SGD など）を渡す。座標は参照（[上の規則](#参照の決まり方)で選んだもの）の座標で、seqid は参照のコンティグ名（`GRCh38#chr20` なら `chr20`）と一致している必要がある。一致する gene 行が 1 つも無いと、参照のコンティグ名の例を示して止まる。

`--gene` は gene 行（GFF3 では gene・pseudogene）を必要とする。gene 行の無い UCSC の GTF は `--gff-dir` で渡す。

アノテーションは生のファイルをそのまま渡してよい。別のツールでグラフへ写しておく必要はなく、AMIPA が参照のパスをたどってノードに写す。

## 参照の注釈

参照の座標で書かれた注釈を重ねる。どれも参照のパスをたどって写すので、パスの無いグラフでは飛ばす（ログに出る）。

```bash
amipa prep run --gfa graph.gfa --out graph.amipa --threads 16 \
    --band   cytoBand.txt.gz \
    --gene   gencode.gtf.gz \
    --region regions.bed --region-ref chm13 \
    --ann-rmsk rmsk.txt.gz \
    --ann-vcf HG002=HG002.vcf.gz --ann-bed HG002=HG002.bed
```

| 選択肢 | 形式 | 座標 | 画面での出方 |
|---|---|---|---|
| `--band` | UCSC の cytoBand 形式 | 参照 | グラフの塗りと名前 |
| `--gene` | GTF・GFF3（上記） | 参照 | グラフの塗りと名前、遺伝子名での移動 |
| `--region` | BED（セントロメアなどの領域） | `--region-ref` のサンプル（既定 `chm13`） | グラフの塗りと名前 |
| `--ann-rmsk` | UCSC の `rmsk.txt`（RepeatMasker） | 参照 | Linear の見出しの反復 |
| `--ann-vcf SAMPLE=VCF` | VCF（GIAB のベンチマークなど）。複数可 | 参照 | Linear の見出しのサンプルの変異 |
| `--ann-bed SAMPLE=BED` | BED（ベンチマーク領域。この外の変異は判定されていない）。複数可 | 参照 | Linear の見出し |

どれも `.gz`・`.zst` のままでよい。参照が GRCh38 でないときは、`--band` もその参照の座標で読む。`--ann-*` の行のうち、グラフの参照のパスに無いコンティグの行は読み飛ばす。

`--band`・`--gene`・`--region` が付かないと思ったら、パスのあるグラフか、seqid と参照のコンティグ名が一致しているかを確かめる。

## 株の側の挿入配列の分類（任意）

Linear の行で、参照に無い配列を持つ区間（挿入。参照の一部を置き換えるものも含む）と、参照だけにある配列に、反復の種類と「参照のどこの写しか」の札を付ける。分類は前処理の中で手元の計算機で行い、外部のサービスには何も送らない。既定では作らない。

使う道具と資源:

- RepeatMasker（rmblast）と、Dfam の curated 版（`Dfam_curatedonly.embl.gz`、CC0 1.0）から作った反復ライブラリ。RepBase は使わない（使用許諾が要るため）。
- minimap2（`-x asm20`）。参照はグラフの参照のパスを綴ったもの（`--insann-ref-fasta` で別の FASTA も使える）。

Apptainer の定義（`docker/amipa-prep.def`）で焼いたイメージには、RepeatMasker 4.1.6（rmblast・TRF）と minimap2、Dfam 3.8 の curated 版（`/opt/dfam/Dfam_curatedonly.embl.gz`）が入っている（famdb の区画は入れていない）。Docker のイメージ（`Dockerfile.prep`）には入っていないので、そのときは両方を PATH に用意する（`AMIPA_REPEATMASKER`・`AMIPA_MINIMAP2` で場所も指定できる）。ライブラリは種の系統で絞って作る:

```bash
curl -O https://www.dfam.org/releases/Dfam_3.8/families/Dfam_curatedonly.embl.gz
python3 prep/amipa_prep/insann_lib.py --embl Dfam_curatedonly.embl.gz \
    --lineage "root;cellular organisms;Eukaryota;...;Homo;Homo sapiens" --out dfam_human.fa
amipa prep run --out graph.amipa --only insann --insann-lib dfam_human.fa --threads 32
```

`--lineage` は対象の種の祖先の名前を `;` で並べたもの（RepeatMasker に同梱の `famdb.py lineage -a -f semicolon '<種>'` の出力をそのまま渡せる。`--lineage-famdb '<種>'` でも引ける）。その祖先に付いた Dfam の家族だけを残す。ライブラリの出典（版・md5・家族の数・系統）は `dfam_human.fa.json` に残り、DB の出典の表に写る。

ヒト以外では curated 版の家族が少ないことがある（Dfam 3.8 の curated 版でキイロショウジョウバエの系統に付くのは 213 家族）。そのときは Dfam の配布（https://www.dfam.org/releases/Dfam_3.8/families/FamDB/）からその生物の群を含む famdb の区画を取り、RepeatMasker に同梱の `famdb.py` で FASTA に抜いて `--insann-lib` に渡す（例 `famdb.py -i <famdb の置き場> families -f fasta_name -ad --include-class-in-name Diptera > diptera.fa`）。区画は数 GB〜数十 GB あるので、必要な群の区画だけを取る。Dfam は真核生物の反復だけを持つので、細菌などでは家族が 0 になる。そのときは RepeatMasker を飛ばし、minimap2 の写し（参照の写し・直列重複・写しなし）だけで札を付ける。

| 選択肢 | 既定 | 意味 |
|---|---|---|
| `--insann-lib FASTA` | — | 反復ライブラリ。指定したときだけ `<db>.insann` を作る |
| `--insann-min-bp N` | 50 | 分類する挿入の最小の長さ |
| `--insann-ref-fasta FASTA` | グラフの参照パス | minimap2 の参照。染色体名はパス名のコンティグと同じにする |

挿入の決め方: 参照以外のパス（冗長として除いたコンティグを除く）で、参照のパスが通らないノードの連なりのうち、前後が参照の通るノードで、長さが `--insann-min-bp` 以上のもの。参照のパスでは、参照以外のパスが通る回数が参照以外の株の数の 1 割以下のノードの連なり（参照だけの配列）。同じノードの並びは 1 つのアレルとして 1 回だけ分類する。

札の付け方（アレルごと）:

| 札 | 条件 |
|---|---|
| 反復の名前と一致率（例 `L1HS 98%`） | RepeatMasker の 1 つの家族がアレルの半分以上を覆う。一致率は 100 − 分岐度（RepeatMasker の perc div） |
| `chr9:40.30M の写し` | minimap2 で参照の自分以外の場所に、長さの 8 割以上・一致 9 割以上で当たる |
| `隣の直列重複` | 上の当たりが挿入の位置のすぐ隣 |
| `参照に N か所の写し` | 上の条件の当たりが 4 か所以上 |
| `参照に写しなし` | 200 bp 以上で、上のどれにも当たらない |
| 札なし | 200 bp 未満で当たりが無い（minimap2 が短い配列に当たりを出しにくいため、写しが無いとは言わない） |

## 遺伝子の正式名と機能の分類（任意）

Linear の Genes の一覧に、遺伝子ごとの正式名（例 MAPT → microtubule associated protein tau）と、大まかな機能の分類（嗅覚受容体、免疫、転写調節など十数個）の列を足す。GENCODE などの GFF には遺伝子の説明の欄が無く、そのままでは遺伝子記号しか出ないため。前処理の中で手元のファイルだけを使い、外部のサービスには何も問い合わせない。既定では作らない。

使う資源（どれも前もって手元に取っておく）:

| ファイル | 中身 | 入手元 | ライセンス |
|---|---|---|---|
| `gene_info` | NCBI Gene の遺伝子の記号・正式名・別名・外部の id | https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/ （生物ごと）または https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene_info.gz （全生物） | パブリックドメイン（NCBI） |
| `gene2go` | NCBI Gene の遺伝子ごとの GO の注釈（全生物、約 1.4 GB） | https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2go.gz | CC BY 4.0（GO の注釈） |
| `go-basic.obo` | GO の項と親子関係 | https://current.geneontology.org/ontology/go-basic.obo | CC BY 4.0 |
| `goslim_generic.obo`（省略可） | GO slim generic（分類の項の確かめと版の記録） | https://current.geneontology.org/ontology/subsets/goslim_generic.obo | CC BY 4.0 |

```bash
curl -O https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz
curl -O https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2go.gz
curl -O https://current.geneontology.org/ontology/go-basic.obo
curl -O https://current.geneontology.org/ontology/subsets/goslim_generic.obo
amipa prep upgrade --out graph.amipa --only gfunc --gene-func-taxon 9606 \
    --gene-info Homo_sapiens.gene_info.gz --gene2go gene2go.gz --go-obo go-basic.obo --goslim goslim_generic.obo
```

`run` に同じ選択肢を渡せば、`genes` の工程の後に `gfunc` の工程として作る。生物は `--gene-func-taxon`（NCBI Taxonomy の id。ヒト 9606、キイロショウジョウバエ 7227、大腸菌 K-12 MG1655 511145 など）で与える。染色体名などから推測はしない。`gene_info` は全生物のものでも生物ごとのものでもよく、`--gene-func-taxon` の行だけを使う。`--gene2go` を省くと正式名だけを付ける。

参照の注釈の遺伝子（株の注釈を写したものではない元の遺伝子）を、次の順で NCBI Gene の遺伝子に対応付ける。最初に 1 つに決まったものを使い、2 つ以上に当たる記号・別名は使わない。

1. GFF の `Dbxref` の `GeneID:`（RefSeq の GFF）
2. HGNC の id（GENCODE の `hgnc_id`）
3. 外部の遺伝子 id（`gene_id`・`ID`。版番号を除く）を `gene_info` の外部の id（Ensembl・FlyBase など）と
4. `locus_tag`
5. 遺伝子記号（`Name`・`gene_name`・`gene`）を `gene_info` の記号と（大文字小文字を区別）
6. 遺伝子記号を `gene_info` の別名と

対応の数と割合は `<db>.gfunc` の `meta.stats` に残り、工程のログにも出る。HPRC v2.0（GENCODE v38 の注釈と、株ごとの CAT の注釈）では、タンパク質をコードする参照の遺伝子の 97% が対応した。株の注釈にだけある新しい遺伝子（`unknown_likely_coding` など）は NCBI Gene に無いので、正式名も分類も付かない。

機能の分類は、遺伝子の GO の注釈（`NOT` の付いたものは使わない）の項から GO の親子関係（is_a・part_of・regulates）をたどり、下の表の項に行き着くかで決める。1 つの遺伝子が複数の分類に入りうる。一覧に出すのは 1 つで、Olfactory receptor に当たればそれ、ほかは当たる GO の項の数がいちばん多い分類（同数なら表の上）。どれにも当たらない GO の注釈だけの遺伝子は Other、GO の注釈の無い遺伝子は分類なし。

| 分類 | GO の項（* は GO slim generic に無い項） |
|---|---|
| Olfactory receptor | olfactory receptor activity* |
| Immune / defense | immune system process、defense response to other organism、inflammatory response、antigen binding* |
| Transcription regulator | transcription regulator activity、regulation of DNA-templated transcription、general transcription initiation factor activity |
| Chromatin / DNA | chromatin organization、histone binding、DNA replication、DNA repair、DNA recombination、catalytic activity, acting on DNA、telomere organization |
| RNA processing / translation | mRNA metabolic process、tRNA metabolic process、snRNA metabolic process、ribosome biogenesis、cytoplasmic translation、translation regulator activity、catalytic activity, acting on RNA、mitochondrial gene expression |
| Cell cycle / division | mitotic cell cycle、chromosome segregation、meiotic nuclear division、mitotic nuclear division、cytokinesis |
| Signaling / receptor | molecular transducer activity、receptor ligand activity、signaling |
| Transport / channel | transporter activity、transmembrane transport、vesicle-mediated transport、intracellular protein transport、nucleocytoplasmic transport、molecular carrier activity |
| Enzyme / metabolism | catalytic activity、carbohydrate・lipid・amino acid の metabolic process、generation of precursor metabolites and energy、nucleobase-containing small molecule metabolic process |
| Cytoskeleton / adhesion | cytoskeleton organization、structural molecule activity、cytoskeletal protein binding、cell adhesion、cell adhesion mediator activity、extracellular matrix organization、cell junction organization、cytoskeletal motor activity |
| Nervous system | nervous system process |
| Development | anatomical structure development、cell differentiation、reproductive process |
| Protein folding / turnover | protein folding、protein catabolic process、protein maturation、protein folding chaperone、autophagy |
| Other | 上のどれにも当たらない GO の注釈だけ |

表の項は GO slim generic（GO の注釈を大まかに分けるための GO 自身の部分集合）から、人が見て機能の違いが分かる大きさのものを選んで束ねた。GO slim generic に無い項は 2 つだけで、ヒトで数百ある嗅覚受容体と、免疫グロブリン・T 細胞受容体の断片をそれぞれ 1 群にするために足した。並び（同数のときの優先）は、狭く特徴のはっきりした分類を上に、広い分類（Enzyme / metabolism など）を下にした。嗅覚受容体を数によらず優先するのは、注釈の項が少なく、他の分類の項に数で負けやすいため。

## リード（GAF）とラベル

### リード

```bash
amipa prep run --gfa graph.gfa --out graph.amipa --threads 16 \
    --reads HG002=HG002.gaf.gz --reads HG003=HG003.gaf.gz
```

`--reads` は `サンプル名=GAF` の形で、何回でも書ける。GAF の中のノード ID（path の列）が、DB を作った GFA のセグメントと一致している必要がある（`vg giraffe --named-coordinates` の出力など）。アラインメントに使ったグラフと DB の元のグラフは同じものにする。

| 状況 | 何が起きるか |
|---|---|
| ノード ID が DB と一致しない | 取り込みの最初に先頭 1 万行で一致率を調べ、低ければその場で失敗する。原因と対処が表示される。黙って捨てて完走することはない |
| 承知の上で続けたい | `--reads-force-mismatch` |
| セグメント id が整数でないグラフ | GAF も元の名前のまま渡す |

リードの実体は `graph.amipa/reads/<サンプル>.gaf.zst` に詰め替えて置く。1 行ずつ取り出せるように zstd の独立した塊に刻んであり、`zstd -d` で普通に伸長できる。このとき、表示に使わないタグは保存しない。既定では塩基クオリティ `bq:Z` を落としており、HiFi の GAF ではこれだけで 7 割が消える。

| 選択肢 | 意味 |
|---|---|
| `--reads-keep-tags` | タグを全部残す |
| `--reads-level 12`〜`19` | 容量を詰める（構築は遅くなるが、閲覧の速さは変わらない。既定 9） |
| `--reads-no-names` | リード名で検索する索引を作らない。表示は変わらず、名前検索だけができなくなる。数十億本のショートリードでは名前の索引だけで数百 GB になるので、ショートリードのコホートで使う |
| `--reads-chunk-visits` | 索引を作るときのメモリを下げる（下記） |

リードの索引はチャンク単位で作るので、構築時のメモリはリードの本数によらず一定に収まる（全ゲノムとトリオの HiFi でピーク 17 GB）。`--reads-chunk-visits` を下げるとさらに減る。

あとからサンプルを足すときは、既存の索引に追記できる。

```bash
amipa prep add-reads --out graph.amipa --reads-append --reads HG005=HG005.gaf.gz
```

`--reads-append` は既存の索引と実体に触れずにサンプルを足す。付けない `add-reads` は、列挙したサンプルだけで索引を作り直す。`add-reads` はタイル索引（線の太さにリードの本数を使う）も作り直す。Linear のリードの深さ（`<db>.xdepth`）も更新するときは、続けて `amipa prep run --out graph.amipa --only xdepth` を流す。

### リードのラベル

トリオの子のリードを父由来・母由来に分けるなど、サンプルの中のリードを群に分けて並べたいときに使う。

```bash
amipa prep add-read-labels --out graph.amipa --read-labels HG002=HG002.labels.tsv
```

表は 1 行 1 リードで「リード名<TAB>ラベル」。3 列目以降と `#` で始まる行は無視する。リード名は GAF の 1 列目と同じ書き方にする。

ラベルの決め方はこの工程の外で行う。たとえば trio binning（`yak triobin` の出力の 1・2 列目）や、`whatshap haplotag --output-haplotag-list` の出力を変換して使う。結果は `<db>.rlabel` に入り、アラインメントとタイル索引は作り直さない（ラベルを差し替えるときはこの工程だけを流し直す）。画面では、Linear の Bases レベルでリードがサンプルの中でラベルごとにまとまって並ぶ（「HG002 · pat」「HG002 · mat」など）。`run` に `--read-labels` を付けても同じ工程が走る。

リードを作り直した後は、ラベルも流し直す（古いラベルは閲覧側で使われなくなる）。

## あとから足す

DB を作り直さずに足せる。

```bash
amipa prep add-annot --out graph.amipa --gene gencode.gtf.gz        # --band / --gene / --region
amipa prep add-reads --out graph.amipa --reads HG002=HG002.gaf.gz
amipa prep add-read-labels --out graph.amipa --read-labels HG002=HG002.labels.tsv
amipa prep run --out graph.amipa --only genes --gff-dir gff/        # 株ごとの遺伝子
amipa prep run --out graph.amipa --only genes --gff-dir gff/ --gff-index gff/index.tsv --gff-index-ref hg38   # 索引からハプロタイプごとの遺伝子
amipa prep upgrade --out graph.amipa --only gfunc --gene-func-taxon 9606 --gene-info Homo_sapiens.gene_info.gz \
    --gene2go gene2go.gz --go-obo go-basic.obo                      # 遺伝子の正式名と機能の分類
amipa prep run --out graph.amipa --only ann --ann-rmsk rmsk.txt.gz  # 参照の注釈
amipa prep run --out graph.amipa --only trav                        # Linear の索引
amipa prep run --out graph.amipa --only xdepth                      # リードの深さ
amipa prep add-tiled --out graph.amipa                              # タイル索引を作り直す
```

## 細かい変異の多いグラフ（`--collapse`）

SNP のような 1 塩基の分岐が連なる部分（自明なバブルの連鎖）を 1 つのノードに畳んでから DB を作る。ノードが 4〜6 倍減り、細かい分岐が画面の場所を取らなくなる。畳み込みは元に戻せる形で記録し、アレルの差分と元のノードとの対応は `<db>.collapse` に入る。整数でないセグメント id のグラフでは使えない。
