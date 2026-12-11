# 例: ヒト chrY で一通り試す

[English](README.md)

まずこれを通す。全ゲノムは 11 時間かかるが、chrY なら数分で ①GFA →
②DB → ③ブラウザで表示 まで行ける。導入が正しくできているかの確認にも使う。

| | |
|---|---|
| 入力 GFA | 83 MB（HPRC MC-GRCh38 v1.1 の染色体別グラフ chrY.vg を GFA にしたもの） |
| 所要 | 2〜4 分（8 スレッド） |
| 出力 | 約 250 MB の DB |
| メモリ | 8 GB あれば足りる |

## 1. 入力を用意する

必要なのは GFA 1 本だけ。アノテーションとリードは任意。

```bash
mkdir -p work && cd work
# GFA（パンゲノムグラフ）。手元のものを使ってよい
#   HPRC のグラフから chrY を切り出す例は下の「入力の作り方」を参照
ls chrY.gfa

# 任意: 染色体バンド（UCSC）と遺伝子（GENCODE）
wget -q https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz -O cytoBand.hg38.txt.gz
# 任意: リードのアラインメント（vg giraffe --named-coordinates の GAF）
ls HG002.gaf.gz
```

## 2. DB を作る

```bash
docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -v "$PWD:/work" -w /work ghcr.io/kamadahiroaki/amipa-prep \
  prep run --gfa /work/chrY.gfa --out /work/chrY.amipa --threads 8 \
      --band  /work/cytoBand.hg38.txt.gz \
      --reads HG002=/work/HG002.gaf.gz
```

Apptainer なら:

```bash
apptainer exec --cleanenv -B "$PWD:/work" amipa-prep.sif \
  amipa prep run --gfa /work/chrY.gfa --out /work/chrY.amipa --threads 8
```

途中で失敗しても、直したあと同じコマンドを打てば終わった工程は飛ばして続きから走る
（`amipa prep status --out chrY.amipa` で確認できる）。

## 3. 点検して開く

```bash
docker run --rm -v "$PWD/chrY.amipa:/data:ro" ghcr.io/kamadahiroaki/amipa-viewer check      # → RESULT: OK
docker run --rm -p 3001:3001 -v "$PWD/chrY.amipa:/data:ro" ghcr.io/kamadahiroaki/amipa-viewer serve
```

ブラウザで <http://localhost:3001>。

## 出来ているはずのもの

```
chrY.amipa/
  manifest.json
  chrY.db            本体（多層 SQLite）
  chrY.db.distill/   パスの通り道（Linear と Bases レベルの材料）
  chrY.db.trav       Linear の索引
  chrY.db.tiled      描画用のタイル索引
  chrY.db.annot      --band/--gene を渡したとき
  chrY.db.reads      --reads を渡したとき
  chrY.db.xdepth     同上（共通の横軸の位置ごとのリードの深さ）
  reads/HG002.gaf.zst        同上（実体）
  work/                      中間物とログ。配布時は削ってよい
  state.json
```

`amipa check` が各サイドカーを `ok` で並べれば、その機能は画面でも使える状態にある。

## 入力の作り方（HPRC のグラフから切り出す）

HPRC は Minigraph-Cactus のグラフを染色体ごとにも配っている。この例の GFA は v1.1 の chrY を次のように変換したもの（vg 1.56.0 でバイト単位で同じものになる）。

```bash
curl -O https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/freeze1/minigraph-cactus/hprc-v1.1-mc-grch38/hprc-v1.1-mc-grch38.chroms/chrY.vg
vg convert -f -W chrY.vg > chrY.gfa     # -W: ハプロタイプも W 行でなく P 行で書く
```

全ゲノムのグラフから 1 染色体を取り出すときは、その染色体のパスに乗るセグメントとリンクだけを残す（例 `vg chunk -x <graph>.gbz -p GRCh38#0#chrY -c 0 | vg view - > chrY.gfa`）。

リードも表示したい場合は、GAF の path のノード ID がこの GFA のものと一致している
必要がある。切り出した GFA で ID を振り直すと合わなくなるので、アラインメントも同じ GFA
（同じ ID 空間）に対して行うこと。ずれていると、取り込みの最初の検査で止まる（`--reads-force-mismatch` で続けられる）。
