# AMIPA: Annotated Multi-resolution Interactive Pangenome Architecture

[English](README.md)

AMIPA は、パンゲノムグラフをウェブブラウザで見るためのツール。ある構造変異をどのハプロタイプが持つか、それで遺伝子が壊れるか、リードがそれを支持するかを、全ゲノムの俯瞰から 1 塩基まで同じ画面で確かめられる。

## まずデモで試す

デモ: <https://amipa-demo.japaneast.cloudapp.azure.com>（インストール不要。HPRC 第 2 版のヒトのグラフ 464 ハプロタイプ、ダイズ 17 系統、ショウジョウバエ 16 系統、類人猿の T2T アセンブリ 10 本、大腸菌 50 株）

![8p23.1 の逆位。上がグラフと 2 本のハプロタイプのリボン、左下が Linear の各行の並び、右下がドットプロット](docs/images/guide/tour-8p23-inversion.png)

[デモで見る例](docs/ja/guide/01-first-look.md) で、次のことを順に試せる。

- グラフ全体を見渡し、拡大し、遺伝子名や位置で移動する
- 8p23.1 の約 4 Mb の逆位を、グラフのリボン、Linear の各行の並び、ドットプロットで見る
- ACTN3 の遺伝子モデルを全ハプロタイプで並べ、機能喪失が予測されるもの（R577X）を見つける
- 1 塩基の違いを、ハプロタイプの配列とそのサンプルのリードで確かめる
- 自分の地点の一覧（BED・VCF・遺伝子名）や株の属性表を読み込み、見たいサンプルと場所に絞って順に見る

## できること

- グラフを染色体全体から 1 つずつのノード・塩基まで連続して拡大する
- Linear: 全株を、グラフから作った全ハプロタイプ共通の横軸に 1 行ずつ並べ、並び・向き・欠失・重複・逆位を比べる。株の間の違いがグラフと結び付いて見え、塩基のアラインメントまで降りられる
- コンティグの道筋を、参照・共通の横軸・ほかの株と比べる（ドットプロットと区間の表、区間ごとの差分）
- 株ごとの遺伝子と、機能喪失の目安、遺伝子の有無・コピー数の違い
- 株の側の挿入配列の分類（反復の家族、参照の写し、直列重複）と、ブラウザから直接送る Dfam・Ensembl VEP・BLAST・BLAT での問い合わせ
- アラインメントしたリード（GAF）を株の行の下に、サンプルとラベルごとに並べる
- 地点の一覧（BED・VCF・遺伝子名）を 1 か所ずつ見て、印とメモを付ける
- 論文向けの図（SVG・PNG）とデータ（GFA・BED・TSV・Newick・FASTA）、引用すべき外部資源の一覧の書き出し

## 自分のデータで使う

DB を見る（Docker）:

```bash
docker run --rm -p 3001:3001 -v /path/to/graph.amipa:/data:ro ghcr.io/kamadahiroaki/amipa-viewer serve
# http://localhost:3001 を開く
```

自分の GFA から DB を作る（Docker）:

```bash
docker run --rm -v "$PWD:/work" -w /work -u "$(id -u):$(id -g)" \
  ghcr.io/kamadahiroaki/amipa-prep prep run --gfa /work/graph.gfa --out /work/graph.amipa --threads 8
```

Apptainer または Singularity（Docker の無い HPC など。Singularity では `apptainer` を `singularity` に読み替える）:

```bash
apptainer pull amipa-viewer.sif docker://ghcr.io/kamadahiroaki/amipa-viewer
apptainer pull amipa-prep.sif   docker://ghcr.io/kamadahiroaki/amipa-prep
apptainer exec --cleanenv -B "$PWD:/work" amipa-prep.sif \
  amipa prep run --gfa /work/graph.gfa --out /work/graph.amipa --threads 8
apptainer exec --cleanenv -B /path/to/graph.amipa:/data:ro amipa-viewer.sif amipa serve
```

ヒト chrY を一通り通す小さな例（数分）は [examples/chrY/](examples/chrY/README.ja.md) にある。

## ドキュメント

日本語: [docs/ja/](docs/ja/README.md) / English: [docs/en/](docs/en/README.md)

- [使い方ガイド](docs/ja/guide/01-first-look.md): デモで見る例から始め、画面の使い方を順に
- [導入](docs/ja/setup/01-install.md)と[最初の DB を作る](docs/ja/setup/02-first-db.md)
- [自分のデータを準備する](docs/ja/setup/03-your-data.md)、[大きなグラフ](docs/ja/setup/04-large-graphs.md)、[サーバとして公開する](docs/ja/setup/05-serve.md)、[うまくいかないとき](docs/ja/setup/troubleshooting.md)
- 技術資料: [コマンド](docs/ja/reference/cli.md)、[閲覧サーバの設定](docs/ja/reference/viewer-config.md)、[DB の形式](docs/ja/reference/db-format.md)、[前処理の各工程](docs/ja/reference/pipeline.md)

## 構成

| ディレクトリ | 中身 |
|---|---|
| `prep/` | 前処理。`amipa_prep/`（Python）と `core/`（Rust） |
| `viewer/` | 閲覧。`backend/`（Express と SQLite）と `frontend/`（React と PixiJS） |
| `docker/` | 2 つのイメージの定義（Docker と Apptainer で共用） |
| `deploy/` | クラウドで配信するときの手順 |
| `docs/` | ドキュメント（日本語と英語） |
| `examples/` | まず通す例（`chrY/`）と、ジョブスケジューラの雛形（`hpc/`） |
| `tests/` | 回帰試験 |

開発に参加するときの決まりは [CONTRIBUTING.md](CONTRIBUTING.md) にある。

## ライセンスと引用

`prep/` は GPL-3.0-or-later（Infomap を同じプロセスで使うため）、`viewer/` は MIT。同梱物の一覧は [NOTICE](NOTICE)、考え方は [ライセンス](docs/ja/reference/licensing.md) にある。コンテナの中では `amipa licenses` でも確認できる。

AMIPA の引用は [CITATION.cff](CITATION.cff)（GitHub の「Cite this repository」からも取れる）。実際に使った工程の外部ツールも引用する。[引用](docs/ja/reference/citation.md) を参照。画面の Export › External resources + citations で、その表示で使った外部資源の一覧を書き出せる。
