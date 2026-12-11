# ジョブスケジューラで回す

[English](README.md)

AMIPA 自身はスケジューラの書式を持たない（サイトごとに違うため）。ジョブスクリプトは
自分の環境の書式で書き、その中で `amipa prep run` を呼ぶ。必要な資源は次で見られる。

```bash
amipa prep plan --gfa graph.gfa --out graph.amipa --threads 24
amipa prep plan ... --json          # 自動生成に使うなら
```

ここにある雛形をコピーして使う。

| ファイル | 想定 |
|---|---|
| `age-per-stage.sh` | 1 工程を実行するジョブ（AGE/SGE）。`amipa prep run --only <工程>` を呼ぶ |
| `age-submit.sh` | 工程ごとのジョブを依存で繋いで投入する（AGE/SGE）。工程の並びと資源は `amipa prep plan --json` から取る |
| `slurm-per-stage.sbatch` | 1 工程を実行するジョブ（Slurm） |

1 ジョブで全工程を流すなら雛形は要らない。ジョブスクリプトの中で `--only` を付けずに
`amipa prep run --gfa ... --out ... --threads $NSLOTS --tmp <ノードローカル>` を呼べばよい。

工程ごとに回すときは、工程の並びを `amipa prep plan` の出力（またはその `--json`）に合わせる。
`tiled`（描画用のタイル索引）は必ず流す。無いと閲覧側で DB が開けない。

## どちらを選ぶか

1 ジョブは単純で、`--only` も要らない（中規模まではこれでよい）。ただし多コアを使うのはレイアウトの工程だけなので、
その他の工程の間もスロットを占有する。全ゲノム規模（11 時間級）では 200 コア時間ほど無駄になる。

工程ごとに分けると各工程が必要な分だけ要求する。ジョブ間の依存はスケジューラの機能で繋ぐ
（AGE なら `-hold_jid`、Slurm なら `--dependency=afterok:`）。
前の工程が失敗しても後の工程は起動する点に注意（依存は「終了」であって「成功」ではないことが多い）。
AMIPA 側は入力が揃っていなければその場で止まるので、壊れた出力は作られない。

## 一時領域（重要）

呼び出す側が決めて渡す。イメージ内は場所を決め打ちしない。

```bash
SCRATCH="${TMPDIR:-/tmp/$USER}/amipa"      # ノードローカルの速いディスク
mkdir -p "$SCRATCH"
apptainer exec --cleanenv -B "$SCRATCH:/scratch" amipa-prep.sif \
    amipa prep run --only emit ... --tmp /scratch
```

多層 SQLite を組む `--tmp` はランダム書き込みなのでローカルディスクが要る。
リボンの `--spill` は順次書きなので共有ストレージでもよく、必要量が桁違いに大きいことがある。
その場合は別々に渡す（`-B "$SPILL:/spill" ... --spill /spill`）。

## 投入した後で要求を直す

見積りが大きすぎると、資源が空くまでいつまでも順番が回ってこない。実行待ちのジョブなら
要求を後から下げられる（実行中は変えられないので、待っている間に直す）。

```bash
# AGE / SGE — s_vmem と mem_req を両方持たせている環境では同時に（食い違うと弾かれる）
qalter -l s_vmem=12G,mem_req=12G <ジョブID>
qstat -j <ジョブID> | grep hard_resource     # 反映されたか確認

# Slurm
scontrol update JobId=<ジョブID> MinMemoryNode=96G
```

1 度でも流したら、`qacct -j <ジョブID>`（AGE）や `sacct -j <ジョブID> --format=MaxVMSize`
（Slurm）で実測を見て、次からはその値に寄せる。`amipa prep plan` が出すのは出発点でしかない。

## リードの工程だけは GAF の量で決まる

他の工程は GFA の大きさに比例するが、`reads` はノードごとのリードの索引をメモリに載せるので
GAF の量で決まる。`amipa prep plan` に `--reads` も一緒に渡すと、その分を含めた目安が出る。
