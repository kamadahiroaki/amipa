# サーバとして公開する

[English](../../en/setup/05-serve.md)

DB を手元で開く方法と、研究室のサーバやクラウドで公開するときの設定。閲覧側は SQLite のファイルを直接読むので、データベースサーバは要らない。

## 手元で開く

```bash
docker run --rm -p 3001:3001 -v /path/to/graph.amipa:/data:ro ghcr.io/kamadahiroaki/amipa-viewer serve
# → http://localhost:3001
```

- 開けるポートは 1 つだけ（画面も API も同じプロセスが配る）。
- DB は読み取り専用でマウントしてよい。
- 複数の DB を見せたいときは、それらを含む親ディレクトリを `/data` に渡す。画面上部の左の選択欄で切り替える。

Apptainer なら次のとおり（`DB_DIR=/data`、`PORT=3001` がイメージの既定）。

```bash
apptainer exec --cleanenv -B /path/to/graph.amipa:/data:ro amipa-viewer.sif amipa serve
```

確かめ方:

```bash
curl -s localhost:3001/healthz        # → ok
curl -s localhost:3001/api/version    # 版の刻印と、読み取り専用かどうか
```

`/healthz` は DB に触らないので、重い要求で詰まっていても応答する。

## 公開するときの設定

公開するインスタンスでは、少なくとも次の 3 つを守る。設定の一覧は [閲覧サーバの設定](../reference/viewer-config.md) にある。

1. `AMIPA_READONLY=1` で起動し、DB を `:ro` でマウントする（二重の守り）。
2. DB はブロックストレージ（ローカルディスク）に置く。
3. 重い要求の上限（`AMIPA_MAX_ROWS`・`AMIPA_FETCH_MS`）と、前段のレート制限を決める。

### 編集を保存させない（`AMIPA_READONLY=1`）

画面にはノードを動かす編集モードがあり、その結果を DB に保存できる。`AMIPA_READONLY=1` で起動すると、この保存だけが塞がれる。

- 画面は起動時に `/api/version` の `readonly` を見て、Edit の Save を最初から押せない表示にする。
- 編集モード自体は使える。ノードを動かして繋がりを確かめる使い方はそのまま通り、結果が DB に残らないだけになる。動かした状態は共有 URL には載る。
- サーバ側でも `POST /api/save_edits` を 403 で断るので、画面を細工しても保存はできない。
- DB を `:ro` でマウントしておけば二重の守りになる。

大きなグラフでは、編集の反映（子孫のノードと関連する辺を全層で更新する）に現実的でない時間がかかることがある。公開インスタンスでは常に付ける。

共有 URL のための状態の保存先 `SESSION_DIR` だけは書き込める場所にする（閲覧側の唯一の書き込み先）。

### DB の並び（`order.txt`）

DB の一覧は、DB のディレクトリに `order.txt` があればその順に並ぶ。1 行に 1 つ DB のファイル名を書き（`.db` は省いてよい、`#` 以降は無視）、書いていない DB はその後ろに名前の順で続く。無ければ名前の順。初めて開く人には一覧の先頭の DB が出るので、最初に見せたい DB を先頭に書く。

```
# order.txt
hprc-v1.0-mc-grch38
hprc-v2.0-mc-grch38
```

### 既定のノードの長さ（`display.node_scale`）

DB を開いたときのノードの長さの倍率は、その DB の `manifest.json` の `display.node_scale` に従う（無ければ 1）。前処理の `nodescale` 工程が、画面の窓の中で棒どうしが重なる割合から決めて書く。既存の DB には `amipa prep upgrade --out DIR --only nodescale` で後から入れられ、自分で決めるときは `amipa prep relabel --out DIR --node-scale 0.5`（`auto` で測った値に戻す）。閲覧者は設定の「ノードの長さ」で変えられ、数字を押すとこの既定に戻る。

### ディスクとメモリ

閲覧時のアクセスは細かいランダム読みが中心で、シーク回数と IOPS がそのまま体感の速さになる。

- DB はローカルディスク（クラウドならマネージドディスクの SSD）に置く。オブジェクトストレージ（Blob など）、ネットワークファイルシステム、FUSE のマウントに置くと桁で遅くなり、実用にならない。オブジェクトストレージは配布にだけ使う。
- メモリはページキャッシュとして効く。DB 全体が載らなくても、よく見られる範囲が残る。
- 初回の表示が遅いときの原因は、ほぼディスクのランダム読みにある。

### 起動時のプリウォーム

起動直後、まだ誰も見ていないうちに DB を先頭から順に読んで、OS のページキャッシュに載せておく機能。ネットワークファイルシステムでは、散ったページを 1 枚ずつ引くより全部を順に読む方が桁で安い（例: Lustre 上の全ゲノム 230 GB の DB を 88 秒で読み終えた）。

- 既定（`AMIPA_PREWARM` 未設定）では、DB の置き場がネットワークのファイルシステム（Lustre・NFS・GPFS・CIFS・FUSE など）のときだけ温める。ローカルのディスクでは温めない。
- `AMIPA_PREWARM=<DB 名,...>` でその DB だけを温める。`off` で無効。
- 本体だけでなくサイドカー（`.tiled`・`.reads`・`.annot`）も読む。
- 4 GiB 未満の DB は対象外（放っておいても温まる）。
- 順読みの速さが `AMIPA_PREWARM_MIN_MBPS`（既定 300 MB/s）に届かなければ途中でやめる。
- 進み具合は `GET /api/prewarm?db=<名前>` で見られる。
- `AMIPA_PREWARM_ON_OPEN=1` で、DB を切り替えたときにも温める。既定で無効なのは、利用者が見たい瞬間に順読みを始めると最初の表示と競合してかえって遅くなるため。

メモリに載りきらない大きな DB をローカルディスクに置くときは温めない方がよい。順読みの間ディスクの帯域を食い、利用者の操作が遅くなる。代わりに、よく見る領域を何回か開いておく。

### 複数の人が同時に使う

1 台の配信を何人かが同時に使うときは、`AMIPA_PROFILE` で worker の数・キャッシュ・入口の制御の一式をまとめて入れる。自分で付けた環境変数は一式より優先する（各変数の意味は [閲覧サーバの設定](../reference/viewer-config.md#複数の人が同時に使う配信)）。

```bash
docker run --rm -p 3001:3001 -e AMIPA_PROFILE=demo-8c32g -e AMIPA_READONLY=1 \
  -v /path/to/bundles:/data:ro ghcr.io/kamadahiroaki/amipa-viewer serve
```

| 設定 | `demo-8c32g`（8 コア・32 GB） | `demo-16c64g`（16 コア・64 GB） |
|---|---|---|
| グラフのタイルを読む worker（`AMIPA_DB_WORKERS`） | 3 | 6 |
| Linear の計算の worker（`AMIPA_TRAV_WORKERS`）、うち軽い要求のために空けておく数（`AMIPA_TRAV_LIGHT_RESERVE`） | 3、1 | 6、2 |
| そのほかの DB を読む API の worker（`AMIPA_ROUTE_WORKERS`） | 2 | 3 |
| Bases レベルの Python（`AMIPA_PY_RUNNERS`）、リードを引く Python の同時数（`AMIPA_PY_EXEC_MAX`） | 2、3 | 3、4 |
| minimap2 の比較の同時数（`AMIPA_CMP_MAX_RUNNING`） | 2 | 3 |
| SQLite のページキャッシュ（接続 1 本あたり、`AMIPA_CACHE_MB`） | 64 MB | 128 MB |
| worker の間で共有する配列の上限（`AMIPA_SHARED_MB`） | 10 GB | 16 GB |
| worker 1 本のヒープの上限（`AMIPA_WORKER_HEAP_MB`） | 3 GB | 4 GB |
| サイドカーと distill をメモリへ写す（`AMIPA_SIDECAR_MEM_MAX`・`AMIPA_DISTILL_MEM_MAX`） | 写さない（0） | 写さない（0） |
| 入口の制御（`AMIPA_ADMIT`）、保存の禁止（`AMIPA_READONLY`） | 有効 | 有効 |

一式は次のように働く。

- 仕事を種類ごとの worker に分ける。グラフのタイル、Linear の計算、そのほかの DB を読む API（inspector、遺伝子の一覧、ノードの検索など）、リボンとドットプロット。メインスレッドは要求の受け渡しだけをする。SQLite の読み出しは同期なので、メインスレッドで読むと、その間は全員のすべての要求が止まる。
- Linear の worker は、DB ごとの大きな配列を 1 つだけ持って共有する（ヒトの全ゲノム HPRC v2 で 5.6 GB、v1 で 2.7 GB）。worker を増やしても配列の写しは増えない。上限（`AMIPA_SHARED_MB`）を超えたら、いちばん長く使われていない DB の配列を捨てる。
- Linear の worker のうち何本かは、軽い要求（範囲の行、地点への移動、グラフ連動）のために空けておく。遺伝子のレーンや Bases レベルのような重い計算が全部の worker をふさがないようにするため。
- 待っている要求は、人ごとに順番に worker へ渡す。画面が範囲を変えて取り消した要求は計算しない。
- 1 人が同時に投げる要求の数と、worker の待ち行列の長さに上限を置く。超えた要求には 503（`X-Amipa-Busy: 1` と `Retry-After`）を返し、画面は少し待って自分でやり直す。

メモリの目安（6 DB: chrY、ecoli50、fly16、ヒト chr20–22、HPRC 第 1 版と第 2 版の全ゲノム）:

| 中身 | 大きさ |
|---|---|
| 共有の配列（6 DB を開いた後） | 約 8.8 GB（うち HPRC v2 が 5.6 GB） |
| SQLite のページキャッシュ（スレッド（メインと worker）の数 × 開いた DB の数 × `AMIPA_CACHE_MB` が上限） | 8 コアの一式で最大 約 3.8 GB（10 スレッド × 6 DB × 64 MB） |
| JavaScript のヒープ（全 worker の合計） | 1 GB 未満 |
| 残り | OS のページキャッシュ。DB を読む速さはここで決まる |

DB をネットワークのファイルシステム（NFS、Lustre など）に置いて配信するときは、`AMIPA_SIDECAR_MEM_MAX` と `AMIPA_DISTILL_MEM_MAX` を既定のまま（メモリへ写す）にする。写さないと Linear の読み出しがネットワーク越しのランダム読みになり、Lustre では chrY の Linear が 10 倍以上遅くなった。

利用者を模した要求（グラフの拡大・パン、Linear の各レベルの拡大、遺伝子の検索、inspector、比較、リード）を、上の 6 DB に対して 2〜20 人ぶん同時に流して確かめた。小さい DB 4 つはローカルの NVMe、全ゲノム 2 つは Lustre に置き、一式なし（既定）と一式ありを同じ計算機・同じ時刻に別々のコアで並べた。絶対値は計算機によるので目安。95 パーセンタイルの応答時間（秒、一式なし → 一式あり）:

| 機械と人数 | グラフのタイル | Linear の窓 | inspector | リード |
|---|---|---|---|---|
| 8 コア・10 人 | 1.4 → 0.8 | 11.0 → 2.9 | 3.0 → 0.6 | 10.7 → 1.8 |
| 8 コア・20 人 | 8.5 → 0.9 | 128.9 → 14.6 | 71.3 → 22.5 | 61.3 → 27.6 |
| 16 コア・10 人 | 1.8 → 0.6 | 72.1 → 2.2 | 26.6 → 0.6 | 71.9 → 1.3 |
| 16 コア・20 人 | 5.8 → 0.3 | 56.7 → 1.8 | 7.7 → 0.9 | 27.4 → 0.9 |

プロセスのメモリの最大は 8 コアの一式で 12 GB、16 コアの一式で 17 GB だった。8 コア・32 GB では、Linear を同時に動かす人が 10 人を超えると Linear の待ちが長くなる（20 人で p95 15 秒）。それより多く見込むなら 16 コア・64 GB にする。

`AMIPA_MAX_ROWS`・`AMIPA_FETCH_MS` は 1 要求の上限で、上限に当たった表示は一部が欠けて返る。利用者の数が見込めないときは、CDN や逆プロキシのレート制限も前段に置く。

## Azure に置く

単一の VM で足りる。構成は次のとおり。

```
[ブラウザ] ──HTTPS──▶ [リバースプロキシ（TLS）] ──▶ [amipa-viewer コンテナ]
                                                    └─ DB（ローカルディスク、読み取り専用）
```

手順の一式（VM の作成 → データの転送 → 起動 → 更新 → 監視 → 公開前の確認）と設定ファイル（`compose.yml`・`Caddyfile`・`cloud-init.yaml`・`setup.sh`・`update.sh`・`sync-bundle.sh`）は [deploy/azure/](../../../deploy/azure/) にある。他のクラウドでも考え方は同じ。

### ディスクと VM の選び方

- DB はマネージドディスク（Premium SSD）に置き、host caching を ReadOnly にする。読み取り専用の DB なので相性がよく、VM のローカル NVMe がキャッシュとして効く。host caching を使うには、ローカルの一時ディスク付きのサイズ（`*ds_v5`・`*ads_v5`）を選ぶ。
- Blob Storage・Azure Files・FUSE のマウントに DB を置かない。

| 公開するもの | データ量 | VM の目安 | データディスク |
|---|---|---|---|
| chrY | 0.34 GB | B2as_v2（2 vCPU / 8 GiB） | 32 GB |
| 染色体 1 本（chr22） | 8.4 GB | D2ads_v5（2 vCPU / 8 GiB、全部が RAM に載る） | 64 GB |
| 全ゲノム 1 つ（HPRC Minigraph-Cactus） | 約 276 GB | E8ads_v5（8 vCPU / 64 GiB） | P30（1 TB） |
| 全ゲノム 2 つ | 約 630 GB | E8ads_v5〜E16ads_v5 | P40（2 TB） |

料金は変わるので Azure Pricing Calculator で確かめ、予算アラートを必ず設定する。

### 流れ

1. VM を作る（`az vm create`、データディスクを `--caching ReadOnly` で付ける）。公開するポートは 80 と 443 だけにし、SSH は自分の IP に絞る。
2. `cloud-init.yaml`（または VM を作った後で `setup.sh`）が Docker の導入とデータディスクの `/data` へのマウントをする。既にファイルシステムがあれば作り直さない（DB を消さない）。
3. `/opt/amipa/` に `compose.yml`・`Caddyfile`・`update.sh` と `.env`（イメージのタグ、ドメイン、証明書用のメールアドレス、DB の置き場）を置く。
4. `sync-bundle.sh <DB のディレクトリ> <user@host>` で DB を送る。rsync なので切れても同じコマンドで続きから送れる。`-journal`・`-wal`・`work/` は送らない。全ゲノムは数時間かかるので、切れても困らない場所（ジョブスケジューラのジョブなど）から流す。
5. 起動前に点検し、通ってから公開する。

```bash
docker compose run --rm viewer check          # RESULT: OK になるまで公開しない
sudo systemctl enable --now amipa
curl -s localhost/healthz                     # → ok
```

DB の名前を変えるときは、サイドカーも同じ名前に揃えて変える（`<db>.tiled` のように名前で対応づけるため）。API を一通り確かめるには、リポジトリの `tests/run.sh api <DB 名> <host:port>` を使う。初回はキャッシュが冷えているので遅い。これは温める役も兼ねる。

### 更新

イメージのタグを上げるだけで、DB には触らない。

```bash
ssh <host> /opt/amipa/update.sh ghcr.io/kamadahiroaki/amipa-viewer:<tag>
```

`pull` → 起動 → `/healthz` の確認まで自動で行う。失敗したら `.env.bak` に旧タグが残っているので、`cp -f .env.bak .env && docker compose up -d` で戻せる。

DB を差し替えるときは、同じ名前で上書きしない（開いている接続が壊れる）。新しい名前で置いて `check` を通し、利用者を新しい DB に案内してから旧 DB を消す。古いサイドカーを残さない。

### 公開前の確認

- `AMIPA_READONLY=1` が効いている（`curl -X POST https://<host>/api/save_edits` が 403）
- DB が `:ro` でマウントされている
- SSH が自分の IP に絞られている
- `check` が `RESULT: OK`
- 予算アラートを設定した
- `/api/version` が正しいタグを返す（図に載る版の刻印になる）
- `AMIPA_PROFILE` が VM の大きさに合っている（`docker compose exec viewer env | grep AMIPA_PROFILE`）。`AMIPA_ADMIN` を付けていない（`curl https://<host>/api/admin/stats` が 404）
- 数人が同時に触ったときの応答を確かめた

死活の監視には `GET /healthz` を使う。止めるときは `az vm deallocate`（VM の課金は止まり、ディスクの課金は続く）、全部消すときは `az group delete`（DB も消える）。
