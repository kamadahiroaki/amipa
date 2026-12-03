# Azure に AMIPA を公開する

[English](README.md)

Azure の VM 1 台で AMIPA の閲覧サーバをインターネットに公開する手順と設定ファイル。全ゲノム規模の DB にも使える。考え方の要約は [サーバとして公開する › Azure に置く](../../docs/ja/setup/05-serve.md#azure-に置く) にある。

- 構成は VM 1 台。閲覧サーバが SQLite のファイルを直接読むので、データベースサーバは要らない。
- 更新は `update.sh` でイメージを入れ替えるだけで、DB には触らない。
- 公開するときは `AMIPA_READONLY=1` と、DB の読み取り専用（`:ro`）のマウントの二重で書き込みを塞ぐ。

所要時間は、VM の作成が 15 分ほど、データの転送が全ゲノムで数時間。

| ファイル | 役割 |
|---|---|
| `cloud-init.yaml` | VM の作成時に Docker を入れ、データディスクを `/data` にマウントする |
| `setup.sh` | `cloud-init.yaml` と同じ内容を、作った後の VM に流す |
| `compose.yml` | 閲覧サーバのコンテナと Caddy（HTTPS） |
| `Caddyfile` | TLS 証明書の自動取得、圧縮、アクセスログ |
| `update.sh` | イメージのタグを替えて起動し直す |
| `sync-bundle.sh` | DB のディレクトリを rsync で VM へ送る |

## 0. ストレージの選び方

閲覧サーバの負荷は 4 KB のランダム読みが大半を占め、読みの回数と IOPS がそのまま応答の速さになる。

- DB はマネージドディスク（Premium SSD）に置き、host caching を ReadOnly にする。読み取り専用の DB なので相性がよく、VM のローカル NVMe がキャッシュとして効く。host caching を使うには、ローカルの一時ディスク付きのサイズ（`*ds_v5`・`*ads_v5`）を選ぶ。
- Blob Storage・Azure Files・FUSE のマウントに DB を置かない。細かい読みの 1 回ごとにネットワークの往復が乗り、桁で遅くなる。
- RAM はページキャッシュとして効く。DB の全部が載る必要はない（よく読むページだけが残る）。

## 1. 大きさの目安

| 公開するもの | データ量 | VM の目安 | データディスク |
|---|---|---|---|
| chrY | 0.34 GB | B2as_v2（2 vCPU / 8 GiB） | 32 GB |
| 染色体 1 本（chr22） | 8.4 GB | D2ads_v5（2 vCPU / 8 GiB、全部が RAM に載る） | 64 GB |
| 全ゲノム 1 つ（HPRC Minigraph-Cactus） | 約 276 GB | E8ads_v5（8 vCPU / 64 GiB） | P30（1 TB） |
| 全ゲノム 2 つ | 約 630 GB | E8ads_v5〜E16ads_v5 | P40（2 TB） |

料金は変わるので [Azure Pricing Calculator](https://azure.microsoft.com/pricing/calculator/) で確かめる。予算アラートは必ず設定する（§8）。

## 2. VM を作る

```bash
# 変数（適宜変える）
RG=amipa-rg; LOC=japaneast; VM=amipa-vm; DNS=<DNS ラベル>      # → <DNS ラベル>.japaneast.cloudapp.azure.com
SIZE=Standard_E8ads_v5

az group create -n $RG -l $LOC

az vm create -g $RG -n $VM \
  --image Ubuntu2404 --size $SIZE \
  --admin-username azureuser --ssh-key-values ~/.ssh/id_ed25519.pub \
  --public-ip-address-dns-name $DNS \
  --public-ip-sku Standard \
  --os-disk-size-gb 64 \
  --custom-data cloud-init.yaml

# データディスク（Premium SSD、host caching = ReadOnly）
az disk create -g $RG -n amipa-data --size-gb 1024 --sku Premium_LRS
az vm disk attach -g $RG --vm-name $VM --name amipa-data --caching ReadOnly

# 公開するポートは 80 と 443 だけ。SSH は自分の IP に絞る
az vm open-port -g $RG -n $VM --port 80  --priority 1001
az vm open-port -g $RG -n $VM --port 443 --priority 1002
MYIP=$(curl -s https://api.ipify.org)
az network nsg rule update -g $RG --nsg-name ${VM}NSG -n default-allow-ssh --source-address-prefixes $MYIP
```

`cloud-init.yaml` が Docker の導入と、データディスクの `/data` へのマウントまでを行う。既にファイルシステムがあれば作り直さない（DB を消さない）。

### カスタムデータが使えないとき

ポータルの「カスタムデータ」に `cloud-init.yaml` を貼ると、検証で弾かれることがある。そのときは VM を素のまま作り、後から同じ内容を流す。

```bash
scp deploy/azure/setup.sh azureuser@<host>:
ssh azureuser@<host> 'sudo bash setup.sh'
```

既にファイルシステムがあれば `mkfs` しないので、動いている VM に流しても安全。

## 3. 設定ファイルを置く

```bash
HOST=azureuser@${DNS}.${LOC}.cloudapp.azure.com
ssh $HOST 'sudo mkdir -p /opt/amipa && sudo chown azureuser /opt/amipa'
scp compose.yml Caddyfile update.sh $HOST:/opt/amipa/
ssh $HOST 'chmod +x /opt/amipa/update.sh'

# .env を作る
ssh $HOST 'cat > /opt/amipa/.env' <<EOF
AMIPA_IMAGE=ghcr.io/kamadahiroaki/amipa-viewer:<tag>
AMIPA_DOMAIN=${DNS}.${LOC}.cloudapp.azure.com
AMIPA_ACME_EMAIL=<証明書の通知を受けるメールアドレス>
AMIPA_DATA=/data/bundles
AMIPA_PROFILE=demo-8c32g
EOF
```

`AMIPA_PROFILE` は VM の大きさに合わせる（8 コア・32 GB 以上なら `demo-8c32g`、16 コア・64 GB 以上なら `demo-16c64g`）。中身は [サーバとして公開する › 複数の人が同時に使う](../../docs/ja/setup/05-serve.md#複数の人が同時に使う) にある。イメージは GitHub Container Registry（`ghcr.io/kamadahiroaki/amipa-viewer`）から認証なしで pull できる。タグは [導入](../../docs/ja/setup/01-install.md) を参照。

## 4. データを送る

`sync-bundle.sh` で送る。rsync なので、切れても同じコマンドで続きから送れる。全ゲノムは数時間かかるので、切れても困らない場所（ジョブスケジューラのジョブ、`tmux` の中など）から流す。

```bash
# DB のディレクトリ（amipa prep の --out）ごと送る。work/ は送らない
deploy/azure/sync-bundle.sh /path/to/graph.amipa azureuser@<host> /data/bundles
# 鍵が既定の名前でなければ SSH_KEY=~/.ssh/<鍵> を前に付ける
```

- DB 本体（`*.db`）を指定したときは、同じ名前のサイドカー（`<db>.*` のファイルと `.distill/`）と `reads/` も一緒に送る。
- `-journal`・`-wal`・`-shm` は送らない（書きかけの状態を持ち込まないため）。
- 転送が 30 MB/s なら 276 GB で約 2.6 時間、100 MB/s なら約 45 分。
- 送った後で DB の名前を変えるときは、サイドカーも同じ名前に揃えて変える（`<db>.tiled` のように名前で対応づけるため）。

## 5. 起動して確かめる

```bash
ssh $HOST
cd /opt/amipa
docker compose run --rm viewer check          # DB とサイドカーの点検（全体を読まないので数秒）
sudo systemctl enable --now amipa             # docker compose up -d を systemd から
curl -s localhost/healthz                     # → ok
curl -s https://<host>/api/version
```

`check` が `RESULT: OK` を返すまでは公開しない。よく出る指摘:

- `空間索引（.tiled サイドカー）が無い` → DB を開けない。サイドカーの送り漏れか、名前の変え漏れ
- `.distill が無い/不完全` → Linear の Bases レベルが出ない。送り漏れ

## 6. 起動直後の読み込み

- `AMIPA_PREWARM` は付けなくてよい。既定では、DB の置き場がネットワークのファイルシステムのときだけ先読みするので、マネージドディスクでは先読みしない。全ゲノムの DB は RAM に載りきらず、先読みの間はディスクの帯域を使って利用者の操作が遅くなる。
- 代わりに、よく見られる場所を何度か開いておく。よく読むページだけがページキャッシュに残る。
- 染色体 1 本程度の DB は RAM に載るので、`AMIPA_PREWARM=<DB 名>` を付けてもよい。

## 7. 更新

```bash
ssh $HOST /opt/amipa/update.sh ghcr.io/kamadahiroaki/amipa-viewer:<tag>
```

`pull` → 起動 → `/healthz` の確認まで自動で行う。失敗したら `.env.bak` に旧タグが残っているので、`cp -f .env.bak .env && docker compose up -d` で戻せる。DB には触らない。

DB を差し替えるとき（前処理で作り直したとき）:

1. 新しい名前で `/data/bundles` に送る（旧 DB は残したまま）
2. `docker compose run --rm viewer check <新しい DB>` で点検する
3. 利用者を新しい DB に案内してから旧 DB を消す。古いサイドカーも残さない（名前で対応づけるので、別の DB に付くと誤った表示になる）

同じ名前で上書きしない（開いている接続が壊れる）。

## 8. 監視と費用

```bash
# 予算アラート
az consumption budget create --budget-name amipa-monthly --amount <月の上限> --time-grain Monthly \
  --category Cost --resource-group $RG --start-date $(date +%Y-%m-01)
```

- 死活: `GET /healthz`（DB に触らないので、重い要求で詰まっていても応答する）
- ログ: Caddy のアクセスログ（Caddy のデータボリュームの `access.log`）と `docker compose logs`
- 止めるとき: `az vm deallocate -g $RG -n $VM`（VM の課金は止まり、ディスクの課金は続く）
- 全部消すとき: `az group delete -n $RG`（DB も消える）

## 9. 公開前の確認

- [ ] `AMIPA_READONLY=1` が効いている（`curl -X POST https://<host>/api/save_edits` が 403）
- [ ] DB が `:ro` でマウントされている
- [ ] SSH が自分の IP に絞られている
- [ ] `check` が `RESULT: OK`
- [ ] 予算アラートを設定した
- [ ] `/api/version` が正しいタグを返す（図に載る版の刻印になる）
- [ ] `AMIPA_PROFILE` が VM の大きさに合っている
- [ ] 数人が同時に触ったときの応答を確かめた

## 10. 注意

- 利用者の数が見込めないときは、CDN（Cloudflare など）やレート制限を前段に置く（`Caddyfile` の末尾のコメント参照）。1 要求の上限は `AMIPA_MAX_ROWS`・`AMIPA_FETCH_MS`（[閲覧サーバの設定](../../docs/ja/reference/viewer-config.md)）。
- キャッシュに無い場所を最初に開くと、全ゲノムでは 1 画面に数百回のランダム読みが起きうる。host caching（ReadOnly）と RAM で和らげる。
- DB の差し替えは止めずにはできない。必ず別の名前で置いてから切り替える。
