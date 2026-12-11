# 回帰試験

「前は通っていたものが、直したせいで壊れていないか」を同じ手順で確かめる。
上から順に重くなる。直した範囲に応じて必要な段まで走らせる。

| 段 | 守るもの | 要るもの | 所要 |
|---|---|---|---|
| `format` | 容器・索引・cs 切り出しが仕様どおりか（単体） | python3 + zstandard | 数秒 |
| `image` | 焼いたイメージでバブル分解器が起動し、依存と共有ライブラリが揃うか | — | ビルド時に自動 |
| `db` | 出来た DB の中身に各機能の材料が揃っているか（表・列・索引・値） | DB 1 個 | 数秒〜（WG は `--fast`） |
| `e2e` | GFA → DB → `amipa check` が全部 ok になるか。段の連結と再開の判定 | 小さい GFA（chrY） | 2〜4 分 |
| `api` | 生きた backend が空でない応答を返すか（35 項目） | 起動中の viewer と DB | 分 |

```bash
tests/run.sh format
tests/run.sh db   /path/graph.amipa/graph.db          # WG など巨大なら --fast を付ける
tests/run.sh e2e  --gfa /path/chrY.gfa
tests/run.sh api  chrY.db localhost:3001
```

`db` は `amipa check`（サイドカーが揃っているかを外から見る）の内側を見る段で、
「表はあるが空」「列は足したが値が NULL」といった、`check` を通り抜ける欠けを捕まえる。
WG には必ず `--fast` を付ける（素の `COUNT(*)` は 270 GB を cold random read で全走査する）。

`image` の段は独立した script ではない。`docker/Dockerfile.*` と `docker/amipa-*.def` の
最終段に自己テストが入っていて、共有ライブラリの取りこぼしはビルドの時点で落ちる。

## 何を「失敗」とみなすか

`api` の判定（`judge.py`）は 200 が返っただけでは通さない。`error` キー付きの 200 と、
空配列の両方を失敗にする。矩形の取り違えで `[]` が返り「速い！」と誤読した事故が
実際にあったため。データが無いのが正常な機能にだけ `allow-empty` を付ける。

同じ理由で、リクエストに使う座標・層・ノード名・hap 範囲は決め打ちしない。
`pick.py` が DB 自身の応答から取る（グラフが変わっても的を外さない）。

## 追加するときの置き場

- 外部データが要らないもの → `format/`（速いので毎回走らせる）
- DB を作る必要があるもの → `e2e/`
- 起動中の backend に問い合わせるもの → `api/`（`verify_api.sh` に 1 行足す）

サイト固有の投入手順（ジョブスケジューラの書式やノードの都合）はここに書かない。
ここに置くのは、どの環境でも同じように走るものだけ。

## smoke（ヘッドレスの画面の煙試験）

`tests/smoke/run.sh <host:port> [db]` — Blocks の描画部（viewer/frontend/src/components/blockMsaRender.ts）を esbuild で束ね、jsdom ＋ canvas スタブの上で
配信中の backend の実データに対して動かす。接合一覧 → カード → 遺伝子の並び → 塩基の窓 → 系統樹のまとめ（スライダ）／表示範囲の木 → 閉じる、
を押して例外を数える（0 で終了コード 0）。描画の見た目は検査しないが、一行関数に `//` 注記を差し込んで後半を消したような
「TypeScript は通るが実行で落ちる」誤りを拾う。初回は tests/smoke に jsdom を npm で入れる（node_modules は無視）。

`tests/smoke/homol.mjs`（run.sh から呼ばれる）はグラフ画面の Homology を画面なしの Chromium（puppeteer-core、WebGL はソフトウェア描画）で動かす。
OFF の間は `/api/homol` を要求しないこと、ON で線と札が出ること、線に重ねると詳細、クリックで遠い端へ移ること、
`homolcap=5` で間引きの札が出ること、OFF に戻すと要求が止まることを確かめる。Chromium が見つからなければ SKIP（`AMIPA_CHROME` で指定）。

`tests/smoke/genelist.mjs`（run.sh から呼ばれる）は Linear の遺伝子の一覧（Genes）を同じく画面なしの Chromium で動かす。
横軸の中ほど（全体の 1/20、30 万まで）に絞って Genes を開き、一覧が出ること、見出しの並べ替え、Show と名前の絞り込み、
行のホバーで Linear の重ね（`#tv_ov`）に範囲が描かれること、クリックでその遺伝子へ移って一覧が追従することを確かめる。
遺伝子の無い DB・写しが多すぎる範囲では、理由が出て例外が無いことだけを見る。
