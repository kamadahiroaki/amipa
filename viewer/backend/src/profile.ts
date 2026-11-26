// demo-workers（11-26）: 配信の規模の一式（AMIPA_PROFILE）。server.ts の最初の import で読み、ほかのモジュールが env を読む前に既定値を入れる。
//   明示した env（AMIPA_DB_WORKERS=3 など）は上書きしない。worker は起動時の process.env を写すので、worker の側にも効く。
//   値の根拠は amipa/docs/deploy.md の「複数の人が使う配信」と amipa-lab/notes/demo-server-workers-2026-11.md
//
//   demo-8c32g  … 8 コア・32 GB。全ゲノム 2 本（ヒト v1・v2）を含む 6 DB を想定
//   demo-16c64g … 16 コア・64 GB
//   local       … 1 人で使う手元の配信（今までの既定のまま。何も入れない）
type Preset = Record<string, string>
const PRESETS: Record<string, Preset> = {
  'demo-8c32g': {
    AMIPA_DB_WORKERS: '3',            // グラフのタイル（/nodes・/edges）。I/O 待ちが主なのでコア数より少なめで足りる
    AMIPA_TRAV_WORKERS: '3',          // Linear の計算（CPU）。配列は共有（sharedState.ts）なので本数を増やしてもメモリは増えにくい。うち 1 本は軽い要求のために空けておく（AMIPA_TRAV_LIGHT_RESERVE）
    AMIPA_ROUTE_WORKERS: '2',         // メインで同期に DB を引いていた API（inspector・遺伝子の一覧など）を worker で（routeWorker.ts）
    AMIPA_PY_RUNNERS: '2',
    AMIPA_PY_EXEC_MAX: '3',
    AMIPA_CMP_MAX_RUNNING: '2',
    AMIPA_CACHE_MB: '64',             // SQLite のページキャッシュ（接続 1 本あたり。接続は isolate×DB の数だけある）
    AMIPA_XTILES_CACHE_MB: '32',
    AMIPA_SIDECAR_MEM_MAX: '0',       // サイドカーを isolate ごとにメモリへ写さない（OS のページキャッシュを全 worker で共有する。ローカル SSD 前提）
    AMIPA_DISTILL_MEM_MAX: '0',
    AMIPA_SHARED_MB: '10000',         // 共有の配列の上限。デモの 6 DB で約 8.8 GB（ヒト v2 だけで 5.6 GB）。超えたら使っていない DB から捨てる
    AMIPA_WORKER_HEAP_MB: '3072',     // worker 1 本の V8 ヒープの上限（超えたらその worker だけ落ちて作り直す）
    AMIPA_ADMIT: '1',
    AMIPA_READONLY: '1',
  },
  'demo-16c64g': {
    AMIPA_DB_WORKERS: '6',
    AMIPA_TRAV_WORKERS: '6',
    AMIPA_TRAV_LIGHT_RESERVE: '2',
    AMIPA_ROUTE_WORKERS: '3',
    AMIPA_PY_RUNNERS: '3',
    AMIPA_PY_EXEC_MAX: '4',
    AMIPA_CMP_MAX_RUNNING: '3',
    AMIPA_CACHE_MB: '128',
    AMIPA_XTILES_CACHE_MB: '64',
    AMIPA_SIDECAR_MEM_MAX: '0',
    AMIPA_DISTILL_MEM_MAX: '0',
    AMIPA_SHARED_MB: '16000',
    AMIPA_WORKER_HEAP_MB: '4096',
    AMIPA_ADMIT: '1',
    AMIPA_READONLY: '1',
  },
  local: {},
}
// 空の値（compose の "${AMIPA_DB_WORKERS:-}" のように、未設定を空文字で渡したもの）は未設定として扱う。
//   残すと数値の読みで 0 になり、DB worker が 0 本（メインで読む）になる
for (const k of new Set(Object.values(PRESETS).flatMap(p => Object.keys(p)))) if (process.env[k] === '') delete process.env[k]
export const PROFILE = process.env.AMIPA_PROFILE || ''
export const PROFILE_APPLIED: Record<string, string> = {}
if (PROFILE) {
  const p = PRESETS[PROFILE]
  if (!p) console.warn(`[profile] AMIPA_PROFILE=${PROFILE} は知らない（${Object.keys(PRESETS).join(' / ')}）。既定のまま`)
  else for (const [k, v] of Object.entries(p)) if (process.env[k] == null || process.env[k] === '') { process.env[k] = v; PROFILE_APPLIED[k] = v }
  if (p) console.log(`[profile] ${PROFILE}: ` + Object.entries(PROFILE_APPLIED).map(([k, v]) => `${k}=${v}`).join(' '))
}
