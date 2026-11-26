// 実行中の Traversals の要求を途中で止める（11-12）。以前は worker で走り出した要求は、画面が取り消しても最後まで計算された
//   （グラフを動かすたびの locate が初回 35〜120 秒、その後ろに検索などが並んで 90〜125 秒待った）。
//   メインと worker で 4 バイトの SharedArrayBuffer を共有し、メインは取り消された要求の番号を書く。worker の重い繰り返しは
//   checkCancel() を数千回に 1 回呼び、自分の番号が書かれていたら例外で抜ける（同期の計算は外から割り込めないので、協調して止める）
// 11-26（v2-bugs）: 要求ごとの時間の上限も同じ検査点で見る。上限を過ぎたら TravTimedOut で抜け、画面には 503 と理由を返す。
//   ヒト v2（464 株）で遺伝子の密度が 900 秒を超えて返らず、画面が「Loading…」のまま止まった（その間、後ろの要求も全部待った）。
//   検査点の無い所（SQL の .all() の中など）で止まらないものは、メイン側（travClient.ts）が上限＋猶予で worker を作り直す
let flag: Int32Array | null = null
let cur = 0
let deadline = 0
export class TravCancelled extends Error { constructor() { super('cancelled') } }
export class TravTimedOut extends Error { constructor(public ms: number) { super(`timed out after ${ms} ms`) } }
let budget = 0
export function setCancelBuffer(buf: SharedArrayBuffer): void { flag = new Int32Array(buf) }
export function beginJob(id: number, budgetMs = 0): void { cur = id; budget = budgetMs > 0 ? budgetMs : 0; deadline = budget ? Date.now() + budget : 0 }
export function endJob(): void { cur = 0; deadline = 0; budget = 0 }
export function checkCancel(): void {
  if (flag && cur && Atomics.load(flag, 0) === cur) throw new TravCancelled()
  if (deadline && Date.now() > deadline) throw new TravTimedOut(budget)
}
/** 残り時間（ms）。上限が無ければ Infinity。重い前計算を始める前に「間に合わないなら近似へ」を決めるのに使う */
export function timeLeft(): number { return deadline ? deadline - Date.now() : Infinity }
