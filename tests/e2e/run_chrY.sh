#!/bin/bash
# 一気通貫の回帰試験: GFA → DB → `amipa check` が全部 ok になるか。
# 段の連結・サイドカーの生成・再開の判定が壊れていないかを、実際に走らせて確かめる。
#
#   ./run_chrY.sh --gfa /path/chrY.gfa [--out DIR] [--reads S=GAF] [--band F] [--gene F] [--gff-dir D] [--insann-lib FASTA] [--genes-format 5|6]
#   ./run_chrY.sh --gfa ... --runner apptainer   # 焼いたイメージで（既定はホストの python）
#   ./run_chrY.sh --gfa ... --decomposer bubblefinder   # バブル分解器を指定（既定は前処理の既定）
#
# chrY で 2〜4 分。所要とメモリの目安は examples/chrY/README.md。
set -uo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(cd "$HERE/../.." && pwd)

GFA=""; OUT=""; RUNNER=host; THREADS=${THREADS:-8}; NAME=chrY
PREP_SIF=${PREP_SIF:-$REPO/sif/amipa-prep.sif}
VIEW_SIF=${VIEW_SIF:-$REPO/sif/amipa-viewer.sif}
PY=${PY:-python3}
EXTRA=()
while [ $# -gt 0 ]; do
  case "$1" in
    --gfa) GFA=$2; shift 2 ;;
    --out) OUT=$2; shift 2 ;;
    --name) NAME=$2; shift 2 ;;
    --runner) RUNNER=$2; shift 2 ;;
    --threads) THREADS=$2; shift 2 ;;
    --reads|--band|--gene|--region|--region-ref|--decomposer|--flood|--gff-dir|--gff-index|--insann-lib|--genes-format) EXTRA+=("$1" "$2"); shift 2 ;;
    *) echo "不明な引数: $1" >&2; exit 2 ;;
  esac
done
[ -n "$GFA" ] || { echo "--gfa が要る" >&2; exit 2; }
OUT=${OUT:-$(mktemp -d -t amipa-e2e-XXXX)/$NAME.amipa}
TMP=${TMPDIR:-/tmp}/amipa-e2e-$$
mkdir -p "$TMP"
trap 'rm -rf "$TMP"' EXIT

echo "##### e2e: $GFA → $OUT  (runner=$RUNNER, threads=$THREADS)"
t0=$SECONDS
case "$RUNNER" in
  host)
    "$PY" "$REPO/prep/amipa_prep/cli.py" run --gfa "$GFA" --out "$OUT" --name "$NAME" \
        --threads "$THREADS" --tmp "$TMP" "${EXTRA[@]}" ;;
  apptainer)
    apptainer exec --cleanenv -B "$(dirname "$GFA"):/in:ro" -B "$(dirname "$OUT"):/out" \
        -B "$TMP:/scratch" "$PREP_SIF" \
        amipa prep run --gfa "/in/$(basename "$GFA")" --out "/out/$(basename "$OUT")" \
        --name "$NAME" --threads "$THREADS" --tmp /scratch "${EXTRA[@]}" ;;
  *) echo "--runner は host か apptainer" >&2; exit 2 ;;
esac
rc=$?
[ $rc -eq 0 ] || { echo "NG  前処理が rc=$rc で終わった"; exit 1; }
echo "  前処理 $((SECONDS - t0)) 秒"

echo "-- amipa check"
if [ -x "$(command -v node)" ] && [ -f "$REPO/viewer/backend/dist/check.js" ]; then
  DB_DIR="$OUT" node "$REPO/viewer/backend/dist/check.js" | tee "$TMP/check.log"
elif [ -f "$VIEW_SIF" ]; then
  apptainer exec --cleanenv -B "$OUT:/data:ro" "$VIEW_SIF" amipa check | tee "$TMP/check.log"
else
  echo "NG  check を走らせる手段が無い（viewer をビルドするか SIF を用意する）"; exit 1
fi
grep -q "RESULT: OK" "$TMP/check.log" || { echo "NG  amipa check が OK でない"; exit 1; }

echo "-- trav（Traversals の錨・通過）"
"$PY" - "$OUT/$NAME.db.trav" <<'PYEOF' || { echo "NG  .trav が足りない"; exit 1; }
import sqlite3, sys
c = sqlite3.connect(f"file:{sys.argv[1]}?mode=ro", uri=True)
n = c.execute("select count(*) from trav").fetchone()[0]; arrs = {r[0] for r in c.execute("select name from arrays")}; nsup = c.execute("select count(*) from super").fetchone()[0]
meta = dict(c.execute("select key, value from meta"))
need = {"x_of_dense", "dense_of_x", "xbp", "x_fill"}
print(f"  通過 {n:,}  座標 {meta.get('R')}  錨 強 {meta.get('strong')}  スーパーノード {nsup:,}  配列 {sorted(arrs)}")
sys.exit(0 if n > 0 and need <= arrs and nsup > 0 else 1)
PYEOF
echo "  OK"

echo "-- nodescale（既定のノードの長さ。work/nodescale.json と manifest の display）"
"$PY" - "$OUT" <<'PYEOF' || { echo "NG  nodescale の結果が無い"; exit 1; }
import json, sys, pathlib
o = pathlib.Path(sys.argv[1]); r = json.loads((o / "work" / "nodescale.json").read_text()); m = json.loads((o / "manifest.json").read_text())
d = (m.get("display") or {}).get("node_scale")
print(f"  倍率 {r['node_scale']}  窓 {r['windows']}/{r['windows_planned']}  {r['secs']} 秒  manifest {d}")
ok = r["windows"] > 0 and r["node_scale"] is not None and not r["partial"] and (d == r["node_scale"] if r["node_scale"] < 1 else d is None)
sys.exit(0 if ok else 1)
PYEOF
echo "  OK"

echo "-- 再開の判定（もう一度走らせて、全段が「変更なし」で飛ぶか）"
if [ "$RUNNER" = host ]; then
  "$PY" "$REPO/prep/amipa_prep/cli.py" run --gfa "$GFA" --out "$OUT" --name "$NAME" \
      --threads "$THREADS" --tmp "$TMP" "${EXTRA[@]}" > "$TMP/again.log" 2>&1
  # bundle は毎回作り直す仕様なので、それ以外が飛べば正しい
  # ★「[段] 変更なし → 飛ばす」の行も同じ形なので、それを除いた上で段の行が残るかを見る
  #   （以前は除いていなかったので、全段が正しく飛んでも NG と出ていた）。tiled も対象に含める。
  if grep -E "^\[amipa .*\] \[(distill|decompose|lod|layout|emit|trav|tiled|nodescale)\]" "$TMP/again.log" | grep -qv "変更なし"; then
    echo "NG  変えていないのに走り直した段がある:"
    grep -E "\[(distill|decompose|lod|layout|emit|trav|tiled|nodescale)\]" "$TMP/again.log" | grep -v "変更なし"; exit 1
  fi
  echo "  OK  全段「変更なし」で飛んだ"
fi

echo
echo "===== PASS  出力: $OUT  ($((SECONDS - t0)) 秒)"
