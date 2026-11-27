#!/bin/bash
# Rust 版の塩基の段（N-API アドオン）を焼いて viewer/backend/native/msa_core.node に置く。
#   cargo が要る（無ければ何もせず終わる＝viewer は JS 版で動く）。AMIPA_REQUIRE_RUST=1 なら cargo が無いと失敗にする
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
OUT=${1:-$HERE/../../backend/native}
if ! command -v cargo >/dev/null 2>&1; then
  if [[ "${AMIPA_REQUIRE_RUST:-0}" == "1" ]]; then echo "[msa_core] cargo が無い" >&2; exit 1; fi
  echo "[msa_core] cargo が無いので焼かない（塩基の段は JS 版で計算する）"; exit 0
fi
( cd "$HERE" && cargo build --release --locked 2>&1 | tail -3 )
mkdir -p "$OUT"
cp "$HERE/target/release/libmsa_core.so" "$OUT/msa_core.node.tmp" && mv "$OUT/msa_core.node.tmp" "$OUT/msa_core.node"
echo "[msa_core] $OUT/msa_core.node"
