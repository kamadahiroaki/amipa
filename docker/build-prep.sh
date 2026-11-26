#!/bin/bash
# amipa-prep イメージの中身を作る。**Dockerfile と Apptainer def の両方がこれを呼ぶ**（手順の単一の正）。
#   $1 = リポジトリのルート（build context） 既定 /src
#   $2 = 配置先                              既定 /opt/amipa
#
# ①バブル分解器（BubbleFinder、任意で Billi） ②Rust core(emit_core/reads_core/tiled_core/cds_core)を wheel 化
# ③Python 依存 ④コード配置。
# ネットワークが要る（conda-forge/bioconda、GitHub、PyPI / crates.io）。
#
# AMIPA_WITH_BILLI=1 のときだけ Billi を焼いて入れる（既定 0）。Billi のリポジトリにはライセンスの表示が無く
# （2026-11-16 確認）再配布の許諾が無いので、公開するイメージには入れない。手元で使うイメージだけ 1 にする。
set -euo pipefail

SRC=${1:-/src}
APP=${2:-/opt/amipa}
BUBBLEFINDER_VERSION=${BUBBLEFINDER_VERSION:-1.1.0}   # bioconda。検証に使っている版に固定（GPL-3.0）。11-17: 1.0.5 → 1.1.0（chrY・ecoli50 で分解の出力がバイト一致）
MICROMAMBA_VERSION=${MICROMAMBA_VERSION:-2.0.5-0}
AMIPA_WITH_BILLI=${AMIPA_WITH_BILLI:-0}
AMIPA_WITH_INSANN=${AMIPA_WITH_INSANN:-0}            # 1 なら insann 段の道具（RepeatMasker・minimap2）と Dfam の curated 版を入れる
REPEATMASKER_VERSION=${REPEATMASKER_VERSION:-4.1.6}
MINIMAP2_VERSION=${MINIMAP2_VERSION:-2.28}
RMBLAST_VERSION=${RMBLAST_VERSION:-2.14.1}            # モジュールの RepeatMasker 4.1.6 と同じ
DFAM_CURATED_MD5=${DFAM_CURATED_MD5:-6733238e45c8e77c6bd49359b1d87637}   # Dfam 3.8 Dfam_curatedonly.embl.gz
BILLI_REPO=${BILLI_REPO:-https://github.com/at-cg/billi.git}
BILLI_COMMIT=${BILLI_COMMIT:-75e203f}      # 検証に使っている版に固定

echo "[build-prep] 1/4 バブル分解器"
# BubbleFinder: bioconda の版をそのまま /opt/bubblefinder に入れる（共有ライブラリも conda の物を使うので
# 単体のバイナリだけ持ち出すと動かない）。micromamba は使い終わったら消す。
curl -sSfL -o /tmp/micromamba \
  "https://github.com/mamba-org/micromamba-releases/releases/download/${MICROMAMBA_VERSION}/micromamba-linux-64"
chmod 0755 /tmp/micromamba
MAMBA_ROOT_PREFIX=/tmp/mamba /tmp/micromamba create -y -q -p /opt/bubblefinder \
  -c conda-forge -c bioconda "bubblefinder=${BUBBLEFINDER_VERSION}"
# ★引数なしの BubbleFinder は使い方を出して終了コード 1 になる（pipefail の下で `| grep` すると止まる）。--help は 0
/opt/bubblefinder/bin/BubbleFinder --help >/dev/null
if [ "$AMIPA_WITH_INSANN" = 1 ]; then
  # insann 段（株の側の挿入配列の分類）の道具: RepeatMasker（rmblast・TRF・famdb の依存の h5py を含む）と minimap2。
  #   別の場所（/opt/insann）に入れ、PATH には足さない（conda の python が前に出ないように）。cli は AMIPA_REPEATMASKER・AMIPA_MINIMAP2 で呼ぶ。
  #   ★famdb の区画（Libraries/famdb/*.h5）は入れない（大きい。Dfam の版も利用者が選ぶ）。反復ライブラリは --insann-lib の FASTA だけを使う。
  #   同梱するのは Dfam 3.8 の curated 版（EMBL、CC0 1.0、23 MB）だけで、insann_lib.py で系統を絞った FASTA を作る元にする
  echo "[build-prep]   insann: RepeatMasker ${REPEATMASKER_VERSION}・minimap2 ${MINIMAP2_VERSION}"
  # bioconda に RepeatMasker 4.1.6 は無い（4.1.5・4.1.7p1…）ので、本体は配布元の tarball、依存（perl・rmblast・TRF・h5py）と minimap2 は bioconda から
  MAMBA_ROOT_PREFIX=/tmp/mamba /tmp/micromamba create -y -q -p /opt/insann \
    -c conda-forge -c bioconda perl python h5py "rmblast=${RMBLAST_VERSION}" trf "minimap2=${MINIMAP2_VERSION}"
  rm -rf /opt/insann/pkgs
  mkdir -p /opt/insann/share
  curl -sSfL --retry 5 --retry-delay 10 "https://www.repeatmasker.org/RepeatMasker/RepeatMasker-${REPEATMASKER_VERSION}.tar.gz" | tar -xz --no-same-owner -C /opt/insann/share
  RMDIR=/opt/insann/share/RepeatMasker
  # ★configure は走らせない: 4.1.6 の configure は famdb の root 区画（Dfam 3.8 で 71 GB）が無いと止まる（取りに行くか尋ねる）。
  #   insann は -lib の FASTA だけを使うので famdb は要らない。configure がしていたことのうち要るのは
  #   (1) perl のスクリプトの #! を書き換える (2) 検索エンジンと TRF の場所 だけで、(2) は RepeatMaskerConfig.pm の
  #   環境変数の上書き（RMBLAST_DIR・TRF_PRGM）で渡す（%environment）。エンジンは insann_build が -e rmblast で選ぶ
  grep -rlI '^#!.*perl' "$RMDIR" | while read -r f; do
    head -1 "$f" | grep -q '^#!.*perl' && sed -i '1s|^#!.*perl.*$|#!/opt/insann/bin/perl|' "$f"; done
  chmod 0755 "$RMDIR/RepeatMasker" "$RMDIR/ProcessRepeats"
  ln -sf "$RMDIR/RepeatMasker" /opt/insann/bin/RepeatMasker
  rm -f "$RMDIR"/Libraries/famdb/*.h5 "$RMDIR"/Libraries/Dfam.h5 "$RMDIR"/Libraries/RepeatMaskerLib.h5
  # configure が書く値（LIBDIR・RMBLAST_DIR・TRF_PRGM・既定のエンジン）を RepeatMaskerConfig.pm に直接書く
  #   （ProcessRepeats は LIBDIR を compile 時に `use lib` で読むので、環境変数の上書きでは届かない）
  python3 - "$RMDIR/RepeatMaskerConfig.pm" "$RMDIR/Libraries" <<'PY'
import re, sys
p, lib = sys.argv[1], sys.argv[2]; s = open(p).read()
for k, v in (("LIBDIR", lib), ("RMBLAST_DIR", "/opt/insann/bin"), ("TRF_PRGM", "/opt/insann/bin/trf"), ("DEFAULT_SEARCH_ENGINE", "rmblast")):
    m = re.search(r"'" + k + r"' => \{.*?'value' => ''", s, re.S)
    if not m: sys.exit(f"RepeatMaskerConfig.pm に {k} の 'value' => '' が無い")
    s = s[:m.end() - 2] + "'" + v + "'" + s[m.end():]
open(p, "w").write(s)
PY
  mkdir -p "$RMDIR/Libraries/famdb" "$RMDIR/Libraries/general"   # 空でよい（famdb は Taxonomy が場所の実在だけを見る。general があれば -lib のとき famdb から is.lib を作りに行かない。-no_is なので is.lib は使わない）
  export RMBLAST_DIR=/opt/insann/bin TRF_PRGM=/opt/insann/bin/trf LIBDIR=$RMDIR/Libraries
  mkdir -p /opt/dfam
  curl -sSfL --retry 5 --retry-delay 10 -o /opt/dfam/Dfam_curatedonly.embl.gz "https://www.dfam.org/releases/Dfam_3.8/families/Dfam_curatedonly.embl.gz"
  curl -sSfL --retry 5 --retry-delay 10 -o /opt/dfam/Dfam_3.8_relnotes.txt "https://www.dfam.org/releases/Dfam_3.8/relnotes.txt"
  echo "${DFAM_CURATED_MD5}  /opt/dfam/Dfam_curatedonly.embl.gz" | md5sum -c -
  # 試し: 小さな配列を同梱の Dfam から作ったライブラリで RepeatMasker にかける（famdb の区画が無くても -lib で動くこと）
  python3 "$SRC/prep/amipa_prep/insann_lib.py" --embl /opt/dfam/Dfam_curatedonly.embl.gz \
    --lineage "root;cellular organisms;Eukaryota;Opisthokonta;Metazoa;Eumetazoa;Bilateria;Deuterostomia;Chordata;Craniata;Vertebrata;Gnathostomata;Teleostomi;Euteleostomi;Sarcopterygii;Dipnotetrapodomorpha;Tetrapoda;Amniota;Mammalia;Theria;Eutheria;Boreoeutheria;Euarchontoglires;Primates;Haplorrhini;Simiiformes;Catarrhini;Hominoidea;Hominidae;Homininae;Homo;Homo sapiens" \
    --out /tmp/rmtest.lib.fa
  awk '/^>/{n++} n==1' /tmp/rmtest.lib.fa | sed '1s/.*/>q/' > /tmp/rmtest.fa
  ( cd /tmp && /opt/insann/bin/RepeatMasker -e rmblast -lib /tmp/rmtest.lib.fa -no_is -norna -xsmall -pa 1 /tmp/rmtest.fa >/tmp/rmtest.log 2>&1 ) \
    || { cat /tmp/rmtest.log; exit 1; }
  grep -q " q " /tmp/rmtest.fa.out || { echo "RepeatMasker の試しで当たりが無い"; cat /tmp/rmtest.log /tmp/rmtest.fa.out; exit 1; }
  /opt/insann/bin/minimap2 --version
  rm -rf /tmp/rmtest*
  chmod -R a+rX /opt/insann /opt/dfam
fi
rm -rf /tmp/micromamba /tmp/mamba /opt/bubblefinder/pkgs
chmod -R a+rX /opt/bubblefinder
echo "[build-prep]   -> /opt/bubblefinder/bin/BubbleFinder ($BUBBLEFINDER_VERSION)"
if [ "$AMIPA_WITH_BILLI" = 1 ]; then
  rm -rf /tmp/billi && git clone -q "$BILLI_REPO" /tmp/billi
  ( cd /tmp/billi && git checkout -q "$BILLI_COMMIT" && make -j "$(nproc)" >/dev/null )
  install -m 0755 /tmp/billi/billi /usr/local/bin/billi
  rm -rf /tmp/billi
  billi decompose --help >/dev/null
  echo "[build-prep]   -> $(command -v billi) ($BILLI_COMMIT)"
else
  echo "[build-prep]   Billi は入れない（AMIPA_WITH_BILLI=1 で入れる。既定の分解器は AMIPA_DECOMPOSER で決める）"
fi

echo "[build-prep] 2/4 Rust core"
export CARGO_HOME=${CARGO_HOME:-/tmp/cargo}
# ★Rust の版は Cargo.lock を書いた側（開発機）と揃える。古いと lock を読めない
#   （新しい crate は edition2024 を要求する）。maturin も同時代の物にする。
pip install --no-cache-dir maturin==1.14.1 >/dev/null
mkdir -p /tmp/wheels
for c in emit_core reads_core tiled_core cds_core homol_core trav_core; do
  ( cd "$SRC/prep/core/$c" && maturin build --release --out /tmp/wheels >/dev/null )
  echo "[build-prep]   -> $c ok"
done

echo "[build-prep] 3/4 Python 依存"
pip install --no-cache-dir -r "$SRC/docker/requirements.txt"
pip install --no-cache-dir /tmp/wheels/*.whl
python3 -c "import emit_core, reads_core, tiled_core, cds_core, homol_core, trav_core, numpy, scipy, numba, infomap, Bio, zstandard; print('[build-prep]   imports ok')"
python3 -c "import cds_core; assert hasattr(cds_core, 'GffParser') and hasattr(cds_core, 'lof_run') and hasattr(cds_core, 'var_run'); print('[build-prep]   cds_core ok')"

echo "[build-prep] 4/4 コード配置"
mkdir -p "$APP/prep"
cp -r "$SRC/prep/amipa_prep" "$APP/prep/amipa_prep"
# ★ホストの umask がそのまま入るとコンテナの実行ユーザから読めない。全ユーザ可にする。
# ★NOTICE とライセンス全文が入らないまま焼けると頒布の条件を満たせないので、失敗させる。
#   prep は GPL-3.0-or-later（GPL 第4条が全文の添付を要求する）。
install -m 0644 "$SRC/NOTICE"  "$APP/NOTICE"
install -m 0644 "$SRC/LICENSE" "$APP/LICENSE"
chmod -R a+rX "$APP"
rm -rf /tmp/wheels "${CARGO_HOME}" "$APP"/prep/amipa_prep/__pycache__
echo "[build-prep] done: $(du -sh "$APP" | cut -f1)"
