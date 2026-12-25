#!/usr/bin/env python3
"""amipa prep — GFA から AMIPA の DB（多層 SQLite ＋ サイドカー）を作る。

    # 最後まで通す（distill → decompose → lod → layout → emit → trav → … → tiled → bundle）
    amipa prep run --gfa graph.gfa --out mygraph.amipa --threads 16

    # 注釈やリードも同じ 1 コマンドで
    amipa prep run --gfa graph.gfa --out mygraph.amipa \
        --band cytoBand.hg38.txt.gz --gene gencode.v50.gtf.gz \
        --region chm13.regions.bed --region-ref chm13 \
        --reads HG002=HG002.gaf

    # 後から足す（DB は作り直さない）
    amipa prep add-annot --out mygraph.amipa --gene gencode.v50.gtf.gz
    amipa prep add-reads --out mygraph.amipa --reads HG002=HG002.gaf

    # 表示名と出所（manifest.json の label・provenance。DB は作り直さない）・名前の付け替え
    amipa prep relabel --out mygraph.amipa --label "HPRC v1.0 · Minigraph-Cactus · GRCh38 · 90 haplotypes" \
        --source-url https://... --source-note "full graph, not clip"
    amipa prep relabel --out mygraph.amipa --credits credits.json      # 出典と引用（画面の Sources & citation）
    amipa prep rename --out mygraph.amipa --name hprc-v1.0-mc-grch38   # → hprc-v1.0-mc-grch38.amipa/hprc-v1.0-mc-grch38.db*

    # 途中から・一段だけやり直す
    amipa prep status --out mygraph.amipa
    amipa prep run --out mygraph.amipa --from layout      # layout 以降を作り直す
    amipa prep run --out mygraph.amipa --only emit        # emit だけ
    # ジョブスケジューラで回すとき: 資源の目安を見てから、自分の環境の書式で
    # ジョブスクリプトを書き、その中で上の run（必要なら --only <段>）を呼ぶ。
    amipa prep plan --gfa graph.gfa --out mygraph.amipa  # 段ごとのスロット/メモリ/時間の目安
    #                                                      雛形は examples/hpc/

再開: 段ごとに「コマンド行と入力ファイルの署名（大きさ・更新時刻）」から鍵を作って
state.json に記録する。次回は鍵と出力の実在を照合し、変わっていない段は飛ばす。
後段の鍵はその段の入力ファイルの署名を含むので、前段が実際に出力を書き換えたときだけ
後段も走り直す。出力を変えない値（メモリ予算・一時領域の場所・スレッド数）は鍵に入れない。

環境に依存する選択肢:
  --tmp        DB 本体を組む一時領域。既定は $TMPDIR → /tmp → <out>/work/tmp のうち
               空きが足りる最初のもの。共有ファイルシステムを選ぶと警告する
               （動くが SQLite のランダム書き込みが桁で遅くなる）。
  --threads    バブル分解とレイアウトに効く（lod は再現性のため常に 1 スレッド）。
  --mem-gib    レイアウトのメモリ予算。既定は使えるメモリの 60%。
  --template   emit が表の定義を読む空の DB。既定は同梱のもの。
"""
from __future__ import annotations   # 型注釈を遅延評価（Python 3.9 で `str | None` を書けるように）

import argparse
import glob
import sqlite3
import hashlib
import json
import os
import shlex
import shutil
import subprocess
import sys
import time
import tempfile
from pathlib import Path

PKG = Path(__file__).resolve().parent                  # …/prep/amipa_prep
sys.path.insert(0, str(PKG))
from pathnames import resolve_ref_distill   # noqa: E402  参照の選び方（11-17）
import provenance as prov                    # noqa: E402  表示名・素性・名前の付け替え
DEFAULT_TEMPLATE = PKG / "templates" / "schema.db"
# バブル分解器（既定 bubblefinder）。コンテナは /opt/bubblefinder/bin/BubbleFinder・/usr/local/bin/billi
# （AMIPA_BUBBLEFINDER / AMIPA_BILLI）。povu は 2026-11-16 に外した（時間とメモリがグラフの構造で超線形に膨れる）。
DEFAULT_BILLI = os.environ.get("AMIPA_BILLI") or "billi"
DEFAULT_BUBBLEFINDER = os.environ.get("AMIPA_BUBBLEFINDER") or "BubbleFinder"
DECOMPOSERS = ("bubblefinder", "billi")
# 既定は BubbleFinder（GPL-3.0、イメージに同梱）。Billi は入れ子をより正しく出すが、リポジトリにライセンスの
# 表示が無く再配布できないので、ライセンスが付くまでは選択肢にとどめる（AMIPA_DECOMPOSER=billi で既定にできる）。
DEFAULT_DECOMPOSER = os.environ.get("AMIPA_DECOMPOSER") or "bubblefinder"
if DEFAULT_DECOMPOSER not in DECOMPOSERS:
    DEFAULT_DECOMPOSER = "bubblefinder"

# 実行順。annot / reads は入力が指定された時だけ走る。trav（Traversals の錨・通過）はパスがあれば既定で走る（--no-trav で省く）。
# xdepth（座標ごとのリードの深さ）は reads と trav の両方があるときだけ。genes（株ごとの GFF をパスに写す）は --gff-dir のときだけ。
# ann（参照座標の反復・変異の注釈、Traversals の塩基の段）は --ann-rmsk / --ann-vcf / --ann-bed のときだけ。
# insann（株の側の挿入配列を RepeatMasker＋Dfam と minimap2 で手元で分類、Linear の札）は --insann-lib のときだけ（既定は作らない）。
# tiled は reads の後: 葉層のリード支持(rs)を edges_t に焼き込むため。reads を後から足したら tiled も作り直す
# homol（レイアウトで近い相同な組、homol.py、11-27）は --homol のときだけ。.tiled の格子を使うので tiled の後
# cnvar（ハプロタイプの間のコピー数のばらつき、cn_var.py、12-14）は .tiled と同じ鍵で書くので tiled の後
STAGES = ["distill", "collapse", "decompose", "lod", "layout", "emit", "trav", "refxthin", "genes", "gfunc", "ann", "insann", "annot", "reads", "rlabel", "xdepth", "rcompact", "readsaln", "tiled", "cnvar", "homol", "nodescale", "bundle"]

STATE_VERSION = 1
PREP_REV = prov.prep_version()   # 段の記録と manifest の provenance に残す（分からなければ None）


# ───────────────────────────── 小道具 ─────────────────────────────

_LOG_STREAM = None   # None = 標準出力。plan --json のときは標準エラーへ（JSON だけを標準出力に残す）


def log(msg: str) -> None:
    print(f"[amipa {time.strftime('%H:%M:%S')}] {msg}", flush=True, file=_LOG_STREAM or sys.stdout)


def die(msg: str, code: int = 1):
    print(f"[amipa] ERROR: {msg}", file=sys.stderr, flush=True)
    sys.exit(code)


def sig(p: Path) -> str:
    """入力の署名。ファイル=サイズ:mtime、ディレクトリ=件数:総サイズ:最終mtime。

    ★本体 DB(`*.db`)だけは mtime でなく **emitter が刻んだ素性**(built_at + emitter_rev)を使う。
      DB は後段（reads の索引付与や viewer のノード編集）で**中身が追記されて mtime が動く**が、
      annot から見た「どのグラフのどの emit か」は変わらない。mtime を見ると
      「リードを足しただけでアノテを作り直す」ような無駄な再実行が起きる。
    """
    try:
        # release-2612: コードと一緒に配るファイル（emit のスキーマ供給用テンプレート templates/schema.db など）は中身で署名する。
        #   mtime だとイメージを焼き直すたびに変わり、emit とその後の全段がやり直しになっていた（fly16 で実測）
        try:
            if p.is_file() and PKG in p.resolve().parents:
                import hashlib as _hl   # この関数の後ろの `import hashlib` が名前を局所にするので別名で
                return "pkg" + _hl.sha1(p.read_bytes()).hexdigest()[:16]
        except OSError:
            pass
        if str(p).endswith(".db") and p.is_file():
            import sqlite3
            try:
                con = sqlite3.connect(f"file:{p}?mode=ro", uri=True)
                m = dict(con.execute(
                    "SELECT key,value FROM db_meta WHERE key IN ('built_at','emitter_rev')"))
                con.close()
                if m:
                    return f"db{m.get('built_at')}:{m.get('emitter_rev')}:{p.stat().st_size}"
            except Exception:
                pass                      # 読めないときは通常のファイル署名に落ちる
        if str(p).endswith(".reads") and p.is_file():
            # ★リード索引は、中身（サンプルとチャンク）で署名する（scale, 11-21）。rcompact 段が node_reads を詰め直すと
            #   ファイルの mtime は変わるが、整列もチャンクも同じ。mtime を見ると詰め直しのたびに rlabel・xdepth がやり直しになる
            import sqlite3, hashlib
            try:
                con = sqlite3.connect(f"file:{p}?mode=ro", uri=True)
                h = hashlib.sha256()
                for q in ("SELECT * FROM read_src ORDER BY sample_no", "SELECT * FROM read_chunk ORDER BY chunk_no"):
                    for r in con.execute(q): h.update(repr(r).encode())
                con.close()
                return f"reads{h.hexdigest()[:16]}"
            except Exception:
                pass                      # 古い形（read_chunk 無し）などは通常のファイル署名
        if p.is_dir():
            n = tot = mt = 0
            for root, _, files in os.walk(p):
                for f in files:
                    st = os.stat(os.path.join(root, f))
                    n += 1
                    tot += st.st_size
                    mt = max(mt, st.st_mtime_ns)
            return f"d{n}:{tot}:{mt}"
        st = p.stat()
        return f"f{st.st_size}:{st.st_mtime_ns}"
    except FileNotFoundError:
        return "missing"


def human(n: float) -> str:
    for u in ("B", "KB", "MB", "GB", "TB"):
        if n < 1024 or u == "TB":
            return f"{n:.1f}{u}"
        n /= 1024
    return ""


def mem_available_gib() -> float:
    """使ってよいメモリの目安(GiB)。

    ★ノードの MemAvailable だけを見てはいけない。AGE の `-l s_vmem` は**仮想メモリの上限**
    (RLIMIT_AS)として効くので、計算ノードに 700GB 空きがあってもジョブは s_vmem で殺される。
    両者の小さい方を採る。
    """
    node = 8.0
    try:
        for line in Path("/proc/meminfo").read_text().splitlines():
            if line.startswith("MemAvailable:"):
                node = int(line.split()[1]) / (1024 * 1024)
                break
    except Exception:
        pass
    try:
        import resource
        soft, _ = resource.getrlimit(resource.RLIMIT_AS)
        if soft not in (resource.RLIM_INFINITY, -1):
            node = min(node, soft / (1024 ** 3))
    except Exception:
        pass
    # ★コンテナの上限。/proc/meminfo は**ホストの**値を返すので、docker/podman の
    #   `--memory` や k8s の limit を見ないと過大評価して OOM kill される。
    for f in ("/sys/fs/cgroup/memory.max",                       # cgroup v2
              "/sys/fs/cgroup/memory/memory.limit_in_bytes"):    # cgroup v1
        try:
            v = Path(f).read_text().strip()
            if v not in ("max", ""):
                lim = int(v) / (1024 ** 3)
                if 0 < lim < 1024 * 1024:      # v1 は「無制限」を巨大な数で表すので弾く
                    node = min(node, lim)
            break
        except Exception:
            continue
    return node


def clamp(v: float, lo: float, hi: float) -> int:
    return int(max(lo, min(hi, v)))


def fs_type(p: Path) -> str:
    try:
        return subprocess.run(["stat", "-f", "-c", "%T", str(p)],
                              capture_output=True, text=True, timeout=20).stdout.strip()
    except Exception:
        return "?"


NETWORK_FS = ("lustre", "nfs", "gpfs", "cifs", "fuseblk", "beegfs", "smb2")


def resolve_tmp(explicit, out_dir: Path, gfa: Path | None,
                purpose: str = "build", need_factor: float = 3.0) -> Path:   # release-2612: 6 → 3（hapcov1 の本体＋spill は全ゲノム v1 で GFA の 3 倍、v2 で 1.8 倍）
    """一時領域を決める。**用途ごとに別々に呼ぶ**（purpose="build" / "spill"）。

    ★明示（--tmp / --spill）されていれば**それをそのまま使う**（候補探索はしない）。
      本番のジョブスクリプトからは常に明示するのが前提で、以下の探索は
      「手元で気軽に試すとき」のための保険。
    探索順: $TMPDIR（スケジューラがジョブ専用に用意することが多い） → /tmp
            → <out>/work/tmp（出力と同じ場所。速くはないが容量はある）
    空きが目安(GFA×need_factor)に足りない候補は飛ばし、最後の候補は足りなくても使って警告する。
    共有FS を選んだ場合も警告する（用途によっては正しい選択なので止めはしない）。

    用途による違い:
      build … ④の DB を組む場所。**ランダム書込**なのでローカルが要る。必要量 ≒ 最終 DB
      spill … リボン/多重度の disk streaming。**順次書き**なので共有FSでも実害が小さく、
              必要量が桁違いに大きいことがある（MC v2 実測で最大 2.3TB）
    """
    need = max(2 * 1024 ** 3, int((gfa.stat().st_size if gfa else 0) * need_factor))
    cands = []
    if explicit:
        cands.append(("明示指定", Path(explicit)))
    else:
        if os.environ.get("TMPDIR"):
            cands.append(("$TMPDIR", Path(os.environ["TMPDIR"])))
        cands.append(("/tmp", Path("/tmp")))
        cands.append(("<out>/work/tmp", out_dir / "work" / "tmp"))

    for label, d in cands:
        try:
            d.mkdir(parents=True, exist_ok=True)
            free = shutil.disk_usage(d).free
        except Exception as e:
            log(f"一時領域の候補 {label}={d} が使えない ({e})")
            continue
        if free < need and label != "明示指定" and len(cands) > 1 and d != cands[-1][1]:
            log(f"{purpose}用 {label}={d} は空き {human(free)} < 目安 {human(need)} → 次の候補へ")
            continue
        ft = fs_type(d)
        if ft in NETWORK_FS and purpose == "build":
            log(f"⚠ build 用 {d} は共有FS({ft})。④の SQLite ランダム書込がネットワーク律速になる。")
            log("  ノードローカルの速いディスクを --tmp で指すと桁で速くなる。")
        if free < need:
            log(f"⚠ {purpose}用 {d} の空きが {human(free)}（目安 {human(need)}）。途中で失敗しうる。")
        log(f"{purpose}用の一時領域: {d}（{label}, 空き {human(free)}, fs={ft}）")
        return d
    die(f"使える一時領域が無い（--{'tmp' if purpose == 'build' else 'spill'} で指定する）")


# ───────────────────────────── バンドル ─────────────────────────────

class Bundle:
    """出力ディレクトリ 1 個 = バンドル 1 個。viewer にはこのディレクトリを渡す。

        <out>/
          <name>.db                    本体（多層 SQLite）
          <name>.db.distill/           MSA 用（**実体ディレクトリ**。symlink にしない）
          <name>.db.annot              アノテ（--band/--gene/--region 指定時）
          <name>.db.tiled              描画用タイル索引（既定で作る。--no-tiled で省く）
          <name>.db.trav               Traversals の錨・座標・通過（既定で作る。--no-trav で省く）
          <name>.db.xdepth             座標ごとのリードの深さ（--reads と trav があるとき）
          <name>.db.genes              株ごとの遺伝子（--gff-dir のとき）
          <name>.db.ann                参照座標の反復・変異の注釈（--ann-* のとき）
          reads/                       リード実体（seekable zstd の GAF。--reads 指定時）
          manifest.json                版・能力・sha256
          work/                        中間物（typed/npz/pvst/tree）と log。部分やり直しに要る
          state.json                   段の完了記録（再開用）
    """

    def __init__(self, out: Path, name: str | None = None, gfa: Path | None = None):
        self.root = out.resolve()
        self.work = self.root / "work"
        self.logs = self.work / "log"
        self.name = name or self._infer_name(gfa)
        # ★本体は `<name>.db`。以前は `<name>.layered.db` だった（多層なのは中身の話で、
        #   ファイル名に出す意味が無い）。既存 DB は旧名のまま読める。
        self.db = self.root / f"{self.name}.db"
        self.distill = Path(str(self.db) + ".distill")
        self.annot = Path(str(self.db) + ".annot")
        self.tiled = Path(str(self.db) + ".tiled")     # 描画用タイル索引（tile_index.py）
        self.tiledx = Path(str(self.db) + ".tiledx")   # タイルと同じ鍵のノードの合意座標（tiled_x.py、11-12）
        self.tiledcn = Path(str(self.db) + ".tiledcn") # タイルと同じ鍵のコピー数のばらつき（cn_var.py、12-14）
        self.nodescale = self.work / "nodescale.json"  # 既定のノードの長さの倍率の測定（node_scale.py、manifest の display.node_scale へ）
        self.trav = Path(str(self.db) + ".trav")       # Traversals の錨・座標・通過（trav_build.py ほか）
        self.travx = Path(str(self.db) + ".travx")     # 範囲の索引と配列ファイル .travx.arr（trav_xindex.py、11-12）
        self.linlod = Path(str(self.db) + ".linlod")   # Linear の広い窓の詳細度の段（trav_linlod.py、11-26）
        self.xtiles = Path(str(self.db) + ".xtiles")   # 通過のトークンのタイル（trav_xtiles.py、11-12）
        self.refx = Path(str(self.db) + ".refx")       # パスの座標 → 合意座標の索引（trav_refx.py、11-16。Linear の地点の一覧の go）
        self.excl = Path(str(self.db) + ".excl")       # 除外コンティグの通過（trav_excl.py、11-22。Linear のコンティグの道筋で重なりを出す）
        self.cnv = Path(str(self.db) + ".cnv")         # Linear のコピー数（trav_cnv.py、12-14。trav 段の中で trav_excl.py が呼ぶ／upgrade --only cnv）
        self.anc = Path(str(self.db) + ".anc")         # 葉 → 各層の祖先（anc_build.py、11-12）
        self.xdepth = Path(str(self.db) + ".xdepth")   # 座標ごとのリードの深さ（reads_xdepth.py）
        self.segnames = Path(str(self.db) + ".segnames")   # 内部名 n<整数> ↔ 元のセグメント名（segnames_build.py。整数でない id のグラフだけ）
        self.rlabel = Path(str(self.db) + ".rlabel")   # リードのラベル（reads_labels.py。例: 父由来・母由来）
        self.genes = Path(str(self.db) + ".genes")     # 株ごとの遺伝子（genes_build.py --project）
        self.gsearch = Path(str(self.db) + ".gsearch") # 遺伝子検索の索引（gsearch_build.py、11-12）
        self.genex = Path(str(self.db) + ".genex")     # 遺伝子レーンの索引（genex_build.py、11-12）
        self.gdens = Path(str(self.db) + ".gdens")     # 遺伝子の密度のピラミッド（gene_density.py、11-26）
        self.gfunc = Path(str(self.db) + ".gfunc")     # 遺伝子の正式名と機能の分類（gene_func.py、12-11。NCBI Gene＋GO、Linear の Genes パネル）
        self.insann = Path(str(self.db) + ".insann")   # 株の側の挿入配列の分類（insann_build.py、11-24）
        self.ann = Path(str(self.db) + ".ann")         # 参照座標の反復・変異の注釈（ann_build.py）。.annot（band/gene/region）とは別
        self.homol = Path(str(self.db) + ".homol")     # レイアウトで近い相同な組（homol.py、11-27。viewer の Homology）
        self.ncol = Path(str(self.db) + ".ncol")       # 本体の nodes の列（emit が書く。ncol.py build でも作れる）
        self.reads_dir = self.root / "reads"
        self.state_path = self.root / "state.json"
        self.tree = self.work / "graph.tree"
        self.typed = self.work / "graph.typed"
        self.npz_prefix = self.work / "graph"          # layout は prefix を取り .npz を付ける
        self.npz = self.work / "graph.npz"
        self.dense_gfa = self.work / "dense.gfa"
        # 畳み込み（--collapse）。distill_src = 元 GFA の中間、collapse_gfa = 畳み込み後の GFA。
        # 畳み込みを使うときは distill_src → collapse → distill という順になり、
        # 以降の段は「畳み込みグラフの distill 中間」だけを見る（下流は変更不要）。
        self.distill_src = self.work / "distill_src"
        self.collapse_gfa = self.work / "collapse.gfa"
        self.collapse_sidecar = Path(str(self.db) + ".collapse")
        # ★畳み込み時の dense GFA は別名にする。元グラフ用の dense.gfa（1 回目の distill が
        #   書く）をバブル分解器が掴むと、元グラフを分解してしまい後段の添字が壊れる。
        self.dense_collapse_gfa = self.work / "dense_collapse.gfa"

    def _infer_name(self, gfa: Path | None) -> str:
        # 既存バンドルなら中の本体、次に state.json、無ければ GFA のファイル名から決める。
        # ★旧名 `*.layered.db` も拾う（先に見る＝既存 DB を開いたときに名前が変わらない）。
        if self.root.is_dir():
            for suf in (".layered.db", ".db"):
                found = sorted(q for q in self.root.glob(f"*{suf}")
                               if q.is_file() and not q.name.endswith((".reads", ".annot", ".tiled",
                                                                       ".hapidx", ".nametri")))
                if found:
                    return found[0].name[: -len(suf)]
            try:
                n = json.loads((self.root / "state.json").read_text()).get("name")
                if n:
                    return n
            except Exception:
                pass
        if gfa is None:
            die(f"--gfa も既存の DB も無いので名前が決まらない: {self.root}")
        n = gfa.name
        for suf in (".gz", ".bgz", ".zst", ".gfa1", ".gfa", ".gbz", ".vg"):
            if n.endswith(suf):
                n = n[: -len(suf)]
        return n

    def mkdirs(self):
        for d in (self.root, self.work, self.logs):
            d.mkdir(parents=True, exist_ok=True)

    # ── 状態 ──
    def load_state(self) -> dict:
        if self.state_path.exists():
            try:
                return json.loads(self.state_path.read_text())
            except Exception:
                log(f"state.json が壊れているので作り直す: {self.state_path}")
        return {"state_version": STATE_VERSION, "name": self.name, "stages": {}}

    def save_state(self, st: dict):
        st["name"] = self.name
        st["updated_at"] = time.strftime("%Y-%m-%dT%H:%M:%S%z")
        tmp = self.state_path.with_suffix(".json.tmp")
        tmp.write_text(json.dumps(st, indent=2, ensure_ascii=False) + "\n")
        tmp.replace(self.state_path)


# ───────────────────────────── 段の定義 ─────────────────────────────

class Stage:
    def __init__(self, name, cmds, inputs, outputs, env=None, note="", mkdirs=(), key_exclude=(), cleanup=(), scratch=None, watch=None):
        self.name = name
        # 鍵に混ぜずに見張る入力 {札: パス}（11-30）。署名は記録の "watch" に別に残し、変わったらやり直す。
        #   鍵に足すと、既存の記録の鍵が一斉に変わって（中身は同じなのに）重い段が 1 回やり直しになるので分けた。
        #   前回の記録に札が無ければ「変更なし」とみなし、そのとき今の署名を書き足す
        self.watch = dict(watch or {})
        # genes-v3 G1: (ファイル, 要る空き) … 段の途中のこのファイルを --tmp（別のファイルシステムで空きがあるとき）に置いて読み書きし、
        #   ["mv", "-f", ファイル, 行き先] の直前に 1 回だけ写し戻す。鍵は元のコマンドで計算する（置き場は出力を変えない）
        self.scratch = scratch
        self.cleanup = list(cleanup)  # 失敗したときに消す途中のファイル（11-17: genes の途中物が 12 GB 残った）
        # 鍵の計算から外すオプション（値が環境で変わるだけで**出力を変えない**もの）。
        # ここに入れないと「何も変えていないのに毎回やり直し」になる。
        self.key_exclude = set(key_exclude)
        self.mkdirs = list(mkdirs)    # 実行前に作るディレクトリ（作らない外部ツールがある）
        self.cmds = cmds              # [[argv], ...] 順に実行
        self.inputs = inputs          # [Path]
        self.outputs = outputs        # [Path]
        self.env = env or {}
        self.note = note

    def key(self, pairs=None, sig_alias=None) -> str:
        """段の鍵。pairs / sig_alias は名前を付け替えた出力一式で「付け替える前の書き方」に戻して比べるため
        （rename_aliases）。pairs = 文字列のパスの置き換え、sig_alias(path, sig) = 付け替えで書き直したファイルの署名を前の値へ"""
        h = hashlib.sha1()
        for c in self.cmds:
            norm, skip = [], False
            for tok in map(str, c):
                if pairs:
                    tok = prov._remap(tok, pairs)
                if skip:                      # 直前が除外オプション → その値も飛ばす
                    skip = False
                    continue
                if tok in self.key_exclude:
                    skip = True
                    continue
                norm.append(tok)
            h.update(("\x00".join(norm) + "\n").encode())
        for k in sorted(self.env):
            h.update(f"{k}={self.env[k]}\n".encode())
        for p in self.inputs:
            sg = sig(Path(p))
            if sig_alias:
                sg = sig_alias(str(p), sg)
            h.update(f"{prov._remap(str(p), pairs) if pairs else p}:{sg}\n".encode())
        return h.hexdigest()[:16]

    def outputs_ok(self) -> bool:
        """出力が揃っているか。要素が `*` を含む文字列なら glob（1 件以上で OK）として扱う。"""
        for o in self.outputs:
            if isinstance(o, str) and "*" in o:
                if not glob.glob(o):
                    return False
                continue
            p = Path(o)
            if not p.exists():
                return False
            if p.is_file() and p.stat().st_size == 0:
                return False
        return True

    def watch_sigs(self) -> dict:
        return {k: sig(Path(p)) for k, p in self.watch.items()}

    def missing_inputs(self) -> list[str]:
        return [str(p) for p in self.inputs if sig(Path(p)) == "missing"]


def _par_workers(a, threads, default_cap: int = 8) -> int:
    """トークンを流す段（lod の hap 重み・emit の帯の走査）の子プロセスの本数（v2-speed）。
    子は spawn（fork しない。AGE はジョブの全プロセスの仮想メモリを足すので、大きな親の fork は本数倍に数えられる）。
    1 本あたり全ゲノム v2 で仮想 約 6 GB（hap 重み）・約 5 GB（帯の走査）。既定は emit が min(スロット, 8)、lod が min(スロット, 4)（lod がジョブのメモリの山のため）。--par-workers で変える"""
    n = getattr(a, "par_workers", None)
    if n is None or int(n) <= 0:
        n = min(int(threads), default_cap)
    return max(1, int(n))


TRAV_WORKERS_MAX = 8   # v2-speed: trav_build の走査の子の数の上限（子 1 本あたり約 1〜2 GB。v2 全ゲノムで測った値は amipa-lab notes）


def trav_workers(threads: int) -> int:
    """trav_build の --workers。環境変数 AMIPA_TRAV_WORKERS があればそれ、無ければ min(--threads, TRAV_WORKERS_MAX)"""
    v = os.environ.get("AMIPA_TRAV_WORKERS")
    return max(1, int(v)) if v else max(1, min(int(threads), TRAV_WORKERS_MAX))


def thread_env(n: int) -> dict:
    """BLAS 系のスレッド数を明示的に縛る。

    ★これを省くと**ジョブが起動しない**（実測）。OpenBLAS はノードのコア数(128)ぶん
    スレッドを作ろうとし、AGE のスロット制限下では pthread_create に失敗して
    「Importing the numpy C-extensions failed / PyCapsule_Import could not import module datetime」
    という**一見無関係なメッセージ**で numpy の import 自体が落ちる。
    """
    n = max(1, int(n))
    # NUMPY_MADVISE_HUGEPAGE=0（2026-11-03）: numpy は大きな配列に MADV_HUGEPAGE を付ける。THP が always・defrag=madvise の計算ノードでは
    #   確保のたびにカーネルが同期的にメモリを詰め直し、混んだノードで時間が 3 倍・10〜20 倍ぶれた（全ゲノム trav: sys 4,030 s → 72 s、
    #   壁 1:45 → 0:38、出力は同一）
    return {"OMP_NUM_THREADS": str(n), "OPENBLAS_NUM_THREADS": str(n),
            "MKL_NUM_THREADS": str(n), "NUMEXPR_NUM_THREADS": str(n),
            "VECLIB_MAXIMUM_THREADS": str(n), "NUMPY_MADVISE_HUGEPAGE": "0"}


def homol_stage(b: Bundle, a, py: str) -> "Stage":
    """homol 段（build_stages と upgrade --only homol が共用）"""
    tmp = str(b.homol) + ".tmp"
    cmd = [py, str(PKG / "homol.py"), "--db", str(b.db), "--out", tmp, "--threads", str(max(1, int(a.threads))),
           "--rmult", str(getattr(a, "homol_rmult", 300.0)), "--min-score", str(getattr(a, "homol_min_score", 10.0))]
    return Stage("homol", [cmd, ["mv", "-f", tmp, str(b.homol)]],
                 inputs=[b.db, b.distill, b.ncol, b.tiled], outputs=[b.homol],
                 env={**thread_env(1), "NUMBA_NUM_THREADS": "1"}, key_exclude=["--threads"], cleanup=[tmp],
                 note="レイアウトで近い相同な組（葉の中の k-mer の共有、層ごと。viewer の Homology）")


def gfunc_stage(b: Bundle, a, py: str) -> "Stage | None":
    """gfunc 工程（build_stages と upgrade --only gfunc が共用）。--gene-func-taxon と --gene-info があるときだけ。
    参照の注釈の遺伝子に NCBI Gene の正式名と GO から決めた機能の分類を付けて <db>.gfunc に（外部へは問い合わせない。参照データは手元のファイル）"""
    tax = getattr(a, "gene_func_taxon", None); gi = getattr(a, "gene_info", None)
    if not tax or not gi: return None
    cmd = [py, str(PKG / "gene_func.py"), "--genes", str(b.genes), "--out", str(b.gfunc) + ".tmp", "--taxon", str(int(tax)), "--gene-info", str(gi)]
    ins = [b.genes, Path(gi)]
    if getattr(a, "gene2go", None):
        if not getattr(a, "go_obo", None): die("--gene2go には --go-obo（go-basic.obo）も要る")
        cmd += ["--gene2go", str(a.gene2go), "--go-obo", str(a.go_obo)]; ins += [Path(a.gene2go), Path(a.go_obo)]
    if getattr(a, "goslim", None): cmd += ["--goslim", str(a.goslim)]; ins.append(Path(a.goslim))
    return Stage("gfunc", [cmd, ["mv", "-f", str(b.gfunc) + ".tmp", str(b.gfunc)]], inputs=ins, outputs=[b.gfunc], env=thread_env(1),
                 cleanup=[str(b.gfunc) + ".tmp"], note="遺伝子の正式名と機能の分類（NCBI Gene・GO。Linear の Genes パネル）")


def cnvar_stage(b: Bundle, py: str) -> "Stage":
    """cnvar 段（build_stages と upgrade --only cnvar が共用）。葉のコピー数（node_hap_mult・.ncov）を層ごとにまとめ、
    .tiled と同じ鍵でサイドカー <db>.tiledcn に書く（グラフの Copy number ▸ Color by variation）。
    コピー数を持たない DB（パスが無い等）では「無い」と記した空のサイドカーを書く（閲覧側はその塗りを出さない）"""
    tmp = str(b.tiledcn) + ".tmp"
    return Stage("cnvar", [[py, str(PKG / "cn_var.py"), str(b.db), "--out", tmp], ["mv", "-f", tmp, str(b.tiledcn)]],
                 inputs=[b.db, b.tiled], outputs=[b.tiledcn], env=thread_env(1), cleanup=[tmp],
                 note="ハプロタイプの間のコピー数のばらつき（.tiled と同じ鍵のサイドカー。グラフの Copy number ▸ Color by variation）")


def upgrade_cnvar(b: Bundle, a) -> None:
    """upgrade --only cnvar: 既存の DB に <db>.tiledcn を足す（入力が変わっていなければ飛ばす）。manifest を書き直す"""
    b.mkdirs()
    s = cnvar_stage(b, sys.executable)
    miss = s.missing_inputs()
    if miss:
        log(f"cnvar: 入力が無いので飛ばす（{', '.join(miss)}）。.tiled が無ければ amipa prep add-tiled"); return
    state = b.load_state()
    rec = state.setdefault("stages", {}).get("cnvar", {})
    if rec.get("status") == "done" and rec.get("key") == s.key() and s.outputs_ok() and not a.force:
        log("cnvar: 既にある（入力が変わっていない）"); return
    log(f"[cnvar] {s.note}"); t0 = time.time(); usage = {}
    try:
        for c in s.cmds:
            u = run_cmd(c, b.logs / "cnvar.log", s.env, False)
            for k, v in u.items(): usage[k] = round(usage.get(k, 0) + v, 2) if k.endswith("_s") else max(usage.get(k, 0), v)
    except SystemExit:
        for f in s.cleanup: Path(f).unlink(missing_ok=True)
        raise
    state["stages"]["cnvar"] = {"status": "done", "key": s.key(), "secs": round(time.time() - t0, 1), "usage": usage,
                                "finished_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "prep_rev": PREP_REV,
                                "outputs": [str(o) for o in s.outputs], "cmds": [[str(x) for x in c] for c in s.cmds], "via": "upgrade"}
    b.save_state(state)
    if (b.root / "manifest.json").exists(): write_manifest(b, a.hash_limit_gb, None)
    log(f"cnvar: {b.tiledcn.name}（{b.tiledcn.stat().st_size / 1e6:.1f} MB）{time.time() - t0:.1f} s")


def nodescale_stage(b: Bundle, py: str) -> "Stage":
    """nodescale 段（build_stages と upgrade --only nodescale が共用）。.tiled の窓を層ごとに 12 個読み、棒の重なりから
    既定のノードの長さの倍率を決めて work/nodescale.json に書く。manifest へは bundle 段が写す（利用者の値は上書きしない）"""
    tmp = str(b.nodescale) + ".tmp"
    return Stage("nodescale", [[py, str(PKG / "node_scale.py"), str(b.db), "--out", tmp], ["mv", "-f", tmp, str(b.nodescale)]],
                 inputs=[b.db, b.tiled], outputs=[b.nodescale], env=thread_env(1), cleanup=[tmp],
                 note="既定のノードの長さ（画面の窓ごとの棒の重なりから。manifest の display.node_scale）")


def build_stages(b: Bundle, a) -> dict:
    """段の仕様を作る。**遅延評価**（前段の出力を見て決まる部分があるため、実行直前に呼ぶ）。"""
    py = a.python
    threads = a.threads
    tmp = Path(a.tmp)
    spill = Path(getattr(a, "spill", None) or a.tmp)

    st: dict[str, Stage] = {}

    # 参照（11-17）: 全段で同じ規則（pathnames.resolve_ref）。distill の後でないとパス名が分からないので、
    #   それまでは指定値（無ければ GRCh38）で仮に組む（build_stages は段の直前に毎回呼び直される）
    if (b.distill / "p_names.txt").exists():
        ref, why = resolve_ref_distill(b.distill, a.ref_key)
        if getattr(a, "_ref_logged", None) != ref:
            log(f"参照: {ref}（{why}）"); a._ref_logged = ref
    else:
        ref = a.ref_key or "GRCh38"

    # ⓪ distill: GFA を 1 回だけ走査して dense-id numpy 中間にする。
    #    以降の段は GFA を再パースしない（WG では I/O 律速の主因だった）。
    #    --emit-dense-gfa は「dense≠identity のときだけ」書かれる → ① の入力選択に使う。
    #    ★--collapse のときは元 GFA の中間を distill_src へ出す（collapse 段の入力）。
    #      collapse 段が畳み込み GFA を作り、それを distill し直して b.distill に置くので、
    #      以降の段は「畳み込みグラフの中間」だけを見る（下流は変更不要）。
    collapsing = bool(getattr(a, "collapse", False))
    if a.gfa:
        d0 = b.distill_src if collapsing else b.distill
        cmd0 = [py, str(PKG / "distill.py"), "--gfa", str(a.gfa), "--out", str(d0)]
        if not collapsing:
            cmd0 += ["--emit-dense-gfa", str(b.dense_gfa)]
        st["distill"] = Stage(
            "distill",
            [cmd0, [py, str(PKG / "segnames_build.py"), str(d0), str(b.segnames)]],
            inputs=[a.gfa],
            outputs=[d0 / "meta.json", d0 / "p_tok.npy"],
            env=thread_env(1),
            note="GFA → dense-id numpy 中間（以降の段は GFA を読まない）"
                 + ("＝畳み込みの入力" if collapsing else ""),
        )

    # ⓪b collapse: 自明バブルの連鎖を 1 ノードに畳む（可逆）。
    #    畳み込み GFA を作り、それを distill し直す。**下流の段は畳み込みグラフだけを見る**。
    #    アレルの差分と元ノードとの対応は <db>.collapse サイドカーに入る。
    if a.gfa and collapsing:
        st["collapse"] = Stage(
            "collapse",
            [[py, str(PKG / "collapse.py"), "--distill", str(b.distill_src),
              "--out", str(b.collapse_gfa), "--sidecar", str(b.collapse_sidecar)],
             [py, str(PKG / "distill.py"), "--gfa", str(b.collapse_gfa),
              "--out", str(b.distill), "--emit-dense-gfa", str(b.dense_collapse_gfa)]],
            inputs=[b.distill_src],
            outputs=[b.collapse_sidecar, b.distill / "p_tok.npy"],
            env=thread_env(1),
            note="自明バブルの連鎖を畳む（可逆。差分は <db>.collapse へ）",
        )

    # ① バブル分解: 元 GFA の整数 node id が必須。非 identity なら ⓠ が書いた dense GFA を使う。
    #    ★畳み込みを使うときは畳み込み GFA が入力（下流は全部畳み込みグラフで揃える）。
    #    P/W 行を除いて分解器に渡し、結果を pvst に揃える（decompose.py）。端の無い環の成分は開いて再実行。
    if a.gfa and collapsing:
        dec_gfa = b.dense_collapse_gfa if b.dense_collapse_gfa.exists() else b.collapse_gfa
    else:
        dec_gfa = b.dense_gfa if b.dense_gfa.exists() else (a.gfa or b.dense_gfa)
    decomposer = a.decomposer
    bubble_dir = b.work / decomposer
    exe = a.billi if decomposer == "billi" else a.bubblefinder
    st["decompose"] = Stage(
        "decompose",
        [[py, str(PKG / "decompose.py"), "--tool", decomposer, "--gfa", str(dec_gfa),
          "--out", str(bubble_dir), "--tmp", str(tmp), "--threads", str(threads), "--exe", str(exe)]],
        inputs=[dec_gfa],
        outputs=[str(bubble_dir / "*.pvst")],
        mkdirs=[bubble_dir],
        # 一時領域・スレッド数・実行ファイルの場所は分解の結果を変えない
        key_exclude=["--tmp", "--threads", "--exe"],
        note=f"バブル分解（{decomposer}）入力={dec_gfa.name}",
    )

    # ② 統一 LOD 木: **常に 1 スレッド**（Infomap の bit 再現性のため。速度ではなく仕様）。
    pvsts = sorted(glob.glob(str(bubble_dir / "*.pvst")))
    st["lod"] = Stage(
        "lod",
        [[py, str(PKG / "lod.py"),
          "--distill", str(b.distill), "--pvst", *pvsts,
          "--B", "10", "--threads", "1", "--min-comp", str(a.min_comp),
          "--edge-weight", "hap", "--chain-ratio", "0", "--flood", getattr(a, "flood", "through"),
          "--out", str(b.tree), "--dump-typed", str(b.typed),
          "--hapw-workers", str(getattr(a, "hapw_workers", 0) or _par_workers(a, threads, default_cap=4))]],   # release-2612: lod は既定 4 本（lod がジョブのメモリの山。v2 で親 150〜200 GB＋子 8 本 約 45 GB。L1 は遅くない）
        inputs=[b.distill, bubble_dir],
        outputs=[b.typed],
        env=thread_env(1),
        key_exclude=["--hapw-workers"],     # hap 重みの子（spawn）の本数は出力を変えない（v2-speed）
        note=f"統一 LOD 木（pvst {len(pvsts)} 本, 単スレ）",
    )

    # ③ レイアウト: topology-only SGD ＋ PivotMDS 初期化。真の多並列。
    coord_for_layout = None; coord_cmds = []
    if a.layout_node_coord:
        if a.gfa and collapsing:
            # ★畳み込みでノード id が変わるので、座標を <db>.collapse の orig_node で畳み込みノードへ写す（代表配列の先頭の構成ノードの座標）
            coord_for_layout = b.work / "coord_collapsed.tsv"
            coord_cmds = [[py, str(PKG / "collapse_coord.py"), str(b.collapse_sidecar), str(a.layout_node_coord), str(coord_for_layout), str(float(a.layout_coord_circular or 0.0))]]
        else:
            coord_for_layout = Path(a.layout_node_coord)
        if a.layout_coord_smooth > 0:
            # ★表示座標の平滑化: コピーの中点座標の段差（隣接で通過の集合が違う）を、レイアウトするグラフの隣接と整合させる（coord_smooth.py の docstring）
            smoothed = b.work / "coord_smooth.tsv"
            coord_cmds.append([py, str(PKG / "coord_smooth.py"), "--distill", str(b.distill), "--coord", str(coord_for_layout), "--out", str(smoothed),
                               "--L", str(float(a.layout_coord_circular or 0.0)), "--lam", str(a.layout_coord_smooth), "--gap-min", str(a.layout_coord_gap_min)])
            coord_for_layout = smoothed
    st["layout"] = Stage(
        "layout",
        coord_cmds + [[py, str(PKG / "layout.py"),
          "--distill", str(b.distill), "--out", str(b.npz_prefix),
          "--init", a.layout_init, "--epochs", str(a.epochs), "--seed", str(a.seed),
          "--min-comp", str(a.min_comp), "--pivots", str(a.pivots),
          "--pivot-mem-gib", str(a.mem_gib), "--threads", str(threads)]
         # 球（局所の基準点）の指定。既定のままなら渡さない（コマンド行が変わると段の鍵が変わり、既存の出力一式の layout がやり直しになる）
         + [x for k, f in (("ball_coverage", "--ball-coverage"), ("ball_levels", "--ball-levels"), ("ball_level_ratio", "--ball-level-ratio"),
                           ("ball_level_coverage", "--ball-level-coverage"), ("ball_mem_gib", "--ball-mem-gib"), ("ball_mem_frac", "--ball-mem-frac"))
            if getattr(a, k, None) is not None for x in (f, str(getattr(a, k)))]
         + (["--edge-len", a.layout_edge_len, "--edge-len-cap", str(a.layout_edge_len_cap),
             "--edge-len-frame-cap", str(a.layout_edge_len_frame_cap)]
            if a.layout_edge_len != "off" else [])
         + (["--path-only", "--path-term", a.layout_path_term, "--path-pairs", str(a.layout_path_pairs)]
            if a.layout_path_only else [])
         + (["--node-coord", str(coord_for_layout), "--coord-circular", str(a.layout_coord_circular), "--coord-gap-min", str(a.layout_coord_gap_min)]
            if a.layout_node_coord else [])],
        inputs=[b.distill] + ([Path(a.layout_node_coord)] if a.layout_node_coord else []) + ([b.collapse_sidecar] if (a.layout_node_coord and a.gfa and collapsing) else []),
        outputs=[b.npz],
        env={**thread_env(threads), "NUMBA_NUM_THREADS": str(threads), "MPLBACKEND": "Agg"},
        # メモリ予算は「その機械で使える量」であって出力は変えない → 鍵から外す
        # （入れておくと、投入ノードが変わるたびに layout がやり直しになる）
        key_exclude=["--pivot-mem-gib"],
        note="向き付きレイアウト（pmds init）",
    )

    # ④ emit: 多層 DB 化。nametri / emit-seq / contig リボンは emitter 既定 ON。
    #    R-Tree と hapidx は作らない（既定）。空間索引と hap マスクは tiled 段の <db>.tiled が持つ。
    #    ・--template は**スキーマ供給用**（内容は使わない。空テンプレを同梱している）
    #    ・--build-tmp / --ribbon-spill-dir は**ノードローカルの速いディスク**に置く
    #    ・--no-distill-sidecar: distill は最初からバンドル内の最終位置にあるので symlink を張らせない
    emit_cmd = [py, str(PKG / "emit.py"),
                "--schedule", "budget",
                "--typed", str(b.typed), "--npz", str(b.npz),
                "--distill", str(b.distill), "--no-distill-sidecar",
                "--template", str(a.template), "--out-db", str(b.db),
                # ★PID 等の毎回変わる値を入れない（コマンド行が変わると段の鍵が変わり、
                #   何も変えていないのに emit がやり直しになる）。バンドル名で一意にする。
                "--build-tmp", str(tmp / f"amipa-build-{b.name}-{os.getpid()}"),   # ★実行ごとに一意: 同じノードで同名バンドルの prep が並ぶと同じ DB を開いて "database is locked"（2026-09-09 実測）
                "--emit-inversion", "--emit-multiplicity",
                "--budget-floor", "1000", "--budget-rmin", "2", "--budget-rmax", "2.5",
                "--budget-shrink", "0.8", "--budget-span-weight", "1.0",
                "--ref-key", ref]
    if a.ribbon_disk:
        emit_cmd += ["--ribbon-disk", "--ribbon-spill-dir", str(spill)]
    # 帯の走査の子（spawn）の本数。出力は 1 本と同じなので鍵から外す（v2-speed）
    # release-2612: --ribbon-disk の有無に依らず渡す（hapcov1 は --ribbon-disk が無くても disk の cascade 経路を通るので、
    #   以前は --ribbon-disk を付けない小さいグラフで帯の走査も cascade も 1 本で走っていた）
    emit_cmd += ["--ribbon-workers", str(getattr(a, "ribbon_workers", 0) or _par_workers(a, threads))]
    # cascade（層の集約）のスレッドの数＝スロットの数（1 本 数百 MB。12-xx e4）。出力は 1 本と同じなので鍵から外す
    emit_cmd += ["--cascade-workers", str(getattr(a, "cascade_workers", 0) or max(1, int(threads)))]
    st["emit"] = Stage(
        "emit", [emit_cmd],
        inputs=[b.typed, b.npz, b.distill, a.template],
        outputs=[b.db],
        env=thread_env(1),
        # ★一時領域の場所は出力を変えない。鍵に入れると、$TMPDIR が違うノードで再開しただけで
        #   emit(WG で 4.6h)がやり直しになる。上の「鍵に環境で変わる値を入れない」の実装。
        key_exclude=["--build-tmp", "--ribbon-spill-dir", "--ribbon-workers", "--cascade-workers"],
        note="多層 DB 化（nametri/配列/リボンを内包。空間索引は tiled 段）",
    )

    # trav（既定で作る）: 錨・座標・通過・境界・反復を distill から作り <db>.trav に書く。続けて錨でない葉（x_fill）とスーパーノード（super、db が要る）の座標を足す。
    #   種は参照パス（--ref-key で始まる名前のパス。無ければ先頭のパス）。一時ファイルに書いてから置き換える（途中で落ちても古い .trav を壊さない）。
    #   パスの無いグラフでは作れない（distill の p_names が空なら段を作らない）
    pn = b.distill / "p_names.txt"
    has_paths = pn.stat().st_size > 0 if pn.exists() else getattr(a, "_assume_paths", True)   # distill の前は plan が GFA を見て決める（11-17）
    if not getattr(a, "no_trav", False) and has_paths:
        tmp_trav = Path(str(b.trav) + ".tmp")
        st["trav"] = Stage(
            "trav",
            [["rm", "-f", str(tmp_trav)],
             [py, str(PKG / "trav_build.py"), "--distill", str(b.distill), "--seed-ref", ref, "--out", str(tmp_trav),
              "--workers", str(getattr(a, "trav_workers", 0) or trav_workers(threads))],
             [py, str(PKG / "trav_xfill.py"), str(tmp_trav), str(b.distill)],
             [py, str(PKG / "trav_super.py"), str(b.db), str(tmp_trav), str(b.distill)],
             # 11-12: 葉 → 各層の祖先の配列（/route が本体の親をたどらない）。trav_super.py が work/ に残した本体の nodes の表を使う
             [py, str(PKG / "anc_build.py"), str(b.db), str(b.anc) + ".tmp"],
             # 11-12: 範囲の問い合わせの索引（階層ビン・前計算した反復の判定とコンティグの情報・染色体の帯）と位置で読む配列（xbp・葉の累積数・dense_of_x）
             # 11-26: trav_xindex.py は最後に Linear の詳細度の段 <db>.linlod も作る（trav_linlod.py。段の鍵を変えないため中で呼ぶ。既存の出力一式は upgrade --only linlod）
             [py, str(PKG / "trav_xindex.py"), str(tmp_trav), str(b.distill), str(b.travx) + ".tmp", "--db", str(b.db)],
             # 11-12: 通過のトークンを合意座標のタイルにまとめる（cols・nodeset・genes が全ゲノムの配列を引かずに読む）
             [py, str(PKG / "trav_xtiles.py"), str(tmp_trav), str(b.distill), str(b.xtiles) + ".tmp", "--threads", str(threads)],
             # 11-16: パスの座標（参照 256 bp・ほか 16 kb ごと）→ 合意座標の点。go("chr1:…") が数ページの読みで引く。中で .tmp に書いて置き換える
             [py, str(PKG / "trav_refx.py"), str(tmp_trav), str(b.distill), str(b.refx)],
             # 11-22: 除外コンティグ（冗長として行に出さないもの）の通過。コンティグの道筋の「3 回目の重なり」に使う。中で .tmp に書いて置き換える
             [py, str(PKG / "trav_excl.py"), str(tmp_trav), str(b.distill), str(b.excl)],
             ["mv", "-f", str(tmp_trav), str(b.trav)],
             ["mv", "-f", str(b.travx) + ".tmp.arr", str(b.travx) + ".arr"],
             ["mv", "-f", str(b.travx) + ".tmp", str(b.travx)],
             ["mv", "-f", str(b.xtiles) + ".tmp", str(b.xtiles)],
             ["mv", "-f", str(b.anc) + ".tmp", str(b.anc)]],
            cleanup=[tmp_trav, str(b.travx) + ".tmp", str(b.travx) + ".tmp.arr", str(b.xtiles) + ".tmp", str(b.anc) + ".tmp"],
            inputs=[b.distill, b.db], outputs=[b.trav, b.travx, b.xtiles, b.anc, b.refx, b.excl],
            env={**thread_env(1), "NUMBA_NUM_THREADS": "1"},
            key_exclude=["--threads", "--workers"],   # xtiles の圧縮のスレッド数・trav_build の子の数は出力を変えない
            note="Traversals の錨・座標・通過（種は参照パス）",
        )

    # 全体表示の参照の位置の点の間引き <db>.refx.thin（release-2612、trav_refx_thin.py）。.refx は変えない。
    #   upgrade --only refxthin と同じもの。一気通貫で最新の出力一式にするため段にした（既にあって .refx と組なら中で飛ばす）
    if "trav" in st or b.refx.exists():
        st["refxthin"] = Stage(
            "refxthin", [[py, str(PKG / "trav_refx_thin.py"), str(b.refx)]],
            inputs=[b.refx], outputs=[Path(str(b.refx) + ".thin")], env=thread_env(1),
            note="参照の位置の点の間引き（Linear の全体表示）",
        )


    # 遺伝子（--gff-dir のとき）: パス名の先頭を名前にした <gff-dir>/<名前>.gff を各パスのトークン範囲に写す（genes_build.py）。
    #   続けて、注釈の無いパスへ注釈のあるパスの遺伝子をノードの共有で写す（genes_project.py。全株に注釈があれば何も足さない）
    #   11-17: パスの無いグラフでは作らない（trav と同じ）。座標に .trav を使うので trav も要る（--no-trav なら飛ばす）
    use_gff = bool(getattr(a, "gff_dir", None) or getattr(a, "gff_index", None))   # 11-18: 索引だけでもよい（場所は索引から相対）
    if use_gff and not (has_paths and ("trav" in st or b.trav.exists())):
        if not getattr(a, "_genes_skip_logged", False):
            log("[genes] " + ("パスが無いグラフなので --gff-dir は使えない → 飛ばす" if not has_paths else "--no-trav のときは遺伝子の段を作れない（.trav の座標を使う）→ 飛ばす"))
            a._genes_skip_logged = True
    if use_gff and has_paths and ("trav" in st or b.trav.exists()):
        raw = b.work / "genes.raw"
        # 11-18: ハプロタイプ別の注釈（<sample>.<hap>.….gff3.gz）と索引（--gff-index、HPRC の配布のまま）。gff_sources.py
        gopt = (["--gff-dir", str(a.gff_dir)] if getattr(a, "gff_dir", None) else []) \
            + (["--gff-index", str(a.gff_index)] if getattr(a, "gff_index", None) else []) \
            + (["--gff-index-ref", a.gff_index_ref] if getattr(a, "gff_index_ref", None) else []) \
            + (["--gff-attrs", a.gff_attrs] if getattr(a, "gff_attrs", "full") != "full" else []) \
            + (["--gff-skip-types", a.gff_skip_types] if getattr(a, "gff_skip_types", None) else []) \
            + (["--format", str(a.genes_format)] if getattr(a, "genes_format", 6) != 6 else []) \
            + ["--ref-key", ref]
        gins = ([Path(a.gff_dir)] if getattr(a, "gff_dir", None) else []) + ([Path(a.gff_index)] if getattr(a, "gff_index", None) else [])
        # 11-20: 遺伝子の組。annot（既定）= 株の注釈、注釈の無い株には参照の写し。annot,proj = 注釈のある株にも参照を写す（viewer で注釈と写しを切り替え・比べる）
        gene_sets = {x.strip() for x in (getattr(a, "gene_sets", None) or "annot").split(",") if x.strip()}
        st["genes"] = Stage(
            "genes",
            [["rm", "-f", str(raw)],   # 11-24 以前の中間物（genes.raw）が残っていれば消す
             # 11-24 genes-fast: 注釈ファイルを --threads のプロセスで並列に読み、書き手 1 つが最終の .genes と gcol を主キーの順に 1 回で書く
             #   （以前は genes_build.py → genes.raw → genes_project.py が表を丸ごと写し直し、gcol のために全行を読み直していた。中身は同じ）
             [py, str(PKG / "genes_build.py"), "--distill", str(b.distill)] + gopt + ["--out", str(b.genes) + ".tmp", "--project", "--gcol-out", str(b.work / "genes.gcol"),
              "--tmp", str(tmp), "--threads", str(a.threads), "--readers", str(getattr(a, "genes_readers", 0) or 0)] + (["--into-annotated"] if "proj" in gene_sets else []),
             # 11-04: viewer が初回に計算していた遺伝子の座標・密度の印・名前の表を前計算（genes_index.py）。.trav の座標を使うので trav を入力に
             # 11-25 genes-down: gene ⋈ gene_tok は gcol から、パスのトークンは --threads のスレッドで
             [py, str(PKG / "genes_index.py"), str(b.genes) + ".tmp", str(b.trav), str(b.distill), "--gcol", str(b.work / "genes.gcol"), "--threads", str(a.threads)],
             # 11-12: 遺伝子検索の索引（1 遺伝子 1 行の要約・検索語・写しの座標）。viewer は検索で .genes を読まない
             # 11-12: 遺伝子の写しごとの機能喪失の目安（CDS を組み立てて翻訳）を前計算し、genex の行に入れる
             # 11-20: 写しごとの配列の違いの効果（参照の転写産物と整列してコドンごとに分類）と、株自身の注釈の妥当性（genevar_build.py）
             # 11-25 genes-down: genelof・genevar の組み立て・整列（Rust）はパスごとに --threads のスレッドで（出力は同じ）。
             #   3 つを同時に流すと全ゲノム v1 で約 1 分縮むが、仮想メモリの和が genelof と genevar の和になる（v1 で 48 GB、v2 では s_vmem を超えうる）ので順に
             [py, str(PKG / "gsearch_build.py"), str(b.genes) + ".tmp", str(b.trav), str(b.gsearch) + ".tmp"],
             [py, str(PKG / "genelof_build.py"), str(b.genes) + ".tmp", str(b.distill), str(b.work / "genelof.npz"), "--gcol", str(b.work / "genes.gcol"), "--threads", str(a.threads)],
             [py, str(PKG / "genevar_build.py"), str(b.genes) + ".tmp", str(b.distill), str(b.work / "genevar.npz"), "--gcol", str(b.work / "genes.gcol"), "--threads", str(a.threads)],
             [py, str(PKG / "genex_build.py"), str(b.genes) + ".tmp", str(b.trav), str(b.genex) + ".tmp", "--lof", str(b.work / "genelof.npz"), "--vfx", str(b.work / "genevar.npz"), "--gcol", str(b.work / "genes.gcol"), "--tmp", str(tmp), "--threads", str(a.threads)],
             # 11-26: 遺伝子の密度のピラミッド（合意座標の bp の区間ごとの 1 株あたりの数）。viewer は閲覧のたびに gene_x を全部読んでいた（ヒト v2 で 900 s 超）
             [py, str(PKG / "gene_density.py"), str(b.genes) + ".tmp", str(b.trav), str(b.gdens) + ".tmp"],
             ["mv", "-f", str(b.genes) + ".tmp", str(b.genes)],
             ["mv", "-f", str(b.gdens) + ".tmp", str(b.gdens)],
             ["mv", "-f", str(b.gsearch) + ".tmp", str(b.gsearch)],
             ["mv", "-f", str(b.genex) + ".tmp", str(b.genex)]]
            # 11-24: gcol（遺伝子の列ファイル）はこの段の中でしか読まない（全ゲノム v1 で 18 GB）。--genes-keep-gcol なら残す（調べもの用）
            + ([] if getattr(a, "genes_keep_gcol", False) else [["rm", "-f", str(b.work / "genes.gcol")]]),
            inputs=[b.distill] + gins + ([b.trav] if "trav" in st else []), outputs=[b.genes, b.gsearch, b.genex, b.gdens], env=thread_env(1),
            cleanup=[raw, str(b.genes) + ".tmp", str(b.gsearch) + ".tmp", str(b.genex) + ".tmp", str(b.gdens) + ".tmp", b.work / "genelof.npz", b.work / "genevar.npz", b.work / "genes.gcol"],
            key_exclude=["--tmp", "--threads", "--readers"],   # 一時領域の場所と読むプロセスの数は出力を変えない
            # genes-v3 G1: .genes は --tmp（出力と別のファイルシステムで空きがあれば）で作り、後段もそこで読んで、最後に 1 回だけ写す
            #   （全ゲノム v2 の gsearch は Lustre 上の .genes の飛び読みで 4,343 s、手元の写しで 579 s。中身は同じ）
            scratch=(str(b.genes) + ".tmp", genes_scratch_need(a)),
            note="株ごとの遺伝子（GFF → パスのトークン範囲、参照の注釈を写す）",
        )

    # 遺伝子の正式名と機能の分類（12-11。--gene-func-taxon と --gene-info のとき）: 参照の注釈の遺伝子ごとに NCBI Gene の正式名と GO の大分類
    if "genes" in st or b.genes.exists():
        gf = gfunc_stage(b, a, py)
        if gf: st["gfunc"] = gf

    # 参照座標の注釈（--ann-* のとき）: RepeatMasker（UCSC rmsk.txt）と、サンプルごとの変異（VCF）・ベンチマーク領域（BED）。座標は --ref-key の参照の 0 始まり。
    #   DB に依らない（列の参照位置 rb + オフセットと viewer で突き合わせる）ので入力はファイルだけ
    if getattr(a, "ann_rmsk", None) or getattr(a, "ann_vcf", None) or getattr(a, "ann_bed", None):
        acmd2 = [py, str(PKG / "ann_build.py"), "--out", str(b.ann) + ".new", "--ref-key", ref, "--distill", str(b.distill)]; ins2 = []   # 11-18: グラフの参照コンティグの行だけ
        if a.ann_rmsk: acmd2 += ["--rmsk", str(a.ann_rmsk)]; ins2.append(Path(a.ann_rmsk))
        for flag, specs in (("--vcf", a.ann_vcf or []), ("--bed", a.ann_bed or [])):
            for spec in specs:
                if "=" not in spec: die(f"--ann-{flag[2:]} は SAMPLE=FILE の形で指定する: {spec}")
                acmd2 += [flag, spec]; ins2.append(Path(spec.split("=", 1)[1]))
        st["ann"] = Stage("ann", [acmd2, ["mv", "-f", str(b.ann) + ".new", str(b.ann)]], inputs=ins2, outputs=[b.ann], env=thread_env(1),
                          note="参照座標の反復・変異の注釈（Traversals の塩基の段）")

    # 株の側の挿入配列の分類（--insann-lib のとき。11-24）: .trav の通過で参照に無い配列（と参照だけの配列）を distill から綴り、
    #   RepeatMasker（Dfam の公開ライブラリだけ。insann_lib.py で作る）と minimap2（参照パスを綴ったものへの写し）にかける。外部へは何も送らない。
    #   RepeatMasker・minimap2 は PATH 上のもの（コンテナには入っていない。AMIPA_REPEATMASKER / AMIPA_MINIMAP2 で変えられる）
    if getattr(a, "insann_lib", None) and has_paths and ("trav" in st or b.trav.exists()):
        icmd = [py, str(PKG / "insann_build.py"), "--trav", str(b.trav), "--distill", str(b.distill), "--out", str(b.insann),
                "--lib", str(a.insann_lib), "--ref-key", ref, "--min-bp", str(a.insann_min_bp), "--threads", str(a.threads), "--work", str(b.work / "insann"),
                "--tmp", str(tmp)]   # RepeatMasker の一時ファイル（数千個）はノードローカルに（release-2612: コンテナでは TMPDIR が渡らず Lustre に作っていた）
        if getattr(a, "insann_ref_fasta", None): icmd += ["--ref-fasta", str(a.insann_ref_fasta)]
        # v2-speed: RepeatMasker を塊に分けて同時に走らせる（既定は 2×--threads 塊を --threads 本ずつ、1 本 -pa 1。塊の切れ目を RepeatMasker の
        #   バッチの境に合わせるので、当たりは 1 本で走らせたものと同じ。v2 chr20 で 534 → 180 s）。
        #   ノードを越えて分けるときは insann_build.py の --step rm-split / rm-chunk（アレイジョブ）/ rm-merge を先に流しておく
        #   genes-v3 G5: 既定（0）は insann_build.py が入力の塩基から決める（2 Mbp に 1 塊、同時に走らせる数の 2〜8 倍）。どれかが終わったら次を入れる
        icmd += ["--chunks", str(getattr(a, "insann_rm_chunks", 0) or 0)]
        if getattr(a, "insann_rm_procs", 0): icmd += ["--rm-procs", str(a.insann_rm_procs)]
        st["insann"] = Stage("insann", [icmd], inputs=[b.distill, Path(a.insann_lib)] + ([b.trav] if "trav" in st else []), outputs=[b.insann],
                             env=thread_env(a.threads), key_exclude=["--threads", "--work", "--tmp", "--chunks", "--rm-procs"], note="株の側の挿入配列の分類（RepeatMasker＋Dfam・minimap2、手元で）")

    # アノテ（任意）: <db>.annot サイドカーへ書き、被覆索引を張る。DB 本体は不変。
    #   11-17: 参照のパスに写すので、パスの無いグラフ（minigraph の rGFA・de Bruijn）では作らない（rGFA の SN/SO の参照座標は未対応）
    if (a.band or a.gene or a.region) and not has_paths:
        if not getattr(a, "_annot_skip_logged", False):
            log("[annot] パスが無いグラフなので --band/--gene/--region は写せない → 飛ばす（参照のパスが要る。rGFA の SN/SO は未対応）")
            a._annot_skip_logged = True
    elif a.band or a.gene or a.region:
        acmd = [py, str(PKG / "annotate.py"), str(b.db)]
        ins = [b.db]
        if a.band:
            acmd += ["--band", str(a.band)] + ([] if ref.lower() == "grch38" else ["--band-ref", ref])
            ins.append(a.band)
        if a.gene:
            acmd += ["--gene", str(a.gene), "--gene-distill", str(b.distill),
                     "--gene-ref-path", a.gene_ref_path or ("grch38" if ref.lower() == "grch38" else ref)]
            # 参照が GRCh38 のときは以前と同じコマンド行にする（段の鍵が変わって既存の出力一式の annot がやり直しにならないように）
            if ref.lower() != "grch38":
                acmd += ["--gene-ref", ref]
            ins.append(a.gene)
        if a.region:
            acmd += ["--region", str(a.region), "--region-ref", a.region_ref,
                     "--distill", str(b.distill)]
            ins.append(a.region)
        st["annot"] = Stage(
            "annot",
            [acmd, [py, str(PKG / "annot_index.py"), str(b.annot)]],
            inputs=ins,
            outputs=[b.annot],
            env=thread_env(1),
            note="アノテ（band/gene/region）→ サイドカー＋被覆索引",
        )

    # リード（任意）: オンデマンド。GAF を seekable zstd に詰め替え、索引だけをサイドカーに持つ。
    #   表示に使わない大きなタグ（既定 bq:Z=塩基クオリティ）は保存しない＝BGZF の 1/8 になる。
    if a.reads:
        rcmd = [py, str(PKG / "reads_attach.py"), str(b.db),
                "--out-dir", str(b.reads_dir), "--level", str(a.reads_level)]
        if a.reads_keep_tags:
            rcmd += ["--drop-tags", ""]
        if getattr(a, "reads_append", False):
            rcmd += ["--append"]
        if getattr(a, "reads_chunk_visits", None):
            rcmd += ["--chunk-visits", str(a.reads_chunk_visits)]
        if getattr(a, "reads_no_names", False):
            rcmd += ["--no-name-index"]
        if getattr(a, "reads_force_mismatch", False):
            rcmd += ["--force-mismatch"]
        # reads-fast（11-26）: サンプル単位の並列（--threads）。一時領域（チャンクの run ≒ node_reads の大きさ）は node-local に。
        #   trav があれば、座標の深さ（xdepth 段）の材料も GAF を読む 1 回の中で作って work/xdepth_cache に置く（xdepth 段はそれを使う）
        rcmd += ["--threads", str(a.threads), "--tmp", str(tmp)]
        if "trav" in st:
            rcmd += ["--xdepth-cache", str(b.work / "xdepth_cache"), "--trav", str(b.trav)]
        ins = [b.db]
        for spec in a.reads:
            if "=" not in spec:
                die(f"--reads は SAMPLE=GAF[,GAF…] の形で指定する: {spec}")
            sample, gafs = spec.split("=", 1)
            rcmd += ["--reads", f"{sample}={gafs}"]   # 同じサンプルの複数の GAF は reads_attach が 1 つにまとめる
            ins += [Path(g) for g in gafs.split(",") if g]
        st["reads"] = Stage(
            "reads", [rcmd], inputs=ins, outputs=[b.reads_dir], env=thread_env(1),
            key_exclude=["--threads", "--tmp", "--xdepth-cache", "--trav"],   # 並列の本数・一時領域・控えの場所は出力を変えない
            note=f"リード整列（{len({s.split('=', 1)[0] for s in a.reads})} サンプル, オンデマンド索引"
                 + ("・追記" if getattr(a, "reads_append", False) else "") + "）",
        )

    # リードのラベル（任意、11-17）: リード名 → ラベルの表を、リード索引の整列 id に写す（<db>.rlabel）。.reads は変えない
    if getattr(a, "read_labels", None):
        lcmd = [py, str(PKG / "reads_labels.py"), str(b.db)]; lins = [Path(str(b.db) + ".reads")]
        for spec in a.read_labels:
            if "=" not in spec:
                die(f"--read-labels は SAMPLE=TSV の形で指定する: {spec}")
            lcmd += ["--labels", spec]; lins.append(Path(spec.split("=", 1)[1]))
        st["rlabel"] = Stage("rlabel", [lcmd], inputs=lins, outputs=[b.rlabel], env=thread_env(1),
                             note=f"リードのラベル（{len(a.read_labels)} サンプル）")

    # 座標ごとのリードの深さ（reads と trav があるとき）: Traversals のブロック・錨の列の段の厚み
    #   リードは今回の --reads か、既にあるリードのサイドカー <db>.reads（前の実行で足したもの）
    reads_side = Path(str(b.db) + ".reads")
    if (a.reads or reads_side.exists()) and "trav" in st:
        st["xdepth"] = Stage(
            "xdepth",
            [[py, str(PKG / "reads_xdepth.py"), "--db", str(b.db), "--tmp", str(tmp), "--cache", str(b.work / "xdepth_cache")]],
            inputs=[b.trav, reads_side], outputs=[b.xdepth], env=thread_env(1),
            key_exclude=["--tmp", "--cache"],   # 一時領域・控えの場所は出力を変えない（控えが合わないサンプルは node_reads から数える）
            note="座標ごとのリードの深さ（Traversals 用）",
        )

    # リード索引の詰め直し（scale, 11-21）: node_reads を (gfa_id, chunk_no) の順に並べ直す（形は同じ。viewer の範囲の読みが
    #   サンプル数に比例して散らなくなる）。reads 系の最後（xdepth の後）。追記（add-reads）の後にも回す。詰め直し済みで追記が無ければ何もしない
    if a.reads or reads_side.exists():
        st["rcompact"] = Stage(
            "rcompact",
            [[py, str(PKG / "reads_compact.py"), str(reads_side), "--tmp", str(tmp)]],
            inputs=[reads_side], outputs=[reads_side], env=thread_env(1),
            key_exclude=["--tmp"],
            note="リード索引の詰め直し（node_reads を (gfa_id, chunk_no) の順に）",
        )

    # 整列 id → (サンプル, voff) の配列 <db>.reads.aln（release-2612、reads_alnidx.py）。.reads は変えない。rcompact の後（詰め直すと .reads の大きさが変わる）。
    #   upgrade --only readsaln と同じもの。既にあって .reads と組なら中で飛ばす
    if a.reads or reads_side.exists():
        st["readsaln"] = Stage(
            "readsaln", [[py, str(PKG / "reads_alnidx.py"), str(reads_side)]],
            inputs=[reads_side], outputs=[Path(str(reads_side) + ".aln")], env=thread_env(1),
            note="整列 id の位置の表（Linear の塩基の段のリード）",
        )

    # タイル索引（既定で作る。★本体は R-Tree を持たないので、viewer にはこれが唯一の空間索引）:
    #   ノード/エッジをタイル順（Z-order）に並べ直し、hap マスク語・辺の hb・葉層のリード支持も焼き込む。
    #   矩形 → Z-order の連続範囲 → 順次読み。全ゲノムで表示範囲の取得が cold 2.4〜8 倍、
    #   最も遅い範囲で 17 倍、Reads 幅の葉層は 12〜17 秒 → 30ms（2026-08-27）。DB 本体は不変。
    #   reads の後に置く（rs を焼くため）。入力に reads を含めるので、リードを足すと作り直される。
    if not getattr(a, "no_tiled", False):
        # 11-12: Traversals があれば、タイルと同じ鍵 (layer, mkey, id) でノードの合意座標を並べる（/nodes が座標を一緒に返し、locate が要らなくなる）
        txcmd = [[py, str(PKG / "tiled_x.py"), str(b.tiled), str(b.trav), str(b.distill), str(b.tiledx) + ".tmp", "--db", str(b.db)], ["mv", "-f", str(b.tiledx) + ".tmp", str(b.tiledx)]] if "trav" in st else []
        st["tiled"] = Stage(
            "tiled",
            [[py, str(PKG / "tile_index.py"), str(b.db), "--force"]] + txcmd,
            inputs=[b.db] + ([b.reads_dir] if a.reads else []) + ([b.trav] if "trav" in st else []), outputs=[b.tiled] + ([b.tiledx] if "trav" in st else []), env=thread_env(1),
            # 11-30: 辺のリード数（edges_t.rs）は <db>.reads から焼き込む。--reads なしの run でもリード索引の変化を見る
            #   （add-reads が tiled の前で止まり、そのあと run で仕上げると .tiled が古いリードのまま残っていた）
            watch={"reads": Path(str(b.db) + ".reads")},
            note="描画用タイル索引（Z-order clustered サイドカー。空間索引・hap マスク・辺の hb/rs）",
        )

    # コピー数のばらつき（12-14）: .tiled と同じ鍵で <db>.tiledcn。材料は本体の node_hap_mult と .ncov・.ncol・.distill（パスのトークンは読まない）
    if "tiled" in st or b.tiled.exists():
        st["cnvar"] = cnvar_stage(b, py)

    # 相同な組（--homol のとき。11-27）: 葉の中の k-mer の共有から、レイアウトで近いスーパーノードの対を層ごとに出す。
    #   注釈もパスも使わない。.tiled の格子（g_L）でタイル順に並べるので tiled の後。--threads は出力を変えない（Rust core の並列）
    if getattr(a, "homol", False) and ("tiled" in st or b.tiled.exists()):
        st["homol"] = homol_stage(b, a, py)

    # 既定のノードの長さ（12-11）: .tiled の窓から測る。主 DB は stats 1 行だけ読む。全ゲノムでも数分（時間の上限 900 秒）
    if "tiled" in st or b.tiled.exists():
        st["nodescale"] = nodescale_stage(b, py)

    # manifest（最後に必ず作り直す）
    st["bundle"] = Stage(
        "bundle", [["<internal:manifest>"]], inputs=[b.db], outputs=[b.root / "manifest.json"],
        note="manifest.json（版・能力・sha256）",
    )
    return st


# ───────────────────────────── 実行 ─────────────────────────────

def _tree_vm(pid: int) -> tuple:
    """pid とその子孫の (VmSize の和, VmRSS の和) を kB で。/proc が無い環境では (0, 0)"""
    try:
        kids = {}
        for d in os.listdir("/proc"):
            if not d.isdigit(): continue
            try:
                with open(f"/proc/{d}/stat") as f: pp = int(f.read().rsplit(")", 1)[1].split()[1])
                kids.setdefault(pp, []).append(int(d))
            except (OSError, ValueError, IndexError): pass
        vm = rss = 0; todo = [pid]
        while todo:
            q = todo.pop(); todo.extend(kids.get(q, []))
            try:
                with open(f"/proc/{q}/status") as f:
                    for line in f:
                        if line.startswith("VmSize:"): vm += int(line.split()[1])
                        elif line.startswith("VmRSS:"): rss += int(line.split()[1])
            except OSError: pass
        return vm, rss
    except OSError:
        return 0, 0


def scratch_place(s, a):
    """genes-v3 G1: 段の途中のファイル（Stage.scratch）を --tmp に置くか決める。置くなら (元のパス, 手元のパス)。
    --tmp が無い・出力と同じファイルシステム・空きが足りないときは None（その場で読み書きする。以前と同じ）"""
    if not s.scratch or not getattr(a, "tmp", None) or getattr(a, "dry_run", False): return None
    path, need = s.scratch; path = str(path)
    try:
        td = Path(a.tmp); td.mkdir(parents=True, exist_ok=True); od = Path(path).parent
        if os.stat(td).st_dev == os.stat(od).st_dev:
            log(f"[{s.name}] {Path(path).name} は出力の場所で作る（--tmp {td} が同じファイルシステム）"); return None
        free = shutil.disk_usage(td).free
        if free < need:
            log(f"[{s.name}] {Path(path).name} は出力の場所で作る（--tmp の空き {human(free)} < 見積もり {human(need)}）"); return None
        d = Path(tempfile.mkdtemp(prefix=f"amipa-{s.name}.", dir=td)); loc = d / Path(path).name
    except OSError as e:
        log(f"[{s.name}] --tmp を使わない（{e}）"); return None
    log(f"[{s.name}] {Path(path).name} を {d} で作って読み、最後に 1 回だけ写す（見積もり {human(need)}、空き {human(free)}）")
    return path, str(loc)


def scratch_copy_back(path, loc):
    """手元の写しを元の場所へ（更新時刻も写す。.gsearch・.genex は .genes の大きさと時刻を目印に持つ）"""
    t0 = time.time(); st = os.stat(loc)
    shutil.copyfile(loc, path + ".copying"); os.utime(path + ".copying", ns=(st.st_atime_ns, st.st_mtime_ns)); os.replace(path + ".copying", path)
    shutil.rmtree(Path(loc).parent, ignore_errors=True)
    log(f"  {Path(path).name} を写し戻した（{human(st.st_size)}、{time.time() - t0:.0f}s）")


def run_cmd(cmd, log_path: Path, env_extra: dict, dry: bool) -> dict:
    """コマンドを流してログに書く。返り値は資源の実測（11-04）: 最大 RSS（wait4、子孫込みの最大）、プロセス木の仮想メモリ・RSS の和の最大
    （10 秒ごとの標本。スケジューラの s_vmem はこちらを縛る）、user / sys の CPU 秒。見積り（sizing）の較正に使う"""
    printable = " ".join(shlex.quote(str(c)) for c in cmd)
    if dry:
        print(f"  (dry-run) {printable}")
        return {}
    env = os.environ.copy()
    env.update({k: str(v) for k, v in env_extra.items()})
    log(f"$ {printable}")
    log(f"  log: {log_path}")
    t0 = time.time()
    with open(log_path, "ab") as lf:
        lf.write(f"\n==== {time.strftime('%Y-%m-%d %H:%M:%S')} {printable}\n".encode())
        lf.flush()
        p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, env=env)
        assert p.stdout is not None
        import threading
        peak = {"vm": 0, "rss": 0}; stop = threading.Event()
        def sample():
            ts = time.time()
            while not stop.is_set():
                vm, rss = _tree_vm(p.pid); peak["vm"] = max(peak["vm"], vm); peak["rss"] = max(peak["rss"], rss)
                stop.wait(1 if time.time() - ts < 60 else 10)   # 最初の 1 分は 1 秒ごと（短い段の山を逃さない）
        th = threading.Thread(target=sample, daemon=True); th.start()
        for raw in p.stdout:
            lf.write(raw)
            lf.flush()
            sys.stdout.write("    " + raw.decode(errors="replace"))
            sys.stdout.flush()
        _, status, ru = os.wait4(p.pid, 0); p.returncode = os.waitstatus_to_exitcode(status) if hasattr(os, "waitstatus_to_exitcode") else (status >> 8)
        stop.set(); th.join(timeout=5)
        rc = p.returncode
    use = {"maxrss_gb": round(ru.ru_maxrss / 1048576, 2), "peak_vm_gb": round(peak["vm"] / 1048576, 2), "peak_rss_tree_gb": round(peak["rss"] / 1048576, 2),
           "user_s": round(ru.ru_utime, 1), "sys_s": round(ru.ru_stime, 1)}
    if rc != 0:
        die(f"失敗 (rc={rc}, 最大 RSS {use['maxrss_gb']} GB, 仮想の最大 {use['peak_vm_gb']} GB): {printable}\n  ログ: {log_path}")
    log(f"  ok ({time.time() - t0:.1f}s, 最大 RSS {use['maxrss_gb']} GB, 仮想の最大 {use['peak_vm_gb']} GB, user {use['user_s']} s, sys {use['sys_s']} s)")
    return use


def _other_sidecars(b: Bundle) -> list:
    """manifest の明示の一覧に無い <db>.* のファイル（.anc・.genex・.gsearch・.refx・.tiledx・.travx(.arr)・.xtiles・.leafsizes.npz など、
    後から増えた段の出力）。11-18: これらが manifest に載らず、manifest を頼りに配ると閲覧に要るサイドカーが落ちた。途中の一時物は除く"""
    known = {b.db, b.annot, b.tiled, b.collapse_sidecar, b.trav, b.xdepth, b.rlabel, b.segnames, b.genes, b.ann}
    out = []
    for p in sorted(b.root.glob(f"{b.db.name}.*")):
        if p in known or not p.is_file() or p.name.endswith((".reads", ".hapidx", ".nametri")): continue
        if p.name.endswith(".ncol"): continue   # 11-21: ノードの列ファイルは前処理の後の段だけが読む（閲覧には要らない。全ゲノムで 8 GB。ncol.py build で作り直せる）
        suf = p.name[len(b.db.name):]
        if ".tmp" in suf or ".new" in suf or "bak" in suf or suf.endswith(("-journal", "-wal", "-shm")): continue
        out.append(p)
    return out


def _old_manifest(b: Bundle) -> dict:
    """今の manifest.json（無い・読めなければ {}）。upgrade で書き直すとき、作ったときにしか分からない値を引き継ぐ"""
    try:
        return json.loads((b.root / "manifest.json").read_text())
    except Exception:
        return {}


def manifest_display(b: Bundle, state: dict) -> dict | None:
    """manifest の display（既定のノードの長さ node_scale）。利用者の値（--node-scale、または manifest に手で書いた値）を優先し、
    無ければ nodescale 段の測定（work/nodescale.json）。どちらも無ければ前の manifest の値をそのまま"""
    sys.path.insert(0, str(PKG)); import node_scale
    measured = None
    if b.nodescale.exists():
        try: measured = json.loads(b.nodescale.read_text())
        except Exception as e: log(f"manifest: {b.nodescale.name} を読めない（{e}）")
    user = (state.get("display") or {}).get("node_scale")
    return node_scale.compose_display(_old_manifest(b).get("display"), user, measured)


def set_display(state: dict, a) -> bool:
    """--node-scale を state["display"] に（"" か auto で消す＝測った値に戻す）。変えたら True"""
    v = getattr(a, "node_scale", None)
    if v is None:
        return False
    d = dict(state.get("display") or {}); old = d.get("node_scale")
    v = str(v).strip().lower()
    if v in ("", "auto"):
        d.pop("node_scale", None)
    else:
        try: f = float(v)
        except ValueError: raise ValueError(f"--node-scale は 0.1〜6 の数か auto: {v}")
        if not 0.1 <= f <= 6: raise ValueError(f"--node-scale は 0.1〜6（viewer のスライダーの範囲）: {v}")
        d["node_scale"] = f
    if d: state["display"] = d
    else: state.pop("display", None)
    return d.get("node_scale") != old


def write_manifest(b: Bundle, hash_limit_gb: float, a=None) -> None:
    import sqlite3
    con = sqlite3.connect(f"file:{b.db}?mode=ro", uri=True)
    meta = dict(con.execute("SELECT key,value FROM db_meta"))
    row = con.execute("SELECT maxlayer FROM stats LIMIT 1").fetchone()
    con.close()

    files = []
    for p in [b.db, b.annot, b.tiled, b.collapse_sidecar, b.trav, b.xdepth, b.rlabel, b.segnames, b.genes, b.ann] + sorted(b.root.glob(f"{b.db.name}.hapidx")) \
            + sorted(b.root.glob(f"{b.db.name}.nametri")) \
            + sorted(b.root.glob(f"{b.db.name}.reads")) + _other_sidecars(b):
        if not p.exists():
            continue
        e = {"name": p.name, "bytes": p.stat().st_size}
        if e["bytes"] <= hash_limit_gb * 1e9:
            h = hashlib.sha256()
            with open(p, "rb") as f:
                for chunk in iter(lambda: f.read(8 << 20), b""):
                    h.update(chunk)
            e["sha256"] = h.hexdigest()
        else:
            e["sha256"] = None
            e["sha256_skipped"] = f"> {hash_limit_gb}GB (--hash-limit-gb で変更)"
        files.append(e)
    for d in (b.distill, b.reads_dir):
        if d.is_dir():
            tot = sum(f.stat().st_size for f in d.rglob("*") if f.is_file())
            files.append({"name": d.name, "kind": "dir", "bytes": tot})

    state = b.load_state()
    man = {
        "bundle_version": 1,
        "name": b.name,
        "db": b.db.name,
        "label": prov.label_of(state),   # 画面の DB の一覧に出す名前（無ければファイル名）。prep relabel で変える
        "schema_version": int(meta.get("schema_version", 0)),
        "maxlayer": row[0] if row else None,
        "features": [x for x in meta.get("features", "").split(",") if x],
        "emitter_rev": meta.get("emitter_rev"),
        # LOD 木の材料（どのバブル分解器・どの割り当て方で作ったか）
        "lod": {"decomposer": getattr(a, "decomposer", None), "flood": getattr(a, "flood", None)} if a is not None else _old_manifest(b).get("lod"),
        "db_built_at": meta.get("built_at"),
        "files": files,
        "total_bytes": sum(f["bytes"] for f in files),
        "built_by": "amipa-prep",
        "manifest_built_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        # どの GFA から・どの注釈とリードで・どの版で作ったか（provenance.collect。段の鍵には入らない）
        "provenance": prov.collect(b.root, b.name, state, meta),
    }
    disp = manifest_display(b, state)
    if disp:
        man["display"] = disp
    if b.homol.exists():   # 11-27: 相同な組の索引の要約（viewer の Homology が使う）
        try:
            ch = sqlite3.connect(f"file:{b.homol}?mode=ro", uri=True)
            hm = {k: json.loads(v) for k, v in ch.execute("SELECT key, value FROM meta")}; ch.close()
            man["homol"] = {k: hm.get(k) for k in ("format", "k", "dmax", "rmult", "min_score", "best_factor", "links", "impl")}
        except Exception as e:
            log(f"manifest: {b.homol.name} を読めない（{e}）")
    out = b.root / "manifest.json"
    out.write_text(json.dumps(man, indent=2, ensure_ascii=False) + "\n")
    log(f"manifest.json: {len(files)} files / {human(man['total_bytes'])}")


def rename_aliases(state: dict, b: Bundle) -> list:
    """名前を付け替えた出力一式で、段の鍵を「付け替える前の書き方」で計算し直すための (pairs, sig_alias) の列。
    新しい付け替えから順に 1 つ、2 つ…と戻したもの。付け替えの後で走り直した段は今の書き方の鍵と一致するので使わない"""
    recs = list(reversed(state.get("renames") or []))
    out = []
    pairs_acc: list = []
    steps = []
    nxt_from = None
    for i, r in enumerate(recs):
        cands = {r["to_root"]} | ({str(b.root)} if i == 0 else set()) | ({nxt_from} if nxt_from else set())
        pr = prov.path_pairs(sorted(c for c in cands if c), r["to_name"], r["from_root"], r["from_name"])
        steps.append((sorted(c for c in cands if c), r, pr))
        pairs_acc = pairs_acc + pr
        nxt_from = r["from_root"]
        st_now = list(steps)

        def alias(path: str, sg: str, _steps=st_now) -> str:
            for roots, rec, pr2 in _steps:
                rel = next((path[len(c) + 1:] for c in roots if path.startswith(c + "/")), None)
                old_new = (rec.get("sigs") or {}).get(rel) if rel else None
                if old_new and sg == old_new[1]:
                    sg = old_new[0]
                path = prov._remap(path, pr2)
            return sg
        out.append((list(pairs_acc), alias))
    return out


def execute(b: Bundle, a, want: list[str]) -> None:
    b.mkdirs()
    state = b.load_state()
    # 入力の GFA の名前・大きさ・時刻と、利用者の表示名・出所（段の鍵には入らない。manifest の provenance へ）
    if getattr(a, "gfa", None):
        src = prov.gfa_source_info(a.gfa)
        hdr = prov.gfa_header(a.gfa)
        if hdr:
            src["header"] = hdr[:5]
        if {k: v for k, v in (state.get("source") or {}).items()} != src:
            state["source"] = src
    try:
        prov.set_user(state, {k: getattr(a, k, None) for k in prov.USER_KEYS})
        set_display(state, a)
        _c, warns = prov.set_credits(state, getattr(a, "credits", None))
        for w in warns:
            log(f"--credits: {w}")
    except ValueError as e:
        die(str(e))
    if not a.dry_run:
        b.save_state(state)
    aliases = rename_aliases(state, b)
    # 12-11（reads-format3）: upgrade --only reads3 で .reads を新しい形に作り直した出力一式。.reads の署名（read_src・read_chunk）は変わるが、
    #   xdepth・tiled の出力は整列 id の付け方によらない（rlabel・readsaln は upgrade が作り直した）ので、前の署名で計算した鍵とも比べる
    if state.get("sig_equiv"):
        eq = {(e["path"], e["new"]): e["old"] for e in state["sig_equiv"]}
        aliases = aliases + [([], lambda path, sg, _eq=eq: _eq.get((path, sg), sg))]
    stages = build_stages(b, a)

    # 走らせる対象を決める（存在しない段＝入力が指定されていない任意段は飛ばす）
    plan = []
    for name in STAGES:
        if name not in stages or name not in want:
            continue
        plan.append(name)

    def is_fresh(name: str, s: Stage) -> bool:
        rec = state["stages"].get(name, {})
        if not (rec.get("status") == "done" and s.outputs_ok() and not a.force and name != "bundle"):
            return False
        if not (rec.get("key") == s.key()
                # 名前を付け替えた出力一式: 付け替える前の書き方で計算した鍵と比べる（prep rename。どの段もやり直しにならない）
                or any(rec.get("key") == s.key(pr, al) for pr, al in aliases)):
            return False
        old = rec.get("watch") or {}
        return all(old.get(k, v) == v for k, v in s.watch_sigs().items())

    # 計画表示（★あくまで「今の時点での見込み」。前段が出力を書き換えれば後段は run に変わる）
    log(f"バンドル: {b.root}  (name={b.name})")
    print("  段        見込み 内容")
    for name in plan:
        print(f"  {name:<9} {'skip' if is_fresh(name, stages[name]) else 'run':<6} {stages[name].note}")
    if a.dry_run:
        log("--dry-run なので実行しない")
        for name in plan:
            if not is_fresh(name, stages[name]):
                for c in stages[name].cmds:
                    print("   ", " ".join(shlex.quote(str(x)) for x in c))
        return

    for name in plan:
        # ★前段の出力に依存して中身が変わる段がある（① の入力 GFA、② の pvst 一覧）ので、
        #   実行直前に作り直す。判定も**ここで**やり直す：同じ実行の中で前段が出力を書き換えた
        #   場合、最初に立てた計画のままだと後段が「変更なし」と誤判定されて取り残される
        #   （例: emit をやり直したのに annot が古い DB のまま残る）。
        stages = build_stages(b, a)
        if name not in stages:   # 11-16: 前段の結果で段が無くなった（distill の後でパスが無いと分かると trav 段を作らない）。以前は KeyError で止まった
            log(f"[{name}] この入力では作らない段（パスが無いなど）→ 飛ばす")
            continue
        s = stages[name]
        if is_fresh(name, s):
            log(f"[{name}] 変更なし → 飛ばす")
            rec = state["stages"][name]
            old = rec.get("watch") or {}
            new = {k: v for k, v in s.watch_sigs().items() if k not in old}
            if new and not a.dry_run:
                rec["watch"] = {**old, **new}   # 札の無い古い記録に今の署名を書き足す（次からはこれと比べる）
                b.save_state(state)
            continue
        miss = s.missing_inputs()
        if miss:
            # ★manifest は「今あるものの目録」なので、本体がまだ無いのは**失敗ではない**。
            #   段別にジョブを投げる使い方（--only <段>）では毎回ここに来るので、
            #   die すると emit 前の段が軒並み「終了ステータス 1」に見えてしまう。
            if name == "bundle":
                log(f"[bundle] 本体がまだ無いので manifest は作らない（{', '.join(miss)}）")
                continue
            die(f"[{name}] 入力が無い: {', '.join(miss)}\n"
                f"  前の段をまだ走らせていないか、--out が違う可能性がある。"
                f"  `amipa prep status --out {b.root}` で確認する。")
        log(f"[{name}] {s.note}")
        for d in s.mkdirs:
            Path(d).mkdir(parents=True, exist_ok=True)
        t0 = time.time(); usage = {}
        sc = scratch_place(s, a)   # genes-v3 G1: (元のファイル, 手元の写し) か None
        try:
            for c in s.cmds:
                if c[0] == "<internal:manifest>":
                    write_manifest(b, a.hash_limit_gb, a)
                else:
                    if sc and [str(x) for x in c[:3]] == ["mv", "-f", sc[0]]:
                        scratch_copy_back(*sc); sc = None
                    cc = [sc[1] if (sc and str(x) == sc[0]) else x for x in c] if sc else c
                    u = run_cmd(cc, b.logs / f"{name}.log", s.env, a.dry_run)
                    for k, v in u.items(): usage[k] = round(usage.get(k, 0) + v, 2) if k.endswith("_s") else max(usage.get(k, 0), v)
            if sc: scratch_copy_back(*sc); sc = None   # mv の無い段（写し戻すだけ）
        except SystemExit:
            if sc: shutil.rmtree(Path(sc[1]).parent, ignore_errors=True)
            for f in s.cleanup:
                try:
                    Path(f).unlink()
                    log(f"[{name}] 途中のファイルを消した: {f}")
                except FileNotFoundError:
                    pass
            raise
        if not s.outputs_ok():
            die(f"[{name}] 出力が揃っていない: {[str(o) for o in s.outputs]}")
        state["stages"][name] = {
            "status": "done", "key": s.key(), "secs": round(time.time() - t0, 1), "usage": usage,   # 資源の実測（run_cmd の注記）
            **({"watch": s.watch_sigs()} if s.watch else {}),
            "finished_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
            "prep_rev": PREP_REV,
            "outputs": [str(o) for o in s.outputs],
            "cmds": [[str(x) for x in c] for c in s.cmds],
        }
        # ★後段の記録は消さない。後段の鍵は「自分の入力ファイルの署名」を含むので、
        #   この段が実際に出力を書き換えたなら後段の鍵が自動的に変わって再実行される。
        #   一律に消すと、無関係な段（例: バブル分解をやり直しただけなのに layout）まで無駄に走る。
        b.save_state(state)

    log("完了。viewer で開く例:")
    print(f"  docker run --rm -v {b.root}:/data:ro ghcr.io/kamadahiroaki/amipa-viewer check")
    print(f"  apptainer exec --cleanenv -B {b.root}:/data:ro amipa-viewer.sif amipa check")


# ─────────────────────── 表示名・出所・名前の付け替え ───────────────────────

def cmd_relabel(a) -> None:
    """表示名と出所だけを書き換える。state.json の provenance と manifest.json の label・provenance。DB とサイドカーには触らない"""
    b = Bundle(a.out)
    if not b.db.exists():
        die(f"本体 {b.db.name} が無い: {b.root}")
    state = b.load_state()
    if a.show:
        man = {}
        try:
            man = json.loads((b.root / "manifest.json").read_text())
        except (OSError, ValueError):
            pass
        print(json.dumps({"name": b.name, "label": man.get("label", prov.label_of(state)),
                          "provenance": man.get("provenance") or prov.collect(b.root, b.name, state),
                          "display": man.get("display")}, indent=2, ensure_ascii=False))
        return
    if a.gfa:
        g = Path(a.gfa).resolve()
        if not g.exists():
            die(f"--gfa が無い: {g}")
        src = prov.gfa_source_info(g)
        hdr = prov.gfa_header(g)
        if hdr:
            src["header"] = hdr[:5]
        state["source"] = src
    try:
        changed = prov.set_user(state, {k: getattr(a, k, None) for k in prov.USER_KEYS})
        c_changed, warns = prov.set_credits(state, getattr(a, "credits", None))
        for w in warns:
            log(f"--credits: {w}")
        if c_changed:
            changed.append("credits")
    except ValueError as e:
        die(str(e))
    try:
        if set_display(state, a):
            changed.append("node_scale")
    except ValueError as e:
        die(str(e))
    b.save_state(state)
    if prov.patch_manifest(b.root, b.name, state):
        if getattr(a, "node_scale", None) is not None:   # display も（--node-scale を渡したときだけ）
            mp = b.root / "manifest.json"; man = json.loads(mp.read_text()); disp = manifest_display(b, state)
            if disp: man["display"] = disp
            else: man.pop("display", None)
            mp.with_suffix(".json.tmp").write_text(json.dumps(man, indent=2, ensure_ascii=False) + "\n"); mp.with_suffix(".json.tmp").replace(mp)
            log(f"display: {json.dumps(disp, ensure_ascii=False)}")
        log(f"manifest.json の label・provenance を書き直した（変えた項目: {', '.join(changed + (['source'] if a.gfa else [])) or 'なし'}）")
    else:
        log("manifest.json がまだ無い。state.json にだけ記録した（bundle 段で manifest に入る）")
    log(f"label: {prov.label_of(state) or '（なし。画面にはファイル名を出す）'}")


def cmd_upgrade(a) -> None:
    """既存の出力一式に、viewer を速くする前計算だけを足す（DB・サイドカーは作り直さない。11-25 linear-fast）:
      atoms   … <db>.travx に原子ごとの株の通過の回数（atom_stats、trav_atoms.py。Linear の /atoms）
      analyze … <db>.genes の gene の索引の統計（ANALYZE gene。遺伝子の密度の問い合わせの計画）。.genex・.gsearch の目印（genes_size）も書き直す
      linlod  … <db>.linlod（Linear の広い窓の詳細度の段、trav_linlod.py、11-26）。.trav・.travx と合わない（作り直した後）ものも作り直す
      gdens   … 遺伝子の密度のピラミッド <db>.gdens（gene_density.py。Linear の全景の遺伝子の帯）
      restamp … 以前の analyze で目印がずれた .genex・.gsearch・.gdens を直す（差が統計の頁の分のときだけ。既定には入らない）
      readsaln … 整列 id → (サンプル, voff) の固定幅の配列 <db>.reads.aln（reads_alnidx.py。塩基の段のリードの行の位置を引く。.reads は変えない）
      refxthin … 全体表示の参照の位置の点の間引き <db>.refx.thin（trav_refx_thin.py。.refx は変えない）
      reads3  … リードを今の形（位置の順の実体・形式 3 の転置索引）に作り直す（既定には入らない。upgrade_reads3）
      cnv     … Linear のコピー数 <db>.cnv（trav_cnv.py、12-14。既定には入らない。.trav と合わなければ作り直す）
      genevar … 配列の違いの効果（genevar_build.py）と <db>.genex を今の規則で作り直す（12-15。既定には入らない。upgrade_genevar）
    atoms・analyze・linlod・gdens・readsaln・refxthin は既にあれば飛ばす（--force でやり直す）。viewer はどれが無くても動く（その場で計算・問い合わせ側で索引を選ぶ）"""
    import sqlite3
    sys.path.insert(0, str(PKG)); import trav_atoms
    b = Bundle(a.out); want = set((a.only or "atoms,analyze,linlod,gdens,readsaln,refxthin").split(","))
    if "atoms" in want:
        if not (b.travx.exists() and b.trav.exists()): log("atoms: .travx か .trav が無いので飛ばす")
        else:
            c = sqlite3.connect(str(b.travx)); has = c.execute("SELECT 1 FROM sqlite_master WHERE name='atom_stats'").fetchone() is not None
            has = has and c.execute("SELECT 1 FROM atom_stats WHERE minanch=?", (trav_atoms.ATOMS_MINANCH,)).fetchone() is not None; c.close()
            if has and not a.force: log("atoms: 既にある")
            else: t0 = time.time(); n = trav_atoms.write(str(b.travx), str(b.trav)); log(f"atoms: {b.travx.name} に atom_stats（{n:,} 文字）{time.time() - t0:.1f} s")
    def stamp_sidecars(old_size: int | None) -> None:
        # .genex・.gsearch は作ったときの .genes の大きさを meta.genes_size に持ち、viewer は合わなければ使わない（作り直しが要る、と出して遅い経路へ）。
        # ANALYZE は .genes に頁を足すので大きさが変わる。中身（遺伝子・トークン）は変わらないので、ANALYZE の前の大きさで作られていた物だけ書き直す。
        # 11-26（v2-bugs）: ヒト v2 で upgrade の analyze の後、.genex・.gsearch が両方とも使われなくなり、遺伝子のレーンが 11〜18 秒・検索が遅い経路になった
        st = b.genes.stat()
        for side in (b.genex, b.gsearch, b.gdens):
            if not side.exists(): continue
            c2 = sqlite3.connect(str(side)); row = c2.execute("SELECT value FROM meta WHERE key='genes_size'").fetchone()
            cur = int(row[0]) if row and str(row[0]).isdigit() else None
            if cur == st.st_size: c2.close(); continue
            # old_size が無い（restamp）ときは、差が ANALYZE の統計の頁の分（数 MiB 以下）に収まる場合だけ
            ok = (old_size is not None and cur == old_size) or (old_size is None and cur is not None and 0 <= st.st_size - cur <= 16 << 20)
            if ok:
                c2.execute("INSERT OR REPLACE INTO meta VALUES ('genes_size', ?)", (str(st.st_size),))
                if c2.execute("SELECT 1 FROM meta WHERE key='genes_mtime'").fetchone(): c2.execute("UPDATE meta SET value=? WHERE key='genes_mtime'", (str(int(st.st_mtime)),))
                c2.commit(); log(f"{side.name}: .genes の大きさの目印を {cur} → {st.st_size} に書き直した（中身は同じ）")
            else: log(f"{side.name}: .genes と合わない（目印 {cur}、今 {st.st_size}）。ANALYZE の差ではないので書き直さない（作り直しが要る）")
            c2.close()
    if "analyze" in want:
        if not b.genes.exists(): log("analyze: .genes が無いので飛ばす")
        else:
            c = sqlite3.connect(str(b.genes))
            has = c.execute("SELECT 1 FROM sqlite_master WHERE name='sqlite_stat1'").fetchone() is not None and c.execute("SELECT 1 FROM sqlite_stat1 WHERE tbl='gene'").fetchone() is not None
            if has and not a.force: log("analyze: 既にある"); c.close()
            else:
                old = b.genes.stat().st_size; t0 = time.time(); c.execute("ANALYZE gene"); c.commit(); c.close(); log(f"analyze: {b.genes.name} の gene {time.time() - t0:.1f} s")
                stamp_sidecars(old)
    if "genes6" in want:   # genes-v3: .genes を format 6（GFF の行の数値の列を遺伝子の順の zstd の塊に）へ。genes 段は流し直さない
        if not b.genes.exists(): log("genes6: .genes が無いので飛ばす")
        else:
            import genes_v6
            old = b.genes.stat().st_size
            if genes_v6.convert(str(b.genes), getattr(a, "tmp", None) or None, max(1, int(getattr(a, "threads", 1) or 1)), True, log):
                # .genex・.gsearch・.gdens は .genes の大きさ・時刻を目印に持つ。中身（遺伝子・トークン）は同じなので目印だけ書き直す
                st = b.genes.stat()
                for side in (b.genex, b.gsearch, b.gdens):
                    if not side.exists(): continue
                    c2 = sqlite3.connect(str(side)); row = c2.execute("SELECT value FROM meta WHERE key='genes_size'").fetchone()
                    if row and str(row[0]) == str(old):
                        c2.execute("INSERT OR REPLACE INTO meta VALUES ('genes_size', ?)", (str(st.st_size),))
                        if c2.execute("SELECT 1 FROM meta WHERE key='genes_mtime'").fetchone(): c2.execute("UPDATE meta SET value=? WHERE key='genes_mtime'", (str(int(st.st_mtime)),))
                        c2.commit(); log(f"{side.name}: .genes の目印を書き直した（{old} → {st.st_size}）")
                    else: log(f"{side.name}: 目印 {row[0] if row else None} が変換前の .genes（{old}）と合わない → 書き直さない（作り直しが要る）")
                    c2.close()
    if "gdens" in want:   # 11-26: 遺伝子の密度のピラミッド（gene_density.py）。既にあって目印が合えば飛ばす（--force でやり直す）
        if not (b.genes.exists() and b.trav.exists()): log("gdens: .genes か .trav が無いので飛ばす")
        else:
            ok = False
            if b.gdens.exists() and not a.force:
                try:
                    c3 = sqlite3.connect(str(b.gdens)); m = dict(c3.execute("SELECT key, value FROM meta").fetchall()); c3.close()
                    ok = m.get("genes_size") == str(b.genes.stat().st_size) and m.get("trav_size") == str(b.trav.stat().st_size)
                except Exception: ok = False
            if ok: log("gdens: 既にある")
            else:
                sys.path.insert(0, str(PKG)); import gene_density
                t0 = time.time(); gene_density.build(str(b.genes), str(b.trav), str(b.gdens), log=log); log(f"gdens: {b.gdens.name} {time.time() - t0:.1f} s")
    if "restamp" in want and b.genes.exists():   # 既に analyze で目印がずれた出力一式（11-26 以前の upgrade）を直す。既定には入れない
        stamp_sidecars(None)
    if "readsaln" in want:   # 11-28: 整列 id → (サンプル, voff) の固定幅の配列 <db>.reads.aln（reads_alnidx.py）。.reads は変えない。無くても viewer は read_aln を引く
        rs = Path(str(b.db) + ".reads")
        if not rs.exists(): log("readsaln: .reads が無いので飛ばす")
        else:
            sys.path.insert(0, str(PKG)); import reads_alnidx
            out = str(rs) + ".aln"
            if reads_alnidx.current(str(rs), out) and not a.force: log("readsaln: 既にある（.reads と組）")
            else: reads_alnidx.build(str(rs), out, log=log)
    if "refxthin" in want:   # 11-28: 全体表示の参照の位置の点の間引き <db>.refx.thin（trav_refx_thin.py）。.refx は変えない。無くても viewer は .refx を読む
        if not b.refx.exists(): log("refxthin: .refx が無いので飛ばす")
        else:
            sys.path.insert(0, str(PKG)); import trav_refx_thin
            out = str(b.refx) + ".thin"
            if trav_refx_thin.current(str(b.refx), out) and not a.force: log("refxthin: 既にある（.refx と組）")
            else: trav_refx_thin.build(str(b.refx), out, log=log)
    if "reads3" in want:   # 12-11: リード索引を新しい形（位置の順の実体・形式 3 の転置索引）に作り直す。既定には入らない
        upgrade_reads3(b, a)
    if "homol" in want:   # 11-27: 相同な組の索引（段 homol と同じもの。段の鍵を state.json に記録し、manifest を書き直す）
        upgrade_homol(b, a)
    if "gfunc" in want:   # 12-11: 遺伝子の正式名と機能の分類（工程 gfunc と同じもの。段の鍵を記録する）
        upgrade_gfunc(b, a)
    if "genevar" in want:   # 12-15（lof-cause-fix）: 配列の違いの効果（genevar）と .genex を今の規則で作り直す。既定には入らない
        upgrade_genevar(b, a)
    if "cnvar" in want:   # 12-14: コピー数のばらつき <db>.tiledcn（段 cnvar と同じもの）
        upgrade_cnvar(b, a)
    if "nodescale" in want:   # 12-11: 既定のノードの長さ（段 nodescale と同じもの。段の鍵を記録し、manifest の display を書き直す）
        upgrade_nodescale(b, a)
    if "cnv" in want:   # 12-14（cnv-linear）: Linear のコピー数 <db>.cnv（trav_cnv.py）。.trav と合わない（作り直した後）ものも作り直す
        if not (b.trav.exists() and b.distill.exists()): log("cnv: .trav か .distill が無いので飛ばす")
        else:
            cur = False
            if b.cnv.exists():
                try:
                    c = sqlite3.connect(f"file:{b.cnv}?mode=ro", uri=True); m = dict(c.execute("SELECT key, value FROM meta").fetchall()); c.close()
                    cur = m.get("format") == "1" and m.get("trav_size") == str(b.trav.stat().st_size)
                except Exception: cur = False
            if cur and not a.force: log("cnv: 既にある（.trav と合う）")
            else:
                t0 = time.time(); env = {**os.environ, **thread_env(1), "NUMBA_NUM_THREADS": "1", "AMIPA_CNV_THREADS": str(max(1, getattr(a, "threads", 0) or 4))}
                subprocess.run([sys.executable, str(PKG / "trav_cnv.py"), str(b.trav), str(b.distill), str(b.cnv)], check=True, env=env)
                log(f"cnv: {b.cnv.name}（{b.cnv.stat().st_size / 1e6:.1f} MB）{time.time() - t0:.1f} s")
    if "linlod" in want:
        if not (b.travx.exists() and b.trav.exists()): log("linlod: .travx か .trav が無いので飛ばす")
        else:
            cur = False
            if b.linlod.exists():
                try:
                    c = sqlite3.connect(f"file:{b.linlod}?mode=ro", uri=True); m = dict(c.execute("SELECT key, value FROM meta").fetchall()); c.close()
                    c = sqlite3.connect(f"file:{b.travx}?mode=ro", uri=True); xb = (c.execute("SELECT value FROM meta WHERE key='built'").fetchone() or [""])[0]; c.close()
                    cur = m.get("format") == "5" and m.get("sub") == "2" and m.get("trav_size") == str(b.trav.stat().st_size) and m.get("travx_built") == xb
                except Exception: cur = False
            if cur and not a.force: log("linlod: 既にある（.trav・.travx と合う）")
            else:
                t0 = time.time(); env = {**os.environ, **thread_env(1), "NUMBA_NUM_THREADS": "1"}
                subprocess.run([sys.executable, str(PKG / "trav_linlod.py"), str(b.trav), str(b.travx), str(b.linlod)], check=True, env=env)
                log(f"linlod: {b.linlod.name}（{b.linlod.stat().st_size / 1e6:.1f} MB）{time.time() - t0:.1f} s")


def upgrade_reads3(b: Bundle, a) -> None:
    """upgrade --only reads3（12-11、reads-format3）: 既にある出力一式のリードを、今の reads_attach.py の形に作り直す。
      - 入力は出力一式の中の実体（reads/<sample>.gaf.zst）。元の GAF は要らない（実体は GAF の行を zstd に詰めたもの。捨てたタグは戻らない）
      - 実体を Linear の横軸の位置の順に並べ替え（整列 id もこの順）、転置索引を形式 3（node_reads_blk）で書く
      - 新しい実体と .reads を横に作り、整列の数がサンプルごとに前と同じことを確かめてから入れ替える（前のものは消す）
      - 整列 id が変わるので、整列 id を持つ .rlabel（記録にある TSV から）と .reads.aln を作り直す。.xdepth と .tiled のリードの数は整列 id によらないので
        そのまま使い、state.json に新旧の署名の対応（sig_equiv）を残して、次の run でやり直しにならないようにする"""
    import sqlite3, shutil
    rs = Path(str(b.db) + ".reads")
    if not rs.exists():
        log("reads3: .reads が無いので飛ばす"); return
    c = sqlite3.connect(f"file:{rs}?mode=ro", uri=True)
    try: m = dict(c.execute("SELECT key, value FROM read_meta"))
    except sqlite3.Error: m = {}
    src = c.execute("SELECT sample_no, sample_id, path FROM read_src ORDER BY sample_no").fetchall()
    nold = dict(c.execute("SELECT sample_no, count(*) FROM read_aln GROUP BY sample_no").fetchall())
    names = "read_name" in {r[1] for r in c.execute("PRAGMA table_info(read_aln)")}
    c.close()
    if m.get("node_reads_format") == "3" and m.get("sorted") in ("linear", "leaf") and not a.force:
        log(f"reads3: 既に新しい形（形式 3、{m.get('sorted')} の順）"); return
    ents = []
    for sn, sid, pth in src:
        p = Path(pth)
        if not p.exists(): p = b.reads_dir / p.name   # 出力一式を動かした後は記録のパスが古い
        if not p.exists(): die(f"reads3: サンプル {sid} の実体が無い（{pth}）")
        ents.append((sn, sid, p))
    if len({sid for _, sid, _ in ents}) != len(ents):
        die("reads3: 同じサンプル名の実体が複数ある（追記を重ねた古い形）。--reads で元の GAF から作り直す")
    tmp = Path(getattr(a, "tmp", None) or os.environ.get("TMPDIR", "/tmp"))
    new_dir = b.root / "reads.new"; new_rs = Path(str(rs) + ".new")
    shutil.rmtree(new_dir, ignore_errors=True); new_rs.unlink(missing_ok=True)
    cmd = [sys.executable, str(PKG / "reads_attach.py"), str(b.db), "--out-dir", str(new_dir), "--sidecar", str(new_rs),
           "--level", str(m.get("zstd_level") or 9), "--threads", str(max(1, int(getattr(a, "threads", 1) or 1))), "--tmp", str(tmp),
           "--drop-tags", m.get("dropped_tags") or ""]   # 実体はもうタグを捨ててある（read_meta の記録を前と同じにするため同じ指定で）
    if m.get("chunk_visits"): cmd += ["--chunk-visits", m["chunk_visits"]]
    if not names: cmd += ["--no-name-index"]
    if b.trav.exists(): cmd += ["--trav", str(b.trav)]
    for _, sid, p in ents: cmd += ["--reads", f"{sid}={p}"]
    t0 = time.time(); b.mkdirs()
    try:
        run_cmd(cmd, b.logs / "reads3.log", thread_env(1), False)
        c = sqlite3.connect(f"file:{new_rs}?mode=ro", uri=True)
        nsid = dict(c.execute("SELECT sample_id, sample_no FROM read_src").fetchall())
        nnew = dict(c.execute("SELECT sample_no, count(*) FROM read_aln GROUP BY sample_no").fetchall()); c.close()
        for sn, sid, _ in ents:
            if nnew.get(nsid.get(sid, -1), 0) != nold.get(sn, 0):
                die(f"reads3: サンプル {sid} の整列の数が合わない（前 {nold.get(sn, 0):,}・新 {nnew.get(nsid.get(sid, -1), 0):,}）。入れ替えない")
    except SystemExit:
        shutil.rmtree(new_dir, ignore_errors=True); new_rs.unlink(missing_ok=True); raise
    old_sig = sig(rs)
    # 入れ替え: 実体は reads/ の中のファイルを置き換え、read_src.path を新しい場所に書き直す
    b.reads_dir.mkdir(exist_ok=True)
    c = sqlite3.connect(str(new_rs))
    for sid, pth in c.execute("SELECT sample_id, path FROM read_src").fetchall():
        dst = b.reads_dir / Path(pth).name
        os.replace(pth, dst); c.execute("UPDATE read_src SET path=? WHERE sample_id=?", (str(dst.resolve()), sid))
    c.execute("INSERT OR REPLACE INTO read_meta VALUES ('out_dir', ?)", (str(b.reads_dir.resolve()),))
    c.commit(); c.close()
    for _, _, p in ents:   # 前の実体のうち、新しいものに置き換わらなかったもの（名前の違う古い実体）を消す
        if p.exists() and p.parent.resolve() == b.reads_dir.resolve() and not any(Path(x).name == p.name for x in os.listdir(new_dir)) and p.name not in {Path(q).name for q in os.listdir(b.reads_dir)}:
            p.unlink()
    shutil.rmtree(new_dir, ignore_errors=True)
    os.replace(new_rs, rs)
    log(f"reads3: .reads を作り直した（{rs.stat().st_size / 1e9:.2f} GB）{time.time() - t0:.1f} s")
    # 整列 id を持つサイドカーを作り直す
    sys.path.insert(0, str(PKG)); import reads_alnidx
    reads_alnidx.build(str(rs), str(rs) + ".aln", log=log)
    state = b.load_state(); rec = state.get("stages", {}).get("rlabel", {})
    if b.rlabel.exists():
        lc = [x for x in (rec.get("cmds") or [[]])[0]]
        labs = [lc[i + 1] for i, x in enumerate(lc[:-1]) if x == "--labels"]   # 記録のコマンドは作ったときの置き場（コンテナの中など）なので、ラベルの指定だけ使う
        if labs and all("=" in x and Path(x.split("=", 1)[1]).exists() for x in labs):
            lcmd = [sys.executable, str(PKG / "reads_labels.py"), str(b.db)]
            for x in labs: lcmd += ["--labels", x]
            run_cmd(lcmd, b.logs / "reads3.log", thread_env(1), False); log("reads3: .rlabel を作り直した")
        else:
            b.rlabel.unlink(); log("reads3: .rlabel を消した（ラベルの TSV が記録に無いか見つからない。add-read-labels で付け直す）")
            state.get("stages", {}).pop("rlabel", None)
    new_sig = sig(rs)
    if old_sig != new_sig:
        state.setdefault("sig_equiv", []).append({"path": str(rs), "old": old_sig, "new": new_sig, "via": "upgrade reads3",
                                                  "at": time.strftime("%Y-%m-%dT%H:%M:%S%z")})
    b.save_state(state)
    write_manifest(b, a.hash_limit_gb, None)


def upgrade_homol(b: Bundle, a) -> None:
    b.mkdirs()
    s = homol_stage(b, a, sys.executable)
    miss = s.missing_inputs()
    if miss:
        log(f"homol: 入力が無いので飛ばす（{', '.join(miss)}）。.ncol が無ければ python3 prep/amipa_prep/ncol.py build {b.db}")
        return
    state = b.load_state()
    rec = state.setdefault("stages", {}).get("homol", {})
    if rec.get("status") == "done" and rec.get("key") == s.key() and s.outputs_ok() and not a.force:
        log("homol: 既にある（入力も設定も変わっていない）")
        return
    log(f"[homol] {s.note}")
    t0 = time.time(); usage = {}
    try:
        for c in s.cmds:
            u = run_cmd(c, b.logs / "homol.log", s.env, False)
            for k, v in u.items(): usage[k] = round(usage.get(k, 0) + v, 2) if k.endswith("_s") else max(usage.get(k, 0), v)
    except SystemExit:
        for f in s.cleanup:
            Path(f).unlink(missing_ok=True)
        raise
    state["stages"]["homol"] = {"status": "done", "key": s.key(), "secs": round(time.time() - t0, 1), "usage": usage,
                                "finished_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "prep_rev": PREP_REV,
                                "outputs": [str(o) for o in s.outputs], "cmds": [[str(x) for x in c] for c in s.cmds], "via": "upgrade"}
    b.save_state(state)
    write_manifest(b, a.hash_limit_gb, None)
    log(f"homol: {b.homol.name}（{b.homol.stat().st_size / 1e6:.1f} MB）{time.time() - t0:.1f} s")


def upgrade_genevar(b: Bundle, a) -> None:
    """upgrade --only genevar（12-15 lof-cause-fix）: genes 段のうち genevar_build.py と genex_build.py だけを流し直し、<db>.genex を置き換える。
    .genes・.gsearch・.gdens・genelof は変えない（genes 段の注釈ファイルが手元に無くても .genes から作り直せる）。
    gcol（遺伝子の列ファイル）は work/genes.gcol があればそれを、無ければ .genes から作って終わったら消す。work/genelof.npz が無ければ genelof も流す。
    出力は genes 段を同じ版で流したときの genevar・genex と同じ"""
    for p in (b.genes, b.distill, b.trav):
        if not p.exists(): log(f"genevar: {p.name} が無いので飛ばす"); return
    b.mkdirs(); tmp = Path(getattr(a, "tmp", None) or b.work); th = max(1, int(getattr(a, "threads", 1) or 1))
    env = {**thread_env(1)}; lg = b.logs / "genevar.log"; py = sys.executable
    gcol_p = b.work / "genes.gcol"; made_gcol = not gcol_p.exists(); lof = b.work / "genelof.npz"; var_new = b.work / "genevar.new.npz"
    if made_gcol: gcol_p = tmp / f"{b.genes.name}.gcol"   # 12-16: 作るときは一時の置き場に（全ゲノム v2 で数十 GB。3 つの工程が繰り返し読む）
    t0 = time.time()
    cmds = ([[py, str(PKG / "gcol.py"), str(b.genes), str(gcol_p), "--tmp", str(tmp), "--threads", str(th)]] if made_gcol else []) \
        + ([[py, str(PKG / "genelof_build.py"), str(b.genes), str(b.distill), str(lof), "--gcol", str(gcol_p), "--threads", str(th)]] if not lof.exists() else []) \
        + [[py, str(PKG / "genevar_build.py"), str(b.genes), str(b.distill), str(var_new), "--gcol", str(gcol_p), "--threads", str(th)],
           [py, str(PKG / "genex_build.py"), str(b.genes), str(b.trav), str(b.genex) + ".tmp", "--lof", str(lof), "--vfx", str(var_new), "--gcol", str(gcol_p), "--tmp", str(tmp), "--threads", str(th)],
           ["mv", "-f", str(b.genex) + ".tmp", str(b.genex)],
           ["mv", "-f", str(var_new), str(b.work / "genevar.npz")]]
    try:
        for c in cmds: run_cmd(c, lg, env, False)
    finally:
        if made_gcol: gcol_p.unlink(missing_ok=True)
        Path(str(b.genex) + ".tmp").unlink(missing_ok=True)
    log(f"genevar: {b.genex.name} を作り直した（{time.time() - t0:.0f} s、記録 {lg}）")


def upgrade_gfunc(b: Bundle, a) -> None:
    """upgrade --only gfunc: 工程 gfunc を走らせ（入力・設定が変わっていなければ飛ばす）、manifest を書き直す（出典に NCBI Gene・GO が入る）。
    viewer は manifest を見ずに <db>.gfunc を探す"""
    b.mkdirs()
    s = gfunc_stage(b, a, sys.executable)
    if s is None:
        log("gfunc: --gene-func-taxon と --gene-info が要る（--gene2go・--go-obo を足すと機能の分類も）"); return
    miss = s.missing_inputs()
    if miss: log(f"gfunc: 入力が無いので飛ばす（{', '.join(miss)}）"); return
    state = b.load_state()
    rec = state.setdefault("stages", {}).get("gfunc", {})
    if rec.get("status") == "done" and rec.get("key") == s.key() and s.outputs_ok() and not a.force:
        log("gfunc: 既にある（入力も設定も変わっていない）"); return
    log(f"[gfunc] {s.note}"); t0 = time.time(); usage = {}
    try:
        for c in s.cmds:
            u = run_cmd(c, b.logs / "gfunc.log", s.env, False)
            for k, v in u.items(): usage[k] = round(usage.get(k, 0) + v, 2) if k.endswith("_s") else max(usage.get(k, 0), v)
    except SystemExit:
        for f in s.cleanup: Path(f).unlink(missing_ok=True)
        raise
    state["stages"]["gfunc"] = {"status": "done", "key": s.key(), "secs": round(time.time() - t0, 1), "usage": usage,
                                "finished_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "prep_rev": PREP_REV,
                                "outputs": [str(o) for o in s.outputs], "cmds": [[str(x) for x in c] for c in s.cmds], "via": "upgrade"}
    b.save_state(state)
    if (b.root / "manifest.json").exists(): write_manifest(b, a.hash_limit_gb, None)   # 出典（credits の NCBI Gene・GO）と sidecars に入れる
    log(f"gfunc: {b.gfunc.name}（{b.gfunc.stat().st_size / 1e6:.2f} MB）{time.time() - t0:.1f} s")


def upgrade_nodescale(b: Bundle, a) -> None:
    """upgrade --only nodescale: 段 nodescale を走らせ（入力が変わっていなければ飛ばす）、manifest の display だけを書き直す
    （sha256 は計算し直さない。manifest が無ければ state.json にだけ記録し、次の bundle 段で入る）"""
    b.mkdirs()
    s = nodescale_stage(b, sys.executable)
    miss = s.missing_inputs()
    if miss:
        log(f"nodescale: 入力が無いので飛ばす（{', '.join(miss)}）。.tiled が無ければ amipa prep add-tiled"); return
    state = b.load_state()
    rec = state.setdefault("stages", {}).get("nodescale", {})
    if rec.get("status") == "done" and rec.get("key") == s.key() and s.outputs_ok() and not a.force:
        log("nodescale: 既にある（入力が変わっていない）")
    else:
        log(f"[nodescale] {s.note}"); t0 = time.time(); usage = {}
        try:
            for c in s.cmds:
                u = run_cmd(c, b.logs / "nodescale.log", s.env, False)
                for k, v in u.items(): usage[k] = round(usage.get(k, 0) + v, 2) if k.endswith("_s") else max(usage.get(k, 0), v)
        except SystemExit:
            for f in s.cleanup: Path(f).unlink(missing_ok=True)
            raise
        state["stages"]["nodescale"] = {"status": "done", "key": s.key(), "secs": round(time.time() - t0, 1), "usage": usage,
                                        "finished_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "prep_rev": PREP_REV,
                                        "outputs": [str(o) for o in s.outputs], "cmds": [[str(x) for x in c] for c in s.cmds], "via": "upgrade"}
        b.save_state(state)
    mp = b.root / "manifest.json"
    if not mp.exists():
        log("nodescale: manifest.json がまだ無い（bundle 段で入る）"); return
    man = json.loads(mp.read_text()); disp = manifest_display(b, state)
    if disp: man["display"] = disp
    else: man.pop("display", None)
    tmp = mp.with_suffix(".json.tmp"); tmp.write_text(json.dumps(man, indent=2, ensure_ascii=False) + "\n"); tmp.replace(mp)
    m = json.loads(b.nodescale.read_text())
    log(f"nodescale: 測った倍率 {m.get('node_scale')}（窓 {m.get('windows')}、{m.get('secs')} 秒）→ display {json.dumps(disp, ensure_ascii=False)}")


def cmd_rename(a) -> None:
    """出力一式の名前を付け替える。

    1. <旧名>.db* を <新名>.db* に（.distill などのディレクトリも）、出力一式のディレクトリも（--new-out か <新名>.amipa）
    2. 名前や絶対パスを記録している場所を書き直す: 本体の db_meta（作ったときのコマンド行・入力）、サイドカーのメタ表
       （.reads の read_src.path・read_meta、.tiled・.trav の meta、ほか）、state.json（段の出力とコマンド行）、manifest.json
    3. .reads の大きさが変わったら .rlabel の reads_size を合わせる（viewer は大きさで組を確かめる）
    4. 書き直したファイルの署名の前後を state.json の renames に残す。段の鍵はそれで「付け替える前の書き方」に戻して比べるので、
       付け替えた後の prep run / add-* はどの段もやり直さない
    viewer で配信している間は使わない（開いている DB のファイルが動く）。"""
    b = Bundle(a.out)
    old, new = b.name, a.name
    if not prov.NAME_RE.match(new):
        die(f"--name に使えない文字がある（英数字と . _ + -、先頭は英数字）: {new}")
    if new.endswith(".db"):
        die(f"--name は .db を付けない名前で: {new}")
    if new == old and not a.new_out:
        die(f"今の名前と同じ: {old}")
    old_root = b.root
    if not b.db.is_file():
        die(f"本体 {b.db.name} が無い（旧名 *.layered.db の出力一式は付け替えられない）: {old_root}")
    if a.new_out:
        new_root = Path(a.new_out).resolve()
    elif old_root.name == f"{old}.amipa":
        new_root = old_root.parent / f"{new}.amipa"
    else:
        new_root = old_root
    if new_root != old_root:
        if new_root.exists():
            die(f"付け替え先が既にある: {new_root}")
        if old_root in new_root.parents or new_root in old_root.parents:
            die(f"付け替え先が今のディレクトリの中か外側: {new_root}")
    targets = sorted(p for p in old_root.iterdir() if p.name == f"{old}.db" or p.name.startswith(f"{old}.db."))
    busy = [p.name for p in targets if p.name.endswith(("-journal", "-wal", "-shm"))]
    if busy:
        die(f"書き込み中のファイルがある（prep や viewer の編集が動いていないか確かめる）: {', '.join(busy)}")
    if new != old:
        clash = [p.name for p in old_root.iterdir() if p.name == f"{new}.db" or p.name.startswith(f"{new}.db.")]
        if clash:
            die(f"新しい名前のファイルが既にある: {', '.join(clash[:5])}")

    state = b.load_state()
    rec_root = prov.recorded_root(state, old) or str(old_root)
    old_roots = []
    for r in (rec_root, str(old_root)):
        if r not in old_roots:
            old_roots.append(r)
    # 新しい場所は、記録と同じ書き方で（コンテナで作った出力一式は /home/... のまま。書き方が違うだけの置き換えを増やさない）
    try:
        same_parent = Path(rec_root).parent.resolve() == new_root.parent.resolve()
    except OSError:
        same_parent = False
    new_root_str = os.path.join(os.path.dirname(rec_root), new_root.name) if same_parent else str(new_root)
    pairs = prov.path_pairs(old_roots, old, new_root_str, new)

    sq = [p for p in targets if p.is_file() and prov._is_sqlite(p)]
    log(f"付け替え: {old_root}（{old}）→ {new_root}（{new}）")
    log(f"  ファイル {len(targets)} 個、メタ表を確かめる SQLite {len(sq)} 個。記録上の場所 {rec_root} → {new_root_str}")
    if a.dry_run:
        for p in sq:
            ch = prov.rewrite_sqlite_meta(p, pairs, dry=True)
            if ch:
                print(f"    {p.name}: {', '.join(ch)}")
        for p in targets:
            print(f"    mv {p.name} → {new}{p.name[len(old):]}")
        log("--dry-run なので変えない")
        return

    before = {p.name[len(old):]: sig(p) for p in sq}
    reads_old = Path(str(b.db) + ".reads")
    reads_sz0 = reads_old.stat().st_size if reads_old.exists() else None
    rlabel_rs = None
    rl0 = Path(str(b.db) + ".rlabel")
    if rl0.exists():
        try:
            con = sqlite3.connect(f"file:{rl0}?mode=ro", uri=True)
            r = con.execute("SELECT value FROM meta WHERE key='reads_size'").fetchone(); con.close()
            rlabel_rs = int(r[0]) if r else None
        except Exception:
            pass

    # 1. ファイルとディレクトリ
    for p in targets:
        if new != old:
            p.rename(old_root / f"{new}{p.name[len(old):]}")
    if new_root != old_root:
        os.rename(old_root, new_root)
    nb = Bundle(new_root, new)
    # 2. SQLite のメタ表
    changed_tabs = {}
    for suf in before:
        p = new_root / f"{new}{suf}"
        ch = prov.rewrite_sqlite_meta(p, pairs)
        if ch:
            changed_tabs[p.name] = ch
            log(f"  {p.name}: {', '.join(ch)}")
    # 3. .rlabel の reads_size
    reads_new = Path(str(nb.db) + ".reads")
    if reads_sz0 is not None and reads_new.exists() and nb.rlabel.exists():
        sz = reads_new.stat().st_size
        if sz != reads_sz0 and rlabel_rs == reads_sz0:
            con = sqlite3.connect(str(nb.rlabel))
            con.execute("UPDATE meta SET value=? WHERE key='reads_size'", (str(sz),)); con.commit(); con.close()
            changed_tabs.setdefault(nb.rlabel.name, []).append("meta.reads_size")
            log(f"  {nb.rlabel.name}: reads_size {reads_sz0} → {sz}")
    # 4. 署名の前後と state.json
    sigs = {}
    for suf, s0 in before.items():
        s1 = sig(new_root / f"{new}{suf}")
        if s1 != s0:
            sigs[f"{new}{suf}"] = [s0, s1]
    if "stages" in state:
        state["stages"] = prov._remap_obj(state["stages"], pairs)
    state.setdefault("renames", []).append({
        "from_name": old, "from_root": rec_root, "to_name": new, "to_root": new_root_str,
        "sigs": sigs, "at": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "prep_rev": PREP_REV})
    nb.save_state(state)
    # 5. manifest.json（名前・ファイル名・書き直したファイルの大きさと sha256・provenance）
    mp = new_root / "manifest.json"
    if mp.exists():
        man = json.loads(mp.read_text())
        man["name"] = new
        man["db"] = nb.db.name
        for f in man.get("files") or []:
            nm = f.get("name", "")
            if nm == f"{old}.db" or nm.startswith(f"{old}.db."):
                f["name"] = new + nm[len(old):]
            fp = new_root / f["name"]
            if f["name"] in sigs or f["name"] in changed_tabs:
                f["bytes"] = fp.stat().st_size
                if f["bytes"] <= a.hash_limit_gb * 1e9:
                    f["sha256"] = prov.file_sha256(fp); f.pop("sha256_skipped", None)
        man["total_bytes"] = sum(int(f.get("bytes") or 0) for f in man.get("files") or [])
        man["label"] = prov.label_of(state)
        meta = {}
        try:
            con = sqlite3.connect(f"file:{nb.db}?mode=ro", uri=True)
            meta = dict(con.execute("SELECT key, value FROM db_meta")); con.close()
        except sqlite3.Error:
            pass
        man["provenance"] = prov.collect(new_root, new, state, meta)
        tmp = mp.with_suffix(".json.tmp")
        tmp.write_text(json.dumps(man, indent=2, ensure_ascii=False) + "\n")
        tmp.replace(mp)
    with open(nb.logs / "rename.log", "a") if nb.logs.is_dir() else open(os.devnull, "w") as lf:
        lf.write(json.dumps(state["renames"][-1], ensure_ascii=False) + "\n")
    log(f"完了: {nb.db}")
    log("  viewer の URL の db= は新しいファイル名になる。配信用のディレクトリにリンクを張っているなら張り直す")


# ─────────────────────── 資源の見積り（plan） ───────────────────────

GFA_GZ_RATIO = 4.5   # 圧縮 GFA の伸長率の目安（ダイズ MC 4.5 倍）


def gfa_has_paths(gfa, limit_bytes: float = 4e9) -> bool:
    """plan 用（11-17）: GFA に P・W 行があるか。大きい GFA は走査せず「ある」とみなす（P・W は末尾に来ることが多く全文を読むことになる）"""
    try:
        sz = Path(gfa).stat().st_size if gfa is not None else 0
        if str(gfa).endswith((".gz", ".bgz", ".zst")):
            sz *= GFA_GZ_RATIO
        if gfa is None or sz > limit_bytes:
            return True
        from textio import open_text
        with open_text(gfa) as fh:
            for ln in fh:
                if ln[:1] in ("P", "W"):
                    return True
        return False
    except OSError:
        return True


def gff_plain_bytes(gff_dir, gff_index=None, gff_index_ref=None) -> int:
    return gff_plain_stats(gff_dir, gff_index, gff_index_ref)[0]


def genes_scratch_need(a) -> int:
    """genes 段の .genes を --tmp で作るときに要る空きの見積もり（genes-v3 G1）。.genes と読む子の塊が同時に置かれる。
    伸長後の注釈の大きさ（gff_plain_stats）の 0.55 倍＋20 GB（format 5 の全ゲノム v1: 伸長後 約 200 GB → .genes 30 GB と塊の SQLite）"""
    try:
        tot, _ = gff_plain_stats(getattr(a, "gff_dir", None), getattr(a, "gff_index", None), getattr(a, "gff_index_ref", None))
    except Exception:
        tot = 0
    return int(0.55 * tot) + (20 << 30)


def gff_plain_stats(gff_dir, gff_index=None, gff_index_ref=None):
    """--gff-dir のファイルの伸長後の大きさの目安（圧縮は 25 倍とみなす。GENCODE v50 の GFF3 は gz で 29 倍）と、ファイルの数。
    11-18: 索引があれば索引の（--gff-index-ref で絞った）ファイルと、置き場の索引に無いファイル"""
    tot = 0; n = 0
    if gff_index:
        from gff_sources import read_index
        try:
            rows, _ = read_index(gff_index, gff_dir, gff_index_ref)
        except SystemExit:
            rows = []
        seen = set()
        for _s, _h, f, _l in rows:
            if f and f not in seen:
                seen.add(f); n += 1; tot += Path(f).stat().st_size * (25 if f.endswith((".gz", ".zst")) else 1)
        if gff_dir and Path(gff_dir).is_dir():   # 索引に無い sample 全体用のファイル（参照の GENCODE など）。ハプロタイプ別（2 語目が整数）は索引に任せる
            for f in Path(gff_dir).iterdir():
                stem = f.name.split(".")
                if str(f) in seen or not any(f.name.endswith(e + z) for e in (".gff", ".gff3", ".gtf") for z in ("", ".gz", ".zst")):
                    continue
                if len(stem) > 2 and stem[1].isdigit():
                    continue
                n += 1; tot += f.stat().st_size * (25 if f.name.endswith((".gz", ".zst")) else 1)
        return tot, n
    if gff_dir and Path(gff_dir).is_dir():
        for f in Path(gff_dir).iterdir():
            n_ = f.name
            if any(n_.endswith(e + z) for e in (".gff", ".gff3", ".gtf") for z in ("", ".gz", ".zst")):
                n += 1; tot += f.stat().st_size * (25 if n_.endswith((".gz", ".zst")) else 1)
    return tot, n


# ノード数あたりの目安（11-18。distill が済んでいればこちらも使い、GFA の大きさからの値と大きい方を採る）。
#   GFA の大きさは塩基とパスの量で決まり、ノード数とは比例しない。作物の MC グラフ（ノードが多く配列が短い）で
#   バイト基準の見積りが 2〜4 倍足りなかった（ダイズ MC 17 本 3,386 万ノード: lod 45 GB・emit 93 GB に対し 21 GB・24 GB と出た）。
#   実測（GB / 100 万ノード）: lod ダイズ 1.32・マウス 1.27・HPRC 1.35、emit ダイズ 2.73・HPRC 1.42、layout 0.44〜0.58、trav 0.53〜0.57、tiled 0.57
#   emit は 11-21 の seqio x9 で作り直した後: HPRC 全ゲノム 0.81 GB・0.022 h / 100 万ノード（65.9 GB・1.8 h、8,140 万ノード）。
#   作り直す前の比（ダイズ / HPRC ＝ 1.9）を掛けて 1.5 GB とした（release-2612。新しい emit でのダイズは未測）
PER_MNODE = {"decompose": (0.5, 0.004), "lod": (0.4, 0.01), "layout": (0.75, 0.025), "emit": (1.5, 0.03),
             "trav": (0.8, 0.03), "tiled": (0.8, 0.02)}   # 段 → (GB, 時間) / 100 万ノード（実測に 1.3〜1.5 倍の余裕）


def sizing(gfa_bytes: int, threads: int, gaf_bytes: int = 0, decomposer: str = "bubblefinder", gff_bytes: int = 0,
           annot_ncol: bool = True, n_nodes: int = 0, gff_files: int = 1) -> dict:
    """段ごとの資源の目安。**HPRC MC-GRCh38 v1.0（GFA 48.3GB）の実測に合わせて較正**してある。

    実測 maxvmem / 実時間（= スケジューラのメモリ上限が縛る量。RSS ではない。2026-08-18 の通し）:
        distill  1 slot   0.4h   33.5G
        decompose 8 slots 0.8h  120.4G
        lod      1 slot   1.3h  109.6G
        layout  24 slots  1.0h   47.1G
        emit     1 slot   5.0h  115.6G   ← 11-21 の seqio x9 以降は 1.8h・65.9G
        annot    1 slot   2.0h   55.2G   ← 11-21 の seqio 以降は 0.09h・30.7G（<db>.ncol あり）
        reads    8 slots  1.1h   28.3G   ← GAF 60.1GB(gz, HiFi 3 サンプル, 19.0M aln)
    reads だけは GFA ではなく **GAF の量**に比例する（葉ごとの転置索引をメモリに載せるため）。
    ここに **約 1.3-1.5 倍の余裕**を掛けた値を返す。グラフの密度で変わるので**あくまで出発点**。
    実行後に `qreport -j <ID>` 等で実測して詰めるのが正しい。

    メモリはジョブ全体の量(GB)で返す。スロットあたりで指定する必要がある環境では
    total / slots で割ること（`amipa prep plan` はその値も出す）。
    """
    g = gfa_bytes / 1e9
    q = gaf_bytes / 1e9          # リード整列(GAF.gz)の合計。reads 段だけはこちらに比例する
    t = max(1, threads)
    out = _sizing_bytes(g, q, t, decomposer, gff_bytes, annot_ncol, gff_files)
    if n_nodes:
        m = n_nodes / 1e6
        for k, (gb, h) in PER_MNODE.items():
            if k in out:
                out[k] = dict(out[k], total=max(out[k]["total"], clamp(gb * m, 4, 2000)), hours=max(out[k]["hours"], 0.1 + h * m))
    return out


def _sizing_bytes(g, q, t, decomposer, gff_bytes, annot_ncol=True, gff_files=1):
    gw = max(1, min(t, gff_files))   # genes: 注釈ファイルを読む並列の数
    return {
        "distill":   dict(slots=1, total=clamp(1.0 * g, 8, 320), hours=0.2 + g / 140),
        # collapse は distill 中間をメモリに載せて全パスを 1 周する。
        # 実測: ecoli50 (GFA 0.39GB) 47 s / 3.7GB。distill をもう 1 回回す分も込み。
        "collapse":  dict(slots=1, total=clamp(9.5 * g, 8, 400), hours=0.2 + g / 30),
        # decompose は分解器で桁が違う（2026-11-13 実測、P/W 行を除いた入力。GFA はパス込みの大きさ）:
        #   billi        chr22 pggb(2.5GB) 17 s / 2.8GB、全ゲノム MC(48GB) 390 s / 50GB、全ゲノム pggb(95GB) 502 s / 68GB。1 スレッド
        #   bubblefinder 同 6 s / 1.3GB、62 s / 21GB、109 s / 26GB（16 スレッド）
        "decompose": (dict(slots=1, total=clamp(1.3 * g + 2, 4, 400), hours=0.1 + g / 150) if decomposer == "billi" else
                      dict(slots=min(8, t), total=clamp(0.5 * g + 4, 4, 400), hours=0.1 + g / 300)),
        # lod は lod-mem（11-25、配列で持つ）の後の実測: 全ゲノム v1（GFA 48GB・葉 8,140 万）親の RSS 19.6 GB・ジョブの仮想 約 23 GB・1,490 s。
        #   v2 全ゲノムの見込み 約 45 GB（hap 重みの子 4 本込み）。ノード数からは 0.28〜0.33 GB / 100 万ノード → 0.4 で見る（PER_MNODE）
        "lod":       dict(slots=1, total=clamp(0.3 * g + 10, 8, 400), hours=0.2 + g / 100),
        "layout":    dict(slots=t, total=clamp(1.4 * g, 8, 300), hours=0.2 + g / 58),
        # emit は 11-21 の seqio x9 の実測（冷えた計算ノード）: 全ゲノム MC(48GB) 仮想の最大 65.9G・1.8h、v2 chr20(8.3GB, 464 hap) 17.4G・0.22h、
        #   chr20–22(2.7GB) 0.1h。以前は 115.6G・4.0h、v2 chr20 は in-RAM で 164G・2.2h（帯の disk 経路を自動で選ぶようになった）。
        #   メモリは木の配列（ノード数に比例）＋ spill の溜め（1 億行 × 5、約 10G）
        "emit":      dict(slots=1, total=clamp(1.4 * g + 12, 8, 480), hours=0.1 + g / 22),
        # annot は 11-21（seqio x8）の実測: 全ゲノム MC(48GB) 冷えた状態で、<db>.ncol あり 332 s・仮想の最大 30.7G（RSS 29.9G）、
        #   ncol なし（本体を順読み）500 s・37.4G（RSS 31.0G）。以前は 1,216 s・69.5G（p_tok の mmap が仮想に 17.6G ずつ）。
        #   emit が ncol を書くので既定は ncol あり。既にある DB に ncol が無ければ多めに
        "annot":     dict(slots=1, total=clamp((0.85 if annot_ncol else 1.0) * g, 8, 200), hours=0.1 + g / 200),
        # tiled は Python 実装の実測: chr22(GFA 2.5GB) 4.4 分・3.7GB / WG(48GB) 90 分・46GB(maxrss)。
        "tiled":     dict(slots=1, total=clamp(1.0 * g + 4, 8, 160), hours=0.1 + g / 32),
        # reads は GFA ではなく **GAF の量**で決まる（葉ごとの転置索引をメモリに持つため）。
        # 実測: GAF.gz 60.1GB / 葉 8140 万 / のべ通過 52.8 億回 → 28.3G・1.1h。
        # v2(チャンク型): メモリは「固定床(葉数比例)＋1 チャンク」で頭打ち＝リード量に非依存。
        # 実測: WG トリオ(GAF.gz 60GB) ピーク RSS 16.2GiB。--reads-chunk-visits で下げられる。
        # reads-fast（11-26）: サンプルを並列に。メモリ ≈ 共有（葉数比例）＋同時に処理するサンプルの数 ×（1 チャンク分の postings ≈ 3.3 GB＋葉数比例）。
        #   同時に処理する数は reads_attach.py がメモリ（s_vmem）から決めるので、ここは --threads の半分（上限 8）が載る量を見込む。
        #   実測（全ゲノム v1、GAF.gz 118 GB・5 サンプル、16 スロット）: 最大 RSS 18.3 GB、サンプルの処理 191 s（CPU 約 22 s / GAF.gz 1 GB）、
        #   SQLite に書く直列の部分 約 2〜4 s / GAF.gz 1 GB
        "reads":     dict(slots=t, total=clamp(2 + 0.08 * g + min(max(1, t // 2), 8) * (3.5 + 0.03 * g), 8, 400),
                          hours=0.1 + (q * 22 / t + q * 4) / 3600),
        # trav は 11-02 の実測: 全ゲノム MC(GFA 48GB・44 億トークン) 最大 RSS 43GB・2.9h / chr20-22(250M トークン) 2.9GB。
        "trav":      dict(slots=1, total=clamp(1.0 * g + 4, 8, 160), hours=0.1 + g / 16),
        # genes（11-17）: GFF のうちグラフのパスにある seqid の行だけを載せる。上限は「全行がグラフにある」とき:
        #   実測 GENCODE v50 GFF3（伸長 4.7 GB・1,124 万行）を全部載せて 40.6 GB → 伸長 1 GB あたり約 9 GB。
        #   染色体 1 本のグラフに全ゲノムの注釈を渡すなら、実際はその染色体の分だけになる
        #   11-24 genes-fast: 注釈ファイルを gw プロセスで並列に読む。メモリは同時に読むファイルの分（全ゲノム MC v1 の CAT 1 ファイル
        #   gz 95 MB・260 万行で 1 プロセス最大 RSS 10.3 GB ≒ 伸長 1 GB あたり 4.5 GB）＋書き手。時間は読みが並列になり、書き手の 1 回書き（v1 全ゲノム 90 ファイルで 14 分）
        "genes":     dict(slots=gw, total=clamp(0.3 * g + 8 + 5 * gff_bytes / 1e9 * gw / max(1, gff_files), 8, 400),
                          hours=0.1 + g / 100 + gff_bytes / 1e9 / 30 * 1.5 / gw),
        "ann":       dict(slots=1, total=8, hours=0.1),
        # insann（11-24 実測）: 全ゲノム MC v1（GFA 48GB）48 slots で 55 分、最大 RSS 47GB（検出 27GB、minimap2 の参照 3.1 Gbp の索引 45GB）。
        #   時間の大半は RepeatMasker（代表のアレル 232 Mbp で 44 分）
        "insann":    dict(slots=max(8, t), total=clamp(1.0 * g + 8, 8, 96), hours=0.2 + g / 50),
        "xdepth":    dict(slots=1, total=clamp(0.3 * g + 8, 8, 48), hours=0.1 + g / 50),
        "rlabel":    dict(slots=1, total=8, hours=0.1),
        # rcompact（11-21）: SQLite の頁キャッシュ 2 GB＋Python。時間は .reads の大きさに比例（実測は sequential-io.md §7.7）
        #   reads-fast（11-26）: 新規の reads は詰め直した形で書くので何もしない。追記の後は run の併合でページを直接書く（写さない）
        "rcompact":  dict(slots=1, total=8, hours=0.1 + g / 100),
        # refxthin・readsaln（release-2612 の実測）: v2 全ゲノムで refxthin 108 s・readsaln 70 s、最大 RSS 1.2 GB
        "refxthin":  dict(slots=1, total=4, hours=0.05 + g / 2000),
        "readsaln":  dict(slots=1, total=4, hours=0.05 + g / 2000),
        # homol（11-27 の実測、Rust core・16 スレッド）: 全ゲノム MC v1（GFA 48GB・葉 8,140 万）403〜742 s（ノードの読みの速さで変わる）・最大 RSS 17.8 GB（--evidence-dmax を付けると +4 GB・+50 s）、
        #   chr20–22 61 s・9.5 GB（1 回の分割が 1.5 億窓までなので、小さいグラフでも分割 1 つ分の約 6 GB は要る）。Python の経路は 1 スレッドで 6 倍ほど
        "homol":     dict(slots=min(16, t), total=clamp(1.3 * (9 + 0.22 * g), 8, 96), hours=0.05 + g / 400),
        # nodescale（12-11 の実測、1 スレッド）: v2 全ゲノム（.tiled 108 GB、冷えたノード）29 s・RSS 0.17 GB、ecoli50 は密な窓（1 億対）で 2.8 GB。
        #   時間の上限 900 s（超えたらそこまでの窓で決める）
        "nodescale": dict(slots=1, total=8, hours=0.3),
        # gfunc（12-11 の実測、1 スレッド）: v2 全ゲノム（参照の注釈の遺伝子 26 万、.genes 35 GB）約 7 分・RSS 0.8 GB（ほぼ GFF の属性の読み）＋ gene2go の読み
        "gfunc":     dict(slots=1, total=4, hours=0.3),
        "bundle":    dict(slots=1, total=8, hours=0.1),
    }


def show_plan(b: Bundle, a) -> None:
    """段ごとの資源の目安を出す。**ジョブスクリプトは利用者が自分の環境の書式で書く**。

    ここが出すのは「何スロット・どれだけメモリ・だいたい何時間」という中身の話だけで、
    スケジューラの構文には踏み込まない（サイトごとに違うため）。雛形は examples/hpc/ にある。
    """
    gfa_bytes = a.gfa.stat().st_size if a.gfa else 0
    # 11-18: 見積りの較正は伸長した GFA の大きさ。圧縮のまま渡されたら伸長率で直す
    #   （実測: ダイズ MC 17 本 1.51 GB → 6.83 GB = 4.5 倍。直さないと各段を 1/4.5 に見積った）
    gz_note = ""
    if a.gfa and str(a.gfa).endswith((".gz", ".bgz", ".zst")):
        gz_note = f"（圧縮 {human(gfa_bytes)} を伸長 {GFA_GZ_RATIO} 倍とみなす）"
        gfa_bytes = int(gfa_bytes * GFA_GZ_RATIO)
    gaf_bytes = 0
    for spec in (a.reads or []):
        for pth in ([Path(g) for g in spec.split("=", 1)[1].split(",") if g] if "=" in spec else []):
            if pth.exists():
                gaf_bytes += pth.stat().st_size
    gff_bytes, gff_files = gff_plain_stats(getattr(a, "gff_dir", None), getattr(a, "gff_index", None), getattr(a, "gff_index_ref", None))
    # annot の見積りは <db>.ncol の有無で変わる（emit がこれから走るなら書かれる。既にある DB に無ければ本体を順読みする）
    annot_ncol = not (b.db.exists() and not Path(str(b.db) + ".ncol").exists())
    n_nodes = 0
    try:
        n_nodes = int(json.loads((b.distill / "meta.json").read_text()).get("N", 0))
    except (OSError, ValueError):
        pass
    size = sizing(gfa_bytes, a.threads, gaf_bytes, getattr(a, "decomposer", DEFAULT_DECOMPOSER), gff_bytes, annot_ncol, n_nodes, max(1, gff_files))
    if not (b.distill / "p_names.txt").exists():
        a._assume_paths = gfa_has_paths(a.gfa)   # パスの無い GFA では trav・genes・annot を見積らない（11-17）
    stages = [n for n in STAGES if n in build_stages(b, a)]
    if a.json:
        out = {n: {**size[n], "per_slot": -(-size[n]["total"] // size[n]["slots"])} for n in stages}
        print(json.dumps({"gfa_bytes": gfa_bytes, "gaf_bytes": gaf_bytes,
                          "threads": a.threads, "stages": out},
                         indent=2, ensure_ascii=False))
        return
    log(f"入力 GFA {human(gfa_bytes)}{gz_note}"
        + (f" / GAF {human(gaf_bytes)}" if gaf_bytes else "")
        + f" / --threads {a.threads} での目安")
    print(f"  {'段':<10} {'スロット':>7} {'メモリ合計':>10} {'/スロット':>9} {'見込み時間':>10}")
    for n in stages:
        v = size[n]
        per = -(-v["total"] // v["slots"])
        print(f"  {n:<10} {v['slots']:>7} {str(v['total']) + 'G':>10} {str(per) + 'G':>9} {v['hours']:>9.1f}h")
    print()
    print("  ・HPRC MC-GRCh38 v1.0(GFA 48.3GB / GAF 60.1GB)の実測に 1.3-1.5 倍の余裕を掛けた値。"
          "グラフの密度で変わるので出発点として使い、1 度流したら実測で詰めること")
    print("  ・スロットあたりで指定する環境（例: AGE の s_vmem）では「/スロット」の列を使う")
    if n_nodes:
        print(f"  ・distill 済み（ノード {n_nodes:,}）なので、ノード数からの目安と大きい方を出している")
    else:
        print("  ・GFA の大きさだけからの目安。ノードが多く配列の短いグラフ（作物の MC など）では足りないことがある。"
              "先に `run --only distill` を流してからもう一度 plan すると、ノード数からも見積る")
    if "genes" in stages:
        print("  ・genes は --gff-dir の GFF が全部グラフにあるときの上限（グラフに無い seqid の行は読み飛ばすので、通常はずっと小さい）")
    print("  ・ジョブスクリプトの雛形は examples/hpc/ を参照（中で `amipa prep run --only <段>` を呼ぶ）")


# ───────────────────────────── CLI ─────────────────────────────

def add_common(p, need_gfa=False):
    p.add_argument("--out", required=True, type=Path, help="バンドル（出力ディレクトリ）")
    p.add_argument("--gfa", type=Path, required=need_gfa, help="入力 GFA")
    p.add_argument("--name", help="DB のベース名（既定: GFA 名 or 既存 DB 名）")
    p.add_argument("--collapse", action="store_true",
                   help="自明バブルの連鎖を 1 ノードに畳んでから DB を作る（可逆）。"
                        "ノードが 4〜6 倍減り、SNP が画素を食わなくなる。"
                        "アレルの差分と元ノードとの対応は <db>.collapse に入る")
    p.add_argument("--gff-dir", default=None,
                   help="株ごとの GFF の置き場。ファイル名は <sample>.{gff,gff3,gtf}[.gz|.zst]（sample はパス名の # の前）か、"
                        "ハプロタイプ別に <sample>.<hap>[.<語>…].gff3.gz（例 HG00438.1.hg38.gff3.gz）。"
                        "seqid はパス名のコンティグ。<name>.db.genes を作る（Linear の遺伝子）")
    p.add_argument("--gff-index", default=None,
                   help="注釈ファイルの索引（HPRC の配布の索引をそのまま。列 sample/sample_id・haplotype・reference・file_location/location）。"
                        "ファイルは名前で --gff-dir（無ければ索引の置き場）から探す")
    p.add_argument("--gff-index-ref", default=None, help="索引の reference の列がこれの行だけ使う（例 hg38）。置き場に同じハプロタイプの注釈が複数あるときはファイル名の語で選ぶ")
    p.add_argument("--gff-attrs", choices=["full", "compact"], default="full",
                   help="compact: 子の行（exon・CDS など）の属性から親と同じものを落とす（HPRC の CAT で 4 分の 1。GFF の書き出しは元どおりにならない）")
    p.add_argument("--gff-skip-types", default=None, help="読まない GFF の型（カンマ区切り。例 intron,start_codon,stop_codon）")
    p.add_argument("--genes-format", type=int, choices=[5, 6], default=6,
                   help="<name>.db.genes の形（既定 6: GFF の行の数値の列を遺伝子の順の zstd の塊に。5: 以前の SQLite の表。中身は同じ。既存の 5 は upgrade --only genes6 で 6 に）")
    p.add_argument("--genes-keep-gcol", action="store_true",
                   help="genes 段の作業ファイル work/genes.gcol（遺伝子の列。genelof・genevar・genex がこの段の中で読む）を消さずに残す（調べもの用）")
    p.add_argument("--gene-sets", choices=["annot", "annot,proj"], default="annot",
                   help="遺伝子の組。annot（既定）: 株の注釈、注釈の無い株には参照の注釈を写す。annot,proj: 注釈のある株にも参照の注釈を写し、"
                        "viewer の Genes で Annotation／Projection／Both を切り替えられる（写しとの比べで、株の注釈の妥当性も出す）")
    p.add_argument("--gene-func-taxon", type=int, default=None, help="遺伝子の正式名と機能の分類 <name>.db.gfunc を作る生物の NCBI Taxonomy id（例 9606）。"
                   "--gene-info と組で。生物は推測しない")
    p.add_argument("--gene-info", default=None, help="NCBI Gene の gene_info(.gz)（全生物の gene_info.gz か GENE_INFO/<群>/<種>.gene_info.gz）。手順は docs/pipeline.md")
    p.add_argument("--gene2go", default=None, help="NCBI Gene の gene2go(.gz)。渡すと GO の注釈から機能の分類も付ける（--go-obo が要る）")
    p.add_argument("--go-obo", default=None, help="GO の go-basic.obo（--gene2go の項の親子）")
    p.add_argument("--goslim", default=None, help="GO slim generic（goslim_generic.obo。省略可。分類の項を確かめ、版を記録する）")
    p.add_argument("--ann-rmsk", default=None, help="RepeatMasker の表（UCSC rmsk.txt[.gz]、--ref-key の参照の座標）。<name>.db.ann に入れる")
    p.add_argument("--ann-vcf", action="append", default=None, metavar="SAMPLE=VCF", help="サンプルの変異（参照の座標。GIAB ベンチマークなど）。複数可")
    p.add_argument("--ann-bed", action="append", default=None, metavar="SAMPLE=BED", help="サンプルのベンチマーク領域（この外の変異は判定されていない）。複数可")
    p.add_argument("--insann-lib", default=None, help="株の側の挿入配列を分類する反復ライブラリ（FASTA。Dfam の curated 版から insann_lib.py で作る。RepBase は使わない）。"
                   "指定したときだけ <name>.db.insann を作る（RepeatMasker と minimap2 が PATH に要る）")
    p.add_argument("--insann-rm-chunks", type=int, default=0, help="RepeatMasker の入力を分ける塊の数（0 = 入力の塩基から決める: 2 Mbp に 1 塊、同時に走らせる数の 2〜8 倍。1 = 分けない）。結果は変わらない（塊の切れ目は RepeatMasker のバッチの境）")
    p.add_argument("--insann-min-bp", type=int, default=50, help="分類する挿入の最小の長さ（bp、既定 50）")
    p.add_argument("--insann-ref-fasta", default=None, help="minimap2 の参照（既定はグラフの参照パスを綴ったもの）")
    p.add_argument("--no-trav", action="store_true",
                   help="Linear の索引 <name>.db.trav を作らない（既定は作る。パスの無いグラフでは作らない）。遺伝子の段も作らない")
    p.add_argument("--no-tiled", action="store_true",
                   help="描画用のタイル索引 <name>.db.tiled を作らない（既定は作る。閲覧側の唯一の空間索引なので、"
                        "無いと viewer で開けない。試験目的以外では付けない）")
    p.add_argument("--threads", type=int, default=len(os.sched_getaffinity(0)),
                   help="並列度。バブル分解とレイアウトに効く（lod は再現性のため常に 1）")
    p.add_argument("--homol", action="store_true",
                   help="相同な組の索引 <name>.db.homol を作る（viewer の Homology。既定は作らない）。既存の出力一式には prep upgrade --only homol")
    p.add_argument("--homol-rmult", type=float, default=300.0, help="homol: 残す対の距離の上限（その層のノードの間隔の何倍か、既定 300）")
    p.add_argument("--homol-min-score", type=float, default=10.0, help="homol: 残す対の score（-log10 p）の下限（既定 10）")
    # release-2612: 段ごとの子・スレッドの数（0 = 既定）。どれも出力を変えないので段の鍵に入らない。1 本のジョブで全段を流すとき、
    #   ジョブの s_vmem×スロットはいちばん大きい段で決まるので、短い段の並列を絞って山を下げる（amipa-lab notes demo-rebuild-2026-12 §12）
    p.add_argument("--hapw-workers", type=int, default=0, help="lod の hap 重みの子（spawn）の数（既定 min(--threads, 4)）")
    p.add_argument("--ribbon-workers", type=int, default=0, help="emit の帯の走査の子（spawn）の数（既定 min(--threads, 8)）")
    p.add_argument("--cascade-workers", type=int, default=0, help="emit の cascade のスレッドの数（既定 --threads）")
    p.add_argument("--trav-workers", type=int, default=0, help="trav_build の走査の数（既定 AMIPA_TRAV_WORKERS か min(--threads, 8)）")
    p.add_argument("--genes-readers", type=int, default=0, help="genes 段で注釈ファイルを読む子（fork）の数（既定 --threads を仮想メモリの上限の 6 割で抑えた数）")
    p.add_argument("--insann-rm-procs", type=int, default=0, help="insann で同時に走らせる RepeatMasker の数（既定 --threads）")
    p.add_argument("--par-workers", type=int, default=int(os.environ.get("AMIPA_PAR_WORKERS", "0") or 0),
                   help="トークンを流す段（lod の hap 重み・emit の帯の走査）の子プロセスの本数（既定 0 = lod は min(--threads, 4)、emit は min(--threads, 8)）。"
                        "出力は本数に依らない。子 1 本あたりの仮想メモリは全ゲノム v2 で約 5〜6 GB（s_vmem はジョブの全プロセスの和で効く）")
    p.add_argument("--spill", default=os.environ.get("AMIPA_SPILL"),
                   help="ハプロタイプの帯などをディスクに逃がす場所（既定は --tmp と同じ、環境変数 AMIPA_SPILL）。"
                        "順次書きなので共有ファイルシステムでもよいが、必要量が DB より桁違いに大きいことがある。"
                        "ノードローカルに入らない規模ではここだけ共有ファイルシステムへ逃がす")
    p.add_argument("--tmp", default=os.environ.get("AMIPA_TMP"),
                   help="DB 本体を組む一時領域（既定は環境変数 AMIPA_TMP、無ければ $TMPDIR → /tmp → <out>/work/tmp のうち"
                        "空きが足りる最初のもの）。ノードローカルの速いディスクが望ましい")
    p.add_argument("--mem-gib", type=float, default=None, help="レイアウトのメモリ予算 GiB（既定は使えるメモリの 60%%。ジョブの上限も見る）")
    p.add_argument("--template", type=Path, default=Path(os.environ.get("AMIPA_TEMPLATE_DB", DEFAULT_TEMPLATE)),
                   help="emit が表の定義を読む空の DB（既定は同梱のもの。環境変数 AMIPA_TEMPLATE_DB）")
    p.add_argument("--decomposer", choices=DECOMPOSERS, default=DEFAULT_DECOMPOSER,
                   help="バブル分解器。bubblefinder（既定。最も速く軽いが、内部に閉路を含むバブルは出さない）／"
                        "billi（閉路を含むバブルも出し、入れ子がより正しい。イメージには同梱しない）。既定は環境変数 AMIPA_DECOMPOSER でも変えられる")
    p.add_argument("--billi", default=DEFAULT_BILLI, help="Billi の実行ファイル（既定 AMIPA_BILLI か PATH 上の billi）")
    p.add_argument("--bubblefinder", default=DEFAULT_BUBBLEFINDER,
                   help="BubbleFinder の実行ファイル（既定 AMIPA_BUBBLEFINDER か PATH 上の BubbleFinder）")
    p.add_argument("--flood", choices=("through", "legacy"), default="through",
                   help="lod でバブルの内部のノードを割り当てる方法。through（既定）／legacy（以前の動作。内側のバブルより先の外側の内部を割り当て損ねる。以前の DB を再現するときだけ）")
    p.add_argument("--python", default=sys.executable, help="各段を走らせる Python（既定はこのコマンドを起動した Python）")
    p.add_argument("--ref-key", default=None,
                   help="参照にするパスの sample（参照座標・Linear の向きと染色体の順・--band/--gene/--ann-* の写し先）。"
                        "既定は自動: GFA ヘッダの RS:Z（複数なら GRCh38 → CHM13 を優先）→ GRCh38 → CHM13 → 先頭のパス（大小無視。指定すればそれが優先）")
    p.add_argument("--min-comp", type=int, default=1000, help="これよりノードの少ない連結成分は、lod と layout で小片としてまとめて扱う（既定 1000）")
    p.add_argument("--epochs", type=int, default=30, help="レイアウトの反復回数（既定 30）")
    p.add_argument("--seed", type=int, default=1, help="レイアウトの乱数の種（既定 1）")
    p.add_argument("--pivots", type=int, default=400, help="レイアウトの基準点の数（成分ごと。既定 400）。--mem-gib に入らない成分では入る数まで減り、減った分は球を複数の大きさにして補う")
    p.add_argument("--ball-coverage", type=float, default=None, help="球（近くのノードだけを拘束する基準点）の数。1 つのノードを覆う球の平均の数で指定（既定 170、0 で球を使わない）")
    p.add_argument("--ball-levels", type=int, default=None, help="球の大きさの段数（既定 0 = 自動: 基準点が全部置けた成分は 1 段、減った成分は減った分を埋める段数。1 = 常に 1 段）")
    p.add_argument("--ball-level-ratio", type=float, default=None, help="段ごとの球の半径の比（既定 4）")
    p.add_argument("--ball-level-coverage", type=float, default=None, help="2 段目以降の球の数（1 つのノードを覆う数。既定 42）")
    p.add_argument("--ball-mem-gib", type=float, default=None, help="球に使うメモリの上限 GiB（成分ごと。既定 8、0 で無制限）。上限に掛かると球が減り、ログに実際の数が出る")
    p.add_argument("--ball-mem-frac", type=float, default=None, help="基準点が --mem-gib で減った成分では、球の上限を --mem-gib のこの割合まで上げる（既定 0.4）")
    p.add_argument("--layout-edge-len", choices=["off", "pathmed", "framemed", "both"], default="off",
                   help="辺の目標の長さの決め方。pathmed=辺の両端の間のパスに沿った距離の中央値（近道の辺で遠い領域が"
                        "重なるのを防ぐ）／framemed=パスが 1 回だけ通るノードの対の間で同じことをする／both=両方。既定 off")
    p.add_argument("--layout-edge-len-cap", type=float, default=1000.0,
                   help="--layout-edge-len pathmed の目標の長さの上限（既定 1000）")
    p.add_argument("--layout-edge-len-frame-cap", type=float, default=100000.0,
                   help="--layout-edge-len framemed/both の目標の長さの上限（既定 1e5）")
    p.add_argument("--layout-path-only", action="store_true",
                   help="パスに沿った距離だけで配置する（表示用に変換したグラフ向け）")
    p.add_argument("--layout-path-term", choices=["hop", "bp"], default="hop",
                   help="--layout-path-only の距離の尺度（hop=ステップ数〈既定〉、bp=塩基数）")
    p.add_argument("--layout-path-pairs", type=int, default=0,
                   help="--layout-path-only で 1 回の反復あたりの対の数（0=成分内のステップ数）")
    p.add_argument("--layout-node-coord", default=None,
                   help="ノードごとの座標（bp）の TSV。配置の距離をこの座標の差にする（実験的）")
    p.add_argument("--layout-coord-circular", type=float, default=0.0,
                   help="--layout-node-coord の座標が環状なら、その長さ（bp）")
    p.add_argument("--layout-coord-smooth", type=float, default=1.0,
                   help="--layout-node-coord の座標を隣り合うノードと整合させる平滑化の強さ（0 で無効。既定 1）")
    p.add_argument("--layout-coord-gap-min", type=float, default=20000.0,
                   help="--layout-node-coord で、座標の差を目標の長さに使う辺の最小の隙間（bp。既定 20000）")
    p.add_argument("--layout-init", choices=["pmds", "path", "random"], default="pmds",
                   help="レイアウトの初期配置（pmds=PivotMDS〈既定〉、path=パスの中の位置で 1 次元に並べる、random）")
    p.add_argument("--ribbon-disk", action="store_true",
                   help="ハプロタイプの帯の計算を必ずディスクに逃がす（既定は emit が自動で選ぶ: パスのトークンが 500 万以上なら disk。"
                        "メモリはノード数に比例する程度、速さも in-RAM より速い）")
    p.add_argument("--band", type=Path, help="染色体バンド（UCSC の cytoBand 形式）。座標は参照（--ref-key の規則で選んだもの）")
    p.add_argument("--gene", type=Path, help="参照の遺伝子。GTF（GENCODE など）か GFF3。座標は参照、gene 行が要る（gene 行の無い UCSC の GTF は --gff-dir で）")
    p.add_argument("--gene-ref-path", default=None, help="--gene を写すときに辿るパスの sample（既定は参照＝--ref-key の規則で選んだもの）")
    p.add_argument("--region", type=Path, help="領域の BED（セントロメアなど）。座標は --region-ref のサンプル")
    p.add_argument("--region-ref", default="chm13", help="--region の座標のサンプル（既定 chm13）")
    p.add_argument("--reads", action="append", metavar="SAMPLE=GAF[,GAF…]", help="リードの整列（サンプル名=GAF）。GAF のノード名は DB の元の GFA と同じであること。複数指定可。同じサンプルの GAF が複数あればカンマでつなぐか繰り返す（1 つのサンプルにまとまる）")
    p.add_argument("--reads-level", type=int, default=9,
                   help="リード実体の zstd 圧縮レベル（既定 9）。上げると容量は減るが構築が遅くなる"
                        "（閲覧側は遅くならない）")
    p.add_argument("--reads-keep-tags", action="store_true",
                   help="GAF のタグを全部保存する（既定は表示に使わない bq:Z を捨てる）")
    p.add_argument("--reads-append", action="store_true",
                   help="add-reads 用: 既存のリードの索引にサンプルを追記する（--reads には新しい"
                        "サンプルだけを書く）。既存の索引と実体には触らない。"
                        "指定しない add-reads は列挙したサンプルで索引を作り直す")
    p.add_argument("--reads-chunk-visits", type=int, default=None,
                   help="リードの索引の 1 チャンクあたりのノード通過数（既定 5 億）。"
                        "下げると構築時のメモリが減り、チャンクの数が増える")
    p.add_argument("--reads-no-names", action="store_true",
                   help="リード名の列と検索索引を作らない。表示は変わらず、名前検索だけ不可になる。"
                        "数十億本のショートリードでは索引だけで数百 GB になるため、その場合に指定する")
    p.add_argument("--reads-force-mismatch", action="store_true",
                   help="取り込み前の検査（GAF のノード名と DB のノードの一致率）が低くても続ける")
    p.add_argument("--read-labels", action="append", metavar="SAMPLE=TSV",
                   help="リードのラベル（リード名<TAB>ラベル の表。例: trio binning の父・母・不明）。"
                        "閲覧側はサンプルの中をラベルごとに分けて並べる。複数指定可")
    p.add_argument("--hash-limit-gb", type=float, default=2.0,
                   help="manifest.json に sha256 を記録するファイルの大きさの上限 GB（既定 2。これより大きいものは省く）")
    p.add_argument("--force", action="store_true", help="全段やり直す")
    p.add_argument("--dry-run", action="store_true", help="コマンドを表示するだけ")
    add_prov_opts(p)


def add_prov_opts(p):
    """表示名と出所（manifest.json の label・provenance）。どれも段の鍵に入らない＝変えても段はやり直しにならない"""
    g = p.add_argument_group("表示名と出所（manifest.json の label・provenance。段の鍵に入らない）")
    g.add_argument("--label", default=None,
                   help="画面の DB の一覧に出す名前（例 \"HPRC v1.0 · Minigraph-Cactus · GRCh38 · 90 haplotypes\"）。"
                        "URL の db= はファイル名のまま。\"\" で消す")
    g.add_argument("--source-url", default=None, help="入力の GFA の入手元（配布元の URL・リリースのページ）")
    g.add_argument("--source-note", default=None, help="入力についての自由な記述（例 \"full graph, not clip\"）")
    g.add_argument("--source-md5", default=None, help="--source-url のファイルの md5（または sha256）。配布物を変換して GFA にした（例 GBZ → vg convert）ときは配布物の値で、変換は --source-note に書く。prep は計算しない")
    g.add_argument("--variant", default=None, help="グラフの種類（例 full・clip・d9）")
    g.add_argument("--builder", default=None, help="グラフを作った方法（例 Minigraph-Cactus・PGGB・Minigraph）。既定はファイル名から推定")
    g.add_argument("--node-scale", default=None, metavar="X",
                   help="画面を開いたときのノードの長さの倍率（manifest.json の display.node_scale。0.1〜6）。"
                        "既定は nodescale 段が密度から決める。auto で測った値に戻す")
    g.add_argument("--credits", default=None, metavar="JSON",
                   help="出典と引用の一覧（JSON。画面の Sources & citation に出す）。グラフ・グラフの作り方・insann の道具は既定で入り、"
                        "同じ key の項目はこのファイルの値で上書きする。前に渡したものは丸ごと置き換わる。\"\" で消す。書式は docs の atlas-format")


def main():
    os.environ.setdefault("NUMPY_MADVISE_HUGEPAGE", "0")   # 子の段すべてに（thread_env の注記）
    ap = argparse.ArgumentParser(prog="amipa prep", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_run = sub.add_parser("run", help="一気通貫（または --only/--from で部分実行）")
    add_common(p_run)
    p_run.add_argument("--from", dest="from_stage", choices=STAGES, help="この段以降をやり直す")
    p_run.add_argument("--only", dest="only_stage", choices=STAGES, help="この段だけ実行")
    p_run.add_argument("--redo", action="append", choices=STAGES, default=[],
                       help="この段の記録を消してから実行する（繰り返し可）。段の鍵に出ない変更（コードの既定値など）で作り直すとき。"
                            "その段の出力が変われば、それに依る段だけが続けて走り直す（--from と違い、依らない段はやり直さない）")

    p_st = sub.add_parser("status", help="段の状態を表示")
    p_st.add_argument("--out", required=True, type=Path)

    p_an = sub.add_parser("add-annot", help="既存バンドルにアノテを足す（DB は作り直さない）")
    add_common(p_an)

    p_rd = sub.add_parser("add-reads", help="既存バンドルにリード整列を足す")
    add_common(p_rd)

    p_lb = sub.add_parser("add-read-labels", help="既存バンドルのリードにラベルを付ける（整列は作り直さない）")
    add_common(p_lb)

    p_tl = sub.add_parser("add-tiled", help="既存バンドルに描画用タイル索引を足す（DB は作り直さない）")
    add_common(p_tl)

    p_rl = sub.add_parser("relabel", help="表示名と出所を書き換える（manifest.json の label・provenance だけ。DB は作り直さない）")
    p_rl.add_argument("--out", required=True, type=Path, help="出力一式（ディレクトリ）")
    p_rl.add_argument("--gfa", type=Path, default=None,
                      help="入力の GFA（名前・大きさ・更新時刻を記録し直す。中身は読まない。以前の出力一式で記録が無いとき用）")
    p_rl.add_argument("--show", action="store_true", help="書き換えずに今の label と provenance を表示する")
    add_prov_opts(p_rl)

    p_up = sub.add_parser("upgrade", help="既存の出力一式に viewer を速くする前計算だけを足す（.travx の原子の集計、.genes の索引の統計、Linear の詳細度の段 .linlod。作り直さない）")
    p_up.add_argument("--out", required=True, type=Path, help="出力一式（ディレクトリ）")
    p_up.add_argument("--only", default=None, help="atoms,analyze,linlod,gdens,readsaln,refxthin,restamp,homol,nodescale,genes6,reads3,gfunc,cnvar,cnv のどれか（カンマ区切り、既定は atoms,analyze,linlod,gdens,readsaln,refxthin。readsaln＝<db>.reads.aln（整列 id → サンプル・GAF の位置）、refxthin＝<db>.refx.thin（全体表示の参照の位置の点の間引き）、gdens＝遺伝子の密度のピラミッド、restamp＝analyze でずれた .genex・.gsearch・.gdens の目印を直す、homol＝相同な組の索引 <db>.homol（既定に入らない）、reads3＝リードを Linear の横軸の位置の順の実体と形式 3 の転置索引に作り直す（出力一式の中の実体から。既定に入らない）、nodescale＝既定のノードの長さを測って manifest の display.node_scale に書く（既定に入らない。利用者の値は上書きしない）、"
                      "genevar＝配列の違いの効果（genevar）と .genex を今の規則で作り直す（genes 段の注釈ファイルは要らない。既定に入らない）、"
                      "genes6＝.genes を format 6 に変換（GFF の行の数値の列を遺伝子の順の塊に。中身は同じで小さく、閲覧側は 5・6 のどちらも読める）、"
                      "gfunc＝遺伝子の正式名と機能の分類 <db>.gfunc（既定に入らない。--gene-func-taxon・--gene-info・--gene2go・--go-obo を渡す）、"
                      "cnvar＝ハプロタイプの間のコピー数のばらつき <db>.tiledcn（グラフの Copy number ▸ Color by variation。既定に入らない）、"
                      "cnv＝Linear のコピー数 <db>.cnv（.trav と合わなければ作り直す。既定に入らない））")
    p_up.add_argument("--force", action="store_true", help="既にあってもやり直す")
    p_up.add_argument("--tmp", default=os.environ.get("AMIPA_TMP"), help="genes6 の変換の作業場所（速い手元のディスク。既定は .genes と同じ場所）")
    p_up.add_argument("--threads", type=int, default=int(os.environ.get("NSLOTS", "0") or 0) or len(os.sched_getaffinity(0)), help="homol の並列度・genes6 の塊の圧縮のスレッド数（出力は変えない）")
    p_up.add_argument("--homol-rmult", type=float, default=300.0, help="homol: 残す対の距離の上限（層のノードの間隔の何倍か、既定 300）")
    p_up.add_argument("--homol-min-score", type=float, default=10.0, help="homol: 残す対の score の下限（既定 10）")
    p_up.add_argument("--gene-func-taxon", type=int, default=None, help="遺伝子の正式名と機能の分類 <name>.db.gfunc を作る生物の NCBI Taxonomy id（例 9606）。"
                   "--gene-info と組で。生物は推測しない")
    p_up.add_argument("--gene-info", default=None, help="NCBI Gene の gene_info(.gz)（全生物の gene_info.gz か GENE_INFO/<群>/<種>.gene_info.gz）。手順は docs/pipeline.md")
    p_up.add_argument("--gene2go", default=None, help="NCBI Gene の gene2go(.gz)。渡すと GO の注釈から機能の分類も付ける（--go-obo が要る）")
    p_up.add_argument("--go-obo", default=None, help="GO の go-basic.obo（--gene2go の項の親子）")
    p_up.add_argument("--goslim", default=None, help="GO slim generic（goslim_generic.obo。省略可。分類の項を確かめ、版を記録する）")
    p_up.add_argument("--hash-limit-gb", type=float, default=2.0, help="manifest に sha256 を入れる大きさの上限 GB（homol を足したときに manifest を書き直す）")

    p_rn = sub.add_parser("rename", help="出力一式の名前を付け替える（<name>.db* とディレクトリ、名前やパスの記録をすべて）")
    p_rn.add_argument("--out", required=True, type=Path, help="出力一式（ディレクトリ）")
    p_rn.add_argument("--name", required=True, help="新しい名前（<name>.db になる。英数字と . _ + -）")
    p_rn.add_argument("--new-out", type=Path, default=None,
                      help="新しいディレクトリ（既定: 今のディレクトリ名が <旧名>.amipa なら <新名>.amipa、そうでなければ同じ）")
    p_rn.add_argument("--hash-limit-gb", type=float, default=2.0, help="書き直したファイルの sha256 を manifest に入れ直す大きさの上限 GB（既定 2）")
    p_rn.add_argument("--dry-run", action="store_true", help="何を変えるかを表示するだけ")

    p_pl = sub.add_parser("plan", help="段ごとの資源の目安を出す（ジョブスクリプトは利用者が書く）")
    add_common(p_pl, need_gfa=True)
    p_pl.add_argument("--json", action="store_true", help="JSON で出す")

    a = ap.parse_args()

    if a.cmd == "status":
        b = Bundle(a.out)
        st = b.load_state()
        print(f"bundle: {b.root}  name={st.get('name')}  updated={st.get('updated_at','-')}")
        print(f"  {'段':<10} {'状態':<8} {'秒':>9}  終了時刻")
        for name in STAGES:
            rec = st["stages"].get(name)
            if not rec:
                print(f"  {name:<10} {'-':<8}")
                continue
            u = rec.get("usage") or {}
            print(f"  {name:<10} {rec['status']:<8} {rec.get('secs', 0):>9.1f}  {rec.get('finished_at','')}"
                  + (f"  RSS {u.get('maxrss_gb', 0)} GB / 仮想 {u.get('peak_vm_gb', 0)} GB / sys {u.get('sys_s', 0)} s" if u else ""))
        for extra in ("manifest.json",):
            print(f"  {extra}: {'あり' if (b.root / extra).exists() else 'なし'}")
        return

    if a.cmd == "relabel":
        cmd_relabel(a)
        return
    if a.cmd == "rename":
        cmd_rename(a)
        return
    if a.cmd == "upgrade":
        cmd_upgrade(a)
        return

    if a.cmd == "plan" and getattr(a, "json", False):
        global _LOG_STREAM
        _LOG_STREAM = sys.stderr

    # 入力パスは絶対化する（ジョブスクリプトは投入時とは別の cwd で走りうる）
    for attr in ("gfa", "band", "gene", "region", "template"):
        v = getattr(a, attr, None)
        if v:
            setattr(a, attr, Path(v).resolve())
    for attr in ("billi", "bubblefinder"):       # PATH 上の名前はそのまま、パスなら絶対化
        v = getattr(a, attr, None)
        if v and "/" in str(v):
            setattr(a, attr, str(Path(v).resolve()))
    if a.reads:
        a.reads = [f"{s.split('=', 1)[0]}=" + ",".join(str(Path(g).resolve()) for g in s.split("=", 1)[1].split(",") if g) if "=" in s else s
                   for s in a.reads]
    if a.tmp:                       # 未指定なら後段の resolve_tmp が決める
        a.tmp = str(Path(a.tmp).resolve())

    # 既定値の補完。★環境で変わる値は記録に焼き込まない
    a.mem_explicit = a.mem_gib is not None
    a.tmp_explicit = a.tmp is not None
    a.spill_explicit = getattr(a, "spill", None) is not None
    if a.mem_gib is None:
        a.mem_gib = round(mem_available_gib() * 0.6, 1)
    b = Bundle(a.out, a.name, a.gfa)

    # 一時領域を決める（明示が無ければ $TMPDIR → /tmp → <out>/work/tmp から空きで選ぶ）
    a.tmp = str(resolve_tmp(a.tmp, Path(a.out).resolve(), a.gfa, purpose="build"))
    # spill は明示が無ければ build と同じ場所（小さいグラフではこれで足りる）
    a.spill = str(resolve_tmp(a.spill or a.tmp, Path(a.out).resolve(), a.gfa,
                              purpose="spill", need_factor=3.0))
    if not Path(a.template).exists():
        die(f"--template が無い: {a.template}（emitter はスキーマ供給用の DB を要る）")

    if a.cmd == "plan":
        show_plan(b, a)
        return

    if a.cmd == "add-annot":
        if not (a.band or a.gene or a.region):
            die("--band / --gene / --region のいずれかを指定する")
        execute(b, a, ["annot", "bundle"])
        return
    if getattr(a, "reads_append", False) and a.cmd != "add-reads":
        die("--reads-append は add-reads でだけ使える（run は最初から作るので追記するものが無い）")
    if a.cmd == "add-reads":
        if not a.reads:
            die("--reads SAMPLE=GAF を指定する")
        # リード支持は edges_t に焼き込んであるので、タイル索引も作り直す（無ければ作る）
        # reads-fast（11-26）: 座標の深さ（xdepth）も作り直す（以前は追記したサンプルが .xdepth に入らなかった）。
        #   前のサンプルは work/xdepth_cache の控えを使うので、数え直すのは足したサンプルだけ
        execute(b, a, ["reads", "xdepth", "rcompact", "readsaln", "tiled", "cnvar", "nodescale", "bundle"])
        return
    if a.cmd == "add-read-labels":
        if not getattr(a, "read_labels", None):
            die("--read-labels SAMPLE=TSV を指定する")
        execute(b, a, ["rlabel", "bundle"])
        return
    if a.cmd == "add-tiled":
        execute(b, a, ["tiled", "cnvar", "nodescale", "bundle"])
        return

    # run
    if getattr(a, "redo", None):
        state = b.load_state()
        for name in a.redo:
            state["stages"].pop(name, None)
        b.mkdirs()
        b.save_state(state)
        log(f"--redo: {', '.join(a.redo)} の記録を消した（鍵が同じでも走らせる）")
    want = list(STAGES)
    if a.only_stage:
        want = [a.only_stage]
        if a.only_stage != "bundle":
            want.append("bundle")
    elif a.from_stage:
        i = STAGES.index(a.from_stage)
        want = STAGES[i:]
        # やり直す起点より後の記録を捨てて確実に再実行させる
        state = b.load_state()
        for name in STAGES[i:]:
            state["stages"].pop(name, None)
        b.mkdirs()
        b.save_state(state)
    execute(b, a, want)


if __name__ == "__main__":
    main()
