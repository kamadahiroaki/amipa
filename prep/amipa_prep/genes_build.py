#!/usr/bin/env python3
"""遺伝子サイドカー <db>.genes を作る（株ごとの GFF をパスのトークン範囲に写す）。plans/msa-annotation.md §5、decisions/0006。
  python3 genes_build.py --distill <db>.distill --gff-dir <GFF の置き場> --out <db>.genes [--synteny <db>.synteny]
         [--gff-index <索引> --gff-index-ref hg38] [--gff-attrs compact] [--gff-skip-types intron,...] [--ref-key GRCh38]
  GFF はパス名の先頭（# の前。GRCh38#chr20 → GRCh38、GCF_000148365.1#1#NC_017631.1 → GCF_000148365.1）を名前にした
  <gff-dir>/<名前>.{gff,gff3,gtf}[.gz|.zst]（11-17: 拡張子と圧縮を広げた。GTF は gene_id/transcript_id から ID/Parent を補う）。
  ★11-18: ハプロタイプ別の <名前>.<hap>[.<語>…].gff3.gz（HPRC の HG00438.1.hg38.gff3.gz）と、索引 --gff-index（HPRC の配布の索引）も読む
    （対応づけは gff_sources.py。鍵は (sample, hap, seqid)。T2T のアセンブリは両ハプロタイプに同じ chr1 がある）。注釈ファイルは 1 つずつ読んで書き、捨てる。
    参照の注釈があれば、他の注釈の遺伝子のうち source_gene（CAT が書く元の遺伝子 id。版番号は無視して当てる）が参照の遺伝子に当たるものに orth を付ける。
    path_gff(pid, src, file) … 注釈のあるパス（genes_project.py は、ここに無いパスにだけ参照の遺伝子を写す）
  seqid はパス名のコンティグ（pathnames.split_path: 3 項目目。4 項目の PanSN の位相ブロックと部分範囲 [a-b] は落とす）。
  ★11-17: GFF は流し読みし、グラフのパスに無い seqid の行は読まない（全ゲノムの注釈を染色体 1 本のグラフに渡すと
    全行を載せて 40 GB・出力 6 GB になった）。feature 表に残るのはグラフにある seqid の行と '#' の行だけ。
    どのパスにも GFF が見つからなければ、期待したファイル名を出して止まる。
  ★11-02 に functions/msa_lod/annot/build_genes.py から prep へ移した。古い木（.synteny）は任意: あれば原子（gene_atom）と接合×遺伝子（junc_gene。古い Blocks パネルの接合カード用）も作る。
    Traversals は gene・gene_tok・feature・feature_tok・gff_header だけを使う
表:
  gene(gid, pid, start, end, strand, type, name, locus, product, pseudo, fid, orth) … コンティグ bp（1-based、両端含む）。CDS は gene ごとに併合。
                                                                              fid = この行の元になった GFF の行（feature.fid）。orth = 対応する参照の遺伝子の gid（11-18）
  gene_tok(gid, s0, e0, so, eo)                                            … その株のパスのトークン範囲 [s0, e0)（distill p_tok の添字）と、開始塩基のトークン s0 の
                                                                              ノード内オフセット so・終了塩基のトークン e0-1 のノード内オフセット eo（★ノードの格納向きで 0-based。
                                                                              逆向きに通るトークンは len-1-o に直してある。backend はこれで塩基の列を特定する。inst.pos は
                                                                              s0 の bp と 2〜82 bp ずれているので cum の起点に使えない＝2026-10-16 に判明）
  gene_atom(gid, a0, a1)                                                   … 重なる原子（インスタンス）の範囲
  junc_gene(jid, pid, gid, cls, left, right, mid, dist)                    … 接合 × 遺伝子。cls: split / isl（abs での分断＝他株で島が遺伝子内）/
                                                                              end（片端が接合区間内）/ inside（丸ごと接合区間内）/ near（距離 ≤ NEAR）
  ★入力 GFF を欠けなく再現するための表（2026-10-16、format 2）:
  feature(fid, pid, acc, seqid, source, type, start, end, score, strand, phase, attrs, id, parent, gid, lineno)
      … GFF の全データ行を 9 列そのまま（attrs は第 9 列の原文。score/phase は '.' も文字列のまま）。id = ID 属性、parent = 最初の Parent の fid、
        gid = 属する gene 行（自分か祖先が gene 行なら）。pid = seqid がグラフのパスなら、そのパス。lineno = ファイルの行番号（1-based）
  feature_tok(fid, s0, e0, so, eo)                                         … feature のトークン範囲とノード内オフセット（gene_tok と同じ）（pid のあるものだけ）
  gff_header(acc, lineno, line)                                            … '#' で始まる行（##gff-version、##sequence-region など）そのまま
      acc は注釈ファイルの名前: sample 全体のファイルは sample、ハプロタイプ別は sample#hap（11-18）
  → 1 株の GFF は gff_header ∪ feature を lineno 順に並べれば元のとおりに戻る（backend GET /api/blocks/gff）。
閾値: 分断・片端は 1 bp（2026-10-08 決定）。near は距離を持ち既定 1,000 bp。

★11-24 並列化と 1 回書き（genes-fast）:
  ・注釈ファイルは 1 つずつ別のプロセスで読む（--threads。ファイルの中の番号で id を振り、ノードローカルの --tmp に塊（SQLite と gcol の npz）を書く）。
  ・書き手は 1 つ。塊をファイルの順に受け取り、id をずらして出力の表へ主キーの順に足す（INSERT … SELECT。表を後で書き直さない）。
    orth（source_gene → 参照の gid）は書き手が付ける（参照のファイルが先に来る）。
  ・--project: 続けて注釈の無いパスへ参照の遺伝子を写し（genes_project.compute）、足す行は id が最大より大きいので後ろに付く。
    gene_qc・meta の projected・gene_sets も書く。以前の genes_build.py → genes.raw → genes_project.py（表を丸ごと写し直す）と同じ中身になる。
  ・--gcol-out: 遺伝子の列ファイル（gcol.py）も、塊ごとの配列をつないで書く（.genes を読み直さない）。
  ・二次索引は最後に張る。SQLite の一時ファイル（索引の並べ替え）は --tmp に置く"""
import sys, os, re, json, sqlite3, glob, collections, time, argparse, shutil, tempfile, zipfile, multiprocessing
from urllib.parse import unquote
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pathnames import acc_seqid, split_path, resolve_ref_distill
from gff_sources import resolve as gff_resolve, source_of as gff_source_of, source_label, GFF_EXTS   # 11-18: ハプロタイプ別の注釈と索引
# 11-17: パス名の解釈は pathnames に 1 つ（`GRCh38#chr20`・`GCF#1#NZ_…`・4 項目の `HG00438#2#MT#0`・`GRCh38.chr1`・部分範囲 [a-b]）
from textio import open_text
import gcol as GC
import gffstore
ap = argparse.ArgumentParser(); ap.add_argument("--distill", required=True); ap.add_argument("--gff-dir", default=""); ap.add_argument("--out", required=True)
ap.add_argument("--gfa", default="", help="W 行の開始位置（SeqStart）を読む GFA（distill に p_start.npy が無いとき。既定は distill の meta.json の gfa）"); ap.add_argument("--synteny", default="", help="古い木 <db>.synteny（任意）。あれば gene_atom と junc_gene も作る")
ap.add_argument("--gff-index", default="", help="注釈ファイルの索引（HPRC の配布の索引をそのまま。sample・haplotype・reference・場所の列。gff_sources.py）")
ap.add_argument("--gff-index-ref", default="", help="索引の reference の列（またはファイル名の . 区切りの語）がこれの行だけ使う（例 hg38）")
ap.add_argument("--gff-attrs", choices=["full", "compact"], default="full", help="compact: 親のある行の属性から親と同じ key=value を落とす（GFF の書き出しは元どおりにならない）")
ap.add_argument("--gff-skip-types", default="", help="読まない第 3 列の型（カンマ区切り。例 intron,start_codon,stop_codon）")
ap.add_argument("--ref-key", default="", help="参照の sample（既定は pathnames.resolve_ref の規則）。他の注釈の source_gene をこの注釈の遺伝子に対応づける")
ap.add_argument("--threads", type=int, default=int(os.environ.get("NSLOTS", "1") or 1), help="注釈ファイルを読むプロセスの数（1 ファイル 1 プロセス。既定 $NSLOTS）")
ap.add_argument("--readers", type=int, default=0, help="読む子の数を直に（0 = --threads を仮想メモリの上限の 6 割で抑えた数）")
ap.add_argument("--tmp", default=os.environ.get("TMPDIR", ""), help="塊と SQLite の一時ファイルの置き場（ノードローカル。既定 $TMPDIR）")
ap.add_argument("--project", action="store_true", help="続けて注釈の無いパスへ参照の遺伝子を写す（genes_project.py と同じ。出力はそのまま最終の .genes）")
ap.add_argument("--into-annotated", action="store_true", help="--project のとき、注釈のあるパスにも写す（gene.gset = 2。cli の --gene-sets annot,proj）")
ap.add_argument("--min-frac", type=float, default=0.3); ap.add_argument("--gap", type=float, default=0.5)
ap.add_argument("--gcol-out", default="", help="遺伝子の列ファイル（gcol.py）も書く（--project のとき）")
ap.add_argument("--format", type=int, choices=[4, 5], default=5, help="5（11-24〜）: GFF の行は zstd の塊（gffblk）、feature は数値の表 feat と見る表（VIEW）feature。4: 以前の形（attrs・id・acc を行ごとに持つ）")
ap.add_argument("--gff-zstd-level", type=int, default=9, help="format 5 の GFF の塊の zstd のレベル")
ap.add_argument("--gff-block-bytes", type=int, default=4 << 20, help="format 5 の GFF の塊の大きさ（伸長後のバイト。試験で小さくする）")
ap.add_argument("--db-local", choices=["auto", "yes", "no"], default="auto",
                help="出力の .genes をいったん --tmp（ノードローカル）に作り、索引を張ってから --out へ写す。auto: --tmp の空きが見積もりの 1.5 倍以上なら"
                     "（見積もり = 注釈ファイルの合計 × 13。全ゲノム v1 の CAT 7.9 GB → 100 GB）")
A = ap.parse_args(); G = A.gff_dir; NEAR = 1000; FMT = A.format
if A.gcol_out and not A.project: sys.exit("--gcol-out は --project と一緒に使う")
t0 = time.time()
CHUNK = tempfile.mkdtemp(prefix="genes_build.", dir=A.tmp or None)   # 塊と SQLite の一時ファイル（索引の並べ替え）。SQLite が最初に一時ファイルを作る前に決める
os.environ["SQLITE_TMPDIR"] = CHUNK
import atexit; atexit.register(shutil.rmtree, CHUNK, True)   # 途中で止まっても塊を残さない（並列の読み手は os._exit で終わるので消さない）
def log(m): print(f"[{time.time()-t0:7.1f}s] {m}", file=sys.stderr, flush=True)
MSGS = None   # 塊を作るプロセスの中では、出力をここにためて書き手がファイルの順に出す（並列でも出力の順が決まる）
def say(m):
    if MSGS is None: print(m, file=sys.stderr)
    else: MSGS.append(m)
syn = sqlite3.connect(f"file:{A.synteny}?mode=ro", uri=True) if A.synteny else None
class NpySlice:
    """.npy の 1 次元配列を、切り出しのたびに os.pread で読む（11-24）。mmap にしない: 並列の読み手（fork）が全ゲノムの p_tok（数十 GB）を
    それぞれ仮想メモリに数え、s_vmem（ジョブの仮想メモリの合計）を 24 秒で超えて kill された（maxvmem 382 GB）"""
    def __init__(self, path):
        self.path = path
        with open(path, "rb") as fh:
            ver = np.lib.format.read_magic(fh)
            shape, fortran, dt = np.lib.format._read_array_header(fh, ver)
            self.off = fh.tell()
        self.n = int(shape[0]); self.dt = np.dtype(dt); self.fd = None; self.pid = None
    def __len__(self): return self.n
    def __getitem__(self, sl):
        a, b, _ = sl.indices(self.n)
        if b <= a: return np.zeros(0, self.dt)
        if self.pid != os.getpid(): self.fd = os.open(self.path, os.O_RDONLY); self.pid = os.getpid()
        nb = (b - a) * self.dt.itemsize; buf = bytearray(nb); mv = memoryview(buf); got = 0
        while got < nb:
            k = os.preadv(self.fd, [mv[got:]], self.off + a * self.dt.itemsize + got)
            if k <= 0: raise IOError(f"{self.path}: 読み切れない")
            got += k
        return np.frombuffer(buf, self.dt)
dist = A.distill; p_off = np.load(f"{dist}/p_off.npy"); p_tok = NpySlice(f"{dist}/p_tok.npy")
p_names = open(f"{dist}/p_names.txt").read().splitlines(); pidx = {nm: i for i, nm in enumerate(p_names)}
_sid = np.load(f"{dist}/s_id.npy"); _sbp = np.load(f"{dist}/s_bp.npy"); s_bp = np.zeros(len(_sid), np.int64); s_bp[_sid - 1] = _sbp   # ★ s_bp.npy は S 行のファイル順。s_id（dense id）で並べ直してから s_bp[tok-1]（2026-10-22: ヒトでここが違い、遺伝子のトークン範囲が全部ずれていた）
del _sid, _sbp
p_ori = NpySlice(f"{dist}/p_ori.npy")   # トークンの向き（1=格納向き）
# パスの一覧: pid は distill の順（.trav・.synteny の pid と同じ。ecoli50・chr202122v2 で全数一致を確認）。長さ L は古い木があればその値（検算用）
paths = {pid: (path, int(bp)) for pid, path, bp in syn.execute("SELECT pid, path, bp FROM paths")} if syn else {i: (nm, None) for i, nm in enumerate(p_names)}
out = A.out; tmp = out + ".tmp"
p_iswalk = np.load(f"{dist}/p_iswalk.npy") if os.path.exists(f"{dist}/p_iswalk.npy") else np.zeros(len(p_names), np.uint8)

p_start = None   # 注釈のあるパスがあるときだけ作る（下）
def path_starts():
    """パスがコンティグのどこから始まるか（0 始まり）。W 行は SeqStart、P 行は名前の [a-b] の a（無ければ 0）（11-04）。
    minigraph-cactus の GenBank 版アセンブリは 1 本のコンティグが SeqStart の違う W 行に分かれる（ダイズ: 同じ名前が最大 118 本）。
    distill の p_start.npy（11-04〜）を読み、無ければ GFA の W 行から作って distill に置く"""
    f = f"{dist}/p_start.npy"
    if os.path.exists(f): return np.load(f)
    st = np.zeros(len(p_names), np.int64)
    for i, nm in enumerate(p_names):
        m = re.search(r"\[(\d+)[-:]\d+\]$", nm)
        if m: st[i] = int(m.group(1))
    need = [i for i in ann_idx if p_iswalk[i]]   # 開始位置が要るのは注釈のある W 行だけ
    gfa = A.gfa or json.load(open(f"{dist}/meta.json")).get("gfa")
    if need and not (gfa and os.path.exists(gfa)):
        # GFA が無い（コンテナの中の名前で記録されている等）。注釈のあるパスが断片に分かれていなければ、従来どおり開始 0 とみなす
        dup = collections.Counter(acc_seqid(p_names[i]) for i in ann_idx)
        if any(v > 1 for v in dup.values()): sys.exit(f"注釈のあるコンティグが断片に分かれているが、開始位置を読む GFA が無い: {gfa}（--gfa で渡す）")
        print(f"GFA が無いので、注釈のある W 行 {len(need)} 本の開始位置を 0 とみなす（断片は無い）: {gfa}", file=sys.stderr); return st
    if need:
        k = 0
        print(f"p_start.npy が無いので GFA の W 行から作る: {gfa}", file=sys.stderr)
        with open(gfa, "rb") as fh:
            for line in fh:
                c = line[:1]
                if c == b"P": k += 1
                elif c == b"W":
                    q = line.split(b"\t", 6)
                    if len(q) >= 7: st[k] = int(q[4]) if q[4] != b"*" else 0; k += 1
        if k != len(p_names): sys.exit(f"GFA のパス {k} 本と distill の {len(p_names)} 本が合わない")
        try: np.save(f + ".tmp.npy", st); os.replace(f + ".tmp.npy", f)
        except OSError: pass
    return st
# ---- GFF: 全行を読む。データ行は 9 列そのまま＋属性の辞書、'#' の行は gff_header へ ----
class Rec:
    """GFF の 1 行。11-24: 属性の辞書 a は使うときに作る（全ゲノムの CAT は 1 ファイル 260 万行・属性 40 個で、全行の辞書を持つと
    1 プロセス 15 GB になり、並列に読めなかった）。ID・Parent だけは読んだときに取り出しておく（ida・par）。
    辞書が要る行（親になる行・KEEP の型・CDS）は --gff-attrs compact で第 9 列を書き換える前に作る（load_gff）。書き換えた後に
    作っていない行の辞書を求めたら止める（書き換え後の第 9 列から作ると以前と違う値になるため）"""
    __slots__ = ("fid", "lineno", "seqid", "source", "type", "start", "end", "score", "strand", "phase", "attrs", "_a", "ida", "par", "gnid", "parent", "gid")
    def __init__(self): self._a = None; self.ida = None; self.par = None; self.gnid = None
    @property
    def a(self):
        if self._a is None:
            if ATTRS_FROZEN: raise RuntimeError(f"属性の辞書を第 9 列の書き換え後に求めた（行 {self.lineno}）")
            self._a = _attrs(self.attrs)[0]
        return self._a
    @a.setter
    def a(self, v): self._a = v
ATTRS_FROZEN = False
_I = sys.intern
def rget(r, k):
    """ID・Parent・gene_id（辞書があれば辞書から。GTF の行は辞書で補ってある）"""
    if r._a is not None: return r._a.get(k)
    return r.ida if k == "ID" else r.par if k == "Parent" else r.gnid
def _id_par(raw):
    """GFF3 の第 9 列から ID・Parent・gene_id だけ（_attrs の dict と同じく、同じ鍵が 2 度あれば後のもの。ID・Parent は符号のまま、gene_id は %XX を戻す）"""
    i = p = g = None
    if "ID=" not in raw and "Parent=" not in raw and "gene_id=" not in raw: return None, None, None
    for kv in raw.split(";"):
        k, eq, v = kv.partition("=")
        if not eq: continue
        if k == "ID": i = v
        elif k == "Parent": p = v
        elif k == "gene_id": g = unquote(v) if "%" in v else v
    return i, p, g
fid_next = 0
SKIP_TYPES = {t.strip() for t in (A.gff_skip_types or "").split(",") if t.strip()}
# --gff-attrs compact でも子の行に残す属性（cds_rules.py・genes_project.py・viewer が CDS の行から読むもの）
KEEP_ATTR = {"ID", "Parent", "Name", "tag", "transcript_type", "transcript_biotype", "pseudo", "partial", "start_range", "end_range", "transl_except", "transl_table", "product"}
_GTF_ATTR = re.compile(r'\s*([^\s"]+)\s+"([^"]*)"\s*;?')
def _attrs(raw):
    """第 9 列 → 属性の辞書。GFF3（key=value;）はそのまま、GTF（key "value";）は ID/Parent/Name を補う（11-17）"""
    if '"' in raw and "=" not in raw.split('"', 1)[0]:
        a = dict(_GTF_ATTR.findall(raw)); return a, True
    d = {_I(k): v for k, v in (kv.split("=", 1) for kv in raw.split(";") if "=" in kv)}   # 11-24: 鍵は intern（親の行の辞書が全ゲノムで数 GB）
    # 11-20: GFF3 の値は %XX で符号化される（EVM の Name=EVM%20prediction%20…）。画面に出す値は戻す。ID・Parent は照合に使うので符号のまま（両方同じ書き方なので合う）
    for k, v in d.items():
        if "%" in v and k not in ("ID", "Parent", "Derives_from"): d[k] = unquote(v)
    return d, False
def _synth_gtf_genes(recs, feats):
    """GTF に gene 行が無い gene_id（UCSC の ncbiRefSeq/refGene/ensGene.gtf は transcript・exon・CDS だけ）に gene 行を補う（11-18）。
    同じ seqid・gene_id・向きの転写産物を重なりでまとめ、まとまりごとに 1 つの gene（2 つ目以降の ID は gene_id#2…）。
    転写産物の行が無ければ transcript_id ごとの範囲を転写産物とみなす。補った行の lineno はまとまりの最初の行と同じ"""
    gtf_ids = {g for r in recs if r.type != "gene" and (g := rget(r, "gene_id")) is not None}   # 11-24: 辞書を作らずに（rget）
    have = {rget(r, "gene_id") for r in recs if r.type == "gene"}
    lack = gtf_ids - have - {None}
    if not lack: return 0
    tx = {}   # (seqid, transcript_id) → [start, end, strand, gene_id, 転写産物の Rec または None, 最初の行]
    for r in recs:
        gi = r.a.get("gene_id")
        if gi not in lack: continue
        ti = r.a.get("transcript_id") or gi
        t = tx.get((r.seqid, ti))
        if t is None: tx[(r.seqid, ti)] = t = [r.start, r.end, r.strand, gi, None, r]
        else: t[0] = min(t[0], r.start); t[1] = max(t[1], r.end)
        if r.type in ("transcript", "mRNA"): t[4] = r
    global fid_next
    by = collections.defaultdict(list)
    for (sq, ti), t in tx.items(): by[(sq, t[3], t[2])].append(t)
    n = 0; used = collections.Counter()
    for (sq, gi, st_), ts in sorted(by.items(), key=lambda kv: (kv[0][0], min(t[0] for t in kv[1]))):
        ts.sort(key=lambda t: t[0]); grp = []; cur_ = None
        for t in ts:
            if cur_ is not None and t[0] <= cur_[1]: cur_[1] = max(cur_[1], t[1]); cur_[2].append(t)
            else: cur_ = [t[0], t[1], [t]]; grp.append(cur_)
        for s_, e_, members in grp:
            used[gi] += 1; gid_ = gi if used[gi] == 1 else f"{gi}#{used[gi]}"
            r0 = members[0][5]; g = Rec(); fid_next += 1; g.fid = fid_next; g.lineno = r0.lineno
            g.seqid, g.source, g.type, g.start, g.end, g.score, g.strand, g.phase = sq, r0.source, "gene", s_, e_, ".", st_, "."
            g.a = {"gene_id": gi, "ID": gid_}
            for k in ("gene_name", "gene_type", "gene_biotype"):
                if k in r0.a: g.a[k] = r0.a[k]
            if "gene_name" in g.a: g.a["Name"] = g.a["gene_name"]
            if "gene_type" not in g.a and "gene_biotype" in g.a: g.a["gene_type"] = g.a["gene_biotype"]
            g.attrs = "; ".join(f'{k} "{v}"' for k, v in g.a.items() if k not in ("ID", "Name")) + ";"
            g.parent = None; g.gid = None
            for t in members:
                if t[4] is not None: t[4].a["Parent"] = gid_
                else:   # 転写産物の行が無い: 各行の Parent を gene へ
                    for r in feats[sq]:
                        if r.a.get("gene_id") == gi and (r.a.get("transcript_id") or gi) == (t[5].a.get("transcript_id") or gi): r.a["Parent"] = gid_
            recs.append(g); feats[sq].append(g); n += 1
    for sq in feats: feats[sq].sort(key=lambda r: (r.start, -r.end))
    return n
def _compact(recs, id2):
    """--gff-attrs compact: 親のある行の第 9 列から、親と同じ key=value を落とす（KEEP_ATTR は残す。GFF3 の行だけ）。
    HPRC の CAT は子（exon・CDS・intron）が転写産物の属性 40 個近くを繰り返し、1 ハプロタイプの染色体 3 本で 190 MB → 45 MB になる"""
    n0 = n1 = 0
    for r in recs:
        pa = rget(r, "Parent")
        if not pa or '"' in r.attrs: continue
        q = id2.get(pa.split(",")[0])
        if q is None: continue
        n0 += len(r.attrs)
        r.attrs = ";".join(kv for kv in r.attrs.split(";") if (lambda k, v: k in KEEP_ATTR or q.a.get(k) != v)(*kv.partition("=")[::2]))
        n1 += len(r.attrs)
    return n0, n1
def _norm_seqid(t):
    """染色体名の表記ゆれをそろえる（11-18）: 頭の chr/Chr を外し、数字だけなら先頭の 0 を落とす（chr01・Chr1・1 → 1）"""
    u = t[3:] if t[:3].lower() == "chr" else t
    return str(int(u)) if u.isdigit() else u.lower()
def load_alias(acc, want):   # acc = サンプル名（ハプロタイプ別の注釈でも表はサンプルに 1 つ）
    """<gff-dir>/<sample>.chromAlias.txt（11-18）: 1 行 = 同じ配列の別名をタブ区切りで並べた表（UCSC の chromAlias.txt。
    NCBI の assembly_report.txt もそのまま使える）。行の中にグラフのコンティグ名があれば、その行の他の名前をそれに読み替える。
    GFF の seqid（RefSeq の NC_016088.4 など）とパス名のコンティグ（chr1 など）が違う参照の注釈を、GFF を書き換えずに写すため"""
    f = None
    if not G: return {}
    for e in ("", ".gz", ".zst"):
        if os.path.exists(f"{G}/{acc}.chromAlias.txt{e}"): f = f"{G}/{acc}.chromAlias.txt{e}"; break
    if not f: return {}
    m = {}
    wn = collections.defaultdict(set)
    for w in want: wn[_norm_seqid(w)].add(w)
    with open_text(f) as fh:
        rows = [[t.strip() for t in line.rstrip("\n").split("\t") if t.strip()] for line in fh if line.strip() and not line.startswith("#")]
    nrow = collections.Counter(x for toks in rows for x in {_norm_seqid(t) for t in toks})   # 正規化した名前が何行に出るか
    for toks in rows:
        hit = [t for t in toks if t in want]
        if not hit:   # 表の名前とパス名が表記ゆれだけ違う（NCBI の assembly_report の「1」とパスの「chr01」）。
            # そろえた名前がこの表の 1 行にしか出ず（assembly_report の Assigned-Molecule のように複数行に出る「1」は使わない）、
            # パス名の 1 つに決まるときだけ
            cand = {w for t in toks if nrow[_norm_seqid(t)] == 1 for w in wn.get(_norm_seqid(t), ()) if len(wn[_norm_seqid(t)]) == 1}
            hit = sorted(cand)
        if len(hit) == 1:
            for t in toks:
                if t != hit[0]: m.setdefault(t, hit[0])
    say(f"別名の表 {f}: グラフのコンティグに読み替える名前 {len(m):,}")
    return m
def load_gff(key):
    """注釈ファイル 1 つ（鍵 key = (sample, hap)）を流し読みし、グラフにある seqid の行だけ Rec にする。'#' の行は hdr に。
    11-24: --gff-skip-types の行は、行全体を割る前に第 3 列だけ見て捨てる（9 列以上ある行だけ。9 列に満たない行は従来どおり header 側へ）"""
    global fid_next, ATTRS_FROZEN
    ATTRS_FROZEN = False
    f = files[key]; acc = source_label(key); recs = []; feats = collections.defaultdict(list); hdr = []
    want = want_seqids.get(key, set()); n_skip = 0; n_type = 0; alias = load_alias(key[0], want); n_alias = 0
    skip_types = SKIP_TYPES
    with open_text(f) as fh:
        for ln, line in enumerate(fh, 1):
            if line[:1] != "#":
                q = line.split("\t", 3)
                if q[0] not in want and q[0] not in alias:   # グラフのパスに無い seqid（11-17）。行全体を割る前に捨てる
                    if line.strip(): n_skip += 1
                    continue
                if skip_types and len(q) == 4 and q[2] in skip_types and q[3].count("\t") >= 5:   # 第 3 列が読まない型（9 列以上の行）
                    n_type += 1; continue
            line = line.rstrip("\n")
            if not line.strip(): continue
            if line.startswith("##FASTA"): break                 # GFF3 の末尾の配列（SGD など）は注釈でない
            if line.startswith("#"): hdr.append((acc, ln, line)); continue
            p = line.split("\t")
            if len(p) < 9: hdr.append((acc, ln, line)); continue   # 9 列に満たない行も捨てずに header 側へ（再現のため）
            if p[2] in skip_types: n_type += 1; continue
            if p[0] not in want: p[0] = alias[p[0]]; n_alias += 1   # 別名の表で読み替える（11-18。feature.seqid も読み替えた名前）
            r = Rec(); fid_next += 1; r.fid = fid_next; r.lineno = ln
            r.seqid, r.source, r.type, r.start, r.end, r.score, r.strand, r.phase, r.attrs = _I(p[0]), _I(p[1]), _I(p[2]), int(p[3]), int(p[4]), _I(p[5]), _I(p[6]), _I(p[7]), "\t".join(p[8:])   # 11-24: 短い繰り返しの文字列は 1 つに（メモリ）
            r.parent = None; r.gid = None
            raw = r.attrs; gtf = '"' in raw and "=" not in raw.split('"', 1)[0]   # _attrs と同じ判定
            if not gtf: r.ida, r.par, r.gnid = _id_par(raw)
            else: r.a = _attrs(raw)[0]
            if gtf:   # GTF: gene 行 → ID=gene_id、transcript 行 → ID=transcript_id・Parent=gene_id、その他 → Parent=transcript_id（無ければ gene_id）
                gi, ti = r.a.get("gene_id"), r.a.get("transcript_id")
                if r.type == "gene" and gi: r.a["ID"] = gi
                elif r.type in ("transcript", "mRNA") and ti: r.a["ID"] = ti; r.a["Parent"] = gi or ""
                elif ti or gi: r.a["Parent"] = ti or gi
                if "gene_name" in r.a and r.type == "gene": r.a.setdefault("Name", r.a["gene_name"])
                if "gene_type" not in r.a and "gene_biotype" in r.a: r.a["gene_type"] = r.a["gene_biotype"]
            recs.append(r); feats[r.seqid].append(r)
    n_syn = _synth_gtf_genes(recs, feats)
    if n_syn: say(f"GTF {f}: gene 行が無い gene_id {n_syn:,} 個は、転写産物の範囲から gene を補った")
    id2 = {}
    for r in recs:
        i = rget(r, "ID")
        if i is not None: id2[i] = r
    for r in recs:
        pa = rget(r, "Parent"); q = id2.get(pa.split(",")[0]) if pa else None
        r.parent = q.fid if q else None
        if q is not None: q.a   # 親の辞書は compact の前に作る（compact・gene_of が引く）
        if r.type in KEEP or r.type == "CDS": r.a   # gene 表の行と CDS（産物・擬似）も
    ATTRS_FROZEN = True
    cmp_ = _compact(recs, id2) if A.gff_attrs == "compact" else None
    say(f"GFF {f}（{acc}）: 行 {len(recs):,}{f'（うち別名の表で seqid を読み替えた行 {n_alias:,}）' if n_alias else ''}（グラフのパスに無い seqid の行 {n_skip:,}"
        + (f"、--gff-skip-types の行 {n_type:,}" if n_type else "") + " は読み飛ばした"
        + (f"。属性 {cmp_[0]/1e6:.1f} → {cmp_[1]/1e6:.1f} MB" if cmp_ and cmp_[0] else "")
        + f"。使う seqid {sorted(want)[:6]}{' …' if len(want) > 6 else ''}）")
    if not recs:
        say(f"  ★{f} にグラフの seqid（{sorted(want)[:6]}）の行が 1 行も無い。GFF の seqid（第 1 列）とパス名のコンティグが一致しているか確認する"
            f"（名前の体系が違うだけなら {G}/{key[0]}.chromAlias.txt に別名の表を置くと読み替える）")
    return recs, feats, hdr

KEEP = {"gene", "pseudogene", "rRNA", "tRNA", "ncRNA", "tmRNA", "SRP_RNA", "RNase_P_RNA", "antisense_RNA", "riboswitch", "mobile_element", "repeat_region", "regulatory_region"}
def dpid(pid, path): return pid if syn is None else pidx.get(path)   # distill の添字（★名前は重複しうるので、distill 由来の一覧なら pid そのもの）
# ---- 注釈ファイルとパスの対応（11-18: sample 単位に加えてハプロタイプ単位。gff_sources.py） ----
ppart = {pid: split_path(path) for pid, (path, L) in paths.items()}
samples = {s for s, h, c in ppart.values()}
RS = gff_resolve(G, samples, A.gff_index or None, A.gff_index_ref or None)
files = RS["files"]
for m in RS["notes"]: print(m, file=sys.stderr)
if RS["missing"]:
    mm = RS["missing"]
    print(f"★索引 {A.gff_index} にあるが見つからないファイル {len(mm)} 個（そのハプロタイプは参照から写す）: "
          + ", ".join(f"{s}{'' if h is None else '#' + str(h)} {os.path.basename(l)}" for s, h, l in mm[:10]) + (" …" if len(mm) > 10 else "")
          + f"\n  探した場所: --gff-dir {G} と索引のあるディレクトリ", file=sys.stderr)
src_of = {pid: gff_source_of(files, s, h) for pid, (s, h, c) in ppart.items()}
want_seqids = collections.defaultdict(set)
for pid, k in src_of.items():
    if k is not None: want_seqids[k].add(ppart[pid][2])
_miss = sorted({(s, h) for pid, (s, h, c) in ppart.items() if src_of[pid] is None})
if _miss:
    print(f"注釈の無いハプロタイプ {len(_miss)}（期待したファイル名の例: "
          f"{', '.join(f'{G}/{s}.gff3' if h is None else f'{G}/{s}.{h}.gff3' for s, h in _miss[:5])}{' …' if len(_miss) > 5 else ''}。"
          f"拡張子は {'/'.join(GFF_EXTS)} のどれでもよい。ハプロタイプ別は <sample>.<hap>.…）", file=sys.stderr)
if not want_seqids:
    _have = sorted(os.listdir(G))[:10] if G and os.path.isdir(G) else []
    _p0 = paths[next(iter(paths))][0] if paths else "?"; _s0 = split_path(_p0)
    sys.exit(f"[genes] --gff-dir {G}{' と --gff-index ' + A.gff_index if A.gff_index else ''} に、どのパスの注釈も無い。\n"
             f"  ファイル名はパス名の sample（# の前）: 例えばパス {_p0} なら {G}/{_s0[0]}.gff3"
             + (f" か、ハプロタイプ別に {G}/{_s0[0]}.{_s0[1]}.gff3" if _s0[1] is not None else "")
             + f"（.gff・.gtf・.gz・.zst も可）。\n  置き場にあるファイル: {_have}")
print(f"注釈のあるパス {sum(1 for k in src_of.values() if k):,} / {len(src_of):,}、ファイル {len(want_seqids)}"
      f"（ハプロタイプ別 {sum(1 for k in want_seqids if k[1] is not None)}）", file=sys.stderr)
# 参照（11-18）: 参照の注釈の遺伝子 id → gid を作り、他の注釈の遺伝子のうち source_gene（HPRC の CAT が書く、写した元の遺伝子 id）が当たるものに orth を付ける。
#   viewer は proj（写し）と同じく orth で株の間の同じ遺伝子を束ねる（有無・コピー数・機能喪失の比較）
REF, _why = resolve_ref_distill(dist, A.ref_key or None)
order = sorted(want_seqids, key=lambda k: (k[0].lower() != REF.lower(), k[0], -1 if k[1] is None else k[1]))
# 同じコンティグの断片（11-04）: (鍵, seqid) → [(開始, 終わり, pid)]。注釈の行は、自分を丸ごと含む断片にだけ付ける（座標は断片の開始を引いて使う）
frags = collections.defaultdict(list); pstart = {}
annotated = [pid for pid, k in src_of.items() if k is not None]
ann_idx = [dpid(pid, paths[pid][0]) for pid in annotated]; ann_idx = [i for i in ann_idx if i is not None]
if annotated:
    p_start = path_starts()
    for pid in annotated:
        path = paths[pid][0]; i = dpid(pid, path)
        if i is None: continue
        off = int(p_off[i]); n_ = int(p_off[i + 1] - p_off[i]); blen = int(s_bp[np.asarray(p_tok[off:off + n_], dtype=np.int64) - 1].sum())
        a0 = int(p_start[i]); frags[(src_of[pid], ppart[pid][2])].append((a0, a0 + blen, pid)); pstart[pid] = a0
for k in frags: frags[k].sort()
nfr = sum(1 for v in frags.values() if len(v) > 1)
if nfr: print(f"断片に分かれたコンティグ {nfr}（断片 {sum(len(v) for v in frags.values() if len(v) > 1):,}）", file=sys.stderr)
pids_of = collections.defaultdict(list)
for pid in annotated: pids_of[src_of[pid]].append(pid)
path_gff_rows = [(pid, source_label(src_of[pid]), os.path.basename(files[src_of[pid]])) for pid in annotated if pid in pstart]
def unver(x): return re.sub(r"\.\d+$", "", x) if x else x
inst = collections.defaultdict(list)
if syn:
    for pid, atom, s0, e0 in syn.execute("SELECT pid, atom, s0, e0 FROM inst"): inst[pid].append((s0, e0, atom))


def tok_ranges(cum, n_, s, e, toks, ori):
    """コンティグ bp [s, e)（0-based 半開。配列）→ トークン範囲 [k0, k1) と、開始塩基の k0 内オフセット・終了塩基の k1-1 内オフセット（ノードの格納向き）。
    11-24: 以前の 1 行ずつの tok_range をパスごとにまとめて numpy で（式は同じ）"""
    s = np.asarray(s, np.int64); e = np.asarray(e, np.int64)
    k0 = np.searchsorted(cum, s, side="right") - 1; k1 = np.searchsorted(cum, e, side="left")
    k0 = np.maximum(0, np.minimum(k0, n_ - 1)); k1 = np.maximum(k0 + 1, np.minimum(k1, n_))
    so = s - cum[k0]; eo = (e - 1) - cum[k1 - 1]
    L0 = s_bp[toks[k0] - 1]; L1 = s_bp[toks[k1 - 1] - 1]
    so = np.maximum(0, np.minimum(L0 - 1, so)); eo = np.maximum(0, np.minimum(L1 - 1, eo))
    so = np.where(ori[k0] == 0, L0 - 1 - so, so); eo = np.where(ori[k1 - 1] == 0, L1 - 1 - eo, eo)
    return k0, k1, so, eo


CHUNK_SQL = """
CREATE TABLE gene(gid INTEGER PRIMARY KEY, pid INTEGER, start INTEGER, end INTEGER, strand TEXT, type TEXT, name TEXT, locus TEXT, product TEXT, pseudo INTEGER, fid INTEGER, sg TEXT, rk1 TEXT, rk2 TEXT);
CREATE TABLE gene_tok(gid INTEGER PRIMARY KEY, s0 INTEGER, e0 INTEGER, so INTEGER, eo INTEGER);
CREATE TABLE gene_atom(gid INTEGER PRIMARY KEY, a0 INTEGER, a1 INTEGER);
CREATE TABLE feature(fid INTEGER PRIMARY KEY, pid INTEGER, acc TEXT, seqid TEXT, source TEXT, type TEXT, start INTEGER, end INTEGER, score TEXT, strand TEXT, phase TEXT, attrs TEXT, id TEXT, parent INTEGER, gid INTEGER, lineno INTEGER);
CREATE TABLE feature_tok(fid INTEGER PRIMARY KEY, s0 INTEGER, e0 INTEGER, so INTEGER, eo INTEGER);
CREATE TABLE gff_header(acc TEXT, lineno INTEGER, line TEXT);
CREATE TABLE fsup(fid INTEGER PRIMARY KEY, sup INTEGER);
CREATE TABLE fid_id(fid INTEGER PRIMARY KEY, id TEXT);
CREATE TABLE fcat(fid INTEGER PRIMARY KEY, frameshift INTEGER, valid_start INTEGER, valid_stop INTEGER, proper_orf INTEGER, paralogy INTEGER, unfiltered_paralogy INTEGER, tsl INTEGER, transcript_score REAL);
CREATE TABLE blk(b INTEGER PRIMARY KEY, f0 INTEGER, f1 INTEGER, n INTEGER, l0 INTEGER, l1 INTEGER, txt BLOB, fids BLOB);
"""
DICT_COLS = ("seqid", "source", "type", "score", "strand", "phase")   # format 5 で番号にする列（fdict）


def work(job):
    """注釈ファイル 1 つ → 塊（id はこのファイルの中の番号 1, 2, …）。ノードローカルに SQLite（表は主キーの順）と gcol の npz を書く。
    gene の行には orth の代わりに、参照のファイルなら遺伝子の id（rk1 = gene_id, rk2 = ID）、他のファイルなら source_gene（sg）を入れる（書き手が gid に直す）"""
    global fid_next, MSGS
    idx, key = job
    MSGS = []; fid_next = 0; tw = time.time()
    recs, feats_all, hdr = load_gff(key); acc = source_label(key); is_ref = key[0].lower() == REF.lower()
    nf = len(recs); assert all(r.fid == i + 1 for i, r in enumerate(recs))   # recs は fid の順（1, 2, …）
    fid2gid = {}; f2p = np.full(nf + 1, -1, np.int64); genes_by_pid = {}   # 11-24: fid → pid は配列で（以前は dict。WG の 1 ファイル 300 万行でメモリが効いた）
    gid = 0; n_cds = 0; n_cross = 0; n_badlen = 0; grows = []
    for pid in pids_of[key]:
        path = paths[pid][0]; seqid = ppart[pid][2]
        if pid not in pstart: genes_by_pid[pid] = []; continue
        fr = frags[(key, seqid)]; a0 = pstart[pid]; a1 = next(e_ for s_, e_, p_ in fr if p_ == pid)
        # この断片に丸ごと入る行（GFF は 1 始まり両端含む → 0 始まり [start-1, end)）。断片をまたぐ行は捨てる（数える）
        allf = feats_all.get(seqid, [])
        # 断片が 1 本だけなら、開始がその断片の中にある行を全部（環状ゲノムの原点をまたぐ遺伝子は end がコンティグ長を超える。ecoli50 で 14 遺伝子）。
        # ★11-18: 開始が断片の外の行は捨てる。minigraph-cactus の clip 版はコンティグの端を切り落とし、W 行が 1 本でもコンティグの一部
        #   （イネ 15Os の GP680_032 は 0–12.23 Mb）しか無いことがある。以前は外の遺伝子を最後のトークンに押し込み、偽の nostart・trunc になった
        feats = [r for r in allf if a0 <= r.start - 1 < a1] if len(fr) == 1 else [r for r in allf if a0 <= r.start - 1 and r.end <= a1]
        if len(fr) == 1:
            n_cross += sum(1 for r in allf if not (a0 <= r.start - 1 < a1))
        elif pid == fr[0][2]:
            n_cross += sum(1 for r in allf if not any(s_ <= r.start - 1 and r.end <= e_ for s_, e_, _ in fr))
        for r in feats: f2p[r.fid] = pid
        cds = collections.defaultdict(list); rows = []
        byid = {}
        for r in feats:
            i = rget(r, "ID")
            if i is not None: byid[i] = r
        def gene_of(r):
            """CDS の属する gene/pseudogene の ID（RefSeq: Parent が gene。GENCODE: Parent が転写産物 → その Parent が gene）"""
            q = r
            for _ in range(4):
                pa = q.a.get("Parent"); q = byid.get(pa.split(",")[0]) if pa else None
                if q is None: return r.a.get("Parent", "")
                if q.type in ("gene", "pseudogene"): return q.a.get("ID", "")
            return r.a.get("Parent", "")
        for r in feats:
            if r.type == "CDS": cds[gene_of(r)].append((r.start, r.end, r.a.get("product", ""), r.a.get("pseudo") == "true"))
        for r in feats:
            t = r.type
            if t not in KEEP: continue
            a = r.a; s, e, st_ = r.start, r.end, r.strand
            if t == "gene":
                bt = a.get("gene_biotype", "") or a.get("gene_type", ""); cl = cds.get(a.get("ID", ""), [])
                if "pseudogene" in bt.lower() and a.get("pseudo") != "true": a = dict(a, pseudo="true")   # GENCODE: 擬似は gene_type で分かる
                if cl: s, e = min(c[0] for c in cl), max(c[1] for c in cl)
                typ = "cds" if cl else (bt or "gene")
                if cl and not a.get("product"): a = dict(a, product=next((c[2] for c in cl if c[2]), ""))   # 産物は CDS 側に付く（RefSeq GFF）
                if cl and any(c[3] for c in cl): a = dict(a, pseudo="true")
            else: typ = t
            sg = None; rk = (None, None)
            if t in ("gene", "pseudogene"):
                if is_ref: rk = (a.get("gene_id"), a.get("ID"))     # 参照の遺伝子 id → gid（書き手が作る）
                else: sg = a.get("source_gene") or None             # 他の注釈の source_gene → 参照の gid（書き手が引く）
            rows.append([pid, s, e, st_, typ, a.get("Name") or a.get("gene_name") or a.get("gene") or a.get("locus_tag") or a.get("ID", ""), a.get("locus_tag", "") or a.get("gene_id", ""), a.get("product", "") or a.get("description", ""), 1 if (t == "pseudogene" or a.get("pseudo") == "true") else 0, r.fid, sg, rk])
        rows.sort(key=lambda r: (r[1], r[2]))
        lst = []
        for r in rows:
            gid += 1; lst.append((gid,) + tuple(r[:10])); n_cds += (r[4] == "cds"); fid2gid[r[9]] = gid
            grows.append((gid,) + tuple(r[:11]) + r[11])
        genes_by_pid[pid] = lst
    # feature: このファイルの全データ行。gid は自分か祖先の gene 行（行ごとの値は配列に。以前は行の組のリストと dict）
    g_of = np.full(nf + 1, -1, np.int64)
    for r in recs:
        q = r; g = None; hops = 0
        while q is not None and hops < 8:
            g = fid2gid.get(q.fid)
            if g is not None: break
            q = recs[q.parent - 1] if q.parent is not None else None; hops += 1
        if g is not None: g_of[r.fid] = g
    del fid2gid, feats_all
    # トークン範囲と原子（gene と feature の両方）。パスごとにまとめて（feature はパスごとに fid の順。以前の feat_by_pid と同じ並び）
    rows_tok = []; rows_atom = []
    T = np.zeros((nf + 1, 4), np.int64); has = np.zeros(nf + 1, bool)
    fids = np.flatnonzero(f2p >= 0); fids = fids[np.argsort(f2p[fids], kind="stable")]
    fst = np.array([0] + [r.start for r in recs], np.int64); fen = np.array([0] + [r.end for r in recs], np.int64)
    gp = f2p[fids]; cut = np.flatnonzero(np.diff(gp)) + 1; grp = {int(gp[a_]): fids[a_:b_] for a_, b_ in zip(np.r_[0, cut], np.r_[cut, len(fids)])} if len(fids) else {}
    for pid in pids_of[key]:
        path, L = paths[pid]
        i = dpid(pid, path); lst = genes_by_pid.get(pid, []); fl = grp.get(pid); a0 = pstart.get(pid, 0)
        if i is None or not (lst or fl is not None): continue
        off = int(p_off[i]); n_ = int(p_off[i + 1] - p_off[i]) if i + 1 < len(p_off) else int(len(p_tok) - off)
        toks = np.asarray(p_tok[off:off + n_], dtype=np.int64); bp = s_bp[toks - 1]; ori = np.asarray(p_ori[off:off + n_])
        cum = np.concatenate(([0], np.cumsum(bp)))                      # cum[k] = トークン k の 0-based 開始（ノード長は distill の s_bp。列の無いトークンも数える）
        if L is not None and int(cum[-1]) != L: n_badlen += 1   # （断片のときは断片の長さ）
        if lst:
            k0, k1, so, eo = tok_ranges(cum, n_, [g[2] - 1 - a0 for g in lst], [g[3] - a0 for g in lst], toks, ori)
            rows_tok.extend(zip([g[0] for g in lst], k0.tolist(), k1.tolist(), so.tolist(), eo.tolist()))
            if syn:
                its = sorted(inst[pid]); its_s = np.array([x[0] for x in its]); its_e = np.array([x[1] for x in its]); its_a = np.array([x[2] for x in its])
                for g, a_, b_ in zip(lst, k0.tolist(), k1.tolist()):
                    sel = np.flatnonzero((its_s < b_) & (its_e > a_))
                    if sel.size: rows_atom.append((g[0], int(its_a[sel].min()), int(its_a[sel].max())))
        if fl is not None:
            k0, k1, so, eo = tok_ranges(cum, n_, fst[fl] - 1 - a0, fen[fl] - a0, toks, ori)
            T[fl, 0] = k0; T[fl, 1] = k1; T[fl, 2] = so; T[fl, 3] = eo; has[fl] = True
    rows_tok.sort(); rows_atom.sort(); del fst, fen
    # 塊を書く（ノードローカル、主キーの順。feature は行を作りながら流す）
    path_c = os.path.join(CHUNK, f"c{idx:05d}.sqlite")
    c = sqlite3.connect(path_c); c.execute("PRAGMA journal_mode=OFF"); c.execute("PRAGMA synchronous=OFF")
    c.executescript(CHUNK_SQL)
    c.executemany("INSERT INTO gene VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?)", grows)
    c.executemany("INSERT INTO gene_tok VALUES (?,?,?,?,?)", rows_tok)
    c.executemany("INSERT INTO gene_atom VALUES (?,?,?)", rows_atom)
    f2p_l = f2p.tolist(); g_l = g_of.tolist(); has_l = has.tolist()
    def frow(r):
        f = r.fid; p_ = f2p_l[f]; g = g_l[f]
        return (f, None if p_ < 0 else p_, acc, r.seqid, r.source, r.type, r.start, r.end, r.score, r.strand, r.phase, r.attrs, rget(r, "ID"), r.parent, None if g < 0 else g, r.lineno)
    c.executemany("INSERT INTO feature VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)", (frow(r) for r in recs))
    hf = np.flatnonzero(has)
    c.executemany("INSERT INTO feature_tok VALUES (?,?,?,?,?)", zip(hf.tolist(), *(T[hf, j].tolist() for j in range(4))))
    c.executemany("INSERT INTO gff_header VALUES (?,?,?)", hdr)
    dvals = {}
    if FMT >= 5:
        # 11-24 format 5: 書き出しの行の塊（gffstore）、attrs から導けない id、CAT の数値の属性、rna・reference の支持のビット
        def cols_of(r): return r.fid, r.lineno, [r.seqid, r.source, r.type, r.start, r.end, r.score, r.strand, r.phase, r.attrs]
        lines = gffstore.export_lines(sorted(recs, key=lambda r: (r.lineno, r.fid)), [(h[1], h[2]) for h in hdr], cols_of)
        c.executemany("INSERT INTO blk(f0, f1, n, l0, l1, txt, fids) VALUES (?,?,?,?,?,?,?)", gffstore.make_blocks(lines, A.gff_zstd_level, A.gff_block_bytes))
        c.executemany("INSERT INTO fid_id VALUES (?,?)", ((r.fid, i) for r in recs if (i := rget(r, "ID")) != gffstore.id_from_attrs(r.attrs)))
        cats = []; sups = []
        for r in recs:
            cv, sp = gffstore.cat_values(r.attrs)
            if cv: cats.append((r.fid,) + cv)
            if sp: sups.append((r.fid, sp))
        c.executemany("INSERT INTO fcat VALUES (?,?,?,?,?,?,?,?,?)", cats); c.executemany("INSERT INTO fsup VALUES (?,?)", sups)
        for k in DICT_COLS: dvals[k] = sorted({getattr(r, k) for r in recs} - {None})
    c.commit(); c.close()
    path_n = ""
    if A.gcol_out:   # gcol の feature 側（fid の順。以前は .genes を作った後に全行を SQL で読み直していた）
        fa = GC.FeatAcc(); Tl = T.tolist()
        for r in recs:
            f = r.fid; p_ = f2p_l[f]; g = g_l[f]
            fa.add(f, None if g < 0 else g, r.type, r.parent, None if p_ < 0 else p_, r.start, r.end, r.phase, r.strand, r.attrs, rget(r, "ID"), Tl[f] if has_l[f] else None)
        path_n = os.path.join(CHUNK, f"c{idx:05d}.npz"); np.savez(path_n, **fa.finish())
    import resource
    MSGS.append(f"  {acc}: 読み・塊 {time.time() - tw:.0f}s、このプロセスの最大 RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6:.1f} GB")
    return dict(idx=idx, key=key, chunk=path_c, npz=path_n, n_fid=fid_next, n_gid=gid, n_cds=n_cds, n_cross=n_cross, n_badlen=n_badlen,
                msgs=MSGS, sec=time.time() - tw, dvals=dvals, acc=acc, n_hdr=len(hdr))


def results_in_order(jobs, W):
    """塊をファイルの順に返す。W > 1 なら W プロセスで先読みする（先に進むのは W + 2 ファイルまで＝塊がノードローカルに溜まりすぎない）"""
    if W <= 1:
        for j in jobs: yield work(j)
        return
    import multiprocessing as mp
    # ★プロセスは最初に W 個だけ作る（maxtasksperchild を付けると Pool の補助スレッドが親から fork し直し、親の import のロックを持ったまま子が止まった）
    with mp.get_context("fork").Pool(W) as pool:
        pend = collections.deque(); i = 0
        while i < len(jobs) and len(pend) < W + 2: pend.append(pool.apply_async(work, (jobs[i],))); i += 1
        while pend:
            r = pend.popleft().get()
            if i < len(jobs): pend.append(pool.apply_async(work, (jobs[i],))); i += 1
            yield r


# ---- 書き手: 新しいファイルに、表を主キーの順に 1 回だけ書く ----
if os.path.exists(tmp): os.remove(tmp)
# 11-24: 索引を張るとき SQLite は表を索引の数だけ読み直す（全ゲノムの feature 95 GB × 4）。Lustre の上だと 20 分かかったので、
#   ノードローカルに空きがあればそこで作って索引を張り、最後に 1 回だけ順に写す
_est = 13 * sum(os.path.getsize(files[k]) for k in order)
_free = shutil.disk_usage(CHUNK).free
DBLOCAL = A.db_local == "yes" or (A.db_local == "auto" and _free >= 1.5 * _est + (20 << 30))
work_db = os.path.join(CHUNK, "out.genes") if DBLOCAL else tmp
log(f".genes を{'ノードローカルで作って写す' if DBLOCAL else ' --out の場所で直接作る'}（見積もり {_est/1e9:.0f} GB、{CHUNK} の空き {_free/1e9:.0f} GB）")
con = sqlite3.connect(work_db); cur = con.cursor()
cur.execute("PRAGMA journal_mode=OFF"); cur.execute("PRAGMA synchronous=OFF"); cur.execute("PRAGMA cache_size=-1048576")   # 1 GiB
try: cur.execute(f"PRAGMA temp_store_directory = '{CHUNK}'")   # 索引の並べ替えの一時ファイル（SQLITE_TMPDIR が効かない版のため）
except sqlite3.Error: pass
cur.executescript("""
CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT);
CREATE TABLE gene(gid INTEGER PRIMARY KEY, pid INTEGER, start INTEGER, end INTEGER, strand TEXT, type TEXT, name TEXT, locus TEXT, product TEXT, pseudo INTEGER, fid INTEGER, orth INTEGER);
CREATE TABLE gene_tok(gid INTEGER PRIMARY KEY, s0 INTEGER, e0 INTEGER, so INTEGER, eo INTEGER);
CREATE TABLE gene_atom(gid INTEGER PRIMARY KEY, a0 INTEGER, a1 INTEGER);
CREATE TABLE junc_gene(jid INTEGER, pid INTEGER, gid INTEGER, cls TEXT, left INTEGER, right INTEGER, mid INTEGER, dist INTEGER);
CREATE TABLE feature_tok(fid INTEGER PRIMARY KEY, s0 INTEGER, e0 INTEGER, so INTEGER, eo INTEGER);
CREATE TABLE gff_header(acc TEXT, lineno INTEGER, line TEXT);
""")
if FMT == 4:
    cur.execute("CREATE TABLE feature(fid INTEGER PRIMARY KEY, pid INTEGER, acc TEXT, seqid TEXT, source TEXT, type TEXT, start INTEGER, end INTEGER, score TEXT, strand TEXT, phase TEXT, attrs TEXT, id TEXT, parent INTEGER, gid INTEGER, lineno INTEGER)")
else:
    # 11-24 format 5: GFF の行（attrs を含む）は gffblk の zstd の塊（gffstore.py）。feature は数値の表 feat を読みやすく戻す VIEW（列の名前は format 4 と同じ。attrs・id・acc は無い）
    #   seqid: sq が NULL ならパスのコンティグ（pcontig）、0 なら NULL、他は fdict の番号。source・type・score・strand・phase も fdict の番号（0 = NULL）
    #   id は attrs の ID= と違う行だけ feat_id に。acc は facc の fid の範囲。CAT の数値の属性は feat_cat（その行の第 9 列から）、sup は rna・reference の支持
    cur.executescript("""
CREATE TABLE feat(fid INTEGER PRIMARY KEY, pid INTEGER, sq INTEGER, src INTEGER, ty INTEGER, start INTEGER, end INTEGER, sc INTEGER, st INTEGER, ph INTEGER, parent INTEGER, gid INTEGER, lineno INTEGER, sup INTEGER);
CREATE TABLE fdict(col TEXT, code INTEGER, val TEXT, PRIMARY KEY(col, code), UNIQUE(col, val)) WITHOUT ROWID;
CREATE TABLE pcontig(pid INTEGER PRIMARY KEY, contig TEXT);
CREATE TABLE facc(a INTEGER PRIMARY KEY, acc TEXT UNIQUE, f0 INTEGER, f1 INTEGER, nfeat INTEGER, b0 INTEGER, b1 INTEGER);
CREATE TABLE gffblk(b INTEGER PRIMARY KEY, a INTEGER, f0 INTEGER, f1 INTEGER, fo INTEGER, n INTEGER, l0 INTEGER, l1 INTEGER, txt BLOB, fids BLOB);
CREATE TABLE feat_id(fid INTEGER PRIMARY KEY, id TEXT);
CREATE TABLE feat_cat(fid INTEGER PRIMARY KEY, frameshift INTEGER, valid_start INTEGER, valid_stop INTEGER, proper_orf INTEGER, paralogy INTEGER, unfiltered_paralogy INTEGER, tsl INTEGER, transcript_score REAL);
CREATE VIEW feature AS SELECT f.fid AS fid, f.pid AS pid,
  CASE WHEN f.sq IS NULL THEN (SELECT contig FROM pcontig p WHERE p.pid = f.pid) WHEN f.sq = 0 THEN NULL ELSE (SELECT val FROM fdict d WHERE d.col = 'seqid' AND d.code = f.sq) END AS seqid,
  (SELECT val FROM fdict d WHERE d.col = 'source' AND d.code = f.src) AS source,
  (SELECT val FROM fdict d WHERE d.col = 'type' AND d.code = f.ty) AS type,
  f.start AS start, f.end AS end,
  (SELECT val FROM fdict d WHERE d.col = 'score' AND d.code = f.sc) AS score,
  (SELECT val FROM fdict d WHERE d.col = 'strand' AND d.code = f.st) AS strand,
  (SELECT val FROM fdict d WHERE d.col = 'phase' AND d.code = f.ph) AS phase,
  f.parent AS parent, f.gid AS gid, f.lineno AS lineno, f.sup AS sup
FROM feat f;
""")
    cur.executemany("INSERT INTO pcontig VALUES (?,?)", sorted((pid, ppart[pid][2]) for pid in annotated if pid in pstart))
DCODE = {k: {} for k in DICT_COLS}   # 列 → 値 → 番号（1 から。0 は NULL）
def dcode(col, v):
    if v is None: return 0
    m = DCODE[col]; c_ = m.get(v)
    if c_ is None:
        c_ = m[v] = len(m) + 1; cur.execute("INSERT INTO fdict VALUES (?,?,?)", (col, c_, v))
    return c_
if A.project:
    # 以前の genes_project.py と同じ ALTER（sqlite_master の sql が同じになる）。gset … 0 = 元の注釈、1 = 注釈の無いパスへの写し、2 = 注釈のあるパスへの写し
    cur.execute("ALTER TABLE gene ADD COLUMN proj INTEGER"); cur.execute("ALTER TABLE gene ADD COLUMN frac REAL"); cur.execute("ALTER TABLE gene ADD COLUMN gset INTEGER")
cur.execute("CREATE TABLE path_gff(pid INTEGER PRIMARY KEY, src TEXT, file TEXT)")
cur.executemany("INSERT INTO path_gff VALUES (?,?,?)", path_gff_rows)
con.commit()   # ATTACH はトランザクションの外で
W = max(1, min(A.threads, len(order)))
# release-2612: 読む子は fork なので、AGE はジョブの全プロセスの仮想メモリを足す（子 1 本 約 15 GB。v2 全ゲノムで 16 本 ≒ 240 GB）。
#   ジョブの仮想メモリの上限（RLIMIT_AS = s_vmem × スロット）の 6 割に収まる本数に抑える。AMIPA_GENES_READERS で直に、AMIPA_GENES_READER_VMEM_GB で 1 本の見積りを変える
_rd = (str(A.readers) if A.readers > 0 else "") or os.environ.get("AMIPA_GENES_READERS")
if _rd:
    W = max(1, min(int(_rd), len(order)))
else:
    import resource
    _lim = resource.getrlimit(resource.RLIMIT_AS)[0]
    _per = float(os.environ.get("AMIPA_GENES_READER_VMEM_GB", "15")) * (1 << 30)
    if _lim not in (resource.RLIM_INFINITY, -1) and _lim > 0:
        _cap = max(1, int(0.6 * _lim / _per))
        if _cap < W:
            log(f"読む子の本数 {W} → {_cap}（仮想メモリの上限 {_lim / (1 << 30):.0f} GB の 6 割 ÷ 1 本 {_per / (1 << 30):.0f} GB）")
            W = _cap
log(f"注釈ファイル {len(order)} を {W} プロセスで読む（塊の置き場 {CHUNK}）")
ref_gid = {}; n_orth = 0; n_orth_miss = 0
foff = 0; goff = 0; n_cds = 0; n_cross = 0; n_badlen = 0
rng = {}             # 鍵 → (gid の最初, 最後, fid の最初, 最後)
pid_key = {pid: k for k, ps in pids_of.items() for pid in ps}
GR = []; GT = []     # gcol の gene 側（gid, pid, strand, proj, orth, pseudo, gset）と gene_tok（gid, s0, e0）
genes_by_pid = collections.defaultdict(list)   # 接合（古い木）のときだけ
gw = GC.GcolWriter(os.path.join(CHUNK, "gcol")) if A.gcol_out else None
cds_par = []
t_parse = 0.0
try:
    for r in results_in_order(list(enumerate(order)), W):
        for m in r["msgs"]: print(m, file=sys.stderr)
        t_parse += r["sec"]
        key = r["key"]; is_ref = key[0].lower() == REF.lower()
        cur.execute("ATTACH DATABASE ? AS c", (r["chunk"],))
        rows = []
        for (lg, pid, s, e, sd, typ, name, locus, prod, pseudo, lf, sg, rk1, rk2) in cur.execute("SELECT * FROM c.gene ORDER BY gid").fetchall():
            g = lg + goff; orth = None
            if sg:
                orth = ref_gid.get(sg) or ref_gid.get(unver(sg))
                if orth: n_orth += 1
                else: n_orth_miss += 1
            for k_ in (rk1, rk2):   # 参照の遺伝子 id → gid（版番号つきと無し。先に出たもの）
                if k_:
                    if ref_gid.get(k_) is None: ref_gid[k_] = g
                    if ref_gid.get(unver(k_)) is None: ref_gid[unver(k_)] = g
            rows.append((g, pid, s, e, sd, typ, name, locus, prod, pseudo, lf + foff, orth) + ((None, None, 0) if A.project else ()))
            if gw: GR.append((g, -1 if pid is None else pid, 1 if sd == "+" else -1 if sd == "-" else 0, -1, -1 if orth is None else orth, 0 if pseudo is None else pseudo, 0 if A.project else -1))
            if syn: genes_by_pid[pid].append((g, pid, s, e))
        if rows: cur.executemany(f"INSERT INTO gene VALUES ({','.join('?' * len(rows[0]))})", rows)
        cur.execute("INSERT INTO main.gene_tok SELECT gid + ?, s0, e0, so, eo FROM c.gene_tok ORDER BY gid", (goff,))
        if gw: GT.extend(cur.execute("SELECT gid + ?, s0, e0 FROM c.gene_tok ORDER BY gid", (goff,)).fetchall())
        cur.execute("INSERT INTO main.gene_atom SELECT gid + ?, a0, a1 FROM c.gene_atom ORDER BY gid", (goff,))
        if FMT == 4:
            cur.execute("INSERT INTO main.feature SELECT fid + ?1, pid, acc, seqid, source, type, start, end, score, strand, phase, attrs, id, parent + ?1, gid + ?2, lineno FROM c.feature ORDER BY fid", (foff, goff))
        else:
            for k_, vs in r["dvals"].items():
                for v in vs: dcode(k_, v)
            dq = {k_: f"coalesce((SELECT code FROM main.fdict WHERE col = '{k_}' AND val = c.{k_}), 0)" for k_ in DICT_COLS}
            cur.execute(f"""INSERT INTO main.feat SELECT c.fid + ?1, c.pid,
                CASE WHEN c.pid IS NOT NULL AND c.seqid = (SELECT contig FROM main.pcontig p WHERE p.pid = c.pid) THEN NULL ELSE {dq['seqid']} END,
                {dq['source']}, {dq['type']}, c.start, c.end, {dq['score']}, {dq['strand']}, {dq['phase']}, c.parent + ?1, c.gid + ?2, c.lineno, s.sup
                FROM c.feature c LEFT JOIN c.fsup s ON s.fid = c.fid ORDER BY c.fid""", (foff, goff))
            cur.execute("INSERT INTO main.feat_id SELECT fid + ?, id FROM c.fid_id ORDER BY fid", (foff,))
            cur.execute("INSERT INTO main.feat_cat SELECT fid + ?, frameshift, valid_start, valid_stop, proper_orf, paralogy, unfiltered_paralogy, tsl, transcript_score FROM c.fcat ORDER BY fid", (foff,))
            bmax = cur.execute("SELECT coalesce(max(b), 0) FROM main.gffblk").fetchone()[0]
            cur.execute("INSERT INTO main.gffblk(a, f0, f1, fo, n, l0, l1, txt, fids) SELECT ?1, f0 + ?2, f1 + ?2, ?2, n, l0, l1, txt, fids FROM c.blk ORDER BY b", (r["idx"] + 1, foff))
            b1 = cur.execute("SELECT coalesce(max(b), 0) FROM main.gffblk").fetchone()[0]
            cur.execute("INSERT INTO main.facc VALUES (?,?,?,?,?,?,?)", (r["idx"] + 1, r["acc"], foff + 1 if r["n_fid"] else None, foff + r["n_fid"] if r["n_fid"] else None, r["n_fid"],
                                                                         bmax + 1 if b1 > bmax else None, b1 if b1 > bmax else None))
        cur.execute("INSERT INTO main.feature_tok SELECT fid + ?, s0, e0, so, eo FROM c.feature_tok ORDER BY fid", (foff,))
        cur.execute("INSERT INTO main.gff_header SELECT acc, lineno, line FROM c.gff_header ORDER BY rowid")
        con.commit(); cur.execute("DETACH DATABASE c"); os.remove(r["chunk"])
        if gw:
            with np.load(r["npz"]) as z: part = {k: z[k] for k in z.files}
            os.remove(r["npz"])
            cds_par.append(part["cds_par"] + foff)   # 親 -1 は使わない（写しの親の確認だけに使う）
            gw.add(GC.shift_part(part, foff, goff))
        rng[key] = (goff + 1, goff + r["n_gid"], foff + 1, foff + r["n_fid"])
        foff += r["n_fid"]; goff += r["n_gid"]; n_cds += r["n_cds"]; n_cross += r["n_cross"]; n_badlen += r["n_badlen"]
    gid = goff; n_feat = foff
    log(f"gene: {gid:,} 行（cds {n_cds:,}）、feature: {n_feat:,} 行（{len(order)} ファイル。読む側の時間の合計 {t_parse:,.0f}s）")
    if n_orth or n_orth_miss: print(f"参照 {REF} の遺伝子に対応づけた（source_gene）遺伝子 {n_orth:,}、参照に無い {n_orth_miss:,}", file=sys.stderr)
    if n_cross: print(f"断片をまたぐ・パスの覆う範囲の外にあるので捨てた GFF の行 {n_cross:,}（clip 版のグラフはコンティグの端を持たない）", file=sys.stderr)
    print(f"長さの検算 NG {n_badlen} パス", file=sys.stderr)
    # ---- 接合 × 遺伝子 ----
    rows_jg = []; cnt = collections.Counter()
    for pid, (path, L) in (paths.items() if syn else []):
        lst = genes_by_pid.get(pid, [])
        if not lst: continue
        starts = np.array([g[2] for g in lst]); ends = np.array([g[3] for g in lst])
        for jid, a2, b2, wrap, typ in syn.execute("SELECT rowid, a2, b2, wrap, type FROM junc WHERE pid=?", (pid,)):
            for off in ((0, L) if wrap else (0,)):
                lo, hi = a2 - NEAR, b2 + NEAR
                cand = np.flatnonzero((ends + off >= lo) & (starts + off <= hi))
                for k in cand:
                    g = lst[k]; ss, ee = g[2] + off, g[3] + off
                    left = max(0, min(ee, a2) - ss + 1); right = max(0, ee - max(ss, b2 + 1) + 1); mid = max(0, min(ee, b2) - max(ss, a2 + 1) + 1)
                    if left >= 1 and right >= 1: cls = "isl" if typ == "abs" else "split"; dist = 0
                    elif (left >= 1) != (right >= 1) and mid >= 1: cls = "end"; dist = 0
                    elif mid >= 1: cls = "inside"; dist = 0
                    else:
                        dist = (a2 + 1 - ee) if ee <= a2 else (ss - b2); cls = "near"
                        if dist > NEAR: continue
                    rows_jg.append((jid, pid, g[0], cls, left, right, mid, dist)); cnt[(typ, cls)] += 1
    cur.executemany("INSERT INTO junc_gene VALUES (?,?,?,?,?,?,?,?)", rows_jg)
    for k, v in [("format", FMT)] + ([("gff_zstd_level", A.gff_zstd_level), ("gff_block_bytes", A.gff_block_bytes)] if FMT >= 5 else []) + [("gff_attrs", A.gff_attrs), ("gff_skip_types", ",".join(sorted(SKIP_TYPES))), ("ref", REF), ("n_orth", n_orth), ("near_bp", NEAR), ("split_bp", 1), ("n_gene", gid), ("n_cds", n_cds), ("n_feature", n_feat), ("n_junc_gene", len(rows_jg)), ("gff_dir", os.path.abspath(G) if G else ""), ("gff_index", os.path.abspath(A.gff_index) if A.gff_index else ""), ("built", time.strftime("%Y-%m-%d %H:%M"))]: cur.execute("INSERT INTO meta VALUES (?,?)", (k, str(v)))
    con.commit()
    if syn: print(f"junc_gene {len(rows_jg):,}: " + ", ".join(f"{t}/{c} {n}" for (t, c), n in sorted(cnt.items())), file=sys.stderr)
    # ---- 写し（--project）: 注釈の無いパスへ参照の遺伝子を。足す行の id は最大より大きいので、表の後ろに付く ----
    if A.project:
        import genes_project
        def range_of(pids):   # 写す元のパスの注釈ファイルの行の範囲（参照のファイルは先頭に来る）
            ks = {pid_key[p] for p in pids if p in pid_key and pid_key[p] in rng}
            if not ks: return None, None
            return (min(rng[k][0] for k in ks), max(rng[k][1] for k in ks)), (min(rng[k][2] for k in ks), max(rng[k][3] for k in ks))
        attrs_fn = gffstore.Store(con).attrs_of if FMT >= 5 else None   # format 5: CDS の attrs は塊から
        R = genes_project.compute(cur, dist, A.ref_key, A.into_annotated, A.min_frac, A.gap, log, range_of, attrs_fn)
        out_g, out_gt, out_f, out_ft, unanch = R["out_g"], R["out_gt"], R["out_f"], R["out_ft"], R["unanch"]
        cur.executemany("INSERT INTO gene(gid, pid, start, end, strand, type, name, locus, product, pseudo, fid, proj, frac, gset) VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?)", out_g)
        cur.executemany("INSERT INTO gene_tok VALUES (?,?,?,?,?)", out_gt)
        if FMT == 4:
            cur.executemany("INSERT INTO feature(fid, pid, type, parent, phase, strand, start, end, gid) VALUES (?,?,?,?,?,?,?,?,?)", out_f)
        else:   # 写しの行は seqid・source・score・lineno が NULL（format 4 と同じ）。sq = 0 は NULL
            cur.executemany("INSERT INTO feat(fid, pid, sq, src, ty, start, end, sc, st, ph, parent, gid) VALUES (?,?,0,0,?,?,?,0,?,?,?,?)",
                            [(f, pi, dcode("type", ty), st, en, dcode("strand", sd), dcode("phase", ph), par, g) for f, pi, ty, par, ph, sd, st, en, g in out_f])
        cur.executemany("INSERT INTO feature_tok VALUES (?,?,?,?,?)", out_ft)
        # 11-17: 写しの点検（genelof_build.py・trav.ts が読む）。unanch … 端を決められなかった CDS の端の数（> 0 なら機能喪失の目安は partial）
        cur.execute("CREATE TABLE gene_qc(gid INTEGER PRIMARY KEY, unanch INT)")
        cur.executemany("INSERT INTO gene_qc VALUES (?,?)", sorted(unanch.items()))
        cur.execute("INSERT OR REPLACE INTO meta VALUES ('projected', ?)", (f"{R['nproj']} genes from pids {R['ref_pids']}, min_frac {A.min_frac}, {time.strftime('%Y-%m-%d %H:%M')}",))
        cur.execute("INSERT OR REPLACE INTO meta VALUES ('gene_sets', ?)", ("annot,proj" if A.into_annotated else "annot",))
        con.commit()
        log(f"端を参照に無いノードまで広げた: 遺伝子の端 {R['next_ext'][0]:,}、子の端 {R['next_ext'][1]:,}")
        log(f"写した遺伝子 {R['nproj']:,}（2 コピー以上の遺伝子×パス {R['ncopy2']:,}）子 {len(out_f):,}")
        if gw:
            pids_ = set(x[0] for x in out_g)
            fa = GC.FeatAcc(pids_)
            for (nfid, pi, typ, par, ph, sd, st, en, ngid), ft in zip(out_f, out_ft):
                fa.add(nfid, ngid, typ, par, pi, st, en, ph, sd, None, None, ft[1:])
            part = fa.finish()
            pp = np.setdiff1d(part.pop("cds_par"), np.concatenate(cds_par) if cds_par else np.zeros(0, np.int64))
            if len(pp): sys.exit(f"[genes] 写しの CDS の親 {len(pp)} 個が元の注釈の CDS の親でない（gcol の t_*・c_* が以前と変わる）: {pp[:5].tolist()}")
            gw.add(part)
            GR.extend((x[0], x[1], 1 if x[4] == "+" else -1 if x[4] == "-" else 0, x[11], -1, 0 if x[9] is None else x[9], x[13]) for x in out_g)
            GT.extend((x[0], x[1], x[2]) for x in out_gt)
            Q = np.array(sorted((k_, 0 if v is None else v) for k_, v in unanch.items()), np.int64).reshape(-1, 2)
    # 二次索引は最後に張る（以前の raw と同じ組）
    t_ix = time.time()
    cur.executescript("CREATE INDEX idx_gene_pid ON gene(pid, start); CREATE INDEX idx_jg_pid ON junc_gene(pid, jid); CREATE INDEX idx_jg_gid ON junc_gene(gid); CREATE INDEX idx_jg_jid ON junc_gene(jid);"
                      + ("CREATE INDEX idx_feat_pid ON feature(pid, start); CREATE INDEX idx_feat_gid ON feature(gid); CREATE INDEX idx_feat_parent ON feature(parent); CREATE INDEX idx_feat_acc ON feature(acc, lineno);" if FMT == 4 else
                         "CREATE INDEX idx_feat_pid ON feat(pid, start); CREATE INDEX idx_feat_gid ON feat(gid); CREATE INDEX idx_feat_parent ON feat(parent);")   # 11-24 format 5: acc は facc の範囲なので索引は要らない
                      + "CREATE INDEX idx_hdr_acc ON gff_header(acc, lineno);")   # jid: 接合カード・接合一覧・genes の接
    con.commit()
    log(f"索引を張った（{time.time() - t_ix:.0f}s）")
    max_fid = int(cur.execute(f"SELECT max(fid) FROM {'feature' if FMT == 4 else 'feat'}").fetchone()[0] or 0); max_gid = int(cur.execute("SELECT max(gid) FROM gene").fetchone()[0] or 0)
    con.close()
    if DBLOCAL:
        t_cp = time.time(); shutil.copyfile(work_db, tmp); os.remove(work_db)
        log(f"ノードローカルから写した（{os.path.getsize(tmp)/1e9:.1f} GB、{time.time() - t_cp:.0f}s）")
    os.replace(tmp, out)
    if gw:
        GR = np.array(GR, np.int64).reshape(-1, 7); GT = np.array(GT, np.int64).reshape(-1, 3)
        if not A.project: Q = np.zeros((0, 2), np.int64)
        gw.add(GC.gene_arrays(GR, GT, Q))
        meta = dict(format=GC.FORMAT, has_proj=bool(A.project), has_orth=True, has_gset=bool(A.project), max_gid=max_gid, max_fid=max_fid,
                    n_gene=int(len(GR)), n_feat=int(gw.n["f_fid"]), built=time.strftime("%Y-%m-%d %H:%M"))
        del GR, GT
        gw.close(A.gcol_out, meta)
        log(f"→ {A.gcol_out}（{os.path.getsize(A.gcol_out) / 1e9:.2f} GB）")
finally:
    shutil.rmtree(CHUNK, ignore_errors=True)
log(f"→ {out} ({os.path.getsize(out)/1e6:.1f} MB)")
