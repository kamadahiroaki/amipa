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
閾値: 分断・片端は 1 bp（2026-10-08 決定）。near は距離を持ち既定 1,000 bp。"""
import sys, os, re, json, sqlite3, glob, collections, time, argparse
from urllib.parse import unquote
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pathnames import acc_seqid, split_path, resolve_ref_distill
from gff_sources import resolve as gff_resolve, source_of as gff_source_of, source_label, GFF_EXTS   # 11-18: ハプロタイプ別の注釈と索引
# 11-17: パス名の解釈は pathnames に 1 つ（`GRCh38#chr20`・`GCF#1#NZ_…`・4 項目の `HG00438#2#MT#0`・`GRCh38.chr1`・部分範囲 [a-b]）
from textio import open_text
ap = argparse.ArgumentParser(); ap.add_argument("--distill", required=True); ap.add_argument("--gff-dir", default=""); ap.add_argument("--out", required=True)
ap.add_argument("--gfa", default="", help="W 行の開始位置（SeqStart）を読む GFA（distill に p_start.npy が無いとき。既定は distill の meta.json の gfa）"); ap.add_argument("--synteny", default="", help="古い木 <db>.synteny（任意）。あれば gene_atom と junc_gene も作る")
ap.add_argument("--gff-index", default="", help="注釈ファイルの索引（HPRC の配布の索引をそのまま。sample・haplotype・reference・場所の列。gff_sources.py）")
ap.add_argument("--gff-index-ref", default="", help="索引の reference の列（またはファイル名の . 区切りの語）がこれの行だけ使う（例 hg38）")
ap.add_argument("--gff-attrs", choices=["full", "compact"], default="full", help="compact: 親のある行の属性から親と同じ key=value を落とす（GFF の書き出しは元どおりにならない）")
ap.add_argument("--gff-skip-types", default="", help="読まない第 3 列の型（カンマ区切り。例 intron,start_codon,stop_codon）")
ap.add_argument("--ref-key", default="", help="参照の sample（既定は pathnames.resolve_ref の規則）。他の注釈の source_gene をこの注釈の遺伝子に対応づける")
A = ap.parse_args(); G = A.gff_dir; NEAR = 1000
t0 = time.time()
syn = sqlite3.connect(f"file:{A.synteny}?mode=ro", uri=True) if A.synteny else None
dist = A.distill; p_off = np.load(f"{dist}/p_off.npy"); p_tok = np.load(f"{dist}/p_tok.npy", mmap_mode="r")
p_names = open(f"{dist}/p_names.txt").read().splitlines(); pidx = {nm: i for i, nm in enumerate(p_names)}
_sid = np.load(f"{dist}/s_id.npy"); _sbp = np.load(f"{dist}/s_bp.npy"); s_bp = np.zeros(len(_sid), np.int64); s_bp[_sid - 1] = _sbp   # ★ s_bp.npy は S 行のファイル順。s_id（dense id）で並べ直してから s_bp[tok-1]（2026-10-22: ヒトでここが違い、遺伝子のトークン範囲が全部ずれていた）
p_ori = np.load(f"{dist}/p_ori.npy", mmap_mode="r")   # トークンの向き（1=格納向き）
# パスの一覧: pid は distill の順（.trav・.synteny の pid と同じ。ecoli50・chr202122v2 で全数一致を確認）。長さ L は古い木があればその値（検算用）
paths = {pid: (path, int(bp)) for pid, path, bp in syn.execute("SELECT pid, path, bp FROM paths")} if syn else {i: (nm, None) for i, nm in enumerate(p_names)}
out = A.out; tmp = out + ".tmp"
p_iswalk = np.load(f"{dist}/p_iswalk.npy") if os.path.exists(f"{dist}/p_iswalk.npy") else np.zeros(len(p_names), np.uint8)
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
p_start = None   # 注釈のあるパスがあるときだけ作る（下）
if os.path.exists(tmp): os.remove(tmp)
con = sqlite3.connect(tmp); cur = con.cursor()
cur.executescript("""
CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT);
CREATE TABLE gene(gid INTEGER PRIMARY KEY, pid INTEGER, start INTEGER, end INTEGER, strand TEXT, type TEXT, name TEXT, locus TEXT, product TEXT, pseudo INTEGER, fid INTEGER, orth INTEGER);
CREATE TABLE gene_tok(gid INTEGER PRIMARY KEY, s0 INTEGER, e0 INTEGER, so INTEGER, eo INTEGER);
CREATE TABLE gene_atom(gid INTEGER PRIMARY KEY, a0 INTEGER, a1 INTEGER);
CREATE TABLE junc_gene(jid INTEGER, pid INTEGER, gid INTEGER, cls TEXT, left INTEGER, right INTEGER, mid INTEGER, dist INTEGER);
CREATE TABLE feature(fid INTEGER PRIMARY KEY, pid INTEGER, acc TEXT, seqid TEXT, source TEXT, type TEXT, start INTEGER, end INTEGER, score TEXT, strand TEXT, phase TEXT, attrs TEXT, id TEXT, parent INTEGER, gid INTEGER, lineno INTEGER);
CREATE TABLE feature_tok(fid INTEGER PRIMARY KEY, s0 INTEGER, e0 INTEGER, so INTEGER, eo INTEGER);
CREATE TABLE gff_header(acc TEXT, lineno INTEGER, line TEXT);
""")
# ---- GFF: 全行を読む。データ行は 9 列そのまま＋属性の辞書、'#' の行は gff_header へ ----
class Rec:
    __slots__ = ("fid", "lineno", "seqid", "source", "type", "start", "end", "score", "strand", "phase", "attrs", "a", "parent", "gid")
fid_next = 0
SKIP_TYPES = {t.strip() for t in (A.gff_skip_types or "").split(",") if t.strip()}
# --gff-attrs compact でも子の行に残す属性（cds_rules.py・genes_project.py・viewer が CDS の行から読むもの）
KEEP_ATTR = {"ID", "Parent", "Name", "tag", "transcript_type", "transcript_biotype", "pseudo", "partial", "start_range", "end_range", "transl_except", "transl_table", "product"}
_GTF_ATTR = re.compile(r'\s*([^\s"]+)\s+"([^"]*)"\s*;?')
def _attrs(raw):
    """第 9 列 → 属性の辞書。GFF3（key=value;）はそのまま、GTF（key "value";）は ID/Parent/Name を補う（11-17）"""
    if '"' in raw and "=" not in raw.split('"', 1)[0]:
        a = dict(_GTF_ATTR.findall(raw)); return a, True
    d = dict(kv.split("=", 1) for kv in raw.split(";") if "=" in kv)
    # 11-20: GFF3 の値は %XX で符号化される（EVM の Name=EVM%20prediction%20…）。画面に出す値は戻す。ID・Parent は照合に使うので符号のまま（両方同じ書き方なので合う）
    for k, v in d.items():
        if "%" in v and k not in ("ID", "Parent", "Derives_from"): d[k] = unquote(v)
    return d, False
def _synth_gtf_genes(recs, feats):
    """GTF に gene 行が無い gene_id（UCSC の ncbiRefSeq/refGene/ensGene.gtf は transcript・exon・CDS だけ）に gene 行を補う（11-18）。
    同じ seqid・gene_id・向きの転写産物を重なりでまとめ、まとまりごとに 1 つの gene（2 つ目以降の ID は gene_id#2…）。
    転写産物の行が無ければ transcript_id ごとの範囲を転写産物とみなす。補った行の lineno はまとまりの最初の行と同じ"""
    gtf_ids = {r.a.get("gene_id") for r in recs if "gene_id" in r.a and r.type != "gene"}
    have = {r.a.get("gene_id") for r in recs if r.type == "gene"}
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
        pa = r.a.get("Parent")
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
    print(f"別名の表 {f}: グラフのコンティグに読み替える名前 {len(m):,}", file=sys.stderr)
    return m
def load_gff(key):
    """注釈ファイル 1 つ（鍵 key = (sample, hap)）を流し読みし、グラフにある seqid の行だけ Rec にする。'#' の行は gff_header へ"""
    global fid_next
    f = files[key]; acc = source_label(key); recs = []; feats = collections.defaultdict(list); hdr = []
    want = want_seqids.get(key, set()); n_skip = 0; n_type = 0; alias = load_alias(key[0], want); n_alias = 0
    with open_text(f) as fh:
        for ln, line in enumerate(fh, 1):
            if line[:1] != "#" and (sq0 := line.split("\t", 1)[0]) not in want and sq0 not in alias:   # グラフのパスに無い seqid（11-17）。行全体を割る前に捨てる
                if line.strip(): n_skip += 1
                continue
            line = line.rstrip("\n")
            if not line.strip(): continue
            if line.startswith("##FASTA"): break                 # GFF3 の末尾の配列（SGD など）は注釈でない
            if line.startswith("#"): hdr.append((acc, ln, line)); continue
            p = line.split("\t")
            if len(p) < 9: hdr.append((acc, ln, line)); continue   # 9 列に満たない行も捨てずに header 側へ（再現のため）
            if p[2] in SKIP_TYPES: n_type += 1; continue
            if p[0] not in want: p[0] = alias[p[0]]; n_alias += 1   # 別名の表で読み替える（11-18。feature.seqid も読み替えた名前）
            r = Rec(); fid_next += 1; r.fid = fid_next; r.lineno = ln
            r.seqid, r.source, r.type, r.start, r.end, r.score, r.strand, r.phase, r.attrs = p[0], p[1], p[2], int(p[3]), int(p[4]), p[5], p[6], p[7], "\t".join(p[8:])
            r.a, gtf = _attrs(r.attrs); r.parent = None; r.gid = None
            if gtf:   # GTF: gene 行 → ID=gene_id、transcript 行 → ID=transcript_id・Parent=gene_id、その他 → Parent=transcript_id（無ければ gene_id）
                gi, ti = r.a.get("gene_id"), r.a.get("transcript_id")
                if r.type == "gene" and gi: r.a["ID"] = gi
                elif r.type in ("transcript", "mRNA") and ti: r.a["ID"] = ti; r.a["Parent"] = gi or ""
                elif ti or gi: r.a["Parent"] = ti or gi
                if "gene_name" in r.a and r.type == "gene": r.a.setdefault("Name", r.a["gene_name"])
                if "gene_type" not in r.a and "gene_biotype" in r.a: r.a["gene_type"] = r.a["gene_biotype"]
            recs.append(r); feats[r.seqid].append(r)
    n_syn = _synth_gtf_genes(recs, feats)
    if n_syn: print(f"GTF {f}: gene 行が無い gene_id {n_syn:,} 個は、転写産物の範囲から gene を補った", file=sys.stderr)
    id2 = {r.a["ID"]: r for r in recs if "ID" in r.a}
    for r in recs:
        pa = r.a.get("Parent"); q = id2.get(pa.split(",")[0]) if pa else None
        r.parent = q.fid if q else None
    cmp_ = _compact(recs, id2) if A.gff_attrs == "compact" else None
    print(f"GFF {f}（{acc}）: 行 {len(recs):,}{f'（うち別名の表で seqid を読み替えた行 {n_alias:,}）' if n_alias else ''}（グラフのパスに無い seqid の行 {n_skip:,}"
          + (f"、--gff-skip-types の行 {n_type:,}" if n_type else "") + " は読み飛ばした"
          + (f"。属性 {cmp_[0]/1e6:.1f} → {cmp_[1]/1e6:.1f} MB" if cmp_ and cmp_[0] else "")
          + f"。使う seqid {sorted(want)[:6]}{' …' if len(want) > 6 else ''}）", file=sys.stderr)
    if not recs:
        print(f"  ★{f} にグラフの seqid（{sorted(want)[:6]}）の行が 1 行も無い。GFF の seqid（第 1 列）とパス名のコンティグが一致しているか確認する"
              f"（名前の体系が違うだけなら {G}/{key[0]}.chromAlias.txt に別名の表を置くと読み替える）", file=sys.stderr)
    cur.executemany("INSERT INTO gff_header VALUES (?,?,?)", hdr)
    return recs, feats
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
def unver(x): return re.sub(r"\.\d+$", "", x) if x else x
ref_gid = {}; n_orth = 0; n_orth_miss = 0
gid = 0; genes_by_pid = {}; n_cds = 0; n_cross = 0; n_feat = 0
rows_tok = []; rows_atom = []; rows_ftok = []; n_badlen = 0
inst = collections.defaultdict(list)
if syn:
    for pid, atom, s0, e0 in syn.execute("SELECT pid, atom, s0, e0 FROM inst"): inst[pid].append((s0, e0, atom))
def tok_range(cum, n_, s, e, toks=None, ori=None):
    """コンティグ bp [s, e)（0-based 半開）→ トークン範囲 [k0, k1) と、開始塩基の k0 内オフセット・終了塩基の k1-1 内オフセット（ノードの格納向き）"""
    k0 = int(np.searchsorted(cum, s, side="right") - 1); k1 = int(np.searchsorted(cum, e, side="left"))
    k0 = max(0, min(k0, n_ - 1)); k1 = max(k0 + 1, min(k1, n_))
    so = int(s - cum[k0]); eo = int((e - 1) - cum[k1 - 1])
    if toks is not None:
        L0 = int(s_bp[toks[k0] - 1]); L1 = int(s_bp[toks[k1 - 1] - 1]); so = max(0, min(L0 - 1, so)); eo = max(0, min(L1 - 1, eo))
        if not ori[k0]: so = L0 - 1 - so
        if not ori[k1 - 1]: eo = L1 - 1 - eo
    return k0, k1, so, eo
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
cur.execute("CREATE TABLE path_gff(pid INTEGER PRIMARY KEY, src TEXT, file TEXT)")
cur.executemany("INSERT INTO path_gff VALUES (?,?,?)", [(pid, source_label(src_of[pid]), os.path.basename(files[src_of[pid]])) for pid in annotated if pid in pstart])
# ---- 注釈ファイルごとに: 読む → gene → feature → トークン範囲 → 捨てる（11-18: 全部を載せると HPRC 89 本で数十 GB） ----
for key in order:
    recs, feats_all = load_gff(key); acc = source_label(key); is_ref = key[0].lower() == REF.lower()
    fid2gid = {}; fid2pid = {}; feat_by_pid = collections.defaultdict(list)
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
        for r in feats: fid2pid[r.fid] = pid
        cds = collections.defaultdict(list); rows = []
        byid = {r.a["ID"]: r for r in feats if "ID" in r.a}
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
            t = r.type; a = r.a; s, e, st_ = r.start, r.end, r.strand
            if t not in KEEP: continue
            if t == "gene":
                bt = a.get("gene_biotype", "") or a.get("gene_type", ""); cl = cds.get(a.get("ID", ""), [])
                if "pseudogene" in bt.lower() and a.get("pseudo") != "true": a = dict(a, pseudo="true")   # GENCODE: 擬似は gene_type で分かる
                if cl: s, e = min(c[0] for c in cl), max(c[1] for c in cl)
                typ = "cds" if cl else (bt or "gene")
                if cl and not a.get("product"): a = dict(a, product=next((c[2] for c in cl if c[2]), ""))   # 産物は CDS 側に付く（RefSeq GFF）
                if cl and any(c[3] for c in cl): a = dict(a, pseudo="true")
            else: typ = t
            orth = None
            if t in ("gene", "pseudogene") and not is_ref:
                sg = a.get("source_gene")
                if sg:
                    orth = ref_gid.get(sg) or ref_gid.get(unver(sg))
                    if orth: n_orth += 1
                    else: n_orth_miss += 1
            rows.append([pid, s, e, st_, typ, a.get("Name") or a.get("gene_name") or a.get("gene") or a.get("locus_tag") or a.get("ID", ""), a.get("locus_tag", "") or a.get("gene_id", ""), a.get("product", "") or a.get("description", ""), 1 if (t == "pseudogene" or a.get("pseudo") == "true") else 0, r.fid, orth,
                         (a.get("gene_id"), a.get("ID")) if (is_ref and t in ("gene", "pseudogene")) else None])
        rows.sort(key=lambda r: (r[1], r[2]))
        lst = []
        for r in rows:
            gid += 1; lst.append((gid,) + tuple(r[:11])); n_cds += (r[4] == "cds"); fid2gid[r[9]] = gid
            if r[11]:   # 参照の遺伝子 id → gid（版番号つきと無し。先に出たもの）
                for k_ in r[11]:
                    if k_:
                        if ref_gid.get(k_) is None: ref_gid[k_] = gid
                        if ref_gid.get(unver(k_)) is None: ref_gid[unver(k_)] = gid
        genes_by_pid[pid] = lst
        cur.executemany("INSERT INTO gene VALUES (?,?,?,?,?,?,?,?,?,?,?,?)", lst)
    # feature: このファイルの全データ行。gid は自分か祖先の gene 行
    byfid = {r.fid: r for r in recs}; rows_f = []
    for r in recs:
        q = r; g = None; hops = 0
        while q is not None and hops < 8:
            g = fid2gid.get(q.fid)
            if g is not None: break
            q = byfid.get(q.parent) if q.parent is not None else None; hops += 1
        pid = fid2pid.get(r.fid)
        rows_f.append((r.fid, pid, acc, r.seqid, r.source, r.type, r.start, r.end, r.score, r.strand, r.phase, r.attrs, r.a.get("ID"), r.parent, g, r.lineno))
        if pid is not None: feat_by_pid[pid].append((r.fid, r.start, r.end))
    cur.executemany("INSERT INTO feature VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)", rows_f); n_feat += len(rows_f)
    del recs, feats_all, byfid, rows_f, fid2gid, fid2pid
    # トークン範囲と原子（gene と feature の両方）
    for pid in pids_of[key]:
        path, L = paths[pid]
        i = dpid(pid, path); lst = genes_by_pid.get(pid, []); fl = feat_by_pid.get(pid, []); a0 = pstart.get(pid, 0)
        if i is None or not (lst or fl): continue
        off = int(p_off[i]); n_ = int(p_off[i + 1] - p_off[i]) if i + 1 < len(p_off) else int(len(p_tok) - off)
        toks = np.asarray(p_tok[off:off + n_], dtype=np.int64); bp = s_bp[toks - 1]; ori = np.asarray(p_ori[off:off + n_])
        cum = np.concatenate(([0], np.cumsum(bp)))                      # cum[k] = トークン k の 0-based 開始（ノード長は distill の s_bp。列の無いトークンも数える）
        if L is not None and int(cum[-1]) != L: n_badlen += 1   # （断片のときは断片の長さ）
        its = sorted(inst[pid]); its_s = np.array([x[0] for x in its]); its_e = np.array([x[1] for x in its]); its_a = np.array([x[2] for x in its])
        for g in lst:
            k0, k1, so, eo = tok_range(cum, n_, g[2] - 1 - a0, g[3] - a0, toks, ori)
            rows_tok.append((g[0], k0, k1, so, eo))
            sel = np.flatnonzero((its_s < k1) & (its_e > k0))
            if sel.size: rows_atom.append((g[0], int(its_a[sel].min()), int(its_a[sel].max())))
        for fid, s, e in fl:
            k0, k1, so, eo = tok_range(cum, n_, s - 1 - a0, e - a0, toks, ori); rows_ftok.append((fid, k0, k1, so, eo))
        if not syn: genes_by_pid[pid] = None   # 接合（古い木）が無ければ遺伝子の一覧は要らない
    cur.executemany("INSERT INTO gene_tok VALUES (?,?,?,?,?)", rows_tok); cur.executemany("INSERT INTO gene_atom VALUES (?,?,?)", rows_atom)
    cur.executemany("INSERT INTO feature_tok VALUES (?,?,?,?,?)", rows_ftok)
    rows_tok = []; rows_atom = []; rows_ftok = []
print(f"gene: {gid:,} 行（cds {n_cds:,}）、feature: {n_feat:,} 行（{len(order)} ファイル）, {time.time()-t0:.1f}s", file=sys.stderr)
if n_orth or n_orth_miss: print(f"参照 {REF} の遺伝子に対応づけた（source_gene）遺伝子 {n_orth:,}、参照に無い {n_orth_miss:,}", file=sys.stderr)
if n_cross: print(f"断片をまたぐ・パスの覆う範囲の外にあるので捨てた GFF の行 {n_cross:,}（clip 版のグラフはコンティグの端を持たない）", file=sys.stderr)
print(f"長さの検算 NG {n_badlen} パス, {time.time()-t0:.1f}s", file=sys.stderr)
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
cur.executescript("CREATE INDEX idx_gene_pid ON gene(pid, start); CREATE INDEX idx_jg_pid ON junc_gene(pid, jid); CREATE INDEX idx_jg_gid ON junc_gene(gid); CREATE INDEX idx_jg_jid ON junc_gene(jid);"
                  "CREATE INDEX idx_feat_pid ON feature(pid, start); CREATE INDEX idx_feat_gid ON feature(gid); CREATE INDEX idx_feat_parent ON feature(parent); CREATE INDEX idx_feat_acc ON feature(acc, lineno); CREATE INDEX idx_hdr_acc ON gff_header(acc, lineno);")   # jid: 接合カード・接合一覧・genes の接
for k, v in [("format", 4), ("gff_attrs", A.gff_attrs), ("gff_skip_types", ",".join(sorted(SKIP_TYPES))), ("ref", REF), ("n_orth", n_orth), ("near_bp", NEAR), ("split_bp", 1), ("n_gene", gid), ("n_cds", n_cds), ("n_feature", n_feat), ("n_junc_gene", len(rows_jg)), ("gff_dir", os.path.abspath(G) if G else ""), ("gff_index", os.path.abspath(A.gff_index) if A.gff_index else ""), ("built", time.strftime("%Y-%m-%d %H:%M"))]: cur.execute("INSERT INTO meta VALUES (?,?)", (k, str(v)))
con.commit(); con.close(); os.replace(tmp, out)
print(f"junc_gene {len(rows_jg):,}: " + ", ".join(f"{t}/{c} {n}" for (t, c), n in sorted(cnt.items())), file=sys.stderr)
print(f"→ {out} ({os.path.getsize(out)/1e6:.1f} MB), {time.time()-t0:.1f}s", file=sys.stderr)
