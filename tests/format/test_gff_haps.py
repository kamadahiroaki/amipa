#!/usr/bin/env python3
"""ハプロタイプ別の注釈の対応づけ（gff_sources.py）と genes 段の前半（genes_build.py → genes_project.py）の単体試験。
外部データは要らない。小さな distill（パス 4 本）と GFF を一時ディレクトリに作って走らせる（数秒）。

守るもの:
  ・置き場のファイル名 <sample>.<hap>.<語>.gff3 と <sample>.gff3（全ハプロタイプ用）を見分ける。sample に . を含んでもよい
  ・索引（HPRC の形。タブ区切り・paternal/maternal、カンマ区切り・1/2）を読む。reference の列で絞る。見つからないファイルを報告する
  ・同じコンティグ名が両ハプロタイプにあっても、(sample, hap, seqid) で別々の注釈が付く
  ・参照の遺伝子に source_gene（版番号違い）で orth が付く。注釈のあるパスには写さない、注釈の無いハプロタイプには写す
  ・--gff-attrs compact は子の行から親と同じ属性を落とし、tag は残す
`amipa/tests/run.sh format` から呼ばれる。単体で `python3 test_gff_haps.py` も可。
"""
import json
import os
import sqlite3
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PREP = os.path.join(HERE, "..", "..", "prep", "amipa_prep")
sys.path.insert(0, PREP)
from gff_sources import resolve, source_of, parse_name, norm_hap  # noqa: E402

FAIL = []


def check(cond, label, detail=""):
    print(f"  {'OK  ' if cond else 'NG  '}{label}{('  ' + str(detail)) if detail and not cond else ''}")
    if not cond:
        FAIL.append(label)


def touch(p, text=""):
    with open(p, "w") as fh:
        fh.write(text)


def names():
    print("-- ファイル名と値の解釈")
    S = {"HG00438", "CHM13", "GCF_000148365.1", "GCF_000148365"}
    check(parse_name("HG00438.1.hg38", S) == ("HG00438", 1, ["hg38"]), "HG00438.1.hg38 → ハプロタイプ 1")
    check(parse_name("CHM13.hg38", S) == ("CHM13", None, ["hg38"]), "CHM13.hg38 → 全ハプロタイプ")
    check(parse_name("GCF_000148365.1", S) == ("GCF_000148365.1", None, []), "sample に . を含む（最長一致）")
    check(parse_name("HG01081_pat_hprc", S) is None, "グラフに無い sample は拾わない")
    check([norm_hap(x) for x in ("1", "paternal", "mat", "-", "")] == [1, 1, 2, None, None], "haplotype の値（1・paternal・mat・-・空）")


def resolving(d):
    print("-- 置き場と索引")
    g = os.path.join(d, "dir"); os.makedirs(g)
    for n in ("HG00438.1.hg38.gff3.gz", "HG00438.1.chm13.gff3.gz", "HG00438.2.hg38.gff3.gz", "CHM13.hg38.gff3.gz", "GRCh38.gff3", "notes.txt"):
        touch(os.path.join(g, n))
    S = {"HG00438", "CHM13", "GRCh38", "HG00099"}
    try:
        resolve(g, S); check(False, "同じハプロタイプに 2 つあれば止まる")
    except SystemExit as e:
        check("--gff-index-ref" in str(e), "同じハプロタイプに 2 つあれば止まり、--gff-index-ref を勧める")
    r = resolve(g, S, index_ref="hg38")
    f = {k: os.path.basename(v) for k, v in r["files"].items()}
    check(f == {("HG00438", 1): "HG00438.1.hg38.gff3.gz", ("HG00438", 2): "HG00438.2.hg38.gff3.gz", ("CHM13", None): "CHM13.hg38.gff3.gz", ("GRCh38", None): "GRCh38.gff3"},
          "--gff-index-ref hg38 で 1 つに決まる", f)
    check(source_of(r["files"], "HG00438", "2") == ("HG00438", 2) and source_of(r["files"], "CHM13", "0") == ("CHM13", None)
          and source_of(r["files"], "HG00099", "1") is None, "パスの (sample, hap) → 注釈の鍵")
    # HPRC Year 1 の形（タブ、paternal/maternal、reference の列）。場所は s3:// のまま、ファイルは名前で置き場から探す
    idx = os.path.join(d, "y1.index")
    touch(idx, "sample\thaplotype\treference\tfile_location\n"
               "HG00438\tpaternal\thg38\ts3://human-pangenomics/x/HG00438.1.hg38.gff3.gz\n"
               "HG00438\tpaternal\tchm13\ts3://human-pangenomics/x/HG00438.1.chm13.gff3.gz\n"
               "HG00438\tmaternal\thg38\ts3://human-pangenomics/x/HG00438.2.hg38.gff3.gz\n"
               "HG00099\tmaternal\thg38\ts3://human-pangenomics/x/HG00099.2.hg38.gff3.gz\n"
               "NA99999\tpaternal\thg38\ts3://human-pangenomics/x/NA99999.1.hg38.gff3.gz\n")
    try:
        resolve(g, S, index=idx); check(False, "reference が 2 種類なら止まる")
    except SystemExit as e:
        check("--gff-index-ref" in str(e), "索引に reference が 2 種類あれば --gff-index-ref を求める")
    r = resolve(g, S, index=idx, index_ref="hg38")
    check(os.path.basename(r["files"][("HG00438", 1)]) == "HG00438.1.hg38.gff3.gz", "索引の行をファイル名で置き場から探す")
    check([(s, h) for s, h, _ in r["missing"]] == [("HG00099", 2)], "見つからないファイルを報告する", r["missing"])
    check(any("グラフに無い" in n for n in r["notes"]), "グラフに無い sample の行は数だけ報告する", r["notes"])
    # HPRC release 2 の形（カンマ、1/2、名前に . 区切りの hap が無い）。索引のあるディレクトリから相対で探す
    sub = os.path.join(d, "r2"); os.makedirs(sub)
    touch(os.path.join(sub, "HG00438_pat_hprc_r2_v1.0.1_cat_v1.3.gff3.gz"))
    idx2 = os.path.join(sub, "r2.csv")
    touch(idx2, "sample_id,haplotype,assembly_name,location\nHG00438,1,HG00438_pat,s3://b/HG00438_pat_hprc_r2_v1.0.1_cat_v1.3.gff3.gz\n")
    r = resolve("", S, index=idx2)
    check(r["files"] == {("HG00438", 1): os.path.join(sub, "HG00438_pat_hprc_r2_v1.0.1_cat_v1.3.gff3.gz")}, "release 2 の索引（カンマ・1/2・--gff-dir なし）", r["files"])


def pipeline(d):
    print("-- genes_build.py → genes_project.py（小さな distill）")
    # ノード 1..61、各 1 bp（写しはパスが 50 トークン以上のときだけ）。参照 GRCh38#chrT = 1..60、S1#1#ctgA = 1..60、
    #   S1#2#ctgA = 1..60 の 10 を 61 に置き換え、S2#1#ctgB = 1..60（注釈なし）
    dd = os.path.join(d, "x.db.distill"); os.makedirs(dd)
    paths = ["GRCh38#chrT", "S1#1#ctgA", "S1#2#ctgA", "S2#1#ctgB"]
    base = list(range(1, 61)); toks = [base, base, [61 if x == 10 else x for x in base], base]
    np.save(f"{dd}/p_off.npy", np.cumsum([0] + [len(t) for t in toks]).astype(np.int64))
    np.save(f"{dd}/p_tok.npy", np.array(sum(toks, []), np.int64)); np.save(f"{dd}/p_ori.npy", np.ones(240, np.uint8))
    np.save(f"{dd}/s_id.npy", np.arange(1, 62, dtype=np.int64)); np.save(f"{dd}/s_bp.npy", np.ones(61, np.int64))
    np.save(f"{dd}/id_map.npy", np.arange(1, 62, dtype=np.int64))
    touch(f"{dd}/p_names.txt", "\n".join(paths) + "\n"); touch(f"{dd}/meta.json", json.dumps({"ref_samples": ["GRCh38"]}))
    g = os.path.join(d, "gff"); os.makedirs(g)
    touch(f"{g}/GRCh38.gff3", "##gff-version 3\n"
          "chrT\tHAVANA\tgene\t5\t35\t.\t+\t.\tID=ENSG01.7;gene_id=ENSG01.7;gene_type=protein_coding;gene_name=GENEA\n"
          "chrT\tHAVANA\ttranscript\t5\t35\t.\t+\t.\tID=ENST01.2;Parent=ENSG01.7;gene_name=GENEA;tag=MANE_Select\n"
          "chrT\tHAVANA\texon\t5\t35\t.\t+\t.\tID=exon:ENST01.2:1;Parent=ENST01.2;gene_name=GENEA;tag=MANE_Select\n"
          "chrT\tHAVANA\tCDS\t5\t34\t.\t+\t0\tID=CDS:ENST01.2;Parent=ENST01.2;gene_name=GENEA;tag=MANE_Select\n")
    cat = ("##gff-version 3\n"
           "ctgA\tCAT\tgene\t{s}\t35\t.\t+\t.\tsource_gene=ENSG01.5;gene_biotype=protein_coding;gene_id={h}_G1;ID={h}_G1;Name=GENEA\n"
           "ctgA\tCAT\ttranscript\t{s}\t35\t.\t+\t.\tsource_transcript=ENST01.1;tag=MANE_Select;frameshift=False;gene_id={h}_G1;Parent={h}_G1;ID={h}_T1;Name=GENEA\n"
           "ctgA\tCAT\texon\t{s}\t35\t.\t+\t.\tsource_transcript=ENST01.1;tag=MANE_Select;frameshift=False;gene_id={h}_G1;Parent={h}_T1;ID=exon:{h}_T1:0;Name=GENEA\n"
           "ctgA\tCAT\tintron\t20\t21\t.\t+\t.\tsource_transcript=ENST01.1;Parent={h}_T1;ID=intron:{h}_T1:0\n"
           "ctgA\tCAT\tCDS\t{s}\t34\t.\t+\t0\tsource_transcript=ENST01.1;tag=MANE_Select;frameshift=False;gene_id={h}_G1;Parent={h}_T1;ID=CDS:{h}_T1:0;Name=GENEA\n"
           "ctgZ\tCAT\tgene\t1\t9\t.\t+\t.\tID=other;Name=NOTINGRAPH\n")
    touch(f"{g}/S1.1.hg38.gff3", cat.format(s=5, h="S1.1"))       # ハプロタイプ 1 は名前で
    other = os.path.join(d, "elsewhere"); os.makedirs(other)
    touch(f"{other}/S1.2.hg38.gff3", cat.format(s=7, h="S1.2"))   # ハプロタイプ 2 は索引で（索引のあるディレクトリから相対）
    idx = os.path.join(other, "idx.csv"); touch(idx, "sample_id,haplotype,location\nS1,mat,S1.2.hg38.gff3\n")
    raw = os.path.join(d, "x.genes.raw"); out = os.path.join(d, "x.genes")
    p = subprocess.run([sys.executable, f"{PREP}/genes_build.py", "--distill", dd, "--gff-dir", g, "--gff-index", idx, "--gff-attrs", "compact",
                        "--gff-skip-types", "intron", "--format", "4", "--out", raw], capture_output=True, text=True)   # 2 段（raw → genes_project.py）は format 4 の入力で
    check(p.returncode == 0, "genes_build.py が通る", p.stderr[-1500:])
    if p.returncode: return
    p2 = subprocess.run([sys.executable, f"{PREP}/genes_project.py", raw, dd, out], capture_output=True, text=True)
    check(p2.returncode == 0, "genes_project.py が通る", (p2.stdout + p2.stderr)[-1500:])
    if p2.returncode: return
    c = sqlite3.connect(out)
    gs = c.execute("SELECT pid, start, name, orth, proj FROM gene ORDER BY pid").fetchall()
    ref = [x for x in gs if x[0] == 0]
    check(len(ref) == 1, "参照の遺伝子 1 つ", gs)
    rg = c.execute("SELECT gid FROM gene WHERE pid = 0").fetchone()[0]
    h1 = [x for x in gs if x[0] == 1]; h2 = [x for x in gs if x[0] == 2]; s2 = [x for x in gs if x[0] == 3]
    check(len(h1) == 1 and h1[0][1] == 5 and h1[0][3] == rg and h1[0][4] is None, "S1#1 は自分の注釈（開始 5）、orth が参照の遺伝子（版番号違い）", h1)
    check(len(h2) == 1 and h2[0][1] == 7 and h2[0][3] == rg and h2[0][4] is None, "S1#2 は索引の注釈（同じ ctgA でも開始 7）", h2)
    check(len(s2) == 1 and s2[0][4] == rg and s2[0][3] is None, "注釈の無い S2#1 には参照から写す", s2)
    check(c.execute("SELECT count(*) FROM gene WHERE proj IS NOT NULL AND pid IN (1, 2)").fetchone()[0] == 0, "注釈のあるパスには写さない")
    pg = dict(c.execute("SELECT pid, src FROM path_gff"))
    check(pg == {0: "GRCh38", 1: "S1#1", 2: "S1#2"}, "path_gff（注釈のあるパスと注釈の名前）", pg)
    check(c.execute("SELECT count(*) FROM feature WHERE type = 'intron'").fetchone()[0] == 0, "--gff-skip-types intron")
    check(c.execute("SELECT count(*) FROM feature WHERE seqid = 'ctgZ'").fetchone()[0] == 0, "グラフに無い seqid は読まない")
    ex = c.execute("SELECT attrs FROM feature WHERE acc = 'S1#1' AND type = 'exon'").fetchone()[0]
    check("source_transcript" not in ex and "tag=MANE_Select" in ex and "Parent=S1.1_T1" in ex, "compact: 親と同じ属性を落とし tag・Parent は残す", ex)
    acc = sorted(r[0] for r in c.execute("SELECT DISTINCT acc FROM feature WHERE acc IS NOT NULL"))
    check(acc == ["GRCh38", "S1#1", "S1#2"], "feature.acc は sample / sample#hap", acc)


def main():
    names()
    with tempfile.TemporaryDirectory() as d:
        resolving(d)
        pipeline(d)
    print(f"test_gff_haps: {'NG ' + str(len(FAIL)) if FAIL else 'OK'}")
    sys.exit(1 if FAIL else 0)


if __name__ == "__main__":
    main()
