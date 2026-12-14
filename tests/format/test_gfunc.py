#!/usr/bin/env python3
"""遺伝子の正式名と機能の分類（prep gene_func.py、<db>.gfunc）の単体試験。合成のデータで 1 秒ほど。

守るもの:
  ・突き合わせの順（GFF の GeneID → HGNC → 外部 id（版番号を除く）→ locus_tag → 記号 → 別名）と、一意でない記号・別名は使わないこと
  ・GFF3（k=v）と GTF（k "v"）の属性の両方を読む
  ・分類は GO の祖先（is_a・part_of・regulates）をたどり、表示の分類（cat）は嗅覚受容体を優先し、ほかは当たる項の多い分類（同数なら表の上）。NOT の注釈は使わない。
    GO の注釈があっても表に当たらなければ Other、GO が無ければ NULL
  ・名前の鍵（小文字・locus は版番号なしも）。違う遺伝子に当たる鍵は入れない
  ・参照の注釈でない行（proj・orth のある写し）は数えない

`amipa/tests/run.sh format` から呼ばれる。
"""
import gzip, json, os, sqlite3, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.join(HERE, "..", "..", "prep", "amipa_prep")

FAIL = []
def check(cond, label, detail=""):
    print(f"  {'OK  ' if cond else 'NG  '}{label}{('  ' + str(detail)) if detail and not cond else ''}")
    if not cond: FAIL.append(label)


OBO = """format-version: 1.2
data-version: releases/test

[Term]
id: GO:0008150
name: biological_process

[Term]
id: GO:0003674
name: molecular_function

[Term]
id: GO:0003824
name: catalytic activity
is_a: GO:0003674

[Term]
id: GO:0016301
name: kinase activity
is_a: GO:0003824

[Term]
id: GO:0060089
name: molecular transducer activity
is_a: GO:0003674

[Term]
id: GO:0004984
name: olfactory receptor activity
is_a: GO:0060089

[Term]
id: GO:0002376
name: immune system process
is_a: GO:0008150

[Term]
id: GO:0042110
name: T cell activation
is_a: GO:0008150
relationship: part_of GO:0002376

[Term]
id: GO:0050776
name: regulation of immune response
is_a: GO:0008150
relationship: regulates GO:0002376

[Term]
id: GO:0005488
name: binding
is_a: GO:0003674

[Term]
id: GO:0099999
name: old term
is_obsolete: true
"""

GENE_INFO = [
    # tax GeneID Symbol LocusTag Synonyms dbXrefs chr map desc type sym_auth full_auth ...
    ("9606", "101", "KIN1", "-", "-", "HGNC:HGNC:11|Ensembl:ENSG00000000011", "1", "-", "kinase one desc", "protein-coding", "KIN1", "kinase one", "O", "-", "20260101", "-"),
    ("9606", "102", "OR1A1", "-", "-", "HGNC:HGNC:12|Ensembl:ENSG00000000012", "17", "-", "olfactory receptor 1A1", "protein-coding", "OR1A1", "-", "O", "-", "20260101", "-"),
    ("9606", "103", "IMM1", "-", "OLDIMM", "Ensembl:ENSG00000000013", "1", "-", "immune one", "protein-coding", "-", "-", "-", "-", "20260101", "-"),
    ("9606", "104", "LT1", "b0001", "-", "-", "1", "-", "locus tag one", "protein-coding", "-", "-", "-", "-", "20260101", "-"),
    ("9606", "105", "SYMONLY", "-", "-", "-", "1", "-", "symbol only", "protein-coding", "-", "-", "-", "-", "20260101", "-"),
    ("9606", "106", "BIND1", "-", "SHARED", "-", "1", "-", "binder", "protein-coding", "-", "-", "-", "-", "20260101", "-"),
    ("9606", "107", "BIND2", "-", "SHARED", "-", "1", "-", "binder two", "protein-coding", "-", "-", "-", "-", "20260101", "-"),
    ("9606", "108", "NOGO", "-", "-", "-", "1", "-", "no GO", "protein-coding", "-", "-", "-", "-", "20260101", "-"),
    ("9606", "109", "DUP", "-", "-", "-", "1", "-", "dup a", "protein-coding", "-", "-", "-", "-", "20260101", "-"),
    ("9606", "110", "DUP", "-", "-", "-", "1", "-", "dup b", "protein-coding", "-", "-", "-", "-", "20260101", "-"),
    ("9606", "111", "GENEIDHIT", "-", "-", "-", "1", "-", "by GeneID", "protein-coding", "-", "-", "-", "-", "20260101", "-"),
    ("10090", "201", "KIN1", "-", "-", "-", "1", "-", "mouse", "protein-coding", "-", "-", "-", "-", "20260101", "-"),
]
GENE2GO = [
    ("9606", "101", "GO:0016301", "IDA", "enables", "kinase activity", "-", "Function"),
    ("9606", "101", "GO:0042110", "IDA", "involved_in", "T cell activation", "-", "Process"),    # 免疫（part_of）と酵素 → 表の上の Immune
    ("9606", "102", "GO:0004984", "IEA", "enables", "olfactory receptor activity", "-", "Function"),  # 嗅覚（シグナルより上）
    ("9606", "103", "GO:0050776", "IEA", "involved_in", "regulation of immune response", "-", "Process"),  # regulates → 免疫
    ("9606", "103", "GO:0016301", "IEA", "NOT|enables", "kinase activity", "-", "Function"),     # NOT は使わない
    ("9606", "104", "GO:0005488", "IEA", "enables", "binding", "-", "Function"),                 # 表に当たらない → Other
    ("9606", "105", "GO:0016301", "IEA", "enables", "kinase activity", "-", "Function"),
    ("9606", "105", "GO:0003824", "IEA", "enables", "catalytic activity", "-", "Function"),
    ("9606", "105", "GO:0042110", "IEA", "involved_in", "T cell activation", "-", "Process"),   # 酵素 2 項・免疫 1 項 → 多い方の Enzyme
    ("10090", "201", "GO:0004984", "IEA", "enables", "x", "-", "Function"),                      # 別の生物
]


def main():
    td = tempfile.mkdtemp(prefix="gfunc-")
    gi = os.path.join(td, "gene_info.gz"); g2 = os.path.join(td, "gene2go.gz"); ob = os.path.join(td, "go.obo")
    with gzip.open(gi, "wt") as f:
        f.write("#tax_id\tGeneID\tSymbol\tLocusTag\tSynonyms\tdbXrefs\tchromosome\tmap_location\tdescription\ttype_of_gene\tSymbol_from_nomenclature_authority\tFull_name_from_nomenclature_authority\tNomenclature_status\tOther_designations\tModification_date\tFeature_type\n")
        for r in GENE_INFO: f.write("\t".join(r) + "\n")
    with gzip.open(g2, "wt") as f:
        f.write("#tax_id\tGeneID\tGO_ID\tEvidence\tQualifier\tGO_term\tPubMed\tCategory\n")
        for r in GENE2GO: f.write("\t".join(r) + "\n")
    open(ob, "w").write(OBO)
    # .genes（format 4 相当: gene と feature の表）
    gp = os.path.join(td, "x.db.genes"); c = sqlite3.connect(gp)
    c.execute("CREATE TABLE gene(gid INTEGER PRIMARY KEY, pid, start, \"end\", strand, type, name, locus, product, pseudo, fid, orth, proj, frac, gset)")
    c.execute("CREATE TABLE feature(fid INTEGER PRIMARY KEY, attrs TEXT)")
    G = [  # gid, name, locus, type, attrs, proj
        (1, "KIN1", "ENSG00000000011.5", "cds", "ID=ENSG00000000011.5;gene_id=ENSG00000000011.5;gene_name=KIN1;hgnc_id=HGNC:11", None),
        (2, "OR1A1", "ENSG00000000012.1", "cds", "ID=ENSG00000000012.1;gene_id=ENSG00000000012.1;gene_name=OR1A1", None),          # xref（版番号を除く）
        (3, "IMM1", "IMM1", "cds", 'gene_id "IMM1"; gene_name "IMM1";', None),                                                    # GTF・記号
        (4, "thrL", "b0001", "cds", "ID=gene-b0001;locus_tag=b0001;gene=thrL", None),                                             # locus_tag
        (5, "OLDIMM", "OLDIMM", "lncRNA", 'gene_id "OLDIMM"; gene_name "OLDIMM";', None),                                         # 別名（一意）→ IMM1
        (6, "SHARED", "SHARED", "cds", "ID=SHARED;Name=SHARED", None),                                                            # 別名が 2 つ → 当てない
        (7, "DUP", "DUP", "cds", "ID=DUP;Name=DUP", None),                                                                        # 記号が 2 つ → 当てない
        (8, "NOGO", "NOGO", "cds", "ID=NOGO;Name=NOGO", None),
        (9, "whatever", "gene-xyz", "cds", "ID=gene-xyz;Name=whatever;Dbxref=GeneID:111,HGNC:HGNC:12", None),                     # GeneID が先
        (10, "KIN1", "ENSG00000000011.5", "cds", "ID=x;gene_id=ENSG00000000011.5", 1),                                            # 写し → 数えない
        (11, "NOVEL1", "NOVEL1", "unknown_likely_coding", "ID=NOVEL1", None),
        (12, "SYMONLY", "SYMONLY", "cds", "ID=SYMONLY;Name=SYMONLY", None),
    ]
    for gid, name, locus, typ, at, proj in G:
        c.execute("INSERT INTO gene VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)", (gid, 1, 1, 10, "+", typ, name, locus, "", 0, gid, None, proj, None, None))
        c.execute("INSERT INTO feature VALUES (?,?)", (gid, at))
    c.commit(); c.close()
    out = os.path.join(td, "x.db.gfunc")
    r = subprocess.run([sys.executable, os.path.join(PKG, "gene_func.py"), "--genes", gp, "--out", out, "--taxon", "9606", "--gene-info", gi, "--gene2go", g2, "--go-obo", ob],
                       capture_output=True, text=True)
    check(r.returncode == 0, "gene_func.py が終わる", r.stderr[-800:])
    if r.returncode != 0: return
    d = sqlite3.connect(out)
    meta = dict(d.execute("SELECT key, value FROM meta"))
    cats = [x["key"] for x in json.loads(meta["categories"])]
    st = json.loads(meta["stats"])
    check(meta["format"] == "gfunc-1" and meta["taxon"] == "9606", "meta の format・taxon")
    check(st["genes"] == 11 and st["matched"] == 8, "参照の注釈 11（写しを除く）・一致 8", st)
    check(st["by"] == {"GeneID": 1, "HGNC": 1, "xref": 1, "locus_tag": 1, "symbol": 3, "synonym": 1}, "方法ごとの数", st["by"])
    key = lambda k: d.execute("SELECT geneid FROM gname WHERE key=?", (k,)).fetchone()  # noqa: E731
    check(key("kin1") == (101,) and key("ensg00000000011") == (101,) and key("ensg00000000011.5") == (101,), "名前・locus（版つき・なし）の鍵 → 101")
    check(key("or1a1") == (102,), "xref（版番号を除く）→ 102")
    check(key("imm1") == (103,) and key("oldimm") == (103,), "GTF の記号・一意の別名 → 103")
    check(key("thrl") == (104,) and key("b0001") == (104,), "locus_tag → 104")
    check(key("shared") is None and key("dup") is None, "一意でない別名・記号は当てない")
    check(key("whatever") == (111,), "GFF の GeneID が HGNC より先")
    check(key("novel1") is None, "当たらない遺伝子は鍵なし")
    info = {r[0]: r[1:] for r in d.execute("SELECT geneid, symbol, full_name, cat, cats FROM info")}
    ci = {k: i for i, k in enumerate(cats)}
    check(info[101][1] == "kinase one", "正式名は Full_name_from_nomenclature_authority", info[101])
    check(info[102][1] == "olfactory receptor 1A1", "正式名が無ければ description", info[102])
    check(info[101][2] == ci["immune"] and info[101][3] & (1 << ci["enzyme"]), "免疫（part_of）と酵素の両方 → 表示は Immune", info[101])
    check(info[102][2] == ci["olfactory"] and info[102][3] & (1 << ci["signaling"]), "嗅覚受容体（Signaling より上）", info[102])
    check(info[103][2] == ci["immune"] and not info[103][3] & (1 << ci["enzyme"]), "regulates をたどる・NOT は使わない", info[103])
    check(info[105][2] == ci["enzyme"] and info[105][3] & (1 << ci["immune"]), "表示の分類は当たる項の多い方（同数なら表の上）", info[105])
    check(info[104][2] == ci["other"], "表に当たらない GO → Other", info[104])
    check(111 in info and info[111][2] is None, "GO の無い遺伝子は cat が NULL", info.get(111))
    d.close()


if __name__ == "__main__":
    print("gfunc（遺伝子の正式名と機能の分類）")
    main()
    if FAIL: print(f"NG {len(FAIL)}"); sys.exit(1)
    print("OK")
