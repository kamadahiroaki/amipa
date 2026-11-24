#!/usr/bin/env python3
"""genes 段の並列の経路（genes_build.py --project --threads N --gcol-out）の単体試験（11-24）。外部データは要らない（数秒）。

守るもの:
  ・注釈ファイルを複数のプロセスで読んでも、1 プロセスで読んでも、以前の 2 段（genes_build.py → genes.raw → genes_project.py --gcol-out）と
    .genes の全表（rowid の順の全行、sqlite_master）と gcol の全配列が同じ（meta の built と日時は除く）
  ・orth（source_gene → 参照の gid）がファイルをまたいで付く、注釈の無いパスへの写し、--into-annotated、GTF の gene の補い、
    --gff-skip-types の前ふるい（9 列に満たない行は header 側）、--gff-attrs compact
  ・gcol を書き手でつないだもの（GcolWriter）と、.genes から SQL で作ったもの（gcol.build）が同じ
`amipa/tests/run.sh format` から呼ばれる。単体で `python3 test_genes_parallel.py` も可。
"""
import json
import os
import re
import sqlite3
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PREP = os.path.join(HERE, "..", "..", "prep", "amipa_prep")
sys.path.insert(0, PREP)
import gcol  # noqa: E402

FAIL = []


def check(cond, label, detail=""):
    print(f"  {'OK  ' if cond else 'NG  '}{label}{('  ' + str(detail)) if detail and not cond else ''}")
    if not cond:
        FAIL.append(label)


def touch(p, text=""):
    with open(p, "w") as fh:
        fh.write(text)


def make_inputs(d):
    """パス 9 本（各 60 トークン、1 bp のノード）。参照 GRCh38#chrT、ハプロタイプ別の CAT 風 GFF 6 本、GTF 1 本、注釈の無いパス 1 本"""
    dd = os.path.join(d, "x.db.distill"); os.makedirs(dd)
    base = list(range(1, 61))
    paths = [("GRCh38#chrT", base), ("S1#1#ctgA", base), ("S1#2#ctgA", [61 if x == 10 else x for x in base]),
             ("S2#1#ctgB", base), ("S3#1#ctgC", base[::-1]), ("S3#2#ctgC", [62 if x == 30 else x for x in base]),
             ("S4#1#ctgD", base), ("S5#1#ctgE", [61 if x == 40 else x for x in base]), ("S6#1#ctgF", base)]
    ori = [0 if nm.startswith("S3#1") else 1 for nm, t in paths for _ in t]
    np.save(f"{dd}/p_off.npy", np.cumsum([0] + [len(t) for _, t in paths]).astype(np.int64))
    np.save(f"{dd}/p_tok.npy", np.array(sum([t for _, t in paths], []), np.int64)); np.save(f"{dd}/p_ori.npy", np.array(ori, np.uint8))
    np.save(f"{dd}/s_id.npy", np.arange(1, 63, dtype=np.int64)); np.save(f"{dd}/s_bp.npy", np.ones(62, np.int64))
    np.save(f"{dd}/id_map.npy", np.arange(1, 63, dtype=np.int64))
    touch(f"{dd}/p_names.txt", "\n".join(nm for nm, _ in paths) + "\n"); touch(f"{dd}/meta.json", json.dumps({"ref_samples": ["GRCh38"]}))
    g = os.path.join(d, "gff"); os.makedirs(g)
    touch(f"{g}/GRCh38.gff3", "##gff-version 3\n#!genome-build GRCh38\n"
          "chrT\tHAVANA\tgene\t5\t35\t.\t+\t.\tID=ENSG01.7;gene_id=ENSG01.7;gene_type=protein_coding;gene_name=GENEA\n"
          "chrT\tHAVANA\ttranscript\t5\t35\t.\t+\t.\tID=ENST01.2;Parent=ENSG01.7;gene_name=GENEA;tag=MANE_Select;transcript_type=protein_coding\n"
          "chrT\tHAVANA\texon\t5\t20\t.\t+\t.\tID=exon:ENST01.2:1;Parent=ENST01.2;gene_name=GENEA;tag=MANE_Select\n"
          "chrT\tHAVANA\tintron\t21\t24\t.\t+\t.\tParent=ENST01.2\n"
          "chrT\tHAVANA\texon\t25\t35\t.\t+\t.\tID=exon:ENST01.2:2;Parent=ENST01.2;gene_name=GENEA;tag=MANE_Select\n"
          "chrT\tHAVANA\tCDS\t5\t20\t.\t+\t0\tID=CDS:ENST01.2;Parent=ENST01.2;gene_name=GENEA;tag=MANE_Select\n"
          "chrT\tHAVANA\tCDS\t25\t34\t.\t+\t2\tID=CDS:ENST01.2;Parent=ENST01.2;gene_name=GENEA;tag=MANE_Select\n"
          "chrT\tHAVANA\tgene\t40\t55\t.\t-\t.\tID=ENSG02.3;gene_id=ENSG02.3;gene_type=lncRNA;gene_name=LNC%20B\n"
          "chrT\tHAVANA\ttranscript\t40\t55\t.\t-\t.\tID=ENST02.1;Parent=ENSG02.3\n"
          "chrT\tHAVANA\texon\t40\t55\t.\t-\t.\tParent=ENST02.1\n"
          "chrT\tshort\tline\n"
          "chrZ\tHAVANA\tgene\t1\t9\t.\t+\t.\tID=notingraph\n")
    cat = ("##gff-version 3\n"
           "{c}\tCAT\tgene\t{s}\t35\t.\t+\t.\tsource_gene={sg};gene_biotype=protein_coding;gene_id={h}_G1;ID={h}_G1;Name=GENEA\n"
           "{c}\tCAT\ttranscript\t{s}\t35\t.\t+\t.\tsource_transcript=ENST01.1;tag=MANE_Select;frameshift=False;proper_orf=True;transcript_class=ortholog;gene_id={h}_G1;Parent={h}_G1;ID={h}_T1;Name=GENEA\n"
           "{c}\tCAT\texon\t{s}\t35\t.\t+\t.\tsource_transcript=ENST01.1;tag=MANE_Select;frameshift=False;gene_id={h}_G1;Parent={h}_T1;ID=exon:{h}_T1:0;Name=GENEA\n"
           "{c}\tCAT\tintron\t20\t21\t.\t+\t.\tsource_transcript=ENST01.1;Parent={h}_T1;ID=intron:{h}_T1:0\n"
           "{c}\tCAT\tstart_codon\t{s}\t{s2}\t.\t+\t0\tParent={h}_T1\n"
           "{c}\tCAT\tCDS\t{s}\t34\t.\t+\t0\tsource_transcript=ENST01.1;tag=MANE_Select;frameshift=False;gene_id={h}_G1;Parent={h}_T1;ID=CDS:{h}_T1:0;Name=GENEA\n"
           "{c}\tCAT\tgene\t41\t56\t.\t-\t.\tsource_gene=ENSG02;gene_biotype=lncRNA;ID={h}_G2;Name=LNCB\n"
           "{c}\tCAT\tgene\t57\t59\t.\t+\t.\tsource_gene=ENSG99.1;ID={h}_G3;Name=NOVEL\n"
           "{c}\tCAT\tintron\t44\t45\n"
           "ctgZ\tCAT\tgene\t1\t9\t.\t+\t.\tID=other;Name=NOTINGRAPH\n")
    for (smp, hap, c, s) in (("S1", 1, "ctgA", 5), ("S1", 2, "ctgA", 7), ("S3", 1, "ctgC", 6), ("S3", 2, "ctgC", 5), ("S5", 1, "ctgE", 8)):
        touch(f"{g}/{smp}.{hap}.hg38.gff3", cat.format(c=c, s=s, s2=s + 2, h=f"{smp}.{hap}", sg="ENSG01.5" if hap == 1 else "ENSG01"))
    # GTF（gene 行なし）: gene を補う経路
    touch(f"{g}/S4.gtf", 'ctgD\tsrc\ttranscript\t10\t30\t.\t+\t.\tgene_id "g4"; transcript_id "t4"; gene_name "GENE4";\n'
          'ctgD\tsrc\texon\t10\t30\t.\t+\t.\tgene_id "g4"; transcript_id "t4"; gene_name "GENE4";\n'
          'ctgD\tsrc\tCDS\t12\t29\t.\t+\t0\tgene_id "g4"; transcript_id "t4"; gene_name "GENE4";\n')
    return dd, g


def run(args):
    p = subprocess.run([sys.executable] + args, capture_output=True, text=True)
    return p.returncode, (p.stdout + p.stderr)[-2000:]


def dump(path):
    c = sqlite3.connect(path); out = {}
    out["__master__"] = sorted(c.execute("SELECT type, name, tbl_name, sql FROM sqlite_master WHERE name NOT LIKE 'sqlite_%'").fetchall())
    for (t,) in c.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall():
        rows = c.execute(f'SELECT rowid, * FROM "{t}" ORDER BY rowid').fetchall()
        if t == "meta":
            rows = sorted((k, re.sub(r", \d{4}-\d\d-\d\d \d\d:\d\d$", "", v)) for _, k, v in rows if k != "built")
        out[t] = rows
    return out


def arrays(path):
    with np.load(path) as z:
        d = {k: z[k] for k in z.files}
    m = json.loads(str(d.pop("meta"))); m.pop("built", None)
    return d, m


def same_arrays(a, b):
    (da, ma), (db, mb) = a, b
    if ma != mb or set(da) != set(db): return False, ("meta/keys", ma, mb)
    for k in da:
        if da[k].dtype != db[k].dtype or not np.array_equal(da[k], db[k]): return False, (k, da[k][:10], db[k][:10])
    return True, ""


def main():
    with tempfile.TemporaryDirectory() as d:
        dd, g = make_inputs(d)
        common = ["--distill", dd, "--gff-dir", g, "--gff-attrs", "compact", "--gff-skip-types", "intron,start_codon", "--ref-key", "GRCh38"]
        for into in (False, True):
            tag = "annot,proj" if into else "annot"
            print(f"-- --gene-sets {tag}")
            xi = ["--into-annotated"] if into else []
            raw, old, ogc = (os.path.join(d, f"{n}.{int(into)}") for n in ("raw", "old.genes", "old.gcol.npz"))
            rc, msg = run([f"{PREP}/genes_build.py"] + common + ["--threads", "1", "--out", raw])
            check(rc == 0, "以前の 2 段: genes_build.py（genes.raw）", msg)
            rc, msg = run([f"{PREP}/genes_project.py", raw, dd, old, "--ref-key", "GRCh38", "--gcol-out", ogc, "--tmp", d] + xi)
            check(rc == 0, "以前の 2 段: genes_project.py --gcol-out", msg)
            if FAIL: break
            A = dump(old); GA = arrays(ogc)
            for thr in (1, 3):
                new, ngc = os.path.join(d, f"new{thr}.{int(into)}.genes"), os.path.join(d, f"new{thr}.{int(into)}.gcol.npz")
                rc, msg = run([f"{PREP}/genes_build.py"] + common + ["--threads", str(thr), "--project", "--gcol-out", ngc, "--tmp", d, "--out", new] + xi)
                check(rc == 0, f"1 段（--project --threads {thr}）が通る", msg)
                if rc: continue
                B = dump(new)
                bad = [t for t in sorted(set(A) | set(B)) if A.get(t) != B.get(t)]
                check(not bad, f"--threads {thr}: .genes の全表・sqlite_master が以前の 2 段と同じ", [(t, (A.get(t) or [])[:3], (B.get(t) or [])[:3]) for t in bad[:2]])
                ok, why = same_arrays(GA, arrays(ngc))
                check(ok, f"--threads {thr}: gcol の全配列が以前と同じ", why)
                built = gcol.build(new, log=lambda m: None); mb = json.loads(str(built.pop("meta"))); mb.pop("built", None)
                ok, why = same_arrays(arrays(ngc), (built, mb))
                check(ok, f"--threads {thr}: gcol（つないだもの）が gcol.build（.genes から SQL）と同じ", why)
            c = sqlite3.connect(old)
            n_orth = c.execute("SELECT count(*) FROM gene WHERE orth IS NOT NULL").fetchone()[0]
            n_proj = c.execute("SELECT count(*) FROM gene WHERE proj IS NOT NULL").fetchone()[0]
            n_syn = c.execute("SELECT count(*) FROM gene WHERE pid = 6 AND proj IS NULL").fetchone()[0]
            hdr = [r[0] for r in c.execute("SELECT line FROM gff_header WHERE acc = 'GRCh38' ORDER BY lineno")]
            check(n_orth >= 8 and n_proj >= 2 and n_syn == 1, "試験の材料（orth・写し・GTF の gene の補い）が入っている", (n_orth, n_proj, n_syn))
            check("chrT\tshort\tline" in hdr and c.execute("SELECT count(*) FROM feature WHERE type IN ('intron','start_codon')").fetchone()[0] == 0,
                  "9 列に満たない行は header 側、--gff-skip-types の行は落ちる", hdr)
    print(f"test_genes_parallel: {'NG ' + str(len(FAIL)) if FAIL else 'OK'}")
    sys.exit(1 if FAIL else 0)


if __name__ == "__main__":
    main()
