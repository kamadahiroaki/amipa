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
           "{c}\tCAT\tgene\t57\t59\t.\t+\t.\tsource_gene=ENSG99.1;ID={h}_G3;Name=NOVEL%CE%B2;note=β\textra column\n"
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
        try: rows = c.execute(f'SELECT rowid, * FROM "{t}" ORDER BY rowid').fetchall()
        except sqlite3.OperationalError: rows = sorted(c.execute(f'SELECT * FROM "{t}"').fetchall())   # WITHOUT ROWID（fdict）
        if t == "meta":
            rows = sorted((k, re.sub(r", \d{4}-\d\d-\d\d \d\d:\d\d$", "", v)) for _, k, v in rows if k != "built")
        out[t] = rows
    return out


def arrays(path):
    """gcol を読む側（GcolFile）と同じに: int32 で書いた列は COLS の型に戻す。meta の built・parts・narrow（genes-v3）は比べない"""
    gf = gcol.GcolFile(path); d = {k: gf.read(k) for k in gf.m if k != "meta"}; gf.close()
    with np.load(path) as z: m = json.loads(str(z["meta"]))
    for k in ("built", "parts", "narrow"): m.pop(k, None)
    return d, m


def same_arrays(a, b):
    (da, ma), (db, mb) = a, b
    if ma != mb or set(da) != set(db): return False, ("meta/keys", ma, mb)
    for k in da:
        if da[k].dtype != db[k].dtype or not np.array_equal(da[k], db[k]): return False, (k, da[k][:10], db[k][:10])
    return True, ""


def export_v4(path, acc):
    """viewer の GET /api/trav/gff（format 4）と同じ並び・同じ文字（null は空、数は 10 進）"""
    c = sqlite3.connect(path); hdr = c.execute("SELECT lineno, line FROM gff_header WHERE acc=? ORDER BY lineno", (acc,)).fetchall(); out = []; hi = 0
    for r in c.execute("SELECT lineno, seqid, source, type, start, end, score, strand, phase, attrs FROM feature WHERE acc=? ORDER BY lineno, fid", (acc,)):
        while hi < len(hdr) and hdr[hi][0] < r[0]: out.append(hdr[hi][1]); hi += 1
        out.append("\t".join("" if x is None else str(x) for x in r[1:]))
    out += [h[1] for h in hdr[hi:]]
    return "".join(x + "\n" for x in out).encode()


def same_v5(v4, v5, gc4, gc5):
    import gffstore, zstandard
    a, b = sqlite3.connect(v4), sqlite3.connect(v5)
    check(b.execute("SELECT value FROM meta WHERE key='format'").fetchone()[0] == "5" and gffstore.is_v5(b), "format 5 の印（meta・gffblk）")
    for t in ("gene", "gene_tok", "gene_atom", "junc_gene", "feature_tok", "gff_header", "path_gff", "gene_qc"):
        x = a.execute(f"SELECT rowid, * FROM {t} ORDER BY rowid").fetchall(); y = b.execute(f"SELECT rowid, * FROM {t} ORDER BY rowid").fetchall()
        check(x == y, f"format 5: {t} が format 4 と同じ", (x[:2], y[:2]))
    cols = "fid, pid, seqid, source, type, start, end, score, strand, phase, parent, gid, lineno"
    x = a.execute(f"SELECT {cols} FROM feature ORDER BY fid").fetchall(); y = b.execute(f"SELECT {cols} FROM feature ORDER BY fid").fetchall()
    check(x == y, "format 5: VIEW feature の列が format 4 の feature と同じ（seqid・source・type・score・strand・phase は番号から戻す）", [(p, q) for p, q in zip(x, y) if p != q][:2])
    st = gffstore.Store(b)
    old = a.execute("SELECT fid, attrs, id, acc FROM feature ORDER BY fid").fetchall()
    got = st.attrs_of([f for f, *_ in old])
    bad = [(f, at, got.get(f)) for f, at, i, ac in old if (at if ac is not None else None) != got.get(f)]
    check(not bad, "format 5: 1 行の属性（塊を 1 つ伸長）が format 4 の attrs と同じ", bad[:3])
    ids = dict(b.execute("SELECT fid, id FROM feat_id"))
    bad = [(f, i) for f, at, i, ac in old if ac is not None and (ids[f] if f in ids else gffstore.id_from_attrs(got.get(f))) != i]
    check(not bad, "format 5: id（attrs の ID= か feat_id）が format 4 と同じ", bad[:3])
    acc_of = {}
    for acc, f0, f1 in b.execute("SELECT acc, f0, f1 FROM facc WHERE f0 IS NOT NULL"):
        for f in range(f0, f1 + 1): acc_of[f] = acc
    bad = [(f, ac, acc_of.get(f)) for f, at, i, ac in old if ac != acc_of.get(f)]
    check(not bad, "format 5: acc（facc の fid の範囲）が format 4 と同じ", bad[:3])
    zd = zstandard.ZstdDecompressor(); nb = 0; bad = []
    for (acc,) in a.execute("SELECT DISTINCT acc FROM gff_header UNION SELECT DISTINCT acc FROM feature WHERE acc IS NOT NULL"):
        r = b.execute("SELECT b0, b1 FROM facc WHERE acc = ?", (acc,)).fetchone()
        t5 = b"".join(zd.decompress(b.execute("SELECT txt FROM gffblk WHERE b = ?", (k,)).fetchone()[0]) for k in range(r[0], r[1] + 1)) if r and r[0] is not None else b""
        nb += (r[1] - r[0] + 1) if r and r[0] is not None else 0
        if t5 != export_v4(v4, acc): bad.append(acc)
    check(not bad and nb > 7, f"format 5: 株ごとの GFF の書き出し（塊をつないだもの）が format 4 の書き出しと 1 バイトも違わない（塊 {nb}）", bad)
    ok, why = same_arrays(arrays(gc4), arrays(gc5))
    check(ok, "format 5: gcol の全配列が format 4 と同じ", why)
    built = gcol.build(v5, log=lambda m: None); mb = json.loads(str(built.pop("meta"))); mb.pop("built", None)
    ok, why = same_arrays(arrays(gc5), (built, mb))
    check(ok, "format 5: gcol.build（.genes から）が同じ", why)
    # genes-v3 G3: 誰も読まない feat_cat・idx_feat_pid・idx_feat_parent は作らない
    names = {r[0] for r in b.execute("SELECT name FROM sqlite_master")}
    check(not ({"feat_cat", "idx_feat_pid", "idx_feat_parent"} & names) and "idx_feat_gid" in names, "format 5: feat_cat・idx_feat_pid・idx_feat_parent を作らない（idx_feat_gid は張る）", names)
    n_sup = b.execute("SELECT count(*) FROM feat WHERE sup IS NOT NULL").fetchone()[0]
    check(n_sup >= 0, "format 5: sup の列", n_sup)


def same_v6(v5, v6, gc5, gc6):
    """genes-v3 format 6（fcol の列の塊）: 行の値は format 5 の feat ⋈ feature_tok と同じ、他の表・書き出し・gcol も同じ"""
    import featcols, gffstore, zstandard
    a, b = sqlite3.connect(v5), sqlite3.connect(v6)
    check(b.execute("SELECT value FROM meta WHERE key='format'").fetchone()[0] == "6" and featcols.is_v6(b), "format 6 の印（meta・fcol）")
    names = {r[0] for r in b.execute("SELECT name FROM sqlite_master")}
    check(not ({"feat", "feature", "feature_tok", "idx_feat_gid", "feat_cat"} & names), "format 6: feat・feature・feature_tok・idx_feat_gid が無い", names)
    for t in ("gene", "gene_tok", "gene_atom", "junc_gene", "gff_header", "path_gff", "gene_qc", "fdict", "pcontig", "facc", "feat_id"):
        q = f"SELECT * FROM {t} ORDER BY 1, 2" if t == "fdict" else f"SELECT rowid, * FROM {t} ORDER BY rowid"
        x = a.execute(q).fetchall(); y = b.execute(q).fetchall()
        check(x == y, f"format 6: {t} が format 5 と同じ", (x[:2], y[:2]))
    fs = featcols.FeatStore(b); R = featcols._cat(list(fs.iter_blocks())); o = np.argsort(R["fid"], kind="stable"); R = {k: v[o] for k, v in R.items()}
    ft, tk = featcols.feat_tuples(b, R)
    x = a.execute("SELECT fid, pid, seqid, source, type, start, end, score, strand, phase, parent, gid, lineno, sup FROM feature ORDER BY fid").fetchall()
    check(x == ft, "format 6: fcol の行が format 5 の VIEW feature と同じ", [(p, q) for p, q in zip(x, ft) if p != q][:2])
    x = a.execute("SELECT fid, s0, e0, so, eo FROM feature_tok ORDER BY fid").fetchall()
    check(x == [t for t in tk if t is not None], "format 6: fcol の feature_tok が format 5 と同じ")
    gids = sorted({r[0] for r in a.execute("SELECT gid FROM feat WHERE gid IS NOT NULL")}); bad = []
    for g_ in gids:
        y = fs.rows_gid_range(g_, g_); xs = sorted(r[0] for r in a.execute("SELECT fid FROM feat WHERE gid = ?", (g_,)))
        if sorted(y["fid"].tolist()) != xs: bad.append(g_)
    check(not bad, "format 6: 遺伝子ごとの行（塊の索引で引く）が format 5 の gid の索引と同じ", bad[:5])
    lno = dict(a.execute("SELECT fid, lineno FROM feat WHERE lineno IS NOT NULL"))
    check(fs.lineno_of(list(lno)) == lno, "format 6: fid → 行番号（flno）")
    zd = zstandard.ZstdDecompressor(); bad = []
    for (bb, txt, f5) in a.execute("SELECT b, txt, fids FROM gffblk ORDER BY b"):
        t6, f6 = b.execute("SELECT txt, fids FROM gffblk WHERE b = ?", (bb,)).fetchone()
        if zd.decompress(t6) != zd.decompress(txt) or not np.array_equal(np.frombuffer(zd.decompress(f5), np.int32), featcols.decode_fids(np.frombuffer(zd.decompress(f6), np.int32))): bad.append(bb)
    check(not bad, "format 6: gffblk の行が同じ・fids（差分）を戻すと format 5 と同じ", bad[:3])
    old = [r[0] for r in a.execute("SELECT fid FROM feat")]
    check(gffstore.Store(a).attrs_of(old) == gffstore.Store(b).attrs_of(old), "format 6: 1 行の属性（flno の行番号で塊を引く）が format 5 と同じ")
    ok, why = same_arrays(arrays(gc5), arrays(gc6))
    check(ok, "format 6: gcol の全配列が format 5 と同じ", why)
    built = gcol.build(v6, log=lambda m: None); mb = json.loads(str(built.pop("meta"))); mb.pop("built", None)
    ok, why = same_arrays(arrays(gc6), (built, mb))
    check(ok, "format 6: gcol.build（.genes から）が同じ", why)


def same_all(p1, p2, label, skip=("meta",)):
    A, B = dump(p1), dump(p2)
    bad = [t for t in sorted(set(A) | set(B)) if t not in skip and A.get(t) != B.get(t)]
    check(not bad, label, [(t, (A.get(t) or [])[:2], (B.get(t) or [])[:2]) for t in bad[:2]])


def main():
    with tempfile.TemporaryDirectory() as d:
        dd, g = make_inputs(d)
        common = ["--distill", dd, "--gff-dir", g, "--gff-attrs", "compact", "--gff-skip-types", "intron,start_codon", "--ref-key", "GRCh38"]
        for into in (False, True):
            tag = "annot,proj" if into else "annot"
            print(f"-- --gene-sets {tag}")
            xi = ["--into-annotated"] if into else []
            raw, old, ogc = (os.path.join(d, f"{n}.{int(into)}") for n in ("raw", "old.genes", "old.gcol.npz"))
            rc, msg = run([f"{PREP}/genes_build.py"] + common + ["--threads", "1", "--format", "4", "--out", raw])
            check(rc == 0, "以前の 2 段: genes_build.py（genes.raw）", msg)
            rc, msg = run([f"{PREP}/genes_project.py", raw, dd, old, "--ref-key", "GRCh38", "--gcol-out", ogc, "--tmp", d] + xi)
            check(rc == 0, "以前の 2 段: genes_project.py --gcol-out", msg)
            if FAIL: break
            A = dump(old); GA = arrays(ogc)
            for thr in (1, 3):
                new, ngc = os.path.join(d, f"new{thr}.{int(into)}.genes"), os.path.join(d, f"new{thr}.{int(into)}.gcol.npz")
                rc, msg = run([f"{PREP}/genes_build.py"] + common + ["--threads", str(thr), "--format", "4", "--project", "--gcol-out", ngc, "--tmp", d, "--out", new] + xi)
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
            # format 5（GFF の行は zstd の塊）: 中身は format 4 と同じ（表・VIEW feature・塊から引く attrs・id・acc・書き出し）
            v5, v5gc = os.path.join(d, f"v5.{int(into)}.genes"), os.path.join(d, f"v5.{int(into)}.gcol.npz")
            rc, msg = run([f"{PREP}/genes_build.py"] + common + ["--threads", "3", "--format", "5", "--project", "--gcol-out", v5gc, "--tmp", d, "--gff-block-bytes", "300", "--out", v5] + xi)
            check(rc == 0, "format 5（--gff-block-bytes 300 で塊を多く）が通る", msg)
            if not rc: same_v5(old, v5, ogc, v5gc)
            # genes-v3 G4: 注釈ファイルの読みを Python（--gff-py）にしても、Rust（cds_core.GffParser。GTF は Python に後戻り）と全表・gcol が同じ
            try:
                import cds_core; have_rust = hasattr(cds_core, "GffParser")
            except ImportError:
                have_rust = False
            if os.environ.get("AMIPA_REQUIRE_RUST") == "1": check(have_rust, "Rust の core（cds_core.GffParser）が入っている（イメージ）")
            for fmt in ("5", "6"):
                outs = {}
                for py in ((False, True) if have_rust else (True,)):
                    o_, g_ = os.path.join(d, f"f{fmt}{'py' if py else 'rs'}.{int(into)}.genes"), os.path.join(d, f"f{fmt}{'py' if py else 'rs'}.{int(into)}.gcol.npz")
                    rc, msg = run([f"{PREP}/genes_build.py"] + common + ["--threads", "3", "--format", fmt, "--project", "--gcol-out", g_, "--tmp", d, "--gff-block-bytes", "300", "--out", o_]
                                  + xi + (["--gff-py"] if py else []))
                    check(rc == 0, f"format {fmt}・{'Python' if py else 'Rust'} の読みが通る", msg)
                    if not py: check("（Rust）" in msg, "Rust の経路を通った（GTF 以外の注釈ファイル）", msg[-400:])
                    outs[py] = (o_, g_)
                if len(outs) == 2 and not FAIL:
                    same_all(outs[False][0], outs[True][0], f"format {fmt}: Rust と Python の読みで .genes の全表・sqlite_master が同じ")
                    ok, why = same_arrays(arrays(outs[False][1]), arrays(outs[True][1]))
                    check(ok, f"format {fmt}: Rust と Python の読みで gcol の全配列が同じ", why)
                if fmt == "5" and not FAIL: same_all(v5, outs[True][0], "format 5: --gff-py の .genes が以前の format 5 と同じ")
                if fmt == "6" and not FAIL: same_v6(v5, outs[True][0], v5gc, outs[True][1])
            # genes-v3: 既存の format 5 を upgrade --only genes6 の変換（genes_v6.py）で 6 に → 中身は 5 と同じ
            if not FAIL:
                import shutil, genes_v6
                cv = os.path.join(d, f"conv.{int(into)}.genes"); shutil.copyfile(v5, cv)
                ok_ = genes_v6.convert(cv, d, 2, True, log=lambda m: None)
                check(ok_, "upgrade genes6: format 5 → 6 の変換が通る（照合つき）")
                same_v6(v5, cv, v5gc, v5gc)
                same_all(outs[True][0], cv, "upgrade genes6: 変換したものが format 6 で作ったものと全表で同じ（meta を除く）", skip=("meta", "fcol", "flno"))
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
