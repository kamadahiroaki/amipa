#!/usr/bin/env python3
"""遺伝子の正式名と機能の分類 <db>.gfunc を作る（2026-12-11、工程 gfunc。viewer の Linear の Genes パネル）。

GENCODE・CAT・Liftoff の GFF には遺伝子の説明の欄が無く、Genes パネルには遺伝子記号しか出なかった。参照の注釈の遺伝子（写しでない行）
ごとに、NCBI Gene の正式名と、GO の注釈から決めた大まかな機能の分類（十数個）を付け、小さな別ファイルに置く。外部へは何も問い合わせない
（参照データは前もって手元に落としたファイルを渡す。入手の手順は docs/pipeline.md）。

入力:
  --genes   <db>.genes（参照の注釈の遺伝子と、その GFF の属性。属性は gffstore の塊から fid の順にまとめて引く）
  --taxon   NCBI Taxonomy の id（例 9606）。生物は推測しない（染色体名などからは決めない）
  --gene-info  NCBI Gene の gene_info(.gz)（全生物の gene_info.gz でも、生物ごとの GENE_INFO/<群>/<種>.gene_info.gz でもよい。--taxon の行だけ使う）
  --gene2go    NCBI Gene の gene2go(.gz)（--taxon の行だけ使う。省くと分類なし・正式名だけ）
  --go-obo     GO の go-basic.obo（GO の項の親子。gene2go を渡すときは必須）
  --goslim     GO slim generic（goslim_generic.obo。省略可。分類の項が slim の項かを確かめ、版を記録する）

突き合わせ（参照の注釈の遺伝子 → NCBI Gene の GeneID。上から順に、最初に一意に決まったもの）:
  1. GFF の Dbxref の GeneID:<n>（RefSeq の GFF）
  2. HGNC の id（GENCODE の hgnc_id、Dbxref の HGNC:）→ gene_info の dbXrefs の HGNC:HGNC:<n>
  3. 外部の遺伝子 id（gene_id・ID・Dbxref の版番号を除いた値）→ gene_info の dbXrefs（Ensembl:ENSG…・FLYBASE:FBgn…・WormBase など、名前空間を問わない）
  4. locus_tag → gene_info の LocusTag
  5. 遺伝子記号（Name・gene_name・gene）→ gene_info の Symbol（大文字小文字を区別、その生物で一意のときだけ）
  6. 遺伝子記号 → gene_info の Synonyms（一意のときだけ）
  一致率（遺伝子全体・蛋白質コード）と方法ごとの数は meta.stats に書き、標準出力にも出す。

分類（CATS）: GO の注釈の項の祖先（is_a・part_of・regulates・positively_regulates・negatively_regulates をたどる）に、下の表の項が
  あれば、その分類に入る（複数可。cats はビット列）。表示の分類（cat）は、Olfactory receptor に当たればそれ、ほかは当たる GO の項の数が
  いちばん多い分類（同数なら表の上）。GO の注釈が NOT の行は使わない。
  表の項はほぼ GO slim generic の項。slim に無い項は 2 つだけ足した（olfactory receptor activity・antigen binding。ヒトで数百ある
  嗅覚受容体・免疫グロブリンの断片を 1 群にするため）。表の並びは狭く特徴的なもの → 広いもの（同数のときの優先）。どれにも当たらない GO の注釈のある遺伝子は Other、GO の注釈が無ければ分類なし（NULL）。

出力 <db>.gfunc（SQLite、全ゲノムのヒトで数 MB）:
  info(geneid INTEGER PRIMARY KEY, symbol, full_name, cat, cats, nterm)
      … NCBI Gene の 1 遺伝子。full_name は Full_name_from_nomenclature_authority（無ければ description）。cat は CATS の番号（NULL = GO なし）
  gname(key TEXT PRIMARY KEY, geneid) WITHOUT ROWID
      … 参照の注釈の遺伝子の名前・locus（小文字。locus は版番号を除いた形も）→ geneid。違う遺伝子に当たる鍵は入れない。
        viewer はこれで引く（gid では引かない: .genes を作り直しても使える）
  meta(key, value) … format=gfunc-1, taxon, built, categories（JSON: [{key,label,go}]）, sources（JSON）, stats（JSON）, genes_size

使い方:
  gene_func.py --genes <db>.genes --out <db>.gfunc --taxon 9606 --gene-info Homo_sapiens.gene_info.gz \\
      --gene2go gene2go.gz --go-obo go-basic.obo [--goslim goslim_generic.obo]
"""
from __future__ import annotations

import argparse
import collections
import gzip
import json
import os
import re
import sqlite3
import sys
import time

FORMAT = "gfunc-1"

# 表示の分類（上から優先）。go: この項の子孫（自身を含む）に注釈があれば当たる。slim=False は GO slim generic に無い項
CATS = [
    ("olfactory", "Olfactory receptor", [("GO:0004984", "olfactory receptor activity", False)]),
    ("immune", "Immune / defense", [("GO:0002376", "immune system process", True), ("GO:0098542", "defense response to other organism", True),
                                    ("GO:0006954", "inflammatory response", True), ("GO:0003823", "antigen binding", False)]),
    ("transcription", "Transcription regulator", [("GO:0140110", "transcription regulator activity", True), ("GO:0006355", "regulation of DNA-templated transcription", True),
                                                  ("GO:0140223", "general transcription initiation factor activity", True)]),
    ("chromatin", "Chromatin / DNA", [("GO:0006325", "chromatin organization", True), ("GO:0042393", "histone binding", True), ("GO:0006260", "DNA replication", True),
                                      ("GO:0006281", "DNA repair", True), ("GO:0006310", "DNA recombination", True), ("GO:0140097", "catalytic activity, acting on DNA", True),
                                      ("GO:0032200", "telomere organization", True)]),
    ("rna", "RNA processing / translation", [("GO:0016071", "mRNA metabolic process", True), ("GO:0006399", "tRNA metabolic process", True),
                                             ("GO:0016073", "snRNA metabolic process", True), ("GO:0042254", "ribosome biogenesis", True),
                                             ("GO:0002181", "cytoplasmic translation", True), ("GO:0045182", "translation regulator activity", True),
                                             ("GO:0140098", "catalytic activity, acting on RNA", True), ("GO:0140053", "mitochondrial gene expression", True)]),
    ("cellcycle", "Cell cycle / division", [("GO:0000278", "mitotic cell cycle", True), ("GO:0007059", "chromosome segregation", True),
                                            ("GO:0140013", "meiotic nuclear division", True), ("GO:0140014", "mitotic nuclear division", True), ("GO:0000910", "cytokinesis", True)]),
    ("signaling", "Signaling / receptor", [("GO:0060089", "molecular transducer activity", True), ("GO:0048018", "receptor ligand activity", True),
                                           ("GO:0023052", "signaling", True)]),
    ("transport", "Transport / channel", [("GO:0005215", "transporter activity", True), ("GO:0055085", "transmembrane transport", True),
                                          ("GO:0016192", "vesicle-mediated transport", True), ("GO:0006886", "intracellular protein transport", True),
                                          ("GO:0006913", "nucleocytoplasmic transport", True), ("GO:0140104", "molecular carrier activity", True)]),
    ("enzyme", "Enzyme / metabolism", [("GO:0003824", "catalytic activity", True), ("GO:0005975", "carbohydrate metabolic process", True),
                                       ("GO:0006629", "lipid metabolic process", True), ("GO:0006520", "amino acid metabolic process", True),
                                       ("GO:0006091", "generation of precursor metabolites and energy", True),
                                       ("GO:0055086", "nucleobase-containing small molecule metabolic process", True)]),
    ("structure", "Cytoskeleton / adhesion", [("GO:0007010", "cytoskeleton organization", True), ("GO:0005198", "structural molecule activity", True),
                                              ("GO:0008092", "cytoskeletal protein binding", True), ("GO:0007155", "cell adhesion", True),
                                              ("GO:0098631", "cell adhesion mediator activity", True), ("GO:0030198", "extracellular matrix organization", True),
                                              ("GO:0034330", "cell junction organization", True), ("GO:0003774", "cytoskeletal motor activity", True)]),
    ("neural", "Nervous system", [("GO:0050877", "nervous system process", True)]),
    ("development", "Development", [("GO:0048856", "anatomical structure development", True), ("GO:0030154", "cell differentiation", True),
                                    ("GO:0022414", "reproductive process", True)]),
    ("proteostasis", "Protein folding / turnover", [("GO:0006457", "protein folding", True), ("GO:0030163", "protein catabolic process", True),
                                                    ("GO:0051604", "protein maturation", True), ("GO:0044183", "protein folding chaperone", True),
                                                    ("GO:0006914", "autophagy", True)]),
    ("other", "Other", []),   # GO の注釈はあるが上のどれにも当たらない
]
REL = ("part_of", "regulates", "positively_regulates", "negatively_regulates")

t0 = time.time()


def log(m):
    print(f"[{time.time() - t0:7.1f}s] {m}", flush=True)


def opener(p):
    return gzip.open(p, "rt", encoding="utf-8", errors="replace") if str(p).endswith(".gz") else open(p, encoding="utf-8", errors="replace")


def file_info(p):
    st = os.stat(p)
    return {"file": os.path.basename(p), "size": st.st_size, "mtime": time.strftime("%Y-%m-%d", time.gmtime(st.st_mtime))}


# ── GO ──
def read_obo(path):
    """{id: [親の id]}（is_a と REL）、{id: 名前}、obsolete の集合、alt_id → id、版"""
    par = {}; name = {}; obs = set(); alt = {}; ver = ""; cur = None; is_term = False
    with opener(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("["):
                is_term = line == "[Term]"; cur = None; continue
            if not is_term:
                if cur is None and line.startswith("data-version:"): ver = line.split(":", 1)[1].strip()
                continue
            if line.startswith("id: "): cur = line[4:].strip(); par.setdefault(cur, [])
            elif cur is None: continue
            elif line.startswith("name: "): name[cur] = line[6:].strip()
            elif line.startswith("is_a: "): par[cur].append(line[6:].split()[0])
            elif line.startswith("relationship: "):
                w = line[14:].split()
                if len(w) >= 2 and w[0] in REL: par[cur].append(w[1])
            elif line.startswith("alt_id: "): alt[line[8:].strip()] = cur
            elif line.startswith("is_obsolete: true"): obs.add(cur)
    return par, name, obs, alt, ver


def cat_index(par, alt):
    """GO の項 → 当たる分類のビット列（祖先をたどる。メモ化）"""
    root = {}
    for i, (_, _, gos) in enumerate(CATS):
        for g, _, _ in gos: root[g] = root.get(g, 0) | (1 << i)
    memo = {}

    def bits(t):
        t = alt.get(t, t)
        if t in memo: return memo[t]
        memo[t] = 0   # 閉路の守り（GO の is_a・part_of に閉路は無いはずだが）
        b = root.get(t, 0)
        for p in par.get(t, ()): b |= bits(p)
        memo[t] = b; return b
    return bits


# ── 参照の注釈の遺伝子 ──
def parse_attrs(t):
    """GFF3（k=v;）と GTF（k "v";）の両方"""
    d = {}
    for kv in (t or "").split(";"):
        kv = kv.strip()
        if not kv: continue
        if "=" in kv and (not '"' in kv or kv.index("=") < kv.index('"')):
            k, v = kv.split("=", 1)
        else:
            sp = kv.split(None, 1)
            if len(sp) < 2: continue
            k, v = sp[0], sp[1].strip().strip('"')
        k = k.strip()
        if k in d: d[k] += "," + v.strip()
        else: d[k] = v.strip()
    return d


def read_genes(path):
    """参照の注釈の遺伝子（写しでない行）: [(gid, name, locus, type, attrs の dict)]"""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    g = sqlite3.connect(f"file:{path}?mode=ro", uri=True)
    cols = {c[1] for c in g.execute("PRAGMA table_info(gene)")}
    where = []
    if "proj" in cols: where.append("proj IS NULL")
    if "orth" in cols: where.append("orth IS NULL")
    if "gset" in cols: where.append("coalesce(gset, 0) != 2")
    rows = g.execute(f"SELECT gid, name, locus, type, fid FROM gene{' WHERE ' + ' AND '.join(where) if where else ''}").fetchall()
    fids = sorted({r[4] for r in rows if r[4] is not None}); attrs = {}
    import gffstore
    if gffstore.is_v5(g):
        attrs = gffstore.Store(g).attrs_of(fids)
    elif g.execute("SELECT 1 FROM sqlite_master WHERE name='feature'").fetchone():
        for i in range(0, len(fids), 900):
            ch = fids[i:i + 900]
            for fid, t in g.execute(f"SELECT fid, attrs FROM feature WHERE fid IN ({','.join('?' * len(ch))}) ORDER BY fid", ch): attrs[fid] = t
    g.close()
    return [(gid, name or "", locus or "", typ or "", parse_attrs(attrs.get(fid))) for gid, name, locus, typ, fid in rows]


def nover(s):
    """版番号を除く（ENSG00000121410.12 → ENSG00000121410）"""
    return re.sub(r"\.\d+$", "", s)


# ── NCBI Gene ──
def read_gene_info(path, taxon):
    pre = f"{taxon}\t"; info = {}
    by_xref = collections.defaultdict(set); by_lt = collections.defaultdict(set); by_sym = collections.defaultdict(set); by_syn = collections.defaultdict(set)
    with opener(path) as f:
        for line in f:
            if not line.startswith(pre): continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 12: continue
            gid = int(c[1]); sym = c[2]; lt = c[3]; syn = c[4]; xr = c[5]; desc = c[8]; full = c[11]
            fn = full if full not in ("", "-", sym) else (desc if desc not in ("", "-", sym) else "")   # 正式名が記号と同じ（ハエの多く）なら description、それも同じなら空
            info[gid] = (sym, fn, c[9])
            by_sym[sym].add(gid)
            if lt != "-": by_lt[lt].add(gid)
            if syn != "-":
                for s in syn.split("|"): by_syn[s].add(gid)
            if xr != "-":
                for x in xr.split("|"):
                    ns, _, v = x.partition(":")
                    if ns == "HGNC": by_xref["HGNC:" + v.split(":")[-1]].add(gid)
                    elif v: by_xref[nover(v)].add(gid)   # Ensembl:ENSG…, FLYBASE:FBgn…, WormBase:WBGene… など。値だけを鍵に（名前空間は問わない）
    return info, by_xref, by_lt, by_sym, by_syn


def read_gene2go(path, taxon, keep):
    pre = f"{taxon}\t"; go = collections.defaultdict(set); n = 0
    with opener(path) as f:
        for line in f:
            if not line.startswith(pre): continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 5: continue
            gid = int(c[1])
            if gid not in keep: continue
            if c[4].startswith("NOT") or "|NOT" in c[4]: continue
            go[gid].add(c[2]); n += 1
    return go, n


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--genes", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--taxon", required=True, type=int)
    ap.add_argument("--gene-info", required=True)
    ap.add_argument("--gene2go", default=None)
    ap.add_argument("--go-obo", default=None)
    ap.add_argument("--goslim", default=None)
    a = ap.parse_args()
    if a.gene2go and not a.go_obo: sys.exit("--gene2go には --go-obo（go-basic.obo）も要る")

    genes = read_genes(a.genes)
    log(f"参照の注釈の遺伝子 {len(genes):,}")
    info, by_xref, by_lt, by_sym, by_syn = read_gene_info(a.gene_info, a.taxon)
    if not info: sys.exit(f"gene_info に taxon {a.taxon} の行が無い（{a.gene_info}）")
    log(f"NCBI Gene（taxon {a.taxon}）{len(info):,}")

    def one(s):
        return next(iter(s)) if len(s) == 1 else None
    how_n = collections.Counter(); match = {}   # gid → (geneid, how)
    for gid, name, locus, typ, at in genes:
        found = None; how = None
        dbx = [x.strip() for x in at.get("Dbxref", "").split(",") if x.strip()] + [x.strip() for x in at.get("db_xref", "").split(",") if x.strip()]
        for x in dbx:
            if x.startswith("GeneID:"):
                try:
                    v = int(x[7:])
                    if v in info: found, how = v, "GeneID"; break
                except ValueError: pass
        if found is None:
            hg = [at.get("hgnc_id", "")] + [x for x in dbx if x.startswith("HGNC:")]
            for h in hg:
                if h:
                    v = one(by_xref.get("HGNC:" + h.split(":")[-1], set()))
                    if v: found, how = v, "HGNC"; break
        if found is None:
            for k in [at.get("gene_id", ""), at.get("ID", ""), locus] + [x.split(":", 1)[-1] for x in dbx]:
                if k:
                    v = one(by_xref.get(nover(re.sub(r"^gene[-:]", "", k)), set()))
                    if v: found, how = v, "xref"; break
        if found is None:
            for k in (at.get("locus_tag", ""), locus):
                if k:
                    v = one(by_lt.get(k, set()))
                    if v: found, how = v, "locus_tag"; break
        if found is None:
            for k in (name, at.get("Name", ""), at.get("gene_name", ""), at.get("gene", "")):
                if k:
                    v = one(by_sym.get(k, set()))
                    if v: found, how = v, "symbol"; break
        if found is None:
            for k in (name, at.get("gene", "")):
                if k and not by_sym.get(k):
                    v = one(by_syn.get(k, set()))
                    if v: found, how = v, "synonym"; break
        if found is not None: match[gid] = (found, how); how_n[how] += 1
    used = {v for v, _ in match.values()}
    log(f"突き合わせ {len(match):,} / {len(genes):,}（{', '.join(f'{k} {v:,}' for k, v in how_n.most_common())}）")

    # GO → 分類
    cats_of = {}; nterm = {}; prim = {}; go_ver = ""; slim_ver = ""; n_ann = 0; not_slim = []
    if a.gene2go:
        par, gname, obs, alt, go_ver = read_obo(a.go_obo)
        for _, _, gos in CATS:
            for g, nm, _ in gos:
                if g not in par: log(f"★ 分類の項 {g}（{nm}）が go-basic.obo に無い")
        if a.goslim:
            spar, _, _, _, slim_ver = read_obo(a.goslim)
            for _, _, gos in CATS:
                for g, nm, sl in gos:
                    if sl and g not in spar: log(f"★ 分類の項 {g}（{nm}）が GO slim に無い（slim の版が違う？）")
                    if not sl: not_slim.append(g)
        bits = cat_index(par, alt)
        go, n_ann = read_gene2go(a.gene2go, a.taxon, used)
        other = 1 << (len(CATS) - 1)
        for gid_, terms in go.items():
            b = 0; votes = [0] * len(CATS)
            for t in terms:
                tb = bits(t); b |= tb
                for i in range(len(CATS)):
                    if tb >> i & 1: votes[i] += 1
            cats_of[gid_] = b or other; nterm[gid_] = len(terms)
            # 表示の分類: 嗅覚受容体は当たれば必ず（注釈の項が少なく、他の分類の票に負けやすい）。ほかは当たる GO の項の数がいちばん多い分類、
            #   同数なら表の上。最初は「表の上から最初に当たったもの」にしたが、MAPT が microglial cell activation の 1 項で Immune になった
            prim[gid_] = 0 if votes[0] else (max(range(len(CATS) - 1), key=lambda i: (votes[i], -i)) if any(votes[:-1]) else len(CATS) - 1)
        log(f"gene2go（taxon {a.taxon}）注釈 {n_ann:,} 行・遺伝子 {len(go):,}")

    # 名前の鍵（小文字）→ geneid。違う geneid に当たる鍵は入れない
    keys = collections.defaultdict(set)
    for gid, name, locus, typ, at in genes:
        m = match.get(gid)
        if not m: continue
        for k in {name, locus, nover(locus)}:
            if k: keys[k.lower()].add(m[0])
    amb = sum(1 for s in keys.values() if len(s) > 1)

    tmp = a.out + ".tmp"
    if os.path.exists(tmp): os.unlink(tmp)
    c = sqlite3.connect(tmp)
    c.executescript("""
      CREATE TABLE info(geneid INTEGER PRIMARY KEY, symbol TEXT, full_name TEXT, cat INTEGER, cats INTEGER, nterm INTEGER);
      CREATE TABLE gname(key TEXT PRIMARY KEY, geneid INTEGER) WITHOUT ROWID;
      CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT);
    """)
    c.executemany("INSERT INTO info VALUES (?,?,?,?,?,?)",
                  [(g, info[g][0], info[g][1], prim.get(g), cats_of.get(g) or None, nterm.get(g)) for g in sorted(used)])
    c.executemany("INSERT INTO gname VALUES (?,?)", sorted((k, next(iter(s))) for k, s in keys.items() if len(s) == 1))
    # 一致率（全体と蛋白質コード）
    pc = [g for g in genes if g[3].lower() in ("cds", "protein_coding", "mrna")]
    n_pc_m = sum(1 for g in pc if g[0] in match); n_cat = sum(1 for g in genes if g[0] in match and cats_of.get(match[g[0]][0]))
    n_pc_cat = sum(1 for g in pc if g[0] in match and cats_of.get(match[g[0]][0]))
    cat_n = collections.Counter(prim.get(match[g[0]][0]) for g in genes if g[0] in match)
    by_type = collections.Counter(g[3] for g in genes); by_type_m = collections.Counter(g[3] for g in genes if g[0] in match)
    stats = {"genes": len(genes), "by_type": {t: [by_type_m.get(t, 0), n] for t, n in by_type.most_common(12)}, "matched": len(match), "by": dict(how_n), "protein_coding": len(pc), "protein_coding_matched": n_pc_m,
             "with_category": n_cat, "protein_coding_with_category": n_pc_cat, "ambiguous_keys": amb,
             "category_counts": {CATS[k][0] if k is not None else "none": v for k, v in cat_n.items()}}
    sources = [{"name": "NCBI Gene gene_info", **file_info(a.gene_info), "license": "public domain (NCBI)", "url": "https://ftp.ncbi.nlm.nih.gov/gene/DATA/"}]
    if a.gene2go:
        sources.append({"name": "NCBI Gene gene2go", **file_info(a.gene2go), "license": "CC BY 4.0 (Gene Ontology annotations)", "url": "https://ftp.ncbi.nlm.nih.gov/gene/DATA/"})
        sources.append({"name": "Gene Ontology go-basic", **file_info(a.go_obo), "version": go_ver, "license": "CC BY 4.0", "url": "https://geneontology.org/docs/download-ontology/"})
    if a.goslim:
        sources.append({"name": "GO slim generic", **file_info(a.goslim), "version": slim_ver, "license": "CC BY 4.0", "url": "https://geneontology.org/docs/go-subset-guide/"})
    cats = [{"key": k, "label": lb, "go": [g for g, _, _ in gos]} for k, lb, gos in CATS]
    st = os.stat(a.genes)
    meta = {"format": FORMAT, "taxon": str(a.taxon), "built": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "categories": json.dumps(cats),
            "not_in_slim": json.dumps(not_slim), "sources": json.dumps(sources), "stats": json.dumps(stats), "genes_size": str(st.st_size),
            "relations": "is_a," + ",".join(REL)}
    c.executemany("INSERT INTO meta VALUES (?,?)", list(meta.items()))
    c.commit(); c.execute("VACUUM"); c.close()
    os.replace(tmp, a.out)
    pct = lambda x, y: f"{100 * x / y:.1f}%" if y else "-"   # noqa: E731
    log(f"一致 {len(match):,}/{len(genes):,}（{pct(len(match), len(genes))}）、蛋白質コード {n_pc_m:,}/{len(pc):,}（{pct(n_pc_m, len(pc))}）、"
        f"分類あり {n_cat:,}（蛋白質コード {pct(n_pc_cat, len(pc))}）、曖昧な鍵 {amb:,}")
    log(f"分類の内訳: {json.dumps(stats['category_counts'], ensure_ascii=False)}")
    log(f"{a.out}（{os.path.getsize(a.out) / 1e6:.2f} MB）")
    print(json.dumps({"stats": stats, "secs": round(time.time() - t0, 1)}, ensure_ascii=False))


if __name__ == "__main__":
    main()
