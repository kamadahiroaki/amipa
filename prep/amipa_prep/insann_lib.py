#!/usr/bin/env python3
"""Dfam の curated 版（EMBL）から、RepeatMasker の -lib に渡す FASTA を作る（2026-11-24、insann 段の前準備）。

RepBase は使わない（使用許諾が要るため）。Dfam は CC0 1.0（https://www.dfam.org/releases/Dfam_3.8/relnotes.txt の COPYRIGHT NOTICE）。

使い方:
  insann_lib.py --embl Dfam_curatedonly.embl.gz --lineage "root;...;Homo;Homo sapiens" --out dfam_human.fa
  insann_lib.py --embl Dfam_curatedonly.embl.gz --lineage-famdb "Homo sapiens" --out dfam_human.fa   # RepeatMasker 同梱の famdb.py で系統を引く

系統（--lineage、; 区切り）に名前が含まれるクレード（OS 行）の家族だけを残す（その種の祖先に付いた家族＝その種に現れうる家族）。
名前の比較は < > の注記を外し、大文字小文字を区別しない。系統は famdb.py lineage -a -f semicolon '<種>' の出力をそのまま渡せる。
出力: FASTA（>名前#種類/亜種 の RepeatMasker の形）と、出典の JSON（<out>.json: 名前・版・日付・md5・家族数・絞り込み・引用・ライセンス）。
"""
import argparse, gzip, hashlib, json, os, re, subprocess, sys, time

ap = argparse.ArgumentParser()
ap.add_argument("--embl", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--lineage", default=""); ap.add_argument("--lineage-famdb", default="", help="種の名前。RepeatMasker の famdb.py で系統を引く（h5py が要る）")
ap.add_argument("--famdb", default=os.environ.get("AMIPA_FAMDB", ""), help="famdb.py の場所（既定は PATH の RepeatMasker の隣）")
a = ap.parse_args()

norm = lambda s: re.sub(r"\s*<[^>]*>", "", s).strip().lower()
lineage = a.lineage
if a.lineage_famdb and not lineage:
    fd = a.famdb
    if not fd:
        import shutil
        rm = shutil.which("RepeatMasker"); fd = os.path.join(os.path.dirname(os.path.realpath(rm)), "famdb.py") if rm else ""
        if fd and not os.path.exists(fd): fd = os.path.join(os.path.dirname(os.path.dirname(os.path.realpath(rm))), "famdb.py")
    out = subprocess.run(["python3", fd, "-i", os.path.join(os.path.dirname(fd), "Libraries", "famdb"), "lineage", "-a", "-f", "semicolon", a.lineage_famdb], capture_output=True, text=True).stdout
    m = re.search(r":\s*(root;.*?)(\s*\[\d+\])?\s*$", out.strip().splitlines()[-1] if out.strip() else "")
    if not m: sys.exit(f"famdb.py で系統を引けない: {out[:300]}")
    lineage = m.group(1)
if not lineage: sys.exit("--lineage か --lineage-famdb が要る")
keep = {norm(x) for x in lineage.split(";") if x.strip()}

md5 = hashlib.md5(open(a.embl, "rb").read()).hexdigest()
op = gzip.open if a.embl.endswith(".gz") else open
release = date = ""; n_all = n_keep = 0; byclass = {}
rec = None
with op(a.embl, "rt") as f, open(a.out + ".tmp", "w") as fo:
    for ln in f:
        tag = ln[:2]
        if rec is None:
            if tag == "CC" and "Release:" in ln: release = ln.split("Release:")[1].strip()
            if tag == "CC" and "Date" in ln and ":" in ln and not date: date = ln.split(":", 1)[1].strip()
            if tag == "ID": rec = dict(acc=ln[5:].split(";")[0].strip(), nm="", os=[], typ="", sub="", kw="", seq=[], inseq=False)
            continue
        if tag == "NM": rec["nm"] = ln[5:].strip()
        elif tag == "OS": rec["os"].append(ln[5:].strip())
        elif tag == "KW": rec["kw"] += ln[5:].strip()
        elif tag == "CC" and "SubType:" in ln: rec["sub"] = ln.split("SubType:")[1].strip()
        elif tag == "CC" and "Type:" in ln: rec["typ"] = ln.split("Type:")[1].strip()
        elif tag == "SQ": rec["inseq"] = True
        elif ln.startswith("//"):
            n_all += 1
            if any(norm(o) in keep for o in rec["os"]):
                cls = rec["typ"] or "Unknown"; cls += ("/" + rec["sub"]) if rec["sub"] else ""
                cls = cls.replace(" ", "_")
                s = "".join(rec["seq"]).upper()
                if s:
                    fo.write(f">{rec['nm'] or rec['acc']}#{cls} @{rec['acc']}\n")
                    for i in range(0, len(s), 80): fo.write(s[i:i + 80] + "\n")
                    n_keep += 1; byclass[cls.split("/")[0]] = byclass.get(cls.split("/")[0], 0) + 1
            rec = None
        elif rec["inseq"] and ln.startswith("     "):
            rec["seq"].append("".join(c for c in ln if c.isalpha()))
os.replace(a.out + ".tmp", a.out)
meta = dict(name="Dfam curated (Dfam_curatedonly.embl)", version=release or "?", date=date, file=os.path.basename(a.embl), md5=md5, n_families=n_keep, n_all=n_all,
            lineage=lineage, by_class=byclass, built=time.strftime("%Y-%m-%d %H:%M"), license="CC0 1.0", url="https://www.dfam.org/releases/" + (release or "") + "/families/",
            citation="Storer J, Hubley R, Rosen J, Wheeler TJ, Smit AF. The Dfam community resource of transposable element families, sequence models, and genome annotations. Mob DNA. 2021;12:2. doi:10.1186/s13100-020-00230-y")
json.dump(meta, open(a.out + ".json", "w"), ensure_ascii=False, indent=1)
print(f"{n_keep:,} / {n_all:,} 家族 → {a.out}（{release} {byclass}）")
