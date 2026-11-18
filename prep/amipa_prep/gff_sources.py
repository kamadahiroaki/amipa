"""注釈ファイル（GFF3・GTF）と、グラフの sample・ハプロタイプの対応づけ（11-18）。genes_build.py と cli.py（plan の見積り）が使う。

置き場（--gff-dir）のファイル名から決める:
  <sample>.{gff,gff3,gtf}[.gz|.zst]                   … その sample の全ハプロタイプ（従来どおり）
  <sample>.<タグ>….{gff,gff3,gtf}[.gz|.zst]           … 同上。タグは . 区切りの任意の語（`CHM13.hg38.gff3.gz`）
  <sample>.<hap>[.<タグ>…].{gff,gff3,gtf}[.gz|.zst]   … そのハプロタイプだけ（hap は整数。`HG00438.1.hg38.gff3.gz`）
  sample はグラフのパス名の sample のうち、ファイル名の頭に . 区切りで一致する最長のもの（`GCF_000148365.1` のように . を含んでもよい）。

索引（--gff-index）: HPRC の配布の索引をそのまま読む。区切りはタブかカンマ（見出しの行で判断）。列は見出しの名前で探す:
  sample … sample / sample_id、hap … haplotype / hap（1・2、paternal・maternal、pat・mat。- や空は全ハプロタイプ）、
  参照 … reference / ref（任意。--gff-index-ref で絞る）、場所 … file_location / location / path / file。
  場所はファイル名（basename）で --gff-dir の中を探し、無ければ索引のあるディレクトリから相対で探す。s3:// などの URL でもよい（basename だけ使う）。
同じ (sample, hap) に索引と置き場の両方があれば索引を使う。ハプロタイプ別のファイルは、同じ sample の全体用のファイルより優先する。
"""
import csv
import io
import os
import re

GFF_EXTS = tuple(e + z for e in (".gff", ".gff3", ".gtf") for z in ("", ".gz", ".zst"))
_HAP_WORDS = {"paternal": 1, "pat": 1, "maternal": 2, "mat": 2}


def strip_ext(name):
    for e in sorted(GFF_EXTS, key=len, reverse=True):
        if name.endswith(e):
            return name[: -len(e)]
    return None


def norm_hap(v):
    """索引・ファイル名のハプロタイプ → 整数か None（全ハプロタイプ）。分からない値は ValueError"""
    s = (v or "").strip().lower()
    if s in ("", "-", ".", "na", "none", "all"):
        return None
    if s in _HAP_WORDS:
        return _HAP_WORDS[s]
    if s.isdigit():
        return int(s)
    raise ValueError(f"ハプロタイプの値が読めない: {v!r}（1・2、paternal・maternal、pat・mat、- のどれか）")


def path_hap(h):
    """パス名のハプロタイプ（文字列か None）→ 整数か None"""
    if h is None:
        return None
    try:
        return int(h)
    except ValueError:
        return None


def parse_name(stem, samples):
    """ファイル名の拡張子を除いた部分 → (sample, hap, タグの list) か None。samples が None なら最初の . の前を sample とする"""
    if samples is None:
        s = stem.split(".", 1)[0]
    else:
        cands = [x for x in samples if stem == x or stem.startswith(x + ".")]
        if not cands:
            return None
        s = max(cands, key=len)
    rest = stem[len(s) + 1:] if len(stem) > len(s) else ""
    toks = [t for t in rest.split(".") if t] if rest else []
    hap = None
    if toks and toks[0].isdigit():
        hap = int(toks[0]); toks = toks[1:]
    return s, hap, toks


def scan_dir(gff_dir, samples=None):
    """置き場のファイル → {(sample, hap): [(path, タグ)]}"""
    out = {}
    if not gff_dir or not os.path.isdir(gff_dir):
        return out
    for n in sorted(os.listdir(gff_dir)):
        stem = strip_ext(n)
        if stem is None:
            continue
        p = parse_name(stem, samples)
        if p is None:
            continue
        s, h, tags = p
        out.setdefault((s, h), []).append((os.path.join(gff_dir, n), tags))
    return out


def read_index(index, gff_dir, ref=None):
    """索引 → ([(sample, hap, path or None, 場所の原文)], 注意の文の list)。path が None はファイルが見つからない"""
    with open(index, newline="") as fh:
        text = fh.read()
    lines = [ln for ln in text.splitlines() if ln.strip() and not ln.startswith("##")]
    if not lines:
        raise SystemExit(f"[genes] 索引が空: {index}")
    delim = "\t" if "\t" in lines[0] else ","
    rows = list(csv.reader(io.StringIO("\n".join(lines)), delimiter=delim))
    head = [c.strip().lstrip("#").lower() for c in rows[0]]

    def col(*names):
        for nm in names:
            if nm in head:
                return head.index(nm)
        return None
    cs, ch, cr, cl = col("sample", "sample_id"), col("haplotype", "hap"), col("reference", "ref"), col("file_location", "location", "path", "file")
    if cs is None or cl is None:
        raise SystemExit(f"[genes] 索引 {index} の見出しに sample（sample_id）と場所（file_location / location / path / file）の列が要る。見出し: {rows[0]}")
    notes = []
    body = [r for r in rows[1:] if len(r) > max(cs, cl)]
    if cr is not None:
        refs = sorted({r[cr].strip() for r in body if len(r) > cr})
        if ref:
            body = [r for r in body if len(r) > cr and r[cr].strip().lower() == ref.lower()]
            if not body:
                raise SystemExit(f"[genes] 索引 {index} に reference が {ref} の行が無い（あるのは {', '.join(refs)}）")
        elif len(refs) > 1:
            raise SystemExit(f"[genes] 索引 {index} には reference が {len(refs)} 種類ある（{', '.join(refs)}）。--gff-index-ref で 1 つ選ぶ")
    elif ref:
        notes.append(f"索引 {index} に reference の列が無いので --gff-index-ref {ref} は使わない")
    idir = os.path.dirname(os.path.abspath(index))
    out = []
    for r in body:
        loc = r[cl].strip()
        hap = norm_hap(r[ch]) if ch is not None and len(r) > ch else None
        base = os.path.basename(loc.rstrip("/"))
        cand = []
        if gff_dir:
            cand.append(os.path.join(gff_dir, base))
        if "://" not in loc:
            cand.append(loc if os.path.isabs(loc) else os.path.join(idir, loc))
        cand.append(os.path.join(idir, base))
        f = next((c for c in cand if os.path.isfile(c)), None)
        out.append((r[cs].strip(), hap, f, loc))
    return out, notes


def resolve(gff_dir, samples=None, index=None, index_ref=None):
    """注釈ファイルの対応を決める。戻り値 dict:
      files  … {(sample, hap): path}（hap が None はその sample の全ハプロタイプ）
      missing … 索引にあるが見つからないファイル [(sample, hap, 場所)]
      notes  … 注意の文
    samples（グラフの sample の集合）が渡されたら、その sample のファイルだけ返す（索引の他の行は数だけ notes に）"""
    notes = []
    files = {}
    scanned = scan_dir(gff_dir, samples)
    for key, lst in scanned.items():
        if len(lst) > 1 and index_ref:
            sel = [x for x in lst if index_ref.lower() in (t.lower() for t in x[1])]
            lst = sel or lst
        if len(lst) > 1:
            plain = [x for x in lst if not x[1]]
            if len(plain) == 1:
                lst = plain
        if len(lst) > 1:
            if index:   # 索引で決まるかもしれない。決まらなければ後で止める
                files[key] = None
                continue
            names = ", ".join(os.path.basename(x[0]) for x in lst)
            raise SystemExit(f"[genes] {key[0]}{'' if key[1] is None else ' のハプロタイプ ' + str(key[1])} の注釈が {len(lst)} 個ある: {names}\n"
                             f"  ファイル名の . 区切りの語（例えば hg38・chm13）で選ぶなら --gff-index-ref、ファイルごとに決めるなら --gff-index を使う")
        files[key] = lst[0][0]
    missing = []
    if index:
        rows, n2 = read_index(index, gff_dir, index_ref)
        notes += n2
        nother = 0
        for s, h, f, loc in rows:
            if samples is not None and s not in samples:
                nother += 1
                continue
            if f is None:
                missing.append((s, h, loc))
                if (s, h) in files and files[(s, h)] is None:   # 置き場で決まらず、索引のファイルも無い
                    del files[(s, h)]
                continue
            files[(s, h)] = f
        if nother:
            notes.append(f"索引の {nother} 行はグラフに無い sample なので使わない")
    amb = [k for k, v in files.items() if v is None]
    if amb:
        raise SystemExit(f"[genes] 注釈が 1 つに決まらない: {', '.join(f'{s}#{h}' if h is not None else s for s, h in amb[:8])}（--gff-index-ref か --gff-index で選ぶ）")
    return {"files": files, "missing": missing, "notes": notes}


def source_of(files, sample, hap):
    """パスの (sample, ハプロタイプの文字列か None) → 使う注釈の鍵 (sample, hap) か None"""
    h = path_hap(hap)
    if h is not None and (sample, h) in files:
        return (sample, h)
    if (sample, None) in files:
        return (sample, None)
    return None


def source_label(key):
    """feature.acc・gff_header.acc に入れる名前: 全ハプロタイプ用は sample、ハプロタイプ別は sample#hap"""
    s, h = key
    return s if h is None else f"{s}#{h}"
