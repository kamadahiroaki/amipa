"""出力一式の素性（provenance）と、表示名・名前の付け替え。

manifest.json の "label" と "provenance" を作る。中身は 3 種類:
  ・利用者が渡したもの（--label / --source-url / --source-note / --source-md5 / --variant / --builder）。
    state.json の "provenance" に残し、manifest を書くたびに入れる
  ・入力の GFA の名前・大きさ・更新時刻（run に --gfa を渡したときに state.json の "source" に記録）
  ・出力一式から読めるもの（参照・パスとハプロタイプの数・各段の入力のファイル名・リードのサンプル・
    insann の道具と版・prep の版）

どれも段の鍵に入らない（表示名や出所を書き換えても、どの段もやり直しにならない）。

rename_bundle は出力一式の名前（<name>.db* とディレクトリ）を付け替え、名前や絶対パスを記録している
場所（state.json・manifest.json・本体の db_meta・サイドカーのメタ表・リードの実体のパス）を書き直す。
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import sqlite3
import subprocess
import time
from pathlib import Path

PKG = Path(__file__).resolve().parent

# 利用者が渡す項目（state.json の "provenance" に入る。manifest でも同じ名前）
USER_KEYS = ("label", "source_url", "source_note", "source_md5", "variant", "builder")

NAME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._+-]*$")


# ───────────────────────────── 版 ─────────────────────────────

def prep_version() -> str | None:
    """この prep の版。イメージに焼いた値（AMIPA_COMMIT・AMIPA_VERSION・AMIPA_EMITTER_REV）か、リポジトリの commit。
    分からなければ None（SIF は AMIPA_EMITTER_REV=container としか持たないことがある）"""
    for k in ("AMIPA_COMMIT", "AMIPA_VERSION", "AMIPA_EMITTER_REV"):
        v = (os.environ.get(k) or "").strip()
        if v and v not in ("dev", "unknown", "container"):
            return v
    vf = PKG / "VERSION"
    if vf.is_file():
        v = vf.read_text().strip()
        if v:
            return v
    try:
        r = subprocess.run(["git", "-C", str(PKG), "rev-parse", "--short", "HEAD"],
                           capture_output=True, text=True, timeout=10)
        v = r.stdout.strip()
        if r.returncode == 0 and v:
            d = subprocess.run(["git", "-C", str(PKG), "status", "--porcelain", "--untracked-files=no", "--", "."],
                               capture_output=True, text=True, timeout=10).stdout.strip()
            return v + ("-dirty" if d else "")
    except Exception:
        pass
    return None


# ───────────────────────────── 入力の GFA ─────────────────────────────

def gfa_source_info(gfa) -> dict:
    """GFA の名前・大きさ・更新時刻（中身は読まない。md5 は計算しない＝全ゲノムで数十分かかる）"""
    p = Path(gfa)
    info = {"gfa": p.name, "path": str(p)}
    try:
        st = p.stat()
        info["bytes"] = st.st_size
        info["mtime"] = time.strftime("%Y-%m-%dT%H:%M:%S%z", time.localtime(st.st_mtime))
    except OSError:
        pass
    return info


def gfa_header(gfa, max_lines: int = 50) -> list[str]:
    """GFA の H 行（先頭の数行だけ見る）"""
    out = []
    try:
        import sys
        sys.path.insert(0, str(PKG))
        from textio import open_text
        with open_text(gfa) as fh:
            for i, ln in enumerate(fh):
                if ln.startswith("H"):
                    out.append(ln.rstrip("\n"))
                elif i >= 2 or ln[:1] in ("S", "L", "P", "W"):
                    break
                if i >= max_lines:
                    break
    except Exception:
        pass
    return out


def guess_builder(gfa_name: str | None, has_w: bool | None) -> tuple[str | None, str | None]:
    """ファイル名から作り方を推定する。(builder, 根拠)。GFA のヘッダには作り方が書かれていない（HPRC の配布物で確認）"""
    n = (gfa_name or "").lower()
    toks = set(re.split(r"[^a-z0-9]+", n))
    if "cactus" in n or "mc" in toks:
        return "Minigraph-Cactus", "file name"
    if "pggb" in toks:
        return "PGGB", "file name"
    if "minigraph" in toks:
        return "Minigraph", "file name"
    return None, None


def haplotype_counts(distill_dir) -> dict:
    """パス名（PanSN）から、パス・サンプル・ハプロタイプの数。ハプロタイプは (sample, hap) の組（参照の sample#contig は 1 つ）"""
    import sys
    sys.path.insert(0, str(PKG))
    from pathnames import split_path
    pn = Path(distill_dir) / "p_names.txt"
    if not pn.exists():
        return {}
    n = 0; samples = set(); haps = set()
    with open(pn) as fh:
        for ln in fh:
            ln = ln.rstrip("\n")
            if not ln:
                continue
            n += 1
            s, h, _c = split_path(ln)
            samples.add(s); haps.add((s, h))
    return {"n_paths": n, "n_samples": len(samples), "n_haplotypes": len(haps)}


# ───────────────────────────── 素性の組み立て ─────────────────────────────

_ANNOT_OPTS = {   # 段のコマンド行のオプション → 素性の項目
    "--band": "band", "--gene": "gene", "--region": "region",
    "--gff-dir": "gff_dir", "--gff-index": "gff_index", "--gff-index-ref": "gff_index_ref",
    "--rmsk": "rmsk", "--vcf": "vcf", "--bed": "bed", "--lib": "insann_lib",
}
_ANNOT_STAGES = ("annot", "genes", "ann", "insann")


def _base(v: str) -> str:
    if "=" in v and not v.startswith("/"):
        s, f = v.split("=", 1)
        return f"{s}={','.join(os.path.basename(x) for x in f.split(','))}"
    return os.path.basename(v.rstrip("/")) or v


def _stage_inputs(state: dict) -> dict:
    """各段のコマンド行から、注釈とリードの入力のファイル名（絶対パスは出さない）"""
    ann: dict = {}
    reads: dict = {}
    for st in _ANNOT_STAGES + ("reads",):
        rec = (state.get("stages") or {}).get(st) or {}
        for c in rec.get("cmds") or []:
            for i, tok in enumerate(c[:-1]):
                if st == "reads" and tok == "--reads":
                    s, g = c[i + 1].split("=", 1) if "=" in c[i + 1] else (c[i + 1], "")
                    reads.setdefault(s, [])
                    for f in g.split(","):
                        if f and os.path.basename(f) not in reads[s]:
                            reads[s].append(os.path.basename(f))
                elif st in _ANNOT_STAGES and tok in _ANNOT_OPTS:
                    k = _ANNOT_OPTS[tok]
                    v = _base(c[i + 1])
                    if k in ("vcf", "bed"):
                        ann.setdefault(k, [])
                        if v not in ann[k]:
                            ann[k].append(v)
                    else:
                        ann[k] = v
    return {"annotations": ann, "reads_inputs": reads}


def _sqlite_rows(path: Path, sql: str) -> list:
    if not path.is_file():
        return []
    try:
        con = sqlite3.connect(f"file:{path}?mode=ro", uri=True)
        try:
            return con.execute(sql).fetchall()
        finally:
            con.close()
    except sqlite3.Error:
        return []


def _ref_of(state: dict) -> str | None:
    for st in ("emit", "trav", "ann", "insann"):
        for c in ((state.get("stages") or {}).get(st) or {}).get("cmds") or []:
            for flag in ("--ref-key", "--seed-ref"):
                if flag in c[:-1]:
                    return c[c.index(flag) + 1]
    return None


def collect(root: Path, name: str, state: dict, db_meta: dict | None = None) -> dict:
    """manifest.json の "provenance"。出力一式と state.json だけから作る（GFA は読み直さない）"""
    db = root / f"{name}.db"
    distill = Path(str(db) + ".distill")
    user = dict(state.get("provenance") or {})
    src = dict(state.get("source") or {})
    dmeta = {}
    try:
        dmeta = json.loads((distill / "meta.json").read_text())
    except (OSError, ValueError):
        pass
    if not src and dmeta.get("gfa"):   # 以前の出力一式: distill が覚えている GFA の場所から（今もそこにあれば大きさと時刻も）
        src = gfa_source_info(dmeta["gfa"])
        src["recorded_by"] = "distill"
    src.pop("path", None)              # 絶対パスは出さない（配布先で意味が無く、手元の置き場所が漏れる）

    prov: dict = {}
    source = {k: src[k] for k in ("gfa", "bytes", "mtime") if k in src}
    for k_user, k_out in (("source_url", "url"), ("source_md5", "md5"), ("source_note", "note"), ("variant", "variant")):
        if user.get(k_user):
            source[k_out] = user[k_user]
    if src.get("header"):
        source["header"] = src["header"]
    prov["source"] = source

    g_builder, basis = (user.get("builder"), "given") if user.get("builder") else guess_builder(src.get("gfa"), dmeta.get("has_w"))
    graph = {"builder": g_builder, "builder_basis": basis, "reference": _ref_of(state)}
    graph.update(haplotype_counts(distill))
    for k in ("N", "E"):
        if k in dmeta:
            graph[{"N": "n_segments", "E": "n_links"}[k]] = dmeta[k]
    if "has_w" in dmeta:
        graph["has_w_lines"] = bool(dmeta["has_w"])
    prov["graph"] = graph

    stages = state.get("stages") or {}
    revs = sorted({r.get("prep_rev") for r in stages.values() if r.get("prep_rev")})
    meta = db_meta if db_meta is not None else dict(_sqlite_rows(db, "SELECT key, value FROM db_meta"))
    prov["prep"] = {"emitter_rev": meta.get("emitter_rev"), "stage_revs": revs, "manifest_rev": prep_version()}
    emit = stages.get("emit") or {}
    prov["built_at"] = meta.get("built_at") or emit.get("finished_at")
    fins = [r.get("finished_at") for r in stages.values() if r.get("finished_at")]
    prov["updated_at"] = max(fins) if fins else None

    si = _stage_inputs(state)
    ann = si["annotations"]
    # insann の道具と版（<db>.insann の sources 表。RepeatMasker・Dfam・minimap2）
    tools = []
    for kind, nm, ver, lic, url in _sqlite_rows(Path(str(db) + ".insann"),
                                               "SELECT kind, name, version, license, url FROM sources ORDER BY rowid"):
        tools.append({"kind": kind, "name": nm, "version": ver, "license": lic, "url": url})
    if tools:
        ann["insann_sources"] = tools
    # 12-11: 遺伝子の正式名と機能の分類（<db>.gfunc の meta.sources。NCBI Gene・GO）
    for (v,) in _sqlite_rows(Path(str(db) + ".gfunc"), "SELECT value FROM meta WHERE key = 'sources'"):
        try:
            ann["gfunc_sources"] = [{k: x.get(k) for k in ("name", "version", "mtime", "license", "url") if x.get(k)} for x in json.loads(v)]
        except Exception:
            pass
    prov["annotations"] = ann

    reads = []
    for sid, n in _sqlite_rows(Path(str(db) + ".reads"), "SELECT sample_id, n_reads FROM read_src ORDER BY sample_no"):
        reads.append({"sample": sid, "n_reads": n, "inputs": si["reads_inputs"].get(sid, [])})
    prov["reads"] = reads
    cr = build_credits(prov, state)
    prov["credits"] = cr["credits"]
    if cr.get("credit_line"):
        prov["credit_line"] = cr["credit_line"]
    if cr.get("credits_file"):
        prov["credits_file"] = cr["credits_file"]
    if state.get("renames"):
        prov["renamed_from"] = [r.get("from_name") for r in state["renames"]]
    return prov


# ───────────────────────────── 出典と引用（credits） ─────────────────────────────
#
# manifest の provenance.credits は、画面の「Sources & citation」に出す一覧。1 件ごとに
#   key, role, name, provider, version, url, accession, license, license_url, terms_url,
#   citation（[{text, doi}]）, acknowledgement, notes
# prep が分かるもの（グラフ・グラフを作った道具・insann の道具とライブラリ）は既定で入れる。
# 利用者は --credits <JSON> で足す・上書きする（同じ key の既定は利用者の値で上書き、"omit": true で外す）。
# JSON は state.json の "credits" に丸ごと入れる（段の鍵に入らない。relabel で書き換えられる）。

CREDIT_ROLES = ("graph", "assembly", "annotation", "reads", "variants", "repeat-library", "tool", "other")
CREDIT_FIELDS = ("key", "role", "name", "provider", "version", "url", "accession", "license", "license_url",
                 "terms_url", "citation", "acknowledgement", "notes")

# 道具の既定の引用（名前の小文字 → 項目）。prep が使った・グラフの作り方として記録されたものだけに付く
TOOL_CREDITS = {
    "minigraph-cactus": {
        "name": "Minigraph-Cactus", "url": "https://github.com/ComparativeGenomicsToolkit/cactus", "license": "MIT",
        "citation": [{"text": "Hickey G, Monlong J, Ebler J, et al. Pangenome graph construction from genome alignments with Minigraph-Cactus. Nat Biotechnol 42, 663-673 (2024).",
                      "doi": "10.1038/s41587-023-01793-w"}]},
    "pggb": {
        "name": "PGGB", "url": "https://github.com/pangenome/pggb", "license": "MIT",
        "citation": [{"text": "Garrison E, Guarracino A, Heumos S, et al. Building pangenome graphs. Nat Methods 21, 2008-2012 (2024).",
                      "doi": "10.1038/s41592-024-02430-3"}]},
    "minigraph": {
        "name": "Minigraph", "url": "https://github.com/lh3/minigraph", "license": "MIT",
        "citation": [{"text": "Li H, Feng X, Chu C. The design and construction of reference pangenome graphs with minigraph. Genome Biol 21, 265 (2020).",
                      "doi": "10.1186/s13059-020-02168-z"}]},
    "repeatmasker": {
        "name": "RepeatMasker", "url": "https://www.repeatmasker.org/", "license": "Open Software License v2.1",
        "citation": [{"text": "Smit AFA, Hubley R, Green P. RepeatMasker Open-4.0. 2013-2015. http://www.repeatmasker.org"}]},
    "dfam": {
        "name": "Dfam", "url": "https://www.dfam.org/", "license": "CC0 1.0",
        "citation": [{"text": "Storer J, Hubley R, Rosen J, Wheeler TJ, Smit AF. The Dfam community resource of transposable element families, sequence models, and genome annotations. Mob DNA 12, 2 (2021).",
                      "doi": "10.1186/s13100-020-00230-y"}]},
    "ncbigene": {
        "name": "NCBI Gene", "url": "https://www.ncbi.nlm.nih.gov/gene/", "license": "Public domain (NCBI)",
        "citation": [{"text": "Brown GR, Hem V, Katz KS, et al. Gene: a gene-centered information resource at NCBI. Nucleic Acids Res 43, D36-D42 (2015).",
                      "doi": "10.1093/nar/gku1055"}]},
    "go": {
        "name": "Gene Ontology", "url": "https://geneontology.org/", "license": "CC BY 4.0",
        "citation": [{"text": "Ashburner M, Ball CA, Blake JA, et al. Gene Ontology: tool for the unification of biology. Nat Genet 25, 25-29 (2000).",
                      "doi": "10.1038/75556"},
                     {"text": "The Gene Ontology Consortium. The Gene Ontology knowledgebase in 2023. Genetics 224, iyad031 (2023).",
                      "doi": "10.1093/genetics/iyad031"}]},
    "minimap2": {
        "name": "minimap2", "url": "https://github.com/lh3/minimap2", "license": "MIT",
        "citation": [{"text": "Li H. Minimap2: pairwise alignment for nucleotide sequences. Bioinformatics 34, 3094-3100 (2018).",
                      "doi": "10.1093/bioinformatics/bty191"}]},
}


def _norm_citation(c) -> list:
    """引用を [{text, doi}] に揃える。文字列・1 件の dict・その配列を受ける。doi は https://doi.org/ を外す"""
    if c is None or c == "":
        return []
    items = c if isinstance(c, list) else [c]
    out = []
    for it in items:
        if isinstance(it, str):
            it = {"text": it}
        if not isinstance(it, dict):
            raise ValueError(f"citation は文字列か {{text, doi}} の形: {it!r}")
        d = {k: str(it[k]).strip() for k in ("text", "doi") if it.get(k)}
        if "doi" in d:
            d["doi"] = re.sub(r"^(https?://(dx\.)?doi\.org/|doi:)", "", d["doi"], flags=re.I)
        if d:
            out.append(d)
    return out


def _key_of(it: dict) -> str:
    return str(it.get("key") or f"{it.get('role', '')}:{it.get('name', '')}").strip().lower()


def normalize_credits(obj) -> tuple[dict, list[str]]:
    """--credits の JSON を検査して揃える。({credit_line, credits, replace_defaults}, 警告)。
    配列だけでもよい（credits の一覧とみなす）。形が違えば ValueError"""
    warns: list[str] = []
    if isinstance(obj, list):
        obj = {"credits": obj}
    if not isinstance(obj, dict):
        raise ValueError("--credits の JSON は {\"credits\": [...]} か配列")
    for k in obj:
        if k not in ("credit_line", "credits", "replace_defaults", "$schema", "comment"):
            warns.append(f"知らない項目を無視した: {k}")
    out: dict = {"credits": []}
    if obj.get("credit_line"):
        out["credit_line"] = str(obj["credit_line"]).strip()
    if obj.get("replace_defaults"):
        out["replace_defaults"] = True
    items = obj.get("credits") or []
    if not isinstance(items, list):
        raise ValueError("credits は配列")
    for i, it in enumerate(items):
        if not isinstance(it, dict):
            raise ValueError(f"credits[{i}] がオブジェクトでない")
        if it.get("omit"):
            if not it.get("key"):
                raise ValueError(f"credits[{i}]: omit には key が要る")
            out["credits"].append({"key": str(it["key"]).strip().lower(), "omit": True})
            continue
        role = str(it.get("role") or "").strip()
        if role not in CREDIT_ROLES:
            raise ValueError(f"credits[{i}]: role は {', '.join(CREDIT_ROLES)} のどれか: {role!r}")
        if not str(it.get("name") or "").strip():
            raise ValueError(f"credits[{i}]: name が無い")
        d: dict = {}
        for k in CREDIT_FIELDS:
            if k == "citation":
                cit = _norm_citation(it.get("citation"))
                if cit:
                    d["citation"] = cit
            elif it.get(k) not in (None, ""):
                d[k] = str(it[k]).strip()
        for k in it:
            if k not in CREDIT_FIELDS and k != "omit":
                warns.append(f"credits[{i}]（{d['name']}）: 知らない項目を無視した: {k}")
        d["key"] = _key_of(d)
        out["credits"].append(d)
    return out, warns


def load_credits_file(path) -> tuple[dict, list[str]]:
    p = Path(path)
    try:
        obj = json.loads(p.read_text())
    except OSError as e:
        raise ValueError(f"--credits を読めない: {p}: {e}")
    except ValueError as e:
        raise ValueError(f"--credits が JSON でない: {p}: {e}")
    out, warns = normalize_credits(obj)
    out["file"] = p.name
    out["sha256"] = hashlib.sha256(p.read_bytes()).hexdigest()
    return out, warns


def set_credits(state: dict, path) -> tuple[bool, list[str]]:
    """--credits の値を state に書く。None なら何もしない、"" なら消す。(変えたか, 警告)"""
    if path is None:
        return False, []
    if str(path).strip() == "":
        had = "credits" in state
        state.pop("credits", None)
        return had, []
    cr, warns = load_credits_file(path)
    changed = state.get("credits") != cr
    state["credits"] = cr
    return changed, warns


def default_credits(prov: dict) -> list[dict]:
    """prep が分かる出典: 入力のグラフ、グラフの作り方、insann の道具とライブラリ"""
    out = []
    src = prov.get("source") or {}
    g = prov.get("graph") or {}
    if src.get("url") or src.get("gfa"):
        d = {"key": "graph", "role": "graph", "name": src.get("gfa") or "input graph"}
        if src.get("url"):
            d["url"] = src["url"]
        if src.get("variant"):
            d["version"] = str(src["variant"])
        if g.get("builder"):
            d["notes"] = f"built with {g['builder']}"
        out.append(d)
    b = (g.get("builder") or "").strip().lower()
    if b in TOOL_CREDITS:
        out.append({"key": f"tool:{b}", "role": "tool", **TOOL_CREDITS[b]})
    for t in (prov.get("annotations") or {}).get("insann_sources") or []:
        nm = (t.get("name") or "")
        low = nm.lower()
        if t.get("kind") == "reference":
            continue
        if low.startswith("dfam"):
            d = {"key": "repeat-library:dfam", "role": "repeat-library", **TOOL_CREDITS["dfam"], "name": nm}
        elif low.split()[0:1] and low.split()[0] in TOOL_CREDITS:
            k = low.split()[0]
            d = {"key": f"tool:{k}", "role": "tool", **TOOL_CREDITS[k]}
        else:
            d = {"key": f"tool:{low}", "role": "tool", "name": nm}
        for k_src, k_dst in (("version", "version"), ("license", "license"), ("url", "url")):
            if t.get(k_src):
                d[k_dst] = t[k_src]
        if not any(x["key"] == d["key"] for x in out):
            out.append(d)
    # 12-11: 遺伝子の正式名と機能の分類（gfunc 工程）の参照データ
    for t in (prov.get("annotations") or {}).get("gfunc_sources") or []:
        nm = t.get("name") or ""
        if nm.startswith("NCBI Gene"):
            k, base = "gene-function:ncbi-gene", TOOL_CREDITS["ncbigene"]
        elif "GO" in nm or "Ontology" in nm:
            k, base = "gene-function:go", TOOL_CREDITS["go"]
        else:
            continue
        ver = t.get("version") or t.get("mtime")
        if any(x["key"] == k for x in out):
            d = next(x for x in out if x["key"] == k)
            if ver and ver not in (d.get("version") or ""): d["version"] = ((d.get("version") + "; ") if d.get("version") else "") + f"{nm} {ver}"
            continue
        out.append({"key": k, "role": "annotation", **base, **({"version": f"{nm} {ver}"} if ver else {})})
    return out


def build_credits(prov: dict, state: dict) -> dict:
    """既定の出典に、利用者の --credits を重ねる。{credits, credit_line?, credits_file?}"""
    user = state.get("credits") or {}
    base = [] if user.get("replace_defaults") else default_credits(prov)
    by = {d["key"]: i for i, d in enumerate(base)}
    for u in user.get("credits") or []:
        k = u.get("key") or _key_of(u)
        if u.get("omit"):
            if k in by:
                base[by[k]] = None
            continue
        if k in by and base[by[k]] is not None:
            merged = dict(base[by[k]]); merged.update(u)
            base[by[k]] = merged
        else:
            by[k] = len(base); base.append(dict(u))
    items = [d for d in base if d]
    # 利用者の並べ方を優先: 利用者が書いたものを先に（書いた順）、残りの既定を後に
    order = {(_key_of(u) if not u.get("key") else u["key"]): i for i, u in enumerate(user.get("credits") or [])}
    items.sort(key=lambda d: (0, order[d["key"]]) if d["key"] in order else (1, 0))
    out: dict = {"credits": items}
    if user.get("credit_line"):
        out["credit_line"] = user["credit_line"]
    else:
        provs = []
        for d in items:
            pv = d.get("provider")
            if pv and d.get("role") != "tool" and pv not in provs:
                provs.append(pv)
        if provs:
            out["credit_line"] = "Data: " + ", ".join(provs)
    if user.get("file"):
        out["credits_file"] = {"file": user["file"], "sha256": user.get("sha256")}
    return out


def label_of(state: dict) -> str | None:
    v = (state.get("provenance") or {}).get("label")
    return v or None


def set_user(state: dict, values: dict) -> list[str]:
    """利用者の項目を state に書く。値が "" なら消す。変えた項目の名前を返す"""
    pv = dict(state.get("provenance") or {})
    changed = []
    for k in USER_KEYS:
        if k not in values or values[k] is None:
            continue
        v = str(values[k]).strip()
        if k == "source_md5" and v and not re.fullmatch(r"[0-9a-fA-F]{32}|[0-9a-fA-F]{64}", v):
            raise ValueError(f"--source-md5 は 16 進 32 桁（md5）か 64 桁（sha256）: {v}")
        if v:
            if pv.get(k) != v:
                pv[k] = v; changed.append(k)
        elif k in pv:
            pv.pop(k); changed.append(k)
    state["provenance"] = pv
    return changed


def patch_manifest(root: Path, name: str, state: dict) -> bool:
    """manifest.json の label と provenance だけを書き直す（sha256 は計算し直さない）。manifest が無ければ False"""
    mp = root / "manifest.json"
    if not mp.exists():
        return False
    man = json.loads(mp.read_text())
    meta = dict(_sqlite_rows(root / f"{name}.db", "SELECT key, value FROM db_meta"))
    man["label"] = label_of(state)
    man["provenance"] = collect(root, name, state, meta)
    tmp = mp.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(man, indent=2, ensure_ascii=False) + "\n")
    tmp.replace(mp)
    return True


# ───────────────────────────── 名前の付け替え ─────────────────────────────

_META_TABLES = ("db_meta", "meta", "read_meta", "read_src", "sources")   # 名前やパスを持ちうる小さな表（実測。.tiled・.trav・.reads・本体）
_META_ROW_LIMIT = 100000


def _remap(s: str, pairs) -> str:
    """文字列の中の古いパスを新しいパスに。pairs = [(古い, 新しい[, 名前か])]。パスの境でだけ置き換える。
    名前の組（<root>/<name>.db）は後ろに .reads などの接尾辞が続いてよい"""
    for pr in pairs:
        old, new = pr[0], pr[1]
        is_name = len(pr) > 2 and pr[2]
        if not old or old == new or old not in s:
            continue
        # 前が文字列の頭か区切り（空白・= : , 引用符）、後ろが / か区切りか文字列の終わり（名前の組は . も）。
        #   別のパスの一部（/x/a/b の /a/b、/a/b2 の /a/b）は置き換えない
        tail = r'(?=[./]|$|[\s,"\'])' if is_name else r'(?=/|$|[\s,"\'])'
        s = re.sub(r'(?:^|(?<=[\s=:,"\']))' + re.escape(old) + tail, lambda _m: new, s)
    return s


def _remap_obj(o, pairs):
    if isinstance(o, str):
        return _remap(o, pairs)
    if isinstance(o, list):
        return [_remap_obj(x, pairs) for x in o]
    if isinstance(o, dict):
        return {k: _remap_obj(v, pairs) for k, v in o.items()}
    return o


def recorded_root(state: dict, name: str) -> str | None:
    """state.json が覚えている出力一式の場所（作ったときの書き方。コンテナでは /home/... のことがある）"""
    st = state.get("stages") or {}
    for o in ((st.get("bundle") or {}).get("outputs") or []):
        if o.endswith("/manifest.json"):
            return o[: -len("/manifest.json")]
    for o in ((st.get("emit") or {}).get("outputs") or []):
        if o.endswith(f"/{name}.db"):
            return o[: -len(f"/{name}.db")]
    for o in ((st.get("emit") or {}).get("outputs") or []) + ((st.get("bundle") or {}).get("outputs") or []):
        return os.path.dirname(o)
    return None


def path_pairs(old_roots, old_name: str, new_root: str, new_name: str):
    """置き換えの組。先に <root>/<name>.db（名前の付いたファイル）、次に <root>（ディレクトリ）"""
    pairs = []
    for r in old_roots:
        pairs.append((f"{r}/{old_name}.db", f"{new_root}/{new_name}.db", True))
    for r in old_roots:
        pairs.append((r, new_root))
    return pairs


def _is_sqlite(p: Path) -> bool:
    try:
        with open(p, "rb") as f:
            return f.read(16) == b"SQLite format 3\x00"
    except OSError:
        return False


def rewrite_sqlite_meta(p: Path, pairs, dry: bool = False) -> list[str]:
    """SQLite のメタ表（_META_TABLES）の文字列の値を書き直す。書き直した "表.列" の一覧"""
    con = sqlite3.connect(str(p))
    done = []
    try:
        tabs = {r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='table'")}
        for t in _META_TABLES:
            if t not in tabs:
                continue
            if con.execute(f'SELECT count(*) FROM (SELECT 1 FROM "{t}" LIMIT {_META_ROW_LIMIT + 1})').fetchone()[0] > _META_ROW_LIMIT:
                continue
            cols = [r[1] for r in con.execute(f'PRAGMA table_info("{t}")')]
            for c in cols:
                rows = con.execute(f'SELECT DISTINCT "{c}" FROM "{t}" WHERE typeof("{c}")=\'text\'').fetchall()
                for (v,) in rows:
                    nv = _remap(v, pairs)
                    if nv != v:
                        if not dry:
                            con.execute(f'UPDATE "{t}" SET "{c}"=? WHERE "{c}"=?', (nv, v))
                        done.append(f"{t}.{c}")
        if not dry:
            con.commit()
    finally:
        con.close()
    return sorted(set(done))


def file_sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()
