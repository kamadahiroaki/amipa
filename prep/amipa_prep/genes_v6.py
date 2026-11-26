#!/usr/bin/env python3
""".genes format 5 → format 6 の変換（genes-v3、2026-11-27。amipa prep upgrade --only genes6）。genes 段を流し直さない。

使い方: genes_v6.py <db>.genes [--tmp DIR] [--threads N] [--no-verify]

- feat ⋈ feature_tok（format 5）を fid の順に流して読み、注釈ファイルごと（facc の fid の範囲。写しは最後）に (gid, fid) で並べて fcol の塊へ（featcols.BlockWriter）
- 他の表・索引は同じ定義で写す（feat・feature_tok・feat_cat・VIEW feature・idx_feat_* は写さない）。gffblk の fids は差分に（G11）
- meta の format を 6 に、max_fid・fcol_rows・fcol_blocks を足す。gene の統計（sqlite_stat1）があれば作り直す（ANALYZE gene）
- 新しいファイルを --tmp（無ければ .genes と同じ場所）に作り、照合（全遺伝子の行の数・抜き取りの行の値・行番号）の後に置き換える
読み書きは順（format 5 の feat・feature_tok を rowid の順に 1 回ずつ）。メモリは注釈ファイル 1 つ分の行（全ゲノム v2 の CAT で数百万行）
"""
import argparse, os, shutil, sqlite3, sys, tempfile, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import featcols, gffstore

SKIP = {"feat", "feature_tok", "feat_cat", "feature"}


def convert(src, tmp=None, threads=1, verify=True, log=print):
    t0 = time.time()
    s = sqlite3.connect(f"file:{src}?mode=ro", uri=True)
    meta = dict(s.execute("SELECT key, value FROM meta"))
    if featcols.is_v6(s): log(f"{src} は既に format 6"); return False
    if meta.get("format") != "5" or not s.execute("SELECT 1 FROM sqlite_master WHERE name='feat'").fetchone():
        raise SystemExit(f"{src} は format 5 でない（format {meta.get('format')}）。genes 段を作り直す")
    d = tempfile.mkdtemp(prefix="genes_v6.", dir=tmp or os.path.dirname(os.path.abspath(src)))
    out = os.path.join(d, "out.genes")
    try:
        o = sqlite3.connect(out); o.execute("PRAGMA journal_mode=OFF"); o.execute("PRAGMA synchronous=OFF"); o.execute("PRAGMA cache_size=-1048576")
        try: o.execute(f"PRAGMA temp_store_directory = '{d}'")
        except sqlite3.Error: pass
        objs = s.execute("SELECT type, name, tbl_name, sql FROM sqlite_master WHERE sql IS NOT NULL AND name NOT LIKE 'sqlite_%' ORDER BY rowid").fetchall()
        tabs = [(n, q) for t, n, tb, q in objs if t == "table" and n not in SKIP]
        idxs = [(n, q) for t, n, tb, q in objs if t == "index" and tb not in SKIP and not n.startswith("idx_feat")]
        for n, q in tabs: o.execute(q)
        o.commit()
        o.execute("ATTACH DATABASE ? AS s", (src,))
        for n, q in tabs:
            if n == "gffblk": continue
            wr = s.execute(f"SELECT 1 FROM sqlite_master WHERE name = ? AND sql LIKE '%WITHOUT ROWID%'", (n,)).fetchone()
            o.execute(f'INSERT INTO main."{n}" SELECT * FROM s."{n}"' + ("" if wr else " ORDER BY rowid"))
        o.commit()
        # gffblk: fids を差分に（txt はそのまま）
        zd = gffstore._zd(); zc = gffstore._zc(int(meta.get("gff_zstd_level", 9))); nb = 0
        for row in s.execute("SELECT b, a, f0, f1, fo, n, l0, l1, txt, fids FROM gffblk ORDER BY b"):
            f = np.frombuffer(zd.decompress(row[9]), np.int32)
            o.execute("INSERT INTO gffblk VALUES (?,?,?,?,?,?,?,?,?,?)", row[:9] + (zc.compress(featcols.encode_fids(f).tobytes()),)); nb += 1
        o.commit(); o.execute("DETACH DATABASE s")
        log(f"表を写した（gffblk {nb:,} 塊、{time.time() - t0:.0f}s）")
        # fcol: 注釈ファイルの fid の範囲ごと（facc の順）と、その後ろ（写し）
        segs = [(f0, f1) for f0, f1 in s.execute("SELECT f0, f1 FROM facc WHERE f0 IS NOT NULL ORDER BY f0")]
        mx = s.execute("SELECT max(fid) FROM feat").fetchone()[0] or 0
        last = segs[-1][1] if segs else 0
        if mx > last: segs.append((last + 1, mx))
        bw = featcols.BlockWriter(o, d, threads=threads)
        SN = featcols.SO_NULL
        fc = s.cursor(); fc.execute("SELECT fid, coalesce(pid, -1), coalesce(sq, -1), coalesce(src, 0), coalesce(ty, 0), start, end, coalesce(sc, 0), coalesce(st, 0), coalesce(ph, 0), "
                                    "coalesce(parent, -1), coalesce(gid, -1), coalesce(lineno, -1), coalesce(sup, 0) FROM feat ORDER BY fid")
        tc = s.cursor(); tc.execute(f"SELECT fid, s0, e0, coalesce(so, {SN}), coalesce(eo, {SN}) FROM feature_tok ORDER BY fid")
        n_all = 0; ts = time.time(); fpend = np.zeros((0, 14), np.int64); tpend = np.zeros((0, 5), np.int64)
        def take(cur, pend, ncol, upto):
            """fid <= upto の行（rowid の順に流して読む）と残り"""
            parts = [pend]
            while not len(parts[-1]) or parts[-1][-1, 0] <= upto:
                rs = cur.fetchmany(500000)
                if not rs: break
                parts.append(np.array(rs, np.int64).reshape(-1, ncol))
            A = np.concatenate(parts) if len(parts) > 1 else parts[0]
            k = int(np.searchsorted(A[:, 0], upto, "right"))
            return A[:k], A[k:]
        for f0, f1 in segs:
            A, fpend = take(fc, fpend, 14, f1); T, tpend = take(tc, tpend, 5, f1)
            if not len(A): continue
            n = len(A); j = np.searchsorted(A[:, 0], T[:, 0]); ok = (j < n) & (A[np.minimum(j, n - 1), 0] == T[:, 0])
            has = np.zeros(n, bool); s0 = np.full(n, -1, np.int64); e0 = s0.copy(); so = s0.copy(); eo = s0.copy()
            jj = j[ok]; has[jj] = True; s0[jj] = T[ok, 1]; e0[jj] = T[ok, 2]; so[jj] = T[ok, 3]; eo[jj] = T[ok, 4]
            bw.add(dict(fid=A[:, 0], pid=A[:, 1], sq=A[:, 2], src=A[:, 3], ty=A[:, 4], start=A[:, 5], end=A[:, 6], sc=A[:, 7], st=A[:, 8], ph=A[:, 9],
                        parent=A[:, 10], gid=A[:, 11], lineno=A[:, 12], sup=A[:, 13], has=has, s0=s0, e0=e0, so=so, eo=eo))
            n_all += n
            if time.time() - ts > 60: log(f"  fcol {n_all:,} 行"); ts = time.time()
        nb_, nr_ = bw.close()
        nf_ = s.execute("SELECT count(*) FROM feat").fetchone()[0]
        if nr_ != nf_: raise SystemExit(f"fcol の行 {nr_:,} が feat の {nf_:,} 行と合わない")
        o.executemany("INSERT OR REPLACE INTO meta VALUES (?,?)", [("format", "6"), ("max_fid", str(bw.max_fid)), ("fcol_rows", str(featcols.BLOCK_ROWS)),
                                                                    ("fcol_blocks", str(nb_)), ("upgraded_from", "5")])
        for n, q in idxs: o.execute(q)
        if s.execute("SELECT 1 FROM sqlite_master WHERE name='sqlite_stat1'").fetchone() and s.execute("SELECT 1 FROM sqlite_stat1 WHERE tbl='gene'").fetchone():
            o.execute("ANALYZE gene")
        o.commit()
        log(f"fcol: 行 {nr_:,}・塊 {nb_:,}（{time.time() - t0:.0f}s）")
        if verify: check(s, o, log)
        o.close(); s.close()
        sz0 = os.path.getsize(src); sz1 = os.path.getsize(out)
        shutil.copyfile(out, src + ".v6.tmp"); os.replace(src + ".v6.tmp", src)
        log(f"→ {src}（{sz0 / 1e9:.2f} → {sz1 / 1e9:.2f} GB、{time.time() - t0:.0f}s）")
        return True
    finally:
        shutil.rmtree(d, ignore_errors=True)


def check(s, o, log, n_gene=2000):
    """照合: 抜き取った遺伝子の行（全列）と feature_tok、fid の行番号が format 5 と同じ"""
    fs = featcols.FeatStore(o); rng = np.random.default_rng(0)
    mg = s.execute("SELECT max(gid) FROM gene").fetchone()[0] or 0
    gids = sorted(set(rng.integers(1, mg + 1, n_gene).tolist())) if mg else []
    bad = 0
    for g in gids:
        a = s.execute("SELECT f.fid, f.pid, f.sq, f.src, f.ty, f.start, f.end, f.sc, f.st, f.ph, f.parent, f.gid, f.lineno, f.sup, t.s0, t.e0, t.so, t.eo "
                      "FROM feat f LEFT JOIN feature_tok t ON t.fid = f.fid WHERE f.gid = ? ORDER BY f.fid", (g,)).fetchall()
        R = fs.rows_gid_range(g, g); o_ = np.argsort(R["fid"]); b = []
        N = lambda x: None if x < 0 else int(x)
        for i in o_.tolist():
            so, eo = int(R["so"][i]), int(R["eo"][i])
            b.append((int(R["fid"][i]), N(R["pid"][i]), N(R["sq"][i]), int(R["src"][i]), int(R["ty"][i]), int(R["start"][i]), int(R["end"][i]), int(R["sc"][i]), int(R["st"][i]),
                      int(R["ph"][i]), N(R["parent"][i]), N(R["gid"][i]), N(R["lineno"][i]), None if int(R["sup"][i]) == 0 else int(R["sup"][i]),
                      *((int(R["s0"][i]), int(R["e0"][i]), None if so == featcols.SO_NULL else so, None if eo == featcols.SO_NULL else eo) if R["has"][i] else (None,) * 4)))
        if a != b: bad += 1
    fids = [r[0] for r in s.execute("SELECT fid FROM feat WHERE lineno IS NOT NULL ORDER BY random() LIMIT 2000")]
    ln5 = dict(s.execute(f"SELECT fid, lineno FROM feat WHERE fid IN ({','.join(map(str, fids)) or '-1'})"))
    ln6 = fs.lineno_of(fids)
    if ln5 != ln6: bad += 1
    if bad: raise SystemExit(f"照合が合わない（{bad}）。変換をやめる（元の .genes はそのまま）")
    log(f"照合: 遺伝子 {len(gids):,} の行と feature_tok、行番号 {len(fids):,} が format 5 と同じ")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("genes"); ap.add_argument("--tmp", default=os.environ.get("TMPDIR", ""))
    ap.add_argument("--threads", type=int, default=int(os.environ.get("NSLOTS", "1") or 1)); ap.add_argument("--no-verify", action="store_true")
    A = ap.parse_args(); t0 = time.time()
    convert(A.genes, A.tmp or None, A.threads, not A.no_verify, log=lambda m: print(f"[{time.time() - t0:7.1f}s] {m}", flush=True))
