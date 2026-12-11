#!/usr/bin/env python3
"""リード索引 <db>.reads の転置索引 node_reads を (gfa_id, chunk_no) の順に詰め直す（2026-11-21、scale）。

使い方: reads_compact.py <db>.reads [--out PATH（既定は置き換え）] [--tmp DIR]

なぜ: node_reads はチャンク（＝サンプル、追記の単位）の順に追記されるので、viewer の `WHERE gfa_id BETWEEN ? AND ?` は
索引 (gfa_id, chunk_no) から表の行を引くとき、チャンクの数だけ離れた場所を読む（サンプル数に比例）。詰め直した後は同じ範囲の行が
rowid でも隣り合い、表のページを 1 か所で続けて読む。

形は変えない（表・列・索引の名前と定義は同じ。rowid の表のまま）。変わるのは node_reads の行の rowid（＝物理的な並び）だけ。
  - viewer の SQL（gfa_id の等号と BETWEEN、ORDER BY chunk_no）はそのまま動く
  - `reads_attach.py --append` は従来どおり表の末尾に新しいチャンクの行を足す（詰め直し済みの本体は動かない）。追記の後にもう一度この段を流すと 1 つにまとまる
  - read_meta に node_reads_order=gfa を書く。reads_xdepth.py はこれを見て、チャンクの順に読む前提の処理の前にチャンクごとに分け直す
  - 集計の表を形式 2 に直す（read_meta の aux_format=2）: edge_read_support(source TEXT, target TEXT, support) の両向き 2 行＋idx_ers →
    edge_reads(a, b, support) WITHOUT ROWID（a<b の葉の GFA id、1 辺 1 行）、read_cov(node_name TEXT PK) → leaf_cov(gfa_id INTEGER PK)。
    viewer・tile_index・reads_attach --append はどちらの形も読む。--keep-aux で形式 1 のまま
  - <db>.rlabel は .reads の大きさで組を確かめるので、詰め直す前と組だったものは meta の reads_size を新しい大きさに書き換える
手順: 元のファイルを node-local の一時領域へ順に写す → 出力先の隣（Lustre）の新しいファイル（journal なし）に、node_reads 以外の表は rowid の順に、node_reads は
idx_node_reads の順（並べ替え無し）に 1 回で挿入 → 索引は最後に張る → 置き換える。VACUUM はしない。
速い経路（reads-fast 11-26、reads_core.compact_node_reads があり node_reads に chunk_no があるとき）: 写さずに元を読む。node_reads を rowid の順に
1 回見て (gfa_id, chunk_no) の昇順の連なり（run。詰め直した本体＋追記ごとの塊）に分け、run ごとの順読みを併合して node_reads と idx_node_reads の
ページを直接書く（btree.rs）。INSERT … ORDER BY（索引で引く）と CREATE INDEX（全行の並べ替え）が無くなる。表の中身は同じ。
"""
import argparse, os, shutil, sqlite3, sys, tempfile, time


def log(t0, m): print(f"[{time.time() - t0:7.1f}s] {m}", flush=True)


def _times():
    t = os.times(); return t.user + t.children_user, t.system + t.children_system


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("reads"); ap.add_argument("--out", help="出力（既定は入力を置き換える）")
    ap.add_argument("--tmp", default=os.environ.get("TMPDIR", "/tmp"), help="node-local の一時領域（入力と出力の 2 つ分の空きが要る）")
    ap.add_argument("--cache-mb", type=int, default=2048)
    ap.add_argument("--force", action="store_true", help="詰め直し済みでも作り直す")
    ap.add_argument("--keep-aux", action="store_true", help="集計の表（edge_read_support・read_cov）を形式 1 のまま写す（既定は形式 2 に直す）")
    ap.add_argument("--min-new-samples", type=int, default=1,
                    help="詰め直し済みの索引に追記されたサンプルがこの数に満たなければ何もしない（既定 1＝追記があれば毎回）。"
                         "詰め直していない追記分は表の末尾に続けて並ぶので、viewer の範囲の読みは 1＋そのサンプル数の塊になる")
    ap.add_argument("--rlabel", help="reads_size を合わせるリードのラベル（既定は出力と同じ名前の .rlabel）")
    ap.add_argument("--slow", action="store_true", help="以前の経路（node-local に写して INSERT … ORDER BY と CREATE INDEX）")
    a = ap.parse_args(); t0 = time.time(); src = a.reads; out = a.out or src
    if not os.path.exists(src): sys.exit(f"リード索引が無い: {src}")
    if not a.force and out == src:
        q = sqlite3.connect(f"file:{src}?mode=ro", uri=True)
        try:
            m = dict(q.execute("SELECT key, value FROM read_meta")); nch_now = q.execute("SELECT count(*) FROM read_chunk").fetchone()[0]
            old_aux = q.execute("SELECT count(*) FROM sqlite_master WHERE type='table' AND name IN ('edge_read_support','read_cov')").fetchone()[0]
        except sqlite3.Error: m = {}; nch_now = -1; old_aux = 0
        q.close()
        if m.get("node_reads_order") in ("gfa", "blk") and m.get("compacted_chunks") == str(nch_now) and (a.keep_aux or not old_aux):
            log(t0, f"詰め直し済み（チャンク {nch_now}、追記なし）→ 何もしない"); return
        if m.get("node_reads_order") in ("gfa", "blk") and a.min_new_samples > 1:
            q = sqlite3.connect(f"file:{src}?mode=ro", uri=True)
            nnew = q.execute("SELECT count(DISTINCT sample_no) FROM read_chunk WHERE chunk_no >= ?", (int(m.get("compacted_chunks") or 0),)).fetchone()[0]; q.close()
            if nnew < a.min_new_samples:
                log(t0, f"詰め直した後に追記したサンプル {nnew} < --min-new-samples {a.min_new_samples} → 何もしない（追記分は末尾の 1 層として読まれる）"); return
    sz = os.path.getsize(src)
    fast = None
    if not a.slow:
        try:
            import reads_core
            if hasattr(reads_core, "compact_node_reads"):
                q = sqlite3.connect(f"file:{src}?mode=ro", uri=True)
                has_idx = q.execute("SELECT 1 FROM sqlite_master WHERE type='index' AND name='idx_node_reads' AND tbl_name='node_reads'").fetchone()
                if has_idx and "chunk_no" in {r[1] for r in q.execute("PRAGMA table_info(node_reads)")}: fast = reads_core
                q.close()
        except ImportError:
            fast = None
    free = shutil.disk_usage(a.tmp).free
    if fast is None and free < 1.2 * sz: sys.exit(f"一時領域 {a.tmp} の空き {free / 1e9:.1f} GB が足りない（入力 {sz / 1e9:.1f} GB の 1.2 倍が要る）")
    tmpd = tempfile.mkdtemp(prefix="reads_compact.", dir=a.tmp)
    os.environ["SQLITE_TMPDIR"] = tmpd    # 索引を張るときの並べ替えの一時ファイルは node-local に
    # 新しいファイルは出力先の隣（Lustre）に直接書く（scale, 11-21）。node-local に要るのは元の写しだけ（1 倍）。
    # 挿入はキーの順・索引は後で張るので、書き込みはほぼ順になる。100 GB を超えるなら 8 本の OST に分ける
    new = out + ".compact.tmp"
    try:
        if os.path.exists(new): os.remove(new)
        if sz > 100e9:
            import subprocess
            try:   # コンテナの中には lfs が無い（release-2612: v2 の追記で FileNotFoundError になって段が落ちた）
                r = subprocess.run(["lfs", "setstripe", "-c", "8", new], capture_output=True, text=True)
                log(t0, f"stripe 8 で作る: {new}" if r.returncode == 0 else f"lfs setstripe に失敗（{r.stderr.strip()}）→ 既定の stripe")
            except OSError as e:
                log(t0, f"lfs を使えない（{e}）→ 既定の stripe")
        if fast is None:
            loc = os.path.join(tmpd, "src.reads")
            shutil.copyfile(src, loc); log(t0, f"写した: {sz / 1e9:.2f} GB → {loc}")
        else:
            loc = os.path.abspath(src)   # 速い経路は run ごとの順読みなので写さない
        s = sqlite3.connect(f"file:{loc}?mode=ro", uri=True)
        objs = s.execute("SELECT type, name, tbl_name, sql FROM sqlite_master WHERE sql IS NOT NULL AND name NOT LIKE 'sqlite_%' ORDER BY rowid").fetchall()
        # 形式 3（node_reads_blk、12-11）は rowid（塊, チャンク）の表なので、ほかの表と同じく rowid の順に写せば詰め直しになる（追記した行は B 木の途中に入る）
        blk = any(t == "table" and n == "node_reads_blk" for t, n, _, _ in objs)
        if not blk and not any(t == "table" and n == "node_reads" for t, n, _, _ in objs): sys.exit("node_reads が無い")
        cols = [r[1] for r in s.execute("PRAGMA table_info(node_reads)")] if not blk else []
        has_chunk = blk or "chunk_no" in cols
        n_rows = s.execute("SELECT count(*) FROM " + ("node_reads_blk" if blk else "node_reads")).fetchone()[0]
        nch = s.execute("SELECT count(*) FROM read_chunk").fetchone()[0] if has_chunk else 1
        tabs = {n for t, n, _, _ in objs if t == "table"}
        # 集計の表を形式 2 に直す（scale, 11-21）: edge_read_support(名前・両向き 2 行＋idx_ers) → edge_reads(a<b の葉 id、1 辺 1 行、WITHOUT ROWID)、
        # read_cov(node_name PK＋自動索引) → leaf_cov(gfa_id INTEGER PRIMARY KEY)。中身（支持・深さ・分子）は同じ
        conv = set() if a.keep_aux else ({"edge_read_support", "read_cov"} & tabs) - {"edge_reads", "leaf_cov"}
        s.close()
        log(t0, f"{'node_reads_blk' if blk else 'node_reads'} {n_rows:,} 行、チャンク {nch}" + (f"、形式 2 に直す: {', '.join(sorted(conv))}" if conv else ""))
        c = sqlite3.connect(f"file:{new}", uri=True, isolation_level=None)   # uri=True でないと ATTACH の file:…?mode=ro が開けない
        c.execute("PRAGMA journal_mode=OFF"); c.execute("PRAGMA synchronous=OFF"); c.execute(f"PRAGMA cache_size=-{a.cache_mb * 1024}")
        c.execute(f"ATTACH 'file:{loc}?mode=ro' AS s")
        c.execute("BEGIN")
        for t, n, tb, sql in objs:
            if t == "table" and n not in conv: c.execute(sql)
        for t, n, tb, sql in objs:
            if t != "table" or n in conv: continue
            t1 = time.time()
            if n == "node_reads" and fast is not None:
                continue   # 後でページを直接書く
            if n == "node_reads":
                key = "gfa_id, chunk_no" if has_chunk else "gfa_id"
                plan = " ".join(r[-1] for r in c.execute(f"EXPLAIN QUERY PLAN SELECT * FROM s.node_reads ORDER BY {key}"))
                c.execute(f"INSERT INTO main.node_reads({', '.join(cols)}) SELECT {', '.join(cols)} FROM s.node_reads ORDER BY {key}")
                log(t0, f"  node_reads を ({key}) の順に挿入 {time.time() - t1:.1f} s（{plan}）")
            else:
                order = "" if "WITHOUT ROWID" in (sql or "").upper() else " ORDER BY rowid"   # WITHOUT ROWID は主キーの順に流れる
                c.execute(f"INSERT INTO main.{n} SELECT * FROM s.{n}{order}")
                log(t0, f"  {n} {time.time() - t1:.1f} s")
        NID = "CASE WHEN {c} GLOB 'n[0-9]*' THEN CAST(substr({c}, 2) AS INTEGER) END"
        if "edge_read_support" in conv:
            t1 = time.time()
            c.execute("CREATE TABLE edge_reads(a INTEGER, b INTEGER, support INTEGER, PRIMARY KEY(a, b)) WITHOUT ROWID")
            c.execute(f"INSERT INTO edge_reads SELECT a, b, max(support) FROM (SELECT {NID.format(c='source')} AS a, {NID.format(c='target')} AS b, support "
                      "FROM s.edge_read_support) WHERE a < b GROUP BY a, b ORDER BY a, b")
            log(t0, f"  edge_read_support → edge_reads {time.time() - t1:.1f} s")
        if "read_cov" in conv:
            t1 = time.time()
            c.execute("CREATE TABLE leaf_cov(gfa_id INTEGER PRIMARY KEY, depth REAL, cov_bases INTEGER)")
            c.execute(f"INSERT INTO leaf_cov SELECT g, depth, cov_bases FROM (SELECT {NID.format(c='node_name')} AS g, depth, cov_bases FROM s.read_cov) "
                      "WHERE g IS NOT NULL ORDER BY g")
            log(t0, f"  read_cov → leaf_cov {time.time() - t1:.1f} s")
        if any(n == "read_meta" for t, n, _, _ in objs if t == "table"):
            kv = [("node_reads_order", "blk" if blk else "gfa"), ("compacted", time.strftime("%Y-%m-%d %H:%M:%S")), ("compacted_chunks", str(nch))]
            if conv or {"edge_reads", "leaf_cov"} & tabs: kv.append(("aux_format", "2"))
            c.executemany("INSERT OR REPLACE INTO read_meta(key, value) VALUES (?, ?)", kv)
        c.execute("COMMIT")
        for t, n, tb, sql in objs:
            if t == "index" and tb not in conv:
                t1 = time.time(); c.execute(sql)
                if fast is not None and n == "idx_node_reads":
                    # 空の表と索引の根のページへ、併合した node_reads と索引のページを差し込む
                    rt = c.execute("SELECT rootpage FROM main.sqlite_master WHERE name='node_reads'").fetchone()[0]
                    ri = c.execute("SELECT rootpage FROM main.sqlite_master WHERE name='idx_node_reads'").fetchone()[0]
                    c.execute("DETACH s"); c.close()
                    nr, nrun, tt, ti = fast.compact_node_reads(loc, new, int(rt), int(ri), tmpd)
                    if nr != n_rows: sys.exit(f"詰め直した node_reads の行数が合わない（{nr:,} / {n_rows:,}）")
                    log(t0, f"  node_reads {nr:,} 行（run {nrun} 本）をページで {tt:.1f} s・idx_node_reads {ti:.1f} s")
                    c = sqlite3.connect(f"file:{new}", uri=True, isolation_level=None)
                    c.execute("PRAGMA journal_mode=OFF"); c.execute("PRAGMA synchronous=OFF"); c.execute(f"PRAGMA cache_size=-{a.cache_mb * 1024}")
                    c.execute(f"ATTACH 'file:{loc}?mode=ro' AS s")
                else:
                    log(t0, f"  索引 {n} {time.time() - t1:.1f} s")
        c.execute("DETACH s"); c.close()
        if fast is None: os.remove(loc)
        nsz = os.path.getsize(new); log(t0, f"新しいファイル {nsz / 1e9:.2f} GB（{new}）")
        try: shutil.copymode(src, new)
        except OSError: pass
        os.replace(new, out)
        # リードのラベル <db>.rlabel は .reads と組かを大きさ（meta の reads_size）で確かめている（viewer の msaReads.ts）。
        # 詰め直しで大きさが変わるので、詰め直す前の .reads と組だったラベルは、新しい大きさに書き換える（整列 id は変わらない）
        for lp in dict.fromkeys([out[:-len(".reads")] + ".rlabel" if out.endswith(".reads") else None, a.rlabel]):
            if not lp or not os.path.exists(lp): continue
            L = sqlite3.connect(lp)
            r = L.execute("SELECT value FROM meta WHERE key='reads_size'").fetchone()
            if r and str(r[0]) == str(sz):
                L.execute("UPDATE meta SET value=? WHERE key='reads_size'", (str(nsz),)); L.commit(); log(t0, f"  {lp}: reads_size {sz} → {nsz}")
            elif r: log(t0, f"  {lp}: 詰め直す前の .reads と組でない（reads_size {r[0]}）ので触らない")
            L.close()
        u, sy = _times()
        log(t0, f"→ {out}（{nsz / 1e9:.2f} GB）user {u:.1f} s sys {sy:.1f} s " + ("一時領域（node-local）の最大 {:.1f} GB＋索引の並べ替え".format(sz / 1e9) if fast is None else "速い経路（写さない・node_reads と idx_node_reads はページで直接）"))
    finally:
        shutil.rmtree(tmpd, ignore_errors=True)
        if os.path.exists(new): os.remove(new)   # 途中で落ちたときの書きかけ


if __name__ == "__main__":
    main()
