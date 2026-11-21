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
  - <db>.rlabel は .reads の大きさで組を確かめるので、詰め直す前と組だったものは meta の reads_size を新しい大きさに書き換える
手順: 元のファイルを node-local の一時領域へ順に写す → 新しいファイル（journal なし）に、node_reads 以外の表は rowid の順に、node_reads は
idx_node_reads の順（並べ替え無し）に 1 回で挿入 → 索引は最後に張る → Lustre へ順に写して置き換える。VACUUM はしない。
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
    ap.add_argument("--min-new-samples", type=int, default=1,
                    help="詰め直し済みの索引に追記されたサンプルがこの数に満たなければ何もしない（既定 1＝追記があれば毎回）。"
                         "詰め直していない追記分は表の末尾に続けて並ぶので、viewer の範囲の読みは 1＋そのサンプル数の塊になる")
    ap.add_argument("--rlabel", help="reads_size を合わせるリードのラベル（既定は出力と同じ名前の .rlabel）")
    a = ap.parse_args(); t0 = time.time(); src = a.reads; out = a.out or src
    if not os.path.exists(src): sys.exit(f"リード索引が無い: {src}")
    if not a.force and out == src:
        q = sqlite3.connect(f"file:{src}?mode=ro", uri=True)
        try:
            m = dict(q.execute("SELECT key, value FROM read_meta")); nch_now = q.execute("SELECT count(*) FROM read_chunk").fetchone()[0]
        except sqlite3.Error: m = {}; nch_now = -1
        q.close()
        if m.get("node_reads_order") == "gfa" and m.get("compacted_chunks") == str(nch_now):
            log(t0, f"詰め直し済み（チャンク {nch_now}、追記なし）→ 何もしない"); return
        if m.get("node_reads_order") == "gfa" and a.min_new_samples > 1:
            q = sqlite3.connect(f"file:{src}?mode=ro", uri=True)
            nnew = q.execute("SELECT count(DISTINCT sample_no) FROM read_chunk WHERE chunk_no >= ?", (int(m.get("compacted_chunks") or 0),)).fetchone()[0]; q.close()
            if nnew < a.min_new_samples:
                log(t0, f"詰め直した後に追記したサンプル {nnew} < --min-new-samples {a.min_new_samples} → 何もしない（追記分は末尾の 1 層として読まれる）"); return
    sz = os.path.getsize(src)
    free = shutil.disk_usage(a.tmp).free
    if free < 2.2 * sz: sys.exit(f"一時領域 {a.tmp} の空き {free / 1e9:.1f} GB が足りない（入力 {sz / 1e9:.1f} GB の 2.2 倍が要る）")
    tmpd = tempfile.mkdtemp(prefix="reads_compact.", dir=a.tmp)
    try:
        loc = os.path.join(tmpd, "src.reads"); new = os.path.join(tmpd, "new.reads")
        shutil.copyfile(src, loc); log(t0, f"写した: {sz / 1e9:.2f} GB → {loc}")
        s = sqlite3.connect(f"file:{loc}?mode=ro", uri=True)
        objs = s.execute("SELECT type, name, tbl_name, sql FROM sqlite_master WHERE sql IS NOT NULL AND name NOT LIKE 'sqlite_%' ORDER BY rowid").fetchall()
        if not any(t == "table" and n == "node_reads" for t, n, _, _ in objs): sys.exit("node_reads が無い")
        cols = [r[1] for r in s.execute("PRAGMA table_info(node_reads)")]
        has_chunk = "chunk_no" in cols
        n_rows = s.execute("SELECT count(*) FROM node_reads").fetchone()[0]
        nch = s.execute("SELECT count(*) FROM read_chunk").fetchone()[0] if has_chunk else 1
        s.close()
        log(t0, f"node_reads {n_rows:,} 行、チャンク {nch}")
        c = sqlite3.connect(f"file:{new}", uri=True, isolation_level=None)   # uri=True でないと ATTACH の file:…?mode=ro が開けない
        c.execute("PRAGMA journal_mode=OFF"); c.execute("PRAGMA synchronous=OFF"); c.execute(f"PRAGMA cache_size=-{a.cache_mb * 1024}")
        c.execute(f"ATTACH 'file:{loc}?mode=ro' AS s")
        c.execute("BEGIN")
        for t, n, tb, sql in objs:
            if t == "table": c.execute(sql)
        for t, n, tb, sql in objs:
            if t != "table": continue
            t1 = time.time()
            if n == "node_reads":
                key = "gfa_id, chunk_no" if has_chunk else "gfa_id"
                plan = " ".join(r[-1] for r in c.execute(f"EXPLAIN QUERY PLAN SELECT * FROM s.node_reads ORDER BY {key}"))
                c.execute(f"INSERT INTO main.node_reads({', '.join(cols)}) SELECT {', '.join(cols)} FROM s.node_reads ORDER BY {key}")
                log(t0, f"  node_reads を ({key}) の順に挿入 {time.time() - t1:.1f} s（{plan}）")
            else:
                c.execute(f"INSERT INTO main.{n} SELECT * FROM s.{n} ORDER BY rowid")
                log(t0, f"  {n} {time.time() - t1:.1f} s")
        if any(n == "read_meta" for t, n, _, _ in objs if t == "table"):
            c.executemany("INSERT OR REPLACE INTO read_meta(key, value) VALUES (?, ?)",
                          [("node_reads_order", "gfa"), ("compacted", time.strftime("%Y-%m-%d %H:%M:%S")), ("compacted_chunks", str(nch))])
        c.execute("COMMIT")
        for t, n, tb, sql in objs:
            if t == "index":
                t1 = time.time(); c.execute(sql); log(t0, f"  索引 {n} {time.time() - t1:.1f} s")
        c.execute("DETACH s"); c.close()
        os.remove(loc)
        nsz = os.path.getsize(new); log(t0, f"新しいファイル {nsz / 1e9:.2f} GB")
        dst_tmp = out + ".compact.tmp"
        shutil.copyfile(new, dst_tmp)
        try: shutil.copymode(src, dst_tmp)
        except OSError: pass
        os.replace(dst_tmp, out)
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
        log(t0, f"→ {out}（{nsz / 1e9:.2f} GB）user {u:.1f} s sys {sy:.1f} s 一時領域の最大 {(sz + nsz) / 1e9:.1f} GB")
    finally:
        shutil.rmtree(tmpd, ignore_errors=True)


if __name__ == "__main__":
    main()
