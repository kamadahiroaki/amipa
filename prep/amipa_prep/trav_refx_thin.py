#!/usr/bin/env python3
"""全体表示の参照の位置の点の間引き <db>.refx.thin（2026-11-28、linear-speed）。

使い方: trav_refx_thin.py <db>.refx [--out <db>.refx.thin] [--every 64]

なぜ: Linear の見出しの参照の位置（refpts）は、範囲に掛かる参照の行の点を .refx から全部読み、そこから 1 行 2,048 点に間引く。
全体表示ではヒト v2 で参照の点を 1,000 万点以上読み（.refx 4.2 GB、cold で 30 秒超）、使うのはそのうち 2 万点足らず。
.refx の点をパスごとに bp の順で every 個に 1 個（と各パスの最後の点）だけ残した表を作り、viewer は間引いた表だけで 1 行 2,048 点が足りる広い範囲
（間引いた表で数えた点が 2,048 以上）のときだけこちらを読む。狭い範囲は従来どおり .refx を読む（同じ点）。

ファイル: SQLite。refx(pid, bp, x, ti) PRIMARY KEY (pid, bp) WITHOUT ROWID（.refx と同じ形）、meta(key, value)（every・refx_size）。
viewer は meta の refx_size が今の .refx の大きさと合うときだけ使う。
"""
import argparse, os, sqlite3, time


def build(refx: str, out: str, every: int = 64, log=print) -> None:
    t0 = time.time(); size = os.path.getsize(refx)
    src = sqlite3.connect(f"file:{refx}?mode=ro", uri=True); src.execute("PRAGMA cache_size=-262144")
    tmp = out + ".tmp"
    if os.path.exists(tmp): os.remove(tmp)
    dst = sqlite3.connect(tmp); dst.execute("PRAGMA journal_mode=OFF"); dst.execute("PRAGMA synchronous=OFF")
    dst.execute("CREATE TABLE refx(pid INTEGER, bp INTEGER, x INTEGER, ti INTEGER, PRIMARY KEY(pid, bp)) WITHOUT ROWID")
    dst.execute("CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT)")
    n_in = n_out = 0; pid = None; k = 0; last = None; buf = []
    for r in src.execute("SELECT pid, bp, x, ti FROM refx ORDER BY pid, bp"):   # 主キーの順（表を前から順に読む）
        n_in += 1
        if r[0] != pid:
            if last is not None and (k - 1) % every != 0: buf.append(last)   # 前のパスの最後の点
            pid = r[0]; k = 0
        if k % every == 0: buf.append(r)
        last = r; k += 1
        if len(buf) >= 100000: dst.executemany("INSERT INTO refx VALUES (?,?,?,?)", buf); n_out += len(buf); buf = []
    if last is not None and (k - 1) % every != 0: buf.append(last)
    if buf: dst.executemany("INSERT INTO refx VALUES (?,?,?,?)", buf); n_out += len(buf)
    src.close()
    if os.path.getsize(refx) != size: raise SystemExit(".refx が読んでいる間に変わった")
    dst.executemany("INSERT INTO meta VALUES (?,?)", [("format", "1"), ("every", str(every)), ("refx_size", str(size)), ("rows_in", str(n_in)), ("rows", str(n_out)), ("built", time.strftime("%Y-%m-%d %H:%M:%S"))])
    dst.commit(); dst.close(); os.replace(tmp, out)
    log(f"refx.thin: {os.path.basename(out)} 点 {n_in:,} → {n_out:,}（{os.path.getsize(out) / 1e6:.1f} MB）{time.time() - t0:.1f} s")


def current(refx: str, out: str) -> bool:
    try:
        c = sqlite3.connect(f"file:{out}?mode=ro", uri=True); m = dict(c.execute("SELECT key, value FROM meta")); c.close()
        return m.get("format") == "1" and m.get("refx_size") == str(os.path.getsize(refx))
    except Exception:
        return False


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("refx"); ap.add_argument("--out"); ap.add_argument("--every", type=int, default=64); ap.add_argument("--force", action="store_true")
    a = ap.parse_args(); out = a.out or a.refx + ".thin"
    if current(a.refx, out) and not a.force: print("refx.thin: 既にある（.refx と組）"); return
    build(a.refx, out, a.every)


if __name__ == "__main__":
    main()
