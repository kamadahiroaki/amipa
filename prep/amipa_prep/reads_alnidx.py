#!/usr/bin/env python3
"""整列 id → (サンプル, GAF の非圧縮オフセット) の固定幅の配列 <db>.reads.aln（2026-11-28、linear-speed）。

使い方: reads_alnidx.py <db>.reads [--out <db>.reads.aln]

なぜ: viewer の塩基の段は、選んだ整列（1 窓で最大 サンプル × 40 本）の GAF の行の位置を .reads の read_aln から 1 件ずつ引く。
B-tree をたどる読みが整列ごとにあり、cold の Lustre では 1 窓で 8〜10 秒かかった（ヒト v2、10 サンプル × 40 本）。
固定幅の配列なら 1 整列 8 バイトを位置で読める。viewer は読む位置を先に並べて非同期で読み始め（libuv のスレッドで並列）、それから同期で読む。

形（little endian）:
  先頭 4,096 バイト … JSON の見出し（残りは空白）。{"format": 1, "n": N, "reads_size": .reads の大きさ, "pack": "sample<<48|voff", "absent": 2^64-1}
  その後 … uint64 × (N + 1)。添字＝整列 id（1 始まり。0 は使わない）。値＝sample_no << 48 | voff。read_aln に無い整列は 2^64-1
.reads は変えない（.rlabel は .reads の大きさで組を確かめるので、.reads に表を足すと組が外れる）。viewer は見出しの reads_size が
今の .reads の大きさと合うときだけ使い、無い・合わないときは従来どおり read_aln を引く。
"""
import argparse, json, os, sqlite3, sys, time

import numpy as np

HEAD = 4096
ABSENT = np.uint64(0xFFFFFFFFFFFFFFFF)


def build(reads: str, out: str, log=print) -> dict:
    # 12-11（reads-robust）: 配列を丸ごとメモリに作らず、整列 id の順に流して書く（以前は 8 バイト × 整列数を確保した。
    #   ショートリード 30x は 1 サンプル 6 億整列 = 4.8 GB、10 サンプルで 48 GB になり、prep の仮想メモリの上限を超えた）。
    #   出力はバイト単位で以前と同じ（見出しの built を除く）。見出しは最後に先頭へ書く
    t0 = time.time(); size = os.path.getsize(reads)
    c = sqlite3.connect(f"file:{reads}?mode=ro", uri=True); c.execute("PRAGMA cache_size=-262144")
    n = int(c.execute("SELECT COALESCE(MAX(aln_id), 0) FROM read_aln").fetchone()[0])
    mx_s, mx_v = 0, 0; cnt = 0; B = 1 << 20
    tmp = out + ".tmp"
    with open(tmp, "wb") as f:
        f.write(b" " * HEAD)
        nxt = 0   # 次に書く添字
        def gap(upto):   # [nxt, upto) を 2^64-1 で埋める（大きな穴も一定のメモリで）
            nonlocal nxt
            while nxt < upto:
                k = min(upto - nxt, B); np.full(k, ABSENT, dtype="<u8").tofile(f); nxt += k
        cur = c.execute("SELECT aln_id, sample_no, voff FROM read_aln ORDER BY aln_id")   # rowid の順（表を前から順に読む）
        while True:
            rows = cur.fetchmany(B)
            if not rows: break
            a = np.asarray(rows, dtype=np.int64)
            ids, sn, vo = a[:, 0], a[:, 1], a[:, 2]
            if sn.min() < 0 or vo.min() < 0: raise SystemExit("負の sample_no / voff がある")
            if ids[0] < nxt or (ids.size > 1 and (np.diff(ids) <= 0).any()): raise SystemExit("read_aln の aln_id が昇順でない")
            mx_s = max(mx_s, int(sn.max())); mx_v = max(mx_v, int(vo.max()))
            if mx_s >= 1 << 16 or mx_v >= 1 << 48: raise SystemExit(f"sample_no {mx_s} か voff {mx_v} が 16 / 48 ビットに収まらない")
            gap(int(ids[0]))
            seg = np.full(int(ids[-1]) - nxt + 1, ABSENT, dtype="<u8")
            seg[ids - nxt] = (sn.astype(np.uint64) << np.uint64(48)) | vo.astype(np.uint64)
            seg.tofile(f); nxt = int(ids[-1]) + 1; cnt += len(rows)
        gap(n + 1)
        c.close()
        if os.path.getsize(reads) != size: raise SystemExit(".reads が読んでいる間に変わった")
        hdr = dict(format=1, n=n, rows=cnt, reads_size=size, pack="sample<<48|voff", absent=int(ABSENT), built=time.strftime("%Y-%m-%d %H:%M:%S"))
        hb = json.dumps(hdr).encode(); assert len(hb) < HEAD
        f.seek(0); f.write(hb + b" " * (HEAD - len(hb)))
    if os.path.getsize(tmp) != HEAD + 8 * (n + 1): raise SystemExit(f"{tmp}: 大きさが合わない")
    os.replace(tmp, out)
    log(f"reads.aln: {os.path.basename(out)} 整列 {cnt:,}（最大 id {n:,}）{(HEAD + 8 * (n + 1)) / 1e6:.1f} MB {time.time() - t0:.1f} s")
    return hdr


def current(reads: str, out: str) -> bool:
    """既にあって .reads と組か"""
    try:
        with open(out, "rb") as f: h = json.loads(f.read(HEAD).decode().strip())
        return h.get("format") == 1 and h.get("reads_size") == os.path.getsize(reads) and os.path.getsize(out) == HEAD + 8 * (h["n"] + 1)
    except Exception:
        return False


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("reads"); ap.add_argument("--out"); ap.add_argument("--force", action="store_true")
    a = ap.parse_args(); out = a.out or a.reads + ".aln"
    if current(a.reads, out) and not a.force: print("reads.aln: 既にある（.reads と組）"); return
    build(a.reads, out)


if __name__ == "__main__":
    main()
