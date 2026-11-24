#!/usr/bin/env python3
"""GFF の行の塊（.genes format 5、prep/amipa_prep/gffstore.py）の往復の単体試験（2026-11-24）。外部データは要らない（1 秒）。

守るもの:
  ・塊をつなぐと元の行（改行つき）と 1 バイトも違わない（多バイト文字・第 9 列の後ろの TAB・空の列・'#' の行・行番号の順で fid が前後する行）
  ・1 行の読み出し（fid → 塊を 1 つ伸長）が元の行・第 9 列と同じ。'#' の行や無い fid は None
  ・ファイルの中の番号（fids）と fo のずらし、注釈ファイルごとの範囲（facc）
`amipa/tests/run.sh format` から呼ばれる。
"""
import os
import random
import sqlite3
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "prep", "amipa_prep"))
import gffstore  # noqa: E402
import zstandard  # noqa: E402

FAIL = []


def check(cond, label, detail=""):
    print(f"  {'OK  ' if cond else 'NG  '}{label}{('  ' + str(detail)) if detail and not cond else ''}")
    if not cond:
        FAIL.append(label)


def main():
    rnd = random.Random(7)
    con = sqlite3.connect(":memory:")
    con.executescript("""CREATE TABLE facc(a INTEGER PRIMARY KEY, acc TEXT UNIQUE, f0 INTEGER, f1 INTEGER, nfeat INTEGER, b0 INTEGER, b1 INTEGER);
CREATE TABLE gffblk(b INTEGER PRIMARY KEY, a INTEGER, f0 INTEGER, f1 INTEGER, fo INTEGER, n INTEGER, l0 INTEGER, l1 INTEGER, txt BLOB, fids BLOB);
CREATE TABLE feat(fid INTEGER PRIMARY KEY, lineno INTEGER);""")
    expect = {}; lines_of = {}; foff = 0
    for a, (acc, n) in enumerate((("GRCh38", 500), ("S1#1", 0), ("S2#2", 300)), 1):
        rows = []
        for i in range(1, n + 1):
            attrs = f"ID=t{i};Name=β遺伝子{i}" + ("\textra\tcols" if i % 50 == 0 else "") + (";note=" if i % 7 == 0 else "")
            rows.append((i, i + (0 if i % 97 else -3 - i), ["chr1", "src", "exon", i, i + 10, "" if i % 3 else ".", "+", "0", attrs]))
        hdr = [(0, "##gff-version 3"), (150, "#comment mid"), (10 ** 6, "###")]
        rows.sort(key=lambda r: (r[1], r[0]))
        ls = list(gffstore.export_lines(rows, hdr, lambda r: (r[0], r[1], r[2])))
        blocks = gffstore.make_blocks(ls, level=3, block_bytes=rnd.choice((200, 1000, 5000)))
        bmax = con.execute("SELECT coalesce(max(b), 0) FROM gffblk").fetchone()[0]
        con.executemany("INSERT INTO gffblk(a, f0, f1, fo, n, l0, l1, txt, fids) VALUES (?,?,?,?,?,?,?,?,?)",
                        [(a, None if f0 is None else f0 + foff, None if f1 is None else f1 + foff, foff, nn, l0, l1, t, fi) for f0, f1, nn, l0, l1, t, fi in blocks])
        con.executemany("INSERT INTO feat VALUES (?,?)", [(r[0] + foff, r[1]) for r in rows])
        b1 = con.execute("SELECT max(b) FROM gffblk").fetchone()[0]
        con.execute("INSERT INTO facc VALUES (?,?,?,?,?,?,?)", (a, acc, foff + 1 if n else None, foff + n if n else None, n, bmax + 1, b1))
        expect[acc] = "".join(l + "\n" for _, _, l in ls).encode("utf-8")
        for f, _, l in ls:
            if f: lines_of[f + foff] = l
        foff += n
    zd = zstandard.ZstdDecompressor()
    for acc, want in expect.items():
        b0, b1 = con.execute("SELECT b0, b1 FROM facc WHERE acc = ?", (acc,)).fetchone()
        got = b"".join(zd.decompress(con.execute("SELECT txt FROM gffblk WHERE b = ?", (b,)).fetchone()[0]) for b in range(b0, b1 + 1))
        check(got == want, f"{acc}: 塊をつなぐと元の行と同じ（{b1 - b0 + 1} 塊、{len(want):,} バイト）")
    st = gffstore.Store(con)
    bad = [f for f, l in lines_of.items() if st.line_of(f) != l]
    check(not bad, f"1 行の読み出し（{len(lines_of)} 行、fid → 塊）", bad[:5])
    at = st.attrs_of(lines_of)
    bad = [f for f, l in lines_of.items() if at.get(f) != l.split("\t", 8)[8]]
    check(not bad, "第 9 列（後ろの TAB も含む）", bad[:5])
    check(st.line_of(0) is None and st.line_of(foff + 10) is None, "'#' の行・無い fid は None")
    it = list(st.iter_acc(3)); check([l for _, l in it] == expect["S2#2"].decode().split("\n")[:-1], "iter_acc の順と行")
    check(gffstore.id_from_attrs("ID=a;Name=b;ID=c") == "c" and gffstore.id_from_attrs("Name=x") is None, "id_from_attrs（後の ID=）")
    cv, sup = gffstore.cat_values("ID=t;frameshift=False;valid_start=True;valid_stop=nan;proper_orf=True;paralogy=A-1,B-2;transcript_support_level=NA;rna_support=N/A;reference_support=True")
    check(cv == (0, 1, None, 1, 2, None, None, None) and sup == 4, "CAT の数値の属性", (cv, sup))
    print(f"test_gffstore: {'NG ' + str(len(FAIL)) if FAIL else 'OK'}")
    sys.exit(1 if FAIL else 0)


if __name__ == "__main__":
    main()
