#!/usr/bin/env python3
"""ノードの列ファイル `<db>.ncol`（2026-11-21 seqio x8 B）。

本体 DB の nodes 表のうち、前処理の後の段（annotate など）が全行を読む列だけを、行の順（rowid の順）に並べた生の配列で持つ。
本体の nodes は SQLite の B 木の中で葉のページが散っていて、全行を読むには内部ページを辿ってから葉を拾い読みする必要があった
（全ゲノムの冷えた状態で 230–340 s）。この列ファイルは要る列だけを先頭から順に読めばよい（np.fromfile）。

形式（版 1）:
  - 先頭: 11 バイトの印 b"AMIPA-NCOL\\n"、続けて見出しの JSON の長さ（u32、リトルエンディアン）、見出しの JSON（UTF-8）。
    ここまでを 4096 バイトの倍数に 0 で埋める。
  - 列: 見出しの columns の順に、それぞれ 4096 バイトの境界から nrows 個の生の配列（リトルエンディアン）。
    行 i（0 始まり）は nodes の rowid = i + 1。rowid は 1..nrows の連番であること（emit の書き方）。
  - 見出しの JSON: format "amipa-ncol"、version 1、nrows、
    layers [[layer_index, 最初の rowid, 行の数], ...]（層の順に rowid が並ぶとき）、
    columns [{name, dtype, offset, null}, ...]、source（作った物と、そのときの本体の nodes の行の数）。
  - 値: 整数の列の NULL は -1。実数の列の NULL は NaN。
    名前の列（node_name・parent_name）は「種類 × 2^40 ＋ 番号」の整数（種類 n=0, G=1, S=2。"n123" → 123、"G45" → 2^40 + 45）。
    名前がこの形でない行がある DB には作らない。

使い方:
  ncol.py build <db> [--out <db>.ncol]   既存の DB から 1 回の順読みで作る（emit をやり直さずに足すため）
  ncol.py check <db> [--ncol P] [--full]  本体と合っているか（--full は全行を本体の順読みと比べる）
  ncol.py info <ncol>
"""
import json
import os
import struct
import subprocess
import sys
import time

import numpy as np

MAGIC = b"AMIPA-NCOL\n"
ALIGN = 4096
VERSION = 1
SH = 1 << 40
# 列の名前・型・本体での種類（sqlite_seqscan の int / name / real）
COLS = (("layer_index", "<i2", "int"), ("node_name", "<i8", "name"), ("parent_name", "<i8", "name"),
        ("ref_contig_id", "<i4", "int"), ("ref_bp", "<i8", "int"), ("ref_bp_end", "<i8", "int"),
        ("ref_multi", "<i1", "int"), ("xCoord", "<f8", "real"), ("yCoord", "<f8", "real"))
KIND = {c: k for c, _, k in COLS}


def path_of(db):
    return str(db) + ".ncol"


def _align(x):
    return -(-x // ALIGN) * ALIGN


def _stripe(path, nbytes, log=None):
    """Lustre の上の大きなファイルは 8 台の OST に分ける（作る前に。1 台に載ると混んだときに桁で遅くなる）"""
    if nbytes < (1 << 30):
        return
    try:
        fs = subprocess.run(["stat", "-f", "-c", "%T", os.path.dirname(os.path.abspath(path))], capture_output=True, text=True).stdout.strip()
        if fs != "lustre":
            return
        r = subprocess.run(["lfs", "setstripe", "-c", "8", path], capture_output=True, text=True)
        if log:
            log(f"  lfs setstripe -c 8 {path}: {'ok' if r.returncode == 0 else r.stderr.strip()}")
    except OSError:
        pass


class Writer:
    """列を 1 本ずつ書く（全列を同時にメモリに持たない）。.tmp に書いて close で置き換える"""

    def __init__(self, path, nrows, layers, source, log=None):
        self.path = path; self.tmp = path + ".tmp"; self.n = int(nrows); self.done = set()
        cols = []
        hdr = {"format": "amipa-ncol", "version": VERSION, "nrows": self.n,
               "layers": [[int(a), int(b), int(c)] for a, b, c in layers], "columns": cols, "source": source}
        # 見出しの長さが決まらないと列の位置が決まらないので、位置を仮に入れて大きさを測ってから決める
        for c, dt, k in COLS:
            cols.append({"name": c, "dtype": dt, "offset": 0, "null": "NaN" if k == "real" else -1})
        off = _align(len(MAGIC) + 4 + len(json.dumps(hdr).encode()) + 64)
        for e in cols:
            e["offset"] = off; off = _align(off + self.n * np.dtype(e["dtype"]).itemsize)
        self.size = off; self.hdr = hdr
        js = json.dumps(hdr, ensure_ascii=False).encode()
        assert len(MAGIC) + 4 + len(js) <= cols[0]["offset"]
        if os.path.exists(self.tmp):
            os.unlink(self.tmp)
        _stripe(self.tmp, self.size, log)
        self.f = open(self.tmp, "r+b" if os.path.exists(self.tmp) else "wb")
        self.f.truncate(0)
        self.f.write(MAGIC + struct.pack("<I", len(js)) + js)
        self.off = {e["name"]: (e["offset"], e["dtype"]) for e in cols}

    def put(self, name, arr):
        off, dt = self.off[name]
        a = np.ascontiguousarray(arr, dtype=dt)
        if a.shape != (self.n,):
            raise ValueError(f"{name}: 行の数 {a.shape} が {self.n} でない")
        self.f.seek(off); a.tofile(self.f); self.done.add(name)

    def close(self):
        miss = [c for c, _, _ in COLS if c not in self.done]
        if miss:
            self.f.close(); os.unlink(self.tmp)
            raise ValueError(f"書いていない列: {miss}")
        self.f.truncate(self.size); self.f.flush(); os.fsync(self.f.fileno()); self.f.close()
        os.replace(self.tmp, self.path)


class Ncol:
    def __init__(self, path):
        self.path = path
        with open(path, "rb") as f:
            m = f.read(len(MAGIC) + 4)
            if m[:len(MAGIC)] != MAGIC:
                raise ValueError(f"{path} は ncol でない")
            ln = struct.unpack("<I", m[len(MAGIC):])[0]
            self.hdr = json.loads(f.read(ln).decode())
        if self.hdr.get("version") != VERSION:
            raise ValueError(f"ncol の版 {self.hdr.get('version')} は読めない（{VERSION} だけ）")
        self.n = int(self.hdr["nrows"])
        self.cols = {e["name"]: e for e in self.hdr["columns"]}
        sz = os.path.getsize(path); need = max(e["offset"] + self.n * np.dtype(e["dtype"]).itemsize for e in self.cols.values())
        if sz < need:
            raise ValueError(f"{path} が途中で切れている（{sz} < {need} バイト）")

    def get(self, name, dtype=None):
        """列を先頭から順に読む。dtype を渡すとその型にして返す"""
        e = self.cols[name]
        a = np.fromfile(self.path, dtype=e["dtype"], count=self.n, offset=e["offset"])
        return a.astype(dtype) if dtype is not None and a.dtype != np.dtype(dtype) else a

    def at(self, name, rows):
        """行（0 始まり）の値を拾う（照合用。少数の行だけ）"""
        e = self.cols[name]
        mm = np.memmap(self.path, dtype=e["dtype"], mode="r", offset=e["offset"], shape=(self.n,))
        return np.asarray(mm[np.asarray(rows)])


def _enc_name(v):
    if v is None or v == "":
        return -1
    s = str(v); pf = {"n": 0, "G": 1, "S": 2}.get(s[:1])
    if pf is None or not s[1:].isdigit() or (len(s) > 2 and s[1] == "0"):
        return None
    return pf * SH + int(s[1:])


def matches_db(con, nc, k=16):
    """本体と合っているか（安い照合）: nodes の行の数と、先頭・末尾・等間隔の k 行の全列。(ok, 理由)"""
    n = con.execute("SELECT MAX(rowid) FROM nodes").fetchone()[0] or 0
    if n != nc.n:
        return False, f"行の数が違う（本体 {n:,}・ncol {nc.n:,}）"
    if n == 0:
        return True, ""
    rows = np.unique(np.concatenate([[0, n - 1], np.linspace(0, n - 1, k).astype(np.int64)]))
    names = [c for c, _, _ in COLS]
    got = {c: nc.at(c, rows) for c in names}
    q = f"SELECT {', '.join(names)} FROM nodes WHERE rowid = ?"
    for j, r in enumerate(rows.tolist()):
        rec = con.execute(q, (r + 1,)).fetchone()
        if rec is None:
            return False, f"本体に rowid {r + 1} が無い"
        for c, v in zip(names, rec):
            g = got[c][j]
            if KIND[c] == "real":
                ok = (v is None and np.isnan(g)) or (v is not None and float(v) == float(g))
            elif KIND[c] == "name":
                ok = _enc_name(v) == int(g)
            else:
                ok = (-1 if v is None else int(v)) == int(g)
            if not ok:
                return False, f"rowid {r + 1} の {c} が違う（本体 {v!r}・ncol {g!r}）"
    return True, ""


def open_for(db_path, con, need, log=None):
    """<db>.ncol があり、要る列を持ち、本体と合っていれば Ncol を返す。無い・合わないときは None（理由をログへ）"""
    p = path_of(db_path)
    if not os.path.exists(p):
        return None
    try:
        nc = Ncol(p)
        miss = [c for c in need if c not in nc.cols]
        if miss:
            raise ValueError(f"列が無い: {miss}")
        ok, why = matches_db(con, nc)
        if not ok:
            raise ValueError(why)
        return nc
    except Exception as e:
        if log:
            log(f"  [ncol] {p} を使わない: {e}")
        return None


def build_from_db(db, out=None, log=None):
    """既存の DB の nodes を sqlite_seqscan で 1 回順に読んで ncol を作る"""
    log = log or (lambda *x: print(*x, file=sys.stderr, flush=True))
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import sqlite3
    import sqlite_seqscan
    out = out or path_of(db); t0 = time.time()
    rid, A = sqlite_seqscan.scan(db, "nodes", [(c, k) for c, _, k in COLS], log=log)
    n = rid.size
    if n and not (rid[0] == 1 and rid[-1] == n):   # 昇順は scan が確かめている
        raise ValueError("nodes の rowid が 1 からの連番でない（ncol は rowid = 行 + 1 を前提にする）")
    for j, (c, _, k) in enumerate(COLS):
        if k == "name" and bool(((A[:, j] >= 0) & ((A[:, j] >> 40) == 3)).any()):
            raise ValueError(f"{c} に n/G/S＋整数の形でない名前がある（ncol は作らない）")
    lay = A[:, 0]
    layers = []
    if n and (lay[1:] >= lay[:-1]).all():
        Ls = np.unique(lay); b = np.searchsorted(lay, Ls, "left"); e = np.searchsorted(lay, Ls, "right")
        layers = [(int(L), int(b_) + 1, int(e_ - b_)) for L, b_, e_ in zip(Ls, b, e)]
    w = Writer(out, n, layers, {"by": "ncol.py build", "nodes_rows": int(n), "db_bytes": os.path.getsize(db)}, log=log)
    for j, (c, dt, k) in enumerate(COLS):
        w.put(c, A[:, j].view(np.float64) if k == "real" else A[:, j])
    w.close()
    log(f"ncol: {out}（{n:,} 行、{os.path.getsize(out) / 1e9:.2f} GB、{time.time() - t0:.1f}s）")
    con = sqlite3.connect(f"file:{os.path.abspath(db)}?mode=ro", uri=True)
    ok, why = matches_db(con, Ncol(out))
    if not ok:
        raise RuntimeError(f"作った ncol が本体と合わない: {why}")
    return out


def main():
    import argparse, sqlite3
    ap = argparse.ArgumentParser(description="ノードの列ファイル <db>.ncol を作る・確かめる")
    sp = ap.add_subparsers(dest="cmd", required=True)
    b = sp.add_parser("build"); b.add_argument("db"); b.add_argument("--out")
    c = sp.add_parser("check"); c.add_argument("db"); c.add_argument("--ncol"); c.add_argument("--full", action="store_true")
    i = sp.add_parser("info"); i.add_argument("ncol")
    a = ap.parse_args()
    if a.cmd == "build":
        build_from_db(a.db, a.out)
    elif a.cmd == "info":
        nc = Ncol(a.ncol); print(json.dumps(nc.hdr, ensure_ascii=False, indent=1))
    else:
        nc = Ncol(a.ncol or path_of(a.db))
        con = sqlite3.connect(f"file:{os.path.abspath(a.db)}?mode=ro", uri=True)
        ok, why = matches_db(con, nc)
        print("見本の行: " + ("一致" if ok else f"不一致: {why}"))
        if ok and a.full:
            sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
            import sqlite_seqscan
            rid, A = sqlite_seqscan.scan(a.db, "nodes", [(c_, k) for c_, _, k in COLS])
            bad = []
            for j, (c_, dt, k) in enumerate(COLS):
                v = nc.get(c_)
                ref = A[:, j].view(np.float64) if k == "real" else A[:, j]
                same = np.array_equal(v.astype(ref.dtype), ref, equal_nan=True) if k == "real" else np.array_equal(v.astype(np.int64), ref)
                if not same:
                    bad.append(c_)
            ok = not bad and rid.size == nc.n
            print("全行: " + ("一致" if ok else f"不一致 {bad}"))
        sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
