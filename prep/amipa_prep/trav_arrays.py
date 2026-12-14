#!/usr/bin/env python3
"""<db>.trav の arrays 表（name, dtype, n, blob）の読み書き（2026-11-03）。

大きな配列は 1 行に入れず、PART バイトごとの行に分ける: 先頭の片は name、続きは name#1, name#2, …（n はどの行にも全体の要素数）。
理由: viewer の backend（better-sqlite3）は 1 つの値を Node の文字列の上限（約 537 MB）までしか読めず、全ゲノムの id_map（int64 × 8,100 万 = 651 MB）で
"string or blob too big" になった。PART は 256 MiB。

使い方（既存の .trav を分けた形に直す。中身は変わらない。新しいファイルへ表ごと写す）:
  python3 trav_arrays.py <x.trav> [<出力。省くと置き換え>]
"""
import os, sqlite3, sys
import numpy as np

PART = 256 << 20


class NpyRange:
    """1 次元の .npy から区間を pread で読む（mmap しない。scale, 11-21）。np.load(mmap_mode="r") は配列全体を仮想メモリに写すので、
    p_tok（v2WG で 164 GB）・p_ori（41 GB）を開くだけで s_vmem（仮想メモリの上限）をその分食っていた。読む値は mmap のスライスと同じ"""
    def __init__(self, path):
        # 12-14: 頭だけ読む（np.load(mmap_mode) は配列全体を仮想メモリに写すので、v2 の p_tok 153 GB では s_vmem 64 GB のジョブで ENOMEM になった）
        with open(path, "rb") as f:
            ver = np.lib.format.read_magic(f)
            shape, fortran, dtype = np.lib.format.read_array_header_1_0(f) if ver == (1, 0) else np.lib.format.read_array_header_2_0(f)
            self.off = f.tell()
        self.dtype = np.dtype(dtype); self.n = int(shape[0])
        self.fd = os.open(path, os.O_RDONLY)
    def __len__(self):
        return self.n
    def __getitem__(self, sl):
        a, b, _ = sl.indices(self.n); isz = self.dtype.itemsize; nb = max(0, b - a) * isz; pos = self.off + a * isz
        out = bytearray(nb); mv = memoryview(out); got = 0
        while got < nb:   # pread は 1 回 2 GiB 未満しか返さない
            k = os.preadv(self.fd, [mv[got:]], pos + got)
            if k <= 0: raise IOError(f"短い読み（{got}/{nb}）")
            got += k
        return np.frombuffer(out, self.dtype)
    def read_into(self, a, b, buf):
        """[a, b) を buf（この dtype の 1 次元配列。足りなければ大きくした新しい配列）に読み、(読んだ値の配列, buf) を返す。
        値は [a:b] と同じ。毎回の新しい確保（ゼロ埋めとページの割り当て）をしない（trav-speed, 11-27）"""
        a, b, _ = slice(a, b).indices(self.n); n = max(0, b - a)
        if buf is None or buf.size < n: buf = np.empty(max(n, 1 << 16, int(buf.size * 1.5) if buf is not None else 0), self.dtype)
        mv = memoryview(buf[:n]).cast("B"); nb = n * self.dtype.itemsize; pos = self.off + a * self.dtype.itemsize; got = 0
        while got < nb:
            k = os.preadv(self.fd, [mv[got:]], pos + got)
            if k <= 0: raise IOError(f"短い読み（{got}/{nb}）")
            got += k
        return buf[:n], buf


def put_array(cur, nm, arr):
    """配列 arr を name / name#k の行に書く（前の同名の行は消す）"""
    b = np.ascontiguousarray(arr).tobytes(); dt = str(arr.dtype); n = int(arr.size)
    cur.execute("DELETE FROM arrays WHERE name = ? OR name GLOB ?", (nm, nm + "#*"))
    for k, o in enumerate(range(0, max(1, len(b)), PART)):
        cur.execute("INSERT INTO arrays VALUES (?,?,?,?)", (nm if k == 0 else f"{nm}#{k}", dt, n, b[o:o + PART]))


def get_array(con, nm):
    """name と name#k の行をつないで numpy 配列に。無ければ None"""
    rows = con.execute("SELECT name, dtype, blob FROM arrays WHERE name = ? OR name GLOB ?", (nm, nm + "#*")).fetchall()
    if not rows: return None
    rows.sort(key=lambda r: 0 if r[0] == nm else int(r[0].rsplit("#", 1)[1]))
    return np.frombuffer(b"".join(r[2] for r in rows), np.dtype(rows[0][1]))


def split_file(path, out=None):
    """path の .trav を、大きな配列を分けた形で新しいファイルに書き直す（out を省くと path を置き換える）。
    元のファイルの中で行を書き直すと、消した行の跡に新しい行が散らばり、配列 1 本の読み出しが 4 KB のランダム読みになった（全ゲノムで MSA の抽出が止まった、11-03）。
    新しいファイルへ表ごと写すので、どの表も物理的に連続する"""
    src = sqlite3.connect(f"file:{path}?mode=ro", uri=True)
    names = sorted({r[0].split("#")[0] for r in src.execute("SELECT name FROM arrays")})
    dst_path = out or path
    tmp = dst_path + ".split.tmp"
    if os.path.exists(tmp): os.remove(tmp)
    dst = sqlite3.connect(f"file:{tmp}", uri=True); dst.execute("PRAGMA journal_mode=OFF"); dst.execute("PRAGMA synchronous=OFF"); dst.execute("ATTACH ? AS s", (f"file:{path}?mode=ro",))
    for name, sql in src.execute("SELECT name, sql FROM sqlite_master WHERE type='table' AND sql IS NOT NULL").fetchall():
        dst.execute(sql)
        if name != "arrays": dst.execute(f'INSERT INTO main."{name}" SELECT * FROM s."{name}"')
    cur = dst.cursor()
    for nm in names:
        a = get_array(src, nm); put_array(cur, nm, a)
        print(f"{nm}: {a.nbytes / 1e6:.0f} MB → {max(1, -(-a.nbytes // PART))} 行", flush=True)
    for (sql,) in src.execute("SELECT sql FROM sqlite_master WHERE type='index' AND sql IS NOT NULL").fetchall(): dst.execute(sql)
    dst.commit(); dst.execute("DETACH s"); dst.close(); src.close()
    os.replace(tmp, dst_path)


if __name__ == "__main__":
    split_file(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
