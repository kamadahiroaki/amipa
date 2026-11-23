#!/usr/bin/env python3
"""CDS の配列をパスの順に 1 回で抜き出す部品（2026-11-20 seqio §3.3。genelof_build と、後で genevar_build が使う）。

以前の genelof は CDS の片ごとに p_tok・p_ori・s_seq（mmap）を飛び飛びに触っていた（全ゲノムで待ち 2,683 s、片 約 2,000 万 × 3 か所）。
ここでは
  - s_seq.bin・s_seq_off・s_id を最初に順に読んでメモリに置く（大きさは前もってファイルの大きさで分かる。予算を超えるときは mmap に戻す）
  - 仕事（遺伝子の写し × 親）をパス（pid）の順に並べ、パスのトークンと向きを pid ごとに 1 回だけ、掛かる区間をまとめて読む（pread）
  - 片の配列の組み立て（seg_seq）は以前の genelof と同じ式
にする。読む順がファイルの順になるので、冷えた Lustre でも順読みの速さで済む。

使い方（部品）:
  st = SeqStore(distill, budget_gb)            # s_seq をメモリへ（または mmap）
  pr = PathReader(distill)                     # p_off・p_tok・p_ori
  for pid, (lo, tok, ori) in pr.spans(reqs):   # reqs = {pid: (最小のトークン位置, 最大の終わり)} を pid の昇順に
      seq = seg_seq(tok, ori, s0 - lo, e0 - lo, so, eo, st)
出力（genelof_build --cds-out <prefix>）: <prefix>.bin（写しの CDS をつなげた塩基。鎖が − なら逆相補済み、大文字）と
  <prefix>_idx.npy（int64 [行, 4] = gid, par, 先頭のバイト位置, 長さ。gid・par の順）。genevar はこれを順に読めばよい
"""
import os
import numpy as np

UP = np.arange(256, dtype=np.uint8); UP[ord('a'):ord('z') + 1] -= 32
COMP = np.arange(256, dtype=np.uint8)
for _x, _y in zip(b"ACGTNacgtn", b"TGCANtgcan"): COMP[_x] = _y


def _pread_all(fd, nbytes, pos):
    out = bytearray(nbytes); mv = memoryview(out); got = 0
    while got < nbytes:   # pread は 1 回 2 GiB 未満しか返さない
        k = os.preadv(fd, [mv[got:]], pos + got)
        if k <= 0: raise IOError(f"短い読み（{got}/{nbytes}）")
        got += k
    return out


class SeqStore:
    """ノードの配列。s_seq.bin を丸ごとメモリへ（予算 budget_gb を超えるなら mmap のまま。結果は同じ）"""
    def __init__(self, distill, budget_gb=48.0, log=print):
        self.s_id = np.load(f"{distill}/s_id.npy").astype(np.int64)
        self.s_off = np.load(f"{distill}/s_seq_off.npy").astype(np.int64)
        self.inv = np.full(int(self.s_id.max()) + 2, -1, np.int64); self.inv[self.s_id] = np.arange(len(self.s_id))
        path = f"{distill}/s_seq.bin"; nb = os.path.getsize(path)
        need = nb + self.s_off.nbytes + self.inv.nbytes + self.s_id.nbytes
        if need <= budget_gb * 1e9:
            fd = os.open(path, os.O_RDONLY)
            try: self.s_seq = np.frombuffer(_pread_all(fd, nb, 0), np.uint8)
            finally: os.close(fd)
            self.mode = "memory"
        else:
            self.s_seq = np.memmap(path, np.uint8, "r"); self.mode = "mmap"
        log(f"配列 s_seq {nb / 1e9:.2f} GB（索引込み {need / 1e9:.2f} GB、予算 {budget_gb:g} GB）→ {'メモリへ' if self.mode == 'memory' else '予算を超えるので mmap のまま（飛び読みになる）'}")


class PathReader:
    """パスのトークンと向きを、pid の昇順に、要る区間だけまとめて読む"""
    def __init__(self, distill):
        self.p_off = np.load(f"{distill}/p_off.npy")
        self._f = {}
        for nm in ("p_tok", "p_ori"):
            m = np.load(f"{distill}/{nm}.npy", mmap_mode="r")
            self._f[nm] = (os.open(f"{distill}/{nm}.npy", os.O_RDONLY), m.dtype, m.offset, m.shape[0]); del m

    def read(self, nm, a, b):
        fd, dt, off, n = self._f[nm]; a = max(0, a); b = min(n, b)
        return np.frombuffer(_pread_all(fd, max(0, b - a) * dt.itemsize, off + a * dt.itemsize), dt)

    def spans(self, reqs):
        """reqs: {pid: (lo, hi)}（パスの中のトークン位置 [lo, hi)）→ pid の昇順に (pid, lo, tok, ori)。
        読むのはファイルの中の [p_off[pid] + lo, p_off[pid] + hi)。パスの終わりを越える位置も（以前の mmap と同じく）次のパスから読む"""
        for pid in sorted(reqs):
            lo, hi = reqs[pid]; off = int(self.p_off[pid])
            yield pid, lo, self.read("p_tok", off + lo, off + hi), self.read("p_ori", off + lo, off + hi)

    def close(self):
        for fd, *_ in self._f.values(): os.close(fd)


def seg_seq(tok, ori, s0, e0, so, eo, st):
    """パスのトークン [s0, e0)（tok・ori は読んだ区間、位置はその区間の中）の配列。so・eo は最初と最後のノードの中の位置（格納向き）。
    以前の genelof_build.seg_seq と同じ式（配列の無いノードは N 1 文字、逆向きのノードは逆相補）"""
    tk = np.asarray(tok[s0:e0], np.int64); oo = np.asarray(ori[s0:e0])
    n = len(tk)
    if n == 0: return None
    inv, s_off, s_seq = st.inv, st.s_off, st.s_seq
    si = inv[tk]; a_ = np.where(si >= 0, s_off[np.maximum(si, 0)], 0); b_ = np.where(si >= 0, s_off[np.maximum(si, 0) + 1], 0)
    L = b_ - a_; miss = si < 0; L = np.where(miss, 1, L)
    if not oo[0]: so = int(L[0]) - 1 - so
    if not oo[-1]: eo = int(L[-1]) - 1 - eo
    tot = int(L.sum()); tid = np.repeat(np.arange(n), L); k = np.arange(tot) - np.repeat(np.cumsum(L) - L, L)
    fwd = oo[tid] != 0
    idx = np.where(fwd, a_[tid] + k, b_[tid] - 1 - k)
    out = np.where(miss[tid], ord('N'), s_seq[np.clip(idx, 0, len(s_seq) - 1)]).astype(np.uint8)
    out = np.where(fwd, out, COMP[out]).astype(np.uint8)
    last0 = tot - int(L[-1])
    if n > 1: return out[max(0, so): last0 + max(0, eo) + 1]
    return out[max(0, so): max(0, eo) + 1]


def node_len(tok_at, st):
    """トークンの配列（ノード）の長さ。配列の無いノードは 1"""
    si = st.inv[np.asarray(tok_at, np.int64)]
    return np.where(si >= 0, st.s_off[np.maximum(si, 0) + 1] - st.s_off[np.maximum(si, 0)], 1)


def assemble(rows, tok, ori, lo, st, minus):
    """1 つの写し × 親の CDS の片 rows（列 3..6 = s0, e0, so, eo。パスの中の位置）を並べて組み立てる。
    片の並びは以前の genelof の summarize と同じ（開始トークン、同点はノードの中で片が始まる位置（向きを考えた位置））。
    戻り値 (cds の塩基（大文字。minus なら逆相補）, 片の数)。片が 1 つも無ければ (None, 0)"""
    s0 = rows[:, 3] - lo
    t0_ = np.asarray(tok[s0], np.int64); o0_ = np.asarray(ori[s0])
    L0 = node_len(t0_, st)
    eff = np.where(o0_ != 0, rows[:, 5], L0 - 1 - rows[:, 5])
    rows = rows[np.lexsort((eff, rows[:, 3]))]; pieces = []
    for r in rows:
        sq = seg_seq(tok, ori, int(r[3]) - lo, int(r[4]) - lo, int(r[5]), int(r[6]), st)
        if sq is not None and len(sq): pieces.append(sq)
    if not pieces: return None, 0
    cds = UP[np.concatenate(pieces)]
    if minus: cds = COMP[cds[::-1]]
    return cds, len(pieces)
