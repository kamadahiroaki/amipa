#!/usr/bin/env python3
"""distill: GFA を 1 パスで numpy ネイティブ中間表現へ蒸留する(NEW_PIPELINE_SPEC §10.3 案a)。

背景: ②(lod)③(layout)④(emit)が各自 GFA を全走査+Python parse していたのが WG の I/O 律速。
これを 1 度だけ「numpy ネイティブ中間」に蒸留し、各段はその配列を消費する(GFA テキスト parse を
パイプライン全体で 1 回に集約)。各段は自前の text-scan ループを配列ロードに置換するだけで、
下流の numpy 計算は不変 → 出力は構成的に bit-identical。

ノードID densify(密詰め): dense id = 元 int id の「ソート順位(1-based)」。
  - ①バブル分解と中間の ID 空間を一致させるための前段(§10.2)。① は dense GFA を入力に取る
    (dense=identity のときは元 GFA をそのまま使ってよい)。
  - chr22 PGGB は S 行 id が既に 1..N の連番 → dense=identity(id_map=arange)。この場合 remap は恒等で
    既存 db と bit-identical。minigraph の文字列 id は上流の sed で整数化済み前提(distill は int id を仮定)。
  - id_map[dense-1] = original id。④ は最終 node_name 発行時に id_map で元 id に復元(identity なら無変換)。
  - ★名前モード(11-17): S 行の id に 1 つでも整数でないもの(minigraph の s1、hifiasm の utg000001l など)があれば、
    S 行の出現順に 1..N を振り、それを「元 id」として扱う(id_map=arange、下流は今までどおり n<整数>)。
    元の名前は seg_names.txt(1 行 1 名、内部 id の順)に残し、--emit-dense-gfa には内部 id の GFA を必ず書く(分解器用)。
    閲覧側は <db>.segnames(segnames_build.py)で内部名と元の名前を相互に引く。

入力: GFA(S/L/P/W)。.gz/.zst はそのまま読む(11-17)。W 行は MC 用(chr22 は P のみ)。
  ★重なりのある L 行(CIGAR が 0M でない。de Bruijn グラフの k-1 など)は対象外で、1 本でもあれば止まる(11-17)。
    黙って通すと、パスの塩基列が継ぎ目ごとに重なりの分だけ重複する。
  H 行の RS:Z(minigraph-cactus の参照 sample)を meta.json の ref_samples に残す(参照の選び方は pathnames.py)。
出力: <out>/ ディレクトリに以下(各段が必要分だけ mmap ロード):
  s_id.npy   [N] int32   S 行(file order)の dense node id
  s_bp.npy   [N] int32   S 行(file order)の bp 長 = len(seq.strip())  (④の max(1,·) は消費側)
  l_a.npy    [E] int32   L 行(file order)端 a の dense id
  l_b.npy    [E] int32   L 行(file order)端 b の dense id
  l_oa.npy   [E] uint8   端 a の向き(+ なら 1, - なら 0)
  l_ob.npy   [E] uint8   端 b の向き(+ なら 1, - なら 0)
  p_off.npy  [P+1] int64 path(P/W, file order)の token CSR オフセット
  p_tok.npy  [T] int32   path token の dense id(向き +/- 除去 = _parse_p_ids と同義)
  p_ori.npy  [T] uint8   path token の向き(P の +/W の > なら 1、-/< なら 0)。p_tok と 1:1 並列。
                         ④ の oriented 走査(ref_strand/逆位)が GFA 再パースせず memmap で消費。
  p_iswalk.npy [P] uint8 W 行なら 1(② は P のみ消費 → iswalk==0 で filter)
  p_names.txt          path 名(1 行 1 名, file order; PanSN grouping は消費側で)
  id_map.npy [N] int64  dense(1..N) -> original id。identity なら arange(1,N+1)
  s_seq.bin  [Σbp] bytes  --emit-seq 時のみ。S 行(file order)の塩基配列を連結した生 bytes。
  s_seq_off.npy [N+1] int64  --emit-seq 時のみ。s_seq.bin への CSR byte offset(file order)。
                         葉 i の配列 = s_seq[off[i]:off[i+1]]。emitter の leaf_seq が GFA 不要で消費。
  meta.json            {N,E,P,T,has_w,has_seq,dense_identity,gfa,...}
"""
import argparse
import array
import json
import re
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from textio import open_text, is_compressed

t0 = time.time()


def log(m):
    print(f"[distill +{time.time() - t0:6.1f}s] {m}", flush=True)


def parse_p_ids(field):
    """P 行 segment 列 'id±,id±,...' -> int64 配列(向き ± 除去)。
    layout_emit_db_relayer._parse_p_ids と bit 同一(replace で ± 除去 → fromstring)。"""
    if not field:
        return np.empty(0, dtype=np.int64)
    return np.fromstring(field.replace("+", "").replace("-", ""), sep=",", dtype=np.int64)


def parse_p_ori(field):
    """P 行 segment 列 'id±,id±,...' -> 向き uint8 配列(+ が 1、- が 0)。id は数字のみ、
    区切りは ','。したがって field 中の '+'/'-' バイトが各 token に厳密 1 個ずつ対応する
    (parse_p_ids と同じ長さ)。完全ベクトル化(Python token ループなし)。"""
    if not field:
        return np.empty(0, dtype=np.uint8)
    b = np.frombuffer(field.encode("ascii"), dtype=np.uint8)
    signs = b[(b == 0x2B) | (b == 0x2D)]          # '+'=0x2B, '-'=0x2D
    return (signs == 0x2B).astype(np.uint8)


_W_TR = str.maketrans("<>", ",,")


def parse_w_ids(field):
    """W 行 walk '>id<id...' -> int64 配列(向き記号を除く)。id は数字のみ(名前モードでない)。
    向き記号を ',' に置き換えて np.fromstring で読む(W_RE.findall → int のリストと同じ値。
    Python のトークンごとのループが無いので約 6 倍速い。scale, 11-21)。"""
    if not field:
        return np.empty(0, dtype=np.int64)
    t = field.translate(_W_TR)
    return np.fromstring(t[1:] if t[0] == "," else t, sep=",", dtype=np.int64)


def parse_w_ori(field):
    """W 行 walk '>id<id...' -> 向き uint8 配列(> が 1、< が 0)。id は数字のみなので
    field 中の '>'/'<' バイトが各 token に 1 個ずつ対応(W_RE の抽出個数と一致)。"""
    if not field:
        return np.empty(0, dtype=np.uint8)
    b = np.frombuffer(field.encode("ascii"), dtype=np.uint8)
    signs = b[(b == 0x3E) | (b == 0x3C)]          # '>'=0x3E, '<'=0x3C
    return (signs == 0x3E).astype(np.uint8)


# ==========================================================================
# v2-speed: GFA を 1 回だけ読む経路（D2）。条件を満たさなければ何も書かずに False を返し、以前の 2 回読みに戻る。
#   条件: 圧縮していない・S 行の id がすべて整数（名前モードでない）・S 行が P/W/L より前にまとまっている・
#   S 行に余分な列が無い（S\tid\tseq\n）・CR が無い・W 行の歩みが [<>0-9] だけ・--emit-seq。
#   S 行が終わった所（最初の S 以外の行）で dense id の表を作り、① 用 GFA の S 行は s_seq.bin から書き出す。
#   以降の L・P・W 行はその場で dense id に直して書く。W 行は numba でバイト列のまま 1 回なめる。
#   出力（npy・p_names・meta・① 用 GFA）は以前の 2 回読みとバイト一致（v2 chr20・chrY・fly16 で確認）。
# ==========================================================================
class _OnePassAbort(Exception):
    pass


def _npy_header(dtype, n):
    import io
    d = {"descr": np.lib.format.dtype_to_descr(np.dtype(dtype)), "fortran_order": False, "shape": (int(n),)}
    bio = io.BytesIO()
    np.lib.format._write_array_header(bio, d, None)
    return bio.getvalue()


_walk_parse = None


def _get_walk_parse():
    global _walk_parse
    if _walk_parse is None:
        import numba

        @numba.njit(cache=False, nogil=True)
        def walk_parse(b, st, en, ids, ori):
            """b[st:en] の '>id<id…' を ids・ori に。数字と <> 以外があれば -1"""
            n = 0; v = 0; inn = False
            for i in range(st, en):
                c = b[i]
                if c == 62 or c == 60:
                    if inn:
                        ids[n] = v; n += 1
                    ori[n] = 1 if c == 62 else 0
                    v = 0; inn = True
                elif 48 <= c <= 57 and inn:
                    v = v * 10 + (c - 48)
                else:
                    return -1
            if inn:
                ids[n] = v; n += 1
            return n
        _walk_parse = walk_parse
    return _walk_parse


def _one_pass(args):
    if os.environ.get("AMIPA_DISTILL_ONEPASS", "1") == "0" or not args.emit_seq or is_compressed(args.gfa):
        return False
    try:
        wp = _get_walk_parse()
    except Exception as e:                                   # numba が無い環境
        log(f"1 回読み: 使えない（{type(e).__name__}）→ 2 回読み")
        return False
    out = args.out
    tmp_tok = os.path.join(out, "p_tok.npy.1p"); tmp_ori = os.path.join(out, "p_ori.npy.1p")
    dg_tmp = (args.emit_dense_gfa + ".tmp") if args.emit_dense_gfa else None
    HMAX = len(_npy_header(np.int32, 10 ** 13))              # 予約する見出しの長さ（最後に本当の T で書き直す）
    HMAXO = len(_npy_header(np.uint8, 10 ** 13))
    files = []
    try:
        return _one_pass_body(args, wp, tmp_tok, tmp_ori, dg_tmp, HMAX, HMAXO, files)
    except _OnePassAbort as e:
        for fo in files:
            try: fo.close()
            except Exception: pass
        for pth in (tmp_tok, tmp_ori, dg_tmp, os.path.join(out, "s_seq.bin"), os.path.join(out, "s_tail.1p")):
            if pth and os.path.exists(pth):
                os.remove(pth)
        log(f"1 回読み: 条件を満たさない（{e}）→ 2 回読み")
        return False


def _one_pass_body(args, wp, tmp_tok, tmp_ori, dg_tmp, HMAX, HMAXO, files):
    out = args.out
    s_id_o = array.array("q"); s_bp = array.array("q")
    la_o = array.array("q"); lb_o = array.array("q"); loa = array.array("B"); lob = array.array("B")
    p_len = []; p_names = []; p_iswalk = []; p_start = []
    n_p = n_w = 0; n_ovl = 0; ovl_ex = None; ref_samples = []
    seqf = open(os.path.join(out, "s_seq.bin"), "wb"); files.append(seqf)
    tail_path = os.path.join(out, "s_tail.1p")
    tailf = open(tail_path, "wb", buffering=1 << 22); files.append(tailf); tail_len = array.array("H")
    s_seq_off = array.array("q", [0]); spos = 0
    ft = open(tmp_tok, "wb", buffering=1 << 24); files.append(ft); ft.write(b"\0" * HMAX)
    fo_ = open(tmp_ori, "wb", buffering=1 << 24); files.append(fo_); fo_.write(b"\0" * HMAXO)
    head = []                      # 最初の S 行より前の行（① 用 GFA に S 行より先に書く）
    state = 0                      # 0: S 行の前, 1: S 行の中, 2: S 行の後（表ができた）
    lut = None; identity = False; uniq = None; M = 0; dg = None; dense = False; lutA = None; nlut = 0
    T = 0

    def transition():
        nonlocal lut, identity, uniq, M, dg, dense, state, lutA, nlut
        state = 2
        seqf.flush()
        sid = np.frombuffer(s_id_o, dtype=np.int64)
        uniq = np.unique(sid); M = uniq.size
        identity = bool(M == len(s_id_o) and np.array_equal(uniq, np.arange(1, len(s_id_o) + 1)))
        big = bool(not identity and M and (int(uniq[0]) < 0 or int(uniq[-1]) >= max(4 * M, 1 << 20)))
        if not identity and M and not big:
            top = int(uniq[-1]) + 1
            ind = np.zeros(top + 1, np.int32); ind[uniq + 1] = 1
            lut = np.cumsum(ind, dtype=np.int32); lut += 1
            del ind
        dense = bool(args.emit_dense_gfa and not identity)
        if dense:
            if lut is not None:
                lutA = array.array("i", lut.astype(np.int32).tobytes()); nlut = len(lutA)   # Python の int を速く引く
            log(f"1 回読み: S 行 {len(s_id_o):,}（dense へ）。① 用 GFA の S 行を s_seq.bin から書く")
            dg = open(dg_tmp, "w", buffering=1 << 22); files.append(dg)
            for ln in head:
                dg.write(ln)
            sd = rmp(sid)
            off = np.frombuffer(s_seq_off, dtype=np.int64)
            tailf.flush()
            toff = np.zeros(len(tail_len) + 1, np.int64); np.cumsum(np.frombuffer(tail_len, np.uint16), out=toff[1:])
            with open(os.path.join(out, "s_seq.bin"), "rb") as sq, open(tail_path, "rb") as tq:
                B = 1 << 26; i = 0; n = len(sd)
                while i < n:
                    j = int(np.searchsorted(off, off[i] + B, side="right")) - 1     # off[j] - off[i] <= B
                    j = min(max(j, i + 1), n)
                    sq.seek(int(off[i])); blk = sq.read(int(off[j] - off[i])); base = int(off[i])
                    tq.seek(int(toff[i])); tb = tq.read(int(toff[j] - toff[i])); tbase = int(toff[i])
                    dg.write("".join(f"S\t{int(sd[k])}\t{blk[off[k]-base:off[k+1]-base].decode('ascii')}"
                                     f"{tb[toff[k]-tbase:toff[k+1]-tbase].decode()}" for k in range(i, j)))
                    i = j

    def rmp(a):
        if identity:
            return a
        if lut is None:                                   # id の最大が大きすぎる → 以前と同じ二分探索
            return np.searchsorted(uniq, a) + 1
        return lut[np.clip(a, 0, lut.size - 1)]

    with open(args.gfa, "rb", buffering=1 << 24) as f:
        for ln in f:
            c = ln[:1]
            if c == b"S":
                if state == 2:
                    raise _OnePassAbort("S 行が他の行の後にある")
                state = 1
                p = ln.split(b"\t", 3)
                if len(p) < 3 or not ln.endswith(b"\n") or ln.endswith(b"\r\n"):
                    raise _OnePassAbort("S 行の列が足りないか CR がある")
                try:
                    v = int(p[1])
                except ValueError:
                    raise _OnePassAbort("名前モード")
                seq = p[2].strip()
                if not p[2].startswith(seq) or (len(p) == 3 and len(seq) + 1 != len(p[2])):
                    raise _OnePassAbort("S 行の配列の前後に空白がある")
                # ① 用 GFA の S 行 = "S\t<dense>\t" + 配列 + 残り（タグと改行）。残りは別ファイルに（配列は s_seq.bin にある）
                tail = ln[len(p[0]) + len(p[1]) + 2 + len(seq):]
                if len(tail) > 65535:
                    raise _OnePassAbort("S 行のタグが長すぎる")
                tailf.write(tail); tail_len.append(len(tail))
                s_id_o.append(v); s_bp.append(len(seq))
                seqf.write(seq); spos += len(seq); s_seq_off.append(spos)
                continue
            if state == 0:
                if c in (b"P", b"W", b"L"):
                    raise _OnePassAbort("S 行より前に L/P/W 行がある")
                if ln.endswith(b"\r\n"):
                    raise _OnePassAbort("CR")
                lt = ln.decode()
                if c == b"H":
                    m_rs = re.search(r"\tRS:Z:([^\t\n]*)", lt)
                    if m_rs: ref_samples.extend(x for x in m_rs.group(1).split() if x)
                head.append(lt)
                continue
            if state == 1:
                transition()
            if c == b"W":
                t = [0]; pos = -1
                try:
                    for _ in range(6):
                        pos = ln.index(b"\t", pos + 1)
                        t.append(pos)
                except ValueError:
                    continue                      # 7 列に満たない W 行は以前も読み飛ばしていた
                e = ln.find(b"\t", pos + 1)
                end = (len(ln) - 1 if ln.endswith(b"\n") else len(ln)) if e < 0 else e
                if ln.endswith(b"\r\n") and e < 0:
                    raise _OnePassAbort("CR")
                hdr = ln[:t[6]].decode().split("\t")
                p_names.append(f"{hdr[1]}#{hdr[2]}#{hdr[3]}")
                p_start.append(int(hdr[4]) if hdr[4] != "*" else 0)
                b = np.frombuffer(ln, np.uint8)
                cap = (end - pos) // 2 + 1
                ids = np.empty(cap, np.int64); ori = np.empty(cap, np.uint8)
                n = wp(b, pos + 1, end, ids, ori)
                if n < 0:
                    raise _OnePassAbort("W 行の歩みに数字と <> 以外がある")
                ft.write(rmp(ids[:n]).astype(np.int32).tobytes()); fo_.write(ori[:n].tobytes())
                p_len.append(n); p_iswalk.append(1); n_w += 1; T += n
                continue
            if ln.endswith(b"\r\n"):
                raise _OnePassAbort("CR")
            lt = ln.decode()
            if c == b"L":
                p = lt.split("\t")
                a_ = int(p[1]); b_ = int(p[3])
                la_o.append(a_); loa.append(1 if p[2] == "+" else 0)
                lb_o.append(b_); lob.append(1 if p[4] == "+" else 0)
                if len(p) > 5:
                    cig = p[5].strip()
                    if cig not in ("0M", "*", "") and sum(int(x) for x in re.findall(r"(\d+)[MIDNSHPX=]", cig)) > 0:
                        n_ovl += 1
                        if ovl_ex is None: ovl_ex = lt.rstrip("\n")
                if dg is not None:
                    if lutA is not None:
                        p[1] = str(lutA[min(max(a_, 0), nlut - 1)]); p[3] = str(lutA[min(max(b_, 0), nlut - 1)])
                    else:
                        p[1] = str(int(rmp(np.int64(a_)))); p[3] = str(int(rmp(np.int64(b_))))
                    dg.write("\t".join(p))
            elif c == b"P":
                parts = lt.rstrip("\n").split("\t")
                if len(parts) < 3:
                    continue
                p_names.append(parts[1])
                _m = re.search(r"\[(\d+)[-:]\d+\]$", parts[1]); p_start.append(int(_m.group(1)) if _m else 0)
                tok = parse_p_ids(parts[2]); ori = parse_p_ori(parts[2])
                ft.write(rmp(tok).astype(np.int32).tobytes()); fo_.write(ori.tobytes())
                p_len.append(int(tok.size)); p_iswalk.append(0); n_p += 1; T += int(tok.size)
            else:
                if c == b"H":
                    m_rs = re.search(r"\tRS:Z:([^\t\n]*)", lt)
                    if m_rs: ref_samples.extend(x for x in m_rs.group(1).split() if x)
                if dg is not None:
                    dg.write(lt)
    if state == 1 or state == 0:
        transition()
    seqf.close()
    if n_ovl:
        sys.exit(f"[distill] 重なりのある L 行が {n_ovl:,} 本ある（例: {ovl_ex}）。\n"
                 f"  AMIPA は重なりのない（blunt な）GFA だけを扱う。重なりを無視するとパスの塩基列が継ぎ目ごとに重複する。\n"
                 f"  de Bruijn グラフ（Bifrost・Cuttlefish・BCALM など）は重なりを除いた GFA に変換してから渡す"
                 f"（例: GetBlunted）。")
    N = len(s_id_o); E = len(la_o); P = len(p_names)
    log(f"parsed: N(S)={N:,} E(L)={E:,} P={n_p:,} W={n_w:,} paths={P:,} T(tok)={T:,}  (1 回読み)")
    if uniq.size != N:
        log(f"WARN: S 行に重複 node id({N - uniq.size} 個) — dense は unique 基準")
    log(f"densify: {'identity (dense==original, 1..N 連番)' if identity else f'remap {M} 個の元idを 1..{M} へ密詰め'}")
    # p_tok / p_ori の見出しを本当の T で書く（予約した長さと違えば中身を写し直す）
    for fh_, pth, dt, hl in ((ft, tmp_tok, np.int32, HMAX), (fo_, tmp_ori, np.uint8, HMAXO)):
        fh_.flush()
        hdr = _npy_header(dt, T)
        if len(hdr) == hl:
            fh_.seek(0); fh_.write(hdr); fh_.close()
        else:
            fh_.close()
            import shutil
            with open(pth, "rb") as src, open(pth + ".x", "wb") as dst:
                dst.write(hdr); src.seek(hl); shutil.copyfileobj(src, dst, 1 << 24)
            os.replace(pth + ".x", pth)
    os.replace(tmp_tok, os.path.join(out, "p_tok.npy")); os.replace(tmp_ori, os.path.join(out, "p_ori.npy"))
    tailf.close()
    if os.path.exists(tail_path): os.remove(tail_path)
    s_id_o = np.asarray(s_id_o, np.int64); s_bp_a = np.asarray(s_bp, np.int64)
    la_o = np.asarray(la_o, np.int64); lb_o = np.asarray(lb_o, np.int64)

    def sv(name, arr):
        np.save(os.path.join(out, name), arr)
    td = (lambda a: a) if identity else (lambda a: rmp(a).astype(np.int64))
    sv("s_id.npy", td(s_id_o).astype(np.int32))
    sv("s_bp.npy", s_bp_a.astype(np.int32))
    sv("l_a.npy", td(la_o).astype(np.int32)); sv("l_b.npy", td(lb_o).astype(np.int32))
    sv("l_oa.npy", np.asarray(loa, np.uint8)); sv("l_ob.npy", np.asarray(lob, np.uint8))
    p_off = np.zeros(P + 1, np.int64)
    if P:
        np.cumsum(np.asarray(p_len, np.int64), out=p_off[1:])
    sv("p_off.npy", p_off)
    if dg is not None:
        dg.close()
        os.replace(dg_tmp, args.emit_dense_gfa)
    sv("p_iswalk.npy", np.asarray(p_iswalk, np.uint8))
    sv("p_start.npy", np.asarray(p_start, np.int64))
    sv("id_map.npy", uniq.astype(np.int64))
    s_seq_off = np.asarray(s_seq_off, np.int64)
    assert s_seq_off.size == N + 1 and int(s_seq_off[-1]) == int(s_bp_a.sum())
    sv("s_seq_off.npy", s_seq_off)
    log(f"s_seq: {N:,} 葉 total_bp={int(s_seq_off[-1]):,} -> s_seq.bin + s_seq_off.npy")
    with open(os.path.join(out, "p_names.txt"), "w") as fh:
        fh.write("\n".join(p_names))
        if p_names:
            fh.write("\n")
    meta = dict(N=N, M=int(M), E=E, P=P, n_p=n_p, n_w=n_w, T=T,
                has_w=bool(n_w), has_ori=True, has_seq=bool(args.emit_seq),
                dense_identity=identity, named=False, gfa=os.path.abspath(args.gfa),
                ref_samples=ref_samples)
    try: os.remove(os.path.join(out, "seg_names.txt"))
    except FileNotFoundError: pass
    with open(os.path.join(out, "meta.json"), "w") as fh:
        json.dump(meta, fh, indent=1)
    if args.emit_dense_gfa and not dense:
        if os.path.exists(args.emit_dense_gfa): os.remove(args.emit_dense_gfa)
        log("dense=identity → 元 GFA をそのまま ① に使えるので dense GFA は書かない")
    log(f"DONE -> {out}/  (meta: {meta})")
    return True


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gfa", required=True)
    ap.add_argument("--out", required=True, help="出力ディレクトリ prefix")
    ap.add_argument("--emit-dense-gfa", default=None,
                    help="dense≠identity のとき ①用の密 ID GFA（バブル分解器に渡す） をここに書く。"
                         "identity なら書かない(元 GFA をそのまま使えるため)。")
    ap.add_argument("--emit-seq", dest="emit_seq", action="store_true", default=True,
                    help="葉の塩基配列を s_seq.bin(連結生bytes)+s_seq_off.npy(CSR byte offset, file order, N+1)へ"
                         "streaming 出力(既定ON)。emitter の --emit-seq が GFA 不要でこれを読む(WG で 373GB GFA 再読み回避)。"
                         "RAM=O(1)(配列は都度ファイルへ書き出し)。")
    ap.add_argument("--no-emit-seq", dest="emit_seq", action="store_false",
                    help="s_seq を出力しない(distill を小さく保つ)")
    args = ap.parse_args()

    os.makedirs(args.out, exist_ok=True)
    if _one_pass(args):
        return

    # ---- pass 1: S/L を収集し、P/W は token 数だけ数える(token 本体は pass 2 で memmap へ直書き) ----
    # p_tok/p_ori(O(T))を RAM に貯めない → ピーク RAM は O(N+E)、パス/hap 数に非依存(WG 大 hap 対策)。
    # S・L の列は array.array に貯める(Python の int のリストは 1 要素 36 B 前後、array は 8 B・1 B。
    # v2WG の S 1.5 億・L 2 億で十数 GB の差。値は同じ。scale, 11-21)
    s_id_o = array.array("q")   # S 行 node id(元)
    s_bp = array.array("q")     # S 行 bp
    la_o = array.array("q"); lb_o = array.array("q")  # L 端(元 id)
    loa = array.array("B"); lob = array.array("B")    # L 向き(1/0)
    p_len = []            # 各 path の token 数(向き記号バイト個数で厳密カウント=parse_p_ids/ori の長さと一致)
    p_names = []          # path 名
    p_iswalk = []         # W なら 1
    p_start = []          # コンティグ上の開始（W は SeqStart、P は名前の [a-b] の a、無ければ 0）（11-04）
    n_p = n_w = 0
    n_ovl = 0; ovl_ex = None   # 重なりのある L 行の数と最初の 1 行
    ref_samples = []           # H 行の RS:Z
    W_RE = re.compile(r"[<>](\d+)")

    # --emit-seq: 葉配列を S 行パス中に s_seq.bin へ streaming 書き(RAM 非蓄積)。offset は file order の CSR。
    seqf = open(os.path.join(args.out, "s_seq.bin"), "wb") if args.emit_seq else None
    s_seq_off = array.array("q", [0]) if args.emit_seq else None      # byte offsets(file order), N+1 entries
    _spos = 0

    # 名前モードかどうか: S 行の id がすべて整数なら従来どおり。整数でない id があれば S 行を先に読んで名前 → 内部 id の表を作る
    name2id = None
    with open_text(args.gfa) as f:
        for ln in f:
            if ln[0] == "S":
                try: int(ln.split("\t", 2)[1])
                except ValueError: name2id = {}; break
    if name2id is not None:
        with open_text(args.gfa) as f:
            for ln in f:
                if ln[0] == "S":
                    nm = ln.split("\t", 2)[1]
                    if nm not in name2id: name2id[nm] = len(name2id) + 1
        log(f"名前モード: S 行の id に整数でないものがある → 出現順に 1..{len(name2id):,} を振る（元の名前は seg_names.txt）")
    named = name2id is not None
    sid = (lambda x: name2id[x]) if named else int
    WN_RE = re.compile(r"([<>])([^<>\s]+)")

    with open_text(args.gfa) as f:
        for ln in f:
            c = ln[0]
            if c == "S":
                p = ln.split("\t", 3)
                s_id_o.append(sid(p[1]))
                seq = p[2].strip()
                s_bp.append(len(seq))
                if seqf is not None:
                    b = seq.encode("ascii")
                    seqf.write(b); _spos += len(b)
                    s_seq_off.append(_spos)
            elif c == "L":
                p = ln.split("\t")
                la_o.append(sid(p[1])); loa.append(1 if p[2] == "+" else 0)
                lb_o.append(sid(p[3])); lob.append(1 if p[4] == "+" else 0)
                if len(p) > 5:
                    cig = p[5].strip()
                    if cig not in ("0M", "*", "") and sum(int(x) for x in re.findall(r"(\d+)[MIDNSHPX=]", cig)) > 0:
                        n_ovl += 1
                        if ovl_ex is None: ovl_ex = ln.rstrip("\n")
            elif c == "H":
                m_rs = re.search(r"\tRS:Z:([^\t\n]*)", ln)
                if m_rs: ref_samples.extend(x for x in m_rs.group(1).split() if x)
            elif c == "P":
                parts = ln.rstrip("\n").split("\t")
                if len(parts) < 3:
                    continue
                p_names.append(parts[1])
                _m = re.search(r"\[(\d+)[-:]\d+\]$", parts[1]); p_start.append(int(_m.group(1)) if _m else 0)
                # token 数 = '+'/'-' バイト個数(各 token に符号 1 個 → parse_p_ids/parse_p_ori の長さと厳密一致)
                p_len.append(len([t for t in parts[2].split(",") if t]) if named else parts[2].count("+") + parts[2].count("-"))
                p_iswalk.append(0); n_p += 1
            elif c == "W":
                parts = ln.rstrip("\n").split("\t")
                if len(parts) < 7:
                    continue
                p_names.append(f"{parts[1]}#{parts[2]}#{parts[3]}")
                p_start.append(int(parts[4]) if parts[4] != "*" else 0)   # 同じコンティグが SeqStart の違う W 行に分かれる（minigraph-cactus の断片）
                # token 数 = '>'/'<' バイト個数(各 token に向き記号 1 個 → W_RE.findall の個数と厳密一致)
                p_len.append(len(WN_RE.findall(parts[6])) if named else parts[6].count(">") + parts[6].count("<"))
                p_iswalk.append(1); n_w += 1

    if seqf is not None:
        seqf.close()
    if n_ovl:
        sys.exit(f"[distill] 重なりのある L 行が {n_ovl:,} 本ある（例: {ovl_ex}）。\n"
                 f"  AMIPA は重なりのない（blunt な）GFA だけを扱う。重なりを無視するとパスの塩基列が継ぎ目ごとに重複する。\n"
                 f"  de Bruijn グラフ（Bifrost・Cuttlefish・BCALM など）は重なりを除いた GFA に変換してから渡す"
                 f"（例: GetBlunted）。")
    N = len(s_id_o); E = len(la_o); P = len(p_names)
    s_id_o = np.asarray(s_id_o, np.int64)
    s_bp = np.asarray(s_bp, np.int64)
    la_o = np.asarray(la_o, np.int64); lb_o = np.asarray(lb_o, np.int64)
    loa = np.asarray(loa, np.uint8); lob = np.asarray(lob, np.uint8)
    # p_off/T は token を連結せず p_len(=各 path token 数)から先に確定する。
    # p_tok は下で memmap へ streaming 書き出し(concat/int64 巨大 temp を作らない → RSS/仮想とも低減、WG でも必須)。
    p_off = np.zeros(P + 1, np.int64)
    if P:
        np.cumsum(np.asarray(p_len, np.int64), out=p_off[1:])
    T = int(p_off[-1]) if P else 0
    log(f"parsed: N(S)={N:,} E(L)={E:,} P={n_p:,} W={n_w:,} paths={P:,} T(tok)={T:,}")

    # ---- densify: dense id = 元 id のソート順位(1-based) ----
    uniq = np.unique(s_id_o)
    if uniq.size != N:
        log(f"WARN: S 行に重複 node id({N - uniq.size} 個) — dense は unique 基準")
    id_map = uniq.astype(np.int64)                    # dense d(1..M) -> original = id_map[d-1]
    M = id_map.size
    identity = bool(M == N and np.array_equal(uniq, np.arange(1, N + 1)))
    log(f"densify: {'identity (dense==original, 1..N 連番)' if identity else f'remap {M} 個の元idを 1..{M} へ密詰め'}")

    # 元 id → dense id の表（v2-speed）。np.searchsorted(uniq, x)+1 と同じ値を全ての x で返す
    # （uniq に無い id も「uniq の中で x より小さいものの数＋1」）。v2WG でトークン 1 個 32 → 2.5 ns。
    # id の最大が大きすぎる（表が uniq の 4 倍超）ときは以前の二分探索。
    _lut = None
    if not identity and M and int(uniq[-1]) < max(4 * M, 1 << 20) and int(uniq[0]) >= 0:
        _top = int(uniq[-1]) + 1
        _ind = np.zeros(_top + 1, np.int32); _ind[uniq + 1] = 1     # _ind[v] = [v-1 が uniq にある]
        _lut = np.cumsum(_ind, dtype=np.int32); _lut += 1             # _lut[v] = #(uniq < v) + 1
        del _ind

    def remap(a):
        if _lut is None:
            return np.searchsorted(uniq, a) + 1
        return _lut[np.clip(a, 0, _lut.size - 1)]

    def to_dense(a):
        if identity:
            return a
        return remap(a).astype(np.int64)

    s_id_d = to_dense(s_id_o)
    la_d = to_dense(la_o); lb_d = to_dense(lb_o)

    # ---- 保存(dtype を絞る: dense id < 2^31, bp/tok も int32) ----
    def sv(name, arr):
        np.save(os.path.join(args.out, name), arr)
    sv("s_id.npy", s_id_d.astype(np.int32))
    sv("s_bp.npy", s_bp.astype(np.int32))
    sv("l_a.npy", la_d.astype(np.int32)); sv("l_b.npy", lb_d.astype(np.int32))
    sv("l_oa.npy", loa); sv("l_ob.npy", lob)
    sv("p_off.npy", p_off)
    # ---- pass 2: GFA を再走査し、各 path の token を parse → dense int32 化して memmap へ直書き ----
    # RAM に O(T) の token 配列を貯めない(pass 1 で本体を作らない)。常駐は 1 path 分の一時 int64(O(path長))のみ
    # → ピーク RAM は O(N+E)、パス/hap 数に非依存(大 hap の WG でも安全)。int64 は「元 GFA の生 id」を安全に
    # 読むためだけで、値域は dense id ≤ M(<2^31)ゆえ書き込みは int32。p_tok/p_ori は p_off を共有(file order)。
    # 両 memmap の VSZ 予約は T*4B+T*1B=T*5B(PGGB T=8.1e9 で ~40GB)。65GB の int64 part を持たない今は
    # s_vmem 内に収まるので同時マップし 1 回の再走査で両方を書く(GFA 読みは pass1+pass2 の計 2 回)。
    ptok_path = os.path.join(args.out, "p_tok.npy")
    pori_path = os.path.join(args.out, "p_ori.npy")
    w  = np.lib.format.open_memmap(ptok_path, mode="w+", dtype=np.int32, shape=(T,))
    wo = np.lib.format.open_memmap(pori_path, mode="w+", dtype=np.uint8, shape=(T,))
    pos = 0
    _FLUSH_EVERY = 512_000_000          # token 数。dirty ページ RSS を有界化(定期 msync で書き戻し)
    _next_flush = _FLUSH_EVERY

    # ---- ① 用の GFA をこの走査の中で書く(scale, 11-21) ----
    # 分解器(decompose.py)は P/W 行を除いてから渡すので、① 用の GFA にパスは要らない。
    # 以前は pass 2 の後にもう 1 回 GFA を読み、P/W 行のトークンを 1 個ずつ Python で置き換えて書いていた
    # (v2chr20 で 1,339 s＝distill の 8 割、v2WG では 18 h の見込み)。今は S/L ほか P/W 以外の行だけを、
    # pass 1 で作った file order の dense id で置き換えて書く。decompose が P/W を除いた後の中身は以前と同じ。
    dense_mode = None
    if args.emit_dense_gfa and named:
        dense_mode = "named"
        log(f"名前モード: 内部 id の GFA を書く（分解器用、P/W 行は書かない）: {args.emit_dense_gfa}")
    elif args.emit_dense_gfa and not identity:
        dense_mode = "dense"
        log(f"emit dense GFA for ① (bubble decomposition, P/W 行は書かない): {args.emit_dense_gfa}")
    elif args.emit_dense_gfa and is_compressed(args.gfa):
        # 分解器（BubbleFinder・Billi）は圧縮 GFA を読めないので、identity でも伸長した GFA を書く（11-17）
        dense_mode = "plain"
        log(f"圧縮された GFA → ① 用に伸長した GFA を書く: {args.emit_dense_gfa}")
    dg = None
    if dense_mode:
        dg_tmp = args.emit_dense_gfa + ".tmp"
        dg = open(dg_tmp, "w", buffering=1 << 22)
        # file order の dense id(Python の int を速く引くため array に)
        sd = array.array("q", s_id_d.astype(np.int64).tobytes())
        lad = array.array("q", la_d.astype(np.int64).tobytes())
        lbd = array.array("q", lb_d.astype(np.int64).tobytes())
    i_s = i_l = 0
    with open_text(args.gfa) as f:
        for ln in f:
            c = ln[0]
            if c == "P":
                parts = ln.rstrip("\n").split("\t")
                if len(parts) < 3:
                    continue
                if named:
                    tt = [t for t in parts[2].split(",") if t]
                    tok = np.asarray([name2id[t[:-1]] for t in tt], np.int64); ori = np.asarray([t[-1] == "+" for t in tt], np.uint8)
                else:
                    tok = parse_p_ids(parts[2]); ori = parse_p_ori(parts[2])
                n = tok.size
                w[pos:pos + n] = tok if identity else remap(tok)
                wo[pos:pos + n] = ori
                pos += n
            elif c == "W":
                parts = ln.rstrip("\n").split("\t")
                if len(parts) < 7:
                    continue
                if named:
                    tt = WN_RE.findall(parts[6])
                    tok = np.asarray([name2id[x] for _, x in tt], np.int64); ori = np.asarray([o == ">" for o, _ in tt], np.uint8)
                else:
                    tok = parse_w_ids(parts[6]); ori = parse_w_ori(parts[6])
                n = tok.size
                w[pos:pos + n] = tok if identity else remap(tok)
                wo[pos:pos + n] = ori
                pos += n
            else:
                if dg is not None:
                    if dense_mode == "plain":
                        if c in "SLH":
                            dg.write(ln)
                    elif c == "S":
                        p = ln.split("\t"); p[1] = str(sd[i_s]); dg.write("\t".join(p))
                    elif c == "L":
                        p = ln.split("\t"); p[1] = str(lad[i_l]); p[3] = str(lbd[i_l]); dg.write("\t".join(p))
                    elif c == "J" and dense_mode == "named":
                        p = ln.split("\t"); p[1] = str(name2id[p[1]]); p[3] = str(name2id[p[3]]); dg.write("\t".join(p))
                    else:
                        dg.write(ln)      # H など(dense の J は以前どおり置き換えない)
                if c == "S":
                    i_s += 1
                elif c == "L":
                    i_l += 1
                continue
            if pos >= _next_flush:
                w.flush(); wo.flush()
                _next_flush = pos + _FLUSH_EVERY
    assert pos == T, (pos, T)
    if dg is not None:
        dg.close()
        assert i_s == N and i_l == E, (i_s, N, i_l, E)
        os.replace(dg_tmp, args.emit_dense_gfa)
    w.flush(); del w
    wo.flush(); del wo
    sv("p_iswalk.npy", np.asarray(p_iswalk, np.uint8))
    sv("p_start.npy", np.asarray(p_start, np.int64))
    sv("id_map.npy", id_map)
    if args.emit_seq:
        # s_seq.bin(連結生bytes)は上で streaming 済。off は N+1(file order, s_id/s_bp と並列)。
        s_seq_off = np.asarray(s_seq_off, np.int64)
        assert s_seq_off.size == N + 1, (s_seq_off.size, N + 1)
        assert int(s_seq_off[-1]) == int(s_bp.sum()), (int(s_seq_off[-1]), int(s_bp.sum()))
        sv("s_seq_off.npy", s_seq_off)
        log(f"s_seq: {N:,} 葉 total_bp={int(s_seq_off[-1]):,} -> s_seq.bin + s_seq_off.npy")
    with open(os.path.join(args.out, "p_names.txt"), "w") as fh:
        fh.write("\n".join(p_names))
        if p_names:
            fh.write("\n")
    meta = dict(N=N, M=int(M), E=E, P=P, n_p=n_p, n_w=n_w, T=T,
                has_w=bool(n_w), has_ori=True, has_seq=bool(args.emit_seq),
                dense_identity=identity, named=named, gfa=os.path.abspath(args.gfa),
                ref_samples=ref_samples)
    if named:   # 内部 id の順の元の名前（1 行 1 名。内部 id k の名前は k 行目）
        names = [None] * len(name2id)
        for nm, k in name2id.items(): names[k - 1] = nm
        with open(os.path.join(args.out, "seg_names.txt"), "w") as fh:
            fh.write("\n".join(names) + "\n")
    else:
        try: os.remove(os.path.join(args.out, "seg_names.txt"))   # 作り直しで名前モードでなくなったとき
        except FileNotFoundError: pass
    with open(os.path.join(args.out, "meta.json"), "w") as fh:
        json.dump(meta, fh, indent=1)

    # ---- dense GFA(① 用): pass 2 の中で書いた。要らないときは前回の残りを消す ----
    if args.emit_dense_gfa and dense_mode is None:
        if os.path.exists(args.emit_dense_gfa): os.remove(args.emit_dense_gfa)   # 前回の（圧縮入力の）残りを ① が拾わないように
        log("dense=identity → 元 GFA をそのまま ① に使えるので dense GFA は書かない")

    log(f"DONE -> {args.out}/  (meta: {meta})")


if __name__ == "__main__":
    main()
