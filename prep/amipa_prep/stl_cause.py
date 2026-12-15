"""開始喪失の原因の位置（12-15 lof-cause-fix）。genevar_build.py と、既存の出力一式に後付けする genevar_stl_fix.py が共用する。

開始喪失のうち、参照の開始コドンが株の CDS に整列しない（事象の alt が '-'）ものは、genevar が事象の位置を株の CDS の 5' 端に置いていた。
株の CDS が開始コドンを含むエキソンを欠く（大きな欠失・注釈がエキソン 2 から始まる）と、そこは参照と同じ配列の、正常な株も通るノードになり、
原因（欠失の継ぎ目）を指さない。株のパスが遺伝子の途中で始まる（アセンブリのギャップ・グラフに入らなかった区間）ときは、そもそも判定できない。

locate: 株のパスを CDS の 5' 端から上流（転写の向き）へ辿り、
  1) 参照の開始コドンのノード（参照の CDS の 5' 端のトークンのノード）に当たれば → ('start', そのトークン)
  2) 参照のパスで開始コドンより上流（walk_bp まで）にあるノードに当たれば → ('junction', そのトークンの一つ下流)＝上流の参照から外れた最初のトークン
     （欠失の継ぎ目。間に挿入があればその挿入のノード、無ければ継ぎ目の下流側のノード）
  3) どちらにも当たらずにパスの端に着けば → ('pathend', パスの端のトークン)＝上流がこのパスに無い（判定しない）
  4) walk_bp 辿っても当たらなければ → ('none', tk0)（位置は変えない）
参照の遺伝子の中（開始コドンから CDS の 3' 端まで）にも現れるノードは上流の集合から除く（反復などで遺伝子の中のノードに先に当たらないように）。
"""
import numpy as np

WALK_BP = 1_000_000   # 上流へ辿る長さ（株・参照とも）。NA18944#2 の TNKS は参照で 22.5 万 bp 上流に戻る
CHUNK = 20000         # 一度に読むトークン数


def _walk(rd, off, n, p0, d, sbp, walk_bp):
    """パス（ファイルの位置 off、長さ n）のトークン p0 から向き d に、bp の和が walk_bp に達するまで塊で返す: (位置の配列, トークンの配列)"""
    p = p0; acc = 0
    while 0 <= p < n and acc < walk_bp:
        if d > 0: a, b = p, min(n, p + CHUNK)
        else: a, b = max(0, p - CHUNK + 1), p + 1
        t = rd.read("p_tok", off + a, off + b).astype(np.int64)
        pos = np.arange(a, b, dtype=np.int64)
        if d < 0: t = t[::-1]; pos = pos[::-1]
        L = sbp[t]; cs = np.cumsum(L)
        k = int(np.searchsorted(cs, walk_bp - acc, "left")) + 1   # walk_bp に届くトークンまで（それを含む）
        k = min(k, len(t))
        yield pos[:k], t[:k]
        acc += int(cs[k - 1]) if k else 0
        p = int(pos[k - 1]) + d if k else p + d * CHUNK


def ref_sets(rd, p_off, sbp, rp, rs, re, rstrand, walk_bp=WALK_BP):
    """参照のパス rp の CDS の区間 [rs, re)（トークン）と鎖 → (開始コドンのノード, 上流のノードの集合（整列済みの配列）)"""
    off = int(p_off[rp]); n = int(p_off[rp + 1] - off)
    if rstrand == "-": st_tok, up0, d = re - 1, re, 1
    else: st_tok, up0, d = rs, rs - 1, -1
    start_node = int(rd.read("p_tok", off + st_tok, off + st_tok + 1)[0])
    body = np.unique(rd.read("p_tok", off + rs, off + re).astype(np.int64))
    up = [t for _, t in _walk(rd, off, n, up0, d, sbp, walk_bp)]
    up = np.unique(np.concatenate(up)) if up else np.zeros(0, np.int64)
    up = up[~np.isin(up, body)]
    return start_node, up


def locate(rd, p_off, sbp, hp, hstrand, tk0, start_node, up, walk_bp=WALK_BP):
    """株のパス hp（鎖 hstrand）の CDS の 5' 端のトークン tk0 から上流へ辿る → (種類, トークン)。種類は上の 1)〜4)"""
    off = int(p_off[hp]); n = int(p_off[hp + 1] - off)
    d = 1 if hstrand == "-" else -1   # 上流（転写の向きの逆）へ
    last = tk0
    for pos, t in _walk(rd, off, n, tk0, d, sbp, walk_bp):
        hs = np.flatnonzero(t == start_node)
        hu = np.flatnonzero(np.isin(t, up)) if len(up) else np.zeros(0, np.int64)
        i_s = int(hs[0]) if hs.size else None; i_u = int(hu[0]) if hu.size else None
        if i_s is not None and (i_u is None or i_s <= i_u): return "start", int(pos[i_s])
        if i_u is not None:
            p = int(pos[i_u]); return "junction", (p - d if p != tk0 else tk0)
        last = int(pos[-1]) if len(pos) else last
    if (d < 0 and last == 0) or (d > 0 and last == n - 1): return "pathend", last
    return "none", tk0
