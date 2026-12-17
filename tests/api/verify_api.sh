#!/bin/bash
# 生きている backend に DB を 1 つ指定して、各機能の endpoint を順に叩く。
# verify_db.py が「材料があるか」を見るのに対し、こちらは「実際に応答が返るか」を見る。
#
#   使い方: ./verify_api.sh <db ファイル名（DB_DIR 相対）> <host:port>
#   例:     ./verify_api.sh chrY.db localhost:3001
#           PY=python3 ./verify_api.sh graph.db localhost:3001
#
# 判定は judge.py（200 かつ error キー無し かつ 空でない）。
# ★空応答を失敗にするのが要点: 矩形の取り違えで [] が返り「速い!」と誤読した事故がある
#   (covpack/RESULTS.md の負の対照)。矩形/層/ノード名/hap 範囲は必ず DB 自身の応答から取る
#   (pick.py)。データが無いのが正常な機能だけ allow-empty を付ける。
#
# ★引数名はコードを正とする（推測すると 400 が返り「機能が壊れている」と誤読する）:
#   ビューポート = x1,x2,y1,y2（minX/maxX ではない）／検索 = name（q ではない）／
#   /ribbon = groups（gid の CSV）／/cnv = units（"lo:hi" の CSV）／
#   /node_features・/variant_track = node／/read_alignments = nodes／/goto = contig,bp
set -uo pipefail
cd "$(dirname "$0")"
DB="${1:?db ファイル名を指定}"
HP="${2:?host:port を指定（例 localhost:3001）}"
API="http://$HP/api"
PY="${PY:-python3}"
# 11-18: DB 名を URL に入れる前に符号化する（GFA 名から付いた `15-wheat10+.db` の + が空白と解釈されて開けなかった）
DB=$("$PY" -c 'import sys, urllib.parse; print(urllib.parse.quote(sys.argv[1], safe=""))' "$DB")
PASS=0; FAIL=0; declare -a FAILED

get() { curl -sS --max-time 300 "$API/$1" 2>/dev/null; }

hit() {  # hit <ラベル> <パス+クエリ> [allow-empty] [JSON 本文（あれば POST）]
  local label="$1" q="$2" allow="${3:-}" body="${4:-}" code v tmp
  tmp=$(mktemp)
  if [ -n "$body" ]; then
    code=$(curl -sS -o "$tmp" -w '%{http_code}' --max-time 300 -X POST -H 'Content-Type: application/json' --data-binary "$body" "$API/$q" 2>/dev/null || echo 000)
  else
    code=$(curl -sS -o "$tmp" -w '%{http_code}' --max-time 300 "$API/$q" 2>/dev/null || echo 000)
  fi
  v=$("$PY" judge.py "$code" "$allow" < "$tmp")
  rm -f "$tmp"
  if [[ "$v" == OK* ]]; then
    PASS=$((PASS+1)); printf "  OK   %-30s %s\n" "$label" "${v#OK }"
  else
    FAIL=$((FAIL+1)); FAILED+=("$label"); printf "  NG   %-30s %s\n" "$label" "${v#NG }"
  fi
}

echo "##### API 検査: $DB  ($API)"
read -r ML X1 Y1 X2 Y2 <<<"$(get "stats?db=$DB" | "$PY" pick.py bbox)"
if [ -z "${X1:-}" ] || [ "$X1" = "None" ]; then
  echo "  NG /stats から world が取れない → 矩形が作れないので中止"; exit 1
fi
# 全域の中央 1/4 を見る矩形（空にならず、かつ全件でもない）。層は中間層。
R=$("$PY" -c "
x1,y1,x2,y2=map(float,'$X1 $Y1 $X2 $Y2'.split())
cx,cy=(x1+x2)/2,(y1+y2)/2; w,h=(x2-x1)/4,(y2-y1)/4
print(f'x1={cx-w}&x2={cx+w}&y1={cy-h}&y2={cy+h}')")
L=$(( ML > 4 ? 4 : ML ))
echo "  stats: maxlayer=$ML world=[$X1,$Y1]..[$X2,$Y2] → 層 L=$L / 矩形=中央 1/4"

# 以降のリクエストに使う値を DB 自身から取る
# パスの無いグラフ（P・W 行なし）では、パスの一覧と参照コンティグが空なのが正常（11-17）
NOPATH=$(get "path_groups?db=$DB" | "$PY" -c 'import json,sys; d=json.load(sys.stdin); print("allow-empty" if not (d.get("groups") if isinstance(d, dict) else d) else "")' 2>/dev/null || true)
[ -n "$NOPATH" ] && echo "  （パスの無いグラフ: /path_groups と /ref_contigs は空を許す）"
GID=$(get "path_groups?db=$DB" | "$PY" pick.py gid)          # 1 サンプル分の gid 範囲 "lo-hi"
GCSV=$(get "path_groups?db=$DB" | "$PY" pick.py gidcsv)      # /ribbon 用の gid CSV
NAME=$(get "nodes?db=$DB&layer=$L&$R&nx=fast" | "$PY" pick.py node)
# 配列/MSA は **葉**でないと成立しない（cluster ノードは node_sequence が 404）。最下層から取る。
RS=$("$PY" -c "
x1,y1,x2,y2=map(float,'$X1 $Y1 $X2 $Y2'.split())
cx,cy=(x1+x2)/2,(y1+y2)/2; w,h=(x2-x1)/80,(y2-y1)/80
print(f'x1={cx-w}&x2={cx+w}&y1={cy-h}&y2={cy+h}')")   # 葉の層は中央の小さな矩形で（R だと ecoli50 で 317 MB になり、配信中の主スレッドを 9 秒塞ぐ）
LEAF=$(get "nodes?db=$DB&layer=$ML&$RS&nx=fast" | "$PY" pick.py node)
# ★/nodes_by_name は SQL に `AND n.layer_index = 1` が固定で入っている（用途が L1 限定）。
#   他の層の名前を渡すと必ず空が返るので、L1 の名前で試す。
N1=$(get "nodes?db=$DB&layer=1&x1=-1e9&x2=1e9&y1=-1e9&y2=1e9&nx=fast" | "$PY" pick.py node)
RC=$(get "ref_contigs?db=$DB" | "$PY" pick.py refctg)
echo "  sel=$GID / groups=$GCSV / node=$NAME / leaf=$LEAF / ref contig(id)=$RC"

echo "-- 表示の中核"
hit "/stats"               "stats?db=$DB"
hit "/pick_layer"          "pick_layer?db=$DB&layer=$L&$R"
hit "/nodes 従来経路"      "nodes?db=$DB&layer=$L&$R"
hit "/nodes nx=fast"       "nodes?db=$DB&layer=$L&$R&nx=fast"
hit "/edges"               "edges?db=$DB&layer=$L&$R"
hit "/nodes_grid"          "nodes_grid?db=$DB&layer=$L&$R"
hit "/node_count"          "node_count?db=$DB&layer=$L&$R"

echo "-- リボン / hap 絞り込み / 深さ・多重度"
hit "/path_groups"         "path_groups?db=$DB" $NOPATH
[ -n "$GCSV" ] && hit "/ribbon"            "ribbon?db=$DB&layer=$L&$R&groups=$GCSV"
if [ -n "$GID" ]; then
  hit "/nodes hap 絞り込み" "nodes?db=$DB&layer=$L&$R&nx=fast&sel=$GID"
  hit "/edges hap 絞り込み" "edges?db=$DB&layer=$L&$R&sel=$GID"
  hit "/pick_layer 絞り込み" "pick_layer?db=$DB&layer=$L&$R&sel=$GID"
  hit "/cnv (多重度)"        "cnv?db=$DB&layer=$L&$R&units=${GID/-/:}"
  # 11-22: 被覆の表を読む経路（hapcov1 / f0 のどちらでも）。コンティグ 1 本の選択＝厳密判定、θ>0 の帯＝q を読む
  # 矩形は全域（release-2612: 中央 1/4 だと、短いコンティグの多い株（fly16 の dm6 は 1,697 本）の先頭のコンティグが外れて空になった）
  C1=${GID%%-*}; RW="x1=$X1&x2=$X2&y1=$Y1&y2=$Y2"
  hit "/nodes コンティグ選択"  "nodes?db=$DB&layer=$L&$RW&nx=fast&sel=$C1"
  hit "/edges コンティグ選択"  "edges?db=$DB&layer=$L&$RW&sel=$C1"
  [ -n "$GCSV" ] && hit "/ribbon θ=0.3"   "ribbon?db=$DB&layer=$L&$R&groups=$GCSV&theta=0.3"
  NID=$(get "nodes?db=$DB&layer=$L&$R&nx=fast&sel=$GID" | "$PY" -c 'import sys,json; d=json.load(sys.stdin); d=d.get("nodes", d) if isinstance(d, dict) else d; print(d[0]["id"] if d else "")' 2>/dev/null)
  [ -n "$NID" ] && hit "/node_paths"   "node_paths?db=$DB&id=$NID"
  [ -n "$NID" ] && hit "/node_paths 向き・リード（api 4）" "node_paths?db=$DB&id=$NID&ori=1&reads=1"   # 11-25: inspector の通る株・リード
  # 11-26（api 6）: 辺。見えている辺を 1 本（/edges の最初の行）
  EQ=$(get "edges?db=$DB&layer=$L&$R" | "$PY" -c 'import sys,json,urllib.parse as u; d=json.load(sys.stdin); d=d.get("edges", d) if isinstance(d, dict) else d; e=next((x for x in d if x.get("source") and x.get("target")), None); print("layer=%s&source=%s&target=%s" % (sys.argv[1], u.quote(e["source"]), u.quote(e["target"])) if e else "")' "$L" 2>/dev/null)
  [ -n "$EQ" ] && hit "/edge_info（api 6）" "edge_info?db=$DB&$EQ"
fi
hit "/max_coverage"        "max_coverage?db=$DB"
hit "/max_hb"              "max_hb?db=$DB"
hit "/max_mult"            "max_mult?db=$DB"
hit "/leaf_bases"          "leaf_bases?db=$DB&layer=$L&$R" allow-empty

echo "-- 参照座標 / 検索 / 配列 / MSA"
hit "/ref_contigs"         "ref_contigs?db=$DB" $NOPATH
[ -n "$RC" ] && hit "/goto 参照座標"   "goto?db=$DB&contig=$RC&bp=1000000"
if [ -n "$NAME" ]; then
  hit "/node_info"         "node_info?db=$DB&name=$NAME"
  hit "/nodes_by_name (L1)" "nodes_by_name?db=$DB&names=$N1"
  hit "/search 完全一致"   "search?db=$DB&name=$NAME"
  hit "/search 部分一致"   "search?db=$DB&name=${NAME:1:5}"
  hit "/expand_node"       "expand_node?db=$DB&node=$NAME"
  hit "/node_features"     "node_features?db=$DB&node=$NAME" allow-empty
  hit "/variant_track"     "variant_track?db=$DB&node=$NAME" allow-empty
  hit "/read_alignments"   "read_alignments?db=$DB&nodes=$NAME" allow-empty
fi
if [ -n "$LEAF" ]; then
  hit "/node_sequence (葉)" "node_sequence?db=$DB&name=$LEAF"
  # 11-17: /leaf_bases は 1 bp の葉だけを返す。葉がすべて k 塩基以上の de Bruijn グラフ（unitig）では空が正常
  hit "/leaf_bases (葉)"    "leaf_bases?db=$DB&layer=$ML&$R" allow-empty
fi


echo "-- Traversals（.trav がある DB だけ。無ければ SKIP）"
#   範囲は /trav/root の座標の数 R から取る（中央の狭い窓と広い窓）。塩基の段の要求は /trav/cols の行（pid・tw0・tw1・dir）から画面と同じ形で組む
TR=$(get "trav/root?db=$DB")
TRR=$("$PY" -c 'import sys,json; j=json.load(sys.stdin); print(int(j.get("R") or 0), 1 if j.get("hasReads") else 0, 1 if j.get("hasAnn") else 0)' <<<"$TR" 2>/dev/null || echo "0 0 0")
read -r TRN THR THA <<<"$TRR"
if [ "${TRN:-0}" -gt 0 ]; then
  TX0=$((TRN / 2)); TX1=$((TRN / 2 + 400)); WX0=$((TRN / 2)); WX1=$((TRN / 2 + TRN / 20))
  hit "/trav/root"               "trav/root?db=$DB"
  hit "/trav/atoms"              "trav/atoms?db=$DB&minanch=50"
  hit "/trav/range (広い窓)"     "trav/range?db=$DB&x0=$WX0&x1=$WX1&minanch=50"
  hit "/trav/range (全体・画素の幅)" "trav/range?db=$DB&x0=0&x1=$((TRN - 1))&minanch=50&pxw=1000&bx=0,$TRN"
  # 11-26: 詳細度の段（.linlod）とその場の要約（lod=0）が同じ窓で同じ株の行と同じ数を返すか（要約にならない小さな DB は両方とも全行）
  LLV=$("$PY" - "$API" "$DB" "$TRN" <<'PYEOF'
import json, sys, urllib.request
api, db, n = sys.argv[1], sys.argv[2], int(sys.argv[3])
q = f"{api}/trav/range?db={db}&x0=0&x1={n - 1}&minanch=50&pxw=1000&bx=0,{n}"
a = json.load(urllib.request.urlopen(q + "&lod=0", timeout=300)); b = json.load(urllib.request.urlopen(q, timeout=300))
if "error" in a or "error" in b: print("NG error"); sys.exit()
na, nb = a.get("ntrav", len(a["trav"])), b.get("ntrav", len(b["trav"]))
ha = sorted(h["hid"] for h in (a.get("sum") or {}).get("H", [])); hb = sorted(h["hid"] for h in (b.get("sum") or {}).get("H", []))
if not b.get("lod"): print(f"OK 段なし（その場の経路）ntrav {na}"); sys.exit()
ok = abs(na - nb) <= max(2, 0.01 * na) and set(ha) <= set(hb) | set(r["hid"] for r in b["trav"])
print(("OK" if ok else "NG") + f" 段 L={b['lod']['L']} ntrav {nb}（その場 {na}）・株の列 {len(hb)}（その場 {len(ha)}）・詳細の行 {len(b['trav'])}")
PYEOF
)
  if [[ "$LLV" == OK* ]]; then PASS=$((PASS+1)); printf "  OK   %-30s %s\n" "/trav/range 段とその場の一致" "${LLV#OK }"; else FAIL=$((FAIL+1)); FAILED+=("/trav/range 段とその場の一致"); printf "  NG   %-30s %s\n" "/trav/range 段とその場の一致" "${LLV#NG }"; fi
  hit "/trav/cols (広い窓)"      "trav/cols?db=$DB&x0=$WX0&x1=$WX1&ncol=1000&minanch=50"
  hit "/trav/cols (狭い窓)"      "trav/cols?db=$DB&x0=$TX0&x1=$TX1&ncol=400&minanch=50"
  hit "/trav/nleaf"              "trav/nleaf?db=$DB&x0=$TX0&x1=$TX1"
  # 11-25（api 5）: 株の区間（mode=x、合意座標の狭い窓を、窓を通る最初の株で）と、その区間の配列
  IVH=$(get "trav/range?db=$DB&x0=$TX0&x1=$TX1&minanch=1" | "$PY" -c 'import sys,json,urllib.parse; d=json.load(sys.stdin); t=(d.get("trav") or [{}])[0]; print(urllib.parse.quote(str(t.get("hap") or "")) if t.get("hap") else t.get("hid",""))' 2>/dev/null)
  HAPN=$(echo "$TR" | "$PY" -c 'import sys,json,urllib.parse; d=json.load(sys.stdin); print(urllib.parse.quote(d["haps"][int(sys.argv[1])]["hap"]) if sys.argv[1].isdigit() else sys.argv[1])' "$IVH" 2>/dev/null)
  if [ -n "$HAPN" ]; then
    hit "/trav/interval (mode=x)"  "trav/interval?db=$DB&hap=$HAPN&mode=x&x0=$TX0&x1=$TX1"
    IVQ=$(get "trav/interval?db=$DB&hap=$HAPN&mode=x&x0=$TX0&x1=$TX1" | "$PY" -c 'import sys,json; c=json.load(sys.stdin)["cands"][0]; print("pid=%d&start=%d&end=%d" % (c["pid"], c["start"], min(c["end"], c["start"] + 50000)))' 2>/dev/null)
    [ -n "$IVQ" ] && hit "/seq/path (区間の配列)"  "seq/path?db=$DB&$IVQ"
    # 11-26（api 7）: 比較（同じ区間どうしを minimap2 で。区間の 1 塩基目の位置 → ノード）
    CMPB=$(get "trav/interval?db=$DB&hap=$HAPN&mode=x&x0=$TX0&x1=$TX1" | "$PY" -c 'import sys,json; c=json.load(sys.stdin)["cands"][0]; s={"kind":"interval","pid":c["pid"],"path":c["path"],"start":c["start"],"end":min(c["end"],c["start"]+20000)}; print(json.dumps({"db":sys.argv[1],"a":s,"b":s,"orient":"auto","shared":1}))' "$DB" 2>/dev/null)
    [ -n "$CMPB" ] && hit "/compare (minimap2、同じ区間)" "compare" "" "$CMPB"
    PPQ=$(echo "$IVQ" | sed -E 's/&end=[0-9]+//; s/start=/pos=/')
    [ -n "$IVQ" ] && hit "/trav/pathpos"  "trav/pathpos?db=$DB&$PPQ"
  fi
  hit "/trav/nodeset"            "trav/nodeset?db=$DB&x0=$TX0&x1=$TX1&minanch=50"
  hit "/trav/nodes (寄せる先)"   "trav/nodes?db=$DB&x0=$WX0&x1=$WX1&max=500"
  TNM=$(get "trav/nodeset?db=$DB&x0=$TX0&x1=$TX1&minanch=50" | "$PY" -c 'import sys,json; print(",".join(json.load(sys.stdin).get("names", [])[:20]))' 2>/dev/null)
  [ -n "$TNM" ] && hit "/trav/locate"  "trav/locate?db=$DB&names=$TNM"
  if get "trav/genes?db=$DB&x0=$TX0&x1=$TX1&minanch=50" | grep -q '.genes サイドカーが無い'; then echo "  SKIP /trav/genes, genedensity, findgene（.genes 無し）"
  else
    hit "/trav/genes"            "trav/genes?db=$DB&x0=$WX0&x1=$WX1&minanch=50" allow-empty
    hit "/trav/genelist"         "trav/genelist?db=$DB&x0=$WX0&x1=$WX1&minanch=50" allow-empty   # 12-11: Linear の遺伝子の一覧（株ごとの写しを遺伝子ごとに束ねた行）
    # 12-11: 正式名と機能の分類（<db>.gfunc のある DB だけ）。分類の番号が func.cats の範囲・正式名か分類の付いた遺伝子がある・無い DB では列を付けない
    GF=$(get "trav/genelist?db=$DB&x0=$WX0&x1=$WX1&minanch=50" | "$PY" -c 'import sys,json
d=json.load(sys.stdin); g=d.get("genes") or []; f=d.get("func")
if d.get("tooMany"): print("SKIP 範囲の遺伝子が多すぎる"); sys.exit()
if not f:
    print("OK .gfunc 無し（列なし）" if not any("cat" in x or "fn" in x for x in g) else "NG .gfunc が無いのに分類の列がある"); sys.exit()
n=len(f.get("cats") or []); bad=[x["name"] for x in g if "cat" in x and not (0 <= x["cat"] < n)]
k=sum(1 for x in g if x.get("fn") or "cat" in x)
print(("NG 分類の番号が範囲外: " + ",".join(bad[:5])) if bad else ("OK taxon %s・分類 %d 種・正式名か分類のある遺伝子 %d / %d" % (f.get("taxon"), n, k, len(g)) if (k or not g) else "NG 正式名も分類も付いた遺伝子が無い"))' 2>&1)
    if [[ "$GF" == OK* ]]; then PASS=$((PASS+1)); printf "  OK   %-30s %s\n" "/trav/genelist（func）" "${GF#OK }"
    elif [[ "$GF" == SKIP* ]]; then printf "  SKIP %-30s %s\n" "/trav/genelist（func）" "${GF#SKIP }"
    else FAIL=$((FAIL+1)); FAILED+=("/trav/genelist（func）"); printf "  NG   %-30s %s\n" "/trav/genelist（func）" "${GF#NG }"; fi
    hit "/trav/genedensity"      "trav/genedensity?db=$DB&x0=0&x1=$TRN&nbin=200" allow-empty
    hit "/trav/findgene"         "trav/findgene?db=$DB&q=a" allow-empty
    # 1 株の GFF の書き出し（株の名前はパス名の # の前、# の無い GRCh38.chr1 は最初の . の前＝genes_build.py と同じ。遺伝子の検索結果のパスから取る）
    # 写した注釈（genes_project）だけの株は自分の GFF を持たないので、検索結果の株を順に試し、元の GFF を持つ株で確かめる（11-04: fly16 は参照だけが注釈を持つ）
    GACCS=$(get "trav/findgene?db=$DB&q=a" | "$PY" -c 'import sys,json; h=json.load(sys.stdin).get("hits") or []; seen=[]
for x in h:
    p=x["path"]; a=p.split("#")[0] if "#" in p else p.split(".")[0]
    if a not in seen: seen.append(a)
print(" ".join(seen[:20]))' 2>/dev/null)
    GACC=""; GFF1=""
    for a in $GACCS; do GFF1=$(curl -sS --max-time 120 "$API/trav/gff?db=$DB&acc=$a" | head -c 200 | head -1); if [ "$GFF1" = "##gff-version 3" ] || [ "$(printf '%s' "$GFF1" | awk -F'\t' '{print NF}')" = 9 ]; then GACC=$a; break; fi; done   # release-2612: GTF の元（fly16 の dm6.gtf）は見出しが無く 1 行目から 9 列の行
    if [ -n "$GACCS" ]; then
      if [ -n "$GACC" ]; then PASS=$((PASS+1)); printf "  OK   %-30s %s\n" "/trav/gff" "$GACC の 1 行目が ##gff-version 3 か 9 列の行"; else FAIL=$((FAIL+1)); FAILED+=("/trav/gff"); echo "  NG   /trav/gff                      検索結果の株（$GACCS）のどれも GFF を返さない: ${GFF1:0:80}"; fi
    fi
  fi
  # rel-fixes: Linear の見出しの参照位置（x → 参照の bp、/trav/refpts）が参照座標と合うか。直線の補いは長い行で 0.8〜1.9 Mb ずれていた
  RPV=$("$PY" refpos.py "$API" "$DB")
  case "$RPV" in
    OK*)   PASS=$((PASS+1)); printf "  OK   %-30s %s\n" "Linear の参照位置" "${RPV#OK }" ;;
    SKIP*) echo "  SKIP Linear の参照位置（${RPV#SKIP }）" ;;
    *)     FAIL=$((FAIL+1)); FAILED+=("Linear の参照位置"); printf "  NG   %-30s %s\n" "Linear の参照位置" "${RPV#NG }" ;;
  esac
  if [ "$THR" = 1 ]; then
    hit "/trav/reads (広い窓・深さ)" "trav/reads?db=$DB&x0=$WX0&x1=$WX1"
    hit "/trav/reads (狭い窓)"       "trav/reads?db=$DB&x0=$TX0&x1=$TX1"
  else echo "  SKIP /trav/reads（リードのサイドカー無し）"; fi
  TBM=$(get "trav/cols?db=$DB&x0=$TX0&x1=$TX1&ncol=400&minanch=50" | "$PY" -c 'import sys,json; j=json.load(sys.stdin); r=[[x["pid"], x["tw0"], x["tw1"] + 1, 1 if x["dir"] >= 0 else -1] for x in j.get("rows", []) if x["tw0"] >= 0]; print(json.dumps({"db": sys.argv[1], "ranges": r, "flank": 0, "cap": 0, "maxLeaves": 3000, "label": "api", "reads": {"max": 10}}) if r else "")' "$DB" 2>/dev/null)
  if [ -n "$TBM" ]; then hit "/bubble_msa/ranges (Traversals の塩基の段)" "bubble_msa/ranges" "" "$TBM"
    # 12-18: 全リードの鎖別の本数。行（reads.max 大）を数えたものと、9 割以上の列で深さが合うこと
    RTV=$("$PY" - "$API" "$TBM" <<'P' 2>/dev/null
import sys,json,base64,struct,urllib.request as u
A,q=sys.argv[1],json.loads(sys.argv[2])
def post(p,b): return json.loads(u.urlopen(u.Request(A+"/"+p,json.dumps(b).encode(),{"Content-Type":"application/json"}),timeout=300).read())
q["reads"]={"max":100000}; m=post("bubble_msa/ranges",q); rd=[r for r in m["rows"] if r.get("read")]
if not rd: print("SKIP"); raise SystemExit
rc=set(m["rcn"]); sg=[x for i,c in enumerate(m["cols"]) if c["kind"]=="base" for n,s in zip(c["nodes"],c["so"]) if s>=0 for x in (int(n[1:]),int(int(n[1:]) in rc),i,s,1)]
t=post("trav/readtally",{"db":q["db"],"ncol":len(m["cols"]),"segs":sg}); U=lambda k: [struct.unpack(f"<{len(b)//2}H",b) for b in (base64.b64decode(x[k]) for x in t["keys"])]
P=[sum(v) for v in zip(*U("dp"))]; M=[sum(v) for v in zip(*U("dm"))]; ok=n=0
for i in range(len(m["cols"])):
    c=[0,0]
    for r in rd: c[r["strand"]=="-"]+=r["seq"][i] not in ".~"
    n+=1; ok+=abs(P[i]-c[0])<=2 and abs(M[i]-c[1])<=2
print("OK" if ok>=.9*n else "NG", f"合う列 {ok}/{n}（反復・窓の端は合わないことがある）")
P
)
    case "$RTV" in OK*) PASS=$((PASS+1)); printf "  OK   %-30s %s\n" "/trav/readtally 鎖別の本数" "${RTV#OK }";; SKIP) echo "  SKIP /trav/readtally（範囲にリードが無い）";; *) FAIL=$((FAIL+1)); FAILED+=("/trav/readtally"); printf "  NG   %-30s %s\n" "/trav/readtally 鎖別の本数" "${RTV:-応答が無い}";; esac
  else FAIL=$((FAIL+1)); FAILED+=("/trav/cols の行"); echo "  NG   /trav/cols の行             狭い窓に通過が無い"; fi
  if [ "$THA" = 1 ]; then
    ACT=$(get "ref_contigs?db=$DB" | "$PY" -c 'import sys,json; j=json.load(sys.stdin); c=(j.get("contigs") or j) if isinstance(j, (dict, list)) else []; c=c[0] if isinstance(c, list) and c else {}; print(c.get("name") or c.get("contig") or "")' 2>/dev/null)
    ACN=$(echo "$ACT" | sed 's/.*#//')
    [ -n "$ACN" ] && hit "/trav/ann"  "trav/ann?db=$DB&contig=$ACN&s=1000000&e=1100000"
  fi
else
  echo "  SKIP Traversals（.trav 無し）"
fi

echo "-- Homology（/homol、api 8。.homol が無い DB は「使えない」の応答を確かめる。負の対照は AMIPA_HOMOL_NEG に DB 名を空白区切りで）"
while IFS=$'\t' read -r hv hd; do
  case "$hv" in
    OK\ *)   PASS=$((PASS+1)); printf "  OK   %-30s %s\n" "${hv#OK }" "$hd" ;;
    SKIP\ *) printf "  SKIP %-30s %s\n" "${hv#SKIP }" "$hd" ;;
    *)       FAIL=$((FAIL+1)); FAILED+=("${hv#NG }"); printf "  NG   %-30s %s\n" "${hv#NG }" "$hd" ;;
  esac
done < <("$PY" homol_check.py "$API" "$DB" ${AMIPA_HOMOL_NEG:-} 2>&1)

echo "-- アノテ / その他（データが無ければ空が正常 = allow-empty）"
hit "/annot_dicts"         "annot_dicts?db=$DB" allow-empty
hit "/gene_features"       "gene_features?db=$DB&layer=$L&$R" allow-empty
# rel-fixes: グラフ側の遺伝子（.annot の gene、上部の Find → Gene）。あれば名前の一覧と移動先（cx/cy）・エキソンが引けるか。
#   Linear にだけ遺伝子があって（.genes）グラフ側に無いときは、作り方の指定漏れ（--gene）の疑いとして知らせる
GAV=$(get "stats?db=$DB" | "$PY" -c 'import sys,json; print(1 if json.load(sys.stdin).get("geneAvail") else 0)' 2>/dev/null || echo 0)
if [ "$GAV" = 1 ]; then
  GV=$(get "gene_features?db=$DB" | "$PY" -c 'import sys,json; g=json.load(sys.stdin).get("genes") or []; ok=[x for x in g if x.get("cx") is not None and x.get("cy") is not None]
pc=[x for x in ok if x.get("gtype")=="protein_coding"] or ok
print(len(g), len(ok), pc[0]["name"] if pc else "")' 2>/dev/null)
  read -r GN GOK GNM <<<"$GV"
  if [ "${GOK:-0}" -gt 0 ] && [ -n "$GNM" ]; then PASS=$((PASS+1)); printf "  OK   %-30s %s\n" "Find → Gene（遺伝子の一覧）" "$GN 個・移動先あり $GOK 個"
    hit "/gene_exons"  "gene_exons?db=$DB&gene=$GNM"
  else FAIL=$((FAIL+1)); FAILED+=("Find → Gene"); echo "  NG   Find → Gene                    geneAvail なのに移動先のある遺伝子が無い（$GV）"; fi
elif [ "${TRN:-0}" -gt 0 ] && get "trav/findgene?db=$DB&q=a" | grep -qE '"(hits|genes)":\[\{'; then
  echo "  WARN Find → Gene                    Linear には遺伝子（.genes）があるが、グラフ側の遺伝子（.annot の gene）が無い。作るときに --gene（参照の GTF/GFF3）を付けたか確かめる"
fi
hit "/databases"           "databases"
hit "/version"             "version"
hit "/dbinfo"              "dbinfo"
# 表示名と出所（manifest.json の label・provenance）。一覧にこの DB が載り label の欄があること、
#   manifest のある DB は出所（元の GFA の名前・ハプロタイプの数・参照）が返ること。manifest の無い DB は label=null で通す
DBI=$( { get "dbinfo"; echo; get "dbinfo?db=$DB"; } | "$PY" -c '
import sys, json, urllib.parse
db = urllib.parse.unquote(sys.argv[1]); lines = sys.stdin.read().split("\n", 1)
try: lst = json.loads(lines[0]); one = json.loads(lines[1])
except Exception as e: print("NG JSON でない", e); sys.exit()
row = [x for x in lst if x.get("db") == db]
if not row or "label" not in row[0]: print("NG 一覧にこの DB か label の欄が無い"); sys.exit()
if one.get("db") != db or "label" not in one or "provenance" not in one: print("NG dbinfo?db= に db・label・provenance の欄が無い"); sys.exit()
if row[0]["label"] != one["label"]: print("NG 一覧と個別で label が違う"); sys.exit()
if not one.get("manifest"): print("OK manifest なし（label なし・出所なし）"); sys.exit()
p = one["provenance"] or {}; g = p.get("graph") or {}
miss = [k for k, v in (("source.gfa", (p.get("source") or {}).get("gfa")), ("graph.n_haplotypes", g.get("n_haplotypes")), ("graph.reference", g.get("reference"))) if v in (None, "")]
print(("NG 出所の欠け: " + ", ".join(miss)) if miss else "OK label=%r GFA=%s hap=%s builder=%s" % (one["label"], p["source"]["gfa"], g["n_haplotypes"], g.get("builder")))
' "$DB")
if [[ "$DBI" == OK* ]]; then PASS=$((PASS+1)); printf "  OK   %-30s %s\n" "/dbinfo?db=（表示名と出所）" "${DBI#OK }"
else FAIL=$((FAIL+1)); FAILED+=("/dbinfo?db="); printf "  NG   %-30s %s\n" "/dbinfo?db=（表示名と出所）" "${DBI#NG }"; fi

echo
echo "===== PASS $PASS / FAIL $FAIL"
if [ $FAIL -gt 0 ]; then printf '  失敗: %s\n' "${FAILED[@]}"; exit 1; fi
exit 0
