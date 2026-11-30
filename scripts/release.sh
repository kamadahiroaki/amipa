#!/bin/bash
# Make a release in two runs of the same command.
#
#   scripts/release.sh 0.2.2     # 1st run: writes .github/release-notes/v0.2.2.md (a draft
#                                #          copied from the previous release) and lists the commits
#   (edit the draft: replace the TODO lines)
#   scripts/release.sh 0.2.2     # 2nd run: bumps the version, commits, tags v0.2.2 and pushes
#
# After the push, CI builds the images (:0.2.2, :0.2, :latest) and then creates the
# GitHub Release "AMIPA 0.2.2" with the notes file as its body. Zenodo picks up the Release.
set -euo pipefail

V=${1:?usage: scripts/release.sh X.Y.Z}
[[ $V =~ ^[0-9]+\.[0-9]+\.[0-9]+$ ]] || { echo "version must be X.Y.Z: $V" >&2; exit 2; }
T=v$V
cd "$(git rev-parse --show-toplevel)"
N=.github/release-notes/$T.md

git fetch -q --tags origin
git rev-parse -q --verify "refs/tags/$T" >/dev/null && { echo "tag $T already exists" >&2; exit 1; }
PREV=$(git describe --tags --abbrev=0 --match 'v[0-9]*' 2>/dev/null || true)

# ---- 1st run: draft the notes ----
if [[ ! -f $N ]]; then
  BASE=$(ls .github/release-notes/v*.md 2>/dev/null | sort -V | tail -1)
  [[ -n $BASE ]] || { echo "no previous notes in .github/release-notes/" >&2; exit 1; }
  OLD=$(basename "$BASE" .md); OLD=${OLD#v}
  # Same layout as the previous release: version strings replaced, the "Fixes/Changes in" list emptied
  python3 - "$BASE" "$N" "$OLD" "$V" <<'PY'
import re, sys
src, dst, old, new = sys.argv[1:]
out, skip = [], False
for line in open(src).read().replace(old, new).splitlines():
    if re.match(r"^(Fixes|Changes) in ", line):
        out += [f"Fixes in {new}", "- TODO"]; skip = True; continue
    if skip:
        if line.startswith("- "): continue
        skip = False
    out.append(line)
open(dst, "w").write("\n".join(out).rstrip("\n") + "\n")
PY
  echo "wrote $N (from $(basename "$BASE"))"
  echo "commits since ${PREV:-the start}:"
  git log --no-merges --format='  - %s' ${PREV:+$PREV..}HEAD
  echo
  echo "Edit $N (replace the TODO lines), then run: scripts/release.sh $V"
  exit 0
fi

# ---- 2nd run: check, bump, tag, push ----
grep -q TODO "$N" && { echo "$N still has TODO" >&2; exit 1; }
[[ $(git rev-parse --abbrev-ref HEAD) == main ]] || { echo "not on main" >&2; exit 1; }
FILES=(CITATION.cff viewer/backend/package.json viewer/frontend/package.json docs/en/setup/01-install.md docs/ja/setup/01-install.md)
git diff --quiet HEAD -- "${FILES[@]}" || { echo "uncommitted changes in ${FILES[*]}" >&2; exit 1; }
[[ $(git rev-list --count HEAD..origin/main) == 0 ]] || { echo "origin/main has commits you don't have; pull first" >&2; exit 1; }

sed -i -E "s/^version: \".*\"/version: \"$V\"/; s/^date-released: \".*\"/date-released: \"$(date +%F)\"/" CITATION.cff
sed -i -E "0,/\"version\": \"[^\"]*\"/s//\"version\": \"$V\"/" viewer/backend/package.json viewer/frontend/package.json
sed -i -E "s/\`:[0-9]+\.[0-9]+\.[0-9]+\`/\`:$V\`/; s/\`:[0-9]+\.[0-9]+\`/\`:${V%.*}\`/" docs/en/setup/01-install.md docs/ja/setup/01-install.md

git add "${FILES[@]}" "$N"
git diff --cached --stat
git commit -q -m "$T: version bump and release notes"
git tag -a "$T" -m "AMIPA $V"
git push -q origin main "$T"
echo "pushed $T. CI builds the images, then creates the Release: https://github.com/kamadahiroaki/amipa/actions"
