#!/usr/bin/env bash
# === Workspace tool: public snapshot of the code deposit ===
# Purpose: the public repository https://github.com/DavidVasak/ccgg-semiclassical-vacua holds snapshots of the public part
#          of this folder only (decision of 17 Dec 2026, version B of GITHUB_SETUP.md): code/, tools/, paper/ and the
#          top-level files listed in PATHS. The working files (notes/, CLAUDE.md, RESTART.md, ...) and the history of
#          main stay on this machine.
# Method:  builds, from the COMMITTED state of main (HEAD), a tree with only the public paths, in a temporary index
#          (working tree and index of main are not touched), and records it as a new commit on the local branch
#          `public`. Its parent is the previous snapshot, never a commit of main, so the history of main cannot reach
#          GitHub through this branch. README_public.md of main becomes README.md of the snapshot.
#          The remote is configured to push only public -> main
#          (remote.origin.push), and the pre-push hook refuses any other ref and all tags.
# Run:     bash tools/publish_snapshot.sh ["commit message"]   (from the project folder, after committing on main)
#          git push                                             (sends public to origin/main)
set -euo pipefail
ROOT=$(git rev-parse --show-toplevel); cd "$ROOT"
PATHS=(code tools paper LICENSE CITATION.cff requirements.txt setup.sh REPRODUCE.md .gitignore)
# the public README.md is README_public.md of main (the README.md of main is the workspace README and stays private)
PUBREADME=README_public.md
# files inside PATHS that stay private (the author's annotated edit file of V10)
EXCLUDE='paper/previous/CCGG_semiclassical_vacua_V101\.tex'
MSG="${1:-Snapshot of draft $(git describe --tags --always HEAD), $(date '+%d %B %Y')}"

if [ -n "$(git status --porcelain -- "${PATHS[@]}" "$PUBREADME")" ]; then
  echo "Uncommitted changes in the public paths; commit them on main first:"; git status --short -- "${PATHS[@]}" "$PUBREADME"; exit 1
fi

IDX=$(mktemp); trap 'rm -f "$IDX"' EXIT
GIT_INDEX_FILE="$IDX" git read-tree --empty
git ls-tree -r -z HEAD -- "${PATHS[@]}" | grep -z -v -E $'\t'"($EXCLUDE)\$" | GIT_INDEX_FILE="$IDX" git update-index -z --index-info
GIT_INDEX_FILE="$IDX" git update-index --add --cacheinfo "100644,$(git rev-parse "HEAD:$PUBREADME"),README.md"
TREE=$(GIT_INDEX_FILE="$IDX" git write-tree)
NFILES=$(git ls-tree -r "$TREE" | wc -l)

PARENT=$(git rev-parse -q --verify refs/heads/public || true)
if [ -n "$PARENT" ] && [ "$(git rev-parse "$PARENT^{tree}")" = "$TREE" ]; then
  echo "Nothing changed since the last snapshot ($(git rev-parse --short "$PARENT"))."; exit 0
fi
COMMIT=$(git commit-tree "$TREE" ${PARENT:+-p "$PARENT"} -m "$MSG")
git update-ref refs/heads/public "$COMMIT" ${PARENT:+"$PARENT"}
echo "public -> $(git rev-parse --short "$COMMIT"): $NFILES files from main $(git rev-parse --short HEAD)"
[ -n "$PARENT" ] && git diff --stat "$PARENT" "$COMMIT" | tail -1
echo "Next: git push   (sends public to origin/main)"
