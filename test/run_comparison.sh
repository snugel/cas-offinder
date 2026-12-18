#!/usr/bin/env bash
#
# Build several revisions of cas-offinder and run verify.py against each, to
# show that the bulge coordinate fix is necessary and sufficient.
#
#   ./run_comparison.sh                  # 3.0.0b3, 8a577ca and HEAD
#   ./run_comparison.sh <rev> [<rev>...] # specific revisions ("HEAD", a tag, a SHA)
#
# Each revision is built in a throwaway git worktree, so your working tree is
# never touched and uncommitted changes are ignored. Requires cmake, a C++
# compiler, OpenCL headers and an OpenCL runtime with a CPU device -- on
# Debian/Ubuntu:
#
#   sudo apt install cmake opencl-headers ocl-icd-opencl-dev pocl-opencl-icd
#
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(git -C "$HERE" rev-parse --show-toplevel)"
WORK="${CASOFFINDER_TEST_WORK:-$(mktemp -d -t casoffinder-test-XXXXXX)}"
DEVICE="${CASOFFINDER_TEST_DEVICE:-C}"

# The two revisions this fix is measured against, plus the current checkout.
#   1b7d803 = tag 3.0.0b3          -- the newest beta release
#   8a577ca = "fix offset bug (#49)" -- the previous attempt at this bug
DEFAULT_REVS=(1b7d803 8a577ca HEAD)
if [ "$#" -gt 0 ]; then REVS=("$@"); else REVS=("${DEFAULT_REVS[@]}"); fi

cleanup() {
  for wt in "$WORK"/src-*; do
    [ -d "$wt" ] && git -C "$REPO" worktree remove --force "$wt" 2>/dev/null
  done
  if [ -z "${CASOFFINDER_TEST_WORK:-}" ]; then rm -rf "$WORK"; fi
}
trap cleanup EXIT

echo "repository : $REPO"
echo "work dir   : $WORK"
echo "device     : $DEVICE"
echo

declare -a SUMMARY
status=0

for rev in "${REVS[@]}"; do
  sha="$(git -C "$REPO" rev-parse --short "$rev" 2>/dev/null)"
  if [ -z "$sha" ]; then
    echo "!! unknown revision: $rev" >&2
    status=1
    continue
  fi
  desc="$(git -C "$REPO" log -1 --format=%s "$sha")"
  slug="$(echo "$rev" | tr -c 'A-Za-z0-9._-' '_')"
  src="$WORK/src-$slug"
  build="$WORK/build-$slug"

  echo "================================================================"
  echo "$rev ($sha) -- $desc"
  echo "================================================================"

  git -C "$REPO" worktree add --detach --quiet "$src" "$sha" || { status=1; continue; }
  mkdir -p "$build"
  if ! (cd "$build" && cmake "$src" >"$build/cmake.log" 2>&1 \
        && make >"$build/make.log" 2>&1); then
    echo "!! build failed; see $build/cmake.log and $build/make.log"
    SUMMARY+=("$(printf '%-12s %-9s %s' "$rev" "$sha" 'BUILD FAILED')")
    status=1
    continue
  fi

  out="$WORK/output-$slug"
  log="$WORK/verify-$slug.log"
  python3 "$HERE/verify.py" "$build/cas-offinder" --device "$DEVICE" \
      --keep-output "$out" 2>&1 | tee "$log"
  rc=${PIPESTATUS[0]}
  verdict=$([ "$rc" -eq 0 ] && echo PASS || echo FAIL)
  SUMMARY+=("$(printf '%-12s %-9s %s' "$rev" "$sha" \
      "$verdict -- $(tail -1 "$log")")")
  [ "$rc" -eq 0 ] || status=1
  echo
  echo "raw cas-offinder output kept in $out"
  echo
done

echo "================================================================"
echo "summary"
echo "================================================================"
for line in "${SUMMARY[@]}"; do echo "$line"; done
echo
echo "Expected: 3.0.0b3 and 8a577ca FAIL, HEAD (with the fix) PASSes."
exit $status
