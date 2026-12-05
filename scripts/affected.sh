#!/usr/bin/env bash
# Run on the Mac (git only): which suites and benches a change needs, so a check re-runs only what
# the diff can affect. Prints two lines:
#   suites: <names for `uv run verify run ...`>     (ALL = every suite)
#   perf: <subcommands for `uv run verify perf ...`> (ALL = every bench file)
# Usage: scripts/affected.sh [BASE]   (default BASE = view; diff is BASE...HEAD plus uncommitted)
# Shared code (samx-core, vendor/, Cargo.*, main.rs, shared cmd/*.rs, harness) means ALL.
# Docs, metrics, fuzz targets and scripts need nothing. Before a PR to main, run everything anyway.
set -euo pipefail
cd "$(dirname "$0")/.."
BASE=${1:-view}
files=$( { git diff --name-only "$BASE"...HEAD; git diff --name-only HEAD; } | sort -u)
suites=() perf=() all=0
add_cmd() {
  local c=$1 f
  for f in tests/cases/"$c".toml tests/cases/"$c"_*.toml; do
    [ -f "$f" ] && suites+=("$(basename "$f" .toml)")
  done
  [ -f tests/bench/"$c".toml ] && perf+=("$c")
  return 0
}
while IFS= read -r f; do
  [ -n "$f" ] || continue
  case "$f" in
    *.md|metrics/*|fuzz/*|scripts/*|.github/*|LICENSE*) ;;
    tests/cases/*.toml) s=$(basename "$f" .toml); suites+=("$s") ;;
    tests/expected/*) s=${f#tests/expected/}; suites+=("${s%%/*}") ;;
    tests/bench/*.toml) perf+=("$(basename "$f" .toml)") ;;
    tests/data/*) all=1 ;;
    crates/samx/src/cmd/*/*) c=${f#crates/samx/src/cmd/}; add_cmd "${c%%/*}" ;;
    crates/samx/src/cmd/*.rs)
      c=$(basename "$f" .rs)
      if [ -d crates/samx/src/cmd/"$c" ] || [ -f tests/cases/"$c".toml ]; then add_cmd "$c"; else all=1; fi ;;
    *) all=1 ;;
  esac
done <<< "$files"
if [ "$all" = 1 ]; then
  echo "suites: ALL"; echo "perf: ALL"
else
  echo "suites: $(printf '%s\n' "${suites[@]:-}" | sort -u | xargs)"
  echo "perf: $(printf '%s\n' "${perf[@]:-}" | sort -u | xargs)"
fi
