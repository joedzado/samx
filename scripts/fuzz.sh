#!/usr/bin/env bash
# Run on helium (via scripts/hx): fuzz the named targets for MINUTES each, in parallel, then record
# the minutes against SUBCOMMAND in metrics/fuzz.json. Seeds come from tests/data/small.
#   scripts/fuzz.sh faidx 30 faidx                  (one target)
#   scripts/fuzz.sh view 30 view_edits parse_region (several; they share the JOBS cores)
# Targets must be named: running all 31 at once overloads helium (2026-12-06).
# A crash leaves fuzz/artifacts/<target>/crash-*: copy it to fuzz/regressions/<target>/ (run by
# crates/samx-core/tests/fuzz_regressions.rs) and fix the bug.
set -euo pipefail
SUB=${1:?subcommand}
MIN=${2:?minutes}
JOBS=${JOBS:-4}  # helium: at most 4 fuzz cores per session (Ravi, 2026-12-05)
cd "$(dirname "$0")/../fuzz"
TARGETS=("${@:3}")
if [ ${#TARGETS[@]} -eq 0 ]; then
  echo "fuzz.sh: name the target(s) to fuzz (cargo +nightly fuzz list shows them)" >&2
  exit 2
fi
# JOBS is the session's total: the named targets share it (at least one process each).
PER=$(( JOBS / ${#TARGETS[@]} )); [ "$PER" -ge 1 ] || PER=1
for t in "${TARGETS[@]}"; do rm -rf "artifacts/$t"; done
for t in "${TARGETS[@]}"; do
  mkdir -p "corpus/$t"
  cp -n "regressions/$t/"* "corpus/$t/" 2>/dev/null || true
  cp -n "seeds/$t/"* "corpus/$t/" 2>/dev/null || true
done
mkdir -p corpus/read_alignment corpus/parse_region  # also for a run of one other target
find ../tests/data/small -type f \( -name '*.sam' -o -name '*.bam' -o -name '*.cram' \) -size -200k \
  -exec cp -n {} corpus/read_alignment/ \; 2>/dev/null || true
mkdir -p corpus/cram_raw
find ../tests/data/small -type f -name '*.cram' -size -200k -exec cp -n {} corpus/cram_raw/ \; 2>/dev/null || true
mkdir -p corpus/parse_region
printf 'chr1:1-100' > corpus/parse_region/seed1
printf '{chr1:1-2}:3-4' > corpus/parse_region/seed2
# faidx input is `<region>\n<file bytes>`.
mkdir -p corpus/faidx
for f in ../tests/data/small/faidx/*; do
  [ -f "$f" ] && [ "$(stat -c %s "$f")" -lt 100000 ] && { printf 'chr1:1-10\n'; cat "$f"; } > "corpus/faidx/seed-$(basename "$f")"
done
fail=0
pids=()
start=$(date +%s)
# libFuzzer's -jobs writes fuzz-<job>.log into the cwd, so each target's binary runs from its own
# runs/<t> directory (otherwise parallel targets overwrite each other's logs). -close_fd_mask=3
# drops the targets' own stdout/stderr (an error message per rejected input); libFuzzer still reports.
cargo +nightly fuzz build
BIN_DIR="${CARGO_TARGET_DIR:-$PWD/target}/x86_64-unknown-linux-gnu/release"
for t in "${TARGETS[@]}"; do
  rm -rf "runs/$t"; mkdir -p "runs/$t" "artifacts/$t"
  (cd "runs/$t" && "$BIN_DIR/$t" -artifact_prefix="$PWD/../../artifacts/$t/" \
    -max_total_time=$((MIN * 60)) -jobs="$PER" -workers="$PER" -rss_limit_mb=4096 -timeout=20 \
    -close_fd_mask=3 "$PWD/../../corpus/$t" > "../../fuzz-$t.log" 2>&1) &
  pids+=($!)
done
for p in "${pids[@]}"; do wait "$p" || fail=1; done
# Record the minutes actually fuzzed, not the requested ones: a run cut short must not count.
ran=$(awk -v s="$start" -v e="$(date +%s)" -v m="$MIN" 'BEGIN { x = (e - s) / 60; if (x > m) x = m; printf "%.1f", x }')
crashes=$(for t in "${TARGETS[@]}"; do find "artifacts/$t" -type f 2>/dev/null; done | wc -l)
echo "fuzz: ${#TARGETS[@]} targets (${TARGETS[*]}) x ${ran} of ${MIN} min, crash/timeout artifacts: $crashes"
if [ "$fail" -ne 0 ] && [ "$crashes" -eq 0 ]; then
  echo "fuzz: a job failed without leaving an artifact (see fuzz-<target>.log); nothing recorded" >&2
  exit 1
fi
cd ..
uv run -q verify fuzz-record "$SUB" "$ran" --crashes "$crashes" ${TARGETS[@]/#/--target=}
exit $fail
