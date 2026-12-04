#!/usr/bin/env bash
# Run on helium (via scripts/hx): fuzz every target for MINUTES each, in parallel, then record the
# minutes against SUBCOMMAND in metrics/fuzz.json. Seeds come from tests/data/small.
#   scripts/hx 'scripts/fuzz.sh view 30'
# A crash leaves fuzz/artifacts/<target>/crash-*: copy it to fuzz/regressions/<target>/ (run by
# crates/samx-core/tests/fuzz_regressions.rs) and fix the bug.
set -euo pipefail
SUB=${1:?subcommand}
MIN=${2:?minutes}
JOBS=${JOBS:-8}
cd "$(dirname "$0")/../fuzz"
mkdir -p corpus/read_alignment corpus/parse_region corpus/view_expr
rm -rf artifacts
cp -n regressions/read_alignment/* corpus/read_alignment/ 2>/dev/null || true
cp -n regressions/parse_region/* corpus/parse_region/ 2>/dev/null || true
cp -n regressions/view_expr/* corpus/view_expr/ 2>/dev/null || true
cp -n seeds/view_expr/* corpus/view_expr/ 2>/dev/null || true
find ../tests/data/small -type f \( -name '*.sam' -o -name '*.bam' -o -name '*.cram' \) -size -200k \
  -exec cp -n {} corpus/read_alignment/ \; 2>/dev/null || true
printf 'chr1:1-100' > corpus/parse_region/seed1
printf '{chr1:1-2}:3-4' > corpus/parse_region/seed2
fail=0
pids=()
for t in $(cargo +nightly fuzz list); do
  cargo +nightly fuzz run "$t" -- -max_total_time=$((MIN * 60)) -jobs="$JOBS" -workers="$JOBS" \
    -rss_limit_mb=4096 -timeout=20 > "fuzz-$t.log" 2>&1 &
  pids+=($!)
done
for p in "${pids[@]}"; do wait "$p" || fail=1; done
crashes=$(find artifacts -type f 2>/dev/null | wc -l)
echo "fuzz: $(cargo +nightly fuzz list | wc -l) targets x ${MIN} min, crash/timeout artifacts: $crashes"
cd ..
uv run -q verify fuzz-record "$SUB" "$MIN" --crashes "$crashes"
exit $fail
