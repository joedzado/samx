#!/usr/bin/env bash
# Run on helium from the repo root (scripts/hx 'bash fuzz/seeds/make_phase_seeds.sh'): seeds for
# phase_records, targetcut_records (option bytes + uncompressed BAM of 40-read windows of
# tests/data/small/phase/small.sam) and phase_sites (the suite's site lists).
set -euo pipefail
SAMX=${SAMX:-$CARGO_TARGET_DIR/release/samx}
S=tests/data/small/phase/small.sam
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
mkdir -p fuzz/seeds/phase_records fuzz/seeds/targetcut_records fuzz/seeds/phase_sites
grep '^@' "$S" > "$tmp/h"
grep -v '^@' "$S" > "$tmp/r"
n=$(wc -l < "$tmp/r")
i=0
for start in 1 $((n / 4)) $((n / 2)) $((n * 3 / 4)); do
  { cat "$tmp/h"; sed -n "${start},$((start + 39))p" "$tmp/r"; } > "$tmp/w.sam"
  "$SAMX" view --no-PG -u -b "$tmp/w.sam" | gzip -dc > "$tmp/w.raw"
  # phase: -k 13 defaults / -l -e -b / -F -A -D / -b sam
  for o in '\000\000\000' '\015\042\120' '\355\063\057' '\041\001\300'; do
    { printf "$o"; cat "$tmp/w.raw"; } > "fuzz/seeds/phase_records/seed-$i-$(printf "$o" | od -An -tx1 | tr -d ' ')"
  done
  # targetcut: defaults / -f / -i -0 -1 / -f -2
  for o in '\000\000\000' '\023\000\005' '\343\104\000' '\020\000\212'; do
    { printf "$o"; cat "$tmp/w.raw"; } > "fuzz/seeds/targetcut_records/seed-$i-$(printf "$o" | od -An -tx1 | tr -d ' ')"
  done
  i=$((i + 1))
done
cp tests/data/small/phase/sites.txt fuzz/seeds/phase_sites/sites
cp tests/data/small/phase/sites.txt.gz fuzz/seeds/phase_sites/sites-gz
printf 'chr1 5\none\t7\nalt 3 extra\nx y 2\n\0chr2\t9\nchr2' > fuzz/seeds/phase_sites/names
