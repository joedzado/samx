#!/bin/sh
# Rebuild the samx-written cross-read fixtures (tests/cases/collate_xread.toml): files written by
# `samx collate`. Run on helium from the repo root after a release build:
#   scripts/hx 'cargo build --release -q && sh tests/data/small/collate/make_samx.sh'
# (then copy tests/data/small/collate/ back, hx only syncs tests/expected/ and metrics/).
set -eu
cd "$(dirname "$0")"
B=${SAMX:-$CARGO_TARGET_DIR/release/samx}
"$B" collate -o collate.samx.bam pairs.bam
"$B" collate -f -o collate_fast.samx.bam pairs.bam
"$B" collate --no-PG -u -O ties.bam > collate_u.samx.bam
"$B" collate -@ 3 -n 5 -l 6 -o collate_t.samx.bam pairs.sam
"$B" collate --no-PG --reference ref.fa -o collate.samx.sam.gz pairs.cram
"$B" collate --no-PG -f -r 3 --output-fmt bam ties.bam collate_prefix.samx
ls -l ./*.samx*
