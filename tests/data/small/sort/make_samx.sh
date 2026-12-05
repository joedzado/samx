#!/bin/sh
# Rebuild the samx-written cross-read fixtures (tests/cases/sort_xread.toml): sorted files and
# on-the-fly indexes made by `samx sort`. Run on helium from the repo root after a build:
#   scripts/hx 'cargo build -q && sh tests/data/small/sort/make_samx.sh'
# (then copy tests/data/small/sort/ back, hx only syncs tests/expected/ and metrics/).
set -eu
cd "$(dirname "$0")"
B=${SAMX:-$CARGO_TARGET_DIR/debug/samx}
"$B" sort --write-index -o 'mixed.samx.bam##idx##mixed.samx.bam.bai' mixed.bam
"$B" sort -@ 4 -m 1M --write-index -o spill.samx.bam spill.bam
"$B" sort -O sam.gz --write-index -o mixed.samx.sam.gz mixed.bam
ls -l ./*.samx.*
