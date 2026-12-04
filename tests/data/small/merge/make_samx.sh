#!/bin/sh
# Rebuild the samx-written cross-read fixtures (tests/cases/merge_xread.toml): merged files and
# on-the-fly indexes made by `samx merge`. Run on helium from the repo root after a build:
#   scripts/hx 'cargo build -q && sh tests/data/small/merge/make_samx.sh'
# (then copy tests/data/small/merge/ back, hx only syncs tests/expected/ and metrics/).
set -eu
cd "$(dirname "$0")"
B=${SAMX:-$CARGO_TARGET_DIR/debug/samx}
"$B" merge --no-PG -f -s 1 --write-index merge.samx.bam a.bam b.bam e.bam
"$B" merge --no-PG -f -s 1 --write-index 'merge_bai.samx.bam##idx##merge_bai.samx.bam.bai' a.bam b.bam e.bam
"$B" merge --no-PG -f -s 1 -@ 3 --write-index -O sam.gz merge.samx.sam.gz a.bam b.bam
"$B" merge --no-PG -f -s 1 -n merge_n.samx.bam n1.nat.bam n2.nat.bam
"$B" merge --no-PG -f -s 1 -r -u merge_r.samx.bam a.bam b.bam
"$B" merge --no-PG -f -s 1 -R chr1:1-2000 merge_region.samx.bam a.bam b.bam
ls -l ./*.samx.*
