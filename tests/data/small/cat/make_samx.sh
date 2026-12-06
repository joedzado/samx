#!/bin/sh
# Rebuild the samx-written cross-read fixtures (tests/cases/cat_xread.toml): files made by
# `samx cat`. Run on helium from the repo root after a build:
#   scripts/hx 'cargo build --release -q && SAMX=$CARGO_TARGET_DIR/release/samx sh tests/data/small/cat/make_samx.sh'
# (then copy tests/data/small/cat/ back, hx only syncs tests/expected/ and metrics/).
set -eu
cd "$(dirname "$0")"
B=${SAMX:-$CARGO_TARGET_DIR/release/samx}
"$B" cat --no-PG -o cat2.samx.bam big1.bam big2.bam
"$B" cat --no-PG -h hdrx.sam -o cat_h.samx.bam ../merge/a.bam ../merge/b.bam
"$B" cat --no-PG -o cat_tiny.samx.bam tiny.bam tiny.bam
"$B" cat -o cat_bighdr.samx.bam bighdr.bam ../merge/a.bam
"$B" cat --no-PG -o cat_rg.samx.bam ../merge/a.bam ../merge/b.bam ../merge/c.bam ../merge/e.bam
ls -l ./*.samx.bam
