#!/bin/sh
# Rebuild the samx-written cross-read fixtures (tests/cases/reset_xread.toml): BAM and BGZF SAM
# written by `samx reset`. Run on helium from the repo root after a build:
#   .claude/hx 'cargo build -q && sh tests/data/small/reset/make_samx.sh'
# (then copy tests/data/small/reset/*.samx.* back, hx only syncs tests/expected/ and metrics/).
set -eu
cd "$(dirname "$0")"
B=${SAMX:-$CARGO_TARGET_DIR/debug/samx}
"$B" reset --no-PG -o aln.samx.bam aln.sam
"$B" reset --dupflag -@ 3 -o mpileup.samx.bam ../samtools/mpileup.1.sam
"$B" reset --no-PG --no-RG -x ^RG,XA -o aln.samx.sam.gz aln.sam
"$B" reset --no-PG -T ../merge/ref.fa -O bam -o cram.samx.out ../merge/a.cram
ls -l ./*.samx.*
