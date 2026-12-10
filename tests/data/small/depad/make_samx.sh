#!/bin/sh
# Rebuild the samx-written cross-read fixtures (tests/cases/depad_xread.toml). Run on helium from
# the repo root after a build:
#   scripts/hx 'cargo build -q && sh tests/data/small/depad/make_samx.sh'
# (then copy tests/data/small/depad/ back).
set -eu
cd "$(dirname "$0")"
B=${SAMX:-$CARGO_TARGET_DIR/debug/samx}
rm -f ./*.samx.*
"$B" depad --write-index -T m.fa ms.bam -o m.samx.bam
"$B" depad --write-index -T m.fa xms.sam -o 'xm.samx.bam##idx##xm.samx.bam.bai'
"$B" depad -u -T p.fa p.sam -o p.samx.bam
"$B" depad --write-index -T m.fa ms.bam -o m.samx.sam.gz
"$B" depad --write-index -T big.fa big.sam -o big.samx.bam
"$B" depad -s noemb.sam -T m2.fa > noemb.samx.sam
ls -l ./*.samx.*
