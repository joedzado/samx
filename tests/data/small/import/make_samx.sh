#!/bin/sh
# Rebuild the samx-written cross-read fixtures (tests/cases/import_xread.toml): BAM, BGZF SAM
# and FASTQ written by `samx import`. Run on helium from the repo root after a build:
#   .claude/hx 'cargo build -q && sh tests/data/small/import/make_samx.sh'
# (then copy tests/data/small/import/*.samx.* back, hx only syncs tests/expected/ and metrics/).
set -eu
cd "$(dirname "$0")"
B=${SAMX:-$CARGO_TARGET_DIR/debug/samx}
"$B" import --no-PG -T '*' -R grp --order XO -o pair.samx.bam r1.fq r2.fq
"$B" import --no-PG --i1 5-i1.fq --i2 5-i2.fq --r1 5-r1.fq --r2 5-r2.fq -u -o index.samx.bam
"$B" import --no-PG -@ 3 -o big.samx.bam big_order.fq
"$B" import --no-PG -U -i -o umi.samx.sam.gz bam2fq_UMI.fq
"$B" import --no-PG -O bam -r ID:x -r SM:y -o fasta.samx.out reads.fa
ls -l ./*.samx.*
