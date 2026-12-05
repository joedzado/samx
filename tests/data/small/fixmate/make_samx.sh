#!/bin/sh
# Rebuild the samx-written cross-read fixtures (tests/cases/fixmate_xread.toml and
# markdup_xread.toml). Run on helium from the repo root after a build:
#   scripts/hx 'cargo build -q && sh tests/data/small/fixmate/make_samx.sh'
# (then copy tests/data/small/fixmate/ and tests/data/small/markdup/ back).
set -eu
cd "$(dirname "$0")"
B=${SAMX:-$CARGO_TARGET_DIR/debug/samx}
# samx fixmate -m (+ samx sort) output, read by samtools markdup
# -z off: with the default the z07 record has CIGAR and SEQ lengths apart (as in samtools).
"$B" fixmate -m -z off pairs.bam pairs.samx.bam
"$B" fixmate -m -c -z off -@ 4 -O sam.gz pairs.sam pairs.samx.sam.gz
"$B" fixmate -m ../markdup/dups_raw.sam - | "$B" sort -o ../markdup/dups.samx-fixmate.bam -
"$B" fixmate -m -O bam,level=0 ../markdup/dups_raw.sam - | "$B" sort -O sam -o ../markdup/dups.samx-fixmate.sam -
cd ../markdup
# samx markdup output (and its indexes), read by samtools view
"$B" markdup --write-index -t dups.bam dups.samx.bam
"$B" markdup --write-index -S -d 100 -@ 4 dups.bam 'dups.samx.S.bam##idx##dups.samx.S.bam.bai'
"$B" markdup --write-index -r dups.bam dups.samx.sam.gz
"$B" markdup -u --barcode-name --move-umi-to-tag dups.bam dups.samx.u.bam
ls -l ../fixmate/*.samx.* ./*.samx*
