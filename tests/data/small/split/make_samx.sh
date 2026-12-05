#!/bin/sh
# Rebuild the samx-written cross-read fixtures (tests/cases/split_xread.toml): files and on-the-fly
# indexes made by `samx split`, in sx/. Run on helium from the repo root after a build:
#   scripts/hx 'cargo build -q && sh tests/data/small/split/make_samx.sh'
# (then copy tests/data/small/split/ back, hx only syncs tests/expected/ and metrics/).
set -eu
cd "$(dirname "$0")"
B=${SAMX:-$CARGO_TARGET_DIR/debug/samx}
rm -rf sx
mkdir sx
cd sx
# read group split, CSI index
"$B" split --no-PG --write-index ../rg.bam
# tag splits: integers (BAI named with ##idx##), strings with threads, strings as SAM
"$B" split --no-PG --write-index -d XI -u unk_xi.bam -f '%*_i%!.%.##idx##%*_i%!.bai' ../rg.bam
"$B" split --no-PG -@ 3 --write-index -d XS -u unk_xs.bam -f '%*_t%!.%.' ../rg.bam
"$B" split --no-PG --output-fmt sam -d XS -u unk_xs.sam -f '%*_s%#.%.' ../rg.sam
# BGZF SAM with an index
"$B" split --no-PG --write-index --output-fmt sam.gz -f '%*_z%#.%.' ../rg.bam
# RG values the header lacks, an unaccounted file with its own header
"$B" split --no-PG -d RG -u unk_rg.bam -h ../hdr_ok.sam -f '%*_r%!.%.' ../mixed.bam
# sequential processing
"$B" split --no-PG --write-index -u unk_seq.bam -f '%*_q%#_%!.%.' ../sorted_rg.sam
# one file per tag value, many files with padded indexes
"$B" split --no-PG -d XI -p 3 -u unk_many.bam -f '%*_m%#_%!.%.' ../many.sam
# default PG line
"$B" split -d XS -u unk_pg.bam -f '%*_pg%#.%.' ../rg.bam
ls -l
