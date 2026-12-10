#!/bin/sh
# Rebuild the samx-written cross-read fixtures for tests/cases/calmd_xread.toml,
# reheader_xread.toml and addreplacerg_xread.toml. Run on helium from the repo root after a
# release build (then copy tests/data/small/{calmd,reheader,addreplacerg}/ back):
#   sh tests/data/small/calmd/make_samx.sh
set -eu
cd "$(dirname "$0")"
B=${SAMX:-$CARGO_TARGET_DIR/release/samx}
# samx calmd output (BAM, uncompressed BAM, long CIGAR as CG, BAQ tags), read by samtools
"$B" calmd -b -e reads.bam ref.fa > reads.samx.bam
"$B" calmd -u -r -C 50 baq.bam ref.fa > baq.samx.bam
"$B" calmd -b long.bam ref.fa > long.samx.bam
"$B" calmd --output-fmt bam,level=1 -@ 2 unsorted.sam ref.fa > unsorted.samx.bam
cd ../reheader
# samx reheader output (BAM, CRAM 3.0/3.1, in-place CRAM, M5 added), read by samtools
"$B" reheader hdr.sam in.bam > in.samx.bam
"$B" reheader -c 'grep -v ^@CO' in.bam > in.samx.cmd.bam
"$B" reheader hdr_big.sam in30.cram > in30.samx.cram
"$B" reheader -P hdr.sam in31.cram > in31.samx.cram
# @SQ M5 filled in from the UR FASTA (ref.fa, here)
"$B" reheader m5/ur_full.sam in31.cram > in31.samx.m5.cram
cp in30.cram in30.samx.inplace.cram
"$B" reheader -i hdr.sam in30.samx.inplace.cram
cd ../addreplacerg
# samx addreplacerg output (BAM with BAI/CSI written on the fly, BGZF SAM), read by samtools
"$B" addreplacerg -R grpB -o reads.samx.bam reads.bam
"$B" addreplacerg --write-index -r 'ID:new\tSM:x' -o 'reads.samx.idx.bam##idx##reads.samx.idx.bam.bai' reads.bam
"$B" addreplacerg --write-index -m orphan_only -R grpA -@ 2 -o reads.samx.csi.bam reads.sam
"$B" addreplacerg -R grpA -O sam.gz -o reads.samx.sam.gz reads.bam
ls -l ../calmd/*.samx.* ../reheader/*.samx.* ./*.samx.*
