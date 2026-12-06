#!/bin/sh
# Rebuild the `samx split` fixtures in this directory with the reference samtools image.
# Run on helium from the repo root: scripts/hx 'sh tests/data/small/split/make.sh'
# (then copy tests/data/small/split/ back, hx only syncs tests/expected/ and metrics/).
# split.sam, split_d_nn.sam, chk1.bam and chk2.cram are samtools' own test files
# (test/split, test/checksum), copied as they are; chk2_noref.cram is chk2.cram without its embedded
# reference. The CRAM fixtures are written with no_ref=1: a CRAM with an embedded reference makes
# samtools add MD/NM on decoding, which samx's CRAM reader does without a reference file does not.
set -eu
cd "$(dirname "$0")"
T=$(mktemp -d "${TMPDIR:-/tmp}/samx-splitgen.XXXXXX")
python3 gen.py "$T"
cp "$T"/*.sam "$T/ref.fa" "$T/garbage.txt" .
docker run --rm --network=none -v "$PWD:/o" samx-reference:1.25 sh -c '
  set -eu
  cd /o
  samtools faidx ref.fa
  for s in rg mixed norg_hdr empty; do samtools view -b --no-PG -o $s.bam $s.sam; done
  samtools view -b --no-PG -o split_d_nn.bam split_d_nn.sam
  samtools view -C --no-PG --output-fmt-option no_ref=1 -o rg.cram rg.sam
  samtools view -C --no-PG --output-fmt-option no_ref=1 -o mixed.cram mixed.sam
  samtools view -C --no-PG --output-fmt-option no_ref=1 -o split_d_nn.cram split_d_nn.sam
  samtools view -C --no-PG --output-fmt-option no_ref=1 -o chk2_noref.cram chk2.cram
  # reference based: needs --reference ref.fa to read
  samtools view -C --no-PG -T ref.fa -o rg_ref.cram rg.sam
  bgzip -c rg.sam > rg.sam.gz
  # a name-sorted-like tag sort: samtools sort -t records SS in the header
  samtools sort -t nn --no-PG -o split_d_nn_sorted.bam split_d_nn.sam
  samtools sort -t XS --no-PG -o rg_sorted_xs.bam rg.sam
  # truncated BAM and an empty file
  head -c 400 rg.bam > trunc.bam
  : > empty0.dat
  # what samtools split itself writes (cross-read fixtures for samx)
  mkdir -p st && cd st
  samtools split --no-PG ../rg.bam
  samtools split --no-PG -d XS -u unk_xs.bam -f "%*_%!.%." ../rg.bam
  samtools split --no-PG --write-index -d XI -u unk_xi.bam -f "%*_i%!.%." ../rg.bam
  samtools split --no-PG --output-fmt sam -d XS -u unk_xs.sam -f "%*_s%#.%." ../rg.sam
'
rm -rf "$T"
ls -l ./*.bam ./*.cram ./*.gz
