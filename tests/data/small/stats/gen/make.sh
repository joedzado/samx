#!/bin/sh
# Rebuild the generated `samx stats` fixtures in this directory with the reference samtools
# image. Run on helium from the repo root: sh tests/data/small/stats/gen/make.sh
# then copy tests/data/small/stats/gen/ back. (The files one level up are samtools 1.25
# test/stat/ inputs, MIT.)
set -eu
cd "$(dirname "$0")"
rm -f -- *.sam *.bam *.bai *.csi *.cram *.crai *.gz *.fa *.fai *.targets
python3 gen.py .
docker run --rm --network=none -v "$PWD:/o" samx-reference:1.25 sh -c '
  set -eu
  cd /o
  samtools faidx rich.fa
  for s in rich unsorted split; do samtools view -b --no-PG -o $s.bam $s.sam; done
  rm unsorted.sam
  samtools index rich.bam
  samtools index split.bam
  cp split.bam splitcsi.bam && samtools index -c splitcsi.bam
  cp split.bam custom.bam && samtools index custom.bam custom_idx.bai
  samtools view -C --no-PG -T rich.fa -o rich.cram rich.sam && samtools index rich.cram
  samtools view -C --no-PG -T rich.fa -o split.cram split.sam
  bgzip -c rich.sam > rich.sam.gz && samtools index rich.sam.gz
'
ls -l
