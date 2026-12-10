#!/bin/sh
# Rebuild the `samx tview` fixtures in this directory with the reference samtools image. Run on
# helium from the repo root:
#   scripts/hx 'sh tests/data/small/tview/make.sh'
# then copy tests/data/small/tview/ back (hx only syncs tests/expected/ and metrics/).
# gen.py makes ref.fa, reads.sam and norefs.sam; longref.sam is samtools 1.25
# test/large_pos/longref.sam (MIT; positions past 10^9, as samtools' own tview test uses it).
set -eu
cd "$(dirname "$0")"
find . -mindepth 1 -maxdepth 1 ! -name make.sh ! -name gen.py -exec rm -rf -- {} +
python3 gen.py
cp /data/shared/samx-env/src/samtools-1.25/test/large_pos/longref.sam .
docker run --rm --network=none -v "$PWD:/o" samx-reference:1.25 sh -c '
  set -eu
  cd /o
  samtools faidx ref.fa
  bgzip -c ref.fa > ref.fa.gz && samtools faidx ref.fa.gz
  samtools view -b --no-PG -o reads.bam reads.sam
  samtools index reads.bam
  cp reads.bam reads_csi.bam && samtools index -c reads_csi.bam
  cp reads.bam reads_noidx.bam
  samtools view -C --no-PG -T ref.fa -o reads.cram reads.sam
  samtools index reads.cram
  bgzip -c reads.sam > reads.sam.gz && samtools index reads.sam.gz
  samtools view -b --no-PG -o norefs.bam norefs.sam && samtools index norefs.bam
  bgzip -c longref.sam > longref.sam.gz && samtools index -c longref.sam.gz
  mkdir -p custom && cp reads.bam.bai custom/idx.bai
  samtools faidx deep.fa
  samtools view -b --no-PG -o deep.bam deep.sam && samtools index deep.bam
  samtools faidx digits.fa
  samtools view -b --no-PG -o digits.bam digits.sam && samtools index digits.bam
'
