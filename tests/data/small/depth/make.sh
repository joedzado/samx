#!/bin/sh
# Rebuild the `samx depth` / `samx coverage` fixtures in this directory with the reference
# samtools image. Run on helium from the repo root:
#   scripts/hx 'sh tests/data/small/depth/make.sh'
# then copy tests/data/small/depth/ back (hx only syncs tests/expected/ and metrics/).
# longref.sam and longref.bed are samtools 1.25 test/large_pos/{longref.sam,test.bed} (MIT).
set -eu
cd "$(dirname "$0")"
rm -f -- *.sam *.bam *.bai *.csi *.cram *.crai *.gz *.fa *.fai *.bed *.txt
python3 gen.py .
SRC=/data/shared/samx-env/src/samtools-1.25/test/large_pos
cp "$SRC/longref.sam" longref.sam
cp "$SRC/test.bed" longref.bed
docker run --rm --network=none -v "$PWD:/o" samx-reference:1.25 sh -c '
  set -eu
  cd /o
  samtools faidx ref.fa
  for s in a b c deep seqstar zero_ops back unsorted_pos unsorted_overlap unsorted_tid; do
    samtools view -b --no-PG -o $s.bam $s.sam
  done
  for s in a b c deep seqstar; do samtools index $s.bam; done
  # CSI-only copy, and a copy whose index has a custom name (-X)
  cp a.bam acsi.bam && samtools index -c acsi.bam
  cp a.bam x.bam && samtools index x.bam x_custom.bai
  samtools view -C --no-PG -T ref.fa -o a.cram a.sam && samtools index a.cram
  samtools view -C --no-PG -T ref.fa -o b.cram b.sam && samtools index b.cram
  bgzip -c a.sam > a.sam.gz && samtools index a.sam.gz
  bgzip -c b.sam > b.sam.gz
'
ls -l
