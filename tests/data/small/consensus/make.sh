#!/bin/sh
# Rebuild the `samx consensus` fixtures in this directory with the reference samtools image. Run
# on helium from the repo root:
#   sh tests/data/small/consensus/make.sh
# then copy tests/data/small/consensus/ back.
# consen*.sam, consen1c.fa and consen4.bed are samtools 1.25 test/consensus; mpileup.1.sam and
# mpileup.ref.fa are samtools 1.25 test/dat and test/mpileup (MIT). edge.*, beyond.sam,
# unsorted.sam, qcal*.txt, edge.bed and nomatch.bed are hand-written (kept, not rebuilt here).
set -eu
cd "$(dirname "$0")"
KEEP="make.sh edge.sam edge.fa edge.bed nomatch.bed beyond.sam unsorted.sam qcal.txt qcal_bad.txt qcal_junk.txt"
for f in *; do
  case " $KEEP " in *" $f "*) ;; *) rm -rf -- "$f" ;; esac
done
SRC=/data/shared/samx-env/src/samtools-1.25/test
for f in consen1 consen1b consen1c consen2 consen3 consen4; do cp "$SRC/consensus/$f.sam" .; done
cp "$SRC/consensus/consen1c.fa" "$SRC/consensus/consen4.bed" .
cp "$SRC/dat/mpileup.1.sam" m1.sam
cp "$SRC/mpileup/mpileup.ref.fa" m1.fa
docker run --rm --network=none -v "$PWD:/o" samx-reference:1.25 sh -c '
  set -eu
  cd /o
  for f in consen1c.fa m1.fa edge.fa; do samtools faidx "$f"; done
  # as samtools test/consensus: BAM with a CSI written alongside
  for f in consen1 consen1b consen1c consen2 consen3 consen4; do
    samtools view --no-PG --write-index $f.sam -o $f.bam
  done
  samtools view -b --no-PG -o edge.bam edge.sam && samtools index edge.bam
  samtools view -C --no-PG -T edge.fa -o edge.cram edge.sam && samtools index edge.cram
  bgzip -c edge.sam > edge.sam.gz && samtools index -c edge.sam.gz
  samtools view -b --no-PG -o beyond.bam beyond.sam && samtools index beyond.bam
  # mpileup.1 with MD/NM recomputed (calmd) so --adj-MQ sees real mismatches
  samtools view -b --no-PG -o m1.bam m1.sam && samtools index m1.bam
  samtools calmd -b --no-PG m1.bam m1.fa > m1md.bam 2>/dev/null && samtools index m1md.bam
  samtools view -C --no-PG -T m1.fa -o m1.cram m1.bam && samtools index m1.cram
  bgzip -c m1.sam > m1.sam.gz && samtools index -c m1.sam.gz
  # an index that lists no data for c4 (consen4 has no reads there)
  samtools view -C --no-PG -T consen1c.fa -o consen1c.cram consen1c.sam && samtools index consen1c.cram
'
