#!/bin/sh
# Rebuild the `samx merge` fixtures in this directory with the reference samtools image.
# Run on helium from the repo root: scripts/hx 'sh tests/data/small/merge/make.sh'
# (then copy tests/data/small/merge/ back, hx only syncs tests/expected/ and metrics/).
set -eu
cd "$(dirname "$0")"
T=$(mktemp -d "${TMPDIR:-/tmp}/samx-mergegen.XXXXXX")
python3 gen.py "$T"
for s in a b c d e empty bare u hdr n1 n2 t1 t2 tc1 tc2; do cp "$T/$s.sam" .; done
cp "$T/ref.fa" "$T/garbage.txt" "$T/r1.bed" "$T/r2.bed" "$T/r3.bed" "$T/list_blank.txt" .
docker run --rm --network=none -v "$PWD:/o" samx-reference:1.25 sh -c '
  set -eu
  cd /o
  samtools faidx ref.fa
  # already in coordinate order: no sorting, just BAM
  for s in a b c d e empty bare u; do samtools view -b --no-PG -o $s.bam $s.sam; done
  samtools index a.bam
  samtools index -c b.bam
  samtools index c.bam
  samtools index e.bam
  cp a.bam.bai a.custom.idx
  samtools view -C --no-PG -T ref.fa -o a.cram a.bam
  samtools index a.cram
  bgzip -c a.sam > a.sam.gz
  samtools index a.sam.gz 2>/dev/null || true
  # name sorted, natural and ASCII
  for s in n1 n2; do
    samtools sort -n --no-PG -o $s.nat.bam $s.sam
    samtools sort -N --no-PG -o $s.asc.bam $s.sam
  done
  # tag sorted: by position and by name within equal values
  for s in t1 t2; do
    samtools sort -t BC --no-PG -o $s.bam $s.sam
    samtools sort -t BC -n --no-PG -o $s.n.bam $s.sam
  done
  # template-coordinate
  for s in tc1 tc2; do samtools sort --template-coordinate --no-PG -o $s.bam $s.sam; done
  # the output of samtools merge, for samx to read back
  samtools merge --no-PG -f -s 1 --write-index merge.samtools.bam a.bam b.bam e.bam
  samtools merge --no-PG -f -s 1 -n merge_n.samtools.bam n1.nat.bam n2.nat.bam
  # a truncated file
  head -c 400 a.bam > trunc.bam
  # a gzip list file
  printf "\n" | gzip -c > list_blank.txt.gz
  rm -f a.sam.gz.bai a.sam.gz.csi
'
ls -l
