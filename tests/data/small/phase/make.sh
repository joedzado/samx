#!/bin/sh
# Rebuild the `samx phase` / `samx targetcut` fixtures in this directory with the reference
# samtools image. Run on helium from the repo root:
#   scripts/hx 'sh tests/data/small/phase/make.sh'
# then copy tests/data/small/phase/ back (hx only syncs tests/expected/ and metrics/).
# gen.py writes the sources (synthetic, deterministic); samtools converts them.
set -eu
cd "$(dirname "$0")"
find . -mindepth 1 -maxdepth 1 ! -name make.sh ! -name gen.py ! -name make_samx.sh -exec rm -rf -- {} +
python3 gen.py .
docker run --rm --network=none -v "$PWD:/o" samx-reference:1.25 sh -c '
  set -eu
  cd /o
  samtools faidx ref.fa
  samtools faidx ref_nochr2.fa
  samtools view -b --no-PG -o reads.bam reads.sam
  samtools view -C --no-PG -T ref.fa -o reads.cram reads.sam
  bgzip -c reads.sam > reads.sam.gz
  samtools view -b --no-PG -o unsorted.bam unsorted.sam
  samtools view -b --no-PG -o long.bam long.sam
  gzip -n -c sites.txt > sites.txt.gz
  rm reads.sam unsorted.sam long.sam
'
ls -l
