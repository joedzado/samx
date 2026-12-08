#!/bin/sh
# Rebuild the extra `samx ampliconclip` / `ampliconstats` fixtures with the reference samtools
# image. Run on helium from the repo root (then copy tests/data/small/amplicon/edge/ back):
#   sh tests/data/small/amplicon/edge/make.sh
set -eu
cd "$(dirname "$0")"
python3 gen.py .
docker run --rm --network=none -v "$PWD:/o" samx-reference:1.25 sh -c '
  set -eu
  cd /o
  rm -f ref.fa.fai
  samtools faidx ref.fa
  samtools view -b --no-PG -o edge.bam edge.sam
  samtools view -C --no-PG -T ref.fa -o edge.cram edge.sam
  samtools view -b --no-PG -o edge2.bam edge2.sam
  bgzip -c edge.sam > edge.sam.gz
'
ls -l .
