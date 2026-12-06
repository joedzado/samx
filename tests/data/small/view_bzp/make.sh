#!/bin/sh
# Rebuild the `samx view -B/-z/-P` fixtures with the reference samtools image. Run on helium
# from the repo root (then copy tests/data/small/view_bzp/ back):
#   sh tests/data/small/view_bzp/make.sh
set -eu
cd "$(dirname "$0")"
T=$(mktemp -d "${TMPDIR:-/tmp}/samx-bzpgen.XXXXXX")
python3 gen.py "$T"
cp "$T/regions.bed" "$T/far.bed" "$T/pairs.sam" .
cp "$T/backs.sam" "$T/backs_src.sam"
docker run --rm --network=none -v "$PWD:/o" -v "$T:/t" samx-reference:1.25 sh -c '
  set -eu
  cd /o
  samtools view -b --no-PG -o backs.bam /t/backs_src.sam
  samtools view -b --no-PG -o pairs.bam pairs.sam
  samtools index pairs.bam
  samtools view -C --no-PG --output-fmt-option no_ref -o pairs.cram pairs.sam
  samtools index pairs.cram
  bgzip -c pairs.sam > pairs.sam.gz
  samtools index pairs.sam.gz
'
rm -rf "$T"
ls -l .
