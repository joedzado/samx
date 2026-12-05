#!/bin/sh
# Rebuild the `samx reheader` fixtures with the reference samtools image. Run on helium from the
# repo root (then copy tests/data/small/reheader/ back):
#   sh tests/data/small/reheader/make.sh
set -eu
cd "$(dirname "$0")"
T=$(mktemp -d "${TMPDIR:-/tmp}/samx-rhgen.XXXXXX")
python3 gen.py "$T"
for s in in hdr hdr_small hdr_big hdr_nosq hdr_bad hdr_crlf; do cp "$T/$s.sam" .; done
cp "$T/ref.fa" .
docker run --rm --network=none -v "$PWD:/o" samx-reference:1.25 sh -c '
  set -eu
  cd /o
  rm -f ref.fa.fai
  samtools faidx ref.fa
  samtools view -b --no-PG -o in.bam in.sam
  samtools view -b --no-PG -o hdr.bam hdr.sam
  bgzip -c in.sam > in.sam.gz
  # no_ref: the harness decodes CRAM output without a reference, as samtools does.
  for v in 3.0 3.1 2.1; do
    samtools view -C --no-PG --output-fmt-option no_ref --output-fmt-option version=$v \
      -o in$(echo $v | tr -d .).cram in.sam
  done
  head -c 20000 in.bam > in_trunc.bam
  # A CRAM cut inside its last data block, and one with junk after the EOF container.
  n=$(stat -c %s in30.cram)
  head -c $((n - 100)) in30.cram > in30_trunc.cram
  { cat in30.cram; printf "trailing junk, not a container"; } > in30_junk.cram
  rm in.sam
'
rm -rf "$T"
ls -l .
