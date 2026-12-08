#!/bin/sh
# Rebuild the `samx calmd` fixtures with the reference samtools image. Run on helium from the
# repo root (then copy tests/data/small/calmd/ back):
#   sh tests/data/small/calmd/make.sh
set -eu
cd "$(dirname "$0")"
T=$(mktemp -d "${TMPDIR:-/tmp}/samx-calmdgen.XXXXXX")
python3 gen.py "$T"
for s in reads unsorted noheader baq long longm; do cp "$T/$s.sam" .; done
cp "$T/ref.fa" .
docker run --rm --network=none -v "$PWD:/o" samx-reference:1.25 sh -c '
  set -eu
  cd /o
  rm -f ref.fa.fai
  samtools faidx ref.fa
  samtools view -b --no-PG -o reads.bam reads.sam
  # CRAM cannot store NM:Z, and chr3 has no reference: leave those out. pastend is left out
  # too: samx decodes its MD past the reference end differently from htslib (CRAM reader).
  grep -v -e "	chr3	" -e "SN:chr3" -e "NM:Z" -e "^pastend" reads.sam > /tmp/noc3.sam
  samtools view -C --no-PG -T ref.fa -o reads.cram /tmp/noc3.sam
  samtools view -b --no-PG -o unsorted.bam unsorted.sam
  samtools view -b --no-PG -o baq.bam baq.sam
  samtools view -b --no-PG -o long.bam long.sam
  samtools view -b --no-PG -o longm.bam longm.sam
  bgzip -c reads.sam > reads.sam.gz
'
rm -rf "$T"
ls -l .
