#!/bin/sh
# Rebuild the `samx addreplacerg` fixtures with the reference samtools image. Run on helium from
# the repo root (then copy tests/data/small/addreplacerg/ back):
#   sh tests/data/small/addreplacerg/make.sh
set -eu
cd "$(dirname "$0")"
T=$(mktemp -d "${TMPDIR:-/tmp}/samx-argen.XXXXXX")
python3 gen.py "$T"
for s in reads norg nohd empty_rg dup_rg an; do cp "$T/$s.sam" .; done
docker run --rm --network=none -v "$PWD:/o" samx-reference:1.25 sh -c '
  set -eu
  cd /o
  samtools view -b --no-PG -o reads.bam reads.sam
  samtools view -b --no-PG -o norg.bam norg.sam
  samtools view -C --no-PG --output-fmt-option no_ref -o reads.cram reads.sam
  bgzip -c reads.sam > reads.sam.gz
'
rm -rf "$T"
ls -l .
