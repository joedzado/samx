#!/bin/sh
# Rebuild the `samx sort` fixtures in this directory with the reference samtools image.
# Run on helium from the repo root: scripts/hx 'sh tests/data/small/sort/make.sh'
# (then copy tests/data/small/sort/ back, hx only syncs tests/expected/ and metrics/).
set -eu
cd "$(dirname "$0")"
T=$(mktemp -d "${TMPDIR:-/tmp}/samx-sortgen.XXXXXX")
python3 gen.py "$T"
for s in mixed names template tpl_no_mc tpl_mc_int tpl_cb_int tpl_mi_int hd_none hd_late hd_tags \
         hd_vn hdr_only empty; do
  cp "$T/$s.sam" .
done
cp "$T/garbage.txt" "$T/ref.fa" .
docker run --rm --network=none -v "$T:/t" -v "$PWD:/o" samx-reference:1.25 sh -c '
  set -eu
  cd /o
  samtools faidx ref.fa
  samtools view -b --no-PG -o mixed.bam mixed.sam
  samtools view -b --no-PG -o long.bam /t/long.sam
  samtools view -b --no-PG -o spill.bam /t/spill.sam
  samtools view -C --no-PG -T ref.fa -o mixed.cram /t/mixed_cram.sam
  head -c 30000 mixed.bam > trunc.bam
  samtools sort --write-index -o mixed.samtools.bam mixed.bam
'
rm -rf "$T"
ls -l
