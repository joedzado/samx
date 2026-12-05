#!/bin/sh
# Rebuild the `samx fixmate` (this directory) and `samx markdup` (../markdup) fixtures with the
# reference samtools image. Run on helium from the repo root:
#   scripts/hx 'sh tests/data/small/fixmate/make.sh'
# (then copy tests/data/small/fixmate/ and tests/data/small/markdup/ back: hx only syncs
# tests/expected/ and metrics/).
set -eu
cd "$(dirname "$0")"
mkdir -p ../markdup
T=$(mktemp -d "${TMPDIR:-/tmp}/samx-fmgen.XXXXXX")
python3 gen.py "$T"
for s in basemods basemods_supfirst pairs pairs_qsort pairs_coord pairs_nohd pairs_hdlate pairs_noref empty; do cp "$T/$s.sam" .; done
cp "$T/ref.fa" .
cp "$T/ref.fa" "$T/dups_raw.sam" ../markdup/
docker run --rm --network=none -v "$T:/t" -v "$PWD:/o" -v "$PWD/../markdup:/m" samx-reference:1.25 sh -c '
  set -eu
  cd /o
  samtools faidx ref.fa
  samtools view -b --no-PG -o pairs.bam pairs.sam
  samtools view -C --no-PG -T ref.fa -o pairs.cram /t/pairs_cramsrc.sam
  bgzip -c pairs.sam > pairs.sam.gz
  head -c 3000 pairs.bam > pairs_trunc.bam
  cd /m
  samtools faidx ref.fa
  samtools fixmate -m --no-PG /t/dups_raw.sam - | samtools sort --no-PG -o dups.bam -
  samtools view -h --no-PG -o dups.sam dups.bam
  samtools view -C --no-PG -T ref.fa -o dups.cram dups.bam
  samtools fixmate --no-PG /t/dups_raw.sam - | samtools sort --no-PG -o dups_noms.bam -
  samtools fixmate -m --no-PG /t/dups_rgx_raw.sam - | samtools sort --no-PG -o dups_rgx.bam -
  samtools view -b --no-PG -x MC -o dups_nomc.bam dups.bam
  samtools sort -n --no-PG -o dups_qname.bam dups.bam
  samtools fixmate -m --no-PG /t/dups_raw.sam dups_unsorted.bam
  samtools fixmate -m --no-PG /t/dups_norg_raw.sam - | samtools sort --no-PG -o dups_norg.bam -
  samtools fixmate -m --no-PG /t/dups_duprg_raw.sam - | samtools sort --no-PG -o dups_duprg.bam -
  # a previous markdup run (dup flags, dt/do tags) for -c
  samtools markdup --no-PG -t -d 100 -S dups.bam dups_marked.bam
  head -c 6000 dups.bam > dups_trunc.bam
'
rm -rf "$T"
ls -l . ../markdup
