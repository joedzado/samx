#!/bin/sh
# Rebuild the `samx bedcov` fixtures in this directory with the reference samtools image. Run on
# helium from the repo root:
#   scripts/hx 'sh tests/data/small/bedcov/make.sh'
# then copy tests/data/small/bedcov/ back (hx only syncs tests/expected/ and metrics/).
# bedcov.bam, bedcov.bam.bai, bedcov.bed and bedcov_gG.bed are samtools 1.25 test/bedcov (MIT).
set -eu
cd "$(dirname "$0")"
rm -f -- *.sam *.bam *.bai *.csi *.cram *.crai *.gz *.fa *.fai *.bed
python3 gen.py .
SRC=/data/shared/samx-env/src/samtools-1.25/test/bedcov
cp "$SRC/bedcov.bam" "$SRC/bedcov.bam.bai" "$SRC/bedcov.bed" "$SRC/bedcov_gG.bed" .
docker run --rm --network=none -v "$PWD:/o" samx-reference:1.25 sh -c '
  set -eu
  cd /o
  samtools faidx ref.fa
  for s in a b c; do
    samtools view -b --no-PG -o $s.bam $s.sam
    samtools index $s.bam
  done
  # CSI-only copy, a copy without an index, and one whose index has a custom name (-X)
  cp a.bam acsi.bam && samtools index -c acsi.bam
  cp a.bam noidx.bam
  cp a.bam x.bam && samtools index x.bam x_custom.bai
  samtools view -C --no-PG -T ref.fa -o a.cram a.sam && samtools index a.cram
  bgzip -c a.sam > a.sam.gz && samtools index -c a.sam.gz
  bgzip -c regions.bed > regions.bgz.bed.gz
'
rm -f b.sam c.sam
# Index of the large chr20_2M.bam (scripts/fetch-large.sh) for tests/bench/bedcov.toml (-X).
L=/data/shared/samx-data/large
if [ -e "$L/chr20_2M.bam" ]; then
  docker run --rm --network=none -v "$PWD:/o" -v "$L:/large" samx-reference:1.25 \
    samtools index -o /o/chr20_2M.bam.bai /large/chr20_2M.bam
fi
ls -l
