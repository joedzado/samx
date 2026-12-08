#!/bin/sh
# Rebuild the `samx samples` fixtures in this directory with the reference samtools image.
# Run on helium from the repo root: .claude/hx 'sh tests/data/small/samples/make.sh'
# (then copy tests/data/small/samples/ back: hx only syncs tests/expected/ and metrics/).
set -eu
cd "$(dirname "$0")"
T=$(mktemp -d "${TMPDIR:-/tmp}/samx-samplesgen.XXXXXX")
python3 gen.py "$T"
cp "$T"/* .
rm -rf "$T"
docker run --rm --network=none -v "$PWD:/o" samx-reference:1.25 sh -c '
  set -eu
  cd /o
  for r in refA refB refC refD refE; do samtools faidx $r.fa; done
  for s in none s1 s2 s3 s5 s10 s40 s200 dups dupid nosm emptysm onlyempty tags utf8 longsm spaces case numeric sm_twice \
           idx idx_csi idx_alt idx_both idx_bad idx_x noidx m_A m_B m_C m_D m_none m_other; do
    samtools view -b --no-PG -o $s.bam $s.sam
  done
  # SAM kept as SAM for the odd headers, CRAM and BGZF SAM for a few
  for s in none s5 m_A; do samtools view -C --no-PG -T refA.fa -o $s.cram $s.sam; done
  for s in s3 nosm; do bgzip -c $s.sam > $s.sam.gz; done
  # indexes
  samtools index idx.bam
  samtools index -c idx_csi.bam
  samtools index idx_alt.bam idx_alt.bai
  samtools index idx_both.bam
  samtools index -c idx_both.bam
  head -c 40 idx_both.bam.csi > idx_both.bam.csi.cut && mv idx_both.bam.csi.cut idx_both.bam.csi
  samtools index idx_bad.bam
  head -c 30 idx_bad.bam.bai > idx_bad.bam.bai.cut && mv idx_bad.bam.bai.cut idx_bad.bam.bai
  samtools index idx_x.bam idx_x.custom.bai
  samtools view -C --no-PG -T refA.fa -o idx.cram idx_cram.sam
  samtools index idx.cram
  samtools view -C --no-PG -T refA.fa -o noidx.cram idx_nocram.sam
  # a BAI next to plain SAM text is found as well
  cp idx.bam.bai idx.sam.bai
  samtools view -b --no-PG -o idx_sam_src.bam idx.sam
  samtools index idx_sam_src.bam
  rm -f idx_sam_src.bam idx_sam_src.bam.bai
  ls
'
