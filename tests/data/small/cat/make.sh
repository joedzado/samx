#!/bin/sh
# Rebuild the `samx cat` fixtures in this directory with the reference samtools image.
# Run on helium from the repo root: scripts/hx 'sh tests/data/small/cat/make.sh'
# (then copy tests/data/small/cat/ back, hx only syncs tests/expected/ and metrics/).
# Needs ../merge (a.bam, ref.fa) from the merge fixtures. The *.samx.bam files come from
# make_samx.sh.
set -eu
cd "$(dirname "$0")"
T=$(mktemp -d "${TMPDIR:-/tmp}/samx-catgen.XXXXXX")
python3 gen.py sam "$T"
for s in big1 big2 big3 bighdr hdrx hdr_nosq hdr_norgid hdr_dups; do cp "$T/$s.sam" .; done
docker run --rm --network=none -v "$PWD/..:/d" samx-reference:1.25 sh -c '
  set -eu
  cd /d/cat
  for s in big1 big2 big3 bighdr; do samtools view -b --no-PG -o $s.bam $s.sam; done
  # recompressed with bgzip: other block boundaries (the header shares a block with records)
  for s in big1 big2; do bgzip -c -d < $s.bam | bgzip -c > $s.bgzip.bam; done
  # CRAM with several containers and an index (for -q)
  samtools view -C --no-PG -T ../merge/ref.fa --output-fmt-option seqs_per_slice=100 \
      --output-fmt-option slices_per_container=1 -o multi.cram big1.sam
  samtools index multi.cram
  samtools view -C --no-PG -T ../merge/ref.fa -o nocrai.cram ../merge/a.sam
  rm -f big1.sam big2.sam big3.sam bighdr.sam
'
# odd BAMs made by hand from big1.bam and ../merge/a.bam
python3 gen.py edge .
docker run --rm --network=none -v "$PWD/..:/d" samx-reference:1.25 sh -c '
  set -eu
  cd /d/cat
  # what samtools cat writes, for samx to read back (cat_xread.toml)
  samtools cat --no-PG -o cat2.samtools.bam big1.bam big2.bam
  samtools cat --no-PG -h hdrx.sam -o cat_h.samtools.bam ../merge/a.bam ../merge/b.bam
  samtools cat --no-PG -o cat_tiny.samtools.bam tiny.bam tiny.bam
  samtools cat -o cat_bighdr.samtools.bam bighdr.bam ../merge/a.bam
  samtools cat --no-PG -o cat_rg.samtools.bam ../merge/a.bam ../merge/b.bam ../merge/c.bam ../merge/e.bam
'
ls -l
