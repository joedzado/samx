#!/bin/sh
# Rebuild the `samx collate` fixtures in this directory with the reference samtools image.
# Run on helium from the repo root: scripts/hx 'sh tests/data/small/collate/make.sh'
# (then copy tests/data/small/collate/ back, hx only syncs tests/expected/ and metrics/).
# fast_collate.sam and test_input_1_d.sam are samtools' own collate test inputs (samtools 1.25
# test/collate and test/dat, MIT/Expat licence, see tests/data/small/htslib/LICENSE.htslib).
set -eu
cd "$(dirname "$0")"
SRC=${SAMTOOLS_SRC:-/data/shared/samx-env/src/samtools-1.25}
cp "$SRC/test/collate/fast_collate.sam" "$SRC/test/dat/test_input_1_d.sam" .
T=$(mktemp -d "${TMPDIR:-/tmp}/samx-collategen.XXXXXX")
python3 gen.py "$T"
cp "$T"/*.sam "$T/ref.fa" .
docker run --rm --network=none -v "$PWD:/o" samx-reference:1.25 sh -c '
  set -eu
  cd /o
  samtools faidx ref.fa
  for s in pairs many ties hiname; do
    samtools sort --no-PG -o $s.bam $s.src.sam
  done
  # SAM and CRAM copies of the sorted pairs
  samtools view -h --no-PG -o pairs.sam pairs.bam
  samtools view -C --no-PG -T ref.fa -o pairs.cram pairs.bam
  samtools sort -n --no-PG -o pairs.byname.bam pairs.bam
  # the output of samtools collate, for samx to read back (collate_xread)
  samtools collate --no-PG -o collate.samtools.bam pairs.bam
  samtools collate --no-PG -f -o collate_fast.samtools.bam pairs.bam
  # a truncated BAM (fails part way through the records)
  head -c 9000 pairs.bam > trunc.bam
  : > empty.sam
  rm -f pairs.src.sam many.src.sam ties.src.sam hiname.src.sam
'
rm -rf "$T"
ls -l
