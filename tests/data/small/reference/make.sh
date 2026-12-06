#!/bin/sh
# Rebuild the `samx reference` fixtures in this directory with the reference samtools image. Run
# on helium from the repo root:
#   sh tests/data/small/reference/make.sh
# then copy tests/data/small/reference/ back.
# m1.sam and m1.fa are samtools 1.25 test/dat/mpileup.1.sam and test/mpileup/mpileup.ref.fa
# (MIT); m1e.cram is made as samtools' own test_reference makes it. md.sam, md.fa, bad*.sam,
# unsorted.sam and unm.sam are hand-written (kept, not rebuilt here); ede.cram is made from
# ../consensus/edge.sam.
set -eu
cd "$(dirname "$0")"
KEEP="make.sh md.sam md.fa bad1.sam bad2.sam bad3.sam bad4.sam bad5.sam bad6.sam unsorted.sam unm.sam"
for f in *; do
  case " $KEEP " in *" $f "*) ;; *) rm -rf -- "$f" ;; esac
done
SRC=/data/shared/samx-env/src/samtools-1.25/test
cp "$SRC/dat/mpileup.1.sam" m1.sam
cp "$SRC/mpileup/mpileup.ref.fa" m1.fa
cp ../consensus/edge.sam ede.sam
cp ../consensus/edge.fa ede.fa
docker run --rm --network=none -v "$PWD:/o" samx-reference:1.25 sh -c '
  set -eu
  cd /o
  for f in m1.fa md.fa ede.fa; do samtools faidx "$f"; done
  E="pos<1000||pos>1200"
  # samtools test_reference: embedded reference with a gap in the middle
  samtools view --no-PG -e "$E" -O cram,embed_ref=1 -T m1.fa -o m1e.cram m1.sam
  samtools index m1e.cram
  # the same reads, other CRAM versions and codecs for the embedded reference block
  samtools view --no-PG -e "$E" -O cram,embed_ref=1,version=3.1 -T m1.fa -o m1e31.cram m1.sam
  samtools view --no-PG -e "$E" -O cram,embed_ref=1,version=3.1,archive -T m1.fa -o m1earch.cram m1.sam
  samtools view --no-PG -e "$E" -O cram,embed_ref=1,use_bzip2=1,use_lzma=1,level=9 -T m1.fa -o m1ebz.cram m1.sam
  samtools view --no-PG -e "$E" -O cram,embed_ref=1,level=0 -T m1.fa -o m1eraw.cram m1.sam
  samtools view --no-PG -e "$E" -O cram,embed_ref=1,version=3.1,fast -T m1.fa -o m1efast.cram m1.sam
  # many small slices and containers, indexed
  samtools view --no-PG -O cram,embed_ref=1,seqs_per_slice=40,slices_per_container=3 -T m1.fa -o m1esl.cram m1.sam
  samtools index m1esl.cram
  # embed_ref=2: a reference made from the reads themselves
  samtools view --no-PG -O cram,embed_ref=2 -o m1e2.cram m1.sam
  # no embedded reference (an error for -e)
  samtools view --no-PG -O cram -T m1.fa -o m1.cram m1.sam
  samtools index m1.cram
  samtools view --no-PG -O cram,no_ref=1 -o m1noref.cram m1.sam
  # several references, unmapped reads, a reference without reads
  samtools view --no-PG -O cram,embed_ref=1 -T ede.fa -o ede.cram ede.sam
  samtools index ede.cram
  samtools view --no-PG -O cram,embed_ref=1 -T md.fa -o unm.cram unm.sam
  # MD:Z walking (md.sam): BAM, BGZF SAM and CRAM, indexed
  samtools view --no-PG -b -o md.bam md.sam && samtools index md.bam
  bgzip -c md.sam > md.sam.gz && samtools index -c md.sam.gz
  samtools view --no-PG -O cram,embed_ref=1 -T md.fa -o md.cram md.sam && samtools index md.cram
  samtools view --no-PG -b -o m1.bam m1.sam && samtools index m1.bam
  samtools view --no-PG -b -o unsorted.bam unsorted.sam
  # truncated inputs
  head -c 3000 m1.bam > trunc.bam
  head -c 20000 m1e.cram > trunc.cram
'
