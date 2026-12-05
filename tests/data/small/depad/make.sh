#!/bin/sh
# Rebuild the generated `samx depad` fixtures in this directory with the reference samtools image.
# Run on helium from the repo root:
#   sh tests/data/small/depad/make.sh
# then copy tests/data/small/depad/ back.
# p.sam, p.fa are samtools 1.25 test/dat/depad.001p.sam and depad.001.fa (MIT); pu.sam is
# depad.001u.sam (the expected samtools test output). The other *.sam and *.fa files are
# hand-written and kept: m.sam has two padded references with embedded reference records (refA
# ACGTAC**GTACGT*ACGTA, refB *TTGCA**CCAG) and reads that start on pads, insert into pads, clip,
# use =/X/N, have mates on the same reference and unmapped reads; xm.sam has mates on the other
# reference; m3.fa writes refA's first bases as 0123 (A C G T in seq_nt16_table); e_*.sam and
# e_*.fa are error inputs. big.* has one read whose depadded CIGAR has more
# than 65535 operations (CG tag in BAM). ms.bam and xms.sam are m.sam and xm.sam sorted.
set -eu
cd "$(dirname "$0")"
KEEP="make.sh make_samx.sh m.sam m.fa m2.fa m3.fa noemb.sam xm.sam xm_noemb.sam e_op.sam e_refop.sam e_len.sam e_norname.sam e_refN.sam e_mis.fa e_short.fa e_char.fa empty.sam nohdr.sam"
for f in *; do
  case " $KEEP " in *" $f "*) ;; *) rm -rf -- "$f" ;; esac
done
SRC=/data/shared/samx-env/src/samtools-1.25/test
cp "$SRC/dat/depad.001p.sam" p.sam
cp "$SRC/dat/depad.001u.sam" pu.sam
cp "$SRC/dat/depad.001.fa" p.fa
# 66000 bases alternating with pads; the read covers all of it, so it depads to 1M1I x 66000
awk 'BEGIN { s = ""; for (i = 0; i < 66000; i++) s = s "A*"; print ">big"; for (i = 1; i <= length(s); i += 60) print substr(s, i, 60) }' > big.fa
awk 'BEGIN { s = ""; for (i = 0; i < 132000; i++) s = s "A"; printf "@SQ\tSN:big\tLN:132000\nr1\t0\tbig\t1\t60\t132000M\t*\t0\t0\t%s\t*\n", s }' > big.sam
docker run --rm --network=none -v "$PWD:/o" samx-reference:1.25 sh -c '
  set -eu
  cd /o
  for f in p.fa m.fa m2.fa m3.fa e_mis.fa e_short.fa e_char.fa big.fa; do samtools faidx "$f"; done
  bgzip -c m.fa > mz.fa.gz && samtools faidx mz.fa.gz
  samtools view --no-PG -b -o p.bam p.sam
  samtools view --no-PG -b -o m.bam m.sam
  samtools view --no-PG -b -o xm.bam xm.sam
  samtools view --no-PG -b -o big.bam big.sam
  bgzip -c m.sam > m.sam.gz
  # coordinate-sorted (depadding keeps the order, so the output can be indexed)
  samtools sort --no-PG -o ms.bam m.sam
  samtools sort --no-PG -O sam -o xms.sam xm.sam
  samtools view --no-PG -O cram,no_ref=1 -o p.cram p.sam
  samtools view --no-PG -O cram,no_ref=1 -o m.cram m.sam
  head -c 300 big.bam > trunc.bam; head -c 1000 p.bam > trunc2.bam
'
