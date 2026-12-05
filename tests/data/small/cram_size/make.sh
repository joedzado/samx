#!/bin/sh
# Rebuild the `samx cram-size` fixtures in this directory: synthetic CRAMs (gen.py: every codec,
# every block compression method, defective files) and CRAMs written by the reference samtools in
# several layouts. Run on helium from the repo root:
#   .claude/hx 'sh tests/data/small/cram_size/make.sh'
# then copy the directory back (hx only syncs tests/expected/ and metrics/):
#   rsync -a helium:/data/shared/samx-wt/<worktree>/tests/data/small/cram_size/ tests/data/small/cram_size/
# mpileup.1.cram is the samtools test fixture (test/cram_size/mpileup.1.cram, MIT/Expat licence,
# see LICENSE.samtools), made with
#   samtools view -O cram,version=3.1,small,embed_ref=2,seqs_per_slice=100,slices_per_container=3 \
#       -o mpileup.1.cram mpileup.1.bam
set -eu
cd "$(dirname "$0")"
python3 gen.py .
D=$(cd .. && pwd)
docker run --rm --network=none -v "$D:/d" -w /d/cram_size samx-reference:1.25 sh -c '
  set -eu
  ce=../htslib/ce#1000.sam; ceref=../htslib/ce.fa
  mix=../flagstat/mix.sam; mixref=../flagstat/ref.fa
  w() { out=$1; shift; samtools view -C --no-PG "$@" -o $out; }
  # versions
  w r_v21.cram -T $ceref -O cram,version=2.1,seqs_per_slice=200,slices_per_container=2 $ce
  w r_v30.cram -T $ceref -O cram,version=3.0,seqs_per_slice=200,slices_per_container=2 $ce
  w r_v31.cram -T $ceref -O cram,version=3.1,seqs_per_slice=200,slices_per_container=2 $ce
  # profiles: fast, normal (default), small, archive (fqzcomp, arith, tok3, bzip2, lzma)
  w r_fast.cram -T $ceref -O cram,version=3.1,fast $ce
  w r_small.cram -T $ceref -O cram,version=3.1,small $ce
  w r_archive.cram -T $ceref -O cram,version=3.1,archive $ce
  w r_archive_all.cram -T $ceref -O cram,version=3.1,archive,use_bzip2=1,use_lzma=1,use_fqz=1,use_arith=1 $ce
  w r_v30_bz_lzma.cram -T $ceref -O cram,version=3.0,use_bzip2=1,use_lzma=1,level=9 $ce
  w r_v30_level1.cram -T $ceref -O cram,version=3.0,level=1 $ce
  w r_v30_level9.cram -T $ceref -O cram,version=3.0,level=9 $ce
  # references: embedded, none, auto-embedded
  w r_embed.cram -T $ceref -O cram,embed_ref=1,seqs_per_slice=300 $ce
  w r_embed2.cram -O cram,version=3.1,embed_ref=2,seqs_per_slice=300 $ce
  w r_noref.cram -O cram,no_ref=1 $ce
  # layouts: slices and containers, multiple references per slice, name and position options
  w r_slices.cram -T $ceref -O cram,seqs_per_slice=50,slices_per_container=4 $ce
  w r_multiseq.cram -T $mixref -O cram,multi_seq_per_slice=1,seqs_per_slice=10 $mix
  w r_multiref_single.cram -T $mixref -O cram,multi_seq_per_slice=0,seqs_per_slice=10 $mix
  w r_nopos_delta.cram -T $ceref -O cram,pos_delta=0 $ce
  w r_lossy.cram -T $ceref -O cram,lossy_names=1 $ce
  w r_mdnm.cram -T $ceref -O cram,store_md=1,store_nm=1 $ce
  # unmapped reads only, and empty
  samtools view -h -f 4 $mix | samtools view -C --no-PG -o r_unmapped.cram -
  samtools view -h $mix | samtools view -C --no-PG -T $mixref -o r_mix.cram -
  samtools view -H $mix | samtools view -C --no-PG -o r_hdr_only.cram -
'
