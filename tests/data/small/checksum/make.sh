#!/bin/sh
# Rebuild the `samx checksum` fixtures in this directory with the reference samtools image.
# Run on helium from the repo root: .claude/hx 'sh tests/data/small/checksum/make.sh'
# (then copy tests/data/small/checksum/ back: hx only syncs tests/expected/ and metrics/).
# chk1.bam, chk2.cram and the chk*.expected reports are samtools' own test/checksum data (MIT, see
# LICENSE.samtools); everything else is made here.
set -eu
cd "$(dirname "$0")"
T=$(mktemp -d "${TMPDIR:-/tmp}/samx-checksumgen.XXXXXX")
python3 gen.py "$T"
cp "$T"/* .
rm -rf "$T"
docker run --rm --network=none -v "$PWD:/o" samx-reference:1.25 sh -c '
  set -eu
  cd /o
  samtools faidx ref.fa
  samtools view -b --no-PG -o mix.bam mix.sam
  samtools view -C --no-PG -T ref.fa -o mix.cram mix.sam
  bgzip -c mix.sam > mix.sam.gz
  samtools view -b --no-PG -o longcigar.bam longcigar.sam
  # reports for `checksum -m`
  c=mix.bam
  samtools checksum -o rep_default.chk $c
  samtools checksum -T -o rep_tabs.chk $c
  samtools checksum -q -o rep_q.chk $c
  samtools checksum -qv -o rep_qv.chk $c
  samtools checksum -PCM -o rep_pcm.chk $c
  samtools checksum -PCM -T -q -o rep_pcm_tabs.chk $c
  samtools checksum -a -o rep_a.chk $c
  samtools checksum -a -T -q -o rep_a_tabs.chk $c
  samtools checksum -B -o rep_B.chk $c
  samtools checksum -V -o rep_v1.chk $c
  samtools checksum -V -a -o rep_v1_a.chk $c
  samtools checksum -t NM,MD -o rep_tags.chk $c
  samtools checksum -t "*" -o rep_star.chk $c
  samtools checksum -t "*,NM" -T -o rep_star_nm.chk $c
  samtools checksum -o rep_cram.chk mix.cram
  samtools checksum -O -o rep_o.chk $c
  samtools view -b --no-PG -r rgB,rg10 -o split1.bam $c
  samtools view -b --no-PG -r rg2,rgA,RGa,a_b -o split2.bam $c
  samtools checksum -o rep_split1.chk split1.bam
  samtools checksum -o rep_split2.chk split2.bam
  samtools checksum -B -o rep_split1_B.chk split1.bam
  samtools checksum -B -o rep_split2_B.chk split2.bam
  rm split1.bam split2.bam
'
ls -l
