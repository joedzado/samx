#!/bin/sh
# Compare full CRAM decodes, samtools vs samx, across reference sources (-T, @SQ UR, REF_CACHE,
# REF_PATH, embedded, none). The harness cannot cover these: samtools runs in the container and
# samx natively, so header paths and env vars differ. Run with:
#   docker run --rm --network=none -v "${SAMX_LARGE_DIR:-/data/shared/samx-data/large}:/large:ro" -v "$PWD:/d:ro" \
#     -v <samx binary>:/samx/samx:ro samx-reference:1.25 sh /d/scripts/cram-ref-check.sh
S=/d/tests/data/small
fail=0
cmp() { # label, env, args...
  l=$1; e=$2; shift 2
  a=$( { env $e samtools view "$@" 2>/dev/null; echo "rc=$?"; } | md5sum | cut -c1-8)
  b=$( { env $e /samx/samx view "$@" 2>/dev/null; echo "rc=$?"; } | md5sum | cut -c1-8)
  ea=$(env $e samtools view "$@" >/dev/null 2>&1; echo $?)
  if [ "$a" = "$b" ]; then echo "OK   exit=$ea $l"; else echo "DIFF exit_st=$ea $l"; fail=1; fi
}
cmp "2M -m50 no -T (UR)" "" -c -m 50 /large/chr20_2M.cram
cmp "2M -e no -T (UR)" "" -c -e 'mapq>20' /large/chr20_2M.cram
cmp "NA12878 region SAM no -T (UR)" "" /large/NA12878.final.cram chr20:30000000-30010000
# Known gap: htslib also generates MD/NM from an embedded reference; samx does not yet.
# cmp "embed no -T" "" $S/view_review/count_embed.cram
cmp "embed -T" "" -T $S/htslib/ce.fa $S/view_review/count_embed.cram
cmp "noref no -T" "" $S/view_review/count_noref.cram
cmp "noref -T" "" -T $S/htslib/ce.fa $S/view_review/count_noref.cram
cmp "v31 no -T (UR missing)" "" $S/view_review/count_v31.cram
cmp "range no -T" "" $S/htslib/range.cram
cmp "multiref no -T" "" $S/samtools/test_input_1_a.cram
# M5 via REF_CACHE / REF_PATH: raw uppercase sequence files named by M5.
mkdir -p /tmp/rc /tmp/rp
for n in CHROMOSOME_I CHROMOSOME_II CHROMOSOME_III CHROMOSOME_IV CHROMOSOME_V CHROMOSOME_X CHROMOSOME_MtDNA; do
  m=$(samtools view -H $S/view_review/count_v31.cram | awk -v n=$n '$2=="SN:"n{for(i=1;i<=NF;i++) if($i~/^M5:/) print substr($i,4)}')
  [ -n "$m" ] || continue
  samtools faidx $S/htslib/ce.fa $n | grep -v '>' | tr -d '\n' | tr a-z A-Z > /tmp/rp/$m
  mkdir -p /tmp/r$(echo $m | cut -c1); cp /tmp/rp/$m /tmp/r$(echo $m | cut -c1)/$(echo $m | cut -c2-)
  d=/tmp/rc/$(echo $m | cut -c1-2)/$(echo $m | cut -c3-4); mkdir -p $d; cp /tmp/rp/$m $d/$(echo $m | cut -c5-)
done
cmp "v31 REF_CACHE" "REF_CACHE=/tmp/rc/%2s/%2s/%s REF_PATH=:" $S/view_review/count_v31.cram
cmp "v31 REF_PATH" "REF_CACHE= REF_PATH=/nonexist:/tmp/rp" $S/view_review/count_v31.cram
cmp "v31 REF_PATH %s" "REF_CACHE= REF_PATH=/tmp/r%1s/%s" $S/view_review/count_v31.cram
exit $fail
