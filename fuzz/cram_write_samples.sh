#!/bin/sh
# Check the samples a `cram_write` fuzz run saved (SAMX_CRAM_FUZZ_SAMPLES=<dir>): for each
# <id>.sam + <id>.opts, samtools and samx write CRAM with those options and samtools decodes both;
# the decoded SAM must be identical (and both must succeed or both fail). Run on helium:
#   sh fuzz/cram_write_samples.sh <samples dir> <samx binary>
# Prints one line per mismatch and a summary; exit 1 on any mismatch.
set -eu
DIR=$(cd "${1:?samples dir}" && pwd)
BIN=$(cd "$(dirname "${2:?samx binary}")" && pwd)/$(basename "$2")
docker run --rm --network=none -v "$DIR:/s" -v "$BIN:/samx:ro" samx-reference:1.25 sh -c '
  cd /s
  pass=0; fail=0; both=0
  mkdir -p /tmp/w && cd /tmp/w
  for sam in /s/*.sam; do
    id=$(basename "$sam" .sam)
    opts=$(sed "s/^/--output-fmt-option /" "/s/$id.opts" | tr "\n" " ")
    samtools view --no-PG -C $opts -o s.cram "$sam" 2>/dev/null; rs=$?
    /samx view --no-PG -C $opts -o x.cram "$sam" 2>/dev/null; rx=$?
    if [ $rs != 0 ] || [ $rx != 0 ]; then
      if [ $rs = $rx ]; then both=$((both+1)); else fail=$((fail+1)); echo "EXIT $id samtools=$rs samx=$rx"; fi
      continue
    fi
    samtools view -h --no-PG s.cram > s.sam 2>/dev/null; ds=$?
    samtools view -h --no-PG x.cram > x.sam 2>/dev/null; dx=$?
    if [ $ds = $dx ] && cmp -s s.sam x.sam; then pass=$((pass+1)); else fail=$((fail+1)); echo "DIFF $id (decode $ds/$dx)"; fi
  done
  echo "samples: pass=$pass fail=$fail both_failed=$both"
  [ $fail = 0 ]
'
