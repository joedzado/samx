#!/usr/bin/env bash
# Large-tier byte check (helium): every output file samx writes must be byte-identical to
# samtools 1.25's for the same command, without `-@` (samx then uses its default threads, which
# must not change a byte) and with an explicit `-@ 0`. Both tools run in the reference image on
# the large test data; the md5 of each output file is compared.
#
#   scripts/hx 'cargo build --release -q && scripts/bytecheck-large.sh'            # all
#   scripts/hx 'cargo build --release -q && scripts/bytecheck-large.sh view-'      # ids matching
#
# Exit 1 when any file differs. Not a benchmark: runs on the build CPUs (SAMX_CHECK_CPUS), off
# the bench CPUs 40-47 and their hyperthread siblings.
set -uo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
BIN=${SAMX_BIN:-${CARGO_TARGET_DIR:-$ROOT/target}/release/samx}
LARGE=/data/shared/samx-data/large
IMAGE=samx-reference:1.25
CPUS=${SAMX_CHECK_CPUS:-0-15,24-39}
PAT=${1:-}
L=/large

# id | arguments after the program name (outputs are relative to the working directory)
CHECKS=(
  "view-bam-l0|view -u -@ 0 --no-PG -o out.bam $L/chr20_2M.bam"
  "view-bam-l1|view -1 -@ 0 --no-PG -o out.bam $L/chr20_2M.bam"
  "view-bam-l5|view -l 5 -b -@ 0 --no-PG -o out.bam $L/chr20_2M.bam"
  "view-bam-l9|view -l 9 -b -@ 0 --no-PG -o out.bam $L/chr20_2M.bam"
  "view-bam-default|view -b --no-PG -o out.bam $L/chr20_2M.bam"
  "view-bam-4t|view -b -@ 4 --no-PG -o out.bam $L/chr20_2M.bam"
  "view-sam-to-bam|view -b --no-PG -o out.bam $L/chr20_2M.sam"
  "view-region-bam|view -b --no-PG -o out.bam $L/HG002.GRCh38.300x_chr20.bam chr20:30000000-30300000"
  "view-samgz|view -O sam.gz --no-PG -o out.sam.gz $L/chr20_2M.bam"
  "view-fastqgz|view -O fastq.gz -o out.fq.gz $L/chr20_2M.bam"
  "view-write-index|view -b --no-PG --write-index -o out.bam $L/chr20_2M.bam"
  "view-write-index-bai|view -b --no-PG --write-index -o out.bam##idx##out.bam.bai $L/chr20_2M.bam"
  "view-filter-bam|view -b --no-PG -q 30 -F 0x904 -o out.bam $L/chr20_2M.bam"
  "sort-coord|sort --no-PG -o out.bam $L/chr20_2M.byname.bam"
  "sort-name|sort -n --no-PG -o out.bam $L/chr20_2M.bam"
  "sort-write-index|sort --no-PG --write-index -o out.bam $L/chr20_2M.byname.bam"
  # The parts share @PG/@RG IDs: without -c -p, merge renames them with a random suffix, so
  # even two samtools runs differ.
  "merge|merge -c -p --no-PG -o out.bam $L/chr20_2M.part0.bam $L/chr20_2M.part1.bam $L/chr20_2M.part2.bam $L/chr20_2M.part3.bam"
  "cat|cat --no-PG -o out.bam $L/chr20_2M.chunk0.bam $L/chr20_2M.chunk1.bam $L/chr20_2M.chunk2.bam $L/chr20_2M.chunk3.bam"
  "fixmate|fixmate --no-PG -m $L/chr20_2M.byname.bam out.bam"
  "markdup|markdup --no-PG $L/chr20_2M.markdup-in.bam out.bam"
  "calmd|calmd --no-PG -b $L/chr20_2M.bam $L/GRCh38_full_analysis_set_plus_decoy_hla.fa"
  "addreplacerg|addreplacerg --no-PG -r ID:bc -o out.bam $L/chr20_2M.bam"
  "collate|collate --no-PG -o out.bam $L/chr20_2M.bam"
  "reheader|reheader -P $L/chr20_2M.sam $L/chr20_2M.bam"
  "reset|reset --no-PG -o out.bam $L/chr20_2M.bam"
  "import|import --no-PG -O bam -o out.bam -1 $L/chr20_2M_1.fq -2 $L/chr20_2M_2.fq"
  "fastq-gz|fastq -1 r1.fq.gz -2 r2.fq.gz -0 r0.fq.gz -s s.fq.gz $L/chr20_2M.byname.bam"
  "split|split --no-PG -d NM -M 8 -u un.bam -f out_%!.%. $L/chr20_2M.bam"
  "depad|depad --no-PG -T $L/chr20_pad.fa -o out.bam $L/chr20_2M.padded.bam"
  "ampliconclip|ampliconclip --no-PG -O bam -b $L/chr20_amplicons.bed -o out.bam $L/chr20_2M.bam"
)

[ -x "$BIN" ] || { echo "no samx binary at $BIN (cargo build --release first)"; exit 2; }
TMP=$(mktemp -d "${TMPDIR:-/tmp}/bytecheck-XXXXXX")
trap 'rm -rf "$TMP"' EXIT
cp "$BIN" "$TMP/samx"
fail=0
n=0
for entry in "${CHECKS[@]}"; do
  id=${entry%%|*}
  args=${entry#*|}
  [[ -n "$PAT" && "$id" != *"$PAT"* ]] && continue
  n=$((n + 1))
  mkdir -p "$TMP/$id/st" "$TMP/$id/sx"
  # `calmd` and `reheader` write to standard output: keep it as a file too.
  docker run --rm --network=none -v "$LARGE:/large:ro" -v "$TMP:/w" -v "$TMP/samx:/samx/samx:ro" \
    "$IMAGE" taskset -c "$CPUS" sh -c "
      cd /w/$id/st && samtools $args > stdout 2> stderr; echo \$? > exit
      cd /w/$id/sx && /samx/samx $args > stdout 2> stderr; echo \$? > exit
      chmod -R a+rwX /w/$id" || { echo "$id: docker failed"; fail=1; continue; }
  st=$(cd "$TMP/$id/st" && find . -type f ! -name stderr -size +0 | sort | xargs md5sum)
  sx=$(cd "$TMP/$id/sx" && find . -type f ! -name stderr -size +0 | sort | xargs md5sum)
  if [ "$st" = "$sx" ]; then
    echo "$id: identical ($(echo "$st" | wc -l) files)"
  else
    fail=1
    echo "$id: DIFFERENT"
    diff <(echo "$st") <(echo "$sx") | sed 's/^/    /' | head -8
  fi
done
echo "bytecheck-large: $n checks, $([ $fail = 0 ] && echo 'all identical' || echo 'differences found')"
exit $fail
