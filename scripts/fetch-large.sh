#!/usr/bin/env bash
# Run on helium: fetch the large test tier into $LARGE (default /data/shared/samx-data/large), then
# derive the smaller bench inputs from it with the pinned reference samtools image.
#   scripts/hx 'scripts/fetch-large.sh'        (or run directly on helium after sourcing env.sh)
# Downloads resume (curl -C -). sha256 sums are pinned in tests/data/large.lock (see LOCK below): a file whose sum
# differs fails the run; a file with no pinned sum gets its sum appended (commit the lock afterwards).
# Derived files are listed in the lock too, so a samtools or input change shows up as a mismatch.
set -euo pipefail
cd "$(dirname "$0")/.."
LARGE=${LARGE:-/data/shared/samx-data/large}
# The working lock lives next to the data: scripts/hx re-syncs the repo copy on helium, which
# would drop sums appended there. Copy it into tests/data/large.lock and commit after a run.
LOCK=${LOCK:-$LARGE/../large.lock}
IMAGE=samx-reference:1.25
mkdir -p "$LARGE"
[ -f "$LOCK" ] || cp tests/data/large.lock "$LOCK" 2>/dev/null || touch "$LOCK"

NCBI=https://ftp-trace.ncbi.nlm.nih.gov
GIAB=$NCBI/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/NIST_HiSeq_HG002_Homogeneity-10953946/NHGRI_Illumina300X_AJtrio_novoalign_bams
KG=$NCBI/1000genomes/ftp
# name  url
SOURCES=(
  "HG002.GRCh38.300x_chr20.bam $GIAB/HG002.GRCh38.300x_chr20.bam"
  "HG002.GRCh38.300x_chr20.bam.bai $GIAB/HG002.GRCh38.300x_chr20.bam.bai"
  "NA12878.final.cram $KG/1000G_2504_high_coverage/data/ERR3239334/NA12878.final.cram"
  "NA12878.final.cram.crai $KG/1000G_2504_high_coverage/data/ERR3239334/NA12878.final.cram.crai"
  "GRCh38_full_analysis_set_plus_decoy_hla.fa $KG/technical/reference/GRCh38_reference_genome/GRCh38_full_analysis_set_plus_decoy_hla.fa"
  "GRCh38_full_analysis_set_plus_decoy_hla.fa.fai $KG/technical/reference/GRCh38_reference_genome/GRCh38_full_analysis_set_plus_decoy_hla.fa.fai"
)

pin() { # name: check or record the sha256 of $LARGE/name
  local name=$1 sum want
  sum=$(sha256sum "$LARGE/$name" | cut -d' ' -f1)
  want=$(awk -v n="$name" '$2==n {print $1}' "$LOCK")
  if [ -z "$want" ]; then
    echo "$sum $name" >> "$LOCK"
    echo "pinned $name $sum"
  elif [ "$want" != "$sum" ]; then
    echo "sha256 mismatch for $name: lock $want, file $sum" >&2
    exit 1
  fi
}

for s in "${SOURCES[@]}"; do
  read -r name url <<< "$s"
  if [ ! -f "$LARGE/$name.done" ]; then
    echo "fetching $name"
    curl -fL --retry 5 --retry-delay 10 -C - -o "$LARGE/$name" "$url"
    touch "$LARGE/$name.done"
  fi
  pin "$name"
done

# Derived inputs (deterministic; made by the reference samtools so they are valid inputs).
# Rootless docker: container root is this user, so no -u (it breaks library loading).
st() { docker run --rm -v "$LARGE:/large" "$IMAGE" "$@"; }
derive() { # name, samtools args...
  local name=$1; shift
  if [ ! -f "$LARGE/$name.done" ]; then
    echo "deriving $name"
    st sh -c "$*"
    touch "$LARGE/$name.done"
  fi
  pin "$name"
}
# ~2M reads of chr20 as SAM, BAM and CRAM: the everyday bench inputs.
derive chr20_2M.bam "samtools view -b -o /large/chr20_2M.bam /large/HG002.GRCh38.300x_chr20.bam chr20:30000000-31000000"
derive chr20_2M.sam "samtools view -h --no-PG -o /large/chr20_2M.sam /large/chr20_2M.bam"
derive chr20_2M.cram "samtools view -C --no-PG -T /large/GRCh38_full_analysis_set_plus_decoy_hla.fa -o /large/chr20_2M.cram /large/chr20_2M.bam"
# Name-collated copy for sort/fixmate benches.
derive chr20_2M.byname.bam "samtools sort -n -l 1 -@ 8 --no-PG -o /large/chr20_2M.byname.bam /large/chr20_2M.bam"
# fixmate -m then coordinate sort: the markdup bench input.
derive chr20_2M.markdup-in.bam "samtools fixmate -m -@ 8 --no-PG /large/chr20_2M.byname.bam - | samtools sort -@ 8 --no-PG -o /large/chr20_2M.markdup-in.bam -"
ls -la "$LARGE"
