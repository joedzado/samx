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
# Merge bench inputs: four coordinate-sorted BAMs sharing chr20_2M.bam's header. partN takes
# every 4th read (all four overlap everywhere: a real heap merge); chunkN takes the Nth quarter
# of the file (disjoint ranges: the common "merge per-region shards" case).
N_READS=$(docker run --rm -v "$LARGE:/large" "$IMAGE" sh -c 'samtools view -c /large/chr20_2M.bam')
for k in 0 1 2 3; do
  derive "chr20_2M.part$k.bam" "samtools view -h /large/chr20_2M.bam | awk -v k=$k '/^@/ {print; next} {n++; if (n % 4 == k) print}' | samtools view -b -1 --no-PG -o /large/chr20_2M.part$k.bam -"
  derive "chr20_2M.chunk$k.bam" "samtools view -h /large/chr20_2M.bam | awk -v k=$k -v t=$N_READS '/^@/ {print; next} {n++; if (int((n - 1) * 4 / t) == k) print}' | samtools view -b -1 --no-PG -o /large/chr20_2M.chunk$k.bam -"
done

# fixmate -m then coordinate sort: the markdup bench input.
derive chr20_2M.markdup-in.bam "samtools fixmate -m -@ 8 --no-PG /large/chr20_2M.byname.bam - | samtools sort -@ 8 --no-PG -o /large/chr20_2M.markdup-in.bam -"
# The name-sorted and markdup inputs as SAM: SAM-input benches of sort, fixmate and markdup.
derive chr20_2M.byname.sam "samtools view -h --no-PG -o /large/chr20_2M.byname.sam /large/chr20_2M.byname.bam"
derive chr20_2M.markdup-in.sam "samtools view -h --no-PG -o /large/chr20_2M.markdup-in.sam /large/chr20_2M.markdup-in.bam"
# FASTQ/FASTA inputs for import, reset, fqidx, dict and FASTQ view: the paired reads of
# chr20_2M.byname.bam (primary only), plain and BGZF-compressed, with an fqidx index; chr20 alone
# (66 MB) as plain FASTA and gzip.
derive chr20_2M_1.fq "samtools fastq -n -F 0x900 -1 /large/chr20_2M_1.fq -2 /large/chr20_2M_2.fq -0 /dev/null -s /dev/null /large/chr20_2M.byname.bam"
derive chr20_2M_2.fq "test -s /large/chr20_2M_2.fq"
derive chr20_2M_1.fq.gz "samtools fastq -n -F 0x900 -1 /large/chr20_2M_1.fq.gz -2 /dev/null -0 /dev/null -s /dev/null /large/chr20_2M.byname.bam"
derive chr20_2M_1.fq.fai "samtools fqidx /large/chr20_2M_1.fq"
derive chr20.fa "samtools faidx -o /large/chr20.fa /large/GRCh38_full_analysis_set_plus_decoy_hla.fa chr20"
derive chr20.fa.gz "gzip -6 -n -c /large/chr20.fa > /large/chr20.fa.gz"

# consensus/reference/depad: chr20_2M as CRAM with embedded reference slices (reference -e), and
# a padded chr20 with chr20_2M moved onto it (depad; scripts/pad-bench.pl, a pad every 10 bases).
derive chr20_2M.embed.cram "samtools view -O cram,embed_ref=1 --no-PG -T /large/GRCh38_full_analysis_set_plus_decoy_hla.fa -o /large/chr20_2M.embed.cram /large/chr20_2M.bam && samtools index /large/chr20_2M.embed.cram"
# ampliconclip/ampliconstats: an ARTIC-like primer scheme over chr20:30-31 Mb (400 bp amplicons
# every 300 bp, 22/24 bp primers, two pools).
derive chr20_amplicons.bed "awk 'BEGIN { for (i = 0; i < 3330; i++) { s = 30000000 + i * 300; p = i % 2 + 1; printf \"chr20\\t%d\\t%d\\tamp%d_LEFT\\t%d\\t+\\nchr20\\t%d\\t%d\\tamp%d_RIGHT\\t%d\\t-\\n\", s, s + 22, i + 1, p, s + 376, s + 400, i + 1, p } }' > /large/chr20_amplicons.bed"
PAD="$(cd "$(dirname "$0")" && pwd)/pad-bench.pl"
pad() { # name, command (pad-bench.pl is /pad.pl)
  local name=$1; shift
  if [ ! -f "$LARGE/$name.done" ]; then
    echo "deriving $name"
    docker run --rm -v "$LARGE:/large" -v "$PAD:/pad.pl:ro" "$IMAGE" sh -c "$*"
    touch "$LARGE/$name.done"
  fi
  pin "$name"
}
pad chr20_pad.fa "samtools faidx /large/GRCh38_full_analysis_set_plus_decoy_hla.fa chr20 | perl /pad.pl fa 10 > /large/chr20_pad.fa && samtools faidx /large/chr20_pad.fa"
pad chr20_2M.padded.bam "samtools view -h /large/chr20_2M.bam | perl /pad.pl sam 10 | samtools view -b --no-PG -o /large/chr20_2M.padded.bam -"
ls -la "$LARGE"
