#!/bin/sh
# Rebuild the `samx reheader` M5 fixtures (CRAM output fills in @SQ M5 from the UR FASTA). Run on
# helium from the repo root, then copy tests/data/small/reheader/m5/ back:
#   sh tests/data/small/reheader/m5/make.sh
# The headers name their FASTA by a relative UR: each case copies the FASTA into its directory.
set -eu
cd "$(dirname "$0")"
rm -f ./*.fa ./*.fai ./*.gz ./*.gzi ./*.sam
python3 - <<'PY'
# Bases with odd characters: htslib uppercases a multi-line FASTA by clearing bit 0x20 (so `*`
# and `-` change too) but a one-line sequence with toupper.
s = "acgtNNacgt*-.xyzACGT" * 7
multi = "\n".join(s[i:i + 50] for i in range(0, len(s), 50))
open("odd.fa", "w").write(f">chr1\n{multi}\n>chr2\n{s}\n")
open("oddbg.fa", "w").write(f">chr1\n{multi}\n>chr2\n{s}\n")
open("nofai.fa", "w").write(">chr1\nACGTacgtNN\n")
SQ1, SQ2 = "@SQ\tSN:chr1\tLN:12000", "@SQ\tSN:chr2\tLN:6000"
H = {
    # chr2 has no UR: its sequence comes from the .fai chr1's UR loaded.
    "ur": [f"{SQ1}\tUR:ref.fa", SQ2],
    # The first reference that cannot be found ends the step.
    "ur_missing": [f"{SQ1}\tUR:missing.fa", f"{SQ2}\tUR:ref.fa"],
    "ur_stop": [f"{SQ1}\tUR:ref.fa", SQ2, "@SQ\tSN:chr3\tLN:100"],
    "ur_m5_kept": [f"{SQ1}\tM5:abc", f"{SQ2}\tUR:file:ref.fa\tAS:x"],
    "ur_remote": [f"{SQ1}\tUR:http://example.org/ref.fa", f"{SQ2}\tUR:ref.fa"],
    "ur_odd": [f"{SQ1}\tUR:odd.fa", SQ2],
    # No nofai.fa.fai: htslib builds it.
    "ur_nofai": [f"{SQ1}\tUR:nofai.fa", f"{SQ2}\tUR:ref.fa"],
    "ur_fai_name": [f"{SQ1}\tUR:ref.fa.fai", SQ2],
    "ur_idx": [f"{SQ1}\tUR:ref.fa##idx##ref.fa.fai", SQ2],
    "ur_bgzf": [f"{SQ1}\tUR:oddbg.fa.gz", SQ2],
    # chr1 was already loaded from ref.fa (chr2's UR): its own UR is not read.
    "ur_first_wins": [f"{SQ2}\tUR:ref.fa", "@SQ\tSN:chr1\tLN:5\tUR:odd.fa"],
    "ur_keep_loaded": [f"{SQ1}\tUR:ref.fa", f"{SQ2}\tUR:odd.fa"],
    # Bench only (tests/bench/reheader.toml): UR is the GRCh38 FASTA in the perf container.
    "hdr_grch38_ur": ["@HD\tVN:1.6\tSO:coordinate", *[
        f"@SQ\tSN:{n}\tLN:{ln}\tUR:/large/GRCh38_full_analysis_set_plus_decoy_hla.fa"
        for n, ln in [("chr20", 64444167), ("chr21", 46709983), ("chr22", 50818468)]],
        "@CO\tbench: M5 from a large UR FASTA (in the perf container)"],
    "ur_full": ["@HD\tVN:1.6\tSO:coordinate", f"{SQ1}\tUR:ref.fa\tAS:t", f"{SQ2}\tUR:ref.fa",
                "@RG\tID:rg1\tSM:s1", "@CO\tM5 from UR"],
}
for k, v in H.items():
    open(f"{k}.sam", "w").write("\n".join(v) + "\n")
# A UR that is not UTF-8 names that file, whose bytes samtools opens as they are; the case copies
# ref.fa to the name its lossy UTF-8 reading would give ("�.fa"), which must not be used.
open("ur_nonutf8.sam", "wb").write(f"{SQ1}\tUR:\xff.fa\n{SQ2}\tUR:ref.fa\n".encode("latin-1"))
PY
docker run --rm --network=none -v "$PWD:/o" samx-reference:1.25 sh -c '
  set -eu
  cd /o
  samtools faidx odd.fa
  bgzip -f oddbg.fa
  samtools faidx oddbg.fa.gz
'
ls -l .
