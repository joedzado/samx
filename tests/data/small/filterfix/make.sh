#!/bin/sh
# Rebuild the fixtures for the filter= follow-up cases (stats SAM repairs, region iterators,
# markdup's stale tail) with the reference samtools image. Run on helium from the repo root:
# sh tests/data/small/filterfix/make.sh (then copy tests/data/small/filterfix/ back).
set -eu
cd "$(dirname "$0")"
T=$(mktemp -d "$PWD/.gen.XXXXXX")
python3 - "$T" <<'PY'
import sys
t = sys.argv[1]
H = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:1000\n@SQ\tSN:c2\tLN:1000\n"
ref = "".join("ACGT"[(i * 7 + i // 5) % 4] for i in range(1000))
with open(f"{t}/ref.fa", "w") as f:
    for n in ("c1", "c2"):
        f.write(f">{n}\n")
        for i in range(0, 1000, 60):
            f.write(ref[i:i + 60] + "\n")
def rec(name, pos, tags, flag=0, rname="c1", cigar="4M"):
    seq = ref[pos - 1:pos + 3] if pos > 0 else "ACGT"
    t = "".join("\t" + x for x in tags)
    return f"{name}\t{flag}\t{rname}\t{pos}\t60\t{cigar}\t*\t0\t0\t{seq}\tIIII{t}\n"
# Region iterators: records read from the chunk but not returned (before the region, and the
# one that ends it) are evaluated too (BAM); the CRAM decoder skips them.
files = {
    "arr": [rec("r1", 10, ["XB:B:c,1,2"]), rec("r2", 100, ["XB:i:1"]), rec("r3", 200, ["XB:B:c,1"]),
            rec("r4", 300, ["XB:i:1"])],
    "arr_pre": [rec("r1", 10, ["XB:B:c,1,2"]), rec("r2", 100, ["XB:i:1"]), rec("r3", 200, ["XB:i:2"]),
                rec("r4", 300, ["XB:i:1"])],
    "arr_post": [rec("r1", 10, ["XB:i:2"]), rec("r2", 100, ["XB:i:1"]), rec("r3", 200, ["XB:B:c,1"]),
                 rec("r4", 300, ["XB:i:1"])],
    # r3 (past the region) is rejected, so the iterator reads on to r4.
    "arr_skip": [rec("r1", 10, ["XB:i:2"]), rec("r2", 100, ["XB:i:1"]), rec("r3", 200, ["XB:i:5"]),
                 rec("r4", 300, ["XB:B:c,1"]), rec("r5", 400, ["XB:i:1"])],
    # Same, the next record on another reference.
    "arr_tid": [rec("r1", 10, ["XB:i:2"]), rec("r2", 100, ["XB:i:1"]), rec("r3", 200, ["XB:i:5"]),
                rec("r4", 30, ["XB:B:c,1"], rname="c2"), rec("r5", 400, ["XB:i:1"], rname="c2")],
}
for name, recs in files.items():
    with open(f"{t}/{name}.sam", "w") as f:
        f.write(H + "".join(recs))
# stats/flagstat/idxstats: lines htslib's sam_parse1 repairs with a warning (RNAME without a
# position, a mapped read without a CIGAR), so samx parses them with noodles.
with open(f"{t}/rep.sam", "w") as f:
    f.write("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:c1\tLN:1000\n")
    f.write(rec("p1", 0, ["XA:i:1"]))
    f.write(rec("p2", 10, ["XA:i:2"], cigar="*"))
    f.write(rec("p3", 20, ["XA:i:3"]))
    f.write(rec("p4", 30, ["XA:i:4"], flag=16, cigar="*"))
PY
ref() { docker run --rm --network=none -v "$T:/t" -v "$PWD:/o" -v "$PWD/../markdup:/m:ro" -w /t samx-reference:1.25 sh -c "$1"; }
ref '
  set -eu
  cp ref.fa rep.sam /o/ && samtools faidx /o/ref.fa
  for s in arr arr_pre arr_post arr_skip arr_tid; do
    cp $s.sam /o/
    samtools view -b --no-PG -o /o/$s.bam $s.sam && samtools index /o/$s.bam
    samtools view -C --no-PG -T ref.fa -o /o/$s.cram $s.sam && samtools index /o/$s.cram
    bgzip -c $s.sam > /o/$s.sam.gz && samtools index /o/$s.sam.gz
  done
  bgzip -c /m/dups.sam > /o/dups.sam.gz
  printf "c1\t99\t103\n" > /o/b.bed
  rm -rf /t/*
'
rm -rf "$T"
