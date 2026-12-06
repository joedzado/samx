"""Write the SAM/FASTA sources for the `samx calmd` fixtures (make.sh converts them with the
reference samtools). Deterministic: a fixed LCG, no `random` module.

reads.sam: coordinate-sorted reads drawn from ref.fa with mismatches, Ns, lowercase reference
stretches, every CIGAR operator, correct / stale / wrongly typed MD and NM tags, BQ/ZQ tags,
reads without SEQ or QUAL, unmapped reads (placed and unplaced) and reads on chr3, which the
header has but ref.fa lacks. unsorted.sam: the same reads shuffled (calmd then caches the
references). long.sam: one read with a CIGAR over 65535 operations (CG tag in BAM)."""

import re
import sys
from pathlib import Path

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)

state = 20261206


def rnd(n: int) -> int:
    global state
    state = (state * 6364136223846793005 + 1442695040888963407) % (1 << 64)
    return (state >> 33) % n


def rseq(n: int) -> str:
    return "".join("ACGT"[rnd(4)] for _ in range(n))


def qual(n: int, lo: int = 2, span: int = 39) -> str:
    return "".join(chr(33 + lo + rnd(span)) for _ in range(n))


REFS = [("chr1", 1200), ("chr2", 700), ("chrL", 70000)]
ref = {n: rseq(ln) for n, ln in REFS}
# Lowercase (soft-masked) and N stretches on chr1, IUPAC codes on chr2.
r1 = list(ref["chr1"])
for i in range(300, 340):
    r1[i] = r1[i].lower()
for i in range(500, 512):
    r1[i] = "N"
ref["chr1"] = "".join(r1)
r2 = list(ref["chr2"])
for i, c in zip(range(200, 206), "RYKMSW"):
    r2[i] = c
ref["chr2"] = "".join(r2)
with open(out / "ref.fa", "w") as f:
    for n, _ in REFS:
        s = ref[n]
        f.write(f">{n}\n")
        for i in range(0, len(s), 60):
            f.write(s[i:i + 60] + "\n")
    # A sequence the header does not mention.
    f.write(">chrX\n" + rseq(100) + "\n")

HD = "@HD\tVN:1.6\tSO:coordinate"
SQ = [f"@SQ\tSN:{n}\tLN:{ln}" for n, ln in REFS] + ["@SQ\tSN:chr3\tLN:500"]
RG = ["@RG\tID:rg1\tSM:s1\tLB:l1", "@PG\tID:bwa\tPN:bwa\tVN:0.7"]

MUT = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}


def read_from(rname: str, pos: int, cigar: str, mism: float = 0.03) -> str:
    """The read bases a CIGAR implies at 1-based `pos`, with some mismatches and Ns."""
    s = ref.get(rname, "A" * 2000)
    p = pos - 1
    bases = []
    for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
        n = int(n)
        if op in "M=X":
            for k in range(n):
                b = s[p + k].upper() if p + k < len(s) else "A"
                if b not in "ACGT":
                    b = "ACGT"[rnd(4)]
                if op == "X" or (op == "M" and rnd(1000) < mism * 1000):
                    b = MUT[b][rnd(3)]
                if rnd(200) == 0:
                    b = "N"
                bases.append(b)
            p += n
        elif op in "IS":
            bases.append(rseq(n))
        elif op in "DN":
            p += n
    return "".join(bases)


def rec(name, flag, rname, pos, mapq, cigar, sq=None, ql=None, tags=(), rnext="*", pnext=0,
        tlen=0):
    if sq is None:
        sq = read_from(rname, pos, cigar) if cigar != "*" else rseq(40)
    if ql is None:
        ql = qual(len(sq)) if sq != "*" else "*"
    return "\t".join([name, str(flag), rname, str(pos), str(mapq), cigar, rnext, str(pnext),
                      str(tlen), sq, ql, *tags])


CIGARS = ["50M", "20M2I28M", "25M3D25M", "10S40M", "40M10S", "5H45M", "30M100N20M",
          "15M1P2I33M", "20=1X29=", "10M1D1I39M", "2S10M2D10M2I10M5S", "48M2H", "50M",
          "12M4I12M4D22M", "35M15S"]
TAGSETS = [
    (),
    ("RG:Z:rg1",),
    ("NM:i:0", "MD:Z:50"),  # usually stale
    ("MD:Z:0A0", "NM:i:99", "RG:Z:rg1"),
    ("NM:Z:3",),  # NM of the wrong type
    ("MD:i:7",),  # MD of the wrong type
    ("XA:Z:alt", "NM:i:1", "AS:i:40", "RG:Z:rg1"),
    ("BQ:Z:@@@@",),
]

reads = []
k = 0
for rname, ln in [("chr1", 1200), ("chr2", 700)]:
    pos = 1
    while pos < ln - 80:
        cig = CIGARS[k % len(CIGARS)]
        tags = TAGSETS[k % len(TAGSETS)]
        flag = [0, 16, 99, 147, 256, 2048, 1024][k % 7]
        reads.append(rec(f"r{k:03d}", flag, rname, pos, [60, 0, 37, 255, 20][k % 5], cig,
                         tags=tags))
        k += 1
        pos += 13 + rnd(40)

# Specific shapes.
s50 = read_from("chr1", 301, "50M")
reads.append(rec("lower", 0, "chr1", 301, 60, "50M", sq=s50))  # over the lowercase stretch
reads.append(rec("lowerMD", 0, "chr1", 301, 60, "50M", sq=s50, tags=("MD:Z:50", "NM:i:0")))
reads.append(rec("nstretch", 0, "chr1", 490, 60, "40M"))
reads.append(rec("iupac", 0, "chr2", 190, 60, "30M"))
reads.append(rec("eqbases", 0, "chr1", 100, 60, "20M",
                 sq="=" * 10 + read_from("chr1", 110, "10M")))
reads.append(rec("noseq", 0, "chr1", 150, 60, "30M", sq="*", ql="*"))
reads.append(rec("noseq2", 256, "chr1", 151, 60, "30M", sq="*", ql="*", tags=("MD:Z:30",)))
reads.append(rec("noqual", 0, "chr1", 160, 60, "30M", ql="*"))
reads.append(rec("pastend", 0, "chr2", 680, 60, "40M"))
reads.append(rec("allmism", 0, "chr2", 400, 60, "20X"))
reads.append(rec("highq", 0, "chr1", 700, 60, "10M1I10M2D30M",
                 ql="I" * 51, tags=("ZQ:Z:" + "@" * 51,)))
reads.append(rec("bqok", 0, "chr1", 720, 60, "30M", ql="5" * 30, tags=("BQ:Z:" + "@" * 30,)))
reads.append(rec("unmapped_placed", 4, "chr1", 800, 0, "*", sq=rseq(30)))
reads.append(rec("unmapped_cig", 4, "chr1", 810, 0, "30M"))
reads.append(rec("nocigar", 0, "chr1", 820, 0, "*", sq=rseq(30)))
# Reads on chr3 (no reference sequence).
for j in range(3):
    reads.append(rec(f"c3_{j}", 0, "chr3", 10 + 50 * j, 60, "40M", sq=rseq(40)))
# Unplaced unmapped.
for j in range(3):
    reads.append(rec(f"u{j}", 4, "*", 0, 0, "*", sq=rseq(30)))

order = {"chr1": 0, "chr2": 1, "chrL": 2, "chr3": 3, "*": 9}


def key(line: str):
    f = line.split("\t")
    return (order[f[2]], int(f[3]))


reads.sort(key=key)
(out / "reads.sam").write_text("\n".join([HD, *SQ, *RG, *reads]) + "\n")
(out / "noheader.sam").write_text("\n".join(r for r in reads if "\tchr" not in r) + "\n")

shuffled = list(reads)
for i in range(len(shuffled) - 1, 0, -1):
    j = rnd(i + 1)
    shuffled[i], shuffled[j] = shuffled[j], shuffled[i]
(out / "unsorted.sam").write_text(
    "\n".join(["@HD\tVN:1.6\tSO:unsorted", *SQ, *RG, *shuffled]) + "\n")

# BAQ shapes: indels next to mismatches, high base qualities, paired reads.
baq = []
for j in range(40):
    p = 30 + j * 25
    cig = ["30M2I30M", "25M3D35M", "60M", "10S50M", "20M1D20M1I19M"][j % 5]
    sq = read_from("chr1", p, cig, mism=0.08)
    baq.append(rec(f"b{j:02d}", [0, 16, 99, 147][j % 4], "chr1", p, [60, 30, 10][j % 3], cig,
                   sq=sq, ql=qual(len(sq), 20, 21)))
(out / "baq.sam").write_text("\n".join([HD, *SQ, *RG, *baq]) + "\n")

# A CIGAR of 70000 operations: 1M1I repeated over chrL.
n = 35000
cig = "1M1I" * n
s = []
for i in range(n):
    s.append(ref["chrL"][100 + i].upper())
    s.append("ACGT"[rnd(4)])
sq = "".join(s)
lines = [HD, *SQ, rec("long", 0, "chrL", 101, 60, cig, sq=sq, ql=qual(len(sq))),
         rec("short", 0, "chrL", 200, 60, "50M")]
(out / "long.sam").write_text("\n".join(lines) + "\n")

# 66000 one-base M operations (BAQ over a long CIGAR without the cost of 35000 indels).
n = 66000
sq = read_from("chrL", 1001, f"{n}M", mism=0.01)
lines = [HD, *SQ, rec("longm", 0, "chrL", 1001, 60, "1M" * n, sq=sq, ql=qual(n, 20, 21))]
(out / "longm.sam").write_text("\n".join(lines) + "\n")
