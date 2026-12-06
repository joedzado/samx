"""Write the SAM sources for the `samx view -B / -z / -P` fixtures (make.sh converts them with
the reference samtools). Deterministic: a fixed LCG, no `random` module.

backs.sam: reads with backward (B) CIGAR operations of every shape bam_remove_B handles: one or
several B, over matches, insertions, deletions and soft clips, overlaps with matching and
mismatching bases, leading, trailing, zero-length and too-long B, unmapped reads, reads without
QUAL, and B inside CIGARs too long for BAM (kept in CG). (No read without SEQ: samtools reads past the record there and prints garbage.) (samx parses SAM with noodles, which has no B operator: the cases read backs.bam.)
pairs.sam: coordinate-sorted pairs on chr1/chr2 with mates inside and outside the test regions,
mates on the other reference, pairs with an unplaced unmapped mate, single-end reads and
secondary alignments; for -P (pairs.bam/.cram/.sam.gz, all indexed)."""

import sys
from pathlib import Path

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)

state = 20261209


def rnd(n: int) -> int:
    global state
    state = (state * 6364136223846793005 + 1442695040888963407) % (1 << 64)
    return (state >> 33) % n


def rseq(n: int) -> str:
    return "".join("ACGT"[rnd(4)] for _ in range(n))


def qual(n: int) -> str:
    return "".join(chr(33 + 2 + rnd(39)) for _ in range(n))


HD = "@HD\tVN:1.6\tSO:coordinate"
SQ = ["@SQ\tSN:chr1\tLN:20000", "@SQ\tSN:chr2\tLN:15000"]


def qlen(cig: str) -> int:
    import re
    return sum(int(n) for n, op in re.findall(r"(\d+)([MIS=X])", cig))


def rec(name, flag, rname, pos, mapq, cig, sq=None, ql=None, tags=(), rnext="*", pnext=0,
        tlen=0):
    if sq is None:
        sq = rseq(qlen(cig)) if cig != "*" else rseq(20)
    if ql is None:
        ql = qual(len(sq)) if sq != "*" else "*"
    return "\t".join([name, str(flag), rname, str(pos), str(mapq), cig, rnext, str(pnext),
                      str(tlen), sq, ql, *tags])


# --- backs.sam -----------------------------------------------------------------------------
B = [
    ("b_simple", "4M2B3M"),
    ("b_long", "20M5B15M"),
    ("b_two", "10M2B10M3B10M"),
    ("b_ins", "5M3I2B6M"),
    ("b_ins_all", "5M3I4B6M"),
    ("b_del", "6M3D2B5M"),
    ("b_clip", "4S8M3B6M2S"),
    ("b_hard", "3H8M3B6M"),
    ("b_zero", "5M0B5M"),
    ("b_lead", "2B8M"),
    ("b_trail", "8M2B"),
    ("b_toolong", "3M5B6M"),
    ("b_exact", "4M4B6M"),
    ("b_merge", "5M2B2M3I"),
    ("b_eqx", "4=2X3B5="),
    ("b_pad", "4M1P2B4M"),
    ("b_skip", "6M100N2B6M"),
    ("b_none", "12M"),
]
backs = []
pos = 100
for i, (name, cig) in enumerate(B):
    flag = [0, 16][i % 2]
    backs.append(rec(name, flag, "chr1", pos, 60, cig, tags=("XB:i:%d" % i,)))
    pos += 30
# Overlaps with known bases: same bases (quality max) and different bases (better one wins).
backs.append(rec("b_same", 0, "chr1", pos, 60, "4M2B4M", sq="ACGTGTCA", ql="#+5?I5+#"))
backs.append(rec("b_diff", 0, "chr1", pos + 10, 60, "4M2B4M", sq="ACGTCATT", ql="#+5?I5+#"))
backs.append(rec("b_diff2", 0, "chr1", pos + 20, 60, "4M2B4M", sq="ACGTCATT", ql="#+I?55+#"))
backs.append(rec("b_noqual", 0, "chr1", pos + 30, 60, "6M3B5M", ql="*"))
backs.append(rec("b_unmapped", 4, "chr1", pos + 50, 0, "6M3B5M"))
backs.append(rec("b_odd", 0, "chr1", pos + 60, 60, "5M2B4M"))
backs.append(rec("u0", 4, "*", 0, 0, "*"))
# Long CIGARs (over 65535 operations, so BAM keeps them in a CG tag): B folded inside the long
# CIGAR, staying long ("lb_long") or dropping to 65535 operations ("lb_short").
# Fixed bases and qualities: drawing them from the LCG would change pairs.sam below.
for name, p, cig in [("lb_long", pos + 70, "1M1I" * 33000 + "3B10M"),
                     ("lb_short", pos + 80, "1M1D" * 32768 + "1B5M")]:
    n = qlen(cig)
    backs.append(rec(name, 0, "chr1", p, 60, cig, sq=("ACGTTGCA" * n)[:n],
                     ql=("".join(chr(33 + 2 + i % 39) for i in range(n)))))
backs.sort(key=lambda l: (0 if l.split("\t")[2] == "chr1" else 9, int(l.split("\t")[3])))
(out / "backs.sam").write_text("\n".join([HD, *SQ, *backs]) + "\n")

# --- pairs.sam -----------------------------------------------------------------------------
recs = []
n = 0


def pair(r1, p1, r2, p2, f1=0, f2=0, unmapped_mate=False):
    global n
    name = f"p{n:03d}"
    n += 1
    if unmapped_mate:
        # Mate unmapped and unplaced: RNEXT '*', so the mapped read's mtid is -1.
        recs.append(rec(name, 1 | 8 | 64 | f1, r1, p1, 60, "50M"))
        recs.append(rec(name, 1 | 4 | 128, "*", 0, 0, "*", sq=rseq(50)))
        return
    rn1 = "=" if r1 == r2 else r2
    rn2 = "=" if r1 == r2 else r1
    tl = (p2 + 50 - p1) if r1 == r2 else 0
    recs.append(rec(name, 1 | 2 | 32 | 64 | f1, r1, p1, [60, 30, 5][n % 3], "50M", rnext=rn1,
                    pnext=p2, tlen=tl, tags=("RG:Z:g1", "XN:i:%d" % n)))
    recs.append(rec(name, 1 | 2 | 16 | 128 | f2, r2, p2, 60, "50M", rnext=rn2, pnext=p1,
                    tlen=-tl, tags=("RG:Z:g1",)))


for k in range(60):
    p1 = 100 + k * 150
    kind = k % 6
    if kind == 0:
        pair("chr1", p1, "chr1", p1 + 200)          # close mate
    elif kind == 1:
        pair("chr1", p1, "chr1", p1 + 6000 + k)     # far mate
    elif kind == 2:
        pair("chr1", p1, "chr2", 500 + k * 100)     # mate on chr2
    elif kind == 3:
        pair("chr1", p1, "*", 0, unmapped_mate=True)
    elif kind == 4:
        pair("chr2", 200 + k * 120, "chr1", p1)     # chr2 read, chr1 mate
    else:
        pair("chr1", p1, "chr1", p1 + 40, f1=256 if k % 12 == 5 else 0)
for k in range(15):
    recs.append(rec(f"s{k:02d}", [0, 16][k % 2], "chr1", 300 + k * 500, 60, "50M"))
# A mapped read whose mate is placed but unmapped.
recs.append(rec("pm", 1 | 8 | 64, "chr1", 4000, 60, "50M", rnext="=", pnext=4000))
recs.append(rec("pm", 1 | 4 | 128, "chr1", 4000, 0, "*", rnext="=", pnext=4000, sq=rseq(50)))

order = {"chr1": 0, "chr2": 1, "*": 9}
recs.sort(key=lambda l: (order[l.split("\t")[2]], int(l.split("\t")[3])))
(out / "pairs.sam").write_text("\n".join(
    [HD, *SQ, "@RG\tID:g1\tSM:s", *recs]) + "\n")
(out / "regions.bed").write_text("chr1\t1000\t2000\nchr1\t5000\t5600\nchr2\t0\t3000\n")
(out / "far.bed").write_text("chr1\t8000\t9000\nchr2\t9000\t15000\n")
