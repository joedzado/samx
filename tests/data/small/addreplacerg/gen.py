"""Write the SAM sources for the `samx addreplacerg` fixtures (make.sh converts them with the
reference samtools). Deterministic: a fixed LCG, no `random` module.

reads.sam: coordinate-sorted reads with two read groups in the header; reads with RG tags for
either group, for a group the header lacks, with RG of a non-string type, and without RG.
norg.sam: the same reads with no @RG lines and no RG tags. nohd.sam: no @HD line (the header
text is rebuilt with @HD first only when htslib parses it)."""

import sys
from pathlib import Path

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)

state = 20261208


def rnd(n: int) -> int:
    global state
    state = (state * 6364136223846793005 + 1442695040888963407) % (1 << 64)
    return (state >> 33) % n


def rseq(n: int) -> str:
    return "".join("ACGT"[rnd(4)] for _ in range(n))


SQ = ["@SQ\tSN:chr1\tLN:5000", "@SQ\tSN:chr2\tLN:3000"]
RG = ["@RG\tID:grpA\tSM:sa\tLB:la\tPL:ILLUMINA", "@RG\tID:grpB\tSM:sb"]
PG = ["@PG\tID:bwa\tPN:bwa\tVN:0.7", "@CO\tcomment line"]

reads = []
k = 0
for rname, ln in [("chr1", 5000), ("chr2", 3000)]:
    pos = 1
    while pos < ln - 60:
        tag = [("RG:Z:grpA",), ("RG:Z:grpB",), (), ("RG:Z:missing",), ("XA:i:1", "RG:Z:grpA"),
               ("RG:i:5",), ("NM:i:0",)][k % 7]
        reads.append("\t".join([f"r{k:03d}", str([0, 16, 99, 147, 4][k % 5] if k % 5 != 4 else 0),
                                rname, str(pos), "60", "50M", "*", "0", "0", rseq(50),
                                "".join(chr(33 + 5 + rnd(35)) for _ in range(50)), *tag]))
        k += 1
        pos += 7 + rnd(60)
reads.append("\t".join(["unm", "4", "*", "0", "0", "*", "*", "0", "0", rseq(30), "*",
                        "RG:Z:grpB"]))

(out / "reads.sam").write_text("\n".join(["@HD\tVN:1.6\tSO:coordinate", *SQ, *RG, *PG, *reads])
                               + "\n")
plain = [r.split("\t")[:11] for r in reads]
(out / "norg.sam").write_text("\n".join(["@HD\tVN:1.6\tSO:coordinate", *SQ, *PG,
                                         *["\t".join(r) for r in plain]]) + "\n")
(out / "nohd.sam").write_text("\n".join([*SQ, *RG, "@HD\tVN:1.6\tSO:coordinate",
                                         *["\t".join(r) for r in plain[:20]]]) + "\n")
(out / "empty_rg.sam").write_text("\n".join(["@HD\tVN:1.6", *SQ, "@RG\tSM:noid",
                                             *["\t".join(r) for r in plain[:5]]]) + "\n")
# Two @RG lines with the same ID (htslib's ID hash holds the first; -w removes only that one).
(out / "dup_rg.sam").write_text("\n".join(["@HD\tVN:1.6", *SQ, "@RG\tID:grpA\tSM:first",
                                           "@RG\tID:grpA\tSM:second", "@RG\tID:grpB\tSM:b",
                                           *["\t".join(r) for r in plain[:5]]]) + "\n")
# @SQ AN alt names in the input header (chr2 is also c1 and c2), for -r lines that add @SQ lines
# whose SN or AN clash with them.
an_sq = [SQ[0], SQ[1] + "\tAN:c1,c2"]
(out / "an.sam").write_text("\n".join(["@HD\tVN:1.6\tSO:coordinate", *an_sq, *RG, *PG,
                                     *reads[:10]]) + "\n")
