"""Write the SAM sources for the `samx reheader` fixtures (make.sh converts them with the
reference samtools). Deterministic: a fixed LCG, no `random` module.

in.sam: ~1200 coordinate-sorted reads (several BGZF blocks once in BAM). Header sources:
hdr.sam (changed @CO/@RG lines, @HD last), hdr_small.sam (a short header, @SQ only),
hdr_big.sam (a header far larger than the original, for in-place CRAM failures),
hdr_nosq.sam (no @SQ lines), hdr_bad.sam (not a header)."""

import sys
from pathlib import Path

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)

state = 20261207


def rnd(n: int) -> int:
    global state
    state = (state * 6364136223846793005 + 1442695040888963407) % (1 << 64)
    return (state >> 33) % n


def rseq(n: int) -> str:
    return "".join("ACGT"[rnd(4)] for _ in range(n))


REFS = [("chr1", 12000), ("chr2", 6000)]
ref = {n: rseq(ln) for n, ln in REFS}
with open(out / "ref.fa", "w") as f:
    for n, _ in REFS:
        f.write(f">{n}\n")
        s = ref[n]
        for i in range(0, len(s), 60):
            f.write(s[i:i + 60] + "\n")

SQ = [f"@SQ\tSN:{n}\tLN:{ln}" for n, ln in REFS]
HEAD = ["@HD\tVN:1.6\tSO:coordinate", *SQ, "@RG\tID:rg1\tSM:s1",
        "@PG\tID:aligner\tPN:aligner\tVN:1", "@CO\toriginal header"]

reads = []
for rname, ln in REFS:
    pos = 1
    k = 0
    while pos < ln - 120:
        p = pos - 1
        s = ref[rname][p:p + 100]
        q = "".join(chr(33 + 10 + rnd(30)) for _ in range(100))
        reads.append("\t".join([f"{rname}_{k}", str([0, 16, 99, 147][k % 4]), rname, str(pos),
                                "60", "100M", "*", "0", "0", s, q, "RG:Z:rg1"]))
        k += 1
        pos += 1 + rnd(30)
reads.append("\t".join(["unmapped", "4", "*", "0", "0", "*", "*", "0", "0", rseq(50), "*"]))

(out / "in.sam").write_text("\n".join([*HEAD, *reads]) + "\n")
(out / "hdr.sam").write_text("\n".join(
    [*SQ, "@RG\tID:rg1\tSM:renamed\tLB:lib", "@CO\treplaced header", "@CO\tsecond comment",
     "@HD\tVN:1.6\tSO:coordinate"]) + "\n")
(out / "hdr_small.sam").write_text("\n".join(SQ) + "\n")
(out / "hdr_big.sam").write_text("\n".join(
    [*HEAD, *[f"@CO\tpadding line {i} " + rseq(120) for i in range(400)]]) + "\n")
(out / "hdr_nosq.sam").write_text("@HD\tVN:1.6\n@CO\tno references\n")
(out / "hdr_bad.sam").write_text("this is not a SAM header\n")
(out / "hdr_crlf.sam").write_bytes(("\r\n".join([*SQ, "@CO\tcrlf"]) + "\r\n").encode())
