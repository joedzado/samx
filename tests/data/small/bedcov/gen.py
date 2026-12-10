"""Write the SAM/FASTA/BED sources for the `samx bedcov` fixtures (make.sh converts them with the
reference samtools). Deterministic: a fixed LCG, no `random` module."""

import gzip
import re
import sys
from pathlib import Path

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)

state = 20261205


def rnd(n: int) -> int:
    global state
    state = (state * 6364136223846793005 + 1442695040888963407) % (1 << 64)
    return (state >> 33) % n


def pick(xs):
    return xs[rnd(len(xs))]


def seq(n: int) -> str:
    return "".join("ACGT"[rnd(4)] for _ in range(n))


def qual(n: int) -> str:
    return "".join(chr(33 + 2 + rnd(39)) for _ in range(n))


def qlen(cigar: str) -> int:
    return sum(int(c[:-1]) for c in re.findall(r"\d+[MIS=X]", cigar))


REFS = [("chr1", 2000, ""), ("chr2", 1500, "\tAN:ch2,2"), ("chr3", 600, "")]


def header(refs):
    h = ["@HD\tVN:1.6\tSO:coordinate"]
    h += [f"@SQ\tSN:{n}\tLN:{ln}{extra}" for n, ln, extra in refs]
    return h


def cigar_for(L: int) -> str:
    a = 5 + rnd(max(1, L - 15))
    shapes = [
        lambda: f"{L}M",
        lambda: f"{L}M",
        lambda: f"{a}S{L - a}M",
        lambda: f"{a}M{1 + rnd(12)}D{L - a}M",
        lambda: f"{a}M{20 + rnd(200)}N{L - a}M",
        lambda: f"{a}M3I{L - a - 3}M",
        lambda: f"{1 + rnd(9)}H{L}M",
        lambda: f"{L - a}M{a}S",
    ]
    return pick(shapes)()


FLAGS = [0, 0, 16, 99, 147, 83, 163, 0x400, 0x100, 0x200, 0x800, 0x10 | 0x400, 4]
MAPQ = [0, 5, 20, 30, 60, 60]


def reads(refs, n_per_ref, tag, deep=None):
    recs = []
    for t, (name, ln, _) in enumerate(refs):
        for i in range(n_per_ref.get(name, 0)):
            L = 30 + rnd(40)
            cig = cigar_for(L)
            pos = 1 + rnd(ln - 60)
            flag = pick(FLAGS)
            mapq = pick(MAPQ)
            if flag & 4:
                cig = "*"
                mapq = 0
            recs.append((t, pos, f"{tag}{t}_{i}", flag, name, mapq, cig, L))
    if deep:
        name, pos, n = deep
        t = [r[0] for r in refs].index(name)
        for i in range(n):
            recs.append((t, pos, f"{tag}deep{i}", pick([0, 16]), name, 60, "40M", 40))
    recs.sort(key=lambda r: (r[0], r[1]))
    lines = []
    for t, pos, qn, flag, name, mapq, cig, L in recs:
        lines.append("\t".join([qn, str(flag), name, str(pos), str(mapq), cig, "*", "0", "0",
                                seq(L), qual(L)]))
    return lines


def write(name, lines):
    (out / name).write_text("".join(f"{x}\n" for x in lines))


fa = []
for n, ln, _ in REFS:
    s = seq(ln)
    fa.append(f">{n}")
    fa += [s[i:i + 60] for i in range(0, ln, 60)]
write("ref.fa", fa)

write("a.sam", header(REFS) + reads(REFS, {"chr1": 300, "chr2": 120}, "a", deep=("chr1", 1001, 300)))
write("b.sam", header(REFS) + reads(REFS, {"chr1": 150, "chr2": 200}, "b"))
# References in another order: bedcov uses the first input's reference ids for all inputs.
C_REFS = [REFS[1], REFS[0], REFS[2]]
write("c.sam", header(C_REFS) + reads(C_REFS, {"chr2": 80, "chr1": 80}, "c"))

write("regions.bed", [
    "chr1\t0\t2000",
    "chr1\t100\t200\tr1\t0\t+",
    "chr1\t990\t1060",
    "chr1\t500\t500",
    "chr2\t0\t1500\twhole",
    "chr2 10 400",
    "chr2\t\t20\t\t300",
    "chr3\t0\t600",
    "chr1\t1500\t9999",
    "ch2\t100\t300",
    "2\t100\t300",
    "chr1\t-50\t100",
    "chr2\t+5\t+90",
    "chr1\t1000\t1001",
])
(out / "regions.bed.gz").write_bytes(gzip.compress((out / "regions.bed").read_bytes(), mtime=0))
(out / "comments.bed").write_bytes(
    b"# a comment\n"
    b"track name=x\n"
    b"browser position chr1:1-100\n"
    b"\n"
    b"chr1\t10\t300\r\n"
    b"trackchr\t1\t2\n"
    b"#chrom\tchromStart\tchromEnd\n"
    b"\r\n"
    b"chr2\t50\t80\tcrlf\r\n"
    b"chr1\t300\t900"
)
write("hdr.bed", ["#chrom\tchromStart\tchromEnd\tname", "chr1\t10\t300\tx", "chr2\t0\t200\ty"])
write("hdr_late.bed", ["chr1\t10\t300\tx", "#chrom\tchromStart\tchromEnd\tname", "chr2\t0\t200\ty"])
write("hdr_space.bed", ["#chrom start end", "chr1 10 300"])
write("wide.bed", ["\t".join(["chr1", "100", "400"] + [str(i) for i in range(4, 15)])])
write("bad.bed", [
    "chrX\t1\t10",
    "chr1\t50\t10",
    "chr1\t10",
    "chr1",
    "chr1\tabc\t10",
    "chr1\t10x\t20",
    "chr1\t10\t20",
    " chr1\t10\t20",
])
(out / "zero_byte.bed").write_bytes(b"chr1\t10\t200\x00junk\nchr1\t5\t50\nchr2\t1\t100\x00\n")
(out / "zero_line.bed").write_bytes(b"chr1\t5\t50\n\x00\nchr2\t1\t100\n")
write("huge.bed", [
    "chr1\t0\t99999999999999999999",
    "chr1\t-99999999999999999999\t10",
    "chr2\t1400\t2147483647",
])
write("many.bed", [f"{n}\t{s}\t{s + 50}" for n, ln, _ in REFS for s in range(0, ln, 50)])
write("empty.bed", [])
# Ends below 0 (beg <= end < 0): htslib makes no iterator, and bedcov's sam_read1 goes on from
# where the last query left the file (BAM, BGZF SAM; CRAM reads nothing).
write("neg_first.bed", ["chr1\t-10\t-5"])
write("neg_mid.bed", ["chr1\t100\t200", "chr1\t-10\t-5", "chr2\t-3\t-1"])
write("neg_mix.bed", ["chr1\t-10\t-5", "chr1\t100\t200", "chr2\t-3\t-1", "chr3\t0\t50", "chr3\t-5\t-1"])
write("neg_back.bed", ["chr2\t10\t20", "chr1\t-10\t-5"])
write("neg_twice.bed", ["chr1\t-10\t-5", "chr1\t-10\t-5"])
write("neg_chr3.bed", ["chr3\t-10\t-5"])
write("neg_after.bed", ["chr2\t1400\t1500", "chr1\t-10\t-5"])
write("neg_edge.bed", ["chr1\t-1\t-1", "chr1\t-5\t0", "chr1\t-5\t3"])

# Benchmark regions (tests/bench/bedcov.toml) on GRCh38 chr20, where the large inputs are.
write("chr20_win1k.bed", [f"chr20\t{s}\t{s + 1000}" for s in range(30000000, 31000000, 1000)])
write("chr20_win100.bed", [f"chr20\t{s}\t{s + 100}\tw{s}" for s in range(30000000, 30200000, 100)])
write("chr20_big.bed", [f"chr20\t{s}\t{s + 200000}" for s in range(30000000, 31000000, 200000)])
