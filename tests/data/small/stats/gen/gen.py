"""Write the SAM/FASTA/target sources for the `samx stats` fixtures (make.sh converts them with
the reference samtools). Deterministic: a fixed LCG, no `random` module.

rich.sam    coordinate-sorted paired data over three references: every SN counter, every
            section (FFQ/LFQ/MPC/GCF/GCL/GCC/GCT/FBC/LBC/IS/RL/FRL/LRL/MAPQ/ID/IC/COV/GCD),
            barcodes (BC/QT with a hyphen, RX/QX, CR/CY, OX/BZ), read groups sharing a sample,
            insertions/deletions (some over 300 bases), clips, skips, =/X, N and IUPAC bases,
            '*' qualities, reads longer than 300 bases (buffer growth), overlapping mates,
            duplicates, QC failures, secondary and supplementary alignments, unmapped reads.
unsorted.sam  the same records, not sorted (no COV/GCD, `-t` refuses it).
split.sam   -S input: the first record is the longest (samtools' split hash depends on the
            reused record buffer; see stats/split.rs), several tag values, one H tag.
"""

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


REFS = [("chrA", 20000), ("chrB", 8000), ("chrC", 3000)]
ref = {}
for name, ln in REFS:
    # GC content varies along the reference (GC-depth bins differ), with a run of Ns.
    s = []
    for i in range(ln):
        gc = 20 + (i // 1000) * 7 % 60
        if 5000 <= i < 5040:
            s.append("N")
        else:
            s.append(pick("GC") if rnd(100) < gc else pick("AT"))
    ref[name] = "".join(s)

with open(out / "rich.fa", "w") as f:
    for name, _ in REFS:
        f.write(f">{name} test\n")
        r = ref[name]
        for i in range(0, len(r), 70):
            f.write(r[i : i + 70] + "\n")

COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}


def qual(n: int) -> str:
    # Mostly high, a tail of low qualities near the 3' end (BWA trimming has work to do).
    q = []
    for i in range(n):
        if i > n - 8 and rnd(3) == 0:
            q.append(chr(33 + 2 + rnd(5)))
        else:
            q.append(chr(33 + 10 + rnd(31)))
    return "".join(q)


def qlen(cigar: str) -> int:
    return sum(int(c[:-1]) for c in re.findall(r"\d+[MIS=X]", cigar))


def rlen(cigar: str) -> int:
    return sum(int(c[:-1]) for c in re.findall(r"\d+[MDN=X]", cigar))


def make_cigar(n: int) -> str:
    k = rnd(40)
    if k == 0 and n > 40:
        return f"5S{n - 15}M2I8M"
    if k == 1 and n > 30:
        return f"{n // 2}M3D{n - n // 2}M"
    if k == 2 and n > 30:
        return f"{n // 2}M200N{n - n // 2}M"
    if k == 3 and n > 30:
        return f"10H{n - 4}M4S"
    if k == 4 and n > 20:
        return f"{n - 10}={1}X{9}="
    if k == 5 and n > 60:
        return f"20M{n - 40}I20M"  # long insertion (over 300 bases for long reads)
    if k == 6 and n > 60:
        return f"30M350D{n - 30}M"  # deletion over 300 bases
    if k == 7 and n > 40:
        return f"2P{n // 3}M1I1D{n - n // 3 - 1}M"
    return f"{n}M"


def bases(chrom: str, pos0: int, cigar: str) -> str:
    """A read sequence from the reference with a few mismatches and NM."""
    r = ref[chrom]
    s = []
    p = pos0
    nm = 0
    for ln, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
        ln = int(ln)
        if op in "M=":
            for i in range(ln):
                b = r[p + i] if p + i < len(r) else "A"
                if op == "M" and rnd(60) == 0:
                    b = pick("ACGT")
                    nm += 1
                s.append(b)
            p += ln
        elif op == "X":
            for i in range(ln):
                b = r[p + i] if p + i < len(r) else "A"
                s.append({"A": "C", "C": "G", "G": "T", "T": "A"}.get(b, "A"))
                nm += 1
            p += ln
        elif op in "IS":
            s.append("".join(pick("ACGTN") for _ in range(ln)))
            if op == "I":
                nm += ln
        elif op in "DN":
            if op == "D":
                nm += ln
            p += ln
    seq = "".join(s)
    if rnd(25) == 0 and len(seq) > 10:
        i = rnd(len(seq))
        seq = seq[:i] + pick("NRYKM") + seq[i + 1 :]
    return seq, nm


RGS = ["grpA", "grpB", "grpC"]
recs = []
n = 0


def tags(extra):
    t = [f"RG:Z:{pick(RGS)}"]
    k = rnd(6)
    if k == 0:
        bc = "".join(pick("ACGTN") for _ in range(8))
        t += [f"BC:Z:{bc[:4]}-{bc[4:]}", f"QT:Z:{qual(4)} {qual(4)}"]
    elif k == 1:
        t += ["RX:Z:" + "".join(pick("ACGT") for _ in range(6)), "QX:Z:" + qual(6)]
    elif k == 2:
        t += ["CR:Z:" + "".join(pick("ACGT") for _ in range(10)), "CY:Z:" + qual(10)]
    elif k == 3:
        t += ["OX:Z:" + "".join(pick("ACGT") for _ in range(5))]
    return t + extra


def add(qname, flag, chrom, pos0, mapq, cigar, rnext, pnext0, tlen, seq, qualstr, t):
    recs.append(
        (
            chrom if chrom != "*" else "~",
            pos0,
            "\t".join(
                [
                    qname,
                    str(flag),
                    chrom,
                    str(pos0 + 1 if pos0 >= 0 else 0),
                    str(mapq),
                    cigar,
                    rnext,
                    str(pnext0 + 1 if pnext0 >= 0 else 0),
                    str(tlen),
                    seq,
                    qualstr,
                ]
                + t
            ),
        )
    )


for chrom, ln in REFS:
    npairs = {"chrA": 420, "chrB": 200, "chrC": 80}[chrom]
    for _ in range(npairs):
        n += 1
        qn = f"p{n:05d}"
        rl = pick([50, 75, 100, 100, 100, 150, 150, 151]) if rnd(60) else pick([320, 450, 1200])
        frag = rl + rnd(400) - 100
        p1 = rnd(ln - max(frag, rl) - 400)
        p2 = max(p1 + frag - rl, 0)
        if rnd(30) == 0:
            p2 = p1  # same start
        c1, c2 = make_cigar(rl), make_cigar(rl)
        s1, nm1 = bases(chrom, p1, c1)
        s2, nm2 = bases(chrom, p2, c2)
        e1 = p1 + rlen(c1)
        e2 = p2 + rlen(c2)
        tl = max(e1, e2) - min(p1, p2)
        orient = rnd(10)
        f1, f2 = 0x1 | 0x2 | 0x40 | 0x20, 0x1 | 0x2 | 0x80 | 0x10
        if orient == 0:  # outward
            f1, f2 = 0x1 | 0x40 | 0x10, 0x1 | 0x80 | 0x20
        elif orient == 1:  # same strand
            f1, f2 = 0x1 | 0x40, 0x1 | 0x80
        extra = 0
        k = rnd(40)
        if k == 0:
            extra = 0x400
        elif k == 1:
            extra = 0x200
        mq1 = pick([60, 60, 60, 0, 37, 255]) if rnd(10) else 0
        mq2 = pick([60, 60, 23, 0])
        q1 = qual(len(s1)) if rnd(50) else "*"
        q2 = qual(len(s2))
        if rnd(20) == 0:
            s1 = s1.lower()
        if rnd(40) == 0:  # mate unmapped, placed at the mate's position
            add(qn, f1 | extra | 0x8, chrom, p1, mq1, c1, "=", p1, 0, s1, q1, tags([f"NM:i:{nm1}"]))
            add(qn, (f2 | 0x4 | extra) & ~0x2 & ~0x10, chrom, p1, 0, "*", "=", p1, 0, s2, q2, tags([]))
            continue
        if rnd(50) == 0 and chrom != "chrC":  # mate on another reference
            other, oln = REFS[2]
            po = rnd(oln - rl)
            co = f"{rl}M"
            so, nmo = bases(other, po, co)
            add(qn, (f1 | extra) & ~0x2, chrom, p1, mq1, c1, other, po, 0, s1, q1, tags([f"NM:i:{nm1}"]))
            recs.append(
                (
                    other,
                    po,
                    "\t".join(
                        [qn, str((f2 | extra) & ~0x2), other, str(po + 1), "60", co, chrom, str(p1 + 1), "0", so, qual(rl)]
                        + tags([f"NM:i:{nmo}"])
                    ),
                )
            )
            continue
        add(qn, f1 | extra, chrom, p1, mq1, c1, "=", p2, tl if p1 <= p2 else -tl, s1, q1, tags([f"NM:i:{nm1}"]))
        add(qn, f2 | extra, chrom, p2, mq2, c2, "=", p1, -tl if p1 <= p2 else tl, s2, q2, tags([f"NM:i:{nm2}"]))
        if rnd(25) == 0:  # secondary
            ps = rnd(ln - rl)
            add(qn, (f1 | 0x100) & ~0x2, chrom, ps, 3, f"{rl}M", "=", p2, 0, "*", "*", tags([]))
        if rnd(25) == 0:  # supplementary
            ps = rnd(ln - 40)
            cs = f"40M{rl - 40}H" if rl > 40 else f"{rl}M"
            ss, nms = bases(chrom, ps, cs)
            add(qn, (f2 | 0x800), chrom, ps, 17, cs, "=", p1, 0, ss, qual(len(ss)), tags([f"NM:i:{nms}"]))
    # single-end reads
    for i in range(25):
        n += 1
        rl = pick([36, 76, 101])
        p = rnd(ln - rl)
        c = make_cigar(rl)
        s, nm = bases(chrom, p, c)
        add(f"s{n:05d}", pick([0, 16]), chrom, p, pick([60, 0, 12]), c, "*", -1, 0, s, qual(len(s)), tags([f"NM:i:{nm}"]))

# The first record is the longest of the file (keeps `-S` well defined, see split.rs).
long_seq, long_nm = bases("chrA", 0, "1500M")
recs.insert(0, ("chrA", 0, "\t".join(["first_and_longest", "0", "chrA", "1", "60", "1500M", "*", "0", "0", long_seq, qual(1500), "RG:Z:grpB", f"NM:i:{long_nm}"])))
recs.sort(key=lambda r: ([c for c, _ in REFS] + ["~"]).index(r[0]) * 10**9 + r[1])
# unplaced unmapped reads at the end
for i in range(30):
    n += 1
    s = "".join(pick("ACGT") for _ in range(pick([50, 100])))
    recs.append(("~", -1, "\t".join([f"u{n:05d}", pick(["4", "77", "141"]), "*", "0", "0", "*", "*", "0", "0", s, qual(len(s))] + tags([]))))

hdr = "@HD\tVN:1.6\tSO:coordinate\n" + "".join(f"@SQ\tSN:{c}\tLN:{l}\n" for c, l in REFS)
hdr += "@RG\tID:grpA\tSM:alpha\tLB:l1\n@RG\tID:grpB\tSM:alpha\tLB:l2\n@RG\tID:grpC\tSM:beta\tLB:l3\n"
with open(out / "rich.sam", "w") as f:
    f.write(hdr)
    for r in recs:
        f.write(r[2] + "\n")

# Not sorted: swap blocks around (keeps the same records).
uns = recs[len(recs) // 2 :] + recs[: len(recs) // 2]
with open(out / "unsorted.sam", "w") as f:
    f.write(hdr.replace("SO:coordinate", "SO:unsorted"))
    for r in uns:
        f.write(r[2] + "\n")

# -S input: the first record is the longest of the file.
with open(out / "split.sam", "w") as f:
    f.write("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chrA\tLN:20000\n")
    long_seq, _ = bases("chrA", 100, "400M")
    f.write("\t".join(["longest_read_name_of_all", "0", "chrA", "101", "60", "400M", "*", "0", "0", long_seq, qual(400), "XS:Z:aa", "NM:i:3"]) + "\n")
    p = 200
    vals = ["aa", "bb", "cc", "dddd", "e", "aa", "f", "gg", "hh", "ii", "jj", "kk"]
    for i in range(120):
        rl = pick([30, 50, 80])
        qn = "r" * (1 + rnd(9)) + str(i)
        s, nm = bases("chrA", p, f"{rl}M")
        v = pick(vals)
        t = [f"XS:Z:{v}"] if rnd(15) else [f"XS:H:{'AB' * (1 + rnd(2))}"]
        f.write("\t".join([qn, pick(["0", "16"]), "chrA", str(p + 1), "60", f"{rl}M", "*", "0", "0", s, qual(rl)] + t + [f"NM:i:{nm}"]) + "\n")
        p += rnd(40)
    # one without the tag / with a non-string tag (separate files)
with open(out / "split_notag.sam", "w") as f:
    f.write("@SQ\tSN:chrA\tLN:20000\n")
    f.write("a\t0\tchrA\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\tXS:Z:x\n")
    f.write("b\t0\tchrA\t11\t60\t4M\t*\t0\t0\tACGT\tIIII\n")
with open(out / "split_int.sam", "w") as f:
    f.write("@SQ\tSN:chrA\tLN:20000\n")
    f.write("a\t0\tchrA\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\tXS:i:5\n")

# Target files.
with open(out / "rich.targets", "w") as f:
    f.write("# comment line\n")
    f.write("chrA\t1000\t3000\n")
    f.write("chrA\t2500\t4000 overlapping\n")
    f.write("chrA\t9000\t9100\n")
    f.write("chrA 4001 4500\n")  # adjacent to an earlier one, given later: still not before the first
    f.write("nosuch\t1\t100\n")
    f.write("chrC\t100\t2900\n")
    f.write("chrB\t1\t8000\r\n")
with open(out / "unordered.targets", "w") as f:
    f.write("chrA\t5000\t6000\nchrA\t100\t200\n")
with open(out / "bad.targets", "w") as f:
    f.write("chrA\t5000\n")
with open(out / "noname.targets", "w") as f:
    f.write("chrA\n")
with open(out / "unknown.targets", "w") as f:
    f.write("nosuch\t1\t10\n")
with open(out / "big.targets", "w") as f:
    f.write("chrA\t1\t9223372034707292159\nchrB\t100\t9999999\n")
