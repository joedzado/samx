#!/usr/bin/env python3
"""Make the `samx tview` fixtures (deterministic; stdlib only). Run by make.sh.

ref.fa     chr1 (400 bp: lower case, an N run, IUPAC codes), chr2 (120 bp), chrF (only in the
           FASTA).
reads.sam  @SQ chr0 (not in the FASTA, so the default view starts on chr1), chr1 (AN:one,uno),
           chr2, chr1:5-10 (a name that makes `-p chr1:5-10` ambiguous). @RG grp1/grp2 (SM sampA),
           grp3 (SM sampB), sampB (SM other).
           chr1: reads with every CIGAR operator (M I D N S H P = X), both strands, paired proper
           and not, secondary, supplementary, duplicates, MAPQ 0-255 in every colour band, no SEQ,
           no QUAL, read groups (one as RG:i), several reads starting together, a one-base read,
           a 30-base insertion, D-then-I, I next to soft clips, a 300-read column at 300-309
           (deeper than errmod's 255) and unmapped reads placed on chr1.
           chr2: reads running past the end of the reference.
deep.fa/   chrD: 300 reads over 60-70 columns, each column a near-threshold mix of the reference
deep.sam   base and one other, so the consensus depends on which 255 of the 300 bases htslib's
           shuffle keeps (a wrong drand48 state changes the output; own generator, seed 1).
digits.fa/ chrZ with '0'..'3' in the sequence (htslib reads them as A, C, G, T) and reads of
digits.sam `=` bases, which take the reference base's code in the consensus.
"""
import random

R = random.Random(20261208)


def rand_seq(n, alphabet="ACGT"):
    return "".join(R.choice(alphabet) for _ in range(n))


chr1 = list(rand_seq(400))
for i in range(40, 60):
    chr1[i] = chr1[i].lower()
for i in range(120, 128):
    chr1[i] = "N"
chr1[200] = "R"
chr1[201] = "y"
chr1[202] = "M"
chr1 = "".join(chr1)
chr2 = rand_seq(120)
chrF = rand_seq(70)


def fasta(name, s):
    out = [">" + name]
    for i in range(0, len(s), 60):
        out.append(s[i:i + 60])
    return "\n".join(out) + "\n"


with open("ref.fa", "w") as f:
    f.write(fasta("chrF", chrF) + fasta("chr1", chr1) + fasta("chr2", chr2))

COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}


def mutate(base):
    return R.choice([b for b in "ACGT" if b != base.upper()])


def read_from(ref, pos, ops, err=0.03):
    """Build SEQ for a CIGAR (list of (len, op)) starting at 0-based pos."""
    seq = []
    p = pos
    for n, op in ops:
        if op in "M=X":
            for k in range(n):
                b = ref[p + k].upper() if p + k < len(ref) else R.choice("ACGT")
                if b not in "ACGT":
                    b = R.choice("ACGT")
                if op == "X" or (op == "M" and R.random() < err):
                    b = mutate(b)
                seq.append(b)
            p += n
        elif op in "IS":
            seq.append(rand_seq(n))
        elif op in "DN":
            p += n
    return "".join(seq)


def cigar_str(ops):
    return "".join(f"{n}{op}" for n, op in ops)


def qual(n):
    return "".join(chr(33 + R.randint(2, 40)) for _ in range(n))


records = []  # (rname, pos0, line)
counter = [0]


def add(rname, ref, pos, ops, flag=0, mapq=None, seq=None, q=None, tags=(), name=None):
    counter[0] += 1
    if name is None:
        name = f"r{counter[0]:03d}"
    if mapq is None:
        mapq = R.choice([0, 3, 9, 10, 15, 19, 20, 25, 29, 30, 45, 60, 255])
    if seq is None:
        seq = read_from(ref, pos, ops)
    if q is None:
        q = qual(len(seq)) if seq != "*" else "*"
    rnext, pnext, tlen = "*", 0, 0
    if flag & 1:
        rnext, pnext, tlen = "=", pos + 1 + R.randint(-50, 150), R.randint(-200, 200)
    fields = [name, str(flag), rname, str(pos + 1), str(mapq), cigar_str(ops) if ops else "*",
              rnext, str(pnext), str(tlen), seq, q, *tags]
    records.append((rname, pos, "\t".join(fields)))


RGS = ["RG:Z:grp1", "RG:Z:grp2", "RG:Z:grp3", "RG:Z:sampB", None]
FLAGS = [0, 16, 1 | 2 | 64, 1 | 2 | 16 | 128, 1 | 64, 1 | 16 | 128, 256, 256 | 16, 2048, 1024,
         512, 1 | 2 | 8 | 64]

# Ordinary reads with every kind of CIGAR along chr1.
shapes = [
    [(30, "M")],
    [(12, "M"), (2, "I"), (16, "M")],
    [(10, "M"), (3, "D"), (20, "M")],
    [(8, "M"), (25, "N"), (14, "M")],
    [(3, "S"), (24, "M"), (4, "S")],
    [(5, "H"), (20, "M"), (2, "H")],
    [(10, "M"), (1, "P"), (2, "I"), (12, "M")],
    [(9, "="), (1, "X"), (15, "=")],
    [(10, "M"), (2, "D"), (3, "I"), (12, "M")],
    [(4, "S"), (2, "I"), (20, "M")],
    [(20, "M"), (2, "I"), (3, "S")],
    [(6, "M"), (1, "I"), (1, "D"), (1, "I"), (15, "M")],
    [(15, "M"), (5, "I"), (2, "P"), (10, "M")],
]
pos = 0
while pos < 380:
    ops = R.choice(shapes)
    span = sum(n for n, op in ops if op in "MDN=X")
    if pos + span > 400:
        break
    tags = [t for t in [R.choice(RGS)] if t]
    add("chr1", chr1, pos, ops, flag=R.choice(FLAGS), tags=tags)
    pos += R.choice([0, 0, 1, 2, 3, 5, 7, 11])

# Several reads starting together, a one-base read, a long insertion, odd records.
for k in range(5):
    add("chr1", chr1, 60, [(20 + k, "M")], flag=R.choice(FLAGS), tags=["RG:Z:grp1"])
add("chr1", chr1, 61, [(1, "M")], flag=0, mapq=40, name="one_base")
add("chr1", chr1, 62, [(1, "M")], flag=16, mapq=40, name="one_base_rev")
add("chr1", chr1, 70, [(10, "M"), (30, "I"), (10, "M")], flag=0, mapq=50, name="long_ins")
add("chr1", chr1, 72, [(25, "M")], flag=0, mapq=35, seq="*", q="*", name="noseq")
add("chr1", chr1, 74, [(25, "M")], flag=16, mapq=12, q="*", name="noqual")
add("chr1", chr1, 76, [(20, "M")], flag=0, mapq=22, tags=["RG:i:5"], name="rg_int")
add("chr1", chr1, 78, [(20, "M")], flag=4, mapq=0, name="unmapped_placed")
add("chr1", chr1, 150, [(2, "D"), (18, "M")], flag=0, mapq=33, name="lead_del")
add("chr1", chr1, 152, [(18, "M"), (3, "N")], flag=16, mapq=33, name="trail_skip")
add("chr1", chr1, 154, [(10, "M"), (40, "N"), (10, "M")], flag=1 | 32, mapq=41, name="long_skip")
add("chr1", chr1, 156, [(3, "S"), (12, "M"), (2, "I")], flag=0, mapq=8, name="end_ins")
add("chr1", chr1, 158, [(12, "M")], flag=0, mapq=27, seq="ACGTNNRYKMAC", name="iupac_seq")

# A column deeper than 255 reads at chr1:301-310.
for k in range(300):
    start = 295 + (k % 6)
    add("chr1", chr1, start, [(10, "M")], flag=R.choice([0, 16]), mapq=R.choice([20, 30, 60]),
        tags=[R.choice(["RG:Z:grp1", "RG:Z:grp3"])], name=f"deep{k:03d}")

# chr0: not in the FASTA.
for k in range(6):
    add("chr0", "".join(rand_seq(100)), 5 + 7 * k, [(20, "M")], flag=0)

# chr2: reads running past the end of the 120 bp reference (continuous coverage).
for k in range(12):
    add("chr2", chr2, 70 + 5 * k, [(30, "M")], flag=R.choice(FLAGS))

order = {"chr0": 0, "chr1": 1, "chr2": 2}
records.sort(key=lambda r: (order[r[0]], r[1]))

with open("reads.sam", "w") as f:
    f.write("@HD\tVN:1.6\tSO:coordinate\n")
    f.write("@SQ\tSN:chr0\tLN:100\n")
    f.write("@SQ\tSN:chr1\tLN:400\tAN:one,uno\n")
    f.write("@SQ\tSN:chr2\tLN:120\n")
    f.write("@SQ\tSN:chr1:5-10\tLN:50\n")
    f.write("@RG\tID:grp1\tSM:sampA\n")
    f.write("@RG\tID:grp2\tSM:sampA\n")
    f.write("@RG\tID:grp3\tSM:sampB\n")
    f.write("@RG\tID:sampB\tSM:other\n")
    for _, _, line in records:
        f.write(line + "\n")

# A file without @SQ lines at all.
with open("norefs.sam", "w") as f:
    f.write("@HD\tVN:1.6\tSO:coordinate\n")
    f.write("u1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n")

# Deeper than 255 everywhere, with calls that depend on the shuffled subset.
D = random.Random(1)
refD = "".join(D.choice("ACGT") for _ in range(100))
with open("deep.fa", "w") as f:
    f.write(">chrD\n" + refD[:60] + "\n" + refD[60:] + "\n")
with open("deep.sam", "w") as f:
    f.write("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chrD\tLN:100\n")
    minor = []
    for c in range(70):
        m = D.choice([b for b in "ACGT" if b != refD[c]])
        minor.append((m, D.uniform(0.05, 0.35)))
    starts = sorted(D.randrange(0, 6) for _ in range(300))
    for r in range(300):
        start = starts[r]
        seq = "".join(minor[c][0] if D.random() < minor[c][1] else refD[c] for c in range(start, start + 60))
        q = "".join(chr(33 + D.randrange(13, 41)) for _ in range(60))
        flag = 16 if D.random() < 0.5 else 0
        f.write(f"d{r:03d}\t{flag}\tchrD\t{start + 1}\t60\t60M\t*\t0\t0\t{seq}\t{q}\n")

# FASTA digits: seq_nt16_table maps '0'..'3' to A, C, G, T; a read's '=' base takes that code.
with open("digits.fa", "w") as f:
    f.write(">chrZ\nACGT0123ACGT0123GGCC3210\n")
with open("digits.sam", "w") as f:
    f.write("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chrZ\tLN:24\n")
    for r in range(6):
        f.write(f"z{r}\t{16 * (r % 2)}\tchrZ\t{1 + r}\t60\t18M\t*\t0\t0\t{'=' * 18}\t{'I' * 18}\n")
