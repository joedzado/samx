"""Write the SAM/FASTA/site-list sources for the `samx phase` and `samx targetcut` fixtures
(make.sh converts them with the reference samtools). Deterministic: a fixed LCG, no `random`.

A diploid sample: two haplotypes of a random reference that differ at heterozygous SNPs, read
as pairs. Segments exercise the different paths: phase blocks of many sites with chimeric
fragments and noisy sites (FL lines, flipped fragments, ambiguous ones), a block of one site (M0
lines), a 300x pile (errmod's downsampling with drand48), low coverage, coverage islands with
gaps (targetcut), and reads with indels, reference skips, clips, filtered flags, MAPQ 0, and a
record without SEQ.
"""

import sys
from pathlib import Path

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)

state = 20261208


def rnd(n: int) -> int:
    global state
    state = (state * 6364136223846793005 + 1442695040888963407) % (1 << 64)
    return (state >> 33) % n


def chance(p: float) -> bool:
    return rnd(1_000_000) < p * 1_000_000


def seq(n: int) -> str:
    return "".join("ACGT"[rnd(4)] for _ in range(n))


REF = {"chr1": seq(30000), "chr2": seq(6000), "chr3": seq(2000)}
# A short N run (BAQ and pileup over reference N).
REF["chr1"] = REF["chr1"][:5200] + "N" * 12 + REF["chr1"][5212:]

# Heterozygous sites: position -> (allele on hap0, allele on hap1); hap0 = reference mostly.
HETS: dict[str, dict[int, tuple[str, str]]] = {"chr1": {}, "chr2": {}, "chr3": {}}


def add_hets(chrom: str, beg: int, end: int, lo: int, hi: int) -> None:
    p = beg + rnd(hi - lo + 1)
    while p < end:
        r = REF[chrom][p]
        if r != "N":
            alt = "ACGT".replace(r, "")[rnd(3)]
            HETS[chrom][p] = (r, alt) if chance(0.8) else (alt, r)
        p += lo + rnd(hi - lo + 1)


add_hets("chr1", 1000, 6000, 30, 120)       # A: long block, 150bp reads
add_hets("chr1", 8000, 8001, 1, 1)          # B: one site (M0)
add_hets("chr1", 10000, 14000, 15, 40)      # C: dense, chimeras, noisy sites
add_hets("chr1", 16000, 16300, 50, 80)      # D: 300x pile
add_hets("chr1", 19000, 24000, 60, 200)     # E: low coverage
add_hets("chr2", 500, 4500, 40, 150)        # chr2
NOISY = sorted(HETS["chr1"])[len(HETS["chr1"]) // 2: len(HETS["chr1"]) // 2 + 4]


def hap_seq(chrom: str, h: int, beg: int, n: int) -> str:
    s = list(REF[chrom][beg:beg + n])
    for p, alleles in HETS[chrom].items():
        if beg <= p < beg + n:
            s[p - beg] = alleles[h]
    return "".join(s)


def qual(n: int) -> str:
    return "".join(chr(33 + 3 + rnd(38)) for _ in range(n))


recs: list[tuple[str, int, str]] = []
counter = 0


def mutate(s: str, start: int, chrom: str) -> str:
    out = []
    for i, c in enumerate(s):
        p = start + i
        if p in NOISY and chrom == "chr1" and chance(0.35):
            c = "ACGT"[rnd(4)]
        elif chance(0.01):
            c = "ACGT"[rnd(4)]
        out.append(c)
    return "".join(out)


def read_fields(chrom: str, h: int, pos: int, rlen: int) -> tuple[str, str, str]:
    """CIGAR, SEQ, QUAL for a read of `rlen` query bases at 0-based `pos` on haplotype h."""
    kind = rnd(100)
    if kind < 4:  # deletion
        a = 20 + rnd(rlen - 40)
        d = 1 + rnd(3)
        s = hap_seq(chrom, h, pos, a) + hap_seq(chrom, h, pos + a + d, rlen - a)
        cig = f"{a}M{d}D{rlen - a}M"
    elif kind < 8:  # insertion
        a = 20 + rnd(rlen - 40)
        i = 1 + rnd(3)
        s = hap_seq(chrom, h, pos, a) + seq(i) + hap_seq(chrom, h, pos + a, rlen - a - i)
        cig = f"{a}M{i}I{rlen - a - i}M"
    elif kind < 10:  # soft clips
        a = 3 + rnd(10)
        s = seq(a) + hap_seq(chrom, h, pos, rlen - a)
        cig = f"{a}S{rlen - a}M"
    elif kind < 11:  # reference skip
        a = 30 + rnd(rlen - 60)
        n = 50 + rnd(200)
        s = hap_seq(chrom, h, pos, a) + hap_seq(chrom, h, pos + a + n, rlen - a)
        cig = f"{a}M{n}N{rlen - a}M"
    elif kind < 12:  # =/X operations and a hard clip
        s = hap_seq(chrom, h, pos, rlen)
        cig = f"5H{rlen // 2}={rlen - rlen // 2}X"
    else:
        s = hap_seq(chrom, h, pos, rlen)
        cig = f"{rlen}M"
    return cig, mutate(s, pos, chrom), qual(len(s))


def pairs(chrom: str, beg: int, end: int, depth: int, rlen: int, chimera: float = 0.0) -> None:
    global counter
    n = (end - beg) * depth // (2 * rlen)
    for _ in range(n):
        counter += 1
        name = f"r{counter:05d}"
        isize = 2 * rlen + rnd(300)
        p1 = beg + rnd(max(1, end - beg - isize))
        p2 = p1 + isize - rlen
        h = rnd(2)
        h2 = 1 - h if chance(chimera) else h
        mapq = 60 if chance(0.9) else (0 if chance(0.5) else 1 + rnd(59))
        extra = ""
        flag_extra = 0
        if chance(0.03):
            flag_extra |= 0x400
        elif chance(0.02):
            flag_extra |= 0x100
        elif chance(0.01):
            flag_extra |= 0x200
        rg = "\tRG:Z:g1" if chance(0.5) else ""
        for mate, (pos, hh) in enumerate(((p1, h), (p2, h2))):
            cig, s, q = read_fields(chrom, hh, pos, rlen)
            rev = mate == 1
            flag = 0x1 | 0x2 | (0x10 if rev else 0x20) | (0x40 if mate == 0 else 0x80) | flag_extra
            mpos = p2 if mate == 0 else p1
            tlen = isize if mate == 0 else -isize
            line = (f"{name}\t{flag}\t{chrom}\t{pos + 1}\t{mapq}\t{cig}\t=\t{mpos + 1}\t{tlen}"
                    f"\t{s}\t{q}\tNM:i:0{rg}{extra}")
            recs.append((chrom, pos, line))


pairs("chr1", 900, 6100, 24, 150, chimera=0.04)
pairs("chr1", 7800, 8200, 20, 100)
pairs("chr1", 9900, 14100, 22, 150, chimera=0.12)
pairs("chr1", 15950, 16350, 300, 100)
pairs("chr1", 18900, 24100, 7, 100)
pairs("chr2", 400, 4600, 14, 120, chimera=0.05)

# Odd records: an unmapped read placed at its mate, a record without SEQ/QUAL (htslib reads its
# bases from the tags that follow in memory), and a read with a padding operation.
recs.append(("chr1", 2000, "u00001\t73\tchr1\t2001\t60\t150M\t=\t2001\t0\t" + hap_seq("chr1", 0, 2000, 150)
             + "\t" + qual(150) + "\nu00001\t133\tchr1\t2001\t0\t*\t=\t2001\t0\t" + seq(150) + "\t" + qual(150)))
recs.append(("chr1", 3000, "noseq\t0\tchr1\t3001\t60\t40M\t*\t0\t0\t*\t*\tXS:Z:" + seq(60)))
recs.append(("chr1", 4000, "pad01\t0\tchr1\t4001\t60\t50M2P50M\t*\t0\t0\t"
             + hap_seq("chr1", 1, 4000, 100) + "\t" + qual(100)))

recs.sort(key=lambda r: (int(r[0][3:]), r[1]))

HEADER = ("@HD\tVN:1.6\tSO:coordinate\n"
          "@SQ\tSN:chr1\tLN:30000\n"
          "@SQ\tSN:chr2\tLN:6000\tAN:alt2,chr2b\n"
          "@SQ\tSN:chr3\tLN:2000\n"
          "@RG\tID:g1\tSM:s1\n"
          "@CO\tsynthetic diploid sample for samx phase/targetcut\n")

with open(out / "reads.sam", "w") as f:
    f.write(HEADER)
    for _, _, line in recs:
        f.write(line + "\n")

# chr2 only, as plain SAM input.
with open(out / "small.sam", "w") as f:
    f.write(HEADER)
    for c, _, line in recs:
        if c == "chr2":
            f.write(line + "\n")


def fasta(path: Path, names: list[str]) -> None:
    with open(path, "w") as f:
        for n in names:
            f.write(f">{n}\n")
            s = REF[n]
            for i in range(0, len(s), 60):
                f.write(s[i:i + 60] + "\n")


fasta(out / "ref.fa", ["chr1", "chr2", "chr3"])
# chr2 missing: BAQ there runs without a reference sequence.
fasta(out / "ref_nochr2.fa", ["chr1", "chr3"])

# Site lists for -l: sites from the het table (1-based), names by @SQ and AN, malformed lines.
sites = [(c, p + 1) for c in ("chr1", "chr2") for p in sorted(HETS[c])][::3]
with open(out / "sites.txt", "w") as f:
    for c, p in sites:
        f.write(f"{c}\t{p}\n")
    # hom-ref positions that only -l brings in; an alternative name; extra columns; unknown
    # contig; blank line; a name without a position at the end of a line; space separators.
    f.write("chr1 2501 extra column\nalt2\t3001\nchr2b 3101\nchrUn\t5\n\nchr1\nchr1  2601\n")
    f.write("chr1\t0\nchr1\t-3\nchr2\t9999999\nchr1\t2701")  # no final newline

# Coordinate-sorted, then two records out of order: the pileup stops.
lines = [line for _, _, line in recs]
i = len(lines) // 2
lines[i], lines[i + 40] = lines[i + 40], lines[i]
with open(out / "unsorted.sam", "w") as f:
    f.write(HEADER)
    for line in lines:
        f.write(line + "\n")

# A reference shorter than its reads: targetcut stops ("extend beyond reference length").
with open(out / "beyond.sam", "w") as f:
    f.write("@SQ\tSN:chr1\tLN:5000\n")
    for c, _, line in recs:
        if c == "chr1":
            p = int(line.split("\t")[3])
            if p > 5100:
                break
            f.write(line + "\n")

# A read with a CIGAR of 66000 operations (written as a CG tag in BAM), among reads with a het.
with open(out / "long.sam", "w") as f:
    f.write("@SQ\tSN:chr1\tLN:100000\n")
    body = []
    for k in range(40):
        pos = 1000 + rnd(50)
        s = hap_seq("chr1", k % 2, pos, 100)
        body.append((pos, f"l{k:03d}\t0\tchr1\t{pos + 1}\t60\t100M\t*\t0\t0\t{s}\t{qual(100)}"))
    n = 33000
    body.append((1020, f"long1\t0\tchr1\t1021\t60\t{'1M1I' * n}\t*\t0\t0\t{seq(2 * n)}\t{qual(2 * n)}"))
    body.sort()
    for _, line in body:
        f.write(line + "\n")
with open(out / "long_sites.txt", "w") as f:
    f.write("chr1\t1051\nchr1\t1101\n")

# Header only.
with open(out / "empty.sam", "w") as f:
    f.write(HEADER)
