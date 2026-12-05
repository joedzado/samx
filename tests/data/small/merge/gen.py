"""Write the SAM/FASTA sources for the `samx merge` fixtures (see make.sh, which converts and sorts
them with the reference samtools). Deterministic: a fixed LCG, no `random` module."""

import re
import sys
from pathlib import Path

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)

state = 20251206


def rnd(n: int) -> int:
    global state
    state = (state * 6364136223846793005 + 1442695040888963407) % (1 << 64)
    return (state >> 33) % n


def pick(xs):
    return xs[rnd(len(xs))]


def seq(n: int) -> str:
    return "".join("ACGT"[rnd(4)] for _ in range(n))


def qual(n: int) -> str:
    return "".join(chr(33 + 2 + rnd(38)) for _ in range(n))


def qlen(cigar: str) -> int:
    return sum(int(c[:-1]) for c in re.findall(r"\d+[MIS=X]", cigar))


def rlen(cigar: str) -> int:
    return sum(int(c[:-1]) for c in re.findall(r"\d+[MDN=X]", cigar))


def write(name: str, header: list[str], reads: list[str]) -> None:
    (out / name).write_text("".join(h + "\n" for h in header) + "".join(r + "\n" for r in reads))


LEN = {"chr1": 5000, "chr2": 4000, "chr3": 3000, "chr4": 500, "chr5": 700}
ref_seq = {n: seq(ln) for n, ln in LEN.items()}
with open(out / "ref.fa", "w") as f:
    for n in ["chr1", "chr2", "chr3", "chr4", "chr5"]:
        f.write(f">{n}\n")
        for i in range(0, LEN[n], 60):
            f.write(ref_seq[n][i:i + 60] + "\n")


def sq(names):
    return [f"@SQ\tSN:{n}\tLN:{LEN[n]}" for n in names]


CIGARS = ["30M", "5S25M", "10M2I18M", "3H27M", "12M3D18M", "25M5S", "2S26M2S"]


def read(name, flag, ref, pos, cigar, mate=("*", 0, 0), tags=(), mapq=None):
    # Unmapped reads keep their bases (a CRAM slice of only empty unmapped reads has no BA series).
    n = qlen(cigar) if cigar != "*" else 30
    s = seq(n) if n else "*"
    q = qual(n) if n else "*"
    rn, pn, tl = mate
    mq = rnd(61) if mapq is None else mapq
    return "\t".join(
        [name, str(flag), ref, str(pos), str(mq), cigar, rn, str(pn), str(tl), s, q, *tags]
    )


def gen_reads(prefix, refs, n, rgs, pgs, bc=None):
    """Mapped, unmapped-placed and unplaced reads over `refs` (positions on a coarse grid so
    that equal coordinates are common across files). Returns SAM lines in generation order."""
    reads = []
    for i in range(n):
        ref = pick(refs)
        pos = 1 + 8 * rnd((LEN[ref] - 220) // 8)
        kind = rnd(20)
        name = f"{prefix}_{i:03d}"
        tags = [f"NM:i:{rnd(5)}"]
        if rgs:
            tags.append(f"RG:Z:{pick(rgs)}")
        if pgs and rnd(3) == 0:
            tags.append(f"PG:Z:{pick(pgs)}")
        if bc is not None:
            t = bc()
            if t:
                tags.append(t)
        if kind == 0:  # unmapped, placed at its (absent) mate
            reads.append(read(name, 4, ref, pos, "*", ("=", pos, 0), tags, 0))
        elif kind == 1:  # unmapped, unplaced
            reads.append(read(name, 4, "*", 0, "*", ("*", 0, 0), tags, 0))
        elif kind <= 5:  # a pair, both mapped here
            c1, c2 = pick(CIGARS), pick(CIGARS)
            p2 = pos + 30 + 8 * rnd(10)
            tl = p2 + rlen(c2) - pos
            reads.append(read(name, 99, ref, pos, c1, ("=", p2, tl), tags + [f"MC:Z:{c2}"]))
            reads.append(read(name, 147, ref, p2, c2, ("=", pos, -tl), tags + [f"MC:Z:{c1}"]))
        else:
            flag = pick([0, 16, 0, 16, 256, 272, 1024, 2048])
            reads.append(read(name, flag, ref, pos, pick(CIGARS), tags=tags))
    return reads


def coord_sorted(reads, ref_order):
    """samtools sort order: reference (unplaced last), position, strand; stable."""
    idx = {n: i for i, n in enumerate(ref_order)}

    def key(line):
        f = line.split("\t")
        tid = idx.get(f[2], 1 << 32)
        return (tid, int(f[3]) if f[2] != "*" else 0, (int(f[1]) >> 4) & 1)

    return sorted(reads, key=key)


HD_C = "@HD\tVN:1.6\tSO:coordinate"
ORDER = ["chr1", "chr2", "chr3", "chr4"]

# --- a: the base file --------------------------------------------------------------------------
a_hdr = [HD_C, *sq(ORDER),
         "@RG\tID:A1\tSM:sa\tLB:lib1", "@RG\tID:shared\tSM:s1\tLB:lib1", "@RG\tID:rgPG\tSM:s\tPG:bwa",
         "@PG\tID:bwa\tPN:bwa\tVN:0.7.17\tCL:bwa mem ref.fa a.fq",
         "@CO\tfile a"]
write("a.sam", a_hdr, coord_sorted(gen_reads("a", ORDER, 70, ["A1", "shared", "rgPG"], ["bwa"]), ORDER))

# --- b: same references; collides with a on @RG shared and @PG bwa ------------------------------
b_hdr = [HD_C, *sq(ORDER),
         "@RG\tID:B1\tSM:sb\tLB:lib2", "@RG\tID:shared\tSM:s2\tLB:lib2",
         "@PG\tID:bwa\tPN:bwa\tVN:0.7.18\tCL:bwa mem ref.fa b.fq",
         "@PG\tID:post\tPN:post\tPP:bwa\tVN:1",
         "@CO\tfile b", "@CO\tsecond comment of b"]
write("b.sam", b_hdr, coord_sorted(gen_reads("b", ORDER, 70, ["B1", "shared"], ["bwa", "post"]), ORDER))

# --- c: the references in another order (coordinate order is lost), no @CO ----------------------
CORDER = ["chr3", "chr2", "chr1", "chr4"]
c_hdr = [HD_C, *sq(CORDER), "@RG\tID:C1\tSM:sc\tLB:lib1", "@PG\tID:cp\tPN:cp"]
write("c.sam", c_hdr, coord_sorted(gen_reads("c", CORDER, 50, ["C1"], ["cp"]), CORDER))

# --- d: a different set of references, no @HD ---------------------------------------------------
DORDER = ["chr2", "chr5", "chr1"]
d_hdr = [*sq(DORDER)]
write("d.sam", d_hdr, coord_sorted(gen_reads("d", DORDER, 40, [], []), DORDER))

# --- e: tags naming RG / PG IDs the header lacks, a long-header fixture ---------------------------
e_hdr = [HD_C, *sq(ORDER), "@RG\tID:E1\tSM:se", "@PG\tID:ep\tPN:ep"]
e_reads = gen_reads("e", ORDER, 40, ["E1", "ghost", "ghost2"], ["ep", "nopg"])
# every 7th read carries an integer RG / PG instead of a string (nothing to translate)
e_reads = [r.replace("RG:Z:", "RG:i:3\tXR:Z:") if i % 7 == 0 and "RG:Z:E1" not in r else r for i, r in enumerate(e_reads)]
e_reads = [re.sub(r"RG:i:3\tXR:Z:\w+", "RG:i:3", r) for r in e_reads]
write("e.sam", e_hdr, coord_sorted(e_reads, ORDER))

# --- empty: header only -------------------------------------------------------------------------
write("empty.sam", [HD_C, *sq(ORDER), "@RG\tID:Z1\tSM:z", "@PG\tID:zp\tPN:zp"], [])
# header only, no @SQ, no @HD
write("bare.sam", ["@CO\tbare"], [])

# --- unsorted: a shuffled file claiming nothing about its order ----------------------------------
u = gen_reads("u", ORDER, 40, ["A1"], [])
u = [u[(i * 7) % len(u)] for i in range(len(u))]
write("u.sam", ["@HD\tVN:1.6\tSO:unsorted", *sq(ORDER), "@RG\tID:A1\tSM:sa\tLB:lib1"], u)

# --- the header file for -h -------------------------------------------------------------------
write("hdr.sam", ["@HD\tVN:1.5\tSO:unsorted\tGO:query", *sq(["chr3", "chr1", "chr2", "chr4", "chr5"]),
                  "@RG\tID:shared\tSM:fromhdr", "@RG\tID:H1\tSM:h1", "@PG\tID:hp\tPN:hp\tVN:9",
                  "@CO\theader file comment"], [])

# --- name-sorted inputs: names that sort differently as numbers and as text ---------------------
NAMES = ["r1", "r2", "r10", "r9", "R3", "r2a", "r02", "x_1", "x_10", "x_9", "r100", "r007", "z",
         "a1b", "a01b", "a1c"]


def name_reads(tag, k):
    reads = []
    for i, nm in enumerate(NAMES * 2):
        if (i + k) % 3 == 0:
            continue
        ref = pick(ORDER)
        pos = 1 + rnd(1000)
        flag = pick([0, 16, 99, 147, 83, 163, 256, 2048, 4])
        n = qlen("20M")
        reads.append(read(nm, flag, ref, pos, "20M", ("=", pos + 50, 70) if flag & 1 else ("*", 0, 0),
                          [f"NM:i:{rnd(3)}", f"XB:Z:{tag}{i}"]))
    return reads


write("n1.sam", ["@HD\tVN:1.6", *sq(ORDER), "@RG\tID:N1\tSM:n"], name_reads("p", 0))
write("n2.sam", ["@HD\tVN:1.6", *sq(ORDER), "@RG\tID:N2\tSM:n"], name_reads("q", 1))

# --- tag-sorted inputs: a tag whose type changes from read to read ------------------------------


def bc():
    r = rnd(12)
    if r <= 1:
        return None
    if r <= 4:
        return f"BC:i:{pick([-5, 0, 3, 3, 7, 200, 70000])}"
    if r <= 6:
        return f"BC:f:{pick(['3', '3.5', '-0.5', '2.5', '1e3'])}"
    if r <= 9:
        return f"BC:Z:{pick(['AAC', 'AC', 'C', 'ACG', 'TTT', 'AAC'])}"
    return f"BC:A:{pick(['a', 'Z', '3'])}"


write("t1.sam", ["@HD\tVN:1.6", *sq(ORDER), "@RG\tID:T1\tSM:t"], gen_reads("t1", ORDER, 50, ["T1"], [], bc))
write("t2.sam", ["@HD\tVN:1.6", *sq(ORDER), "@RG\tID:T2\tSM:t"], gen_reads("t2", ORDER, 50, ["T2"], [], bc))

# --- template-coordinate inputs: pairs with MC, libraries via @RG LB ----------------------------
tc_hdr = ["@HD\tVN:1.6", *sq(ORDER), "@RG\tID:g1\tSM:s\tLB:libA", "@RG\tID:g2\tSM:s\tLB:libB"]
tc1 = [r for r in gen_reads("p", ORDER, 60, ["g1", "g2"], [])]
tc2 = [r for r in gen_reads("q", ORDER, 60, ["g1", "g2"], [])]
write("tc1.sam", tc_hdr, tc1)
write("tc2.sam", tc_hdr, tc2)

# --- plain-text junk and BED files ---------------------------------------------------------------
(out / "garbage.txt").write_text("this is not an alignment file\n")
(out / "r1.bed").write_text("chr1\t100\t900\nchr2\t0\t500\nchr1\t800\t1500\n")
(out / "r2.bed").write_text("# comment\nchr3\t1000\t2000\nchr4\t10\t300\nchr9\t0\t100\n")
(out / "r3.bed").write_text("chr5\t0\t700\n")
(out / "list_blank.txt").write_text("\n\r\n\n")
