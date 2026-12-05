"""Write the SAM sources for the `samx flagstat` / `samx idxstats` fixtures (make.sh converts them
with the reference samtools). Deterministic: a fixed LCG, no `random` module."""

import sys
from pathlib import Path

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)

state = 4242


def rnd(n: int) -> int:
    global state
    state = (state * 6364136223846793005 + 1442695040888963407) % (1 << 64)
    return (state >> 33) % n


def seq(n: int) -> str:
    return "".join("ACGT"[rnd(4)] for _ in range(n))


REFS = [("chr1", 3000), ("chr2", 2500), ("chr3", 1000), ("chr4", 800)]
HDR = ["@HD\tVN:1.6\tSO:coordinate"] + [f"@SQ\tSN:{n}\tLN:{l}" for n, l in REFS]

ref_seqs = {n: seq(l) for n, l in REFS}
with open(out / "ref.fa", "w") as f:
    for n, _ in REFS:
        f.write(f">{n}\n")
        s = ref_seqs[n]
        for i in range(0, len(s), 60):
            f.write(s[i : i + 60] + "\n")


def write(name: str, header: list[str], reads: list[str]) -> None:
    (out / name).write_text("".join(h + "\n" for h in header) + "".join(r + "\n" for r in reads))


def placed_sort(recs):
    # (tid, pos, line); tid -1 last
    return [r[2] for r in sorted(recs, key=lambda r: (r[0] < 0, r[0], r[1]))]


# mix: every combination of the ten flag bits flagstat looks at, spread over chr1/chr2/chr4,
# with MAPQ 0/4/5/60/255 and RNEXT '=' / another chromosome / '*'; placed unmapped reads; real
# read pairs (same name; mates on the same and on different chromosomes, one mate unmapped and
# placed at its mate); unplaced unmapped reads at the end. chr3 has no reads.
BITS = [0x1, 0x2, 0x4, 0x8, 0x40, 0x80, 0x100, 0x200, 0x400, 0x800]
MAPQS = [0, 4, 5, 60, 255]
recs = []
for i in range(1 << len(BITS)):
    flag = 0
    for b, v in enumerate(BITS):
        if i >> b & 1:
            flag |= v
    if rnd(2):
        flag |= 0x10
    tid = [0, 1, 3][rnd(3)]
    rname, rlen = REFS[tid]
    pos = rnd(rlen - 120) + 1
    mapq = MAPQS[rnd(len(MAPQS))]
    r = rnd(3)
    if r == 0:
        rnext, pnext = "=", rnd(rlen - 120) + 1
    elif r == 1:
        other = [t for t in (0, 1, 3) if t != tid][rnd(2)]
        rnext, pnext = REFS[other][0], rnd(REFS[other][1] - 120) + 1
    else:
        rnext, pnext = "*", 0
    if flag & 0x4:
        cigar, mapq = "*", 0
    else:
        cigar = "50M"
    s = seq(50)
    recs.append((tid, pos, f"f{i}\t{flag}\t{rname}\t{pos}\t{mapq}\t{cigar}\t{rnext}\t{pnext}\t0\t{s}\t*"))

# Real pairs.
for k in range(60):
    t1 = [0, 1, 3][rnd(3)]
    kind = rnd(4)  # 0 same chr, 1 other chr, 2 mate unmapped (placed), 3 both unmapped (placed)
    t2 = t1 if kind != 1 else [t for t in (0, 1, 3) if t != t1][rnd(2)]
    p1 = rnd(REFS[t1][1] - 300) + 1
    p2 = p1 + rnd(200) if t2 == t1 else rnd(REFS[t2][1] - 120) + 1
    q1, q2 = MAPQS[rnd(5)], MAPQS[rnd(5)]
    extra = (0x400 if rnd(5) == 0 else 0) | (0x200 if rnd(9) == 0 else 0)
    n1, n2 = REFS[t1][0], REFS[t2][0]
    if kind in (0, 1):
        proper = 0x2 if kind == 0 else 0
        f1 = 0x1 | proper | 0x40 | 0x20 | extra
        f2 = 0x1 | proper | 0x80 | 0x10
        rn1 = "=" if t1 == t2 else n2
        rn2 = "=" if t1 == t2 else n1
        tl = (p2 + 50 - p1) if t1 == t2 else 0
        recs.append((t1, p1, f"p{k}\t{f1}\t{n1}\t{p1}\t{q1}\t50M\t{rn1}\t{p2}\t{tl}\t{seq(50)}\t*"))
        recs.append((t2, p2, f"p{k}\t{f2}\t{n2}\t{p2}\t{q2}\t50M\t{rn2}\t{p1}\t{-tl}\t{seq(50)}\t*"))
    elif kind == 2:
        f1 = 0x1 | 0x8 | 0x40 | extra
        f2 = 0x1 | 0x4 | 0x80
        recs.append((t1, p1, f"p{k}\t{f1}\t{n1}\t{p1}\t{q1}\t50M\t=\t{p1}\t0\t{seq(50)}\t*"))
        recs.append((t1, p1, f"p{k}\t{f2}\t{n1}\t{p1}\t0\t*\t=\t{p1}\t0\t{seq(50)}\t*"))
    else:
        f1 = 0x1 | 0x4 | 0x8 | 0x40 | extra
        f2 = 0x1 | 0x4 | 0x8 | 0x80
        recs.append((t1, p1, f"p{k}\t{f1}\t{n1}\t{p1}\t0\t*\t=\t{p1}\t0\t{seq(50)}\t*"))
        recs.append((t1, p1, f"p{k}\t{f2}\t{n1}\t{p1}\t0\t*\t=\t{p1}\t0\t{seq(50)}\t*"))
# Supplementary / secondary alignments of pair reads.
for k in range(20):
    t = [0, 1, 3][rnd(3)]
    p = rnd(REFS[t][1] - 120) + 1
    f = [0x800 | 0x1 | 0x40, 0x100 | 0x1 | 0x80, 0x800 | 0x400, 0x100 | 0x200][rnd(4)]
    recs.append((t, p, f"s{k}\t{f}\t{REFS[t][0]}\t{p}\t{MAPQS[rnd(5)]}\t30M20S\t*\t0\t0\t{seq(50)}\t*"))
# Unplaced unmapped reads.
for k in range(25):
    f = [0x4, 0x4 | 0x200, 0x4 | 0x400, 0x1 | 0x4 | 0x8 | 0x40, 0x1 | 0x4 | 0x8 | 0x80][k % 5]
    recs.append((-1, 0, f"u{k}\t{f}\t*\t0\t0\t*\t*\t0\t0\t{seq(50)}\t*"))
mix = placed_sort(recs)
write("mix.sam", HDR, mix)

# other: same header, different reads (its index makes a .csi/.bai pair distinguishable).
recs = []
for k in range(40):
    t = [0, 1, 2][k % 3]
    p = rnd(REFS[t][1] - 120) + 1
    f = 0x4 if k % 7 == 0 else 0
    recs.append((t, p, f"o{k}\t{f}\t{REFS[t][0]}\t{p}\t{0 if f else 30}\t{'*' if f else '50M'}\t*\t0\t0\t{seq(50)}\t*"))
for k in range(3):
    recs.append((-1, 0, f"ou{k}\t4\t*\t0\t0\t*\t*\t0\t0\t{seq(50)}\t*"))
write("other.sam", HDR, placed_sort(recs))

# two_refs: only chr1/chr2 in the header (its index has fewer references than mix.bam's header).
recs = [(0, 10 + k, f"t{k}\t0\tchr1\t{10 + k}\t30\t50M\t*\t0\t0\t{seq(50)}\t*") for k in range(5)]
recs += [(1, 20 + k, f"t{k + 5}\t{4 if k == 0 else 0}\tchr2\t{20 + k}\t30\t{'*' if k == 0 else '50M'}\t*\t0\t0\t{seq(50)}\t*") for k in range(4)]
write("two_refs.sam", HDR[:3], placed_sort(recs))

# Header only, and records without any @SQ (unknown RNAME, see htslib sam_parse1).
write("hdronly.sam", HDR, [])
write("nosq.sam", ["@HD\tVN:1.6"], [
    f"n1\t0\tchr1\t10\t30\t50M\t*\t0\t0\t{seq(50)}\t*",
    f"n2\t4\t*\t0\t0\t*\t*\t0\t0\t{seq(50)}\t*",
])
# Unknown RNAME / RNEXT with @SQ lines present: treated as unmapped / '*' with a warning.
write("unknown_ref.sam", HDR, [
    f"k1\t0\tchr1\t10\t30\t50M\tchrZ\t5\t0\t{seq(50)}\t*",
    f"k2\t65\tchr1\t20\t30\t50M\tchrZ\t5\t0\t{seq(50)}\t*",
    f"k3\t0\tchrZ\t10\t30\t50M\t*\t0\t0\t{seq(50)}\t*",
])
# Mapped flag but no reference, and RNAME set with '*' position.
write("odd.sam", HDR, [
    f"d1\t0\tchr1\t10\t30\t50M\t*\t0\t0\t{seq(50)}\t*",
    f"d2\t0\t*\t0\t0\t*\t*\t0\t0\t{seq(50)}\t*",
    f"d3\t65\t*\t0\t0\t*\tchr1\t10\t0\t{seq(50)}\t*",
    f"d4\t1\t*\t0\t0\t*\t*\t0\t0\t{seq(50)}\t*",
])

# Position order problems for the idxstats slow path: a reference revisited (error), references
# out of header order (fine), unplaced reads before placed ones (fine), unplaced revisited (error).
def mk(name, tids):
    rs = []
    for j, t in enumerate(tids):
        if t < 0:
            rs.append(f"{name}{j}\t4\t*\t0\t0\t*\t*\t0\t0\t{seq(20)}\t*")
        else:
            rs.append(f"{name}{j}\t0\t{REFS[t][0]}\t{100 + j}\t30\t20M\t*\t0\t0\t{seq(20)}\t*")
    write(f"{name}.sam", ["@HD\tVN:1.6"] + HDR[1:], rs)


mk("revisit", [0, 0, 1, 0])
mk("outoforder", [1, 1, 0, 3, 3])
mk("unplaced_first", [-1, -1, 0, 1])
mk("unplaced_revisit", [-1, 0, -1])

# No @SQ lines at all, only unplaced unmapped reads (mapped reads would be a parse error).
write("norefs.sam", ["@HD\tVN:1.6"], [
    f"z{j}\t{f}\t*\t0\t0\t*\t*\t0\t0\t{seq(30)}\t*" for j, f in enumerate([4, 4, 77, 141, 4 | 0x200])
])

# SAM line edge cases for the text fast path (strict parser, noodles fallback, htslib repairs).
def lines(name, header, raw_lines, tail="\n"):
    (out / name).write_text("".join(h + "\n" for h in header) + "\n".join(raw_lines) + tail)


S = seq(50)
# mapped read whose CIGAR disagrees with SEQ: htslib fails the whole file
lines("cigarlen_bad.sam", HDR, [f"c1\t0\tchr1\t10\t30\t50M\t*\t0\t0\t{S}\t*", f"c2\t0\tchr1\t20\t30\t30M\t*\t0\t0\t{S}\t*"])
# SEQ or QUAL '*' (also with a CIGAR) and a consistent CIGAR: accepted
# the disagreement is an error whatever the flag says
lines("cigarlen_bad_unmapped.sam", HDR, [f"c1\t4\tchr1\t10\t0\t30M\t*\t0\t0\t{S}\t*"])
lines("cigarlen_ok.sam", HDR, [
    "c2\t0\tchr1\t20\t30\t30M\t*\t0\t0\t*\t*",
    f"c3\t0\tchr1\t30\t30\t10M5S35H\t*\t0\t0\t{S[:15]}\t*",
])
# QUAL length differs from SEQ
lines("qual_bad.sam", HDR, [f"q1\t0\tchr1\t10\t30\t50M\t*\t0\t0\t{S}\tIII"])
# last line without a newline; blank line in the body
lines("nonl.sam", HDR, [f"n1\t0\tchr1\t10\t30\t50M\t*\t0\t0\t{S}\t*", f"n2\t16\tchr2\t10\t7\t50M\t*\t0\t0\t{S}\t*"], tail="")
lines("blankline.sam", HDR, [f"b1\t0\tchr1\t10\t30\t50M\t*\t0\t0\t{S}\t*", "", f"b2\t0\tchr1\t11\t30\t50M\t*\t0\t0\t{S}\t*"])
# optional fields of every kind (fast path types and fallback types), flag with high bits, lower-case bases
lines("auxtags.sam", HDR, [
    f"a1\t0\tchr1\t10\t30\t50M\t*\t0\t0\t{S}\t*\tNM:i:3\tXA:A:x\tXF:f:1.5e3\tXZ:Z:hello world\tXH:H:1AE301",
    f"a2\t0\tchr1\t11\t30\t50M\t*\t0\t0\t{S.lower()}\t*\tXB:B:c,1,2,3\tXS:B:S,1,2",
    f"a3\t4\t*\t0\t0\t*\t*\t0\t0\t{S}\t*\tNM:i:-5",
    f"a4\t0\tchr1\t12\t30\t50M\t*\t0\t0\t{S}\t*\tNM:i:1\tNM:i:2",
    f"a5\t65535\tchr1\t13\t30\t50M\t*\t0\t0\t{S}\t*",
    f"a6\t0\tchr1\t14\t30\t50M\t=\t0\t0\t{S}\t*",
    f"a7\t0\tchr1\t15\t255\t50M\tchr2\t100\t-77\t{S}\t{'I' * 50}",
])
# CIGAR operation lengths: 2^28 - 1 is the largest htslib takes; the fuzzer found 2^28 and up
lines("cigar_max.sam", HDR, [f"m1\t0\tchr1\t10\t30\t268435455D\t*\t0\t0\t*\t*"])
lines("cigar_toolong.sam", HDR, [f"m1\t0\tchr1\t10\t30\t268435456D\t*\t0\t0\t*\t*"])
lines("cigar_huge.sam", HDR, [f"m1\t0\tchr1\t10\t30\t99999999999D\t*\t0\t0\t*\t*"])
# bad field values: each makes htslib fail the file
for tag, line in {
    "flag": f"x\tabc\tchr1\t10\t30\t50M\t*\t0\t0\t{S}\t*",
    "pos": f"x\t0\tchr1\t-5\t30\t50M\t*\t0\t0\t{S}\t*",
    "mapq": f"x\t0\tchr1\t10\t300\t50M\t*\t0\t0\t{S}\t*",
    "cigar": f"x\t0\tchr1\t10\t30\t5Q\t*\t0\t0\t{S}\t*",
    "fields": "x\t0\tchr1\t10\t30\t50M\t*\t0",
}.items():
    lines(f"bad_{tag}.sam", HDR, [f"ok\t0\tchr1\t9\t30\t50M\t*\t0\t0\t{S}\t*", line])
