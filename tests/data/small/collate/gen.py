"""Write the SAM/FASTA sources for the `samx collate` fixtures (make.sh converts and sorts them
with the reference samtools). Deterministic: a fixed LCG, no `random` module.

- pairs: coordinate-sortable pairs with secondary/supplementary records, singletons, reads with
  both or neither of READ1/READ2, unmapped pairs, repeated names, names whose X31 hashes collide
  (so the bucket sort compares names), aux tags and a read group.
- many: 12000 short records under ~5000 names, for bucket order with few and many buckets.
- ties: one name repeated 300 times with equal sort keys (the unstable introsort decides their
  order) mixed with colliding names.
- hiname: names with bytes >= 0x80 (htslib's signed-char hashing); SAM input of these is only
  read by htslib, so it is converted to BAM by make.sh.
- nohd / hdmid / hdronly / bad: header variants and a malformed record.
"""

import sys
from pathlib import Path

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)

state = 20251205


def rnd(n: int) -> int:
    global state
    state = (state * 6364136223846793005 + 1442695040888963407) % (1 << 64)
    return (state >> 33) % n


def seq(n: int) -> str:
    return "".join("ACGT"[rnd(4)] for _ in range(n))


def qual(n: int) -> str:
    return "".join(chr(33 + 2 + rnd(38)) for _ in range(n))


LEN = {"chrA": 6000, "chrB": 4000}
with open(out / "ref.fa", "w") as f:
    for n, ln in LEN.items():
        s = seq(ln)
        f.write(f">{n}\n")
        for i in range(0, ln, 60):
            f.write(s[i:i + 60] + "\n")

SQ = [f"@SQ\tSN:{n}\tLN:{ln}" for n, ln in LEN.items()]
HD = "@HD\tVN:1.6\tSO:coordinate"


def write(name: str, header: list[str], reads: list[str]) -> None:
    with open(out / name, "w", newline="\n") as f:
        f.write("".join(h + "\n" for h in header) + "".join(r + "\n" for r in reads))


def rec(name, flag, ref="*", pos=0, mapq=0, cigar="*", rnext="*", pnext=0, tlen=0, n=None,
        tags=()):
    if n is None:
        n = 20 + rnd(21)
    if cigar == "*" and ref != "*" and not flag & 4:
        cigar = f"{n}M"
    return "\t".join([name, str(flag), ref, str(pos), str(mapq), cigar, rnext, str(pnext),
                      str(tlen), seq(n) if n else "*", qual(n) if n else "*", *tags])


def mapped_pair(name, ref, extra_tags=(), unmapped=None):
    """READ1/READ2 pair; `unmapped` = 1 or 2 makes that mate unmapped (placed at its mate)."""
    n1, n2 = 25 + rnd(15), 25 + rnd(15)
    p1 = 1 + rnd(LEN[ref] - 200)
    p2 = p1 + rnd(150)
    f1, f2 = 0x1 | 0x2 | 0x40 | 0x20, 0x1 | 0x2 | 0x80 | 0x10
    if unmapped == 1:
        f1, f2 = (0x1 | 0x4 | 0x40 | 0x20), (0x1 | 0x8 | 0x80 | 0x10)
        p1 = p2
    elif unmapped == 2:
        f1, f2 = (0x1 | 0x8 | 0x40), (0x1 | 0x4 | 0x80)
        p2 = p1
    tl = p2 + n2 - p1 if not unmapped else 0
    tags = (f"NM:i:{rnd(4)}", "RG:Z:grp1", *extra_tags)
    r1 = rec(name, f1, ref, p1, 0 if unmapped == 1 else 10 + rnd(50), "*", "=", p2, tl, n1, tags)
    r2 = rec(name, f2, ref, p2, 0 if unmapped == 2 else 10 + rnd(50), "*", "=", p1, -tl, n2,
             tags)
    return [r1, r2]


# X31 hash collisions: "Aa" and "BB" hash alike, so do all 4-letter words built from them.
COLLIDE = [a + b + c for a in ("Aa", "BB") for b in ("Aa", "BB") for c in ("Aa", "BB")]

# ---------------------------------------------------------------------------------------------
# pairs
reads = []
for i in range(700):
    name = f"pr{rnd(100000):05d}x{i}"
    ref = "chrA" if rnd(3) else "chrB"
    k = rnd(20)
    if k == 0:
        reads += mapped_pair(name, ref, unmapped=1)
    elif k == 1:
        reads += mapped_pair(name, ref, unmapped=2)
    elif k == 2:
        # both unmapped, unplaced
        reads.append(rec(name, 0x1 | 0x4 | 0x8 | 0x40))
        reads.append(rec(name, 0x1 | 0x4 | 0x8 | 0x80))
    elif k == 3:
        # pair plus a secondary of READ1 and a supplementary of READ2
        reads += mapped_pair(name, ref, (f"XA:Z:{ref},+{rnd(999)},20M,1;",))
        reads.append(rec(name, 0x1 | 0x40 | 0x100, ref, 1 + rnd(LEN[ref] - 100), 0))
        reads.append(rec(name, 0x1 | 0x80 | 0x800, ref, 1 + rnd(LEN[ref] - 100), 5, n=15))
    elif k == 4:
        # a lone READ1 (mate missing)
        reads.append(rec(name, 0x1 | 0x8 | 0x40, ref, 1 + rnd(LEN[ref] - 100), 30))
    elif k == 5:
        # unpaired read
        reads.append(rec(name, 0x10, ref, 1 + rnd(LEN[ref] - 100), 40))
    elif k == 6:
        # both READ1 and READ2 set, then neither (paired only)
        reads.append(rec(name, 0x1 | 0x40 | 0x80, ref, 1 + rnd(LEN[ref] - 100), 3))
        reads.append(rec(name + "n", 0x1, ref, 1 + rnd(LEN[ref] - 100), 3))
    elif k == 7:
        # three primaries named alike (two READ1)
        reads += mapped_pair(name, ref)
        reads.append(rec(name, 0x1 | 0x40, ref, 1 + rnd(LEN[ref] - 100), 7))
    else:
        reads += mapped_pair(name, ref)
for w in COLLIDE:
    reads += mapped_pair(w, "chrA")
    reads.append(rec(w, 0x1 | 0x40 | 0x100, "chrB", 1 + rnd(3000), 0))
write("pairs.src.sam", [HD, *SQ, "@RG\tID:grp1\tSM:s1", "@PG\tID:gen\tPN:gen.py"], reads)

# ---------------------------------------------------------------------------------------------
# many: short reads, ~5000 names
reads = []
for i in range(5000):
    name = f"m{rnd(1 << 30):x}"
    ref = "chrA" if rnd(2) else "chrB"
    k = rnd(10)
    p = 1 + rnd(LEN[ref] - 50)
    if k < 6:
        reads.append(rec(name, 0x1 | 0x40, ref, p, 20, n=8))
        reads.append(rec(name, 0x1 | 0x80, ref, p + rnd(40), 20, n=8))
    elif k < 8:
        reads.append(rec(name, 0x1 | 0x40, ref, p, 20, n=8))
        reads.append(rec(name, 0x1 | 0x80, ref, p + rnd(40), 20, n=8))
        reads.append(rec(name, 0x1 | 0x40 | 0x800, ref, p + rnd(400), 20, n=6))
    else:
        reads.append(rec(name, 0x1 | 0x40 | 0x8, ref, p, 20, n=8))
write("many.src.sam", [HD, *SQ], reads)

# ---------------------------------------------------------------------------------------------
# ties: equal keys within one bucket
reads = []
for i in range(300):
    flag = [0x1 | 0x40 | 0x100, 0x1 | 0x80 | 0x100, 0x1 | 0x40 | 0x800][i % 3]
    reads.append(rec("tie", flag, "chrA", 1 + 10 * i, i % 60, n=10))
for i in range(40):
    w = COLLIDE[i % len(COLLIDE)]
    reads.append(rec(w, 0x1 | 0x40 | 0x100, "chrB", 1 + 20 * i, 1, n=10))
for i in range(30):
    reads.append(rec("tie2", 0x1 | 0x40, "chrB", 2000 + i, 9, n=10))
    reads.append(rec("tie2", 0x1 | 0x80, "chrB", 2500 + i, 9, n=10))
write("ties.src.sam", [HD, *SQ], reads)

# ---------------------------------------------------------------------------------------------
# hiname: high bytes in names (htslib hashes them as signed char)
reads = []
for i in range(400):
    hi = bytes([0x80 + rnd(128) for _ in range(1 + rnd(3))]).decode("latin-1")
    name = f"h{i % 97}{hi}{rnd(50)}"
    reads.append(rec(name, 0x1 | 0x40, "chrA", 1 + rnd(5000), 20, n=12))
    reads.append(rec(name, 0x1 | 0x80, "chrA", 1 + rnd(5000), 20, n=12))
with open(out / "hiname.src.sam", "w", encoding="latin-1", newline="\n") as f:
    f.write("".join(h + "\n" for h in [HD, *SQ]) + "".join(r + "\n" for r in reads))

# ---------------------------------------------------------------------------------------------
# header variants
small = []
for i in range(30):
    small += mapped_pair(f"s{i}", "chrA")
write("nohd.sam", SQ, small[:40])
write("hdmid.sam", [SQ[0], "@HD\tVN:1.4\tSO:coordinate\tSS:x\tGO:none", SQ[1], "@CO\tc"],
      small[:30])
write("hdronly.sam", ["@HD\tVN:1.5\tSO:queryname", *SQ, "@CO\tno reads"], [])
write("bad.sam", [HD, *SQ], small[:12] + ["broken\tline\twith\ttoo few fields"] + small[12:20])
