"""Write the SAM/FASTA sources for the `samx split` fixtures (see make.sh, which converts them with
the reference samtools). Deterministic: a fixed LCG, no `random` module."""

import sys
from pathlib import Path

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)

state = 20261205


def rnd(n: int) -> int:
    global state
    state = (state * 6364136223846793005 + 1442695040888963407) % (1 << 64)
    return (state >> 33) % n


REFS = [("chr1", 1000), ("chr2", 2000), ("chr3", 500)]
ref_seq = {n: "".join("ACGT"[rnd(4)] for _ in range(l)) for n, l in REFS}


def sq() -> list[str]:
    return [f"@SQ\tSN:{n}\tLN:{l}" for n, l in REFS]


def write(name: str, header: list[str], reads: list[str]) -> None:
    (out / name).write_text("\n".join(header + reads) + "\n")


def read(i: int, rg: str | None, tags: list[str], flag: int = 0) -> str:
    chrom = REFS[(i // 10) % 3][0]
    pos = 1 + (i % 10) * 20
    seq = ref_seq[chrom][pos - 1 : pos + 29]
    qual = "".join(chr(35 + (i * 3 + k) % 38) for k in range(30))
    f = [f"r{i:03d}", str(flag), chrom, str(pos), "60", "30M", "*", "0", "0", seq, qual]
    if rg is not None:
        f.append(rg)
    f.extend(tags)
    return "\t".join(f)


INTS = [5, -3, 300, -300, 70000, -70000, 4000000000, 0, 127, 128, -128, 255, 256, 5]
STRS = ["alpha", "beta", "gamma", "alpha", "delta", "beta", "p%q", "a-b", "x.y"]
HEXES = ["1AE3", "FF", "00ab"]


def main_tags(i: int) -> list[str]:
    t = []
    if i % 7 != 3:
        t.append(f"XI:i:{INTS[i % len(INTS)]}")
    if i % 7 != 5:
        t.append(f"XS:Z:{STRS[i % len(STRS)]}")
    t.append(f"XC:A:{'xy'[i % 2]}")
    t.append(f"XF:f:{1.5 * (i % 3)}")
    if i % 4 == 0:
        t.append(f"XH:H:{HEXES[i % 3]}")
    if i % 5 == 0:
        t.append("XB:B:c,1,2")
    if i % 6 == 0:
        t.append("XE:Z:")
    return t


HD = "@HD\tVN:1.6\tSO:coordinate"
RGS = ["@RG\tID:rgA\tSM:sA\tPL:ILLUMINA", "@RG\tID:rgB\tSM:sB\tLB:libB", "@RG\tID:rgC"]
PG = ["@PG\tID:bwa\tPN:bwa\tVN:0.7.17\tCL:bwa mem ref.fa r.fq", "@CO\tsplit test data"]

rg_cycle = ["rgA", "rgB", "rgA", "rgA", "rgB", "rgA", "rgB", "rgB", "rgA", "rgB"]

# Main fixture: three RGs in the header (the last has no reads), every tag type.
reads = [read(i, f"RG:Z:{rg_cycle[i % 10]}", main_tags(i)) for i in range(30)]
write("rg.sam", [HD, *sq(), *RGS, *PG], reads)

# Reads without an RG, with an RG the header lacks, and RG tags of other types.
extra = [
    read(0, "RG:Z:rgA", ["XS:Z:alpha"]),
    read(1, None, ["XS:Z:beta"]),
    read(2, "RG:Z:other", ["XS:Z:alpha"]),
    read(3, "RG:i:5", ["XS:Z:gamma"]),
    read(4, "RG:A:x", ["XS:Z:beta"]),
    read(5, "RG:Z:rgB", ["XS:Z:gamma"]),
    read(6, "RG:Z:other", ["XS:Z:gamma"]),
    read(7, None, []),
]
write("mixed.sam", [HD, *sq(), *RGS[:2], "@RG\tID:5\tSM:five", *PG], extra)

# Only unknown or missing RGs: errors without -u.
write("unknown_rg.sam", [HD, *sq(), *RGS[:2]], [extra[0], extra[2]])
write("no_rg_tag.sam", [HD, *sq(), *RGS[:2]], [extra[0], extra[1]])

# No @RG lines at all.
write(
    "norg_hdr.sam",
    [HD, *sq(), *PG],
    [read(i, f"RG:Z:{rg_cycle[i % 10]}", main_tags(i)) for i in range(6)],
)
write("norg_hdr_notag.sam", [HD, *sq(), *PG], [read(i, None, main_tags(i)) for i in range(6)])
write("norg_empty.sam", [HD, *sq(), *PG], [])

# No reads.
write("empty.sam", [HD, *sq(), *RGS, *PG], [])

# One read group only.
write("one_rg.sam", [HD, *sq(), RGS[0]], [read(i, "RG:Z:rgA", main_tags(i)) for i in range(8)])

# Sequential processing (SS:unsorted:<tag>:...): reads grouped by RG, an RG seen again later,
# one the header lacks, one without RG.
seq_rg = ["rgA", "rgA", "rgA", "rgB", "rgB", "rgA", "ghost", "ghost", None, "rgB"]
write(
    "sorted_rg.sam",
    ["@HD\tVN:1.6\tSO:unsorted\tGO:query\tSS:unsorted:RG:query", *sq(), *RGS[:2], *PG],
    [read(i, f"RG:Z:{g}" if g else None, [f"XS:Z:{STRS[i % 3]}"]) for i, g in enumerate(seq_rg)],
)
seq_s = ["alpha", "alpha", "alpha", "beta", "beta", "alpha", None, "gamma", "gamma", "beta"]
write(
    "sorted_tag.sam",
    ["@HD\tVN:1.6\tSO:unsorted\tSS:unsorted:XS:coordinate", *sq(), *RGS[:2], *PG],
    [read(i, f"RG:Z:{rg_cycle[i % 10]}", [f"XS:Z:{s}"] if s else []) for i, s in enumerate(seq_s)],
)

# More tag values than -M allows.
write(
    "many.sam",
    [HD, *sq(), *RGS[:2]],
    [read(i, f"RG:Z:{rg_cycle[i % 10]}", [f"XS:Z:v{i % 7}", f"XI:i:{i % 7}"]) for i in range(21)],
)

# Header lines in an odd order (@HD not first).
write(
    "hdrorder.sam",
    [
        "@CO\tfirst comment",
        "@SQ\tSN:chr1\tLN:1000",
        "@PG\tID:p1\tPN:one",
        RGS[0],
        HD,
        "@CO\tsecond comment",
        RGS[1],
        "@SQ\tSN:chr2\tLN:2000",
        "@SQ\tSN:chr3\tLN:500",
        "@PG\tID:p2\tPN:two\tPP:p1",
    ],
    [read(i, f"RG:Z:{rg_cycle[i % 2]}", [f"XS:Z:{STRS[i % 3]}"]) for i in range(10)],
)

# Repeated @RG ID, an @RG without ID.
write(
    "dup_rg.sam",
    [HD, *sq(), "@RG\tID:rgA\tSM:first", "@RG\tID:rgB", "@RG\tID:rgA\tSM:second"],
    [read(i, f"RG:Z:{rg_cycle[i % 2]}", []) for i in range(6)],
)
write("noid_rg.sam", [HD, *sq(), "@RG\tSM:x", "@RG\tID:rgA"], [read(0, "RG:Z:rgA", [])])

# Read group IDs that make awkward file names.
write(
    "odd_ids.sam",
    [HD, *sq(), "@RG\tID:a.b", "@RG\tID:g_1", "@RG\tID:50%"],
    [read(i, f"RG:Z:{['a.b', 'g_1', '50%'][i % 3]}", []) for i in range(9)],
)
write("empty_id_rg.sam", [HD, *sq(), "@RG\tID:", "@RG\tID:rgA"], [read(0, "RG:Z:rgA", [])])
write("slash_id.sam", [HD, *sq(), "@RG\tID:no/such/dir"], [read(0, "RG:Z:no/such/dir", [])])

# Headers for -h: compatible, wrong number of references, wrong length.
write("hdr_ok.sam", [HD, *sq(), "@RG\tID:replacement", "@CO\tunaccounted header"], [])
write("hdr_nref.sam", [HD, *sq()[:2]], [])
write(
    "hdr_len.sam",
    [HD, "@SQ\tSN:chr1\tLN:1000", "@SQ\tSN:chr2\tLN:2001", "@SQ\tSN:chr3\tLN:500"],
    [],
)
write(
    "hdr_order.sam",
    [HD, "@SQ\tSN:chr2\tLN:2000", "@SQ\tSN:chr1\tLN:1000", "@SQ\tSN:chr3\tLN:500"],
    [],
)

(out / "garbage.txt").write_text("this is not a SAM file\nat all\n")
(out / "ref.fa").write_text(
    "".join(f">{n}\n{ref_seq[n]}\n" for n, _ in REFS)
)
