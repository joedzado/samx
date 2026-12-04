"""Write the SAM/FASTA sources for the `samx fixmate` and `samx markdup` fixtures (see make.sh, which
converts them with the reference samtools). Deterministic: a fixed LCG, no `random` module.

fixmate inputs are grouped by read name with mate fields left stale or empty; markdup inputs are
made from dups_raw.sam by samtools fixmate -m and samtools sort in make.sh."""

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


def seq(n: int) -> str:
    return "".join("ACGT"[rnd(4)] for _ in range(n))


def qual(n: int, lo: int = 2, span: int = 39) -> str:
    return "".join(chr(33 + lo + rnd(span)) for _ in range(n))


def query_len(cigar: str) -> int:
    return sum(int(c[:-1]) for c in re.findall(r"\d+[MIS=X]", cigar))


def write(name: str, header: list[str], reads: list[str]) -> None:
    (out / name).write_text("".join(h + "\n" for h in header) + "".join(r + "\n" for r in reads))


REFS = [("chr1", 6000), ("chr2", 5000), ("chr3", 400)]
ref_seq = {n: seq(ln) for n, ln in REFS}
with open(out / "ref.fa", "w") as f:
    for n, _ in REFS:
        s = ref_seq[n]
        f.write(f">{n}\n")
        for i in range(0, len(s), 60):
            f.write(s[i:i + 60] + "\n")
SQ = [f"@SQ\tSN:{n}\tLN:{ln}" for n, ln in REFS]


def rec(name, flag, rname="*", pos=0, mapq=0, cigar="*", rnext="*", pnext=0, tlen=0, sq=None,
        ql=None, tags=(), qlo=2, qspan=39):
    if sq is None:
        n = query_len(cigar) if cigar != "*" else 30
        sq = seq(n)
    if ql is None:
        ql = qual(len(sq), qlo, qspan)
    return "\t".join([name, str(flag), rname, str(pos), str(mapq), cigar, rnext, str(pnext),
                      str(tlen), sq, ql, *tags])


# ---- fixmate: pairs.sam ---------------------------------------------------------------------
P, PP, U, MU, R, MR, R1, R2, SEC, QC, DUP, SUP = 1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048

reads: list[str] = []


def pair(name, a, b, extra_a=(), extra_b=(), fa=0, fb=0, stale=False):
    """a/b = (rname, pos, cigar, rev, mapq) or None for an unmapped read."""
    out_ = []
    for i, (me, mate, extra, fx) in enumerate([(a, b, extra_a, fa), (b, a, extra_b, fb)]):
        flag = P | (R1 if i == 0 else R2) | fx
        if me is None:
            flag |= U
            # unmapped reads placed at the mate when it is mapped, else unplaced
            rname, pos, cigar, mq = (mate[0], mate[1], "*", 0) if mate else ("*", 0, "*", 0)
            rev = False
        else:
            rname, pos, cigar, rev, mq = me
        if rev:
            flag |= R
        rnext, pnext, tlen = ("*", 0, 0)
        if stale:
            rnext, pnext, tlen = ("=", 1, 999)
            flag |= MR | PP
        sq = seq(query_len(cigar)) if cigar != "*" else seq(40)
        out_.append(rec(name, flag, rname, pos, mq, cigar, rnext, pnext, tlen, sq=sq, tags=extra))
    return out_


def cig(n=50):
    return f"{n}M"


# Plain FR / RF / FF / RR pairs, some overlapping, some far apart.
reads += pair("p01", ("chr1", 100, "50M", False, 60), ("chr1", 300, "50M", True, 60))
reads += pair("p02", ("chr1", 300, "50M", True, 60), ("chr1", 100, "50M", False, 60))  # R1 right
reads += pair("p03", ("chr1", 500, "50M", True, 40), ("chr1", 700, "50M", False, 30))  # RF
reads += pair("p04", ("chr1", 900, "50M", False, 20), ("chr1", 950, "50M", False, 25))  # FF
reads += pair("p05", ("chr1", 1200, "50M", True, 20), ("chr1", 1210, "50M", True, 25))  # RR
reads += pair("p06", ("chr1", 1400, "5S40M5S", False, 60), ("chr1", 1405, "3H45M2S", True, 60))
reads += pair("p07", ("chr1", 1600, "20M10I20M", False, 60), ("chr1", 1580, "10M5D40M", True, 60))
reads += pair("p08", ("chr1", 1800, "50M", False, 60), ("chr2", 200, "50M", True, 60))  # diff chr
reads += pair("p09", ("chr1", 2000, "50M", False, 60), ("chr1", 2000, "50M", True, 60))  # same pos
reads += pair("p10", ("chr1", 2200, "50M", True, 60), ("chr1", 2200, "50M", False, 60))
reads += pair("p11", ("chr1", 2400, "50M", False, 60), None)  # mate unmapped
reads += pair("p12", None, ("chr2", 900, "50M", True, 33))
reads += pair("p13", None, None)  # both unmapped
reads += pair("p14", ("chr1", 2600, "50M", False, 60), ("chr1", 2650, "50M", True, 60), stale=True)
reads += pair("p15", ("chr2", 100, "30M", False, 0), ("chr2", 4000, "30M", True, 7))  # far
# Existing MC/MQ/ms/ct tags of other types are replaced in place or re-added.
reads += pair("p16", ("chr2", 300, "50M", False, 60), ("chr2", 350, "50M", True, 60),
              extra_a=("MC:Z:10M", "MQ:i:3", "ms:i:5", "XA:Z:x"), extra_b=("MQ:Z:bad", "ct:Z:old"))
reads += pair("p17", ("chr2", 500, "50M", False, 60), ("chr2", 560, "50M", True, 60),
              extra_a=("MQ:i:100000",), extra_b=("MQ:A:x", "MC:i:5"))
# QC fail and duplicate flags pass through.
reads += pair("p18", ("chr2", 700, "50M", False, 60), ("chr2", 760, "50M", True, 60), fa=QC, fb=DUP)
# Secondary and supplementary alignments inside a template.
a = pair("p19", ("chr2", 1000, "30M20S", False, 60), ("chr2", 1100, "50M", True, 60),
         extra_a=("SA:Z:chr1,3000,+,30S20M,60,0;",))
reads += [a[0],
          rec("p19", P | R1 | SUP, "chr1", 3000, 60, "30H20M", tags=("SA:Z:chr2,1000,+,30M20S,60,0;",)),
          rec("p19", P | R1 | SEC, "chr2", 1500, 0, "50M"),
          a[1],
          rec("p19", P | R2 | SEC | R, "chr1", 3100, 0, "50M")]
a = pair("p20", ("chr2", 1300, "50M", False, 60), ("chr2", 1400, "25M25S", True, 60))
reads += [a[0], a[1], rec("p20", P | R2 | SUP | R, "chr3", 50, 60, "25H25M")]
# Orphans: paired flag set but the mate is missing; unpaired reads; a lone secondary.
reads.append(rec("o01", P | R1 | MR | PP, "chr2", 1600, 60, "50M", "=", 1700, 150))
reads.append(rec("o02", P | R2 | R, "chr2", 1650, 60, "50M", "chr1", 5, -3))
reads.append(rec("s01", 0, "chr2", 1700, 60, "50M", "chr1", 5, 7))
reads.append(rec("s02", R, "chr2", 1750, 60, "50M"))
reads.append(rec("s03", U, "*", 0, 0, "*"))
reads.append(rec("s04", SEC, "chr2", 1800, 0, "50M"))
# Three primary reads with one name: pairs are formed by order only.
reads += [rec("t01", P | R1, "chr2", 2000, 60, "50M"), rec("t01", P | R2 | R, "chr2", 2100, 60, "50M"),
          rec("t01", P | R1, "chr2", 2200, 60, "50M")]
# Sanitizer targets: pos past the end, alignment running off the end, unmapped with alignment
# fields, CIGAR with =/X, duplicated and zero-length operators, placed but tid-less.
reads += pair("z01", ("chr3", 380, "50M", False, 60), ("chr3", 300, "50M", True, 60))  # trim
reads += pair("z02", ("chr3", 401, "50M", False, 60), ("chr3", 200, "50M", True, 60))  # past end
reads.append(rec("z03", U, "chr3", 100, 30, "40M", tags=("NM:i:1", "MD:Z:40", "XS:i:2", "SM:i:3")))
reads += pair("z04", ("chr1", 3200, "10=1X20=4S", False, 60), ("chr1", 3300, "5M5M0I10M5D5D", True, 60))
reads.append(rec("z05", 0, "*", 50, 0, "*"))
reads += pair("z06", ("chr3", 390, "5S20M3I10M", False, 60), ("chr3", 360, "50M", True, 60))
reads.append(rec("z07", 0, "chr3", 395, 60, "3H10M2D10M2H"))
reads += pair("z08", ("chr1", 3400, "2M0D3M", False, 60), ("chr1", 3401, "0M50M", True, 60))
# Long read name groups by full name only.
reads += pair("p21" + "x" * 200, ("chr1", 3600, "50M", False, 60), ("chr1", 3700, "50M", True, 60))
reads += pair("p21" + "x" * 199 + "y", ("chr1", 3600, "50M", False, 60), ("chr1", 3700, "50M", True, 60))
# Base modifications (MM/ML), with hard clips and reverse strand; malformed ones.
s = "ACGCGTACGATCGCGTTACGCAGCATCGACG"
reads += [rec("m01", P | R1, "chr1", 4000, 60, f"{len(s)}M", sq=s,
              tags=("MM:Z:C+m,0,1,0;", "ML:B:C,200,100,50")),
          rec("m01", P | R2 | R, "chr1", 4100, 60, f"{len(s)}M", sq=s,
              tags=("MM:Z:C+m?,1,0;G-h.,0;", "ML:B:C,10,20,30", f"MN:i:{len(s)}")),
          rec("m01", P | R1 | SUP, "chr2", 2500, 60, f"5H{len(s) - 5}M", sq=s[5:],
              tags=("MM:Z:C+m,0,1,0;", "ML:B:C,200,100,50")),
          rec("m01", P | R2 | SUP | R, "chr2", 2600, 60, f"{len(s) - 4}M4H", sq=s[:-4],
              tags=("MM:Z:C+m?,1,0;G-h.,0;", "ML:B:C,10,20,30", f"MN:i:{len(s)}"))]
reads += [rec("m02", P | R1, "chr1", 4200, 60, f"{len(s)}M", sq=s, tags=("Mm:Z:C+m,0,1;", "Ml:B:C,1,2")),
          rec("m02", P | R2 | R, "chr1", 4300, 60, f"{len(s)}M", sq=s, tags=("MM:Z:C+m,99;", "ML:B:C,1")),
          rec("m02", P | R1 | SUP, "chr2", 2700, 60, f"10H{len(s) - 10}M", sq=s[10:],
              tags=("Mm:Z:C+m,0,1;", "Ml:B:C,1,2", "Mn:i:31"))]
reads += [rec("m03", P | R1, "chr1", 4400, 60, f"{len(s)}M", sq=s, tags=("MM:Z:N+n,0,0;",)),
          rec("m03", P | R2, "chr1", 4500, 60, f"{len(s)}M", sq=s, tags=("MM:Z:C+mh,0,1;", "ML:B:C,1,2,3,4")),
          rec("m03", P | R1 | SUP | R, "chr2", 2800, 60, f"3H{len(s) - 3}M", sq=s[3:],
              tags=("MM:Z:C+mh,0,1;", "ML:B:C,1,2,3,4", f"MN:i:{len(s)}"))]

# ---- base modifications without MN on the supplementary reads (fixmate -M) --------------------
COMP = str.maketrans("ACGTN", "TGCAN")


def revcomp(x: str) -> str:
    return x.translate(COMP)[::-1]


bm: list[str] = []
# supplementary before its primary: samtools -M corrupts its aux data (checked byte for byte)
bm_supfirst: list[str] = []
# multi-code entries (C+mh): samtools -M also corrupts the trimmed supplementary; kept out of
# basemods.sam (SAM output would fail) and checked byte for byte in basemods_supfirst.sam
QUIRKY = {2}
L = 40
for i, (mm, ml, sup_rev, prim_rev, a, b) in enumerate([
        ("C+m,0,1,0;", "200,100,50", False, False, 5, 0),
        ("C+m,1,0;", "10,20", True, True, 3, 4),
        ("C+mh,0,1;", "1,2,3,4", False, False, 7, 2),
        ("C+m?,1,0;G-h.,0;", "10,20,30", False, False, 2, 6),
        ("C+m,0,1;", None, False, False, 4, 4),
        ("N+n,0,3,1;", "5,6,7", True, False, 6, 1),
        ("C+m,2;", "9", False, True, 10, 10),
        ("C+m.,3;", None, False, False, 1, 1),
        ("A+a.,0,0;T-t,1;", "1,2,3", True, True, 0, 5)]):
    name = f"b{i:02d}"
    sq = "ACGCGTACGATCGCGTTACGCAGCATCGACGTCAGCATGC"[:L]
    lower = i == 4
    mmt, mlt = ("Mm", "Ml") if lower else ("MM", "ML")
    tags = [f"{mmt}:Z:{mm}"] + ([f"{mlt}:B:C,{ml}"] if ml else [])
    prim_seq = revcomp(sq) if prim_rev else sq
    primary = rec(name, P | R1 | (R if prim_rev else 0), "chr1", 5000 + i * 50, 60, f"{L}M", sq=prim_seq,
                  tags=tuple(tags))
    mate = rec(name, P | R2 | (0 if prim_rev else R), "chr1", 5200 + i * 50, 60, "30M", tags=("MM:Z:C+m,0;", "ML:B:C,7"))
    stored = revcomp(sq) if sup_rev else sq
    sup_seq = stored[a:L - b] if b else stored[a:]
    cg = (f"{a}H" if a else "") + f"{len(sup_seq)}M" + (f"{b}H" if b else "")
    sup = rec(name, P | R1 | SUP | (R if sup_rev else 0), "chr2", 3000 + i * 40, 60, cg, sq=sup_seq,
              tags=tuple(tags))
    sec = rec(name, P | R1 | SEC | (R if prim_rev else 0), "chr2", 3500 + i * 40, 0, f"{L - a}M{a}H" if a else f"{L}M",
              sq=prim_seq[:L - a] if a else prim_seq, tags=tuple(tags))
    if i not in QUIRKY:
        bm += [primary, sup, sec, mate]
    bm_supfirst.extend([sup, primary, mate, sec])

grp_hdr = ["@HD\tVN:1.6\tSO:unsorted\tGO:query", *SQ, "@PG\tID:bwa\tPN:bwa\tVN:0.7", "@CO\tfixmate fixture"]
write("pairs.sam", grp_hdr, reads)
# CRAM source: no records past the reference end (htslib cannot decode those from CRAM).
write("pairs_cramsrc.sam", grp_hdr, [r for r in reads if not r.startswith("z")])
write("pairs_qsort.sam", ["@HD\tVN:1.6\tSO:queryname", *SQ], reads)
write("pairs_coord.sam", ["@HD\tVN:1.6\tSO:coordinate", *SQ], reads[:6])
write("pairs_nohd.sam", SQ, reads[:8])
write("pairs_hdlate.sam", [*SQ, "@HD\tVN:1.6\tSO:unsorted", "@PG\tID:x\tPN:x"], reads[:8])
write("pairs_noref.sam", ["@HD\tVN:1.6"], [rec("u1", P | R1 | U, sq="ACGT", ql="IIII"),
                                            rec("u1", P | R2 | U, sq="ACGT", ql="IIII")])
write("empty.sam", grp_hdr, [])
write("basemods.sam", grp_hdr, bm)
write("basemods_supfirst.sam", grp_hdr, bm_supfirst)

# ---- markdup: dups_raw.sam ------------------------------------------------------------------
# Read names are Illumina style INST:RUN:FC:LANE:TILE:X:Y with an 8th UMI field for some.
dreads: list[str] = []
def iname(lane, tile, x, y, umi=None, inst=0):
    """INST:RUN:FC:LANE:TILE:X:Y[:UMI]; everything before X must match for optical duplicates."""
    base = f"M{inst}:7:FC{inst % 2}:{lane}:{tile}:{x}:{y}"
    return base if umi is None else f"{base}:{umi}"


def dpair(name, a, b, qa=(2, 39), qb=(2, 39), tags_a=(), tags_b=(), fa=0, fb=0):
    out_ = []
    for i, (me, mate, q, tags, fx) in enumerate([(a, b, qa, tags_a, fa), (b, a, qb, tags_b, fb)]):
        flag = P | (R1 if i == 0 else R2) | fx
        if me is None:
            flag |= U
            rname, pos, cigar, mq, rev = mate[0], mate[1], "*", 0, False
        else:
            rname, pos, cigar, rev = me
            mq = 60
        if rev:
            flag |= R
        sq = seq(query_len(cigar)) if cigar != "*" else seq(50)
        out_.append(rec(name, flag, rname, pos, mq, cigar, sq=sq, qlo=q[0], qspan=q[1], tags=tags))
    return out_


def single(name, a, q=(2, 39), tags=(), fx=0):
    rname, pos, cigar, rev = a
    sq = seq(query_len(cigar))
    return [rec(name, fx | (R if rev else 0), rname, pos, 60, cigar, sq=sq, qlo=q[0], qspan=q[1], tags=tags)]


RG = ["rgA", "rgB", "rgC"]
# Clusters of duplicate pairs: same unclipped 5' ends, clipping varied, differing qualities.
for c in range(40):
    chrom = "chr1" if c < 28 else "chr2"
    base = 100 + c * 150 if c < 28 else 100 + (c - 28) * 300
    ins = 150 + (c % 5) * 30
    k = 1 + (c % 4)  # copies
    tile = 1101 + (c % 3)
    for j in range(k):
        clip = (j % 3) * 2
        ca = f"{clip}S{50 - clip}M" if clip else "50M"
        cb = f"{50 - clip}M{clip}S" if clip else "50M"
        orient = c % 4
        ra, rb = [(False, True), (True, False), (False, False), (True, True)][orient]
        pa = base + clip
        pb = base + ins
        if rb and cb.endswith("S"):
            pass
        x, y = 1000 + (j * 37 if c % 2 else j * 3000), 2000 + (j * 41 if c % 3 else j * 5000)
        umi = ["AACC", "AACC", "GGTT", "AAC+N"][j % 4] if c % 5 == 0 else None
        name = iname(c, tile, x, y, umi, inst=c % 3)
        rg = RG[(c + j) % 3] if c % 7 else RG[0]
        q = (2, 39) if j != 1 else (30, 5)
        if c % 6 == 0 and j == 2:
            q = (30, 5)  # tie candidates with the same quality profile
        tags = (f"RG:Z:{rg}", f"BC:Z:{['AC', 'GT'][j % 2] if c % 4 == 1 else 'AC'}")
        fx = QC if c % 9 == 0 and j == 0 else 0
        if c % 11 == 3 and j == 0:
            fx |= DUP
            tags = (*tags, "dt:Z:SQ", "do:Z:prev")
        dreads += dpair(name, ("chr1" if c < 28 else "chr2", pa, ca, ra), (chrom, pb, cb, rb),
                        qa=q, qb=q, tags_a=tags, tags_b=tags, fa=fx, fb=fx)
        if c % 8 == 2 and j == 1:
            # supplementary and secondary for -S
            dreads.append(rec(name, P | R1 | SUP, "chr2", 4000 + c, 60, "20H30M",
                              tags=(f"RG:Z:{rg}", "SA:Z:chr1,1,+,20M30S,60,0;")))
            dreads.append(rec(name, P | R2 | SEC | R, "chr2", 4100 + c, 0, "50M", tags=(f"RG:Z:{rg}",)))
# Single-end reads, single vs pair collisions, and pairs with an unmapped mate.
for c in range(12):
    base = 4200 + c * 60
    for j in range(1 + c % 3):
        name = iname(100 + c, 2101, 500 + j * 10, 600 + j * 10)
        rev = c % 2 == 1
        cg = "50M" if not j else ("3S47M" if not rev else "47M3S")
        pos = base + (3 if (j and not rev) else 0)
        dreads += single(name, ("chr1", pos, cg, rev), q=(2, 39) if j != 2 else (20, 1),
                         tags=(f"RG:Z:{RG[j % 3]}",))
    if c % 3 == 0:
        name = iname(200 + c, 2102, 10, 10)
        dreads += dpair(name, ("chr1", base, "50M", c % 2 == 1), ("chr1", base + 200, "50M", True))
    if c % 4 == 1:
        name = iname(300 + c, 2103, 10, 10)
        dreads += dpair(name, ("chr1", base, "50M", c % 2 == 1), None)
# Exact ties (same qualities): broken by read name.
for j in range(3):
    name = f"tie{2 - j}:1:1:1:1101:{100 + j}:{100 + j}"
    sq = "ACGT" * 12 + "AC"
    dreads.append(rec(name, P | R1, "chr2", 3000, 60, "50M", sq=sq, ql="I" * 50))
    dreads.append(rec(name, P | R2 | R, "chr2", 3200, 60, "50M", sq=sq, ql="I" * 50))
    dreads.append(rec(f"stie{j}", 0, "chr2", 3500, 60, "50M", sq=sq, ql="5" * 50))
# Different-chromosome pairs that duplicate each other.
for j in range(3):
    name = iname(400, 1101, 50 + j * 20, 50 + j * 20)
    dreads += dpair(name, ("chr2", 3700, "50M", False), ("chr1", 5800, "50M", True))
# Names the coordinate parser cannot read; a fully unmapped pair at the end.
for j in range(2):
    nm = f"oddname{j}"
    dreads += dpair(nm, ("chr2", 3900, "50M", False), ("chr2", 4050, "50M", True))
dreads += dpair("unm1", None, None) if False else [rec("unm1", P | R1 | U | MU, sq=seq(20)),
                                                   rec("unm1", P | R2 | U | MU, sq=seq(20))]

dhdr = ["@HD\tVN:1.6\tSO:unsorted", *SQ, *[f"@RG\tID:{r}\tSM:s\tLB:lib{r[-1]}" for r in RG],
        "@PG\tID:bwa\tPN:bwa\tVN:0.7"]
write("dups_raw.sam", dhdr, dreads)
write("dups_norg_raw.sam", ["@HD\tVN:1.6\tSO:unsorted", *SQ], [
    "\t".join(f for f in r.split("\t") if not f.startswith("RG:")) for r in dreads])
write("dups_duprg_raw.sam", ["@HD\tVN:1.6\tSO:unsorted", *SQ, "@RG\tID:rgA", "@RG\tID:rgA\tSM:x"],
      dreads[:40])


def rgx_name(name: str) -> str:
    """Illumina names become LANE_tileTILE_FCn-xX-yY[-uUMI]; others get a fixed tile part."""
    f = name.split(":")
    if len(f) >= 7 and f[0].startswith("M"):
        out_ = f"L{f[3]}{f[0]}_tile{f[4]}_{f[2]}-x{f[5]}-y{f[6]}"
        return out_ + (f"-u{f[7]}" if len(f) > 7 else "")
    return f"{name.replace(':', '.')}_tile9_FC0-x5-y5"


def renamed(r: str) -> str:
    f = r.split("\t")
    return "\t".join([rgx_name(f[0]), *f[1:]])


write("dups_rgx_raw.sam", dhdr, [renamed(r) for r in dreads])
