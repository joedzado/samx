"""Write the SAM/FASTA/BED sources for the `samx depth` / `samx coverage` fixtures (make.sh converts
them with the reference samtools). Deterministic: a fixed LCG, no `random` module."""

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


def rlen(cigar: str) -> int:
    return sum(int(c[:-1]) for c in re.findall(r"\d+[MDN=X]", cigar))


REFS = [("chr1", 6000), ("chr2", 1500), ("chr3", 800), ("chrM", 120)]


def header(refs=REFS, so="coordinate"):
    h = [f"@HD\tVN:1.6\tSO:{so}"]
    h += [f"@SQ\tSN:{n}\tLN:{ln}" for n, ln in refs]
    return h


def cigar_for(L: int, long_skip: bool = False) -> str:
    """A CIGAR with query length L, drawn from a mix of shapes."""
    a = 5 + rnd(max(1, L - 15))
    shapes = [
        lambda: f"{L}M",
        lambda: f"{L}M",
        lambda: f"{a}S{L - a}M",
        lambda: f"{a}M{1 + rnd(12)}D{L - a}M",
        lambda: f"{a}M{20 + rnd(300)}N{L - a}M",
        lambda: f"{a}M{1 + min(4, L - a - 1)}I{L - a - 1 - min(4, L - a - 1)}M" if L - a > 6 else f"{L}M",
        lambda: f"{1 + rnd(9)}H{L}M{1 + rnd(5)}H",
        lambda: f"{a}={min(3, L - a)}X{L - a - min(3, L - a)}=" if L - a > 3 else f"{L}=",
        lambda: f"{a}M2P1I{L - a - 1}M",
        lambda: f"{a}M{1 + rnd(3)}D{1 + rnd(3)}D{L - a}M",
        lambda: f"{a}S{L - a - 3}M3S" if L - a > 5 else f"{L}M",
        lambda: f"{a}M2I{1 + rnd(4)}D{L - a - 2}M" if L - a > 3 else f"{L}M",
    ]
    if long_skip:
        return f"{a}M{2500 + rnd(3000)}N{L - a}M"
    return pick(shapes)()


def mk(name, flag, rname, pos, mapq, cigar, rnext, pnext, tlen, s, q):
    return [name, str(flag), rname, str(pos), str(mapq), cigar, rnext, str(pnext), str(tlen), s, q]


MAPQS = [0, 3, 10, 20, 30, 37, 42, 60, 255]


def sample(prefix: str, n_pairs: int, refs=REFS, extra_flags=True):
    """Paired reads on the first two references, mates often overlapping."""
    recs = []
    for i in range(n_pairs):
        name = f"{prefix}{i:04d}"
        tid = 0 if rnd(10) < 7 else 1
        rname, rl = refs[tid]
        L1 = 30 + rnd(70)
        L2 = 30 + rnd(70)
        pos1 = 1 + rnd(rl - 20)  # some run past the reference end
        pos2 = pos1 + rnd(140)
        c1 = cigar_for(L1, long_skip=(rnd(60) == 0 and tid == 0))
        c2 = cigar_for(L2)
        mq1, mq2 = pick(MAPQS), pick(MAPQS)
        q1 = "*" if rnd(25) == 0 else qual(L1)
        q2 = "*" if rnd(25) == 0 else qual(L2)
        f1, f2 = 0x1 | 0x40, 0x1 | 0x80
        if rnd(5):
            f1 |= 0x2
            f2 |= 0x2
        if rnd(2):
            f1 |= 0x10
            f2 |= 0x20
        else:
            f1 |= 0x20
            f2 |= 0x10
        kind = rnd(20)
        if extra_flags and kind == 0:
            f1 |= 0x400
            f2 |= 0x400
        elif extra_flags and kind == 1:
            f1 |= 0x200
        tlen = pos2 + rlen(c2) - pos1
        if kind == 2:
            # mate unmapped, placed at the read
            f1 |= 0x8
            f2 = (f2 | 0x4) & ~0x2 & ~0x10
            f1 &= ~0x2
            recs.append(mk(name, f1, rname, pos1, mq1, c1, "=", pos1, 0, seq(L1), q1))
            recs.append(mk(name, f2, rname, pos1, 0, "*", "=", pos1, 0, seq(L2), q2))
            continue
        if kind == 3:
            # mate on the other reference
            oname, orl = refs[1 - tid]
            op = 1 + rnd(orl - 100)
            f1 &= ~0x2
            f2 &= ~0x2
            recs.append(mk(name, f1, rname, pos1, mq1, c1, oname, op, 0, seq(L1), q1))
            recs.append(mk(name, f2, oname, op, mq2, c2, rname, pos1, 0, seq(L2), q2))
            continue
        recs.append(mk(name, f1, rname, pos1, mq1, c1, "=", pos2, tlen, seq(L1), q1))
        recs.append(mk(name, f2, rname, pos2, mq2, c2, "=", pos1, -tlen, seq(L2), q2))
        if extra_flags and rnd(30) == 0:
            c3 = cigar_for(L1)
            recs.append(mk(name, f1 | 0x100, rname, 1 + rnd(rl - 50), pick(MAPQS), c3, "=", pos2, 0, seq(qlen(c3)), qual(qlen(c3))))
        if extra_flags and rnd(30) == 0:
            c3 = f"{L1 // 2}H{L1 - L1 // 2}M"
            recs.append(mk(name, f2 | 0x800, rname, 1 + rnd(rl - 50), pick(MAPQS), c3, "=", pos1, 0, seq(qlen(c3)), qual(qlen(c3))))
    return recs


def sort_recs(recs, refs=REFS):
    order = {n: i for i, (n, _) in enumerate(refs)}
    return sorted(recs, key=lambda r: (order.get(r[2], 1 << 30), int(r[3])))


def write(name: str, hdr, recs) -> None:
    (out / name).write_text("".join(h + "\n" for h in hdr) + "".join("\t".join(r) + "\n" for r in recs))


# --- a.sam: the main sample ------------------------------------------------------------------
a = sample("a", 260)
# reads running past the end of chr2 (LN 1500)
a.append(mk("past1", 0, "chr2", 1480, 40, "50M", "*", 0, 0, seq(50), qual(50)))
a.append(mk("past2", 16, "chr2", 1499, 40, "10M5D10M", "*", 0, 0, seq(20), qual(20)))
# zero reference span (all soft clip), leading deletion, trailing insertion, padding
a.append(mk("zspan", 0, "chr1", 2000, 30, "25S", "*", 0, 0, seq(25), qual(25)))
a.append(mk("lead_del", 0, "chr1", 2100, 30, "3D20M", "*", 0, 0, seq(20), qual(20)))
a.append(mk("trail_ins", 0, "chr1", 2110, 30, "20M4I", "*", 0, 0, seq(24), qual(24)))
a.append(mk("lead_ins", 0, "chr1", 2120, 30, "4I20M", "*", 0, 0, seq(24), qual(24)))
a.append(mk("skip_end", 0, "chr1", 2130, 30, "10M30N", "*", 0, 0, seq(10), qual(10)))
# placed unmapped reads (flag 4 with a position), no mate
a.append(mk("pu1", 4, "chr1", 2200, 0, "*", "*", 0, 0, seq(40), qual(40)))
a.append(mk("pu2", 4, "chr1", 2201, 0, "30M", "*", 0, 0, seq(30), qual(30)))
# an unpaired read whose mate fields say paired-mate-at -1
a.append(mk("nomate", 0x1, "chr1", 2300, 25, "40M", "*", 0, 0, seq(40), qual(40)))
# low base qualities everywhere on one read
a.append(mk("lowq", 0, "chr1", 2400, 60, "40M", "*", 0, 0, seq(40), "#" * 40))
a = sort_recs(a)
# unplaced unmapped reads at the end
for i in range(3):
    a.append(mk(f"un{i}", 4, "*", 0, 0, "*", "*", 0, 0, seq(30), qual(30)))
write("a.sam", header(), a)

# --- b.sam: a second sample with the same header ------------------------------------------------
b = sort_recs(sample("b", 120))
write("b.sam", header(), b)

# --- c.sam: different header (chr2 first, other lengths, one extra reference) -------------------
C_REFS = [("chr2", 1500), ("chr1", 5000), ("chrZ", 300)]
c = sample("c", 60, refs=C_REFS)
c.append(mk("z1", 0, "chrZ", 10, 50, "60M", "*", 0, 0, seq(60), qual(60)))
c = sort_recs(c, C_REFS)
write("c.sam", header(C_REFS), c)

# --- deep.sam: many reads starting at one position (coverage -d / pileup maxcnt) ---------------
deep = []
for i in range(150):
    deep.append(mk(f"d{i:03d}", 0, "chr1", 100, 30 + rnd(30), "50M", "*", 0, 0, seq(50), qual(50)))
for i in range(40):
    deep.append(mk(f"e{i:03d}", 0, "chr1", 101 + rnd(3), 30, "40M", "*", 0, 0, seq(40), qual(40)))
for i in range(30):
    deep.append(mk(f"f{i:03d}", 0, "chr1", 120 + rnd(60), 30, "30M", "*", 0, 0, seq(30), qual(30)))
deep = sort_recs(deep)
write("deep.sam", header(), deep)

# --- seqstar.sam: SEQ and QUAL '*' (coverage warns, depth ignores qualities) --------------------
ss = []
for i in range(20):
    c1 = pick(["30M", "10M2D20M", "5S25M"])
    ss.append(mk(f"s{i:02d}", 0, "chr1", 50 + 7 * i, 40, c1, "*", 0, 0, "*", "*"))
for i in range(10):
    ss.append(mk(f"t{i:02d}", 0, "chr1", 60 + 9 * i, 40, "30M", "*", 0, 0, seq(30), qual(30)))
write("seqstar.sam", header(), sort_recs(ss))

# --- odd CIGARs: zero-length operations ------------------------------------------------------
z = [
    mk("z0", 0, "chr1", 10, 30, "10M0M10M", "*", 0, 0, seq(20), qual(20)),
    mk("z1", 0, "chr1", 40, 30, "10M0D10M", "*", 0, 0, seq(20), qual(20)),
    mk("z2", 0, "chr1", 70, 30, "0M20M", "*", 0, 0, seq(20), qual(20)),
    mk("z3", 0, "chr1", 75, 30, "20M0N5M", "*", 0, 0, seq(25), qual(25)),
]
write("zero_ops.sam", header(), z)

# --- error inputs ----------------------------------------------------------------------------
write("unsorted_pos.sam", header(), [
    mk("u1", 0, "chr1", 500, 30, "50M", "*", 0, 0, seq(50), qual(50)),
    mk("u2", 0, "chr1", 100, 30, "50M", "*", 0, 0, seq(50), qual(50)),
])
write("unsorted_overlap.sam", header(), [
    mk("u1", 0, "chr1", 500, 30, "50M", "*", 0, 0, seq(50), qual(50)),
    mk("u2", 0, "chr1", 480, 30, "50M", "*", 0, 0, seq(50), qual(50)),
    mk("u3", 0, "chr1", 520, 30, "50M", "*", 0, 0, seq(50), qual(50)),
])
write("unsorted_tid.sam", header(), [
    mk("u1", 0, "chr2", 100, 30, "50M", "*", 0, 0, seq(50), qual(50)),
    mk("u2", 0, "chr1", 100, 30, "50M", "*", 0, 0, seq(50), qual(50)),
])
write("back.sam", header(), [
    mk("k1", 0, "chr1", 100, 30, "5M2B5M", "*", 0, 0, seq(10), qual(10)),
])
write("cigar_len.sam", header(), [
    mk("k1", 0, "chr1", 100, 30, "12M", "*", 0, 0, seq(10), qual(10)),
])
(out / "hdr_only.sam").write_text("".join(h + "\n" for h in header()))
(out / "empty.sam").write_text("")
(out / "nosq.sam").write_text("@HD\tVN:1.6\n")

# --- reference ---------------------------------------------------------------------------------
fa = []
for n, ln in REFS:
    s = seq(ln)
    fa.append(f">{n}\n" + "".join(s[i:i + 60] + "\n" for i in range(0, ln, 60)))
(out / "ref.fa").write_text("".join(fa))

# --- BED files and file lists --------------------------------------------------------------------
(out / "regions.bed").write_text(
    "browser position chr1:1-100\n"
    "track name=test\n"
    "# a comment\n"
    "chr1\t100\t200\n"
    "chr1\t150\t400\n"
    "chr1\t1000\t1001\n"
    "chr1\t2090\t2140\n"
    "chr2\t10\t20\tname\t0\t+\n"
    "chr2\t500\n"
    "chr2\t1450\t1600\n"
    "chrX\t1\t100\n"
)
(out / "bad.bed").write_text("chr1\tabc\n")
(out / "empty.bed").write_text("")
(out / "list_stdin.txt").write_text("/dev/stdin\n")
(out / "list_two.txt").write_text("/dev/stdin\n\n/dev/stdin  \n")
(out / "list_missing.txt").write_text("no-such-file.bam\n")

# --- hiflag.sam: FLAG bits above 0x800 (htslib keeps all 16) and lines with fields the samx
# SAM fast path leaves to the general parser (B arrays, u32 integers, lowercase bases) ----------
hf = [
    mk("h1", 0x1000, "chr1", 100, 30, "40M", "*", 0, 0, seq(40), qual(40)),
    mk("h2", 0x2000 | 0x10, "chr1", 110, 30, "40M", "*", 0, 0, seq(40), qual(40)),
    mk("h3", 0x8000, "chr1", 120, 30, "40M", "*", 0, 0, seq(40), qual(40)),
    mk("h4", 0, "chr1", 130, 30, "40M", "*", 0, 0, seq(40), qual(40)),
    mk("h5", 0x1000 | 0x400, "chr1", 140, 30, "40M", "*", 0, 0, seq(40), qual(40)),
]
hf[1].append("XB:B:c,1,-2,3")
hf[2].append("XU:i:4294967295")
hf[3] = hf[3][:9] + [hf[3][9].lower(), hf[3][10], "XF:f:1e30"]
hf[4].append("XB:B:f,1.5")
write("hiflag.sam", header(), hf)

# --- badtid_*.bam: BAM records whose tid or mtid is outside the header. htslib's sam_read1 stops
# with ERANGE there (no iterator, so not with -r); written as BGZF directly since samtools won't
# make them. Records: chr1:11 10M, then the bad one, then a good chr2 read. ---------------------
import struct
import zlib


def bam_rec(tid, pos, mtid=-1, name=b"r"):
    body = struct.pack("<iiBBHHHiiii", tid, pos, len(name) + 1, 60, 4680, 1, 0, 10, mtid, -1, 0)
    body += name + b"\0" + struct.pack("<I", 10 << 4) + bytes([0x11] * 5) + bytes([30] * 10)
    return struct.pack("<i", len(body)) + body


def bgzf(data):
    z = b""
    for i in range(0, len(data), 60000):
        chunk = data[i:i + 60000]
        c = zlib.compressobj(6, zlib.DEFLATED, -15)
        d = c.compress(chunk) + c.flush()
        z += b"\x1f\x8b\x08\x04\0\0\0\0\0\xff\x06\0BC\x02\0" + struct.pack("<H", len(d) + 25) + d
        z += struct.pack("<II", zlib.crc32(chunk), len(chunk))
    return z + bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


bt_refs = [(b"chr1", 100), (b"chr2", 50)]
bt_text = b"".join(b"@SQ\tSN:%s\tLN:%d\n" % r for r in bt_refs)
bt_head = b"BAM\1" + struct.pack("<i", len(bt_text)) + bt_text + struct.pack("<i", len(bt_refs))
for n, ln in bt_refs:
    bt_head += struct.pack("<i", len(n) + 1) + n + b"\0" + struct.pack("<i", ln)
for name, bad in [("hi", bam_rec(5, 30)), ("neg", bam_rec(-2, 30)), ("mate", bam_rec(0, 30, mtid=9))]:
    recs = bam_rec(0, 10) + bad + bam_rec(1, 4)
    (out / f"badtid_{name}.bam").write_bytes(bgzf(bt_head + recs))
