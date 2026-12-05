"""Write the SAM/FASTA sources for the `samx sort` fixtures (see make.sh, which converts them with
the reference samtools). Deterministic: a fixed LCG, no `random` module."""

import re
import struct
import sys
from pathlib import Path

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)

state = 20251205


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


def query_len(cigar: str) -> int:
    return sum(int(c[:-1]) for c in re.findall(r"\d+[MIS=X]", cigar))


def write(name: str, header: list[str], reads: list[str]) -> None:
    (out / name).write_text("".join(h + "\n" for h in header) + "".join(r + "\n" for r in reads))


# Reference for the CRAM fixtures.
REFS = [("chrA", 20000), ("chrB", 15000), ("chrC", 10000), ("chrD", 100)]
ref_seq = {n: seq(ln) for n, ln in REFS}
with open(out / "ref.fa", "w") as f:
    for n, _ in REFS:
        s = ref_seq[n]
        f.write(f">{n}\n")
        for i in range(0, len(s), 60):
            f.write(s[i:i + 60] + "\n")
SQ = [f"@SQ\tSN:{n}\tLN:{ln}" for n, ln in REFS]

# --- mixed: ties, strands, unmapped (placed and unplaced), every flag kind, tags of every type --
mixed_hdr = [
    "@HD\tVN:1.4\tSO:unsorted\tGO:query\tSS:unsorted:custom",
    *SQ,
    "@RG\tID:rg1\tSM:s\tLB:libX",
    "@RG\tID:rg2\tSM:s\tLB:libA",
    "@RG\tID:rg3\tSM:s",
    "@PG\tID:bwa\tPN:bwa\tVN:0.7",
    "@CO\tmixed fixture for samx sort",
]
NAME_FORMS = ["r{n}", "r0{n}", "R{n}", "r{n}x{m}", "r{n}.{m}", "read_{n}_{m}", "{n}", "r{n}/1", "r{n}/2"]
FLAGS = [0, 16, 0, 16, 99, 147, 83, 163, 65, 129, 113, 177, 73, 137, 256, 272, 2048, 2064, 1024, 512]
CIGARS = ["30M", "5S25M", "10M2I18M", "3H27M", "15M100N15M", "25M5S", "12M3D18M", "2S26M2S"]


def xm_value():
    """A tag whose type changes from record to record (for -t XM)."""
    r = rnd(14)
    if r == 0:
        return None
    if r <= 3:
        return f"XM:i:{pick([-300, -5, 0, 3, 3, 7, 200, 70000, 3000000000])}"
    if r <= 6:
        return f"XM:f:{pick(['3', '3.0', '-0.5', '2.5', '1e10', '7', 'inf', '-inf', '0'])}"
    if r <= 8:
        return f"XM:Z:{pick(['abc', 'ab', 'b', '', 'Z9', 'abd', 'a b'])}"
    if r == 9:
        return f"XM:A:{pick(['a', 'Z', '3', '!'])}"
    if r == 10:
        return f"XM:H:{pick(['1AE3', '00', 'FF'])}"
    if r == 11:
        return f"XM:B:{pick(['c,1,2', 'i,5', 'f,0.5,1'])}"
    return f"XM:i:{rnd(10)}"


mixed = []
for i in range(1200):
    n = rnd(600)
    name = pick(NAME_FORMS).format(n=n, m=rnd(3))
    flag = pick(FLAGS)
    kind = rnd(20)
    tags = [f"NM:i:{rnd(4)}"]
    if rnd(3):
        tags.append(f"XI:i:{pick([-128, -1, 0, 1, 255, 256, -32768, 65535, 65536, -2147483648, 4294967295])}")
    x = xm_value()
    if x:
        tags.append(x)
    if rnd(4) == 0:
        tags.append(f"XS:Z:{pick(['a', 'b', 'ab', 'a0', 'a00', ''])}")
    if rnd(2):
        tags.append(f"RG:Z:{pick(['rg1', 'rg2', 'rg3', 'rgX'])}")
    if kind == 0:
        # unplaced unmapped
        flag = (flag & ~(16 | 256 | 2048 | 2)) | 4
        mixed.append(f"{name}\t{flag}\t*\t0\t0\t*\t*\t0\t0\t{seq(30)}\t{qual(30)}\t" + "\t".join(tags))
        continue
    rname, ln = pick(REFS[:3])
    pos = 1 + rnd(40) * 37
    if kind == 1:
        # placed unmapped
        flag = (flag & ~(16 | 256 | 2048 | 2)) | 4
        mixed.append(f"{name}\t{flag}\t{rname}\t{pos}\t0\t*\t=\t{pos}\t0\t{seq(30)}\t*\t" + "\t".join(tags))
        continue
    cigar = pick(CIGARS)
    qlen = query_len(cigar)
    mate = "*\t0\t0"
    if flag & 1:
        mpos = 1 + rnd(40) * 37
        mate = f"=\t{mpos}\t{mpos - pos}"
        if not flag & 8 and rnd(3):
            tags.append(f"MC:Z:{pick(CIGARS)}")
    q = qual(qlen) if rnd(3) else "*"
    mixed.append(f"{name}\t{flag}\t{rname}\t{pos}\t{rnd(61)}\t{cigar}\t{mate}\t{seq(qlen)}\t{q}\t" + "\t".join(tags))
write("mixed.sam", mixed_hdr, mixed)


def cram_safe(r: str) -> str:
    """The CRAM copy avoids two CRAM decoding details samx did not reproduce when this was written
    (both fixed since, covered by view_review/cram-rg-missing-and-unpaired-mate): a read group
    missing from the header (htslib keeps RG:Z as a plain tag, before the MD it generates) and
    mate fields on unpaired reads (htslib drops RNEXT but keeps PNEXT)."""
    f = r.replace("\tRG:Z:rgX", "").split("\t")
    if not int(f[1]) & 1:
        f[6], f[7], f[8] = "*", "0", "0"
    return "\t".join(f)


write("mixed_cram.sam", mixed_hdr, [cram_safe(r) for r in mixed])

# --- long: long, highly compressible reads, so a 1M -m budget spills more than 32 runs --------
long_hdr = ["@HD\tVN:1.6", "@SQ\tSN:c1\tLN:200000", "@SQ\tSN:c2\tLN:100000"]
longr = []
for i in range(6000):
    ln = 3000 + rnd(2000)
    flag = pick([0, 16, 0, 16, 99, 147, 83, 163, 4, 256, 2048])
    name = f"q{rnd(450)}"
    tags = f"XI:i:{rnd(5)}\tNO:i:{i}"
    if flag == 4:
        if rnd(2):
            longr.append(f"{name}\t4\t*\t0\t0\t*\t*\t0\t0\t{'A' * ln}\t*\t{tags}")
        else:
            longr.append(f"{name}\t4\tc2\t{1 + rnd(30) * 100}\t0\t*\t*\t0\t0\t{'A' * ln}\t*\t{tags}")
        continue
    rname = pick(["c1", "c1", "c2"])
    pos = 1 + rnd(60) * 1000
    mate = "*\t0\t0"
    if flag & 1:
        mate = f"=\t{pos}\t0"
        tags += f"\tMC:Z:{ln}M"
    longr.append(f"{name}\t{flag}\t{rname}\t{pos}\t60\t{ln}M\t{mate}\t{'A' * ln}\t*\t{tags}")
write("long.sam", long_hdr, longr)

# --- spill: the same shape, ~3.5 MB in memory: a few temporary files at -m 1M -----------------
spillr = []
for i in range(2500):
    ln = 600 + rnd(400)
    flag = pick([0, 16, 0, 16, 99, 147, 83, 163, 4, 256, 2048])
    name = f"s{rnd(300)}"
    tags = f"XI:i:{rnd(5)}\tNO:i:{i}"
    if flag == 4:
        spillr.append(f"{name}\t4\t*\t0\t0\t*\t*\t0\t0\t{'A' * ln}\t*\t{tags}")
        continue
    rname = pick(["c1", "c1", "c2"])
    pos = 1 + rnd(40) * 1000
    mate = "*\t0\t0"
    if flag & 1:
        mate = f"=\t{pos}\t0"
        tags += f"\tMC:Z:{ln}M"
    spillr.append(f"{name}\t{flag}\t{rname}\t{pos}\t60\t{ln}M\t{mate}\t{'A' * ln}\t*\t{tags}")
write("spill.sam", long_hdr, spillr)

# --- names: natural-order edge cases (leading zeros, digit runs longer than 64 bits, case) ------
NAMES = [
    "a", "A", "a0", "a00", "a1", "a01", "a001", "a10", "a9", "a09", "a0b", "a00b", "ab", "aB",
    "x1y2", "x1y10", "x01y2", "x1y02", "x10y1", "n123456789012345678901234567890",
    "n123456789012345678901234567891", "n0123456789012345678901234567890", "n99999999999999999999",
    "1", "01", "001", "10", "2", "0", "00", "-1", "_a", "a_b", "a.b", "a-b", "z", "Z", "zz", "r1/1",
    "r1/2", "r01/1", "r1:2", "r1:10", "r1:010", "SRR1.1", "SRR1.10", "SRR1.2", "SRR10.1", "x", "X",
]
names_hdr = ["@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chrA\tLN:20000"]
namer = []
for i in range(300):
    nm = pick(NAMES)
    flag = pick([0, 16, 65, 129, 97, 145, 321, 385, 2113, 2177, 256, 2048, 4, 64, 128, 1])
    if flag & 4:
        namer.append(f"{nm}\t{flag}\t*\t0\t0\t*\t*\t0\t0\tACGT\t*\tNO:i:{i}")
    else:
        namer.append(f"{nm}\t{flag}\tchrA\t{1 + rnd(5) * 10}\t9\t4M\t*\t0\t0\tACGT\t*\tNO:i:{i}")
write("names.sam", names_hdr, namer)

# --- template: pairs with MC, libraries, cell barcodes, molecular ids, clipping ---------------
tpl_hdr = [
    "@HD\tVN:1.6\tSO:coordinate",
    *SQ,
    "@RG\tID:g1\tLB:libB",
    "@RG\tID:g2\tLB:libA",
    "@RG\tID:g3\tLB:libB",
    "@RG\tID:g4",
    "@RG\tID:g1\tLB:libZ",
]
TCIGARS = ["20M", "5S15M", "15M5S", "3S14M3S", "2H18M", "10M5D10M", "18M2H"]
tpl = []
for i in range(400):
    name = f"t{rnd(150)}"
    rname = pick(["chrA", "chrB", "chrA"])
    mrname = rname if rnd(5) else pick(["chrA", "chrB", "chrC"])
    pos = 100 + rnd(30) * 7
    mpos = 100 + rnd(30) * 7
    c1, c2 = pick(TCIGARS), pick(TCIGARS)
    rev1, rev2 = rnd(2), rnd(2)
    first = rnd(2)
    tags = []
    if rnd(4):
        tags.append(f"RG:Z:{pick(['g1', 'g2', 'g3', 'g4', 'gX'])}")
    if rnd(2):
        tags.append(f"CB:Z:{pick(['AAA', 'AAC', 'C', ''])}")
    if rnd(2):
        tags.append(f"MI:Z:{pick(['1', '1/A', '1/B', '2/A', '10', '1/', 'A/B/C'])}")
    r = rnd(10)
    if r == 0:
        # unmapped read with a mapped mate
        flag = 1 | 4 | (32 * rev2) | (64 if first else 128)
        tpl.append(f"{name}\t{flag}\t{mrname}\t{mpos}\t0\t*\t=\t{mpos}\t0\t{seq(20)}\t*\tMC:Z:{c2}\t" + "\t".join(tags))
        continue
    if r == 1:
        # mapped read with an unmapped mate: no MC needed
        flag = 1 | 8 | (16 * rev1) | (64 if first else 128)
        tpl.append(f"{name}\t{flag}\t{rname}\t{pos}\t30\t{c1}\t=\t{pos}\t0\t{seq(query_len(c1))}\t*\t" + "\t".join(tags))
        continue
    if r == 2:
        # fragment (not paired)
        flag = 16 * rev1 + pick([0, 256, 2048])
        tpl.append(f"{name}\t{flag}\t{rname}\t{pos}\t30\t{c1}\t*\t0\t0\t{seq(query_len(c1))}\t*\t" + "\t".join(tags))
        continue
    if r == 3:
        tpl.append(f"{name}\t{1 | 4 | 8 | (64 if first else 128)}\t*\t0\t0\t*\t*\t0\t0\t{seq(20)}\t*\t" + "\t".join(tags))
        continue
    flag = 1 | (16 * rev1) | (32 * rev2) | (64 if first else 128) | pick([0, 0, 0, 256, 2048, 2])
    mref = "=" if mrname == rname else mrname
    tpl.append(f"{name}\t{flag}\t{rname}\t{pos}\t30\t{c1}\t{mref}\t{mpos}\t0\t{seq(query_len(c1))}\t*\tMC:Z:{c2}\t" + "\t".join(tags))
write("template.sam", tpl_hdr, tpl)


# --- template errors -------------------------------------------------------------------------
def pair_lines(mc1: str, mc2: str, extra: str = "") -> list[str]:
    return [
        f"p1\t99\tchrA\t100\t30\t20M\t=\t200\t120\t{seq(20)}\t*{mc1}{extra}",
        f"p1\t147\tchrA\t200\t30\t20M\t=\t100\t-120\t{seq(20)}\t*{mc2}{extra}",
    ]


write("tpl_no_mc.sam", ["@HD\tVN:1.6", *SQ], pair_lines("\tMC:Z:20M", ""))
write("tpl_mc_int.sam", ["@HD\tVN:1.6", *SQ], pair_lines("\tMC:i:20", "\tMC:Z:20M"))
write("tpl_cb_int.sam", ["@HD\tVN:1.6", *SQ], pair_lines("\tMC:Z:20M", "\tMC:Z:20M", "\tCB:i:5"))
write("tpl_mi_int.sam", ["@HD\tVN:1.6", *SQ], pair_lines("\tMC:Z:20M", "\tMC:Z:20M", "\tMI:i:5"))

# --- header variants -------------------------------------------------------------------------
few = [
    "b\t0\tchrA\t50\t9\t4M\t*\t0\t0\tACGT\t*",
    "a\t16\tchrA\t10\t9\t4M\t*\t0\t0\tACGT\t*",
    "c\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*",
    "a\t0\tchrB\t5\t9\t4M\t*\t0\t0\tACGT\t*",
]
write("hd_none.sam", SQ, few)
write("hd_late.sam", [SQ[0], "@HD\tVN:1.5\tSO:queryname", *SQ[1:], "@CO\tc"], few)
write("hd_tags.sam", ["@HD\tVN:1.6\tSS:coordinate:x\tSO:coordinate\tXY:z\tGO:reference", *SQ], few)
write("hd_vn.sam", ["@HD\tVN:1.0", *SQ, "@PG\tID:p1\tPN:a", "@PG\tID:p2\tPN:b\tPP:p1"], few)
write("hdr_only.sam", ["@HD\tVN:1.6\tSO:queryname", *SQ], [])
(out / "empty.sam").write_text("")
(out / "garbage.txt").write_text("this is not an alignment file\n" * 3)


# --- probes for samtools quirks (fixed content, no rnd(): the fixtures above stay as they are) --


def bam_rec(name: bytes, tid: int, pos: int, flag: int, cigar: list[int], l_seq: int, mtid: int = -1,
            mpos: int = -1, aux: bytes = b"", nul: bool = True) -> bytes:
    """One raw BAM record (block_size included); `nul=False` leaves the read name unterminated."""
    qn = name + (b"\0" if nul else b"")
    body = struct.pack("<iiBBHHHIiii", tid, pos, len(qn), 30, 0, len(cigar), flag, l_seq, mtid, mpos, 0)
    body += qn + b"".join(struct.pack("<I", c) for c in cigar)
    body += b"\x12" * ((l_seq + 1) // 2) + b"\xff" * l_seq + aux
    return struct.pack("<I", len(body)) + body


def write_rawbam(name: str, recs: list[bytes]) -> None:
    """Uncompressed BAM (make.sh bgzips it): the bytes go to samtools exactly as crafted."""
    h = ("@HD\tVN:1.6\tSO:unsorted\n" + "".join(s + "\n" for s in SQ)).encode()
    data = b"BAM\1" + struct.pack("<i", len(h)) + h + struct.pack("<i", len(REFS))
    for n, ln in REFS:
        nb = n.encode() + b"\0"
        data += struct.pack("<i", len(nb)) + nb + struct.pack("<i", ln)
    (out / name).write_bytes(data + b"".join(recs))


M4 = 4 << 4  # 4M


def tag_i(t: bytes, v: int) -> bytes:
    return t + b"i" + struct.pack("<i", v)


# Template-coordinate: a pair whose mate is on RNEXT * against an unmapped read (tid INT32_MAX
# minus -1 overflows in samtools' int comparison).
write("tpl_tid_wrap.sam", ["@HD\tVN:1.6", *SQ], [
    "p1\t1\tchrA\t100\t30\t4M\t*\t0\t0\tACGT\t*\tMC:Z:4M",
    "u1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*",
])

# POS -2 (0xFFFFFFFE): samtools' merge heap reads pos+1 as its "empty" marker.
posm2 = []
for i in range(12000):
    if i == 6000:
        posm2.append(bam_rec(b"neg", 0, -2, 0, [M4], 4))
    posm2.append(bam_rec(b"r%05d" % i, i % 2, (i * 7919) % 9000, 16 * (i % 3 == 0), [M4], 4))
posm2.append(bam_rec(b"unm", -1, -1, 4, [], 4))
write_rawbam("posm2.rawbam", posm2)

# B array whose size*count wraps in 32 bits (htslib skip_aux), followed by the sort tag.
write_rawbam("baux_wrap.rawbam", [
    bam_rec(b"a", 0, 10, 0, [M4], 4, aux=tag_i(b"XI", 3)),
    bam_rec(b"b", 0, 20, 0, [M4], 4,
            aux=b"XBBI" + struct.pack("<I", 0x40000001) + b"\1\2\3\4" + tag_i(b"XI", 9)),
    bam_rec(b"c", 0, 30, 0, [M4], 4, aux=tag_i(b"XI", 2)),
])

# A CG-placeholder-like CIGAR (<l_seq>S) with corrupt aux data: bam_tag2cigar fails.
write_rawbam("cg_corrupt.rawbam", [
    bam_rec(b"a", 0, 10, 0, [M4], 4),
    bam_rec(b"b", 0, 20, 0, [4 << 4 | 4], 4, aux=b"XXq\1\2\3"),
])

# A 255-byte read name without its NUL: bam_read1 adds one, bam_write1 later refuses it.
write_rawbam("longname.rawbam", [
    bam_rec(b"b", 0, 30, 0, [M4], 4),
    bam_rec(b"n" * 255, 0, 20, 0, [M4], 4, nul=False),
    bam_rec(b"a", 0, 10, 0, [M4], 4),
])

# Template-coordinate: MC with a clip count strtol clamps, mate at POS -2; a read at POS -2.
write_rawbam("tpl_mc_huge.rawbam", [
    bam_rec(b"p1", 0, 10, 1 | 64, [M4], 4, mtid=0, mpos=-2, aux=b"MCZ99999999999999999999S\0"),
    bam_rec(b"p2", 0, 5, 1 | 64, [M4], 4, mtid=0, mpos=50, aux=b"MCZ4M\0"),
    bam_rec(b"p3", 0, -2, 0, [M4], 4),
])

# SAM lines of exactly 120 bytes (65280 = 544 * 120): BGZF-SAM blocks end exactly at a record end,
# where htslib's threaded writer moves the index offset to the start of the next block.
write("samgz_block_end.sam", ["@HD\tVN:1.6", *SQ], [
    f"r{i:05d}\t0\tchrA\t{10000 + 4 * i}\t30\t84M\t*\t0\t0\t{'ACGT' * 21}\t*" for i in range(1999, -1, -1)
])

# One record per 16 kb bin with varying line lengths: BGZF-SAM blocks are flushed early (the next
# line does not fit) exactly where the bin changes, so the index sees every amended offset.
write("samgz_bins.sam", ["@HD\tVN:1.6", "@SQ\tSN:big\tLN:100000000"], [
    f"r{i:04d}\t0\tbig\t{1 + 16384 * i}\t30\t{n}M\t*\t0\t0\t{('ACGT' * 40)[:n]}\t*"
    for i in range(6000) for n in [50 + (i * 37) % 101]
])

# A record past 2^29, which a BAI index cannot hold (hts_idx_push fails at that record).
write("bai_far.sam", ["@HD\tVN:1.6", "@SQ\tSN:huge\tLN:600000000"], [
    f"r{i}\t0\thuge\t{p}\t30\t4M\t*\t0\t0\tACGT\t*" for i, p in enumerate([600, 100, 536870000, 536880000, 500])
])
