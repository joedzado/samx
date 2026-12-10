#!/usr/bin/env python3
"""Writes the text and hand-crafted binary fixtures of tests/data/small/checksum into DIR.

make.sh then converts the SAM files with the reference samtools and writes the checksum
reports the `-m` cases read. Everything here is deterministic.

    python3 gen.py DIR
"""

import os
import random
import struct
import sys
import zlib

out = sys.argv[1]
rnd = random.Random(20260301)


def write(name, data):
    mode = "wb" if isinstance(data, bytes) else "w"
    with open(os.path.join(out, name), mode) as f:
        f.write(data)


# ---------------------------------------------------------------------------------------------
# Reference (c1, c2), also used by the CRAM
def dna(n):
    return "".join(rnd.choice("ACGT") for _ in range(n))


c1, c2 = dna(300), dna(120)
fa = ""
for name, s in (("c1", c1), ("c2", c2)):
    fa += f">{name}\n" + "".join(s[i : i + 60] + "\n" for i in range(0, len(s), 60))
write("ref.fa", fa)

# ---------------------------------------------------------------------------------------------
# mix.sam: every kind of read the checksum looks at
HEADER = (
    "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:c1\tLN:300\n@SQ\tSN:c2\tLN:120\n"
    "@RG\tID:rgB\tSM:s1\tPL:ILLUMINA\n@RG\tID:rg10\tSM:s1\n@RG\tID:rg2\tSM:s2\n"
    "@RG\tID:rgA\tSM:s2\n@RG\tID:RGa\tSM:s3\n@RG\tID:a_b\tSM:s3\n"
)
RGS = ["rgB", "rg10", "rg2", "rgA", "RGa", "a_b"]
IUPAC = "=ACMGRSVTWYHKDBN"
QUALS = "".join(chr(33 + i) for i in range(0, 42))


def qlen(cigar):
    n = 0
    num = ""
    for ch in cigar:
        if ch.isdigit():
            num += ch
        else:
            if ch in "MIS=X":
                n += int(num)
            num = ""
    return n


def rlen(cigar):
    n = 0
    num = ""
    for ch in cigar:
        if ch.isdigit():
            num += ch
        else:
            if ch in "MDN=X":
                n += int(num)
            num = ""
    return n


def rand_seq(n, iupac=0.0):
    return "".join(rnd.choice(IUPAC[1:]) if rnd.random() < iupac else rnd.choice("ACGT") for _ in range(n))


def rand_qual(n):
    return "".join(rnd.choice(QUALS) for _ in range(n))


reads = []


def add(name, flag, rname="*", pos=0, mapq=0, cigar="*", rnext="*", pnext=0, tlen=0, seq=None, qual=None, tags=()):
    if seq is None:
        n = qlen(cigar) if cigar != "*" else rnd.randint(8, 40)
        seq = rand_seq(n, 0.08)
    if qual is None:
        qual = rand_qual(len(seq)) if seq != "*" else "*"
    reads.append("\t".join([name, str(flag), rname, str(pos), str(mapq), cigar, rnext, str(pnext), str(tlen), seq, qual, *tags]))


CIGARS = ["20M", "3S15M2S", "6M2I10M", "8M3D9M", "5M100N5M", "2H12M", "5=2X6M", "10M1P10M", "4S8M4H", "1M"]
# paired templates with the usual flag pairs, spread over read groups
PAIRS = [(99, 147), (83, 163), (97, 145), (65, 129), (113, 177), (81, 161), (67, 131), (115, 179)]
for i in range(24):
    f1, f2 = PAIRS[i % len(PAIRS)]
    rg = RGS[i % len(RGS)] if i % 7 != 3 else None
    ref = "c1" if i % 3 else "c2"
    c = CIGARS[i % len(CIGARS)]
    p1 = 10 + 7 * i
    p2 = p1 + 60
    tl = 60 + rlen(c)
    for mate, (f, p, op, t) in enumerate(((f1, p1, p2, tl), (f2, p2, p1, -tl))):
        cg = c if mate == 0 else CIGARS[(i + 3) % len(CIGARS)]
        tags = []
        if rg:
            tags.append(f"RG:Z:{rg}")
        tags.append(f"NM:i:{rnd.randint(0, 3)}")
        tags.append("MD:Z:" + str(qlen(cg)))
        if i % 2:
            tags.append(f"BC:Z:ACGT{i}")
            tags.append(f"FI:i:{mate + 1}")
        if i % 3 == 0:
            tags.append(f"QT:Z:{rand_qual(4)}")
            tags.append(f"RT:Z:AAC{i}")
            tags.append(f"TC:i:{2 + i}")
        if i % 4 == 1:
            tags.append(f"MC:Z:{c}")
            tags.append(f"AS:i:{rnd.randint(0, 80)}")
        if i % 5 == 2:
            tags.reverse()
        add(f"p{i:02d}", f, ref, p, rnd.choice([0, 20, 60]), cg, "=", op, t, tags=tags)

# quality-control failures, duplicates, secondary and supplementary alignments
for i, f in enumerate([99 + 512, 147 + 512, 0 + 512, 16 + 512, 4 + 512, 99 + 1024, 163 + 256, 83 + 2048, 0 + 256 + 512, 16 + 2048 + 512]):
    add(f"q{i}", f, "c1", 20 + i * 5, 30, "12M", "*", 0, 0, tags=[f"RG:Z:{RGS[i % 3]}", f"NM:i:{i}"])
# unmapped: mate mapped, both unmapped, single
add("u0", 69, "c1", 33, 0, "*", "=", 33, 0, tags=["RG:Z:rg2"])
add("u0", 137, "c1", 33, 0, "10M", "=", 33, 0, tags=["RG:Z:rg2"])
add("u1", 77, "*", 0, 0, "*", "*", 0, 0, tags=["RG:Z:rgA", "BC:Z:TTGA"])
add("u1", 141, "*", 0, 0, "*", "*", 0, 0, tags=["RG:Z:rgA", "BC:Z:TTGA"])
add("u2", 4, "*", 0, 0, "*", "*", 0, 0, seq="ACGTNACGT", qual="IIIIIIIII")
add("u3", 4, "*", 0, 0, "*", "*", 0, 0, seq="*", qual="*", tags=["RG:Z:RGa"])
add("u4", 0, "c1", 1, 0, "*", "*", 0, 0, seq="*", qual="*")
# sequences of every length 1..16 on both strands, with all the base codes
for n in range(1, 17):
    seq = "".join(IUPAC[(n + j) % 16] for j in range(n))
    add(f"s{n:02d}f", 0, "c2", 5 + n, 25, f"{n}M", tags=[f"RG:Z:{RGS[n % 6]}"], seq=seq)
    add(f"s{n:02d}r", 16, "c2", 40 + n, 25, f"{n}M", tags=[f"RG:Z:{RGS[(n + 1) % 6]}"], seq=seq)
# no qualities
add("nq0", 0, "c1", 100, 10, "9M", seq="ACGTACGTA", qual="*", tags=["RG:Z:rgB"])
add("nq1", 16, "c1", 100, 10, "10M", seq="ACGTACGTAC", qual="*", tags=["RG:Z:rgB"])
# integer tags of every size, floats, characters, hex, arrays
for i, v in enumerate([0, 1, 127, 128, 200, 255, 256, 300, 32767, 32768, 65535, 65536, 70000, 4000000000, -1, -128, -129, -200, -32768, -32769, -70000]):
    add(f"i{i:02d}", 0, "c1", 120 + i, 40, "8M", tags=[f"NM:i:{v}", f"XA:i:{v}", f"RG:Z:{RGS[i % 6]}"])
add("t0", 0, "c1", 150, 40, "8M", tags=["XA:A:c", "XF:f:1.5", "XH:H:1AE301", "XZ:Z:hello world", "Xc:B:c,-1,0,5", "XC:B:C,1,2,255", "Xs:B:s,-300,5", "XS:B:S,300,65535", "Xi:B:i,-70000,5", "XI:B:I,70000,4000000000", "Xf:B:f,1.5,2.5", "NM:i:2"])
add("t1", 16, "c1", 150, 40, "8M", tags=["NM:i:2", "Xf:B:f,1.5,2.5", "XI:B:I,70000,4000000000", "XZ:Z:hello world", "XA:A:c", "XF:f:1.5"])
# duplicated tags, read groups with odd values
add("g0", 0, "c1", 160, 40, "8M", tags=["RG:Z:rgB", "NM:i:1", "RG:Z:rgA"])
add("g1", 0, "c1", 161, 40, "8M", tags=["RG:Z:", "NM:i:1"])
add("g2", 0, "c1", 162, 40, "8M", tags=["RG:i:5", "NM:i:1"])
add("g3", 0, "c1", 163, 40, "8M", tags=["RG:Z:notinheader", "NM:i:1"])
add("g4", 0, "c1", 164, 40, "8M", tags=["NM:i:1", "NM:i:2", "BC:Z:AAA", "BC:Z:CCC"])
add("g5", 0, "c1", 165, 40, "8M", tags=["RG:Z:RGA", "NM:i:1"])
add("g6", 0, "c1", 166, 40, "8M", tags=["RG:Z:rgZ", "NM:i:1"])
add("g7", 0, "c1", 167, 40, "8M", tags=["RG:Z:10", "NM:i:1"])
add("g8", 0, "c1", 168, 40, "8M", tags=["RG:Z:2", "NM:i:1"])
# fields the sanitizer fixes
add("z0", 4, "c1", 200, 30, "6M", "*", 0, 0, tags=["RG:Z:rgB", "NM:i:0", "MD:Z:6", "SM:i:5", "XY:i:1"])
add("z1", 0, "c2", 115, 30, "12M", tags=["RG:Z:rgB", "NM:i:0", "MD:Z:12"])
add("z2", 0, "c1", 250, 30, "5=2X6M", tags=["RG:Z:rgB", "NM:i:2"])
add("z3", 0, "c1", 290, 30, "20M", tags=["RG:Z:rgB"])
add("z4", 4, "c1", 0, 0, "*", "*", 0, 0, tags=["RG:Z:rgB"])
add("z5", 0, "*", 0, 9, "5M", "*", 0, 0, tags=["RG:Z:rgB"])
add("z6", 1 + 64 + 8 + 16, "c1", 270, 20, "5M3S", "=", 270, 0, tags=["RG:Z:rgB"])
add("z7", 2 + 1 + 128 + 32, "c2", 30, 20, "4M2D4M", "c1", 90, 4000, tags=["RG:Z:rgB"])
write("mix.sam", HEADER + "\n".join(reads) + "\n")


# ---------------------------------------------------------------------------------------------
# Hand-made BAM files
def reg2bin(beg, end):
    end -= 1
    if beg >> 14 == end >> 14:
        return ((1 << 15) - 1) // 7 + (beg >> 14)
    if beg >> 17 == end >> 17:
        return ((1 << 12) - 1) // 7 + (beg >> 17)
    if beg >> 20 == end >> 20:
        return ((1 << 9) - 1) // 7 + (beg >> 20)
    if beg >> 23 == end >> 23:
        return ((1 << 6) - 1) // 7 + (beg >> 23)
    if beg >> 26 == end >> 26:
        return ((1 << 3) - 1) // 7 + (beg >> 26)
    return 0


def bam_rec(name, flag=4, tid=-1, pos=-1, mapq=0, cigar=(), seq="", qual=None, aux=b"", mtid=-1, mpos=-1, tlen=0):
    nm = name.encode() + b"\0"
    code = {c: i for i, c in enumerate(IUPAC)}
    packed = bytearray((len(seq) + 1) // 2)
    for i, c in enumerate(seq):
        packed[i // 2] |= code[c] << (4 if i % 2 == 0 else 0)
    q = bytes([0xFF] * len(seq)) if qual is None else bytes(ord(c) - 33 for c in qual)
    ops = "MIDNSHP=X"
    cig = b"".join(struct.pack("<I", (n << 4) | ops.index(o)) for n, o in cigar)
    span = sum(n for n, o in cigar if o in "MDN=X")
    b = reg2bin(pos, pos + max(span, 1)) if pos >= 0 else 4680
    body = struct.pack("<iiBBHHHiiii", tid, pos, len(nm), mapq, b, len(cigar), flag, len(seq), mtid, mpos, tlen)
    body += nm + cig + bytes(packed) + q + aux
    return struct.pack("<i", len(body)) + body


def bgzf_block(data):
    c = zlib.compressobj(6, zlib.DEFLATED, -15)
    d = c.compress(data) + c.flush()
    bsize = len(d) + 25
    return (
        b"\x1f\x8b\x08\x04\0\0\0\0\0\xff\x06\0BC\x02\0" + struct.pack("<H", bsize) + d + struct.pack("<II", zlib.crc32(data), len(data))
    )


def bam_file(name, text, refs, recs):
    raw = b"BAM\1" + struct.pack("<i", len(text)) + text.encode() + struct.pack("<i", len(refs))
    for n, ln in refs:
        raw += struct.pack("<i", len(n) + 1) + n.encode() + b"\0" + struct.pack("<i", ln)
    raw += b"".join(recs)
    blocks = [bgzf_block(raw[i : i + 0xFF00]) for i in range(0, len(raw), 0xFF00)]
    blocks.append(bgzf_block(b""))
    write(name, b"".join(blocks))


def tag(name, typ, val):
    n = name.encode()
    if typ == "Z":
        return n + b"Z" + val.encode() + b"\0"
    fmt = {"c": "<b", "C": "<B", "s": "<h", "S": "<H", "i": "<i", "I": "<I"}[typ]
    return n + typ.encode() + struct.pack(fmt, val)


H1 = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:c1\tLN:300\n@RG\tID:g\tSM:x\n"
REFS = [("c1", 300)]
S = "ACGTACGTAC"

# the same integers in every encoding the BAM format allows (the checksum stores the smallest)
recs = []
n = 0
for v, types in [
    (0, "cCsSiI"), (5, "cCsSiI"), (127, "cCsSiI"), (200, "CsSiI"), (255, "CsSiI"), (300, "SsiI"), (40000, "SiI"),
    (65535, "SiI"), (70000, "iI"), (2**31 - 1, "iI"), (2**32 - 1, "I"), (-1, "csi"), (-128, "csi"), (-129, "si"), (-32768, "si"), (-40000, "i"),
]:
    for t in types:
        recs.append(bam_rec(f"n{n:03d}", 0, 0, 10 + n, 30, [(10, "M")], S, "IIIIIIIIII", tag("NM", t, v) + tag("RG", "Z", "g") + tag("XA", t, v)))
        n += 1
bam_file("odd_int.bam", H1, REFS, recs)

# damaged aux data: unknown types, cut arrays, missing NULs, stray bytes
NM1 = tag("NM", "C", 1)
cases = [
    NM1 + b"XXQ\0\0" + tag("YY", "C", 5),
    NM1 + b"XBBC" + struct.pack("<I", 1000) + b"\1\2",
    tag("RG", "Z", "g") + b"BCZunterminated",
    NM1 + b"x",
    NM1 + b"xy",
    NM1 + b"xyz",
    tag("RG", "Z", "g") + NM1 + b"XXQ\0\0",
    NM1 + b"NMC",
    NM1 + b"ZZB" + b"s" + struct.pack("<I", 2) + struct.pack("<hh", 1, 2) + b"ZY",
    b"",
    b"NM",
    b"NMC\1",
    b"AAB" + b"Z" + struct.pack("<I", 1) + b"\0",
]
recs = [bam_rec(f"c{i}", 0, 0, 10 + i, 30, [(10, "M")], S, "IIIIIIIIII", a) for i, a in enumerate(cases)]
bam_file("corrupt_aux.bam", H1, REFS, recs)

# tag names outside '0'..'z': only for modes that select "every tag" (samtools loops forever
# when it selects named tags and meets one)
recs = [
    bam_rec("w0", 0, 0, 10, 30, [(10, "M")], S, "IIIIIIIIII", tag("!!", "C", 1) + NM1 + tag("~~", "C", 3)),
    bam_rec("w1", 0, 0, 11, 30, [(10, "M")], S, "IIIIIIIIII", tag("a ", "C", 1) + tag("RG", "Z", "g") + tag("{{", "C", 2) + tag("zz", "C", 9)),
    bam_rec("w2", 16, 0, 12, 30, [(10, "M")], S, "IIIIIIIIII", tag("/0", "C", 1) + tag("0/", "C", 1) + tag("00", "C", 1) + tag("zz", "C", 1)),
]
bam_file("badtag_star_only.bam", H1, REFS, recs)

# a record with 3999 and with 4000 tags to checksum (the limit of "every tag" mode)
names = []
for a in range(ord("0"), ord("z") + 1):
    for b in range(ord("0"), ord("z") + 1):
        nm = chr(a) + chr(b)
        if nm not in ("MD", "NM", "cF", "RG"):
            names.append(nm)
for cnt in (3999, 4000):
    aux = b"".join(tag(names[i], "C", i % 256) for i in range(cnt))
    bam_file(f"tags{cnt}.bam", H1, REFS, [bam_rec("t0", 0, 0, 10, 30, [(10, "M")], S, "IIIIIIIIII", aux + NM1), bam_rec("t1", 0, 0, 12, 30, [(10, "M")], S, "IIIIIIIIII", NM1)])

# read names: the NUL padding, and the longest names
recs = [
    bam_rec("a", 0, 0, 10, 30, [(10, "M")], S, "IIIIIIIIII", NM1),
    bam_rec("abc", 0, 0, 10, 30, [(10, "M")], S, "IIIIIIIIII", NM1),
    bam_rec("abcd", 0, 0, 10, 30, [(10, "M")], S, "IIIIIIIIII", NM1),
    bam_rec("x" * 254, 0, 0, 10, 30, [(10, "M")], S, "IIIIIIIIII", NM1),
]
bam_file("names.bam", H1, REFS, recs)

# ---------------------------------------------------------------------------------------------
# A CIGAR of more than 65535 operations (BAM keeps it in a CG tag)
N = 35000
HL = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:long\tLN:100000\n@RG\tID:g\tSM:x\n"
long_line = "\t".join(["big", "0", "long", "1", "40", "1M1I" * N, "*", "0", "0", "".join(rnd.choice("ACGT") for _ in range(2 * N)), "I" * (2 * N), "RG:Z:g", "NM:i:3"])
small = "\t".join(["small", "0", "long", "5", "40", "5M", "*", "0", "0", "ACGTA", "IIIII", "RG:Z:g", "NM:i:0"])
write("longcigar.sam", HL + small + "\n" + long_line + "\n")

# ---------------------------------------------------------------------------------------------
# Checksum reports that `-m` has to refuse or read in odd ways
good = (
    "# Checksum 2.0 for file: x.bam\n# Aux tags:          BC,FI,QT,RT,TC\n# BAM flags:         PAIRED,READ1,READ2\n\n"
    "# Group    QC          count  flag+seq  +name     +qual     +aux      combined\n"
    "all        all           144  12eebb31  7e82e134  156fc353  12eebb31  435f5683\n"
    "ERR013140  all            71  2259e00a  0338c6a3  7621d262  2259e00a  204c67df\n"
    "ERR016352  all            13  425c725f  5708826e  0f45a8e2  425c725f  3b7ea0ec\n"
    "ERR156632  all            60  47119710  3ca24166  300d6cfc  47119710  2a8ad12e\n"
)
write("m_good.chk", good)
write("m_empty.chk", "")
write("m_blank.chk", "\n\n   \n")
write("m_repeat_header.chk", good.replace("\nall        all", "\n# Group    QC          count  flag+seq  +name     +qual     +aux      combined\nall        all", 1))
write("m_bad_token.chk", good.replace("combined", "combined  +bogus"))
write("m_short_row.chk", good.replace("2259e00a  0338c6a3  7621d262  2259e00a  204c67df", "2259e00a  0338c6a3"))
write("m_bad_qc.chk", good.replace("ERR016352  all", "ERR016352  maybe"))
write("m_version.chk", good.replace("2.0", "3.1", 1))
write("m_version_v1.chk", good.replace("Checksum 2.0", "Checksum 1.0", 1))
write("m_long_field.chk", good.replace("ERR016352", "E" * 127, 1))
write("m_field_126.chk", good.replace("ERR016352", "E" * 126, 1))
write("m_no_aux_line.chk", good.replace("# Aux tags:          BC,FI,QT,RT,TC\n", ""))
write("m_no_flags_line.chk", good.replace("# BAM flags:         PAIRED,READ1,READ2\n", ""))
write("m_other_tags.chk", good.replace("BC,FI,QT,RT,TC", "NM,MD"))
write("m_flags_hex.chk", good.replace("PAIRED,READ1,READ2", "0xfff"))
write("m_flags_names.chk", good.replace("PAIRED,READ1,READ2", "UNMAP,dup,Supplementary"))
write("m_flags_bad.chk", good.replace("PAIRED,READ1,READ2", "nonsense"))
write("m_no_header.chk", "\n".join(good.split("\n")[5:]))
write("m_crlf.chk", good.replace("\n", "\r\n"))
write("m_no_final_newline.chk", good.rstrip("\n"))
write("m_all_rows.chk", good.replace("ERR013140  all", "all        all", 1))
write("m_rg_all.chk", good.replace("ERR013140  all", "all2       all", 1))
write("m_comment.chk", good.replace("\nall        all", "\n# a comment\nall        all", 1))
write(
    "m_hex_forms.chk",
    good.replace("2259e00a  0338c6a3  7621d262  2259e00a", "0x2259E00A  +338c6a3  -1  ffffffffffff").replace("71  ", "00071  "),
)
write("m_huge_count.chk", good.replace("           71  ", "99999999999999999999  ", 1))
write("m_dash_group.chk", good.replace("ERR013140", "-        "))
write("m_aux_blank.chk", good.replace("# Aux tags:          BC,FI,QT,RT,TC", "# Aux tags:"))
write("m_aux_tab.chk", good.replace("# Aux tags:          BC,FI,QT,RT,TC", "# Aux tags:\tBC,FI,QT,RT,TC"))
write("m_nul.chk", good.replace("ERR016352  all", "ERR01\0352  all", 1))
write("m_many_cols.chk", good.replace("# Group    QC          count  flag+seq  +name     +qual     +aux      combined", "# Group QC count flag+seq +name +qual +aux +chr/pos +cigar +mate combined combined extra"))
# a report with only some of the optional columns
write(
    "m_pos_only.chk",
    "# Checksum 2.0 for file: y.bam\n# Aux tags:          BC,FI,QT,RT,TC\n# BAM flags:         PAIRED,READ1,READ2\n\n"
    "# Group    QC          count  flag+seq  +name     +qual     +aux        +chr/pos  combined\n"
    "all        all            10  11111111  22222222  33333333  44444444  55555555  66666666\n"
    "R1         all             6  11111111  22222222  33333333  44444444  55555555  66666666\n"
    "R2         all             4  12345678  22222222  33333333  44444444  55555555  66666666\n"
    "-          all             0  00000001  00000001  00000001  00000001  00000001  00000001\n",
)
# bamseqchksum-style report with its header cut or changed
write(
    "m_bambam.chk",
    "###\tset\tcount\t\tb_seq\tname_b_seq\tb_seq_qual\tb_seq_tags(BC,FI,QT,RT,TC)\n"
    "all\tall\t10\t\t11111111\t22222222\t33333333\t44444444\n"
    "all\tpass\t10\t\t11111111\t22222222\t33333333\t44444444\n"
    "\tall\t4\t\t12345678\t22222222\t33333333\t44444444\n"
    "\tpass\t4\t\t12345678\t22222222\t33333333\t44444444\n"
    "RGX\tall\t6\t\t11111111\t22222222\t33333333\t44444444\n"
    "RGX\tpass\t6\t\t11111111\t22222222\t33333333\t44444444\n",
)
write("m_bambam_tags.chk", open(os.path.join(out, "m_bambam.chk")).read().replace("BC,FI,QT,RT,TC", "NM"))
write("m_bambam_short.chk", open(os.path.join(out, "m_bambam.chk")).read().replace("\t\t11111111\t22222222\t33333333\t44444444\n", "\t\t11111111\n", 1))
write("m_bambam_repeat.chk", open(os.path.join(out, "m_bambam.chk")).read() + "###\tset\tcount\t\tb_seq\tname_b_seq\tb_seq_qual\tb_seq_tags(BC,FI,QT,RT,TC)\n")
write("m_bambam_token.chk", open(os.path.join(out, "m_bambam.chk")).read().replace("name_b_seq", "name_b_x", 1))
