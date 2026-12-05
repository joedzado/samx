#!/usr/bin/env python3
"""`samx reset` fixtures (python3 gen.py); seq.sam is samtools 1.25's test/reset/seq.sam."""

import os

HERE = os.path.dirname(os.path.abspath(__file__))
SAM = """@HD\tVN:1.6\tSO:coordinate
@SQ\tSN:c1\tLN:1000
@RG\tID:g1\tSM:s1
@RG\tID:g2\tSM:s2\tLB:l
@PG\tID:aln\tPN:aligner
@PG\tID:sort\tPN:sorter\tPP:aln
@PG\tID:other\tPN:x
@PG\tID:mark\tPN:md\tPP:sort
@CO\tcomment kept? no
r1\t99\tc1\t10\t60\t4M\t=\t50\t44\tACGT\tABCD\tRG:Z:g1\tNM:i:0\tMD:Z:4\tAS:i:4\tXS:i:0\tMC:Z:4M\tMQ:i:60\tX0:i:1
r1\t147\tc1\t50\t60\t2M1I1M\t=\t10\t-44\tACGG\tEFGH\tRG:Z:g1\tNM:i:1\tBQ:B:c,1,2\tSA:Z:c1,5,+,4M,0,0;
r2\t1040\tc1\t100\t0\t5M\t*\t0\t0\tRYKMN\t!#%')\tRG:Z:g2\tH0:i:1\tH1:i:0\tH2:i:2\tTS:A:+\tCC:Z:=\tCP:i:5\tHI:i:1\tIH:i:2\tCG:Z:x\tXA:Z:alt
r3\t256\tc1\t200\t0\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:g1
r4\t2048\tc1\t300\t0\t4M\t*\t0\t0\tACGT\tIIII
r5\t1129\tc1\t400\t3\t3M\t=\t400\t0\tACT\t*\tOQ:Z:III
r6\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\tRG:Z:g2
r7\t49\tc1\t500\t1\t1S3M\tc1\t600\t0\tacgu\t-./0\tRG:Z:nosuch
r8\t1555\tc1\t700\t1\t2M\t=\t700\t0\tAC\tII
"""
with open(os.path.join(HERE, "aln.sam"), "w") as f:
    f.write(SAM)
with open(os.path.join(HERE, "nohdr.sam"), "w") as f:
    f.write("".join(l + "\n" for l in SAM.splitlines() if l.startswith("r")))
with open(os.path.join(HERE, "reads.fq"), "w") as f:
    f.write("@q1/1\nACGT\n+\nIIII\n@q1/2\nGG\n+\nII\n")


# Hand-made BAM files: read names with NULs (bam_set1 keeps the stored length), an unterminated
# 255-byte name (bam_set1 refuses it), a CIGAR over 65535 operations (htslib drops the CG tag on
# reading) and aux data ending in a 1-2 byte remainder after a removed tag.
import struct
import zlib


def _bgzf_block(data):
    c = zlib.compressobj(6, zlib.DEFLATED, -15)
    d = c.compress(data) + c.flush()
    return (
        b"\x1f\x8b\x08\x04\0\0\0\0\0\xff\x06\0BC\x02\0"
        + struct.pack("<H", len(d) + 25)
        + d
        + struct.pack("<II", zlib.crc32(data), len(data))
    )


def _bam_file(name, text, refs, recs):
    raw = b"BAM\1" + struct.pack("<i", len(text)) + text.encode() + struct.pack("<i", len(refs))
    for n, ln in refs:
        raw += struct.pack("<i", len(n) + 1) + n.encode() + b"\0" + struct.pack("<i", ln)
    raw += b"".join(recs)
    blocks = [_bgzf_block(raw[i : i + 0xFF00]) for i in range(0, len(raw), 0xFF00)]
    blocks.append(_bgzf_block(b""))
    with open(os.path.join(HERE, name), "wb") as f:
        f.write(b"".join(blocks))


def _rec(qname, flag, seq, qual, tid=-1, pos=-1, cigar=(), aux=b"", bin_=4680):
    code = {c: i for i, c in enumerate("=ACMGRSVTWYHKDBN")}
    packed = bytearray((len(seq) + 1) // 2)
    for i, c in enumerate(seq):
        packed[i // 2] |= code[c] << (4 if i % 2 == 0 else 0)
    cig = b"".join(struct.pack("<I", (n << 4) | "MIDNSHP=X".index(o)) for n, o in cigar)
    body = struct.pack(
        "<iiBBHHHiiii", tid, pos, len(qname), 0, bin_, len(cigar), flag, len(seq), -1, -1, 0
    )
    body += qname + cig + bytes(packed) + bytes(qual) + aux
    return struct.pack("<i", len(body)) + body


HAND = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:c1\tLN:100000\n@RG\tID:g1\tSM:s1\n"
REFS = [("c1", 100000)]
_bam_file(
    "hand.bam",
    HAND,
    REFS,
    [
        _rec(b"ab\0cd\0", 4, "ACGTA", [30] * 5, aux=b"XAZx\0"),
        _rec(b"rv\0", 16 | 4, "ACGTN", [1, 2, 3, 4, 5], aux=b"RGZg1\0"),
        # NM (removed by default) followed by a 2-byte and a 1-byte remainder.
        _rec(b"t2\0", 4, "AC", [9, 9], aux=b"XBZy\0NMc\x01AS"),
        _rec(b"t1\0", 4, "AC", [9, 9], aux=b"NMc\x01A"),
        _rec(b"t0\0", 4, "", [], aux=b"NMc\x01XCc\x02"),
    ],
)
_bam_file("longname.bam", HAND, REFS, [_rec(b"n" * 255, 4, "AC", [9, 9])])
# 70000 x 1M in CG:B:I; the CIGAR field holds the 70000S70000N placeholder.
N = 70000
cg = b"CGBI" + struct.pack("<I", N) + struct.pack("<I", (1 << 4) | 0) * N
_bam_file(
    "cg.bam",
    HAND,
    REFS,
    [_rec(b"long\0", 16, "ACGTTGCA" * (N // 8), [20] * N, tid=0, pos=0,
          cigar=((N, "S"), (N, "N")), aux=b"XDZz\0" + cg, bin_=4681)],
)
