#!/usr/bin/env python3
"""Write the FASTQ/FASTA fixtures in this directory (run from anywhere: python3 gen.py).

Inputs for `samx view` FASTQ/FASTA reading (htslib `fastq_parse1`) and SAM inputs for FASTQ/FASTA
output (`fastq_format1`). Compressed copies come as plain gzip and as BGZF.
"""

import gzip
import os
import struct
import zlib

HERE = os.path.dirname(os.path.abspath(__file__))


def put(name, data):
    if isinstance(data, str):
        data = data.encode()
    with open(os.path.join(HERE, name), "wb") as f:
        f.write(data)


def bgzf(data):
    out = bytearray()
    for i in range(0, max(len(data), 1), 0xFF00):
        chunk = data[i : i + 0xFF00]
        c = zlib.compressobj(6, zlib.DEFLATED, -15)
        comp = c.compress(chunk) + c.flush()
        bsize = len(comp) + 25
        out += b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00"
        out += struct.pack("<H", bsize)
        out += comp
        out += struct.pack("<II", zlib.crc32(chunk) & 0xFFFFFFFF, len(chunk))
    out += bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
    return bytes(out)


BASIC = """@r1
ACGTACGTNN
+
IIIIIIIII#
@r2/1 a comment here
acgtRYKMuu
+r2/1
!!!!!!!!!!
@r2/2\ttabbed comment
TTTT
+
ABCD
@r3
+

@r4 multi-line record
ACGT
ACGT
+
IIII
IIII
@r5/3
NNNN
+
~~~~
@r6/1
GATTACA
+
5555555
@r6/2
TGTAATC
+
6666666
"""

put("basic.fq", BASIC)
put("basic.fq.gz", gzip.compress(BASIC.encode(), mtime=0))
put("basic.bgzf.fq.gz", bgzf(BASIC.encode()))
put("crlf.fq", BASIC.replace("\n", "\r\n"))
put("noeol.fq", BASIC.rstrip("\n"))
put("noeol_crlf.fq.gz", bgzf(BASIC.replace("\n", "\r\n").rstrip("\n").encode() + b"\r"))
put("empty_name.fq", "@\nACGT\n+\nIIII\n@ x\nAC\n+\nII\n")
put("long_name.fq", "@" + "n" * 254 + "\nAC\n+\nII\n@" + "m" * 255 + "\nAC\n+\nII\n")

FASTA = """>chr1 the first
ACGTACGTAC
GTACGT
>chr2
nnnnACGT
>empty
>chr3\tdesc
A
C

G
"""
put("multi.fa", FASTA)
put("multi.fa.gz", gzip.compress(FASTA.encode(), mtime=0))
put("multi.bgzf.fa.gz", bgzf(FASTA.encode()))
put("crlf.fa", FASTA.replace("\n", "\r\n"))

# fastq_aux: SAM tags in the comment (lenient parsing: bad tags are skipped).
AUX = """@a1 BC:Z:ACGT-TTGA\tRG:Z:grp1\tXA:i:5\tXB:f:1.5
ACGT
+
IIII
@a2 XC:A:x\tZZ:B:c,1,-2,3\tH1:H:1AE3\tXI:i:-2147483648\tXJ:i:4294967295
ACGT
+
IIII
@a3 not-a-tag XD:i:notint XE:Z:ok
ACGT
+
IIII
@a4 XF:B:f,1.5,2\tXG:B:S,70000\tXH:B:i,1,-1\tXK:i:300\tXL:i:-129
ACGT
+
IIII
@a5\tXM:d:2.5e3\tXN:f:0x1p3\tXO:f:inf\tXP:Z:\tXQ:A:
AC
+
II
@a6 BC:Z:AACC RX:Z:GGTT QT:Z:IIII
ACGT
+
IIII
@a7 x:i:1 XY:i:1 XZ:Z:with space inside
ACGT
+
IIII
"""
put("tags.fq", AUX)
put("tags_bad_b.fq", "@b1 XA:i:1\nAC\n+\nII\n@b2 XB:B:x,1,2\nAC\n+\nII\n@b3\nAC\n+\nII\n")

CASAVA = """@c1 1:N:0:ACGTACGT
ACGT
+
IIII
@c2 2:Y:18:ATCACG+GATTAC
ACGT
+
IIII
@c3 1:N:0:
ACGT
+
IIII
@c4 3:N:0:AAAA
ACGT
+
IIII
@c5 1:N:0:ACGT XA:i:7
ACGT
+
IIII
@c6 x:N:0:ACGT
ACGT
+
IIII
@c7/2 2:N:0:TTTT
ACGT
+
IIII
"""
put("casava.fq", CASAVA)

UMI = """@A00:1:FC:1:1101:1000:2000:ACGTACGT 1:N:0:GGGG
ACGT
+
IIII
@A00:1:FC:1:1101:1000:2001:ACGT+TTTT
ACGT
+
IIII
@A00:1:FC:1:1101:1000:2002
ACGT
+
IIII
@A00:1:FC:1:1101:1000:2003:AC#1/1
ACGT
+
IIII
@A00:1:FC:1:1101:1000:2004:AAAA:extra
ACGT
+
IIII
"""
put("umi.fq", UMI)
put("umi_simple.fq", "@read1_ACGT\nAC\n+\nII\n@read2_GGCC\nAC\n+\nII\n@read3\nAC\n+\nII\n")

put(
    "name2.fq",
    "@SRR123.1 HWI-ST:1:2:3:4 length=4\nACGT\n+SRR123.1 HWI-ST:1:2:3:4 length=4\nIIII\n"
    "@SRR123.2\nACGT\n+\nIIII\n@SRR123.3 other/1 length=2\nAC\n+\nII\n",
)

# Malformed inputs: htslib stops with an error after the good records.
put("bad_qual_len.fq", "@q1\nACGT\n+\nIIII\n@q2\nACGT\n+\nIII\n@q3\nAC\n+\nII\n")
put("bad_noplus.fq", "@q1\nACGT\n+\nIIII\n@q2\nACGT\nIIII\n")
put("bad_header.fq", "@q1\nACGT\n+\nIIII\nq2\nACGT\n+\nIIII\n")
put("truncated.fq", "@q1\nACGT\n+\nIIII\n@q2\nACGT\n")
put("bad_seq.fq", "@q1\nACGT\n+\nIIII\n@q2\nAC GT\n+\nIIIII\n")

# SAM input for FASTQ/FASTA output.
SAM = """@HD\tVN:1.6\tSO:unsorted
@SQ\tSN:chr1\tLN:1000
@RG\tID:grp1\tSM:s1
p1\t99\tchr1\t10\t60\t4M\t=\t50\t44\tACGT\tABCD\tRG:Z:grp1\tBC:Z:ACGT-GGTT\tQT:Z:IIII IIII\tNM:i:0
p1\t147\tchr1\t50\t60\t4M\t=\t10\t-44\tACGG\tEFGH\tRG:Z:grp1\tBC:Z:ACGT-GGTT\tMD:Z:3T0
s1\t0\tchr1\t100\t0\t6M\t*\t0\t0\tGATTAC\t*\tRX:Z:ACGT\tXB:B:c,1,-2\tXF:f:1.5
s2\t16\tchr1\t200\t0\t5M\t*\t0\t0\tACGTN\t!#%')\tOX:Z:TTGG\tMI:Z:mol7
s3\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\tBC:Z:NNNN
s4\t256\tchr1\t300\t0\t4M\t*\t0\t0\tACGT\tIIII
s5\t2048\tchr1\t300\t0\t4M\t*\t0\t0\tACGT\tIIII\tXA:A:q\tXH:H:BEEF
u1\t77\t*\t0\t0\t*\t*\t0\t0\tAACC\tIIII\tBC:Z:AC
u1\t141\t*\t0\t0\t*\t*\t0\t0\tGGTT\tJJJJ\tBC:Z:XYZW
u2\t69\t*\t0\t0\t*\t*\t0\t0\tRYKMSWBDHV\t0123456789\tRX:Z:AAAA-CCCC
"""
put("aln.sam", SAM)

# htslib's seq_nt16_table maps the digits 0-3 to A, C, G, T (detection and encoding).
put("digits.fq", "@d1\n0123ACGT\n+\nIIIIIIII\n@d2\nT0123\n+\nIIIII\n")
put("digits_second.fq", "@r\nT0123\n+\nIIIII\n")
# A fourth byte <= 4 is taken for a binary magic number before FASTQ is considered.
put("binary4.fq", b"@ab\x01\nACGT\n+\nIIII\n")
