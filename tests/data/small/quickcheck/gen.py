"""Text and hand-built binary inputs for the `samx quickcheck` fixtures (see make.sh).

Writes into the directory given as the only argument. Files that need samtools/bgzip are made
from these by make.sh in the reference image.
"""

import bz2
import gzip
import lzma
import os
import random
import struct
import sys

T = sys.argv[1]


def w(name, data):
    if isinstance(data, str):
        data = data.encode()
    with open(os.path.join(T, name), "wb") as f:
        f.write(data)


rng = random.Random(7)
c1 = "".join(rng.choice("ACGT") for _ in range(300))
c2 = "".join(rng.choice("ACGT") for _ in range(200))
w("ref.fa", ">c1\n" + "\n".join(c1[i:i + 60] for i in range(0, 300, 60)) + "\n>c2\n"
  + "\n".join(c2[i:i + 60] for i in range(0, 200, 60)) + "\n")

HDR = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:300\n@SQ\tSN:c2\tLN:200\n" \
      "@RG\tID:g1\tSM:s1\n@PG\tID:p1\tPN:gen\n@CO\tfixture\n"


def rec(name, flag, ref, pos, cigar, seq, rnext="*", pnext=0, tlen=0, tags=""):
    qual = "".join(chr(33 + (i * 7) % 40) for i in range(len(seq))) if seq != "*" else "*"
    line = f"{name}\t{flag}\t{ref}\t{pos}\t60\t{cigar}\t{rnext}\t{pnext}\t{tlen}\t{seq}\t{qual}"
    return line + (("\t" + tags) if tags else "") + "\n"


recs = []
for i in range(40):
    ref, refseq = ("c1", c1) if i < 25 else ("c2", c2)
    pos = 1 + (i * 7) % (len(refseq) - 40)
    recs.append(rec(f"r{i:03d}", 0 if i % 3 else 16, ref, pos, "30M", refseq[pos - 1:pos + 29],
                    tags="RG:Z:g1"))
recs.append(rec("u1", 4, "*", 0, "*", "ACGTACGTAA"))
w("ok.sam", HDR + "".join(recs))
w("ok_crlf.sam", (HDR + "".join(recs)).replace("\n", "\r\n"))
w("nosq.sam", "@HD\tVN:1.6\n@CO\tno refs\n" + rec("u1", 4, "*", 0, "*", "ACGT")
  + rec("u2", 4, "*", 0, "*", "GGCC"))
w("hdonly.sam", "@HD\tVN:1.6\n")
w("sqonly.sam", "@SQ\tSN:c1\tLN:300\n")
w("headerless.sam", rec("u1", 4, "*", 0, "*", "ACGT") + rec("u2", 4, "*", 0, "*", "GG"))
w("headerless_mapped.sam", rec("m1", 0, "c1", 5, "4M", "ACGT"))
# Header lines htslib rejects (or accepts) while reading a SAM file.
w("bad_sq_noln.sam", "@HD\tVN:1.6\n@SQ\tSN:c1\n")
w("bad_sq_ln0.sam", "@SQ\tSN:c1\tLN:0\n")
w("bad_sq_nosn.sam", "@SQ\tLN:10\n")
w("bad_sq_dup.sam", "@SQ\tSN:c1\tLN:10\n@SQ\tSN:c1\tLN:10\n")
w("bad_sq_duplen.sam", "@SQ\tSN:c1\tLN:10\n@SQ\tSN:c1\tLN:20\n")
w("bad_rg_noid.sam", "@SQ\tSN:c1\tLN:10\n@RG\tSM:x\n")
w("bad_pg_noid.sam", "@SQ\tSN:c1\tLN:10\n@PG\tPN:x\n")
w("bad_type.sam", "@SQ\tSN:c1\tLN:10\n@XY\tAB:c\n")
w("bad_type_digit.sam", "@SQ\tSN:c1\tLN:10\n@H1\tVN:1.6\n")
w("bad_tag_short.sam", "@HD\tVN\n@SQ\tSN:c1\tLN:10\n")
w("bad_tag_notab.sam", "@HDVN:1.6\n@SQ\tSN:c1\tLN:10\n")
w("bad_at_only.sam", "@\n@SQ\tSN:c1\tLN:10\n")
w("ok_co_bare.sam", "@SQ\tSN:c1\tLN:10\n@CO\n")
w("ok_sq_big.sam", "@SQ\tSN:c1\tLN:4294967296\n")
w("ok_sq_negln.sam", "@SQ\tSN:c1\tLN:-5\n")
w("ok_sq_lnjunk.sam", "@SQ\tSN:c1\tLN:12abc\n")
w("ok_hd_late.sam", "@SQ\tSN:c1\tLN:10\n@HD\tVN:1.6\n")
w("s.fa", ">c1 desc\nACGTACGT\nAC\n>c2\nNNNN\n")
w("s.fq", "@q1/1 d\nACGT\n+\nIIII\n@q1/2\nTT\n+\n##\n")
w("s.vcf", "##fileformat=VCFv4.2\n##contig=<ID=c1,length=300>\n"
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nc1\t5\t.\tA\tC\t.\t.\t.\n")
w("s.bed", "c1\t10\t20\nc2\t5\t9\n")
w("text.txt", "hello world\nthis is text\n")
w("empty.sam", "")
w("garbage.bin", bytes(rng.randrange(256) for _ in range(3000)))
# An htsget redirect htslib rejects (samx does not follow valid ones).
w("htsget.json", ' {"htsget": 5}\n')
w("x.crypt4gh", b"crypt4gh\x01\x00\x00\x00" + bytes(40))
w("x.d4", b"\xdd4dt" + bytes(60))
w("bcf_raw.bcf", b"BCF\x02\x02" + struct.pack("<I", 5) + b"##x\n\0")
w("razf.gz", b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\x03\x08\x00RAZF" + bytes(4) + bytes(40))
w("zstd.sam.zst", b"\x28\xb5\x2f\xfd" + bytes(60))
w("xz.sam.xz", lzma.compress((HDR + "".join(recs)).encode(), format=lzma.FORMAT_XZ))
w("xz.vcf.xz", lzma.compress(b"##fileformat=VCFv4.2\n#CHROM\tPOS\n", format=lzma.FORMAT_XZ))
w("bz2.sam.bz2", bz2.compress((HDR + "".join(recs)).encode()))
w("bz2_empty.bz2", bz2.compress(b""))
w("gzip_trunc.sam.gz", gzip.compress((HDR + "".join(recs)).encode(), mtime=0)[:300])
w("bgzf_tiny.gz", b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00\x10")
