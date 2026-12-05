"""Text inputs for the `samx head` fixtures (see make.sh). Writes into the directory given."""

import gzip
import os
import random
import sys

T = sys.argv[1]


def w(name, data):
    if isinstance(data, str):
        data = data.encode()
    with open(os.path.join(T, name), "wb") as f:
        f.write(data)


rng = random.Random(11)
c1 = "".join(rng.choice("ACGT") for _ in range(400))
c2 = "".join(rng.choice("ACGT") for _ in range(300))
w("ref.fa", ">c1\n" + "\n".join(c1[i:i + 60] for i in range(0, 400, 60)) + "\n>c2\n"
  + "\n".join(c2[i:i + 60] for i in range(0, 300, 60)) + "\n")
w("refnames.fai", "c1\t400\nc2\t300\r\nc3\t\nnotab\n")

HDR = ("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:400\tAS:x\n@SQ\tSN:c2\tLN:300\n"
       "@RG\tID:g1\tSM:s1\tPL:ILLUMINA\n@RG\tID:g2\tSM:s2\n@PG\tID:p1\tPN:gen\tCL:gen.py x\n"
       "@CO\tfirst comment\n@CO\tsecond\tcomment\n")


def qual(n, k=0):
    return "".join(chr(33 + (i * 7 + k) % 41) for i in range(n))


def rec(name, flag, ref, pos, mapq, cigar, rnext, pnext, tlen, seq, q=None, tags=""):
    if q is None:
        q = qual(len(seq)) if seq != "*" else "*"
    line = f"{name}\t{flag}\t{ref}\t{pos}\t{mapq}\t{cigar}\t{rnext}\t{pnext}\t{tlen}\t{seq}\t{q}"
    return line + (("\t" + tags) if tags else "") + "\n"


recs = []
for i in range(120):
    ref, refseq = ("c1", c1) if i < 70 else ("c2", c2)
    pos = 1 + (i * 3) % (len(refseq) - 60)
    L = 36 + i % 9
    seq = refseq[pos - 1:pos - 1 + L]
    if i % 11 == 3:
        cig = f"5S{L - 10}M2I3M"
    elif i % 13 == 4:
        cig = f"{L - 6}M2D6M"
    else:
        cig = f"{L}M"
    flag = [0, 16, 99, 147, 1024, 256, 2048, 512][i % 8]
    tags = [f"RG:Z:g{1 + i % 2}", f"NM:i:{i % 4}", f"XF:f:{i / 7:.5f}", "XB:B:s,-1,2,3",
            f"XA:A:{'ACGT'[i % 4]}", "XH:H:1AE3", f"XI:i:{-i * 1000}", "XC:B:f,0.5,1e-05"]
    rnext, pnext = ("=", pos + 50) if flag in (99, 147) else ("*", 0)
    recs.append(rec(f"r{i:03d}", flag, ref, pos, (i * 5) % 61, cig, rnext, pnext,
                    (100 if flag == 99 else -100 if flag == 147 else 0), seq,
                    tags="\t".join(tags[: 1 + i % len(tags)])))
recs.append(rec("u1", 4, "*", 0, 0, "*", "*", 0, 0, "acgtNNRYacgu"))
recs.append(rec("u2", 4, "*", 0, 0, "*", "*", 0, 0, "*"))
BODY = "".join(recs)
w("ok.sam", HDR + BODY)
w("ok_crlf.sam", (HDR + BODY).replace("\n", "\r\n"))
w("ok_nonl.sam", (HDR + BODY).rstrip("\n"))
w("hdr_odd.sam", "@SQ\tSN:c1\tLN:400\n@HD\tVN:1.6\n@CO\n@CO\tx\r\n@RG\tID:a\n")
w("nosq.sam", "@HD\tVN:1.6\n@CO\tno refs\n" + rec("u1", 4, "*", 0, 0, "*", "*", 0, 0, "ACGT")
  + rec("m1", 0, "c1", 5, 0, "4M", "*", 0, 0, "ACGT"))
w("nosq_unmapped.sam", "@HD\tVN:1.6\n" + rec("u1", 4, "*", 0, 0, "*", "*", 0, 0, "ACGT"))
w("headerless.sam", rec("u1", 4, "*", 0, 0, "*", "*", 0, 0, "ACGT")
  + rec("u2", 4, "*", 0, 0, "*", "*", 0, 0, "GG"))
w("headerless_mapped.sam", rec("m1", 0, "c1", 5, 0, "4M", "*", 0, 0, "ACGT"))
# Records htslib repairs or rejects.
fix = [
    rec("unknown_ref", 0, "cX", 10, 30, "4M", "*", 0, 0, "ACGT"),
    rec("unknown_mate", 1, "c1", 10, 30, "4M", "cY", 20, 0, "ACGT"),
    rec("pos0", 0, "c1", 0, 30, "4M", "*", 0, 0, "ACGT"),
    rec("nocigar", 0, "c1", 10, 30, "*", "*", 0, 0, "ACGT"),
    rec("mate_pos0", 1, "c1", 10, 30, "4M", "c2", 0, 0, "ACGT"),
    rec("hiflag", 4096 + 4, "*", 0, 0, "*", "*", 0, 0, "ACGT"),
    rec("hiflag_mapped", 0x8000, "c1", 12, 30, "4M", "=", 30, 0, "ACGT"),
    rec("eq_star", 1, "*", 0, 0, "*", "=", 0, 0, "ACGT"),
    rec("lower", 0, "c1", 20, 30, "6M", "*", 0, 0, "acgtnu"),
    rec("iupac", 0, "c1", 30, 30, "8M", "*", 0, 0, "MRWSYKVH"),
    rec("noqual", 0, "c1", 40, 30, "4M", "*", 0, 0, "ACGT", q="*"),
    rec("tags", 0, "c1", 50, 30, "4M", "*", 0, 0, "ACGT",
        tags="Xf:f:3.14159265\tXg:f:1e20\tXh:f:-0.000001\tXz:Z:hello world\tXb:B:C,1,2,255\t"
             "Xc:B:i,-2147483648,2147483647\tXd:B:I,0,4294967295\tXi:i:4294967295\tXj:i:-2147483648"),
]
w("fixups.sam", "@SQ\tSN:c1\tLN:400\n@SQ\tSN:c2\tLN:300\n" + "".join(fix))
w("badrec.sam", "@SQ\tSN:c1\tLN:400\n" + rec("good1", 0, "c1", 1, 0, "4M", "*", 0, 0, "ACGT")
  + rec("good2", 4, "*", 0, 0, "*", "*", 0, 0, "AC") + "bad line\n"
  + rec("after", 4, "*", 0, 0, "*", "*", 0, 0, "AC"))
w("badcigar.sam", "@SQ\tSN:c1\tLN:400\n" + rec("good1", 0, "c1", 1, 0, "4M", "*", 0, 0, "ACGT")
  + rec("bad", 0, "c1", 1, 0, "5M", "*", 0, 0, "ACGT"))
w("blankline.sam", "@SQ\tSN:c1\tLN:400\n" + rec("good1", 0, "c1", 1, 0, "4M", "*", 0, 0, "ACGT")
  + "\n" + rec("good2", 0, "c1", 1, 0, "4M", "*", 0, 0, "ACGT"))
w("badhdr.sam", "@SQ\tSN:c1\n" + rec("good1", 4, "*", 0, 0, "*", "*", 0, 0, "ACGT"))
w("gzip.sam.gz", gzip.compress((HDR + BODY).encode(), mtime=0))
w("gzip_trunc.sam.gz", gzip.compress((HDR + BODY).encode(), mtime=0)[:1500])
# FASTA / FASTQ: with `-h 0` samtools prints them as unmapped records.
w("s.fa", ">c1 desc here\nACGTACGTAC\nACG\n>c2\nNNNN\n>c3/1\nAC\n\nGT\n>/2\nA\n>c4\n>c5\tx\nacgu\n")
w("s.fq", "@q1/1 desc\nACGT\n+\nIIII\n@q2/2\nAC\n+q2\n#I\n@q3/3\nACG\n+\nII\nI\n"
  "@q4\n\n+\n\n@q5 \tc\nRYK\n+\n!~ \n")
w("bad.fq", "@q1\nACGT\n+\nIII\n")
w("bad_prefix.fq", "@q1\nACGT\n+\nIIII\nq2\nAC\n+\nII\n")
w("noplus.fq", "@q1\nACGT\nIIII\n")
w("crlf.fa", ">c1 d\r\nACGT\r\nAC\r\n>c2\r\nGG\r\n")
w("s.vcf", "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
w("empty.sam", "")
w("text.txt", "hello world\n")
