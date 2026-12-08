#!/usr/bin/env python3
"""Extra `samx import` fixtures (python3 gen.py). The other files here are samtools 1.25's own
test inputs: test/import/* as is, test/bam2fq/N.fq.expected as bam2fq_N.fq."""

import gzip
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def put(name, data):
    if isinstance(data, str):
        data = data.encode()
    with open(os.path.join(HERE, name), "wb") as f:
        f.write(data)


def fq(recs):
    return "".join(f"@{n}\n{s}\n+\n{q}\n" for n, s, q in recs)


R1 = [("p1/1 XA:i:3\tRG:Z:old", "ACGTN", "IIIII"), ("p2/1", "ggcc", "####"), ("p3", "T", "~")]
R2 = [("p1/2", "TTGCA", "JJJJJ"), ("p2/2", "AAAA", "$$$$"), ("p3", "", "")]
put("r1.fq", fq(R1))
put("r2.fq", fq(R2))
put("r2_short.fq", fq(R2[:2]))
put("r1.fq.gz", gzip.compress(fq(R1).encode(), mtime=0))
put("r1_crlf.fq", fq(R1).replace("\n", "\r\n"))
put("i1.fq", fq([("p1", "ACGT", "ABCD"), ("p2", "", ""), ("p3", "nRu", "!!~")]))
put("i2.fa", ">p1\nGG\n>p2\nT\n>p3\nAAAA\n")
put("tagged.fq", fq([("t1 XA:Z:foo\tXB:i:300\tXC:i:-5", "AC", "II"), ("t2 XB:i:1", "GT", "II")]))
put("interleaved.fq", fq([("q1/1", "AC", "II"), ("q1/2", "GT", "II"), ("q2/1", "AA", "II"), ("q2/2", "CC", "II")]))
put("casava.fq", fq([("c1 1:N:0:ACGT", "AC", "II"), ("c1 2:Y:0:ACGT+TTTT", "GT", "II")]))
put("umi.fq", fq([("A:1:F:1:1:1:2:ACGT 1:N:0:GG", "AC", "II"), ("A:1:F:1:1:1:3:AC+GT", "GT", "II")]))
put("name2.fq", fq([("SRR1.1 orig/1 len=2", "AC", "II"), ("SRR1.2 orig/2", "GT", "II")]))
put("reads.fa", ">f1 desc\nACGT\nAC\n>f2\nGG\n")
put("bad_qual.fq", fq([("b1", "ACGT", "IIII")]) + "@b2\nACGT\n+\nII\n")
put("aln.sam", "@HD\tVN:1.6\nr1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n")
put("big_order.fq", "".join(f"@n{i}\nA\n+\nI\n" for i in range(300)))
