#!/usr/bin/env python3
"""Write the `samx dict` fixtures in this directory (python3 gen.py)."""

import gzip
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def put(name, data):
    if isinstance(data, str):
        data = data.encode()
    with open(os.path.join(HERE, name), "wb") as f:
        f.write(data)


REF = (
    ">chr1 first chromosome\n"
    "ACGTACGTACGTacgtacgtNNNN\n"
    "GATTACA\n"
    ">chrM\tmito\n"
    "acgt acgt\tAC\n"
    "\n"
    "GG\n"
    ">MT\n"
    "TTTT\n"
    ">M\n"
    "A\n"
    ">2\n"
    "*-.xyz=\x01\x7f~!\n"
    ">chrUn_alt\n"
    "CCCCCCCCCC\n"
    ">empty\n"
    ">chr\n"
    "AC\n"
)
put("ref.fa", REF)
put("ref.fa.gz", gzip.compress(REF.encode(), mtime=0))
# Two gzip members, like bgzip output.
put("ref.2member.fa.gz", gzip.compress(REF[:40].encode(), mtime=0) + gzip.compress(REF[40:].encode(), mtime=0))
put("crlf.fa", REF.replace("\n", "\r\n"))
put(
    "weird.fa",
    "junk before\nmore junk\n> spaced name\nACGT\n>a\nAC\n+notqual\nII\n>b\nGG\n@c x\nTT\n>d\nAA\n@\nCC\n",
)
put("noeol.fa", ">x\nACGT\n>y\nGG")
put("reads.fq", "@r1 c\nACGT\n+\nIIII\n@r2\nAC\nGT\n+r2\nII\nII\n@r3\nAAAA\n+\nII\n@r4\nCC\n+\nII\n")
put("reads_noqual.fq", "@r1\nACGT\n+\n")
put("empty.fa", "")
put(
    "alts.txt",
    "@HD\tVN:1.6\n"
    "\n"
    "chrUn_alt\t0\tchr1\t100\n"
    "MT\n"
    "nosuch\tx\n"
    "2\r\n"
    "chrM ",
)
