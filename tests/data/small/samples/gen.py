#!/usr/bin/env python3
"""Writes the SAM and FASTA fixtures of tests/data/small/samples into DIR (make.sh turns them into
BAM/CRAM, indexes some and builds the .fai files with the reference samtools).

    python3 gen.py DIR
"""

import os
import random
import sys

out = sys.argv[1]
rnd = random.Random(7)


def write(name, text):
    with open(os.path.join(out, name), "wb") as f:
        f.write(text.encode() if isinstance(text, str) else text)


SQ = "@SQ\tSN:chrA\tLN:1000\n@SQ\tSN:chrB\tLN:500\n"
HD = "@HD\tVN:1.6\tSO:coordinate\n"


def sam(rgs, sq=SQ, reads=False, extra=""):
    t = HD + sq + "".join(rgs) + extra
    if reads:
        t += "r1\t0\tchrA\t10\t30\t5M\t*\t0\t0\tACGTA\tIIIII\n" "r2\t16\tchrA\t90\t30\t5M\t*\t0\t0\tACGTA\tIIIII\n" "r3\t0\tchrB\t5\t30\t5M\t*\t0\t0\tACGTA\tIIIII\n"
    return t


def rg(i, sm, **kw):
    s = f"@RG\tID:rg{i}"
    if sm is not None:
        s += f"\tSM:{sm}"
    for k, v in kw.items():
        s += f"\t{k}:{v}"
    return s + "\n"


write("none.sam", sam([]))
write("s1.sam", sam([rg(1, "alpha")]))
write("s2.sam", sam([rg(1, "zeta"), rg(2, "alpha")]))
write("s3.sam", sam([rg(1, "NA12878"), rg(2, "NA12891"), rg(3, "NA12892")]))
for n in (5, 10, 40, 200):
    names = [f"sample_{i:03d}" for i in range(n)]
    rnd.shuffle(names)
    write(f"s{n}.sam", sam([rg(i, s) for i, s in enumerate(names)]))
# many read groups, few samples, repeated and interleaved
write("dups.sam", sam([rg(i, f"S{i % 3}") for i in range(9)] + [rg(20 + i, "S1") for i in range(3)]))
# the same read group ID twice (htslib keeps both lines)
write("dupid.sam", sam([rg(1, "a"), rg(1, "b"), rg(2, "b")]))
# read groups without SM, with an empty SM, with other tags
write("nosm.sam", sam([rg(1, None, LB="lib1"), rg(2, "has"), rg(3, None)]))
write("emptysm.sam", sam([rg(1, ""), rg(2, "x"), rg(3, "")]))
write("onlyempty.sam", sam([rg(1, "")]))
write(
    "tags.sam",
    sam(
        [
            rg(1, "smA", LB="libA", PU="pu1", PL="ILLUMINA"),
            rg(2, "smB", LB="libB", PU="pu2", PL="ILLUMINA"),
            rg(3, "smA", LB="libC", PL="PACBIO"),
            rg(4, None, LB="libA", CN="cn"),
        ]
    ),
)
write("utf8.sam", sam([rg(1, "café"), rg(2, "naïve"), rg(3, "日本"), rg(4, "plain"), rg(5, "éé")]))
write("longsm.sam", sam([rg(i, ("L%d_" % i) * 40) for i in range(4)]))
write("spaces.sam", sam([rg(1, "with space"), rg(2, "trailing "), rg(3, " leading"), rg(4, "a:b:c")]))
write("case.sam", sam([rg(1, "Sample"), rg(2, "sample"), rg(3, "SAMPLE")]))
write("numeric.sam", sam([rg(i, str(v)) for i, v in enumerate([10, 9, 100, 1, 0, 99, 5])]))
# tag value that merely starts like another tag, and a second SM on one line
write("sm_twice.sam", sam(["@RG\tID:r1\tSM:first\tSM:second\n", "@RG\tID:r2\tLB:SM:no\tSM:yes\n"]))
# header oddities
write("rg_noid.sam", sam(["@RG\tSM:orphan\n"]))
write("comment_rg.sam", sam([rg(1, "real")], extra="@CO\t@RG\tID:fake\tSM:fake\n"))
write("pg_between.sam", HD + SQ + rg(1, "one") + "@PG\tID:p\tPN:x\n" + rg(2, "two") + "@CO\tc\n")
write("rg_before_sq.sam", HD + rg(1, "early") + SQ)
write("no_hd.sam", SQ + rg(1, "nohd"))
write("lower_rg.sam", HD + SQ + "@rg\tID:x\tSM:no\n")
for n, line in {
    "bad_sq_nosn": "@SQ\tLN:5\n",
    "bad_sq_noln": "@SQ\tSN:a\n",
    "bad_sq_ln0": "@SQ\tSN:a\tLN:0\n",
    "bad_sq_dup": "@SQ\tSN:a\tLN:5\n@SQ\tSN:a\tLN:5\n",
    "bad_sq_ln2": "@SQ\tSN:a\tLN:5\tLN:6\n",
    "bad_tag": "@RG\tID:r\tSM\n",
    "bad_tab": "@RG\tID:r\t\n",
    "bad_hd": "@HD\n",
    "bad_type": "@XY\tID:r\n",
    "bad_alpha": "@1A\tID:r\n",
    "co_untabbed": "@CO\n",
    "dup_rg": "@RG\tID:r\tSM:a\n@RG\tID:r\tSM:b\n",
    "rg_idlast": "@RG\tSM:a\tID:r\n",
}.items():
    write(n + ".sam", HD + line + ("@RG\tID:ok\tSM:fine\n" if n.startswith("bad") else ""))
# files with records
write("idx.sam", sam([rg(1, "idxd")], reads=True))
write("idx_csi.sam", sam([rg(1, "csid")], reads=True))
write("idx_alt.sam", sam([rg(1, "alt")], reads=True))
write("idx_both.sam", sam([rg(1, "both")], reads=True))
write("idx_bad.sam", sam([rg(1, "bad")], reads=True))
write("idx_cram.sam", sam([rg(1, "cram")], reads=True))
write("idx_nocram.sam", sam([rg(1, "nocram")], reads=True))
write("noidx.sam", sam([rg(1, "plain")], reads=True))
write("idx_x.sam", sam([rg(1, "ext")], reads=True))

# references and the files that match them
A = "@SQ\tSN:chrA\tLN:1000\n@SQ\tSN:chrB\tLN:500\n"
B = "@SQ\tSN:chrA\tLN:1000\n@SQ\tSN:chrB\tLN:600\n"
C = "@SQ\tSN:chrA\tLN:1000\n"
D = "@SQ\tSN:chrB\tLN:500\n@SQ\tSN:chrA\tLN:1000\n"
write("m_A.sam", sam([rg(1, "onA")], sq=A))
write("m_B.sam", sam([rg(1, "onB")], sq=B))
write("m_C.sam", sam([rg(1, "onC")], sq=C))
write("m_D.sam", sam([rg(1, "onD")], sq=D))
write("m_none.sam", sam([rg(1, "nosq")], sq=""))
write("m_other.sam", sam([rg(1, "other")], sq="@SQ\tSN:chrX\tLN:1000\n@SQ\tSN:chrB\tLN:500\n"))
write("m_big.sam", sam([rg(1, "big")], sq="@SQ\tSN:big\tLN:3000000000\n"))
write("m_clamp.sam", sam([rg(1, "clamp")], sq="@SQ\tSN:big\tLN:2147483647\n"))
write("m_dupsq.sam", sam([rg(1, "dupsq")], sq="@SQ\tSN:chrA\tLN:1000\n@SQ\tSN:chrB\tLN:500\n"))


def fa(seqs):
    s = ""
    for n, ln in seqs:
        s += f">{n}\n"
        body = "".join(rnd.choice("ACGT") for _ in range(ln))
        s += "".join(body[i : i + 60] + "\n" for i in range(0, ln, 60))
    return s


write("refA.fa", fa([("chrA", 1000), ("chrB", 500)]))
write("refB.fa", fa([("chrA", 1000), ("chrB", 600)]))
write("refC.fa", fa([("chrA", 1000)]))
write("refD.fa", fa([("chrB", 500), ("chrA", 1000)]))
write("refE.fa", fa([("chrA", 1000), ("chrB", 500)]))
write("refbig.fa", ">big\nACGT\n")
write("refbig.fa.fai", "big\t3000000000\t5\t4\t5\n")
write("refclamp.fa", ">big\nACGT\n")
write("refclamp.fa.fai", "big\t3000000000\t5\t4\t5\n")
write("empty.fa", "")
write("empty_list.txt", "")
write("blank_list.txt", "\n")
write("list_missing.txt", "no/such/reference.fa\n")
write("list_dir.txt", ".\n")
