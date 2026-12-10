"""Extra fixtures for `samx ampliconclip` / `ampliconstats` (run by make.sh).

Writes, into the directory given as argv[1]:
- ref.fa: chr1 (3000), chr2 (2500), chrX (1000, no primers)
- edge.bed: ARTIC-style overlapping amplicons with names, scores, strands, an alternative primer,
  comments / track / browser / blank lines, a CRLF line and a reference missing from the header
- edge3.bed (3 columns), bad_strand.bed, empty.bed (comments only), one_ref.bed (chr1 only)
- edge.sam: paired reads at the primers (with jitter inside and outside the tolerance) plus
  unmapped, QC-failed, secondary, supplementary, duplicate, single-end, mate-unmapped, off-target,
  primer-only, short, chimeric and no-QUAL reads, reads with leading I / S / H, deletions across
  the clip point, OA / NM / MD / B-array tags, reads on chrX and unplaced reads
- edge2.sam: a second sample (another seed, SM sampleB); unsorted.sam: edge.sam shuffled;
  badhdr.sam: edge.sam with a different chr1 length; norg.sam: edge.sam without @RG
- noseq.sam: primer reads without SEQ (soft clipping only; hard clipping them crashes samtools)
- longcig.sam: a read with a 70000-operation CIGAR starting at a primer
"""

from __future__ import annotations

import random
import sys
from pathlib import Path

REFS = [("chr1", 3000), ("chr2", 2500), ("chrX", 1000)]
PLEN_L, PLEN_R = 22, 24


def amplicons(ref: str) -> list[tuple[int, int]]:
    """(left primer start, right primer end) per amplicon, overlapping like ARTIC schemes."""
    if ref == "chr1":
        return [(100 + i * 300, 100 + i * 300 + 350) for i in range(8)]
    return [(60 + i * 280, 60 + i * 280 + 330) for i in range(4)]


def bed_lines() -> list[str]:
    out = ["# primer scheme", "track name=primers", "browser position chr1:1-3000", ""]
    for ref in ("chr1", "chr2"):
        for i, (ls, re_) in enumerate(amplicons(ref)):
            n = f"{ref}_{i + 1}"
            out.append(f"{ref}\t{ls}\t{ls + PLEN_L}\t{n}_LEFT\t{i % 3 + 1}\t+")
            if ref == "chr1" and i == 2:
                out.append(f"{ref}\t{ls + 6}\t{ls + 6 + PLEN_L}\t{n}_LEFT_alt\t1\t+")
            out.append(f"{ref}\t{re_ - PLEN_R}\t{re_}\t{n}_RIGHT\t{i % 3 + 1}\t-")
    out.append("chrZ\t10\t30\tchrZ_1_LEFT\t1\t+")
    out.append("chrZ\t300\t320\tchrZ_1_RIGHT\t1\t-")
    return out


def reflen(cigar: list[tuple[int, str]]) -> int:
    return sum(n for n, op in cigar if op in "MDN=X")


def qlen(cigar: list[tuple[int, str]]) -> int:
    return sum(n for n, op in cigar if op in "MIS=X")


def cstr(cigar: list[tuple[int, str]]) -> str:
    return "".join(f"{n}{op}" for n, op in cigar)


FWD_CIGARS = [
    [(150, "M")], [(150, "M")], [(150, "M")], [(3, "S"), (147, "M")], [(60, "M"), (2, "D"), (90, "M")],
    [(50, "M"), (4, "I"), (96, "M")], [(2, "H"), (148, "M")], [(20, "M"), (5, "D"), (130, "M")],
    [(10, "M"), (5, "N"), (140, "M")], [(148, "M"), (2, "S")], [(3, "I"), (147, "M")],
    [(15, "M"), (1, "I"), (134, "M")],
]
REV_CIGARS = [
    [(150, "M")], [(150, "M")], [(150, "M")], [(147, "M"), (3, "S")], [(90, "M"), (2, "D"), (60, "M")],
    [(96, "M"), (4, "I"), (50, "M")], [(148, "M"), (2, "H")], [(130, "M"), (5, "D"), (20, "M")],
    [(140, "M"), (5, "N"), (10, "M")], [(2, "S"), (148, "M")], [(147, "M"), (3, "I")],
    [(134, "M"), (1, "I"), (15, "M")],
]


class Gen:
    def __init__(self, seed: int, sample: str, pairs: int) -> None:
        self.r = random.Random(seed)
        self.sample = sample
        self.pairs = pairs
        self.recs: list[tuple[int, int, str]] = []  # (tid, pos, line)
        self.n = 0

    def name(self, tag: str) -> str:
        self.n += 1
        return f"{tag}{self.n:04d}"

    def seq(self, n: int) -> str:
        return "".join(self.r.choice("ACGT") for _ in range(n))

    def qual(self, n: int) -> str:
        return "".join(chr(33 + self.r.randint(2, 40)) for _ in range(n))

    def tags(self) -> list[str]:
        t = []
        k = self.r.random()
        if k < 0.4:
            t.append(f"NM:i:{self.r.randint(0, 3)}")
            t.append("MD:Z:" + str(self.r.randint(20, 150)))
        elif k < 0.5:
            t.append("MD:Z:75")
        elif k < 0.55:
            t.append("NM:i:1")
        if self.r.random() < 0.1:
            t.append("OA:Z:chr1,50,+,10M,60,0;")
        if self.r.random() < 0.1:
            t.append("ZB:B:s,1,-2,3")
        t.append(f"XS:i:{self.r.randint(0, 60)}")
        t.append("RG:Z:g1")
        return t

    def add(self, qname: str, flag: int, ref: str, pos: int, mapq: int, cigar, rnext: str,
            pnext: int, tlen: int, seq: str | None = None, qual: str | None = None,
            tags: list[str] | None = None) -> None:
        """pos and pnext 0-based (-1: none)."""
        tid = next((i for i, (n, _) in enumerate(REFS) if n == ref), len(REFS))
        cig = cstr(cigar) if cigar else "*"
        if seq is None:
            seq = self.seq(qlen(cigar)) if cigar else self.seq(100)
        if qual is None:
            qual = self.qual(len(seq)) if seq != "*" else "*"
        t = self.tags() if tags is None else tags
        line = "\t".join([qname, str(flag), ref, str(pos + 1), str(mapq), cig, rnext, str(pnext + 1),
                          str(tlen), seq, qual] + t)
        self.recs.append((tid, pos if pos >= 0 else 1 << 40, line))

    def pair(self, ref: str, ls: int, re_: int, jl: int, jr: int, extra_flag: int = 0,
             fc=None, rc=None) -> None:
        q = self.name("p")
        fc = fc or self.r.choice(FWD_CIGARS)
        rc = rc or self.r.choice(REV_CIGARS)
        fpos = max(0, ls + jl)
        rend = re_ + jr
        rpos = rend - reflen(rc)
        tlen = rend - fpos
        mq = self.r.choice([60, 60, 60, 42, 0, 23])
        self.add(q, 99 | extra_flag, ref, fpos, mq, fc, "=", rpos, tlen)
        self.add(q, 147 | extra_flag, ref, rpos, mq, rc, "=", fpos, -tlen)

    def build(self) -> None:
        r = self.r
        for ref in ("chr1", "chr2"):
            amps = amplicons(ref)
            for i, (ls, re_) in enumerate(amps):
                for _ in range(self.pairs):
                    # Most pairs start exactly on the primer (TCOORD counts), some jitter.
                    if r.random() < 0.6:
                        jl, jr = 0, 0
                    else:
                        jl, jr = r.randint(-4, 4), r.randint(-4, 4)
                    self.pair(ref, ls, re_, jl, jr)
                # Outside the default tolerance (5), inside 10.
                self.pair(ref, ls, re_, -8, 9)
                self.pair(ref, ls, re_, 7, -7)
                # Alternative primer start.
                if ref == "chr1" and i == 2:
                    for _ in range(3):
                        self.pair(ref, ls + 6, re_, 0, 0)
                # Off-target start inside the amplicon.
                self.pair(ref, ls + 120, re_ - 40, 0, 0)
                # Flags.
                self.pair(ref, ls, re_, 0, 0, extra_flag=512)
                self.pair(ref, ls, re_, 0, 0, extra_flag=1024)
                q = self.name("s")
                self.add(q, 256 | 99, ref, ls, 0, [(150, "M")], "=", re_ - 150, re_ - ls)
                q = self.name("u")
                self.add(q, 2048 | 16, ref, re_ - 80, 10, [(80, "M")], "*", -1, 0)
                # Primer-only and short reads (clipped to nothing or a few bases).
                q = self.name("o")
                self.add(q, 0, ref, ls, 30, [(PLEN_L, "M")], "*", -1, 0)
                q = self.name("o")
                self.add(q, 16, ref, re_ - PLEN_R, 30, [(PLEN_R, "M")], "*", -1, 0)
                q = self.name("o")
                self.add(q, 0, ref, ls, 30, [(PLEN_L + 4, "M")], "*", -1, 0)
                q = self.name("o")
                self.add(q, 16, ref, re_ - PLEN_R - 3, 30, [(PLEN_R + 3, "M")], "*", -1, 0)
                # Single-end reads.
                q = self.name("e")
                self.add(q, 0, ref, ls, 50, [(120, "M")], "*", -1, 0)
                q = self.name("e")
                self.add(q, 16, ref, re_ - 120, 50, [(120, "M")], "*", -1, 0)
                # Mate unmapped, and its unmapped mate placed at the same position.
                q = self.name("m")
                self.add(q, 73, ref, ls, 60, [(150, "M")], "=", ls, 0)
                self.add(q, 133, ref, ls, 0, None, "=", ls, 0)
                # Read without QUAL.
                q = self.name("n")
                self.add(q, 0, ref, ls, 60, [(100, "M")], "*", -1, 0, qual="*")
            # A pair spanning two amplicons.
            (a0, _), (_, b1) = amps[1], amps[2]
            for _ in range(2):
                self.pair(ref, a0, b1, 0, 0, fc=[(150, "M")], rc=[(150, "M")])
        # chrX: no primers.
        for k in range(4):
            q = self.name("x")
            self.add(q, 0 if k % 2 == 0 else 16, "chrX", 100 + k * 50, 60, [(100, "M")], "*", -1, 0)
        # Unplaced reads.
        for _ in range(3):
            q = self.name("z")
            self.add(q, 4, "*", -1, 0, None, "*", -1, 0)

    def header(self, chr1_len: int = 3000, rg: bool = True, so: str = "coordinate") -> str:
        h = [f"@HD\tVN:1.6\tSO:{so}"]
        for n, ln in REFS:
            h.append(f"@SQ\tSN:{n}\tLN:{chr1_len if n == 'chr1' else ln}")
        if rg:
            h.append(f"@RG\tID:g1\tSM:{self.sample}\tPL:ILLUMINA")
        h.append("@PG\tID:bwa\tPN:bwa\tVN:0.7.17")
        return "\n".join(h) + "\n"

    def body(self, shuffle: bool = False) -> str:
        recs = list(self.recs)
        if shuffle:
            random.Random(7).shuffle(recs)
        else:
            recs.sort(key=lambda x: (x[0], x[1]))
        return "".join(line + "\n" for _, _, line in recs)


def main() -> None:
    out = Path(sys.argv[1])
    rr = random.Random(1)
    with open(out / "ref.fa", "w") as f:
        for n, ln in REFS:
            s = "".join(rr.choice("ACGT") for _ in range(ln))
            f.write(f">{n}\n")
            for i in range(0, ln, 60):
                f.write(s[i:i + 60] + "\n")

    lines = bed_lines()
    # One CRLF line.
    body = "\n".join(lines) + "\n"
    body = body.replace("chr2_1_RIGHT\t1\t-\n", "chr2_1_RIGHT\t1\t-\r\n")
    (out / "edge.bed").write_bytes(body.encode())
    three = [ln for ln in lines if ln and not ln.startswith(("#", "track", "browser"))]
    (out / "edge3.bed").write_text("".join("\t".join(x.split("\t")[:3]) + "\n" for x in three))
    (out / "one_ref.bed").write_text("".join(x + "\n" for x in three if x.startswith("chr1\t")))
    (out / "bad_strand.bed").write_text("chr1\t100\t122\tp1\t1\t+\nchr1\t428\t450\tp2\t1\tx\n")
    (out / "empty.bed").write_text("# nothing\ntrack name=x\n\n")

    g = Gen(11, "sampleA", 12)
    g.build()
    (out / "edge.sam").write_text(g.header() + g.body())
    (out / "unsorted.sam").write_text(g.header(so="unsorted") + g.body(shuffle=True))
    (out / "badhdr.sam").write_text(g.header(chr1_len=3100) + g.body())
    (out / "norg.sam").write_text(g.header(rg=False) + g.body().replace("\tRG:Z:g1", ""))

    g2 = Gen(22, "sampleB", 6)
    g2.build()
    (out / "edge2.sam").write_text(g2.header() + g2.body())

    g3 = Gen(33, "sampleC", 0)
    for i, (ls, re_) in enumerate(amplicons("chr1")[:3]):
        g3.add(g3.name("q"), 0, "chr1", ls, 60, [(100, "M")], "*", -1, 0, seq="*", qual="*")
        g3.add(g3.name("q"), 16, "chr1", re_ - 100, 60, [(100, "M")], "*", -1, 0, seq="*", qual="*")
        g3.add(g3.name("q"), 0, "chr1", ls + 50, 60, [(100, "M")], "*", -1, 0, seq="*", qual="*")
    (out / "noseq.sam").write_text(g3.header() + g3.body())

    g4 = Gen(44, "sampleD", 0)
    ls, _ = amplicons("chr1")[0]
    big = [(1, "M"), (1, "I")] * 35000
    g4.add("long1", 0, "chr1", ls, 60, big, "*", -1, 0, tags=["NM:i:35000", "RG:Z:g1"])
    g4.add("long2", 0, "chr1", ls + 300, 60, big, "*", -1, 0, tags=["RG:Z:g1"])
    hdr = g4.header().replace("SN:chr1\tLN:3000", "SN:chr1\tLN:100000")
    (out / "longcig.sam").write_text(hdr + g4.body())


if __name__ == "__main__":
    main()
