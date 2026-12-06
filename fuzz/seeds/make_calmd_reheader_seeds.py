"""Seeds for the calmd_records, reheader_input, view_edits and addreplacerg_header fuzz targets,
from the small test fixtures (run from the repository root; layouts in each target's
`fuzzing` module)."""

import gzip
import struct
from pathlib import Path

SMALL = Path("tests/data/small")
SEEDS = Path("fuzz/seeds")


def bam_records(path):
    data = gzip.decompress((SMALL / path).read_bytes())
    assert data[:4] == b"BAM\1"
    (l_text,) = struct.unpack_from("<i", data, 4)
    at = 8 + l_text
    (n_ref,) = struct.unpack_from("<i", data, at)
    at += 4
    for _ in range(n_ref):
        (l_name,) = struct.unpack_from("<i", data, at)
        at += 8 + l_name
    recs = []
    while at + 4 <= len(data):
        (n,) = struct.unpack_from("<i", data, at)
        recs.append(data[at + 4:at + 4 + n])
        at += 4 + n
    return data[8:8 + l_text], recs


def framed(recs):
    return b"".join(struct.pack("<I", len(r)) + r for r in recs)


def ref(path, name, n):
    seq, on = [], False
    for line in (SMALL / path).read_text().splitlines():
        if line.startswith(">"):
            on = line[1:].split()[0] == name
        elif on:
            seq.append(line)
    return "".join(seq)[:n].encode()


def write(target, name, data):
    d = SEEDS / target
    d.mkdir(parents=True, exist_ok=True)
    (d / name).write_bytes(data)


# calmd_records: <bits><BAQ flag><reference>\n<records>; the fixture's tid 0 reads.
_, recs = bam_records("calmd/reads.bam")
rf = ref("calmd/ref.fa", "chr1", 1500)
for i, (bits, baq) in enumerate([(0, 0), (1, 0), (2, 0), (4, 0), (8, 0), (16, 0), (32, 0),
                                 (32, 2), (32, 4 | 8), (64, 0), (96, 1), (0x80 | 7, 0)]):
    write("calmd_records", f"seed{i:02d}", bytes([bits, baq]) + rf + b"\n" + framed(recs[:12]))

# view_edits: <bits><-z argument>\t<region>\n<records>.
for name, src in [("backs", "view_bzp/backs.bam"), ("pairs", "view_bzp/pairs.bam")]:
    _, recs = bam_records(src)
    for i, (bits, z, reg) in enumerate([(2, b"", b"a:1-100"), (3, b"all", b"b"),
                                        (1, b"pos,mqual", b"a:5"), (7, b"cigar", b"."),
                                        (11, b"off,unmap", b"*"), (2, b"aux", b"{a}:1-2")]):
        write("view_edits", f"seed-{name}-{i}",
              bytes([bits]) + z + b"\t" + reg + b"\n" + framed(recs[:20]))

# addreplacerg_header: <bits><-r text or -R ID>\n<header text>.
text, _ = bam_records("addreplacerg/reads.bam")
text = text.rstrip(b"\0")
for i, (bits, arg) in enumerate([(0, b"@RG\\tID:new\\tSM:x"), (1, b"@RG\tID:grpA\tSM:o"),
                                 (2, b"ID:n\\tSM:a\\\\b"), (4, b"grpB"), (8, b""),
                                 (0, b"@RG\tSM:x"), (0, b"ID:x\tbad")]):
    write("addreplacerg_header", f"seed{i}", bytes([bits]) + arg + b"\n" + text)

# reheader_input: <bits><file>; whole small files, the start of the larger CRAMs.
for i, (bits, src, cut) in enumerate([(0, "calmd/reads.bam", None), (1, "calmd/reads.cram", None),
                                      (0, "view_bzp/backs.bam", None),
                                      (3, "reheader/in30.cram", 8000),
                                      (0, "reheader/in31.cram", 8000),
                                      (5, "reheader/in21.cram", 8000)]):
    data = (SMALL / src).read_bytes()
    write("reheader_input", f"seed{i}", bytes([bits]) + (data[:cut] if cut else data))
