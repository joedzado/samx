"""Seeds for the amplicon_bed, ampliconclip_records and ampliconstats_records fuzz targets, from
tests/data/small/amplicon. Run from the repo root: python3 fuzz/seeds/make_amplicon_seeds.py"""

import gzip
import struct
from pathlib import Path

SMALL = Path("tests/data/small/amplicon")
SEEDS = Path("fuzz/seeds")


def bam_records(path: Path) -> list[bytes]:
    data = gzip.decompress(path.read_bytes())
    assert data[:4] == b"BAM\x01"
    (l_text,) = struct.unpack_from("<i", data, 4)
    off = 8 + l_text
    (n_ref,) = struct.unpack_from("<i", data, off)
    off += 4
    for _ in range(n_ref):
        (l_name,) = struct.unpack_from("<i", data, off)
        off += 4 + l_name + 4
    recs = []
    while off + 4 <= len(data):
        (n,) = struct.unpack_from("<i", data, off)
        recs.append(data[off:off + 4 + n])
        off += 4 + n
    return recs


def rename(bed: bytes) -> bytes:
    return bed.replace(b"chr1", b"a").replace(b"chr2", b"b").replace(b"chrX", b"c")


def write(target: str, name: str, data: bytes) -> None:
    d = SEEDS / target
    d.mkdir(parents=True, exist_ok=True)
    (d / name).write_bytes(data)


def main() -> None:
    beds = {p.name: p.read_bytes() for p in [*SMALL.glob("*.bed"), *(SMALL / "edge").glob("*.bed")]}
    for n, b in beds.items():
        write("amplicon_bed", n, b)
    edge_bed = rename(beds["edge.bed"])
    recs = bam_records(SMALL / "edge" / "edge.bam")
    chunks = [recs[i:i + 60] for i in range(0, len(recs), 60)][:6]
    # ampliconclip: <bits lo><bits hi><tol><fail-len><unmap-len>\n<BED>\0<records>
    for k, (bits, tol, fail, unmap) in enumerate([(0, 5, 0xff, 0), (0x109, 5, 20, 10),
                                                  (0x1ff, 10, 40, 0xff), (0x0c6, 0, 0, 30)]):
        for j, ch in enumerate(chunks[:3]):
            line = bytes([bits & 0xff, bits >> 8, tol, fail, unmap])
            write("ampliconclip_records", f"seed{k}{j}", line + b"\n" + edge_bed + b"\0" + b"".join(ch))
    # ampliconstats: <max-delta><max-amp><max-amp-len><tcoord-min><tcoord-bin><bits>\n<BED>\0<records>
    for k, opts in enumerate([(94, 250, 127, 18, 1, 0), (69, 30, 60, 8, 5, 3), (64, 8, 50, 9, 1, 12)]):
        for j, ch in enumerate(chunks[:3]):
            write("ampliconstats_records", f"seed{k}{j}", bytes(opts) + b"\n" + edge_bed + b"\0" + b"".join(ch))


if __name__ == "__main__":
    main()
