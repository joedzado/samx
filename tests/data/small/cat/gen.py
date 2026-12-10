"""Write the SAM sources and the hand-made BAMs for the `samx cat` fixtures (see make.sh).
Deterministic: a fixed LCG, no `random` module.

    gen.py sam OUTDIR           SAM sources (big1..3, bighdr, header files)
    gen.py edge OUTDIR          odd BAMs derived from big1.bam and ../merge/a.bam in OUTDIR
"""

import struct
import sys
import zlib
from pathlib import Path

mode, out = sys.argv[1], Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)

state = 20261205


def rnd(n: int) -> int:
    global state
    state = (state * 6364136223846793005 + 1442695040888963407) % (1 << 64)
    return (state >> 33) % n


def seq(n: int) -> str:
    return "".join("ACGT"[rnd(4)] for _ in range(n))


def qual(n: int) -> str:
    return "".join(chr(33 + 2 + rnd(38)) for _ in range(n))


LEN = {"chr1": 5000, "chr2": 4000, "chr3": 3000, "chr4": 500}
ORDER = list(LEN)


def sq():
    return [f"@SQ\tSN:{n}\tLN:{LEN[n]}" for n in ORDER]


def reads(prefix: str, n: int, rg: str) -> list[str]:
    rs = []
    for i in range(n):
        ref = ORDER[rnd(3)]
        pos = 1 + rnd(LEN[ref] - 120)
        flag = [0, 16, 0, 16, 1024][rnd(5)]
        rs.append((ORDER.index(ref), pos, flag, "\t".join(
            [f"{prefix}_{i:04d}", str(flag), ref, str(pos), str(rnd(61)), "100M", "*", "0", "0",
             seq(100), qual(100), f"NM:i:{rnd(5)}", f"RG:Z:{rg}"])))
    rs.sort(key=lambda r: (r[0], r[1], (r[2] >> 4) & 1))
    return [r[3] for r in rs]


def write(name: str, header: list[str], body: list[str]) -> None:
    (out / name).write_text("".join(h + "\n" for h in header) + "".join(r + "\n" for r in body))


# --- BGZF helpers for the hand-made files -----------------------------------------------------
EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


def bgzf_block(data: bytes) -> bytes:
    c = zlib.compressobj(6, zlib.DEFLATED, -15)
    d = c.compress(data) + c.flush()
    n = 18 + len(d) + 8
    return (b"\x1f\x8b\x08\x04\0\0\0\0\0\xff\x06\0BC\x02\0" + struct.pack("<H", n - 1) + d
            + struct.pack("<II", zlib.crc32(data), len(data)))


def bgzf_blocks(path: Path) -> list[tuple[bytes, bytes]]:
    """[(raw block, decompressed)] of a BGZF file."""
    b = path.read_bytes()
    res, p = [], 0
    while p < len(b):
        n = struct.unpack("<H", b[p + 16:p + 18])[0] + 1
        blk = b[p:p + n]
        res.append((blk, zlib.decompress(blk, 31)))
        p += n
    return res


def bam_stream(path: Path) -> bytes:
    return b"".join(d for _, d in bgzf_blocks(path))


def split_header(s: bytes) -> tuple[bytes, bytes, bytes, bytes]:
    """(magic+l_text, text, n_ref+refs, records) of a decompressed BAM."""
    lt = struct.unpack("<I", s[4:8])[0]
    text = s[8:8 + lt]
    p = 8 + lt
    q = p + 4
    for _ in range(struct.unpack("<I", s[p:p + 4])[0]):
        ln = struct.unpack("<I", s[q:q + 4])[0]
        q += 4 + ln + 4
    return s[:8], text, s[p:q], s[q:]


def chunks(b: bytes, n: int) -> bytes:
    return b"".join(bgzf_block(b[i:i + n]) for i in range(0, len(b), n))


if mode == "sam":
    rgs = {"big1": "L1", "big2": "L2", "big3": "L1"}
    for k, (name, rg) in enumerate(rgs.items()):
        write(f"{name}.sam",
              ["@HD\tVN:1.6\tSO:coordinate", *sq(), f"@RG\tID:{rg}\tSM:s{k}\tLB:lib",
               f"@PG\tID:aln{k}\tPN:aln\tVN:{k}", f"@CO\tfile {name}"],
              reads(name, 400, rg))
    # A header of ~300 KB: it spans several BGZF blocks.
    cos = [f"@CO\tcomment {i:05d} " + "lorem ipsum dolor sit amet " * (1 + i % 7) for i in range(600)]
    write("bighdr.sam", ["@HD\tVN:1.6\tSO:coordinate", *sq(), "@RG\tID:BH\tSM:bh", *cos],
          reads("bighdr", 40, "BH"))
    # Header files for -h.
    write("hdrx.sam", ["@HD\tVN:1.4\tSO:unsorted", *sq(), "@RG\tID:H1\tSM:h1", "@RG\tID:L2\tSM:fromhdr",
                       "@PG\tID:hp\tPN:hp", "@CO\tcomment from the header file"], [])
    write("hdr_nosq.sam", ["@HD\tVN:1.6", "@RG\tID:N1\tSM:n1", "@CO\tno references"], [])
    write("hdr_norgid.sam", ["@HD\tVN:1.6", *sq(), "@RG\tSM:noid"], [])
    write("hdr_dups.sam", ["@HD\tVN:1.6", *sq(), "@RG\tID:D1\tSM:a", "@RG\tID:D1\tSM:b", "@RG\tID:L1\tSM:c"], [])
else:
    big1 = out / "big1.bam"
    blocks = bgzf_blocks(big1)
    raw = big1.read_bytes()
    assert raw.endswith(EOF)
    (out / "noeof.bam").write_bytes(raw[:-28])
    (out / "twoeof.bam").write_bytes(raw + EOF)
    # the header block, then 10 (or 27) bytes of the next block: fewer than an EOF marker follow
    (out / "shorttail.bam").write_bytes(blocks[0][0] + blocks[1][0][:10])
    (out / "tail27.bam").write_bytes(blocks[0][0] + blocks[1][0][:27])
    s = bam_stream(big1)
    m, text, refs, recs = split_header(s)
    # a header padded with NULs (l_text counts them)
    hdr = m[:4] + struct.pack("<I", len(text) + 16) + text + bytes(16) + refs
    (out / "padhdr.bam").write_bytes(bgzf_block(hdr) + chunks(recs, 0xff00) + EOF)
    # header and records in one block run, as `bgzip -c` writes a BAM
    (out / "oneblock.bam").write_bytes(chunks(s, 0xff00) + EOF)
    a = bam_stream(out / ".." / "merge" / "a.bam")
    # tiny blocks: the header and the records are cut into 150-byte blocks
    (out / "tiny.bam").write_bytes(chunks(a, 150) + EOF)
    # the header ends exactly at a block end, records follow in blocks of 700 bytes
    ah = a[:len(a) - len(split_header(a)[3])]
    (out / "hdrblock.bam").write_bytes(bgzf_block(ah) + chunks(a[len(ah):], 700) + EOF)
    # no EOF marker, the last block holds records
    (out / "noeof_tiny.bam").write_bytes(chunks(a, 150))
