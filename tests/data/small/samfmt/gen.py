"""Write the fixtures in this directory: SAM/BAM format-layer edge cases (header layouts samtools
itself never writes, odd read names and aux values).

    python3 gen.py

hibyte_names.sam    read names with bytes >= 0x80
aux_junk.sam        numeric aux values with trailing junk or no digits (htslib reads the prefix)
aux_overflow.sam    an integer aux value outside 32 bits (htslib fails the record)
unmapped_cigar_len.sam / unplaced_cigar_len.sam
                    an unmapped read whose CIGAR query length differs from SEQ
mapped_cigar_len.sam
                    a mapped read whose CIGAR query length differs from SEQ
empty_name.sam      an empty QNAME (htslib warns and keeps it)
aux_bytes.sam       Z values with bytes outside ' '..'~'
aux_char_hibyte.sam / aux_int_hijunk.sam
                    a byte >= 0x80 where htslib reads a signed char <= '\t' (it fails the record)
aux_hijunk_end.sam  such a byte (or a control byte) as the last byte of the line, after a numeric
                    or character value (htslib keeps the record)
aux_double.sam / aux_double.bam
                    `d` (double) aux values, htslib's extension (edge values, junk)
rg_odd.sam          RG tags of other types than Z, float tags before other tags (view -l / -d)
hdr_pad.bam         header text followed by NUL padding counted in l_text
partial_sq.bam      binary references chr1, chr2, chr3; the text has an @SQ line for chr2 only
partial_sq_ln.bam   as partial_sq.bam, but the text's chr2 LN differs from the binary length
extra_sq.bam        the text has an @SQ line (chrX) that is not in the binary reference list
no_sq.bam           binary references, header text without any @SQ line
ref.fa              chr1, chr2, chr3 (the BAM references; the SAM files use chr1 and chr2)
"""

import struct
import zlib
from pathlib import Path

HERE = Path(__file__).resolve().parent


def bgzf_block(data: bytes) -> bytes:
    c = zlib.compressobj(6, zlib.DEFLATED, -15)
    cdata = c.compress(data) + c.flush()
    bsize = len(cdata) + 25
    hdr = b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00" + struct.pack("<H", bsize)
    return hdr + cdata + struct.pack("<II", zlib.crc32(data) & 0xFFFFFFFF, len(data))


EOF_BLOCK = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


def reg2bin(beg: int, end: int) -> int:
    end -= 1
    for shift, off in ((14, 4681), (17, 585), (20, 73), (23, 9), (26, 1)):
        if beg >> shift == end >> shift:
            return off + (beg >> shift)
    return 0


NT = {c: i for i, c in enumerate("=ACMGRSVTWYHKDBN")}


def record(name: bytes, flag: int, tid: int, pos: int, mapq: int, cigar: list[tuple[int, int]],
           seq: str, qual: bytes, aux: bytes = b"") -> bytes:
    """pos 0-based; cigar as (len, op code)."""
    rlen = sum(n for n, op in cigar if op in (0, 2, 3, 7, 8)) or 1
    bin_ = reg2bin(pos, pos + rlen) if pos >= 0 else 4680
    qname = name + b"\0"
    packed = bytearray()
    for i in range(0, len(seq), 2):
        hi = NT[seq[i]] << 4
        lo = NT[seq[i + 1]] if i + 1 < len(seq) else 0
        packed.append(hi | lo)
    body = struct.pack("<iiBBHHHiiii", tid, pos, len(qname), mapq, bin_, len(cigar), flag,
                       len(seq), -1, -1, 0)
    body += qname
    body += b"".join(struct.pack("<I", n << 4 | op) for n, op in cigar)
    body += bytes(packed) + bytes(q - 33 for q in qual) + aux
    return struct.pack("<i", len(body)) + body


def bam(path: str, text: bytes, refs: list[tuple[bytes, int]], recs: list[bytes]) -> None:
    h = b"BAM\x01" + struct.pack("<i", len(text)) + text + struct.pack("<i", len(refs))
    for n, ln in refs:
        h += struct.pack("<i", len(n) + 1) + n + b"\0" + struct.pack("<i", ln)
    out = bgzf_block(h) + bgzf_block(b"".join(recs)) + EOF_BLOCK
    (HERE / path).write_bytes(out)


def sam(path: str, header: bytes, recs: list[tuple]) -> None:
    def field(x) -> bytes:
        return x if isinstance(x, bytes) else str(x).encode()

    body = b"".join(b"\t".join(field(x) for x in r) + b"\n" for r in recs)
    (HERE / path).write_bytes(header + body)


S, Q = "ACGTACGTAC", b"IIIIIIIIII"
SB, QB = S.encode(), Q
H = b"@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:200\n@SQ\tSN:chr2\tLN:100\n"

sam("hibyte_names.sam", H, [
    (b"r\xc3\xa9ad1", 0, "chr1", 10, 30, "10M", "*", 0, 0, SB, QB, b"NM:i:0"),
    (b"\xff\xfe\x80", 16, "chr1", 20, 40, "10M", "*", 0, 0, SB, QB),
    (b"read\x80x", 4, "*", 0, 0, "*", "*", 0, 0, SB, QB),
    (b"\x7f\xa0z", 0, "chr2", 5, 10, "4M2I4M", "*", 0, 0, SB, QB, b"XZ:Z:ok"),
])
sam("aux_junk.sam", H, [
    ("a1", 0, "chr1", 10, 30, "10M", "*", 0, 0, SB, QB, b"NM:i:abc"),
    ("a2", 0, "chr1", 12, 30, "10M", "*", 0, 0, SB, QB, b"NM:i:12abc", b"XA:i:+7", b"XB:i:-",
     b"XC:i:-x9"),
    ("a3", 16, "chr1", 30, 30, "10M", "*", 0, 0, SB, QB, b"XD:i:-200x", b"XE:i:70000z",
     b"XF:i:-40000", b"XG:i:4294967295", b"XH:i:-2147483648"),
    ("a4", 0, "chr2", 3, 30, "10M", "*", 0, 0, SB, QB, b"XI:f:abc", b"XJ:f:1.5x", b"XK:f:-2e3q",
     b"XL:f:0x1p-2", b"XM:A:AB", b"XP:f:  .5e1x", b"XQ:f:-InFinity", b"XR:f:1e-50"),
    ("a5", 4, "*", 0, 0, "*", "*", 0, 0, SB, QB, b"NM:i:x1", b"AS:i:3.9"),
    ("a6", 1024, "chr2", 50, 30, "10M", "*", 0, 0, SB, QB, b"NM:i:007", b"XN:i:+"),
])
sam("aux_overflow.sam", H, [
    ("o1", 0, "chr1", 10, 30, "10M", "*", 0, 0, SB, QB, b"NM:i:1"),
    ("o2", 0, "chr1", 11, 30, "10M", "*", 0, 0, SB, QB, b"XO:i:4294967296"),
    ("o3", 0, "chr1", 12, 30, "10M", "*", 0, 0, SB, QB),
])
sam("unmapped_cigar_len.sam", H, [
    ("m1", 0, "chr1", 10, 30, "10M", "*", 0, 0, SB, QB),
    ("u1", 4, "chr1", 10, 0, "12M", "*", 0, 0, SB, QB),
    ("m2", 0, "chr1", 40, 30, "10M", "*", 0, 0, SB, QB),
])
sam("unplaced_cigar_len.sam", H, [
    ("m1", 0, "chr1", 10, 30, "10M", "*", 0, 0, SB, QB),
    ("u1", 4, "*", 0, 0, "8M", "*", 0, 0, SB, QB),
    ("m2", 0, "chr1", 40, 30, "10M", "*", 0, 0, SB, QB),
])
sam("mapped_cigar_len.sam", H, [
    ("m1", 0, "chr1", 10, 30, "10M", "*", 0, 0, SB, QB),
    ("u1", 0, "chr1", 10, 0, "12M", "*", 0, 0, SB, QB),
    ("m2", 0, "chr1", 40, 30, "10M", "*", 0, 0, SB, QB),
])
sam("empty_name.sam", H, [
    ("e1", 0, "chr1", 10, 30, "10M", "*", 0, 0, SB, QB),
    (b"", 0, "chr1", 12, 30, "10M", "*", 0, 0, SB, QB, b"NM:i:1"),
    ("e3", 0, "chr1", 14, 30, "10M", "*", 0, 0, SB, QB),
])
sam("aux_bytes.sam", H, [
    ("b1", 0, "chr1", 10, 30, "10M", "*", 0, 0, SB, QB, b"XZ:Z:caf\xc3\xa9 \x01\x7f", b"XH:H:beef",
     b"CO:Z:\xff"),
    ("b2", 0, "chr1", 12, 30, "10M", "*", 0, 0, SB, QB, b"XA:A:~"),
])
sam("aux_char_hibyte.sam", H, [
    ("c1", 0, "chr1", 10, 30, "10M", "*", 0, 0, SB, QB),
    ("c2", 0, "chr1", 12, 30, "10M", "*", 0, 0, SB, QB, b"XA:A:\xc3\xa9"),
])
sam("aux_int_hijunk.sam", H, [
    ("j1", 0, "chr1", 10, 30, "10M", "*", 0, 0, SB, QB),
    ("j2", 0, "chr1", 12, 30, "10M", "*", 0, 0, SB, QB, b"NM:i:5\xc3\xa9", b"XS:Z:x"),
])
sam("aux_hijunk_end.sam", H, [
    ("h1", 0, "chr1", 10, 30, "10M", "*", 0, 0, SB, QB, b"XS:Z:x", b"NM:i:5\xc3"),
    ("h2", 0, "chr1", 12, 30, "10M", "*", 0, 0, SB, QB, b"XF:f:1.5x\xa9"),
    ("h3", 0, "chr1", 14, 30, "10M", "*", 0, 0, SB, QB, b"XD:d:2.5\xc3"),
    ("h4", 0, "chr1", 16, 30, "10M", "*", 0, 0, SB, QB, b"XA:A:a\xc3"),
    ("h5", 0, "chr1", 18, 30, "10M", "*", 0, 0, SB, QB, b"XB:i:7\x01"),
])
# `d` values as htslib reads them (strtod) and prints them (%g): signs of zero and NaN, inf,
# denormals, hex, rounding at 6 digits, trailing junk, and 3.2e-322 (bytes "A\0\0...", which
# `view -d XD:A` matches as a C string).
sam("aux_double.sam", H, [
    ("d1", 0, "chr1", 10, 30, "10M", "*", 0, 0, SB, QB, b"XD:d:1.5"),
    ("d2", 16, "chr1", 12, 30, "10M", "*", 0, 0, SB, QB, b"XD:d:1e300", b"XE:d:-0",
     b"NM:i:0"),
    ("d3", 0, "chr2", 3, 30, "10M", "*", 0, 0, SB, QB, b"XD:d:-2.5e-10x", b"XF:f:1.5"),
    ("d4", 0, "chr1", 5, 30, "10M", "*", 0, 0, SB, QB, b"XD:d:nan", b"XE:d:-inf"),
    ("d5", 0, "chr1", 30, 30, "10M", "*", 0, 0, SB, QB, b"XD:d:0x1.8p1", b"XE:d:3.2e-322"),
    ("d6", 0, "chr2", 50, 30, "10M", "*", 0, 0, SB, QB, b"XD:d:123456.5",
     b"XE:d:0.30000000000000004"),
    ("d7", 0, "chr1", 40, 30, "10M", "*", 0, 0, SB, QB, b"XD:d:-NaN", b"XE:d:INFINITY"),
    ("d8", 4, "*", 0, 0, "*", "*", 0, 0, SB, QB, b"XD:d:  4.9e-324", b"XE:d:1e400"),
    ("d9", 0, "chr1", 60, 30, "10M", "*", 0, 0, SB, QB, b"XD:d:100", b"XG:d:1e-5",
     b"XH:d:999999.5", b"XI:d:-0.0001", b"XJ:d:+7."),
])
RG = (b"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:200\n@RG\tID:g1\tLB:libA\n@RG\tID:5\tLB:libB\n"
      b"@RG\tID:x\tLB:libC\n")
sam("rg_odd.sam", RG, [
    ("z1", 0, "chr1", 10, 30, "10M", "*", 0, 0, SB, QB, b"RG:Z:g1", b"XF:f:1.5", b"XS:Z:k"),
    ("z2", 0, "chr1", 11, 30, "10M", "*", 0, 0, SB, QB, b"RG:i:5", b"XS:Z:k"),
    ("z3", 0, "chr1", 12, 30, "10M", "*", 0, 0, SB, QB, b"RG:A:x", b"XF:f:0", b"XS:Z:k"),
    ("z4", 0, "chr1", 13, 30, "10M", "*", 0, 0, SB, QB, b"XF:f:2", b"RG:Z:x"),
    ("z5", 0, "chr1", 14, 30, "10M", "*", 0, 0, SB, QB, b"RG:Z:5", b"XF:f:-0.5", b"XT:Z:1"),
    ("z6", 0, "chr1", 15, 30, "10M", "*", 0, 0, SB, QB, b"XF:f:3", b"RG:A:x", b"XS:Z:k"),
    ("z7", 0, "chr1", 16, 30, "10M", "*", 0, 0, SB, QB, b"XF:i:7", b"RG:Z:g1"),
])

REFS = [(b"chr1", 200), (b"chr2", 100), (b"chr3", 50)]
RECS = [
    record(b"r1", 0, 0, 9, 30, [(10, 0)], S, Q, b"NMC\x00"),
    record(b"r2", 16, 1, 19, 40, [(10, 0)], S, Q),
    record(b"r3", 0, 2, 4, 20, [(10, 0)], S, Q),
    record(b"r4", 4, -1, -1, 0, [], S, Q),
]
bam("hdr_pad.bam", b"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:200\n@SQ\tSN:chr2\tLN:100\n"
    b"@SQ\tSN:chr3\tLN:50\n@CO\tpadded\n" + b"\0" * 9, REFS, RECS)
bam("partial_sq.bam", b"@HD\tVN:1.6\n@SQ\tSN:chr2\tLN:100\n@CO\tonly chr2\n", REFS, RECS)
bam("partial_sq_ln.bam", b"@HD\tVN:1.6\n@SQ\tSN:chr2\tLN:90\tAS:x\n@RG\tID:g\n", REFS, RECS)
bam("extra_sq.bam", b"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:200\n@SQ\tSN:chrX\tLN:300\n"
    b"@SQ\tSN:chr2\tLN:100\n@SQ\tSN:chr3\tLN:50\n", REFS, RECS)
bam("no_sq.bam", b"@HD\tVN:1.6\n@CO\tno SQ lines\n", REFS, RECS)


def d(tag: bytes, v) -> bytes:
    return tag + b"d" + (v if isinstance(v, bytes) else struct.pack("<d", v))


bam("aux_double.bam", H, [(b"chr1", 200), (b"chr2", 100)], [
    record(b"b1", 0, 0, 9, 30, [(10, 0)], S, Q, d(b"XD", 1.5) + b"NMC\x00"),
    record(b"b2", 16, 0, 11, 30, [(10, 0)], S, Q, d(b"XD", 1e300) + d(b"XE", -0.0)),
    record(b"b3", 0, 1, 2, 30, [(10, 0)], S, Q,
           d(b"XD", float("nan")) + d(b"XE", b"\x00\x00\x00\x00\x00\x00\xf8\xff")),
    record(b"b4", 0, 0, 4, 30, [(10, 0)], S, Q, d(b"XD", -3.0) + d(b"XE", float("-inf"))),
    record(b"b5", 0, 0, 29, 30, [(10, 0)], S, Q, d(b"XD", 5e-324) + d(b"XE", 3.2e-322)),
    record(b"b6", 4, -1, -1, 0, [], S, Q, d(b"XD", 123456.5) + b"XSZk\x00"),
])

fa, fai = b"", b""
for n, ln in REFS:
    s = (S * (ln // len(S) + 1))[:ln].encode()
    fa += b">" + n + b"\n"
    fai += b"%s\t%d\t%d\t60\t61\n" % (n, ln, len(fa))
    fa += b"".join(s[i:i + 60] + b"\n" for i in range(0, ln, 60))
(HERE / "ref.fa").write_bytes(fa)
# The data directory is read-only in the reference container, so the index must exist.
(HERE / "ref.fa.fai").write_bytes(fai)
