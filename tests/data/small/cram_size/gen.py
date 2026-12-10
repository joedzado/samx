#!/usr/bin/env python3
"""Synthetic CRAM files for the `samx cram-size` cases: only container, block and header
metadata matter to cram-size, so these files carry compression headers with every codec, blocks of
every compression method (the bytes cram_expand_method looks at are chosen by hand) and the
structural defects that make samtools stop, report what it has, or stop silently. The reads
themselves are never decoded, so the blocks hold arbitrary bytes.

usage: gen.py OUTDIR
"""

import struct
import sys
import zlib
from pathlib import Path


# ---- numbers
def itf8(v):
    v &= 0xFFFFFFFF
    if v < 0x80:
        return bytes([v])
    if v < 0x4000:
        return bytes([0x80 | v >> 8, v & 0xFF])
    if v < 0x200000:
        return bytes([0xC0 | v >> 16, v >> 8 & 0xFF, v & 0xFF])
    if v < 0x10000000:
        return bytes([0xE0 | v >> 24, v >> 16 & 0xFF, v >> 8 & 0xFF, v & 0xFF])
    return bytes([0xF0 | v >> 28 & 0xF, v >> 20 & 0xFF, v >> 12 & 0xFF, v >> 4 & 0xFF, v & 0xF])


def ltf8(v):
    v &= 0xFFFFFFFFFFFFFFFF
    for n in range(0, 8):  # n extra bytes after the first
        if v < 1 << (7 * (n + 1)):
            if n == 0:
                return bytes([v])
            return bytes([((0xFF00 >> n) & 0xFF) | (v >> (8 * n))]) + (v & ((1 << (8 * n)) - 1)).to_bytes(n, "big")
    return b"\xff" + v.to_bytes(8, "big")


def i32(v):
    return struct.pack("<i", v)


# ---- blocks and containers
RAW, GZIP, BZIP2, LZMA, RANS, RNX16, ARITH, FQZ, TOK3 = range(9)
FILE_HEADER, COMP_HEADER, MAPPED, UNMAPPED, EXTERNAL, CORE = range(6)


def block(ver, method, ctype, cid, data, usize=None):
    if usize is None:
        usize = len(data)
    h = bytes([method, ctype]) + itf8(cid) + itf8(len(data)) + itf8(usize)
    b = h + data
    if ver >= 300:
        b += struct.pack("<I", zlib.crc32(b))
    return b


def container(ver, blocks, nrec=0, ref=-1, start=0, span=0, nbases=0, counter=0, landmarks=()):
    body = b"".join(blocks)
    h = i32(len(body)) if ver >= 200 else itf8(len(body))
    h += itf8(ref) + itf8(start) + itf8(span) + itf8(nrec)
    if ver >= 300:
        h += ltf8(counter)
    elif ver >= 200:
        h += itf8(counter)
    if ver >= 200:
        h += ltf8(nbases)
    h += itf8(len(blocks)) + itf8(len(landmarks)) + b"".join(itf8(x) for x in landmarks)
    if ver >= 300:
        h += struct.pack("<I", zlib.crc32(h))
    return h + body


def eof(ver):
    if ver < 200:
        return b""
    return container(ver, [block(ver, RAW, COMP_HEADER, 0, b"\x01\x00\x01\x00\x01\x00")[:]], ref=-1, start=0x454F46)


def file_def(ver, name=b"synthetic"):
    return b"CRAM" + bytes([ver // 100, ver % 100]) + name.ljust(20, b"\0")


def header_container(ver, text=b"@HD\tVN:1.6\n@SQ\tSN:r1\tLN:100000\n", gzip=False, pad=False):
    data = i32(len(text)) + text
    if ver < 200:
        return i32(len(text)) + text
    if gzip:
        c = zlib.compressobj(6, zlib.DEFLATED, 31)
        z = c.compress(data) + c.flush()
        blk = [block(ver, GZIP, FILE_HEADER, 0, z, len(data))]
    else:
        blk = [block(ver, RAW, FILE_HEADER, 0, data)]
    if pad:
        blk.append(block(ver, RAW, FILE_HEADER, 0, b"\0" * 20))
    return container(ver, blk)


# ---- compression header
E_EXTERNAL, E_GOLOMB, E_HUFFMAN, E_BAL, E_STOP, E_BETA, E_SUBEXP, E_GRICE, E_GAMMA = range(1, 10)


def ext(i):
    return (E_EXTERNAL, itf8(i))


def huff(syms, lens):
    n = len(syms)
    return (E_HUFFMAN, itf8(n) + b"".join(itf8(s) for s in syms) + itf8(n) + b"".join(itf8(x) for x in lens))


def beta(off, nbits):
    return (E_BETA, itf8(off) + itf8(nbits))


def subexp(off, k):
    return (E_SUBEXP, itf8(off) + itf8(k))


def gamma(off):
    return (E_GAMMA, itf8(off))


def stop(ch, i, ver=300):
    return (E_STOP, bytes([ch]) + (struct.pack("<i", i) if ver < 200 else itf8(i)))


def bal(a, b):
    return (E_BAL, itf8(a[0]) + itf8(len(a[1])) + a[1] + itf8(b[0]) + itf8(len(b[1])) + b[1])


def enc(e):
    return itf8(e[0]) + itf8(len(e[1])) + e[1]


def tmap(entries):
    body = itf8(len(entries)) + b"".join(entries)
    return itf8(len(body)) + body


def pmap(extra=()):
    ents = [b"RN\x01", b"AP\x00", b"RR\x01", b"SM" + bytes([0x1B, 0x1B, 0x1B, 0x1B, 0x1B])]
    td = b"XYC\0NMC\0"
    ents.append(b"TD" + itf8(len(td)) + td)
    ents.extend(extra)
    return tmap(ents)


def rec_map(series):
    """series: list of (key bytes, (encoding, params)) in file order."""
    return tmap([k + enc(e) for k, e in series])


def tag_map(tags):
    return tmap([itf8(k[0] << 16 | k[1] << 8 | k[2]) + enc(e) for k, e in tags])


def base_series(ver=300):
    """A plausible set of series: every key, shared blocks, CORE use."""
    return [
        (b"BF", huff([5, 3, 9], [2, 2, 1])),
        (b"CF", huff([7], [0])),
        (b"RI", ext(10)),
        (b"RL", huff([], [])),
        (b"AP", ext(11)),
        (b"RG", beta(-1, 3)),
        (b"MF", ext(12)),
        (b"NS", ext(12)),
        (b"NP", ext(12)),
        (b"TS", subexp(0, 2)),
        (b"NF", gamma(1)),
        (b"TC", ext(13)),
        (b"TN", ext(13)),
        (b"FN", ext(14)),
        (b"FC", beta(0, 8)),
        (b"FP", ext(15)),
        (b"BS", huff([0, 1, 2, 3], [2, 2, 2, 2])),
        (b"IN", stop(0, 16, ver)),
        (b"SC", stop(9, 17, ver)),
        (b"DL", ext(18)),
        (b"BA", huff([65], [0])),
        (b"BB", bal(ext(19), ext(20))),
        (b"RS", ext(21)),
        (b"PD", ext(21)),
        (b"HC", ext(21)),
        (b"MQ", ext(22)),
        (b"RN", stop(10, 23, ver)),
        (b"QS", ext(24)),
        (b"QQ", bal(beta(0, 5), ext(25))),
        (b"TL", ext(26)),
        # ignored by htslib: no data series TM/TV, and an unknown key may use any encoding
        (b"TM", ext(99)),
        (b"TV", ext(99)),
        (b"ZZ", (E_GOLOMB, b"\x01\x02")),
    ]


def base_tags(ver=300):
    return [
        ((b"X"[0], b"A"[0], b"c"[0]), stop(0, 30, ver)),
        ((b"Y"[0], b"8"[0], b"c"[0]), bal(ext(31), ext(32))),
        ((b"N"[0], b"M"[0], b"C"[0]), ext(33)),
        ((b"M"[0], b"D"[0], b"Z"[0]), stop(0, 34, ver)),
        ((b"O"[0], b"Q"[0], b"B"[0]), bal(huff([1], [0]), ext(35))),
        ((b"Z"[0], b"Z"[0], b"i"[0]), ext(33)),
        # same hash bucket as XAc: iterated newest first
        ((b"X"[0], b"a"[0], b"i"[0]), ext(36)),
        ((b"X"[0], b"A"[0], b"Z"[0]), stop(0, 37, ver)),
    ]


def comp_header(ver, series=None, tags=None, pm=None, v1_prefix=b""):
    s = base_series(ver) if series is None else series
    t = base_tags(ver) if tags is None else tags
    return v1_prefix + (pmap() if pm is None else pm) + rec_map(s) + tag_map(t)


def v1_prefix(nland):
    return itf8(0) + itf8(0) + itf8(0) + itf8(0) + itf8(nland) + b"".join(itf8(0) for _ in range(nland))


# ---- slices
def slice_header(ver, nblocks, ids, nrec=10, ref=0, start=1, span=100, counter=0, embed=-1, md5=b"\0" * 16, unmapped=False):
    b = b""
    if not unmapped:
        b += itf8(ref) + itf8(start) + itf8(span)
    b += itf8(nrec)
    if ver >= 300:
        b += ltf8(counter)
    elif ver >= 200:
        b += itf8(counter)
    b += itf8(nblocks) + itf8(len(ids)) + b"".join(itf8(i) for i in ids)
    if not unmapped:
        b += itf8(embed)
    if ver >= 200:
        b += md5
    return b


def mk_slice(ver, blocks, embed=-1, nrec=10, unmapped=False, ref=0):
    """blocks: list of (method, ctype, cid, data, usize). Returns the serialised slice blocks."""
    ids = [cid for (_, ct, cid, _, _) in blocks if ct == EXTERNAL]
    sh = slice_header(ver, len(blocks), ids, nrec=nrec, embed=embed, unmapped=unmapped, ref=ref)
    out = [block(ver, RAW, UNMAPPED if unmapped else MAPPED, 0, sh)]
    for m, ct, cid, data, us in blocks:
        out.append(block(ver, m, ct, cid, data, us))
    return out


def mk_container(ver, comp, slices, nrec=10, ref=0, start=1, span=100, nbases=1000, counter=0, extra_lm=0, chb=None):
    if chb is None:
        chb = block(ver, RAW, COMP_HEADER, 0, comp)
    parts = [chb]
    lm = []
    off = len(chb)
    for s in slices:
        lm.append(off)
        off += sum(len(x) for x in s)
        parts.extend(s)
    lm += [off] * extra_lm
    return container(ver, parts, nrec=nrec, ref=ref, start=start, span=span, nbases=nbases, counter=counter, landmarks=lm)


def data(n, fill=7):
    return bytes((fill + i * 31) & 0xFF for i in range(n))


def std_blocks(ver, scale=1):
    """Blocks for the base compression header: CORE plus one external block per content id."""
    out = [(RAW, CORE, 0, data(40 * scale), None)]
    for cid in list(range(10, 27)) + list(range(30, 38)):
        n = 30 + cid * scale
        if cid % 3 == 0:
            out.append((GZIP, EXTERNAL, cid, b"\x1f\x8b\x08\x00\x00\x00\x00\x00\x00\x03" + data(n // 3), n))
        elif cid % 3 == 1:
            out.append((RANS, EXTERNAL, cid, bytes([cid & 1]) + data(n // 2), n))
        else:
            out.append((RAW, EXTERNAL, cid, data(n), None))
    return out


def basic(ver, ncont=2, **kw):
    cs = [file_def(ver), header_container(ver, gzip=kw.get("hdr_gzip", False), pad=kw.get("pad", False))]
    for i in range(ncont):
        cs.append(mk_container(ver, comp_header(ver, v1_prefix=v1_prefix(1) if ver < 200 else b""), [mk_slice(ver, std_blocks(ver, i + 1))], counter=i * 10))
    cs.append(eof(ver))
    return b"".join(cs)


# ---- every compression method variant, as bytes cram_expand_method inspects
def method_blocks():
    """(label, method, first bytes, size) for all of comp_expanded."""
    out = []
    out.append(("raw", RAW, b"", 64))
    out.append(("gzip", GZIP, bytes(10), 40))  # level byte 0: default
    out.append(("gzip-min", GZIP, bytes(8) + b"\x04\x00", 40))
    out.append(("gzip-max", GZIP, bytes(8) + b"\x02\x00", 40))
    out.append(("gzip-short", GZIP, bytes(5), 5))
    for lvl in b"123456789":
        out.append((f"bzip2-{chr(lvl)}", BZIP2, b"BZh" + bytes([lvl]) + bytes(8), 40))
    out.append(("bzip2", BZIP2, b"BZhX" + bytes(8), 40))
    out.append(("bzip2-short", BZIP2, b"BZ", 2))
    out.append(("lzma", LZMA, b"\xfd7zXZ\x00" + bytes(8), 40))
    out.append(("r4x8-o0", RANS, b"\x00" + bytes(12), 40))
    out.append(("r4x8-o1", RANS, b"\x01" + bytes(12), 40))
    out.append(("r4x8-empty", RANS, b"", 0))
    # rNx16 variants: bit0 order, 2 X32, 3 stripe, 5 cat, 6 rle, 7 pack (bit 4 nosz ignored)
    for f in (0, 1, 4, 5, 0x40, 0x41, 0x80, 0x81, 0xC0, 0xC1, 0x44, 0x45, 0x84, 0x85, 0xC4, 0xC5, 0x08, 0x20, 0x28, 0x10):
        out.append((f"rNx16-{f:02x}", RNX16, bytes([f]) + bytes(12), 40))
    out.append(("rNx16-empty", RNX16, b"", 0))
    for f in (0, 1, 2, 3, 0x40, 0x41, 0x42, 0x43, 0x80, 0x81, 0x82, 0x83, 0xC0, 0xC1, 0xC2, 0xC3, 0x08, 0x20, 0x04, 0x05, 0x14, 0xC7, 0x10):
        out.append((f"arith-{f:02x}", ARITH, bytes([f]) + bytes(12), 40))
    out.append(("fqzcomp", FQZ, bytes(12), 40))
    out.append(("tok3-rans", TOK3, bytes(8) + b"\x00" + bytes(4), 40))
    out.append(("tok3-arith", TOK3, bytes(8) + b"\x01" + bytes(4), 40))
    out.append(("tok3-other", TOK3, bytes(8) + b"\x02" + bytes(4), 40))
    out.append(("tok3-short", TOK3, bytes(4), 4))
    return out


def methods_file(ver):
    cs = [file_def(ver), header_container(ver)]
    series = [(b"QS", ext(100)), (b"RN", stop(10, 101, ver)), (b"AP", ext(100)), (b"BF", huff([1, 2], [1, 1]))]
    comp = comp_header(ver, series=series, tags=[])
    slices = []
    # One slice per variant: content id 100 + i % 7 cycles, so each id sees many methods
    for i, (label, m, first, size) in enumerate(method_blocks()):
        body = first + data(max(0, size - len(first)), i)
        us = size if m == RAW else size * (1 + i % 5) + (i % 3)
        blocks = [(m, EXTERNAL, 100 + i % 3, body, us)]
        if i % 4 == 0:
            blocks.append((RAW, CORE, 0, data(9, i), None))
        slices.append(mk_slice(ver, blocks))
        if len(slices) == 3:
            cs.append(mk_container(ver, comp, slices, counter=i))
            slices = []
    if slices:
        cs.append(mk_container(ver, comp, slices))
    cs.append(eof(ver))
    return b"".join(cs)


def ratio_file(ver):
    """Ratios: > 999%, exactly 999.x, 0 bytes, tie sizes between methods (verbose ordering)."""
    cs = [file_def(ver), header_container(ver)]
    comp = comp_header(ver, series=[(b"QS", ext(5)), (b"RN", stop(10, 6, ver)), (b"AP", ext(7)), (b"BF", huff([1, 2], [1, 1])), (b"RI", ext(8))], tags=[])
    sl = []
    # id 5: tiny uncompressed, bigger compressed: >999%
    sl.append(mk_slice(ver, [(GZIP, EXTERNAL, 5, bytes(10) + b"\x00" * 30, 1)]))
    # id 6: 999.x% boundary: usize 4, csize 40 -> 1000.0 (>999) ; usize 5, csize 49 ~ 980
    sl.append(mk_slice(ver, [(GZIP, EXTERNAL, 6, bytes(40), 4), (GZIP, EXTERNAL, 7, bytes(49), 5)]))
    # id 7: same size different methods (tie), raw and rans4x8 with equal csize
    sl.append(mk_slice(ver, [(RAW, EXTERNAL, 7, data(20), None), (RANS, EXTERNAL, 7, b"\x01" + data(19), 100)]))
    # id 8: zero size blocks
    sl.append(mk_slice(ver, [(RAW, EXTERNAL, 8, b"", None), (RAW, EXTERNAL, 8, b"", None)]))
    # id 9: not used by any series (no data series listed), and a negative content id on an external block
    sl.append(mk_slice(ver, [(RAW, EXTERNAL, 9, data(3), None), (RAW, EXTERNAL, -4, data(2), None), (RAW, EXTERNAL, 2000000, data(2), None)]))
    cs.append(mk_container(ver, comp, sl[:3]))
    cs.append(mk_container(ver, comp, sl[3:], nrec=2**30, nbases=3_000_000_000_000))
    cs.append(eof(ver))
    return b"".join(cs)


def embed_file(ver, same=True):
    cs = [file_def(ver), header_container(ver)]
    comp = comp_header(ver, series=[(b"QS", ext(5)), (b"RN", stop(10, 6, ver)), (b"BF", huff([1, 2], [1, 1]))], tags=[])
    s1 = mk_slice(ver, [(RAW, EXTERNAL, 5, data(10), None), (RAW, EXTERNAL, 9, data(100), None)], embed=9)
    s2 = mk_slice(ver, [(RAW, EXTERNAL, 5, data(10), None), (RAW, EXTERNAL, 9 if same else 8, data(100), None)], embed=9 if same else 8)
    cs.append(mk_container(ver, comp, [s1, s2]))
    cs.append(eof(ver))
    return b"".join(cs)


def unmapped_slice_file(ver=200 + 1):
    cs = [file_def(ver), header_container(ver)]
    comp = comp_header(ver, series=[(b"QS", ext(0)), (b"RN", stop(10, 6, ver)), (b"BF", huff([1, 2], [1, 1]))], tags=[])
    s = mk_slice(ver, [(RAW, EXTERNAL, 0, data(10), None), (RAW, EXTERNAL, 6, data(100), None)], unmapped=True)
    cs.append(mk_container(ver, comp, [s]))
    cs.append(eof(ver))
    return b"".join(cs)


def multi_cont_file(ver):
    """Several containers: the same series in different blocks, tags added later, empty marker mid-file."""
    cs = [file_def(ver), header_container(ver, gzip=True)]
    for i in range(3):
        series = [(b"QS", ext(5 + i)), (b"RN", stop(10, 6, ver)), (b"BF", huff([1, 2], [1, 1])), (b"AP", ext(5))]
        tags = [((b"X"[0], b"A"[0], b"i"[0]), ext(40 + i))] if i else []
        cs.append(mk_container(ver, comp_header(ver, series=series, tags=tags), [mk_slice(ver, [(RAW, EXTERNAL, 5 + i, data(10 + i), None), (RAW, EXTERNAL, 6, data(20), None), (RAW, CORE, 0, data(5), None)] + ([(RAW, EXTERNAL, 40 + i, data(7), None)] if i else []))]))
        if i == 1:
            cs.append(eof(ver))  # an EOF marker in the middle does not end the scan
    cs.append(eof(ver))
    return b"".join(cs)


# ---- defective files
def good_then(ver, bad_container):
    cs = [file_def(ver), header_container(ver)]
    comp = comp_header(ver)
    cs.append(mk_container(ver, comp, [mk_slice(ver, std_blocks(ver))]))
    cs.append(bad_container)
    cs.append(eof(ver))
    return b"".join(cs)


def with_series(ver, repl, tags=None, pm=None):
    s = [(k, e) for k, e in base_series(ver) if k not in [r[0] for r in repl]] + repl
    return comp_header(ver, series=s, tags=tags, pm=pm)


def bad_ch(ver, comp):
    return mk_container(ver, comp, [mk_slice(ver, std_blocks(ver))])


def bad_slice(ver, sh_bytes):
    comp = comp_header(ver)
    blocks = std_blocks(ver)
    sl = [block(ver, RAW, MAPPED, 0, sh_bytes)] + [block(ver, m, ct, cid, d, us) for m, ct, cid, d, us in blocks]
    return mk_container(ver, comp, [sl])


def build_defects(ver):
    out = {}
    good = lambda: slice_header(ver, 3, [10, 11, 12], embed=-1)  # noqa: E731
    out["badbeta"] = good_then(ver, bad_ch(ver, with_series(ver, [(b"RG", beta(0, 33))])))
    out["badbeta_neg"] = good_then(ver, bad_ch(ver, with_series(ver, [(b"RG", (E_BETA, itf8(0) + itf8(-1)))])))
    out["badbeta_short"] = good_then(ver, bad_ch(ver, with_series(ver, [(b"RG", (E_BETA, itf8(0)))])))
    out["badsubexp"] = good_then(ver, bad_ch(ver, with_series(ver, [(b"TS", subexp(0, 32))])))
    out["badgamma"] = good_then(ver, bad_ch(ver, with_series(ver, [(b"NF", (E_GAMMA, b""))])))
    out["badext"] = good_then(ver, bad_ch(ver, with_series(ver, [(b"AP", (E_EXTERNAL, b""))])))
    out["badext_long"] = good_then(ver, bad_ch(ver, with_series(ver, [(b"AP", (E_EXTERNAL, itf8(3) + b"\0"))])))
    out["badstop"] = good_then(ver, bad_ch(ver, with_series(ver, [(b"RN", (E_STOP, b"\x00"))], pm=None)))
    out["badstop_int"] = good_then(ver, bad_ch(ver, with_series(ver, [(b"AP", stop(0, 3, ver))])))
    out["badhuff_len"] = good_then(ver, bad_ch(ver, with_series(ver, [(b"BF", huff([1, 2, 3], [1, 1, 1]))])))  # code space exhausted
    out["badhuff_ncodes"] = good_then(ver, bad_ch(ver, with_series(ver, [(b"BF", (E_HUFFMAN, itf8(2) + itf8(1) + itf8(2) + itf8(3) + itf8(1) + itf8(1)))])))
    out["badhuff_bytearray"] = good_then(ver, bad_ch(ver, with_series(ver, [(b"IN", huff([1], [0]))])))
    out["badhuff_neglen"] = good_then(ver, bad_ch(ver, with_series(ver, [(b"BF", (E_HUFFMAN, itf8(2) + itf8(1) + itf8(2) + itf8(2) + itf8(-1 & 0xFFFFFFFF) + itf8(1)))])))
    out["badsub_golomb"] = good_then(ver, bad_ch(ver, with_series(ver, [(b"BF", (E_GOLOMB, b"\x00\x00\x00"))])))
    out["badbal"] = good_then(ver, bad_ch(ver, with_series(ver, [(b"BB", (E_BAL, itf8(E_EXTERNAL) + itf8(1) + itf8(3)))])))
    out["badbal_inner"] = good_then(ver, bad_ch(ver, with_series(ver, [(b"BB", bal(ext(19), beta(0, 99)))])))
    out["badtag_beta"] = good_then(ver, bad_ch(ver, comp_header(ver, tags=[((b"X"[0], b"A"[0], b"c"[0]), beta(0, 3))])))
    out["badtag_huff"] = good_then(ver, bad_ch(ver, comp_header(ver, tags=[((b"X"[0], b"A"[0], b"c"[0]), huff([1], [0]))])))
    out["badtag_null"] = good_then(ver, bad_ch(ver, comp_header(ver, tags=[((b"X"[0], b"A"[0], b"c"[0]), (0, b""))])))
    # map sizes that do not add up
    c = comp_header(ver)
    out["badmapsize"] = good_then(ver, bad_ch(ver, bytes([c[0] + 1]) + c[1:] if c[0] < 0x7F else c))
    out["chdr_empty"] = good_then(ver, bad_ch(ver, b""))
    out["chdr_trunc"] = good_then(ver, bad_ch(ver, c[: len(c) // 2]))
    # preservation map oddities that are accepted
    out["pm_unknown"] = good_then(ver, bad_ch(ver, comp_header(ver, pm=pmap([b"ZQ\x05"]))))
    # slice header defects
    out["slice_nblocks0"] = good_then(ver, bad_slice(ver, slice_header(ver, 0, [10])))
    out["slice_nids0"] = good_then(ver, bad_slice(ver, slice_header(ver, 3, [])))
    out["slice_nblocks_big"] = good_then(ver, bad_slice(ver, slice_header(ver, 10000, [10])))
    out["slice_negstart"] = good_then(ver, bad_slice(ver, slice_header(ver, 3, [10], start=-5)))
    out["slice_short_md5"] = good_then(ver, bad_slice(ver, slice_header(ver, 3, [10])[:-3]))
    out["slice_garbage"] = good_then(ver, bad_slice(ver, b"\xf0"))
    # a block of an unknown method / bad sizes
    comp = comp_header(ver)
    blocks = std_blocks(ver)
    sl = mk_slice(ver, blocks)
    sl[2] = bytes([9]) + sl[2][1:]
    out["block_method9"] = good_then(ver, mk_container(ver, comp, [sl]))
    sl = mk_slice(ver, blocks)
    out["slice_content_type"] = good_then(ver, mk_container(ver, comp, [[block(ver, RAW, EXTERNAL, 0, slice_header(ver, 3, [10]))] + sl[1:]]))
    # two more slices announced than present (landmarks): the scan runs into the EOF marker
    out["landmarks_extra"] = good_then(ver, mk_container(ver, comp, [mk_slice(ver, blocks)], extra_lm=1))
    out["zero_slices"] = good_then(ver, mk_container(ver, comp, []))
    return out


def build_log_defects(ver):
    """Defects for htslib's remaining compression header messages (CRAM 3.0 only)."""
    out = {}
    # warnings, decoding goes on: a data series given twice, two tag dictionaries
    out["dup_series"] = good_then(ver, bad_ch(ver, comp_header(ver, series=base_series(ver) + [(b"BF", huff([1], [0]))])))
    out["td_twice"] = good_then(ver, bad_ch(ver, comp_header(ver, pm=pmap([b"TD" + itf8(4) + b"XYC\0"]))))
    # codec parameter errors
    out["subexp_byte"] = good_then(ver, bad_ch(ver, with_series(ver, [(b"FC", subexp(0, 2))])))
    out["gamma_byte"] = good_then(ver, bad_ch(ver, with_series(ver, [(b"BA", gamma(1))])))
    out["huff_negcount"] = good_then(ver, bad_ch(ver, with_series(ver, [(b"BF", (E_HUFFMAN, itf8(-1 & 0xFFFFFFFF)))])))
    out["huff_long"] = good_then(ver, bad_ch(ver, with_series(ver, [(b"BF", huff(list(range(33)), [32] + [1] * 32))])))
    out["bal_size"] = good_then(ver, bad_ch(ver, with_series(ver, [(b"BB", (E_BAL, itf8(E_EXTERNAL) + itf8(50) + itf8(19)))])))
    # gzip compression header: impossible ratio, more data than announced, less data
    comp = comp_header(ver)
    c = zlib.compressobj(6, zlib.DEFLATED, 31)
    z = c.compress(comp) + c.flush()
    sl = [mk_slice(ver, std_blocks(ver))]
    for name, usize in (("gz_ratio", 2048 * (len(z) + 1)), ("gz_long", len(comp) - 1), ("gz_short", len(comp) + 5)):
        chb = block(ver, GZIP, COMP_HEADER, 0, z, usize)
        out[name] = good_then(ver, mk_container(ver, comp, sl, chb=chb))
    return out


def main(out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    files = {}
    for ver, tag in ((300, "30"), (301, "31"), (201, "21")):
        files[f"s_base{tag}"] = basic(ver, 2, hdr_gzip=(ver == 300), pad=(ver != 201))
        files[f"s_methods{tag}"] = methods_file(ver)
        files[f"s_ratio{tag}"] = ratio_file(ver)
        files[f"s_embed{tag}"] = embed_file(ver)
        files[f"s_embed_bad{tag}"] = embed_file(ver, same=False)
        files[f"s_multi{tag}"] = multi_cont_file(ver)
    files["s_unmapped_slice21"] = unmapped_slice_file(201)
    files["s_v1"] = basic(100, 2)
    # Defects, on CRAM 3.0 and 2.1
    for ver, tag in ((300, "30"), (201, "21")):
        for k, v in build_defects(ver).items():
            files[f"e_{k}_{tag}"] = v
    for k, v in build_log_defects(300).items():
        files[f"e_{k}_30"] = v
    base = files["s_base30"]
    h = len(file_def(300)) + len(header_container(300, gzip=True, pad=True))
    # Cut files: inside the second container's blocks, inside its header, right after the first
    # container, EOF marker cut short
    c1 = h + len(mk_container(300, comp_header(300), [mk_slice(300, std_blocks(300, 1))], counter=0))
    files["e_cut_in_block"] = base[: c1 + 200]
    files["e_cut_in_header"] = base[: c1 + 5]
    files["e_cut_after_container"] = base[:c1]
    files["e_cut_3bytes"] = base[: c1 + 3]
    files["e_no_eof"] = base[: -len(eof(300))]
    files["e_eof_cut"] = base[:-5]
    files["e_only_header"] = file_def(300) + header_container(300) + eof(300)
    files["e_only_header_noeof"] = file_def(300) + header_container(300)
    files["e_filedef_only"] = file_def(300)
    # container header CRC wrong (stops silently), header container CRC wrong (cannot open)
    bad = bytearray(base)
    bad[c1 + 6] ^= 0x01
    files["e_container_crc"] = bytes(bad)
    bad = bytearray(base)
    bad[len(file_def(300)) + 8] ^= 0x01
    files["e_header_container_crc"] = bytes(bad)
    # file header block: bad CRC, bad gzip, header text longer than the block
    hc = header_container(300, gzip=True)
    bad = bytearray(file_def(300) + hc + base[len(file_def(300)) + len(header_container(300, gzip=True, pad=True)):])
    bad[len(file_def(300)) + len(hc) - 6] ^= 0xFF
    files["e_header_block_crc"] = bytes(bad)
    text = b"@HD\tVN:1.6\n"
    blk = block(300, RAW, FILE_HEADER, 0, i32(len(text) + 50) + text)
    files["e_header_len"] = file_def(300) + container(300, [blk]) + eof(300)
    blk = block(300, GZIP, FILE_HEADER, 0, b"\x1f\x8b not gzip data at all", 40)
    files["e_header_notgzip"] = file_def(300) + container(300, [blk]) + eof(300)
    files["e_header_noblocks"] = file_def(300) + container(300, []) + eof(300)
    # not CRAM / bad versions
    files["e_ver5"] = b"CRAM\x05\x00" + bytes(20) + base[26:]
    files["e_ver0"] = b"CRAM\x00\x00" + bytes(20) + base[26:]
    files["e_minor9"] = b"CRAM\x03\x09" + bytes(20) + base[26:]
    files["e_ver4"] = b"CRAM\x04\x00" + bytes(20) + base[26:]
    files["e_short_def"] = base[:20]
    for name, data in files.items():
        (out / f"{name}.cram").write_bytes(data)


if __name__ == "__main__":
    main(sys.argv[1])
