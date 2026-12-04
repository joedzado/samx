"""Normalisation applied before comparing outputs.

Rules (keep this list in sync with KNOWN_DIFFERENCES.md):
- sam: an @PG line added by the tool under test (PN:samtools with the reference VN, or PN:samx)
  is replaced by a fixed marker, so ID/VN/CL differences don't count but its presence and
  position do. Everything else is byte-identical.
- text: byte-identical.
"""

from __future__ import annotations

import re

REFERENCE_VERSION = b"1.25"
PG_MARK = b"@PG\t<added-by-tool>"


def _is_tool_pg(line: bytes) -> bool:
    if not line.startswith(b"@PG\t"):
        return False
    fields = dict(
        f.split(b":", 1) for f in line.rstrip(b"\r").split(b"\t")[1:] if b":" in f
    )
    pn = fields.get(b"PN")
    if pn == b"samx":
        return True
    return pn == b"samtools" and fields.get(b"VN") == REFERENCE_VERSION


def sam(data: bytes) -> bytes:
    out = []
    for line in data.split(b"\n"):
        out.append(PG_MARK if _is_tool_pg(line) else line)
    return b"\n".join(out)


def text(data: bytes) -> bytes:
    return data


def first_diff(a: bytes, b: bytes, context: int = 1) -> str:
    """Compact description of the first differing line."""
    al, bl = a.split(b"\n"), b.split(b"\n")
    for i, (x, y) in enumerate(zip(al, bl)):
        if x != y:
            return f"line {i + 1}:\n    expected: {_show(x)}\n    actual:   {_show(y)}"
    if len(al) != len(bl):
        i = min(len(al), len(bl))
        extra = "expected" if len(al) > len(bl) else "actual"
        line = (al if len(al) > len(bl) else bl)[i]
        return f"line {i + 1}: only in {extra}: {_show(line)} ({abs(len(al) - len(bl))} extra lines)"
    return "outputs differ (no line difference found)"


def _show(b: bytes, limit: int = 160) -> str:
    s = b.decode("utf-8", "backslashreplace")
    s = re.sub(r"\t", "\\\\t", s)
    return s if len(s) <= limit else s[:limit] + "…"
