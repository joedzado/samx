"""Normalisation applied before comparing outputs.

Rules (keep this list in sync with KNOWN_DIFFERENCES.md):
- sam: an @PG line added by the tool under test (PN:samtools with the reference VN, or PN:samx)
  is replaced by a fixed marker plus its PP tag, so ID/VN/CL differences don't count but the
  number of added lines, their position and what they chain to do. Everything else is byte-identical.
- text: byte-identical.
- paths: byte-identical after the data directory the case paths point into (`{in:}` root:
  /data/small in the reference container, tests/data/small locally) is replaced by `<data>`.
- stats: markdup statistics (`-f`, text or `--json`): byte-identical except the value of the
  COMMAND line, which holds the tool's own command line ("samtools markdup ..." / "samx markdup ...").
- samstats: `samtools stats` / `ampliconstats` output: byte-identical except, on the
  "# The command line was:" / "SS<tab>Command line:" line,
  the directories of input data files (`.../small/` -> `<in>/`) and of per-case output files
  (`.../files/` -> `<out>/`), which differ between the reference container and a local run.
- stderr (gated since 2026-12-11, except tests/stderr_known.txt): samx's input and output
  directories are written as the reference container's (`/data/small`, `/out/<case>/files`), and
  a `COMMAND: samx ...` line (the tool's own command line, as in `stats`) reads
  `COMMAND: samtools ...`; otherwise byte-identical.
- Windows: the native paths samx prints there (the data and output directories it was given,
  and the rest of each such path) are first written with `/`, so the rules above apply.
"""

from __future__ import annotations

import re

REFERENCE_VERSION = b"1.25"
PG_MARK = b"@PG\t<added-by-tool>"


def _tool_pg_mark(line: bytes) -> bytes | None:
    """The masked form of an @PG line added by the tool under test, else None."""
    if not line.startswith(b"@PG\t"):
        return None
    fields = dict(
        f.split(b":", 1) for f in line.rstrip(b"\r").split(b"\t")[1:] if b":" in f
    )
    pn = fields.get(b"PN")
    if pn != b"samx" and not (pn == b"samtools" and fields.get(b"VN") == REFERENCE_VERSION):
        return None
    pp = fields.get(b"PP")
    return PG_MARK if pp is None else PG_MARK + b"\tPP:" + pp


def sam(data: bytes) -> bytes:
    out = []
    for line in data.split(b"\n"):
        mark = _tool_pg_mark(line)
        out.append(line if mark is None else mark)
    return b"\n".join(out)


def text(data: bytes) -> bytes:
    return data


def paths(data: bytes, root: bytes) -> bytes:
    return data.replace(root.rstrip(b"/") + b"/", b"<data>/")


# The rest of a path; a `##idx##` (`file##idx##index`) starts another one.
_PATH_TAIL = rb"(?:(?!##idx##)[^\s\"'`,;:|<>()])*"


def win_paths(data: bytes, roots: list[str]) -> bytes:
    """Each native Windows path under one of `roots` (the root and the rest of the path) with `/`
    for `\\`, as the reference's Linux paths are written."""
    for root in roots:
        pat = re.compile(re.escape(root.encode()) + _PATH_TAIL)
        data = pat.sub(lambda m: m.group(0).replace(b"\\", b"/"), data)
    return data


_STATS_COMMAND = re.compile(rb'^(COMMAND: |    "COMMAND": ").*?("?,?)$', re.M)


def stats(data: bytes) -> bytes:
    return _STATS_COMMAND.sub(lambda m: m.group(1) + b"<command>" + (b'",' if m.group(1).endswith(b'"') else b""), data)


_SAMSTATS_CMD = re.compile(rb"^(?:# The command line was:|SS\tCommand line:).*$", re.M)
# An optional drive letter: Windows paths (after `win_paths`).
_SAMSTATS_IN = re.compile(rb"(?:[A-Za-z]:)?/[^\s=]*?/small/")
_SAMSTATS_OUT = re.compile(rb"(?:[A-Za-z]:)?/[^\s=]*?/files/")


def samstats(data: bytes) -> bytes:
    def fix(m: re.Match[bytes]) -> bytes:
        line = _SAMSTATS_IN.sub(b"<in>/", m.group(0))
        return _SAMSTATS_OUT.sub(b"<out>/", line)

    return _SAMSTATS_CMD.sub(fix, data)


_STDERR_COMMAND = re.compile(rb'^(COMMAND: |\s*"COMMAND": ")samx ', re.M)


_COLLATE_PID = re.compile(rb"\.collate[0-9a-f]+\.bam")


def mask_pid(data: bytes) -> bytes:
    """samtools names collate's temporary files `<out>.collate<pid in hex>.bam` (bamshuf.c:
    `snprintf(prefix, plen, "%s.collate%x", out_fn, pid)`): the process id differs per run."""
    return _COLLATE_PID.sub(b".collatePID.bam", data)


def stderr(data: bytes, data_root: str, out_dir: str, case_id: str) -> bytes:
    data = data.replace(out_dir.encode(), f"/out/{case_id}/files".encode())
    data = data.replace(data_root.rstrip("/").encode(), b"/data/small")
    return mask_pid(_STDERR_COMMAND.sub(rb"\1samtools ", data))


def first_diff(a: bytes, b: bytes, context: int = 1) -> str:
    """Compact description of the first differing line."""
    al, bl = a.split(b"\n"), b.split(b"\n")
    for i, (x, y) in enumerate(zip(al, bl)):
        if x != y:
            xf, yf = x.split(b"\t"), y.split(b"\t")
            for j, (u, v) in enumerate(zip(xf, yf)):
                if u != v:
                    return (f"line {i + 1} field {j + 1} (of {len(xf)} vs {len(yf)}): "
                            f"expected {_show(u, 80)!s} | actual {_show(v, 80)!s}\n"
                            f"    line starts: {_show(x, 60)}")
            longer, which = (xf, "expected") if len(xf) > len(yf) else (yf, "actual")
            extra = b"\t".join(longer[min(len(xf), len(yf)):])
            return (f"line {i + 1}: extra fields only in {which}: {_show(extra, 120)}\n"
                    f"    line starts: {_show(x, 60)}")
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
