"""Test case definitions, loaded from tests/cases/<subcommand>.toml.

File format:

    subcommand = "view"
    in_scope_flags = ["-h", "-H", ...]     # flags that must each be covered by >=1 case

    [[case]]
    id = "sam-header"                      # unique ignoring case, [A-Za-z0-9._-]
    args = ["-h", "{in:htslib/ce#1.sam}"]  # arguments after the subcommand
    stdout = "sam"                         # sam | text | bam | none   (default "sam")
    files = [{ name = "o.bam", compare = "bam" }]   # extra output files, referenced as {out:o.bam}
    flags = ["-h"]                         # in-scope flags this case covers
    stdin = "htslib/ce#1.sam"              # optional: feed this data file on stdin
    stdout_on_error = true                 # optional: compare stdout on a nonzero exit too
    copy = [{ from = "reheader/a.bam", to = "a.bam" }]  # optional: copy data files into the
                                           # case's output dir first (for in-place edits)
    env = { COLUMNS = "100" }              # optional: environment variables for the command
                                           # (COLUMNS and LINES are otherwise unset, as in the
                                           # reference container)

Placeholders: {in:REL} -> tests/data/small/REL (or /data/small/REL in the reference container),
{out:NAME} -> per-case output file.
"""

from __future__ import annotations

import re
import tomllib
from dataclasses import dataclass, field
from pathlib import Path

from .paths import CASES

PLACEHOLDER = re.compile(r"\{(in|out):([^}]+)\}")
COMPARE_KINDS = {"sam", "text", "bam", "gz", "stats", "samstats", "paths", "none"}  # gz: compare the decompressed bytes
# stats: markdup statistics, byte-identical except the COMMAND line (the command line itself).
# samstats: `samtools stats` / `ampliconstats` output, byte-identical except data/output directories
# on its command line.
# paths: text that prints input paths (samples, checksum, dict UR:file://): byte-identical once the
# data directory ({in:} root) is replaced by a marker, as it differs between the reference
# container (/data/small) and a local run.


@dataclass
class OutFile:
    name: str
    compare: str


@dataclass
class Case:
    id: str
    args: list[str]
    stdout: str = "sam"
    files: list[OutFile] = field(default_factory=list)
    flags: list[str] = field(default_factory=list)
    stdin: str | None = None
    stdout_on_error: bool = False
    copy: list[tuple[str, str]] = field(default_factory=list)
    env: dict[str, str] = field(default_factory=dict)

    def render(self, data_root: str, out_dir: str, sep: str = "/") -> list[str]:
        def sub(m: re.Match[str]) -> str:
            kind, rel = m.group(1), m.group(2)
            base = data_root if kind == "in" else out_dir
            return base + sep + (rel.replace("/", sep) if kind == "in" else rel)

        return [PLACEHOLDER.sub(sub, a) for a in self.args]


@dataclass
class Suite:
    subcommand: str
    in_scope_flags: list[str]
    cases: list[Case]
    name: str = ""  # file stem; expected outputs live in tests/expected/<name>/


def load(name: str) -> Suite:
    """Load tests/cases/<name>.toml. Several files may share one subcommand (e.g. view, view_expr)."""
    path = CASES / f"{name}.toml"
    raw = tomllib.loads(path.read_text(encoding="utf-8"))
    cases: list[Case] = []
    seen: set[str] = set()
    for c in raw.get("case", []):
        cid = c["id"]
        if not re.fullmatch(r"[A-Za-z0-9._-]+", cid):
            raise ValueError(f"{path.name}: bad case id {cid!r}")
        # Ids name directories under tests/expected/: they must differ by more than letter case,
        # or they collide on case-insensitive filesystems (macOS, Windows).
        if cid.lower() in seen:
            raise ValueError(f"{path.name}: duplicate case id {cid!r} (ids are case-insensitive)")
        seen.add(cid.lower())
        case = Case(
            id=cid,
            args=list(c["args"]),
            stdout=c.get("stdout", "sam"),
            files=[OutFile(f["name"], f.get("compare", "sam")) for f in c.get("files", [])],
            flags=list(c.get("flags", [])),
            stdin=c.get("stdin"),
            stdout_on_error=bool(c.get("stdout_on_error", False)),
            copy=[(f["from"], f["to"]) for f in c.get("copy", [])],
            env={str(k): str(v) for k, v in c.get("env", {}).items()},
        )
        for kind in [case.stdout, *(f.compare for f in case.files)]:
            if kind not in COMPARE_KINDS:
                raise ValueError(f"{path.name}:{cid}: unknown compare kind {kind!r}")
        cases.append(case)
    return Suite(raw["subcommand"], list(raw.get("in_scope_flags", [])), cases, name)


def all_subcommands() -> list[str]:
    return sorted(p.stem for p in CASES.glob("*.toml"))


def data_file(rel: str) -> Path:
    from .paths import DATA

    return DATA / "small" / rel
