"""Run cases against the samx binary and compare with expected outputs."""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path

from . import cases as casemod
from . import normalize
from .paths import DATA, EXPECTED, ROOT, scratch

STDERR_KNOWN_FILE = ROOT / "tests" / "stderr_known.txt"
# Windows: samx gets native paths; what it prints of them is compared with `/` (normalize.win_paths).
WINDOWS = os.sep == "\\"
SMALL = (DATA / "small").as_posix()
TEXT_KINDS = ("text", "paths", "sam", "stats", "samstats")


def stderr_known() -> set[str]:
    """`suite/case` ids whose stderr may differ from samtools (KNOWN_DIFFERENCES #6)."""
    if not STDERR_KNOWN_FILE.exists():
        return set()
    lines = (l.strip() for l in STDERR_KNOWN_FILE.read_text().splitlines())
    return {l for l in lines if l and not l.startswith("#")}

# Parallel cases per suite (SAMX_JOBS overrides).
JOBS = int(os.environ.get("SAMX_JOBS", "0")) or min(16, os.cpu_count() or 1)


@dataclass
class CaseResult:
    id: str
    ok: bool
    detail: str = ""
    cross_read: str = "not-run"  # pass | fail | not-run
    stderr: str = ""  # first stderr difference from samtools ("" = same)
    stderr_known: bool = False  # listed in tests/stderr_known.txt (KNOWN_DIFFERENCES #6): not gated
    raw: str = "not-run"  # raw-bytes check of BGZF outputs (_raw_check): pass | fail | not-run


@dataclass
class SuiteResult:
    subcommand: str
    results: list[CaseResult] = field(default_factory=list)
    flags_total: list[str] = field(default_factory=list)
    flags_covered: list[str] = field(default_factory=list)

    @property
    def passed(self) -> int:
        return sum(r.ok for r in self.results)


def _decode_with_samx(bin_: Path, path: Path) -> bytes | None:
    r = subprocess.run([str(bin_), "view", "-h", "--no-PG", str(path)], capture_output=True)
    return r.stdout if r.returncode == 0 else None


def _gunzip(data: bytes) -> bytes | None:
    import gzip

    try:
        return gzip.decompress(data)
    except (OSError, EOFError):
        return None


def _compare(kind: str, expected: bytes, actual: bytes) -> str | None:
    if kind == "gz":
        # Deflate streams legitimately differ between compressors: compare what they decode to.
        e, a = _gunzip(expected), _gunzip(actual)
        if e is None or a is None:
            return "not decodable as gzip" + (" (expected)" if e is None else " (actual)")
        expected, actual, kind = e, a, "text"
    if kind == "paths":
        # Standard output arrives with the local data directory already turned into /data/small
        # (`run_suite`); output files do not.
        a = normalize.paths(actual, SMALL.encode())
        e, a = normalize.paths(expected, b"/data/small"), normalize.paths(a, b"/data/small")
        return None if e == a else normalize.first_diff(e, a)
    norm = {"sam": normalize.sam, "bam": normalize.sam, "stats": normalize.stats,
            "samstats": normalize.samstats}.get(kind, normalize.text)
    e, a = norm(expected), norm(actual)
    if e == a:
        return None
    return normalize.first_diff(e, a)


def _is_bgzf(data: bytes) -> bool:
    return data[:4] == b"\x1f\x8b\x08\x04" and data[12:14] == b"BC"


def _raw_check(kind: str, exp_dir: Path, name: str, raw: bytes, decoded_equal: bool) -> bool | None:
    """Raw-bytes check of a BGZF output (BAM, SAM.gz, FASTQ.gz...): samx writes htslib's block
    layout and compressor, so the file must be byte-identical to samtools' whenever what it decodes
    to is (a `bam` output whose header differs only by the tool's own @PG line cannot be).
    None: not applicable (not BGZF, contents differ, or no reference md5 recorded)."""
    if not decoded_equal or not _is_bgzf(raw):
        return None
    if kind == "gz":
        exp = (exp_dir / name).read_bytes()
        return exp == raw if _is_bgzf(exp) else None
    md5 = exp_dir / f"{name}.rawmd5"
    if kind != "bam" or not md5.exists():
        return None
    import hashlib

    return hashlib.md5(raw).hexdigest() == md5.read_text().strip()


def run_suite(name: str, bin_: Path, only: set[str] | None = None,
              cross_read: bool = False) -> SuiteResult:
    from . import reference

    suite = casemod.load(name)
    xread_suite = name.endswith("_xread")
    subcommand = suite.subcommand
    res = SuiteResult(name, flags_total=list(suite.in_scope_flags))
    covered: set[str] = set()
    exp_root = EXPECTED / name
    selected = [c for c in suite.cases if not only or c.id in only]
    known = stderr_known()
    with tempfile.TemporaryDirectory(prefix="run-", dir=scratch()) as tmp:
        def one(c: casemod.Case) -> CaseResult:
            exp = exp_root / c.id
            if not (exp / "exit").exists():
                return CaseResult(c.id, False, "no expected output (run `verify gen`)")
            out_dir = Path(tmp) / c.id / "files"
            out_dir.mkdir(parents=True)
            for src, dst in c.copy:
                shutil.copyfile(casemod.data_file(src), out_dir / dst)
            argv = [str(bin_), subcommand, *c.render(str(DATA / "small"), str(out_dir), sep=os.sep)]
            stdin = open(casemod.data_file(c.stdin), "rb") if c.stdin else subprocess.DEVNULL
            try:
                # The reference container has no COLUMNS or LINES (tview reads COLUMNS).
                env = {k: v for k, v in os.environ.items() if k not in ("COLUMNS", "LINES")}
                env.update(c.env)
                p = subprocess.run(argv, cwd=out_dir, stdin=stdin, capture_output=True,
                                   timeout=300, env=env)
            finally:
                if c.stdin:
                    stdin.close()
            roots = [str(DATA / "small"), str(out_dir)]
            if WINDOWS:
                if c.stdout not in ("bam", "gz"):
                    p.stdout = normalize.win_paths(p.stdout, roots)
                p.stderr = normalize.win_paths(p.stderr, roots)
            problems: list[str] = []
            if c.stdout not in ("bam", "gz"):
                # Input paths a command prints (e.g. `quickcheck -v`) as the reference saw them.
                p.stdout = p.stdout.replace(SMALL.encode(), b"/data/small")
            exp_exit = int((exp / "exit").read_text().strip())
            if (p.returncode == 0) != (exp_exit == 0) or (exp_exit != 0 and p.returncode != exp_exit):
                err = p.stderr.decode("utf-8", "replace").strip().splitlines()[:2]
                problems.append(f"exit {p.returncode} (expected {exp_exit}) {' | '.join(err)}")
            cross = "not-run"
            raw_state = "not-run"
            if (c.stdout_on_error and exp_exit != 0 and p.returncode == exp_exit
                    and c.stdout != "none"):
                # What a failing command printed before it failed (e.g. `quickcheck -v`, or the
                # records `head` printed before a truncated one).
                exp_file = exp / "stdout"
                diff = _compare(c.stdout, exp_file.read_bytes() if exp_file.exists() else b"",
                                p.stdout)
                if diff:
                    problems.append(f"stdout: {diff}")
            if exp_exit == 0 and p.returncode == 0:
                checks: list[tuple[str, str, bytes | None, Path | None]] = []
                if c.stdout != "none":
                    raw_path = Path(tmp) / c.id / "stdout"
                    raw_path.write_bytes(p.stdout)
                    checks.append(("stdout", c.stdout, p.stdout, raw_path))
                for f in c.files:
                    fp = out_dir / f.name
                    data = fp.read_bytes() if fp.exists() else None
                    if WINDOWS and data is not None and f.compare in TEXT_KINDS:
                        data = normalize.win_paths(data, roots)
                    checks.append((f.name, f.compare, data, fp))
                for name, kind, data, path in checks:
                    exp_file = exp / name
                    if not exp_file.exists():
                        if data:
                            problems.append(f"{name}: samtools wrote nothing but samx did")
                        continue
                    if data is None:
                        problems.append(f"{name}: not written")
                        continue
                    if kind == "none":
                        continue
                    raw = data
                    if kind == "bam":
                        decoded = _decode_with_samx(bin_, path)
                        if decoded is None:
                            problems.append(f"{name}: samx cannot decode its own output")
                            continue
                        data = decoded
                        if cross_read:
                            st = reference.samtools_decode(path)
                            ok = st is not None and _compare("sam", exp_file.read_bytes(), st) is None
                            cross = "pass" if ok and cross != "fail" else "fail"
                            if not ok:
                                problems.append(f"{name}: samtools reads samx output differently")
                    exp_data = exp_file.read_bytes()
                    diff = _compare(kind, exp_data, data)
                    if diff:
                        problems.append(f"{name}: {diff}")
                    same = not diff and (kind != "bam" or exp_data == data)
                    rc = _raw_check(kind, exp, name, raw, same)
                    if rc is not None:
                        if not rc:
                            problems.append(f"{name}: raw bytes differ from samtools' (BGZF block "
                                            "layout or compression)")
                        raw_state = "pass" if rc and raw_state != "fail" else "fail"
            ok = not problems
            exp_err = exp / "stderr"
            e_err = normalize.mask_pid(exp_err.read_bytes()) if exp_err.exists() else b""
            a_err = normalize.stderr(p.stderr, SMALL, out_dir.as_posix(), c.id)
            stderr_diff = "" if e_err == a_err else normalize.first_diff(e_err, a_err)
            if xread_suite:
                # Cross-read suites (samtools reads samx output and vice versa inside the case
                # itself): the case result is the cross-read result.
                cross = "pass" if ok else "fail"
            # stderr is gated (Ravi, 2026-12-11) except for the approved cases.
            is_known = f"{res.subcommand}/{c.id}" in known
            if stderr_diff and not is_known:
                problems.append(f"stderr: {stderr_diff}")
                ok = False
            return CaseResult(c.id, ok, "\n  ".join(problems), cross, stderr_diff, is_known,
                              raw_state)

        # Cases are independent (own output dir), so they run in parallel; results keep case order.
        with ThreadPoolExecutor(max_workers=JOBS) as pool:
            for c, r in zip(selected, pool.map(one, selected)):
                if r.ok:
                    covered.update(c.flags)
                res.results.append(r)
    res.flags_covered = sorted(f for f in covered if f in set(suite.in_scope_flags))
    return res
