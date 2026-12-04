from __future__ import annotations

import os
import platform
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "tests" / "data"
CASES = ROOT / "tests" / "cases"
EXPECTED = ROOT / "tests" / "expected"
METRICS = ROOT / "metrics"
REFERENCE = ROOT / "reference"
REFERENCE_IMAGE = "samx-reference:1.25"


def platform_name() -> str:
    s = platform.system().lower()
    return {"darwin": "macos", "windows": "windows", "linux": "linux"}.get(s, s)


def default_bin(prefer: str = "") -> Path:
    env = os.environ.get("SAMX_BIN")
    if env:
        return Path(env)
    exe = "samx.exe" if os.name == "nt" else "samx"
    target = Path(os.environ.get("CARGO_TARGET_DIR", ROOT / "target"))
    # Correctness runs use the newest debug build unless only release exists; perf wants release.
    order = ("release",) if prefer == "release" else ("debug", "release")
    for profile in order:
        p = target / profile / exe
        if p.exists():
            return p
    return target / "debug" / exe

# Scratch space inside the repo (gitignored): Docker on macOS (Colima) only mounts $HOME.
SCRATCH = ROOT / ".tmp"


def scratch() -> str:
    SCRATCH.mkdir(exist_ok=True)
    return str(SCRATCH)


_WIN_RESERVED = {"con", "prn", "aux", "nul", "conin$", "conout$"} | {
    f"{d}{i}" for d in ("com", "lpt") for i in "123456789\u00b9\u00b2\u00b3"
}


def portability_problems() -> list[str]:
    """Paths under tests/ that break a checkout on Windows or macOS: reserved device names
    (`aux.sam` too: the extension doesn't help), characters Windows forbids, a trailing dot or
    space, and names that differ only by letter case."""
    problems = []
    seen: dict[str, str] = {}
    for p in sorted((ROOT / "tests").rglob("*")):
        rel = p.relative_to(ROOT).as_posix()
        name = p.name
        if name.split(".")[0].lower() in _WIN_RESERVED:
            problems.append(f"{rel}: reserved device name on Windows")
        if any(c in name for c in '<>:"|?*\\') or name.endswith((".", " ")):
            problems.append(f"{rel}: not a valid Windows file name")
        key = rel.lower()
        if key in seen and seen[key] != rel:
            problems.append(f"{rel}: differs from {seen[key]} only by case")
        seen.setdefault(key, rel)
    return problems
