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
