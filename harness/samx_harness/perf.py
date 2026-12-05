"""`verify perf SUB`: wall time of samx vs samtools on tests/bench/<SUB>.toml (run on helium).

Both tools run inside the reference container (same OS, same files, page cache warmed) under
hyperfine; samx is the release build of this tree, mounted read-only. The gate is
max(samx / samtools) <= 1.0 over the benchmark set (never slower than samtools). Results go to metrics/perf.json.

Bench file:
    [[bench]]
    id = "bam-to-sam"
    args = ["{large:hg002_chr20.bam}"]      # args after `view`; output is discarded by hyperfine
    threads = 1                            # optional; adds `-@ N` to both tools when > 1

    check = "stdout"                       # optional; also compare both tools' stdout (md5)

Placeholders: {in:REL} = tests/data/small/REL, {large:REL} = /data/shared/samx-data/large/REL.
`check = "stdout"` makes the large tier a conformance check too: a differing md5 fails the bench.
"""

from __future__ import annotations

import json
import shlex
import shutil
import subprocess
import tempfile
import tomllib
from datetime import datetime
from pathlib import Path

from .paths import DATA, METRICS, REFERENCE_IMAGE, ROOT, scratch

LARGE = Path("/data/shared/samx-data/large")


GATE = 1.0  # samx wall time / samtools wall time, per bench (Ravi, 2026-12-05)
# Subcommands where samx runs extra threads without `-@` (samx_core::threads). Single-thread benches
# give samx `-@ 0` there, so the gate compares equal thread counts; samx's default is timed too.
DEFAULT_THREADED = {
    "view", "index", "sort", "flagstat", "idxstats", "depth", "coverage", "merge", "fixmate", "markdup",
    "stats",
}
# Output lines that legitimately differ between the timed commands (`-@ 0` added for samx).
STDOUT_FILTER = {
    # `samtools stats` prints its own argv.
    "stats": "grep -v '^# The command line was:'",
}
# Subcommands without `-@` (samtools rejects it): the single-thread samx run is pinned to one CPU
# instead, so `available_parallelism` is 1 and samx_core::threads::default_extra() is 0.
NO_THREAD_OPTION = {"coverage"}
DEFAULT_THREADED |= {"head"}
DEFAULT_THREADED |= {"flags", "quickcheck"}
NO_THREAD_OPTION |= {"flags", "quickcheck"}


def _render(a: str) -> str:
    return a.replace("{in:", "/data/small/").replace("{large:", "/large/").replace("}", "")


def run(sub: str, bin_: Path, runs: int = 5) -> int:
    benches = tomllib.loads((ROOT / "tests" / "bench" / f"{sub}.toml").read_text()).get("bench", [])
    if not benches:
        print(f"no benchmarks in tests/bench/{sub}.toml")
        return 2
    results = {}
    with tempfile.TemporaryDirectory(prefix="perf-", dir=scratch()) as tmp:
        # Bench a private copy: a concurrent cargo build replacing the binary mid-run would make
        # docker bind-mount a missing path (hyperfine then fails with "No such file").
        frozen = Path(tmp) / "samx-under-test"
        shutil.copy2(bin_, frozen)
        for b in benches:
            args = [_render(a) for a in b["args"]]
            sx_args = args
            if b.get("threads", 1) > 1:
                args = sx_args = ["-@", str(b["threads"]), *args]
            elif sub in DEFAULT_THREADED:
                sx_args = [*args] if sub in NO_THREAD_OPTION else ["-@", "0", *args]
            pin = ["taskset", "-c", "0"] if sub in NO_THREAD_OPTION and sx_args is not args else []
            cmds = [
                " ".join(shlex.quote(x) for x in ["samtools", sub, *args]),
                " ".join(shlex.quote(x) for x in [*pin, "/samx/samx", sub, *sx_args]),
            ]
            if sx_args is not args:
                cmds.append(" ".join(shlex.quote(x) for x in ["/samx/samx", sub, *args]))
            out = f"/out/{b['id']}.json"
            argv = [
                "docker", "run", "--rm", "--network=none",
                "-v", f"{DATA}:/data:ro", "-v", f"{tmp}:/out",
                "-v", f"{frozen}:/samx/samx:ro",
            ]
            if LARGE.exists():
                argv += ["-v", f"{LARGE}:/large:ro"]
            argv += [REFERENCE_IMAGE, "hyperfine", "-N", "--warmup", "1", "--runs", str(runs),
                     "--style", "none", "--export-json", out, *cmds]
            r = subprocess.run(argv, capture_output=True, text=True)
            if r.returncode != 0:
                print(f"  {b['id']}: hyperfine failed: {r.stderr.strip().splitlines()[-1:]}")
                results[b["id"]] = {"error": True}
                continue
            data = json.loads((Path(tmp) / f"{b['id']}.json").read_text())["results"]
            st, sx = data[0]["mean"], data[1]["mean"]
            entry = {"samtools_s": round(st, 4), "samx_s": round(sx, 4), "ratio": round(sx / st, 3)}
            note = ""
            if len(data) > 2:
                dflt = data[2]["mean"]
                entry["samx_default_threads_s"] = round(dflt, 4)
                entry["default_threads_ratio"] = round(dflt / st, 3)
                note = f"  (default threads {dflt:.3f}s, ratio {dflt / st:.2f})"
            if b.get("check") == "stdout":
                same = _same_stdout(argv[: argv.index(REFERENCE_IMAGE) + 1], cmds,
                                    STDOUT_FILTER.get(sub))
                entry["stdout_match"] = same
                note += "  stdout identical" if same else "  STDOUT DIFFERS"
            results[b["id"]] = entry
            print(f"  {b['id']}: samtools {st:.3f}s  samx {sx:.3f}s  ratio {sx / st:.2f}{note}")
    mismatched = [k for k, r in results.items() if r.get("stdout_match") is False]
    ratios = [r["ratio"] for r in results.values() if "ratio" in r]
    worst = max(ratios) if ratios else None
    p = METRICS / "perf.json"
    allp = json.loads(p.read_text()) if p.exists() else {}
    allp[sub] = {"ratio": worst, "benches": results, "at": datetime.now().isoformat(timespec="minutes")}
    p.write_text(json.dumps(allp, indent=1, sort_keys=True) + "\n")
    print(f"{sub}: worst ratio {worst}")
    if mismatched:
        print(f"{sub}: stdout differs from samtools on {', '.join(mismatched)}")
    ok = worst is not None and worst <= GATE and len(ratios) == len(benches) and not mismatched
    return 0 if ok else 1


def _same_stdout(docker_prefix: list[str], cmds: list[str], filt: str | None = None) -> bool:
    """Run each command once in the container; True if all their stdouts have the same md5
    (after `filt`, a shell filter, when given)."""
    pipe = f" | {filt}" if filt else ""
    script = " ; ".join(f"{c}{pipe} | md5sum" for c in cmds)
    r = subprocess.run([*docker_prefix, "sh", "-c", script], capture_output=True, text=True)
    sums = [line.split()[0] for line in r.stdout.splitlines() if line.strip()]
    return r.returncode == 0 and len(sums) == len(cmds) and len(set(sums)) == 1
