# samx — handoff (Dec 4 2026, from a Claude chat started in the Zelta repo by mistake)

> **State on 2026-12-14:** v0.1.0 is complete, merged into main and private; nothing is
> published. The next step is a memory benchmark, then (with Ravi's go) a public repo, the 0.1.0
> release, a Homebrew tap and a Bioconda recipe. Current state and the standing items:
> `PROGRESS.md` ("Current state", "Next step", "Open questions for Ravi"). The rest of this file
> is the original brief; where it disagrees with PROGRESS.md, SCOPE.md or KNOWN_DIFFERENCES.md,
> those win.

## Goal
A samtools-compatible toolkit written in Rust that runs natively on **Windows**, macOS and Linux.
Same subcommands and flags as samtools, so existing scripts work by changing one word
(`samtools view` → `samx view`). Later: Python bindings (a useful subset of pysam's API) so
`pip install` works on Windows too.

Why: pysam, samtools and most of bioconda don't exist for Windows. Upstream won't take on Windows
maintenance, bioconda doesn't build for Windows, and WSL2 is the only answer today.

## Decisions already made (by Ravi)
- Name: **samx** (free on crates.io and PyPI as of Dec 4 2026; check GitHub before creating the repo).
- Ravi's own repo, local path `/Users/ravi/Upsurge/samx`, GitHub `ravishar313/samx`, **private until v0.1**.
- Rust, built on **noodles** (pure-Rust HTS formats). Do not rewrite the format layer; contribute fixes upstream instead.
- Target **samtools first**, one subcommand at a time, most-used first (order below).
- Real samtools (pinned version, Linux, Docker) is the reference for every result.
- Not a Zelta project: Zelta's release train, ztest, staging rules etc. do **not** apply here.

## Authority (what the agent may do without asking)
Allowed:
- Create the GitHub repo `ravishar313/samx` (private).
- Push branches and merge its own PRs into main **once every gate below passes**.

Must ask Ravi first:
- Publishing anything (crates.io, PyPI, GitHub Releases, Homebrew/winget/conda-forge).
- Making the repo public.
- Opening issues/PRs or messaging anyone upstream (noodles, samtools, pysam).
- Changing SCOPE (the ordered list or non-goals below) or the gates.

## Scope v0.1 (ordered — do not reorder or add without Ravi)
1. Repo scaffold, CI, reference harness, scoreboard (no features yet).
2. `samx view` (SAM/BAM/CRAM read; SAM/BAM write; region + flag + tag filtering, `-c`, `-h/-H`, threads).
3. `samx index` (BAI/CSI) and `samx faidx`.
4. `samx sort` (coordinate + name; memory limit; threads).
5. `samx flagstat`, `idxstats`, `depth`, `coverage`.
6. `samx merge`, `fixmate`, `markdup`.

Non-goals for v0.1 (put ideas in BACKLOG.md, don't do them):
CRAM **writing** (read only first), bcftools/tabix/bgzip, Python bindings, mpileup, GUI, perf beyond the gate,
any samtools subcommand not listed.

## How verification works
1. **Reference setup**: Docker image (Linux) with one pinned samtools release (record exact version +
   image digest). It generates expected outputs for every test case. Expected outputs are produced **only**
   by samtools — never hand-edited. They are saved (or fetched by checksum) so the Windows VM compares
   against them without needing samtools.
2. **Test data tiers**:
   - *small* (committed, ≲20 MB): samtools/htslib test files, hts-specs conformance files, hand-made edge
     cases (huge CIGARs, odd tags, unmapped reads, empty files, headers only). Used on every change.
   - *large* (fetched by script, sha256-checked, cached, never committed): slices of GIAB HG002 (short +
     long reads), 1000 Genomes CRAM, one >4 GB file. Used before merge.
3. **Checks per case**:
   - Records: compare decoded records as SAM text. Since 2026-12-11 BGZF outputs are also compared
     byte for byte whenever their decoded content is identical (samx writes htslib's block layout and
     compressor; CRAM is still compared decoded).
   - Text outputs (flagstat, idxstats, depth…): byte-identical.
   - Indexes: query many random regions, compare reads returned.
   - Cross-reading: real samtools reads samx output; samx reads samtools output.
4. **Fuzz/property**: cargo-fuzz on parsers; proptest round-trips. Every crash/mismatch found → permanent test.
5. **Windows specifics**: paths with spaces/backslashes, binary-mode stdout in pipes, CRLF, long paths, >4 GB files.
6. **End-to-end**: a small pipeline (sort → markdup → index → depth) with samx swapped in; results must match.
   Done as `verify win-extra` checks `e2e-markdup-pipe` and `e2e-markdup-files` (Linux and Windows).
7. **Perf**: hyperfine vs samtools on the benchmark set.

### Gates — a subcommand is done only when
- 100% of cases match, except entries in `KNOWN_DIFFERENCES.md` that Ravi approved (with reason).
- Every in-scope flag is covered by ≥1 case.
- Cross-reading passes both ways.
- Fuzzing ≥30 min per new parser path with no crash (local).
- `verify` green on Linux (helium) + Windows (the VM on helium). See "Where things run".
- Wall time ≤1× samtools on every benchmark, at the same thread count; the aim is several times
  faster (Ravi, 2026-12-05; was ≤2×).

### Scoreboard
`verify` writes `metrics/scoreboard.json` (+ a short markdown summary) per subcommand: cases pass/total,
flags covered/total, cross-read status, fuzz minutes, platforms green, perf ratio. This is what the agent
optimises against and what Ravi reads. Harness output must be compact (counts + first few mismatches) so
iterations stay cheap in tokens.

## Where things run (Ravi, Dec 4 2026 — replaces the original CI plan)
- **The Mac only edits code and runs git.** No cargo, Docker or test runs there.
  Rust on the Mac is Homebrew's keg-only rustup: put `/opt/homebrew/opt/rustup/bin` on PATH (for
  rust-analyzer/editing only); don't reinstall it.
- **Everything else runs on helium** (`ssh helium`, Ubuntu 22.04, x86_64, 48 threads, 251 GB RAM):
  cargo builds and tests, the samtools reference image, the large test data, fuzzing, benchmarks, and
  the Windows VM. Working copy `/data/shared/samx`, synced from the Mac with rsync by `scripts/hx`:
  `scripts/hx 'cargo build -q && uv run verify run view'`.
- **helium's root disk and home folder are full: write nothing there.** Toolchains and caches live in
  `/data/shared/samx-env` (`RUSTUP_HOME`, `CARGO_HOME`, `CARGO_TARGET_DIR`, uv cache/Python/venv, TMPDIR,
  rootless Docker data); source `/data/shared/samx-env/env.sh`.
- **Docker on helium is rootless Docker as ravi** (`/data/shared/samx-env/start-dockerd.sh`, tmux session
  `samx-dockerd`, socket `/run/user/1002/samx-docker.sock`), because the system daemon stores data on the
  full root disk. Linger is on for ravi (Ravi, 2026-12-08), so it survives logouts. Docker Hub is pulled through `mirror.gcr.io` (helium's DNS returns only IPv6 for
  auth.docker.io and there is no IPv6 route).
- **Windows VM**: dockur/windows (Windows 11 Enterprise evaluation, downloaded from Microsoft — Ravi
  approved), 8 cores, 16 GB RAM (set `RAM_SIZE: "72G"` in compose.yml for a full gate run, then back: mpileup `large-seq-E` needs ~62 GB, as in samtools), 96 GB disk, under `/data/shared/samx-win`. qemu starts allowed on all CPUs, bench CPUs 40-47 included: after every VM start, pin it off them with `taskset -acp 0-15,24-39 <qemu pid>` (the pin is lost on restart). OpenSSH on helium's
  `localhost:2223` (SSH shell cmd.exe), Rust MSVC, uv and Git for Windows (default install: its `sh`
  runs reheader `-c` in the tests) installed by `oem/setup.ps1`, which also sets
  the UTF-8 code page and UTC (an 8 h clock skew made cargo skip rebuilding synced files). Driven
  from helium with `uv run verify remote win run` in a checkout that has `.git`; from the Mac via
  `scripts/hx`. Files on `/data/shared` inherit ACLs that rootless Docker cannot map: the VM's
  `storage/` has none, dnsmasq gets its upstream from `DNSMASQ_OPTS`, and the SSH key is mode 600
  without ACL.
- **Windows beyond the suites**: `uv run verify remote win large-check` (the large tier's
  `check = "stdout"` benches vs samtools' md5 in `metrics/perf-baseline.json`) and `uv run verify
  remote win win-extra` (pipes, >4 GB BAM, long paths; expectations from `verify win-extra --expect`
  on helium). Both need the large tier in `C:\large` on the VM (copy `/data/shared/samx-data/large`
  without `*.done` files: `tar -cf - --exclude='*.done' . | ssh ... 'tar -xf - -C C:/large'`, ~3 min).
  Run them from a helium checkout with `.git` and copy `metrics/results/windows-*.json` back before the
  next sync (the sync deletes files the Mac doesn't have).
- **GitHub Actions: manual dispatch only.** `windows-smoke.yml` (one-off, 2026-12-05) and `release.yml`
  (cargo-dist, from `dist-workspace.toml`; regenerate with `dist generate` on helium) have no push,
  tag or pull-request triggers, so pushes use no Actions minutes. Running either bills minutes and
  needs Ravi's OK; a real release tag (not `dry-run`) also creates a GitHub Release.
- macOS testing runs on the Mac (Ravi, 2026-12-12: "Yes, test on the Mac"; otherwise the Mac still
  only edits and runs git). Rust is Homebrew's rustup (`PATH=/opt/homebrew/opt/rustup/bin:$PATH`;
  target `x86_64-apple-darwin` added). arm64: `cargo build -p samx`, then
  `SAMX_BIN=$PWD/target/debug/samx uv run verify run` (results `metrics/results/macos.json`); Intel:
  `cargo build --release -p samx --target x86_64-apple-darwin`, run under Rosetta with
  `--platform macos-x86_64`. mpileup `large-seq-E` needs ~62 GB (the Mac has 48 GB): run mpileup
  with `--match '^(?!large-seq-E$)' --no-write`. No cross-read (no Docker on the Mac).
- `THIRD_PARTY_LICENSES.md` (shipped in release archives via `dist-workspace.toml` `include`) is
  generated by `python3 scripts/third_party_notices.py` on helium; rerun it after any Cargo.lock change
  (`--check` exits 1 when it is stale). Upstream texts live in `licenses/`.

## Tooling
- gh is logged in as ravishar313 (on the Mac).
- **uv**: use it for the Python side — the verification harness (`uv run verify …`, same command on Linux
  and Windows), and later the PyO3/maturin bindings and their tests. Not needed for the Rust CLI itself.
  Later distribution idea (needs Ravi's OK): ship the CLI as a PyPI wheel like ruff does, so
  `uv tool install samx` / `uvx samx` works on Windows.
- Release tooling later: cargo-dist.
- License: MIT OR Apache-2.0 (Rust norm); noodles is MIT (compatible).

## How to run autonomously (fast, cheap, in scope)
Files in the repo that hold state (so any session can resume):
- `SCOPE.md` — the ordered list + non-goals above. Re-read at the start of every subcommand.
- `PROGRESS.md` — current step, next step, decisions, open questions for Ravi.
- `BACKLOG.md` — everything out of scope that came up.
- `KNOWN_DIFFERENCES.md` — deliberate divergences from samtools (Ravi-approved only).
- `metrics/scoreboard.json` — generated, never hand-edited.

Loop per subcommand (lead = the main samx chat; follow `orchestrate-work`, max 4 concurrent workers):
1. **Spec** — a cheap read-only subagent (evidence-explorer / Explore, sonnet or haiku) reads samtools'
   source + man page for the subcommand and returns the flag list and exact behaviours → test cases.
2. **Expected outputs** — lead runs the reference Docker image to generate them.
3. **Build** — one `scoped-worker` (sonnet) owns that subcommand's module only; it iterates against
   `verify` until the small tier is green. Shared core crate changes are owned by the lead.
4. **Large tier + fuzz + perf** locally.
5. **Independent review** for format/core code (change-reviewer, or Codex) — give it the code, not conclusions.
6. **Gate check → merge → update PROGRESS + scoreboard → one short update to Ravi** → next subcommand.

Parallelism: once the core is stable, independent subcommands (e.g. `index` + `faidx` + `flagstat`) can run
in parallel workers with distinct file ownership. Opus only for architecture and hard bugs; sonnet/haiku for
mechanical work. No idle polling.

Keep checks fast (Ravi, 2026-12-05: "stop going around in useless loops of testing tests"):
- `scripts/affected.sh [BASE]` (Mac, git only) prints the suites and benches a diff can affect. While
  iterating, run only those; the full set runs once, at merge into `view` and before a PR to main.
- `verify run` runs a suite's cases 16 at a time (`SAMX_JOBS`); a whole suite takes seconds.
- `verify perf` times only samx: samtools' time and stdout md5 per bench are cached in
  `metrics/perf-baseline.json` (samtools is pinned). `--refresh-baseline` only when a bench's input or
  the machine changes, and once before a PR to main. Refresh only on a quiet machine:
  other users' jobs on CPUs 40-47 slow samtools' cached times and flatter samx (2026-12-12: the
  morning refresh ran under someone else's night jobs; the multi-threaded entries that rose were
  re-timed at night). Check `uptime` and the CPUs 40-47 load first.
- helium CPUs 40-47 are for benches only (`SAMX_PERF_CPUS`), one bench at a time machine-wide (`verify perf`
  holds `/data/shared/samx-env/perf.lock` per bench); `env.sh` keeps every shell, build, test
  and fuzz run on 0-15 and 24-39 (16-23 share physical cores with 40-47). Fuzz uses at most 4 cores per session (`scripts/fuzz.sh`, `JOBS`, shared by the named targets; it refuses to run without target names). Builds share
  one sccache (`RUSTC_WRAPPER` in `env.sh`).
- Fuzz runs alongside other work, not after it. One clean 30-minute run per new parser is the gate;
  don't repeat it unless that parser's code changed. Don't re-run a green suite or bench on unchanged
  code, and don't give subagents their own fuzz or bench runs.

Stop and ask Ravi when: a subcommand plateaus (no scoreboard gain over ~3 iterations), the core design must
change, anything needs publishing or an external message, or the scope would change.

## First steps for the new chat
(Done Dec 4 2026; see PROGRESS.md.)
1. Read this file. Check `gh repo view ravishar313/samx` doesn't exist, then create it private.
2. Scaffold: cargo workspace (`samx-core`, `samx` CLI, uv harness), SCOPE/PROGRESS/BACKLOG/
   KNOWN_DIFFERENCES files, license. No Actions workflows (see "Where things run").
3. Reference Docker image with pinned samtools on helium; small test tier; `verify` + scoreboard working
   end to end on a trivial command (e.g. `view` of a tiny SAM) on Linux (helium) **and** the Windows VM.
4. Then `samx view` per the loop above.
