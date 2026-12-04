# Progress

Times are IST.

## Current step (2026-12-05 00:40)
Scope item 2: `samx view`, branch `view` (on top of `scaffold`, PR 1). Linux: **570/570 cases pass**
(view 207 with 43/43 in-scope flags, view_expr 154, view_core 209; samtools reads samx's BAM output in
cross-read). Waiting on: Windows VM (blocked, see open questions), the large tier
(`scripts/fetch-large.sh` running on helium, tmux `samx-fetch`), the 30-min-per-target fuzz gate, an
independent review, then the ≤2x perf gate on large data.

Status of the view gate:
- Conformance (Linux): green. **Windows: deferred** (not passed): the helium VM needs kvm access,
  which waits on helium's admin. Smoke check (Ravi approved, 2026-12-05): GitHub Actions
  `windows-smoke` (manual dispatch only) passed 925/925 cases on windows-latest/MSVC
  (run 47414358632, 2m25s). Earlier runs found two real Windows bugs, both fixed: `aux.sam` is a
  reserved device name (checkout failed; `verify run` now rejects non-portable test paths), and a
  stale `Cargo.lock` (`scripts/hx` now syncs it back). Total ~6.5 runner minutes over 4 runs.
- Fuzz: `read_alignment`, `parse_region`, `view_expr` targets. First 30-min run found 8
  `parse_region` overflows (fixed in aa95fe3, kept as regressions). Re-run pending.
- Perf: small bench 4.0 ms vs samtools 7 ms (after fixing quadratic `@PG` insertion). Large-tier
  benches pending the download.
- Not implemented in view (exit 1 "not implemented yet"): `-B`, `-z`, `-P`; CRAM output (backlog).

## Next step
After the view gate: scope item 3, `index` / `faidx`.

## Where things run (summary; details in HANDOFF.md)
- Mac: edit + git only. helium: everything else, in `/data/shared/samx` via `scripts/hx`.
- helium env: `/data/shared/samx-env` (rustup, cargo, target, uv, tmp, rootless Docker data, `env.sh`,
  `start-dockerd.sh`). Root disk and home are full: write nothing there.
- Rootless dockerd: tmux session `samx-dockerd` on helium; restart with
  `/data/shared/samx-env/start-dockerd.sh` (e.g. after a reboot). Registry mirror `mirror.gcr.io`.
- Reference image on helium: `samx-reference:1.25` = `sha256:4f4cc524c43e…` (amd64).
- Windows VM: `/data/shared/samx-win` (`compose.yml`, `oem/setup.ps1`, password in `.env`, mode 600).
  Start with `cd /data/shared/samx-win && docker compose up -d` (with env.sh sourced). First boot
  downloads the Windows 11 Enterprise evaluation ISO and installs OpenSSH, VS Build Tools, Rust, uv.
  SSH from helium: `ssh -p 2222 -i /data/shared/samx-env/ssh/id_ed25519 samx@localhost`.
- No GitHub Actions workflows (removed from PR 1 before merge; one run was cancelled).

## Decisions
- 2026-12-04: noodles 0.121 (MIT) used directly. `noodles-util` is not used: its latest release (0.90)
  pins older noodles crates, so samx-core does format detection itself.
- 2026-12-04: Reference = samtools 1.25 built from the release tarball (sha256-pinned) on
  `debian:bookworm-slim` pinned by digest. Expected outputs committed under `tests/expected/`; they
  reproduce byte-for-byte on arm64 (first generated on the Mac) and amd64 (helium).
- 2026-12-04: Harness is stdlib-only Python run with `uv run verify`. Same command on Linux and Windows.
- 2026-12-04: Small test tier = samtools 1.25 `test/dat` and htslib 1.25 `test/*` alignment/FASTA
  files (MIT/Expat, licenses copied alongside).
- 2026-12-05: Vendored, patched noodles-sam / noodles-bam / noodles-cram (`vendor/*/SAMX_PATCH.md`)
  where noodles is stricter than htslib or panics: any even-length hex, any 2-byte tag, aux types
  `a/c/C/I`, CIGAR `B`, missing CRAM qualities, RR-aware CRAM reference fetch, no panics on bad
  slices. Each is an upstream candidate (contacting upstream needs Ravi's OK).
- 2026-12-05: Header text is passed through byte-for-byte; `@PG` insertion and chain-end rules
  mirror htslib `sam_hdr_add_pg`/`sam_hdr_link_pg`. The harness masks the tool-added `@PG` except
  its `PP`, so the number of added lines and their chaining are still compared.
- 2026-12-05: Large tier = GIAB HG002 GRCh38 300x chr20 BAM (11.3 GB), 1000G NA12878 high-coverage
  CRAM (14.7 GB) + GRCh38_full_analysis_set_plus_decoy_hla reference, sha256-pinned in
  `tests/data/large.lock`; stored in `/data/shared/samx-data/large` on helium, not in git.
- 2026-12-05 (Ravi, relayed by the lead session): Windows gate deferred, not passed, until the
  helium sudo password is reset; then run the full gate on helium for everything merged so far.
  Meanwhile Linux parity work continues, plus ONE manual `workflow_dispatch` Windows smoke run on
  Actions (~30 billed minutes). `metrics/gates.json` marks Windows deferred on the scoreboard.
- 2026-12-04 (Ravi): Mac edits and runs git only; builds/tests/reference/fuzz/bench/Windows VM on helium;
  no Actions until the release pipeline. macOS untested until then.

## Open questions for Ravi
- Approve KNOWN_DIFFERENCES #1 (`@PG` says samx, not samtools)?
- May samx offer the noodles patches upstream (each `vendor/*/SAMX_PATCH.md` entry)?
