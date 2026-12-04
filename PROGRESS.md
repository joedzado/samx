# Progress

Times are IST.

## Current step
Scope item 1: scaffold. Done on Linux; waiting on the Windows VM (blocked: see open questions).
PR: https://github.com/ravishar313/samx/pull/1 (not merged until Windows passes too).

## Next step
Scope item 2: `samx view`. Spec in `docs/spec/view.md`.
Known first work items (found by the scaffold harness):
- Header passthrough: samx re-serialises the header via noodles, which reorders tags
  (e.g. `@RG PU:.. ID:..` becomes `ID` first). samtools keeps the original text. Core must keep
  raw header text and insert `@PG` textually like htslib `sam_hdr_add_pg`. (Seen on `samtools/test_input_1_a.bam`.)
- CRAM decode: htslib regenerates `MD`/`NM` when the CRAM didn't store them
  (`htslib/ce#5b_java.cram`); noodles doesn't.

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
- 2026-12-04 (Ravi): Mac edits and runs git only; builds/tests/reference/fuzz/bench/Windows VM on helium;
  no Actions until the release pipeline. macOS untested until then.

## Open questions for Ravi
- **Blocking the Windows VM**: ravi is not in the `kvm` group on helium (`id` shows no kvm/docker;
  `/etc/group` unchanged since Nov 12). Needs `sudo usermod -aG kvm ravi`. The `docker` group isn't
  needed: samx uses rootless Docker so nothing lands on the full root disk.
- Approve KNOWN_DIFFERENCES #1 (`@PG` says samx, not samtools)?
