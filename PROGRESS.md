# Progress

Times are IST.

## Current step
Scope item 1: scaffold, CI, reference harness, scoreboard.

## Next step
Scope item 2: `samx view`. Spec in `docs/spec/view.md`.
Known first work items (found by the scaffold harness):
- Header passthrough: samx re-serialises the header via noodles, which reorders tags
  (e.g. `@RG PU:.. ID:..` becomes `ID` first). samtools keeps the original text. Core must keep
  raw header text and insert `@PG` textually. (Seen on `samtools/test_input_1_a.bam`.)
- CRAM decode: htslib regenerates `MD`/`NM` when the CRAM didn't store them
  (`htslib/ce#5b_java.cram`); noodles doesn't.

## Decisions
- 2026-12-04: noodles 0.121 (MIT) used directly. `noodles-util` is not used: its latest release (0.90)
  pins older noodles crates, so samx-core does format detection itself.
- 2026-12-04: Reference = samtools 1.25 built from the release tarball (sha256-pinned) on
  `debian:bookworm-slim` pinned by digest. Expected outputs committed under `tests/expected/`.
- 2026-12-04: Harness is stdlib-only Python run with `uv run verify`. Same command on every OS.
- 2026-12-04: Small test tier = samtools 1.25 `test/dat` and htslib 1.25 `test/*` alignment/FASTA
  files (MIT/Expat, licenses copied alongside).

## Open questions for Ravi
- Approve KNOWN_DIFFERENCES #1 (`@PG` says samx, not samtools)?
