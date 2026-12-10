# Progress

Times are IST.

## Current step (2026-12-10)
PR #2 (scope 2-6) merged into main on 2026-12-06. Branch `view` since then has wave A
(stats/flags/head/quickcheck, mpileup/bedcov, fastq/fasta/collate/cat/split, CRAM writing +
`.crai`, CRAM 1.0-2.1 input for cat), calmd/reheader/addreplacerg + view `-B`/`-z`/`-P`,
consensus/reference/depad, tview, import/reset/dict/fqidx/checksum/samples/cram-size (with the
shared raw SAM parser and FASTQ/FASTA input and output), phase/targetcut and
ampliconclip/ampliconstats, and the parity-gap round of 2026-12-09 (below). Linux: **8443/8443
cases pass across 80 suites**, every in-scope flag covered, cross-read passes on every suite that
writes SAM/BAM/CRAM. fmt, clippy and cargo test clean.

Parity-gap round (2026-12-09, merged into `view`): htslib's `sam_parse1` rules (names, `NM:i:abc`,
CIGAR-vs-SEQ), BAM `l_text` kept with NUL padding, partial `@SQ`, SAM `d` aux values, `-0` integer
aux types, CRAM `decode_md=0` and `-T` .fai lengths (`sanitise_SQ_lines`) in every command that
reads CRAM, `reference=` for idxstats/flagstat/stats, htslib index-load messages in mpileup/bedcov,
bedcov negative BED ends, empty stdin for view, collate/split UMI regex errors, head single-threaded
on small inputs, CRAM 4.0 fixtures and suites (htslib 1.25 can't read its own 4.0 output; samx
matches). The mpileup default-threads gap did not reproduce (0.56x).

Gate status:
- Conformance (Linux): green. **Windows: deferred** (not passed): the helium VM needs kvm access,
  which waits on helium's admin. The one Actions smoke run (925/925, run 47414358632) predates
  scope 5-6 and does not count.
- Fuzz (>=30 min per parser target, no crash; `metrics/fuzz.json`): met for every target, refuzzed
  after the gap round (2026-12-09). It found one bug, `NM:i:-0` typed `C` instead of htslib's `c`
  (fixed, regressions in `fuzz/regressions/sam_fast` and `stats_records`).
- Perf (<=1x samtools on every bench at the same thread count, single-threaded): all 305 benches in
  40 commands pass after the gap round (worst 0.987x, consensus 2m-bam-simple). Benches run on CPUs
  40-47; builds and fuzz stay off their hyperthread siblings 16-23. With default threads samx is
  0.2-0.6x samtools on the large benches.
- Where samtools crashes or hangs, samx exits 1 with a clear error (Ravi, 2026-12-06;
  KNOWN_DIFFERENCES #2). Those inputs are not in the suites. Where samtools writes garbage
  or a file it can't read back, samx writes valid output (Ravi, 2026-12-08; #3). Hand-built CRAM 4.0
  files without length fields fail at open (#5, lead's call at Ravi's request, 2026-12-09).
- Minor gaps left (stderr only or no fixture possible; shared notes `lead-parity-gaps.md`): mpileup
  on SAM without `@SQ` lacks htslib's `[E::sam_parse1]`/`[W::sam_read1_sam]` lines; unknown-name
  warning wording and count; no `[W::sanitise_SQ_lines]` in head; missing-reference error lines;
  CRAM input with a `d` tag; a byte >= 0x80 mid-value followed by more text in an aux value.

Parity: **all 40 of samtools 1.25's commands done** (excluding help/version): view index faidx
sort flagstat idxstats depth coverage merge fixmate markdup mpileup bedcov stats flags head
quickcheck fastq fasta collate cat split calmd reheader addreplacerg consensus reference depad
tview import reset dict fqidx checksum samples cram-size phase targetcut ampliconclip
ampliconstats (plus the `bam2fq` alias, CRAM writing and `.crai`), on Linux. tview's
terminal-mode differences approved (KNOWN_DIFFERENCES #4). Next: the minor gaps above if wanted,
Windows (waits on helium's kvm access), then a PR `view` -> main when Ravi approves.

Faster checks (Ravi, 2026-12-05; HANDOFF.md "Keep checks fast"): parallel case runner, cached
samtools bench times (`metrics/perf-baseline.json`), bench CPUs 40-47 reserved on helium, fuzz capped
at 4 cores per session, shared sccache, `scripts/affected.sh`. A full 19-suite run with cross-read
now takes about 7 s.

Perf work on `view` since 04:20 (all output-identical; parity scripts compare `-@0`, `-@3` and the
default on the large files):
- CRAM records go straight to raw BAM bytes and SAM text (no noodles `RecordBuf`), containers decode
  on worker threads when threads are on, slices are consumed record by record (fewer cache misses),
  tag/feature lists are sized from the previous slice, rANS/name/integer decoding fast paths
  (`vendor/noodles-cram/SAMX_PATCH.md` 7-21), libdeflate for CRAM gzip blocks, a one-pass `.crai`
  parser, glibc malloc tuned for many small allocations.
- CRAM without `-T` finds the reference like htslib (`REF_CACHE`, `REF_PATH`, local `@SQ UR:`).
- BGZF: an htslib-style read-ahead thread feeds the inflate workers (index and sort use it); BAM
  and BGZF SAM region queries inflate on worker threads; BAM records are copied out of the
  current block in one step.
- index parses BAM records in place; sort reads its input with read-ahead.
- Default threads: without `-@`, every command uses `min(4, cores)` threads in total.
- With threads, BGZF output bytes can differ from single-threaded samtools' block layout only where
  samtools' own `-@` output differs too; decoded content is always identical.

Found by the large tier (2026-12-05): samx added `MD:Z:0 NM:i:0` to unmapped reads placed at
their mate when decoding CRAM; htslib generates MD/NM only for mapped reads. Fixed, with a small
regression case.

Sort review (independent reviewer, then the sort worker): every correctness finding was probed
against samtools; 8 confirmed and fixed with 20 samtools-generated cases (template-coordinate tid
overflow, POS -2 in merges, SAM.gz threaded index amend, `-o '-##idx##'`, index push errors,
B-array size wrap, corrupt CG aux, 255-byte names), plus a bounded writer channel.

## Next step
Merge import-dict (import reset dict fqidx checksum samples cram-size, and the shared SAM parser
that should bring view SAM input under 1x). Then wave B (ampliconclip, ampliconstats) and wave C
(phase, targetcut, tview), at most 4 sessions at once. A PR `view` -> main when Ravi approves.
Windows stays deferred.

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
- 2026-12-06 (Ravi): where samtools crashes or hangs, samx exits with a clean error
  (KNOWN_DIFFERENCES #2).
- 2026-12-05 (Ravi): checks must be fast: run only affected suites/benches while iterating, the
  full set once per merge; samtools bench times cached; bench CPUs reserved; fuzz 4 cores/session.
- 2026-12-05 (Ravi): full samtools 1.25 parity, tview included (SCOPE.md item 7, waves A-C).
  Output identity as in SCOPE.md: text byte for byte; BAM/BGZF/CRAM decode-identical and
  cross-readable; internals free to differ wherever faster. samtools quirks stay (they are the spec).
- 2026-12-05 (Ravi): without `-@`, samx uses a few threads (`min(4, cores)` in total); `-@ N` as in
  samtools. Default threads may change speed and CPU use only: output, index offsets, `-m` memory
  and temp files stay as single-threaded samtools (`samx_core::threads`).
- 2026-12-05 (Ravi): speed gate is now ≤1× samtools on every benchmark at the same thread count
  (was ≤2×); the aim is several times faster. SCOPE.md, HANDOFF.md and `verify perf` updated.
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
