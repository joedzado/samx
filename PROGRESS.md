# Progress

Times are IST.

## Current step (2026-12-05 17:25)
All scope items 2-6 are on branch `view` (scaffold PR 1 merged). The four scope 5-6 side branches
(`claude/flagstat-idxstats-dc5b57`, `claude/depth-coverage-7ea9f6`, `claude/merge-8406cf`,
`claude/fixmate-markdup-dadaeb`) were merged into `view` on Ravi's word (174cad1). Linux:
**2194/2194 cases pass across 19 suites**, every in-scope flag covered: view 207 (43/43 flags),
view_core 209, view_expr 154, view_review 56, index 102 (11/11), index_xread 5, faidx 224 (22/22),
sort 158 (19/19), sort_xread 9, flagstat 199 (7/7), idxstats 189 (6/6), depth 154 (26/26),
coverage 114 (34/34), merge 212 (28/28), merge_xread 14, fixmate 77 (17/17), fixmate_xread 6,
markdup 94 (34/34), markdup_xread 11. Cross-read passes on every suite that writes BAM.

Gate status:
- Conformance (Linux): green. **Windows: deferred** (not passed): the helium VM needs kvm access,
  which waits on helium's admin. Smoke check (Ravi approved): GitHub Actions `windows-smoke`
  (manual dispatch only) passed 925/925 on windows-latest/MSVC (run 47414358632), before scope 5-6.
- Fuzz (>=30 min per parser target, no crash; `metrics/fuzz.json`): view 216 min (parse_region 30,
  view_expr 60, read_alignment 150 incl. reruns, cram_raw 60), faidx 30, index_build 60,
  sort_records 30, stats 30 (flagstat/idxstats), depth_records 65, sam_records 30, coverage_records 30,
  merge_records 30, fixmate_records 91.5, markdup_records 30. Crashes found along the way are fixed and kept as
  regressions (`fuzz/regressions/`).
- Perf (<=1x samtools on every bench at the same thread count, Ravi 2026-12-05; benches with
  `check = "stdout"` must also be md5-identical): `metrics/perf.json`. Single-thread worst ratios:
  **view 0.97, index 0.95, sort 0.96** (all below 1x). With the default threads (no `-@`) samx is
  0.2-0.5x samtools on the large view/index/sort benches.
  Scope 5-6, single-threaded (`-@ 0`; coverage, which has no `-@`, pinned to one CPU): merge 0.81,
  fixmate 0.89, markdup 0.83, depth BAM/SAM <=0.98, coverage BAM/SAM <=0.82, flagstat/idxstats BAM
  <=0.96. With default threads: merge 0.25x, fixmate 0.19x, markdup 0.18-0.24x on the large benches.
  **Gate misses (single-threaded):** flagstat SAM 1.44x / CRAM 1.55x, idxstats SAM 1.42x / CRAM
  1.23x, depth CRAM 1.16-1.18x, coverage CRAM 1.78x (2M) / 2.35x (NA12878 region). Being fixed on
  the flagstat-idxstats and depth-coverage side branches (flagstat/idxstats need a core-only CRAM
  decode mode, approved as noodles patch 23).
- Not implemented in view (exit 1 "not implemented yet"): `-B`, `-z`, `-P`; CRAM output (non-goal).
  Not implemented: `index` for CRAM (`.crai` writing), `faidx --fastq`/`fqidx`; faidx ignores `-@`.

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
Close the scope 5-6 gate misses (side branches), merge them, full suite + perf rerun, then PR
`view` -> main once Ravi approves. In parallel: full parity (SCOPE.md item 7), wave A first, one
side branch per group of commands. Windows stays deferred.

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
