# Progress

Times are IST.

## Current step (2026-12-05 04:20)
Scope items 2-4 (`view`, `index`, `faidx`, `sort`) on branch `view`; scaffold PR 1 merged. Linux:
**1121/1121 cases pass** (view 207 with 43/43 in-scope flags, view_core 209, view_expr 154,
view_review 53, index 102 with 11/11 flags, index_xread 5, faidx 224 with 22/22 flags, sort 158
with 19/19 flags, sort_xread 9). Cross-read passes on every suite that writes BAM (samtools decodes
samx's output identically; index_xread and sort_xread cover samtools<->samx both ways).

Gate status:
- Conformance (Linux): green. **Windows: deferred** (not passed): the helium VM needs kvm access,
  which waits on helium's admin. Smoke check (Ravi approved): GitHub Actions `windows-smoke`
  (manual dispatch only) passed 925/925 on windows-latest/MSVC (run 47414358632).
- Fuzz (>=30 min per parser target, no crash; `metrics/fuzz.json`): parse_region 30, view_expr 30,
  read_alignment 90 (+30 running for minimal CRAM decoding), faidx 30, index_build 30,
  sort_records 30. Earlier runs found 8 parse_region overflows, a CRAM allocation blow-up and a
  sort MC-clip overflow, all fixed and kept as regressions.
- Perf (<=1x samtools on every bench, Ravi 2026-12-05; benches with `check = "stdout"` must also be md5-identical): see
  `metrics/perf.json`.
- Not implemented in view (exit 1 "not implemented yet"): `-B`, `-z`, `-P`; CRAM output (non-goal).
  Not implemented: `index` for CRAM (`.crai` writing), `faidx --fastq`/`fqidx`; faidx ignores `-@`.

CRAM `view -c` (Ravi: "Optimise the decoder"): samx now decodes only the fields counting needs,
like htslib's `CRAM_OPT_REQUIRED_FIELDS` (noodles-cram patch 8; enabled under the same option rules
as samtools' `count_rf`). NA12878 chr20 1 Mb region count 6.0x -> 1.63x samtools (0.189 s vs
0.116 s); chr20_2M whole-file count 1.36x; fixed costs now equal samtools'. 28 count combinations
on the large CRAMs match samtools; 27 small-tier cases cover CRAM 3.0/3.1/archive/fast/embedded/
no-ref layouts.

Known gap found on the way: without `-T`, htslib finds the reference through `REF_CACHE`/`REF_PATH`
(by M5) or a local `@SQ UR:` path; samx only uses `-T`, so full CRAM decodes without `-T` fail
where samtools succeeds when the header's `UR` names a local FASTA.

Found by the large tier (2026-12-05): samx added `MD:Z:0 NM:i:0` to unmapped reads placed at
their mate when decoding CRAM; htslib generates MD/NM only for mapped reads. Fixed, with a small
regression case.

Other perf work: BAM/SAM.gz input goes through samx's htslib-semantics libdeflate BGZF reader
(also gives `view -@` threaded inflate); rANS Nx16 symbol lookup tables in the vendored
noodles-cram (CRAM 3.1 decode 11.3 s -> 6.4 s on 2.3M reads; samtools 4.05 s); faster MD/NM
generation.

Sort review (independent reviewer, then the sort worker): every correctness finding was probed
against samtools; 8 confirmed and fixed with 20 samtools-generated cases (template-coordinate tid
overflow, POS -2 in merges, SAM.gz threaded index amend, `-o '-##idx##'`, index push errors,
B-array size wrap, corrupt CG aux, 255-byte names), plus a bounded writer channel.

## Next step
PR `view` -> main (view, index, faidx, sort); then scope item 5 (flagstat, idxstats, depth,
coverage).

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
