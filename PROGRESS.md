# Progress

Times are IST.

## Current state (2026-12-14)
samx 0.1.0 release preparation is complete on local `view` (nothing pushed; local `main` = `origin/main` = `df4cb6cb`; repo remains private and nothing is published). All 40 samtools 1.25 commands pass **8,768/8,768** cases on Linux (with `--cross-read` + BGZF raw bytes) and Windows 11 VM, and 8,767/8,768 on macOS arm64 & Intel x86_64 (excluding `mpileup/large-seq-E` which exceeds 48 GB RAM). All 305 perf benchmarks are `<= 0.995x` samtools at matched threads (median `0.36x` at default threads). Peak-RSS benchmarking (`uv run verify mem`) is wired into the scoreboard (medians `0.957x` 1t, `1.179x` default 4t across all 305 benches). All 5 new fuzz targets (`reset`, `dict`, `samples`, `fqidx`, `indexed_query`) completed 30.0 min clean (`0` crashes). Multi-channel packaging templates and the launch-day playbook live in `packaging/`, `scripts/publish-homebrew-tap.sh`, and `docs/RELEASE_PLAN.md`.

## Recent rounds
Pre-release hardening, memory benchmark, fuzzing & multi-channel packaging (2026-12-14, local `view` only — not pushed):
- **Parity & drop-in CLI**: wired `RecordWriter::open` (`--reference`, `--output-fmt-option`) and `.crai` `--write-index` in `calmd`, `addreplacerg`, `depad`, `reset`, and `import` (+28 CRAM cases, `8740 -> 8768`); fixed `[E::cram_encode_aux]` prefix. Added `argv[0]` dispatch (`samtools` / `samtools.exe` prints `samtools 1.25` + `Using samx 0.1.0 (htslib 1.25 compatible)` and `--version-only` prints `1.25+htslib-1.25`), `help <subcommand>`, Unix `SIGPIPE` `SIG_DFL`, `BrokenPipe`-safe stdout writes, and `crates/samx/tests/cli_compat.rs`.
- **Safety & concurrency**: bounded `reheader` BGZF DEFLATE (`take(isize+1)`) and CRAM gzip (`libdeflate_gzip_compress_bound`), checked `.fai` pre-allocations (`cram_ref.rs`), validated & shrank >8 MiB `Baq::glocal` DP buffers (`pileup/baq.rs`), expanded portable `TIOCGWINSZ` (`coverage/mod.rs`), fixed worker-panic silent truncation (`pileup/input.rs`, `depth/input.rs`, `targetcut/mod.rs`) and deadlocks/write-error exit (`consensus/mod.rs`, `cram_write/mod.rs`).
- **Peak-RSS benchmark & memory/speed fixes**: added `uv run verify mem` (`harness/samx_harness/mem.py`, Perl `wait4` `ru_maxrss` inside `samx-reference:1.25`) + scoreboard columns (`metrics/mem.json`, `metrics/mem-baseline.json`). Fixed major RSS outliers: `view` BAM->CRAM streaming MD5 (`1285.5 MiB -> 206.2 MiB`), `dict` GRCh38 streaming MD5 (`495.8 MiB -> 3.9 MiB`), `bedcov` `RecCache` cap (`136.1 MiB -> 36.4 MiB`), `collate` `MEM_BUDGET` (`432-601 MiB -> 156-312 MiB`), `consensus` shared `Arc<Vec<u8>>` ref (`174 MiB -> 72.4 MiB`). Speed wins: `import` multi-threaded BGZF (`0.983x -> 0.37x`), `mpileup` cached static read fields, `bedcov` skip unneeded CRAM `MD`/`NM`, `sort -n` inline `QueryNameKey`, `phase` `Bam` reuse, streamlined `consensus::simple_call`.
- **Fuzzing (5 new targets x 30 min clean)**: added `reset`, `dict`, `samples`, `fqidx`, `indexed_query` (plus `dict` unit tests). All 5 ran 30.0 min with 0 crashes; `indexed_query` uncovered and led to fixes for 3 real bugs: two upstream `noodles-csi` OOMs on untrusted `.csi` files (guarded in `crates/samx-core/src/region.rs`, 8 reproducers saved) and a `bgzf::Reader::fill_buf` slice-index panic when `seek_virtual` targets exact block end (`offset == block_length`) at EOF (fixed in `crates/samx-core/src/index/bgzf.rs`, 4 reproducers + unit test `seek_virtual_to_block_end_at_eof`).
- **Packaging, static Linux musl & public OSS files**: added `x86_64-unknown-linux-musl` + `mimalloc` (`crates/samx/src/main.rs`), fixed musl `sendfile` symbol (`cmd/cat/bam.rs:341`), and verified a stripped 11 MB static-pie binary in Docker (`debian:bookworm-slim` + `musl-tools`). Expanded `dist-workspace.toml` to 6 targets (`windows-msvc`, `apple-darwin` arm64/x64, `linux-gnu` x64/arm64, `linux-musl` x64) + shell/PowerShell/Homebrew formula generation (manual publish via `scripts/publish-homebrew-tap.sh`). Bumped MSRV to `1.91.0`, shrank source tarball `90 MB -> 19 MB` via `.gitattributes`, refreshed `THIRD_PARTY_LICENSES.md` (`--check` green), added `CHANGELOG.md`, `CONTRIBUTING.md`, `SECURITY.md`, `tests/data/small/LICENSE.samtools`, `.github/workflows/ci.yml` (`workflow_dispatch`-only while private), `packaging/{bioconda,conda-forge,winget}/`, and `docs/RELEASE_PLAN.md`.
- **Cross-platform verification**: Linux 8768/8768 (`--cross-read`), macOS arm64 & Intel x86_64 all updated suites + `cargo test`, Windows 11 VM all updated suites + `cargo test` (including `samtools.exe` `cli_compat`), VM shut down cleanly.
- **Downstream ecosystem verification (helium, `ln -s samx samtools`)**: 7-step `nf-core`-style DupMark+QC (`74.74s -> 18.47s`, `4.05x`), 7-rule `Snakemake 9.27.2` DAG (`70.68s -> 18.87s`, `3.75x`), `bwa mem` pipeline (`39.56s -> 30.59s`, `1.29x`), `minimap2` pipeline (`26.78s -> 21.14s`, `1.27x`); byte/record-identical interop verified with `pysam` (400,943 BAM + 392,923 indexed BAI/CSI/CRAI + FAI), `MultiQC v1.35`, `bcftools` (9,733 VCF sites), `bedtools` (`bamtobed` + `genomecov`), `deepTools` (`bamCoverage`), and `nf-core` `versions.yml`. Documented in `README.md` and `CHANGELOG.md`.
Optimization pass (SPEEDUP_PLAN.md, Ravi 2026-12-11), all four steps done; one PR `view` -> main,
awaiting Ravi's merge decision. At default threads, main -> now: mpileup with BAQ 48.0 s -> 16.7 s
(0.32x samtools), calmd -r 11.2 s -> 3.3 s (0.27x), consensus 13.5 s -> 5.9 s (0.36-0.42x),
consensus -m simple 5.7 s -> 4.4 s (0.72x). Gate: all 305 benches <= 1.0x at the same threads
(worst 0.999x), 233/233 output-checked benches identical; median 0.35x at default threads. Linux
8510/8510, Windows 8510/8510 + large-check 233/233 + win-extra 6/6, fuzz 4 x 15 min clean. The
samtools baseline was refreshed; see SPEEDUP_PLAN.md "Results" for why some same-thread ratios rose
although samx did not slow down.

macOS round (2026-12-12, Ravi "Yes, test on the Mac"): first macOS build and run, on this Mac. Apple
Silicon (debug) and Intel (release, Rosetta) each pass 8509 of 8510 cases against samtools' stored
outputs; mpileup `large-seq-E` was left out (samtools needs ~62 GB for it, the Mac has 48 GB). Found
and fixed: on macOS opening `/dev/stdin` shares the stream's position, where Linux opens a regular
file again from the start, so 17 cases that read stdin twice failed (bedcov `/dev/stdin` input,
depth `-f` and coverage `-b` lists naming it twice). `io::unix_dev` now gives Linux's behaviour on
macOS too (reopen by `fcntl(F_GETPATH)`), as it already did on Windows. Not run on macOS: the large
tier (36 GB, not copied) and the win-extra pipelines. Third-party license notices added
(`THIRD_PARTY_LICENSES.md`, in every release archive).

Decisions and version (2026-12-13, Ravi "I am okay with your recommendations, please go ahead"):
all 8 proposed KNOWN_DIFFERENCES entries approved and numbered 7-14 (no proposed entries remain);
markdup keeps reproducing samtools' filter= end-of-file quirk (the last rejected record is
processed); version 0.1.0. Kept as before: the repo stays private, noodles patches stay vendored
(not offered upstream), nothing is published. Release dry run on Actions (cargo-dist, tag
`dry-run`, no release or tag created): the first run built Linux and both Macs but the Windows checkout
failed on `fuzz/seeds/import/aux` (a reserved file name on Windows; renamed `aux-tags`); the second
run (b75ac3d8) passed on all four targets plus the shell/PowerShell installers. The Windows zip holds
samx.exe (12.7 MB), README, LICENSE-* and THIRD_PARTY_LICENSES.md. Note: the source tarball is 90 MB
(it includes tests/).

Input filter (2026-12-12/13, Ravi "Yes, fix head", then "fix in all commands"): `--input-fmt-option
filter=EXPR` now works in every command samtools applies it to (it was ignored by `view` and refused
by `head`, `flagstat`, `idxstats` and `stats`). The expression engine moved to `samx_core::filter`;
`RecordFilter` is applied by the readers (`AlignmentReader`, `IndexedReader`, `sort::Input`, the
pileup reader, `StatReader`), on every record an index iterator reads, as htslib's `sam_read1` /
`sam_itr_next` do; FASTA/FASTQ input is not filtered. Where samtools decodes only some CRAM fields
(flagstat, idxstats, depth, coverage) the filter sees the same stand-ins. `head` also takes the
`fastq_*` options (its own FASTA/FASTQ parser was replaced by samx-core's) and accepts
`required_fields` (samx decodes every field: KNOWN_DIFFERENCES). ~220 new cases, all from samtools.
8740 cases: 8740/8740 on Linux (cross-read) and Windows (VM at 72G for large-seq-E), 8739 on macOS
arm64 and x86_64.

CRAM 2.1 (2026-12-12, Ravi "Yes, do CRAM 2.1"): samx already read CRAM 2.1 (view, cat, coverage and
cross-read cases passed); the KNOWN_DIFFERENCES entry and three suites' "samx does not read CRAM 2.1"
notes were stale. Added the left-out cases (head ok_v21.cram with and without a reference, quickcheck
ok_v21/noeof_v21) and reheader's CRAM 2.1 output is now compared decoded and byte for byte instead of
by exit code. 8520 cases: 8520/8520 on Linux (cross-read) and Windows, 8519 on macOS arm64 and x86_64
(large-seq-E needs more memory than the Mac has).

## Earlier (2026-12-11)
Release prep, private (Ravi 2026-12-11: "We are not releasing it yet ... do the release prep just keep
it all private in the repo"; one optimization of his comes first):
- End-to-end (HANDOFF "Verification" 6): `verify win-extra` gained two duplicate-marking pipelines
  on chr20_2M, streamed (collate | fixmate -m | sort | markdup) and through files (fixmate, sort,
  markdup, index, then flagstat, idxstats, depth, coverage, `view -c -F 1024`, mpileup). Stdouts and
  every intermediate BAM and `.bai` are byte-identical to samtools'. The extra checks now also run
  on Linux (samx inside the reference image).
- cargo-dist 0.34 (`dist-workspace.toml`, `.github/workflows/release.yml`, `[profile.dist]`):
  Windows x64, macOS arm64/x64, Linux x64 archives plus shell/PowerShell installers. Manual
  dispatch only (default tag `dry-run`: builds, no release); no push/tag/PR triggers. Never run yet
  (it would bill Actions minutes, macOS at 10x).
- README rewritten for users: what compatible means, speed, install from source, Windows notes.
- Not done: macOS has never been built or tested (the Mac runs nothing heavy; an Actions dry run or
  a run on the Mac needs Ravi's OK). The 7 "Proposed (awaiting Ravi)" entries in
  KNOWN_DIFFERENCES.md are still open.

Windows hardening (2026-12-11, Ravi "Windows hardening"), beyond the suites, all against samtools:
- 13 new cases feed Windows line endings (CRLF) to every text input samtools reads (view `-L`/`-R`/
  `-N`, depth `-b`/`-f`, coverage and mpileup file lists, mpileup `-l`, faidx/fqidx `-r`, bedcov,
  ampliconclip, ampliconstats): samx already matched. Suites now 8469 cases on Linux and Windows.
- `verify large-check` runs the large tier's 229 stdout checks natively (the 12 GB HG002 BAM, the
  15 GB NA12878 CRAM, GRCh38): **229/229 match samtools on Windows**. The tier sits in `C:\large` on
  the VM (36 GB, copied from helium), with the container's paths, so printed paths match too.
- `verify win-extra` (samtools' results cached in `metrics/win-extra-expected.json`): binary BAM
  through pipes between samx processes; a 17.5 GB BAM written, indexed and queried past 4 GB of
  offsets; sort/index/faidx in a 330-character directory with spaces and non-ASCII letters, without
  LongPathsEnabled (Rust's std makes long paths work). **4/4 on Windows.**
- Found on the way, not Windows-specific: samx's single-threaded BAM bytes differ from samtools'
  (BGZF block layout: samx splits records across 65495-byte blocks, htslib flushes before a record at
  0xff00); decoded content is identical and the gates compare decoded content. Follow-up proposed.

Windows round (2026-12-11, Ravi "Done, try the Windows gate"): the helium VM runs (Ravi gave `ravi` an
ACL on /dev/kvm). Full verify on Windows 11: **8456/8456**, as on Linux (cross-read on Linux).
The last 32 needed Unix features or memory; Ravi chose parity, so no samtools user moving to Windows
meets a difference: on Windows `/dev/stdin`, `/dev/stdout`, `/dev/stderr` and `/dev/null` name the
standard streams and the null device (a regular file behind stdin is reopened from the start, as
Linux's `/proc/self/fd/0` is; `io::unix_dev`), reheader `-c` runs through a POSIX `sh` (on PATH,
else Git for Windows' own), and the gate run gives the VM 72 GB for mpileup `large-seq-E` (samtools
itself peaks at 62.7 GB on its 1 Mb read, measured; samx 61 GB).
Fixed for Windows: errno text (Win32 codes map to the errno Linux sets and glibc's `strerror`,
`hts_log::{errno_text, strip_os_error, os_error}`; samx's own errno-built errors no longer read as
Win32 codes); a directory input fails like Linux's (EISDIR, `samx_core::io::{open_file, create_file,
read_file}`); base names split at `\` too (`io::is_path_sep`: split, merge `-r`, CRAM read-name
prefixes, ampliconstats, `.crai` lookup); dict's `UR:` without the `\\?\` prefix; a seekable stdin's
EOF check; reheader's temp dir; `blksize` (Unix only). Harness: Windows paths samx prints are compared
with `/` (`normalize.win_paths`), the sync tar is PAX, the VM's SSH shell is cmd.exe. VM fixes (in
`oem/setup.ps1`): DNS (dnsmasq could not read resolv.conf: `DNSMASQ_OPTS` in compose.yml), UTF-8 code
page (tar rejected `出力`), UTC clock (read as US Pacific it ran 8 h ahead, so cargo skipped rebuilds).

BGZF byte identity (2026-12-11, branch `claude/bgzf-layout`): `samx view` wrote BAM, SAM.gz and
FASTQ.gz through noodles' BGZF writer (blocks filled to 65495 bytes, records split across blocks),
so its files differed from samtools' from byte 17 on, though they decoded the same. view's writer
(`io::AlignmentWriter`) now uses the one htslib-layout writer the other commands already used
(`samx_core::bgzf_out::BgzfWriter`, moved out of `sort/`): `0xff00`-byte blocks, `bgzf_flush_try`
before each record, a flush after the header, libdeflate with htslib's level map. `samx view
--write-index` wrote no index for BAM or SAM.gz (CRAM only); it now writes `.csi` (or the
`##idx##` name, `.bai` by suffix) like `auto_index`, with htslib's push errors, including the
deferred ones of a threaded writer (`sort::OtfIndex`, shared with sort's `RecordWriter`). Checks:
the harness now compares raw bytes of every BGZF output whose decoded content matches samtools'
exactly (`runner._raw_check`; samtools' raw md5 is stored as `<file>.rawmd5`), 23 new `view_bgzf`
cases, and `scripts/bytecheck-large.sh` compares the md5 of every output file of 30 large-tier
commands with samtools' (all identical; HG002 300x chr20 `view -1 -@ 0` and its `.bai`, from `index`
or `view --write-index`, match samtools' md5s too). The `--no-PG` BAM view benches now check stdout
md5. Perf: BAM-writing view benches went from ~0.69x to ~0.81x samtools single-threaded (~0.25x with
default threads): byte identity needs htslib's compression level (libdeflate 7 for the default;
noodles used 6). Before, only view differed: every other command's BGZF output already matched.

PR #2 (scope 2-6) merged into main on 2026-12-06 and PR #3 (`view`: waves A-C, the parity-gap round,
perf) on 2026-12-10. Since then `view` has the stderr round (below). Linux: **8510/8510 cases pass
across 81 suites** (BGZF byte identity round, 2026-12-11), every in-scope flag covered, cross-read passes on every suite that writes
SAM/BAM/CRAM. fmt, clippy and cargo test clean.

Stderr round (2026-12-10, Ravi "Fix stderr gaps"): the harness now stores samtools' stderr for every
case (`tests/expected/<suite>/<case>/stderr`) and reports cases whose normalized stderr differs
(gated since 2026-12-11, Ravi; the approved cases are in `tests/stderr_known.txt`, KNOWN_DIFFERENCES #6).
Differences went from 1370 to **10**: command messages say
`samtools <cmd>` (KD#2 lines and samx's own `@PG` keep `samx`), htslib's log lines (`[E::...]`,
`[W::...]`) for open, index, BGZF, CRAM and `sam_parse1` failures at the points htslib prints them,
one verbosity store (`noodles_sam::samx_log`, `samx_core::hts_log`), glibc getopt messages, and a
port of `sam_parse1`'s checks. Bugs found on the way: calmd read BQ/ZQ at the wrong offset for
`realn_check_tag`; the fast SAM paths and noodles read FLAG as decimal where htslib reads octal or hex
after a leading `0` (`09` fails, `073` is 59; found by fuzzing). Where htslib prints an errno left
over from an earlier call (e.g. `No such file or directory` after a CRAM encode failure), samx prints
the same fixed text.
The 10 left (approved, KD#6): thread-pool timing in samtools (calmd/consensus/fixmate_cram/view_cram with threads,
stats CRAM threads x2), reheader in-place sizes that include samx's `@PG` (x2, KD#1), and temp-file
names with a pid/time/temp path (reheader command-fails, markdup supp-tmp-bad-dir).

Gate status:
- Conformance: Linux green; **Windows green**, 8456/8456 on the helium VM (2026-12-11).
- Fuzz (>=30 min per parser target, no crash; `metrics/fuzz.json`): refuzzed after the stderr round,
  35 targets on the final code; 32 clean, 3 SAM targets crashed on the FLAG bug (fixed, regressions
  in `fuzz/regressions/{sam_fast,sam_records,stats_records}`) and ran 30 min clean on the fix (with read_alignment).
- Perf (<=1x samtools on every bench at the same thread count, single-threaded): all 305 benches in
  40 commands pass after the stderr round (calmd large-cap-mapq 1.003x on the first pass, 0.99x on
  the rerun with the final code; next worst consensus 2m-bam-simple 0.99x). Benches run on CPUs
  40-47; builds and fuzz stay off their hyperthread siblings 16-23. With default threads samx is
  0.2-0.6x samtools on the large benches.
- Where samtools crashes or hangs, samx exits 1 with a clear error (Ravi, 2026-12-06;
  KNOWN_DIFFERENCES #2). Those inputs are not in the suites. Where samtools writes garbage
  or a file it can't read back, samx writes valid output (Ravi, 2026-12-08; #3). Hand-built CRAM 4.0
  files without length fields fail at open (#5, lead's call at Ravi's request, 2026-12-09).

Parity: **all 40 of samtools 1.25's commands done** (excluding help/version): view index faidx
sort flagstat idxstats depth coverage merge fixmate markdup mpileup bedcov stats flags head
quickcheck fastq fasta collate cat split calmd reheader addreplacerg consensus reference depad
tview import reset dict fqidx checksum samples cram-size phase targetcut ampliconclip
ampliconstats (plus the `bam2fq` alias, CRAM writing and `.crai`), on Linux. tview's
terminal-mode differences approved (KNOWN_DIFFERENCES #4). Next: Windows (waits on helium's kvm
access), then a PR `view` -> main when Ravi approves.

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
- BGZF output (BAM, SAM.gz, FASTQ/FASTA.gz) is byte-identical to samtools', with or without
  threads (2026-12-11, below): every writer uses htslib's block layout and compressor, and
  samtools' own `-@` output has the same bytes as its single-threaded output. Only the on-the-fly
  index of SAM.gz differs with `-@` (block-end offsets amended, `bgzf_idx_flush`), as in samtools.

Found by the large tier (2026-12-05): samx added `MD:Z:0 NM:i:0` to unmapped reads placed at
their mate when decoding CRAM; htslib generates MD/NM only for mapped reads. Fixed, with a small
regression case.

Sort review (independent reviewer, then the sort worker): every correctness finding was probed
against samtools; 8 confirmed and fixed with 20 samtools-generated cases (template-coordinate tid
overflow, POS -2 in merges, SAM.gz threaded index amend, `-o '-##idx##'`, index push errors,
B-array size wrap, corrupt CG aux, 255-byte names), plus a bounded writer channel.

## Next step (standing items, in order; Ravi 2026-12-14)
1. **Memory benchmark** (agreed as the next step; not started). Record peak memory (max RSS) of
   samx and samtools on all 305 benches on helium. Only samtools' times are cached, so samtools
   runs again. Report it on the scoreboard as information, not a gate unless Ravi says so. Fix
   anything much worse than samtools before release: pipelines such as nf-core give each samtools
   step a fixed memory limit, and samx's default 4 threads need more buffers than samtools' one.
2. **Decide `--version` under the name `samtools`** (Ravi's call, a deliberate difference).
   Users swap samx in by naming the binary `samtools`; `samtools --version` then prints
   `samx 0.1.0`, which breaks pipelines that parse it (every nf-core module records it).
3. **With Ravi's go: make the repo public and publish 0.1.0** (cargo-dist, tag `v0.1.0`).
4. **Homebrew: our own tap** (`brew install ravishar313/samx/samx`, formula generated by
   cargo-dist). homebrew-core needs an established project (stars/forks), so apply later.
5. **Bioconda recipe** (a PR to bioconda-recipes; builds from the public source tarball; BioContainers
   images follow). Bioconda has no Windows builds, so also add conda-forge or winget for Windows.
   Each outside PR or submission needs Ravi's go.

Not blocking release:
- noodles patches stay vendored. Upstream rarely merges outside PRs (the last 15 closed unmerged;
  the last merge was April 2026), so PRs are not worth sending. Option (awaiting Ravi): file short
  bug reports for the real bugs only (CRAM missing qualities read as 0, fuzz-found panics and
  huge allocations). Contacting upstream needs Ravi's go.
- crates.io is not possible while noodles is patched (`[patch.crates-io]` does not apply to
  `cargo install samx`). Binaries, installers, source builds, Homebrew and Bioconda are unaffected.
- The source tarball is 90 MB (includes `tests/`); trim it only if Ravi asks.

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
  SSH from helium: `ssh -p 2223 -i /data/shared/samx-env/ssh/id_ed25519 samx@localhost` (cmd.exe).
  The verify needs a helium copy with `.git` (it lists files with git); the VM must be on UTC or
  cargo misses edits. Web console: `ssh -L 18006:127.0.0.1:8006 helium`, then http://localhost:18006.
- No GitHub Actions workflows (removed from PR 1 before merge; one run was cancelled).

## Decisions
- 2026-12-14 (Ravi): add static `x86_64-unknown-linux-musl` with `mimalloc` (6 release targets); keep
  full git history and keep tracking docs (`HANDOFF.md`, `PROGRESS.md`, `SCOPE.md`,
  `SPEEDUP_PLAN.md`) until launch day; prepare multi-channel distribution templates & playbook
  (GitHub Releases, Homebrew tap `ravishar313/homebrew-samx` -> `homebrew-core`, Bioconda +
  BioContainers, conda-forge, winget, crates.io, PyPI); publish Homebrew tap via local
  `scripts/publish-homebrew-tap.sh` (no PAT in Actions secrets); keep `argv[0]` `samtools`
  `--version` / `--version-only` compatibility; skip upstream `noodles` contact. Do not push or
  release yet.
- 2026-12-14 (Ravi): distribute through Homebrew and Bioconda; run a memory benchmark (peak
  memory vs samtools) before the public release. Publishing and outside PRs still need his go.
- 2026-12-11 (Ravi, "Yes, all three"): Windows reaches parity rather than skipping cases: samx emulates
  the `/dev/*` stream paths, runs reheader `-c` through `sh`, and the gate run uses a 72 GB VM.
- 2026-12-11 (Ravi): stderr is gated; the 10 cases samx can't match are known differences
  (KNOWN_DIFFERENCES #6, `tests/stderr_known.txt`); `@PG` naming samx approved (#1).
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
- Go for launch day (follow `docs/RELEASE_PLAN.md` Launch-Day Checklist: drop internal tracking docs, uncomment CI triggers, push/merge to `main`, flip repo public, tag `v0.1.0`, dispatch `release.yml`, and publish channels).
