# samx

`samtools`-compatible tools for SAM/BAM/CRAM, written in Rust on top of
[noodles](https://github.com/zaeleus/noodles), that run natively on **Windows**, macOS, and Linux.
Same subcommands and flags as samtools 1.25, so `samtools view …` becomes `samx view …` and existing
scripts keep working.

`v0.1.0` — compatible with samtools 1.25.

## Why
samtools, htslib, pysam, and most of Bioconda don't build natively for Windows; WSL2 is the usual
workaround. `samx` provides a single native Windows (and macOS, Linux) binary with samtools 1.25
behaviour.

## Drop-in `samtools` compatibility
- **Symlink or rename as `samtools` / `samtools.exe`**: when invoked with a binary name of
  `samtools` or `samtools.exe` (case-insensitive), `--version`, `--version-only`, and top-level
  usage report `samtools 1.25` (`1.25+htslib-1.25` for `--version-only`), while keeping `samx`
  visible on line 2 of `--version`, in top-level usage, and in `@PG` header lines for honest
  provenance. Pipeline tools such as Nextflow / nf-core, Snakemake, and MultiQC version checks work
  out of the box.
- **`help <subcommand>`**: `samx help <subcommand>` (including aliases `fillmd`, `flag`, and
  `bam2fq`) displays the subcommand's help cleanly.
- **Shell pipelines**: Unix `SIGPIPE` and `BrokenPipe` are handled cleanly so downstream consumers
  like `| head` or `| grep -q` terminate without panic messages or broken-pipe noise.

## What "compatible" means
samtools 1.25 is the specification, quirks included. Every case in `tests/cases/` runs samtools in a
pinned Docker image (`reference/`) and compares `samx` against it:
- **Text output**: SAM, stats, pileup, FASTQ, depth, and other text outputs byte for byte, exit
  codes, and normalized stderr messages.
- **Files written**: text byte for byte; BAM, SAM.gz, FASTQ.gz, and other BGZF output byte for
  byte **with or without threads** (htslib's block layout and libdeflate 1.14 levels; only SAM.gz
  on-the-fly `.csi` offsets differ with `-@`, matching samtools); CRAM by decoded content and
  read back by samtools.
- **Flag coverage**: every in-scope flag of all 40 subcommands (`samtools help` minus `help`/`version`).

Current results ([metrics/scoreboard.md](metrics/scoreboard.md)): 8,768 of 8,768 cases pass across
all 81 suites on Linux (with bidirectional cross-reading against samtools and 907/907 flags
covered). Windows 11 and macOS (Apple Silicon and Intel) pass the platform test suites as well (on
macOS, one `mpileup` case requiring ~62 GB RAM is omitted on 48 GB machines). On Windows, the
large test tier (a 12 GB BAM, a 15 GB CRAM, GRCh38), pipes between `samx` processes, a BAM over
4 GB, paths over 260 characters, CRLF text inputs, and end-to-end duplicate-marking pipelines match
samtools too. The 14 deliberate differences (`samx`'s own `@PG` line, clean errors where samtools
crashes or hangs, etc.) are listed in [KNOWN_DIFFERENCES.md](KNOWN_DIFFERENCES.md).

## Speed and memory
- **Matched threads**: `<= 1.0×` samtools wall time on all 305 benchmarks (median `0.78×`, worst
  `0.995×`); median peak RSS `0.96×` samtools.
- **Default threads**: without `-@`, `samx` uses `min(4, cores)` threads where samtools defaults to
  1: `~0.36×` median wall time across default-thread benchmarks (`~0.27×` on benchmarks where
  samtools takes 2 s or more), at `1.18×` median peak RSS.

Full numbers are in [metrics/scoreboard.md](metrics/scoreboard.md),
[metrics/perf.json](metrics/perf.json), and [metrics/mem.json](metrics/mem.json).

## Install

### From source
Requires Rust `>= 1.91.0` (`stable`) and a C compiler (`libdeflate` is built from source; on Windows,
the MSVC build tools):
```sh
cargo install --locked --path crates/samx
samx --version
```

### Homebrew (macOS & Linux)
```sh
brew install ravishar313/samx/samx
```

### Prebuilt binaries (GitHub Releases)
Prebuilt archives and shell / PowerShell installers for `x86_64-pc-windows-msvc`,
`aarch64-apple-darwin`, `x86_64-apple-darwin`, `x86_64-unknown-linux-gnu`,
`x86_64-unknown-linux-musl` (static Linux binary for older HPC clusters such as RHEL 8 / Rocky 8 /
CentOS 7 / Ubuntu 20.04), and `aarch64-unknown-linux-gnu` are published on the
[GitHub Releases](https://github.com/ravishar313/samx/releases) page.

### Bioconda (planned)
A Bioconda recipe (`samx`) is planned once `v0.1.0` is live.

## Current Limitations
- **Local files and stdin/stdout only**: remote URLs (`s3://`, `gs://`, `http(s)://`, `ftp://`,
  `htsget://`) and remote `REF_PATH` reference downloads are not supported yet. For CRAM inputs
  without an embedded reference, pass `-T ref.fa` or configure local `REF_CACHE` / `REF_PATH`
  directories (or a local `@SQ UR:` path).
- **`sort`**: minimiser clustering (`sort -M` / `-I` / `-K` / `-w` / `-H`) and references longer than
  2^31 - 1 bp in `samx sort` are not yet supported.
- **Deliberate differences**: see [KNOWN_DIFFERENCES.md](KNOWN_DIFFERENCES.md) for the 14 approved
  differences from samtools 1.25.

## Using it on Windows
- Paths may use `\` or `/`, drive letters, spaces, non-ASCII letters, and more than 260 characters
  (no registry change needed).
- `/dev/stdin`, `/dev/stdout`, `/dev/stderr`, and `/dev/null` work as on Linux, so command lines and
  file lists written for samtools work unchanged.
- `samx reheader -c CMD` runs `CMD` with a POSIX shell, as samtools does: `sh` on `PATH` (MSYS2,
  Cygwin), else the one Git for Windows installs (found even when only `git` is on `PATH`).
- Pipe binary output (BAM, `-u`) through `cmd.exe` or PowerShell 7.4+. Windows PowerShell 5.1
  re-encodes piped bytes as text and corrupts BAM; use `-o FILE` there.
- Text inputs with Windows line endings (CRLF) are read as samtools reads them on Linux.

## Using it on macOS
- Apple Silicon and Intel builds pass the suite (one `mpileup` case that needs ~62 GB of RAM, as in
  samtools, is omitted on 48 GB machines).
- `/dev/stdin` behaves as on Linux: when stdin is a file, each open reads it from the start, so an
  input opened twice (`bedcov`, or a `-b`/`-f` file list naming `/dev/stdin` twice) works as on
  Linux (macOS itself would make every open share one position).
- Error messages match Linux's (`No such file or directory`, etc.).

## Build and verify
Standard Rust build and unit/integration tests:
```sh
cargo build --release
cargo test --workspace
```

To run the samtools 1.25 conformance, cross-read, performance, and memory harness (requires `uv` and
Docker):
```sh
docker build -t samx-reference:1.25 reference
uv run verify run                  # run all suites against committed expectations
uv run verify run --cross-read     # also verify samtools reads samx outputs
uv run verify perf view            # wall-time benchmark vs samtools
uv run verify mem                  # peak RSS comparison vs samtools
```

See [CONTRIBUTING.md](CONTRIBUTING.md) for formatting, linting, and third-party notice checks.

## License
MIT OR Apache-2.0 ([LICENSE-MIT](LICENSE-MIT), [LICENSE-APACHE](LICENSE-APACHE)). `samx` contains
code ported from samtools, htslib, and htscodecs (MIT/Expat and Modified BSD, Genome Research Ltd.)
and links Rust crates under their own licenses, including noodles (MIT); the notices are in
[THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md), which every release archive includes.

Test data under `tests/data/small/` comes from samtools and htslib (MIT/Expat and Modified BSD);
see [tests/data/small/LICENSE.samtools](tests/data/small/LICENSE.samtools) and
[tests/data/small/htslib/LICENSE.htslib](tests/data/small/htslib/LICENSE.htslib).
