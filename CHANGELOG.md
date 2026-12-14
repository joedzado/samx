# Changelog

All notable changes to `samx` are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0]

Initial release targeting full compatibility with samtools 1.25 across Windows, macOS, and Linux.

### Added
- **All 40 samtools 1.25 subcommands**: `view`, `faidx`, `fqidx`, `dict`, `index`, `sort`,
  `flagstat`, `idxstats`, `stats`, `depth`, `coverage`, `merge`, `fixmate`, `markdup`, `import`,
  `reset`, `samples`, `cram-size`, `checksum`, `calmd` (alias `fillmd`), `reheader`,
  `addreplacerg`, `mpileup`, `bedcov`, `flags` (alias `flag`), `head`, `quickcheck`, `fastq`
  (alias `bam2fq`), `fasta`, `collate`, `cat`, `split`, `consensus`, `reference`, `depad`, `tview`,
  `phase`, `targetcut`, `ampliconclip`, and `ampliconstats`.
- **CRAM read and write support**: reads CRAM 2.0, 2.1, 3.0, and 3.1; writes CRAM 3.0 and 3.1
  across all output-producing commands; writes `.crai` indexes; resolves local references via `-T`,
  `REF_CACHE`, `REF_PATH`, and local `@SQ UR:` paths.
- **BGZF byte-for-byte parity**: BAM, SAM.gz, FASTQ.gz, and FASTA.gz outputs match samtools 1.25
  byte for byte with or without `-@` (using htslib's `0xff00` block layout and libdeflate 1.14
  compression levels; only SAM.gz on-the-fly `.csi` offsets differ under `-@`, matching samtools).
- **Cross-platform Windows, macOS, and Linux parity**:
  - Native Windows support for `/dev/stdin`, `/dev/stdout`, `/dev/stderr`, `/dev/null`, `\`/`/` path
    separators, >260-character paths, CRLF text inputs, >4 GB BAMs, and POSIX `sh` dispatch for
    `reheader -c`.
  - macOS `/dev/stdin` reopening semantics matching Linux so commands opening stdin twice work as
    expected.
  - Consistent Linux-style errno text across platforms.
- **Drop-in `samtools` CLI compatibility**:
  - Symlinking or renaming the binary to `samtools` (or `samtools.exe`) makes `--version`,
    `--version-only`, and top-level usage report `samtools 1.25` (with `samx` preserved on line 2
    and in `@PG` lines for provenance) for pipeline tools such as Nextflow / nf-core, Snakemake,
    and MultiQC.
  - `help <subcommand>` support (including `fillmd`, `flag`, and `bam2fq` aliases).
  - Clean Unix `SIGPIPE` and `BrokenPipe` handling in shell pipelines (`| head`, `| grep -q`).
- **Third-party notices**: generated `THIRD_PARTY_LICENSES.md` covering ported samtools/htslib/htscodecs
  code and all linked crates, bundled in every release archive.

### Performance
- Matched or faster than samtools 1.25 on all 305 benchmarks at the same thread count (`<= 1.0×`
  samtools, median `0.78×`, worst `0.995×`).
- With default `min(4, cores)` threads (where samtools defaults to 1), achieves `~0.36×` median wall
  time overall and `~0.27×` on benchmarks >= 2 s.
