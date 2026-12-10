# samx scope

Re-read this at the start of every subcommand. Changing this file (order, additions, non-goals)
or the gates needs Ravi's approval.

## Ordered scope
1. Repo scaffold, CI, reference harness, scoreboard (no features yet).
2. `samx view` (SAM/BAM/CRAM read; SAM/BAM write; region + flag + tag filtering, `-c`, `-h/-H`, threads).
3. `samx index` (BAI/CSI) and `samx faidx`.
4. `samx sort` (coordinate + name; memory limit; threads).
5. `samx flagstat`, `idxstats`, `depth`, `coverage`.
6. `samx merge`, `fixmate`, `markdup`.

7. Full samtools 1.25 parity (Ravi, 2026-12-05: "full parity including tview"), in waves:
   - Wave A: CRAM **writing** (every command's `-O cram`/`.cram` output) and `.crai` writing in
     `index`; `view -B/-z/-P`; `stats`, `mpileup`, `bedcov`, `fastq`/`fasta`, `collate`, `cat`,
     `quickcheck`, `calmd`, `reheader`, `addreplacerg`, `head`, `flags`, `split`.
   - Wave B: `consensus`, `import`, `reference`, `reset`, `ampliconclip`, `ampliconstats`,
     `checksum`, `samples`, `dict`, `fqidx` and `faidx --fastq`, `cram-size`, `depad`.
   - Wave C: `phase`, `targetcut`, `tview` (cases use its non-interactive text output, `-d T`/`-d H`).

## Non-goals
Ideas go in BACKLOG.md, not into the code: bcftools/tabix/bgzip, Python bindings, GUI, behaviour
samtools 1.25 does not have (no samx-only options or "fixed" samtools quirks; samtools' observable
behaviour, quirks included, is the spec).

## Output identity
What a user can observe must match samtools 1.25: text output (SAM, stats, pileup, FASTQ, messages)
byte for byte; exit codes; files written. Compressed output (BAM, BGZF, CRAM) must decode to the
same content and be readable by samtools both ways; its compressed bytes may differ (deflate and
CRAM encoders legitimately differ). How samx gets there is free: algorithms, data structures,
threading and I/O may differ from htslib wherever that is faster.

## Gates: a subcommand is done only when
- 100% of cases match, except entries in `KNOWN_DIFFERENCES.md` that Ravi approved (with reason).
  A case compares stdout, files written, exit code and stderr (stderr gated since Ravi, 2026-12-11).
- Every in-scope flag is covered by ≥1 case.
- Cross-reading passes both ways (samtools reads samx output; samx reads samtools output).
- Fuzzing ≥30 min per new parser path with no crash (local).
- `verify` green on Linux (helium) + Windows (VM on helium). No GitHub Actions until the release pipeline
  (Ravi, Dec 4 2026); macOS is not tested until then.
- Wall time ≤1× samtools on every benchmark, at the same thread count (Ravi, 2026-12-05: never
  slower than samtools; the aim is several times faster).

## Reference
samtools 1.25 / htslib 1.25, built in `reference/Dockerfile` (pins in `reference/lock.json`).
Expected outputs come only from that image (`uv run verify gen <sub>`), never hand-edited.
