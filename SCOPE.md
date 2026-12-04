# samx scope (v0.1)

Re-read this at the start of every subcommand. Changing this file (order, additions, non-goals)
or the gates needs Ravi's approval.

## Ordered scope
1. Repo scaffold, CI, reference harness, scoreboard (no features yet).
2. `samx view` (SAM/BAM/CRAM read; SAM/BAM write; region + flag + tag filtering, `-c`, `-h/-H`, threads).
3. `samx index` (BAI/CSI) and `samx faidx`.
4. `samx sort` (coordinate + name; memory limit; threads).
5. `samx flagstat`, `idxstats`, `depth`, `coverage`.
6. `samx merge`, `fixmate`, `markdup`.

## Non-goals for v0.1
Ideas go in BACKLOG.md, not into the code:
CRAM **writing** (read only first), bcftools/tabix/bgzip, Python bindings, mpileup, GUI,
any samtools subcommand not listed above.

## Gates: a subcommand is done only when
- 100% of cases match, except entries in `KNOWN_DIFFERENCES.md` that Ravi approved (with reason).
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
