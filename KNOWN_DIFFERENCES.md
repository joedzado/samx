# Known differences from samtools

Only entries Ravi approved count toward the gates. Each entry: what differs, why, how the harness
handles it, approval status.

## Approved

### 2. Where samtools crashes or hangs, samx exits with a clean error (Ravi, 2026-12-06)
For inputs on which samtools 1.25 segfaults, aborts or never terminates, samx prints an error message
and exits 1, the code samtools uses for similar bad input it does handle. Such inputs are left out of
the case suites; each is listed here with samtools' behaviour:
- `collate -o x.bam##idx##y`: samtools loops forever.
- `dict -o missing_dir/x.dict`: samtools segfaults (exit 139).
- `import` of a SAM file without a header: samtools segfaults.
- `consensus` on a read whose zero-length `D` or `N` CIGAR operation is reached inside the
  position walk (the first operation, or one right after an `S`, `I`, `P` or `H`; e.g. `0D12M`,
  `2S0N10M`): samtools never finishes (`cigar_len` steps from 0 to -1 and counts down through
  every int, a column per step). samx: `samx consensus: read "<name>" has a zero-length D CIGAR
  operation, which samtools never finishes on`, exit 1. A zero-length `D`/`N` between other
  operations (`6M0D6M`) is passed over as in samtools. Tested in
  `crates/samx/tests/consensus_stuck.rs`.

## Proposed (awaiting Ravi)

### 1. `@PG` line identity
samx adds `@PG ID:samx PN:samx VN:<samx version> CL:samx …` where samtools adds
`ID:samtools PN:samtools VN:1.25 CL:samtools …`. Presenting samx output as samtools would be
misleading provenance. The harness replaces any `@PG` line added by the tool under test with a
marker, so the line's presence and position are still checked but its content is not.
Status: proposed, not yet approved.
