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
- `checksum` with named tags (the default `BC,FI,QT,RT,TC`, or `-t XX,...`) on a record holding a tag
  whose name is outside `0`..`z`: samtools loops forever (`hash_aux` never steps past the tag). samx
  prints `[checksum] Illegal tag name ...` and exits 1. (`-t '*'` and `-a` skip such tags, as
  samtools does.)

## Proposed (awaiting Ravi)

### 1. `@PG` line identity
samx adds `@PG ID:samx PN:samx VN:<samx version> CL:samx …` where samtools adds
`ID:samtools PN:samtools VN:1.25 CL:samtools …`. Presenting samx output as samtools would be
misleading provenance. The harness replaces any `@PG` line added by the tool under test with a
marker, so the line's presence and position are still checked but its content is not.
Status: proposed, not yet approved.
