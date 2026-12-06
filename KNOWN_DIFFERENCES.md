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
- `addreplacerg -r` with an escape other than `\t` and `\\` (`\n`, an unknown one, or a trailing
  `\`): samtools segfaults (`basic_unescape` returns NULL and `get_rg_id` dereferences it).
- `reheader` to CRAM where an `@SQ` line without `M5` has a `UR` FASTA that lacks its sequence:
  samtools segfaults while filling in `M5` (`cram_ref_load` passes a NULL file name to `strcmp`).
- `reheader` to CRAM with a `UR` FASTA whose `.fai` gives a line width but 0 bases per line:
  samtools dies of a division by zero (exit 136); with a negative length whose first base reads,
  it segfaults; with a negative line width and no fewer bases per line, on a sequence whose lines
  it must strip, it loops forever (or segfaults).
- `view -B` on a record with SEQ `*` and a `B` CIGAR operation: samtools reads past the record
  (it prints bases and qualities from beyond it, or fails with "Corrupted aux data"); samx leaves
  the record unchanged.
- `view -z` with `-B` on a record with a `B` operation whose alignment runs past the reference end
  through a deletion or skip: `-z` soft-clips the overhang, deletion included, so the CIGAR asks
  for more bases than SEQ holds, and samtools' `-B` reads and writes past the record (it prints
  bases and qualities from beyond it, or segfaults when the overhang is long); samx gives the
  missing bases as `=` with quality 255.

## Proposed (awaiting Ravi)

### 1. `@PG` line identity
samx adds `@PG ID:samx PN:samx VN:<samx version> CL:samx …` where samtools adds
`ID:samtools PN:samtools VN:1.25 CL:samtools …`. Presenting samx output as samtools would be
misleading provenance. The harness replaces any `@PG` line added by the tool under test with a
marker, so the line's presence and position are still checked but its content is not.
Status: proposed, not yet approved.

### `stats`: input and output directories on the "command line was" line
`samtools stats` prints its own (permuted) argv. samx prints the same argv, but the reference run
happens inside the container, so data paths differ. The `samstats` comparison replaces the
directory part of input paths (`…/small/` → `<in>/`) and of per-case output paths
(`…/files/` → `<out>/`) on that one line; everything else, including the program/version line, is
byte-identical. Harness-only, samx's behaviour does not differ.
Status: proposed, not yet approved.

### `stats -S`: split order after the record buffer grows
samtools keys its `-S` hash by pointers into the reused `bam1_t` data buffer. While that buffer
does not grow (the first record is the longest), samx reproduces the hash (FNV-1a, same buckets)
and so writes the split files in the same order with the same contents. When a later record is
longer, htslib reallocates the buffer and the hash keys point into freed memory: samtools then
reads whatever the allocator left there (undefined behaviour, glibc-dependent), which can merge or
reorder groups. samx keeps comparing the emulated buffer in place. Cases only use inputs whose
first record is the longest.
Status: proposed, not yet approved.

### `head` / `quickcheck`: CRAM 2.1 input
samx (samx-core / noodles) cannot read CRAM 2.1 files at all (`samx view` fails too), so `head`
and `quickcheck` report them as unreadable where samtools reads them. CRAM 2.1 cases are left out
of the suites with a comment. Status: proposed, not yet approved (fix belongs to the CRAM reader).

### `head` / `quickcheck`: htsget redirects
A valid htsget redirect is not followed (JSON parsing and multipart reads are not implemented);
only the invalid-redirect case is tested. Status: proposed, not yet approved.

### `head`: some `--input-fmt-option`s when reading records
`filter`, CRAM `decode_md` / `required_fields` and the `fastq_*` options are refused with
"not supported yet" and exit 1 when `head` reads records, instead of producing different output.
Status: proposed, not yet approved.

### `quickcheck` / `head`: `-@` on a truncated BGZF file
htslib's outcome depends on thread timing; samx's is deterministic. No case covers it.
Status: proposed, not yet approved.
