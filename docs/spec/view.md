# `samtools view` 1.25 behavioural spec (for samx v0.1)

Written by a read-only research pass over samtools/htslib 1.25 sources (`sam_view.c`, `sam_opts.c`,
`doc/samtools-view.1`, htslib `header.c`). Items marked UNKNOWN or "from memory" are unconfirmed:
**settle them by running the reference image** (`docker run --rm -v $PWD/tests/data:/data samx-reference:1.25 samtools view …`)
or by reading the source in the 1.25 tarball. The reference output always wins over this document.

## 0. Size warning
- `-e` (filter expressions) is a mini language: arithmetic, bitwise and boolean operators, regex (`=~`, `!~`),
  functions, aux-tag access `[XX]`, `flag.NAME`, NaN/null semantics. Its own sub-project.
- `-z`, `-P` and `-M` are also non-trivial.

## 1. Options
Classes: IN (v0.1 core), IN-LATER (in view's scope, lower priority), OUT (non-goal), NOOP.
getopt string: `"SbBcCt:h1Ho:O:q:f:F:G:ul:r:T:R:N:d:D:L:s:@:m:x:U:MXe:pPz:n"` plus long options.
Global: `-O/--output-fmt`, `--output-fmt-option`, `-T/--reference`, `-@/--threads`.

| short | long | arg | default | behaviour | class |
|---|---|---|---|---|---|
| -b | --bam | | SAM | BAM output | IN |
| -C | --cram | | | CRAM output | OUT |
| -1 | --fast | | | level 1; defaults format to BAM | IN |
| -u | --uncompressed | | | level 0; defaults format to BAM | IN |
| -h | --with-header | | off | include header in SAM output | IN |
| -H | --header-only | | off | header only | IN |
| | --no-header | | | clears -h/-H | IN |
| -c | --count | | | print count only | IN |
| | --save-counts | FILE | | JSON counts (layout UNKNOWN) | IN-LATER |
| -o | --output | FILE | stdout | output; suffix picks format | IN |
| -O | --output-fmt | FMT[,opt] | sam | sam/bam/cram | IN (cram OUT) |
| | --output-fmt-option | OPT=VAL | | level, nthreads | IN |
| -U | --output-unselected, --unoutput | FILE | | rejected records go here | IN |
| -p | --unmap | | | set UNMAP on unselected; forced off under -c | IN |
| -P | --fetch-pairs | | | fetch mates outside region; error with -c | IN-LATER |
| | --remove-ur | | | strip UR from @SQ | IN |
| -t | --fai-reference | FILE | | ref/len list for SAM without @SQ; else `<-T>.fai` | IN |
| -T | --reference | FILE | | FASTA | IN |
| -M | --use-index | | | multi-region iterator, no duplicates | IN |
| | --region-file, --regions-file | FILE | | BED of regions, implies -M | IN-LATER |
| -X | --customized-index | | | next positional after input is the index | IN-LATER |
| -L | --target-file, --targets-file | BED | | keep reads overlapping BED | IN |
| -N | --qname-file | [^]FILE | | read names (^ negates) | IN |
| -r | --read-group | STR | | keep RG==STR (repeatable) | IN |
| -R | --read-group-file | [^]FILE | | keep RGs in file | IN |
| -n | --exclude-no-read-group | | | drop reads without Z-type RG | IN |
| -d | --tag | STR1[:STR2] | | tag present / with value | IN |
| -D | --tag-file | STR:FILE | | tag value in file (`:` or `;`) | IN |
| -q | --min-MQ, --min-mapq, --min-mq | INT | 0 | MAPQ >= INT | IN |
| -l | --library | STR | | library (via @RG LB) == STR | IN |
| -m | --min-qlen | INT | 0 | query length >= INT | IN |
| -e | --expr, --expression | STR | | filter expression | IN (large) |
| -f | --require-flags | FLAG | 0 | all bits set | IN |
| -F | --excl-flags, --exclude-flags | FLAG | 0 | no bits set | IN |
| | --rf, --incl-flags, --include-flags | FLAG | 0 | any bit set | IN |
| -G | | FLAG | 0 | exclude if ALL bits set | IN |
| | --subsample | FLOAT | off | keep fraction of templates | IN |
| | --subsample-seed | INT\|auto | auto | seed | IN |
| -s | | INT.FRAC | | seed INT, fraction 0.FRAC (`auto.FRAC` allowed) | IN |
| | --add-flags | FLAG | | OR flags into kept reads | IN |
| | --remove-flags | FLAG | | clear flags on kept reads | IN |
| -x | --remove-tag | STR | | comma list, repeatable; `^` = keep only | IN |
| | --keep-tag | STR | | keep only these; wins over -x | IN |
| -B | --remove-B | | | collapse B CIGAR ops | IN-LATER |
| -z | --sanitize | FLAGS | | unmap,pos,mqual,cigar,cigdup,cigarx,aux,off,on,all | IN-LATER |
| -S | | | | ignored | NOOP |
| | --no-PG | | | no @PG | IN |
| -@ | --threads | INT | 0 | threads; output identical | IN |
| -? | --help | | | help to stdout, exit 0 | IN-LATER |

FLAG values (`bam_str2flag`): hex, octal (leading 0), decimal, or comma-separated names (PAIRED, PROPER_PAIR,
UNMAP, MUNMAP, REVERSE, MREVERSE, READ1, READ2, SECONDARY, QCFAIL, DUP, SUPPLEMENTARY). Case and other
separators UNKNOWN. Unknown value → `Unknown flag '%s'`, usage, exit 1.

Combination notes:
- getopt: clusters (`-bh`), attached args (`-ofile`). Permutation (options after positionals) UNKNOWN: test.
- `-f -F --rf -G` OR into their masks when repeated.
- `-R`/`-N` cannot mix include and exclude: "cannot mix include and exclude read-group files in the same command line".
- Format: `-o` suffix sets the format; `-b`/`-C` override. `-u` → level 0, `-1` → level 1; both select BAM if no
  format is set and the output is not SAM-suffixed. `-u` with a z-ending mode warns
  `[view] Warning option -u ignored due to filename suffix`. `-u` to stdout = uncompressed BAM.
- `-H` implies header. `-c` forces unmap=0, opens no -U, writes no @PG. `-c` with `-P` errors.
- `-U` records never go to main output, except `-p` without `-U` (see §3).

## 2. Output rules
Header written when -h/-H, or output is BAM/CRAM. SAM without -h writes no header.

`-c`: `printf("%" PRId64 "\n", count)` to the `-o` file if given, else stdout; only when ret==0. Counts
records passing all filters incl. region iterator.

@PG (`samtools_add_pg_line`, htslib `sam_hdr_add_pg`): added unless `--no-PG`, after the subsample @CO and
after RG/UR edits. Tag order `ID PN PP VN CL`. ID `samtools`, on collision `samtools.N` (counter starts at 1,
global to header). One new @PG per existing chain tail, PP = that tail. Placed after the last existing @PG,
else at the end of the header. CL = argv joined by spaces (quoting UNKNOWN — check). Also written to -U.
BAM output has the same header text. **samtools preserves original header text and tag order** (see
PROGRESS.md: samx must pass header text through, not re-serialise it).

Other header edits:
- `-r`/`-R` include mode calls `sam_hdr_remove_lines(h,"RG","ID",rghash)` — check actual output before relying on it.
- `--remove-ur` strips UR. `--subsample > 0` adds `@CO\tSub-sampled fraction=%g seed=%u` (verify which seed value).

Errors (match message after the `samtools view:` prefix; samx uses `samx view:`):
- Missing input: `failed to open "%s" for reading: No such file or directory`, exit 1.
- Region without index: `Random alignment retrieval only works for indexed SAM.gz, BAM or CRAM files.`, exit 1
  (output file may already have been created with header).
- Unknown region: `[main_samview] region "%s" specifies an invalid region or unknown reference. Continue anyway.`, exit 0.
- Bad option: usage to stderr, exit 1. Others: `Incorrect sampling argument`, `Incorrect seed argument`,
  `Incorrect min_qlen`, `Incorrect min_mapQ`, `Invalid "tag:value" option`, `Invalid "tag:file" option`,
  `Different tag "%s" was specified before: "%s"`, `Could not read file "%s"`, `failed to open "%s" for writing`.

SAM text (htslib `sam_format1`): integer aux types all print as `i`; float `%g`-style; B arrays `B:t,v1,…`.
CRLF input, empty file: UNKNOWN — record what the reference does.

CRAM decode: htslib regenerates MD/NM when the encoder didn't store them (seen on `htslib/ce#5b_java.cram`).

## 3. Filter order (`process_aln`)
1. `-z` sanitize (failure aborts). 2. `-e` expression. 3. `-B` collapse (mutates). 4. `-m`: sum of CIGAR op
lengths where `(bam_cigar_type(op)&1) || op==H` (hard clips count). 5. MAPQ `< -q`, `(flag&f)!=f`, `flag&F`.
6. `-G`: reject if `(flag&G)==G`. 7. `--rf`: reject if `flag&rf==0`. 8. `-L` (non multi-region): reject
if tid<0 or no BED overlap with [pos, endpos). 9. subsample. 10. read group (-r/-R/-n; only Z-type RG counts;
whether include mode keeps reads without RG: test). 11. `-d`/`-D`: missing tag rejects; integer types compare as
decimal strings; `A` compares the char; `-d XX:` = presence. 12. `-N`. 13. `-l` via `bam_get_library`.

Pass: `--add-flags` then `--remove-flags`, then keep/remove tags, then write. Reject with `-p`: set UNMAP,
qual=0, isize=0, drop CIGAR; write to -U if given else main output. Reject without `-p`: -U if given else drop.
Flag/tag edits are not applied to unselected output (inferred).

Subsample: `k = wang_hash(x31_hash(qname) ^ seed)`; reject if `(k & 0xffffff) / 0x1000000 >= frac`.
Seed auto = FNV-1a of header text. Nonzero seed is scrambled with `srand(seed); seed = rand();` — libc
dependent (glibc in the reference), so samx must reproduce glibc `rand()` for compatibility. Hash functions
from htslib `khash.h`; verify.

Regions: positionals after the input. Without -M each region is queried in order (a read in two regions prints
twice). With -M regions are merged/sorted, each read once. `-L` applies per record on top of region queries
(non-multi mode). Region syntax per htslib `hts_parse_region`: `chr`, `chr:beg-end`, `chr:beg`, `chr:beg-`,
commas in numbers, `{name}` for names with colons, `*` = unmapped, `.` = all.

## 4. Case ideas
Use these as a checklist for `tests/cases/view.toml` (adapt to available fixtures in `tests/data/small`):
default SAM; -h; -H; -h --no-PG; --no-header ordering; -b -o; -u; -1; -O bam,level=3; -O sam; --output-fmt-option;
-o suffix; -c; -c -o; -c -F 4; -f 2; -F 0x904; -F names; --rf; -G; combined flag filters; -q (incl. 255);
-m (hard clips, `*` CIGAR); -d NM; -d NM:0; -d RG:x; -D; -N; -N ^; -r; -R -h; -n; -l; -L; region; overlapping
regions with and without -M; `*` region; region on SAM (error); unknown ref (warn, exit 0); -s 0.5; -s 7.25;
--subsample/--subsample-seed with -h (@CO); -e simple/tag/regex/exists/functions; -x; -x ^; --keep-tag with -x;
--add-flags; --remove-flags+--add-flags; -U; -p; -p -U; -c -p; -t; -T; --remove-ur; -z; -B; -P; -X;
header-only input; empty file; missing file; bad flag; bad -q; bad -d; CRLF input; >65535 CIGAR ops (CG tag);
B-array tags of all subtypes; unmapped reads; -c -P error; -b -U; -@ 4; clustered short flags;
input with existing `@PG ID:samtools` (collision + PP) and with two PG chains.

## 5. UNKNOWN — resolve with the reference image
CL quoting; `bam_str2flag` syntax; -r and reads without RG; @RG header edit under -r/-R; --save-counts layout;
CRLF/empty-file/region edge cases; -e grammar details (htslib `hts_expr.c`); getopt permutation; `-1`/`-u` with
`-O sam`; `-H` with regions; `-c -h`.
