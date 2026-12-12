# Speedup plan (2026-12-11, agreed with Ravi)

Goal (Ravi, 2026-12-05): never slower than samtools at the same threads (the gate, unchanged), and
several times faster as users run it (default threads). Output stays byte-identical to samtools.

## Where samx stands (metrics/perf.json, 305 benches)
- Same threads: median 0.70x samtools' time; worst 0.99x (consensus, calmd, sort -n).
- Default threads (`min(4, cores)`): median 0.36x; 0.26x where samtools takes 2 s or more.
- Laggards at default threads: consensus 0.83-1.00x, calmd -r 0.92x, mpileup with BAQ 0.53-0.75x,
  targetcut/phase 0.50-0.56x, sort -n 0.54x, import 0.76x.

## Where the time goes (callgrind, single thread, chr20 2M-read inputs)
| Workload | Time |
|---|---|
| view SAM->BAM | 80% BAM compression (libdeflate) |
| markdup | 78% compression, 6% decompression |
| mpileup (BAQ on, the default) | 85% BAQ, 3% pileup, rest output |
| calmd -r | 85% BAQ |
| consensus -m simple | 65% per-position walk over active reads, 12% base call, 9% decompression |
| consensus (bayesian) | 40% probability model, 25% read walk, 17% per-read setup (nm_init) |

Commands that write BAM are bound by compression, and byte-identical BAM fixes the compressor and
level. Measured on helium (view BAM->BAM, 2.3M reads):

| Total threads | samx | samtools |
|---|---|---|
| 1 | 14.7 s | 18.1 s |
| 4 | 4.6 s | 6.0 s |
| 8 | 2.1 s | 2.8 s |
| 12 | 1.35 s | - |
| 16 | 1.1 s | - |

## Steps
0. **Default threads: kept at `min(4, cores)`** (Ravi, 2026-12-11: "Keep 4"). Raising it to 8 would
   have made BAM-writing commands about 2.2x faster again; the cap stays, so BAM writers stay at
   about 0.25x samtools' single-threaded time.
1. **BAQ on worker threads** (mpileup, calmd -r). BAQ depends only on the read and the reference, so
   batches of reads get BAQ on workers and reach the pileup in file order (targetcut already does
   this; move its producer into samx-core and reuse it). Warnings and filter order stay in input
   order. Expected at 4 threads: mpileup 2m-bam-baq 0.66x -> ~0.25x, calmd -r 0.92x -> ~0.35x
   Then remove the per-read copies in `realn` and calmd's record round trip.
2. **consensus.** (a) per-read setup (`nm_init`) and decompression on worker threads; (b) a compact
   hot/cold layout for the active reads, like the mpileup engine's, instead of the linked list of
   full records walked at every position; (c) reuse buffers in `nm_init`. The probability model's
   floating point stays bit-identical (same operations, same order). Expected: ~0.9x -> ~0.6x.
   Splitting the genome into regions run in parallel could go further, but carries real risk at
   region boundaries, so it's left for later.
3. **Re-profile the rest** after 1-2: targetcut, phase, sort -n, split by tag, import, fixmate;
   take the cheap wins.
4. **Full verification**, Linux and Windows: verify (8510 cases), cross-read, large-check (233),
   win-extra (6), fuzz of the touched code, then the perf gate and a new baseline. BAQ and
   consensus changes are also checked bit-for-bit on the large tier. One PR to main.

Steps 1 and 2 touch different files and can run in parallel; 3 follows them; 4 closes.

## Results (2026-12-12, all four steps done; PR `view` -> main)
Default threads, same inputs, helium, main vs this PR (seconds):

| Bench | main | now | samtools (1 thread) |
|---|---|---|---|
| mpileup 2m-bam-baq | 48.0 s (0.66x) | 16.7 s (0.32x) | 52.5 s |
| calmd -r large-extended-baq | 11.2 s (0.92x) | 3.3 s (0.27x) | 12.4 s |
| consensus 2m-bam | 13.5 s (0.92x) | 5.9 s (0.42x) | 14.1 s |
| consensus 2m-bam-simple | 5.7 s (0.98x) | 4.4 s (0.72x) | 6.1 s |

1. **BAQ on workers** (mpileup, calmd -r; commit 7e17f6ce, review fixes 54218fd6): batches of reads
   get BAQ on worker threads and reach the pileup in file order; warnings and fetch errors keep
   samtools' order (a batch ends before a reference fetch). Per-input batch size bounds read-ahead
   with many inputs.
2. **consensus** (5567a1e9): compact pileup state instead of the linked list, columns called on
   workers, `nm_init` buffers reused; the probability model's floating point is unchanged. `-m simple`
   still runs on one thread (follow-up: reading and `nm_init` on workers).
3. **Cheap wins**: sort -n skips the common prefix of two names before htslib's walk (c9d82573,
   -3%); `threads::chunked` starts no threads for batches under 64 items per thread; faidx reads
   plain-FASTA spans of 64 KiB or more straight into the output (045b7acd), which took mpileup
   hg002-region-baq from 1.02x to 0.97x after the fresh samtools baseline.
4. **Verification** on 045b7acd: Linux 8510/8510 with cross-read; Windows 8510/8510, large-check
   233/233, win-extra 6/6; fuzz of consensus, mpileup, calmd and sort records, 15 min each, 0 crashes;
   independent review (no stdout or exit-code changes). Perf gate: all 305 benches <= 1.0x samtools at the same threads (worst 0.999x,
   samples large-headers-reference, a 17 ms job), all 233 output-checked benches identical; median
   0.76x at the same threads, 0.35x at default threads (0.27x where samtools takes 2 s or more).

Baseline note: samtools' cached times were refreshed before this PR (metrics/perf-baseline.json).
Some single-thread samtools times came out faster than the previous baseline (mpileup about 27%,
collate about 17%) while samx's times did not change (median samx new/old 1.00), so those
same-thread ratios rose (mpileup 2m-bam-baq 0.68x -> 0.93x) and the same-thread median moved from
0.70x to 0.76x. The morning refresh ran while other users' night jobs loaded the bench CPUs; the 19
entries whose samtools time rose more than 10% were re-timed at 21:10-21:26 IST on a quiet machine
(e.g. collate -@4 5.84 s -> 3.65 s, depth -@4 0.85 s -> 0.26 s).
