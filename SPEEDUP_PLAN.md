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
