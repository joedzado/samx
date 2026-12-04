# samx

samtools-compatible tools for SAM/BAM/CRAM, written in Rust on top of
[noodles](https://github.com/zaeleus/noodles), that run natively on **Windows**, macOS and Linux.
Same subcommands and flags as samtools, so `samtools view …` becomes `samx view …`.

Status: pre-release, private. See `SCOPE.md` for the v0.1 plan and `metrics/scoreboard.md` for where
each subcommand stands against samtools 1.25.

## Build and verify
Builds and tests run on a Linux box (helium), not on the dev Mac; `scripts/hx` rsyncs the tree there and
runs a command (see `HANDOFF.md`, "Where things run"):
```
scripts/hx 'cargo build -q && uv run verify run'          # all subcommands, writes metrics/
scripts/hx 'uv run verify run view --case sam-count'
scripts/hx 'uv run verify gen view'                       # regenerate expected outputs with samtools
scripts/hx 'uv run verify run --cross-read'               # also check samtools reads samx output
scripts/hx 'uv run verify remote win run'                 # same cases on the Windows VM
```
Expected outputs in `tests/expected/` come only from samtools 1.25 in the pinned reference image
(`reference/`, built with `docker build -t samx-reference:1.25 reference`).

## License
MIT OR Apache-2.0. Test data under `tests/data/small/` comes from samtools and htslib (MIT/Expat);
their licenses are alongside the files.
