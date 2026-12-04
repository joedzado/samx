# samx

samtools-compatible tools for SAM/BAM/CRAM, written in Rust on top of
[noodles](https://github.com/zaeleus/noodles), that run natively on **Windows**, macOS and Linux.
Same subcommands and flags as samtools, so `samtools view …` becomes `samx view …`.

Status: pre-release, private. See `SCOPE.md` for the v0.1 plan and `metrics/scoreboard.md` for where
each subcommand stands against samtools 1.25.

## Build
```
cargo build --release
```

## Verify against samtools
Expected outputs in `tests/expected/` were produced by samtools 1.25 in the pinned reference image
(`reference/`). Checking samx against them needs only Python via uv:
```
uv run verify run              # all subcommands, writes metrics/
uv run verify run view --case sam-count
```
Regenerating expected outputs and cross-reading need Docker:
```
docker build -t samx-reference:1.25 reference
uv run verify gen view         # regenerate from samtools
uv run verify run --cross-read # also check samtools can read samx output
```

## License
MIT OR Apache-2.0. Test data under `tests/data/small/` comes from samtools and htslib (MIT/Expat);
their licenses are alongside the files.
