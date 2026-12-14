# Contributing to samx

Thank you for your interest in contributing to `samx`!

## Prerequisites
- **Rust**: `>= 1.91.0` (`stable`)
- **C compiler**: required to build `libdeflate-sys` from source (on Windows, MSVC build tools)
- **Optional (for the reference verification harness)**:
  - [uv](https://docs.astral.sh/uv/) (Python `>= 3.11`)
  - Docker (to run samtools 1.25 in the pinned `reference/` container)

## Building and running Rust checks
```sh
cargo build
cargo build --release
cargo test --workspace
cargo clippy --workspace --all-targets -- -D warnings
cargo fmt --all -- --check
```

## Verification harness (`uv run verify`)
`samtools 1.25` is the behavioral specification for `samx`. Expected outputs under `tests/expected/`
are generated only from the pinned reference container—never hand-edited. Any intentional
divergence must be documented in [KNOWN_DIFFERENCES.md](KNOWN_DIFFERENCES.md).

Build the pinned samtools 1.25 Docker image:
```sh
docker build -t samx-reference:1.25 reference
```

Run the suites and checks:
```sh
uv run verify run                       # run all test suites against target/debug/samx
uv run verify run view --case sam-count # run a single suite or case
uv run verify run --cross-read          # also verify samtools reads samx outputs
uv run verify gen <subcommand>          # regenerate expected outputs using samtools 1.25
uv run verify perf <subcommand>         # benchmark wall time vs samtools (release build)
uv run verify mem [subcommand]          # compare peak RSS vs samtools (release build)
```

## Third-party license notices
If your change modifies `Cargo.lock` (adds, removes, or updates dependencies), regenerate and
verify `THIRD_PARTY_LICENSES.md`:
```sh
python3 scripts/third_party_notices.py
python3 scripts/third_party_notices.py --check
```
