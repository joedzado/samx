# Backlog (post-0.1.0)

Planned work and open ideas beyond the `v0.1.0` release:

- **Remote I/O**: support `http(s)://`, `s3://`, `gs://`, `ftp://`, and `htsget://` inputs/indexes, plus remote `REF_PATH` reference downloads.
- **`sort` enhancements**: minimiser clustering (`sort -M` / `-I` / `-K` / `-w` / `-H`) and references longer than 2^31 - 1 bp in `samx sort`.
- **Parallel SAM parsing and formatting**: multi-threaded SAM text parsing and formatting on the hot paths.
- **`samx-core` library API**: clean up internal interfaces to support Python bindings (PyO3/maturin, `pysam`-like subset).
- **Upstream `noodles-*` patches**: contribute the local `vendor/noodles-*` fixes upstream so `samx` and `samx-core` can un-vendor them and publish cleanly to `crates.io`.
- **Additional package distribution**: PyPI wheels (`uv tool install samx` / `uvx samx`), `winget` for Windows, and `conda-forge`.
