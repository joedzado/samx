# Backlog (out of v0.1 scope)

Ideas that came up while building. Nothing here gets built without Ravi moving it into SCOPE.md.

- Python bindings (PyO3/maturin, pysam-like subset); ship the CLI as a PyPI wheel (`uvx samx`), needs Ravi's OK.
- CRAM writing (`-C`, `-O cram`).
- Release tooling with cargo-dist; Homebrew/winget/conda-forge packaging (publishing needs Ravi).
- Reading plain-gzip (non-BGZF) SAM, which htslib accepts.
