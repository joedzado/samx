# `samx` Multi-Channel Distribution & Release Playbook

Actionable release playbook for distributing `samx` (`v0.1.0` and beyond) across GitHub Releases, Homebrew, Bioconda / BioContainers, conda-forge, Windows `winget`, `crates.io`, and PyPI.

---

## 1. Launch-Day Checklist (`v0.1.0`)

Execute in order only when ready to go public:

1. **Clean internal tracking files (optional if deleting from git history/HEAD)**
   `.gitattributes` already marks `HANDOFF.md`, `PROGRESS.md`, `SPEEDUP_PLAN.md`, `harness/remote_hosts.toml`, `scripts/hx`, `packaging/`, and `.claude/` as `export-ignore` so they are omitted from GitHub source tarballs. If you also want them removed from the public `main` tree:
   ```bash
   git rm -f HANDOFF.md PROGRESS.md SPEEDUP_PLAN.md BACKLOG.md SCOPE.md
   ```
2. **Enable CI on `push` and `pull_request`**
   Uncomment lines 7–10 in `.github/workflows/ci.yml`:
   ```yaml
   push:
     branches: [main]
   pull_request:
     branches: [main]
   ```
   Verify `python3 scripts/third_party_notices.py --check` and `cargo test --workspace --locked` pass.
3. **Commit release prep and flip `ravishar313/samx` public**
   ```bash
   git add -A && git commit -m "Prepare v0.1.0 release"
   gh repo edit ravishar313/samx --visibility public --accept-visibility-change-consequences
   git push origin main
   ```
4. **Create the Homebrew tap repository**
   ```bash
   gh repo create ravishar313/homebrew-samx --public --description "Homebrew tap for samx"
   ```
5. **Run the `cargo-dist` release workflow**
   Optional dry-run first:
   ```bash
   gh workflow run release.yml -R ravishar313/samx -f tag=dry-run
   ```
   Publish `v0.1.0` GitHub Release (creates tag/release and uploads archives, checksums, installers, and `samx.rb`):
   ```bash
   gh workflow run release.yml -R ravishar313/samx -f tag=v0.1.0
   ```
   Wait for the `Release` workflow to finish (`gh run watch -R ravishar313/samx`).
6. **Publish the Homebrew formula**
   ```bash
   ./scripts/publish-homebrew-tap.sh v0.1.0 --dry-run
   ./scripts/publish-homebrew-tap.sh v0.1.0
   ```
7. **Smoke-test the published installers**
   ```bash
   # Homebrew (macOS / Linux)
   brew install ravishar313/samx/samx
   samx --version && samx --version-only && samx flags 0x4 && samx help view

   # GitHub Releases shell installer (macOS / Linux)
   curl --proto '=https' --tlsv1.2 -LsSf https://github.com/ravishar313/samx/releases/download/v0.1.0/samx-installer.sh | sh
   ```
   Windows PowerShell installer:
   ```powershell
   powershell -ExecutionPolicy Bypass -c "irm https://github.com/ravishar313/samx/releases/download/v0.1.0/samx-installer.ps1 | iex"
   ```

---

## 2. GitHub Releases (6 Targets + Shell/PowerShell Installers)

`dist-workspace.toml` (`cargo-dist 0.34.0`) configures `shell`, `powershell`, and `homebrew` installers, bundles `THIRD_PARTY_LICENSES.md` in every archive, enables `strip = true` in `[profile.dist]`, and targets all 6 platforms:
- `x86_64-pc-windows-msvc`
- `aarch64-apple-darwin`
- `x86_64-apple-darwin`
- `x86_64-unknown-linux-gnu`
- `aarch64-unknown-linux-gnu`
- `x86_64-unknown-linux-musl` (static-pie binary with `mimalloc` allocator — ~11 MB stripped, zero glibc dependency for RHEL 8 / Rocky 8 / CentOS 7 / Ubuntu 20.04 HPC clusters; verified in `debian:bookworm-slim` + `musl-tools`)

---

## 3. Homebrew (`ravishar313/homebrew-samx` -> `homebrew-core`)

- **Immediate distribution (tap):** `cargo-dist` generates `samx.rb` on every GitHub Release. `scripts/publish-homebrew-tap.sh <tag>` downloads `samx.rb`, runs `ruby -c`, and commits `Formula/samx.rb` to `ravishar313/homebrew-samx`. Users install with:
  ```bash
  brew install ravishar313/samx/samx
  ```
- **Graduating to `homebrew-core`:**
  - Prerequisites: stable tagged release, clear maintenance/notability signal (stars, forks, or downstream adoption; `homebrew-core` rejects newly created/low-signal repos), and building strictly from the source tarball (no prebuilt release binaries).
  - Create a source-built formula (`depends_on "rust" => :build`, `system "cargo", "install", *std_cargo_args(path: "crates/samx")`) and open a PR to `Homebrew/homebrew-core` (`Formula/s/samx.rb`). Once merged, users can run `brew install samx` directly.

---

## 4. Bioconda & BioContainers

Templates live in `packaging/bioconda/meta.yaml` and `packaging/bioconda/build.sh` (Unix only; Bioconda sets `skip: true  # [win]`).

1. **Compute source tarball SHA256 after `v0.1.0` is tagged:**
   ```bash
   curl -sL https://github.com/ravishar313/samx/archive/refs/tags/v0.1.0.tar.gz | shasum -a 256
   ```
   Replace `REPLACE_WITH_SHA256_AFTER_TAG` in `packaging/bioconda/meta.yaml`.
2. **Submit PR to `bioconda/bioconda-recipes`:**
   Copy `packaging/bioconda/{meta.yaml,build.sh}` to `recipes/samx/` and open a PR.
   - `{{ compiler('c') }}` compiles bundled C code in `libdeflate-sys = "=0.11.0"`.
   - `{{ compiler('rust') }} >=1.91.0` is required for Rust `edition = "2024"` and `rust-version = "1.91.0"` (`Cargo.toml` and `vendor/noodles-*`).
   - **Fallback if Bioconda's global Rust pin lags behind `1.91.0`:** First verify what Rust version Bioconda CI resolves (`conda-forge` `rust >=1.91.0` pin). If Bioconda's `conda_build_config.yaml` pins an older Rust that blocks `>=1.91.0`, either wait for the Bioconda/conda-forge Rust pin bump, request a pin override in the PR, or (if Bioconda maintainers approve) temporarily package the prebuilt release binaries until Bioconda's Rust pin reaches `1.91.0`.
3. **BioContainers & workflow engines (Nextflow / nf-core / Snakemake):**
   - Merging into `bioconda/bioconda-recipes` automatically triggers BioContainers Docker and Singularity image builds (`quay.io/biocontainers/samx:<version>--<build>`).
   - For drop-in replacement inside containers, symlink `samx` to `samtools`:
     ```bash
     ln -s "$(command -v samx)" /usr/local/bin/samtools
     ```
     When invoked as `samtools` (or `samtools.exe`), `samx` reports `samtools 1.25` for `--version`, `--version-only`, and top-level usage while keeping `samx` on line 2 and in `@PG` lines for provenance.

---

## 5. conda-forge & Windows `winget`

- **conda-forge (`linux-64`, `linux-aarch64`, `osx-64`, `osx-arm64`, `win-64`):**
  Templates live in `packaging/conda-forge/` (`meta.yaml`, `build.sh`, `bld.bat`).
  1. Fill `REPLACE_WITH_SHA256_AFTER_TAG` in `packaging/conda-forge/meta.yaml` from the `v0.1.0` GitHub source tarball.
  2. Copy `packaging/conda-forge/{meta.yaml,build.sh,bld.bat}` into `recipes/samx/` in a fork of `conda-forge/staged-recipes` and open a PR.
  3. Once merged into `conda-forge/samx-feedstock`, users across all 5 platforms—including native `win-64`—can install with `conda install -c conda-forge samx`.
- **Windows `winget` (`microsoft/winget-pkgs`):**
  Manifests (Schema `1.6.0`) live in `packaging/winget/`:
  - `ravishar313.samx.yaml`
  - `ravishar313.samx.installer.yaml`
  - `ravishar313.samx.locale.en-US.yaml`
  1. Download `samx-x86_64-pc-windows-msvc.zip` from the `v0.1.0` GitHub Release and compute its SHA256 (`sha256sum` / `Get-FileHash`).
  2. Replace `REPLACE_WITH_SHA256` in `packaging/winget/ravishar313.samx.installer.yaml`.
  3. Validate locally on Windows (`winget validate --manifest packaging\winget\`) and submit a PR to `microsoft/winget-pkgs` under `manifests/r/ravishar313/samx/0.1.0/`. Once merged, Windows users run `winget install ravishar313.samx`.

---

## 6. `crates.io` (`cargo install samx`)

### Why Publishing Is Currently Blocked
Root `Cargo.toml` overrides 4 vendored crates via `[patch.crates-io]` (`vendor/noodles-bam` `0.100.0`, `vendor/noodles-cram` `0.104.0`, `vendor/noodles-fasta` `0.70.0`, `vendor/noodles-sam` `0.95.0`) while depending on the `noodles = "0.121.0"` umbrella crate. `crates.io` does not allow published packages to depend on `[patch.crates-io]` path overrides.

### Refactoring Plan to Unblock `crates.io`
1. **Rename and prepare the 4 patched crates under the `samx-` prefix:**
   - `vendor/noodles-fasta` -> `samx-noodles-fasta` (keeps upstream `noodles-bgzf 0.54.0`, `noodles-core 0.21.0`)
   - `vendor/noodles-sam` -> `samx-noodles-sam` (keeps upstream `noodles-bgzf 0.54.0`, `noodles-core 0.21.0`, `noodles-csi 0.64.0`)
   - `vendor/noodles-bam` -> `samx-noodles-bam` (update `noodles-sam` dependency to `samx-noodles-sam`; keep upstream `noodles-bgzf`, `noodles-core`, `noodles-csi`)
   - `vendor/noodles-cram` -> `samx-noodles-cram` (update `noodles-{fasta,sam,bam}` dependencies to `samx-noodles-{fasta,sam,bam}`; keep upstream `noodles-core`)
2. **Replace the `noodles` umbrella crate in `samx-core` and `samx`:**
   - Remove `noodles` and `[patch.crates-io]` from root `Cargo.toml`.
   - Depend directly on `samx-noodles-fasta`, `samx-noodles-sam`, `samx-noodles-bam`, `samx-noodles-cram`, plus upstream `noodles-bgzf = "0.54.0"`, `noodles-core = "0.21.0"`, and `noodles-csi = "0.64.0"` in `crates/samx-core/Cargo.toml` and `crates/samx/Cargo.toml`.
   - Update `noodles::` imports across the 45 files in `crates/` (`crates/samx-core/` and `crates/samx/`).
3. **Verify packaging and dry-run publish in topological order:**
   Run `cargo package --workspace` (and `cargo publish --dry-run` per crate once earlier layers exist or using local registry/staging), then publish in strict dependency order:
   1. `samx-noodles-fasta`
   2. `samx-noodles-sam`
   3. `samx-noodles-bam`
   4. `samx-noodles-cram`
   5. `samx-core`
   6. `samx`
4. **Verify end-to-end installation:**
   ```bash
   cargo install samx --locked
   samx --version
   ```

### Longer-Term Alternative
Continue upstreaming the minimal patches documented in `vendor/*/SAMX_PATCH.md` to `zaeleus/noodles`. Once upstream releases include the required fixes and APIs, `samx` can switch back to upstream `noodles-*` crates and retire the `samx-noodles-*` crates.

---

## 7. PyPI (`uvx samx` / `pip install samx`) & Future Python Bindings

### Phase 1: CLI Binary Wheel (`v0.1.x`)
Ship the compiled `samx` binary to PyPI using [`maturin`](https://www.maturin.rs/) with `bindings = "bin"`.
- **Important:** Do **not** overwrite the repository root `pyproject.toml`—that file defines `samx-harness` (`module-root = "harness"`), which runs the verification suite.
- Create a dedicated `packaging/pypi/pyproject.toml` pointing `manifest-path = "../../crates/samx/Cargo.toml"` with `[tool.maturin] bindings = "bin"`.
- Build wheels via `maturin` in GitHub Actions (Linux x86_64/aarch64 manylinux/musllinux, macOS x86_64/arm64, Windows x64) and publish with Trusted Publishing (OIDC) so users can run:
  ```bash
  uvx samx --version
  pip install samx
  ```

### Phase 2: Python Library Bindings (`v0.2+`)
Before exposing a `pysam`-compatible Python API via PyO3:
1. Decouple process-global / thread-local state in `samx-core`:
   - `hts_log` helpers and thread-local `OPENED_EOF` (`crates/samx-core/src/hts_log.rs`).
   - Direct `eprintln!`, `stdout()`, and process-exit assumptions in library paths; route diagnostics and output through explicit writer/logger context structs and `Result` errors.
2. Add a separate `crates/samx-py` PyO3 crate exposing `AlignmentFile`, `FastaFile`, and `TabixFile`/`IndexedReads`-style subsets without impacting the CLI binary's startup or zero-overhead paths.
