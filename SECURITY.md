# Security Policy

## Supported Versions

| Version | Supported |
|---|---|
| 0.1.x | Yes |

## Reporting a Vulnerability

Please report security issues—including parser crashes, panics, out-of-bounds reads, integer
overflows, excessive memory allocation / denial-of-service on crafted SAM, BAM, CRAM, FASTA, FASTQ,
or index inputs, and fuzzing findings—privately via
[GitHub Security Advisories](https://github.com/ravishar313/samx/security/advisories/new) rather
than opening a public issue.

When reporting, please include as much of the following as possible:
- `samx` version (`samx --version`) and OS/architecture
- The exact subcommand and flags invoked
- A minimal reproducer input or fuzz crash artifact (if available)
- Observed stderr, exit status, or backtrace

We will acknowledge reports promptly, investigate and patch confirmed issues, and add permanent
regression tests before public disclosure.
