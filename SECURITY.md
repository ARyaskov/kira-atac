# Security

Use GitHub's private vulnerability reporting when enabled for this repository.
Include the project version, the platform, a description of the observed behavior,
and a minimal synthetic input. Keep protected sequencing data and credentials
out of reports.

The stable toolchain is pinned in `rust-toolchain.toml`. The dependency
workflow runs RustSec advisories, source and license policy checks against
`Cargo.lock`. Review audit findings before promotion of release candidates.
