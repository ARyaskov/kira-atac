# Security

Use GitHub's private vulnerability reporting when enabled for this repository.
Include the project version, the platform, a description of the observed behavior,
and a minimal synthetic input. Keep protected sequencing data and credentials
out of reports.

The stable toolchain is pinned in `rust-toolchain.toml`. The dependency
workflow runs RustSec advisories, source and license policy checks against
`Cargo.lock`. Review audit findings before promotion of release candidates.

## Dependency policy

Run `python3 -B .github/scripts/rustsec.py` with cargo-audit installed.
The security workflow checks the full lockfile on pull requests, on main,
daily and again for release candidates. Vulnerabilities and new warnings
block publication. The two reviewed informational advisories remain
visible. An advisory alias, version change or new direct caller requires
another review. No advisory is suppressed in cargo-deny.

- [RUSTSEC-2026-0253](https://rustsec.org/advisories/RUSTSEC-2026-0253.html)
  affects lru 0.16.4. The optional Zarr stack requires the 0.16 series.
  The reported panic path requires a panicking key destructor. The
  zarrs 0.23.14 chunk cache keys are vectors of integers and the
  zarrs_filesystem 0.3.14 file handle cache uses StoreKey wrapping a
  String. Neither key has a custom destructor. Remove this exception
  when the Zarr stack accepts the patched series.
- [RUSTSEC-2024-0436](https://rustsec.org/advisories/RUSTSEC-2024-0436.html)
  reports the archived paste 1.0.15 macro crate. Only the reviewed
  zarrs, zarrs_plugin and zarrs_data_type versions use it.

The HDF5 license exception applies only to hdf5-metno-src 0.10.6.
The release archives use default features. Anyone distributing binaries
with statically linked HDF5 must include the upstream license notice.
