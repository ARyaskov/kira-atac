# Release candidates and publication

The release workflow checks the Rust version and the tag against the Cargo
package version. It runs release tests on native runners and packages GNU
Linux, macOS and Windows builds for x86_64 and aarch64. Binaries and SHA-256
checksums are retained as workflow artifacts. A separate Linux job checks
formatting, lint, analysis fixtures, dependencies and the crate publication
dry run, and generates a CycloneDX SBOM.

Run the local candidate checks on Linux x86_64 with these commands.

```sh
cargo test --release --locked
cargo build --release --locked --target x86_64-unknown-linux-gnu
python3 scripts/package_release.py --target x86_64-unknown-linux-gnu
cargo package --locked
cargo publish --dry-run --locked
```

For official publication, the repository owner must first register the crate
as needed and configure crates.io Trusted Publishing for the
`ARyaskov/kira-atac` repository, `release.yml`, and the `release`
environment. Enable the `ENABLE_RELEASE_PUBLISH` repository variable only
after required validation is complete. Publishing jobs require a matching
`v<version>` tag and successful package and build jobs. The GitHub Release
job verifies binary checksums after crates.io publication. Rerun only the
failed GitHub Release job if publication already succeeded. Assets use
versioned names and the workflow has no overwrite flag.
[crates.io Trusted Publishing](https://crates.io/docs/trusted-publishing)

Current release evidence is local Linux x86_64 testing. Hosted workflows,
other target platforms, musl, repository Trusted Publishing, and actual
distribution are pending. A publication dry run verifies package
construction and local compilation. It gives no evidence of a real registry
upload.
