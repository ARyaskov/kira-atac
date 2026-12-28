# Releasing kira-atac

The repository publishes one Cargo package, `kira-atac`. Its library and
CLI ship together. The Kira dependencies are separate crates already on
crates.io. Run these commands at the repository root on a clean checkout.
The release toolchain is pinned by `rust-toolchain.toml` and the packaging
script to [Rust 1.100.1](https://github.com/rust-lang/rust/releases/tag/1.100.1).

## Prepare a release

Update the stable version in `Cargo.toml`, refresh `Cargo.lock` with
`cargo check -p kira-atac`, review the diff and commit the version change.
Check the package contents and run the local verification from that commit.

~~~sh
git status --short
python3 -B scripts/package_release.py
cargo package --list --locked -p kira-atac
cargo publish --dry-run --locked --registry crates-io -p kira-atac
~~~

Stop if the working tree is dirty, the archive includes unexpected files
or verification fails. Push the commit to `main` and wait for CI to pass.

## Publish to crates.io

Push one stable version tag matching `Cargo.toml`. Both `v0.1.1` and `0.1.1`
identify the same crate version. Run the following from the verified commit.

~~~sh
git tag -a v0.1.1 -m "Release kira-atac 0.1.1"
git push origin refs/tags/v0.1.1
~~~

[Publish to crates.io](../.github/workflows/publish.yml) runs on tag
pushes and published GitHub releases. To retry an existing tag, run
the workflow from `main` and enter the tag, or use the GitHub CLI.

~~~sh
gh workflow run publish.yml --ref main -f tag=v0.1.1
~~~

The workflow checks the tag against the package version and skips any
version already in the crates.io index, including yanked versions. It
runs CI and dependency checks on the exact tagged commit. The publishing
job serializes uploads by version and checks the registry again before
requesting a short-lived OIDC token in the `crates-io` environment.
Never move a published tag or reuse a published version.

## GitHub release assets

[Release](../.github/workflows/release.yml) runs independently on a tag
push. It tests and packages native Linux, macOS and Windows binaries for
x86_64 and ARM64, checks dependencies, and verifies SHA-256 checksums for
the six archives and CycloneDX SBOM. The binaries use default features.
The SBOM covers all targets and features.

Run **Release** on `main` to rehearse the build without publishing.
For missing assets, inspect the original run and retry the failed job.
Existing GitHub releases are left unchanged. Retrying `publish.yml` only
affects crates.io.
