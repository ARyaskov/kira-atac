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
For a rehearsal without publishing, run **Release** on `main` in GitHub Actions.

## Tagged releases

Create a tag matching the committed version. For example, for version
`0.1.1`, run the following from the verified commit.

~~~sh
git tag -a v0.1.1 -m "Release kira-atac 0.1.1"
git push origin refs/tags/v0.1.1
~~~

Never move an existing release tag. Both tag pushes and manual runs on
a tag can publish when `ENABLE_RELEASE_PUBLISH` is `true`.

The release event, checked-out commit and tag must agree. The commit must
be reachable from `origin/main`. The release runs the same six-platform
matrix as CI, RustSec, cargo-deny, Cargo packaging, a dry run for new
versions and a CycloneDX inventory. The native archives use default
features. The SBOM covers all targets and features.

Only the publishing job has `id-token: write`. After approval it rechecks
the tag, ancestry and registry. For a new version it obtains a temporary
[OIDC token](https://github.com/rust-lang/crates-io-auth-action) and uses
`--no-verify` because the unprivileged job already verified the package.
The GitHub Release job checks six binary archives and the SBOM against
their SHA-256 files. It leaves existing releases unchanged.

For an already published version, the workflow compares the complete
local Cargo archive with the crates.io index checksum. An exact match
allows a retry without a second upload or token. This also works when
Cargo omits VCS metadata in SHA-256 Git repositories. A yanked version,
a checksum mismatch, an unavailable registry or a moved tag blocks the
release. If only GitHub asset publication failed, retry that job on the
original run. Inspect any incomplete existing release before uploading
missing files manually.
