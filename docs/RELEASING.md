# Releasing kira-atac

The repository publishes one Cargo package, `kira-atac`. Its library and
CLI ship together. The Kira dependencies are separate crates already on
crates.io. Run these commands at the repository root on a clean checkout.
The release toolchain is pinned by `rust-toolchain.toml` and the packaging
script to [Rust 1.100.1](https://github.com/rust-lang/rust/releases/tag/1.100.1).

## First publication

The [Cargo publishing guide](https://doc.rust-lang.org/cargo/reference/publishing.html)
covers account setup. Verify your email on crates.io and create a short-lived
[API token](https://crates.io/settings/tokens) with permission to publish a new crate.
Use the interactive prompt. Do not put the token in a command, repository
variable or workflow secret.

Review the package file list even if the GitHub repository is private.
The archive will be public and a published version cannot be overwritten.
Check that the version is unused and that the release commit has passed CI.
Push the reviewed branch before creating any release tag. The examples use a Unix shell.

~~~sh
git status --short
python3 -B scripts/package_release.py
cargo package --list --locked -p kira-atac
cargo publish --dry-run --locked --registry crates-io -p kira-atac
~~~

Stop if the working tree is dirty, files are unexpected, or verification fails.
The dry run builds the packaged source without uploading it. To upload the
same revision, run the following commands without editing any files.

~~~sh
cargo login --registry crates-io
cargo publish --locked --registry crates-io -p kira-atac
(cd /tmp && cargo info kira-atac@0.1.0 --registry crates-io)
~~~

Substitute the actual version for `0.1.0` when appropriate. Remove the local
credential with `cargo logout --registry crates-io` if it was only needed
for this step. Revoke the temporary API token on crates.io.

## Enable subsequent releases

1. Protect release tags and configure a GitHub Actions environment named
   `release` with deployment restricted to release tags. Require approval
   where appropriate. Only grant tag creation to trusted maintainers.
2. On the published crate's settings page, add a
   [Trusted Publisher](https://crates.io/docs/trusted-publishing) for GitHub
   Actions with owner `ARyaskov`, repository `kira-atac`, workflow filename
   `release.yml` and environment `release`. The filename has no directory prefix.
3. Enable publication once via the repository Actions variable. Leave it
   unset or set it to `false` to keep publication disabled.

~~~sh
gh variable set ENABLE_RELEASE_PUBLISH --repo ARyaskov/kira-atac --body true
~~~

For a rehearsal, run **Release** from the Actions tab on `main`.
A branch run builds and verifies the candidate without publishing.
A manual run **on a tag** can publish when the variable is enabled.

## Tagged releases

Update the stable version in `Cargo.toml`, refresh the package entry in
`Cargo.lock` with `cargo check -p kira-atac` and inspect the diff. Commit
the reviewed version change, push it to `main` and wait for checks to pass.
For example, when the committed version is `0.1.1`, run the following from
that commit. Never move an existing release tag.

~~~sh
git push origin main
# Wait for the checks on the intended commit before tagging.
git tag -a v0.1.1 -m "Release kira-atac 0.1.1"
git push origin refs/tags/v0.1.1
~~~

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
