# Publishing kira-count

Configure a crates.io Trusted Publisher for the `kira-count` crate with owner
`ARyaskov`, repository `kira-count`, workflow filename `publish.yml`, and
environment `crates-io`. Allow version tags in the GitHub environment's
deployment rules. If the crate has never been published, publish its first
version manually from a verified checkout before configuring Trusted Publishing.

Update the package version in `Cargo.toml` and commit the corresponding
`Cargo.lock`. Push a matching tag (for example, `v0.1.1`) or publish a GitHub
Release with that tag. Either event checks the tagged revision before publishing.
Publishing a GitHub Release for an already published tag succeeds without uploading
the package again.
