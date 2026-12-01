# Docker image (PLANNED example — NOT published here)

The `docker/Dockerfile` in this directory is an **example reference**. The
image has **not been built or published** from this repository: no registry
push, no digest, no provenance exists. Nothing here is executed as part of
CI.

Design points of the example:

* Multi-stage build: `rust:1.100.0-slim` builder, `debian:bookworm-slim`
  runtime; the final image contains only the `kira-count` binary.
* `cargo build --release --locked` with **no `RUSTFLAGS`**: no
  `target-cpu=native` and no compile-time target features. SIMD dispatch
  is runtime-detected, so the binary has **no AVX2 requirement at
  startup** and runs on any x86-64 or aarch64 host.
* Runs as `nobody`; no entrypoint shell.

A **multi-arch OCI image** (linux/amd64 + linux/arm64) is a planned
follow-up only; it has not been produced, so no image names, tags, sizes
or pull counts are stated anywhere.
