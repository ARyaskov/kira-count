# Example Dockerfile. NOT built and NOT published in the authoring
# environment; the image described here is a PLANNED example (see
# docker/README.md).
#
# Multi-stage: Rust builder + slim runtime. NO compile-time target
# features are enabled (no target-cpu=native): SIMD dispatch happens at
# runtime, so the image's binary runs on any x86-64 or aarch64 host and
# has NO AVX2 requirement at startup.

FROM rust:1.100.0-slim AS builder

WORKDIR /src
COPY Cargo.toml Cargo.lock ./
COPY src ./src
COPY tests ./tests
RUN cargo build --release --locked

FROM debian:bookworm-slim AS runtime

COPY --from=builder /src/target/release/kira-count /usr/local/bin/kira-count
USER nobody
ENTRYPOINT ["kira-count"]
