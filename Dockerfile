# Stage 1: compile. Edition 2024 needs Rust >= 1.85, which rust:1 satisfies.
FROM rust:1-bookworm AS build
WORKDIR /app
COPY Cargo.toml Cargo.lock ./
# lib.rs embeds these as crate docs via include_str!, so the build needs them.
COPY README.md PHYSICS.md ./
COPY src ./src
RUN cargo build --release --locked

# Stage 2: run. The only dependency is plotters, which is pure Rust, so the binaries only need libc.
FROM debian:bookworm-slim
COPY --from=build /app/target/release/bench /app/target/release/compare /app/target/release/direct /app/target/release/bh /app/target/release/fmm /usr/local/bin/
# The default is the full sweep. Run another binary with `--entrypoint fmm`.
ENTRYPOINT ["bench"]
