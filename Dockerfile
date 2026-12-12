# syntax=docker/dockerfile:1

# ============ BUILD STAGE ============
FROM python:3.10-slim AS builder

RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential git git-lfs pkg-config clang libclang-dev \
    zlib1g-dev libbz2-dev liblzma-dev libcurl4-openssl-dev libssl-dev \
    curl && rm -rf /var/lib/apt/lists/*

# Install Rust
RUN curl https://sh.rustup.rs -sSf | sh -s -- -y
ENV PATH="/root/.cargo/bin:${PATH}"

# Install maturin with patchelf support
RUN pip install --no-cache-dir "maturin[patchelf]" uv

WORKDIR /build

# Copy project files (assumes LFS files are already checked out locally)
# If building from CI, ensure `git lfs pull` was run before docker build
COPY pyproject.toml README.md LICENSE ./
COPY rust/ rust/
COPY src/ src/

# The commit the image is built from, and whether it had uncommitted changes, for
# `_core.build_info()` (rust/build.rs): an installed package has no git to read, and a PON
# built with it records this commit (#99). A release passes
# `--build-arg KREWLYZER_BUILD_COMMIT=<sha> --build-arg KREWLYZER_BUILD_DIRTY=false`; the build
# stops on a commit given without `true` or `false` for the second, so no tree is called clean
# by default. A build passing neither reports none, and build-pon refuses to run from it, and
# donors made by it. Docker passes both to the RUN below.
ARG KREWLYZER_BUILD_COMMIT=""
ARG KREWLYZER_BUILD_DIRTY=""

# Build the wheel
RUN maturin build --release --out /wheels --manifest-path rust/Cargo.toml

# ============ RUNTIME STAGE ============
FROM python:3.10-slim AS runtime

# OCI Labels for GitHub Container Registry
LABEL org.opencontainers.image.title="krewlyzer"
LABEL org.opencontainers.image.description="A comprehensive toolkit for ctDNA fragmentomics analysis from GRCh37 aligned BAM files"
LABEL org.opencontainers.image.url="https://github.com/msk-access/krewlyzer"
LABEL org.opencontainers.image.source="https://github.com/msk-access/krewlyzer"
LABEL org.opencontainers.image.vendor="MSK-ACCESS"
LABEL org.opencontainers.image.licenses="AGPL-3.0"
LABEL org.opencontainers.image.authors="Ronak Shah <shahr2@mskcc.org>"

# Runtime dependencies only (amd64 has pre-built wheels)
# procps and bash are required for Nextflow task metrics and shell execution
RUN apt-get update && apt-get install -y --no-install-recommends \
    libcurl4 libssl3 zlib1g libbz2-1.0 liblzma5 \
    procps bash && \
    rm -rf /var/lib/apt/lists/*

COPY --from=builder /wheels/*.whl /tmp/
RUN pip install --no-cache-dir /tmp/*.whl && rm /tmp/*.whl

# Bundle data files (excluded from wheel to keep PyPI <100MB, but Docker includes them)
# Copy data to installed package location
COPY --from=builder /build/src/krewlyzer/data/ /usr/local/lib/python3.10/site-packages/krewlyzer/data/

ENTRYPOINT ["krewlyzer"]
CMD ["--help"]
