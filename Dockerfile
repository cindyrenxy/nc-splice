# nc-splice: single image containing every tool the workflow needs.
#
# The image holds SOFTWARE ONLY. The repository, references, FASTQs, indexes,
# intermediates and results are bind-mounted at run time (see README "Reproducibility & Quick Start").
#
# Build (native architecture of the host):
#   docker build -t nc-splice:dev .
# Build for EC2 x86_64 from an Apple Silicon Mac (slow: emulated compile):
#   docker build --platform linux/amd64 -t nc-splice:dev-amd64 .
#
# Supported platforms: linux/amd64 (EC2 x86_64), linux/arm64 (Apple Silicon, Graviton).
# Tool versions are identical on both; see envs/nc-splice.linux-*.lock.

ARG BUILDER_IMAGE=debian:bookworm-20250428-slim
ARG RUNTIME_IMAGE=mambaorg/micromamba:2.3.3-debian12-slim

########################################################################
# Stage 1: build TieBrush / TieCov from a pinned commit (static binaries)
########################################################################
FROM ${BUILDER_IMAGE} AS tiebrush-build

# TieBrush 0.0.7 (tag object 80a8e2d -> commit below). No bioconda package exists.
ARG TIEBRUSH_REPO=https://github.com/alevar/tiebrush.git
ARG TIEBRUSH_COMMIT=e209a95fc0fe9e2b27da6c3a52ab27839de53ac4

RUN apt-get update \
 && apt-get install -y --no-install-recommends \
        ca-certificates git cmake make g++ autoconf automake \
        zlib1g-dev libbz2-dev liblzma-dev \
 && rm -rf /var/lib/apt/lists/*

RUN git clone "${TIEBRUSH_REPO}" /src/tiebrush \
 && cd /src/tiebrush \
 && git checkout "${TIEBRUSH_COMMIT}" \
 && git submodule update --init --recursive \
 && cmake -DCMAKE_BUILD_TYPE=Release -DTIEBRUSH_STATIC_BUILD=1 . \
 # Serial make: parallel make breaks in the nested libBigWig ExternalProject
 # ("write jobserver: Bad file descriptor") when cross-building under emulation.
 && make \
 && install -m 0755 tiebrush tiecov /usr/local/bin/ \
 && /usr/local/bin/tiebrush --version

########################################################################
# Stage 2: runtime = micromamba + locked conda env + TieBrush binaries
########################################################################
FROM ${RUNTIME_IMAGE}

# Set automatically by BuildKit: amd64 | arm64
ARG TARGETARCH

COPY --chown=$MAMBA_USER:$MAMBA_USER envs/nc-splice.linux-${TARGETARCH}.lock /tmp/env.lock
RUN micromamba install -y -n base -f /tmp/env.lock \
 && micromamba clean --all --yes \
 && rm /tmp/env.lock

COPY --from=tiebrush-build /usr/local/bin/tiebrush /usr/local/bin/tiecov /usr/local/bin/

# Channel config for conda (used by Snakemake for env hashing, and by --use-conda
# if ever run inside the container): same channels as envs/nc-splice.yaml, strict.
RUN printf 'channels:\n  - conda-forge\n  - bioconda\nchannel_priority: strict\n' > /opt/conda/.condarc

# Headless plotting; writable caches for any --user UID (EC2 bind mounts).
ENV MPLBACKEND=Agg \
    MPLCONFIGDIR=/tmp/matplotlib \
    XDG_CACHE_HOME=/tmp/.cache \
    HOME=/tmp \
    LC_ALL=C.UTF-8 \
    LANG=C.UTF-8

WORKDIR /work
# The micromamba base image ENTRYPOINT activates the env; default to a shell.
CMD ["bash"]
