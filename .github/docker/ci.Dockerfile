# syntax=docker/dockerfile:1

# ------------------------------------------------------------------------------
# oomph-lib ci image
#
# Provides a reproducible Linux build environment for an oomph-lib base image.
# ------------------------------------------------------------------------------
ARG UBUNTU_VERSION=24.04
ARG UBUNTU_DIGEST=sha256:541f4bc68ba6724c7bbf055e3f8e9fd1be134f690a5521a22e7904249ed82f09

FROM ubuntu:${UBUNTU_VERSION}@${UBUNTU_DIGEST} AS base

# OCI labels
ARG VCS_REF
ARG BUILD_DATE
ARG VCS_URL="https://github.com/oomph-lib/oomph-lib"

LABEL org.opencontainers.image.title="oomph-lib CI image"
LABEL org.opencontainers.image.description="Reproducible Linux CI toolchain for oomph-lib self-tests."
LABEL org.opencontainers.image.source="${VCS_URL}"
LABEL org.opencontainers.image.revision="${VCS_REF}"
LABEL org.opencontainers.image.created="${BUILD_DATE}"
LABEL org.opencontainers.image.licenses="BSD-3-Clause"

# Environment configuration
ENV DEBIAN_FRONTEND=noninteractive
ENV LANG=C.UTF-8
ENV LC_ALL=C.UTF-8
ENV TZ=Etc/UTC

# [LAYER] - Packages
FROM base AS packages

# Copy package manifest first to maximize build cache reuse and create a simple mechanism to update base images without a large inline run cmd.
COPY .github/docker/apt-packages/ci.txt /tmp/ci-packages.txt

# Update package indexes and install packages in the same layer...
RUN apt-get update \
    && grep -v '^#' /tmp/ci-packages.txt | grep -v '^[[:space:]]*$' | xargs apt-get install -y --no-install-recommends \
    && rm -rf /var/lib/apt/lists/* \
    && rm /tmp/ci-packages.txt


# [Tooling layer]
FROM packages AS tooling

# Create a directory for recording tool versions at build time
RUN mkdir -p /opt/oomph-ci

# Write tool versions in /opt/oomph-ci/versions.txt
RUN set -e; \
    echo "# oomph-lib CI image tool versions" > /opt/oomph-ci/versions.txt; \
    echo "" >> /opt/oomph-ci/versions.txt; \
    echo "## OS Release" >> /opt/oomph-ci/versions.txt; \
    cat /etc/os-release >> /opt/oomph-ci/versions.txt; \
    echo "" >> /opt/oomph-ci/versions.txt; \
    echo "## Architecture" >> /opt/oomph-ci/versions.txt; \
    uname -m >> /opt/oomph-ci/versions.txt; \
    echo "" >> /opt/oomph-ci/versions.txt; \
    echo "## Compilers" >> /opt/oomph-ci/versions.txt; \
    gcc --version | head -n1 >> /opt/oomph-ci/versions.txt; \
    g++ --version | head -n1 >> /opt/oomph-ci/versions.txt; \
    gfortran --version | head -n1 >> /opt/oomph-ci/versions.txt; \
    echo "" >> /opt/oomph-ci/versions.txt; \
    echo "## Build tools" >> /opt/oomph-ci/versions.txt; \
    cmake --version | head -n1 >> /opt/oomph-ci/versions.txt; \
    ninja --version >> /opt/oomph-ci/versions.txt; \
    make --version | head -n1 >> /opt/oomph-ci/versions.txt; \
    echo "" >> /opt/oomph-ci/versions.txt; \
    echo "## Python" >> /opt/oomph-ci/versions.txt; \
    python3 --version >> /opt/oomph-ci/versions.txt; \
    echo "" >> /opt/oomph-ci/versions.txt; \
    echo "## MPI" >> /opt/oomph-ci/versions.txt; \
    if command -v mpicxx &>/dev/null; then \
      mpicxx --version | head -n1 >> /opt/oomph-ci/versions.txt; \
    fi; \
    echo "" >> /opt/oomph-ci/versions.txt; \
    echo "## Caching" >> /opt/oomph-ci/versions.txt; \
    ccache --version | head -n1 >> /opt/oomph-ci/versions.txt; \
    echo "" >> /opt/oomph-ci/versions.txt; \
    echo "## OpenBLAS" >> /opt/oomph-ci/versions.txt; \
    dpkg -l | grep -i openblas >> /opt/oomph-ci/versions.txt || echo "OpenBLAS will be built from source"; \
    echo "" >> /opt/oomph-ci/versions.txt; \
    echo "## Utilities" >> /opt/oomph-ci/versions.txt; \
    git --version >> /opt/oomph-ci/versions.txt; \
    echo "" >> /opt/oomph-ci/versions.txt; \
    echo "## Image source revision" >> /opt/oomph-ci/versions.txt; \
    echo "${VCS_REF:-unknown}" >> /opt/oomph-ci/versions.txt

# [LAYER] - User
FROM tooling AS user

# Create non-root oomphci user with stable ID's accross builds.
RUN groupadd -g 1001 oomphci \
    && useradd -u 1001 -g 1001 -m -s /bin/bash oomphci

# The repository is bind-mounted into the container rather than copied into the
# image, so its ownership and directory modes come from the host. oomphci needs to
# be able to create build/, install/ and CMakeUserPresets.json inside that tree,
# so the start-up wrapper in the final stage makes the workspace group-writable
# and, when it has the privileges, hands group ownership to oomphci.

# Set the default work directory for ci runner.
WORKDIR /workspace

# ccache defaults its cache to $HOME/.cache/ccache, which for the oomphci user is
# not writable once the repository is mounted. Point it at a directory owned by
# oomphci so '--enable-ccache' works without the caller passing CCACHE_DIR.
ENV CCACHE_DIR=/var/cache/ccache \
    CCACHE_NOHASHDIR=true \
    CCACHE_COMPRESS=true

# Create the cache directory and hand it to oomphci.
RUN mkdir -p "${CCACHE_DIR}" \
    && chown -R oomphci:oomphci "${CCACHE_DIR}" \
    && chmod -R 775 "${CCACHE_DIR}"

# Make /workspace itself group-writable with the setgid bit, so anything created
# directly in it inherits an owner group oomphci can write to.
RUN chown -R oomphci:oomphci /workspace \
    && chmod 2775 /workspace


# [LAYER] - Prepare the workspace entrypoint and run the build-time smoke test.
FROM user AS smoke-test

# Copy smoke test script
COPY .github/docker/smoke-test.sh /opt/oomph-ci/smoke-test.sh

# Make it executable
RUN chmod +x /opt/oomph-ci/smoke-test.sh

# Run the smoke test as the non-root user
USER oomphci
RUN /opt/oomph-ci/smoke-test.sh


# [LAYER] - Final image.
#
# A bind-mounted repository carries the host's ownership and directory modes, so
# the permissions needed for a non-root build are applied at container start
# instead of being baked into an image layer.
FROM user AS final

# Copy smoke test script (for use after build)
COPY .github/docker/smoke-test.sh /opt/oomph-ci/smoke-test.sh
RUN chmod +x /opt/oomph-ci/smoke-test.sh

# Copy the start-up wrapper, which runs as root and then re-execs the real command
# as oomphci once the workspace permissions have been settled.
COPY .github/docker/entrypoint.sh /opt/oomph-ci/entrypoint.sh
RUN chmod +x /opt/oomph-ci/entrypoint.sh

# The wrapper repairs the bind-mounted workspace (which may be owned by an
# unrelated host uid) and then drops back to the unprivileged oomphci user, so it
# has to start as root. The image still defaults to oomphci for any process
# started directly, and the wrapper re-execs the command as oomphci.
USER root

ENTRYPOINT ["/opt/oomph-ci/entrypoint.sh"]

# Default user for everything the entrypoint execs.
ENV OOMPH_RUN_USER=oomphci

# Default command: print versions (non-destructive)
CMD ["cat", "/opt/oomph-ci/versions.txt"]
