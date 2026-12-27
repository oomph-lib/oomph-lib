# Containerization design decisions and patterns

1. **CI Image** (`oomph-ci`) - Toolchain for self-tests and third-party library builds, a standard runner image to cache underlying system depedencies in continuous integration to reduce laterncy and improve pinning accross the project.
2. **Docs Image** (`oomph-docs`) - Documentation build environment with TeX Live and Doxygen, again with the sole purpose of caching and layering depedencies instead of pulling them each time. 

Both images are built from a pinned Ubuntu 24.04 base (pinned by digest for reproducibility and to prevent supply chain attacks), this is pinned using `UBUNTU_DIGEST` Docker ARG and is common accross both images. 


### Build the CI Image locally with contextual args. 

```bash
docker buildx build \
  --platform linux/amd64 \
  --load \
  -f .github/docker/ci.Dockerfile \
  --build-arg VCS_REF=$(git rev-parse HEAD) \
  --build-arg BUILD_DATE=$(date -u +"%Y-%m-%dT%H:%M:%SZ") \
  -t oomph-ci:local \
  .
```

### Build the Docs Image locally. 

```bash
docker buildx build \
  --platform linux/amd64 \
  --load \
  -f .github/docker/docs.Dockerfile \
  --build-arg VCS_REF=$(git rev-parse HEAD) \
  --build-arg BUILD_DATE=$(date -u +"%Y-%m-%dT%H:%M:%SZ") \
  -t oomph-docs:local \
  .
```

### Test the Images

```bash
# Run CI smoke test when contributing changes to CI.
docker run --rm oomph-ci:local /opt/oomph-ci/smoke-test.sh

# Run docs smoke test
docker run --rm oomph-docs:local /opt/oomph-ci/docs-smoke-test.sh
```

## Usage

### Self-Test Workflow (MPI=OFF, TPL=OFF)

```bash
docker run --rm \
  -v "$(pwd)":/workspace \
  oomph-ci:local \
  /bin/bash -c "cd /workspace && \
    python3 oomph_build.py \
      --enable-ccache \
      --OOMPH_ENABLE_MPI=OFF \
      --ext-OOMPH_BUILD_OPENBLAS=ON \
      --ext-OOMPH_BUILD_CGAL=ON \
      --no-build-oomph \
      --verbose"
```

### Self-Test Workflow (MPI=ON, TPL=ON)

```bash
docker run --rm \
  -v "$(pwd)":/workspace \
  oomph-ci:local \
  /bin/bash -c "cd /workspace && \
    python3 oomph_build.py \
      --enable-ccache \
      --OOMPH_ENABLE_MPI=ON \
      --ext-OOMPH_BUILD_OPENBLAS=ON \
      --ext-OOMPH_BUILD_CGAL=ON \
      --ext-OOMPH_BUILD_SUPERLU_DIST=ON \
      --ext-OOMPH_BUILD_HYPRE=ON \
      --ext-OOMPH_BUILD_MUMPS=ON \
      --ext-OOMPH_BUILD_TRILINOS=ON \
      --no-build-oomph \
      --verbose"
```

### Documentation Build

```bash
docker run --rm \
  -v "$(pwd)":/workspace \
  oomph-docs:local \
  /bin/bash -c "cd /workspace/doc && \
    cmake -G Ninja -B build && \
    cmake --build build"
```

### Interactive Shell

```bash
# CI image
docker run --rm -it oomph-ci:local /bin/bash

# Docs image
docker run --rm -it oomph-docs:local /bin/bash
```

## Base Image Policy

Both images use:
- **Base**: `ubuntu:24.04`
- **Digest**: `sha256:541f4bc68ba6724c7bbf055e3f8e9fd1be134f690a5521a22e7904249ed82f09`

The base image is pinned by digest for reproducibility. To update:

```bash
docker pull ubuntu:24.04
docker inspect ubuntu:24.04 --format '{{.RepoDigests}}'
```

Then update the `UBUNTU_DIGEST` ARG in both Dockerfiles. In future this can be further automated, with a Trivy scan of the image, running tests on a new base image (to build confidence in the underlying base package/kernal stack) and its compatability with `oomph-lib`.

This can be done with tools such as Mend Renovate at zero cost in future see; https://github.com/renovatebot/renovate, a Renovate trigger would bump the image on a branch, trigger self-tests with the newly introduced depedency update ready for review by a human removing the TOIL of managing underlying deps in the build chain. 

## Dockerfile explained

### Layer Strategy

1. **Base**: Pinned Ubuntu image with OCI labels
2. **Packages**: Copy package manifest first, then install (cache-friendly way)
3. **Tooling**: Record versions in `/opt/oomph-ci/versions.txt`.
4. **User**: Create non-root `oomphci` user (UID/GID 1001)
5. **Smoke-test**: Run validation of installed deps. 
6. **Final**: Default user and command. 

### Key Features

- Package manifests in `.github/docker/apt-packages/` for easy review
- Smoke tests validate all tools at build time (of the image not the lib)
- No repository source in image (mounted at runtime per build))
- BuildKit compatible with cache mounts supported

### Caching

Images are designed for optimal Docker layer caching:
- Package manifests copied before installation
- Source code changes don't invalidate toolchain layer
- Only base, package list, or tooling changes trigger rebuilds

## Smoke Tests

Both images include smoke tests that run at build time:

## Notes

### Non-Root User

Both images create a non-root user `oomphci` with UID/GID 1001. The `/workspace` directory is owned by this user. When mounting the repository:

```bash
-v "$(pwd)":/workspace
```

The mounted directory will be accessible to the `oomphci` user.

### OpenBLAS

OpenBLAS is not installed from apt; it's built from source in `external_distributions/` as part of the TPL build. The CI image provides the build prerequisites.

### MUMPS Tarball

The MUMPS tarball is downloaded and cached by the GitHub Actions workflow, not baked into the image. This keeps the image size manageable.

## Maintenance

### Updating Packages

Edit the package manifests:
- `.github/docker/apt-packages/ci.txt`
- `.github/docker/apt-packages/docs.txt`

Then rebuild the images. Comments in the manifest files are preserved for documentation.

### Updating CMake Version

The current workflow uses `lukka/get-cmake@latest` with CMake ~3.24.0. Ubuntu 24.04 provides CMake 3.28.3, which is compatible. The image uses the Ubuntu-provided CMake. This uses a non-pinned action which is not safe, this will be refactored in a future PR and can be deferred into an abstract action workflow for 'setup' once I get to that, keeping things dry.

### Updating Base Image

1. Pull the latest Ubuntu 24.04 image from Dockerhub. 
2. Get the new digest from inspecting the image (in Docker desktop or via CLI.)
3. Update `UBUNTU_DIGEST` in both Dockerfiles to bump the ARG value.
4. Rebuild and test locally and raise a PR.
