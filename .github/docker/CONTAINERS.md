# CI and documentation images

Both `linux/amd64` images use the same Ubuntu 24.04 base pinned by digest.
They contain tools, not a checkout of oomph-lib. Run the examples from the
repository root.

Dockerfiles and package manifests live here. The entrypoint, build probes,
and smoke tests live in [`.github/scripts/docker`](../scripts/docker).

| Image | Purpose |
| --- | --- |
| `ghcr.io/oomph-lib/oomph-ci` | GCC, G++, GFortran, CMake, Ninja, OpenMPI and ccache for library builds and self-tests |
| `ghcr.io/oomph-lib/oomph-docs` | Compilers, CMake, Ninja, Doxygen, TeX Live and Ghostscript for documentation |

## Build and publish in GitHub Actions

[CI images](../workflows/ci-images.yaml) runs for pull requests and pushes to
`main` that change `.github/docker/**`, `.github/scripts/docker/**`,
`.dockerignore` or the workflow itself.
Use **Run workflow** to rebuild both images without the layer cache, for
example to refresh apt packages without changing the manifests.

Each matrix job builds one image, runs its smoke test and exercises the
entrypoint against the checkout. The CI probe builds OpenBLAS and SuperLU
from source, installs oomph-lib with MPI off and ccache enabled, then runs
`advection_diffusion.two_d_adv_diff_SUPG` with CTest. The docs probe runs
a full build, touches `doc/doc.txt`, rebuilds incrementally, cleans and
checks for untracked files under `doc/` and `demo_drivers/`.

Only pushes and manual runs on `main` publish. After **both** probes pass,
the publish jobs load the tested images from short-lived workflow artifacts
and push `sha-<full commit SHA>` and `latest` to GHCR using `GITHUB_TOKEN`.
Only those jobs have `packages: write`. Pull requests and manual runs on
other branches do not log in or push. Use a digest to pin an exact image;
rebuilding the same commit can pick up newer apt packages.

## Build locally

```bash
for image in ci docs; do
  docker buildx build --platform linux/amd64 --load \
    -f ".github/docker/$image.Dockerfile" \
    --build-arg VCS_REF="$(git rev-parse HEAD)" \
    --build-arg BUILD_DATE="$(date -u +%FT%TZ)" \
    -t "oomph-$image:local" . || break
done
```

## Run locally

Without a command, each image prints `/opt/oomph-ci/versions.txt`. To check
the tools without mounting a repository:

```bash
docker run --rm oomph-ci:local /opt/oomph-ci/smoke-test.sh
docker run --rm oomph-docs:local /opt/oomph-ci/docs-smoke-test.sh
```

Use a **fresh checkout** for the build probes. They write to the source tree;
`oomph_build.py` rejects existing build and install directories by default in its own internal integration process.

```bash
docker run --rm -v "$PWD:/workspace" oomph-ci:local bash .github/scripts/docker/probes/ci.sh
docker run --rm -v "$PWD:/workspace" oomph-docs:local bash .github/scripts/docker/probes/docs.sh
```

For an interactive shell, replace `bash .github/scripts/docker/probes/ci.sh` with
`bash` and add `-it` to `docker run`. To build documentation without cleaning
the results:

```bash
docker run --rm -v "$PWD:/workspace" oomph-docs:local \
  bash -ec 'cmake -G Ninja -S doc -B doc/build && cmake --build doc/build'
```

## Maintenance

- Edit [ci.txt](apt-packages/ci.txt) or [docs.txt](apt-packages/docs.txt)
  for system packages.

  Use one package per line and `#` at the start of
  comment lines. Each image caches its package layer separately, before
  recording the build date and revision.
- OpenBLAS and other third-party libraries are not baked into the CI image.
  For MPI builds with MUMPS, see the [Ubuntu self-tests](../workflows/self-tests-ubuntu.yaml)
  for the tarball cache and `--ext-OOMPH_MUMPS_TARBALL_PATH` option.
- To update the base, run `docker buildx imagetools inspect ubuntu:24.04`,
  copy the top-level digest into `UBUNTU_DIGEST` in both Dockerfiles and
  rerun both probes. This can be superceeded by a Renovate mend implementation in future.
