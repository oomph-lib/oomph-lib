#!/bin/bash
set -euo pipefail

/opt/oomph-ci/smoke-test.sh

# Check that oomphci can write to the cache and report only this build's calls.
ccache --zero-stats

# Build and install oomph-lib with the serial OpenBLAS/SuperLU toolchain.
# Leave MPI and the larger optional dependencies to the full self-test matrix.
python3 oomph_build.py \
    --enable-ccache \
    --OOMPH_ENABLE_MPI=OFF \
    --ext-OOMPH_BUILD_OPENBLAS=ON \
    --ext-OOMPH_BUILD_SUPERLU=ON \
    --ext-OOMPH_BUILD_SUPERLU_DIST=OFF \
    --ext-OOMPH_BUILD_CGAL=OFF \
    --ext-OOMPH_BUILD_MUMPS=OFF \
    --ext-OOMPH_BUILD_HYPRE=OFF \
    --ext-OOMPH_BUILD_TRILINOS=OFF

# Configure against the installed library, as a downstream project would.
cmake -G Ninja -S demo_drivers -B demo_drivers/build \
    -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER_LAUNCHER=ccache

# CTest builds the selected driver before validation. Fail if it is renamed
# or no longer registered, rather than passing without running a test.
ctest --test-dir demo_drivers/build --no-tests=error --output-on-failure \
    -R '^advection_diffusion\.two_d_adv_diff_SUPG$'
ccache --show-stats
