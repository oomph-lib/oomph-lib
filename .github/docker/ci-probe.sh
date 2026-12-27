#!/bin/bash
set -euo pipefail

/opt/oomph-ci/smoke-test.sh
ccache --zero-stats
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

cmake -G Ninja -S demo_drivers -B demo_drivers/build \
    -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER_LAUNCHER=ccache
ctest --test-dir demo_drivers/build --no-tests=error --output-on-failure \
    -R '^advection_diffusion\.two_d_adv_diff_SUPG$'
ccache --show-stats
