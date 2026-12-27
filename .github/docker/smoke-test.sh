#!/bin/bash

set -e
echo "Smoke test baked image....."

FAILURES=0
echo "## Compiler versions"
gcc --version | head -n1
g++ --version | head -n1
gfortran --version | head -n1
echo ""

echo "## CMake"
cmake --version | head -n1
echo ""

echo "## Ninja"
ninja --version
echo ""

echo "## Python"
python3 --version
echo ""

echo "## OpenMPI"
if command -v mpicxx &>/dev/null; then
    mpicxx --version | head -n1
else
    echo "WARNING: mpicxx not found"
    FAILURES=$((FAILURES + 1))
fi
echo ""

echo "## ccache"
ccache --version | head -n1
echo ""

echo "## Architecture"
ARCH=$(uname -m)
echo "Detected: $ARCH"
if [ "$ARCH" = "x86_64" ]; then
    echo "rchitecture is as expected (x86_64)"
elif [ "$ARCH" = "aarch64" ]; then
    echo "Architecture is aarch64"
else
    echo "WARNING: Unexpected architecture: $ARCH"
fi

echo "## cmake --help"
if cmake --help >/dev/null 2>&1; then
    echo "✓ cmake --help succeeded"
else
    echo "✗ cmake --help failed"
    FAILURES=$((FAILURES + 1))
fi
echo ""


rm -rf "$TMPDIR"

if [ $FAILURES -eq 0 ]; then
    echo "All smoke tests passed..."
    exit 0
else
    echo "✗ $FAILURES smoke tests failed"
    exit 1
fi
