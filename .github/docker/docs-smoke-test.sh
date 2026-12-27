#!/bin/bash
set -eo pipefail

FAILURES=0

echo "## CMake"
cmake --version | head -n1
echo ""

echo "## Ninja"
ninja --version
echo ""

echo "## Doxygen"
doxygen --version
echo ""

echo "## LaTeX tools"
kpsewhich listofitems.sty
if command -v latexmk &>/dev/null; then
    latexmk --version | head -n1
    echo "✓ latexmk found"
else
    echo "✗ latexmk not found"
    FAILURES=$((FAILURES + 1))
fi

if command -v pdflatex &>/dev/null; then
    pdflatex --version | head -n1
    echo "✓ pdflatex found"
else
    echo "✗ pdflatex not found"
    FAILURES=$((FAILURES + 1))
fi
echo ""

echo "## Python"
python3 --version
echo ""

echo "## git"
git --version
echo ""

echo "## Architecture"
ARCH=$(uname -m)
echo "Detected: $ARCH"
if [ "$ARCH" = "x86_64" ]; then
    echo "Architecture is as expected (x86_64)"
elif [ "$ARCH" = "aarch64" ]; then
    echo "Architecture is aarch64"
else
    echo "WARNING: Unexpected architecture: $ARCH"
fi
echo ""

echo "## cmake --help"
if cmake --help >/dev/null 2>&1; then
    echo "✓ cmake --help succeeded"
else
    echo "✗ cmake --help failed"
    FAILURES=$((FAILURES + 1))
fi
echo ""

if [ $FAILURES -eq 0 ]; then
    echo "All documentation smoke tests passed"
    exit 0
else
    echo "$FAILURES documentation smoke test(s) failed"
    exit 1
fi
