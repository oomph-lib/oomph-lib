#!/bin/bash
set -euo pipefail

/opt/oomph-ci/docs-smoke-test.sh

cmake -G Ninja -S doc -B doc/build
cmake --build doc/build

touch doc/doc.txt

cmake --build doc/build
cmake --build doc/build --target clean

untracked=$(git ls-files --others --directory --exclude-standard -- doc demo_drivers)

if [ -n "$untracked" ]; then
    echo "Unexpected files after cleaning the documentation:"
    echo "$untracked"
    exit 1
fi
