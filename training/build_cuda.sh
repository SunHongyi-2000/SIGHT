#!/usr/bin/env bash
# Run from anywhere. Set SIGHT_WALK_LIB to build outside the source tree.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
compiler="${NVCC:-nvcc}"
arch="${CUDA_ARCH:-native}"
output="${SIGHT_WALK_LIB:-$here/walk.so}"
"$compiler" -O3 -arch="$arch" --shared -Xcompiler=-fPIC "$here/walk.cu" -o "$output"
