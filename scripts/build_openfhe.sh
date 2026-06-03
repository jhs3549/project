#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
SRC="$ROOT/third_party/openfhe-1.4.0"
BUILD="$SRC/build_artifact"
PREFIX="$ROOT/third_party/openfhe-1.4.0-install"

cmake -S "$SRC" -B "$BUILD" \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_INSTALL_PREFIX="$PREFIX" \
  -DBUILD_BENCHMARKS=OFF \
  -DBUILD_UNITTESTS=OFF \
  -DBUILD_EXTRAS=OFF \
  -DWITH_NATIVEOPT=ON \
  -DNATIVE_SIZE=64

cmake --build "$BUILD" --parallel "${JOBS:-64}" --target install
