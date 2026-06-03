#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
SRC="$ROOT/src/sota_dumezy2025"
BUILD="$SRC/build_artifact"
OPENFHE_DIR="${OpenFHE_DIR:-$ROOT/third_party/openfhe-1.4.0-install/lib/OpenFHE}"

cmake -S "$SRC" -B "$BUILD" \
  -DCMAKE_BUILD_TYPE=Release \
  -DOpenFHE_DIR="$OPENFHE_DIR"

cmake --build "$BUILD" --parallel "${JOBS:-64}"
