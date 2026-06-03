#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
QBUILD="$ROOT/src/qam-fbt/build_artifact"
SBUILD="$ROOT/src/sota_dumezy2025/build_artifact"

ctest --test-dir "$QBUILD" --output-on-failure

"$QBUILD/test_qam_standalone_hom_smoke" 14 33002
"$SBUILD/common/test_e8_multiring_lifter_k4_k8"
"$SBUILD/common/test_e8_multiring_lifter_k8_angle_from_ring"
"$SBUILD/common/test_qam_multiring_slots_mvb_smoke"
