# QAM-FBT Anonymous Artifact

This repository contains the artifact for the frozen submitted paper
**Distance-First Constellation Shaping for Iso-Secure CKKS Functional
Bootstrapping**.

The artifact is intentionally scoped to the experiments and tables used in the
paper. Exploratory runs, draft diagnostics, build products, and installed
binaries are excluded.

All author implementation code under `src/` is C++ and builds against
OpenFHE 1.4.0. No Go or Lattigo implementation is used in this artifact.

## Layout

```text
.
├── src/
│   ├── qam-fbt/              # QAM-FBT standalone inner, geometry, lifter, tests
│   └── sota_dumezy2025/      # faithful CMT-FBT outer and composed drivers
├── third_party/
│   └── openfhe-1.4.0/        # pinned OpenFHE 1.4.0 source used by the runs
├── results/
│   ├── paper_tables/         # CSV tables matching the paper's reported rows
│   ├── raw/                  # selected compact raw anchors and raw-log policy
│   └── figures/              # note on figure regeneration
├── scripts/
│   ├── build_openfhe.sh
│   ├── build_qam_fbt.sh
│   ├── build_sota.sh
│   ├── check_e5_isosecurity.py
│   ├── fit_e9_ratio.py
│   ├── run_e5_lattice_estimator.sage
│   ├── run_e6_heavytail.py
│   └── run_smoke_suite.sh
├── environment.lock
├── LICENSE
└── ARTIFACT_MANIFEST.md
```

## Quick Start

```bash
./scripts/build_openfhe.sh
./scripts/build_qam_fbt.sh
./scripts/build_sota.sh
./scripts/run_smoke_suite.sh
```

The long composed timing rows in the paper, especially the `b=8,9` and
k-ablation runs, can take tens of minutes to hours on a large CPU server. The
smoke suite checks the same code paths at smaller settings.

## Backend Scope

The retained composed backend `QAM_MULTIRING_CORE` uses the multi-ring QAM
evaluator for the CMT selector's delta branch. The FDD quotient-update branch
keeps the validated P1-alt `ct_modp_for_update` path so that
`EvalHomDecoding` receives the same level/scale contract used by the AKP and
P1-alt comparison arms. The reported composed rows should therefore be read as
multi-ring QAM delta integration under the existing FDD update contract.

## Lightweight Checks

```bash
./scripts/check_e5_isosecurity.py
./scripts/fit_e9_ratio.py
./scripts/run_e6_heavytail.py
```

These scripts validate the submitted E5 security table, recompute the E9
log-ratio fit from the E2 table, and replay the plain-arithmetic E6
heavy-tail stress check.

The full E5 lattice-estimator rerun is scripted separately because it requires
SageMath and the pinned estimator checkout recorded in `environment.lock`:

```bash
git clone https://github.com/malb/lattice-estimator third_party/lattice-estimator
git -C third_party/lattice-estimator checkout 6019056
sage -python ./scripts/run_e5_lattice_estimator.sage \
  --estimator third_party/lattice-estimator
```

## Paper Tables

The paper-facing tables are in `results/paper_tables/`.

- `e1_standalone.csv`: standalone QAM-FBT structural/latency anchors.
- `e2_wider_digit_latency.csv`: composed wider-digit latency sweep.
- `e2_k_ablation.csv`: ring-count ablation at `b=7,8`.
- `e2_headline_ms_per_slot.csv`: headline ms/slot anchors.
- `e3_ram_summary.csv`: RAM accounting rows.
- `e5_isosecurity_summary.csv`: estimator-checked security anchors.
- `e7_area_law_rbd.csv`: Area-Law and `r_bd` sweep.
- `e8_lifter.csv`: multi-ring lifter validation.
- `e9_ratio_fit.csv`, `e9_projection.csv`: ratio-level model fit and projection.

Rows labelled `unmatched` are retained because they are explicitly reported in
the paper as timing-trend references, not as correctness-preserving speedup
anchors.

The selected E1b raw anchor used for the standalone `k=8` exact-decode claim is
included as `results/raw/e1b_standalone_qam_exact_decode.csv`.
