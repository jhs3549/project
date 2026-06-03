# Artifact Manifest

## Scope

This upload package is the cleaned anonymous artifact corresponding to the
frozen submitted compressed paper `main_s_v7.tex`. It keeps only the material
needed to rebuild the experiment drivers and inspect the rows reported in the
paper.

## Included

- `third_party/openfhe-1.4.0/`: pinned OpenFHE source tree used by the
  experiments. Build products and git history are removed.
- `src/qam-fbt/`: QAM-FBT geometry, radial/angular selectors, multi-ring
  lifting, standalone EvalLUT, selected unit tests, and final standalone
  experiment drivers.
- `src/sota_dumezy2025/`: faithful CMT-FBT outer, AKP baseline harness,
  `QAM_MULTIRING_CORE` composed backend, selected E2/E4/E8 drivers.
  The composed backend uses multi-ring QAM for the delta branch and the
  P1-alt update form for the FDD quotient-update path.
- The author implementation is C++ and links OpenFHE 1.4.0.
- `results/paper_tables/`: compact CSV representation of the paper's reported
  results.
- `results/raw/`: selected compact raw anchors plus raw-log policy notes.
- `scripts/`: build, smoke-run, table-check, and estimator-rerun helpers.
- `environment.lock`: anonymous version/toolchain lock for OpenFHE and the
  security-estimator environment.
- `LICENSE`: license for author-created artifact files; third-party materials
  retain their own licenses.

## Excluded

- Local build directories and installed libraries.
- Git metadata from vendored dependencies.
- Exploratory backend variants and diagnostics not used in the final paper.
- Implementation debugging paths that did not feed the submitted tables.
- Exploratory and draft result tables not used in the submitted paper.
- Old top-level progress reports and planning documents.

## Mapping to Paper Experiments

| Paper item | Artifact path |
| --- | --- |
| E0 distance-first margin | `src/qam-fbt/experiments/e0_margin.cpp`, `e0_sigma_measure.cpp`, `results/paper_tables/e0_margin_capacity.csv` |
| E1 standalone QAM-FBT | `src/qam-fbt/tests/test_qam_standalone_hom_smoke.cpp`, `src/qam-fbt/experiments/e1_standalone_to_knee.cpp`, `src/qam-fbt/experiments/e1_baseline_akp.cpp`, `results/paper_tables/e1_standalone.csv` |
| E1b standalone exact-decode anchor | `results/raw/e1b_standalone_qam_exact_decode.csv` |
| E2 composed wider-digit sweep | `src/sota_dumezy2025/common/test_qam_multiring_slots_mvb_smoke.cpp`, `results/paper_tables/e2_wider_digit_latency.csv` |
| E2 k-ablation | same driver with `--kablate` / `--kablate2`, `results/paper_tables/e2_k_ablation.csv` |
| E3 RAM accounting | same composed driver with `--rampeek`, `results/paper_tables/e3_ram_summary.csv` |
| E4 op-count sanity | `src/sota_dumezy2025/common/test_e2_r5_reportable_sweep.cpp` |
| E5 iso-security | `results/paper_tables/e5_isosecurity_summary.csv`, `scripts/check_e5_isosecurity.py`, `scripts/run_e5_lattice_estimator.sage`, `environment.lock` |
| E6 heavy-tail robustness | `results/paper_tables/e6_heavytail_summary.csv`, `results/raw/e6_heavytail_generated.csv`, `scripts/run_e6_heavytail.py` |
| E7 Area-Law / rbd | `src/qam-fbt/experiments/e7_rbd_sweep_e5_cross.cpp`, `results/paper_tables/e7_area_law_rbd.csv` |
| E8 lifter | `src/sota_dumezy2025/common/test_e8_multiring_lifter_k4_k8.cpp`, `test_e8_multiring_lifter_k8_angle_from_ring.cpp`, `results/paper_tables/e8_lifter.csv` |
| E9 complexity model | `results/paper_tables/e9_ratio_fit.csv`, `e9_projection.csv`, `scripts/fit_e9_ratio.py` |

## Fidelity Tiers

The artifact preserves the paper's distinction between `exact`, `matched`, and
`unmatched` rows. In particular, `b=8` and `b=9` composed rows are included only
as timing-trend references and are not correctness-preserving anchors.
