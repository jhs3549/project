Raw full-length development logs are intentionally not part of this anonymous
artifact. The repository keeps the paper-facing tables under
`results/paper_tables/`, selected compact measured anchors under this directory,
and the C++ drivers needed to regenerate the main rows.

Development-only logs and draft diagnostics that did not feed the submitted
tables are not included in this upload package.

The composed rows with positive mismatches that are actually used in the paper
remain visible in `e2_wider_digit_latency.csv` and `e2_k_ablation.csv` with their
`matched` or `unmatched` tier labels.

`e1b_standalone_qam_exact_decode.csv` is included because the paper cites the
standalone `k=8` exact-decode anchor as evidence that the composed-arm fidelity
gap at larger `b` is outside the standalone QAM inner.

`e6_heavytail_generated.csv` is the compact output produced by
`scripts/run_e6_heavytail.py`; it records the distribution-level stress check
used for the paper-facing E6 summary table.
