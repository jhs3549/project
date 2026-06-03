// akp_fbt_wrapper.h — paper-faithful AKP-FBT baseline (OpenFHE 1.4.0).
//
// OpenFHE 1.4.0 EvalFBTSetup/EvalFBT is
// algorithmically identical to AKP-FBT (DAPCCB25 §2.4 + Alg.1) and is
// the primitive used by the comparison baseline. This wrapper exposes
// a reusable single-LUT interface around that OpenFHE path.
//
// It follows the Table-A1 reproduction call sequence, with one explicit
// OpenFHE housekeeping step: ModReduce after the final scalar multiply
// under FIXEDMANUAL.
//
// CKKS parameters, key switching, scaling technique, secret distribution,
// and RNG seed are owned here to keep the baseline comparison fixed.

#pragma once
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

namespace qamfbt::baseline {

// AKP-FBT configuration. `log_p` selects a Dumezy 2025 Table-A1 row
// (log_Q, log_N, scaleTHI, logQBFV). order=1 gives first-order
// trigonometric Hermite interpolation (degree p−1), FIXEDMANUAL.
//   Supported log_p ∈ {1,2,4,6,8,10,12,14}.
struct AkpFbtConfig {
    std::uint32_t log_p       = 4;   // input digit bits  (P = 2^log_p)
    std::uint32_t order       = 1;   // Hermite interpolation order (=1 ⇒ deg p−1)
    std::uint64_t rng_seed    = 42;  // fixed for Rule 1 reproducibility
    std::uint32_t omp_threads = 0;   // 0 ⇒ leave OMP default (record it)
    // Table A1 fields below are auto-filled from log_p when 0.
    std::uint32_t log_Q       = 0;
    std::uint32_t log_N       = 0;
    std::uint32_t scaleTHI    = 0;
    std::uint32_t log_QBFV    = 0;
};

// Result of one standalone AKP-FBT evaluation of a LUT f: [0,P) → [0,P).
struct AkpFbtResult {
    bool   built        = false;  // OpenFHE context + EvalFBTSetup ok
    bool   ran          = false;  // EvalFBT executed + decrypted
    double setup_ms     = 0.0;
    double eval_ms      = 0.0;
    double max_abs_err  = 0.0;    // max |decoded − f(m)| over all m
    bool   exact        = false;  // max_abs_err == 0 (random-LUT gate)
    std::uint32_t mult_depth = 0;
    std::uint32_t ring_dim   = 0;
    // p·Q == q·P scaling-invariant check.
    bool   scaling_constraint_ok = false;
    // Non-empty if an OpenFHE exception was caught.
    std::string error;
};

// Evaluate LUT `f` on every input m ∈ [0, 2^log_p) via OpenFHE AKP-FBT.
// Correctness gate: caller compares max_abs_err.
//   - random LUT  : require result.exact (Re+round == f(m) exactly)
//   - known func   : require max_abs_err < 1.0/(2*POutput)
//
// Delegates to OpenFHE 1.4.0 and uses the akp_fbt_bench.cpp pipeline
// (EncryptCoeff -> ModSwitch -> convert -> EvalFBTSetup -> EvalFBT ->
// convert -> DecryptCoeff) plus the explicit post-multiply ModReduce.
AkpFbtResult RunStandaloneAkpFbt(const AkpFbtConfig& cfg,
                                 const std::function<std::int64_t(std::int64_t)>& f);

// Hard scaling invariant p·Q == q·P (self-contained integer check,
// usable without OpenFHE — see test_scaling_constraint).
bool CheckScalingConstraint(std::uint64_t p, std::uint64_t Q,
                            std::uint64_t q, std::uint64_t P);

// OpenFHE-lock introspection.
// Machine-checkable facts for the wrapper.
struct FidelityInfo {
    bool        openfhe_available   = false; // built with QAMFBT_WITH_OPENFHE
    std::string openfhe_version;             // OPENFHE_VERSION compile macro
    std::string linked_pke_path;             // dladdr-resolved libOPENFHEpke .so
    std::string expected_install;            // canonical 1.4.0 install prefix
    bool        link_path_ok        = false; // linked .so under expected_install
    bool        version_ok          = false; // version == "1.4.0"
    // AKP25 §2.2 fidelity: degree-(p−1) first-order trig Hermite.
    std::uint32_t log_p             = 0;
    std::uint32_t hermite_degree    = 0;     // measured = coeff_count − 1
    bool        hermite_degree_ok   = false; // == p − 1
    // Documented EvalExp facts (AKP25 p.39).
    std::string evalexp_note;                // Cheb deg ∈ {58,46,66}, 2 squarings
    bool        all_ok              = false;
};

// Build a tiny OpenFHE context for `log_p`, measure the Hermite
// coefficient count, resolve the linked libOPENFHEpke path, and assert
// it is the expected 1.4.0 install. Without QAMFBT_WITH_OPENFHE,
// returns openfhe_available=false.
FidelityInfo CheckFidelity(std::uint32_t log_p);

// Backbone sigma_p measurement. Measures CKKS bootstrap slot
// perturbation on the AKP-compatible context (Table-A1 row, FIXEDMANUAL,
// sparse-ternary HW192). eta = decoded_slot - input_slot over `runs`
// bootstraps of random slot values in [-1,1].
struct SigmaSample {
    std::uint32_t run = 0, slot = 0;
    double ideal_re = 0, ideal_im = 0, obs_re = 0, obs_im = 0;
    double eta_abs = 0;
};
struct SigmaMeasureResult {
    bool   ok = false;
    std::string error;
    std::uint32_t ring_dim = 0, slots = 0, runs = 0;
    std::vector<SigmaSample> samples;   // all η samples (for CSV + stats)
    std::string tap = "BACKBONE_BOOTSTRAP_PROXY (S1a; conservative UB "
                      "for PRE_EVAL_LUT_AFTER_CTS)";
};
SigmaMeasureResult MeasureBackboneSigmaP(const AkpFbtConfig& cfg,
                                         std::uint32_t runs,
                                         std::uint32_t max_slots,
                                         std::uint64_t seed);

// Post-EvalExp sigma_p measurement.
// Homomorphically evaluates the AKP-degree (`cheb_deg`, default 58)
// cosine Chebyshev series via PUBLIC cc->EvalChebyshevSeries, then `r`
// (default 2) cosine double-angle squarings (t↦2t²−1), on the
// AKP-faithful context (SPARSE_TERNARY HW192). η = decoded − cos(2πx)
// over random x∈[-1,1]. This exercises the degree-58 Paterson-
// Stockmeyer path and r homomorphic squarings on the real cosine branch.
SigmaMeasureResult MeasureEvalExpSigmaP(const AkpFbtConfig& cfg,
                                        std::uint32_t runs,
                                        std::uint32_t max_slots,
                                        std::uint64_t seed,
                                        std::uint32_t cheb_deg = 58,
                                        std::uint32_t r = 2);

}  // namespace qamfbt::baseline
