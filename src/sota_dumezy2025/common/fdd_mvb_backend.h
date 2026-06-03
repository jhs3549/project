// fdd_mvb_backend.h — backend selector for FDD inner MVB.
//
// Provides a single wrapper that produces the per-iteration outputs
// {raw_modp, calibrated_delta[0..p-1]} from one of two backends:
//   AKP : OpenFHE EvalMVBPrecompute + EvalMVBNoDecoding loop (matches
//         dumezy2025::FDD_general lines 438-484 exactly).
//   QAM : composed path where P1-alt supplies the FDD mod-p update form
//         and qamfbt::v5::EvalQAMSlotsMVB(live_fdd_input=true) supplies
//         the single- or multi-ring delta branch.
//
// Output convention (both backends):
//   raw_modp        : raw slot-form mod_p_iter ct. For AKP this is
//                     mvb_out[0] (slot value approx d / scaleTHI_iter).
//                     For QAM composed backends this is the P1-alt update
//                     form consumed by EvalHomDecoding; ct_modp_clean
//                     stores the calibrated slot value approx d.
//   delta[k]        : calibrated slot-form δ_k. Slot value ≈ 0 or 1
//                     (clean indicator). Both backends apply the
//                     scaleTHI_iter factor so the form matches what
//                     CMT (KProduct/LUTfold) expects.
//
// To avoid changing the FDD quotient-update code path, the wrapper
// also exposes a calibrated "ct_modp_clean" (slot ≈ d) — that is the
// AngularSelector-compatible form, useful for checks and for any QAM-only
// downstream path that wants the clean digit.

#pragma once

#ifdef QAMFBT_WITH_OPENFHE

#include "fdd.h"

#include "openfhe.h"

#include <cstdint>
#include <string>
#include <vector>

namespace dumezy2025 {

enum class FDDMVBBackend {
    AKP,                  // EvalMVBPrecompute + EvalMVBNoDecoding loop
    QAM_PURE_P1ALT,       // P1-alt update path with single-ring delta branch
    QAM_MULTIRING_CORE,   // P1-alt update path with multi-ring delta branch
};

struct FDDMVBBackendStats {
    double mvb_backend_ms = 0.0;  // total time inside the backend call
    double lift_ms        = 0.0;  // QAM only: lift cost (= Stage B)
    double basis_ms       = 0.0;  // QAM only: shared QAM basis build
    double multi_ms       = 0.0;  // QAM only: multi-output lincombs
    int    level_in       = -1;
    int    level_out      = -1;
    int    nsd_out        = -1;
    int    lift_levels    = 0;

    // Additional backend timing breakdown:
    double akp_modp_total_ms   = 0.0;  // single-LUT mod_p (precomp+eval)
    double qam_delta_total_ms  = 0.0;  // QAM live path (lifting+basis+multi)

    // P1-alt-only breakdown:
    double p1alt_ring_total_ms   = 0.0;
    double p1alt_within_total_ms = 0.0;
    double p1alt_reconstruct_ms  = 0.0;
};

struct FDDMVBBackendConfig {
    // Per-iteration parameters from GeneralFBTSetup (caller-supplied):
    uint32_t      p_iter         = 0;        // p = 2^log_p_iter
    uint32_t      log_p_iter     = 0;        // matches FBT setup
    uint32_t      scaleTHI_iter  = 0;        // (log_p ≤ 1)?1:(1<<(log_p-1))
    uint32_t      order          = 1;        // Hermite-trig order
    lbcrypto::BigInteger ep_modulus;         // setup.ep->GetModulus()
    // QAM-specific knobs (ignored when backend == AKP):
    double        qam_phi0       = 0.4;
    double        qam_lut_scale  = 16384.0;
    bool          qam_fixedmanual_bridge = true;
    // Multi-ring constellation for QAM_MULTIRING_CORE.
    // When qam_k_rings == 1 (default), the QAM backends use a
    // single-ring configuration. When qam_k_rings > 1,
    // these vectors (each of length qam_k_rings, with Σ qam_rings_n[i]
    // == p_iter) define the multi-ring constellation Θ passed through to
    // EvalQAMSlotsMVB's delta branch. The FDD update branch remains the
    // P1-alt update form. Required for QAM_MULTIRING_CORE; ignored otherwise.
    uint32_t                qam_k_rings = 1;
    std::vector<double>     qam_rings_radii;   // size qam_k_rings (default {1.0})
    std::vector<uint32_t>   qam_rings_n;       // size qam_k_rings (default {p_iter})
    std::vector<double>     qam_rings_phi;     // size qam_k_rings (default {qam_phi0})
    // Optional per-iter LUT vector (AKP only). If empty, the wrapper
    // builds it on the fly via GetHermiteTrigCoefficients (mod_p_iter
    // + p δ_k LUTs) so the call site doesn't need to pass the FBT
    // setup's coeffs_lut_by_log_p map.
    std::vector<std::vector<std::complex<double>>> akp_lut_set;
};

struct FDDMVBBackendOutputs {
    // Raw mod_p slot-form ct.
    //   AKP: mvb_out[0] (slot ≈ d / scaleTHI_iter).
    //   QAM: ct_modp_raw (slot ≈ d / scaleTHI_iter) for FDD-update
    //        compatibility. The wrapper down-scales the QAM ct_modp
    //        (slot ≈ d) by 1/scaleTHI_iter so EvalHomDecoding can be
    //        called with the SAME postScaling formula in both arms.
    lbcrypto::Ciphertext<lbcrypto::DCRTPoly> ct_modp_raw;

    // Calibrated mod_p slot-form ct (slot value ≈ d).
    //   AKP: EvalMult(mvb_out[0], scaleTHI_iter) + ModReduce.
    //   QAM: out.ct_modp directly.
    // For correctness checks and any downstream path
    // that wants the clean integer digit in slot form.
    lbcrypto::Ciphertext<lbcrypto::DCRTPoly> ct_modp_clean;

    // Calibrated δ_k slot-form cts (slot value ≈ 0 or 1).
    //   AKP: EvalMult(mvb_out[1+k], scaleTHI_iter) + ModReduce.
    //   QAM: out.ct_delta[k] directly.
    std::vector<lbcrypto::Ciphertext<lbcrypto::DCRTPoly>> ct_delta;

    FDDMVBBackendStats stats;
    std::string        backend_name;   // "AKP" or "QAM" (informational)
};

// Single-iteration MVB wrapper. ct_raw_live is the post-Schemelet-convert
// CKKS ciphertext (= dumezy2025 FDD iter input). The wrapper does NOT
// touch the surrounding FDD quotient-update logic.
FDDMVBBackendOutputs EvalFDDMVBBackend(
    const dumezy2025::GeneralFBTSetup&                     setup,
    const lbcrypto::Ciphertext<lbcrypto::DCRTPoly>&        ct_raw_live,
    const FDDMVBBackendConfig&                             cfg,
    FDDMVBBackend                                          backend);

}  // namespace dumezy2025

#endif  // QAMFBT_WITH_OPENFHE
