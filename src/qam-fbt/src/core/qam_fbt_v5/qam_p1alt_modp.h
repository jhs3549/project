// qam_p1alt_modp.h — P1-alt ring/within index extraction
// + ct_modp_for_update reconstruction.
//
// The server-side lifter uses small AKP-FBT primitives for
// encrypted ring-index / within-ring index extraction (the lifter's
// ①② steps). This module isolates those two primitive calls so that
// (a) P1-alt's ct_modp_for_update can be assembled from them,
// (b) E8 multi-ring lifter shares the same two primitives.
//
// Footnote:
//   "P1-alt uses small AKP-FBT auxiliary primitives only for the
//    ring/within index extraction. The QAM selector, δ outputs, and constellation
//    evaluation are on the QAM-FBT path."

#pragma once

#ifdef QAMFBT_WITH_OPENFHE

#include "openfhe.h"

#include <cstdint>
#include <complex>
#include <vector>

namespace qamfbt::v5 {

struct QAMP1AltConfig {
    // Per-iter parameters (from GeneralFBTSetup).
    uint32_t p_iter         = 0;   // total digit domain: ring*within = p_iter
    uint32_t log_p_iter     = 0;
    uint32_t k_ring         = 0;   // # rings (= ring_idx range)
    uint32_t p_within       = 0;   // within-ring index range
    uint32_t scaleTHI_iter  = 0;
    uint32_t order          = 1;
    lbcrypto::BigInteger ep_modulus;
};

struct QAMP1AltStats {
    double ring_lut_build_ms     = 0.0;
    double ring_precompute_ms    = 0.0;
    double ring_eval_ms          = 0.0;
    double within_lut_build_ms   = 0.0;
    double within_precompute_ms  = 0.0;
    double within_eval_ms        = 0.0;
    double reconstruct_ms        = 0.0;
    int    level_ring            = -1;
    int    level_within          = -1;
    int    level_modp_for_update = -1;
};

struct QAMP1AltOutputs {
    // ct_ring_idx_raw  : slot ≈ ring_idx(d) / scaleTHI_iter (raw MVB slot form).
    // ct_within_idx_raw: slot ≈ within_idx(d) / scaleTHI_iter.
    // ct_modp_for_update: slot ≈ d / scaleTHI_iter  =  raw form (AKP-compat;
    //                    drives EvalHomDecoding identically to AKP mvb_out[0]).
    lbcrypto::Ciphertext<lbcrypto::DCRTPoly> ct_ring_idx_raw;
    lbcrypto::Ciphertext<lbcrypto::DCRTPoly> ct_within_idx_raw;
    lbcrypto::Ciphertext<lbcrypto::DCRTPoly> ct_modp_for_update;
    QAMP1AltStats stats;
};

// Run ring_lut + within_lut single-LUT MVB calls on the live FDD
// ct_raw, then assemble ct_modp_for_update = ring_idx * p_within +
// within_idx. All three outputs are at AKP-compatible chain level
// (= lDec), so the existing EvalHomDecoding StC matrix consumes
// them without modification.
QAMP1AltOutputs EvalQAMP1AltIndexExtract(
    lbcrypto::CryptoContext<lbcrypto::DCRTPoly> cc,
    const lbcrypto::Ciphertext<lbcrypto::DCRTPoly>& ct_raw_live,
    const QAMP1AltConfig& cfg);

}  // namespace qamfbt::v5

#endif  // QAMFBT_WITH_OPENFHE
