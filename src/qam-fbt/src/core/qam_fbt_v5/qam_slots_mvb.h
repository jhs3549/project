// qam_slots_mvb.h — OpenFHE-gated QAM SlotsMVB.
//
// SlotsMVB-style evaluator using QAM-FBT.
// External contract matches the AKP-FBT inner MVB inside the CMT outer:
//   input  = encrypted slot integer m at the FDD interface (or clean Enc(d))
//   output = {ct_mod_p, ct_delta_0, ..., ct_delta_{p-1}}  — width p+1
//
// Composition:
//   Stage A: input normalization (level/scale/representation check)
//   Stage B: §2.4.5 server-side homomorphic lifting
//              (small AKP-FBT for ring/within-ring index +
//               radius LUT + IntRootBoot-style EvalExp + cplx mult)
//            → ct_cos, ct_sin (encrypted QAM coordinates)
//   Stage C: §2.4.2 QAM ring-split evaluator on (ct_cos, ct_sin)
//            (H_i pre-window → BKSS shared T-basis → A_i lincombs)
//   Stage D: multi-output sharing — shared basis, p+1 lincombs:
//              [mod_p, δ_0, ..., δ_{p-1}]
//   Stage E: §2.4.6 Re-extraction + slot-form output normalization
//
// LIVE FDD MODE (cfg.live_fdd_input=true): Stage B operates on the live
// `SchemeletRLWEMP::convert` output ct.
// CLEAN MODE (cfg.live_fdd_input=false): Stage B is skipped — the
// caller provides clean Enc(d) and we go directly to lifting from
// the clean integer via the same homomorphic recipe.

#pragma once

#ifdef QAMFBT_WITH_OPENFHE

#include "openfhe.h"
#include <cstdint>
#include <vector>

namespace qamfbt::v5 {

struct QAMSlotsMVBConfig {
    uint32_t p_iter      = 0;     // p = 2^log_p
    uint32_t log_p       = 0;
    uint32_t logP        = 0;     // outer plaintext bit-width (informational)
    double   phi0        = 0.4;   // generic non-axis offset
    bool     live_fdd_input        = false;  // false=clean Enc(d) mode
    bool     b5_fixedmanual_bridge = true;   // FIXEDMANUAL rescale/align
    bool     align_output_levels   = true;
    bool     dump_stage            = false;

    // Live-mode Stage B parameters (live_fdd_input=true). The caller
    //    must supply these from the matching FBT setup (e.g. dumezy2025
    //    GeneralFBTSetup): ep->GetModulus(), scaleTHI, order. ──────────
    lbcrypto::BigInteger live_ep_modulus;      // FBT chain element-params modulus
    uint32_t             live_scaleTHI = 0;    // matches GetHermiteTrigCoefficients scale
    uint32_t             live_order    = 1;    // Hermite-trig order (1/2/3)
    double               live_lut_scale = 16384.0;  // S in round(S·cos/sin)

    // Multi-ring constellation override.
    // When k_rings == 1 (default), use the single-ring configuration:
    //   constellation = { r=1.0, n=p_iter, phi=phi0 }.
    // When k_rings  > 1, the lifter and Stage C/D evaluator switch to
    // multi-ring mode. Caller MUST supply rings_radii / rings_n /
    // rings_phi, each of length k_rings, with Σ rings_n[i] == p_iter so
    // the produced ct_delta vector has size p_iter (FDD-seam compatible).
    // Global index for digit d ∈ [0, p_iter):  d = O_{i(d)-1} + t(d),
    // where O_j = n_1 + ... + n_j is the cumulative-offset prefix sum
    // (paper §4.2, eq:cumulative-offset).
    uint32_t              k_rings      = 1;
    std::vector<double>   rings_radii;        // size k_rings (default {1.0})
    std::vector<uint32_t> rings_n;            // size k_rings (default {p_iter})
    std::vector<double>   rings_phi;          // size k_rings (default {phi0})
};

struct QAMSlotsMVBStats {
    double total_ms     = 0.0;
    double stageA_ms    = 0.0;
    double stageB_ms    = 0.0;
    double stageC_ms    = 0.0;
    double stageD_ms    = 0.0;
    double stageE_ms    = 0.0;
    int    lift_levels  = 0;
    int    qam_levels   = 0;
    int    final_level  = 0;
    int    final_nsd    = 0;

    // Internal AKP-style mod_p branch (live mode only).
    // mod_p_for_update emerges at AKP-compatible level (lDec) via a
    // single-LUT EvalMVBPrecompute+EvalMVBNoDecoding call. This is NOT
    // QAM-cardinal-derived.
    double akp_style_modp_precompute_ms = 0.0;
    double akp_style_modp_eval_ms       = 0.0;
    double akp_style_modp_total_ms      = 0.0;
    int    modp_for_update_level        = -1;
};

struct QAMSlotsMVBOutputs {
    // Semantic names:
    //   ct_modp_for_check  = Σ_k k·δ_k (clean integer in slot form; verifies
    //                        QAM δ_k correctness). Aliased as ct_modp for
    //                        backward compatibility with milestone 1/2 tests.
    //   ct_modp_for_update = internal AKP-style mod_p branch at AKP-compatible
    //                        chain level (= lDec). Drives FDD HomDecoding +
    //                        RLWE update. Populated only when
    //                        cfg.live_fdd_input=true; else null.
    //   ct_delta_for_cmt   = QAM δ_k outputs (size p_iter). Drives CMT
    //                        KProduct/LUTfold/combine. Aliased as ct_delta.
    lbcrypto::Ciphertext<lbcrypto::DCRTPoly>              ct_modp;          // compatibility alias
    lbcrypto::Ciphertext<lbcrypto::DCRTPoly>              ct_modp_for_update;
    std::vector<lbcrypto::Ciphertext<lbcrypto::DCRTPoly>> ct_delta;         // size p_iter
    QAMSlotsMVBStats stats;
};

// QAM SlotsMVB evaluator for the CMT-FBT MVB interface.
//   ct_raw: encrypted slot integer m at the FDD seam, OR clean
//           Enc(d) (mode selected by cfg.live_fdd_input).
//   cfg:    p_iter, log_p, phi0, scale-management options, etc.
QAMSlotsMVBOutputs EvalQAMSlotsMVB(
    lbcrypto::CryptoContext<lbcrypto::DCRTPoly> cc,
    const lbcrypto::PrivateKey<lbcrypto::DCRTPoly>& sk_diag,
    const lbcrypto::Ciphertext<lbcrypto::DCRTPoly>& ct_raw,
    const QAMSlotsMVBConfig& cfg);

}  // namespace qamfbt::v5

#endif  // QAMFBT_WITH_OPENFHE
