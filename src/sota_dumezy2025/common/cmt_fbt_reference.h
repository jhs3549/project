// cmt_fbt_reference.h — DAPCCB25 §2.4 + Alg.1 + Alg.2
// faithful port of the outer CMT-FBT, with the inner per-digit MVB
// subroutine exposed as a pluggable backend functor.
//
// The outer CMT-FBT used by E2 is
// (a) a faithful port of DAPCCB25 §2.7.1–§2.7.3 (independent of
//     mainline OpenFHE), and
// (b) able to swap `inner ∈ {AKP-FBT, QAM-FBT}` cleanly so that
//     `[CMT × QAM-FBT]` vs `[CMT × AKP-FBT]` differs by exactly
//     one variable (the per-digit MVB subroutine).
//
// This file provides that contract. `dumezy_common`'s
// FDD_general+CMT is treated as a mainline-proxy implementation
// that drives the same algorithm with the AKP backend; it is separate
// from `cmt_fbt_reference`. The port here is independent of how the
// inner MVB is computed — its responsibility is the OUTER:
//   * FDD: n_d iterations of {per-iter MVB → RLWE update}
//   * CMT: multiplexer combination of δ_k indicators with LUT
//
// The four CMT-FBT consistency conditions are external to the port — the port
// SATISFIES them by construction (C2 invariant by `p·Q = q·P`
// scale-chain bookkeeping; C3 carried by the backend; C1/C4 by
// the inner subroutine's properties). The port asserts C2 at
// each iter and records the per-iter (log_p_iter,
// n_d, p, P, Q) trail so trend sanity vs DAPCCB25 can be
// verified externally.

#pragma once

#ifdef QAMFBT_WITH_OPENFHE

#include "fdd.h"
#include "fdd_mvb_backend.h"

#include "openfhe.h"

#include <cstdint>
#include <functional>
#include <vector>

namespace dumezy2025 {

// Per-iteration trace point — recorded by cmt_fbt_reference for
// the trend sanity check vs DAPCCB25 reported numbers.
struct CMTFBTReferenceIterTrace {
    uint32_t  iter            = 0;
    uint32_t  log_p_iter      = 0;
    uint32_t  p_iter          = 0;
    double    Q_log2_before   = 0.0;
    double    P_log2_before   = 0.0;
    bool      pQ_eq_qP        = false;  // §2.7.4 (C2) invariant check
    int       level_modp_raw  = -1;
    int       level_after_homdec = -1;
    double    mvb_backend_ms  = 0.0;
    double    fdd_update_ms   = 0.0;
};

struct CMTFBTReferenceStats {
    std::vector<CMTFBTReferenceIterTrace> iter_trace;
    double total_fdd_ms       = 0.0;   // FDD only (n_d iters)
    double total_cmt_ms       = 0.0;   // multiplexer only
    double total_ms           = 0.0;   // FDD + CMT
    uint32_t n_d              = 0;
};

struct CMTFBTReferenceConfig {
    // Inner subroutine — the single-variable swap point.
    FDDMVBBackend backend = FDDMVBBackend::AKP;
    // Per-iter knobs for the backend (forwarded into each EvalFDDMVBBackend
    // call; same values across iters so far — partial-digit schedule for
    // non-divisible log_P uses the FBT setup's log_p_schedule[iter]).
    double qam_phi0       = 0.4;
    double qam_lut_scale  = 16384.0;
    bool   qam_fixedmanual_bridge = true;
    // Optional post-FDD cleaning (G_id polynomial). Applied to δ_k
    // indicators before CMT (matches `test_cmt_fbt_calibrated.cpp`'s
    // num_gid loop). DAPCCB25 §3.2 step; consumed depth accounted
    // for in depthLeveledComputation. Default = applied for ALL
    // backends — empirically QAM δ_k also benefit because CMT
    // KProduct multiplications amplify even small δ noise across
    // multiple iterations.
    bool   apply_g_id_cleaning           = true;
};

struct CMTFBTReferenceOutputs {
    lbcrypto::Ciphertext<lbcrypto::DCRTPoly> ct_result;
    CMTFBTReferenceStats stats;
};

// Run the outer CMT-FBT (FDD + multiplexer) on an RLWE ciphertext
// ctxtBFV at modulus QBFVInit (= the result of
// `SchemeletRLWEMP::EncryptCoeff(x, QBFVInit, PInput, ...)`), with
// the inner MVB subroutine supplied by `cfg.backend`. Returns the
// CKKS ciphertext encoding `lut[x_i]` per slot.
//
// `lut` length must equal `PInput.ConvertToInt()` (= 2^log_P).
//
// This port leaves mainline OpenFHE unchanged and orchestrates the
// FDD/CMT loop using the existing
// per-iter `EvalFDDMVBBackend` building block (which itself wraps
// OpenFHE's EvalMVBPrecompute / EvalMVBNoDecoding / EvalHomDecoding
// for the AKP arm and our QAM-FBT for the QAM arms).
CMTFBTReferenceOutputs EvalCMTFBTReference(
    const GeneralFBTSetup&            setup,
    std::vector<lbcrypto::Poly>       ctxtBFV_at_QBFVInit,
    const std::vector<double>&        lut,
    const CMTFBTReferenceConfig&      cfg = {});

}  // namespace dumezy2025

#endif  // QAMFBT_WITH_OPENFHE
