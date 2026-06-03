// qam_live_lifting.h — live FDD input lifting.
//
// Server-side homomorphic lifting from the live FDD interface ct_raw
// (output of SchemeletRLWEMP::convert in dumezy2025 FDD_general)
// into QAM coordinates (ct_cos, ct_sin) via two AKP-FBT MVB calls
// with cos / sin Hermite-trig LUTs.
//
// For the single-ring k=1 case, ring-index extraction collapses to a
// single within-ring coordinate extraction, producing Enc(cos theta_d)
// and Enc(sin theta_d) over Z_p.
//
// This does not assume Schemelet convert output is a clean Enc(d).
// It routes the live ct through OpenFHE's
// MVB precompute + cos/sin LUT evaluation, mirroring the AKP-FBT
// digit-LUT path that FDD_general uses internally for δ_k.

#pragma once

#ifdef QAMFBT_WITH_OPENFHE

#include "qam_slots_mvb.h"   // QAMSlotsMVBConfig (live-mode fields)
#include "openfhe.h"

namespace qamfbt::v5 {

struct QAMLiveLiftingStats {
    double lut_build_ms  = 0.0;
    double precompute_ms = 0.0;
    double mvb_cos_ms    = 0.0;
    double mvb_sin_ms    = 0.0;
    double calib_ms      = 0.0;
    double total_ms      = 0.0;
    int    level_cos     = -1;
    int    level_sin     = -1;
    int    nsd_cos       = -1;
    int    nsd_sin       = -1;
    uint32_t lut_len_cos = 0;
    uint32_t lut_len_sin = 0;
};

struct QAMLiveLiftingOutputs {
    lbcrypto::Ciphertext<lbcrypto::DCRTPoly> ct_cos;
    lbcrypto::Ciphertext<lbcrypto::DCRTPoly> ct_sin;
    QAMLiveLiftingStats stats;
};

// Run live FDD-seam server-side lifting. ct_raw_live is the raw
// post-Schemelet-convert CKKS ciphertext (slot count = numSlotsCKKS,
// chain at the bottom = Bigq). cfg supplies p_iter, log_p, phi0,
// and the live-mode fields (live_ep_modulus, live_scaleTHI, live_order).
QAMLiveLiftingOutputs EvalQAMLiveLifting(
    lbcrypto::CryptoContext<lbcrypto::DCRTPoly> cc,
    const lbcrypto::Ciphertext<lbcrypto::DCRTPoly>& ct_raw_live,
    const QAMSlotsMVBConfig& cfg);

}  // namespace qamfbt::v5

#endif  // QAMFBT_WITH_OPENFHE
