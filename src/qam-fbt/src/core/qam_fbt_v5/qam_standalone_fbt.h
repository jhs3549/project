// E1 — standalone QAM-FBT EvalLUT.
//
// Self-contained standalone QAM-FBT (no CMT outer, no FDD digit
// decomposition, no KProduct/LUTfold). The required semantic pipeline
// used by the paper:
//
//   encrypted integer / coordinate input
//     -> QAM lift / constellation coordinate
//     -> radial cardinal gate G_i(|z|^2)
//     -> angular selector A_i(c,s)
//     -> per-ring LUT polynomial evaluation
//     -> ring-gated sum
//     -> output decode f(m)
//
// E1 smoke and paper-scale runs use the same evaluator.

#pragma once

#ifdef QAMFBT_WITH_OPENFHE

#include "openfhe.h"

#include <complex>
#include <cstdint>
#include <vector>

namespace qamfbt::v5 {

struct QAMStandaloneConfig {
    int   k                  = 4;     // number of rings
    int   p                  = 4;     // LUT codomain (random p-to-p LUT)
    int   log_p              = 2;
    int   M                  = 0;     // constellation size = Σ_i n_i (filled by EvalQAMStandaloneHom)
    int   seed               = 0xC0FFEE;
    int   logN               = 16;
    int   scaleModSize       = 45;
    int   firstModSize       = 60;
    int   multDepth          = 35;    // CKKS multiplicative depth budget
    bool  random_p_to_p_lut  = true;
    bool  collect_opcounts   = false;

    // Constellation-generator inputs (Constructive Rules A/B/C —
    // qamfbt::core::GenerateCertified). The 4-tuple Θ = (k, {n_i},
    // {r_i}, {φ_i}) is auto-derived from these.
    double tau               = 0.10;
    double r_min             = 0.5;
    double r_bd              = 2.0;
    double eta_ang           = 1.0;
    double eta_rad           = 1.0;
    bool   half_step         = true;

    // Maximum k that GenerateCertified is allowed to grow to before
    // truncation to `k` rings. Must be >= k.
    int    max_k             = 32;
};

struct QAMStandaloneResult {
    lbcrypto::Ciphertext<lbcrypto::DCRTPoly> ct_out;
    // Latency / RAM
    double latency_ms       = 0.0;
    double peak_ram_gb      = 0.0;
    // Correctness
    int    final_mismatch   = -1;
    double max_abs_err      = 0.0;
    double sigma_p          = 0.0;
    // Structural metrics
    int    degree_max               = 0;
    int    multiplicative_depth     = 0;
    int    levels_consumed          = 0;
    int    required_multDepth       = 0;
    int    rotations_total          = 0;
    int    lut_specific_rotations   = 0;   // target = 0 (Claim 1c)
    int    conjugations             = 0;
    int    ct_ct_mul                = 0;
    int    ct_pt_mul                = 0;
    int    relinearizations         = 0;
    int    rescale_or_modreduce     = 0;
    // Status / notes
    std::string status              = "not-run";
    std::string notes;
};

// Host (plain) reference: evaluates the same algorithm in double arithmetic
// to validate the homomorphic implementation. Should yield mismatch=0 on
// random p-to-p LUT.
struct QAMStandaloneHostResult {
    int    mismatch         = -1;
    double max_abs_err      = 0.0;
    std::vector<double> decoded;       // length = p
};

QAMStandaloneHostResult EvalQAMStandalone_Host(
    const QAMStandaloneConfig& cfg,
    const std::vector<double>& random_lut);

// Self-contained homomorphic standalone QAM-FBT.
//
// Generates a certified multi-ring constellation Θ via Constructive Rules
// (qamfbt::core::GenerateCertified), pre-lifts each constellation point
// to (zre, zim) in plaintext, sets up its own CKKS context, encrypts,
// and evaluates the ring-split polynomial
//   F(z, z̄) = Σ_i G_i(|z|²) · A_i(z, z̄)
// with
//   - Hermite cardinal radial gate G_i (radial_cardinal_gate.cpp),
//   - per-ring AKP25-Hermite⊕BKSS24-split angular selector A_i
//     (angular_selector.cpp, real-two-channel form Re(P_T(c) − s·P_U(c))),
//   - degree-(k−1) bounding prewindow H_i to keep angular inputs bounded
//     on the [-r_max/r_i, +r_max/r_i] domain (prewindow.cpp).
//
// Returns a fully populated QAMStandaloneResult including latency, peak
// RAM, structural counts (LUT-specific rotation count = 0 by construction),
// and exact-decode mismatch against
// the (random or user-supplied) LUT.
//
// `random_lut` (optional, length M = sum of constellation populations):
// if empty, the function generates a random p-to-p LUT internally using
// cfg.seed. If supplied, must have length equal to the constellation size
// emitted by GenerateCertified (will throw otherwise).
QAMStandaloneResult EvalQAMStandaloneHom(
    const QAMStandaloneConfig& cfg,
    const std::vector<int>& random_lut = {});

// Compatibility signature: delegates to
// EvalQAMStandaloneHom, ignores cc/ct_in since the homomorphic path is
// self-contained).
QAMStandaloneResult EvalQAMStandalone(
    lbcrypto::CryptoContext<lbcrypto::DCRTPoly> cc,
    const lbcrypto::Ciphertext<lbcrypto::DCRTPoly>& ct_in,
    const QAMStandaloneConfig& cfg,
    const std::vector<double>& random_lut);

}  // namespace qamfbt::v5

#endif  // QAMFBT_WITH_OPENFHE
