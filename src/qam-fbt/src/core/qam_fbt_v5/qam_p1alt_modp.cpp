// qam_p1alt_modp.cpp — P1-alt ring/within index
// extraction + ct_modp_for_update reconstruction.
//
// d = ring_idx * p_within + within_idx  with  ring_idx ∈ [0, k_ring),
// within_idx ∈ [0, p_within), and  k_ring * p_within = p_iter.

#ifdef QAMFBT_WITH_OPENFHE

#include "qam_p1alt_modp.h"

#include "math/hermite.h"

#include <chrono>
#include <cmath>
#include <cstdint>

namespace qamfbt::v5 {

using namespace lbcrypto;


QAMP1AltOutputs EvalQAMP1AltIndexExtract(
    CryptoContext<DCRTPoly> cc,
    const Ciphertext<DCRTPoly>& ct_raw_live,
    const QAMP1AltConfig& cfg) {

    QAMP1AltOutputs out;
    const uint32_t p_iter   = cfg.p_iter;
    const uint32_t p_within = cfg.p_within;
    const size_t   ord      = static_cast<size_t>(cfg.order);
    const uint32_t sTHI     = cfg.scaleTHI_iter;

    // ── Ring LUT ────────────────────────────────────────────────────
    // ring_idx(v) = floor(v / p_within), with v ∈ [0, p_iter)
    const auto t_rl = std::chrono::high_resolution_clock::now();
    auto ring_func = [p_iter, p_within](int64_t v) -> int64_t {
        int64_t r = ((v % int64_t(p_iter)) + int64_t(p_iter)) %
                    int64_t(p_iter);
        return r / int64_t(p_within);
    };
    auto ring_lut = GetHermiteTrigCoefficients(
        ring_func, p_iter, ord, static_cast<double>(sTHI));
    out.stats.ring_lut_build_ms =
        std::chrono::duration<double, std::milli>(
            std::chrono::high_resolution_clock::now() - t_rl).count();

    const auto t_rp = std::chrono::high_resolution_clock::now();
    ConstCiphertext<DCRTPoly> cct_r = ct_raw_live;
    auto precomp_ring = cc->EvalMVBPrecompute(
        cct_r, ring_lut, cfg.log_p_iter, cfg.ep_modulus, ord);
    out.stats.ring_precompute_ms =
        std::chrono::duration<double, std::milli>(
            std::chrono::high_resolution_clock::now() - t_rp).count();

    const auto t_re = std::chrono::high_resolution_clock::now();
    out.ct_ring_idx_raw = cc->EvalMVBNoDecoding(
        precomp_ring, ring_lut, cfg.log_p_iter, ord);
    out.stats.ring_eval_ms =
        std::chrono::duration<double, std::milli>(
            std::chrono::high_resolution_clock::now() - t_re).count();
    out.stats.level_ring = int(out.ct_ring_idx_raw->GetLevel());

    // ── Within LUT ──────────────────────────────────────────────────
    // within_idx(v) = v mod p_within
    const auto t_wl = std::chrono::high_resolution_clock::now();
    auto within_func = [p_iter, p_within](int64_t v) -> int64_t {
        int64_t r = ((v % int64_t(p_iter)) + int64_t(p_iter)) %
                    int64_t(p_iter);
        return r % int64_t(p_within);
    };
    auto within_lut = GetHermiteTrigCoefficients(
        within_func, p_iter, ord, static_cast<double>(sTHI));
    out.stats.within_lut_build_ms =
        std::chrono::duration<double, std::milli>(
            std::chrono::high_resolution_clock::now() - t_wl).count();

    const auto t_wp = std::chrono::high_resolution_clock::now();
    ConstCiphertext<DCRTPoly> cct_w = ct_raw_live;
    auto precomp_within = cc->EvalMVBPrecompute(
        cct_w, within_lut, cfg.log_p_iter, cfg.ep_modulus, ord);
    out.stats.within_precompute_ms =
        std::chrono::duration<double, std::milli>(
            std::chrono::high_resolution_clock::now() - t_wp).count();

    const auto t_we = std::chrono::high_resolution_clock::now();
    out.ct_within_idx_raw = cc->EvalMVBNoDecoding(
        precomp_within, within_lut, cfg.log_p_iter, ord);
    out.stats.within_eval_ms =
        std::chrono::duration<double, std::milli>(
            std::chrono::high_resolution_clock::now() - t_we).count();
    out.stats.level_within = int(out.ct_within_idx_raw->GetLevel());

    // ── Reconstruct ct_modp_for_update ──────────────────────────────
    // Both ct_ring_idx_raw and ct_within_idx_raw are MVB outputs at
    // (possibly slightly different) levels around lDec. Linear combo:
    //   ct_modp_raw  =  p_within · ring_idx_raw  +  within_idx_raw
    // CRITICAL: use REPEATED EvalAdd(CT+CT) rather than EvalMult by
    // scalar to keep NSD=1 and level unchanged — EvalHomDecoding's
    // precomputed StC matrix sits at lDec, so any extra ModReduce
    // here pushes us out of the matrix's level. CT+CT EvalAdd at
    // matched level preserves level.
    const auto t_rc = std::chrono::high_resolution_clock::now();
    // Align ring and within to common (deeper) level.
    auto ring   = out.ct_ring_idx_raw;
    auto within = out.ct_within_idx_raw;
    if (ring->GetLevel() < within->GetLevel())
        cc->LevelReduceInPlace(ring, nullptr,
                                within->GetLevel() - ring->GetLevel());
    else if (within->GetLevel() < ring->GetLevel())
        cc->LevelReduceInPlace(within, nullptr,
                                ring->GetLevel() - within->GetLevel());
    // Repeated EvalAdd: result = ring + ring + ... (p_within times) +
    // within. NSD stays 1, level stays at the aligned level.
    Ciphertext<DCRTPoly> acc = ring->Clone();
    for (uint32_t k = 1; k < p_within; ++k) {
        acc = cc->EvalAdd(acc, ring);
    }
    out.ct_modp_for_update = cc->EvalAdd(acc, within);
    out.stats.reconstruct_ms =
        std::chrono::duration<double, std::milli>(
            std::chrono::high_resolution_clock::now() - t_rc).count();
    out.stats.level_modp_for_update =
        int(out.ct_modp_for_update->GetLevel());
    return out;
}

}  // namespace qamfbt::v5

#endif  // QAMFBT_WITH_OPENFHE
