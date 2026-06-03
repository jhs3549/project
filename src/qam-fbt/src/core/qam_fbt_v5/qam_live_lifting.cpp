// qam_live_lifting.cpp — live FDD input lifting.
//
// EvalQAMLiveLifting routes live FDD-interface ct_raw to (ct_cos, ct_sin)
// via two MVB calls with cos/sin Hermite-trig LUTs.

#ifdef QAMFBT_WITH_OPENFHE

#include "qam_live_lifting.h"
#include "math/hermite.h"

#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <stdexcept>
#include <utility>
#include <vector>

namespace qamfbt::v5 {

using namespace lbcrypto;

namespace {

void to_nsd1(CryptoContext<DCRTPoly>& cc, Ciphertext<DCRTPoly>& ct) {
    if (!ct) return;
    int g = 0;
    while (ct->GetNoiseScaleDeg() > 1 && g++ < 64)
        cc->ModReduceInPlace(ct);
}

}  // namespace

QAMLiveLiftingOutputs EvalQAMLiveLifting(
    CryptoContext<DCRTPoly> cc,
    const Ciphertext<DCRTPoly>& ct_raw_live,
    const QAMSlotsMVBConfig& cfg) {

    QAMLiveLiftingOutputs out;
    const auto t_total = std::chrono::high_resolution_clock::now();

    const uint32_t p     = cfg.p_iter;
    const uint32_t log_p = cfg.log_p;
    const double   phi0  = cfg.phi0;
    const double   S     = cfg.live_lut_scale;          // LUT integer scale
    const uint32_t sTHI  = (cfg.live_scaleTHI != 0u)
                              ? cfg.live_scaleTHI
                              : ((log_p <= 1u) ? 1u : (1u << (log_p - 1)));
    const size_t   ord   = static_cast<size_t>(cfg.live_order);

    // ── Build cos / sin Hermite-trig LUTs ────────────────────────────────
    // Single-ring (default, cfg.k_rings == 1):
    //   LUT_cos(d) = round(S · cos(2π d / p + φ₀))
    //   LUT_sin(d) = round(S · sin(2π d / p + φ₀))
    // Multi-ring (cfg.k_rings > 1):
    //   d = O_{i(d)-1} + t(d) with O_j = Σ_{l≤j} n_l (cumulative offset),
    //   LUT_cos(d) = round(S · r_{i(d)} · cos(2π t(d) / n_{i(d)} + φ_{i(d)}))
    //   LUT_sin(d) = round(S · r_{i(d)} · sin(2π t(d) / n_{i(d)} + φ_{i(d)}))
    // After EvalMVBNoDecoding the slot decrypts ≈ LUT(d) / sTHI; we then
    // multiply by (sTHI / S) to recover (z_re, z_im) on the multi-ring
    // constellation up to scale.
    const auto t_lut = std::chrono::high_resolution_clock::now();

    const bool multi_ring = (cfg.k_rings > 1u);
    if (multi_ring) {
        // Validate config invariants.
        if (cfg.rings_radii.size() != cfg.k_rings ||
            cfg.rings_n.size()     != cfg.k_rings ||
            cfg.rings_phi.size()   != cfg.k_rings) {
            throw std::invalid_argument(
                "EvalQAMLiveLifting: multi-ring rings_{radii,n,phi} "
                "vectors must each have length k_rings");
        }
        uint32_t M_sum = 0;
        for (uint32_t i = 0; i < cfg.k_rings; ++i) M_sum += cfg.rings_n[i];
        if (M_sum != p) {
            throw std::invalid_argument(
                "EvalQAMLiveLifting: Σ rings_n[i] must equal p_iter");
        }
    }

    // Helper: decode global digit d → (ring i, within t) via cumulative
    // offset prefix sum on cfg.rings_n. Linear in cfg.k_rings (small).
    auto decode_d = [&cfg](uint32_t d) -> std::pair<uint32_t, uint32_t> {
        uint32_t cum = 0;
        for (uint32_t i = 0; i < cfg.k_rings; ++i) {
            const uint32_t next = cum + cfg.rings_n[i];
            if (d < next) return { i, d - cum };
            cum = next;
        }
        // Should never reach here under M_sum == p validation above.
        return { cfg.k_rings - 1, d - cum };
    };

    auto cos_func = [p, phi0, S, multi_ring, &cfg, decode_d](
                       int64_t v) -> int64_t {
        const int64_t r = ((v % int64_t(p)) + int64_t(p)) % int64_t(p);
        if (!multi_ring) {
            return int64_t(std::llround(
                S * std::cos(2.0 * M_PI * double(r) / double(p) + phi0)));
        }
        auto [i, t] = decode_d(uint32_t(r));
        const double angle =
            2.0 * M_PI * double(t) / double(cfg.rings_n[i])
                + cfg.rings_phi[i];
        return int64_t(std::llround(
            S * cfg.rings_radii[i] * std::cos(angle)));
    };
    auto sin_func = [p, phi0, S, multi_ring, &cfg, decode_d](
                       int64_t v) -> int64_t {
        const int64_t r = ((v % int64_t(p)) + int64_t(p)) % int64_t(p);
        if (!multi_ring) {
            return int64_t(std::llround(
                S * std::sin(2.0 * M_PI * double(r) / double(p) + phi0)));
        }
        auto [i, t] = decode_d(uint32_t(r));
        const double angle =
            2.0 * M_PI * double(t) / double(cfg.rings_n[i])
                + cfg.rings_phi[i];
        return int64_t(std::llround(
            S * cfg.rings_radii[i] * std::sin(angle)));
    };
    auto lut_cos = GetHermiteTrigCoefficients(
        cos_func, p, ord, static_cast<double>(sTHI));
    auto lut_sin = GetHermiteTrigCoefficients(
        sin_func, p, ord, static_cast<double>(sTHI));
    out.stats.lut_len_cos = uint32_t(lut_cos.size());
    out.stats.lut_len_sin = uint32_t(lut_sin.size());
    out.stats.lut_build_ms = std::chrono::duration<double, std::milli>(
        std::chrono::high_resolution_clock::now() - t_lut).count();

    // ── Per-LUT precompute path (matches fdd.cpp use_shared_precomp=false
    //    when LUT polynomial degree < 5). For p ∈ {4,8} the cos/sin LUT
    //    degree is p−1 ≤ 7 so we use the safer per-LUT precompute. ──────
    const bool use_shared = (lut_cos.size() >= 6) && (lut_sin.size() >= 6);
    const auto t_pre = std::chrono::high_resolution_clock::now();
    std::shared_ptr<seriesPowers<DCRTPoly>> precomp_shared;
    if (use_shared) {
        // Pad to common length for the shared precompute path.
        size_t L = std::max(lut_cos.size(), lut_sin.size());
        lut_cos.resize(L, std::complex<double>(0.0, 0.0));
        lut_sin.resize(L, std::complex<double>(0.0, 0.0));
        ConstCiphertext<DCRTPoly> cct = ct_raw_live;
        precomp_shared = cc->EvalMVBPrecompute(
            cct, lut_cos, log_p, cfg.live_ep_modulus, ord);
    }
    out.stats.precompute_ms = std::chrono::duration<double, std::milli>(
        std::chrono::high_resolution_clock::now() - t_pre).count();

    // ── EvalMVBNoDecoding × 2 (cos / sin slot-form output). ──────────────
    const auto t_cos = std::chrono::high_resolution_clock::now();
    Ciphertext<DCRTPoly> ct_cos_raw;
    if (use_shared) {
        ct_cos_raw = cc->EvalMVBNoDecoding(precomp_shared, lut_cos,
                                            log_p, ord);
    } else {
        ConstCiphertext<DCRTPoly> cct_c = ct_raw_live;
        auto precomp_c = cc->EvalMVBPrecompute(
            cct_c, lut_cos, log_p, cfg.live_ep_modulus, ord);
        ct_cos_raw = cc->EvalMVBNoDecoding(precomp_c, lut_cos,
                                            log_p, ord);
    }
    out.stats.mvb_cos_ms = std::chrono::duration<double, std::milli>(
        std::chrono::high_resolution_clock::now() - t_cos).count();

    const auto t_sin = std::chrono::high_resolution_clock::now();
    Ciphertext<DCRTPoly> ct_sin_raw;
    if (use_shared) {
        ct_sin_raw = cc->EvalMVBNoDecoding(precomp_shared, lut_sin,
                                            log_p, ord);
    } else {
        ConstCiphertext<DCRTPoly> cct_s = ct_raw_live;
        auto precomp_s = cc->EvalMVBPrecompute(
            cct_s, lut_sin, log_p, cfg.live_ep_modulus, ord);
        ct_sin_raw = cc->EvalMVBNoDecoding(precomp_s, lut_sin,
                                            log_p, ord);
    }
    out.stats.mvb_sin_ms = std::chrono::duration<double, std::milli>(
        std::chrono::high_resolution_clock::now() - t_sin).count();

    // ── Recover cos/sin in [-1,1] via scale (sTHI / S). ──────────────────
    const auto t_cal = std::chrono::high_resolution_clock::now();
    const double recover = double(sTHI) / S;
    out.ct_cos = cc->EvalMult(ct_cos_raw, recover);
    out.ct_sin = cc->EvalMult(ct_sin_raw, recover);
    if (cfg.b5_fixedmanual_bridge) {
        to_nsd1(cc, out.ct_cos);
        to_nsd1(cc, out.ct_sin);
    }
    out.stats.calib_ms = std::chrono::duration<double, std::milli>(
        std::chrono::high_resolution_clock::now() - t_cal).count();

    out.stats.level_cos = int(out.ct_cos->GetLevel());
    out.stats.level_sin = int(out.ct_sin->GetLevel());
    out.stats.nsd_cos   = int(out.ct_cos->GetNoiseScaleDeg());
    out.stats.nsd_sin   = int(out.ct_sin->GetNoiseScaleDeg());
    out.stats.total_ms  = std::chrono::duration<double, std::milli>(
        std::chrono::high_resolution_clock::now() - t_total).count();
    return out;
}

}  // namespace qamfbt::v5

#endif  // QAMFBT_WITH_OPENFHE
