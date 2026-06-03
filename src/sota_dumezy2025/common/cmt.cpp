#include "cmt.h"
#include "op_counter.h"

#include "scheme/ckksrns/ckksrns-cryptoparameters.h"

#include <chrono>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace dumezy2025 {

namespace {

// Mirror of LeveledSHECKKSRNS::GetElementForEvalMult (NATIVEINT==64 path).
// We replicate it here because the OpenFHE method is `private`, and we want
// to compute per-tower CRT factors directly inside CMT's LUTfold loop —
// avoiding the per-call Ciphertext::Clone that EvalMult(ct, double) performs.
//
// Output: factors[t] = round(operand * scaleFactor / approxFactor)·approxFactor mod q_t.
// Matches OpenFHE's logApprox-based wide-operand splitting.
std::vector<DCRTPoly::Integer>
ComputeCtScalarFactors(const Ciphertext<DCRTPoly>& ct, double operand) {
    const auto cryptoParams = std::dynamic_pointer_cast<lbcrypto::CryptoParametersCKKSRNS>(
        ct->GetCryptoParameters());

    const std::vector<DCRTPoly>& cv = ct->GetElements();
    const uint32_t numTowers        = cv[0].GetNumOfElements();
    std::vector<DCRTPoly::Integer> moduli(numTowers);
    for (uint32_t i = 0; i < numTowers; ++i)
        moduli[i] = cv[0].GetElementAtIndex(i).GetModulus();

    const double scFactor = cryptoParams->GetScalingFactorReal(ct->GetLevel());

#if defined(HAVE_INT128)
    using DoubleInteger = __int128;
    constexpr int32_t MAX_BITS_IN_WORD_LOCAL = 125;
#else
    using DoubleInteger = int64_t;
    constexpr int32_t MAX_BITS_IN_WORD_LOCAL =
        lbcrypto::LargeScalingFactorConstants::MAX_BITS_IN_WORD;
#endif

    int32_t logApprox  = 0;
    const double res   = std::fabs(operand * scFactor);
    if (res > 0) {
        const int32_t logSF    = static_cast<int32_t>(std::ceil(std::log2(res)));
        const int32_t logValid = (logSF <= MAX_BITS_IN_WORD_LOCAL) ? logSF : MAX_BITS_IN_WORD_LOCAL;
        logApprox              = logSF - logValid;
    }
    const double approxFactor = std::pow(2.0, logApprox);

    DoubleInteger large    = static_cast<DoubleInteger>(
        operand / approxFactor * scFactor + 0.5);
    DoubleInteger large_abs = (large < 0) ? -large : large;
    const DoubleInteger bound = (DoubleInteger{1} << 63);

    std::vector<DCRTPoly::Integer> factors(numTowers);

    if (large_abs >= bound) {
        // Wide operand: split into hi*2^32 + lo, accumulate per tower.
        const int64_t bigFactor = static_cast<int64_t>(1) << 32;
        DoubleInteger hi = large / bigFactor;
        DoubleInteger lo = large - hi * bigFactor;
        for (uint32_t i = 0; i < numTowers; ++i) {
            const auto& q = moduli[i];
            DCRTPoly::Integer hiI(static_cast<uint64_t>(hi < 0 ? -hi : hi));
            DCRTPoly::Integer loI(static_cast<uint64_t>(lo < 0 ? -lo : lo));
            DCRTPoly::Integer hiR = hiI.Mod(q);
            DCRTPoly::Integer loR = loI.Mod(q);
            if (hi < 0) hiR = q - hiR;
            if (lo < 0) loR = q - loR;
            DCRTPoly::Integer bigR(static_cast<uint64_t>(bigFactor));
            bigR.ModEq(q);
            DCRTPoly::Integer combined = hiR.ModMul(bigR, q).ModAdd(loR, q);
            factors[i] = combined;
        }
        logApprox += 32;  // we split by another factor of 2^32
    } else {
        // Simple path: |operand * scFactor| fits in int64.
        const int64_t large64 = static_cast<int64_t>(large);
        DCRTPoly::Integer absLarge(static_cast<uint64_t>(large64 < 0 ? -large64 : large64));
        for (uint32_t i = 0; i < numTowers; ++i) {
            const auto& q = moduli[i];
            DCRTPoly::Integer reduced = absLarge.Mod(q);
            factors[i] = (large64 < 0) ? (q - reduced) : reduced;
        }
    }

    if (logApprox > 0) {
        const int64_t intStep = static_cast<int64_t>(1) << logApprox;
        DCRTPoly::Integer scalarApprox(static_cast<uint64_t>(intStep));
        for (uint32_t i = 0; i < numTowers; ++i) {
            DCRTPoly::Integer step = scalarApprox.Mod(moduli[i]);
            factors[i] = factors[i].ModMul(step, moduli[i]);
        }
    }
    return factors;
}

}  // namespace

Ciphertext<DCRTPoly> CMT(const CryptoContext<DCRTPoly>& cc,
                          const std::vector<CtVec>& ctIndicators,
                          const std::vector<double>& lut) {
    OpCounter::Increment(OpKind::LUTfold_Calls);
    const size_t n_d = ctIndicators.size();
    if (n_d == 0) {
        throw std::invalid_argument("CMT: ctIndicators is empty");
    }
    const size_t p = ctIndicators[0].size();
    if (p < 2) {
        throw std::invalid_argument("CMT: base p must be >= 2");
    }
    for (size_t i = 0; i < n_d; ++i) {
        if (ctIndicators[i].size() != p) {
            throw std::invalid_argument(
                "CMT: all digit indicator vectors must have the same length p");
        }
    }
    size_t P = 1;
    for (size_t i = 0; i < n_d; ++i) P *= p;
    if (lut.size() != P) {
        throw std::invalid_argument("CMT: lut.size() must equal p^n_d");
    }

    // Special case n_d == 1: pure scalar fold.
    //   result = Σ_a lut[a] · ctIndicators[0][a]
    if (n_d == 1) {
        Ciphertext<DCRTPoly> result;
        for (size_t a = 0; a < p; ++a) {
            const double coef = lut[a];
            if (coef == 0.0) continue;
            auto term = cc->EvalMult(ctIndicators[0][a], coef);
            if (!result) result = term;
            else result = cc->EvalAdd(result, term);
        }
        if (!result) {
            result = cc->EvalMult(ctIndicators[0][0], 0.0);
        }
        return result;
    }

    using clk = std::chrono::high_resolution_clock;
    auto sec_since = [](clk::time_point t) {
        return std::chrono::duration<double>(clk::now() - t).count();
    };

    // ── Step 1: split into LSB / MSB chunks (Algorithm 6 lines 3–4) ───────
    //   lsb_count = ⌈n_d / 2⌉,  msb_count = n_d − lsb_count.
    const size_t lsb_count = (n_d + 1) / 2;
    const size_t msb_count = n_d - lsb_count;

    size_t alpha = 1;   // p^lsb_count
    for (size_t i = 0; i < lsb_count; ++i) alpha *= p;
    size_t beta  = 1;   // p^msb_count
    for (size_t i = 0; i < msb_count; ++i) beta *= p;

    auto t_klsb = clk::now();
    std::vector<CtVec> ctLSB(ctIndicators.begin(),
                              ctIndicators.begin() + lsb_count);
    auto ctKLSB = KProduct(cc, ctLSB);  // length alpha
    const double dt_klsb = sec_since(t_klsb);

    // ── Step 2: KProduct of MSB chunk ─────────────────────────────────────
    auto t_kmsb = clk::now();
    std::vector<CtVec> ctMSB(ctIndicators.begin() + lsb_count,
                              ctIndicators.end());
    auto ctKMSB = KProduct(cc, ctMSB);  // length beta
    const double dt_kmsb = sec_since(t_kmsb);

    // ── Diagnostic: ctKMSB metadata (paper-comparison) ───────────────────
    {
        const auto& kmsb0 = ctKMSB[0];
        const uint32_t kmsb_level    = kmsb0->GetLevel();
        const uint32_t kmsb_towers   = kmsb0->GetElements()[0].GetNumOfElements();
        const uint32_t kmsb_scaleDeg = kmsb0->GetNoiseScaleDeg();
        std::cout << "  [CMT/LUTfold-pre] ctKMSB level=" << kmsb_level
                  << " towers=" << kmsb_towers
                  << " scaleDeg=" << kmsb_scaleDeg
                  << " scalingFactor=" << kmsb0->GetScalingFactor() << "\n";
    }

    // ── Step 3: ctKMSBLut[a] = Σ_b ctKMSB[b] · LUT[a + b·alpha] ───────────
    // CMT_DIRECT=1: direct DCRTPoly accumulation — skips per-term Ciphertext
    //   clone in EvalMult. Uses our ComputeCtScalarFactors helper (mirrors
    //   the private GetElementForEvalMult) plus DCRTPoly::Times + +=.
    // CMT_DIRECT=0 (default): original EvalMult+EvalAddInPlace path.
    const char* direct_env = std::getenv("CMT_DIRECT");
    const bool use_direct = (direct_env != nullptr && std::atoi(direct_env) != 0);
    auto t_lutfold = clk::now();
    CtVec ctKMSBLut(alpha);
    size_t nz_terms = 0;
    if (use_direct) {
        const auto& kmsb0 = ctKMSB[0];
        const auto cryptoParamsKMSB = std::dynamic_pointer_cast<
            lbcrypto::CryptoParametersCKKSRNS>(kmsb0->GetCryptoParameters());
        const auto& kmsb_params  = kmsb0->GetElements()[0].GetParams();
        const uint32_t kmsb_scaleDeg = kmsb0->GetNoiseScaleDeg();
        const double kmsb_scalingFactor = kmsb0->GetScalingFactor();
        const double kmsb_scFactor = cryptoParamsKMSB->GetScalingFactorReal(
            kmsb0->GetLevel());

        for (size_t a = 0; a < alpha; ++a) {
            DCRTPoly acc0(kmsb_params, Format::EVALUATION, /*initializeElementToZero=*/true);
            DCRTPoly acc1(kmsb_params, Format::EVALUATION, true);
            bool any_nz = false;
            for (size_t b = 0; b < beta; ++b) {
                const double coef = lut[a + b * alpha];
                if (coef == 0.0) continue;
                ++nz_terms;
                auto factors = ComputeCtScalarFactors(ctKMSB[b], coef);
                const auto& src = ctKMSB[b]->GetElements();
                if (!any_nz) {
                    acc0 = src[0].Times(factors);
                    acc1 = src[1].Times(factors);
                    any_nz = true;
                } else {
                    acc0 += src[0].Times(factors);
                    acc1 += src[1].Times(factors);
                }
            }
            Ciphertext<DCRTPoly> result;
            if (!any_nz) {
                result = cc->EvalMult(ctKMSB[0], 0.0);
            } else {
                result = ctKMSB[0]->Clone();   // metadata clone (still copies elements;
                                                // overwritten next)
                auto& elem = result->GetElements();
                elem[0] = std::move(acc0);
                elem[1] = std::move(acc1);
                result->SetNoiseScaleDeg(kmsb_scaleDeg + 1);
                result->SetScalingFactor(kmsb_scalingFactor * kmsb_scFactor);
            }
            ctKMSBLut[a] = std::move(result);
        }
    } else {
        // Baseline: high-level EvalMult + EvalAddInPlace.
        for (size_t a = 0; a < alpha; ++a) {
            Ciphertext<DCRTPoly> acc;
            for (size_t b = 0; b < beta; ++b) {
                const double coef = lut[a + b * alpha];
                if (coef == 0.0) continue;
                ++nz_terms;
                auto term = cc->EvalMult(ctKMSB[b], coef);
                if (!acc) acc = std::move(term);
                else cc->EvalAddInPlace(acc, term);
            }
            if (!acc) {
                acc = cc->EvalMult(ctKMSB[0], 0.0);
            }
            ctKMSBLut[a] = std::move(acc);
        }
    }
    const double dt_lutfold = sec_since(t_lutfold);

    // Align levels of ctKLSB and ctKMSBLut before the final ciphertext mul.
    auto t_align = clk::now();
    const size_t lvl_klsb = ctKLSB[0]->GetLevel();
    const size_t lvl_kmsb = ctKMSBLut[0]->GetLevel();
    if (lvl_klsb < lvl_kmsb) {
        const size_t drop = lvl_kmsb - lvl_klsb;
        for (auto& c : ctKLSB) cc->LevelReduceInPlace(c, nullptr, drop);
    } else if (lvl_kmsb < lvl_klsb) {
        const size_t drop = lvl_klsb - lvl_kmsb;
        for (auto& c : ctKMSBLut) cc->LevelReduceInPlace(c, nullptr, drop);
    }
    const double dt_align = sec_since(t_align);

    // ── Step 4: result = Σ_a Mul(ctKLSB[a], ctKMSBLut[a]) ─────────────────
    // Lazy ModReduce: accumulate ct×ct products at scaleDeg=2 then ModReduce
    // ONCE at the end.  Saves alpha−1 ModReduce calls (each ~tens of ms at
    // N=2^16) — the prods all have matching scaleDeg so EvalAdd preserves it.
    double dt_ctmul = 0.0, dt_ctadd = 0.0, dt_modred_final = 0.0;
    Ciphertext<DCRTPoly> result;
    for (size_t a = 0; a < alpha; ++a) {
        auto t_m = clk::now();
        auto prod = cc->EvalMult(ctKLSB[a], ctKMSBLut[a]);
        OpCounter::Increment(OpKind::CMT_Combine_CTxCT);
        dt_ctmul += sec_since(t_m);

        auto t_a = clk::now();
        if (!result) result = prod;
        else cc->EvalAddInPlace(result, prod);
        dt_ctadd += sec_since(t_a);
    }

    // Single ModReduce at the end of the combine (lazy).
    auto t_mr = clk::now();
    if (result && result->GetNoiseScaleDeg() > 1) {
        cc->ModReduceInPlace(result);
    }
    dt_modred_final = sec_since(t_mr);

    std::cout << "  [CMT breakdown]"
              << " KProd_LSB(" << lsb_count << ")=" << dt_klsb << "s"
              << " KProd_MSB(" << msb_count << ")=" << dt_kmsb << "s"
              << " LUTfold(" << alpha << "x" << beta
              << ", nz=" << nz_terms << ")=" << dt_lutfold << "s"
              << " align=" << dt_align << "s"
              << " ctMul(" << alpha << ")=" << dt_ctmul << "s"
              << " ctAdd=" << dt_ctadd << "s"
              << " final_modred=" << dt_modred_final << "s\n";
    return result;
}

}  // namespace dumezy2025
