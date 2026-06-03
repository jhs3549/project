#include "bmt.h"

#include <stdexcept>

namespace dumezy2025 {

Ciphertext<DCRTPoly> BMT(const CryptoContext<DCRTPoly>& cc,
                          const std::vector<Ciphertext<DCRTPoly>>& ctDigits,
                          const std::vector<double>& lut) {
    const size_t logP = ctDigits.size();
    if (logP == 0) {
        throw std::invalid_argument("BMT: ctDigits is empty");
    }
    const size_t P = size_t{1} << logP;
    if (lut.size() != P) {
        throw std::invalid_argument("BMT: lut.size() must equal 2^(logP)");
    }

    // ── Step 1: ctDigitVec_i = (1 − x_i, x_i)  (Algorithm 4 line 2) ────────
    //
    // The constant we subtract from must match the FBT slot-encoding of the
    // input ciphertext.  Two cases:
    //  * Fully-packed (slots == M/4): N RLWE values pack as (re, im) pairs in
    //    N/2 CKKS slots.  A real-valued constant c subtracts as
    //    (c - re, -im) instead of (c - re, c - im), so we need a complex
    //    constant 1 + 1i to act uniformly on both halves.
    //  * Sparse-packed (slots < M/4): each CKKS slot holds one real RLWE
    //    coefficient; the imaginary part is ignored.  A real constant 1 + 0i
    //    is the right choice — using 1 + 1i would inject phantom imag values
    //    that propagate through KProduct and break BMT.
    const size_t numSlotsCKKS = ctDigits[0]->GetSlots();
    const uint32_t M          = cc->GetCyclotomicOrder();
    const bool fullyPacked    = (numSlotsCKKS == M / 4);
    const uint32_t lvl_in     = ctDigits[0]->GetLevel();
    const std::complex<double> ones_value =
        fullyPacked ? std::complex<double>(1.0, 1.0)
                    : std::complex<double>(1.0, 0.0);
    std::vector<std::complex<double>> ones_packed(numSlotsCKKS, ones_value);
    auto pt_one = cc->MakeCKKSPackedPlaintext(ones_packed,
                                                 /*noiseScaleDeg=*/1,
                                                 /*level=*/lvl_in,
                                                 /*params=*/nullptr,
                                                 /*slots=*/numSlotsCKKS);
    std::vector<CtVec> ctDigitVecs(logP);
    for (size_t i = 0; i < logP; ++i) {
        auto one_minus = cc->EvalSub(pt_one, ctDigits[i]);
        ctDigitVecs[i] = {one_minus, ctDigits[i]};
    }

    // ── Step 2: split into LSB / MSB chunks (Algorithm 4 lines 3–4) ───────
    //   lsb_count = ⌈log P / 2⌉,  msb_count = log P − lsb_count.
    const size_t lsb_count = (logP + 1) / 2;
    const size_t msb_count = logP - lsb_count;
    const size_t alpha = size_t{1} << lsb_count;
    const size_t beta  = size_t{1} << msb_count;  // 1 if msb_count == 0

    std::vector<CtVec> ctLSB(ctDigitVecs.begin(),
                              ctDigitVecs.begin() + lsb_count);
    auto ctKLSB = KProduct(cc, ctLSB);  // length α

    // ── Special case: log P == 1 (no MSB chunk) ───────────────────────────
    //   result = Σ_a ctKLSB[a] · LUT[a]  — pure scalar fold.
    if (msb_count == 0) {
        Ciphertext<DCRTPoly> result;
        for (size_t a = 0; a < alpha; ++a) {
            const double coef = lut[a];
            if (coef == 0.0) continue;
            auto term = cc->EvalMult(ctKLSB[a], coef);
            if (!result) result = term;
            else result = cc->EvalAdd(result, term);
        }
        if (!result) {
            // All LUT entries zero — return a zero ciphertext at this level.
            result = cc->EvalMult(ctKLSB[0], 0.0);
        }
        return result;
    }

    // ── Step 3: KProduct of the MSB half (Algorithm 4 line 6) ─────────────
    std::vector<CtVec> ctMSB(ctDigitVecs.begin() + lsb_count,
                              ctDigitVecs.end());
    auto ctKMSB = KProduct(cc, ctMSB);  // length β

    // ── Step 4: ctKMSBLut[a] = Σ_b ctKMSB[b] · LUT[a + b·α]  (Eq. 3) ──────
    //   This is (vec^{-1}_{α,β}(LUT) · KMSB)[a], where vec^{-1} reshapes
    //   LUT column-major into an α × β matrix.
    CtVec ctKMSBLut(alpha);
    for (size_t a = 0; a < alpha; ++a) {
        Ciphertext<DCRTPoly> acc;
        for (size_t b = 0; b < beta; ++b) {
            const double coef = lut[a + b * alpha];
            if (coef == 0.0) continue;
            auto term = cc->EvalMult(ctKMSB[b], coef);
            if (!acc) acc = term;
            else acc = cc->EvalAdd(acc, term);
        }
        if (!acc) {
            acc = cc->EvalMult(ctKMSB[0], 0.0);
        }
        ctKMSBLut[a] = acc;
    }

    // Align levels of ctKLSB and ctKMSBLut before the final ciphertext mul.
    const size_t lvl_klsb = ctKLSB[0]->GetLevel();
    const size_t lvl_kmsb = ctKMSBLut[0]->GetLevel();
    if (lvl_klsb < lvl_kmsb) {
        const size_t drop = lvl_kmsb - lvl_klsb;
        for (auto& c : ctKLSB) cc->LevelReduceInPlace(c, nullptr, drop);
    } else if (lvl_kmsb < lvl_klsb) {
        const size_t drop = lvl_klsb - lvl_kmsb;
        for (auto& c : ctKMSBLut) cc->LevelReduceInPlace(c, nullptr, drop);
    }

    // ── Step 5: result = Σ_a Mul(ctKLSB[a], ctKMSBLut[a])  (lines 9–10) ───
    Ciphertext<DCRTPoly> result;
    for (size_t a = 0; a < alpha; ++a) {
        auto prod = cc->EvalMult(ctKLSB[a], ctKMSBLut[a]);
        cc->ModReduceInPlace(prod);
        if (!result) result = prod;
        else result = cc->EvalAdd(result, prod);
    }

    // Normalize noise scale degree to 1 for downstream EvalHomDecoding.
    if (result && result->GetNoiseScaleDeg() > 1) {
        cc->ModReduceInPlace(result);
    }
    return result;
}

}  // namespace dumezy2025
