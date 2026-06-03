#include "slot_mvb.h"

#include <stdexcept>

namespace dumezy2025 {

namespace {

template <typename Coeff>
std::vector<Ciphertext<DCRTPoly>>
SlotsMVB_impl(const CryptoContext<DCRTPoly>& cc,
              ConstCiphertext<DCRTPoly>& ct,
              const std::vector<std::vector<Coeff>>& coeffs_per_lut,
              uint32_t digitBitSize,
              const BigInteger& initialScaling,
              size_t order) {
    if (coeffs_per_lut.empty()) {
        throw std::invalid_argument("SlotsMVB: empty coefficient list");
    }
    const size_t deg = coeffs_per_lut[0].size();
    for (const auto& c : coeffs_per_lut) {
        if (c.size() != deg) {
            throw std::invalid_argument(
                "SlotsMVB: all LUT coefficient vectors must have the same "
                "length (EvalPower output is shared across LUTs)");
        }
    }

    // Algorithm 1, lines 1-5: shared precompute (CtS, EvalExp, EvalPower).
    auto precomp = cc->EvalMVBPrecompute(ct, coeffs_per_lut[0],
                                          digitBitSize, initialScaling, order);

    // Algorithm 1, lines 6-8 (no decoding — i.e. omit lines 9-11): per-LUT
    // Paterson-Stockmeyer evaluation + real-part extraction.
    std::vector<Ciphertext<DCRTPoly>> outputs;
    outputs.reserve(coeffs_per_lut.size());
    for (const auto& coeffs : coeffs_per_lut) {
        outputs.push_back(
            cc->EvalMVBNoDecoding(precomp, coeffs, digitBitSize, order));
    }
    return outputs;
}

}  // namespace

std::vector<Ciphertext<DCRTPoly>> SlotsMVB(
    const CryptoContext<DCRTPoly>& cc,
    ConstCiphertext<DCRTPoly>& ct,
    const std::vector<std::vector<std::complex<double>>>& coeffs_per_lut,
    uint32_t digitBitSize,
    const BigInteger& initialScaling,
    size_t order) {
    return SlotsMVB_impl(cc, ct, coeffs_per_lut, digitBitSize, initialScaling, order);
}

std::vector<Ciphertext<DCRTPoly>> SlotsMVB(
    const CryptoContext<DCRTPoly>& cc,
    ConstCiphertext<DCRTPoly>& ct,
    const std::vector<std::vector<int64_t>>& coeffs_per_lut,
    uint32_t digitBitSize,
    const BigInteger& initialScaling,
    size_t order) {
    return SlotsMVB_impl(cc, ct, coeffs_per_lut, digitBitSize, initialScaling, order);
}

}  // namespace dumezy2025
