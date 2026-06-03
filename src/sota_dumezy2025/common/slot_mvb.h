// Algorithm 1' — SlotsMVB (slot-encoded multi-value bootstrapping).
//
// Paper: Dumezy et al. 2025, Section 3.1. SlotsMVB is the modified MVB that
// stops at line 8 of Algorithm 1, leaving each LUT result in CKKS slot
// encoding (skipping SlotsToCoeffs and the final ModSwitch). This lets us
// stack additional CKKS leveled computations (cleaning, BMT, …) before
// converting back to RLWE.
//
// One EvalPower computation is shared across all input LUTs, which is why
// MVB / SlotsMVB are cheaper than running k separate AKP-FBTs.
//
// Preconditions:
//   - cc has been set up via EvalFBTSetup, EvalBootstrapKeyGen, EvalMultKeyGen
//     using PIn = 2^digitBitSize (the digit modulus).
//   - All entries in coeffs_per_lut have the same length (same Hermite degree).
//   - ct is a CKKS ciphertext at the input level expected by EvalFBT (the
//     bottom of the leveled-CKKS chain — typically the result of a
//     SchemeletRLWEMP::convert from an RLWE ciphertext at modulus Bigq).
//
// Output: slot-encoded CKKS ciphertexts {ct₅,i}, one per input LUT.

#pragma once

#include "openfhe.h"

#include <complex>
#include <cstdint>
#include <vector>

namespace dumezy2025 {

using lbcrypto::BigInteger;
using lbcrypto::Ciphertext;
using lbcrypto::ConstCiphertext;
using lbcrypto::CryptoContext;
using lbcrypto::DCRTPoly;

std::vector<Ciphertext<DCRTPoly>> SlotsMVB(
    const CryptoContext<DCRTPoly>& cc,
    ConstCiphertext<DCRTPoly>& ct,
    const std::vector<std::vector<std::complex<double>>>& coeffs_per_lut,
    uint32_t digitBitSize,
    const BigInteger& initialScaling,
    size_t order = 1);

// Overload for integer-coefficient LUTs (used for the binary case, where
// AKP-FBT internally builds coefficients as {f(1), f(0)-f(1)}).
std::vector<Ciphertext<DCRTPoly>> SlotsMVB(
    const CryptoContext<DCRTPoly>& cc,
    ConstCiphertext<DCRTPoly>& ct,
    const std::vector<std::vector<int64_t>>& coeffs_per_lut,
    uint32_t digitBitSize,
    const BigInteger& initialScaling,
    size_t order = 1);

}  // namespace dumezy2025
