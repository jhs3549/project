// Algorithm 4 — Binary Multiplexer Tree (BMT) for CKKS.
//
// Paper: Dumezy et al. 2025, "Evaluating Larger Lookup Tables using CKKS",
// Section 4.1.
//
// Given log P ciphertexts encrypting the binary digits of x ∈ [0, P-1] and a
// LUT (length-P plaintext vector), homomorphically evaluate f(x) = LUT[x]
// using the binary multiplexer tree decomposition of Equation (3):
//
//     f(x) = (KLSB)^T · vec^{-1}_{α,β}(LUT) · KMSB
//
// where α = 2^⌈log√P⌉, β = 2^(log P − ⌈log√P⌉), and KLSB / KMSB are the
// Kronecker products of the (1-x_i, x_i) vectors over the LSB / MSB halves
// of the bit decomposition.
//
// Multiplicative depth:   ⌈log(log P)⌉
// Ciphertext × ciphertext muls:  Θ(√P)  (plus log P bits used by KProducts)
// Scalar muls + adds:     Θ(P)
//
// Bit / LUT layout convention used by this implementation:
//   - ctDigits[0]    = LSB bit  (weight 2^0)
//   - ctDigits[i]    = bit with weight 2^i
//   - lut[k] = f(k)  for k = bit_0 + bit_1·2 + … + bit_{log P − 1}·2^{log P − 1}
//
// The LSB chunk (first ⌈log P / 2⌉ bits) yields the index a, the MSB chunk
// yields the index b, and x = a + b·α. The implementation reshapes the LUT
// in the matching column-major form and produces a single ciphertext
// encrypting LUT[x].
//
// Notes on the paper's pseudocode:
//   - The paper's index formula  LUT[j + (i-1)·l_LSB]  (line 9) is a
//     transposed-convention restatement of the same operation; for the
//     paper's experiments (log P even ⇒ α = β = √P) the two conventions are
//     equivalent up to LUT relabeling. We use the natural-convention form.

#pragma once

#include "kproduct.h"

#include <vector>

namespace dumezy2025 {

// Evaluate LUT(f) homomorphically given binary-digit ciphertexts.
//
//   ctDigits.size() = log_2(P), each ciphertext encrypting a bit ∈ {0,1}.
//   lut.size()      = P.
//
// Returns a CKKS ciphertext encrypting f(x) where x is the integer formed
// by the bits.
Ciphertext<DCRTPoly> BMT(const CryptoContext<DCRTPoly>& cc,
                          const std::vector<Ciphertext<DCRTPoly>>& ctDigits,
                          const std::vector<double>& lut);

}  // namespace dumezy2025
