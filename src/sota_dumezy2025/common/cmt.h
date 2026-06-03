// Algorithm 6 — Cleaning Multiplexer Tree (CMT) for CKKS.
//
// Paper: Dumezy et al. 2025, "Evaluating Larger Lookup Tables using CKKS",
// Section 4.3.
//
// Generalization of BMT (Algorithm 4) to base p > 2. Given n_d vectors of
// p indicator ciphertexts each (encoding I_i = 𝟙[d_i(x) = k] for digit i,
// value k), evaluate f(x) = LUT[x] for x = Σ d_i · p^i.
//
// Equivalence: BMT(ctDigits, lut) = CMT({(1-x_i, x_i)}, lut, p=2).
//
// Multiplicative depth:   ⌈log(n_d)⌉
// Ciphertext × ciphertext muls: Θ(p^(n_d/2)) for the final ct×ct combine,
//                               plus the KProduct binary-tree cost.
// Scalar muls + adds:     Θ(p^n_d) = Θ(P).
//
// Layout convention:
//   - ctIndicators[i]    = vector of length p, with ctIndicators[i][k]
//                          encrypting 𝟙[d_i(x) = k].
//   - ctIndicators[0]    is the LSB digit (weight p^0).
//   - lut[j] = f(j)      where j = Σ_i d_i · p^i.

#pragma once

#include "kproduct.h"

#include <vector>

namespace dumezy2025 {

// Evaluate LUT(f) homomorphically given indicator-vector ciphertexts.
//
//   ctIndicators.size() = n_d (number of digits).
//   ctIndicators[i].size() = p (base).
//   lut.size() = p^n_d = P.
//
// Returns a CKKS ciphertext encrypting f(x) where x = Σ_i d_i · p^i.
Ciphertext<DCRTPoly> CMT(const CryptoContext<DCRTPoly>& cc,
                          const std::vector<CtVec>& ctIndicators,
                          const std::vector<double>& lut);

}  // namespace dumezy2025
