// Algorithm 3 — Kronecker products of CKKS ciphertext vectors.
//
// Paper: Dumezy et al. 2025, "Evaluating Larger Lookup Tables using CKKS",
// Section 4.1.
//
// Given n vectors of CKKS ciphertexts {ctVec_r}_{r=1..n}, compute their
// Kronecker product (i.e., tensor product) using a balanced binary tree
// to minimize multiplicative depth (= ⌈log n⌉) and total number of
// ciphertext multiplications (≈ p^n where p = avg vector length).
//
// Used as the core building block of BMT (Algorithm 4) and CMT (Algorithm 6).

#pragma once

#include "openfhe.h"

#include <vector>

namespace dumezy2025 {

using lbcrypto::Ciphertext;
using lbcrypto::CryptoContext;
using lbcrypto::DCRTPoly;

using CtVec = std::vector<Ciphertext<DCRTPoly>>;

// Kronecker product of n input vectors (binary-tree evaluation).
// Returns a single vector of length p_1 · p_2 · … · p_n.
//
// Multiplicative depth: ⌈log n⌉
// Total multiplications: Σ_{i=1..⌈log n⌉} n · p^{2^i} / 2^i  ≈ p^n  (dominated by last step)
//
// The order of indices in the output: result[k] = ctVec_1[i_1] · ctVec_2[i_2] · … · ctVec_n[i_n]
// where k = i_1 + i_2 · p_1 + i_3 · p_1·p_2 + … (column-major / lex order).
CtVec KProduct(const CryptoContext<DCRTPoly>& cc,
                const std::vector<CtVec>& ctVecs);

}  // namespace dumezy2025
