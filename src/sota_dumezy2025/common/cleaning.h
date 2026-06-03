// Cleaning polynomials for noise reduction on binary-valued ciphertexts.
//
// Paper: Dumezy et al. 2025, Section 4.2.
//
// G_id(X)    = 3X² − 2X³                   (Hermite identity gate, BLEACH/DMPS24)
// G_and(X,Y) = 5X²Y² − 2X³Y² − 2X²Y³        (Hermite AND gate, paper eq. unnumbered)
//
// Both are constructed so all relevant partial derivatives vanish at the
// binary corners {0, 1}. By Taylor's theorem, this gives quadratic noise
// suppression at the corners (i.e., ε → O(ε²)).
//
// Used in BMT-FBT (Algorithm 5):
//   - G_id is applied to each binary digit produced by FDD before BMT
//     (mandatory for log P > 12; optional but cheap otherwise).
//   - G_and replaces ciphertext × ciphertext multiplications inside
//     KProduct to further reduce error magnitude before scalar muls.

#pragma once

#include "openfhe.h"

namespace dumezy2025 {

using lbcrypto::Ciphertext;
using lbcrypto::CryptoContext;
using lbcrypto::DCRTPoly;

// G_id(X) = 3X² − 2X³   (consumes 2 multiplicative levels)
Ciphertext<DCRTPoly> apply_G_id(const CryptoContext<DCRTPoly>& cc,
                                 const Ciphertext<DCRTPoly>& ct);

// G_and(X, Y) = 5X²Y² − 2X³Y² − 2X²Y³   (consumes 3 multiplicative levels)
//             = X²Y² · (5 − 2X − 2Y)
Ciphertext<DCRTPoly> apply_G_and(const CryptoContext<DCRTPoly>& cc,
                                  const Ciphertext<DCRTPoly>& ct_x,
                                  const Ciphertext<DCRTPoly>& ct_y);

}  // namespace dumezy2025
