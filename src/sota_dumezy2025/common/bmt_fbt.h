// Algorithm 5 — Binary Multiplexer Tree Functional Bootstrapping (BMT-FBT).
//
// Paper: Dumezy et al. 2025, Section 4.2.
//
//   1. {ctDigit_i}_{i=1..logP}  ← FDD(ct, ∅, p=2, P)
//   2. clean({ctDigit_i})                   ▷ G_id (mandatory for log P > 12)
//   3. ctResult'  ← BMT({ctDigit_i}, LUT(f))
//   4. ctResult   ← SlotsToCoeffs(ctResult')
//   5. return ModSwitch(ctResult, Q)
//
// Pulls together Algorithm 2 (FDD), the cleaning polynomial G_id, Algorithm 4
// (BMT) and the trailing slot→coefficient/RLWE conversion.
//
// Output is a vector<Poly> RLWE pair at modulus setup.Q encoding f(x) for
// each input slot, with plaintext modulus setup.PInput.
//
// CKKS context setup notes (BinaryFBTSetup):
//   - levelsAfter must be ≥ ⌈log₂(log P)⌉ + (apply_cleaning ? 2 : 0)
//     so that BMT and the optional G_id cleaning fit in the post-MVB chain.

#pragma once

#include "fdd.h"

#include <vector>

namespace dumezy2025 {

// Run the full BMT-FBT pipeline on an RLWE-packed integer ciphertext.
//
//   ctxtBFV     RLWE polys at modulus setup.QBFVInit (raw EncryptCoeff output)
//   lut         length-(2^logP) plaintext LUT, with lut[k] = f(k)
//   apply_cleaning   if true, applies G_id to each digit before BMT
//                    (recommended when log P > 12 per the paper)
//
// Returns the RLWE polys at modulus setup.Q encoding f(x) per input slot.
std::vector<lbcrypto::Poly>
BMT_FBT(const BinaryFBTSetup&         setup,
        std::vector<lbcrypto::Poly>   ctxtBFV,
        const std::vector<double>&    lut,
        bool                          apply_cleaning = false);

}  // namespace dumezy2025
