// qam_lifting.h — integer <-> QAM-node lifting.
//
// Closes the input side of the end-to-end path: an integer index
// m ∈ {0,…,M−1} ↔ a QAM constellation node (ring i, angular t) ↔ the
// complex point z = r_i · exp(i(2π t/n_i + φ_i)).  The integer order
// is the canonical node enumeration (for i: for t:), so the CKKS slot
// index equals m.

#pragma once
#include "constellation.h"

#include <cstdint>
#include <vector>

namespace qamfbt::core {

struct QamNode {
    std::uint32_t ring = 0;     // ring index i
    std::uint32_t t    = 0;     // angular index within the ring
    double theta = 0.0;         // 2π t/n_i + φ_i
    double zre   = 0.0;         // r_i cos θ   (CKKS real channel)
    double zim   = 0.0;         // r_i sin θ   (CKKS imag channel)
};

// Cumulative ring offsets O_i = Σ_{j<i} n_j  (size k+1; O_k = M).
std::vector<std::uint64_t> RingOffsets(const Constellation& c);

// m → (ring i, angular t) → z.  m must be < M.
QamNode IntegerToQamNode(std::uint64_t m, const Constellation& c);

// (ring i, angular t) → m = O_i + t  (inverse of the above).
std::uint64_t QamNodeToInteger(std::uint32_t ring, std::uint32_t t,
                               const Constellation& c);

// Fixed-seed random p-to-p LUT over m in {0,...,M-1}. Draw order is the
// canonical enumeration, so LUT[m] targets IntegerToQamNode(m).
std::vector<int> MakeRandomLUT(std::uint64_t M, std::uint32_t p,
                               std::uint64_t seed);

}  // namespace qamfbt::core
