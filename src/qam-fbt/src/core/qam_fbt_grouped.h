// qam_fbt_grouped.h — ring-group split utilities.
//
// Ring-group split keeps the global Hermite cardinal gates
// (G_i(r_j²)=δ_ij over all k rings) and partitions only the term sum:
//   F(z) = Σ_h ( Σ_{i∈I_h} G_i(|z|²)·A_i(z) )
// Each group ciphertext accumulates at most group_size ring terms; the
// final output is the sum of group ciphertexts.

#pragma once
#include <cstdint>
#include <vector>

namespace qamfbt::core {

enum class GroupStrategy {
    ContiguousA,   // chunks of group_size: k=10→[0..7][8..9]
    BalancedB,     // g balanced contiguous blocks: k=10→[0..4][5..9]
    Interleaved    // i % g  (diagnostic only)
};

// Partition ring indices 0..k−1 into groups.  Number of groups
// g = ceil(k / group_size); every ring appears in exactly one group;
// each group has ≤ group_size rings (ContiguousA) or ≈k/g balanced
// (BalancedB). group_size defaults to 8.
std::vector<std::vector<std::uint32_t>> MakeRingGroups(
    std::uint32_t k, GroupStrategy s, std::uint32_t group_size = 8);

const char* GroupStrategyName(GroupStrategy s);

}  // namespace qamfbt::core
