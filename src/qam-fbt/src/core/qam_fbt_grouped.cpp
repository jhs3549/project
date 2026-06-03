#include "qam_fbt_grouped.h"

namespace qamfbt::core {

const char* GroupStrategyName(GroupStrategy s) {
    switch (s) {
        case GroupStrategy::ContiguousA: return "ContiguousA";
        case GroupStrategy::BalancedB:   return "BalancedB";
        case GroupStrategy::Interleaved: return "Interleaved";
    }
    return "?";
}

std::vector<std::vector<std::uint32_t>> MakeRingGroups(
    std::uint32_t k, GroupStrategy s, std::uint32_t gs) {
    std::vector<std::vector<std::uint32_t>> grp;
    if (k == 0) return grp;
    if (gs == 0) gs = 8;
    const std::uint32_t g = (k + gs - 1) / gs;          // ceil(k/gs)

    switch (s) {
        case GroupStrategy::ContiguousA: {
            // chunks of gs: [0..gs-1],[gs..2gs-1],…  (last ≤ gs)
            for (std::uint32_t b = 0; b < k; b += gs) {
                std::vector<std::uint32_t> blk;
                for (std::uint32_t i = b; i < b + gs && i < k; ++i)
                    blk.push_back(i);
                grp.push_back(std::move(blk));
            }
            break;
        }
        case GroupStrategy::BalancedB: {
            // g balanced contiguous blocks: sizes differ by ≤1.
            const std::uint32_t base = k / g, rem = k % g;
            std::uint32_t start = 0;
            for (std::uint32_t h = 0; h < g; ++h) {
                const std::uint32_t sz = base + (h < rem ? 1u : 0u);
                std::vector<std::uint32_t> blk;
                for (std::uint32_t i = 0; i < sz; ++i)
                    blk.push_back(start + i);
                start += sz;
                grp.push_back(std::move(blk));
            }
            break;
        }
        case GroupStrategy::Interleaved: {
            grp.assign(g, {});
            for (std::uint32_t i = 0; i < k; ++i)
                grp[i % g].push_back(i);
            break;
        }
    }
    return grp;
}

}  // namespace qamfbt::core
