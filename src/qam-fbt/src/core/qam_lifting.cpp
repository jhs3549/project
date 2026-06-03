#include "qam_lifting.h"

#include <cmath>
#include <random>

namespace qamfbt::core {

std::vector<std::uint64_t> RingOffsets(const Constellation& c) {
    std::vector<std::uint64_t> off(c.k + 1, 0);
    for (std::uint32_t i = 0; i < c.k; ++i)
        off[i + 1] = off[i] + c.n[i];
    return off;
}

QamNode IntegerToQamNode(std::uint64_t m, const Constellation& c) {
    QamNode nd;
    const auto off = RingOffsets(c);
    std::uint32_t i = 0;
    while (i + 1 < c.k && m >= off[i + 1]) ++i;
    const std::uint32_t t = std::uint32_t(m - off[i]);
    nd.ring = i;
    nd.t = t;
    nd.theta = 2.0 * M_PI * double(t) / double(c.n[i]) + c.phi[i];
    nd.zre = c.r[i] * std::cos(nd.theta);
    nd.zim = c.r[i] * std::sin(nd.theta);
    return nd;
}

std::uint64_t QamNodeToInteger(std::uint32_t ring, std::uint32_t t,
                               const Constellation& c) {
    std::uint64_t m = 0;
    for (std::uint32_t j = 0; j < ring && j < c.k; ++j) m += c.n[j];
    return m + t;
}

std::vector<int> MakeRandomLUT(std::uint64_t M, std::uint32_t p,
                               std::uint64_t seed) {
    std::vector<int> lut(M, 0);
    std::mt19937_64 rng(seed);
    std::uniform_int_distribution<int> Du(0, int(p) - 1);
    for (std::uint64_t m = 0; m < M; ++m) lut[m] = Du(rng);
    return lut;
}

}  // namespace qamfbt::core
