#include "qam_fbt.h"

#include <cmath>

namespace qamfbt::core {

std::vector<Node> EnumerateNodes(const Constellation& c) {
    std::vector<Node> v;
    for (std::uint32_t i = 0; i < c.k; ++i)
        for (std::uint32_t t = 0; t < c.n[i]; ++t) {
            const double ang =
                2.0 * M_PI * double(t) / double(c.n[i]) + c.phi[i];
            v.push_back({ i, t,
                std::complex<double>(c.r[i] * std::cos(ang),
                                     c.r[i] * std::sin(ang)) });
        }
    return v;
}

QamFbtPlain::QamFbtPlain(const Constellation& c,
                         const std::function<double(std::size_t)>& lut)
    : nodes_(EnumerateNodes(c)),
      gates_(c.r) {
    // Group node global-indices by ring, in (ring,t) order.
    std::vector<std::vector<std::size_t>> byRing(c.k);
    for (std::size_t g = 0; g < nodes_.size(); ++g)
        byRing[nodes_[g].ring].push_back(g);
    sel_.reserve(c.k);
    for (std::uint32_t i = 0; i < c.k; ++i) {
        std::vector<cdbl> tgt(c.n[i]);
        for (std::uint32_t t = 0; t < c.n[i]; ++t)
            tgt[t] = cdbl(lut(byRing[i][t]), 0.0);   // real LUT
        sel_.emplace_back(c.r[i], c.n[i], c.phi[i], tgt);
    }
}

double QamFbtPlain::Eval(std::complex<double> z) const {
    const double x = std::norm(z);   // |z|² = z·z̄
    double acc = 0.0;
    for (std::size_t i = 0; i < sel_.size(); ++i) {
        const double g = gates_.Eval(i, x);
        if (g == 0.0) continue;      // exact-Lagrange off-ring ⇒ skip
        acc += g * sel_[i].Eval(z);  //   (avoids 0·overflow → NaN)
    }
    return acc;
}

double QamFbtPlain::EvalAtNode(const Node& nd,
                               const Constellation& c) const {
    // Exact ring r_i² (no trig round-off) ⇒ off-ring Lagrange gates
    // are EXACTLY 0 (their (x−r_i²) factor is exactly 0). Only the
    // ring-i term survives: F(Z_{i,t}) = G_i(r_i²)·A_i = 1·A_i.
    const double x = c.r[nd.ring] * c.r[nd.ring];
    double acc = 0.0;
    for (std::size_t i = 0; i < sel_.size(); ++i) {
        const double g = gates_.Eval(i, x);
        if (g == 0.0) continue;
        acc += g * sel_[i].Eval(nd.z);
    }
    return acc;
}

}  // namespace qamfbt::core
