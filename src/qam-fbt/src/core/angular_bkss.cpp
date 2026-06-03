#include "angular_bkss.h"

#include <algorithm>
#include <cmath>

namespace qamfbt::core {

std::vector<double> BuildSharedChebyshevBasis(double x,
                                              std::uint32_t d) {
    std::vector<double> T(std::size_t(d) + 1, 0.0);
    if (d == 0) { T[0] = 1.0; return T; }
    T[0] = 1.0;
    T[1] = x;
    // Build every T_k via the binary-doubling split (recursion bottoms
    // out at T_0,T_1).  Iterating k=2..d in increasing order is safe
    // because p=⌈k/2⌉,q=⌊k/2⌋ < k, and p−q∈{0,1} are already present.
    for (std::uint32_t k = 2; k <= d; ++k) {
        ChebSplit s = ChebSplitOf(k);
        T[k] = 2.0 * T[s.p] * T[s.q] - T[s.d];
    }
    return T;
}

BkssPlan MakeBkssPlan(std::uint32_t degree, std::uint32_t baby) {
    BkssPlan p;
    p.degree = degree;
    p.baby   = (baby == 0) ? 1u : baby;
    p.giant  = (degree + p.baby) / p.baby;            // ⌈(d+1)/b⌉
    p.shared_power_count = (degree >= 1) ? degree : 0; // distinct T_k
    std::uint32_t lg = 0;
    while ((1u << lg) < std::max<std::uint32_t>(degree, 1)) ++lg;
    p.depth_estimate = lg + 1;                         // basis + combine
    return p;
}

AngularBKSS::AngularBKSS(const Real2AngularCoeffs& co,
                         std::uint32_t baby) {
    t_  = co.t_coeffs;
    pu_ = co.pu_in_T;
    const std::size_t nt = t_.size(), nu = pu_.size();
    d_ = std::uint32_t(std::max(nt, nu)) - (std::max(nt, nu) ? 1 : 0);
    if (nt == 0 && nu == 0) d_ = 0;
    plan_ = MakeBkssPlan(d_, baby);
}

double AngularBKSS::EvalPlain(double c, double s) const {
    const std::vector<double> T = BuildSharedChebyshevBasis(c, d_);
    double PT = 0.0, PU = 0.0;
    for (std::size_t k = 0; k < t_.size(); ++k)  PT += t_[k]  * T[k];
    for (std::size_t k = 0; k < pu_.size(); ++k) PU += pu_[k] * T[k];
    return PT - s * PU;
}

}  // namespace qamfbt::core
