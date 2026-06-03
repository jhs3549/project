#include "radial_gate.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace qamfbt::core {

RadialGateBank::RadialGateBank(const std::vector<double>& radii) {
    r2_.reserve(radii.size());
    for (double r : radii) r2_.push_back(r * r);
}

double RadialGateBank::Eval(std::size_t i, double x) const {
    // Lagrange basis ℓ_i(x) = Π_{j≠i} (x − r_j²)/(r_i² − r_j²).
    if (i >= r2_.size()) return 0.0;
    double v = 1.0;
    const double xi = r2_[i];
    for (std::size_t j = 0; j < r2_.size(); ++j) {
        if (j == i) continue;
        v *= (x - r2_[j]) / (xi - r2_[j]);
    }
    return v;
}

RadialGateBump::RadialGateBump(const std::vector<double>& radii,
                               double width_frac) {
    r2_.reserve(radii.size());
    for (double r : radii) r2_.push_back(r * r);
    // Minimum adjacent r² gap (radii ascending).
    double mingap = std::numeric_limits<double>::infinity();
    for (std::size_t j = 1; j < r2_.size(); ++j)
        mingap = std::min(mingap, r2_[j] - r2_[j - 1]);
    if (!std::isfinite(mingap) || mingap <= 0.0) mingap = 1.0;
    const double w = std::max(width_frac, 1e-9) * mingap;
    w_.assign(r2_.size(), w);   // uniform width (uniform Rule-C step)
}

double RadialGateBump::Eval(std::size_t i, double x) const {
    if (i >= r2_.size()) return 0.0;
    const double d = (x - r2_[i]) / w_[i];
    return std::exp(-(d * d));   // ∈ (0,1], =1 at x=r_i²
}

}  // namespace qamfbt::core
