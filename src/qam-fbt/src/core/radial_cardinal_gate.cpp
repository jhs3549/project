#include "radial_cardinal_gate.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace qamfbt::core {

RadialCardinalGate MakeRadialCardinalGate(
    const std::vector<double>& radii, int ring_index,
    RadialGateMode mode, double width_frac) {
    RadialCardinalGate g;
    g.ring_index = ring_index;
    g.radii = radii;
    g.mode = mode;
    g.x_nodes.reserve(radii.size());
    for (double r : radii) g.x_nodes.push_back(r * r);
    const std::size_t k = g.x_nodes.size();
    const std::size_t i = std::size_t(ring_index);

    // Minimum adjacent r² gap (radii ascending) → Gaussian width
    // (identical convention to RadialGateBump).
    double mingap = std::numeric_limits<double>::infinity();
    for (std::size_t j = 1; j < k; ++j)
        mingap = std::min(mingap, g.x_nodes[j] - g.x_nodes[j - 1]);
    if (!std::isfinite(mingap) || mingap <= 0.0) mingap = 1.0;
    g.gauss_w = std::max(width_frac, 1e-9) * mingap;

    // ℓ_i'(x_i) = Σ_{m≠i} 1/(x_i − x_m)  (Hermite cardinal factor).
    double lpi = 0.0;
    if (k && i < k) {
        const double xi = g.x_nodes[i];
        for (std::size_t m = 0; m < k; ++m) {
            if (m == i) continue;
            lpi += 1.0 / (xi - g.x_nodes[m]);
        }
    }
    g.lpi = lpi;

    switch (mode) {
        case RadialGateMode::GaussianBump:
            g.degree = (k >= 1) ? int(k) - 1 : 0;   // comparison only
            break;
        case RadialGateMode::LagrangeCardinal:
            g.degree = (k >= 1) ? int(k) - 1 : 0;
            break;
        case RadialGateMode::HermiteCardinal:
            g.degree = (k >= 1) ? 2 * int(k) - 1 : 0;
            break;
    }
    return g;
}

static double LagrangeBasis(double x, const RadialCardinalGate& g) {
    const std::size_t k = g.x_nodes.size();
    const std::size_t i = std::size_t(g.ring_index);
    if (k == 0 || i >= k) return 0.0;
    const double xi = g.x_nodes[i];
    double v = 1.0;
    for (std::size_t j = 0; j < k; ++j) {
        if (j == i) continue;
        v *= (x - g.x_nodes[j]) / (xi - g.x_nodes[j]);
    }
    return v;
}

double EvalRadialCardinalPlain(double x, const RadialCardinalGate& g) {
    const std::size_t k = g.x_nodes.size();
    const std::size_t i = std::size_t(g.ring_index);
    if (k == 0 || i >= k) return 0.0;
    switch (g.mode) {
        case RadialGateMode::GaussianBump: {
            const double d = (x - g.x_nodes[i]) / g.gauss_w;
            return std::exp(-(d * d));
        }
        case RadialGateMode::LagrangeCardinal:
            return LagrangeBasis(x, g);
        case RadialGateMode::HermiteCardinal: {
            const double L = LagrangeBasis(x, g);
            const double xi = g.x_nodes[i];
            // h_i(x) = (1 − 2(x−x_i)·ℓ_i'(x_i))·ℓ_i(x)²
            return (1.0 - 2.0 * (x - xi) * g.lpi) * L * L;
        }
    }
    return 0.0;
}

// ℓ_i'(x): log-derivative away from nodes; exact closed forms at the
// interpolation nodes (where the log-derivative form is 0/0).
static double LagrangeBasisDeriv(double x, const RadialCardinalGate& g) {
    const std::size_t k = g.x_nodes.size();
    const std::size_t i = std::size_t(g.ring_index);
    if (k == 0 || i >= k) return 0.0;
    const double xi = g.x_nodes[i];
    // node detection (test passes exact stored node values)
    for (std::size_t m = 0; m < k; ++m) {
        if (x != g.x_nodes[m]) continue;
        if (m == i) return g.lpi;                 // ℓ_i'(x_i)
        // ℓ_i'(x_m), m≠i = (1/(x_i−x_m))·∏_{p≠i,p≠m}(x_m−x_p)/(x_i−x_p)
        double v = 1.0 / (xi - g.x_nodes[m]);
        for (std::size_t p = 0; p < k; ++p) {
            if (p == i || p == m) continue;
            v *= (g.x_nodes[m] - g.x_nodes[p]) / (xi - g.x_nodes[p]);
        }
        return v;
    }
    double L = LagrangeBasis(x, g), s = 0.0;
    for (std::size_t m = 0; m < k; ++m) {
        if (m == i) continue;
        s += 1.0 / (x - g.x_nodes[m]);
    }
    return L * s;
}

double EvalRadialCardinalDerivPlain(double x,
                                    const RadialCardinalGate& g) {
    const std::size_t k = g.x_nodes.size();
    const std::size_t i = std::size_t(g.ring_index);
    if (k == 0 || i >= k) return 0.0;
    switch (g.mode) {
        case RadialGateMode::GaussianBump: {
            const double d = (x - g.x_nodes[i]) / g.gauss_w;
            return std::exp(-(d * d)) * (-2.0 * d / g.gauss_w);
        }
        case RadialGateMode::LagrangeCardinal:
            return LagrangeBasisDeriv(x, g);
        case RadialGateMode::HermiteCardinal: {
            const double L  = LagrangeBasis(x, g);
            const double Lp = LagrangeBasisDeriv(x, g);
            const double xi = g.x_nodes[i], s = g.lpi;
            // h_i'(x)=−2s·L² + (1−2(x−x_i)s)·2·L·L'
            return -2.0 * s * L * L
                   + (1.0 - 2.0 * (x - xi) * s) * 2.0 * L * Lp;
        }
    }
    return 0.0;
}

}  // namespace qamfbt::core
