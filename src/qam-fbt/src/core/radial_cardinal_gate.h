// radial_cardinal_gate.h — radial cardinal gate utilities.
//
// Radial gate that is cardinal at the ring radii squared:
//   G_i(x_j) = δ_ij ,  x_j = r_j² .
//
// Modes:
//   GaussianBump      — exp(−((x−x_i)/w)²), comparison mode
//   LagrangeCardinal  — ℓ_i(x)=∏_{j≠i}(x−x_j)/(x_i−x_j), deg k−1,
//                       exact zero at every other ring radius²
//   HermiteCardinal   — (1−2(x−x_i)ℓ_i'(x_i))·ℓ_i(x)², deg 2k−1,
//                       G_i(x_j)=δ_ij AND G_i'(x_j)=0 ∀j
//                       (zero derivative at ring nodes)
//
// Pure-math plaintext reference; the homomorphic gate wraps
// EvalRadialCardinalPlain in OpenFHE EvalChebyshevFunction (host
// lambda).

#pragma once
#include <cstddef>
#include <vector>

namespace qamfbt::core {

enum class RadialGateMode { GaussianBump, LagrangeCardinal,
                            HermiteCardinal };

struct RadialCardinalGate {
    int                 ring_index = 0;
    std::vector<double>  radii;       // r_j (ascending)
    std::vector<double>  x_nodes;     // r_j²  (interpolation nodes)
    int                  degree   = 0;
    RadialGateMode       mode     = RadialGateMode::HermiteCardinal;
    double               gauss_w  = 0.0;   // GaussianBump width
    double               lpi      = 0.0;   // ℓ_i'(x_i)  (Hermite)
};

// Factory: fills x_nodes, degree (k−1 Lagrange / 2k−1 Hermite /
// k−1-equivalent Gaussian-comparison), Gaussian width (= width_frac ×
// min adjacent r² gap, matching RadialGateBump), and ℓ_i'(x_i).
RadialCardinalGate MakeRadialCardinalGate(
    const std::vector<double>& radii, int ring_index,
    RadialGateMode mode, double width_frac = 0.30);

// G_i(x), x=|z|².  Cardinal at ring radii²: G_i(r_j²)=δ_ij
// (Lagrange/Hermite exact; Gaussian to exp-small tolerance).
double EvalRadialCardinalPlain(double x, const RadialCardinalGate& g);

// Analytic G_i'(x), used to verify the Hermite zero-derivative property.
// At ring nodes the Hermite gate gives exactly 0.
double EvalRadialCardinalDerivPlain(double x,
                                    const RadialCardinalGate& g);

}  // namespace qamfbt::core
