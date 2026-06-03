// radial_gate.h — plaintext radial gate utilities.
//
// G_i(x), x=|z|², real univariate polynomial that is a smooth
// indicator on the discrete radius² set {r_1²,…,r_k²}: G_i(r_j²)=δ_ij.
// Plaintext reference = exact Lagrange interpolation (degree k−1,
// proportional to the ring count k and independent of LUT size).

#pragma once
#include <vector>

namespace qamfbt::core {

class RadialGateBank {
public:
    // radii = {r_1,…,r_k} (constellation ring radii, ascending).
    explicit RadialGateBank(const std::vector<double>& radii);

    std::size_t k() const { return r2_.size(); }
    std::size_t degree() const { return r2_.empty() ? 0 : r2_.size() - 1; }

    // G_i(x) with x = |z|². Exact Lagrange: G_i(r_j²)=δ_ij.
    double Eval(std::size_t i, double x) const;

private:
    std::vector<double> r2_;   // squared radii (the interpolation nodes)
};

// Bounded smooth indicator (the form the homomorphic gate approximates
// by a degree-O(k/tau) Chebyshev bump). A
// Gaussian bump in x=|z|² centred at r_i², width = γ·(min radial² gap):
//   G_i(x) = exp( −((x − r_i²)/w_i)² ).
// Properties (vs raw exact-Lagrange): |G_i| ≤ 1 EVERYWHERE (no Runge
// blow-up off-node) and G_i(r_j²) ≈ δ_ij to exp-small tolerance. This
// is the numerically-robust plaintext reference; degree of its
// polynomial approximation is ∝ k/τ (INDEPENDENT of 2^B).
class RadialGateBump {
public:
    // `width_frac` (γ) scales the bump width relative to the minimum
    // adjacent r² gap (smaller ⇒ sharper indicator, larger guard band).
    explicit RadialGateBump(const std::vector<double>& radii,
                            double width_frac = 0.30);
    std::size_t k() const { return r2_.size(); }
    double Eval(std::size_t i, double x) const;   // ∈ (0, 1]
    double width(std::size_t i) const { return w_.at(i); }

private:
    std::vector<double> r2_, w_;
};

}  // namespace qamfbt::core
