// prewindow.h — low-degree smooth bounding pre-window H_i.
//
// H_i is not the final selector; H_i bounds the angular input so off-ring
// polynomial cannot blow up:
//   c_i_win = H_i(|z|²)·Re(z)/r_i ,  s_i_win = H_i(|z|²)·Im(z)/r_i
//   bound:   max_j H_i(r_j²)·r_j/r_i ≤ 1+ε
//
// Construction: the degree-(k−1) Lagrange interpolant of the k sample
// constraints
//   target_i(j) = 1                         if j == i
//               = min(1,(1+ε)·r_i/r_j)      if r_j > r_i  (outer)
//               = 1                         if r_j ≤ r_i  (inner)
// At every node |z|²=r_j², H_i(r_j²)=target exactly, so the bound holds
// by construction; off-sample x feeds the smooth Chebyshev fit.

#pragma once
#include <cstdint>
#include <vector>

namespace qamfbt::core {

class BoundingPreWindow {
public:
    // radii ascending; build H_i for ring `i`; ε = bound slack.
    BoundingPreWindow(const std::vector<double>& radii,
                      std::uint32_t i, double eps = 0.05);

    double Eval(double x) const;            // H_i(x), x=|z|²
    std::uint32_t lagrange_degree() const { return deg_; }
    double bound_max() const { return bound_max_; }   // max_j H_i(r_j²)·r_j/r_i
    std::uint32_t worst_j() const { return worst_j_; }

private:
    std::vector<double> x_;   // sample x_j = r_j²
    std::vector<double> y_;   // target_i(j)
    std::uint32_t deg_ = 0;
    double bound_max_ = 0.0;
    std::uint32_t worst_j_ = 0;
};

}  // namespace qamfbt::core
