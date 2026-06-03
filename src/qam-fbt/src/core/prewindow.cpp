#include "prewindow.h"

#include <algorithm>
#include <cmath>

namespace qamfbt::core {

BoundingPreWindow::BoundingPreWindow(const std::vector<double>& r,
                                     std::uint32_t i, double eps) {
    const std::uint32_t k = (std::uint32_t)r.size();
    x_.resize(k); y_.resize(k);
    const double ri = r[i];
    for (std::uint32_t j = 0; j < k; ++j) {
        x_[j] = r[j] * r[j];
        if (j == i)              y_[j] = 1.0;
        else if (r[j] > ri)      y_[j] = std::min(1.0,
                                     (1.0 + eps) * ri / r[j]); // outer
        else                     y_[j] = 1.0;                  // inner
    }
    deg_ = (k > 0) ? k - 1 : 0;
    // Bound certificate: at nodes x=r_j², H_i(r_j²)=y_[j] exactly
    // (Lagrange interpolation) ⇒ B_i(j)=y_[j]·r_j/r_i.
    bound_max_ = 0.0; worst_j_ = 0;
    for (std::uint32_t j = 0; j < k; ++j) {
        const double b = y_[j] * r[j] / ri;
        if (b > bound_max_) { bound_max_ = b; worst_j_ = j; }
    }
}

double BoundingPreWindow::Eval(double x) const {
    // Degree-(k−1) Lagrange interpolant of (x_j, y_j).
    double acc = 0.0;
    const std::size_t k = x_.size();
    for (std::size_t j = 0; j < k; ++j) {
        double L = y_[j];
        for (std::size_t m = 0; m < k; ++m) {
            if (m == j) continue;
            L *= (x - x_[m]) / (x_[j] - x_[m]);
        }
        acc += L;
    }
    return acc;
}

}  // namespace qamfbt::core
