#include "exp_chebyshev.h"

#include <cmath>

namespace qamfbt::baseline {

std::vector<cd> ExpChebyshevCoeffs(std::uint32_t deg, double theta) {
    const std::uint32_t M = deg + 1;
    // Chebyshev–Gauss nodes x_j = cos(π(j+½)/M), j=0..M−1.
    // c_k = (2/M) Σ_j f(x_j) cos(kπ(j+½)/M);  c_0 *= ½.
    std::vector<cd> c(M, cd(0.0, 0.0));
    for (std::uint32_t j = 0; j < M; ++j) {
        const double ang = M_PI * (double(j) + 0.5) / double(M);
        const double xj = std::cos(ang);
        const cd fj = std::exp(cd(0.0, theta * xj));
        for (std::uint32_t k = 0; k < M; ++k)
            c[k] += fj * std::cos(double(k) * ang);
    }
    for (auto& ck : c) ck *= (2.0 / double(M));
    c[0] *= 0.5;
    return c;
}

cd EvalChebHost(const std::vector<cd>& coef, double x) {
    // Clenshaw recurrence for T_k on [-1,1].
    const std::size_t n = coef.size();
    if (n == 0) return cd(0.0, 0.0);
    cd b1(0.0, 0.0), b2(0.0, 0.0);
    const double x2 = 2.0 * x;
    for (std::size_t k = n - 1; k >= 1; --k) {
        cd b0 = coef[k] + x2 * b1 - b2;
        b2 = b1; b1 = b0;
    }
    return coef[0] + x * b1 - b2;
}

cd DoubleAngle(cd z, std::uint32_t r) {
    for (std::uint32_t i = 0; i < r; ++i) z = z * z;
    return z;
}

std::vector<double> CosChebyshevCoeffs(std::uint32_t deg, double theta) {
    const std::uint32_t M = deg + 1;
    std::vector<double> c(M, 0.0);
    for (std::uint32_t j = 0; j < M; ++j) {
        const double ang = M_PI * (double(j) + 0.5) / double(M);
        const double fj = std::cos(theta * std::cos(ang));
        for (std::uint32_t k = 0; k < M; ++k)
            c[k] += fj * std::cos(double(k) * ang);
    }
    for (auto& ck : c) ck *= (2.0 / double(M));
    c[0] *= 0.5;
    return c;
}

double EvalChebHostReal(const std::vector<double>& coef, double x) {
    const std::size_t n = coef.size();
    if (n == 0) return 0.0;
    double b1 = 0.0, b2 = 0.0, x2 = 2.0 * x;
    for (std::size_t k = n - 1; k >= 1; --k) {
        double b0 = coef[k] + x2 * b1 - b2;
        b2 = b1; b1 = b0;
    }
    return coef[0] + x * b1 - b2;
}

double CosDoubleAngle(double c, std::uint32_t r) {
    for (std::uint32_t i = 0; i < r; ++i) c = 2.0 * c * c - 1.0;
    return c;
}

double CosReconstructionMaxErr(const std::vector<double>& coef,
                               std::uint32_t r, std::uint32_t grid) {
    double mx = 0.0;
    for (std::uint32_t i = 0; i <= grid; ++i) {
        const double x = -1.0 + 2.0 * double(i) / double(grid);
        const double ap = CosDoubleAngle(EvalChebHostReal(coef, x), r);
        mx = std::max(mx, std::fabs(ap - std::cos(2.0 * M_PI * x)));
    }
    return mx;
}

double ExpReconstructionMaxErr(const std::vector<cd>& coef,
                               std::uint32_t r, std::uint32_t grid) {
    double mx = 0.0;
    for (std::uint32_t i = 0; i <= grid; ++i) {
        const double x = -1.0 + 2.0 * double(i) / double(grid);
        const cd approx = DoubleAngle(EvalChebHost(coef, x), r);
        const cd ideal = std::exp(cd(0.0, 2.0 * M_PI * x));
        mx = std::max(mx, std::abs(approx - ideal));
    }
    return mx;
}

}  // namespace qamfbt::baseline
