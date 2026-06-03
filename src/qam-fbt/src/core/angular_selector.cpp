#include "angular_selector.h"

#include <cmath>

namespace qamfbt::core {

AngularSelector::AngularSelector(double r_i, std::uint32_t n_i,
                                 double phi_i,
                                 const std::vector<cdbl>& tgt) {
    r_i_ = (r_i != 0.0) ? r_i : 1.0;
    const std::uint32_t n = n_i;
    if (n == 0 || tgt.size() != n) return;
    const double TWO_PI = 2.0 * M_PI;
    beta_.assign(n, cdbl(0.0, 0.0));
    // α_0 = mean of targets.
    cdbl a0(0.0, 0.0);
    for (auto& v : tgt) a0 += v;
    a0 /= double(n);
    // β_0 = α_0 (no phase factor, no r_i power).
    beta_[0] = a0;
    for (std::uint32_t k = 1; k < n; ++k) {
        cdbl ak(0.0, 0.0);
        for (std::uint32_t t = 0; t < n; ++t) {
            const double ph = -TWO_PI * double(k) * double(t) / double(n);
            ak += tgt[t] * cdbl(std::cos(ph), std::sin(ph));
        }
        ak *= (2.0 * double(n - k)) / (double(n) * double(n));
        // β_κ = α_κ e^{−iκφ_i}  (r_i NOT absorbed — applied at eval).
        const double pp = -double(k) * phi_i;
        beta_[k] = ak * cdbl(std::cos(pp), std::sin(pp));
    }
}

cdbl AngularSelector::EvalComplex(cdbl z) const {
    // w = z / r_i  (|w| = 1 on the ring ⇒ Horner stays O(1)).
    const cdbl w = z / r_i_;
    cdbl acc(0.0, 0.0);
    for (std::size_t k = beta_.size(); k-- > 0;) {
        acc = acc * w + beta_[k];
        if (k == 0) break;
    }
    return acc;
}

double AngularSelector::Eval(cdbl z) const {
    return EvalComplex(z).real();
}

// Real two-channel form.
static double ClenshawT(const std::vector<double>& c, double x) {
    const std::size_t n = c.size();
    if (n == 0) return 0.0;
    double b1 = 0.0, b2 = 0.0, x2 = 2.0 * x;
    for (std::size_t k = n - 1; k >= 1; --k) {
        double b0 = c[k] + x2 * b1 - b2;
        b2 = b1; b1 = b0;
        if (k == 1) break;
    }
    return c[0] + x * b1 - b2;
}

std::vector<double> ConvertUBasisToTBasis(
    const std::vector<double>& u) {
    // 2x· operator in T-coeff space:
    //   2x·T_0 = 2 T_1 ;  2x·T_m = T_{m+1}+T_{m-1} (m≥1).
    auto mul2x = [](const std::vector<double>& p) {
        std::vector<double> r(p.size() + 1, 0.0);
        for (std::size_t m = 0; m < p.size(); ++m) {
            if (p[m] == 0.0) continue;
            if (m == 0) r[1] += 2.0 * p[0];
            else { r[m + 1] += p[m]; r[m - 1] += p[m]; }
        }
        return r;
    };
    std::vector<double> out;
    if (u.empty()) return out;
    std::vector<double> Uprev = {1.0};        // U_0 = 1·T_0
    std::vector<double> Ucur  = {0.0, 2.0};   // U_1 = 2x = 2·T_1
    auto acc = [&](const std::vector<double>& U, double w) {
        if (out.size() < U.size()) out.resize(U.size(), 0.0);
        for (std::size_t m = 0; m < U.size(); ++m) out[m] += w * U[m];
    };
    acc(Uprev, u[0]);
    if (u.size() > 1) acc(Ucur, u[1]);
    for (std::size_t j = 2; j < u.size(); ++j) {
        // U_j = 2x·U_{j-1} − U_{j-2}
        std::vector<double> Unext = mul2x(Ucur);
        for (std::size_t m = 0; m < Uprev.size(); ++m)
            Unext[m] -= Uprev[m];
        acc(Unext, u[j]);
        Uprev = std::move(Ucur);
        Ucur  = std::move(Unext);
    }
    return out;
}

Real2AngularCoeffs BuildReal2AngularCoeffs(
    const std::vector<cdbl>& beta) {
    Real2AngularCoeffs co;
    const std::size_t n = beta.size();
    co.t_coeffs.assign(n, 0.0);
    for (std::size_t k = 0; k < n; ++k)
        co.t_coeffs[k] = beta[k].real();          // a_k (a_0 = Re β_0)
    if (n >= 2) {
        co.u_coeffs.assign(n - 1, 0.0);
        for (std::size_t j = 0; j < n - 1; ++j)
            co.u_coeffs[j] = beta[j + 1].imag();   // b_{j+1}, U_{j}
    }
    co.pu_in_T = ConvertUBasisToTBasis(co.u_coeffs);
    return co;
}

double EvalAngularReal2Plain(double c, double s,
                             const Real2AngularCoeffs& co) {
    const double PT = ClenshawT(co.t_coeffs, c);
    const double PU = ClenshawT(co.pu_in_T, c);
    return PT - s * PU;
}

}  // namespace qamfbt::core
