#include "margin.h"

#include <algorithm>
#include <cmath>

namespace qamfbt::common {

double FprStar(std::uint64_t N, std::uint32_t n_d, double negl_log2) {
    const double pop = (double(N) / 2.0) * double(std::max<std::uint32_t>(n_d, 1));
    return std::pow(2.0, -negl_log2) / pop;
}

double DeriveTau(double sigma_p, double fpr_star, double N_nn) {
    // tau = 2 sigma_p sqrt(ln(N_nn / FPR*)).
    const double arg = std::max(N_nn / std::max(fpr_star, 1e-300), 1.0 + 1e-12);
    return 2.0 * sigma_p * std::sqrt(std::log(arg));
}

double AreaLawMmax(double r_bd, double r_min, double eta_ang,
                    double eta_rad, double tau) {
    const double denom = eta_ang * eta_rad * tau * tau;
    if (denom <= 0.0) return 0.0;
    return M_PI * (r_bd * r_bd - r_min * r_min) / denom;
}

double AreaLawBStar(double r_bd, double r_min, double eta_ang,
                     double eta_rad, double tau) {
    const double m = AreaLawMmax(r_bd, r_min, eta_ang, eta_rad, tau);
    return (m > 1.0) ? std::log2(m) : 0.0;
}

FixedPointResult TauFixedPoint(
    const std::function<double(double)>& measure_sigma_p,
    const std::function<double(double)>& r_max_of_tau,
    std::uint64_t N, std::uint32_t n_d, double N_nn,
    double tol, int max_iters, double negl_log2) {
    FixedPointResult R;
    const double fpr = FprStar(N, n_d, negl_log2);
    double r_max = r_max_of_tau(0.0);          // conservative init demand
    double tau_prev = 0.0;
    for (int it = 1; it <= max_iters; ++it) {
        const double sp = measure_sigma_p(r_max);
        const double tau = DeriveTau(sp, fpr, N_nn);
        R.sigma_p = sp; R.tau = tau; R.iters = it;
        if (it > 1 && std::fabs(tau - tau_prev) < tol) {
            R.converged = true; break;
        }
        tau_prev = tau;
        r_max = r_max_of_tau(tau);             // radius ⇒ modulus ⇒ σ_p
    }
    return R;
}

}  // namespace qamfbt::common
