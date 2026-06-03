// margin.h — distance-first margin derivation for E0.
//
// tau is derived from measured sigma_p and used to size/certify the
// QAM constellation. Pure host math; no OpenFHE dependency.

#pragma once
#include <cstdint>
#include <functional>

namespace qamfbt::common {

// Union-bounded false-positive target.
//   FPR* ≤ negl / ((N/2) · n_d),  negl = 2^-40 (or 2^-128 stricter).
double FprStar(std::uint64_t N, std::uint32_t n_d,
                double negl_log2 = 40.0);

// tau = 2 sigma_p sqrt(ln(N_nn / FPR*)).
//   N_nn = number of nearest-neighbour comparisons (≈ packed slots
//   N/2 · n_d, the same population FPR* is union-bounded over).
double DeriveTau(double sigma_p, double fpr_star, double N_nn);

// Area-law capacity approximation:
//   M_max ≈ π (r_bd² − r_min²) / (η_ang η_rad τ²);  B* ≈ log2 M_max.
double AreaLawMmax(double r_bd, double r_min, double eta_ang,
                    double eta_rad, double tau);
double AreaLawBStar(double r_bd, double r_min, double eta_ang,
                     double eta_rad, double tau);

// sigma_p <-> r_max fixed-point iteration. `measure_sigma_p`
// returns σ_p given the current r_max demand; `r_max_of_tau` maps a
// derived τ to the constellation's r_max (⇒ modulus headroom ⇒ σ_p).
// Iterates τ until |τ^(j+1)−τ^(j)| < tol. Returns converged τ and,
// via out-params, σ_p and iteration count.
struct FixedPointResult {
    double tau = 0.0;
    double sigma_p = 0.0;
    int    iters = 0;
    bool   converged = false;
};
FixedPointResult TauFixedPoint(
    const std::function<double(double /*r_max*/)>& measure_sigma_p,
    const std::function<double(double /*tau*/)>& r_max_of_tau,
    std::uint64_t N, std::uint32_t n_d, double N_nn,
    double tol = 1e-3, int max_iters = 20, double negl_log2 = 40.0);

}  // namespace qamfbt::common
