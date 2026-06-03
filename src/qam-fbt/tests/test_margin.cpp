// test_margin.cpp — E0 margin math (no OpenFHE).
// Verifies τ derivation, FPR* union-bound rule, Area-Law B*, and the
// sigma_p <-> r_max fixed-point iteration.

#include "../src/common/margin.h"

#include <cmath>
#include <cstdio>

using namespace qamfbt::common;

static int pass = 0, fail = 0;
#define CHECK(c, m) do { if (c) { ++pass; std::printf("  PASS: %s\n", m); } \
    else { ++fail; std::printf("  FAIL: %s\n", m); } } while (0)
static bool approx(double a, double b, double tol = 1e-9) {
    return std::fabs(a - b) <= tol * std::max(1.0, std::fabs(b)); }

int main() {
    std::printf("=== test_margin (distance-first) ===\n");

    // FPR* = 2^-40 / ((N/2)·n_d).
    const std::uint64_t N = 1u << 16;
    const std::uint32_t nd = 4;
    double fpr = FprStar(N, nd);
    double expect = std::pow(2.0, -40.0) / ((double(N) / 2.0) * nd);
    CHECK(approx(fpr, expect), "FPR* = 2^-40/((N/2)*n_d) (union bound)");
    CHECK(FprStar(N, 1) > FprStar(N, 8),
          "FPR* tightens as n_d grows (more FBS calls)");

    // τ = 2 σ_p √(ln(N_nn/FPR*)) — monotone in σ_p, positive.
    double tau1 = DeriveTau(1e-4, fpr, double(N) / 2.0 * nd);
    double tau2 = DeriveTau(2e-4, fpr, double(N) / 2.0 * nd);
    CHECK(tau1 > 0 && tau2 > tau1, "τ > 0 and monotone increasing in σ_p");
    CHECK(approx(tau2 / tau1, 2.0, 1e-9),
          "τ ∝ σ_p (linear in measured noise)");

    // Area Law: M_max ∝ (r_bd²−r_min²)/τ²; B* = log2 M_max.
    double m1 = AreaLawMmax(2.0, 0.5, 1.0, 1.0, 0.01);
    double m2 = AreaLawMmax(2.0, 0.5, 1.0, 1.0, 0.02);
    CHECK(approx(m1 / m2, 4.0, 1e-9), "M_max ∝ 1/τ² (Area Law)");
    double bstar = AreaLawBStar(2.0, 0.05, 1.0, 1.0, 0.01);
    std::printf("  (sample) B* = %.2f bits at τ=0.01, r_bd=2\n", bstar);
    CHECK(bstar > 0.0, "B* = log2 M_max computable");

    // σ_p↔r_max fixed-point: σ_p grows mildly with r_max ⇒ converges.
    auto measure = [](double r_max) { return 1e-4 * (1.0 + 0.01 * r_max); };
    auto rmax_of_tau = [](double tau) { return tau > 0 ? 2.0 : 1.0; };
    auto fp = TauFixedPoint(measure, rmax_of_tau, N, nd,
                            double(N) / 2.0 * nd);
    std::printf("  fixed-point: iters=%d converged=%d τ=%.6e σ_p=%.3e\n",
                fp.iters, int(fp.converged), fp.tau, fp.sigma_p);
    CHECK(fp.converged && fp.iters >= 2 && fp.iters <= 20,
          "σ_p↔r_max fixed-point converges (1–2 iters typical)");

    std::printf("\nPASS=%d FAIL=%d\n", pass, fail);
    return fail == 0 ? 0 : 1;
}
