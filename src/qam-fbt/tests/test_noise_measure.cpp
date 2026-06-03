// test_noise_measure.cpp — noise-summary stats (no OpenFHE).
// Minimal checks: identity path → η≈0; histogram/tail stable;
// σ_p (std of |η|) recovers a known synthetic noise scale; measured
// σ_p can be fed into the E0 margin pipeline.

#include "../src/common/noise_measure.h"
#include "../src/common/margin.h"

#include <cmath>
#include <cstdio>
#include <random>
#include <vector>

using namespace qamfbt::common;

static int pass = 0, fail = 0;
#define CHECK(c, m) do { if (c) { ++pass; std::printf("  PASS: %s\n", m); } \
    else { ++fail; std::printf("  FAIL: %s\n", m); } } while (0)

int main() {
    std::printf("=== test_noise_measure (S1 stats) ===\n");

    // (2) identity / noiseless path ⇒ η ≈ 0.
    std::vector<double> zero(1000, 0.0);
    auto z = SummarizeEta(zero, 1e-6, 16);
    CHECK(z.sigma_p == 0.0 && z.max_abs == 0.0 && z.tail_p == 0.0,
          "noiseless path → σ_p=0, no tail (identity sanity)");

    // (3)+σ recovery: |η| ~ folded-normal with scale s ⇒ std(|η|)
    // and mean(|η|) are finite & stable; σ_p ≈ s·√(1−2/π).
    std::mt19937_64 rng(7);
    const double s = 3.2e-4;
    std::normal_distribution<double> N(0.0, s);
    std::vector<double> e(200000);
    for (auto& x : e) x = std::fabs(N(rng));
    auto st = SummarizeEta(e, /*tail=*/2.0 * s, 64);
    std::printf("  synthetic s=%.2e → mean|η|=%.3e σ_p(std|η|)=%.3e "
                "tail(>2s)=%.4f\n", s, st.mean_abs, st.sigma_p,
                st.tail_p);
    // folded normal: E|X|=s√(2/π)≈0.7979s ; std|X|=s√(1−2/π)≈0.6028s
    CHECK(std::fabs(st.mean_abs - s * 0.7979) < 0.02 * s,
          "mean|η| ≈ s·√(2/π) (folded-normal)");
    CHECK(std::fabs(st.sigma_p - s * 0.6028) < 0.03 * s,
          "σ_p (std|η|) ≈ s·√(1−2/π) — recovers known scale");
    CHECK(st.tail_p > 0.02 && st.tail_p < 0.07,
          "tail Pr[|η|>2s] in expected band (~0.0455), stable");
    CHECK(st.hist.size() == 64,
          "histogram bins emitted (F0 input)");

    // (4) measured σ_p feeds the margin pipeline (e0 link).
    const std::uint64_t Nring = 1u << 16;
    const std::uint32_t nd = 4;
    double fpr = FprStar(Nring, nd);
    double tau = DeriveTau(st.sigma_p, fpr,
                           double(Nring) / 2.0 * nd);
    double Bstar = AreaLawBStar(2.0, 0.05, 1.0, 1.0, tau);
    std::printf("  σ_p→τ=%.6e → B*=%.2f\n", tau, Bstar);
    CHECK(tau > 0.0 && std::isfinite(Bstar),
          "measured σ_p flows σ_p→τ→B* (e0_sigma→e0_margin link)");

    std::printf("\nPASS=%d FAIL=%d\n", pass, fail);
    return fail == 0 ? 0 : 1;
}
