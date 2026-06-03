// test_constellation.cpp — constellation geometry checks (no OpenFHE).
// Validates analytic underline_d(Theta) against brute-force pairwise
// distance on small instances, plus Rules A/B/C invariants.

#include "../src/core/constellation.h"
#include "../src/common/margin.h"

#include <cmath>
#include <cstdio>

using namespace qamfbt::core;

static int pass = 0, fail = 0;
#define CHECK(c, m) do { if (c) { ++pass; std::printf("  PASS: %s\n", m); } \
    else { ++fail; std::printf("  FAIL: %s\n", m); } } while (0)

int main() {
    std::printf("=== test_constellation (Rules A/B/C) ===\n");

    ConstellationParams p;
    p.tau = 0.05; p.r_min = 0.5; p.r_bd = 2.0;
    p.eta_ang = 1.0; p.eta_rad = 1.0; p.half_step = true;
    Constellation c = Generate(p);

    std::printf("  k=%u  M=%llu  underline_d=%.6f (tau=%.3f) cert=%d\n",
                c.k, (unsigned long long)c.M, c.underline_d, p.tau,
                int(c.certified));

    CHECK(c.k >= 2 && c.M >= c.k, "rings generated (Rule C grows r_min→r_bd)");

    // Rule A: n_i ≈ 2π r_i/(η_ang τ) — monotone non-decreasing in r_i.
    bool n_monotone = true;
    for (std::uint32_t i = 1; i < c.k; ++i)
        if (c.n[i] < c.n[i - 1]) n_monotone = false;
    CHECK(n_monotone, "Rule A: n_i non-decreasing with radius");

    // Rule B divisibility ladder: n_i | n_{i+1}.
    bool divis = true;
    for (std::uint32_t i = 1; i < c.k; ++i)
        if (c.n[i] % c.n[i - 1] != 0) divis = false;
    CHECK(divis, "Rule B: n_i | n_{i+1} (divisibility ladder)");

    // Rule C: uniform radial step ≈ η_rad·τ.
    bool radial_ok = true;
    for (std::uint32_t i = 1; i < c.k; ++i)
        if (std::fabs((c.r[i] - c.r[i - 1]) - p.eta_rad * p.tau) > 1e-9)
            radial_ok = false;
    CHECK(radial_ok, "Rule C: uniform radial step η_rad·τ");

    // Analytic underline_d == brute-force pairwise min
    // (ground truth) on a small constellation. Generate() now uses the
    // O(k·window) closed form; brute-force validates it.
    double an = AnalyticMinDistance(c);
    double bf = BruteForceMinDistance(c);
    std::printf("  analytic=%.9f  brute=%.9f  (M=%llu pairs)\n",
                an, bf, (unsigned long long)(c.M * (c.M - 1) / 2));
    CHECK(std::fabs(an - c.underline_d) < 1e-12,
          "certificate == AnalyticMinDistance (production path)");
    CHECK(std::fabs(an - bf) < 1e-9,
          "analytic underline_d == brute-force ground truth "
          "(Half-Step Lemma validation)");

    // Half-Step Lemma: staggering must NOT reduce min distance vs the
    // aligned (φ=0) constellation — it maximizes cross-ring distance.
    ConstellationParams p0 = p; p0.half_step = false;
    Constellation c0 = Generate(p0);
    std::printf("  half-step underline_d=%.6f  aligned=%.6f\n",
                c.underline_d, c0.underline_d);
    CHECK(c.underline_d >= c0.underline_d - 1e-12,
          "Half-Step Staggering ≥ aligned (Half-Step Lemma)");

    // Area-Law consistency: certified M ≲ M_max (single-stage knee).
    double mmax = qamfbt::common::AreaLawMmax(p.r_bd, p.r_min,
                                              p.eta_ang, p.eta_rad, p.tau);
    std::printf("  M=%llu  Area-Law M_max≈%.0f  B*≈%.2f\n",
                (unsigned long long)c.M, mmax, std::log2(mmax));
    CHECK(double(c.M) <= mmax * 4.0,
          "generated M within Area-Law order of magnitude");

    // Certificate retry: if single-shot Generate is
    // uncertified, GenerateCertified grows η_ang until underline_d ≥ τ.
    double used_eta = 0.0; int retries = -1;
    Constellation cc = GenerateCertified(p, /*max_retries=*/32,
                                         /*eta_growth=*/1.10,
                                         &used_eta, &retries);
    std::printf("  cert-retry: certified=%d used_eta_ang=%.4f "
                "retries=%d (single-shot certified=%d)\n",
                int(cc.certified), used_eta, retries, int(c.certified));
    CHECK(cc.certified,
          "GenerateCertified yields underline_d ≥ τ (cert-retry)");
    CHECK(used_eta >= p.eta_ang - 1e-12 && retries >= 0,
          "cert-retry reports the η_ang slack it used (ledger column)");
    CHECK(cc.underline_d >= p.tau - 1e-12,
          "certified Θ satisfies the distance certificate");

    std::printf("\nPASS=%d FAIL=%d\n", pass, fail);
    return fail == 0 ? 0 : 1;
}
