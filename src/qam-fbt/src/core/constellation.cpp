#include "constellation.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>

namespace qamfbt::core {

static std::uint32_t RoundDivisible(double want, std::uint32_t prev) {
    // Rule B divisibility ladder: n_i | n_{i+1}. Choose the smallest
    // multiple of prev that is ≥ want (and ≥ prev). prev==0 ⇒ free.
    std::uint32_t n = std::max<std::uint32_t>(2u,
        (std::uint32_t)std::llround(std::max(want, 2.0)));
    if (prev == 0) return n;
    std::uint32_t m = (n + prev - 1) / prev;          // ceil(n/prev)
    return std::max<std::uint32_t>(1u, m) * prev;
}

Constellation Generate(const ConstellationParams& p) {
    Constellation c;
    // r_min_floor: inner rings never below this radius
    // ⇒ caps ρ_i = r_max/r_i (off-ring angular dynamic range).
    const double r_min_eff = std::max(p.r_min, p.r_min_floor);
    if (p.tau <= 0.0 || r_min_eff <= 0.0 || p.r_bd < r_min_eff)
        return c;

    // (ii) Rule C: uniform radial step r_{i+1} ≈ r_i + η_rad·τ.
    const double dr = std::max(p.eta_rad * p.tau, 1e-12);
    // Construction cap: very small tau can request more rings than the
    // configured limit; report infeasible instead of iterating further.
    const double approx_k = (p.r_bd - r_min_eff) / dr;
    if (approx_k > double(p.max_rings)) {
        c.infeasible = true;
        c.certified = false;
        return c;                       // k=0, infeasible=true
    }
    for (double ri = r_min_eff; ri <= p.r_bd + 1e-12; ri += dr) {
        c.r.push_back(ri);
    }
    c.k = (std::uint32_t)c.r.size();
    if (c.k == 0) return c;

    // (iii) Rule A: n_i ≈ 2π r_i /(η_ang·τ), with Rule B divisibility.
    std::uint32_t prev = 0;
    for (std::uint32_t i = 0; i < c.k; ++i) {
        double want = 2.0 * M_PI * c.r[i] / (p.eta_ang * p.tau);
        std::uint32_t ni = RoundDivisible(want, prev);
        c.n.push_back(ni);
        prev = ni;
    }
    // (iv) Rule B half-step phase: φ_{i+1} = φ_i + π/n_{i+1}.
    c.phi.assign(c.k, 0.0);
    for (std::uint32_t i = 1; i < c.k; ++i)
        c.phi[i] = p.half_step ? c.phi[i - 1] + M_PI / double(c.n[i])
                               : 0.0;

    c.M = 0;
    for (auto ni : c.n) c.M += ni;

    // (v) certificate — exact closed form (scales to production Θ).
    c.underline_d = AnalyticMinDistance(c);
    c.certified = (c.underline_d >= p.tau);

    // Annular dynamic-range certificate.
    const double rmax = c.r.back();
    c.rho_global = rmax / c.r.front();
    c.rho_max = c.rho_global;            // r.front() is the min radius
    c.angular_T_bound_max = 0.0;
    for (std::uint32_t i = 0; i < c.k; ++i) {
        const double rho_i = rmax / c.r[i];
        double Tb = 1.0;
        if (rho_i > 1.0 + 1e-12) {
            const double d_i = double(c.n[i] > 0 ? c.n[i] - 1 : 0);
            Tb = std::cosh(d_i * std::acosh(rho_i));
        }
        c.angular_T_bound_max = std::max(c.angular_T_bound_max, Tb);
    }
    const bool rho_ok = (p.rho_cap <= 0.0) ||
                        (c.rho_global <= p.rho_cap + 1e-12);
    const bool tb_ok = (p.angular_T_bound_cap <= 0.0) ||
                       (c.angular_T_bound_max <= p.angular_T_bound_cap);
    c.angular_dynamic_certified = rho_ok && tb_ok;
    if (p.strict_angular_cert && !c.angular_dynamic_certified) {
        c.infeasible = true;             // callers skip uncertified
        c.certified = false;
    }
    return c;
}

Constellation GenerateCertified(const ConstellationParams& p,
                                int max_retries, double eta_growth,
                                double* used_eta_ang, int* retries) {
    ConstellationParams q = p;
    Constellation c = Generate(q);
    int r = 0;
    while (!c.certified && r < max_retries) {
        q.eta_ang *= eta_growth;          // fewer pts/ring ⇒ chord ↑
        c = Generate(q);
        ++r;
    }
    if (used_eta_ang) *used_eta_ang = q.eta_ang;
    if (retries) *retries = r;
    return c;
}

double AnalyticMinDistance(const Constellation& c) {
    if (c.k == 0) return 0.0;
    // Angular prefix: φ_i = Σ_{l=1}^{i} π/n_l  (Generate sets φ this way
    // when half_step; else all 0 — still handled, δ_min→0).
    std::vector<double> phi(c.k);
    for (std::uint32_t i = 0; i < c.k; ++i) phi[i] = c.phi[i];

    double best = std::numeric_limits<double>::infinity();
    // Intra-ring: adjacent equally-spaced points.
    for (std::uint32_t i = 0; i < c.k; ++i) {
        if (c.n[i] >= 2) {
            double d = 2.0 * c.r[i] * std::sin(M_PI / double(c.n[i]));
            best = std::min(best, d);
        }
    }
    // Inter-ring i<j: radial lower bound (r_j−r_i) prunes the scan.
    for (std::uint32_t i = 0; i < c.k; ++i) {
        for (std::uint32_t j = i + 1; j < c.k; ++j) {
            const double radial = c.r[j] - c.r[i];   // ≥0, sorted radii
            if (radial >= best) break;               // and all larger j
            // δ lattice spacing = 2π/n_j  (n_i | n_j on the ladder).
            const double step = 2.0 * M_PI / double(c.n[j]);
            double raw = phi[i] - phi[j];
            double dmin = raw - step * std::nearbyint(raw / step);
            // |dmin| ≤ π/n_j by construction.
            double d2 = c.r[i] * c.r[i] + c.r[j] * c.r[j]
                      - 2.0 * c.r[i] * c.r[j] * std::cos(dmin);
            best = std::min(best, std::sqrt(std::max(0.0, d2)));
        }
    }
    return std::isfinite(best) ? best : 0.0;
}

double BruteForceMinDistance(const Constellation& c) {
    std::vector<std::complex<double>> pts;
    pts.reserve(c.M);
    for (std::uint32_t i = 0; i < c.k; ++i)
        for (std::uint32_t t = 0; t < c.n[i]; ++t) {
            double th = 2.0 * M_PI * double(t) / double(c.n[i]) + c.phi[i];
            pts.emplace_back(c.r[i] * std::cos(th),
                             c.r[i] * std::sin(th));
        }
    double best = std::numeric_limits<double>::infinity();
    for (std::size_t a = 0; a < pts.size(); ++a)
        for (std::size_t b = a + 1; b < pts.size(); ++b)
            best = std::min(best, std::abs(pts[a] - pts[b]));
    return std::isfinite(best) ? best : 0.0;
}

}  // namespace qamfbt::core
