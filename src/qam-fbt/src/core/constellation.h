// constellation.h — QAM constellation generation and certification.
//
// Constructive ring generation with half-step staggering and distance
// certification. Pure host geometry; no OpenFHE dependency.

#pragma once
#include <cstdint>
#include <vector>

namespace qamfbt::core {

// 4-tuple Theta = (k, {n_i}, {r_i}, {phi_i}).
struct Constellation {
    std::uint32_t k = 0;                 // ring count
    std::vector<std::uint32_t> n;        // points per ring
    std::vector<double> r;               // radii
    std::vector<double> phi;             // phase offsets
    double underline_d = 0.0;            // certified min pairwise distance
    bool   certified = false;            // underline_d ≥ τ
    bool   infeasible = false;           // τ too small ⇒ k > max_rings
    std::uint64_t M = 0;                 // total points Σ n_i
    // Annular dynamic-range certificate.
    double rho_global = 0.0;             // r_max / r_min
    double rho_max = 0.0;                // max_i r_max / r_i (=ρ_global)
    double angular_T_bound_max = 0.0;    // max_i cosh((n_i−1)acosh ρ_i)
    bool   angular_dynamic_certified = false;
};

// Input parameters for constructive generation.
struct ConstellationParams {
    double tau     = 0.0;   // DERIVED from σ_p (margin.h), not free
    double r_min   = 0.0;
    double r_bd    = 0.0;
    double eta_ang = 1.0;   // Rule A slack (≈1)
    double eta_rad = 1.0;   // Rule C radial slack
    bool   half_step = true;// Rule B half-step staggering
    // Annular/off-ring dynamic-range controls.
    //   r_min_floor : inner rings never below this radius (raises the
    //                 smallest r_i ⇒ caps ρ_i=r_max/r_i).
    //   rho_cap     : reject/flag if ρ_global=r_max/r_min > rho_cap.
    //   angular_T_bound_cap : flag if max_i cosh((n_i−1)·acosh(ρ_i))
    //                 exceeds this (off-ring Chebyshev growth budget).
    //   strict_angular_cert : if true, an uncertified annular config
    //                 is marked infeasible (callers skip); else just
    //                 recorded (record-mode for the sweep).
    double r_min_floor = 0.0;
    double rho_cap = 0.0;            // 0 ⇒ unbounded
    double angular_T_bound_cap = 0.0;
    bool   strict_angular_cert = false;
    // Sanity cap: if (r_bd−r_min)/(η_rad·τ) would exceed this, the τ
    // is too small for the configured construction cap, Generate()
    // returns k=0,
    // certified=false, infeasible=true instead of hanging.
    std::uint64_t max_rings = 2000000;
};

// Generate Theta via Rules A/B/C:
//  (i) r_min → (ii) Rule C grow rings to r_bd → (iii) Rule A n_i +
//  divisibility ladder (Rule B: n_i | n_{i+1}) → (iv) half-step
//  φ_{i+1}=φ_i+π/n_{i+1} → (v) compute underline_d, set certified.
Constellation Generate(const ConstellationParams& p);

// Certificate retry: if underline_d(Theta) < tau, grow
// the angular slack η_ang (fewer points per ring ⇒ larger chord) and
// regenerate, up to `max_retries`. Returns the first certified Θ, or
// the last attempt (certified=false) if none qualifies. `used_eta_ang`
// (out, optional) reports the slack used for certification.
Constellation GenerateCertified(const ConstellationParams& p,
                                int max_retries = 32,
                                double eta_growth = 1.10,
                                double* used_eta_ang = nullptr,
                                int* retries = nullptr);

// Closed-form certificate underline_d(Θ) — EXACT and scalable
// (O(k·window), k = ring count), valid for the Rule-B divisibility
// ladder (n_i | n_j for i<j) + half-step phases.
//
// Decomposition:
//   intra ring i      : 2 r_i sin(π/n_i)   (adjacent points)
//   inter rings i<j   : √(r_i²+r_j²−2 r_i r_j cos δ_min(i,j)),
//                       δ_min = wrap(φ_i−φ_j) to (−π/n_j, π/n_j]
//                       (lattice spacing 2π/n_j since n_i | n_j)
// Radial lower bound r_j−r_i prunes the j-scan once it exceeds the
// running best, so far ring pairs are skipped (exact, not heuristic).
double AnalyticMinDistance(const Constellation& c);

// Brute-force min Euclidean distance over all M(M−1)/2 node pairs
// (ground truth — small constellations only; O(M²)).
double BruteForceMinDistance(const Constellation& c);

}  // namespace qamfbt::core
