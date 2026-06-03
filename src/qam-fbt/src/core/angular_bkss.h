// angular_bkss.h — BKSS24-style angular depth reduction.
//
// Build the Chebyshev basis {T_0(c),...,T_d(c)} once via a
// binary-doubling baby-step/giant-step tree:
//   T_{m+n}=2·T_m·T_n−T_{|m−n|}),  depth ≈ ⌈log₂ d⌉),
// then evaluate BOTH P_T and P_U as shallow (+1 depth) linear
// combinations over the SAME shared basis.  This shares all the
// c-power computation between P_T and P_U while keeping rotations = 0.
//
// AngularBKSS consumes the existing Real2AngularCoeffs (P_T, P_U
// already in the T basis) so it uses the same angular-evaluator inputs.
// Coefficients are not passed to OpenFHE's Chebyshev-series
// API; the basis is built explicitly with public EvalMult/EvalAdd.

#pragma once
#include "angular_selector.h"

#include <cstdint>
#include <map>
#include <vector>

namespace qamfbt::core {

// Minimal-depth split for T_k:  k = p+q with p=⌈k/2⌉, q=⌊k/2⌋,
// |p−q| = k mod 2 ∈ {0,1}.  T_k = 2·T_p·T_q − T_{p−q}.  Recursing on
// p,q (≈k/2) gives multiplicative depth ⌈log₂ k⌉ for the whole basis.
struct ChebSplit { std::uint32_t p, q, d; };  // T_k = 2 T_p T_q − T_d
inline ChebSplit ChebSplitOf(std::uint32_t k) {
    std::uint32_t p = (k + 1) / 2, q = k / 2;
    return ChebSplit{p, q, p - q};            // p-q = k&1
}

// Host: full shared Chebyshev basis T_0..T_d evaluated at x via the
// SAME binary-doubling recursion the homomorphic path uses (so the
// host-equivalence test exercises the exact reconstruction formula).
std::vector<double> BuildSharedChebyshevBasis(double x,
                                              std::uint32_t d);

// BSGS accounting: for a degree d and a baby
// block size b, the classic giant count.  The binary-doubling basis
// is itself baby-agnostic; these are reported for the op-count CSV
// and the baby∈{4,6,8} sweep.
struct BkssPlan {
    std::uint32_t degree = 0;
    std::uint32_t baby   = 0;
    std::uint32_t giant  = 0;       // ⌈(d+1)/b⌉
    std::uint32_t shared_power_count = 0;   // distinct T_k built (=d)
    std::uint32_t depth_estimate = 0;       // ⌈log₂ d⌉ + 1
};
BkssPlan MakeBkssPlan(std::uint32_t degree, std::uint32_t baby);

// Shared-basis angular evaluator built from the existing T-basis P_T / P_U
// coefficients.
class AngularBKSS {
public:
    AngularBKSS(const Real2AngularCoeffs& co, std::uint32_t baby);

    std::uint32_t degree() const { return d_; }
    std::uint32_t baby()   const { return plan_.baby; }
    std::uint32_t giant()  const { return plan_.giant; }
    const BkssPlan& plan() const { return plan_; }

    const std::vector<double>& tcoeffs()  const { return t_;  }
    const std::vector<double>& pucoeffs() const { return pu_; }

    // A_i(c,s)=P_T(c)−s·P_U(c) using the SHARED binary-doubling
    // T-basis (the exact plaintext mirror of the homomorphic BKSS
    // path).  Equals EvalAngularReal2Plain to roundoff.
    double EvalPlain(double c, double s) const;

private:
    std::vector<double> t_, pu_;     // P_T, P_U in the T basis
    std::uint32_t       d_ = 0;
    BkssPlan            plan_;
};

}  // namespace qamfbt::core
