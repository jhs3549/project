// angular_selector.h — angular selector for a QAM ring.
//
// A_i(z,z̄) on ring i: z/r_i = e^{iθ} plays AKP25's E(x)=e^{2πi x}
// role. First-order trigonometric Hermite (AKP25 Cor 1, Eq.(4)):
//   A_i(z) = Re( Σ_{κ=0}^{n_i−1} β_κ (z/r_i)^κ ),
//   α_0 = (1/n_i) Σ_t F(Z_{i,t}),
//   α_κ = (2(n_i−κ)/n_i²) Σ_t F(Z_{i,t}) e^{−2π i κ t / n_i},
//   β_κ = α_κ e^{−i κ φ_i}            (folds the ring phase offset).
// Value-matching: Re(A_i(Z_{i,t})) = Re(F(Z_{i,t})) for every node t
// (the AKP derivative-zero property supports homomorphic noise
// absorption).
//
// NOTE: absorbing r_i into β_κ (divide by r_i^κ) is a homomorphic
// precompute optimization. In this PLAINTEXT reference it overflows
// for large n_i (β_κ/r_i^κ ~ 1e−150 while z^κ ~ 1e150). We instead
// keep r_i and evaluate on w = z/r_i (|w|=1 on the ring) — the
// numerically stable, mathematically identical form.

#pragma once
#include <complex>
#include <cstdint>
#include <vector>

namespace qamfbt::core {

using cdbl = std::complex<double>;

class AngularSelector {
public:
    // Ring i: radius r_i, n_i nodes, phase φ_i; targets[t] =
    // F(Z_{i,t}) for t=0..n_i−1 (node angle 2πt/n_i + φ_i).
    AngularSelector(double r_i, std::uint32_t n_i, double phi_i,
                    const std::vector<cdbl>& targets);

    std::uint32_t degree() const {
        return beta_.empty() ? 0u : std::uint32_t(beta_.size() - 1);
    }
    // A_i(z) = Re( Σ β_κ (z/r_i)^κ )  (stable: |z/r_i|=1 on the ring).
    double Eval(cdbl z) const;
    cdbl   EvalComplex(cdbl z) const;

    // β_κ coefficients (κ=0..n_i−1) and r_i — exposed so the
    // homomorphic selector can evaluate Σ β_κ (z/r_i)^κ via public
    // complex CKKS EvalMult/EvalAdd (CKKS slots are complex) + Re by
    // conjugation — no OpenFHE-internal complex-Chebyshev needed.
    const std::vector<cdbl>& beta() const { return beta_; }
    double r_i() const { return r_i_; }

private:
    double            r_i_ = 1.0;
    std::vector<cdbl> beta_;   // β_κ = α_κ e^{−iκφ_i}  (no r_i absorb)
};

// Real two-channel form.
// A_i(z)=Re(Σ β_κ u^κ), u=e^{iθ}=c+is, β_κ=a_κ+i b_κ. Using
// cos κθ = T_κ(c) and sin κθ = s·U_{κ−1}(c):
//   A_i(c,s) = [a_0 + Σ_{κ≥1} a_κ T_κ(c)]  −  s·[Σ_{κ≥1} b_κ U_{κ−1}(c)]
//            =  P_T(c)  −  s · P_U(c)
// Both P_T, P_U are REAL polynomials in c=cosθ → public real
// EvalChebyshev path (no complex CKKS). t_coeffs are a T-series;
// u_coeffs a U-series (index j = κ−1); pu_in_T = u_coeffs converted
// to the T basis so OpenFHE EvalChebyshev* can evaluate P_U too.
struct Real2AngularCoeffs {
    std::vector<double> t_coeffs;   // P_T in T_k(c) basis  (k=0..n−1)
    std::vector<double> u_coeffs;   // P_U in U_j(c) basis  (j=0..n−2)
    std::vector<double> pu_in_T;    // P_U converted to T_k(c) basis
};

Real2AngularCoeffs BuildReal2AngularCoeffs(const std::vector<cdbl>& beta);

// Σ_j u_coeffs[j] U_j(x)  ≡  Σ_m result[m] T_m(x)  (exact, ≤1e-12).
std::vector<double> ConvertUBasisToTBasis(
    const std::vector<double>& u_coeffs);

// A_i(c,s) = P_T(c) − s·P_U(c) using the T-basis forms (the exact
// plaintext mirror of the homomorphic real-two-channel path).
double EvalAngularReal2Plain(double c, double s,
                             const Real2AngularCoeffs& co);

}  // namespace qamfbt::core
