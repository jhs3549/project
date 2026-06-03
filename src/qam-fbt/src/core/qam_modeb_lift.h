// qam_modeb_lift.h — Mode-B homomorphic lifting.
//
// Distinct from plaintext lifting (qam_lifting.h): Mode-B lifts an
// encrypted digit homomorphically:
//   ct_digit = Enc(d),  d ∈ {0,…,p_iter−1} per slot
//     → ct_cos = Enc(cos(φ0 + 2π d/p_iter))
//     → ct_sin = Enc(sin(φ0 + 2π d/p_iter))
// via degree-(p_iter−1) power-basis polynomials P_cos, P_sin that
// interpolate the digit→coordinate maps exactly on {0,…,p_iter−1}.
// Homomorphic evaluation runs in the CMT-owned FIXEDMANUAL context
// and uses explicit rescale/level alignment after ciphertext products
// and additions.
//
// This path is used for the clean encrypted-digit contract.

#pragma once
#include <cstdint>
#include <vector>

namespace qamfbt::core {

// Solve the p×p Vandermonde system V·c = values, V[k][j]=k^j, so
// P(x)=Σ_j c[j] x^j satisfies P(k)=values[k] for k=0..p−1.
// Exact (long-double Gaussian elimination, partial pivot) for the
// small digit domains p_iter ∈ {2,4,8} (degree ≤ 7).
std::vector<double> InterpolateDigitLUTPowerBasis(
    const std::vector<double>& values);

// Host power-basis evaluation P(x)=Σ coeff[j] x^j (Horner).
double EvalPowerBasisPlain(const std::vector<double>& coeff,
                           double x);

// Host digit→coordinate references: f_cos/f_sin(d) =
// cos/sin(phi0 + 2π d / p_iter).
double DigitCosRef(int d, std::uint32_t p_iter, double phi0);
double DigitSinRef(int d, std::uint32_t p_iter, double phi0);

#ifdef QAMFBT_WITH_OPENFHE
}  // namespace qamfbt::core
#include "openfhe.h"
namespace qamfbt::core {

struct ModeBLiftConfig {
    bool   use_fixedmanual_bridge = true;
    bool   dump_stage             = false;
    bool   use_bsgs               = false;   // initially false
    bool   align_output_levels    = true;
    double tolerance              = 1e-3;
};

struct QamLiftedCiphertexts {
    lbcrypto::Ciphertext<lbcrypto::DCRTPoly> ct_cos;
    lbcrypto::Ciphertext<lbcrypto::DCRTPoly> ct_sin;
    int    p_iter      = 0;
    double phi0        = 0.0;
    int    levels_used = 0;       // levels consumed by the lift
    double latency_ms  = 0.0;
};

// Enc(d) -> Enc(cos theta_d), Enc(sin theta_d). Power-basis P_cos/P_sin
// evaluated homomorphically in the FIXEDMANUAL scale-management path:
// rescale to nsd1 after ciphertext products and scalar/plaintext
// multiplications, and level-align before additions. cc must be the CMT-owned
// FIXEDMANUAL context that ct_digit lives in (no cross-context).
QamLiftedCiphertexts HomomorphicLiftDigitToQamPoint(
    lbcrypto::CryptoContext<lbcrypto::DCRTPoly> cc,
    const lbcrypto::Ciphertext<lbcrypto::DCRTPoly>& ct_digit,
    std::uint32_t p_iter, double phi0,
    const ModeBLiftConfig& cfg);
#endif  // QAMFBT_WITH_OPENFHE

}  // namespace qamfbt::core
