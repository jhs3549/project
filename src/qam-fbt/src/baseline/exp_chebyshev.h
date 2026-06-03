// exp_chebyshev.h — AKP25 EvalExp Chebyshev-coefficient building block.
//
// AKP25 §2.2.3: EvalExp approximates E'(x)=e^{2πi x/2^r}
// on a subinterval by a Chebyshev series, then r double-angle
// squarings widen the interval to [-1,1] giving E(x)=e^{2πi x}
// (E0(x)^{2^r}=e^{2πi x}). This header provides the host-side
// coefficient generator + evaluator + the double-angle reconstruction
// so measurement drivers can feed the same coefficients into OpenFHE
// `cc->EvalChebyshevSeries` + squarings.

#pragma once
#include <complex>
#include <cstdint>
#include <vector>

namespace qamfbt::baseline {

using cd = std::complex<double>;

// Complex Chebyshev coefficients (degree `deg`, length deg+1) of
// f(t) = exp(i · theta · t) on t ∈ [-1, 1], via Chebyshev–Gauss nodes
// (c_0 carries the usual ½). With theta = 2π/2^r the series approxes
// the AKP "E'(x)" base; `r` squarings of its value give e^{2πi x}.
std::vector<cd> ExpChebyshevCoeffs(std::uint32_t deg, double theta);

// Clenshaw evaluation of a complex Chebyshev series at x ∈ [-1,1].
cd EvalChebHost(const std::vector<cd>& coef, double x);

// Apply `r` double-angle squarings (z ↦ z²) — the host analogue of
// the homomorphic double-angle step (E0^{2^r}).
cd DoubleAngle(cd z, std::uint32_t r);

// ── Real cosine branch (for OpenFHE public EvalChebyshevSeries) ──────
// OpenFHE's PUBLIC cc->EvalChebyshevSeries takes REAL coefficients
// (the complex coeff_exp_* path is OpenFHE-internal to EvalFBT). The
// real, publicly-implementable faithful proxy of EvalExp noise is the
// cosine branch: cos(2πx)=Re(e^{2πix}), reached from cos(θx),
// θ=2π/2^r, via the cosine double-angle  c ↦ 2c²−1  applied r times.
// This exercises the degree-d Paterson-Stockmeyer evaluation and r
// homomorphic squarings.
std::vector<double> CosChebyshevCoeffs(std::uint32_t deg, double theta);
double EvalChebHostReal(const std::vector<double>& coef, double x);
double CosDoubleAngle(double c, std::uint32_t r);   // c ↦ 2c²−1, r×
double CosReconstructionMaxErr(const std::vector<double>& coef,
                               std::uint32_t r, std::uint32_t grid);

// Max |EvalExp_approx(x) − e^{2πi x}| over a dense grid of x∈[-1,1],
// where EvalExp_approx = DoubleAngle(EvalChebHost(coeffs,x), r).
// (Validates the coefficient table is AKP-grade before it is used in
// the homomorphic σ_p tap.)
double ExpReconstructionMaxErr(const std::vector<cd>& coef,
                               std::uint32_t r, std::uint32_t grid);

}  // namespace qamfbt::baseline
