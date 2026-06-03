// qam_modeb_lift.cpp — Mode-B homomorphic lifting.
// Host math is always compiled; the homomorphic evaluator is
// QAMFBT_WITH_OPENFHE-gated (keeps the plain ctest build clean).

#include "qam_modeb_lift.h"

#include <chrono>
#include <cmath>

namespace qamfbt::core {

std::vector<double> InterpolateDigitLUTPowerBasis(
    const std::vector<double>& values) {
    const std::size_t p = values.size();
    // Augmented Vandermonde [V | b], V[k][j] = k^j, b[k]=values[k].
    std::vector<std::vector<long double>> A(
        p, std::vector<long double>(p + 1, 0.0L));
    for (std::size_t k = 0; k < p; ++k) {
        long double xp = 1.0L;
        for (std::size_t j = 0; j < p; ++j) { A[k][j] = xp;
            xp *= static_cast<long double>(k); }
        A[k][p] = static_cast<long double>(values[k]);
    }
    // Gaussian elimination with partial pivoting.
    for (std::size_t col = 0; col < p; ++col) {
        std::size_t piv = col;
        long double best = std::fabs(A[col][col]);
        for (std::size_t r = col + 1; r < p; ++r) {
            long double v = std::fabs(A[r][col]);
            if (v > best) { best = v; piv = r; }
        }
        std::swap(A[col], A[piv]);
        const long double d = A[col][col];
        for (std::size_t j = col; j <= p; ++j) A[col][j] /= d;
        for (std::size_t r = 0; r < p; ++r) {
            if (r == col) continue;
            const long double f = A[r][col];
            if (f == 0.0L) continue;
            for (std::size_t j = col; j <= p; ++j)
                A[r][j] -= f * A[col][j];
        }
    }
    std::vector<double> coeff(p, 0.0);
    for (std::size_t j = 0; j < p; ++j)
        coeff[j] = static_cast<double>(A[j][p]);
    return coeff;
}

double EvalPowerBasisPlain(const std::vector<double>& coeff,
                           double x) {
    double acc = 0.0;
    for (std::size_t i = coeff.size(); i-- > 0;)
        acc = acc * x + coeff[i];
    return acc;
}

double DigitCosRef(int d, std::uint32_t p_iter, double phi0) {
    return std::cos(phi0 +
        2.0 * M_PI * double(d) / double(p_iter));
}
double DigitSinRef(int d, std::uint32_t p_iter, double phi0) {
    return std::sin(phi0 +
        2.0 * M_PI * double(d) / double(p_iter));
}

#ifdef QAMFBT_WITH_OPENFHE

using namespace lbcrypto;

namespace {

// FIXEDMANUAL scale/level alignment helpers.
void to_nsd1(CryptoContext<DCRTPoly>& cc, Ciphertext<DCRTPoly>& ct) {
    if (!ct) return;
    int g = 0;
    while (ct->GetNoiseScaleDeg() > 1 && g++ < 64)
        cc->ModReduceInPlace(ct);
}
void align_lvl(CryptoContext<DCRTPoly>& cc,
               Ciphertext<DCRTPoly>& a, Ciphertext<DCRTPoly>& b) {
    if (!a || !b) return;
    to_nsd1(cc, a); to_nsd1(cc, b);
    std::size_t la = a->GetLevel(), lb = b->GetLevel();
    if (la < lb) cc->LevelReduceInPlace(a, nullptr, lb - la);
    else if (lb < la) cc->LevelReduceInPlace(b, nullptr, la - lb);
}

}  // namespace

QamLiftedCiphertexts HomomorphicLiftDigitToQamPoint(
    CryptoContext<DCRTPoly> cc,
    const Ciphertext<DCRTPoly>& ct_digit,
    std::uint32_t p_iter, double phi0,
    const ModeBLiftConfig& cfg) {
    const auto t0 = std::chrono::high_resolution_clock::now();
    QamLiftedCiphertexts out;
    out.p_iter = int(p_iter);
    out.phi0   = phi0;

    // Host coeffs: exact interpolation of f_cos/f_sin on 0..p-1.
    std::vector<double> vcos(p_iter), vsin(p_iter);
    for (std::uint32_t d = 0; d < p_iter; ++d) {
        vcos[d] = DigitCosRef(int(d), p_iter, phi0);
        vsin[d] = DigitSinRef(int(d), p_iter, phi0);
    }
    const std::vector<double> ccos =
        InterpolateDigitLUTPowerBasis(vcos);
    const std::vector<double> csin =
        InterpolateDigitLUTPowerBasis(vsin);
    const std::uint32_t deg = p_iter - 1;          // ≤ 7
    const int base_level = int(ct_digit->GetLevel());

    // Shared power tree pw[1..deg], pw[j] = pw[j-1] * ct_digit.
    std::vector<Ciphertext<DCRTPoly>> pw(std::size_t(deg) + 1);
    if (deg >= 1) pw[1] = ct_digit;
    for (std::uint32_t j = 2; j <= deg; ++j) {
        auto prev = pw[j - 1];
        auto xclone = ct_digit;
        if (cfg.use_fixedmanual_bridge) align_lvl(cc, prev, xclone);
        pw[j] = cc->EvalMult(prev, xclone);
        if (cfg.use_fixedmanual_bridge) to_nsd1(cc, pw[j]);
    }

    auto lincomb = [&](const std::vector<double>& cf) {
        Ciphertext<DCRTPoly> acc; bool started = false;
        for (std::uint32_t j = 1; j <= deg; ++j) {
            auto term = cc->EvalMult(pw[j], cf[j]);   // ct-pt/scalar
            if (cfg.use_fixedmanual_bridge) to_nsd1(cc, term);
            if (started) {
                if (cfg.use_fixedmanual_bridge)
                    align_lvl(cc, acc, term);
                acc = cc->EvalAdd(acc, term);
            } else { acc = term; started = true; }
        }
        if (!started) acc = cc->EvalMult(ct_digit, 0.0);
        acc = cc->EvalAdd(acc, cf[0]);                // + c0 scalar
        return acc;
    };

    out.ct_cos = lincomb(ccos);
    out.ct_sin = lincomb(csin);
    if (cfg.use_fixedmanual_bridge) {
        to_nsd1(cc, out.ct_cos);
        to_nsd1(cc, out.ct_sin);
        if (cfg.align_output_levels)
            align_lvl(cc, out.ct_cos, out.ct_sin);
    }
    out.levels_used = int(out.ct_cos->GetLevel()) - base_level;
    out.latency_ms = std::chrono::duration<double, std::milli>(
        std::chrono::high_resolution_clock::now() - t0).count();
    return out;
}

#endif  // QAMFBT_WITH_OPENFHE

}  // namespace qamfbt::core
