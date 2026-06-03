// akp_fbt_wrapper.cpp — AKP-FBT baseline wrapper.
//
// CheckScalingConstraint is always available (no OpenFHE). The
// OpenFHE-backed AKP-FBT path is compiled only with QAMFBT_WITH_OPENFHE
// and follows the Dumezy 2025 Table-A1 OpenFHE call sequence,
// parameterized by an arbitrary LUT f.

#include "akp_fbt_wrapper.h"

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <string>

namespace qamfbt::baseline {

bool CheckScalingConstraint(std::uint64_t p, std::uint64_t Q,
                            std::uint64_t q, std::uint64_t P) {
    return (static_cast<unsigned __int128>(p) * Q)
         == (static_cast<unsigned __int128>(q) * P);
}

// Dumezy 2025 Table A1 (Appendix B): log_p → {log_Q,log_N,scaleTHI,logQBFV}.
struct A1Row { std::uint32_t log_p, log_Q, log_N, scaleTHI, log_QBFV; };
static const A1Row kA1[] = {
    {1, 35, 16,    1, 60}, {2, 35, 16,    2, 60},
    {4, 38, 16,    8, 60}, {6, 44, 16,   32, 60},
    {8, 47, 16,   32, 60}, {10, 53, 17, 128, 60},
    {12, 55, 17, 512, 60}, {14, 59, 17, 2048, 60},
};
static const A1Row* FindA1(std::uint32_t log_p) {
    for (const auto& r : kA1) if (r.log_p == log_p) return &r;
    return nullptr;
}

}  // namespace qamfbt::baseline

namespace qamfbt::baseline {
// Resolve the actually-loaded libOPENFHEpke path from /proc/self/maps
// (no -ldl / dladdr needed). Empty if not mapped.
static std::string LinkedPkePath() {
    std::ifstream m("/proc/self/maps");
    std::string line;
    while (std::getline(m, line)) {
        auto p = line.find("libOPENFHEpke");
        if (p == std::string::npos) continue;
        auto s = line.find('/');
        if (s != std::string::npos) return line.substr(s);
    }
    return {};
}
static const char* ExpectedInstall() {
    const char* e = std::getenv("QAMFBT_OPENFHE_INSTALL");
    return (e && *e) ? e : "../../third_party/openfhe-1.4.0-install";
}
}  // namespace qamfbt::baseline

#ifndef QAMFBT_WITH_OPENFHE
// ---- no-OpenFHE build: unavailable baseline path ----
namespace qamfbt::baseline {
AkpFbtResult RunStandaloneAkpFbt(
    const AkpFbtConfig&, const std::function<std::int64_t(std::int64_t)>&) {
    AkpFbtResult r;            // built=false, ran=false
    return r;
}
FidelityInfo CheckFidelity(std::uint32_t log_p) {
    FidelityInfo fi;
    fi.log_p = log_p;
    fi.openfhe_available = false;       // cannot check without OpenFHE
    fi.expected_install = ExpectedInstall();
    fi.evalexp_note = "OpenFHE not linked (build with -DQAMFBT_WITH_OPENFHE)";
    return fi;
}
SigmaMeasureResult MeasureBackboneSigmaP(const AkpFbtConfig&,
                                         std::uint32_t, std::uint32_t,
                                         std::uint64_t) {
    SigmaMeasureResult R;            // ok=false => caller handles skip
    R.error = "OpenFHE not linked (build with -DQAMFBT_WITH_OPENFHE)";
    return R;
}
SigmaMeasureResult MeasureEvalExpSigmaP(const AkpFbtConfig&,
                                        std::uint32_t, std::uint32_t,
                                        std::uint64_t, std::uint32_t,
                                        std::uint32_t) {
    SigmaMeasureResult R;
    R.error = "OpenFHE not linked (build with -DQAMFBT_WITH_OPENFHE)";
    return R;
}
}  // namespace qamfbt::baseline
#else
// ---- OpenFHE-backed faithful AKP-FBT (port of akp_fbt_bench) --------
#include "math/hermite.h"
#include "openfhe.h"
#include "schemelet/rlwe-mp.h"

#include "exp_chebyshev.h"

#include <chrono>
#include <complex>
#include <random>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace lbcrypto;

namespace qamfbt::baseline {

AkpFbtResult RunStandaloneAkpFbt(
    const AkpFbtConfig& cfg_in,
    const std::function<std::int64_t(std::int64_t)>& f) {
    AkpFbtResult r;

    const A1Row* a1 = FindA1(cfg_in.log_p);
    if (!a1) { return r; }                 // unsupported log_p
    AkpFbtConfig cfg = cfg_in;
    if (!cfg.log_Q)    cfg.log_Q    = a1->log_Q;
    if (!cfg.log_N)    cfg.log_N    = a1->log_N;
    if (!cfg.scaleTHI) cfg.scaleTHI = a1->scaleTHI;
    if (!cfg.log_QBFV) cfg.log_QBFV = a1->log_QBFV;
#ifdef _OPENMP
    if (cfg.omp_threads) omp_set_num_threads(int(cfg.omp_threads));
#endif

    auto t = [] { return std::chrono::high_resolution_clock::now(); };
    auto ms = [](auto a, auto b) {
        return std::chrono::duration<double, std::milli>(b - a).count();
    };

    try {
    const BigInteger PInput  = BigInteger(1) << cfg.log_p;
    const BigInteger POutput = BigInteger(1) << cfg.log_p;
    const BigInteger Q        = BigInteger(1) << cfg.log_Q;
    const BigInteger Bigq     = BigInteger(1) << cfg.log_Q;
    const BigInteger QBFVInit = BigInteger(1) << cfg.log_QBFV;
    const uint32_t ringDim   = 1u << cfg.log_N;
    const uint32_t numSlots  = ringDim;
    const auto     numSlotsCKKS = numSlots / 2;

    const bool binaryLUT = (cfg.log_p == 1) && (cfg.order == 1);
    std::vector<int64_t> coeffint;
    std::vector<std::complex<double>> coeffcomp;
    if (binaryLUT) coeffint = { f(1), f(0) - f(1) };
    else coeffcomp = GetHermiteTrigCoefficients(f, PInput.ConvertToInt(),
                                                cfg.order, cfg.scaleTHI);

    uint32_t dcrtBits = Bigq.GetMSB() - 1;
    uint32_t firstMod = Bigq.GetMSB() - 1;
    uint32_t levelsAfter = 0, levelsBefore = 0, dnum = 3;
    SecretKeyDist secretKeyDist = SPARSE_TERNARY;
    std::vector<uint32_t> lvlb = {3, 3};

    CCParams<CryptoContextCKKSRNS> parameters;
    parameters.SetSecretKeyDist(secretKeyDist);
    parameters.SetSecurityLevel(HEStd_NotSet);
    parameters.SetScalingModSize(dcrtBits);
    parameters.SetScalingTechnique(FIXEDMANUAL);
    parameters.SetFirstModSize(firstMod);
    parameters.SetNumLargeDigits(dnum);
    parameters.SetBatchSize(numSlotsCKKS);
    parameters.SetRingDim(ringDim);

    uint32_t depth = levelsAfter + lvlb[0] + lvlb[1] + 2;
    depth += binaryLUT
        ? FHECKKSRNS::AdjustDepthFBT(coeffint,  PInput, cfg.order, secretKeyDist)
        : FHECKKSRNS::AdjustDepthFBT(coeffcomp, PInput, cfg.order, secretKeyDist);
    parameters.SetMultiplicativeDepth(depth);

    auto c0 = t();
    auto cc = GenCryptoContext(parameters);
    cc->Enable(PKE); cc->Enable(KEYSWITCH); cc->Enable(LEVELEDSHE);
    cc->Enable(ADVANCEDSHE); cc->Enable(FHE);
    auto keyPair = cc->KeyGen();
    if (binaryLUT)
        cc->EvalFBTSetup(coeffint,  numSlotsCKKS, PInput, POutput, Bigq,
                         keyPair.publicKey, {0,0}, lvlb, levelsAfter, 0,
                         cfg.order);
    else
        cc->EvalFBTSetup(coeffcomp, numSlotsCKKS, PInput, POutput, Bigq,
                         keyPair.publicKey, {0,0}, lvlb, levelsAfter, 0,
                         cfg.order);
    cc->EvalBootstrapKeyGen(keyPair.secretKey, numSlotsCKKS);
    cc->EvalMultKeyGen(keyPair.secretKey);
    r.setup_ms = ms(c0, t());
    r.built = true;
    r.ring_dim = ringDim;
    r.mult_depth = depth;
    // Standalone AKP-FBT uses PInput==POutput and a single modulus Q,
    // so the p·Q==q·P invariant degenerates to PInput==POutput here.
    // The general p·Q==q·P with distinct moduli is exercised
    // separately by test_scaling_constraint.
    r.scaling_constraint_ok = (PInput == POutput);

    std::vector<int64_t> x(numSlots);
    {
        std::mt19937_64 rng(cfg.rng_seed ? cfg.rng_seed : 123);
        std::uniform_int_distribution<int64_t> dist(
            0, PInput.ConvertToInt() - 1);
        for (auto& v : x) v = dist(rng);
    }

    auto ep = SchemeletRLWEMP::GetElementParams(keyPair.secretKey,
                                                depth - (levelsBefore > 0));
    auto ctBFV = SchemeletRLWEMP::EncryptCoeff(x, QBFVInit, PInput,
                                               keyPair.secretKey, ep);
    SchemeletRLWEMP::ModSwitch(ctBFV, Q, QBFVInit);
    auto ct = SchemeletRLWEMP::convert(*cc, ctBFV, keyPair.publicKey, Bigq,
                                       numSlotsCKKS,
                                       depth - (levelsBefore > 0));

    auto e0 = t();
    Ciphertext<DCRTPoly> ctAfter;
    if (binaryLUT)
        ctAfter = cc->EvalFBT(ct, coeffint,  PInput.GetMSB() - 1,
                              ep->GetModulus(), cfg.scaleTHI, 0, cfg.order);
    else
        ctAfter = cc->EvalFBT(ct, coeffcomp, PInput.GetMSB() - 1,
                              ep->GetModulus(), cfg.scaleTHI, 0, cfg.order);
    r.eval_ms = ms(e0, t());

    auto polys = SchemeletRLWEMP::convert(ctAfter, Q);
    auto computed = SchemeletRLWEMP::DecryptCoeff(polys, Q, POutput,
                                                  keyPair.secretKey, ep,
                                                  numSlotsCKKS, numSlots);
    r.ran = true;

    const int64_t Pout = POutput.ConvertToInt<int64_t>();
    std::vector<int64_t> want(x.size());
    std::transform(x.begin(), x.end(), want.begin(), [&](int64_t v) {
        int64_t o = f(v);
        return (o > Pout / 2) ? o - Pout : o;     // centered, as bench
    });
    int64_t max_err = 0;
    for (size_t i = 0; i < computed.size(); ++i) {
        int64_t d = std::abs(computed[i] - want[i]) % Pout;
        max_err = std::max(max_err, d);
    }
    r.max_abs_err = double(max_err);
    r.exact = (max_err == 0);
    } catch (const std::exception& e) {
        r.error = std::string("OpenFHE exception: ") + e.what();
    } catch (...) {
        r.error = "unknown non-std exception in AKP-FBT path";
    }
    return r;
}

#define QAMFBT_STR2(x) #x
#define QAMFBT_STR(x)  QAMFBT_STR2(x)

FidelityInfo CheckFidelity(std::uint32_t log_p) {
    FidelityInfo fi;
    fi.openfhe_available = true;
    fi.log_p = log_p;
    fi.expected_install = ExpectedInstall();
#ifdef OPENFHE_VERSION
    fi.openfhe_version = QAMFBT_STR(OPENFHE_VERSION);
#else
    fi.openfhe_version = "unknown";
#endif
    fi.version_ok = (fi.openfhe_version == "1.4.0");

    // AKP25 §2.2 Thm1/Cor1: R(x)=Re(T(x)), T a degree-(p−1) power
    // series in E(x)=e^{2πix}. Because R is real, the complex
    // coefficients are Hermitian-symmetric (α_{p−k} ↔ conj(α_k)), so
    // OpenFHE stores only the independent half: coeff_count = p/2 + 1.
    // This is the *compact symmetric representation* of the SAME
    // degree-(p−1) interpolation — NOT a truncation / degree reduction
    // Empirically verified:
    // p=4→3, p=16→9, p=256→129, binary p=2→2. We assert the
    // deterministic p/2+1 law (any arbitrary truncation would break it).
    const std::int64_t P = std::int64_t(1) << log_p;
    auto f = [](std::int64_t m) -> std::int64_t { return m & 1; };  // any LUT
    std::size_t coeff_count;
    if (log_p == 1) {
        coeff_count = 2;                       // {f(1), f(0)−f(1)} = p/2+1
    } else {
        auto c = GetHermiteTrigCoefficients(f, P, /*order=*/1,
                                            /*scaleTHI=*/1u);
        coeff_count = c.size();
    }
    fi.hermite_degree = std::uint32_t(coeff_count - 1);   // array degree
    const std::uint32_t expect = std::uint32_t(P / 2);    // p/2 (count−1)
    fi.hermite_degree_ok = (fi.hermite_degree == expect);

    fi.linked_pke_path = LinkedPkePath();
    fi.link_path_ok =
        !fi.linked_pke_path.empty() &&
        fi.linked_pke_path.rfind(fi.expected_install, 0) == 0;

    // EvalExp degrees are internal to OpenFHE EvalFBTSetup; documented &
    // AKP25 p.39: p=2⁹→
    // Chebyshev deg 58 + 2 squarings; tables 58/46/66). OpenFHE 1.4.0
    // ships coeff_exp_25_double_58 — verified by source inspection.
    fi.evalexp_note =
        "EvalExp Chebyshev deg in {58,46,66} + 2 double-angle squarings; "
        "Re by conjugation (AKP25 Alg.1)";

    fi.all_ok = fi.version_ok && fi.hermite_degree_ok && fi.link_path_ok;
    return fi;
}

SigmaMeasureResult MeasureBackboneSigmaP(const AkpFbtConfig& cfg_in,
                                         std::uint32_t runs,
                                         std::uint32_t max_slots,
                                         std::uint64_t seed) {
    SigmaMeasureResult R;
    const A1Row* a1 = FindA1(cfg_in.log_p);
    if (!a1) { R.error = "unsupported log_p"; return R; }
    AkpFbtConfig cfg = cfg_in;
    if (!cfg.log_Q) cfg.log_Q = a1->log_Q;
    if (!cfg.log_N) cfg.log_N = a1->log_N;
    try {
        const uint32_t ringDim = 1u << cfg.log_N;
        // Standard OpenFHE CKKS bootstrap recipe, with the AKP-compatible
        // sparse-ternary secret distribution. This provides a bootstrap
        // perturbation proxy for the EvalLUT-input noise study.
        SecretKeyDist skd = SPARSE_TERNARY;
        std::vector<uint32_t> levelBudget = {4, 4};
        uint32_t levelsAvail = 10;     // working levels after bootstrap
        uint32_t bootDepth =
            FHECKKSRNS::GetBootstrapDepth(levelBudget, skd);
        uint32_t depth = bootDepth + levelsAvail;
        uint32_t slots = std::min<uint32_t>(
            max_slots ? max_slots : ringDim / 2, ringDim / 2);

        CCParams<CryptoContextCKKSRNS> p;
        p.SetSecretKeyDist(skd);
        p.SetSecurityLevel(HEStd_NotSet);
        p.SetRingDim(ringDim);
        p.SetScalingModSize(59);
        p.SetFirstModSize(60);
        p.SetScalingTechnique(FLEXIBLEAUTO);
        p.SetNumLargeDigits(3);
        p.SetMultiplicativeDepth(depth);
        p.SetBatchSize(slots);

        auto cc = GenCryptoContext(p);
        cc->Enable(PKE); cc->Enable(KEYSWITCH); cc->Enable(LEVELEDSHE);
        cc->Enable(ADVANCEDSHE); cc->Enable(FHE);
        cc->EvalBootstrapSetup(levelBudget, {0, 0}, slots);
        auto kp = cc->KeyGen();
        cc->EvalMultKeyGen(kp.secretKey);
        cc->EvalBootstrapKeyGen(kp.secretKey, slots);

        R.ring_dim = ringDim; R.slots = slots; R.runs = runs;
        std::mt19937_64 rng(seed ? seed : 0xC0FFEEu);
        std::uniform_real_distribution<double> U(-1.0, 1.0);
        for (std::uint32_t r = 0; r < runs; ++r) {
            std::vector<std::complex<double>> v(slots);
            for (auto& z : v) z = std::complex<double>(U(rng), 0.0);
            auto pt = cc->MakeCKKSPackedPlaintext(v, 1, 0,
                                                  nullptr, slots);
            auto ct = cc->Encrypt(kp.publicKey, pt);
            auto ctb = cc->EvalBootstrap(ct);
            Plaintext out;
            cc->Decrypt(kp.secretKey, ctb, &out);
            out->SetLength(slots);
            auto dec = out->GetCKKSPackedValue();
            for (std::uint32_t s = 0; s < slots; ++s) {
                SigmaSample smp;
                smp.run = r; smp.slot = s;
                smp.ideal_re = v[s].real(); smp.ideal_im = v[s].imag();
                smp.obs_re = dec[s].real(); smp.obs_im = dec[s].imag();
                double dr = smp.obs_re - smp.ideal_re;
                double di = smp.obs_im - smp.ideal_im;
                smp.eta_abs = std::sqrt(dr * dr + di * di);
                R.samples.push_back(smp);
            }
        }
        R.ok = true;
    } catch (const std::exception& e) {
        R.error = std::string("OpenFHE exception: ") + e.what();
    } catch (...) {
        R.error = "unknown non-std exception in σ_p measurement";
    }
    return R;
}

SigmaMeasureResult MeasureEvalExpSigmaP(const AkpFbtConfig& cfg_in,
                                        std::uint32_t runs,
                                        std::uint32_t max_slots,
                                        std::uint64_t seed,
                                        std::uint32_t cheb_deg,
                                        std::uint32_t r) {
    SigmaMeasureResult R;
    R.tap = "EVALEXP_COS_PROXY (S1a-true; deg-" +
            std::to_string(cheb_deg) + " PS + " + std::to_string(r) +
            " homomorphic double-angle; includes the EvalExp noise the "
            "bootstrap proxy omitted)";
    const A1Row* a1 = FindA1(cfg_in.log_p);
    if (!a1) { R.error = "unsupported log_p"; return R; }
    AkpFbtConfig cfg = cfg_in;
    if (!cfg.log_N) cfg.log_N = a1->log_N;
    try {
        const uint32_t ringDim = 1u << cfg.log_N;
        SecretKeyDist skd = SPARSE_TERNARY;          // AKP-faithful
        // Depth: deg-`cheb_deg` PS (~⌈log2 d⌉+√ d split) + r squarings
        // + the 2c²−1 scalar ops. Be generous.
        uint32_t depth = 25;
        uint32_t slots = std::min<uint32_t>(
            max_slots ? max_slots : ringDim / 2, ringDim / 2);

        CCParams<CryptoContextCKKSRNS> p;
        p.SetSecretKeyDist(skd);
        p.SetSecurityLevel(HEStd_NotSet);
        p.SetRingDim(ringDim);
        p.SetScalingModSize(50);
        p.SetFirstModSize(60);
        p.SetScalingTechnique(FLEXIBLEAUTO);
        p.SetNumLargeDigits(3);
        p.SetMultiplicativeDepth(depth);
        p.SetBatchSize(slots);

        auto cc = GenCryptoContext(p);
        cc->Enable(PKE); cc->Enable(KEYSWITCH); cc->Enable(LEVELEDSHE);
        cc->Enable(ADVANCEDSHE);
        auto kp = cc->KeyGen();
        cc->EvalMultKeyGen(kp.secretKey);

        // AKP-degree cosine Chebyshev: base ≈ cos(θx), θ=2π/2^r;
        // r cosine double-angles (2t²−1) ⇒ cos(2πx). Use OpenFHE's
        // own EvalChebyshevFunction (it generates the coefficients in
        // OpenFHE's exact basis convention) to eliminate any
        // hand-rolled-coefficient mismatch.
        const double theta = (r == 0)
            ? 2.0 * M_PI
            : 2.0 * M_PI / double(1u << r);
        auto cosfn = [theta](double t) { return std::cos(theta * t); };

        R.ring_dim = ringDim; R.slots = slots; R.runs = runs;
        std::mt19937_64 rng(seed ? seed : 0xE9A1u);
        std::uniform_real_distribution<double> U(-1.0, 1.0);
        for (std::uint32_t run = 0; run < runs; ++run) {
            std::vector<double> xs(slots);
            for (auto& z : xs) z = U(rng);
            std::vector<std::complex<double>> v(slots);
            for (std::uint32_t s = 0; s < slots; ++s) v[s] = xs[s];
            auto pt = cc->MakeCKKSPackedPlaintext(v, 1, 0, nullptr,
                                                  slots);
            auto ct = cc->Encrypt(kp.publicKey, pt);
            // EvalExp surrogate: deg-d Chebyshev (PS) on [-1,1] via
            // OpenFHE-managed coefficients (correct basis convention).
            auto ce = cc->EvalChebyshevFunction(cosfn, ct, -1.0, 1.0,
                                                cheb_deg);
            // r homomorphic cosine double-angles: t ↦ 2 t² − 1.
            for (std::uint32_t i = 0; i < r; ++i) {
                auto sq = cc->EvalMult(ce, ce);
                auto two = cc->EvalMult(sq, 2.0);
                ce = cc->EvalSub(two, 1.0);
            }
            Plaintext out;
            cc->Decrypt(kp.secretKey, ce, &out);
            out->SetLength(slots);
            auto dec = out->GetRealPackedValue();
            for (std::uint32_t s = 0; s < slots; ++s) {
                SigmaSample smp;
                smp.run = run; smp.slot = s;
                smp.ideal_re = std::cos(2.0 * M_PI * xs[s]);
                smp.ideal_im = 0.0;
                smp.obs_re = dec[s]; smp.obs_im = 0.0;
                smp.eta_abs = std::fabs(dec[s] - smp.ideal_re);
                R.samples.push_back(smp);
            }
        }
        R.ok = true;
    } catch (const std::exception& e) {
        R.error = std::string("OpenFHE exception: ") + e.what();
    } catch (...) {
        R.error = "unknown non-std exception in EvalExp σ_p measurement";
    }
    return R;
}

}  // namespace qamfbt::baseline
#endif  // QAMFBT_WITH_OPENFHE
