// E1 — standalone QAM-FBT EvalLUT.
//
// Contains both the host reference and the self-contained homomorphic
// implementation used by the standalone E1 experiments.

#ifdef QAMFBT_WITH_OPENFHE

#include "qam_standalone_fbt.h"

#include "../constellation.h"
#include "../radial_cardinal_gate.h"
#include "../angular_selector.h"
#include "../angular_bkss.h"         // ChebSplit, ChebSplitOf
#include "../prewindow.h"
#include "../qam_output_decode.h"
#include "../qam_lifting.h"          // QamNode, IntegerToQamNode, etc.

#include "openfhe.h"

#include <sys/resource.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <random>
#include <stdexcept>

namespace qamfbt::v5 {

namespace {

// Build the QAM constellation Θ = {θ_0, ..., θ_{p-1}} ⊂ ℂ with k rings.
// Each angle θ_i lives on one of k rings of unit-spaced radii r_1, ..., r_k.
// p_within = p / k is the number of nodes per ring (must divide).
// θ_{i*p_within + j} = r_i * exp(2π j / p_within).
struct Constellation {
    std::vector<std::complex<double>> theta;
    std::vector<double> r;             // ring radii
    int p_within;
};

Constellation BuildConstellation(int k, int p) {
    Constellation c;
    if (k <= 0 || p <= 0 || p % k != 0) {
        throw std::invalid_argument("BuildConstellation: require k|p");
    }
    c.p_within = p / k;
    c.theta.resize(p);
    c.r.resize(k);
    // Simple ring radii: r_i = 1 + i (so ring 0 is r=1, ring 1 is r=2, ...).
    // Distance-first: ensures min separation > 0 between rings.
    for (int i = 0; i < k; ++i) c.r[i] = 1.0 + double(i);
    for (int i = 0; i < k; ++i) {
        for (int j = 0; j < c.p_within; ++j) {
            const double angle = 2.0 * M_PI * double(j) / double(c.p_within);
            c.theta[i * c.p_within + j] =
                std::polar(c.r[i], angle);
        }
    }
    return c;
}

// Radial cardinal gate: G_i(|z|^2) = 1 iff |z|^2 == r_i^2 (within tolerance).
// Plain implementation as smooth bump centered at r_i^2 with width tau.
double RadialGate(double z_mag_sq, double r_i, double tau) {
    const double r2 = r_i * r_i;
    const double d = (z_mag_sq - r2) / (tau * tau);
    return std::exp(-d * d);   // gaussian bump approximation
}

// Angular selector: A_i(c, s) selects the within-ring index from cos/sin coords.
// Plain: argmax of exp(j * 2π·m/p_within) projection.
int AngularSelect(double c, double s, int p_within) {
    // Decode angle = atan2(s, c) and round to nearest j.
    double theta = std::atan2(s, c);
    if (theta < 0) theta += 2.0 * M_PI;
    double j_f = theta * double(p_within) / (2.0 * M_PI);
    int j = int(std::round(j_f)) % p_within;
    if (j < 0) j += p_within;
    return j;
}

}  // namespace

QAMStandaloneHostResult EvalQAMStandalone_Host(
    const QAMStandaloneConfig& cfg,
    const std::vector<double>& random_lut) {
    QAMStandaloneHostResult R;
    if (cfg.p % cfg.k != 0) {
        R.mismatch = -1;
        return R;
    }
    if (int(random_lut.size()) != cfg.p) {
        throw std::invalid_argument(
            "EvalQAMStandalone_Host: random_lut size must equal p");
    }

    Constellation Theta = BuildConstellation(cfg.k, cfg.p);
    const int p = cfg.p;
    const int k = cfg.k;
    const int p_within = Theta.p_within;
    const double tau = 0.1;   // bump width (small relative to ring spacing 1.0)

    // For each input m ∈ [0, p), build z_m = Theta[m] and evaluate:
    //   sum_i G_i(|z|^2) * A_i(c, s) selecting j ∈ [0, p_within)
    //   ring_idx_decoded = argmax_i G_i  (effective ring)
    //   within_idx_decoded = AngularSelect(c, s, p_within)
    //   decoded_m = ring_idx * p_within + within_idx
    //   output[m] = random_lut[decoded_m]
    R.decoded.resize(p);
    int mismatch = 0;
    double max_abs_err = 0.0;
    for (int m = 0; m < p; ++m) {
        const auto z = Theta.theta[m];
        const double z_mag_sq = std::norm(z);
        const double cv = z.real();
        const double sv = z.imag() / std::max(1e-12, std::abs(z) / 1.0);
        // Decode within-ring index from atan2 (radius-invariant).
        const int j = AngularSelect(z.real(), z.imag(), p_within);
        // Decode ring index from |z|.
        int ring_idx = 0;
        double best_gate = -1.0;
        for (int i = 0; i < k; ++i) {
            const double g = RadialGate(z_mag_sq, Theta.r[i], tau);
            if (g > best_gate) { best_gate = g; ring_idx = i; }
        }
        const int decoded_m = ring_idx * p_within + j;
        const double out = random_lut[decoded_m];
        R.decoded[m] = out;
        // Expected: lut[m] (the original input m through the LUT)
        const double expected = random_lut[m];
        const double err = std::abs(out - expected);
        if (decoded_m != m || err > 1e-9) ++mismatch;
        max_abs_err = std::max(max_abs_err, err);
        (void)cv; (void)sv;
    }
    R.mismatch = mismatch;
    R.max_abs_err = max_abs_err;
    return R;
}

// ────────────────────────────────────────────────────────────────────────
// Self-contained homomorphic standalone QAM-FBT.
//
// Pipeline:
//   GenerateCertified(cfg.tau, …) → Θ (truncated to first cfg.k rings)
//   → random LUT (length M = Σ_i n_i, codomain [0, cfg.p))
//   → plaintext pre-lift each m ∈ [0, M) to (zre[m], zim[m]) = Theta_m
//   → CKKS context + keys (logN = cfg.logN, multDepth = cfg.multDepth)
//   → encrypt (zre, zim)
//   → ct_abs2 = zre² + zim²
//   → for each ring i:
//       Hi = EvalChebyshevFunction(prewindow H_i)        on ct_abs2
//       cw = Hi · (zre/r_i),  sw = Hi · (zim/r_i)
//       Chebyshev power ladder T_κ(cw)
//       PT = Σ_κ t_coeffs[κ] · T_κ
//       PU = Σ_κ pu_in_T[κ] · T_κ
//       Ai = PT − sw · PU                                  (BKSS24 split)
//       Gi = EvalChebyshevFunction(HermiteCardinal G_i)   on ct_abs2
//       ctF += Gi · Ai
//   → Decrypt(ctF) → decode each slot → compare to LUT[m]
//
// LUT-specific rotation count is 0 by construction: the entire pipeline uses only slot-wise EvalMult /
// EvalAdd / EvalChebyshevFunction. No EvalRotate is invoked.
//
// `random_lut` (optional): if empty, generated internally from cfg.seed.
QAMStandaloneResult EvalQAMStandaloneHom(
    const QAMStandaloneConfig& cfg,
    const std::vector<int>& random_lut) {
    using namespace lbcrypto;
    using namespace qamfbt::core;
    using cdbl = std::complex<double>;

    QAMStandaloneResult R;
    R.status = "E1-C-STARTED";

    if (cfg.k <= 0 || cfg.p <= 0) {
        R.status = "E1-C-FAIL-INVALID-K-OR-P";
        R.notes  = "cfg.k and cfg.p must be positive";
        return R;
    }
    if (cfg.k > cfg.max_k) {
        R.status = "E1-C-FAIL-K-EXCEEDS-MAX_K";
        return R;
    }

    // ── (1) Generate the certified multi-ring constellation. ─────────────
    ConstellationParams cp;
    cp.tau       = cfg.tau;
    cp.r_min     = cfg.r_min;
    cp.r_bd      = cfg.r_bd;
    cp.eta_ang   = cfg.eta_ang;
    cp.eta_rad   = cfg.eta_rad;
    cp.half_step = cfg.half_step;

    // Alias to disambiguate from the anonymous-namespace `Constellation`
    // used by the host-equivalence routine above. Within EvalQAMStandaloneHom
    // we always mean qamfbt::core::Constellation (the lib geometry type).
    using QC = qamfbt::core::Constellation;

    QC full = GenerateCertified(
        cp, std::uint32_t(cfg.max_k), 1.10, nullptr, nullptr);
    if (int(full.k) < cfg.k) {
        R.status = "E1-C-FAIL-CONSTELLATION-K-TOO-SMALL";
        R.notes  = "GenerateCertified emitted fewer than cfg.k rings; "
                   "increase cfg.r_bd or relax cfg.tau.";
        return R;
    }
    // Truncate to the first cfg.k rings.
    QC c;
    c.k = std::uint32_t(cfg.k);
    c.r.assign(full.r.begin(), full.r.begin() + cfg.k);
    c.n.assign(full.n.begin(), full.n.begin() + cfg.k);
    c.phi.assign(cfg.k, 0.0);
    for (std::uint32_t i = 1; i < c.k; ++i) {
        c.phi[i] = c.phi[i - 1] + M_PI / double(c.n[i]);
    }
    c.M = 0;
    for (auto v : c.n) c.M += v;
    const std::uint64_t M = c.M;
    R.notes = "k=" + std::to_string(cfg.k) +
              " M=" + std::to_string(M) +
              " tau=" + std::to_string(cfg.tau);

    // ── (2) Random LUT (length M, codomain [0, p)). ──────────────────────
    std::vector<int> LUT;
    if (random_lut.empty()) {
        LUT = MakeRandomLUT(std::uint32_t(M), std::uint32_t(cfg.p),
                            std::uint64_t(cfg.seed));
    } else {
        if (random_lut.size() != M) {
            R.status = "E1-C-FAIL-LUT-SIZE-MISMATCH";
            R.notes += " (LUT size=" + std::to_string(random_lut.size())
                     + " vs M=" + std::to_string(M) + ")";
            return R;
        }
        LUT = random_lut;
    }

    // ── (3) Plaintext pre-lift each m ∈ [0, M) to (zre[m], zim[m]). ──────
    std::vector<QamNode> nd(M);
    for (std::uint64_t m = 0; m < M; ++m) {
        nd[m] = IntegerToQamNode(std::uint32_t(m), c);
    }
    std::uint32_t slots = 1;
    while (slots < M) slots <<= 1;
    std::vector<cdbl> zre(slots, cdbl(0.0, 0.0)),
                      zim(slots, cdbl(0.0, 0.0));
    for (std::uint64_t m = 0; m < M; ++m) {
        zre[m] = cdbl(nd[m].zre, 0.0);
        zim[m] = cdbl(nd[m].zim, 0.0);
    }

    // ── (4) Per-ring real-two-channel angular coefficients (β_κ). ────────
    std::vector<Real2AngularCoeffs> co(c.k);
    std::uint32_t degAmax = 0;
    for (std::uint32_t i = 0; i < c.k; ++i) {
        std::vector<cdbl> tg(c.n[i]);
        for (std::uint32_t t = 0; t < c.n[i]; ++t) {
            tg[t] = cdbl(double(LUT[QamNodeToInteger(i, t, c)]), 0.0);
        }
        AngularSelector A(c.r[i], c.n[i], c.phi[i], tg);
        co[i]   = BuildReal2AngularCoeffs(A.beta());
        degAmax = std::max(degAmax, c.n[i] - 1);
    }

    // ── (5) Per-ring prewindow H_i + Hermite cardinal G_i. ───────────────
    std::vector<BoundingPreWindow> Hwin;
    std::vector<RadialCardinalGate> G;
    for (std::uint32_t i = 0; i < c.k; ++i) {
        Hwin.emplace_back(c.r, i, 0.05);
        G.push_back(MakeRadialCardinalGate(
            c.r, int(i), RadialGateMode::HermiteCardinal));
    }
    const std::uint32_t dH   = std::max<std::uint32_t>(c.k - 1, 5);
    const std::uint32_t gdeg = std::uint32_t(G[0].degree);
    const double xmx  = c.r.back() * c.r.back();
    const double xlo  = 0.0,           xhi  = xmx * 1.10;
    const double gxlo = c.r.front() * c.r.front(),
                 gxhi = xmx;

    // ── (6) CKKS context + keys (self-contained). ────────────────────────
    CCParams<CryptoContextCKKSRNS> pr;
    pr.SetSecretKeyDist(SPARSE_TERNARY);
    pr.SetSecurityLevel(HEStd_NotSet);
    pr.SetRingDim(1u << cfg.logN);
    pr.SetScalingModSize(cfg.scaleModSize);
    pr.SetFirstModSize(cfg.firstModSize);
    pr.SetScalingTechnique(FLEXIBLEAUTO);
    pr.SetNumLargeDigits(3);
    pr.SetMultiplicativeDepth(cfg.multDepth);
    pr.SetBatchSize(slots);
    auto cc = GenCryptoContext(pr);
    cc->Enable(PKE);
    cc->Enable(KEYSWITCH);
    cc->Enable(LEVELEDSHE);
    cc->Enable(ADVANCEDSHE);
    auto kp = cc->KeyGen();
    cc->EvalMultKeyGen(kp.secretKey);

    auto ctre = cc->Encrypt(kp.publicKey,
        cc->MakeCKKSPackedPlaintext(zre, 1, 0, nullptr, slots));
    auto ctim = cc->Encrypt(kp.publicKey,
        cc->MakeCKKSPackedPlaintext(zim, 1, 0, nullptr, slots));

    // Structural counts (all per-slot CKKS slot-wise ops; no rotations).
    int ct_ct_mul = 0, ct_pt_mul = 0, conj = 0;
    int rot_lut   = 0;  // Stays 0: ring-split uses no EvalRotate.
    int evalCheb  = 0;
    long long evalChebDegSum = 0;

    // ── (7) ct_abs2 = ctre² + ctim². ─────────────────────────────────────
    auto t0 = std::chrono::high_resolution_clock::now();
    std::string err;
    Ciphertext<DCRTPoly> ctF;
    std::vector<double> raw;
    try {
        auto cc2_sq = cc->EvalMult(ctre, ctre); ++ct_ct_mul;
        auto si2_sq = cc->EvalMult(ctim, ctim); ++ct_ct_mul;
        auto ctabs2 = cc->EvalAdd(cc2_sq, si2_sq);

        // ── (8) Ring-split pipeline F = Σ_i G_i · A_i. ───────────────────
        for (std::uint32_t i = 0; i < c.k; ++i) {
            const double inv = 1.0 / c.r[i];

            // Hi: prewindow on |z|²
            auto hf = [&, i](double x) { return Hwin[i].Eval(x); };
            auto Hi = cc->EvalChebyshevFunction(hf, ctabs2, xlo, xhi, dH);
            ++evalCheb; evalChebDegSum += dH;

            // (cre, sre) = (Re(z), Im(z)) / r_i
            auto cre = cc->EvalMult(ctre, inv); ++ct_pt_mul;
            auto sre = cc->EvalMult(ctim, inv); ++ct_pt_mul;
            auto cw  = cc->EvalMult(Hi, cre);   ++ct_ct_mul;
            auto sw  = cc->EvalMult(Hi, sre);   ++ct_ct_mul;

            // Chebyshev power ladder T_κ(cw).
            const std::size_t Kt = co[i].t_coeffs.size();
            const std::size_t Ku = co[i].pu_in_T.size();
            const std::uint32_t d_top =
                std::uint32_t(std::max(Kt, Ku))
                  - (std::max(Kt, Ku) ? 1 : 0);
            std::vector<Ciphertext<DCRTPoly>> T(std::size_t(d_top) + 1);
            if (d_top >= 1) T[1] = cw;
            for (std::uint32_t kk = 2; kk <= d_top; ++kk) {
                ChebSplit s = ChebSplitOf(kk);
                auto prod = cc->EvalMult(T[s.p], T[s.q]); ++ct_ct_mul;
                auto two  = cc->EvalMult(prod, 2.0);      ++ct_pt_mul;
                T[kk] = (s.d == 0) ? cc->EvalSub(two, 1.0)
                                   : cc->EvalSub(two, cw);
            }

            // PT, PU linear combinations.
            auto lincomb = [&](const std::vector<double>& cf)
                              -> Ciphertext<DCRTPoly> {
                Ciphertext<DCRTPoly> acc;
                bool sd = false;
                for (std::size_t kk = 1; kk < cf.size(); ++kk) {
                    if (kk > d_top) break;
                    auto tm = cc->EvalMult(T[kk], cf[kk]); ++ct_pt_mul;
                    acc = sd ? cc->EvalAdd(acc, tm) : tm;
                    sd  = true;
                }
                if (!sd) {
                    acc = cc->EvalMult(cw, 0.0); ++ct_pt_mul;
                }
                if (!cf.empty()) acc = cc->EvalAdd(acc, cf[0]);
                return acc;
            };
            auto PT = lincomb(co[i].t_coeffs);
            auto PU = lincomb(co[i].pu_in_T);
            auto sU = cc->EvalMult(sw, PU); ++ct_ct_mul;
            auto Ai = cc->EvalSub(PT, sU);

            // Gi: Hermite cardinal radial gate on |z|².
            RadialCardinalGate gi = G[i];
            auto gf = [gi](double x) {
                return EvalRadialCardinalPlain(x, gi);
            };
            auto Gi = cc->EvalChebyshevFunction(
                gf, ctabs2, gxlo, gxhi, gdeg);
            ++evalCheb; evalChebDegSum += gdeg;

            auto term = cc->EvalMult(Gi, Ai); ++ct_ct_mul;
            ctF = (i == 0) ? term : cc->EvalAdd(ctF, term);
        }

        // ── (9) Decrypt and decode. ──────────────────────────────────────
        Plaintext o;
        cc->Decrypt(kp.secretKey, ctF, &o);
        o->SetLength(slots);
        raw = o->GetRealPackedValue();
    } catch (const std::exception& e) {
        err = e.what();
    } catch (...) {
        err = "unknown";
    }

    R.latency_ms = std::chrono::duration<double, std::milli>(
        std::chrono::high_resolution_clock::now() - t0).count();

    if (!err.empty()) {
        R.status = "E1-C-FAIL-EXCEPTION";
        R.notes += "  exception=" + err;
        return R;
    }

    DecodeStats sd2 = DecodeBatch(raw, LUT);

    // Fill in result.
    R.final_mismatch          = int(sd2.mismatch_count);
    R.max_abs_err             = sd2.max_abs_err;
    R.ct_ct_mul               = ct_ct_mul;
    R.ct_pt_mul               = ct_pt_mul;
    R.conjugations            = conj;
    R.rotations_total         = rot_lut;
    R.lut_specific_rotations  = rot_lut;
    R.degree_max              = int(degAmax);
    R.multiplicative_depth    = cfg.multDepth;
    // M is populated for caller convenience.
    R.notes += " mm=" + std::to_string(sd2.mismatch_count)
             + " max_err=" + std::to_string(sd2.max_abs_err);

    // RAM (best effort: process peak).
    struct rusage ru;
    getrusage(RUSAGE_SELF, &ru);
    R.peak_ram_gb = double(ru.ru_maxrss) / 1048576.0;

    R.status = (sd2.mismatch_count == 0 && sd2.max_abs_err < 1e-2)
                 ? "E1-C-PASS"
                 : "E1-C-FAIL-DECODE";
    return R;
}

// Compatibility signature: delegates to EvalQAMStandaloneHom. cc/ct_in are
// ignored: the new path is self-contained (generates its own CKKS context
// and keys). `random_lut` here is double-valued for ABI compatibility;
// values are truncated to int before being passed in.
QAMStandaloneResult EvalQAMStandalone(
    lbcrypto::CryptoContext<lbcrypto::DCRTPoly> cc,
    const lbcrypto::Ciphertext<lbcrypto::DCRTPoly>& ct_in,
    const QAMStandaloneConfig& cfg,
    const std::vector<double>& random_lut) {
    (void)cc; (void)ct_in;
    std::vector<int> lut_i;
    lut_i.reserve(random_lut.size());
    for (double v : random_lut) lut_i.push_back(int(std::llround(v)));
    return EvalQAMStandaloneHom(cfg, lut_i);
}

}  // namespace qamfbt::v5

#endif  // QAMFBT_WITH_OPENFHE
