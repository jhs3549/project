// test_qam_multiring_slots_mvb_smoke.cpp — multi-ring SlotsMVB smoke.
//
// FDD one-iteration smoke for FDDMVBBackend::QAM_MULTIRING_CORE with
// multi-ring delta evaluation (k_rings > 1). PASS criterion (mirrors
// test_fdd_one_iter_qam_p1alt):
//   - AKP arm and QAM_MULTIRING_CORE arm BOTH n_mm == 0 (FDD update
//     recovers (x − d_exp)/p correctly slot by slot);
//   - (C2) p·Q = q·P invariant holds in both arms.
//
// Engineering smoke — small N, default depths. Reportable measurement
// is E2 / E3 driver responsibility.
//
//   ./test_qam_multiring_slots_mvb_smoke
//
// Exit 0 if both p∈{4,8} configurations PASS, 1 otherwise.

#include "fdd.h"
#include "fdd_mvb_backend.h"
#include "openfhe.h"
#include "schemelet/rlwe-mp.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <sys/resource.h>
#include <vector>

using namespace lbcrypto;
using namespace dumezy2025;

namespace {

struct UpdateResult {
    std::vector<int64_t> dec_after;
    double  backend_ms = 0, update_ms = 0;
    int     level_modp = -1;
    int     n_mm       = 0;
    bool    c2_ok      = true;
    std::string err;
};

// run_fdd_update — adapted verbatim from test_fdd_one_iter_qam_p1alt.cpp.
UpdateResult run_fdd_update(const GeneralFBTSetup& s,
                             std::vector<Poly> ctxtBFV_initial,
                             const Ciphertext<DCRTPoly>& ct_raw_live,
                             const FDDMVBBackendConfig& cfg,
                             FDDMVBBackend backend,
                             const std::vector<int64_t>& x,
                             const std::vector<int>& dexp) {
    UpdateResult U;
    auto cc = s.cc;
    try {
        SchemeletRLWEMP::ModSwitch(ctxtBFV_initial, s.Q, s.QBFVInit);
        BigInteger Q = s.Q;
        const double lhs = double(cfg.log_p_iter) +
                            std::log2(Q.ConvertToDouble());
        const double rhs = std::log2(s.Bigq.ConvertToDouble()) +
                            std::log2(s.PInput.ConvertToDouble());
        U.c2_ok = std::abs(lhs - rhs) < 1e-9;

        auto bo = EvalFDDMVBBackend(s, ct_raw_live, cfg, backend);
        U.backend_ms = bo.stats.mvb_backend_ms;
        U.level_modp = int(bo.ct_modp_raw->GetLevel());

        auto t_up = std::chrono::high_resolution_clock::now();
        const double pOrig = s.PInput.ConvertToDouble();
        const uint64_t postScaling =
            uint64_t(std::llround((pOrig / pOrig) *
                                    double(cfg.scaleTHI_iter)));
        ConstCiphertext<DCRTPoly> raw_mod_const = bo.ct_modp_raw;
        auto coeff_mod = cc->EvalHomDecoding(
            raw_mod_const, postScaling,
            /*levelToReduce=*/s.depthLeveledComputation);
        ConstCiphertext<DCRTPoly> coeff_const = coeff_mod;
        auto polys = SchemeletRLWEMP::convert(coeff_const, Q);
        ctxtBFV_initial[0] = ctxtBFV_initial[0] - polys[0];
        ctxtBFV_initial[1] = ctxtBFV_initial[1] - polys[1];
        BigInteger QNew(BigInteger(1) <<
            uint32_t(std::log2(Q.ConvertToDouble()) -
                       double(cfg.log_p_iter)));
        ctxtBFV_initial[0] = ctxtBFV_initial[0].MultiplyAndRound(QNew, Q);
        ctxtBFV_initial[0].SwitchModulus(QNew, 1, 0, 0);
        ctxtBFV_initial[1] = ctxtBFV_initial[1].MultiplyAndRound(QNew, Q);
        ctxtBFV_initial[1].SwitchModulus(QNew, 1, 0, 0);
        U.update_ms = std::chrono::duration<double, std::milli>(
            std::chrono::high_resolution_clock::now() - t_up).count();

        const uint32_t numRLWE = uint32_t(x.size());
        const BigInteger PInputNew =
            BigInteger(1) << (uint32_t(std::log2(pOrig)) -
                                cfg.log_p_iter);
        auto dec = SchemeletRLWEMP::DecryptCoeff(
            ctxtBFV_initial, QNew, PInputNew, s.kp.secretKey, s.ep,
            s.numSlotsCKKS, /*length=*/s.numSlots, s.bitReverse);
        U.dec_after.resize(numRLWE);
        const int64_t P_new = int64_t(PInputNew.ConvertToInt());
        for (uint32_t i = 0; i < numRLWE; ++i) {
            int64_t expected = (x[i] - int64_t(dexp[i])) /
                                int64_t(cfg.p_iter);
            int64_t diff = ((dec[i] - expected) % P_new + P_new) % P_new;
            U.dec_after[i] = dec[i];
            if (diff != 0) ++U.n_mm;
        }
    } catch (const std::exception& e) { U.err = e.what(); }
      catch (...) { U.err = "unknown"; }
    return U;
}

// Build k=2 multi-ring with equal partition: n = {p/2, p/2}.
// radii and phi chosen so cross-ring chord is comfortable for τ ≈ 0.1.
struct MR {
    uint32_t k;
    std::vector<double>   r;
    std::vector<uint32_t> n;
    std::vector<double>   phi;
};
MR BuildK2(uint32_t p, double r0, double r1) {
    MR mr;
    mr.k = 2;
    mr.r = { r0, r1 };
    const uint32_t n0 = p / 2;
    const uint32_t n1 = p - n0;
    mr.n   = { n0, n1 };
    mr.phi = { 0.0, M_PI / double(2u * std::max(n0, n1)) };
    return mr;
}

// Build k-ring multi-ring with equal partition n_i = p/k (or n_i + 1 for
// the remainder ring), linearly-spaced radii starting at r_base with gap
// dr, and evenly-staggered phi_i = i * pi / (k * max(n)).
//
// Defaults are tuned to mirror BuildK2 at k=2:
//   r_base = 1.0, dr = 0.2  (matches k=2 r0=1.0, r1=1.2)
//   phi staggering matches k=2 phi[1] = pi / (2 * max(n)).
MR BuildKn(uint32_t p, uint32_t k,
            double r_base = 1.0, double dr = 0.2) {
    MR mr;
    mr.k = k;
    mr.r.resize(k);
    mr.n.resize(k);
    mr.phi.resize(k);
    const uint32_t n_base = p / k;
    const uint32_t rem    = p - n_base * k;
    uint32_t n_max = 0;
    for (uint32_t i = 0; i < k; ++i) {
        mr.r[i] = r_base + double(i) * dr;
        mr.n[i] = n_base + (i < rem ? 1u : 0u);
        if (mr.n[i] > n_max) n_max = mr.n[i];
    }
    const double phi_base = M_PI / double(k * std::max<uint32_t>(n_max, 1u));
    for (uint32_t i = 0; i < k; ++i) mr.phi[i] = double(i) * phi_base;
    return mr;
}

// Peak resident-set size since process start, in MB.
double PeakRAMMB() {
    struct rusage ru{};
    if (getrusage(RUSAGE_SELF, &ru) != 0) return -1.0;
    return double(ru.ru_maxrss) / 1024.0;  // ru_maxrss is KB on Linux.
}

bool run_one(uint32_t log_P, uint32_t log_p, uint32_t log_N,
             uint32_t k_override = 2u) {
    const uint32_t p_iter   = 1u << log_p;
    const uint32_t scaleTHI = (log_p <= 1) ? 1u : (1u << (log_p - 1));
    const uint32_t log_q    = 35;
    // logQBFV must accommodate the BFV-side modulus chain at scale P.
    // 60 suffices through log_P=27; bump linearly with log_P past that.
    const uint32_t logQBFV  = (log_P <= 27) ? 60u : (60u + (log_P - 27u));
    const uint32_t n_d      = (log_P + log_p - 1) / log_p;
    const uint32_t cmt_depth =
        uint32_t(std::ceil(std::log2(std::max<double>(n_d, 1.0))));
    const uint32_t num_gid  = 1, d_extra = 16;
    const uint32_t depthLC  =
        1 + 3 * num_gid + cmt_depth + 1 + d_extra;

    std::printf("\n[multiring-smoke] log_P=%u log_p=%u p=%u k=%u "
                "(AKP vs QAM_MULTIRING_CORE)\n",
                log_P, log_p, p_iter, k_override);
    MR mr;
    if (k_override == 2u) {
        mr = BuildK2(p_iter, 1.0,
                      1.0 + 0.5 * (p_iter <= 4 ? 1.0 : 0.4));
    } else {
        mr = BuildKn(p_iter, k_override, /*r_base=*/1.0, /*dr=*/0.2);
    }
    std::printf("  Θ: k=%u  ", mr.k);
    for (uint32_t i = 0; i < mr.k; ++i)
        std::printf("ring%u(n=%u, r=%.3f, phi=%.3f) ",
                    i, mr.n[i], mr.r[i], mr.phi[i]);
    std::printf("\n");
    bool pass = false;
    try {
        GeneralFBTSetup s = make_general_fbt_setup(
            log_P, log_p, log_q, log_N, logQBFV,
            depthLC, 0, 0, false);
        const uint32_t numRLWE = s.numSlots;
        const BigInteger PIn = s.PInput;
        const uint64_t P = PIn.ConvertToDouble();
        std::mt19937_64 rng(0xC0FFEEFEEDull ^ p_iter);
        std::uniform_int_distribution<int64_t> dx(0, int64_t(P) - 1);
        std::vector<int64_t> x(numRLWE);
        for (auto& v : x) v = dx(rng);
        auto ctxtBFV_seed = SchemeletRLWEMP::EncryptCoeff(
            x, s.QBFVInit, PIn, s.kp.secretKey, s.ep, s.bitReverse);

        std::vector<Poly> ctxtBFV_for_lift = ctxtBFV_seed;
        SchemeletRLWEMP::ModSwitch(ctxtBFV_for_lift, s.Q, s.QBFVInit);
        auto encDig = ctxtBFV_for_lift;
        encDig[0].SwitchModulus(s.Bigq, 1, 0, 0);
        encDig[1].SwitchModulus(s.Bigq, 1, 0, 0);
        if (s.Q < s.Bigq) {
            BigInteger ratio = s.Bigq / s.Q;
            encDig[0] = encDig[0] * ratio;
            encDig[1] = encDig[1] * ratio;
        }
        auto ct_raw_live = SchemeletRLWEMP::convert(
            *s.cc, encDig, s.kp.publicKey, s.Bigq, s.numSlotsCKKS,
            s.depth);

        std::vector<int> dexp(numRLWE);
        for (uint32_t i = 0; i < numRLWE; ++i)
            dexp[i] = int(((x[i] % int64_t(p_iter)) +
                            int64_t(p_iter)) % int64_t(p_iter));

        FDDMVBBackendConfig bcfg;
        bcfg.p_iter         = p_iter;
        bcfg.log_p_iter     = log_p;
        bcfg.scaleTHI_iter  = scaleTHI;
        bcfg.order          = uint32_t(s.order);
        bcfg.ep_modulus     = s.ep->GetModulus();
        bcfg.qam_phi0       = 0.4;
        bcfg.qam_lut_scale  = 16384.0;
        bcfg.qam_fixedmanual_bridge = true;
        bcfg.akp_lut_set    = s.coeffs_lut_by_log_p.at(log_p);
        // Multi-ring constellation pass-through.
        bcfg.qam_k_rings     = mr.k;
        bcfg.qam_rings_radii = mr.r;
        bcfg.qam_rings_n     = mr.n;
        bcfg.qam_rings_phi   = mr.phi;

        const double ramRSS_before = PeakRAMMB();
        auto Uakp = run_fdd_update(s, ctxtBFV_seed, ct_raw_live, bcfg,
                                     FDDMVBBackend::AKP, x, dexp);
        const double ramRSS_after_akp = PeakRAMMB();
        auto Umr  = run_fdd_update(s, ctxtBFV_seed, ct_raw_live, bcfg,
                                     FDDMVBBackend::QAM_MULTIRING_CORE,
                                     x, dexp);
        const double ramRSS_after_mr  = PeakRAMMB();

        const bool akp_ok = Uakp.err.empty() && Uakp.n_mm == 0 && Uakp.c2_ok;
        const bool mr_ok  = Umr.err.empty()  && Umr.n_mm  == 0 && Umr.c2_ok;
        pass = akp_ok && mr_ok;

        std::printf("  AKP             n_mm=%d/%u  C2=%s  backend=%.0fms  "
                    "update=%.0fms  lvl=%d  %s\n",
                    Uakp.n_mm, numRLWE, Uakp.c2_ok ? "OK" : "BAD",
                    Uakp.backend_ms, Uakp.update_ms, Uakp.level_modp,
                    akp_ok ? "[PASS]" : "[FAIL]");
        if (!Uakp.err.empty())
            std::printf("    AKP ERROR: %s\n", Uakp.err.c_str());
        std::printf("  MULTIRING_CORE  n_mm=%d/%u  C2=%s  backend=%.0fms  "
                    "update=%.0fms  lvl=%d  %s\n",
                    Umr.n_mm, numRLWE, Umr.c2_ok ? "OK" : "BAD",
                    Umr.backend_ms, Umr.update_ms, Umr.level_modp,
                    mr_ok ? "[PASS]" : "[FAIL]");
        if (!Umr.err.empty())
            std::printf("    MR ERROR: %s\n", Umr.err.c_str());
        std::printf("  peakRAM_pre=%.2fMB  peakRAM_after_AKP=%.2fMB  "
                    "peakRAM_after_MR=%.2fMB  (RSS monotonic, max-since-start)\n",
                    ramRSS_before, ramRSS_after_akp, ramRSS_after_mr);
    } catch (const std::exception& e) {
        std::printf("  SETUP ERROR: %s  [FAIL]\n", e.what());
    } catch (...) {
        std::printf("  SETUP ERROR: unknown  [FAIL]\n");
    }
    return pass;
}

}  // namespace

int main(int argc, char** argv) {
    std::printf("=== multi-ring SlotsMVB smoke "
                "(QAM_MULTIRING_CORE) ===\n");

    // Default: small-digit smokes (correctness).
    // CLI override: pass `--wider` to run wider-digit sweep
    //   log_p ∈ {2, 3, 4, 5} (p ∈ {4, 8, 16, 32}) — checks the AKP
    //   14-bit-wall approach and the regime where multi-ring's
    //   wider-digit advantage is *expected* to manifest (paper §6.4).
    bool wider = false;
    bool extend = false;
    bool extend2 = false;
    bool kablate = false;
    bool kablate2 = false;
    bool kablate_b10 = false;
    bool bigcomp = false;
    bool rampeek = false;
    for (int i = 1; i < argc; ++i) {
        const std::string a(argv[i]);
        if      (a == "--wider")        wider       = true;
        else if (a == "--extend")       extend      = true;
        else if (a == "--extend2")      extend2     = true;
        else if (a == "--kablate")      kablate     = true;
        else if (a == "--kablate2")     kablate2    = true;
        else if (a == "--kablate-b10")  kablate_b10 = true;
        else if (a == "--bigcomp")      bigcomp     = true;
        else if (a == "--rampeek")      rampeek     = true;
    }

    int fails = 0;
    if (kablate) {
        // k-ablation at b=7 (the measured crossover bit), log_N=16
        // reportable iso-security. Tests the hypothesis that larger k
        // reduces wall-clock time via per-ring degree contraction
        // (Area Law: n_i ≈ p/k → poly cost shrinks as √(p/k) per ring,
        // but k rings need radial gates and a shared T-ladder).
        std::printf("  [kablate mode — b=7, k∈{4,8} at reportable log_N=16]\n");
        if (!run_one(/*log_P=*/21, /*log_p=*/7, /*log_N=*/16, /*k=*/4)) ++fails;
        if (!run_one(/*log_P=*/21, /*log_p=*/7, /*log_N=*/16, /*k=*/8)) ++fails;
    } else if (kablate2) {
        // k-ablation at b=8 — the row where k=2 hit B*_op for this Θ.
        // Tests both wall-clock reduction AND correctness recovery
        // via larger k (Area Law: radial gap widens, allowing more
        // angular crowding without margin loss).
        std::printf("  [kablate2 mode — b=8, k∈{4,8} at reportable log_N=16]\n");
        if (!run_one(/*log_P=*/24, /*log_p=*/8, /*log_N=*/16, /*k=*/4)) ++fails;
        if (!run_one(/*log_P=*/24, /*log_p=*/8, /*log_N=*/16, /*k=*/8)) ++fails;
    } else if (rampeek) {
        // Single quick row at b=5 to isolate per-arm peakRAM:
        // run_one always executes AKP first, then MR. Because ru_maxrss
        // is monotonically non-decreasing, peakRAM_after_AKP is the AKP
        // arm's working-set peak in isolation, and peakRAM_after_MR is
        // the max over both arms. The MR-arm's incremental memory is
        // (peakRAM_after_MR - peakRAM_after_AKP), provided MR's footprint
        // exceeds AKP's; otherwise peakRAM_after_MR == peakRAM_after_AKP.
        std::printf("  [rampeek mode — fast b=5 anchor, k=2, AKP-vs-QAM RAM]\n");
        if (!run_one(/*log_P=*/15, /*log_p=*/5, /*log_N=*/16, /*k=*/2)) ++fails;
    } else if (bigcomp) {
        // n_d=4 anchor at b=8: log_P=27 / log_p=8 / k∈{2,8}. We use
        // log_P=27 (the largest log_P that the current CKKS scaling
        // chain admits at b=8 with our \texttt{qam\_lut\_scale}=16384;
        // log_P≥28 hits a MakeAuxPlaintext scaling-factor floor in
        // OpenFHE 1.4.0 at depthLC=23). Run both k=2 (matched-to-AKP
        // baseline) and k=8 (wall-clock-best from --kablate) so the
        // resulting triplet [CMT×AKP] / [CMT×QAM_{k=2}] / [CMT×QAM_{k=8}]
        // gives the headline n_d=4 comparison.
        std::printf("  [bigcomp mode — n_d=4 anchor, b=8, log_P=25, k=2 then k=8]\n");
        if (!run_one(/*log_P=*/25, /*log_p=*/8, /*log_N=*/16, /*k=*/2)) ++fails;
        if (!run_one(/*log_P=*/25, /*log_p=*/8, /*log_N=*/16, /*k=*/8)) ++fails;
    } else if (kablate_b10) {
        // Push past the measurable range: b=10 (log_P=30) with the
        // best-k from the b=8 kablate. The [CMT × QAM] vs [CMT × AKP]
        // headline comparison at iso-security N=2^16, λ_est=158.26.
        std::printf("  [kablate-b10 mode — b=10, k=8 at reportable log_N=16]\n");
        if (!run_one(/*log_P=*/30, /*log_p=*/10, /*log_N=*/16, /*k=*/8)) ++fails;
    } else if (extend2) {
        std::printf("  [extend2 mode — log_p ∈ {8, 9}, post-crossover trend]\n");
        // Push past the measured crossover at log_p=7 to characterize
        // how the multi-ring advantage scales. Each row at log_N=16
        // takes O(10–30 min) walltime — these are the strongest paper
        // claims we can measure on this hardware.
        if (!run_one(/*log_P=*/24, /*log_p=*/8, /*log_N=*/16)) ++fails;
        if (!run_one(/*log_P=*/27, /*log_p=*/9, /*log_N=*/16)) ++fails;
    } else if (extend) {
        std::printf("  [extend mode — log_p ∈ {6, 7}, reportable log_N=16]\n");
        // Push past log_p=5 to validate the multi-ring/AKP crossover
        // trend. log_N=16 provides enough modulus-chain headroom for
        // exact-decode and reportable iso-security (λ ≥ 128 at HW192).
        if (!run_one(/*log_P=*/18, /*log_p=*/6, /*log_N=*/16)) ++fails;
        if (!run_one(/*log_P=*/21, /*log_p=*/7, /*log_N=*/16)) ++fails;
    } else if (wider) {
        std::printf("  [wider-digit mode — reportable log_N=16 (λ ≥ 128)]\n");
        // Use log_N=16 so every row meets the iso-security threshold
        // under the lattice-estimator security check.
        if (!run_one(/*log_P=*/8,  /*log_p=*/2, /*log_N=*/16)) ++fails;
        if (!run_one(/*log_P=*/9,  /*log_p=*/3, /*log_N=*/16)) ++fails;
        if (!run_one(/*log_P=*/12, /*log_p=*/4, /*log_N=*/16)) ++fails;
        if (!run_one(/*log_P=*/15, /*log_p=*/5, /*log_N=*/16)) ++fails;
    } else {
        if (!run_one(/*log_P=*/8, /*log_p=*/2, /*log_N=*/14)) ++fails;
        if (!run_one(/*log_P=*/9, /*log_p=*/3, /*log_N=*/14)) ++fails;
    }

    std::printf("\nRESULT=%s (%d failed)\n",
        (fails == 0) ? "PASS" : "FAIL", fails);
    return (fails == 0) ? 0 : 1;
}
