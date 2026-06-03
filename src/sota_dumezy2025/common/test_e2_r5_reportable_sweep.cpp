// test_e2_r5_reportable_sweep.cpp — composed E2 reportable sweep.
//
// Reportable p=4 (log_p=2) flagship sweep at N=2^16 (configurable
// via log_N arg) on cmt_fbt_reference. AKP vs QAM_PURE_P1ALT only
// Correctness first (mm=0); timing rows are reported only after the
// corresponding paper security check.

#include "cmt_fbt_reference.h"
#include "fdd.h"
#include "fdd_mvb_backend.h"
#include "op_counter.h"

#include "openfhe.h"
#include "schemelet/rlwe-mp.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <random>
#include <string>
#include <vector>

#include <sys/resource.h>

// Peak RSS instrumentation. Linux ru_maxrss is in KB; print KB
// at named checkpoints so RAM can be attributed per-backend.
static long Peak_RSS_KB() {
    struct rusage usage;
    getrusage(RUSAGE_SELF, &usage);
    return usage.ru_maxrss;
}
static void Log_Peak_RSS(const char* tag) {
    std::fprintf(stderr, "  [PEAK_RSS][%s] %ld KB (%.2f GB)\n",
                 tag, Peak_RSS_KB(), Peak_RSS_KB() / (1024.0 * 1024.0));
    std::fflush(stderr);
}

using namespace lbcrypto;
using namespace dumezy2025;

namespace {

struct ArmResult {
    const char* label = "?";
    bool   pure_qam = false;
    int    final_mm = 0;
    double final_err = 0;
    bool   c2_ok = true;
    double total_ms = 0;
    double fdd_ms = 0;
    double cmt_ms = 0;
    uint32_t n_d = 0;
    std::string err;
};

ArmResult run_arm(GeneralFBTSetup& s, std::vector<Poly> seed,
                  const std::vector<int64_t>& x,
                  const std::vector<double>& lut,
                  FDDMVBBackend backend) {
    ArmResult R;
    R.label = (backend == FDDMVBBackend::AKP) ? "AKP" : "QAM_PURE_P1ALT";
    R.pure_qam = (backend == FDDMVBBackend::QAM_PURE_P1ALT);
    auto cc = s.cc;
    const uint32_t slots = s.numSlotsCKKS;
    const uint32_t numRLWE = s.numSlots;
    try {
        CMTFBTReferenceConfig cfg;
        cfg.backend = backend;
        cfg.qam_phi0 = 0.4;
        cfg.qam_lut_scale = 16384.0;
        cfg.qam_fixedmanual_bridge = true;
        cfg.apply_g_id_cleaning = true;
        auto ref = EvalCMTFBTReference(s, seed, lut, cfg);
        R.total_ms = ref.stats.total_ms;
        R.fdd_ms   = ref.stats.total_fdd_ms;
        R.cmt_ms   = ref.stats.total_cmt_ms;
        R.n_d      = ref.stats.n_d;
        for (const auto& tr : ref.stats.iter_trace)
            if (!tr.pQ_eq_qP) { R.c2_ok = false; break; }
        Plaintext o;
        cc->Decrypt(s.kp.secretKey, ref.ct_result, &o);
        o->SetLength(slots);
        auto v = o->GetRealPackedValue();
        for (uint32_t i = 0; i < slots; ++i) {
            double exp = lut[x[i % numRLWE]];
            double e = std::fabs(v[i] - exp);
            R.final_err = std::fmax(R.final_err, e);
            if (e > 0.5) ++R.final_mm;
        }
    } catch (const std::exception& e) { R.err = e.what(); }
      catch (...) { R.err = "unknown"; }
    return R;
}

bool run_one(uint32_t log_P, uint32_t log_p, uint32_t log_N,
             std::ofstream& csv) {
    const uint32_t p_iter = 1u << log_p;
    // BL tuning knobs (env-controlled): LOG_Q (= scaleMod) and
    // FIRST_MOD_SIZE override. Defaults are log_q=35 and firstMod=log_q;
    // BL sweeps may use larger values.
    const char* lq = std::getenv("LOG_Q");
    const uint32_t log_q = (lq && *lq) ? std::atoi(lq) : 35;
    const char* fms = std::getenv("FIRST_MOD_SIZE");
    const uint32_t firstModSize_override =
        (fms && *fms) ? std::atoi(fms) : 0;
    const uint32_t logQBFV = 60;
    const uint32_t n_d = (log_P + log_p - 1) / log_p;
    const uint32_t cmt_depth = uint32_t(std::ceil(
        std::log2(std::max<double>(n_d, 1.0))));
    const char* dee = std::getenv("DEPTH_EXTRA");
    const uint32_t d_extra = (dee && *dee) ? std::atoi(dee) : 16;
    const uint32_t num_gid = 1;
    const uint32_t depthLC = 1 + 3 * num_gid + cmt_depth + 1 + d_extra;

    std::printf("\n[E2-R5/BL] log_P=%u log_p=%u p=%u n_d=%u N=2^%u "
                "depthLC=%u log_q=%u firstMod=%u\n",
                log_P, log_p, p_iter, n_d, log_N, depthLC, log_q,
                firstModSize_override);
    std::fflush(stdout);

    bool pass = false;
    bool akp_pass = false;
    std::string err;
    ArmResult Rakp, Rp1a;
    try {
        GeneralFBTSetup s = make_general_fbt_setup(
            log_P, log_p, log_q, log_N, logQBFV, depthLC, 0,
            firstModSize_override, false);
        const uint32_t numRLWE = s.numSlots;
        const BigInteger PIn = s.PInput;
        const uint64_t P = PIn.ConvertToDouble();
        std::mt19937_64 rng(0xC0FFEEFEED ^ p_iter ^ log_P ^ log_N);
        std::uniform_int_distribution<int64_t> dx(0, int64_t(P) - 1);
        std::vector<int64_t> x(numRLWE);
        for (auto& v : x) v = dx(rng);
        std::vector<double> lut(P);
        std::mt19937_64 rng2(0xABCDEF01);
        std::uniform_int_distribution<int64_t> dlut(
            -int64_t(P) / 2, int64_t(P) / 2 - 1);
        for (auto& v : lut) v = double(dlut(rng2));
        auto seed = SchemeletRLWEMP::EncryptCoeff(
            x, s.QBFVInit, PIn, s.kp.secretKey, s.ep, s.bitReverse);

        // BACKEND_ONLY env knob for per-arm RAM isolation
        // ("akp", "qam", or unset/"both"). When set, only one arm runs;
        // the other arm's pair-stats column is "skipped". Even with
        // BACKEND_ONLY=qam, we still measure both
        // when neither is set (default). With BACKEND_ONLY=qam alone we
        // skip AKP gate (caller must externally verify AKP PASS first).
        const char* backend_only_env = std::getenv("BACKEND_ONLY");
        const std::string backend_only = (backend_only_env && *backend_only_env)
                                            ? std::string(backend_only_env) : "both";

        Log_Peak_RSS("after_setup_before_AKP");

        const bool run_akp = (backend_only == "both" || backend_only == "akp");
        const bool run_qam = (backend_only == "both" || backend_only == "qam");

        if (run_akp) {
            // AKP first.
            std::fprintf(stderr, "  [E2-R5] AKP arm start\n");
            std::fflush(stderr);
            OpCounter::Reset();
            Rakp = run_arm(s, seed, x, lut, FDDMVBBackend::AKP);
            auto akp_ops = OpCounter::Snapshot();
            std::fprintf(stderr, "  [OPCOUNT][AKP] %s\n",
                          OpCounter::SnapshotToCSVRow(akp_ops, "AKP").c_str());
            akp_pass = Rakp.err.empty() && Rakp.final_mm == 0 && Rakp.c2_ok;
            Log_Peak_RSS("after_AKP_arm");
            std::printf("  [AKP arm]  mm=%d err=%.2e C2=%s "
                        "fdd=%.0fms cmt=%.0fms total=%.0fms %s\n",
                        Rakp.final_mm, Rakp.final_err,
                        Rakp.c2_ok ? "OK" : "FAIL",
                        Rakp.fdd_ms, Rakp.cmt_ms, Rakp.total_ms,
                        akp_pass ? "PASS" : "FAIL");
            std::fflush(stdout);
        } else {
            // QAM-only mode: skip AKP gate (caller verified AKP externally).
            akp_pass = true;
            std::fprintf(stderr, "  [E2-R5] BACKEND_ONLY=qam — AKP arm skipped "
                          "(per-arm isolation; caller verified AKP separately)\n");
        }

        if (run_qam) {
            if (!akp_pass) {
                std::printf("  [E2-R5] AKP baseline FAIL — QAM arm skipped "
                            "because the baseline arm was invalid.\n");
            } else {
                std::fprintf(stderr, "  [E2-R5] QAM_PURE_P1ALT arm start\n");
                std::fflush(stderr);
                OpCounter::Reset();
                Rp1a = run_arm(s, seed, x, lut,
                                 FDDMVBBackend::QAM_PURE_P1ALT);
                auto qam_ops = OpCounter::Snapshot();
                std::fprintf(stderr, "  [OPCOUNT][QAM] %s\n",
                              OpCounter::SnapshotToCSVRow(qam_ops, "QAM").c_str());
                std::printf("  [QAM arm]  mm=%d err=%.2e C2=%s "
                            "fdd=%.0fms cmt=%.0fms total=%.0fms\n",
                            Rp1a.final_mm, Rp1a.final_err,
                            Rp1a.c2_ok ? "OK" : "FAIL",
                            Rp1a.fdd_ms, Rp1a.cmt_ms, Rp1a.total_ms);
                std::fflush(stdout);
                Log_Peak_RSS("after_QAM_arm");
            }
        }

        // 'pass' criterion adapts to which arms ran.
        if (backend_only == "both") {
            pass = akp_pass && Rp1a.err.empty() && Rp1a.final_mm == 0 && Rp1a.c2_ok;
        } else if (backend_only == "akp") {
            pass = akp_pass;
        } else if (backend_only == "qam") {
            pass = Rp1a.err.empty() && Rp1a.final_mm == 0 && Rp1a.c2_ok;
        }
    } catch (const std::exception& e) { err = e.what(); }
      catch (...) { err = "unknown"; }

    auto write_row = [&](const ArmResult& R) {
        // measurement_type: measured if mm=0 and security has been checked.
        const char* mtype = (R.final_mm == 0 && R.c2_ok)
                              ? "measured"
                              : "diagnostic";
        const char* status = R.final_mm == 0 ? "pass" : "partial";
        const bool reportable = false;  // λ_est not run yet
        csv << log_P << "," << log_p << "," << p_iter << "," << n_d
            << "," << R.label << "," << R.pure_qam << "," << mtype
            << "," << reportable << "," << (1u << log_N) << "," << log_N
            << "," << R.final_mm << "," << R.final_err << "," << R.c2_ok
            << "," << status << ","
            << R.fdd_ms << "," << R.cmt_ms << "," << R.total_ms
            << ",\"" << R.err << "\"\n";
    };
    // Re-read backend_only env at write time (function-local scope).
    const char* _bo_env = std::getenv("BACKEND_ONLY");
    const std::string _bo = (_bo_env && *_bo_env) ? std::string(_bo_env) : "both";
    if (_bo != "qam") write_row(Rakp);
    if (_bo != "akp" && akp_pass) write_row(Rp1a);

    if (pass) {
        const double speedup_total = Rakp.total_ms / Rp1a.total_ms;
        const double speedup_cmt   = Rakp.cmt_ms   / Rp1a.cmt_ms;
        std::printf("  → ratio QAM/AKP: total %.2fx  cmt %.2fx  "
                    "(auxiliary; λ not checked)\n",
                    speedup_total, speedup_cmt);
    }
    return pass;
}

}  // namespace

int main(int argc, char** argv) {
    const uint32_t log_N = (argc > 1) ? std::atoi(argv[1]) : 16;
    const uint32_t log_P_target = (argc > 2) ? std::atoi(argv[2]) : 8;
    std::printf("=== E2 reportable p=4 sweep at "
                "N=2^%u (log_P_target=%u) ===\n", log_N, log_P_target);
    std::ofstream csv("results/raw/e2_reportable_sweep.csv",
                      std::ios::app);
    static bool header_written = false;
    if (!header_written) {
        csv << "log_P,log_p,p_iter,n_d,backend_label,pure_qam_flag,"
               "measurement_type,reportable,N,log_N,"
               "final_mm,final_err,c2_ok,correctness_status,"
               "fdd_ms,cmt_ms,total_ms,error\n";
        header_written = true;
    }
    int fails = 0;
    if (!run_one(log_P_target, 2, log_N, csv)) ++fails;
    std::printf("\n%s\n", fails == 0
        ? "RESULT=PASS (correctness)"
        : "RESULT=FAIL (see CSV)");
    return fails == 0 ? 0 : 1;
}
