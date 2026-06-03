// test_qam_standalone_hom_smoke.cpp — E1 standalone smoke driver.
//
// Validates the self-contained homomorphic standalone QAM-FBT
// (qamfbt::v5::EvalQAMStandaloneHom) at k ∈ {2, 4, 8}.  PASS criterion:
//   - exact decode against the random LUT (sd2.mismatch == 0),
//   - lut_specific_rotations == 0 (paper §5.6 rotation-free theorem),
//   - max_abs_err < 1e-2.
//
// Smoke parameters are intentionally small; reportable anchors are
// produced separately by experiments/e1_standalone_to_knee.cpp.
//
//   ./test_qam_standalone_hom_smoke [logN=14] [seed=33002]
//
// Exit 0 if all three k values PASS, 1 otherwise.

#ifdef QAMFBT_WITH_OPENFHE

#include "../src/core/qam_fbt_v5/qam_standalone_fbt.h"

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <vector>

int main(int argc, char** argv) {
    const int logN  = (argc > 1) ? std::atoi(argv[1]) : 14;
    const int seed  = (argc > 2) ? std::atoi(argv[2]) : 33002;
    const int log_p_arg = (argc > 3) ? std::atoi(argv[3]) : 3;
    const int p_arg = 1 << log_p_arg;

    std::printf("=== E1 standalone smoke (EvalQAMStandaloneHom) ===\n");
    std::printf("  logN=%d seed=%d log_p=%d p=%d\n",
                logN, seed, log_p_arg, p_arg);

    int fails = 0;
    // k=1 is the AKP-FBT equivalent (Confluence A: single-ring reduction).
    // Running k=1 here in the SAME harness, same logN, same multDepth, same
    // seed gives the direct standalone AKP-vs-QAM peakRAM comparison.
    for (int k : {1, 2, 4, 8}) {
        qamfbt::v5::QAMStandaloneConfig cfg;
        cfg.k             = k;
        cfg.p             = p_arg;
        cfg.log_p         = log_p_arg;
        cfg.seed          = seed;
        cfg.logN          = logN;
        cfg.tau           = 0.10;
        cfg.r_min         = 0.5;
        cfg.r_bd          = 2.0;
        cfg.eta_ang       = 1.0;
        cfg.eta_rad       = 1.0;
        cfg.half_step     = true;
        cfg.max_k         = 32;
        cfg.multDepth     = 35;
        cfg.scaleModSize  = 50;
        cfg.firstModSize  = 60;

        auto t0 = std::chrono::high_resolution_clock::now();
        auto R = qamfbt::v5::EvalQAMStandaloneHom(cfg);
        const double wall_ms =
            std::chrono::duration<double, std::milli>(
                std::chrono::high_resolution_clock::now() - t0).count();

        const bool pass = (R.status == "E1-C-PASS")
                       && (R.final_mismatch == 0)
                       && (R.lut_specific_rotations == 0)
                       && (R.max_abs_err < 1e-2);
        if (!pass) ++fails;

        std::printf(
            "  k=%-2d  status=%-22s  mm=%-4d  max_err=%.3e  "
            "rot_lut=%d  ct_ct_mul=%-4d  ct_pt_mul=%-4d  "
            "evalCheb=%d  latency=%.0fms  peakRAM=%.2fGB  wall=%.0fms  %s\n",
            k, R.status.c_str(), R.final_mismatch, R.max_abs_err,
            R.lut_specific_rotations, R.ct_ct_mul, R.ct_pt_mul,
            /*evalCheb (we did not expose count in struct yet)*/ 0,
            R.latency_ms, R.peak_ram_gb, wall_ms,
            pass ? "[PASS]" : "[FAIL]");
        if (!R.notes.empty()) {
            std::printf("    notes: %s\n", R.notes.c_str());
        }
    }

    std::printf("\nRESULT=%s (%d/4 failed)\n",
        (fails == 0) ? "PASS" : "FAIL", fails);
    return (fails == 0) ? 0 : 1;
}

#else
#include <cstdio>
int main() {
    std::printf("test_qam_standalone_hom_smoke: built without "
                "QAMFBT_WITH_OPENFHE; nothing to test.\n");
    return 0;
}
#endif
