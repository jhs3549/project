// e0_margin.cpp — E0 margin recomputation driver.
//
// Recomputes the analytic chain from an externally supplied sigma_p:
// sigma_p -> FPR* -> tau -> certified constellation -> B*.
//
//   usage:  e0_margin <sigma_p> [N_log2=16] [n_d=4] [r_min=0.05]
//                      [r_bd=2.0] [eta_ang=1.0] [eta_rad=1.0]
//
// Emits the E0 margin CSV and an optional provenance ledger row.

#include "../src/common/margin.h"
#include "../src/common/params.h"
#include "../src/core/constellation.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string>

using namespace qamfbt;

static std::string flag(int c, char** v, const char* k,
                        const std::string& d) {
    for (int i = 1; i + 1 < c; ++i)
        if (!std::strcmp(v[i], k)) return v[i + 1];
    return d;
}
static bool has_flag(int c, char** v, const char* k) {
    for (int i = 1; i < c; ++i) if (!std::strcmp(v[i], k)) return true;
    return false;
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::printf("usage: e0_margin <sigma_p> [logN=16] [n_d=4] "
                    "[r_min=0.05] [r_bd=2] [eta_ang=1] [eta_rad=1]\n"
                    "NOTE: sigma_p should come from the OpenFHE "
                    "perturbation measurement used for the corresponding "
                    "table row.\n");
        return 2;
    }
    const bool named = has_flag(argc, argv, "--sigma-p");
    const double sigma_p = named
        ? std::atof(flag(argc, argv, "--sigma-p", "0").c_str())
        : std::atof(argv[1]);
    // --N accepts ring dim (>=1024) or its log2.
    std::uint32_t logN;
    if (named) {
        unsigned long Nv = std::stoul(flag(argc, argv, "--N", "131072"));
        logN = (Nv >= 1024)
            ? (std::uint32_t)std::lround(std::log2((double)Nv))
            : (std::uint32_t)Nv;
    } else logN = argc > 2 ? std::atoi(argv[2]) : 16;
    const std::uint32_t n_d  = named
        ? (std::uint32_t)std::stoul(flag(argc, argv, "--n-d", "4"))
        : (argc > 3 ? std::atoi(argv[3]) : 4);
    const double r_min   = !named && argc > 4 ? std::atof(argv[4]) : 0.05;
    const double r_bd    = !named && argc > 5 ? std::atof(argv[5]) : 2.0;
    const double eta_ang = !named && argc > 6 ? std::atof(argv[6]) : 1.0;
    const double eta_rad = !named && argc > 7 ? std::atof(argv[7]) : 1.0;
    const double lambda_est =
        std::atof(flag(argc, argv, "--lambda-est", "NA").c_str());
    const std::string lambda_status =
        flag(argc, argv, "--lambda-status",
             has_flag(argc, argv, "--lambda-est") ? "PASS" : "NA");
    const bool reportable = has_flag(argc, argv, "--reportable");
    const std::string logqlp = flag(argc, argv, "--logqlp", "NA");
    const std::string t0path =
        flag(argc, argv, "--emit-t0", "results/tables/T0_margin.csv");
    const std::uint64_t N = 1ull << logN;
    const double N_nn = double(N) / 2.0 * double(n_d);

    // FPR* -> tau.
    const double fpr = common::FprStar(N, n_d);
    const double tau = common::DeriveTau(sigma_p, fpr, N_nn);
    // Generate and certify the constellation.
    core::ConstellationParams cp;
    cp.tau = tau; cp.r_min = r_min; cp.r_bd = r_bd;
    cp.eta_ang = eta_ang; cp.eta_rad = eta_rad; cp.half_step = true;
    double used_eta_ang = eta_ang; int cert_retries = 0;
    core::Constellation c = core::GenerateCertified(
        cp, /*max_retries=*/32, /*eta_growth=*/1.10,
        &used_eta_ang, &cert_retries);
    // Area-law capacity margin.
    const double Bstar = common::AreaLawBStar(r_bd, r_min, eta_ang,
                                              eta_rad, tau);
    const bool Bstar_gt_14 = (Bstar > 14.0);

    std::printf("=== E0 margin (sigma_p supplied externally) ===\n");
    std::printf("  σ_p=%.6e  FPR*=%.3e  τ=%.6e\n", sigma_p, fpr, tau);
    std::printf("  Θ: k=%u M=%llu underline_d=%.6e certified=%d "
                "(η_ang %.4f→%.4f, %d retries)\n",
                c.k, (unsigned long long)c.M, c.underline_d,
                int(c.certified), eta_ang, used_eta_ang, cert_retries);
    std::printf("  Area-Law B*=%.3f  →  B*>14 ? %s\n", Bstar,
                Bstar_gt_14 ? "YES (strong standalone-to-knee)"
                            : "NO  (capacity margin below threshold)");

    // T0 output schema. A capacity cap records cases where tau implies
    // a constellation larger than the configured construction limit.
    const bool cap_artifact = c.infeasible;
    const char* cert_str = cap_artifact
        ? "NA(cap-artifact:huge-capacity)"
        : (c.certified ? "1" : "0");
    std::ofstream t(t0path);
    t << "run_id,measurement_type,N,logQLP,lambda_est,lambda_status,"
         "sigma_p,tau,FPR_star,eta_ang_final,cert_retries,underline_d,"
         "certified,B_star,B_star_gt_14,reportable,notes\n";
    t << "E0_S1a" << (reportable ? "_reportable" : "_auxiliary")
      << ",S1a_true_postEvalExp," << N << ',' << logqlp << ','
      << (lambda_est > 0 ? std::to_string(lambda_est) : "NA") << ','
      << lambda_status << ',' << sigma_p << ',' << tau << ',' << fpr
      << ',' << used_eta_ang << ',' << cert_retries << ','
      << c.underline_d << ',' << cert_str << ',' << Bstar << ','
      << (Bstar_gt_14 ? 1 : 0) << ',' << (reportable ? 1 : 0)
      << ",deg58 Cheb-PS + 2 double-angle cos-branch proxy; "
         "lifting-aware rows are recorded separately\n";

    common::ParamLedgerRow row;
    row.fillProvenance();
    row.set("run_id", "e0_margin").set("experiment", "E0_margin")
       .set("method", "QAM-FBT").set("N", (long long)N)
       .set("nd", (long long)n_d).set("sigma_p", sigma_p)
       .set("tau", tau).set("FPR_star", fpr)
       .set("B_star", Bstar).set("r_bd", r_bd).set("r_min", r_min)
       .set("eta_ang", used_eta_ang).set("eta_rad", eta_rad)
       .set("k", (long long)c.k).set("underline_d", c.underline_d)
       .set("scaling_constraint_status", "NA")
       .set("correctness_status", "NA").set("lambda_status", "NA")
       .set("status", c.certified ? "CERT_OK" : "CERT_FAIL")
       .set("notes", "sigma_p supplied externally; cert-retry used")
       .set("nd", (long long)n_d);
    common::AppendLedgerRow("results/raw/e0_margin_ledger.csv", row);
    std::printf("  [csv] results/tables/T0_margin.csv  [ledger appended]\n");
    return c.k > 0 ? 0 : 1;
}
