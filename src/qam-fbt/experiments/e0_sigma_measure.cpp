// e0_sigma_measure.cpp — E0 bootstrap perturbation measurement.
//
// Measures CKKS bootstrap perturbation on the AKP-compatible OpenFHE
// context and writes per-sample, summary, and histogram CSVs.
//
//   ./e0_sigma_measure --log-p 4 --runs 10 --slots 4096 --seed 0
//        --output results/raw/noise_measure/e0_logp4_seed0_samples.csv

#include "../src/baseline/akp_fbt_wrapper.h"
#include "../src/common/margin.h"
#include "../src/common/noise_measure.h"
#include "../src/common/params.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>

using namespace qamfbt;

static std::string argv_get(int c, char** v, const char* k,
                            const std::string& d) {
    for (int i = 1; i + 1 < c; ++i)
        if (!std::strcmp(v[i], k)) return v[i + 1];
    return d;
}

int main(int argc, char** argv) {
    const std::uint32_t log_p =
        std::stoul(argv_get(argc, argv, "--log-p", "4"));
    const std::uint32_t runs =
        std::stoul(argv_get(argc, argv, "--runs", "10"));
    const std::uint32_t slots =
        std::stoul(argv_get(argc, argv, "--slots", "4096"));
    const std::uint64_t seed =
        std::stoull(argv_get(argc, argv, "--seed", "0"));
    const std::string out = argv_get(argc, argv, "--output",
        "results/raw/noise_measure/e0_logp" + std::to_string(log_p) +
        "_seed" + std::to_string(seed) + "_samples.csv");

    std::printf("=== E0 S1a backbone σ_p measure (log_p=%u runs=%u "
                "slots=%u seed=%llu) ===\n", log_p, runs, slots,
                (unsigned long long)seed);

    const std::string mode = argv_get(argc, argv, "--mode", "evalexp");
    const std::uint32_t cdeg =
        std::stoul(argv_get(argc, argv, "--cheb-deg", "58"));
    std::string rs = argv_get(argc, argv, "--double-angle", "");
    if (rs.empty()) rs = argv_get(argc, argv, "--r", "2");
    const std::uint32_t rr = std::stoul(rs);
    // --N accepts the ring-dimension log2 used for the measurement.
    const std::string Narg = argv_get(argc, argv, "--N", "");
    baseline::AkpFbtConfig cfg;
    cfg.log_p = log_p;
    if (!Narg.empty()) {
        unsigned long Nv = std::stoul(Narg);
        cfg.log_N = (Nv >= 1024) ? (std::uint32_t)std::lround(
                        std::log2((double)Nv)) : (std::uint32_t)Nv;
    }
    auto m = (mode == "evalexp")
        ? baseline::MeasureEvalExpSigmaP(cfg, runs, slots, seed, cdeg, rr)
        : baseline::MeasureBackboneSigmaP(cfg, runs, slots, seed);
    if (!m.ok) {
        std::printf("  MEASURE FAILED: %s\n", m.error.c_str());
        return 1;
    }
    std::printf("  tap=%s\n  N=%u slots=%u samples=%zu\n",
                m.tap.c_str(), m.ring_dim, m.slots, m.samples.size());

    // Per-sample CSV.
    { std::ofstream cs(out);
      cs << "run_id,config_id,slot_index,plaintext_m,ideal_value_real,"
            "ideal_value_imag,observed_real,observed_imag,eta_real,"
            "eta_imag,eta_abs,stage,seed\n";
      for (const auto& s : m.samples)
          cs << "r" << s.run << ",logp" << log_p << "," << s.slot
             << ",NA," << s.ideal_re << "," << s.ideal_im << ","
             << s.obs_re << "," << s.obs_im << ","
             << (s.obs_re - s.ideal_re) << ","
             << (s.obs_im - s.ideal_im) << "," << s.eta_abs
             << ",PRE_EVAL_LUT_AFTER_CTS(S1a-proxy)," << seed << "\n"; }

    // Summary statistics.
    std::vector<double> eabs;
    eabs.reserve(m.samples.size());
    double sre = 0, sim = 0;
    for (const auto& s : m.samples) {
        eabs.push_back(s.eta_abs);
        sre += (s.obs_re - s.ideal_re);
        sim += (s.obs_im - s.ideal_im);
    }
    auto st = common::SummarizeEta(eabs, /*tail_threshold=*/1e30, 64);
    std::vector<double> sorted = eabs;
    std::sort(sorted.begin(), sorted.end());
    auto pct = [&](double q) {
        if (sorted.empty()) return 0.0;
        return sorted[std::min(sorted.size() - 1,
            (size_t)(q * sorted.size()))]; };
    double rms = 0; for (double e : eabs) rms += e * e;
    rms = std::sqrt(rms / std::max<size_t>(eabs.size(), 1));
    const double sigma_p = rms;   // RMS of slot-wise |η| (documented)

    std::printf("  σ_p(RMS|η|)=%.6e  mean|η|=%.3e  max=%.3e\n",
                sigma_p, st.mean_abs, st.max_abs);
    std::printf("  p50=%.3e p90=%.3e p99=%.3e p999=%.3e\n",
                pct(0.50), pct(0.90), pct(0.99), pct(0.999));

    { std::ofstream ss("results/raw/noise_measure/e0_logp" +
                       std::to_string(log_p) + "_seed" +
                       std::to_string(seed) + "_stats.csv");
      ss << "log_p,N,slots,runs,num_samples,sigma_p_rms,mean_eta_abs,"
            "max_eta_abs,mean_eta_real,mean_eta_imag,p50,p90,p99,p999\n";
      ss << log_p << "," << m.ring_dim << "," << m.slots << "," << runs
         << "," << eabs.size() << "," << sigma_p << "," << st.mean_abs
         << "," << st.max_abs << "," << (sre / eabs.size()) << ","
         << (sim / eabs.size()) << "," << pct(.5) << "," << pct(.9)
         << "," << pct(.99) << "," << pct(.999) << "\n"; }

    // Histogram CSV (bin, count).
    { std::ofstream hs("results/raw/noise_measure/e0_logp" +
                       std::to_string(log_p) + "_seed" +
                       std::to_string(seed) + "_hist.csv");
      hs << "bin_lo,count\n";
      for (size_t b = 0; b < st.hist.size(); ++b)
          hs << (st.max_abs * b / st.hist.size()) << ","
             << st.hist[b] << "\n"; }

    common::ParamLedgerRow row;
    row.fillProvenance();
    row.set("run_id", "e0_sigma_logp" + std::to_string(log_p))
       .set("experiment", "E0_S1a_sigma").set("method", "AKP-backbone")
       .set("logp", (long long)log_p).set("logP", (long long)log_p)
       .set("N", (long long)m.ring_dim).set("seed", (long long)seed)
       .set("sigma_p", sigma_p).set("scaling", "FIXEDMANUAL")
       .set("correctness_status", "NA").set("lambda_status", "NA")
       .set("status", "S1a_EVALEXP_PROXY")
       .set("notes", "EvalExp perturbation proxy; lifting-aware rows are "
                     "recorded separately");
    common::AppendLedgerRow("results/raw/noise_measure/sigma_ledger.csv",
                            row);
    std::printf("  [csv] %s  [stats/hist/ledger written]\n", out.c_str());
    std::printf("  >>> feed σ_p=%.6e into e0_margin\n", sigma_p);
    return 0;
}
