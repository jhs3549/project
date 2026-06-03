// e1_baseline_akp.cpp — E1 AKP-FBT baseline measurement.
//
// Measures the OpenFHE 1.4.0 EvalFBTSetup/EvalFBT baseline through the
// checked wrapper in the local artifact environment.
//
// Fixed-seed random p-to-p LUT. Comparable rows for QAM-FBT k=8:
//   log_p=8  → P=256 inputs  (closest input-cardinality to QAM-FBT
//              k=8 M≈230–304; the p/M mismatch is recorded)
//   log_p=4  → P=16          (trend anchor)
// ≥3 seeds/row → mean±range of eval_ms; correctness gate = exact.
//
//   ./e1_baseline_akp [ntrials=3]
//   results/raw/e1_baseline_rows.csv

#include "../src/baseline/akp_fbt_wrapper.h"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <memory>
#include <random>
#include <vector>

using namespace qamfbt;

int main(int argc, char** argv) {
    const std::uint32_t NT = argc>1?std::stoul(argv[1]):3;
    std::printf("=== E1 AKP-FBT baseline (direct in-env measure, "
                "OpenFHE 1.4.0; NO published numbers) ===\n");
    std::ofstream csv("results/raw/e1_baseline_rows.csv");
    csv<<"baseline_name,log_p,P,N,logQ,depth,seed,setup_ms,eval_ms,"
         "max_abs_err,exact,scaling_ok,correctness_status,built,"
         "error,reportable,notes\n";

    bool any_fail=false;
    for(std::uint32_t lp : {4u,8u}) {
        const std::int64_t P=std::int64_t(1)<<lp;
        std::vector<double> evals; double setup0=0; std::uint32_t N0=0,
            dep0=0,lq0=0; bool exact_all=true, built_all=true;
        for(std::uint32_t s=0;s<NT;s++){
            const std::uint64_t seed=33002ull+s;
            std::mt19937_64 rng(seed);
            std::uniform_int_distribution<std::int64_t> d(0,P-1);
            auto tbl=std::make_shared<std::vector<std::int64_t>>(P);
            for(std::int64_t i=0;i<P;i++) (*tbl)[i]=d(rng);
            auto f=[tbl,P](std::int64_t x){
                x=((x%P)+P)%P; return (*tbl)[x]; };
            baseline::AkpFbtConfig cfg;
            cfg.log_p=lp; cfg.rng_seed=seed;
            auto r=baseline::RunStandaloneAkpFbt(cfg,f);
            if(s==0){setup0=r.setup_ms;N0=r.ring_dim;dep0=r.mult_depth;
                     lq0=cfg.log_Q;}
            if(r.built && r.ran) evals.push_back(r.eval_ms);
            if(!r.exact) exact_all=false;
            if(!r.built) built_all=false;
            const char* cs=(r.built&&r.ran&&r.exact)?"PASS":"FAIL";
            if(!(r.built&&r.ran&&r.exact)) any_fail=true;
            std::printf("  log_p=%u P=%lld N=%u depth=%u seed=%llu "
                        "setup=%.0f eval=%.0f err=%.0f exact=%d %s%s\n",
                        lp,(long long)P,r.ring_dim,r.mult_depth,
                        (unsigned long long)seed,r.setup_ms,r.eval_ms,
                        r.max_abs_err,int(r.exact),cs,
                        r.error.empty()?"":(" ERR:"+r.error).c_str());
            csv<<"AKP-FBT-TableA1-logp"<<lp<<","<<lp<<","<<P<<","
               <<r.ring_dim<<","<<cfg.log_Q<<","<<r.mult_depth<<","
               <<seed<<","<<r.setup_ms<<","<<r.eval_ms<<","
               <<r.max_abs_err<<","<<(r.exact?1:0)<<","
               <<(r.scaling_constraint_ok?1:0)<<","<<cs<<","
               <<(r.built?1:0)<<",\""<<r.error<<"\",0,"
               <<"direct in-env OpenFHE1.4.0 FIXEDMANUAL SPARSE_"
               <<"TERNARY; random p-to-p seed "<<seed
               <<"; auxiliary baseline row\n";
        }
        double mn=1e30,mx=0,sm=0;
        for(double e:evals){mn=std::min(mn,e);mx=std::max(mx,e);sm+=e;}
        const double mean=evals.empty()?0:sm/double(evals.size());
        std::printf("  → log_p=%u summary: N=%u depth=%u logQ=%u "
                    "setup~%.0fms eval mean=%.0f [min %.0f max %.0f] "
                    "exact_all=%d built_all=%d\n",lp,N0,dep0,lq0,
                    setup0,mean,evals.empty()?0:mn,mx,int(exact_all),
                    int(built_all));
    }
    std::printf("\n%s\n", any_fail?
        "RESULT=PARTIAL (some AKP rows FAIL — keep QAM rows, "
        "baseline reported separately)":
        "RESULT=PASS (AKP baseline direct-measured, all exact)");
    return 0;   // never block E1 on baseline-only failure
}
