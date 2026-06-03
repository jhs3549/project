// test_radial_cardinal_gate.cpp — radial cardinal gate host test.
// Host cardinal property: for the k=4 and k=8 certified prefixes,
//   Lagrange/Hermite:  |G_i(r_j²) − δ_ij| < 1e-12
//   Hermite additionally: |G_i'(r_j²)| ≈ 0  (central finite-diff,
//                          practical tol)
//
//   results/raw/phase3_3g_radial_cardinal_host.csv

#include "../src/core/radial_cardinal_gate.h"
#include "../src/core/constellation.h"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <vector>

using namespace qamfbt::core;

static std::vector<double> prefix_radii(std::uint32_t kp) {
    ConstellationParams cp;
    cp.tau=0.18; cp.r_min=0.5; cp.r_bd=2.0;
    cp.eta_ang=1.0; cp.eta_rad=1.0; cp.half_step=true;
    Constellation f=GenerateCertified(cp,32,1.10,nullptr,nullptr);
    std::uint32_t k=std::min(kp,f.k);
    return std::vector<double>(f.r.begin(), f.r.begin()+k);
}

int main() {
    std::printf("=== radial cardinal gate host test "
                "(plaintext) ===\n");
    std::ofstream csv(
        "results/raw/phase3_3g_radial_cardinal_host.csv");
    csv<<"k,mode,degree,max_cardinal_err,max_derivative_abs,"
         "status\n";
    int fails=0;
    for(std::uint32_t kp : {4u,8u}) {
        std::vector<double> r=prefix_radii(kp);
        const std::size_t k=r.size();
        std::vector<double> xn; for(double v:r) xn.push_back(v*v);
        for(RadialGateMode mode : {RadialGateMode::LagrangeCardinal,
                                   RadialGateMode::HermiteCardinal}) {
            double cerr=0.0, derr=0.0; int deg=0;
            const char* mn=(mode==RadialGateMode::LagrangeCardinal)?
                "LagrangeCardinal":"HermiteCardinal";
            for(std::size_t i=0;i<k;i++){
                RadialCardinalGate g=MakeRadialCardinalGate(
                    r,int(i),mode);
                deg=g.degree;
                for(std::size_t j=0;j<k;j++){
                    double val=EvalRadialCardinalPlain(xn[j],g);
                    double tgt=(i==j)?1.0:0.0;
                    cerr=std::max(cerr,std::fabs(val-tgt));
                    if(mode==RadialGateMode::HermiteCardinal){
                        // analytic derivative (no finite-diff
                        // truncation); Hermite ⇒ exactly 0 at nodes.
                        double dd=EvalRadialCardinalDerivPlain(xn[j],g);
                        derr=std::max(derr,std::fabs(dd));
                    }
                }
            }
            const bool cardinal_ok = cerr<1e-12;
            const bool deriv_ok =
                (mode!=RadialGateMode::HermiteCardinal)||derr<1e-9;
            const bool pass=cardinal_ok&&deriv_ok;
            if(!pass) fails++;
            std::printf("  k=%u %-16s deg=%d  cardinal_err=%.2e "
                        "deriv_abs=%.2e %s\n",kp,mn,deg,cerr,derr,
                        pass?"PASS":"FAIL");
            csv<<kp<<","<<mn<<","<<deg<<","<<cerr<<","<<derr<<","
               <<(pass?"PASS":"FAIL")<<"\n";
        }
    }
    std::printf("\n%s\n", fails==0?"RESULT=PASS":"RESULT=FAIL");
    return fails==0?0:1;
}
