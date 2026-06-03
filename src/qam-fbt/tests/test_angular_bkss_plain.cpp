// test_angular_bkss_plain.cpp — BKSS shared-basis host test.
// Host equivalence: the shared binary-doubling Chebyshev-basis BKSS
// angular evaluator must reproduce the existing real-two-channel
// Clenshaw evaluator to roundoff.
//   max |A_bkss − A_real2| < 1e-10  AND  end-to-end mismatch = 0
// k=4 and k=8 certified prefixes, random p→p LUT, degree up to ≈39,
// swept over baby ∈ {4,6,8}. The test fails if equivalence fails.
//
//   results/raw/phase3_3f_bkss_plain.csv

#include "../src/core/angular_bkss.h"
#include "../src/core/angular_selector.h"
#include "../src/core/constellation.h"
#include "../src/core/radial_gate.h"
#include "../src/core/prewindow.h"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <random>
#include <vector>

using namespace qamfbt::core;

static Constellation prefix(std::uint32_t kp) {
    ConstellationParams cp;
    cp.tau=0.18; cp.r_min=0.5; cp.r_bd=2.0;
    cp.eta_ang=1.0; cp.eta_rad=1.0; cp.half_step=true;
    Constellation f=GenerateCertified(cp,32,1.10,nullptr,nullptr);
    Constellation c; c.k=std::min(kp,f.k);
    c.r.assign(f.r.begin(),f.r.begin()+c.k);
    c.n.assign(f.n.begin(),f.n.begin()+c.k);
    c.phi.assign(c.k,0.0);
    for(std::uint32_t i=1;i<c.k;i++)
        c.phi[i]=c.phi[i-1]+M_PI/double(c.n[i]);
    c.M=0; for(auto v:c.n) c.M+=v;
    return c;
}

int main() {
    const std::uint32_t p=8; const std::uint64_t seed=33002;
    const double eps=0.05;
    std::printf("=== BKSS shared-basis angular host equivalence "
                "(plaintext random-LUT) ===\n");
    std::ofstream csv("results/raw/phase3_3f_bkss_plain.csv");
    csv<<"k,M,p,seed,baby,giant,degree,depth_estimate,"
         "shared_power_count,max_equiv_err,end2end_max_err,"
         "mismatch_count,lut_type,status\n";
    int fails=0;
    for(std::uint32_t kp : {4u,8u}) {
        Constellation c=prefix(kp);
        struct Nd{std::uint32_t ring,t;double zre,zim;int lut;};
        std::vector<Nd> nodes;
        std::mt19937_64 rng(seed);
        std::uniform_int_distribution<int> Du(0,int(p)-1);
        for(std::uint32_t i=0;i<c.k;i++)
            for(std::uint32_t t=0;t<c.n[i];t++){
                double th=2.0*M_PI*double(t)/double(c.n[i])+c.phi[i];
                nodes.push_back({i,t,c.r[i]*std::cos(th),
                                 c.r[i]*std::sin(th),Du(rng)});
            }
        std::vector<Real2AngularCoeffs> co(c.k);
        std::uint32_t degmax=0;
        for(std::uint32_t i=0;i<c.k;i++){
            std::vector<cdbl> tgt(c.n[i]);
            for(auto& nd:nodes){if(nd.ring==i)tgt[nd.t]=cdbl(nd.lut,0);}
            AngularSelector A(c.r[i],c.n[i],c.phi[i],tgt);
            co[i]=BuildReal2AngularCoeffs(A.beta());
            std::size_t dd=std::max(co[i].t_coeffs.size(),
                                    co[i].pu_in_T.size());
            if(dd) degmax=std::max(degmax,std::uint32_t(dd-1));
        }
        RadialGateBump Gb(c.r,0.30);
        std::vector<BoundingPreWindow> H;
        for(std::uint32_t i=0;i<c.k;i++) H.emplace_back(c.r,i,eps);

        for(std::uint32_t baby : {4u,6u,8u}) {
            std::vector<AngularBKSS> B;
            for(std::uint32_t i=0;i<c.k;i++) B.emplace_back(co[i],baby);
            // (1) host equivalence over the FAITHFUL angular domain
            // the circuit actually evaluates: c=cosθ∈[−1,1] (analytic
            // grid, s=±√(1−c²)) plus the realistic H_i-windowed node
            // inputs (on-ring |c|≤1, off-ring |c_win|→0).  Raw
            // cross-ring |c|≫1 is NOT a circuit input (the pre-window
            // bounds it) and is excluded — there the deg-39 value is
            // ~1e10 so no evaluator agrees to 1e-10 absolutely.
            double eqe=0.0;
            for(auto& nd:nodes){
                const double x=c.r[nd.ring]*c.r[nd.ring];
                for(std::uint32_t i=0;i<c.k;i++){
                    double w=H[i].Eval(x);
                    double cc=w*nd.zre/c.r[i], ss=w*nd.zim/c.r[i];
                    double a=EvalAngularReal2Plain(cc,ss,co[i]);
                    double b=B[i].EvalPlain(cc,ss);
                    eqe=std::max(eqe,std::fabs(a-b));
                }
            }
            for(std::uint32_t i=0;i<c.k;i++)
                for(int g=-100;g<=100;++g){
                    double cc=double(g)/100.0;
                    double ss=std::sqrt(std::max(0.0,1.0-cc*cc));
                    for(double sgn : {1.0,-1.0}){
                        double a=EvalAngularReal2Plain(cc,sgn*ss,co[i]);
                        double b=B[i].EvalPlain(cc,sgn*ss);
                        eqe=std::max(eqe,std::fabs(a-b));
                    }
                }
            // (2) end-to-end: full QAM-FBT with BKSS angular + H_i
            // pre-window + sharp G_i gate must still decode exactly.
            double me=0.0; int mm=0;
            for(auto& nd:nodes){
                const double x=c.r[nd.ring]*c.r[nd.ring];
                double acc=0.0;
                for(std::uint32_t i=0;i<c.k;i++){
                    double cr=nd.zre/c.r[i], sr=nd.zim/c.r[i];
                    double w=H[i].Eval(x);
                    acc += Gb.Eval(i,x)*B[i].EvalPlain(w*cr,w*sr);
                }
                double e=std::fabs(acc-double(nd.lut));
                me=std::max(me,e);
                if((long long)std::llround(acc)!=nd.lut) mm++;
            }
            const BkssPlan pl=MakeBkssPlan(degmax,baby);
            const bool pass=(eqe<1e-10)&&(mm==0)&&(me<1e-3);
            if(!pass) fails++;
            std::printf("  k=%u M=%llu baby=%u giant=%u deg=%u "
                        "depth~%u  equiv_err=%.3e  e2e_err=%.3e "
                        "mm=%d/%llu %s\n",c.k,
                        (unsigned long long)c.M,baby,pl.giant,degmax,
                        pl.depth_estimate,eqe,me,mm,
                        (unsigned long long)c.M,pass?"PASS":"FAIL");
            csv<<c.k<<","<<c.M<<","<<p<<","<<seed<<","<<baby<<","
               <<pl.giant<<","<<degmax<<","<<pl.depth_estimate<<","
               <<pl.shared_power_count<<","<<eqe<<","<<me<<","<<mm
               <<",random_p_to_p,"<<(pass?"PASS":"FAIL")<<"\n";
        }
    }
    std::printf("\n%s\n", fails==0?"RESULT=PASS":"RESULT=FAIL");
    return fails==0?0:1;
}
