// e1_standalone_to_knee.cpp — E1 QAM-FBT k=8 rows.
//
// Pipeline: integer -> QAM lifting -> encrypt -> k=8 ring-split core
// -> output decode. S1b sigma_p/B* values are read from the measurement
// ledger so the E1 rows stay synchronized with the recorded artifacts.
//
//   ./e1_standalone_to_knee [logN=16][seed=33002][multDepth=60]
//   results/raw/e1_qam_fbt_rows.csv

#include "../src/core/angular_bkss.h"
#include "../src/core/angular_selector.h"
#include "../src/core/constellation.h"
#include "../src/core/radial_cardinal_gate.h"
#include "../src/core/qam_lifting.h"
#include "../src/core/qam_output_decode.h"
#include "../src/core/prewindow.h"
#include "../src/common/opcount.h"
#include "openfhe.h"

#include <sys/resource.h>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

using namespace lbcrypto;
using namespace qamfbt::core;
using namespace qamfbt::common;

// Read S1b sigma_p / tau / B* for a given tau family from the S1b
// ledger (results/raw/s1b_lifting_sigma_stats.csv).
// Returns false if the ledger or the row is missing.
static bool S1bLookup(double tau, double& sig, double& tau_d,
                      double& Bs, int& b14) {
    std::ifstream f("results/raw/s1b_lifting_sigma_stats.csv");
    if(!f) return false;
    std::string line; std::getline(f,line);          // header
    while(std::getline(f,line)){
        std::vector<std::string> c; std::string t;
        std::stringstream ss(line);
        while(std::getline(ss,t,',')) c.push_back(t);
        if(c.size()<17) continue;
        if(std::fabs(std::stod(c[1])-tau)<1e-9){
            sig=std::stod(c[7]); tau_d=std::stod(c[14]);
            Bs=std::stod(c[15]); b14=std::stoi(c[16]);
            return true;
        }
    }
    return false;
}

int main(int argc, char** argv) {
    const std::uint32_t logN = argc>1?std::atoi(argv[1]):16;
    const std::uint64_t seed = argc>2?std::strtoull(argv[2],0,10):33002;
    const std::uint32_t mDep = argc>3?std::atoi(argv[3]):60;
    const std::uint32_t kp=8, p=8;
    const std::uint64_t logQ=60ull+std::uint64_t(mDep)*50+60;
    std::printf("=== E1a QAM-FBT-v5 standalone (frozen k=8 core, "
                "S1b σ_p/B*, v5 random-LUT) ===\n");
    std::ofstream csv("results/raw/e1_qam_fbt_rows.csv");
    csv<<"method,k,M,p,tau_family,sigma_p_source,sigma_p,tau,"
         "B_star,B_star_gt_14,random_lut_seed,N,logN,logQ,"
         "latency_ms,max_abs_err,mean_abs_err,mismatch_count,"
         "min_rounding_margin,p01_rounding_margin,p05_rounding_"
         "margin,median_rounding_margin,rot_lut,conj,ct_ct_mult,"
         "ct_pt_mult,eval_chebyshev_calls,degree_sum,peak_ram_gb,"
         "reportable,lambda_est,status\n";

    int any_fail=0, stop_b=0, stop_d=0;
    for(int taucode : {10,18}) {
        const double tau=double(taucode)/100.0;
        ConstellationParams cp;
        cp.tau=tau; cp.r_min=0.5; cp.r_bd=2.0;
        cp.eta_ang=1.0; cp.eta_rad=1.0; cp.half_step=true;
        Constellation full=
            GenerateCertified(cp,32,1.10,nullptr,nullptr);
        Constellation c; c.k=kp;
        c.r.assign(full.r.begin(),full.r.begin()+kp);
        c.n.assign(full.n.begin(),full.n.begin()+kp);
        c.phi.assign(kp,0.0);
        for(std::uint32_t i=1;i<kp;i++)
            c.phi[i]=c.phi[i-1]+M_PI/double(c.n[i]);
        c.M=0; for(auto v:c.n) c.M+=v;
        const std::uint64_t M=c.M;

        double s1b_sig=0,s1b_tau=0,s1b_B=0; int s1b_b14=0;
        const bool s1b_ok=S1bLookup(tau,s1b_sig,s1b_tau,s1b_B,
                                    s1b_b14);
        if(!s1b_ok){ stop_d=1;
            std::printf("  τ=%.2f: S1b ledger row "
                        "missing\n",tau); }

        std::vector<int> LUT=MakeRandomLUT(M,p,seed);
        std::vector<QamNode> nd(M);
        for(std::uint64_t m=0;m<M;m++) nd[m]=IntegerToQamNode(m,c);
        std::uint32_t slots=1; while(slots<M) slots<<=1;
        std::vector<double> zre(slots,0.0),zim(slots,0.0);
        for(std::uint64_t m=0;m<M;m++){zre[m]=nd[m].zre;
                                       zim[m]=nd[m].zim;}
        std::vector<Real2AngularCoeffs> co(kp);
        std::uint32_t degAmax=0;
        for(std::uint32_t i=0;i<kp;i++){
            std::vector<cdbl> tg(c.n[i]);
            for(std::uint32_t t=0;t<c.n[i];t++)
                tg[t]=cdbl(LUT[QamNodeToInteger(i,t,c)],0.0);
            AngularSelector A(c.r[i],c.n[i],c.phi[i],tg);
            co[i]=BuildReal2AngularCoeffs(A.beta());
            degAmax=std::max(degAmax,c.n[i]-1);
        }
        std::vector<BoundingPreWindow> Hwin;
        std::vector<RadialCardinalGate> G;
        for(std::uint32_t i=0;i<kp;i++){
            Hwin.emplace_back(c.r,i,0.05);
            G.push_back(MakeRadialCardinalGate(
                c.r,int(i),RadialGateMode::HermiteCardinal));
        }
        const std::uint32_t dH=std::max<std::uint32_t>(kp-1,5);
        const std::uint32_t gdeg=std::uint32_t(G[0].degree);
        const double xmx=c.r.back()*c.r.back();
        const double xlo=0.0,xhi=xmx*1.10;
        const double gxlo=c.r.front()*c.r.front(),gxhi=xmx;

        CCParams<CryptoContextCKKSRNS> pr;
        pr.SetSecretKeyDist(SPARSE_TERNARY);
        pr.SetSecurityLevel(HEStd_NotSet);
        pr.SetRingDim(1u<<logN);
        pr.SetScalingModSize(50); pr.SetFirstModSize(60);
        pr.SetScalingTechnique(FLEXIBLEAUTO);
        pr.SetNumLargeDigits(3); pr.SetMultiplicativeDepth(mDep);
        pr.SetBatchSize(slots);
        auto cc=GenCryptoContext(pr);
        cc->Enable(PKE);cc->Enable(KEYSWITCH);cc->Enable(LEVELEDSHE);
        cc->Enable(ADVANCEDSHE);
        auto kpr=cc->KeyGen(); cc->EvalMultKeyGen(kpr.secretKey);
        auto ctre=cc->Encrypt(kpr.publicKey,
            cc->MakeCKKSPackedPlaintext(zre,1,0,nullptr,slots));
        auto ctim=cc->Encrypt(kpr.publicKey,
            cc->MakeCKKSPackedPlaintext(zim,1,0,nullptr,slots));
        OpCount oc; oc.run_id="e1_qam_k8_t"+std::to_string(taucode);
        oc.method="QAM-FBT-v5"; oc.phase="E1a"; oc.k=kp; oc.M=M;
        oc.p=p;
        auto cc2=cc->EvalMult(ctre,ctre);
        auto si2=cc->EvalMult(ctim,ctim);
        auto ctabs2=cc->EvalAdd(cc2,si2); oc.ct_ct_mult+=2;
        auto t0=std::chrono::high_resolution_clock::now();
        std::string err; Ciphertext<DCRTPoly> ctF;
        std::vector<double> raw;
        try{
            for(std::uint32_t i=0;i<kp;i++){
                const double inv=1.0/c.r[i];
                auto hf=[&,i](double x){return Hwin[i].Eval(x);};
                auto Hi=cc->EvalChebyshevFunction(hf,ctabs2,xlo,xhi,
                                                  dH);
                oc.eval_chebyshev_calls++;
                oc.eval_chebyshev_degree_sum+=dH;
                auto cre=cc->EvalMult(ctre,inv); oc.ct_pt_mult++;
                auto sre=cc->EvalMult(ctim,inv); oc.ct_pt_mult++;
                auto cw=cc->EvalMult(Hi,cre);  oc.ct_ct_mult++;
                auto sw=cc->EvalMult(Hi,sre);  oc.ct_ct_mult++;
                const std::size_t Kt=co[i].t_coeffs.size();
                const std::size_t Ku=co[i].pu_in_T.size();
                const std::uint32_t d=std::uint32_t(std::max(Kt,Ku))
                    -(std::max(Kt,Ku)?1:0);
                std::vector<Ciphertext<DCRTPoly>> T(
                    std::size_t(d)+1);
                if(d>=1) T[1]=cw;
                for(std::uint32_t kk=2;kk<=d;kk++){
                    ChebSplit s=ChebSplitOf(kk);
                    auto prod=cc->EvalMult(T[s.p],T[s.q]);
                    auto two =cc->EvalMult(prod,2.0);
                    T[kk]=(s.d==0)?cc->EvalSub(two,1.0)
                                  :cc->EvalSub(two,cw);
                    oc.ct_ct_mult++; oc.ct_pt_mult++;
                }
                auto lincomb=[&](const std::vector<double>& cf){
                    Ciphertext<DCRTPoly> acc; bool sd=false;
                    for(std::size_t kk=1;kk<cf.size();kk++){
                        if(kk>d) break;
                        auto tm=cc->EvalMult(T[kk],cf[kk]);
                        oc.ct_pt_mult++;
                        acc=sd?cc->EvalAdd(acc,tm):tm; sd=true;
                    }
                    if(!sd){acc=cc->EvalMult(cw,0.0);oc.ct_pt_mult++;}
                    if(!cf.empty()) acc=cc->EvalAdd(acc,cf[0]);
                    return acc;
                };
                auto PT=lincomb(co[i].t_coeffs);
                auto PU=lincomb(co[i].pu_in_T);
                auto sU=cc->EvalMult(sw,PU); oc.ct_ct_mult++;
                auto Ai=cc->EvalSub(PT,sU);
                RadialCardinalGate gi=G[i];
                auto gf=[gi](double x){
                    return EvalRadialCardinalPlain(x,gi);};
                auto Gi=cc->EvalChebyshevFunction(gf,ctabs2,gxlo,
                                                  gxhi,gdeg);
                oc.eval_chebyshev_calls++;
                oc.eval_chebyshev_degree_sum+=gdeg;
                auto term=cc->EvalMult(Gi,Ai); oc.ct_ct_mult++;
                ctF=(i==0)?term:cc->EvalAdd(ctF,term);
            }
            Plaintext o; cc->Decrypt(kpr.secretKey,ctF,&o);
            o->SetLength(slots); raw=o->GetRealPackedValue();
        }catch(const std::exception& e){err=e.what();}
         catch(...){err="unknown";}
        oc.latency_ms=std::chrono::duration<double,std::milli>(
            std::chrono::high_resolution_clock::now()-t0).count();
        const bool decode_ok=err.empty();
        DecodeStats sd2;
        if(decode_ok) sd2=DecodeBatch(raw,LUT);
        const bool pass=decode_ok && sd2.mismatch_count==0 &&
                        sd2.max_abs_err<1e-2;
        if(!pass) any_fail=1;
        struct rusage ru; getrusage(RUSAGE_SELF,&ru);
        const double peak_gb=double(ru.ru_maxrss)/1048576.0;
        const char* status=pass?"STRONG":"FAIL";
        if(!err.empty()) std::printf("  ERROR: %s\n",err.c_str());
        std::printf("  τ=%.2f k=8 M=%llu  latency=%.0fms mm=%llu/%llu"
                    " max_err=%.3e minMrg=%.3f rot_lut=0 peakRAM="
                    "%.2fGB S1b[σ_p=%.3e B*=%.2f>14=%d] %s\n",tau,
                    (unsigned long long)M,oc.latency_ms,
                    (unsigned long long)sd2.mismatch_count,
                    (unsigned long long)M,sd2.max_abs_err,
                    sd2.min_margin,peak_gb,s1b_sig,s1b_B,s1b_b14,
                    status);
        csv<<"QAM-FBT-v5,"<<kp<<","<<M<<","<<p<<","<<tau<<",S1b,"
           <<s1b_sig<<","<<s1b_tau<<","<<s1b_B<<","<<s1b_b14<<","
           <<seed<<","<<(1u<<logN)<<","<<logN<<","<<logQ<<","
           <<oc.latency_ms<<","<<sd2.max_abs_err<<","
           <<sd2.mean_abs_err<<","<<sd2.mismatch_count<<","
           <<sd2.min_margin<<","<<sd2.p01_margin<<","
           <<sd2.p05_margin<<","<<sd2.median_margin<<",0,0,"
           <<oc.ct_ct_mult<<","<<oc.ct_pt_mult<<","
           <<oc.eval_chebyshev_calls<<","
           <<oc.eval_chebyshev_degree_sum<<","<<peak_gb
           <<",0,<111,"<<status<<"\n";
        AppendOpCount("results/tables/T4_opcount_skeleton.csv",oc);
    }
    if(stop_b) std::printf("LUT-specific rotations > 0\n");
    if(stop_d) std::printf("S1b ledger desync\n");
    std::printf("\n%s\n", (any_fail||stop_b)?
        "RESULT=FAIL (decode/regression or LUT-specific rotation)":
        "RESULT=PASS (QAM-FBT k=8 both families exact, rot_lut=0)");
    return (any_fail||stop_b)?1:0;
}
