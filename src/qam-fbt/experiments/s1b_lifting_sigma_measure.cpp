// s1b_lifting_sigma_measure.cpp — lifting-aware sigma_p measurement.
//
// Tap: encrypted real two-channel QAM coordinates at the EvalLUT input.
//   m → IntegerToQamNode → ideal z=(zre,zim)
//     → CKKS encode+Encrypt → Decrypt
//     → z_hat ; η = z_hat − z ; |η| = hypot(η_re,η_im)
//   σ_p = sqrt(mean |η|²)  over all M nodes × num_trials.
// Families: k=8 τ=0.10 (M=304) and k=8 τ=0.18 (M=230).
//
//  ./s1b_lifting_sigma_measure [logN=16][num_trials=10][mDep=60]
//   results/raw/s1b_lifting_sigma_samples.csv
//   results/raw/s1b_lifting_sigma_stats.csv
//   results/tables/T0_margin.csv  (append S1b rows)
//   results/tables/T5_isosec_ledger.csv (append S1b security rows)

#include "../src/core/constellation.h"
#include "../src/core/qam_lifting.h"
#include "../src/common/margin.h"
#include "openfhe.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <vector>

using namespace lbcrypto;
using namespace qamfbt::core;
using namespace qamfbt::common;

int main(int argc, char** argv) {
    const std::uint32_t logN = argc>1?std::atoi(argv[1]):16;
    const std::uint32_t NT   = argc>2?std::atoi(argv[2]):10;
    const std::uint32_t mDep = argc>3?std::atoi(argv[3]):60;
    const std::uint32_t kp=8;
    // Reportable-convention N for the area-law capacity number.
    const std::uint64_t Nrep = 1ull<<17;
    const std::uint32_t n_d = 4;
    const std::uint64_t logQ = 60ull + std::uint64_t(mDep)*50 + 60;
    std::printf("=== S1b lifting-aware σ_p "
                "(measure@logN=%u, trials=%u, B* @reportable "
                "N=2^17) ===\n", logN, NT);

    std::ofstream smp("results/raw/s1b_lifting_sigma_samples.csv");
    smp<<"family,tau,k,M,node_index,ring,angle,seed,eta_re,eta_im,"
         "eta_abs\n";
    std::ofstream st("results/raw/s1b_lifting_sigma_stats.csv");
    st<<"family,tau,k,M,trials,samples,tap,sigma_p,mean_abs_eta,"
        "max_abs_eta,p50_abs_eta,p90_abs_eta,p99_abs_eta,"
        "p999_abs_eta,tau_derived,B_star,B_star_gt_14,"
        "measure_N,reportable_N,logQ,reportable\n";
    std::ofstream t0("results/tables/T0_margin.csv", std::ios::app);
    std::ofstream t5("results/tables/T5_isosec_ledger.csv",
                     std::ios::app);

    struct Fam{const char* name;int taucode;};
    for(Fam F : std::vector<Fam>{{"A",10},{"B",18}}) {
        const double tau_fam=double(F.taucode)/100.0;
        ConstellationParams cp;
        cp.tau=tau_fam; cp.r_min=0.5; cp.r_bd=2.0;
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
        std::vector<double> zre(M),zim(M);
        std::vector<QamNode> nd(M);
        for(std::uint64_t m=0;m<M;m++){
            nd[m]=IntegerToQamNode(m,c);
            zre[m]=nd[m].zre; zim[m]=nd[m].zim;
        }
        std::uint32_t slots=1; while(slots<M) slots<<=1;
        std::vector<double> pre(slots,0.0),pim(slots,0.0);
        for(std::uint64_t m=0;m<M;m++){pre[m]=zre[m];pim[m]=zim[m];}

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
        auto kpr=cc->KeyGen();

        std::vector<double> all;            // |η| over all samples
        all.reserve(M*NT);
        double sumsq=0.0, sabs=0.0, maxe=0.0;
        for(std::uint32_t s=0;s<NT;s++){
            auto ptr=cc->MakeCKKSPackedPlaintext(pre,1,0,nullptr,
                                                 slots);
            auto pti=cc->MakeCKKSPackedPlaintext(pim,1,0,nullptr,
                                                 slots);
            auto ctr=cc->Encrypt(kpr.publicKey,ptr);
            auto cti=cc->Encrypt(kpr.publicKey,pti);
            Plaintext dr,di;
            cc->Decrypt(kpr.secretKey,ctr,&dr); dr->SetLength(slots);
            cc->Decrypt(kpr.secretKey,cti,&di); di->SetLength(slots);
            auto vr=dr->GetRealPackedValue();
            auto vi=di->GetRealPackedValue();
            for(std::uint64_t m=0;m<M;m++){
                double er=vr[m]-zre[m], ei=vi[m]-zim[m];
                double ea=std::hypot(er,ei);
                sumsq+=er*er+ei*ei; sabs+=ea;
                maxe=std::max(maxe,ea); all.push_back(ea);
                smp<<F.name<<","<<tau_fam<<","<<kp<<","<<M<<","<<m
                   <<","<<nd[m].ring<<","<<nd[m].t<<","<<s<<","<<er
                   <<","<<ei<<","<<ea<<"\n";
            }
        }
        const std::uint64_t NS=M*NT;
        const double sigma_p=std::sqrt(sumsq/double(NS));
        std::sort(all.begin(),all.end());
        auto pq=[&](double q){return all.empty()?0.0:
            all[std::min(all.size()-1,
                         std::size_t(q*all.size()))];};
        const double fpr=FprStar(Nrep,n_d);
        const double tau_d=DeriveTau(sigma_p,fpr,
                                     double(Nrep)/2.0*n_d);
        const double Bs=AreaLawBStar(2.0,0.5,1.0,1.0,tau_d);
        const bool b14=Bs>14.0;
        // This measurement context is recorded separately from the
        // reportable security rows.
        const bool reportable=false;

        std::printf("  family %s τ=%.2f k=8 M=%llu samples=%llu  "
                    "σ_p=%.4e mean|η|=%.4e max|η|=%.4e p99=%.4e "
                    "p999=%.4e\n",F.name,tau_fam,
                    (unsigned long long)M,(unsigned long long)NS,
                    sigma_p,sabs/double(NS),maxe,pq(0.99),pq(0.999));
        std::printf("  → τ=%.4e B*=%.2f B*>14=%d (Area-Law "
                    "@reportable N=2^17,n_d=4) reportable=%d\n",
                    tau_d,Bs,int(b14),int(reportable));

        st<<F.name<<","<<tau_fam<<","<<kp<<","<<M<<","<<NT<<","<<NS
          <<",EvalLUT_input_lift+enc,"<<sigma_p<<","
          <<sabs/double(NS)<<","<<maxe<<","<<pq(0.50)<<","<<pq(0.90)
          <<","<<pq(0.99)<<","<<pq(0.999)<<","<<tau_d<<","<<Bs<<","
          <<(b14?1:0)<<","<<(1u<<logN)<<","<<Nrep<<","<<logQ<<","
          <<(reportable?1:0)<<"\n";
        t0<<"S1b_"<<F.name<<"_k8_t"<<F.taucode
          <<",S1b_lifting_aware,"<<Nrep<<","<<logQ<<",<111,"
          <<"auxiliary_measurement,"<<sigma_p<<","<<tau_d<<","<<fpr
          <<",NA,NA,NA,NA,"<<Bs<<","<<(b14?1:0)<<","
          <<(reportable?1:0)
          <<",lifting-aware measurement; "
          <<"sigma_p=RMS|eta_z| at EvalLUT input; "
          <<"B* @reportable-N2^17 n_d4 conv (cf S1a 58.85)\n";
        t5<<"S1b_"<<F.name<<"_k8_t"<<F.taucode<<","<<(1u<<logN)
          <<","<<logN<<","<<logQ<<","<<logQ
          <<",sparse_ternary_hw192,<111,128,0,NA,"
          <<"lattice-estimator(ref-bound),6019056,S1b lifting-aware "
          <<"sigma measured @N2^16 logQ~"<<logQ
          <<"; reportable rows use the E1/E5 security anchors\n";
    }
    std::printf("\nRESULT=DONE (S1b σ_p measured both families)\n");
    return 0;
}
