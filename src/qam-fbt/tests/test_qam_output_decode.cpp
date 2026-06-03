// test_qam_output_decode.cpp — output decode-rule unit tests.
// Verifies DecodeOutput (round / margin / match) and DecodeBatch
// aggregation (mismatch_count, max_abs_err, margin percentiles).

#include "../src/core/qam_output_decode.h"

#include <cmath>
#include <cstdio>
#include <vector>

using namespace qamfbt::core;

int main() {
    int fails=0;
    auto chk=[&](bool c,const char* w){
        if(!c){ fails++; std::printf("  FAIL: %s\n",w); } };

    // exact hit
    DecodeOne a=DecodeOutput(3.0,3);
    chk(a.decoded==3&&a.match&&a.abs_err==0.0&&
        std::fabs(a.margin-0.5)<1e-12,"exact 3.0->3");
    // small perturbation still rounds correctly, margin shrinks
    DecodeOne b=DecodeOutput(2.97,3);
    chk(b.decoded==3&&b.match&&std::fabs(b.abs_err-0.03)<1e-9&&
        std::fabs(b.margin-0.47)<1e-9,"2.97->3 margin 0.47");
    // over the threshold ⇒ mismatch
    DecodeOne d=DecodeOutput(3.6,3);
    chk(d.decoded==4&&!d.match&&std::fabs(d.abs_err-0.6)<1e-9,
        "3.6->4 mismatch");
    // exactly on threshold (margin 0)
    DecodeOne e=DecodeOutput(3.5,3);
    chk(std::fabs(e.margin)<1e-12,"3.5 margin 0");

    // batch
    std::vector<double> raw={0.01,1.02,4.98,7.0,2.4};
    std::vector<int>    exp={0,   1,   5,   7,  2};
    DecodeStats s=DecodeBatch(raw,exp);
    chk(s.n==5&&s.mismatch_count==0,"batch mm=0");
    chk(std::fabs(s.max_abs_err-0.4)<1e-9,"batch max_abs_err 0.4");
    // padding ignored: extra raw entries beyond expected.size()
    std::vector<double> raw2={0.0,1.0,9.9};
    std::vector<int>    exp2={0,1};
    DecodeStats s2=DecodeBatch(raw2,exp2);
    chk(s2.n==2&&s2.mismatch_count==0,"batch padding ignored");
    // a real mismatch
    DecodeStats s3=DecodeBatch({0.0,1.7},{0,1});
    chk(s3.mismatch_count==1,"batch one mismatch");

    std::printf("%s\n", fails==0?"RESULT=PASS":"RESULT=FAIL");
    return fails==0?0:1;
}
