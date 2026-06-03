// test_e8_multiring_lifter_k8_angle_from_ring.cpp — E8 k=8 lifter.
//
// k=8 multi-ring lifter using ANGLE-FROM-RING design (skip within branch).
// k_ring = p_iter, p_within = 1 (degenerate). ring_idx = d directly.
//
//   ring_idx(d) = d                                       (= mod_p LUT)
//   theta(d)    = 2π · d / k_ring + φ₀
//   radius(d)   = r_min + d · (r_max - r_min) / (k_ring-1)
//   Z(d)        = radius · (cos θ + i sin θ)
//
// 4-step pipeline (no within MVB):
//   ① ring_idx extraction (mod_p LUT)
//   ② radius lookup (ct-pt linear)
//   ③ cos/sin LUT on d
//   ④ complex mult Z = r·(cos + i sin)
//
// PASS: ring_idx_mm = z_mm = 0.

#include "fdd.h"
#include "openfhe.h"
#include "schemelet/rlwe-mp.h"

#include "math/hermite.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <random>
#include <string>
#include <vector>

using namespace lbcrypto;
using namespace dumezy2025;

namespace {

void to_nsd1(CryptoContext<DCRTPoly>& cc, Ciphertext<DCRTPoly>& ct) {
    if (!ct) return;
    int g = 0;
    while (ct->GetNoiseScaleDeg() > 1 && g++ < 64)
        cc->ModReduceInPlace(ct);
}

bool run_one(uint32_t log_P, uint32_t log_p,
             double r_min, double r_max,
             uint32_t log_N, std::ofstream& csv) {
    const uint32_t p_iter = 1u << log_p;
    const uint32_t k_ring = p_iter;  // angle-from-ring: all rings, no within
    const uint32_t p_within = 1;
    const uint32_t scaleTHI = (log_p <= 1) ? 1u : (1u << (log_p - 1));
    const uint32_t log_q = 35, logQBFV = 60;
    const uint32_t n_d = (log_P + log_p - 1) / log_p;
    const uint32_t cmt_depth = uint32_t(std::ceil(
        std::log2(std::max<double>(n_d, 1.0))));
    const uint32_t num_gid = 1, d_extra = 16;
    const uint32_t depthLC = 1 + 3 * num_gid + cmt_depth + 1 + d_extra;

    std::printf("\n[A3 k=%u angle-from-ring] log_P=%u log_p=%u p=%u "
                "r∈[%.2f,%.2f] N=2^%u\n",
                k_ring, log_P, log_p, p_iter, r_min, r_max, log_N);
    std::fflush(stdout);

    int ring_mm = 0;
    double cos_err = 0, sin_err = 0, radius_err = 0;
    double z_re_err = 0, z_im_err = 0;
    int z_mm = 0;
    double lifter_total_ms = 0;
    int level_ring = -1, level_radius = -1;
    int level_cos = -1, level_sin = -1, level_z = -1;
    std::string err;
    bool pass = false;
    try {
        GeneralFBTSetup s = make_general_fbt_setup(
            log_P, log_p, log_q, log_N, logQBFV, depthLC, 0, 0, false);
        auto cc = s.cc;
        const uint32_t slots = s.numSlotsCKKS;
        const uint32_t numRLWE = s.numSlots;
        const BigInteger PIn = s.PInput;
        const uint64_t P = PIn.ConvertToDouble();

        std::mt19937_64 rng(0xC0FFEEFEED ^ p_iter ^ k_ring ^ 0xA3);
        std::uniform_int_distribution<int64_t> dx(0, int64_t(P) - 1);
        std::vector<int64_t> x(numRLWE);
        for (auto& v : x) v = dx(rng);

        auto ctxtBFV = SchemeletRLWEMP::EncryptCoeff(
            x, s.QBFVInit, PIn, s.kp.secretKey, s.ep, s.bitReverse);
        SchemeletRLWEMP::ModSwitch(ctxtBFV, s.Q, s.QBFVInit);
        BigInteger Q = s.Q;
        auto encDig = ctxtBFV;
        encDig[0].SwitchModulus(s.Bigq, 1, 0, 0);
        encDig[1].SwitchModulus(s.Bigq, 1, 0, 0);
        if (Q < s.Bigq) {
            BigInteger ratio = s.Bigq / Q;
            encDig[0] = encDig[0] * ratio;
            encDig[1] = encDig[1] * ratio;
        }
        auto ct_raw_live = SchemeletRLWEMP::convert(
            *cc, encDig, s.kp.publicKey, s.Bigq, s.numSlotsCKKS, s.depth);

        const auto t_lift = std::chrono::high_resolution_clock::now();

        // ① ring_idx = d via mod_p LUT (identity on Z_p_iter)
        auto ring_func = [p_iter](int64_t v) -> int64_t {
            return ((v % int64_t(p_iter)) + int64_t(p_iter)) %
                   int64_t(p_iter);
        };
        auto ring_lut = GetHermiteTrigCoefficients(
            ring_func, p_iter, s.order, double(scaleTHI));
        ConstCiphertext<DCRTPoly> cct_r = ct_raw_live;
        auto precomp_ring = cc->EvalMVBPrecompute(
            cct_r, ring_lut, log_p, s.ep->GetModulus(), s.order);
        auto ct_ring_raw = cc->EvalMVBNoDecoding(
            precomp_ring, ring_lut, log_p, s.order);
        auto ring_clean = cc->EvalMult(ct_ring_raw, double(scaleTHI));
        cc->ModReduceInPlace(ring_clean);
        level_ring = int(ring_clean->GetLevel());

        // ② radius(ring_idx) = r_min + ring_idx · Δr
        const double delta_r = (k_ring > 1) ?
            (r_max - r_min) / double(k_ring - 1) : 0.0;
        auto ct_radius = cc->EvalMult(ring_clean, delta_r);
        to_nsd1(cc, ct_radius);
        ct_radius = cc->EvalAdd(ct_radius, r_min);
        level_radius = int(ct_radius->GetLevel());

        // ③ cos/sin LUT on d (= ring_idx)
        const double phi0 = 0.4;
        const double S_lut = 16384.0;
        auto cos_func = [p_iter, k_ring, phi0, S_lut](int64_t v) -> int64_t {
            int64_t r = ((v % int64_t(p_iter)) + int64_t(p_iter)) %
                        int64_t(p_iter);
            double theta = 2.0 * M_PI * double(r) / double(k_ring) + phi0;
            return int64_t(std::llround(S_lut * std::cos(theta)));
        };
        auto sin_func = [p_iter, k_ring, phi0, S_lut](int64_t v) -> int64_t {
            int64_t r = ((v % int64_t(p_iter)) + int64_t(p_iter)) %
                        int64_t(p_iter);
            double theta = 2.0 * M_PI * double(r) / double(k_ring) + phi0;
            return int64_t(std::llround(S_lut * std::sin(theta)));
        };
        auto lut_cos = GetHermiteTrigCoefficients(
            cos_func, p_iter, s.order, double(scaleTHI));
        auto lut_sin = GetHermiteTrigCoefficients(
            sin_func, p_iter, s.order, double(scaleTHI));
        ConstCiphertext<DCRTPoly> cct_c = ct_raw_live;
        auto precomp_cos = cc->EvalMVBPrecompute(
            cct_c, lut_cos, log_p, s.ep->GetModulus(), s.order);
        auto ct_cos_raw = cc->EvalMVBNoDecoding(
            precomp_cos, lut_cos, log_p, s.order);
        ConstCiphertext<DCRTPoly> cct_s = ct_raw_live;
        auto precomp_sin = cc->EvalMVBPrecompute(
            cct_s, lut_sin, log_p, s.ep->GetModulus(), s.order);
        auto ct_sin_raw = cc->EvalMVBNoDecoding(
            precomp_sin, lut_sin, log_p, s.order);
        const double recover = double(scaleTHI) / S_lut;
        auto ct_cos = cc->EvalMult(ct_cos_raw, recover);
        to_nsd1(cc, ct_cos);
        auto ct_sin = cc->EvalMult(ct_sin_raw, recover);
        to_nsd1(cc, ct_sin);
        level_cos = int(ct_cos->GetLevel());
        level_sin = int(ct_sin->GetLevel());

        // ④ Z = radius · (cos + i sin)
        {
            auto rad = ct_radius;
            if (rad->GetLevel() < ct_cos->GetLevel())
                cc->LevelReduceInPlace(rad, nullptr,
                    ct_cos->GetLevel() - rad->GetLevel());
            else if (ct_cos->GetLevel() < rad->GetLevel())
                cc->LevelReduceInPlace(ct_cos, nullptr,
                    rad->GetLevel() - ct_cos->GetLevel());
            ct_radius = rad;
        }
        auto z_re = cc->EvalMult(ct_radius, ct_cos);
        to_nsd1(cc, z_re);
        {
            auto rad = ct_radius;
            if (rad->GetLevel() < ct_sin->GetLevel())
                cc->LevelReduceInPlace(rad, nullptr,
                    ct_sin->GetLevel() - rad->GetLevel());
            else if (ct_sin->GetLevel() < rad->GetLevel())
                cc->LevelReduceInPlace(ct_sin, nullptr,
                    rad->GetLevel() - ct_sin->GetLevel());
            ct_radius = rad;
        }
        auto z_im = cc->EvalMult(ct_radius, ct_sin);
        to_nsd1(cc, z_im);
        level_z = int(z_re->GetLevel());

        lifter_total_ms =
            std::chrono::duration<double, std::milli>(
                std::chrono::high_resolution_clock::now() - t_lift).count();

        // Verify
        std::vector<int> dexp(slots);
        for (uint32_t i = 0; i < slots; ++i)
            dexp[i] = int(((x[i % numRLWE] % int64_t(p_iter)) +
                            int64_t(p_iter)) % int64_t(p_iter));

        auto decode = [&](Ciphertext<DCRTPoly>& ct) {
            Plaintext o; cc->Decrypt(s.kp.secretKey, ct, &o);
            o->SetLength(slots);
            return o->GetRealPackedValue();
        };
        auto vr  = decode(ring_clean);
        auto vra = decode(ct_radius);
        auto vcs = decode(ct_cos);
        auto vsn = decode(ct_sin);
        auto vze = decode(z_re);
        auto vzi = decode(z_im);
        for (uint32_t i = 0; i < slots; ++i) {
            int d = dexp[i];
            if (std::llround(vr[i]) != d) ++ring_mm;
            double r_exp = r_min + double(d) * delta_r;
            double theta = 2.0 * M_PI * double(d) / double(k_ring) + phi0;
            double cos_exp = std::cos(theta);
            double sin_exp = std::sin(theta);
            double zr_exp = r_exp * cos_exp;
            double zi_exp = r_exp * sin_exp;
            radius_err = std::fmax(radius_err,
                                    std::fabs(vra[i] - r_exp));
            cos_err    = std::fmax(cos_err,
                                    std::fabs(vcs[i] - cos_exp));
            sin_err    = std::fmax(sin_err,
                                    std::fabs(vsn[i] - sin_exp));
            z_re_err   = std::fmax(z_re_err,
                                    std::fabs(vze[i] - zr_exp));
            z_im_err   = std::fmax(z_im_err,
                                    std::fabs(vzi[i] - zi_exp));
            const double tol = 0.2;
            if (std::fabs(vze[i] - zr_exp) > tol ||
                std::fabs(vzi[i] - zi_exp) > tol) ++z_mm;
        }
        pass = (ring_mm == 0) && (radius_err < 0.1) &&
               (cos_err < 0.1) && (sin_err < 0.1) && (z_mm == 0);
    } catch (const std::exception& e) { err = e.what(); }
      catch (...) { err = "unknown"; }

    csv << log_P << "," << log_p << "," << p_iter << ","
        << k_ring << "," << p_within << ","
        << "ring," << r_min << "," << r_max << ","
        << ring_mm << ",false,"  // within_branch_used=false
        << radius_err << "," << cos_err << "," << sin_err << ","
        << z_re_err << "," << z_im_err << "," << z_mm << ","
        << lifter_total_ms << ","
        << level_ring << "," << level_radius << ","
        << level_cos << "," << level_sin << "," << level_z << ","
        << "false," << (pass ? "PASS" : "FAIL") << ",\"" << err << "\"\n";
    std::printf("  ring_mm=%d  radius_err=%.2e  cos_err=%.2e  "
                "sin_err=%.2e\n",
                ring_mm, radius_err, cos_err, sin_err);
    std::printf("  z_re_err=%.2e  z_im_err=%.2e  z_mm=%d  "
                "lifter_total_ms=%.0f\n",
                z_re_err, z_im_err, z_mm, lifter_total_ms);
    std::printf("  level: ring=%d radius=%d cos=%d sin=%d z=%d\n",
                level_ring, level_radius, level_cos, level_sin,
                level_z);
    std::printf("  %s%s\n", pass ? "PASS" : "FAIL",
                err.empty() ? "" : (" <" + err + ">").c_str());
    return pass;
}

}  // namespace

int main(int argc, char** argv) {
    const uint32_t log_N = (argc > 1) ? std::atoi(argv[1]) : 14;
    std::printf("=== E8 k=8 angle-from-ring lifter "
                "(within branch SKIPPED) N=2^%u ===\n", log_N);
    std::ofstream csv("results/raw/e8_k8_angle_from_ring_lifter.csv");
    csv << "log_P,log_p,p_iter,k_ring,p_within,angle_source,r_min,r_max,"
           "ring_idx_mm,within_branch_used,"
           "radius_err,cos_err,sin_err,z_re_err,z_im_err,z_mm,"
           "lifter_ms,level_ring,level_radius,"
           "level_cos,level_sin,level_z,"
           "plaintext_oracle_used,status,error\n";
    int fails = 0;
    // A3-1: k=8 p=8, k_ring=8, p_within=1
    if (!run_one(9, 3, 1.0, 2.0, log_N, csv)) ++fails;
    std::printf("\n%s\n", fails == 0
        ? "RESULT=PASS (E8 k=8 angle-from-ring lifter "
          "(no within branch) — ring extraction + radius + cos/sin + Z "
          "all correct. unit-circle-like k=8 constellation reachable.)"
        : "RESULT=FAIL (A3 k=8 angle-from-ring)");
    return fails == 0 ? 0 : 1;
}
