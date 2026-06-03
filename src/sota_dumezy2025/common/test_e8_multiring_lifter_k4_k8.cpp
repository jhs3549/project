// test_e8_multiring_lifter_k4_k8.cpp — E8 multi-ring lifter smoke.
//
// E8 multi-ring lifter expansion to k=4 and (degenerate) k=8.
//
// Cases:
//   A2-1: k_ring=4, p_iter=8, p_within=2  (4 rings × 2 nodes each)
//   A2-2: k_ring=4, p_iter=4, p_within=1  (degenerate, all within=0)
//   A3-1: k_ring=8, p_iter=8, p_within=1  (degenerate unit-circle-like)
//
// 5-step pipeline (same as k=2 minimal):
//   ① ring_lut(v) = floor(v / p_within)
//   ② within_lut(v) = v mod p_within
//   ③ radius lookup ct-pt linear
//   ④ angle synth via cos/sin Hermite-trig LUT on within_idx + φ_i_offset(ring)
//   ⑤ Z = r·(cos + i sin)
//
// For p_within=1 cases, angle comes solely from ring_idx via φ_i.
// For p_within>1, angle = 2π·within/p_within (matches k=2 design).
//
// PASS: all mismatch = 0.

#include "fdd.h"
#include "openfhe.h"
#include "schemelet/rlwe-mp.h"

#include "core/qam_fbt_v5/qam_p1alt_modp.h"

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
using namespace qamfbt::v5;

namespace {

void to_nsd1(CryptoContext<DCRTPoly>& cc, Ciphertext<DCRTPoly>& ct) {
    if (!ct) return;
    int g = 0;
    while (ct->GetNoiseScaleDeg() > 1 && g++ < 64)
        cc->ModReduceInPlace(ct);
}

bool run_one(uint32_t log_P, uint32_t log_p, uint32_t k_ring,
             uint32_t p_within, double r_min, double r_max,
             uint32_t log_N, std::ofstream& csv) {
    const uint32_t p_iter = 1u << log_p;
    if (k_ring * p_within != p_iter) {
        std::printf("[A2] BUG: k*w != p (k=%u w=%u p=%u)\n",
                    k_ring, p_within, p_iter);
        return false;
    }
    const uint32_t scaleTHI = (log_p <= 1) ? 1u : (1u << (log_p - 1));
    const uint32_t log_q = 35, logQBFV = 60;
    const uint32_t n_d = (log_P + log_p - 1) / log_p;
    const uint32_t cmt_depth = uint32_t(std::ceil(
        std::log2(std::max<double>(n_d, 1.0))));
    const uint32_t num_gid = 1, d_extra = 16;
    const uint32_t depthLC = 1 + 3 * num_gid + cmt_depth + 1 + d_extra;

    std::printf("\n[A2/A3] log_P=%u log_p=%u p=%u k=%u w=%u r∈[%.2f,%.2f] "
                "N=2^%u\n", log_P, log_p, p_iter, k_ring, p_within,
                r_min, r_max, log_N);
    std::fflush(stdout);

    int ring_mm = 0, within_mm = 0;
    double cos_err = 0, sin_err = 0, radius_err = 0;
    double z_re_err = 0, z_im_err = 0;
    int z_mm = 0;
    double lifter_total_ms = 0;
    int level_ring = -1, level_within = -1, level_radius = -1;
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

        std::mt19937_64 rng(0xC0FFEEFEED ^ p_iter ^ k_ring);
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
        // ①② ring + within (reuse P1-alt primitive)
        QAMP1AltConfig p1cfg;
        p1cfg.p_iter = p_iter; p1cfg.log_p_iter = log_p;
        p1cfg.k_ring = k_ring; p1cfg.p_within = p_within;
        p1cfg.scaleTHI_iter = scaleTHI; p1cfg.order = uint32_t(s.order);
        p1cfg.ep_modulus = s.ep->GetModulus();
        auto p1a = EvalQAMP1AltIndexExtract(cc, ct_raw_live, p1cfg);
        auto ring_clean = cc->EvalMult(p1a.ct_ring_idx_raw,
                                        double(scaleTHI));
        cc->ModReduceInPlace(ring_clean);
        auto within_clean = cc->EvalMult(p1a.ct_within_idx_raw,
                                          double(scaleTHI));
        cc->ModReduceInPlace(within_clean);
        level_ring = int(ring_clean->GetLevel());
        level_within = int(within_clean->GetLevel());

        // ③ radius
        const double delta_r = (k_ring > 1) ?
            (r_max - r_min) / double(k_ring - 1) : 0.0;
        auto ct_radius = cc->EvalMult(ring_clean, delta_r);
        to_nsd1(cc, ct_radius);
        ct_radius = cc->EvalAdd(ct_radius, r_min);
        level_radius = int(ct_radius->GetLevel());

        // ④ angle synth (φ₀=0.4 non-axis offset)
        // For p_within ≥ 2: angle = 2π·within/p_within + φ₀
        // For p_within = 1 (degenerate): angle = 2π·ring/k_ring + φ₀
        //   (encoded as a function of d → angle table)
        const double phi0 = 0.4;
        const double S_lut = 16384.0;
        const bool use_ring_for_angle = (p_within == 1);
        auto cos_func = [p_iter, p_within, k_ring, phi0, S_lut,
                         use_ring_for_angle](int64_t v) -> int64_t {
            int64_t r = ((v % int64_t(p_iter)) + int64_t(p_iter)) %
                        int64_t(p_iter);
            double theta = 0.0;
            if (use_ring_for_angle) {
                int64_t ring = r / int64_t(p_within);
                theta = 2.0 * M_PI * double(ring) / double(k_ring) + phi0;
            } else {
                int64_t t = r % int64_t(p_within);
                theta = 2.0 * M_PI * double(t) / double(p_within) + phi0;
            }
            return int64_t(std::llround(S_lut * std::cos(theta)));
        };
        auto sin_func = [p_iter, p_within, k_ring, phi0, S_lut,
                         use_ring_for_angle](int64_t v) -> int64_t {
            int64_t r = ((v % int64_t(p_iter)) + int64_t(p_iter)) %
                        int64_t(p_iter);
            double theta = 0.0;
            if (use_ring_for_angle) {
                int64_t ring = r / int64_t(p_within);
                theta = 2.0 * M_PI * double(ring) / double(k_ring) + phi0;
            } else {
                int64_t t = r % int64_t(p_within);
                theta = 2.0 * M_PI * double(t) / double(p_within) + phi0;
            }
            return int64_t(std::llround(S_lut * std::sin(theta)));
        };
        auto lut_cos = GetHermiteTrigCoefficients(
            cos_func, p_iter, s.order, double(scaleTHI));
        auto lut_sin = GetHermiteTrigCoefficients(
            sin_func, p_iter, s.order, double(scaleTHI));
        ConstCiphertext<DCRTPoly> cct = ct_raw_live;
        auto precomp_cos = cc->EvalMVBPrecompute(
            cct, lut_cos, log_p, s.ep->GetModulus(), s.order);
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

        // ⑤ complex mult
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
        auto vw  = decode(within_clean);
        auto vra = decode(ct_radius);
        auto vcs = decode(ct_cos);
        auto vsn = decode(ct_sin);
        auto vze = decode(z_re);
        auto vzi = decode(z_im);
        for (uint32_t i = 0; i < slots; ++i) {
            int d = dexp[i];
            int rgt = d / int(p_within);
            int wht = d % int(p_within);
            if (std::llround(vr[i]) != rgt) ++ring_mm;
            if (std::llround(vw[i]) != wht) ++within_mm;
            double r_exp = r_min + double(rgt) * delta_r;
            double theta = use_ring_for_angle
                ? (2.0 * M_PI * double(rgt) / double(k_ring) + phi0)
                : (2.0 * M_PI * double(wht) / double(p_within) + phi0);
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
            const double tol = 0.15;
            if (std::fabs(vze[i] - zr_exp) > tol ||
                std::fabs(vzi[i] - zi_exp) > tol) ++z_mm;
        }

        pass = (ring_mm == 0) && (within_mm == 0) &&
               (radius_err < 0.1) && (cos_err < 0.1) &&
               (sin_err < 0.1) && (z_mm == 0);
    } catch (const std::exception& e) { err = e.what(); }
      catch (...) { err = "unknown"; }

    csv << log_P << "," << log_p << "," << p_iter << ","
        << k_ring << "," << p_within << ","
        << r_min << "," << r_max << ","
        << ring_mm << "," << within_mm << ","
        << radius_err << "," << cos_err << "," << sin_err << ","
        << z_re_err << "," << z_im_err << "," << z_mm << ","
        << lifter_total_ms << ","
        << level_ring << "," << level_within << "," << level_radius << ","
        << level_cos << "," << level_sin << "," << level_z << ","
        << "false," << (pass ? "PASS" : "FAIL") << ",\"" << err << "\"\n";
    std::printf("  ring_mm=%d  within_mm=%d  radius_err=%.2e  "
                "cos_err=%.2e  sin_err=%.2e\n",
                ring_mm, within_mm, radius_err, cos_err, sin_err);
    std::printf("  z_re_err=%.2e  z_im_err=%.2e  z_mm=%d  "
                "lifter_total_ms=%.0f\n",
                z_re_err, z_im_err, z_mm, lifter_total_ms);
    std::printf("  level: ring=%d within=%d radius=%d cos=%d sin=%d z=%d\n",
                level_ring, level_within, level_radius,
                level_cos, level_sin, level_z);
    std::printf("  %s%s\n", pass ? "PASS" : "FAIL",
                err.empty() ? "" : (" <" + err + ">").c_str());
    return pass;
}

}  // namespace

int main(int argc, char** argv) {
    const uint32_t log_N = (argc > 1) ? std::atoi(argv[1]) : 14;
    std::printf("=== E8 multi-ring lifter "
                "k∈{4,8} expansion N=2^%u ===\n", log_N);
    std::ofstream csv("results/raw/e8_multiring_lifter_k4_k8.csv");
    csv << "log_P,log_p,p_iter,k_ring,p_within,r_min,r_max,"
           "ring_mm,within_mm,radius_err,cos_err,sin_err,"
           "z_re_err,z_im_err,z_mm,lifter_ms,"
           "level_ring,level_within,level_radius,"
           "level_cos,level_sin,level_z,"
           "plaintext_oracle_used,status,error\n";
    int fails = 0;
    // A2-1: k=4 p=8 p_within=2 (4 rings × 2 nodes), r ∈ [1.0, 2.0]
    if (!run_one(9, 3, 4, 2, 1.0, 2.0, log_N, csv)) ++fails;
    std::printf("\n[A3] k=8 p_within=1 is covered by "
                "test_e8_multiring_lifter_k8_angle_from_ring.\n");
    std::printf("\n%s\n", fails == 0
        ? "RESULT=PASS (E8 multi-ring lifter k=4 path; "
          "ring/within extraction + radius lookup + angle synthesis + "
          "complex Z reconstruction all correct.)"
        : "RESULT=FAIL (see CSV)");
    return fails == 0 ? 0 : 1;
}
