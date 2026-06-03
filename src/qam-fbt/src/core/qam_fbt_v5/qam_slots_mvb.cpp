// qam_slots_mvb.cpp — QAM SlotsMVB implementation.
//
// SlotsMVB-style evaluator. CLEAN MODE (cfg.live_fdd_input=false) integrates
// QAM evaluator + multi-output sharing + FIXEDMANUAL alignment +
// re-extraction on a clean Enc(d) input. LIVE MODE uses qam_live_lifting.h
// for server-side lifting at the FDD seam.

#ifdef QAMFBT_WITH_OPENFHE

#include "qam_slots_mvb.h"
#include "qam_live_lifting.h"         // live-mode Stage B
#include "../qam_modeb_lift.h"        // clean-mode Stage B (Vandermonde lift)
#include "../angular_bkss.h"          // ChebSplitOf
#include "../angular_selector.h"      // Real2AngularCoeffs, BuildReal2AngularCoeffs
#include "../prewindow.h"             // BoundingPreWindow
#include "../radial_cardinal_gate.h"  // RadialCardinalGate

#include "math/hermite.h"             // AKP-style mod_p LUT

#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <stdexcept>
#include <vector>

namespace qamfbt::v5 {

using namespace lbcrypto;
using qamfbt::core::AngularSelector;
using qamfbt::core::BoundingPreWindow;
using qamfbt::core::BuildReal2AngularCoeffs;
using qamfbt::core::cdbl;
using qamfbt::core::ChebSplitOf;
using qamfbt::core::ChebSplit;
using qamfbt::core::EvalRadialCardinalPlain;
using qamfbt::core::MakeRadialCardinalGate;
using qamfbt::core::RadialCardinalGate;
using qamfbt::core::RadialGateMode;
using qamfbt::core::Real2AngularCoeffs;
using qamfbt::core::HomomorphicLiftDigitToQamPoint;
using qamfbt::core::ModeBLiftConfig;

namespace {

// FIXEDMANUAL-safe scale/level management helpers.
void to_nsd1(CryptoContext<DCRTPoly>& cc, Ciphertext<DCRTPoly>& ct) {
    if (!ct) return;
    int g = 0;
    while (ct->GetNoiseScaleDeg() > 1 && g++ < 64)
        cc->ModReduceInPlace(ct);
}
void align_lvl(CryptoContext<DCRTPoly>& cc,
               Ciphertext<DCRTPoly>& a, Ciphertext<DCRTPoly>& b) {
    if (!a || !b) return;
    to_nsd1(cc, a);
    to_nsd1(cc, b);
    std::size_t la = a->GetLevel(), lb = b->GetLevel();
    if (la < lb) cc->LevelReduceInPlace(a, nullptr, lb - la);
    else if (lb < la) cc->LevelReduceInPlace(b, nullptr, la - lb);
}

}  // namespace

QAMSlotsMVBOutputs EvalQAMSlotsMVB(
    CryptoContext<DCRTPoly> cc,
    const PrivateKey<DCRTPoly>& /*sk_diag*/,
    const Ciphertext<DCRTPoly>& ct_raw,
    const QAMSlotsMVBConfig& cfg) {

    QAMSlotsMVBOutputs out;
    const auto t_total = std::chrono::high_resolution_clock::now();
    const uint32_t p   = cfg.p_iter;
    const double   phi = cfg.phi0;

    // ─── Stage A: input check (level/scale recorded) ───
    const auto tA = std::chrono::high_resolution_clock::now();
    const int  in_level = int(ct_raw->GetLevel());
    out.stats.stageA_ms = std::chrono::duration<double, std::milli>(
        std::chrono::high_resolution_clock::now() - tA).count();

    // ─── Stage A2: internal AKP-style mod_p branch ──────────────────
    // When live_fdd_input=true, emit an FDD-update-compatible
    // ct_modp_for_update at lDec (the AKP-expected chain level) via a
    // single-LUT EvalMVBPrecompute+EvalMVBNoDecoding call. This branch
    // is AKP-style (Hermite-trig polynomial), NOT QAM-cardinal-derived.
    // It runs in parallel with the QAM δ branch so that one
    // EvalQAMSlotsMVB call produces both:
    //   * ct_modp_for_update (this Stage A2 output) — FDD update
    //   * ct_delta_for_cmt  (Stage D output below) — CMT selector
    // and ct_modp_for_check = Σ_k k·δ_k for cross-verification.
    if (cfg.live_fdd_input) {
        const auto tA2 = std::chrono::high_resolution_clock::now();
        const uint32_t sTHI = (cfg.live_scaleTHI != 0u)
                                  ? cfg.live_scaleTHI
                                  : ((cfg.log_p <= 1u) ? 1u :
                                       (1u << (cfg.log_p - 1)));
        const size_t   ord  = static_cast<size_t>(cfg.live_order);
        auto mod_func = [p](int64_t v) -> int64_t {
            int64_t r = ((v % int64_t(p)) + int64_t(p)) % int64_t(p);
            return r;
        };
        auto lut_modp = GetHermiteTrigCoefficients(
            mod_func, p, ord, static_cast<double>(sTHI));
        const auto tA2_pre = std::chrono::high_resolution_clock::now();
        ConstCiphertext<DCRTPoly> cct = ct_raw;
        auto precomp_modp = cc->EvalMVBPrecompute(
            cct, lut_modp, cfg.log_p, cfg.live_ep_modulus, ord);
        out.stats.akp_style_modp_precompute_ms =
            std::chrono::duration<double, std::milli>(
                std::chrono::high_resolution_clock::now() - tA2_pre).count();
        const auto tA2_eval = std::chrono::high_resolution_clock::now();
        out.ct_modp_for_update = cc->EvalMVBNoDecoding(
            precomp_modp, lut_modp, cfg.log_p, ord);
        out.stats.akp_style_modp_eval_ms =
            std::chrono::duration<double, std::milli>(
                std::chrono::high_resolution_clock::now() - tA2_eval).count();
        out.stats.modp_for_update_level =
            int(out.ct_modp_for_update->GetLevel());
        out.stats.akp_style_modp_total_ms =
            std::chrono::duration<double, std::milli>(
                std::chrono::high_resolution_clock::now() - tA2).count();
    }

    // ─── Stage B: server-side lifting → (ct_cos, ct_sin) ───
    const auto tB = std::chrono::high_resolution_clock::now();
    Ciphertext<DCRTPoly> ct_cos, ct_sin;
    if (cfg.live_fdd_input) {
        // Live FDD interface server-side lifting.
        // via OpenFHE EvalMVB ×2 (cos/sin Hermite-trig LUT). Single
        // within-ring extraction covers the single-ring (k=1) case.
        auto lifted = EvalQAMLiveLifting(cc, ct_raw, cfg);
        ct_cos = lifted.ct_cos;
        ct_sin = lifted.ct_sin;
        out.stats.lift_levels = int(ct_cos->GetLevel()) - in_level;
        if (cfg.b5_fixedmanual_bridge) {
            to_nsd1(cc, ct_cos); to_nsd1(cc, ct_sin);
        }
    } else {
        // Clean Enc(d) mode: use the Mode-B Vandermonde lift for the
        // clean-input contract.
        ModeBLiftConfig mbcfg;
        mbcfg.use_fixedmanual_bridge = cfg.b5_fixedmanual_bridge;
        mbcfg.align_output_levels   = cfg.align_output_levels;
        auto lifted = HomomorphicLiftDigitToQamPoint(
            cc, ct_raw, p, phi, mbcfg);
        ct_cos = lifted.ct_cos;
        ct_sin = lifted.ct_sin;
        out.stats.lift_levels = lifted.levels_used;
    }
    if (cfg.b5_fixedmanual_bridge) align_lvl(cc, ct_cos, ct_sin);
    out.stats.stageB_ms = std::chrono::duration<double, std::milli>(
        std::chrono::high_resolution_clock::now() - tB).count();

    // ─── Stage C: shared QAM bases (per-ring; built ONCE for all p+1 LUTs) ───
    const auto tC = std::chrono::high_resolution_clock::now();

    // Resolve constellation. Single-ring uses r={1}, n={p}, phi={phi0}.
    // Multi-ring uses caller-supplied vectors with Σ n_i == p.
    const bool multi_ring = (cfg.k_rings > 1u);
    const uint32_t k = multi_ring ? cfg.k_rings : 1u;
    std::vector<double>   r;
    std::vector<uint32_t> n;
    std::vector<double>   phi_v;
    if (multi_ring) {
        if (cfg.rings_radii.size() != cfg.k_rings ||
            cfg.rings_n.size()     != cfg.k_rings ||
            cfg.rings_phi.size()   != cfg.k_rings) {
            throw std::invalid_argument(
                "EvalQAMSlotsMVB: multi-ring rings_{radii,n,phi} vectors "
                "must each have length k_rings");
        }
        uint32_t M_sum = 0;
        for (uint32_t i = 0; i < cfg.k_rings; ++i) M_sum += cfg.rings_n[i];
        if (M_sum != p) {
            throw std::invalid_argument(
                "EvalQAMSlotsMVB: Σ rings_n[i] must equal p_iter");
        }
        r     = cfg.rings_radii;
        n     = cfg.rings_n;
        phi_v = cfg.rings_phi;
    } else {
        r     = {1.0};
        n     = {p};
        phi_v = {phi};
    }

    // Cumulative offset O_j = n_1 + ... + n_j; global digit d = O_{i-1} + t.
    std::vector<uint32_t> O(k + 1, 0u);
    for (uint32_t i = 0; i < k; ++i) O[i + 1] = O[i] + n[i];

    auto cc2 = cc->EvalMult(ct_cos, ct_cos);
    if (cfg.b5_fixedmanual_bridge) to_nsd1(cc, cc2);
    auto si2 = cc->EvalMult(ct_sin, ct_sin);
    if (cfg.b5_fixedmanual_bridge) to_nsd1(cc, si2);
    if (cfg.b5_fixedmanual_bridge) align_lvl(cc, cc2, si2);
    auto ctabs2 = cc->EvalAdd(cc2, si2);

    // Per-ring shared structures.
    std::vector<BoundingPreWindow>   Hwin;
    std::vector<RadialCardinalGate>  G_per_ring;
    std::vector<Ciphertext<DCRTPoly>> cw_per_ring, sw_per_ring, Gi_per_ring;
    std::vector<std::vector<Ciphertext<DCRTPoly>>> T_per_ring;
    Hwin.reserve(k);
    G_per_ring.reserve(k);
    cw_per_ring.resize(k);
    sw_per_ring.resize(k);
    Gi_per_ring.resize(k);
    T_per_ring.resize(k);

    const uint32_t dH = std::max<uint32_t>(k - 1u, 5u);
    const double r_max = *std::max_element(r.begin(), r.end());
    const double xmx   = r_max * r_max;
    const double xlo   = 0.0;
    const double xhi   = xmx * 1.10;
    // For multi-ring, G_i must distinguish all r_j² in [r_min², r_max²].
    const double r_min  = *std::min_element(r.begin(), r.end());
    const double r_min2 = r_min * r_min;
    const double gxlo   = multi_ring ? (r_min2 * 0.9) : (xmx * 0.9);
    const double gxhi   = multi_ring ? (xmx * 1.1)    : (xmx * 1.1);
    uint32_t gdeg_max  = 0;

    for (uint32_t i = 0; i < k; ++i) {
        Hwin.emplace_back(r, i, 0.05);
        G_per_ring.push_back(MakeRadialCardinalGate(
            r, int(i), RadialGateMode::HermiteCardinal));
        gdeg_max = std::max(gdeg_max,
                            uint32_t(G_per_ring.back().degree));

        // Hi prewindow for ring i.
        auto ab = ctabs2;
        if (cfg.b5_fixedmanual_bridge) to_nsd1(cc, ab);
        auto hf = [&Hwin, i](double x) { return Hwin[i].Eval(x); };
        auto Hi = cc->EvalChebyshevFunction(hf, ab, xlo, xhi, dH);
        if (cfg.b5_fixedmanual_bridge) to_nsd1(cc, Hi);

        // Windowed coords on ring i: cw_i = Hi · (cos / r_i),
        //                             sw_i = Hi · (sin / r_i).
        const double inv_r = 1.0 / r[i];
        auto cre = cc->EvalMult(ct_cos, inv_r);
        if (cfg.b5_fixedmanual_bridge) to_nsd1(cc, cre);
        auto sre = cc->EvalMult(ct_sin, inv_r);
        if (cfg.b5_fixedmanual_bridge) to_nsd1(cc, sre);

        auto hi_re = Hi, hi_im = Hi, are = cre, aim = sre;
        if (cfg.b5_fixedmanual_bridge) align_lvl(cc, hi_re, are);
        cw_per_ring[i] = cc->EvalMult(hi_re, are);
        if (cfg.b5_fixedmanual_bridge) to_nsd1(cc, cw_per_ring[i]);
        if (cfg.b5_fixedmanual_bridge) align_lvl(cc, hi_im, aim);
        sw_per_ring[i] = cc->EvalMult(hi_im, aim);
        if (cfg.b5_fixedmanual_bridge) to_nsd1(cc, sw_per_ring[i]);

        // BKSS shared T-basis for ring i, degree n_i - 1.
        const uint32_t d2_i = (n[i] >= 1u) ? (n[i] - 1u) : 0u;
        auto& T_i = T_per_ring[i];
        T_i.assign(std::size_t(d2_i) + 1, Ciphertext<DCRTPoly>{});
        if (d2_i >= 1u) T_i[1] = cw_per_ring[i];
        for (uint32_t kk = 2; kk <= d2_i; ++kk) {
            ChebSplit s = ChebSplitOf(kk);
            auto pp = T_i[s.p], qq = T_i[s.q];
            if (cfg.b5_fixedmanual_bridge) align_lvl(cc, pp, qq);
            auto prod = cc->EvalMult(pp, qq);
            if (cfg.b5_fixedmanual_bridge) to_nsd1(cc, prod);
            auto two = cc->EvalMult(prod, 2.0);
            if (cfg.b5_fixedmanual_bridge) to_nsd1(cc, two);
            if (s.d == 0) {
                T_i[kk] = cc->EvalSub(two, 1.0);
            } else {
                auto cwl = cw_per_ring[i];
                if (cfg.b5_fixedmanual_bridge) align_lvl(cc, two, cwl);
                T_i[kk] = cc->EvalSub(two, cwl);
            }
            if (cfg.b5_fixedmanual_bridge) to_nsd1(cc, T_i[kk]);
        }

        // Gi (Hermite cardinal radial gate) for ring i over the global
        // [r_min², r_max²] range — distinguishes r_i² from all other r_j².
        auto gab = ctabs2;
        if (cfg.b5_fixedmanual_bridge) to_nsd1(cc, gab);
        const RadialCardinalGate& G_ref = G_per_ring[i];
        const uint32_t gdeg_i = uint32_t(G_ref.degree);
        auto gf = [&G_ref](double x) {
            return EvalRadialCardinalPlain(x, G_ref);
        };
        Gi_per_ring[i] =
            cc->EvalChebyshevFunction(gf, gab, gxlo, gxhi, gdeg_i);
        if (cfg.b5_fixedmanual_bridge) to_nsd1(cc, Gi_per_ring[i]);
    }
    out.stats.stageC_ms = std::chrono::duration<double, std::milli>(
        std::chrono::high_resolution_clock::now() - tC).count();

    // ─── Stage D: multi-output sharing — p δ_k lincombs over k rings ───
    // For each ring i and within-index t ∈ [0, n_i):
    //   global d   = O_{i-1} + t
    //   tgt_i[t']  = 1[t' == t]  (within ring i)
    //   PT_i, PU_i = lincombs of AngularSelector(r_i, n_i, phi_i, tgt_i)
    //                            on T-basis T_i.
    //   term_{i,t} = G_i · (PT_i − sw_i · PU_i)
    //   ct_delta[d] = term_{i,t}
    // Other rings contribute 0 by virtue of tgt=0; this avoids redundant
    // cross-evaluation. The radial gate G_i provides off-ring suppression.
    const auto tD = std::chrono::high_resolution_clock::now();

    auto lincomb_ring = [&](const std::vector<double>& cf,
                            const std::vector<Ciphertext<DCRTPoly>>& T_i,
                            const Ciphertext<DCRTPoly>& cw_i,
                            uint32_t d2_i) -> Ciphertext<DCRTPoly> {
        Ciphertext<DCRTPoly> acc;
        bool started = false;
        for (std::size_t kk = 1; kk < cf.size(); ++kk) {
            if (kk > d2_i) break;
            auto tm = cc->EvalMult(T_i[kk], cf[kk]);
            if (cfg.b5_fixedmanual_bridge) to_nsd1(cc, tm);
            if (started) {
                if (cfg.b5_fixedmanual_bridge) align_lvl(cc, acc, tm);
                acc = cc->EvalAdd(acc, tm);
            } else { acc = tm; started = true; }
        }
        if (!started) acc = cc->EvalMult(cw_i, 0.0);
        if (!cf.empty()) {
            if (cfg.b5_fixedmanual_bridge) to_nsd1(cc, acc);
            acc = cc->EvalAdd(acc, cf[0]);
        }
        return acc;
    };

    out.ct_delta.assign(p, Ciphertext<DCRTPoly>{});
    for (uint32_t i = 0; i < k; ++i) {
        const auto& T_i  = T_per_ring[i];
        const auto& sw_i = sw_per_ring[i];
        const auto& Gi_i = Gi_per_ring[i];
        const auto& cw_i = cw_per_ring[i];
        const uint32_t d2_i = (n[i] >= 1u) ? (n[i] - 1u) : 0u;
        for (uint32_t t = 0; t < n[i]; ++t) {
            const uint32_t d_global = O[i] + t;
            // tgt[t']: unit vector at within-ring position t.
            std::vector<cdbl> tgt(n[i]);
            for (uint32_t tp = 0; tp < n[i]; ++tp) {
                tgt[tp] = cdbl(tp == t ? 1.0 : 0.0, 0.0);
            }
            AngularSelector A(r[i], n[i], phi_v[i], tgt);
            Real2AngularCoeffs co = BuildReal2AngularCoeffs(A.beta());
            auto PT = lincomb_ring(co.t_coeffs, T_i, cw_i, d2_i);
            auto PU = lincomb_ring(co.pu_in_T, T_i, cw_i, d2_i);
            auto swl = sw_i->Clone();
            auto PUl = PU;
            if (cfg.b5_fixedmanual_bridge) align_lvl(cc, swl, PUl);
            auto sU = cc->EvalMult(swl, PUl);
            if (cfg.b5_fixedmanual_bridge) to_nsd1(cc, sU);
            auto a1 = PT, b1 = sU;
            if (cfg.b5_fixedmanual_bridge) align_lvl(cc, a1, b1);
            auto Ai = cc->EvalSub(a1, b1);
            auto Gi_local = Gi_i->Clone();
            if (cfg.b5_fixedmanual_bridge) align_lvl(cc, Gi_local, Ai);
            auto term = cc->EvalMult(Gi_local, Ai);
            if (cfg.b5_fixedmanual_bridge) to_nsd1(cc, term);
            out.ct_delta[d_global] = term;
        }
    }
    (void)gdeg_max;

    // mod_p(d) = Σ_k k · δ_k(d) via pure CT+CT EvalAdds only. Avoids the
    // AngularSelector pure-mod_p branch whose constant cf[0]=(p−1)/2 ≥ 0.5
    // wraps modulo the bottom-level prime in the FBT context (scaleMod=
    // log_q ≈ 35). CT+CT EvalAdd has no wrap-prone scalar encoding.
    // Requires enough depthLC headroom that the output level keeps ≥2
    // primes alive — single-prime EvalAdd can corrupt slot values ≥0.5.
    out.ct_modp = nullptr;
    for (uint32_t kk = 1; kk < p; ++kk) {
        for (uint32_t rep = 0; rep < kk; ++rep) {
            if (!out.ct_modp) {
                out.ct_modp = out.ct_delta[kk]->Clone();
            } else {
                out.ct_modp = cc->EvalAdd(out.ct_modp, out.ct_delta[kk]);
            }
        }
    }
    if (!out.ct_modp) {
        // p_iter == 1 degenerate case
        out.ct_modp = cc->EvalMult(out.ct_delta[0], 0.0);
    }
    out.stats.stageD_ms = std::chrono::duration<double, std::milli>(
        std::chrono::high_resolution_clock::now() - tD).count();

    // ─── Stage E: Re-extract / slot-form output ───
    // The Real2AngularCoeffs construction already yields a real-valued
    // angular selector A_i(c, s) on each ring node. No extra conjugation
    // needed for the single-ring case (G_i·A_i is already real). For
    // multi-ring, Re extraction would happen here.
    const auto tE = std::chrono::high_resolution_clock::now();
    out.stats.stageE_ms = std::chrono::duration<double, std::milli>(
        std::chrono::high_resolution_clock::now() - tE).count();

    out.stats.final_level = int(out.ct_modp->GetLevel());
    out.stats.final_nsd   = int(out.ct_modp->GetNoiseScaleDeg());
    out.stats.qam_levels  = out.stats.final_level - in_level
                          - out.stats.lift_levels;
    out.stats.total_ms = std::chrono::duration<double, std::milli>(
        std::chrono::high_resolution_clock::now() - t_total).count();
    return out;
}

}  // namespace qamfbt::v5

#endif  // QAMFBT_WITH_OPENFHE
