// fdd_mvb_backend.cpp — backend selector implementation.
//
// AKP path mirrors dumezy2025::FDD_general lines 438-484 (per-iter
// MVB precompute + p_iter+1 LUT loop + calibration).
// QAM paths keep the P1-alt FDD-update form and delegate the delta branch
// to qamfbt::v5::EvalQAMSlotsMVB(live_fdd_input=true).

#ifdef QAMFBT_WITH_OPENFHE

#include "fdd_mvb_backend.h"
#include "op_counter.h"

#include "core/qam_fbt_v5/qam_slots_mvb.h"
#include "core/qam_fbt_v5/qam_p1alt_modp.h"

#include "math/hermite.h"
#include "schemelet/rlwe-mp.h"

#include <chrono>
#include <cmath>

namespace dumezy2025 {

using namespace lbcrypto;

namespace {

// Per-iter LUT set builder (mirrors fdd.cpp build_lut_set lambda).
std::vector<std::vector<std::complex<double>>> build_iter_lut_set(
    uint32_t log_p_iter, size_t order) {
    const uint32_t p_iter = 1u << log_p_iter;
    const uint32_t scaleTHI_iter =
        (log_p_iter <= 1) ? 1u : (1u << (log_p_iter - 1));
    std::vector<std::vector<std::complex<double>>> lut;
    lut.reserve(p_iter + 1);
    auto mod_func = [p_iter](int64_t v) -> int64_t {
        int64_t r = ((v % int64_t(p_iter)) + int64_t(p_iter)) %
                    int64_t(p_iter);
        return r;
    };
    lut.push_back(GetHermiteTrigCoefficients(
        mod_func, p_iter, order, double(scaleTHI_iter)));
    for (uint32_t k = 0; k < p_iter; ++k) {
        auto dfn = [p_iter, k](int64_t v) -> int64_t {
            int64_t r = ((v % int64_t(p_iter)) + int64_t(p_iter)) %
                        int64_t(p_iter);
            return (r == int64_t(k)) ? 1 : 0;
        };
        lut.push_back(GetHermiteTrigCoefficients(
            dfn, p_iter, order, double(scaleTHI_iter)));
    }
    size_t max_len = 0;
    for (const auto& c : lut)
        if (c.size() > max_len) max_len = c.size();
    for (auto& c : lut)
        c.resize(max_len, std::complex<double>(0.0, 0.0));
    return lut;
}

}  // namespace

FDDMVBBackendOutputs EvalFDDMVBBackend(
    const GeneralFBTSetup&             setup,
    const Ciphertext<DCRTPoly>&        ct_raw_live,
    const FDDMVBBackendConfig&         cfg,
    FDDMVBBackend                       backend) {

    FDDMVBBackendOutputs out;
    auto cc = setup.cc;
    const auto t0 = std::chrono::high_resolution_clock::now();
    const uint32_t p_iter        = cfg.p_iter;
    const uint32_t log_p_iter    = cfg.log_p_iter;
    const uint32_t scaleTHI_iter = cfg.scaleTHI_iter;
    const size_t   order         = cfg.order;

    out.stats.level_in = int(ct_raw_live->GetLevel());

    if (backend == FDDMVBBackend::QAM_PURE_P1ALT) {
        out.backend_name = "QAM_PURE_P1ALT";

        // P1-alt primary path.
        // (A) Ring/within index extraction → ct_modp_for_update at lDec.
        // (B) QAM live lifting + cardinal selector → ct_delta_for_cmt.
        //
        // Default decomposition: k_ring * p_within = p_iter, with
        //   p=4 -> (k_ring=2, p_within=2)
        //   p=8 -> (k_ring=2, p_within=4)
        const uint32_t k_ring = (log_p_iter <= 1) ? 1u : 2u;
        const uint32_t p_within = (k_ring == 0) ? 1u : (p_iter / k_ring);
        qamfbt::v5::QAMP1AltConfig p1cfg;
        p1cfg.p_iter         = p_iter;
        p1cfg.log_p_iter     = log_p_iter;
        p1cfg.k_ring         = k_ring;
        p1cfg.p_within       = p_within;
        p1cfg.scaleTHI_iter  = scaleTHI_iter;
        p1cfg.order          = uint32_t(order);
        p1cfg.ep_modulus     = cfg.ep_modulus;

        const auto t_p1a = std::chrono::high_resolution_clock::now();
        OpCounter::Increment(OpKind::QAM_RingExtract_P1Alt);
        OpCounter::Increment(OpKind::QAM_WithinExtract_P1Alt);
        OpCounter::Increment(OpKind::QAM_ModP_Reconstruct);
        // Calling-side primitive count for the P1-alt extraction.
        // EvalQAMP1AltIndexExtract (qam-fbt/.../qam_p1alt_modp.cpp:49-86)
        // internally invokes 2× EvalMVBPrecompute and 2× EvalMVBNoDecoding
        // (ring-index + within-ring-index extraction). Kept in sync with
        // qam_p1alt_modp.cpp; if that helper's structure changes the counts
        // here must be updated.
        OpCounter::Increment(OpKind::EvalMVBPrecompute, 2u);
        OpCounter::Increment(OpKind::EvalMVBNoDecoding, 2u);
        auto p1a = qamfbt::v5::EvalQAMP1AltIndexExtract(
            cc, ct_raw_live, p1cfg);
        const double p1a_ms =
            std::chrono::duration<double, std::milli>(
                std::chrono::high_resolution_clock::now() - t_p1a).count();
        (void)p1a_ms;
        out.stats.p1alt_ring_total_ms =
            p1a.stats.ring_eval_ms + p1a.stats.ring_precompute_ms;
        out.stats.p1alt_within_total_ms =
            p1a.stats.within_eval_ms + p1a.stats.within_precompute_ms;
        out.stats.p1alt_reconstruct_ms = p1a.stats.reconstruct_ms;

        out.ct_modp_raw = p1a.ct_modp_for_update;
        // Calibrated clean form for verification.
        out.ct_modp_clean = cc->EvalMult(p1a.ct_modp_for_update,
                                          double(scaleTHI_iter));
        cc->ModReduceInPlace(out.ct_modp_clean);

        // QAM δ branch via existing EvalQAMSlotsMVB live path. Note: this
        // also computes a `ct_modp` = Σ k·δ_k internally as a side
        // product, which we expose via ct_modp_for_check semantically —
        // but the FDD update path uses ct_modp_for_update (= p1a output).
        qamfbt::v5::QAMSlotsMVBConfig qcfg;
        qcfg.p_iter             = p_iter;
        qcfg.log_p              = log_p_iter;
        qcfg.phi0               = cfg.qam_phi0;
        qcfg.live_fdd_input     = true;
        qcfg.b5_fixedmanual_bridge = cfg.qam_fixedmanual_bridge;
        qcfg.align_output_levels   = true;
        qcfg.live_ep_modulus    = cfg.ep_modulus;
        qcfg.live_scaleTHI      = scaleTHI_iter;
        qcfg.live_order         = uint32_t(order);
        qcfg.live_lut_scale     = cfg.qam_lut_scale;

        PrivateKey<DCRTPoly> dummy_sk;
        const auto t_qam = std::chrono::high_resolution_clock::now();
        OpCounter::Increment(OpKind::QAM_SlotsMVB_LiveFDD);
        // Calling-side primitive count for the QAM live path.
        // EvalQAMSlotsMVB(live_fdd_input=true) internally invokes:
        //   (A2 modp path,  qam_slots_mvb.cpp:90-119)
        //       1× EvalMVBPrecompute + 1× EvalMVBNoDecoding
        //   (Stage B → EvalQAMLiveLifting, qam_live_lifting.cpp)
        //       if (p_iter ≥ 6) → use_shared = true →
        //           1× EvalMVBPrecompute + 2× EvalMVBNoDecoding
        //       else              → use_shared = false →
        //           2× EvalMVBPrecompute + 2× EvalMVBNoDecoding
        // The use_shared boundary at p ≥ 6 matches qam_live_lifting.cpp:78
        // (use_shared = lut_cos.size() >= 6 && lut_sin.size() >= 6, with
        //  lut sizes = p). Kept in sync; update if helper structure changes.
        {
            const bool use_shared_lift = (p_iter >= 6u);
            const uint64_t lift_precomp_n = use_shared_lift ? 1u : 2u;
            OpCounter::Increment(OpKind::EvalMVBPrecompute, 1u + lift_precomp_n);
            OpCounter::Increment(OpKind::EvalMVBNoDecoding, 1u + 2u);
        }
        auto qout = qamfbt::v5::EvalQAMSlotsMVB(
            cc, dummy_sk, ct_raw_live, qcfg);
        out.stats.qam_delta_total_ms =
            std::chrono::duration<double, std::milli>(
                std::chrono::high_resolution_clock::now() - t_qam).count();

        out.ct_delta = qout.ct_delta;
        out.stats.lift_ms     = qout.stats.stageB_ms;
        out.stats.basis_ms    = qout.stats.stageC_ms;
        out.stats.multi_ms    = qout.stats.stageD_ms;
        out.stats.lift_levels = qout.stats.lift_levels;
    } else if (backend == FDDMVBBackend::QAM_MULTIRING_CORE) {
        out.backend_name = "QAM_MULTIRING_CORE";

        // Multi-ring inner: k>1 ring-split delta via
        // EvalQAMSlotsMVB(k_rings > 1). The FDD update path uses the
        // validated P1-alt update form so that the surrounding CMT loop
        // receives the same chain-level contract as the AKP arm.

        if (cfg.qam_k_rings < 2u) {
            throw std::invalid_argument(
                "QAM_MULTIRING_CORE: cfg.qam_k_rings must be ≥ 2");
        }
        if (cfg.qam_rings_radii.size() != cfg.qam_k_rings ||
            cfg.qam_rings_n.size()     != cfg.qam_k_rings ||
            cfg.qam_rings_phi.size()   != cfg.qam_k_rings) {
            throw std::invalid_argument(
                "QAM_MULTIRING_CORE: rings_{radii,n,phi} vectors "
                "must each have length qam_k_rings");
        }
        uint32_t M_sum = 0;
        for (auto v : cfg.qam_rings_n) M_sum += v;
        if (M_sum != p_iter) {
            throw std::invalid_argument(
                "QAM_MULTIRING_CORE: Σ qam_rings_n[i] must "
                "equal p_iter");
        }

        // (A) FDD-update path: P1-alt update form.
        Ciphertext<DCRTPoly> ct_modp_update;
        {
            // CORE reuses the validated P1-alt extraction for the FDD
            // update path (level/scale guaranteed lDec-compatible).
            const uint32_t k_ring   = (log_p_iter <= 1) ? 1u : 2u;
            const uint32_t p_within = (k_ring == 0)
                                       ? 1u : (p_iter / k_ring);
            qamfbt::v5::QAMP1AltConfig p1cfg;
            p1cfg.p_iter         = p_iter;
            p1cfg.log_p_iter     = log_p_iter;
            p1cfg.k_ring         = k_ring;
            p1cfg.p_within       = p_within;
            p1cfg.scaleTHI_iter  = scaleTHI_iter;
            p1cfg.order          = uint32_t(order);
            p1cfg.ep_modulus     = cfg.ep_modulus;

            const auto t_p1a =
                std::chrono::high_resolution_clock::now();
            OpCounter::Increment(OpKind::QAM_RingExtract_P1Alt);
            OpCounter::Increment(OpKind::QAM_WithinExtract_P1Alt);
            OpCounter::Increment(OpKind::QAM_ModP_Reconstruct);
            // Same call-site counts as QAM_PURE_P1ALT.
            OpCounter::Increment(OpKind::EvalMVBPrecompute, 2u);
            OpCounter::Increment(OpKind::EvalMVBNoDecoding, 2u);
            auto p1a = qamfbt::v5::EvalQAMP1AltIndexExtract(
                cc, ct_raw_live, p1cfg);
            const double p1a_ms =
                std::chrono::duration<double, std::milli>(
                    std::chrono::high_resolution_clock::now() - t_p1a)
                    .count();
            (void)p1a_ms;
            out.stats.p1alt_ring_total_ms =
                p1a.stats.ring_eval_ms + p1a.stats.ring_precompute_ms;
            out.stats.p1alt_within_total_ms =
                p1a.stats.within_eval_ms + p1a.stats.within_precompute_ms;
            out.stats.p1alt_reconstruct_ms = p1a.stats.reconstruct_ms;
            ct_modp_update = p1a.ct_modp_for_update;
        }

        // (B) δ branch via multi-ring EvalQAMSlotsMVB.
        qamfbt::v5::QAMSlotsMVBConfig qcfg;
        qcfg.p_iter                = p_iter;
        qcfg.log_p                 = log_p_iter;
        qcfg.phi0                  = cfg.qam_phi0;
        qcfg.live_fdd_input        = true;
        qcfg.b5_fixedmanual_bridge = cfg.qam_fixedmanual_bridge;
        qcfg.align_output_levels   = true;
        qcfg.live_ep_modulus       = cfg.ep_modulus;
        qcfg.live_scaleTHI         = scaleTHI_iter;
        qcfg.live_order            = uint32_t(order);
        qcfg.live_lut_scale        = cfg.qam_lut_scale;
        // Multi-ring constellation pass-through.
        qcfg.k_rings      = cfg.qam_k_rings;
        qcfg.rings_radii  = cfg.qam_rings_radii;
        qcfg.rings_n      = cfg.qam_rings_n;
        qcfg.rings_phi    = cfg.qam_rings_phi;

        PrivateKey<DCRTPoly> dummy_sk;
        const auto t_qam = std::chrono::high_resolution_clock::now();
        OpCounter::Increment(OpKind::QAM_SlotsMVB_LiveFDD);
        // Multi-ring path: per-ring counts.
        // - Lifter (qam_live_lifting.cpp): same shape as single-ring
        //   (use_shared = lut_size ≥ 6); cost depends on p_iter.
        // - Stage C/D: now allocates per-ring T-basis + per-ring Hi/Gi.
        {
            const bool use_shared_lift = (p_iter >= 6u);
            const uint64_t lift_precomp_n = use_shared_lift ? 1u : 2u;
            // EvalQAMSlotsMVB also builds its internal live mod-p helper;
            // the FDD update ciphertext below remains ct_modp_update.
            OpCounter::Increment(OpKind::EvalMVBPrecompute,
                                  1u + lift_precomp_n);
            OpCounter::Increment(OpKind::EvalMVBNoDecoding, 1u + 2u);
        }
        auto qout = qamfbt::v5::EvalQAMSlotsMVB(
            cc, dummy_sk, ct_raw_live, qcfg);
        out.stats.qam_delta_total_ms =
            std::chrono::duration<double, std::milli>(
                std::chrono::high_resolution_clock::now() - t_qam).count();

        out.ct_delta = qout.ct_delta;
        out.stats.lift_ms     = qout.stats.stageB_ms;
        out.stats.basis_ms    = qout.stats.stageC_ms;
        out.stats.multi_ms    = qout.stats.stageD_ms;
        out.stats.lift_levels = qout.stats.lift_levels;

        out.ct_modp_raw   = ct_modp_update;
        out.ct_modp_clean = cc->EvalMult(
            ct_modp_update, double(scaleTHI_iter));
        cc->ModReduceInPlace(out.ct_modp_clean);
    } else if (backend == FDDMVBBackend::AKP) {
        out.backend_name = "AKP";

        // Build (or reuse) the per-iter LUT set.
        std::vector<std::vector<std::complex<double>>> lut_set =
            cfg.akp_lut_set.empty()
                ? build_iter_lut_set(log_p_iter, order)
                : cfg.akp_lut_set;

        // Mirror fdd.cpp:438-469 — per-LUT precompute for short LUTs
        // (degree < 5), shared precompute otherwise. We replicate the
        // pick_use_shared rule here.
        auto poly_degree =
            [](const std::vector<std::complex<double>>& c) -> uint32_t {
                for (size_t i = c.size(); i > 0; --i) {
                    const auto& v = c[i - 1];
                    if (std::abs(v.real()) > 1e-12 ||
                        std::abs(v.imag()) > 1e-12)
                        return uint32_t(i - 1);
                }
                return 0;
            };
        const bool use_shared = poly_degree(lut_set[0]) >= 5;

        ConstCiphertext<DCRTPoly> cct = ct_raw_live;
        std::shared_ptr<seriesPowers<DCRTPoly>> shared_precomp;
        if (use_shared) {
            OpCounter::Increment(OpKind::EvalMVBPrecompute);
            shared_precomp = cc->EvalMVBPrecompute(
                cct, lut_set[0], log_p_iter,
                cfg.ep_modulus, order);
        }

        std::vector<Ciphertext<DCRTPoly>> mvb_out;
        mvb_out.reserve(p_iter + 1);
        for (uint32_t l = 0; l <= p_iter; ++l) {
            if (use_shared) {
                OpCounter::Increment(OpKind::EvalMVBNoDecoding);
                mvb_out.push_back(cc->EvalMVBNoDecoding(
                    shared_precomp, lut_set[l],
                    log_p_iter, order));
            } else {
                ConstCiphertext<DCRTPoly> cct_l = ct_raw_live;
                OpCounter::Increment(OpKind::EvalMVBPrecompute);
                auto precomp_l = cc->EvalMVBPrecompute(
                    cct_l, lut_set[l], log_p_iter,
                    cfg.ep_modulus, order);
                OpCounter::Increment(OpKind::EvalMVBNoDecoding);
                mvb_out.push_back(cc->EvalMVBNoDecoding(
                    precomp_l, lut_set[l],
                    log_p_iter, order));
            }
        }

        // Raw mod_p slot ct (matches fdd.cpp:494 input to EvalHomDecoding).
        out.ct_modp_raw = mvb_out[0];

        // Calibrated δ_k (matches fdd.cpp:472-477).
        out.ct_delta.resize(p_iter);
        for (uint32_t k = 0; k < p_iter; ++k) {
            auto d = cc->EvalMult(mvb_out[1 + k],
                                  double(scaleTHI_iter));
            cc->ModReduceInPlace(d);
            out.ct_delta[k] = d;
        }

        // Clean mod_p slot ct (slot ≈ d), for correctness checks outside
        // the FDD update path.
        out.ct_modp_clean = cc->EvalMult(mvb_out[0],
                                          double(scaleTHI_iter));
        cc->ModReduceInPlace(out.ct_modp_clean);
    }

    out.stats.mvb_backend_ms =
        std::chrono::duration<double, std::milli>(
            std::chrono::high_resolution_clock::now() - t0).count();
    out.stats.level_out = int(out.ct_modp_clean->GetLevel());
    out.stats.nsd_out   = int(out.ct_modp_clean->GetNoiseScaleDeg());
    return out;
}

}  // namespace dumezy2025

#endif  // QAMFBT_WITH_OPENFHE
