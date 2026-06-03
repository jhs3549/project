// cmt_fbt_reference.cpp — DAPCCB25 §2.4 + Alg.1 + Alg.2 faithful port.
//
// Outer CMT-FBT = FDD (n_d iter loop) + multiplexer (δ_k tensor LUT
// fold). Inner per-digit subroutine (`EvalFDDMVBBackend`) is the
// pluggable swap point — the single-variable
// implementation contract.

#ifdef QAMFBT_WITH_OPENFHE

#include "cmt_fbt_reference.h"
#include "op_counter.h"
#include "cmt.h"
#include "cleaning.h"

#include "schemelet/rlwe-mp.h"

#include <chrono>
#include <cmath>
#include <iostream>

namespace dumezy2025 {

using namespace lbcrypto;

CMTFBTReferenceOutputs EvalCMTFBTReference(
    const GeneralFBTSetup&       s,
    std::vector<Poly>            ctxtBFV,
    const std::vector<double>&   lut,
    const CMTFBTReferenceConfig& cfg) {

    CMTFBTReferenceOutputs out;
    auto& stats = out.stats;
    stats.n_d = s.n_d;
    auto cc = s.cc;

    const auto t_total = std::chrono::high_resolution_clock::now();

    // ── §2.7.1 FDD ────────────────────────────────────────────
    // Initial ModSwitch from QBFVInit to outer Q (paper Q_initial).
    SchemeletRLWEMP::ModSwitch(ctxtBFV, s.Q, s.QBFVInit);
    BigInteger Q       = s.Q;
    const double pOrig = s.PInput.ConvertToDouble();
    double       pBFV  = pOrig;
    double       Qdbl  = Q.ConvertToDouble();

    std::vector<std::vector<Ciphertext<DCRTPoly>>> ctDeltas(s.n_d);

    const auto t_fdd = std::chrono::high_resolution_clock::now();
    for (uint32_t iter = 0; iter < s.n_d; ++iter) {
        CMTFBTReferenceIterTrace tr;
        tr.iter = iter;
        tr.log_p_iter = s.log_p_schedule[iter];
        tr.p_iter     = 1u << tr.log_p_iter;
        tr.Q_log2_before = std::log2(Qdbl);
        tr.P_log2_before = std::log2(pBFV);
        // §2.7.4 (C2): p · Q = q · P invariant.
        //   p_iter · Q_current  =?  Bigq · P_current
        //   log(p) + log(Q)     =?  log(q) + log(P)
        {
            const double lhs = double(tr.log_p_iter) + tr.Q_log2_before;
            const double rhs = std::log2(s.Bigq.ConvertToDouble())
                                + tr.P_log2_before;
            tr.pQ_eq_qP = std::abs(lhs - rhs) < 1e-9;
        }

        // (a) Build per-iter ct_raw_live (mirrors fdd.cpp:421-435).
        auto encDig = ctxtBFV;
        encDig[0].SwitchModulus(s.Bigq, 1, 0, 0);
        encDig[1].SwitchModulus(s.Bigq, 1, 0, 0);
        if (Q < s.Bigq) {
            BigInteger ratio = s.Bigq / Q;
            encDig[0] = encDig[0] * ratio;
            encDig[1] = encDig[1] * ratio;
        }
        auto ct_raw_live = SchemeletRLWEMP::convert(
            *cc, encDig, s.kp.publicKey, s.Bigq,
            s.numSlotsCKKS, s.depth);

        // (b) Per-iter inner SlotsMVB_p subroutine.
        FDDMVBBackendConfig bcfg;
        bcfg.p_iter        = tr.p_iter;
        bcfg.log_p_iter    = tr.log_p_iter;
        bcfg.scaleTHI_iter = (tr.log_p_iter <= 1) ? 1u :
                               (1u << (tr.log_p_iter - 1));
        bcfg.order         = uint32_t(s.order);
        bcfg.ep_modulus    = s.ep->GetModulus();
        bcfg.qam_phi0      = cfg.qam_phi0;
        bcfg.qam_lut_scale = cfg.qam_lut_scale;
        bcfg.qam_fixedmanual_bridge = cfg.qam_fixedmanual_bridge;
        bcfg.akp_lut_set   = s.coeffs_lut_by_log_p.at(tr.log_p_iter);

        auto bo = EvalFDDMVBBackend(s, ct_raw_live, bcfg, cfg.backend);
        tr.mvb_backend_ms = bo.stats.mvb_backend_ms;
        tr.level_modp_raw = bo.stats.level_out;  // approximate
        ctDeltas[iter] = bo.ct_delta;

        // (c) §2.7.1 inter-iter RLWE update (skip on last iter).
        const bool last_iter = (iter + 1 >= s.n_d);
        if (!last_iter) {
            auto t_up = std::chrono::high_resolution_clock::now();
            const uint64_t postScaling =
                uint64_t(std::llround((pOrig / pBFV) *
                                        double(bcfg.scaleTHI_iter)));
            ConstCiphertext<DCRTPoly> raw_mod_const = bo.ct_modp_raw;
            OpCounter::Increment(OpKind::EvalHomDecoding);
            auto coeff_mod = cc->EvalHomDecoding(
                raw_mod_const, postScaling,
                /*levelToReduce=*/s.depthLeveledComputation);
            ConstCiphertext<DCRTPoly> coeff_const = coeff_mod;
            OpCounter::Increment(OpKind::SchemeletConvert_CKKS_to_RLWE);
            auto polys = SchemeletRLWEMP::convert(coeff_const, Q);

            ctxtBFV[0] = ctxtBFV[0] - polys[0];
            ctxtBFV[1] = ctxtBFV[1] - polys[1];
            BigInteger QNew(BigInteger(1) <<
                uint32_t(std::log2(Qdbl) - double(tr.log_p_iter)));
            ctxtBFV[0] = ctxtBFV[0].MultiplyAndRound(QNew, Q);
            ctxtBFV[0].SwitchModulus(QNew, 1, 0, 0);
            ctxtBFV[1] = ctxtBFV[1].MultiplyAndRound(QNew, Q);
            ctxtBFV[1].SwitchModulus(QNew, 1, 0, 0);
            Q       = QNew;
            Qdbl   /= double(tr.p_iter);
            pBFV   /= double(tr.p_iter);
            tr.fdd_update_ms = std::chrono::duration<double, std::milli>(
                std::chrono::high_resolution_clock::now() - t_up).count();
            tr.level_after_homdec = int(coeff_mod->GetLevel());
        }

        stats.iter_trace.push_back(tr);
    }
    stats.total_fdd_ms = std::chrono::duration<double, std::milli>(
        std::chrono::high_resolution_clock::now() - t_fdd).count();

    // G_id cleaning (DAPCCB25 section 3.2), applied for all backends
    // because CMT KProduct amplifies even small delta noise.
    if (cfg.apply_g_id_cleaning) {
        for (uint32_t i = 0; i < s.n_d; ++i) {
            for (uint32_t k = 0; k < uint32_t(ctDeltas[i].size()); ++k) {
                ctDeltas[i][k] = apply_G_id(cc, ctDeltas[i][k]);
                cc->ModReduceInPlace(ctDeltas[i][k]);
            }
        }
    }

    // ── §2.7.2 Multiplexer: δ_k tensor LUT fold ───────────────
    const auto t_cmt = std::chrono::high_resolution_clock::now();
    out.ct_result = CMT(cc, ctDeltas, lut);
    stats.total_cmt_ms = std::chrono::duration<double, std::milli>(
        std::chrono::high_resolution_clock::now() - t_cmt).count();
    stats.total_ms = std::chrono::duration<double, std::milli>(
        std::chrono::high_resolution_clock::now() - t_total).count();
    return out;
}

}  // namespace dumezy2025

#endif  // QAMFBT_WITH_OPENFHE
