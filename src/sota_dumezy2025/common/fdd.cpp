#include "fdd.h"
#include "op_counter.h"

#include "openfhe.h"
#include "schemelet/rlwe-mp.h"
#include "math/hermite.h"

#include <chrono>
#include <cmath>
#include <iostream>

namespace dumezy2025 {

using namespace lbcrypto;

BinaryFBTSetup make_binary_fbt_setup(uint32_t log_P,
                                       uint32_t log_q,
                                       uint32_t log_N,
                                       uint32_t logQBFV_init,
                                       uint32_t depthLeveledComputation,
                                       uint32_t levelsAfter) {
    BinaryFBTSetup s;
    s.log_P = log_P;
    s.PDigit   = BigInteger(1) << 1;          // p = 2
    s.PInput   = BigInteger(1) << log_P;      // input range
    s.Bigq     = BigInteger(1) << log_q;      // FBT-internal q
    // p · Q = q · P  ⇒  Q = q · P / p
    s.Q        = s.Bigq * (s.PInput / s.PDigit);
    s.QBFVInit = BigInteger(1) << logQBFV_init;

    // Packing: when post-MVB leveled computation is requested (BMT-FBT path),
    // use sparse packing so that each CKKS slot holds exactly one RLWE
    // coefficient (real part only). Without this the (1-x_i) construction in
    // BMT misbehaves on the imaginary-paired half of the slots.
    if (depthLeveledComputation > 0) {
        s.numSlots     = 1u << (log_N - 2);   // sparse: numSlots = N/4
        s.numSlotsCKKS = s.numSlots;          // one CKKS slot per RLWE coefficient
    } else {
        s.numSlots     = 1u << log_N;
        s.numSlotsCKKS = s.numSlots / 2;
    }
    s.scaleTHI = 1;
    s.order    = 1;
    s.depthLeveledComputation = depthLeveledComputation;
    s.coeffs_modp = {1, -1};                  // mod_2(x) = x for x ∈ {0,1}

    uint32_t dcrtBits = s.Bigq.GetMSB() - 1;
    uint32_t firstMod = s.Bigq.GetMSB() - 1;
    uint32_t dnum     = 3;
    SecretKeyDist skd = SPARSE_TERNARY;
    std::vector<uint32_t> lvlb = {3, 3};
    s.bitReverse = (lvlb[0] != 1 || lvlb[1] != 1);

    CCParams<CryptoContextCKKSRNS> params;
    params.SetSecretKeyDist(skd);
    params.SetSecurityLevel(HEStd_NotSet);
    params.SetScalingModSize(dcrtBits);
    params.SetScalingTechnique(FIXEDMANUAL);
    params.SetFirstModSize(firstMod);
    params.SetNumLargeDigits(dnum);
    params.SetBatchSize(s.numSlotsCKKS);
    // Ring dim must stay at the user-provided 2^log_N regardless of sparse vs
    // fully-packed slot configuration above; OpenFHE requires batchSize ≤ N/2.
    params.SetRingDim(1u << log_N);

    s.depth = levelsAfter + lvlb[0] + lvlb[1] + 2 + depthLeveledComputation +
              FHECKKSRNS::AdjustDepthFBT(s.coeffs_modp, s.PDigit, s.order, skd);
    params.SetMultiplicativeDepth(s.depth);

    s.cc = GenCryptoContext(params);
    s.cc->Enable(PKE);
    s.cc->Enable(KEYSWITCH);
    s.cc->Enable(LEVELEDSHE);
    s.cc->Enable(ADVANCEDSHE);
    s.cc->Enable(FHE);

    s.kp = s.cc->KeyGen();
    // FBTSetup uses (PDigit, PInput) as the digit/input modulus pair.
    // The 2nd-to-last argument is depthLeveledComputation — the number of
    // CKKS levels reserved for post-MVBNoDecoding leveled computation.
    s.cc->EvalFBTSetup(s.coeffs_modp, s.numSlotsCKKS,
                         s.PDigit, s.PInput, s.Bigq,
                         s.kp.publicKey, {0, 0}, lvlb,
                         levelsAfter, depthLeveledComputation, s.order);
    s.cc->EvalBootstrapKeyGen(s.kp.secretKey, s.numSlotsCKKS);
    s.cc->EvalMultKeyGen(s.kp.secretKey);

    s.ep = SchemeletRLWEMP::GetElementParams(s.kp.secretKey, s.depth);
    return s;
}

BinaryFDDOutput FDD_binary(const BinaryFBTSetup& s,
                            std::vector<Poly>      ctxtBFV) {
    BinaryFDDOutput out;
    out.ctDigits.reserve(s.log_P);

    // Initial ModSwitch from QBFVInit down to the outer Q.
    SchemeletRLWEMP::ModSwitch(ctxtBFV, s.Q, s.QBFVInit);

    BigInteger Q       = s.Q;
    BigInteger PInput  = s.PInput;
    const double pOrig    = s.PInput.ConvertToDouble();
    double       pBFV     = pOrig;
    const double pDigit   = s.PDigit.ConvertToDouble();
    const double qDigit   = s.Bigq.ConvertToDouble();
    double       QBFVdbl  = Q.ConvertToDouble();

    // Loop until QBFVdbl ≤ qDigit (inclusive of the iteration that pushes us
    // exactly to qDigit). For binary FDD this extracts log P digits.
    bool go = (QBFVdbl > qDigit) || (QBFVdbl == qDigit);   // include the equal-q step

    while (go) {
        // ── Copy RLWE state and ModSwitch the copy from outer Q to FBT q. ──
        auto encryptedDigit = ctxtBFV;
        encryptedDigit[0].SwitchModulus(s.Bigq, 1, 0, 0);
        encryptedDigit[1].SwitchModulus(s.Bigq, 1, 0, 0);

        // ── Convert RLWE-at-q to CKKS at the bottom of the chain. ──
        auto ctxt = SchemeletRLWEMP::convert(*s.cc, encryptedDigit,
                                              s.kp.publicKey, s.Bigq,
                                              s.numSlotsCKKS, s.depth);

        // ── Shared MVB precompute (lines 1-5 of Algorithm 1). ──
        ConstCiphertext<DCRTPoly> cct = ctxt;
        OpCounter::Increment(OpKind::EvalMVBPrecompute);
        auto precomp = s.cc->EvalMVBPrecompute(cct, s.coeffs_modp,
                                                 /*digitBitSize=*/1,
                                                 s.ep->GetModulus(), s.order);

        // ── (a) Slot-encoded digit for BMT — preserves slot encoding. ──
        OpCounter::Increment(OpKind::EvalMVBNoDecoding);
        auto slot_digit = s.cc->EvalMVBNoDecoding(precomp, s.coeffs_modp,
                                                    /*digitBitSize=*/1, s.order);
        out.ctDigits.push_back(slot_digit);

        const bool last_iter = !(QBFVdbl > qDigit);
        if (last_iter) break;

        // ── (b) RLWE-form digit for subtraction. ──
        // Always use regular EvalHomDecoding (m_U0Pre at level lDec) — even
        // when depthLeveledComputation > 0. The "NoBudget" alt path lands the
        // StC output at a HIGHER chain level (larger QPrime); the subsequent
        // convert(ct, Q) where Q ≪ QPrime rounds the encoded mod_p value to
        // zero, breaking the RLWE update. With levelToReduce = depthLC, the
        // slot ct is dropped to lDec first so the regular StC matrix matches.
        const uint64_t postScaling =
            static_cast<uint64_t>(std::llround((pOrig / pBFV) * s.scaleTHI));
        Ciphertext<DCRTPoly> coeff_digit;
        {
            ConstCiphertext<DCRTPoly> slot_const = slot_digit;
            OpCounter::Increment(OpKind::EvalHomDecoding);
            coeff_digit = s.cc->EvalHomDecoding(
                slot_const, postScaling,
                /*levelToReduce=*/s.depthLeveledComputation);
        }

        // CKKS → RLWE polys at outer Q (the conversion lifts q → Q).
        ConstCiphertext<DCRTPoly> coeff_const = coeff_digit;
        auto polys = SchemeletRLWEMP::convert(coeff_const, Q);

        // ── ct ← ct − ctMod   (in RLWE poly form, modulus Q). ──
        ctxtBFV[0] = ctxtBFV[0] - polys[0];
        ctxtBFV[1] = ctxtBFV[1] - polys[1];

        // ── ct ← ModSwitch(ct, Q/p_digit). ──
        BigInteger QNew(BigInteger(1) <<
                          static_cast<uint32_t>(std::log2(QBFVdbl) - std::log2(pDigit)));
        ctxtBFV[0] = ctxtBFV[0].MultiplyAndRound(QNew, Q);
        ctxtBFV[0].SwitchModulus(QNew, 1, 0, 0);
        ctxtBFV[1] = ctxtBFV[1].MultiplyAndRound(QNew, Q);
        ctxtBFV[1].SwitchModulus(QNew, 1, 0, 0);

        QBFVdbl /= pDigit;
        pBFV    /= pDigit;
        Q       = QNew;
        PInput  = BigInteger(1) <<
                  static_cast<uint32_t>(std::log2(pBFV));

        go = (QBFVdbl > qDigit) || (QBFVdbl == qDigit);
    }

    return out;
}

// ============================================================================
// General FDD (Algorithm 2, base p = 2^log_p)
// ============================================================================

GeneralFBTSetup make_general_fbt_setup(uint32_t log_P, uint32_t log_p,
                                          uint32_t log_q,
                                          uint32_t log_N,
                                          uint32_t logQBFV_init,
                                          uint32_t depthLeveledComputation,
                                          uint32_t levelsAfter,
                                          uint32_t firstModSize_override,
                                          bool     paperStrict) {
    GeneralFBTSetup s;
    s.log_P_original = log_P;
    s.log_P          = log_P;          // back-compat alias
    s.log_p = log_p;
    s.p     = 1u << log_p;
    s.n_d   = (log_P + log_p - 1) / log_p;   // ⌈log_P / log_p⌉
    s.log_P_tree     = s.n_d * log_p;        // p^n_d padded domain (≥ log_P)
    s.paperStrict    = paperStrict;

    // ── Per-iter digit schedule ──────────────────────────────────────────
    // schedule[i] = log of digit modulus extracted at iter i.
    // Σ schedule[i] = log_P_original (paperStrict) or log_P_tree (padded).
    //
    // For paperStrict + non-divisible log_P, we use LSB-FIRST decomposition
    // (approach A): all iters except LAST extract a full Z_p digit, and the
    // last iter extracts the residual (size = log_P − log_p · (n_d−1)).
    // This is mathematically equivalent to the user's min(p, Pcur/p) rule
    // (just a different ordering of where the partial digit appears) and
    // achieves the same paper Q_initial = log_q + log_P − log_p.  Critically,
    // approach A puts the smaller-LUT iter at the LAST position, where MVB
    // is followed by NO EvalHomDecoding/RLWE-update step — bypassing the
    // chain-level alignment issue that hits when a smaller LUT is used at
    // an intermediate iter (StC matrix is precomputed at lDec for the full
    // Z_p LUT depth, mismatches partial-LUT mvb_out level).
    s.log_p_schedule.assign(s.n_d, log_p);   // default: uniform log_p
    if (paperStrict && (log_P % log_p) != 0) {
        // LSB-last partial: schedule = [log_p, log_p, ..., log_p, log_P − log_p·(n_d−1)]
        const uint32_t lp_last = log_P - log_p * (s.n_d - 1);
        s.log_p_schedule.back() = lp_last;
    }

    // ── Domain split (cf. Dumezy 2025 §3.2 / paper Table 3 conventions) ────
    //   PInputOriginal  = 2^log_P_original  — drives Q_initial (paper formula).
    //   PInputTree      = 2^log_P_tree (= p^n_d)  — CMT LUT padded domain.
    //   PInput          = alias for PInputTree (back-compat).
    s.PDigit         = BigInteger(1) << log_p;            // p
    s.PInputOriginal = BigInteger(1) << log_P;            // paper [0, 2^log_P)
    s.PInputTree     = BigInteger(1) << s.log_P_tree;     // p^n_d (padded)
    s.PInput         = paperStrict ? s.PInputOriginal : s.PInputTree;
    s.Bigq           = BigInteger(1) << log_q;
    // FDD chain Q_initial:
    //   paperStrict=false → Q = Bigq * PInputTree / p  (padded-Q, log_Q matches
    //                       paper formula iff log_P_tree == log_P_original).
    //   paperStrict=true  → Q = Bigq * PInputOriginal / 2^schedule[0]  (paper
    //                       Table 3 strict, log_Q = log_q + log_P − schedule[0]).
    if (paperStrict) {
        const BigInteger p_first = BigInteger(1) << s.log_p_schedule[0];
        s.Q = s.Bigq * (s.PInputOriginal / p_first);
    } else {
        s.Q = s.Bigq * (s.PInputTree / s.PDigit);
    }
    s.QBFVInit       = BigInteger(1) << logQBFV_init;

    if (depthLeveledComputation > 0) {
        s.numSlots     = 1u << (log_N - 2);   // sparse: numSlots = N/4
        s.numSlotsCKKS = s.numSlots;
    } else {
        s.numSlots     = 1u << log_N;
        s.numSlotsCKKS = s.numSlots / 2;
    }
    s.scaleTHI = (log_p <= 1) ? 1u : (1u << (log_p - 1));
    s.order    = 1;
    s.depthLeveledComputation = depthLeveledComputation;

    // ── LUT coefficients over Z_p_iter for each unique log_p_iter in
    //    schedule.  Per iter:
    //      [0]    = mod_p_iter LUT  (identity on Z_p_iter, for RLWE update)
    //      [1..p_iter] = δ_k LUTs over Z_p_iter (for CMT inputs)
    //    Each set is padded internally so all p_iter+1 LUTs share a length.
    auto build_lut_set = [&](uint32_t log_p_iter)
        -> std::vector<std::vector<std::complex<double>>> {
        const uint32_t p_iter = 1u << log_p_iter;
        const uint32_t scaleTHI_iter = (log_p_iter <= 1) ? 1u : (1u << (log_p_iter - 1));
        std::vector<std::vector<std::complex<double>>> lut;
        lut.reserve(p_iter + 1);
        auto mod_func = [p_iter](int64_t v) -> int64_t {
            int64_t r = ((v % p_iter) + p_iter) % p_iter;
            return r;
        };
        lut.push_back(GetHermiteTrigCoefficients(mod_func, p_iter, s.order, scaleTHI_iter));
        for (uint32_t k = 0; k < p_iter; ++k) {
            auto delta_func = [p_iter, k](int64_t v) -> int64_t {
                int64_t r = ((v % p_iter) + p_iter) % p_iter;
                return (r == static_cast<int64_t>(k)) ? 1 : 0;
            };
            lut.push_back(GetHermiteTrigCoefficients(delta_func, p_iter, s.order, scaleTHI_iter));
        }
        size_t max_len = 0;
        for (const auto& c : lut) if (c.size() > max_len) max_len = c.size();
        for (auto& c : lut) c.resize(max_len, std::complex<double>(0.0, 0.0));
        return lut;
    };

    // Build full-p LUT set (always present).
    s.coeffs_lut_by_log_p[log_p] = build_lut_set(log_p);
    // Build any partial-p LUT set referenced by schedule.
    for (uint32_t lp_iter : s.log_p_schedule) {
        if (s.coeffs_lut_by_log_p.find(lp_iter) == s.coeffs_lut_by_log_p.end()) {
            s.coeffs_lut_by_log_p[lp_iter] = build_lut_set(lp_iter);
        }
    }
    // Back-compat alias.
    s.coeffs_lut = s.coeffs_lut_by_log_p[log_p];

    // dcrtBits = log_q (paper "log q", scaleModSize).
    // firstMod  = log_q by default → bottom-of-chain modulus equals Bigq.
    //             Override (e.g. log_Q from paper Table 3 = log_q+log_P−log_p)
    //             when the caller wants the bottom modulus to match paper Q.
    uint32_t dcrtBits = s.Bigq.GetMSB() - 1;
    uint32_t firstMod = (firstModSize_override != 0)
                           ? firstModSize_override
                           : (s.Bigq.GetMSB() - 1);
    uint32_t dnum     = 3;
    SecretKeyDist skd = SPARSE_TERNARY;
    std::vector<uint32_t> lvlb = {3, 3};
    s.bitReverse = (lvlb[0] != 1 || lvlb[1] != 1);

    CCParams<CryptoContextCKKSRNS> params;
    params.SetSecretKeyDist(skd);
    params.SetSecurityLevel(HEStd_NotSet);
    params.SetScalingModSize(dcrtBits);
    params.SetScalingTechnique(FIXEDMANUAL);
    params.SetFirstModSize(firstMod);
    params.SetNumLargeDigits(dnum);
    params.SetBatchSize(s.numSlotsCKKS);
    params.SetRingDim(1u << log_N);

    // Pick the longest LUT for AdjustDepthFBT (depth driver).
    s.depth = levelsAfter + lvlb[0] + lvlb[1] + 2 + depthLeveledComputation +
              FHECKKSRNS::AdjustDepthFBT(s.coeffs_lut[0], s.PDigit, s.order, skd);
    params.SetMultiplicativeDepth(s.depth);

    s.cc = GenCryptoContext(params);
    s.cc->Enable(PKE);
    s.cc->Enable(KEYSWITCH);
    s.cc->Enable(LEVELEDSHE);
    s.cc->Enable(ADVANCEDSHE);
    s.cc->Enable(FHE);

    s.kp = s.cc->KeyGen();
    // EvalFBTSetup args: (coeffs, slots, PIn, POut, Bigq, ...).
    //   PIn  = LUT input domain = Z_p (per-iter MVB operates on a single digit)
    //   POut = paperStrict ? PInputOriginal : PInputTree.  Sets StC scaleMod
    //          so EvalHomDecoding produces an RLWE coefficient at scale
    //          Q/POut, matching the FDD chain (ctxtBFV is encrypted at
    //          scale Q/POut). PInputOriginal is paper-strict; PInputTree is
    //          padded-Q (back-compat).
    s.cc->EvalFBTSetup(s.coeffs_lut[0], s.numSlotsCKKS,
                         s.PDigit, s.PInput, s.Bigq,
                         s.kp.publicKey, {0, 0}, lvlb,
                         levelsAfter, depthLeveledComputation, s.order);
    s.cc->EvalBootstrapKeyGen(s.kp.secretKey, s.numSlotsCKKS);
    s.cc->EvalMultKeyGen(s.kp.secretKey);
    s.ep = SchemeletRLWEMP::GetElementParams(s.kp.secretKey, s.depth);
    return s;
}


GeneralFDDOutput FDD_general(const GeneralFBTSetup& s,
                                std::vector<Poly>      ctxtBFV) {
    GeneralFDDOutput out;
    out.ctDeltas.assign(s.n_d, std::vector<Ciphertext<DCRTPoly>>(s.p));

    // Initial ModSwitch from QBFVInit down to outer Q (paper Q_initial).
    SchemeletRLWEMP::ModSwitch(ctxtBFV, s.Q, s.QBFVInit);

    BigInteger Q       = s.Q;
    // Track p_BFV based on the FDD chain's plaintext domain (PInput field —
    // PInputOriginal in paperStrict, PInputTree in padded-Q).  pBFV shrinks
    // by schedule[i] each iter so p_plaintext_at_last_iter = digit_modulus
    // (required for correct mod extraction by per-iter MVB).
    const double pOrig    = s.PInput.ConvertToDouble();
    double       pBFV     = pOrig;
    const double qDigit   = s.Bigq.ConvertToDouble();
    double       QBFVdbl  = Q.ConvertToDouble();

    // Local helper: highest non-zero index in a complex coefficient vector.
    auto poly_degree = [](const std::vector<std::complex<double>>& c) -> uint32_t {
        for (size_t i = c.size(); i > 0; --i) {
            const auto& v = c[i - 1];
            if (std::abs(v.real()) > 1e-12 || std::abs(v.imag()) > 1e-12)
                return static_cast<uint32_t>(i - 1);
        }
        return 0;
    };
    // Per-iter precomp strategy: shared if longest LUT degree ≥ 5, else per-LUT.
    auto pick_use_shared = [&poly_degree](
        const std::vector<std::vector<std::complex<double>>>& lut_set) -> bool {
        return poly_degree(lut_set[0]) >= 5;
    };

    {
        std::cout << "  [FDD] n_d=" << s.n_d << ", p=" << s.p
                  << ", log_p=" << s.log_p
                  << ", paperStrict=" << (s.paperStrict ? 1 : 0)
                  << ", schedule=[";
        for (uint32_t i = 0; i < s.n_d; ++i)
            std::cout << s.log_p_schedule[i] << (i + 1 < s.n_d ? "," : "");
        std::cout << "]\n";
    }

    uint32_t iter = 0;

    using clk = std::chrono::high_resolution_clock;
    auto sec_since = [](clk::time_point t) {
        return std::chrono::duration<double>(clk::now() - t).count();
    };

    // Force exactly n_d iterations.  When log_P is not divisible by log_p the
    // chain reaches Q < Bigq at the last iter; we lift with SwitchModulus +
    // scalar Bigq/Q multiply so the plaintext encoding scale stays at Bigq.
    while (iter < s.n_d) {
        auto t_iter = clk::now();

        // Per-iter digit/LUT selection.
        const uint32_t log_p_iter = s.log_p_schedule[iter];
        const uint32_t p_iter     = 1u << log_p_iter;
        const auto&    lut_set    = s.coeffs_lut_by_log_p.at(log_p_iter);
        const uint32_t scaleTHI_iter = (log_p_iter <= 1) ? 1u : (1u << (log_p_iter - 1));
        const bool     use_shared_precomp = pick_use_shared(lut_set);
        const double   pDigitIter = static_cast<double>(p_iter);

        // ── Move a copy of ctxtBFV onto modulus Bigq for the per-iter MVB. ──
        // Down (Q ≥ Bigq): standard SwitchModulus (centered rep preserved).
        // Up   (Q <  Bigq): SwitchModulus + multiply by Bigq/Q to scale the
        //                   BFV encoding factor up to Bigq/p_BFV.  Bigq and Q
        //                   are powers of 2 so Bigq/Q is an exact integer.
        auto t_modsw = clk::now();
        auto encryptedDigit = ctxtBFV;
        encryptedDigit[0].SwitchModulus(s.Bigq, 1, 0, 0);
        encryptedDigit[1].SwitchModulus(s.Bigq, 1, 0, 0);
        if (Q < s.Bigq) {
            BigInteger ratio = s.Bigq / Q;
            encryptedDigit[0] = encryptedDigit[0] * ratio;
            encryptedDigit[1] = encryptedDigit[1] * ratio;
        }
        const double dt_modsw = sec_since(t_modsw);

        // ── Convert RLWE-at-q → CKKS at bottom of chain. ──
        auto t_conv = clk::now();
        auto ctxt = SchemeletRLWEMP::convert(*s.cc, encryptedDigit,
                                              s.kp.publicKey, s.Bigq,
                                              s.numSlotsCKKS, s.depth);
        const double dt_conv = sec_since(t_conv);

        // ── Per-iter MVB over Z_p_iter with p_iter+1 LUTs. ──
        auto t_precomp = clk::now();
        std::vector<Ciphertext<DCRTPoly>> mvb_out;
        mvb_out.reserve(p_iter + 1);
        std::shared_ptr<lbcrypto::seriesPowers<DCRTPoly>> shared_precomp;
        if (use_shared_precomp) {
            ConstCiphertext<DCRTPoly> cct = ctxt;
            OpCounter::Increment(OpKind::EvalMVBPrecompute);
            shared_precomp = s.cc->EvalMVBPrecompute(cct, lut_set[0],
                                                       /*digitBitSize=*/log_p_iter,
                                                       s.ep->GetModulus(), s.order);
        }
        const double dt_precomp = sec_since(t_precomp);

        auto t_polyps = clk::now();
        if (use_shared_precomp) {
            for (uint32_t l = 0; l <= p_iter; ++l) {
                OpCounter::Increment(OpKind::EvalMVBNoDecoding);
                mvb_out.push_back(s.cc->EvalMVBNoDecoding(shared_precomp, lut_set[l],
                                                           /*digitBitSize=*/log_p_iter,
                                                           s.order));
            }
        } else {
            for (uint32_t l = 0; l <= p_iter; ++l) {
                ConstCiphertext<DCRTPoly> cct_l = ctxt;
                OpCounter::Increment(OpKind::EvalMVBPrecompute);
                auto precomp_l = s.cc->EvalMVBPrecompute(cct_l, lut_set[l],
                                                          /*digitBitSize=*/log_p_iter,
                                                          s.ep->GetModulus(), s.order);
                OpCounter::Increment(OpKind::EvalMVBNoDecoding);
                mvb_out.push_back(s.cc->EvalMVBNoDecoding(precomp_l, lut_set[l],
                                                           /*digitBitSize=*/log_p_iter,
                                                           s.order));
            }
        }
        const double dt_polyps = sec_since(t_polyps);

        auto t_calib = clk::now();
        for (uint32_t k = 0; k < p_iter; ++k) {
            auto delta = s.cc->EvalMult(mvb_out[1 + k],
                                          static_cast<double>(scaleTHI_iter));
            s.cc->ModReduceInPlace(delta);
            out.ctDeltas[iter][k] = delta;
        }
        if (p_iter < s.p) {
            auto zero_ct = s.cc->EvalMult(out.ctDeltas[iter][0], 0.0);
            for (uint32_t k = p_iter; k < s.p; ++k) {
                out.ctDeltas[iter][k] = zero_ct->Clone();
            }
        }
        const double dt_calib = sec_since(t_calib);

        const bool last_iter = (iter + 1 >= s.n_d);

        double dt_homdec = 0.0, dt_convback = 0.0, dt_rlwe = 0.0;
        if (!last_iter) {
            // ── EvalHomDecoding: raw mod_p_iter slot ct → RLWE-form coeff ct. ──
            auto t_hd = clk::now();
            const uint64_t postScaling =
                static_cast<uint64_t>(std::llround((pOrig / pBFV) * scaleTHI_iter));
            ConstCiphertext<DCRTPoly> raw_mod_const = mvb_out[0];
            OpCounter::Increment(OpKind::EvalHomDecoding);
            Ciphertext<DCRTPoly> coeff_mod = s.cc->EvalHomDecoding(
                raw_mod_const, postScaling,
                /*levelToReduce=*/s.depthLeveledComputation);
            dt_homdec = sec_since(t_hd);

            // ── Convert CKKS coeff ct → RLWE polys at outer Q. ──
            auto t_cb = clk::now();
            ConstCiphertext<DCRTPoly> coeff_const = coeff_mod;
            OpCounter::Increment(OpKind::SchemeletConvert_CKKS_to_RLWE);
            auto polys = SchemeletRLWEMP::convert(coeff_const, Q);
            dt_convback = sec_since(t_cb);

            // ── RLWE update: subtract + ModSwitch by p_iter. ──
            auto t_up = clk::now();
            ctxtBFV[0] = ctxtBFV[0] - polys[0];
            ctxtBFV[1] = ctxtBFV[1] - polys[1];
            BigInteger QNew(BigInteger(1) <<
                              static_cast<uint32_t>(std::log2(QBFVdbl) - log_p_iter));
            ctxtBFV[0] = ctxtBFV[0].MultiplyAndRound(QNew, Q);
            ctxtBFV[0].SwitchModulus(QNew, 1, 0, 0);
            ctxtBFV[1] = ctxtBFV[1].MultiplyAndRound(QNew, Q);
            ctxtBFV[1].SwitchModulus(QNew, 1, 0, 0);
            Q = QNew;
            QBFVdbl /= pDigitIter;
            pBFV    /= pDigitIter;
            dt_rlwe = sec_since(t_up);
        }
        const double dt_total = sec_since(t_iter);
        std::cout << "  [FDD iter " << iter
                  << (last_iter ? " LAST" : "") << " p_iter=" << p_iter << "]"
                  << " modsw=" << dt_modsw
                  << " conv=" << dt_conv
                  << " precomp=" << dt_precomp
                  << " polyPS=" << dt_polyps
                  << " calib=" << dt_calib
                  << " homdec=" << dt_homdec
                  << " convback=" << dt_convback
                  << " rlweUp=" << dt_rlwe
                  << " | total=" << dt_total << "s\n";

        if (last_iter) break;

        ++iter;
    }
    (void)qDigit;

    return out;
}

}  // namespace dumezy2025
