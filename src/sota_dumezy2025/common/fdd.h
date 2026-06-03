// Algorithm 2 — Functional digit decomposition (FDD), binary specialization.
//
// Paper: Dumezy et al. 2025, Section 3.2.  Reference for the loop body /
//   ModSwitch sequence: OpenFHE v1.4.0
//   src/pke/examples/functional-bootstrapping-ckks.cpp (digit-decomp variant).
//
// Decomposes an RLWE-packed integer x ∈ [0, P) into its log P binary digits
// (LSB first), returning each digit as a slot-encoded CKKS ciphertext that
// can feed directly into BMT (Algorithm 4).
//
// Per iteration we share a single EvalPower precompute between
//   (a) the slot-encoded digit returned to the caller, and
//   (b) the RLWE-form digit used internally for the subtraction step.
// This is exactly the SlotsMVB optimization from Section 3.1.
//
// Currently restricted to p = 2 (binary digits). Generalization to arbitrary
// p (needed for CMT-FBT, Algorithm 7) is left for Step 6.

#pragma once

#include "openfhe.h"

#include <cstdint>
#include <map>
#include <memory>
#include <vector>

namespace dumezy2025 {

using lbcrypto::BigInteger;
using lbcrypto::Ciphertext;
using lbcrypto::CryptoContext;
using lbcrypto::DCRTPoly;
using lbcrypto::ILDCRTParams;
using lbcrypto::KeyPair;
using lbcrypto::Poly;

// All state needed to drive AKP-FBT-style operations for a fixed log P.
//
// Built once via make_binary_fbt_setup() and reused across BMT-FBT calls.
// For binary FDD we always have PDigit = 2, scaleTHI = 1, order = 1.
struct BinaryFBTSetup {
    CryptoContext<DCRTPoly>                              cc;
    KeyPair<DCRTPoly>                                     kp;
    std::shared_ptr<ILDCRTParams<DCRTPoly::Integer>>      ep;     // bottom-of-chain element params
    BigInteger                                            Bigq;   // FBT-internal q (= log_q in AKP-FBT)
    BigInteger                                            PDigit; // 2 (binary)
    BigInteger                                            PInput; // 2^log_P (input range)
    BigInteger                                            Q;      // outer Q at start of FDD = Bigq · P/p
    BigInteger                                            QBFVInit;
    uint32_t                                              numSlots;     // N (RLWE positions)
    uint32_t                                              numSlotsCKKS; // N / 2 (CKKS slots)
    uint32_t                                              depth;
    uint32_t                                              depthLeveledComputation;  // levels reserved for post-MVB ops
    uint32_t                                              scaleTHI;     // 1 (binary)
    size_t                                                order;        // 1 (binary)
    uint32_t                                              log_P;
    bool                                                  bitReverse;   // true when post-MVB ops use FFT-style encoding
    std::vector<int64_t>                                  coeffs_modp;  // {f_mod2(1), f_mod2(0)-f_mod2(1)} = {1, -1}
};

// Build a binary-FDD setup. log_q is the FBT-internal modulus (matches the
// AKP-FBT "Bigq" in akp_fbt_bench.cpp). The outer Q used by FDD is
// derived as log_q + log_P − 1.
//
// depthLeveledComputation reserves CKKS chain levels for post-MVBNoDecoding
// leveled computation (BMT, cleaning polynomials, …). For BMT-FBT this must
// be ≥ ⌈log₂(log P)⌉ + (cleaning ? 2 : 0). When > 0 the setup uses the
// bit-reverse RLWE encoding required by the FFT-based homomorphic decoding.
// levelsAfter reserves levels strictly after the StC step (rare; default 0).
BinaryFBTSetup make_binary_fbt_setup(uint32_t log_P,
                                       uint32_t log_q                  = 35,
                                       uint32_t log_N                  = 16,
                                       uint32_t logQBFV_init           = 60,
                                       uint32_t depthLeveledComputation = 0,
                                       uint32_t levelsAfter             = 0);

// Output of FDD: log P slot-encoded CKKS ciphertexts, one per binary digit.
// ctDigits[0] is the LSB.
struct BinaryFDDOutput {
    std::vector<Ciphertext<DCRTPoly>> ctDigits;
};

// Run binary FDD. Input: a vector<Poly> RLWE pair at modulus QBFVInit (the
// raw output of SchemeletRLWEMP::EncryptCoeff). The function takes ownership
// of the input (it ModSwitches in-place).
BinaryFDDOutput FDD_binary(const BinaryFBTSetup& s,
                            std::vector<Poly>     ctxtBFV);


// ============================================================================
// General Functional Digit Decomposition (Algorithm 2, base p = 2^log_p)
//
// For CMT-FBT (Algorithm 7): decomposes x ∈ [0, P) iteratively into base-p
// digits d_0..d_{n_d−1}. At each iteration over a SMALL domain Z_p:
//   1. ModSwitch ct from outer Q to small q.
//   2. SlotsMVB over Z_p with width = p+1 LUTs:
//        LUT_0: mod_p(x) = x mod p   (used for RLWE update)
//        LUT_1..p: δ_k(x) = 𝟙[x mod p = k]   (used as CMT inputs)
//   3. RLWE update: ct ← (ct − mod_p_RLWE) ; ModSwitch(ct, Q/p).
//
// Crucially, each SlotsMVB is over Z_p (e.g., Z_4 or Z_16), NOT over the full
// Z_P. This keeps Hermite-trig polynomial degree at p (small), giving the
// paper's amortized cost.
// ============================================================================

struct GeneralFBTSetup {
    CryptoContext<DCRTPoly>                              cc;
    KeyPair<DCRTPoly>                                     kp;
    std::shared_ptr<ILDCRTParams<DCRTPoly::Integer>>      ep;
    BigInteger                                            Bigq;     // small q for per-iter MVB
    BigInteger                                            PDigit;   // p = 2^log_p
    // Three distinct domains (cf. Dumezy 2025 Algorithm 2):
    //   PInputOriginal = 2^log_P_original  — true input range [0, 2^log_P).
    //                                        Drives Q_initial via paper formula
    //                                        log_Q = log_q + log_P − log_p.
    //   PInputTree     = p^n_d  — CMT/LUT padded domain.  log_P_tree may be
    //                            ≥ log_P_original when log_P is not a multiple
    //                            of log_p; user inputs live sparsely in tree.
    //   PInput         = compatibility alias for PInputTree.
    BigInteger                                            PInputOriginal;
    BigInteger                                            PInputTree;
    BigInteger                                            PInput;
    BigInteger                                            Q;        // outer Q at start (paper-strict)
    BigInteger                                            QBFVInit;
    uint32_t                                              numSlots;
    uint32_t                                              numSlotsCKKS;
    uint32_t                                              depth;
    uint32_t                                              depthLeveledComputation;
    uint32_t                                              scaleTHI;   // 2^(log_p - 1) for full-p iters
    size_t                                                order;
    uint32_t                                              log_P;          // alias for log_P_original
    uint32_t                                              log_P_original;
    uint32_t                                              log_P_tree;     // = n_d * log_p (padded)
    uint32_t                                              log_p;
    uint32_t                                              p;
    uint32_t                                              n_d;
    bool                                                  bitReverse;
    bool                                                  paperStrict;    // POut=PInputOriginal + per-iter schedule

    // Per-iter digit schedule — schedule[i] = log_p value used at iter i.
    // For divisible log_P (or paperStrict=false): all entries == log_p.
    // For non-divisible log_P with paperStrict=true: at most one entry differs
    // (the partial digit position) and Σ schedule[i] == log_P_original.
    std::vector<uint32_t>                                  log_p_schedule;

    // LUT sets keyed by log_p_iter.  Each entry has p+1 LUTs:
    //   [0]    = mod_p_iter(x) = x mod p_iter   (for RLWE update)
    //   [1..p] = δ_k(x) over Z_{p_iter}         (for CMT inputs)
    // Always contains the full-p entry; for paperStrict + non-divisible,
    // also contains the partial-p entry.
    std::map<uint32_t, std::vector<std::vector<std::complex<double>>>>
                                                          coeffs_lut_by_log_p;

    // Back-compat alias: equals coeffs_lut_by_log_p[log_p] (full-p set).
    std::vector<std::vector<std::complex<double>>>         coeffs_lut;
};

// Build a general FDD setup.
//   log_P  = original input domain log size (paper's "log P").
//   log_p  = digit log size (paper's "log p"). n_d = ⌈log_P/log_p⌉.
//   log_q  = FBT-internal modulus (paper's "log q").
//   firstModSize_override = if non-zero, sets CKKS firstModSize and Q_initial.
//                           If 0, defaults to log_q + log_P − log_p (paper).
//                           Use this to force paper-Table-3 Q values when the
//                           padded log_P_tree differs from log_P_original.
//   paperStrict = if true (and log_P % log_p != 0), use paper Algorithm 2's
//                 min(p, Pcur/p) update schedule + POut=PInputOriginal so that
//                 log_Q_initial = log_q + log_P_original − log_p exactly.
//                 If false (default), use padded-Q variant (POut=PInputTree)
//                 — easier path that matches paper timing within ±1%.
GeneralFBTSetup make_general_fbt_setup(uint32_t log_P, uint32_t log_p,
                                          uint32_t log_q                  = 35,
                                          uint32_t log_N                  = 16,
                                          uint32_t logQBFV_init           = 60,
                                          uint32_t depthLeveledComputation = 0,
                                          uint32_t levelsAfter             = 0,
                                          uint32_t firstModSize_override   = 0,
                                          bool     paperStrict             = false);

struct GeneralFDDOutput {
    // ctDeltas[i][k] = slot-encoded δ_k(d_i) ciphertext, for digit i ∈ [0, n_d)
    // and k ∈ [0, p). These feed directly into CMT (Algorithm 6).
    std::vector<std::vector<Ciphertext<DCRTPoly>>> ctDeltas;
};

// Run general FDD with base p = 2^log_p. n_d = ⌈log_P / log_p⌉.
// Currently requires log_P divisible by log_p (last-digit-truncation handling
// is a follow-up — paper Algorithm 2 details).
GeneralFDDOutput FDD_general(const GeneralFBTSetup& s,
                               std::vector<Poly>      ctxtBFV);

}  // namespace dumezy2025
