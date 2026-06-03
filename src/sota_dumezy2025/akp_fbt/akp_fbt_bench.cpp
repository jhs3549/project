// AKP-FBT Benchmark — reproduces Dumezy et al. 2025 Table A1 (Appendix B)
//
// AKP-FBT (Alexandru-Kim-Polyakov Functional Bootstrapping, CRYPTO'25) evaluates
// an arbitrary LUT f: Z_p → Z_p on N RLWE-encrypted integers in one call.
// We use the existing OpenFHE 1.5.1 EvalFBT API as a black box and measure
// per-log-p latency to reproduce Table A1.
//
// Paper Table A1 reference (single-threaded, AMD EPYC 7302):
//
//   log p | log Q | N    | log(Q'_L P') | Latency (s)
//      1  |  35   | 2^16 |     870      |    16.685
//      2  |  35   | 2^16 |    1035      |    24.392
//      4  |  38   | 2^16 |    1234      |    30.181
//      6  |  44   | 2^16 |    1460      |    39.933
//      8  |  47   | 2^16 |    1535      |    56.593
//     10  |  53   | 2^17 |    2077      |   243.95
//     12  |  55   | 2^17 |    2420      |   706.98
//     14  |  59   | 2^17 |    2726      |  2479.2
//
// Build:  cd build && cmake .. && make -j akp_fbt_bench
// Run:    ./akp_fbt_bench <log_p>
//   e.g.  ./akp_fbt_bench 8

#include "math/hermite.h"
#include "openfhe.h"
#include "schemelet/rlwe-mp.h"

#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <iomanip>
#include <iostream>
#include <random>
#include <vector>

using namespace lbcrypto;

// ---------- Per-log_p parameters from Table A1 ----------
struct AkpParams {
    uint32_t log_p;       // LUT input/output bit-width
    uint32_t log_Q;       // RLWE/CKKS base modulus log
    uint32_t log_N;       // ring dim log
    uint32_t scaleTHI;    // Hermite trigonometric interpolation scaling (v1.4.0 uses uint32_t)
    size_t   order;       // Hermite interpolation order (1, 2, or 3)
    uint32_t logQBFV;     // initial RLWE modulus for encryption
};

static const std::vector<AkpParams> TABLE_A1 = {
    // log_p, log_Q, log_N, scaleTHI, order, logQBFV
    {  1,    35,    16,    1,        1,     60 },   // binary
    {  2,    35,    16,    2,        1,     60 },
    {  4,    38,    16,    8,        1,     60 },
    {  6,    44,    16,   32,        1,     60 },
    {  8,    47,    16,   32,        1,     60 },
    { 10,    53,    17,  128,        1,     60 },
    { 12,    55,    17,  512,        1,     60 },
    { 14,    59,    17, 2048,        1,     60 },
    // log_p ≥ 15 requires NATIVE_SIZE=128 (skipped here)
};

const AkpParams* find_params(uint32_t log_p) {
    for (const auto& p : TABLE_A1)
        if (p.log_p == log_p) return &p;
    return nullptr;
}

// ---------- Random LUT generator (paper uses this) ----------
std::function<int64_t(int64_t)> make_random_lut(uint32_t log_p, uint64_t seed) {
    int64_t P = 1LL << log_p;
    std::mt19937_64 rng(seed);
    std::uniform_int_distribution<int64_t> dist(0, P - 1);
    auto table = std::make_shared<std::vector<int64_t>>(P);
    for (int64_t i = 0; i < P; ++i) (*table)[i] = dist(rng);
    return [table, P](int64_t x) -> int64_t {
        x = ((x % P) + P) % P;
        return (*table)[x];
    };
}

// ---------- Time helper ----------
struct Timer {
    using clk = std::chrono::high_resolution_clock;
    clk::time_point t0;
    void start() { t0 = clk::now(); }
    double elapsed_s() const {
        return std::chrono::duration<double>(clk::now() - t0).count();
    }
};

// ---------- Benchmark a single AKP-FBT call ----------
void benchmark_akp_fbt(const AkpParams& cfg) {
    const BigInteger PInput  = BigInteger(1) << cfg.log_p;
    const BigInteger POutput = BigInteger(1) << cfg.log_p;
    const BigInteger Q       = BigInteger(1) << cfg.log_Q;
    const BigInteger Bigq    = BigInteger(1) << cfg.log_Q;
    const BigInteger QBFVInit = BigInteger(1) << cfg.logQBFV;
    const uint32_t   ringDim  = 1u << cfg.log_N;
    const uint32_t   numSlots = ringDim;             // full RLWE packing (N values)
    const auto numSlotsCKKS   = numSlots / 2;        // CKKS uses N/2 complex slots

    auto func = make_random_lut(cfg.log_p, /*seed=*/42);

    std::cout << "================ AKP-FBT Benchmark ================\n";
    std::cout << "log p     : " << cfg.log_p
              << "  (P = " << (1ULL << cfg.log_p) << ")\n";
    std::cout << "log Q     : " << cfg.log_Q   << "  (Q = 2^" << cfg.log_Q << ")\n";
    std::cout << "N         : " << ringDim    << "  (= 2^" << cfg.log_N << ")\n";
    std::cout << "numSlots  : " << numSlots   << "  (RLWE) / "
              << numSlotsCKKS << " (CKKS complex)\n";
    std::cout << "order     : " << cfg.order  << "\n";
    std::cout << "scaleTHI  : " << cfg.scaleTHI << "\n";
    std::cout << "Hermite coeffs (random LUT): computing ...\n";

    // ---------- Hermite trigonometric interpolation coefficients ----------
    Timer th; th.start();
    bool binaryLUT = (cfg.log_p == 1) && (cfg.order == 1);
    std::vector<int64_t> coeffint;
    std::vector<std::complex<double>> coeffcomp;
    if (binaryLUT) {
        coeffint = { func(1), func(0) - func(1) };
    } else {
        coeffcomp = GetHermiteTrigCoefficients(func, PInput.ConvertToInt(),
                                                cfg.order, cfg.scaleTHI);
    }
    std::cout << "  [time]   coeffs: " << th.elapsed_s() << " s\n";

    // ---------- CKKS Context ----------
    uint32_t dcrtBits = Bigq.GetMSB() - 1;
    uint32_t firstMod = Bigq.GetMSB() - 1;
    uint32_t levelsAfter = 0;
    uint32_t levelsBefore = 0;
    uint32_t dnum = 3;
    SecretKeyDist secretKeyDist = SPARSE_TERNARY;     // paper uses SPARSE_TERNARY HW=192
    std::vector<uint32_t> lvlb = {3, 3};

    CCParams<CryptoContextCKKSRNS> parameters;
    parameters.SetSecretKeyDist(secretKeyDist);
    parameters.SetSecurityLevel(HEStd_NotSet);
    parameters.SetScalingModSize(dcrtBits);
    parameters.SetScalingTechnique(FIXEDMANUAL);
    parameters.SetFirstModSize(firstMod);
    parameters.SetNumLargeDigits(dnum);
    parameters.SetBatchSize(numSlotsCKKS);
    parameters.SetRingDim(ringDim);

    // v1.4.0 depth formula: levelsAfter + CtS + StC + 2 + AdjustDepthFBT(...)
    uint32_t depth = levelsAfter + lvlb[0] + lvlb[1] + 2;
    if (binaryLUT)
        depth += FHECKKSRNS::AdjustDepthFBT(coeffint,  PInput, cfg.order, secretKeyDist);
    else
        depth += FHECKKSRNS::AdjustDepthFBT(coeffcomp, PInput, cfg.order, secretKeyDist);
    parameters.SetMultiplicativeDepth(depth);

    Timer tctx; tctx.start();
    auto cc = GenCryptoContext(parameters);
    cc->Enable(PKE);
    cc->Enable(KEYSWITCH);
    cc->Enable(LEVELEDSHE);
    cc->Enable(ADVANCEDSHE);
    cc->Enable(FHE);
    std::cout << "  [time]   context: " << tctx.elapsed_s() << " s"
              << "  (multDepth=" << depth << ")\n";

    Timer tkey; tkey.start();
    auto keyPair = cc->KeyGen();
    if (binaryLUT)
        cc->EvalFBTSetup(coeffint,  numSlotsCKKS, PInput, POutput, Bigq,
                         keyPair.publicKey, {0,0}, lvlb, levelsAfter, 0, cfg.order);
    else
        cc->EvalFBTSetup(coeffcomp, numSlotsCKKS, PInput, POutput, Bigq,
                         keyPair.publicKey, {0,0}, lvlb, levelsAfter, 0, cfg.order);
    cc->EvalBootstrapKeyGen(keyPair.secretKey, numSlotsCKKS);
    cc->EvalMultKeyGen(keyPair.secretKey);
    std::cout << "  [time]   keys+setup: " << tkey.elapsed_s() << " s\n";

    // ---------- Input plaintext ----------
    std::vector<int64_t> x(numSlots);
    {
        std::mt19937_64 rng(123);
        std::uniform_int_distribution<int64_t> dist(0, PInput.ConvertToInt() - 1);
        for (auto& v : x) v = dist(rng);
    }

    // ---------- RLWE encrypt + ModSwitch + RLWE→CKKS conversion ----------
    Timer tenc; tenc.start();
    auto ep    = SchemeletRLWEMP::GetElementParams(keyPair.secretKey,
                                                    depth - (levelsBefore > 0));
    auto ctBFV = SchemeletRLWEMP::EncryptCoeff(x, QBFVInit, PInput, keyPair.secretKey, ep);
    SchemeletRLWEMP::ModSwitch(ctBFV, Q, QBFVInit);
    // v1.4.0: SchemeletRLWEMP::convert (overloaded) replaces ConvertRLWEToCKKS
    auto ct    = SchemeletRLWEMP::convert(*cc, ctBFV, keyPair.publicKey,
                                          Bigq, numSlotsCKKS,
                                          depth - (levelsBefore > 0));
    std::cout << "  [time]   encrypt+convert: " << tenc.elapsed_s() << " s\n";

    // ---------- AKP-FBT evaluation (the measured operation) ----------
    Timer tfbt; tfbt.start();
    Ciphertext<DCRTPoly> ctAfter;
    if (binaryLUT)
        ctAfter = cc->EvalFBT(ct, coeffint,  PInput.GetMSB() - 1, ep->GetModulus(),
                               cfg.scaleTHI, 0, cfg.order);
    else
        ctAfter = cc->EvalFBT(ct, coeffcomp, PInput.GetMSB() - 1, ep->GetModulus(),
                               cfg.scaleTHI, 0, cfg.order);
    double latency_s = tfbt.elapsed_s();

    // ---------- CKKS → RLWE convert + decrypt ----------
    Timer tdec; tdec.start();
    auto polys    = SchemeletRLWEMP::convert(ctAfter, Q);  // v1.4.0 overload
    auto computed = SchemeletRLWEMP::DecryptCoeff(polys, Q, POutput, keyPair.secretKey,
                                                   ep, numSlotsCKKS, numSlots);
    std::cout << "  [time]   decrypt+convert: " << tdec.elapsed_s() << " s\n";

    // ---------- Correctness ----------
    auto exact(x);
    std::transform(x.begin(), x.end(), exact.begin(), [&](int64_t v) {
        int64_t out = func(v);
        int64_t Pout = POutput.ConvertToInt<int64_t>();
        return (out > Pout / 2) ? out - Pout : out;
    });
    int64_t mismatch = 0;
    int64_t max_err  = 0;
    for (size_t i = 0; i < computed.size(); ++i) {
        int64_t diff = std::abs(computed[i] - exact[i]) % POutput.ConvertToInt<int64_t>();
        if (diff != 0) ++mismatch;
        if (diff > max_err) max_err = diff;
    }

    // ---------- Report ----------
    double amrt_ms = (latency_s * 1000.0) / static_cast<double>(numSlots);
    std::cout << "\n========== Result ==========\n";
    std::cout << std::fixed << std::setprecision(3);
    std::cout << "AKP-FBT latency  : " << latency_s   << " s\n";
    std::cout << "Amortized        : " << std::setprecision(4) << amrt_ms << " ms / slot\n";
    std::cout << "Slots processed  : " << numSlots << "\n";
    std::cout << "Mismatches       : " << mismatch << " / " << numSlots
              << "  (max abs err = " << max_err << ")\n";

    // Compare with paper Table A1
    static const std::vector<std::pair<uint32_t,double>> paper_latency = {
        {1, 16.685}, {2, 24.392}, {4, 30.181}, {6, 39.933},
        {8, 56.593}, {10, 243.95}, {12, 706.98}, {14, 2479.2}
    };
    for (auto [lp, ref] : paper_latency) {
        if (lp == cfg.log_p) {
            std::cout << "Paper Table A1   : " << ref << " s  "
                      << "(ratio: " << (latency_s / ref) << "×)\n";
            break;
        }
    }
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " <log_p>\n"
                  << "  Supported log_p: 1 2 4 6 8 10 12 14\n";
        return 1;
    }
    uint32_t log_p = static_cast<uint32_t>(std::stoul(argv[1]));
    const AkpParams* p = find_params(log_p);
    if (!p) {
        std::cerr << "Unsupported log_p = " << log_p
                  << ".  Supported: 1 2 4 6 8 10 12 14\n";
        return 1;
    }
    benchmark_akp_fbt(*p);
    return 0;
}
