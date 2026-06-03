#include "bmt_fbt.h"
#include "bmt.h"
#include "cleaning.h"
#include "schemelet/rlwe-mp.h"

#include <cstdio>
#include <stdexcept>

namespace dumezy2025 {

using namespace lbcrypto;

std::vector<Poly>
BMT_FBT(const BinaryFBTSetup&       s,
        std::vector<Poly>           ctxtBFV,
        const std::vector<double>&  lut,
        bool                        apply_cleaning) {
    const size_t P = size_t{1} << s.log_P;
    if (lut.size() != P) {
        throw std::invalid_argument(
            "BMT_FBT: lut.size() must equal 2^(setup.log_P)");
    }

    // ── Step 1: digit decomposition  ─────────────────────────────────────
    auto fdd = FDD_binary(s, std::move(ctxtBFV));
    auto& ctDigits = fdd.ctDigits;
    const uint32_t fdd_output_level = ctDigits[0]->GetLevel();
    fprintf(stderr, "[BMT_FBT] FDD digits=%zu  per-digit lvl/nd:\n",
            ctDigits.size());
    for (size_t i = 0; i < ctDigits.size(); ++i) {
        fprintf(stderr, "  digit[%zu] lvl=%u nd=%u slots=%zu\n", i,
                (unsigned)ctDigits[i]->GetLevel(),
                (unsigned)ctDigits[i]->GetNoiseScaleDeg(),
                (size_t)ctDigits[i]->GetSlots());
    }
    if (ctDigits.size() != s.log_P) {
        throw std::runtime_error(
            "BMT_FBT: FDD produced unexpected number of digits");
    }

    // ── Step 2: optional G_id cleaning of each binary digit  ─────────────
    // Costs 2 multiplicative levels per digit (run in parallel across i).
    if (apply_cleaning) {
        for (auto& ct : ctDigits) {
            ct = apply_G_id(s.cc, ct);
        }
    }

    // ── Step 3: BMT evaluates the LUT  ───────────────────────────────────
    auto ctResultPrime = BMT(s.cc, ctDigits, lut);
    const uint32_t bmt_levels_consumed =
        ctResultPrime->GetLevel() - fdd_output_level;

    // ── Steps 4-5: SlotsToCoeffs + ModSwitch back to RLWE at outer Q.  ───
    // levelToReduce = (depthLeveledComputation - levels_consumed_by_BMT)
    // drops the spare budget so that the StC step lands the ciphertext at
    // exactly the level the precomputed standard StC matrix expects.
    ConstCiphertext<DCRTPoly> ctResultPrimeC = ctResultPrime;
    uint32_t levelToReduce = 0;
    if (s.depthLeveledComputation > bmt_levels_consumed) {
        levelToReduce = s.depthLeveledComputation - bmt_levels_consumed;
    }
    auto ctResult = s.cc->EvalHomDecoding(ctResultPrimeC,
                                            /*postScaling=*/s.scaleTHI,
                                            levelToReduce);

    // CKKS → RLWE polys at outer Q.
    ConstCiphertext<DCRTPoly> ctResultC = ctResult;
    return SchemeletRLWEMP::convert(ctResultC, s.Q);
}

}  // namespace dumezy2025
