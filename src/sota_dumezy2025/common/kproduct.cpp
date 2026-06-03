#include "kproduct.h"
#include "op_counter.h"

#include <stdexcept>

namespace dumezy2025 {

CtVec KProduct(const CryptoContext<DCRTPoly>& cc,
                const std::vector<CtVec>& ctVecs) {
    OpCounter::Increment(OpKind::KProduct_Calls);
    if (ctVecs.empty()) {
        throw std::invalid_argument("KProduct: empty input vector list");
    }
    if (ctVecs.size() == 1) {
        return ctVecs[0];   // single vector, no products needed
    }

    // Working buffer (algorithm 3 line 1: paired binary-tree merge).
    // We process pairs (ctVec[2j-1], ctVec[2j]) and merge them via cross
    // products; an odd leftover is carried to the next iteration unchanged.
    std::vector<CtVec> cur = ctVecs;

    while (cur.size() > 1) {
        std::vector<CtVec> next;
        next.reserve((cur.size() + 1) / 2);

        const size_t pairs = cur.size() / 2;
        for (size_t j = 0; j < pairs; ++j) {
            const CtVec& A = cur[2 * j];     // length l1
            const CtVec& B = cur[2 * j + 1]; // length l2
            const size_t l1 = A.size();
            const size_t l2 = B.size();

            CtVec merged;
            merged.reserve(l1 * l2);
            // result index k = a + b·l1  for a∈[0,l1), b∈[0,l2)
            for (size_t b = 0; b < l2; ++b) {
                for (size_t a = 0; a < l1; ++a) {
                    auto prod = cc->EvalMult(A[a], B[b]);
                    cc->ModReduceInPlace(prod);  // FIXEDMANUAL: rescale after each mul
                    merged.push_back(std::move(prod));
                }
            }
            next.push_back(std::move(merged));
        }

        // Odd leftover propagates (Algorithm 3, line 5). It missed one level
        // of multiplication this round, so drop one limb to keep all vectors
        // at the same modulus level for the next iteration.
        if (cur.size() % 2 == 1) {
            CtVec carried;
            carried.reserve(cur.back().size());
            for (auto& ct : cur.back()) {
                auto c = ct->Clone();
                cc->LevelReduceInPlace(c, nullptr, 1);
                carried.push_back(std::move(c));
            }
            next.push_back(std::move(carried));
        }

        cur = std::move(next);
    }

    return cur[0];
}

}  // namespace dumezy2025
