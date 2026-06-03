#include "cleaning.h"

namespace dumezy2025 {

Ciphertext<DCRTPoly> apply_G_id(const CryptoContext<DCRTPoly>& cc,
                                 const Ciphertext<DCRTPoly>& ct) {
    // G_id(X) = 3X² − 2X³
    //
    // Implementation (FIXEDMANUAL):
    //   x_sq    = ct · ct           (1 mul level → ModReduce)
    //   x_cube  = x_sq · ct         (1 mul level → ModReduce)
    //   result  = 3·x_sq − 2·x_cube (linear, no level)
    auto x_sq = cc->EvalMult(ct, ct);
    cc->ModReduceInPlace(x_sq);

    // ct must be brought to x_sq's level for the second multiplication.
    auto ct_low = ct->Clone();
    cc->LevelReduceInPlace(ct_low, nullptr, 1);

    auto x_cube = cc->EvalMult(x_sq, ct_low);
    cc->ModReduceInPlace(x_cube);

    // Bring x_sq to x_cube's level (drop one limb) for the linear combination.
    auto x_sq_low = x_sq->Clone();
    cc->LevelReduceInPlace(x_sq_low, nullptr, 1);

    auto three_x_sq = cc->EvalMult(x_sq_low, 3.0);
    auto two_x_cube = cc->EvalMult(x_cube, 2.0);

    return cc->EvalSub(three_x_sq, two_x_cube);
}

Ciphertext<DCRTPoly> apply_G_and(const CryptoContext<DCRTPoly>& cc,
                                  const Ciphertext<DCRTPoly>& ct_x,
                                  const Ciphertext<DCRTPoly>& ct_y) {
    // G_and(X, Y) = X²Y² · (5 − 2X − 2Y)
    //             = 5X²Y² − 2X³Y² − 2X²Y³
    //
    // Level usage: x², y², x²·y², (x²y²)·(5 − 2X − 2Y)  ⇒ 3 mul levels.

    // x², y² (level +1 each after ModReduce).
    auto x_sq = cc->EvalMult(ct_x, ct_x);
    cc->ModReduceInPlace(x_sq);
    auto y_sq = cc->EvalMult(ct_y, ct_y);
    cc->ModReduceInPlace(y_sq);

    // x²·y² (level +2 after ModReduce).
    auto xy_sq = cc->EvalMult(x_sq, y_sq);
    cc->ModReduceInPlace(xy_sq);

    // Linear factor (5 − 2X − 2Y) at level matching xy_sq:
    //   2X + 2Y at the bottom level, subtracted from 5.
    auto two_x = cc->EvalMult(ct_x, 2.0);
    auto two_y = cc->EvalMult(ct_y, 2.0);
    auto sum_2xy = cc->EvalAdd(two_x, two_y);                // 2X + 2Y, level 0
    auto linear  = cc->EvalSub(5.0, sum_2xy);                // 5 − 2X − 2Y

    // Bring `linear` to xy_sq's level (drop 2 limbs, since xy_sq is at +2).
    auto linear_low = linear->Clone();
    cc->LevelReduceInPlace(linear_low, nullptr, 2);

    auto result = cc->EvalMult(xy_sq, linear_low);
    cc->ModReduceInPlace(result);
    return result;
}

}  // namespace dumezy2025
