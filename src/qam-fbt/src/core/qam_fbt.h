// qam_fbt.h — plaintext QAM-FBT reference evaluator.
//
// Ring-split EvalLUT:  F(z,z̄) = Σ_i G_i(|z|²) · A_i(z,z̄).
// Plaintext reference that MUST reproduce an arbitrary LUT on every
// constellation node to machine precision.

#pragma once
#include "angular_selector.h"
#include "constellation.h"
#include "radial_gate.h"

#include <complex>
#include <functional>
#include <vector>

namespace qamfbt::core {

struct Node { std::uint32_t ring, t; std::complex<double> z; };

// Enumerate Z_{i,t} = r_i · e^{i(2π t/n_i + φ_i)} for the whole Θ.
std::vector<Node> EnumerateNodes(const Constellation& c);

class QamFbtPlain {
public:
    // lut(globalNodeIndex) -> real LUT value at that node.
    QamFbtPlain(const Constellation& c,
                const std::function<double(std::size_t)>& lut);

    // F(z) = Σ_i G_i(|z|²) · A_i(z)  (real part). Generic off-node
    // evaluation; numerically conditioning-limited for very large ring
    // counts with raw exact-Lagrange gates.
    double Eval(std::complex<double> z) const;

    // Node evaluation using the EXACT ring r_i² for the radial gate
    // (in the homomorphic circuit |z|²=z·z̄ is exact for a
    // constellation point — no trig round-off). Off-ring gates are
    // then exactly 0 by Lagrange construction, so this is the precise
    // ring-split semantics: F(Z_{i,t}) = A_i(Z_{i,t}). This is the
    // Plaintext correctness reference.
    double EvalAtNode(const Node& nd, const Constellation& c) const;

    const std::vector<Node>& nodes() const { return nodes_; }

private:
    std::vector<Node> nodes_;
    RadialGateBank gates_;
    std::vector<AngularSelector> sel_;   // one per ring
};

}  // namespace qamfbt::core
