// noise_measure.h — empirical sigma_p summary utilities.
//
// sigma_p is computed from pre-collected slot perturbation samples at
// the EvalLUT input. This file only performs host-side statistics.

#pragma once
#include <cstddef>
#include <vector>

namespace qamfbt::common {

struct NoiseStats {
    double   sigma_p   = 0.0;   // sample stddev of |η|
    double   mean_abs  = 0.0;
    double   max_abs   = 0.0;
    double   tail_p    = 0.0;   // empirical Pr[|η| >= threshold]
    std::size_t n      = 0;
    std::vector<double> hist;   // |η| histogram (F0 plot input)
};

// Compute sigma_p and the empirical tail probability Pr[|eta| >= thr]
// from a pre-collected sample.
NoiseStats SummarizeEta(const std::vector<double>& eta_abs,
                        double tail_threshold,
                        std::size_t hist_bins = 64);

}  // namespace qamfbt::common
