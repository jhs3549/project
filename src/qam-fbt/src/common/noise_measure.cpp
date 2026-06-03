#include "noise_measure.h"

#include <algorithm>
#include <cmath>

namespace qamfbt::common {

NoiseStats SummarizeEta(const std::vector<double>& e,
                        double tail_threshold, std::size_t bins) {
    NoiseStats s;
    s.n = e.size();
    if (e.empty()) return s;
    double sum = 0.0, mx = 0.0;
    std::size_t tail = 0;
    for (double v : e) {
        double a = std::fabs(v);
        sum += a; mx = std::max(mx, a);
        if (a >= tail_threshold) ++tail;
    }
    s.mean_abs = sum / double(s.n);
    s.max_abs  = mx;
    s.tail_p   = double(tail) / double(s.n);
    double var = 0.0;
    for (double v : e) { double d = std::fabs(v) - s.mean_abs; var += d * d; }
    s.sigma_p = std::sqrt(var / double(std::max<std::size_t>(s.n - 1, 1)));
    s.hist.assign(bins, 0.0);
    if (mx > 0.0)
        for (double v : e) {
            std::size_t b = std::min(bins - 1,
                std::size_t(std::fabs(v) / mx * double(bins)));
            s.hist[b] += 1.0;
        }
    return s;
}

}  // namespace qamfbt::common
