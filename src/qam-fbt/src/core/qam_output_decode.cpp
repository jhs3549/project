#include "qam_output_decode.h"

#include <algorithm>
#include <cmath>

namespace qamfbt::core {

DecodeOne DecodeOutput(double raw, int expected) {
    DecodeOne d;
    d.raw = raw;
    d.decoded = std::llround(raw);
    d.expected = expected;
    d.abs_err = std::fabs(raw - double(expected));
    d.margin = std::min(std::fabs(raw - (double(expected) - 0.5)),
                        std::fabs(raw - (double(expected) + 0.5)));
    d.match = (d.decoded == (long long)expected);
    return d;
}

DecodeStats DecodeBatch(const std::vector<double>& raw,
                        const std::vector<int>& expected) {
    DecodeStats s;
    const std::size_t n = expected.size();
    s.n = n;
    if (n == 0) return s;
    std::vector<double> margins;
    margins.reserve(n);
    double sae = 0.0;
    for (std::size_t m = 0; m < n; ++m) {
        const double r = (m < raw.size()) ? raw[m] : 0.0;
        DecodeOne d = DecodeOutput(r, expected[m]);
        if (!d.match) ++s.mismatch_count;
        s.max_abs_err = std::max(s.max_abs_err, d.abs_err);
        sae += d.abs_err;
        margins.push_back(d.margin);
        if (d.margin < 0.05) ++s.m_below_0p05;
        if (d.margin < 0.10) ++s.m_below_0p10;
    }
    s.mean_abs_err = sae / double(n);
    std::sort(margins.begin(), margins.end());
    auto pq = [&](double q) {
        return margins[std::min(margins.size() - 1,
                                std::size_t(q * margins.size()))];
    };
    s.min_margin = margins.front();
    s.p01_margin = pq(0.01);
    s.p05_margin = pq(0.05);
    s.median_margin = pq(0.50);
    return s;
}

}  // namespace qamfbt::core
