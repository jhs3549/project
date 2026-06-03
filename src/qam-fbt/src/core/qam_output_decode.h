// qam_output_decode.h — output decode helpers.
//
// Decode rule:
//   decoded = round(Re(output)) ;  expected = random_LUT[m]
//   match   = (decoded == expected)
// Diagnostics recorded by experiment rows: raw_output,
// decoded, expected, abs_err, rounding_margin, and batch mismatch
// statistics.  rounding_margin = distance from raw to the nearest
// integer-decision threshold expected±0.5 (small margin ⇒ fragile
// under later scaling, even when mismatch=0).

#pragma once
#include <cstdint>
#include <vector>

namespace qamfbt::core {

struct DecodeOne {
    double       raw      = 0.0;   // Re(output)
    long long    decoded  = 0;     // round(raw)
    int          expected = 0;     // LUT[m]
    double       abs_err  = 0.0;   // |raw − expected|
    double       margin   = 0.0;   // dist to nearest expected±0.5
    bool         match    = false; // decoded == expected
};

DecodeOne DecodeOutput(double raw, int expected);

struct DecodeStats {
    std::uint64_t n = 0, mismatch_count = 0;
    double max_abs_err = 0.0, mean_abs_err = 0.0;
    double min_margin = 0.0, p01_margin = 0.0, p05_margin = 0.0,
           median_margin = 0.0;
    std::uint64_t m_below_0p05 = 0, m_below_0p10 = 0;
};

// Decode raw[0..n−1] against expected[0..n−1] (= LUT in slot/m
// order) and aggregate.  raw beyond `n` (slot padding) is ignored.
DecodeStats DecodeBatch(const std::vector<double>& raw,
                        const std::vector<int>& expected);

}  // namespace qamfbt::core
