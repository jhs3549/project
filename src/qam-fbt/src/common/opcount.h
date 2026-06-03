// opcount.h — operation-count helpers for E4.
//
// Invariant: the QAM-FBT LUT layer uses zero
// LUT-specific rotations. Backbone/CtS rotations are a SEPARATE
// category and must never be conflated with LUT-specific ones.

#pragma once
#include <cstdint>
#include <ostream>
#include <string>

namespace qamfbt::common {

struct OpCount {
    std::string run_id, method, phase;
    std::uint32_t k = 0;
    std::uint64_t M = 0;
    std::uint32_t p = 0;
    std::uint64_t ct_ct_mult = 0;
    std::uint64_t ct_pt_mult = 0;
    std::uint64_t eval_chebyshev_calls = 0;
    std::uint64_t eval_chebyshev_degree_sum = 0;
    std::uint64_t rotation_count_total = 0;
    std::uint64_t rotation_count_backbone = 0;       // CtS/StC/bootstrap
    std::uint64_t rotation_count_lut_specific = 0;   // MUST stay 0
    std::uint64_t conjugation_count = 0;
    std::uint64_t rescale_count = 0;
    std::uint64_t modreduce_count = 0;
    std::uint64_t levelreduce_count = 0;
    std::uint64_t bootstrap_or_fbt_calls = 0;
    std::uint64_t slots_mvb_calls = 0;
    double latency_ms = 0.0;
    double peak_ram_gb = 0.0;
    std::string status;

    bool mrot_ok() const { return rotation_count_lut_specific == 0; }
};

void WriteOpCountHeader(std::ostream& os);
void WriteOpCountRow(std::ostream& os, const OpCount& o);
// Append to `path`, writing the header if the file is new.
void AppendOpCount(const std::string& path, const OpCount& o);

}  // namespace qamfbt::common
