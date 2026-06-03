// op_counter.h — E4 dynamic op-counter for backend-level operations.
//
// Counts high-level cc->Eval* call counts at the boundary of FDD inner MVB
// and HomDecoding paths. Distinct from internal OpenFHE op counts
// (which would require library-level instrumentation). The boundary
// counts are sufficient to populate the paper's E4 operation breakdown.
//
// Usage:
//   #include "op_counter.h"
//   ...
//   OpCounter::Increment(OpKind::EvalMVBPrecompute);
//
//   OpCounter::Reset();   // before measured arm
//   ... run arm ...
//   auto snap = OpCounter::Snapshot();
//
// Thread-safety: uses std::atomic for SMP correctness.

#pragma once

#include <array>
#include <atomic>
#include <cstdint>
#include <string>

namespace dumezy2025 {

enum class OpKind {
    EvalMVBPrecompute = 0,
    EvalMVBNoDecoding,
    EvalHomDecoding,
    SchemeletConvert_RLWE_to_CKKS,
    SchemeletConvert_CKKS_to_RLWE,
    SchemeletModSwitch,
    QAM_RingExtract_P1Alt,
    QAM_WithinExtract_P1Alt,
    QAM_SlotsMVB_LiveFDD,
    QAM_ModP_Reconstruct,
    KProduct_Calls,
    LUTfold_Calls,
    CMT_Combine_CTxCT,
    COUNT_,
};

constexpr std::array<const char*, static_cast<size_t>(OpKind::COUNT_)>
    OpKindNames = {
        "EvalMVBPrecompute",
        "EvalMVBNoDecoding",
        "EvalHomDecoding",
        "SchemeletConvert_RLWE_to_CKKS",
        "SchemeletConvert_CKKS_to_RLWE",
        "SchemeletModSwitch",
        "QAM_RingExtract_P1Alt",
        "QAM_WithinExtract_P1Alt",
        "QAM_SlotsMVB_LiveFDD",
        "QAM_ModP_Reconstruct",
        "KProduct_Calls",
        "LUTfold_Calls",
        "CMT_Combine_CTxCT",
};

class OpCounter {
public:
    static void Increment(OpKind k, uint64_t n = 1) {
        counters()[static_cast<size_t>(k)].fetch_add(n, std::memory_order_relaxed);
    }

    static void Reset() {
        for (auto& c : counters()) c.store(0, std::memory_order_relaxed);
    }

    struct SnapshotT {
        std::array<uint64_t, static_cast<size_t>(OpKind::COUNT_)> values{};
    };

    static SnapshotT Snapshot() {
        SnapshotT s;
        for (size_t i = 0; i < counters().size(); ++i) {
            s.values[i] = counters()[i].load(std::memory_order_relaxed);
        }
        return s;
    }

    static std::string SnapshotToCSVRow(const SnapshotT& s, const std::string& tag) {
        std::string out = tag;
        for (size_t i = 0; i < s.values.size(); ++i) {
            out += ",";
            out += std::to_string(s.values[i]);
        }
        return out;
    }

    static std::string CSVHeader(const std::string& first_col = "tag") {
        std::string out = first_col;
        for (auto* name : OpKindNames) {
            out += ",";
            out += name;
        }
        return out;
    }

private:
    static std::array<std::atomic<uint64_t>, static_cast<size_t>(OpKind::COUNT_)>&
    counters() {
        static std::array<std::atomic<uint64_t>, static_cast<size_t>(OpKind::COUNT_)> c{};
        return c;
    }
};

}  // namespace dumezy2025
