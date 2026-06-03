#include "opcount.h"

#include <fstream>

namespace qamfbt::common {

void WriteOpCountHeader(std::ostream& os) {
    os << "run_id,method,phase,k,M,p,ct_ct_mult,ct_pt_mult,"
          "eval_chebyshev_calls,eval_chebyshev_degree_sum,"
          "rotation_count_total,rotation_count_backbone,"
          "rotation_count_lut_specific,conjugation_count,rescale_count,"
          "modreduce_count,levelreduce_count,bootstrap_or_fbt_calls,"
          "slots_mvb_calls,latency_ms,peak_ram_gb,mrot_ok,status\n";
}

void WriteOpCountRow(std::ostream& os, const OpCount& o) {
    os << o.run_id << ',' << o.method << ',' << o.phase << ',' << o.k
       << ',' << o.M << ',' << o.p << ',' << o.ct_ct_mult << ','
       << o.ct_pt_mult << ',' << o.eval_chebyshev_calls << ','
       << o.eval_chebyshev_degree_sum << ',' << o.rotation_count_total
       << ',' << o.rotation_count_backbone << ','
       << o.rotation_count_lut_specific << ',' << o.conjugation_count
       << ',' << o.rescale_count << ',' << o.modreduce_count << ','
       << o.levelreduce_count << ',' << o.bootstrap_or_fbt_calls << ','
       << o.slots_mvb_calls << ',' << o.latency_ms << ','
       << o.peak_ram_gb << ',' << (o.mrot_ok() ? 1 : 0) << ','
       << o.status << '\n';
}

void AppendOpCount(const std::string& path, const OpCount& o) {
    bool exists = std::ifstream(path).good();
    std::ofstream os(path, std::ios::app);
    if (!os) return;
    if (!exists) WriteOpCountHeader(os);
    WriteOpCountRow(os, o);
}

}  // namespace qamfbt::common
