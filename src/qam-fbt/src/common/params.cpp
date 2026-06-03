#include "params.h"

#include <fstream>
#include <sstream>

namespace qamfbt::common {

const std::vector<std::string>& LedgerColumns() {
    static const std::vector<std::string> cols = {
        "run_id", "experiment", "method", "branch", "git_commit",
        "openfhe_commit", "openfhe_install_path", "linked_openfhe_path",
        "compiler", "threads", "seed", "logP", "logp", "p", "P", "q", "Q",
        "N", "L", "scaling", "key_switching", "secret_distribution",
        "hamming_weight", "lambda_est", "lambda_status",
        "correctness_status", "scaling_constraint_status", "sigma_p",
        "tau", "FPR_star", "B_star", "eta_ang", "eta_rad", "r_bd",
        "r_min", "k", "n_i", "r_i", "phi_i", "underline_d", "nd",
        "degree", "depth", "rotation_count", "conjugation_count",
        "latency_ms", "peak_ram_gb", "status", "notes"};
    return cols;
}

ParamLedgerRow::ParamLedgerRow() {
    for (const auto& c : LedgerColumns()) v_[c] = "NA";
}

ParamLedgerRow& ParamLedgerRow::set(const std::string& c,
                                    const std::string& val) {
    if (v_.count(c)) v_[c] = val;
    return *this;
}

ParamLedgerRow& ParamLedgerRow::set(const std::string& c, long long val) {
    return set(c, std::to_string(val));
}

ParamLedgerRow& ParamLedgerRow::set(const std::string& c, double val) {
    std::ostringstream o;
    o << val;
    return set(c, o.str());
}

const std::string& ParamLedgerRow::get(const std::string& c) const {
    static const std::string na = "NA";
    auto it = v_.find(c);
    return it == v_.end() ? na : it->second;
}

ParamLedgerRow& ParamLedgerRow::fillProvenance() {
#ifdef QAMFBT_GIT_BRANCH
    set("branch", std::string(QAMFBT_GIT_BRANCH));
#endif
#ifdef QAMFBT_GIT_COMMIT
    set("git_commit", std::string(QAMFBT_GIT_COMMIT));
#endif
    set("openfhe_commit", "aa8a86e1143f1e47d4354bdd757080e903ba5875");
    set("openfhe_install_path", "third_party/openfhe-1.4.0-install");
#ifdef __VERSION__
    set("compiler", std::string("gcc ") + __VERSION__);
#endif
    set("scaling", "FIXEDMANUAL");
    set("key_switching", "HYBRID");
    set("secret_distribution", "sparse_ternary");
    set("hamming_weight", 192LL);
    return *this;
}

bool ParamLedgerRow::reportable() const {
    const bool sc = get("scaling_constraint_status") == "PASS";
    const bool co = get("correctness_status") == "PASS";
    const std::string ls = get("lambda_status");
    const bool iso = (ls == "PASS" || ls == "NA-by-design");
    return sc && co && iso;
}

static std::string csvEsc(const std::string& s) {
    if (s.find_first_of(",\"\n") == std::string::npos) return s;
    std::string o = "\"";
    for (char ch : s) {
        if (ch == '"') o += '"';
        o += ch;
    }
    return o + "\"";
}

void WriteLedgerHeader(std::ostream& os) {
    const auto& c = LedgerColumns();
    for (std::size_t i = 0; i < c.size(); ++i)
        os << (i ? "," : "") << c[i];
    os << "\n";
}

void WriteLedgerRow(std::ostream& os, const ParamLedgerRow& r) {
    const auto& c = LedgerColumns();
    for (std::size_t i = 0; i < c.size(); ++i)
        os << (i ? "," : "") << csvEsc(r.get(c[i]));
    os << "\n";
}

void AppendLedgerRow(const std::string& path, const ParamLedgerRow& r) {
    bool exists = std::ifstream(path).good();
    std::ofstream os(path, std::ios::app);
    if (!os) return;
    if (!exists) WriteLedgerHeader(os);
    WriteLedgerRow(os, r);
}

}  // namespace qamfbt::common
