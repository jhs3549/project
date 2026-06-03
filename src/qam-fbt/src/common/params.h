// params.h — compact parameter ledger helper for artifact runs.

#pragma once

#include <map>
#include <ostream>
#include <string>
#include <vector>

namespace qamfbt::common {

const std::vector<std::string>& LedgerColumns();

class ParamLedgerRow {
public:
    ParamLedgerRow();
    ParamLedgerRow& set(const std::string& col, const std::string& val);
    ParamLedgerRow& set(const std::string& col, long long val);
    ParamLedgerRow& set(const std::string& col, double val);
    const std::string& get(const std::string& col) const;

    ParamLedgerRow& fillProvenance();
    bool reportable() const;

private:
    std::map<std::string, std::string> v_;
};

void WriteLedgerHeader(std::ostream& os);
void WriteLedgerRow(std::ostream& os, const ParamLedgerRow& r);
void AppendLedgerRow(const std::string& path, const ParamLedgerRow& r);

}  // namespace qamfbt::common
