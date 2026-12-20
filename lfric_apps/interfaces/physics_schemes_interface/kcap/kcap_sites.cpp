// The kernel call sites of the lfric_atm captures (reference/kcap/manifest.json): kcap::site_args, which the capture
// harness in lfric_core (support/kcap.cpp) declares and the application that owns the captures defines.
#include "support/kcap.hpp"

#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace lfric::kcap {

namespace {
struct SiteArg {
  const char* key;
  int literal;
  const char* name;
  const char* expr;
};
const SiteArg site_table[] = {
#include "interfaces/physics_schemes_interface/kcap/kcap_sites.inc"
};
}  // namespace

const std::vector<Arg>& site_args(const std::string& key) {
  static std::map<std::string, std::vector<Arg>> m;
  if (m.empty())
    for (const auto& s : site_table) m[s.key].push_back(Arg{s.expr, s.name, s.literal != 0});
  auto it = m.find(key);
  if (it == m.end()) throw std::runtime_error("kcap: no call site " + key + " in kcap_sites.inc");
  return it->second;
}

}  // namespace lfric::kcap
