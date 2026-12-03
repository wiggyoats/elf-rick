// Mirror of pftparm (JULES): emis_pft.
//
// The jules_pftparm namelist group is repeated once per plant functional type
// in configuration.nml (jules_pftparm_init_mod reads group i for pft i), but
// lfric::NamelistFile keeps only the last occurrence of a repeated group. So
// the per-pft values are read here from the text of the configuration file,
// which is found from the "--config <file>" argument of the running test
// program (the Context does not carry the path).
#pragma once

#include <cctype>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace lfric::physics::pftparm {

inline std::vector<double> emis_pft;

inline std::string config_path_from_cmdline() {
  std::ifstream in("/proc/self/cmdline", std::ios::binary);
  std::string all((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
  std::vector<std::string> args;
  std::size_t p = 0;
  while (p < all.size()) {
    const std::size_t e = all.find('\0', p);
    args.push_back(all.substr(p, e == std::string::npos ? std::string::npos : e - p));
    if (e == std::string::npos) break;
    p = e + 1;
  }
  for (std::size_t i = 0; i + 1 < args.size(); ++i)
    if (args[i] == "--config") return args[i + 1];
  throw std::runtime_error("pftparm: cannot find the configuration file name");
}

// emis_pft(i) from the &jules_pftparm groups: group n is placed at the pft
// index of its pft_name_io (jules_pftparm_init_mod); idempotent.
inline void init(const lfric::NamelistFile& nml, const std::string& path = config_path_from_cmdline()) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("pftparm: cannot open " + path);
  emis_pft.assign(nml.get_int("jules_surface_types", "npft"), 0.0);
  std::string line, name;
  double emis = 0.0;
  bool in_group = false;
  auto place = [&] {
    int i = 0;
    for (const char* k : {"brd_leaf", "ndl_leaf", "c3_grass", "c4_grass", "shrub"})
      if (name == k) i = nml.get_int("jules_surface_types", k);
    if (i < 1 || i > int(emis_pft.size())) throw std::runtime_error("pftparm: pft name " + name + " not recognised");
    emis_pft[i - 1] = emis;
  };
  while (std::getline(in, line)) {
    std::size_t b = line.find_first_not_of(" \t");
    if (b == std::string::npos) continue;
    std::string t = line.substr(b);
    for (auto& c : t) c = char(std::tolower(static_cast<unsigned char>(c)));
    if (t.rfind("&jules_pftparm", 0) == 0) in_group = true, name.clear();
    else if (in_group && t[0] == '/') in_group = false, place();
    else if (in_group && t.rfind("emis_pft_io", 0) == 0) emis = std::strtod(t.c_str() + t.find('=') + 1, nullptr);
    else if (in_group && t.rfind("pft_name_io", 0) == 0) {
      const std::size_t q1 = t.find('\'', 0), q2 = t.find('\'', q1 + 1);
      name = t.substr(q1 + 1, q2 - q1 - 1);
    }
  }
}

}  // namespace lfric::physics::pftparm
