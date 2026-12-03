#include "physics/socrates/spectral_bands.hpp"

#include <cstdlib>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace lfric::physics::socrates {

void read_band_limits(const lfric::NamelistFile& nml, const std::string& group, const std::string& key,
                      int n_band, std::vector<double>& wavelength_short, std::vector<double>& wavelength_long) {
  const std::string name = nml.get_string(group, key);
  std::ifstream in(name);
  if (!in) {
    const std::string cfg = nml.path();
    const auto slash = cfg.find_last_of('/');
    in.open((slash == std::string::npos ? std::string() : cfg.substr(0, slash + 1)) + name);
  }
  if (!in) throw std::runtime_error("read_band_limits: cannot open spectral file " + name);
  std::string line;
  while (std::getline(in, line)) {
    // "*BLOCK: TYPE =    1: SUBTYPE =    0: VERSION =    0"
    if (line.rfind("*BLOCK: TYPE =", 0) != 0) continue;
    int type = -1, subtype = -1;
    if (std::sscanf(line.c_str(), "*BLOCK: TYPE = %d: SUBTYPE = %d", &type, &subtype) != 2) continue;
    if (type != 1 || subtype != 0) continue;
    for (int i = 0; i < 3; ++i) std::getline(in, line);  // the three header records
    wavelength_short.assign(n_band, 0.0);
    wavelength_long.assign(n_band, 0.0);
    for (int i = 0; i < n_band; ++i) {
      std::getline(in, line);
      std::istringstream ss(line);
      int idum;
      std::string a, b;
      ss >> idum >> a >> b;
      wavelength_short[i] = std::strtod(a.c_str(), nullptr);
      wavelength_long[i] = std::strtod(b.c_str(), nullptr);
    }
    return;
  }
  throw std::runtime_error("read_band_limits: no band limits block in " + name);
}

}  // namespace lfric::physics::socrates
