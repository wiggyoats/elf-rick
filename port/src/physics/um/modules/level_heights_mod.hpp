// Mirror of level_heights_mod (UM): eta_theta_levels(0:model_levels). um_domain_init sets it from the mesh's
// eta (mesh%get_eta), which set_from_mesh does; init(nml) is the fallback for kernels run without a model
// (the captured-kernel tests), from the extrusion namelist.
#pragma once

#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "infrastructure/namelist.hpp"
#include "infrastructure/um_levels.hpp"

namespace lfric::physics::level_heights_mod {

inline std::vector<double> eta_theta_levels(std::begin(lfric::um_levels::um_l85_50t_35s_85km),
                                            std::end(lfric::um_levels::um_l85_50t_35s_85km));
inline bool from_mesh = false;

// um_domain_init: eta_theta_levels = the mesh's eta.
inline void set_from_mesh(const std::vector<double>& eta) {
  eta_theta_levels = eta;
  from_mesh = true;
}

// eta_theta_levels of the extrusion namelist, as the mesh's extrusion makes them (prime extrusion). Idempotent.
inline void init(const lfric::NamelistFile& nml) {
  if (from_mesh) return;
  const std::string m = nml.get_string("extrusion", "method");
  const int n = nml.get_int("extrusion", "number_of_layers");
  std::vector<double> eta(n + 1);
  int levels = 0;
  if (const double* t = lfric::um_levels::table(m, levels)) {
    if (levels != n) throw std::runtime_error("level_heights_mod: extrusion " + m + " needs " + std::to_string(levels) + " layers");
    eta.assign(t, t + n + 1);
  } else if (m == "specified_values") {  // specified_values_extrude: 0, the namelist eta_values, 1
    const std::vector<double> ev = nml.get_real_list("extrusion", "eta_values");
    if (int(ev.size()) < n - 1) throw std::runtime_error("level_heights_mod: eta_values do not fit");
    eta[0] = 0.0;
    for (int k = 1; k <= n - 1; ++k) eta[k] = ev[k - 1];
    eta[n] = 1.0;
  } else if (m == "uniform") {
    for (int k = 0; k <= n; ++k) eta[k] = static_cast<double>(k) / static_cast<double>(n);
  } else {
    throw std::runtime_error("level_heights_mod: extrusion " + m + " not ported");
  }
  eta_theta_levels = eta;
}

}  // namespace lfric::physics::level_heights_mod
