// Mirror of cderived_mod (UM): delta_lambda, delta_phi, as set in um_domain_init_mod.
#pragma once

#include <cstdlib>
#include <stdexcept>
#include <string>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::cderived_mod {

// rmdi until set (host_module_variables.cpp: UKCA declares them in its host interface)
extern double delta_lambda;
extern double delta_phi;

// um_domain_init_mod: delta_lambda = sum_delta / (sum_ones * planet_radius), the sum of delta_at_wtheta
// over the undf_wtheta Wtheta dofs of the mesh. For a planar mesh of square cells delta_at_wtheta is
// the cell width dx everywhere (the mesh name carries it: mesh_<name>-<dx>x<dy>).
inline void init(const lfric::NamelistFile& nml, int undf_wtheta) {
  if (nml.get_string("base_mesh", "geometry") != "planar") {
    // (a non-planar mesh: AtmPhysics::geometry has set both from its delta_at_wtheta field)
    if (delta_lambda != -1073741824.0) return;
    throw std::runtime_error("cderived_mod: delta_lambda of a non-planar mesh not ported");
  }
  const std::string prefix = nml.get_string("base_mesh", "file_prefix");
  const auto dash = prefix.rfind('-');
  const auto x = prefix.find('x', dash);
  if (dash == std::string::npos || x == std::string::npos)
    throw std::runtime_error("cderived_mod: cannot read the cell size from the mesh name " + prefix);
  const double dx = std::atof(prefix.substr(dash + 1, x - dash - 1).c_str());
  const double dy = std::atof(prefix.substr(x + 1).c_str());
  if (dx != dy) throw std::runtime_error("cderived_mod: non-square cells not ported");
  const double sum_delta = double(undf_wtheta) * dx;
  const double sum_ones = double(undf_wtheta);
  const double planet_radius = nml.get_real("extrusion", "planet_radius");
  delta_lambda = sum_delta / (sum_ones * planet_radius);
  delta_phi = delta_lambda;
}

}  // namespace lfric::physics::cderived_mod
