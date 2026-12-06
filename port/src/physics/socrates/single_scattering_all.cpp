// single_scattering_all (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/single_scattering_all.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/single_scattering.hpp"
#include "physics/socrates/def_ss_prop.hpp"

namespace lfric::physics {

// single_scattering_all (single_scattering_all.f90 lines 28-147)
void single_scattering_all(int i_scatter_method_band, int n_profile, int n_layer, double* d_mass_p, lg l_cloud, int n_cloud_top, int n_cloud_type, str_ss_prop& ss_prop, double* k_gas_abs_p, int nd_profile, int nd_layer, int nd_layer_clr, int id_ct) {
  Fa<double, 2> d_mass(d_mass_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> k_gas_abs(k_gas_abs_p, 1, nd_profile, 1, nd_layer);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "SINGLE_SCATTERING_ALL";
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  single_scattering(i_scatter_method_band, n_profile, 1, (n_cloud_top - 1), d_mass.p, ss_prop.k_grey_tot_clr.p, ss_prop.k_ext_scat_clr.p, k_gas_abs.p, ss_prop.tau_clr.p, ss_prop.omega_clr.p, nd_profile, nd_layer, 1, nd_layer_clr);
  single_scattering(i_scatter_method_band, n_profile, n_cloud_top, n_layer, d_mass.p, ss_prop.k_grey_tot.sec<2>(RG(ss_prop.k_grey_tot.lbound(1), ss_prop.k_grey_tot.ubound(1), 1), RG(ss_prop.k_grey_tot.lbound(2), ss_prop.k_grey_tot.ubound(2), 1), IX(0)).p, ss_prop.k_ext_scat.sec<2>(RG(ss_prop.k_ext_scat.lbound(1), ss_prop.k_ext_scat.ubound(1), 1), RG(ss_prop.k_ext_scat.lbound(2), ss_prop.k_ext_scat.ubound(2), 1), IX(0)).p, k_gas_abs.p, ss_prop.tau.sec<2>(RG(ss_prop.tau.lbound(1), ss_prop.tau.ubound(1), 1), RG(ss_prop.tau.lbound(2), ss_prop.tau.ubound(2), 1), IX(0)).p, ss_prop.omega.sec<2>(RG(ss_prop.omega.lbound(1), ss_prop.omega.ubound(1), 1), RG(ss_prop.omega.lbound(2), ss_prop.omega.ubound(2), 1), IX(0)).p, nd_profile, nd_layer, id_ct, nd_layer);
  if (l_cloud) {
    { const int _e1 = n_cloud_type;
    for (k = 1; k <= _e1; ++k) {
      single_scattering(i_scatter_method_band, n_profile, n_cloud_top, n_layer, d_mass.p, ss_prop.k_grey_tot.sec<2>(RG(ss_prop.k_grey_tot.lbound(1), ss_prop.k_grey_tot.ubound(1), 1), RG(ss_prop.k_grey_tot.lbound(2), ss_prop.k_grey_tot.ubound(2), 1), IX(k)).p, ss_prop.k_ext_scat.sec<2>(RG(ss_prop.k_ext_scat.lbound(1), ss_prop.k_ext_scat.ubound(1), 1), RG(ss_prop.k_ext_scat.lbound(2), ss_prop.k_ext_scat.ubound(2), 1), IX(k)).p, k_gas_abs.p, ss_prop.tau.sec<2>(RG(ss_prop.tau.lbound(1), ss_prop.tau.ubound(1), 1), RG(ss_prop.tau.lbound(2), ss_prop.tau.ubound(2), 1), IX(k)).p, ss_prop.omega.sec<2>(RG(ss_prop.omega.lbound(1), ss_prop.omega.ubound(1), 1), RG(ss_prop.omega.lbound(2), ss_prop.omega.ubound(2), 1), IX(k)).p, nd_profile, nd_layer, id_ct, nd_layer);
    } }
  }
}

}  // namespace lfric::physics
