// aggregate_cloud (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/aggregate_cloud.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"

namespace lfric::physics {

// aggregate_cloud (aggregate_cloud.f90 lines 31-178)
void aggregate_cloud(int& ierr, int n_profile, int n_layer, int n_cloud_top, int i_cloud, int i_cloud_representation, int n_cloud_type, double* frac_cloud_p, int* i_region_cloud_p, double* frac_region_p, int nd_profile, int nd_layer, int nd_cloud_type, int nd_region, int id_ct) {
  using rad_pcf::ip_cloud_csiw;
  using rad_pcf::ip_cloud_split_ice_water;
  using rad_pcf::ip_cloud_type_sw;
  using rad_pcf::ip_region_strat;
  using rad_pcf::ip_cloud_type_si;
  using rad_pcf::ip_cloud_type_cw;
  using rad_pcf::ip_cloud_type_ci;
  using rad_pcf::ip_region_conv;
  using rad_pcf::ip_cloud_conv_strat;
  using rad_pcf::ip_cloud_split_homogen;
  using rad_pcf::ip_cloud_type_strat;
  using rad_pcf::ip_cloud_type_conv;
  using rad_pcf::i_err_fatal;
  using rad_pcf::ip_cloud_part_corr_cnv;
  using rad_pcf::ip_cloud_triple;
  using errormessagelength_mod::errormessagelength;
  Fa<double, 3> frac_cloud(frac_cloud_p, 1, nd_profile, id_ct, nd_layer, 1, nd_cloud_type);
  Fa<int, 1> i_region_cloud(i_region_cloud_p, 1, nd_cloud_type);
  Fa<double, 3> frac_region(frac_region_p, 1, nd_profile, id_ct, nd_layer, 1, nd_region);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "AGGREGATE_CLOUD";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  std::string cmessage(errormessagelength, ' ');
  if ((((i_cloud == ip_cloud_triple)) || ((i_cloud == ip_cloud_part_corr_cnv)))) {
    { const auto _c1 = i_cloud_representation;
    if (_c1 == ip_cloud_csiw || _c1 == ip_cloud_split_ice_water) {
      { const int _e2 = n_cloud_type;
      for (k = 1; k <= _e2; ++k) {
        if ((k == ip_cloud_type_sw)) {
          i_region_cloud(k) = ip_region_strat;
        } else if ((k == ip_cloud_type_si)) {
          i_region_cloud(k) = ip_region_strat;
        } else if ((k == ip_cloud_type_cw)) {
          i_region_cloud(k) = ip_region_conv;
        } else if ((k == ip_cloud_type_ci)) {
          i_region_cloud(k) = ip_region_conv;
        }
      } }
      { const int _e3 = n_layer;
      for (i = n_cloud_top; i <= _e3; ++i) {
        { const int _e4 = n_profile;
        for (l = 1; l <= _e4; ++l) {
          frac_region(l, i, ip_region_strat) = (frac_cloud(l, i, ip_cloud_type_sw) + frac_cloud(l, i, ip_cloud_type_si));
          frac_region(l, i, ip_region_conv) = (frac_cloud(l, i, ip_cloud_type_cw) + frac_cloud(l, i, ip_cloud_type_ci));
        } }
      } }
    }
    else if (_c1 == ip_cloud_conv_strat || _c1 == ip_cloud_split_homogen) {
      { const int _e5 = n_cloud_type;
      for (k = 1; k <= _e5; ++k) {
        if ((k == ip_cloud_type_strat)) {
          i_region_cloud(k) = ip_region_strat;
        } else if ((k == ip_cloud_type_conv)) {
          i_region_cloud(k) = ip_region_conv;
        }
      } }
      { const int _e6 = n_layer;
      for (i = n_cloud_top; i <= _e6; ++i) {
        { const int _e7 = n_profile;
        for (l = 1; l <= _e7; ++l) {
          frac_region(l, i, ip_region_strat) = frac_cloud(l, i, ip_cloud_type_strat);
          frac_region(l, i, ip_region_conv) = frac_cloud(l, i, ip_cloud_type_conv);
        } }
      } }
    }
    else {
      cmessage = (std::string("*** Error: This representation of clouds is not ") + std::string("compatible with separate convective and stratiform overlap."));
      ierr = i_err_fatal;
      throw std::runtime_error("aggregate_cloud: error exit (ereport): " + ftrim(cmessage));
    }
    }
  }
}

}  // namespace lfric::physics
