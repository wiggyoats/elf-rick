// set_n_cloud_parameter (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/set_n_cloud_parameter.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"

namespace lfric::physics {

// set_n_cloud_parameter (set_n_cloud_parameter.f90 lines 27-120)
int set_n_cloud_parameter(int i_scheme, int i_component, int n_phase_term) {
  using rad_pcf::ip_ackerman_stephens;
  using rad_pcf::ip_clcmp_cnv_ice;
  using rad_pcf::ip_clcmp_cnv_water;
  using rad_pcf::ip_clcmp_st_ice;
  using rad_pcf::ip_clcmp_st_water;
  using rad_pcf::ip_drop_pade_2;
  using rad_pcf::ip_drop_pade_2_phf;
  using rad_pcf::ip_ice_adt;
  using rad_pcf::ip_ice_adt_10;
  using rad_pcf::ip_ice_baran;
  using rad_pcf::ip_ice_fu_ir;
  using rad_pcf::ip_ice_fu_phf;
  using rad_pcf::ip_ice_fu_solar;
  using rad_pcf::ip_ice_iwc_only;
  using rad_pcf::ip_ice_t_iwc;
  using rad_pcf::ip_ps_size_phf;
  using rad_pcf::ip_slingo_schr_ice_phf;
  using rad_pcf::ip_slingo_schr_phf;
  using rad_pcf::ip_slingo_schrecker;
  using rad_pcf::ip_slingo_schrecker_ice;
  using rad_pcf::ip_sun_shine_vn2_ir;
  using rad_pcf::ip_sun_shine_vn2_vis;
  using rad_pcf::ip_ice_pade_2_phf;
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "SET_N_CLOUD_PARAMETER";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  int set_n_cloud_parameter = uninit_value<int>();
  if ((((i_component == ip_clcmp_st_water)) || ((i_component == ip_clcmp_cnv_water)))) {
    if ((i_scheme == ip_slingo_schrecker)) {
      set_n_cloud_parameter = 6;
    } else if ((i_scheme == ip_ackerman_stephens)) {
      set_n_cloud_parameter = 9;
    } else if ((i_scheme == ip_drop_pade_2)) {
      set_n_cloud_parameter = 16;
    } else if ((i_scheme == ip_slingo_schr_phf)) {
      set_n_cloud_parameter = (4 + (2 * n_phase_term));
    } else if ((i_scheme == ip_drop_pade_2_phf)) {
      set_n_cloud_parameter = (11 + (5 * n_phase_term));
    } else if ((i_scheme == ip_ps_size_phf)) {
      set_n_cloud_parameter = (11 + (5 * n_phase_term));
    }
  } else if ((((i_component == ip_clcmp_st_ice)) || ((i_component == ip_clcmp_cnv_ice)))) {
    if ((i_scheme == ip_slingo_schrecker_ice)) {
      set_n_cloud_parameter = 6;
    } else if ((i_scheme == ip_ice_adt)) {
      set_n_cloud_parameter = 30;
    } else if ((i_scheme == ip_ice_adt_10)) {
      set_n_cloud_parameter = 36;
    } else if ((i_scheme == ip_sun_shine_vn2_vis)) {
      set_n_cloud_parameter = 6;
    } else if ((i_scheme == ip_sun_shine_vn2_ir)) {
      set_n_cloud_parameter = 0;
    } else if ((i_scheme == ip_ice_fu_solar)) {
      set_n_cloud_parameter = 14;
    } else if ((i_scheme == ip_ice_fu_ir)) {
      set_n_cloud_parameter = 10;
    } else if ((i_scheme == ip_slingo_schr_ice_phf)) {
      set_n_cloud_parameter = (4 + (2 * n_phase_term));
    } else if ((i_scheme == ip_ice_fu_phf)) {
      set_n_cloud_parameter = (9 + (5 * n_phase_term));
    } else if ((i_scheme == ip_ice_t_iwc)) {
      set_n_cloud_parameter = 9;
    } else if ((i_scheme == ip_ice_iwc_only)) {
      set_n_cloud_parameter = 4;
    } else if ((i_scheme == ip_ice_baran)) {
      set_n_cloud_parameter = 5;
    } else if ((i_scheme == ip_ice_pade_2_phf)) {
      set_n_cloud_parameter = (11 + (5 * n_phase_term));
    }
  }
  return set_n_cloud_parameter;
}

}  // namespace lfric::physics
