// set_cloud_pointer (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/set_cloud_pointer.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"

namespace lfric::physics {

// set_cloud_pointer (set_cloud_pointer.f90 lines 30-192)
void set_cloud_pointer(int& ierr, int n_condensed, int* type_condensed_p, int i_cloud_representation, lg l_drop, lg l_ice, int* i_phase_cmp_p, int* i_cloud_type_p, lg* l_cloud_cmp_p, int nd_cloud_component) {
  using rad_pcf::i_err_fatal;
  using rad_pcf::ip_cloud_homogen;
  using rad_pcf::ip_cloud_combine_homogen;
  using rad_pcf::ip_cloud_ice_water;
  using rad_pcf::ip_cloud_combine_ice_water;
  using rad_pcf::ip_cloud_conv_strat;
  using rad_pcf::ip_cloud_split_homogen;
  using rad_pcf::ip_cloud_csiw;
  using rad_pcf::ip_cloud_split_ice_water;
  using rad_pcf::ip_clcmp_st_water;
  using rad_pcf::ip_clcmp_st_ice;
  using rad_pcf::ip_clcmp_cnv_water;
  using rad_pcf::ip_clcmp_cnv_ice;
  using rad_pcf::ip_cloud_type_homogen;
  using rad_pcf::ip_cloud_type_water;
  using rad_pcf::ip_cloud_type_ice;
  using rad_pcf::ip_cloud_type_strat;
  using rad_pcf::ip_cloud_type_conv;
  using rad_pcf::ip_cloud_type_sw;
  using rad_pcf::ip_cloud_type_si;
  using rad_pcf::ip_cloud_type_cw;
  using rad_pcf::ip_cloud_type_ci;
  using rad_pcf::ip_phase_water;
  using rad_pcf::ip_phase_ice;
  using errormessagelength_mod::errormessagelength;
  Fa<int, 1> type_condensed(type_condensed_p, 1, nd_cloud_component);
  Fa<int, 1> i_phase_cmp(i_phase_cmp_p, 1, nd_cloud_component);
  Fa<int, 1> i_cloud_type(i_cloud_type_p, 1, nd_cloud_component);
  Fa<lg, 1> l_cloud_cmp(l_cloud_cmp_p, 1, nd_cloud_component);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "SET_CLOUD_POINTER";
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  std::string cmessage(errormessagelength, ' ');
  { const int _e1 = n_condensed;
  for (k = 1; k <= _e1; ++k) {
    i_cloud_type(k) = 0;
    { const auto _c2 = i_cloud_representation;
    if (_c2 == ip_cloud_homogen || _c2 == ip_cloud_combine_homogen) {
      if ((type_condensed(k) == ip_clcmp_st_water)) {
        i_cloud_type(k) = ip_cloud_type_homogen;
      } else if ((type_condensed(k) == ip_clcmp_st_ice)) {
        i_cloud_type(k) = ip_cloud_type_homogen;
      }
    }
    else if (_c2 == ip_cloud_ice_water || _c2 == ip_cloud_combine_ice_water) {
      if ((type_condensed(k) == ip_clcmp_st_water)) {
        i_cloud_type(k) = ip_cloud_type_water;
      } else if ((type_condensed(k) == ip_clcmp_st_ice)) {
        i_cloud_type(k) = ip_cloud_type_ice;
      }
    }
    else if (_c2 == ip_cloud_conv_strat || _c2 == ip_cloud_split_homogen) {
      if ((type_condensed(k) == ip_clcmp_st_water)) {
        i_cloud_type(k) = ip_cloud_type_strat;
      } else if ((type_condensed(k) == ip_clcmp_st_ice)) {
        i_cloud_type(k) = ip_cloud_type_strat;
      } else if ((type_condensed(k) == ip_clcmp_cnv_water)) {
        i_cloud_type(k) = ip_cloud_type_conv;
      } else if ((type_condensed(k) == ip_clcmp_cnv_ice)) {
        i_cloud_type(k) = ip_cloud_type_conv;
      }
    }
    else if (_c2 == ip_cloud_csiw || _c2 == ip_cloud_split_ice_water) {
      if ((type_condensed(k) == ip_clcmp_st_water)) {
        i_cloud_type(k) = ip_cloud_type_sw;
      } else if ((type_condensed(k) == ip_clcmp_st_ice)) {
        i_cloud_type(k) = ip_cloud_type_si;
      } else if ((type_condensed(k) == ip_clcmp_cnv_water)) {
        i_cloud_type(k) = ip_cloud_type_cw;
      } else if ((type_condensed(k) == ip_clcmp_cnv_ice)) {
        i_cloud_type(k) = ip_cloud_type_ci;
      }
    }
    else {
      cmessage = "Invalid cloud representation";
      ierr = i_err_fatal;
      throw std::runtime_error("set_cloud_pointer: error exit (ereport): " + ftrim(cmessage));
    }
    }
    if ((i_cloud_type(k) == 0)) {
      cmessage = (std::string("A component is not compatible with the ") + std::string("representation of clouds selected."));
      ierr = i_err_fatal;
      throw std::runtime_error("set_cloud_pointer: error exit (ereport): " + ftrim(cmessage));
    }
    if ((type_condensed(k) == ip_clcmp_st_water)) {
      i_phase_cmp(k) = ip_phase_water;
      l_cloud_cmp(k) = l_drop;
    } else if ((type_condensed(k) == ip_clcmp_st_ice)) {
      i_phase_cmp(k) = ip_phase_ice;
      l_cloud_cmp(k) = l_ice;
    } else if ((type_condensed(k) == ip_clcmp_cnv_water)) {
      i_phase_cmp(k) = ip_phase_water;
      l_cloud_cmp(k) = l_drop;
    } else if ((type_condensed(k) == ip_clcmp_cnv_ice)) {
      i_phase_cmp(k) = ip_phase_ice;
      l_cloud_cmp(k) = l_ice;
    }
  } }
}

}  // namespace lfric::physics
