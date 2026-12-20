// ukca_radaer_prepare (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_radaer_prepare.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/chemistry_constants_mod.hpp"

namespace lfric::physics::uk {

// ukca_radaer_prepare (ukca_radaer_prepare.f90 lines 36-192)
void ukca_radaer_prepare(int n_profile, int n_layer, int n_ukca_mode, int n_ukca_cpnt, int npd_profile, int npd_layer, int npd_aerosol_mode, int nmodes, int ncp_max, int* i_cpnt_index_p, int* n_cpnt_in_mode_p, double* ukca_mix_ratio_p, double* ukca_modal_nbr_p, double* pressure_p, double* temperature_p, double* ukca_modal_mixr_p, double* ukca_modal_number_p) {
  using chemistry_constants_mod::boltzmann;
  V2<int> i_cpnt_index{i_cpnt_index_p, 1, (ncp_max), 1, (nmodes)};
  V1<int> n_cpnt_in_mode{n_cpnt_in_mode_p, 1};
  V3<double> ukca_mix_ratio{ukca_mix_ratio_p, 1, (n_ukca_cpnt), 1, (npd_profile), 1, (npd_layer)};
  V3<double> ukca_modal_nbr{ukca_modal_nbr_p, 1, (npd_profile), 1, (npd_layer), 1, (n_ukca_mode)};
  V2<double> pressure{pressure_p, 1, (npd_profile), 1, (npd_layer)};
  V2<double> temperature{temperature_p, 1, (npd_profile), 1, (npd_layer)};
  V3<double> ukca_modal_mixr{ukca_modal_mixr_p, 1, (npd_profile), 1, (npd_layer), 1, (npd_aerosol_mode)};
  V3<double> ukca_modal_number{ukca_modal_number_p, 1, (npd_profile), 1, (npd_layer), 1, (n_ukca_mode)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_RADAER_PREPARE";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int profile = uninit_value<int>();
  [[maybe_unused]] int this_cpnt = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = n_ukca_mode;
  for (j = 1; j <= _e1; ++j) {
    { const int _e2 = n_layer;
    for (k = 1; k <= _e2; ++k) {
      { const int _e3 = n_profile;
      for (profile = 1; profile <= _e3; ++profile) {
        ukca_modal_mixr(profile, k, j) = 0.0;
      } }
    } }
  } }
  { const int _e4 = n_ukca_mode;
  for (j = 1; j <= _e4; ++j) {
    { const int _e5 = n_cpnt_in_mode(j);
    for (i = 1; i <= _e5; ++i) {
      this_cpnt = i_cpnt_index(i, j);
      { const int _e6 = n_layer;
      for (k = 1; k <= _e6; ++k) {
        { const int _e7 = n_profile;
        for (profile = 1; profile <= _e7; ++profile) {
          ukca_modal_mixr(profile, k, j) = (ukca_modal_mixr(profile, k, j) + ukca_mix_ratio(this_cpnt, profile, k));
        } }
      } }
    } }
  } }
  { const int _e8 = n_ukca_mode;
  for (j = 1; j <= _e8; ++j) {
    { const int _e9 = n_layer;
    for (k = 1; k <= _e9; ++k) {
      { const int _e10 = n_profile;
      for (profile = 1; profile <= _e10; ++profile) {
        ukca_modal_number(profile, k, j) = ((ukca_modal_nbr(profile, k, j) * pressure(profile, k)) / ((boltzmann * temperature(profile, k))));
      } }
    } }
  } }
  return;
}

}  // namespace lfric::physics::uk
