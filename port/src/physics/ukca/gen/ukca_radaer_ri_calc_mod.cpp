// ukca_radaer_ri_calc_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_radaer_ri_calc_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_radaer_struct_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/um/modules/ukca_option_mod.hpp"

namespace lfric::physics::uk {

// ukca_radaer_ri_calc (ukca_radaer_ri_calc_mod.f90 lines 49-301)
void ukca_radaer_ri_calc(int nmodes, int ncp_max, int ncp_max_x_nmodes, int* i_cpnt_index_p, int* i_cpnt_type_p, int* n_cpnt_in_mode_p, lg l_nitrate, lg* l_soluble_p, lg l_sustrat, double* refr_real_p, double* refr_imag_p, double* ukca_cpnt_volume_p, double ukca_modal_volume, double ukca_water_volume, int i_mode, int n_ukca_cpnt, lg l_in_stratosphere, int i_ukca_tune_bc, int i_glomap_clim_tune_bc, int i_ukca_radaer_prescribe_ssa, double& re_m, double& im_m) {
  using ukca_radaer_struct_mod::ip_ukca_h2so4;
  using ukca_radaer_struct_mod::ip_ukca_water;
  using ukca_mode_setup::cp_su;
  using ukca_mode_setup::cp_bc;
  using ukca_option_mod::do_not_prescribe;
  V2<int> i_cpnt_index{i_cpnt_index_p, 1, (ncp_max), 1, (nmodes)};
  V1<int> i_cpnt_type{i_cpnt_type_p, 1};
  V1<int> n_cpnt_in_mode{n_cpnt_in_mode_p, 1};
  V1<lg> l_soluble{l_soluble_p, 1};
  V1<double> refr_real{refr_real_p, 1};
  V1<double> refr_imag{refr_imag_p, 1};
  V1<double> ukca_cpnt_volume{ukca_cpnt_volume_p, 1};
  const int i_ukca_bc_mg_mix = 2;
  [[maybe_unused]] double ukca_modal_bc_vol = uninit_value<double>();
  // hand: complex refr_mix (only the unported Maxwell-Garnett branch)
  [[maybe_unused]] int i_cmpt = uninit_value<int>();
  [[maybe_unused]] int this_cpnt = uninit_value<int>();
  [[maybe_unused]] int this_cpnt_type = uninit_value<int>();
  [[maybe_unused]] lg l_mg_mix = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  re_m = 0.0e+00;
  im_m = 0.0e+00;
  ukca_modal_bc_vol = 0.0e+00;
  l_mg_mix = false;
  if ((i_ukca_radaer_prescribe_ssa != do_not_prescribe)) {
    throw std::runtime_error("ukca_radaer_ri_calc: lines 165-198 not ported (not run in the BOMEX reference)");
  } else {
    { const int _e1 = n_cpnt_in_mode(i_mode);
    for (i_cmpt = 1; i_cmpt <= _e1; ++i_cmpt) {
      this_cpnt = i_cpnt_index(i_cmpt, i_mode);
      if ((((l_sustrat && ((i_cpnt_type(this_cpnt) == cp_su))) && l_in_stratosphere) && ((!l_nitrate)))) {
        this_cpnt_type = ip_ukca_h2so4;
      } else {
        this_cpnt_type = i_cpnt_type(this_cpnt);
      }
      if ((((((i_ukca_tune_bc == i_ukca_bc_mg_mix) || (i_glomap_clim_tune_bc == i_ukca_bc_mg_mix))) && (this_cpnt_type == cp_bc)) && (ukca_cpnt_volume(this_cpnt) > 0.0))) {
        l_mg_mix = true;
        ukca_modal_bc_vol = ukca_cpnt_volume(this_cpnt);
      } else {
        re_m = (re_m + (ukca_cpnt_volume(this_cpnt) * refr_real(this_cpnt_type)));
        im_m = (im_m + (ukca_cpnt_volume(this_cpnt) * refr_imag(this_cpnt_type)));
      }
    } }
    if (l_soluble(i_mode)) {
      re_m = (re_m + (ukca_water_volume * refr_real(ip_ukca_water)));
      im_m = (im_m + (ukca_water_volume * refr_imag(ip_ukca_water)));
    }
    if (l_mg_mix) {
      throw std::runtime_error("ukca_radaer_ri_calc: lines 273-290 not ported (not run in the BOMEX reference)");
    } else {
      re_m = (re_m / ukca_modal_volume);
      im_m = (im_m / ukca_modal_volume);
    }
  }
  return;
}

}  // namespace lfric::physics::uk
