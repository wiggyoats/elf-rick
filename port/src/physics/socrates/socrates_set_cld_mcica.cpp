// socrates_set_cld_mcica (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/socrates_set_cld_mcica.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"
#include "physics/socrates/def_atm.hpp"
#include "physics/socrates/def_cld.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_mcica.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

// set_cld_mcica (socrates_set_cld_mcica.f90 lines 26-239)
void set_cld_mcica(strcld& cld, strmcica& mcica_data, strctrl& control, strdim& dimen, strspecdata& spectrum, stratm& atm, Fa<int, 1> profile_list_a, Fa<int, 1> rand_seed_a) {
  using rad_pcf::ip_cloud_off;
  using rad_pcf::ip_cloud_mcica;
  using rad_pcf::i_normal;
  using errormessagelength_mod::errormessagelength;
  Fa<int, 1> profile_list = profile_list_a.rebase(1);
  Fa<int, 1> rand_seed = rand_seed_a.rebase(1);
  const std::string routinename = "SET_CLD_MCICA";
  [[maybe_unused]] Fal<double, 2> dp_corr_cloud; dp_corr_cloud.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> dp_corr_cond; dp_corr_cond.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> cond_rsd; cond_rsd.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> sum_weight; sum_weight.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> weight; weight.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] Fal<int, 1> rnd_seed; rnd_seed.allocate(1, dimen.nd_profile);
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> list; list.allocate(1, dimen.nd_profile);
  [[maybe_unused]] int i_k = uninit_value<int>();
  [[maybe_unused]] int i_band = uninit_value<int>();
  [[maybe_unused]] int n_k = uninit_value<int>();
  [[maybe_unused]] int n_subcol_fill = uninit_value<int>();
  static int ierr = i_normal;
  std::string cmessage(errormessagelength, ' ');
  if (((control.i_cloud_representation != ip_cloud_off) && (control.i_cloud == ip_cloud_mcica))) {
    throw std::runtime_error("set_cld_mcica: lines 97-235 not ported (not run in the reference cases)");
  }
}

}  // namespace lfric::physics
