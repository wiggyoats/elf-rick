// socrates_cloud_ext_diag (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/socrates_cloud_ext_diag.hpp"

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
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

// cloud_ext_diag (socrates_cloud_ext_diag.f90 lines 26-183)
void cloud_ext_diag(Fa<double, 2> cloud_solar_extinction_a, strctrl& control, strdim& dimen, strspecdata& spectrum, stratm& atm, strcld& cld, Fa<int, 1> list_a, int layer_offset, lg l_last) {
  using rad_pcf::i_normal;
  using errormessagelength_mod::errormessagelength;
  Fa<double, 2> cloud_solar_extinction = cloud_solar_extinction_a;
  Fa<int, 1> list = list_a.rebase(1);
  const std::string routinename = "CLOUD_EXT_DIAG";
  [[maybe_unused]] int i_band = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int ii = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ll = uninit_value<int>();
  [[maybe_unused]] int n_cloud_top = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> n_cloud_profile; n_cloud_profile.allocate(dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] Fal<int, 2> i_cloud_profile; i_cloud_profile.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] double solar_fraction = uninit_value<double>();
  [[maybe_unused]] Fal<double, 2> k_ext_tot_cloud_comp; k_ext_tot_cloud_comp.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  static int ierr = i_normal;
  std::string cmessage(errormessagelength, ' ');
  throw std::runtime_error("cloud_ext_diag: lines 94-181 not ported (not run in the reference cases)");
}

}  // namespace lfric::physics
