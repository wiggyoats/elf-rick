// socrates_set_cld (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/socrates_set_cld.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"
#include "physics/socrates/def_cld.hpp"
#include "physics/socrates/def_atm.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

// set_cld (socrates_set_cld.f90 lines 26-956)
void set_cld(strcld& cld, strctrl& control, strdim& dimen, strspecdata& spectrum, stratm& atm, Fa<int, 1> profile_list_a, int* n_layer_stride_p, Fa<double, 2> cloud_frac_a, Fa<double, 2> conv_frac_a, Fa<double, 2> liq_frac_a, Fa<double, 2> ice_frac_a, Fa<double, 2> liq_conv_frac_a, Fa<double, 2> ice_conv_frac_a, Fa<double, 2> liq_mmr_a, Fa<double, 2> ice_mmr_a, Fa<double, 2> liq_conv_mmr_a, Fa<double, 2> ice_conv_mmr_a, Fa<double, 2> liq_rsd_a, Fa<double, 2> ice_rsd_a, Fa<double, 2> liq_conv_rsd_a, Fa<double, 2> ice_conv_rsd_a, Fa<double, 1> cloud_frac_1d_a, Fa<double, 1> conv_frac_1d_a, Fa<double, 1> liq_frac_1d_a, Fa<double, 1> ice_frac_1d_a, Fa<double, 1> liq_conv_frac_1d_a, Fa<double, 1> ice_conv_frac_1d_a, Fa<double, 1> liq_mmr_1d_a, Fa<double, 1> ice_mmr_1d_a, Fa<double, 1> liq_conv_mmr_1d_a, Fa<double, 1> ice_conv_mmr_1d_a, Fa<double, 1> liq_rsd_1d_a, Fa<double, 1> ice_rsd_1d_a, Fa<double, 1> liq_conv_rsd_1d_a, Fa<double, 1> ice_conv_rsd_1d_a, double* cloud_vertical_decorr_p, double* conv_vertical_decorr_p, double* cloud_horizontal_rsd_p, lg* l_invert_p, lg* l_profile_last_p, lg* l_debug_p, int* i_profile_debug_p) {
  using rad_pcf::ip_cloud_homogen;
  using rad_pcf::ip_cloud_ice_water;
  using rad_pcf::ip_cloud_conv_strat;
  using rad_pcf::ip_cloud_csiw;
  using rad_pcf::ip_cloud_combine_homogen;
  using rad_pcf::ip_cloud_combine_ice_water;
  using rad_pcf::ip_cloud_split_homogen;
  using rad_pcf::ip_cloud_split_ice_water;
  using rad_pcf::i_normal;
  using errormessagelength_mod::errormessagelength;
  Fa<int, 1> profile_list = profile_list_a.rebase(1);
  Fa<double, 2> cloud_frac = cloud_frac_a.rebase(1, 1);
  Fa<double, 2> conv_frac = conv_frac_a.rebase(1, 1);
  Fa<double, 2> liq_frac = liq_frac_a.rebase(1, 1);
  Fa<double, 2> ice_frac = ice_frac_a.rebase(1, 1);
  Fa<double, 2> liq_conv_frac = liq_conv_frac_a.rebase(1, 1);
  Fa<double, 2> ice_conv_frac = ice_conv_frac_a.rebase(1, 1);
  Fa<double, 2> liq_mmr = liq_mmr_a.rebase(1, 1);
  Fa<double, 2> ice_mmr = ice_mmr_a.rebase(1, 1);
  Fa<double, 2> liq_conv_mmr = liq_conv_mmr_a.rebase(1, 1);
  Fa<double, 2> ice_conv_mmr = ice_conv_mmr_a.rebase(1, 1);
  Fa<double, 2> liq_rsd = liq_rsd_a.rebase(1, 1);
  Fa<double, 2> ice_rsd = ice_rsd_a.rebase(1, 1);
  Fa<double, 2> liq_conv_rsd = liq_conv_rsd_a.rebase(1, 1);
  Fa<double, 2> ice_conv_rsd = ice_conv_rsd_a.rebase(1, 1);
  Fa<double, 1> cloud_frac_1d = cloud_frac_1d_a.rebase(1);
  Fa<double, 1> conv_frac_1d = conv_frac_1d_a.rebase(1);
  Fa<double, 1> liq_frac_1d = liq_frac_1d_a.rebase(1);
  Fa<double, 1> ice_frac_1d = ice_frac_1d_a.rebase(1);
  Fa<double, 1> liq_conv_frac_1d = liq_conv_frac_1d_a.rebase(1);
  Fa<double, 1> ice_conv_frac_1d = ice_conv_frac_1d_a.rebase(1);
  Fa<double, 1> liq_mmr_1d = liq_mmr_1d_a.rebase(1);
  Fa<double, 1> ice_mmr_1d = ice_mmr_1d_a.rebase(1);
  Fa<double, 1> liq_conv_mmr_1d = liq_conv_mmr_1d_a.rebase(1);
  Fa<double, 1> ice_conv_mmr_1d = ice_conv_mmr_1d_a.rebase(1);
  Fa<double, 1> liq_rsd_1d = liq_rsd_1d_a.rebase(1);
  Fa<double, 1> ice_rsd_1d = ice_rsd_1d_a.rebase(1);
  Fa<double, 1> liq_conv_rsd_1d = liq_conv_rsd_1d_a.rebase(1);
  Fa<double, 1> ice_conv_rsd_1d = ice_conv_rsd_1d_a.rebase(1);
  const std::string routinename = "SET_CLD";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int kk = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ll = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> list; list.allocate(1, dimen.nd_profile);
  [[maybe_unused]] int i_phase = uninit_value<int>();
  [[maybe_unused]] int i_param_type = uninit_value<int>();
  [[maybe_unused]] int n_cloud_parameter = uninit_value<int>();
  [[maybe_unused]] int i_thin = uninit_value<int>();
  [[maybe_unused]] int i_thick = uninit_value<int>();
  [[maybe_unused]] int layer_offset = uninit_value<int>();
  [[maybe_unused]] int stride_layer = uninit_value<int>();
  [[maybe_unused]] Fal<double, 2> cond_mmr; cond_mmr.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> cond_rsd; cond_rsd.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> frac; frac.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> frac_liq; frac_liq.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> frac_ice; frac_ice.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> frac_thin; frac_thin.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> ratio_thin; ratio_thin.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] lg l_last = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_combine = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_split = 1;  // uninitialised logicals are .true. in the reference build
  static double eps = std::numeric_limits<double>::epsilon();
  static double min_cloud_fraction = 0.001;
  [[maybe_unused]] double frac_c = uninit_value<double>();
  [[maybe_unused]] double frac_m = uninit_value<double>();
  static int ierr = i_normal;
  std::string cmessage(errormessagelength, ' ');
  [[maybe_unused]] int set_n_cloud_parameter = uninit_value<int>();
  auto set_cld_field = [&](Fa<double, 2> out_field_a, Fa<double, 2> full_field_a, Fa<double, 1> oned_field_a) -> void {
    Fa<double, 2> out_field = out_field_a.rebase(1, dimen.id_cloud_top);
    Fa<double, 2> full_field = full_field_a.rebase(1, 1);
    Fa<double, 1> oned_field = oned_field_a.rebase(1);
    throw std::runtime_error("set_cld_field: lines 882-920 not ported (not run in the reference cases)");
  };
  auto split_mix_phase = [&](int i_cloud_type_water, int i_cloud_type_ice) -> void {
    [[maybe_unused]] double frac_mix = uninit_value<double>();
    [[maybe_unused]] double liq_mix_mmr = uninit_value<double>();
    [[maybe_unused]] double ice_mix_mmr = uninit_value<double>();
    throw std::runtime_error("split_mix_phase: lines 933-953 not ported (not run in the reference cases)");
  };
  allocate_cld(cld, dimen, spectrum);
  allocate_cld_prsc(cld, dimen, spectrum);
  if ((!control.l_cloud)) {
    return;
  }
  if ((profile_list.p != nullptr)) {
    throw std::runtime_error("set_cld: lines 154-154 not ported (not run in the reference cases)");
  } else {
    throw std::runtime_error("set_cld: lines 156-158 not ported (not run in the reference cases)");
  }
  layer_offset = 0;
  if ((l_invert_p != nullptr)) {
    throw std::runtime_error("set_cld: lines 163-166 not ported (not run in the reference cases)");
  }
  if ((l_profile_last_p != nullptr)) {
    throw std::runtime_error("set_cld: lines 170-170 not ported (not run in the reference cases)");
  } else {
    throw std::runtime_error("set_cld: lines 172-172 not ported (not run in the reference cases)");
  }
  if ((n_layer_stride_p != nullptr)) {
    throw std::runtime_error("set_cld: lines 177-177 not ported (not run in the reference cases)");
  } else {
    throw std::runtime_error("set_cld: lines 179-179 not ported (not run in the reference cases)");
  }
  if ((control.l_ice && control.l_drop)) {
    throw std::runtime_error("set_cld: lines 187-200 not ported (not run in the reference cases)");
  } else if ((control.l_ice && (!control.l_drop))) {
    throw std::runtime_error("set_cld: lines 202-212 not ported (not run in the reference cases)");
  } else if (((!control.l_ice) && control.l_drop)) {
    throw std::runtime_error("set_cld: lines 214-224 not ported (not run in the reference cases)");
  } else {
    throw std::runtime_error("set_cld: lines 226-228 not ported (not run in the reference cases)");
  }
  { const auto _c1 = control.i_cloud_representation;
  if (_c1 == ip_cloud_combine_homogen || _c1 == ip_cloud_combine_ice_water) {
    throw std::runtime_error("set_cld: lines 234-235 not ported (not run in the reference cases)");
  }
  else if (_c1 == ip_cloud_split_homogen || _c1 == ip_cloud_split_ice_water) {
    throw std::runtime_error("set_cld: lines 238-240 not ported (not run in the reference cases)");
  }
  else {
    throw std::runtime_error("set_cld: lines 242-243 not ported (not run in the reference cases)");
  }
  }
  {
    const auto _l9 = fview(cld.c_cloud);
    for (int _i3 = 1; _i3 <= _l9.ext[1]; ++_i3)
      for (int _i2 = 1; _i2 <= _l9.ext[0]; ++_i2)
        _l9.at(_i2, _i3) = 0.0;
  }
  {
    const auto _l17 = fview(cld.c_ratio);
    for (int _i11 = 1; _i11 <= _l17.ext[1]; ++_i11)
      for (int _i10 = 1; _i10 <= _l17.ext[0]; ++_i10)
        _l17.at(_i10, _i11) = 0.0;
  }
  { const int _e18 = cld.n_condensed;
  for (i = 1; i <= _e18; ++i) {
    throw std::runtime_error("set_cld: lines 251-463 not ported (not run in the reference cases)");
  } }
  if ((cloud_vertical_decorr_p != nullptr)) {
    throw std::runtime_error("set_cld: lines 470-470 not ported (not run in the reference cases)");
  } else {
    throw std::runtime_error("set_cld: lines 472-472 not ported (not run in the reference cases)");
  }
  if ((conv_vertical_decorr_p != nullptr)) {
    throw std::runtime_error("set_cld: lines 475-475 not ported (not run in the reference cases)");
  } else {
    throw std::runtime_error("set_cld: lines 477-477 not ported (not run in the reference cases)");
  }
  { const auto _c19 = control.i_cloud_representation;
  if (_c19 == ip_cloud_homogen || _c19 == ip_cloud_combine_homogen) {
    throw std::runtime_error("set_cld: lines 489-506 not ported (not run in the reference cases)");
  }
  else if (_c19 == ip_cloud_ice_water || _c19 == ip_cloud_combine_ice_water) {
    throw std::runtime_error("set_cld: lines 509-576 not ported (not run in the reference cases)");
  }
  else if (_c19 == ip_cloud_conv_strat || _c19 == ip_cloud_split_homogen) {
    throw std::runtime_error("set_cld: lines 579-654 not ported (not run in the reference cases)");
  }
  else if (_c19 == ip_cloud_csiw || _c19 == ip_cloud_split_ice_water) {
    throw std::runtime_error("set_cld: lines 657-801 not ported (not run in the reference cases)");
  }
  }
  if (l_combine) {
    throw std::runtime_error("set_cld: lines 807-820 not ported (not run in the reference cases)");
  }
  { const int _e20 = cld.n_condensed;
  for (i = 1; i <= _e20; ++i) {
    throw std::runtime_error("set_cld: lines 825-834 not ported (not run in the reference cases)");
  } }
  { const int _e21 = atm.n_layer;
  for (k = dimen.id_cloud_top; k <= _e21; ++k) {
    throw std::runtime_error("set_cld: lines 839-866 not ported (not run in the reference cases)");
  } }
}

}  // namespace lfric::physics
