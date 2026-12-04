// socrates_set_cld_dim (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/socrates_set_cld_dim.hpp"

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

// set_cld_dim (socrates_set_cld_dim.f90 lines 26-489)
void set_cld_dim(strcld& cld, strctrl& control, strdim& dimen, strspecdata& spectrum, stratm& atm, Fa<int, 1> profile_list_a, int* n_layer_stride_p, Fa<double, 2> liq_nc_a, Fa<double, 2> ice_nc_a, Fa<double, 2> liq_conv_nc_a, Fa<double, 2> ice_conv_nc_a, Fa<double, 2> liq_dim_a, Fa<double, 2> ice_dim_a, Fa<double, 2> liq_conv_dim_a, Fa<double, 2> ice_conv_dim_a, Fa<double, 1> liq_nc_1d_a, Fa<double, 1> ice_nc_1d_a, Fa<double, 1> liq_conv_nc_1d_a, Fa<double, 1> ice_conv_nc_1d_a, Fa<double, 1> liq_dim_1d_a, Fa<double, 1> ice_dim_1d_a, Fa<double, 1> liq_conv_dim_1d_a, Fa<double, 1> ice_conv_dim_1d_a, double* liq_dim_constant_p, double* liq_conv_dim_constant_p, double* liq_dim_aparam_p, double* liq_dim_bparam_p, lg* l_invert_p, lg* l_profile_last_p, lg* l_debug_p, int* i_profile_debug_p) {
  using rad_pcf::ip_cloud_combine_homogen;
  using rad_pcf::ip_cloud_combine_ice_water;
  using rad_pcf::ip_cloud_split_homogen;
  using rad_pcf::ip_cloud_split_ice_water;
  using rad_pcf::i_normal;
  using errormessagelength_mod::errormessagelength;
  Fa<int, 1> profile_list = profile_list_a.rebase(1);
  Fa<double, 2> liq_nc = liq_nc_a.rebase(1, 1);
  Fa<double, 2> ice_nc = ice_nc_a.rebase(1, 1);
  Fa<double, 2> liq_conv_nc = liq_conv_nc_a.rebase(1, 1);
  Fa<double, 2> ice_conv_nc = ice_conv_nc_a.rebase(1, 1);
  Fa<double, 2> liq_dim = liq_dim_a.rebase(1, 1);
  Fa<double, 2> ice_dim = ice_dim_a.rebase(1, 1);
  Fa<double, 2> liq_conv_dim = liq_conv_dim_a.rebase(1, 1);
  Fa<double, 2> ice_conv_dim = ice_conv_dim_a.rebase(1, 1);
  Fa<double, 1> liq_nc_1d = liq_nc_1d_a.rebase(1);
  Fa<double, 1> ice_nc_1d = ice_nc_1d_a.rebase(1);
  Fa<double, 1> liq_conv_nc_1d = liq_conv_nc_1d_a.rebase(1);
  Fa<double, 1> ice_conv_nc_1d = ice_conv_nc_1d_a.rebase(1);
  Fa<double, 1> liq_dim_1d = liq_dim_1d_a.rebase(1);
  Fa<double, 1> ice_dim_1d = ice_dim_1d_a.rebase(1);
  Fa<double, 1> liq_conv_dim_1d = liq_conv_dim_1d_a.rebase(1);
  Fa<double, 1> ice_conv_dim_1d = ice_conv_dim_1d_a.rebase(1);
  const std::string routinename = "SET_CLD_DIM";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int kk = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ll = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> list; list.allocate(1, dimen.nd_profile);
  [[maybe_unused]] int i_param_type = uninit_value<int>();
  [[maybe_unused]] int layer_offset = uninit_value<int>();
  [[maybe_unused]] int stride_layer = uninit_value<int>();
  [[maybe_unused]] lg l_last = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_combine = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_split = 1;  // uninitialised logicals are .true. in the reference build
  static int ierr = i_normal;
  std::string cmessage(errormessagelength, ' ');
  auto set_cld_field = [&](Fa<double, 2> out_field_a, Fa<double, 2> full_field_a, Fa<double, 1> oned_field_a) -> void {
    Fa<double, 2> out_field = out_field_a.rebase(1, dimen.id_cloud_top);
    Fa<double, 2> full_field = full_field_a.rebase(1, 1);
    Fa<double, 1> oned_field = oned_field_a.rebase(1);
    throw std::runtime_error("set_cld_field: lines 259-297 not ported (not run in the reference cases)");
  };
  auto set_liq_dim = [&](Fa<double, 2> full_nc_a, Fa<double, 1> oned_nc_a) -> void {
    Fa<double, 2> full_nc = full_nc_a.rebase(1, 1);
    Fa<double, 1> oned_nc = oned_nc_a.rebase(1);
    constexpr double eps = std::numeric_limits<double>::epsilon();
    [[maybe_unused]] Fal<double, 2> cdnc; cdnc.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
    [[maybe_unused]] double aparam = uninit_value<double>();
    [[maybe_unused]] double bparam = uninit_value<double>();
    [[maybe_unused]] double beta = uninit_value<double>();
    throw std::runtime_error("set_liq_dim: lines 321-351 not ported (not run in the reference cases)");
  };
  auto set_ice_dim = [&](Fa<double, 2> full_nc_a, Fa<double, 1> oned_nc_a, Fa<double, 2> full_conv_nc_a, Fa<double, 1> oned_conv_nc_a) -> void {
    Fa<double, 2> full_nc = full_nc_a.rebase(1, 1);
    Fa<double, 1> oned_nc = oned_nc_a.rebase(1);
    Fa<double, 2> full_conv_nc = full_conv_nc_a.rebase(1, 1);
    Fa<double, 1> oned_conv_nc = oned_conv_nc_a.rebase(1);
    constexpr double eps = std::numeric_limits<double>::epsilon();
    constexpr double min_cinc = std::numeric_limits<double>::min();
    constexpr double a0_agg_cold = 7.5094588e-04;
    constexpr double b0_agg_cold = 5.0830326e-07;
    constexpr double a0_agg_warm = 1.3505403e-04;
    constexpr double b0_agg_warm = 2.6517429e-05;
    constexpr double t_switch = 216.208;
    constexpr double t0_agg = 279.5;
    constexpr double s0_agg = 0.05;
    constexpr double dge2de = (((3.0 / 2.0)) * ((3.0 / ((2.0 * std::sqrt(3.0))))));
    constexpr double m_ice_baran = 1.868e-6;
    constexpr double n_ice_baran = 353.613e-6;
    constexpr double rho_ice = 9.17e+02;
    [[maybe_unused]] Fal<double, 2> cinc; cinc.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
    [[maybe_unused]] Fal<double, 2> cinc_conv; cinc_conv.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
    [[maybe_unused]] double cinc_incloud = uninit_value<double>();
    throw std::runtime_error("set_ice_dim: lines 396-485 not ported (not run in the reference cases)");
  };
  if ((!control.l_cloud)) {
    return;
  }
  if ((profile_list.p != nullptr)) {
    throw std::runtime_error("set_cld_dim: lines 121-121 not ported (not run in the reference cases)");
  } else {
    throw std::runtime_error("set_cld_dim: lines 123-125 not ported (not run in the reference cases)");
  }
  layer_offset = 0;
  if ((l_invert_p != nullptr)) {
    throw std::runtime_error("set_cld_dim: lines 130-133 not ported (not run in the reference cases)");
  }
  if ((l_profile_last_p != nullptr)) {
    throw std::runtime_error("set_cld_dim: lines 137-137 not ported (not run in the reference cases)");
  } else {
    throw std::runtime_error("set_cld_dim: lines 139-139 not ported (not run in the reference cases)");
  }
  if ((n_layer_stride_p != nullptr)) {
    throw std::runtime_error("set_cld_dim: lines 144-144 not ported (not run in the reference cases)");
  } else {
    throw std::runtime_error("set_cld_dim: lines 146-146 not ported (not run in the reference cases)");
  }
  { const auto _c1 = control.i_cloud_representation;
  if (_c1 == ip_cloud_combine_homogen || _c1 == ip_cloud_combine_ice_water) {
    throw std::runtime_error("set_cld_dim: lines 153-154 not ported (not run in the reference cases)");
  }
  else if (_c1 == ip_cloud_split_homogen || _c1 == ip_cloud_split_ice_water) {
    throw std::runtime_error("set_cld_dim: lines 158-159 not ported (not run in the reference cases)");
  }
  else {
    throw std::runtime_error("set_cld_dim: lines 161-162 not ported (not run in the reference cases)");
  }
  }
  { const int _e2 = cld.n_condensed;
  for (i = 1; i <= _e2; ++i) {
    throw std::runtime_error("set_cld_dim: lines 167-241 not ported (not run in the reference cases)");
  } }
}

}  // namespace lfric::physics
