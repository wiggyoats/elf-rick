// cloudfracs_type_mod (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/cloudfracs_type_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/cloudfracs_type_mod.hpp"

namespace lfric::physics::cm {

// cloudfracs_nullify (cloudfracs_type_mod.f90 lines 171-187)
void cloudfracs_nullify(cloudfracs_type& cloudfracs) {
  cloudfracs.frac_liq = decltype(cloudfracs.frac_liq){};
  cloudfracs.frac_ice = decltype(cloudfracs.frac_ice){};
  cloudfracs.frac_bulk = decltype(cloudfracs.frac_bulk){};
  cloudfracs.frac_precip = decltype(cloudfracs.frac_precip){};
  cloudfracs.frac_liq_conv = decltype(cloudfracs.frac_liq_conv){};
  cloudfracs.frac_ice_conv = decltype(cloudfracs.frac_ice_conv){};
  cloudfracs.frac_bulk_conv = decltype(cloudfracs.frac_bulk_conv){};
  cloudfracs.q_cl_conv = decltype(cloudfracs.q_cl_conv){};
  cloudfracs.q_cf_conv = decltype(cloudfracs.q_cf_conv){};
  cloudfracs.q_c_conv = decltype(cloudfracs.q_c_conv){};
  return;
}

// cloudfracs_set_addresses (cloudfracs_type_mod.f90 lines 109-167)
void cloudfracs_set_addresses() {
  using comorph_constants_mod::one;
  using comorph_constants_mod::i_convcloud;
  using comorph_constants_mod::i_convcloud_bulkonly;
  using comorph_constants_mod::i_convcloud_liqonly;
  using comorph_constants_mod::i_convcloud_mph;
  using cloudfracs_type_mod::l_init_cloudfracs_type_mod;
  using cloudfracs_type_mod::n_convcloud;
  using cloudfracs_type_mod::i_frac_liq_conv;
  using cloudfracs_type_mod::i_frac_ice_conv;
  using cloudfracs_type_mod::i_frac_bulk_conv;
  using cloudfracs_type_mod::i_q_cl_conv;
  using cloudfracs_type_mod::i_q_cf_conv;
  using cloudfracs_type_mod::i_q_c_conv;
  using cloudfracs_type_mod::convcloud_names;
  using cloudfracs_type_mod::convcloud_max;
  l_init_cloudfracs_type_mod = true;
  { const auto _c1 = i_convcloud;
  if (_c1 == i_convcloud_bulkonly) {
    n_convcloud = 2;
    i_frac_bulk_conv = 1;
    i_q_c_conv = 2;
  }
  else if (_c1 == i_convcloud_liqonly) {
    n_convcloud = 3;
    i_frac_liq_conv = 1;
    i_frac_bulk_conv = 2;
    i_q_cl_conv = 3;
  }
  else if (_c1 == i_convcloud_mph) {
    n_convcloud = 5;
    i_frac_liq_conv = 1;
    i_frac_ice_conv = 2;
    i_frac_bulk_conv = 3;
    i_q_cl_conv = 4;
    i_q_cf_conv = 5;
  }
  }
  convcloud_names = A1<std::string>(1, n_convcloud);
  if ((i_frac_liq_conv > 0)) convcloud_names(i_frac_liq_conv) = "frac_liq_conv";
  if ((i_frac_ice_conv > 0)) convcloud_names(i_frac_ice_conv) = "frac_ice_conv";
  if ((i_frac_bulk_conv > 0)) convcloud_names(i_frac_bulk_conv) = "frac_bulk_conv";
  if ((i_q_cl_conv > 0)) convcloud_names(i_q_cl_conv) = "q_cl_conv";
  if ((i_q_cf_conv > 0)) convcloud_names(i_q_cf_conv) = "q_cf_conv";
  if ((i_q_c_conv > 0)) convcloud_names(i_q_c_conv) = "q_c_conv";
  convcloud_max = A1<float>(1, n_convcloud);
  if ((i_frac_liq_conv > 0)) convcloud_max(i_frac_liq_conv) = one;
  if ((i_frac_ice_conv > 0)) convcloud_max(i_frac_ice_conv) = one;
  if ((i_frac_bulk_conv > 0)) convcloud_max(i_frac_bulk_conv) = one;
  if ((i_q_cl_conv > 0)) convcloud_max(i_q_cl_conv) = 0.1f;
  if ((i_q_cf_conv > 0)) convcloud_max(i_q_cf_conv) = 0.1f;
  if ((i_q_c_conv > 0)) convcloud_max(i_q_c_conv) = 0.1f;
  return;
}

// cloudfracs_list_make (cloudfracs_type_mod.f90 lines 195-273)
void cloudfracs_list_make(cloudfracs_type& cloudfracs) {
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::ny_full;
  using comorph_constants_mod::k_bot_conv;
  using comorph_constants_mod::k_top_conv;
  using cloudfracs_type_mod::n_convcloud;
  using cloudfracs_type_mod::i_frac_liq_conv;
  using cloudfracs_type_mod::i_frac_ice_conv;
  using cloudfracs_type_mod::i_frac_bulk_conv;
  using cloudfracs_type_mod::i_q_cl_conv;
  using cloudfracs_type_mod::i_q_cf_conv;
  using cloudfracs_type_mod::i_q_c_conv;
  const std::string routinename = "CLOUDFRACS_LIST_MAKE";
  [[maybe_unused]] A1<int> lb(1, 3);
  [[maybe_unused]] A1<int> ub(1, 3);
  [[maybe_unused]] int i_field = uninit_value<int>();
  if ((n_convcloud > 0)) {
    cloudfracs.convcloud_list = A1<fields_list_type>(1, n_convcloud);
    if ((i_frac_liq_conv > 0)) {
      cloudfracs.convcloud_list(i_frac_liq_conv).pt = cloudfracs.frac_liq_conv.view();
    }
    if ((i_frac_ice_conv > 0)) {
      cloudfracs.convcloud_list(i_frac_ice_conv).pt = cloudfracs.frac_ice_conv.view();
    }
    if ((i_frac_bulk_conv > 0)) {
      cloudfracs.convcloud_list(i_frac_bulk_conv).pt = cloudfracs.frac_bulk_conv.view();
    }
    if ((i_q_cl_conv > 0)) {
      cloudfracs.convcloud_list(i_q_cl_conv).pt = cloudfracs.q_cl_conv.view();
    }
    if ((i_q_cf_conv > 0)) {
      cloudfracs.convcloud_list(i_q_cf_conv).pt = cloudfracs.q_cf_conv.view();
    }
    if ((i_q_c_conv > 0)) {
      cloudfracs.convcloud_list(i_q_c_conv).pt = cloudfracs.q_c_conv.view();
    }
    { const int _e1 = n_convcloud;
    for (i_field = 1; i_field <= _e1; ++i_field) {
      if ((!(cloudfracs.convcloud_list(i_field).pt.p != nullptr))) {
        throw std::runtime_error("cloudfracs_list_make: lines 249-254 not ported (not run in the BOMEX reference)");
      } else {
        for (int _i2 = 1; _i2 <= 3; ++_i2)
          lb(_i2) = cloudfracs.convcloud_list(i_field).pt.lb(_i2 - (1) + 1);
        for (int _i3 = 1; _i3 <= 3; ++_i3)
          ub(_i3) = cloudfracs.convcloud_list(i_field).pt.ub(_i3 - (1) + 1);
        if ((!(((((((lb(1) <= 1) && (ub(1) >= nx_full)) && (lb(2) <= 1)) && (ub(2) >= ny_full)) && (lb(3) <= k_bot_conv)) && (ub(3) >= k_top_conv))))) {
          throw std::runtime_error("cloudfracs_list_make: lines 261-265 not ported (not run in the BOMEX reference)");
        }
      }
    } }
  }
  return;
}

// cloudfracs_check_bad_values (cloudfracs_type_mod.f90 lines 302-376)
void cloudfracs_check_bad_values(cloudfracs_type& cloudfracs, std::string where_string) {
  std::string field_name;
  [[maybe_unused]] A1<int> lb(1, 3);
  [[maybe_unused]] A1<int> ub(1, 3);
  [[maybe_unused]] int i_field = uninit_value<int>();
  throw std::runtime_error("cloudfracs_check_bad_values: lines 327-375 not ported (not run in the BOMEX reference)");
}

// cloudfracs_list_clear (cloudfracs_type_mod.f90 lines 277-298)
void cloudfracs_list_clear(cloudfracs_type& cloudfracs) {
  using cloudfracs_type_mod::n_convcloud;
  [[maybe_unused]] int i_field = uninit_value<int>();
  if ((n_convcloud > 0)) {
    { const int _e1 = n_convcloud;
    for (i_field = 1; i_field <= _e1; ++i_field) {
      cloudfracs.convcloud_list(i_field).pt = decltype(cloudfracs.convcloud_list(i_field).pt){};
    } }
    cloudfracs.convcloud_list = decltype(cloudfracs.convcloud_list)();
  }
  return;
}

}  // namespace lfric::physics::cm
