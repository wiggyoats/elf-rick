// tr_mix (HoC boundary layer and Smith cloud), ported from the preprocessed Fortran by hoc/f2c/f2c.py
#include "science/physics_schemes/hoc/gen/tr_mix.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"
#include "science/physics_schemes/hoc/gen/imp_mix.hpp"

namespace lfric::physics::hoc {

// tr_mix (tr_mix.f90 lines 36-366)
void tr_mix(double* r_theta_levels_p, double* r_rho_levels_p, array_dims& r_dims, int bl_levels, double* gamma_in_p, V2<double> rhokh_rdz_v, V1<double> rhokh_1_v, V2<double> dtrdz_v, V1<double> surf_em_v, V1<double> res_factor_v, V1<int> kent_v, V2<double> we_lim_v, V2<double> t_frac_v, V2<double> zrzi_v, V1<int> kent_dsc_v, V2<double> we_lim_dsc_v, V2<double> t_frac_dsc_v, V2<double> zrzi_dsc_v, V1<double> zhnl_v, V1<double> zhsc_v, V2<double> z_uv_v, V2<double> field_v, V2<double> f_field_v, V1<double> surf_dep_flux_v) {
  using atm_fields_bounds_mod::pdims;
  V2<double> r_theta_levels{r_theta_levels_p, r_dims.i_start, (r_dims.i_end) - (r_dims.i_start) + 1, 0, (bl_levels) - (0) + 1};
  V2<double> r_rho_levels{r_rho_levels_p, r_dims.i_start, (r_dims.i_end) - (r_dims.i_start) + 1, 1, (bl_levels)};
  V1<double> gamma_in{gamma_in_p, 1};
  V2<double> rhokh_rdz = rebase(rhokh_rdz_v, pdims.i_start, 2);
  V1<double> rhokh_1 = rebase(rhokh_1_v, pdims.i_start);
  V2<double> dtrdz = rebase(dtrdz_v, pdims.i_start, 1);
  V1<double> surf_em = rebase(surf_em_v, pdims.i_start);
  V1<double> res_factor = rebase(res_factor_v, pdims.i_start);
  V1<int> kent = rebase(kent_v, pdims.i_start);
  V2<double> we_lim = rebase(we_lim_v, pdims.i_start, 1);
  V2<double> t_frac = rebase(t_frac_v, pdims.i_start, 1);
  V2<double> zrzi = rebase(zrzi_v, pdims.i_start, 1);
  V1<int> kent_dsc = rebase(kent_dsc_v, pdims.i_start);
  V2<double> we_lim_dsc = rebase(we_lim_dsc_v, pdims.i_start, 1);
  V2<double> t_frac_dsc = rebase(t_frac_dsc_v, pdims.i_start, 1);
  V2<double> zrzi_dsc = rebase(zrzi_dsc_v, pdims.i_start, 1);
  V1<double> zhnl = rebase(zhnl_v, pdims.i_start);
  V1<double> zhsc = rebase(zhsc_v, pdims.i_start);
  V2<double> z_uv = rebase(z_uv_v, pdims.i_start, 1);
  V2<double> field = rebase(field_v, pdims.i_start, 1);
  V2<double> f_field = rebase(f_field_v, pdims.i_start, 1);
  V1<double> surf_dep_flux = rebase(surf_dep_flux_v, pdims.i_start);
  const double one = 1.0;
  const double smallp = std::numeric_limits<double>::min();
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "TR_MIX";
  [[maybe_unused]] A1<double> rhok_dep(pdims.i_start, pdims.i_end);
  [[maybe_unused]] A2<double> gamma_rhokh_rdz(pdims.i_start, pdims.i_end, 2, bl_levels);
  [[maybe_unused]] double dz_disc = uninit_value<double>();
  [[maybe_unused]] double dzlkp1 = uninit_value<double>();
  [[maybe_unused]] double f_field_ent = uninit_value<double>();
  [[maybe_unused]] double dfield_inv = uninit_value<double>();
  [[maybe_unused]] A1<double> dfield_sml(pdims.i_start, pdims.i_end);
  [[maybe_unused]] A1<double> dfield_dsc(pdims.i_start, pdims.i_end);
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int km1 = uninit_value<int>();
  [[maybe_unused]] int ient = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = bl_levels;
  for (k = 1; k <= _e1; ++k) {
    if ((k > 1)) {
      { const int _e2 = pdims.i_end;
      for (i = pdims.i_start; i <= _e2; ++i) {
        gamma_rhokh_rdz(i, k) = (gamma_in(k) * rhokh_rdz(i, k));
        f_field(i, k) = (-(rhokh_rdz(i, k) * ((field(i, k) - field(i, (k - 1))))));
      } }
    } else {
      { const int _e3 = pdims.i_end;
      for (i = pdims.i_start; i <= _e3; ++i) {
        f_field(i, 1) = surf_em(i);
        rhok_dep(i) = (res_factor(i) * rhokh_1(i));
        surf_dep_flux(i) = (-(rhok_dep(i) * field(i, 1)));
        rhok_dep(i) = (gamma_in(1) * rhok_dep(i));
      } }
    }
  } }
  { const int _e4 = pdims.i_end;
  for (i = pdims.i_start; i <= _e4; ++i) {
    k = (kent(i) - 1);
    if ((k == (bl_levels - 1))) {
      dfield_sml(i) = (field(i, (k + 1)) - field(i, k));
    } else {
      dzlkp1 = (z_uv(i, (k + 2)) - z_uv(i, (k + 1)));
      dz_disc = (z_uv(i, (k + 2)) - zhnl(i));
      if (((dz_disc / dzlkp1) > 0.1)) {
        dfield_sml(i) = ((((field(i, (k + 1)) - field(i, k))) * dzlkp1) / dz_disc);
        if (((field(i, (k + 2)) > field(i, (k + 1))) && (field(i, (k + 1)) > field(i, k)))) {
          dfield_sml(i) = fmin2((field(i, (k + 2)) - field(i, k)), dfield_sml(i));
        } else if (((field(i, (k + 2)) < field(i, (k + 1))) && (field(i, (k + 1)) < field(i, k)))) {
          dfield_sml(i) = fmax2((field(i, (k + 2)) - field(i, k)), dfield_sml(i));
        } else {
          dfield_sml(i) = (field(i, (k + 1)) - field(i, k));
        }
      } else {
        dfield_sml(i) = (field(i, (k + 2)) - field(i, k));
      }
    }
  } }
  { const int _e5 = pdims.i_end;
  for (i = pdims.i_start; i <= _e5; ++i) {
    k = (kent_dsc(i) - 1);
    if ((k == (bl_levels - 1))) {
      dfield_dsc(i) = (field(i, (k + 1)) - field(i, k));
    } else if ((kent_dsc(i) > 2)) {
      dzlkp1 = (z_uv(i, (k + 2)) - z_uv(i, (k + 1)));
      dz_disc = (z_uv(i, (k + 2)) - zhsc(i));
      if (((dz_disc / dzlkp1) > 0.1)) {
        dfield_dsc(i) = ((((field(i, (k + 1)) - field(i, k))) * dzlkp1) / dz_disc);
        if (((field(i, (k + 2)) > field(i, (k + 1))) && (field(i, (k + 1)) > field(i, k)))) {
          dfield_dsc(i) = fmin2((field(i, (k + 2)) - field(i, k)), dfield_dsc(i));
        } else if (((field(i, (k + 2)) < field(i, (k + 1))) && (field(i, (k + 1)) < field(i, k)))) {
          dfield_dsc(i) = fmax2((field(i, (k + 2)) - field(i, k)), dfield_dsc(i));
        } else {
          dfield_dsc(i) = (field(i, (k + 1)) - field(i, k));
        }
      } else {
        dfield_dsc(i) = (field(i, (k + 2)) - field(i, k));
      }
    }
  } }
  { const int _e6 = 3;
  for (ient = 1; ient <= _e6; ++ient) {
    { const int _e7 = pdims.i_end;
    for (i = pdims.i_start; i <= _e7; ++i) {
      k = ((kent(i) - 2) + ient);
      if ((((k > 1) && (k <= bl_levels)) && (t_frac(i, ient) > 0.0))) {
        if ((std::abs((field(i, k) - field(i, (k - 1)))) >= smallp)) {
          dfield_inv = dfield_sml(i);
          if (((dfield_sml(i) / ((field(i, k) - field(i, (k - 1))))) < 0.0)) dfield_inv = (field(i, k) - field(i, (k - 1)));
          f_field_ent = (t_frac(i, ient) * ((f_field(i, 1) - ((((we_lim(i, ient) * dfield_inv) + f_field(i, 1))) * zrzi(i, ient)))));
          if (((f_field_ent / ((field(i, k) - field(i, (k - 1))))) > 0.0)) f_field_ent = (-(((t_frac(i, ient) * we_lim(i, ient)) * dfield_inv) * zrzi(i, ient)));
          km1 = std::max<int>((k - 1), 2);
          gamma_rhokh_rdz(i, k) = (gamma_rhokh_rdz(i, k) + fmin2((-((gamma_in(k) * f_field_ent) / ((field(i, k) - field(i, (k - 1)))))), (10.0 * gamma_rhokh_rdz(i, km1))));
          f_field(i, k) = (-(((gamma_rhokh_rdz(i, k) / gamma_in(k))) * ((field(i, k) - field(i, (k - 1))))));
        }
      }
    } }
    { const int _e8 = pdims.i_end;
    for (i = pdims.i_start; i <= _e8; ++i) {
      k = ((kent_dsc(i) - 2) + ient);
      if (((kent_dsc(i) >= 3) && (k <= bl_levels))) {
        if (((t_frac_dsc(i, ient) > 0.0) && (std::abs((field(i, k) - field(i, (k - 1)))) >= smallp))) {
          dfield_inv = dfield_dsc(i);
          if (((dfield_dsc(i) / ((field(i, k) - field(i, (k - 1))))) < 0.0)) dfield_inv = (field(i, k) - field(i, (k - 1)));
          f_field_ent = (-(((t_frac_dsc(i, ient) * we_lim_dsc(i, ient)) * dfield_inv) * zrzi_dsc(i, ient)));
          km1 = std::max<int>((k - 1), 2);
          gamma_rhokh_rdz(i, k) = (gamma_rhokh_rdz(i, k) + fmin2((-((gamma_in(k) * f_field_ent) / ((field(i, k) - field(i, (k - 1)))))), (10.0 * gamma_rhokh_rdz(i, km1))));
          f_field(i, k) = (-(((gamma_rhokh_rdz(i, k) / gamma_in(k))) * ((field(i, k) - field(i, (k - 1))))));
        }
      }
    } }
  } }
  imp_mix(bl_levels, dtrdz.view(), ptr(r_theta_levels), ptr(r_rho_levels), r_dims, gamma_rhokh_rdz.view(), rhok_dep.view(), f_field.view(), surf_dep_flux.view(), field.view());
  return;
}

}  // namespace lfric::physics::hoc
