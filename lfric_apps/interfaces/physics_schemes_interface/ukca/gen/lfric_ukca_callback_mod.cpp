// lfric_ukca_callback_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "ukca/gen/lfric_ukca_callback_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/bl_option_mod.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"
#include "science/physics_schemes/ukca/gen/tr_mix.hpp"

namespace lfric::physics::uk {

// bl_tracer_mix (lfric_ukca_callback_mod.f90 lines 30-222)
void bl_tracer_mix(int row_length, int rows, int bl_levels, double* r_theta_levels_p, double* r_rho_levels_p, int nlev_ent_tr_mix, int* kent_p, int* kent_dsc_p, double* surf_em_p, double* zhnl_p, double* zhsc_p, double* we_lim_p, double* t_frac_p, double* zrzi_p, double* we_lim_dsc_p, double* t_frac_dsc_p, double* zrzi_dsc_p, double* z_uv_p, double* rhokh_rdz_p, double* dtrdz_p, double* field_p) {
  using bl_option_mod::alpha_cd;
  using atm_fields_bounds_mod::pdims;
  V3<double> r_theta_levels{r_theta_levels_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 0, (bl_levels) - (0) + 1};
  V3<double> r_rho_levels{r_rho_levels_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (bl_levels)};
  V2<int> kent{kent_p, 1, (row_length), 1, (rows)};
  V2<int> kent_dsc{kent_dsc_p, 1, (row_length), 1, (rows)};
  V2<double> surf_em{surf_em_p, 1, (row_length), 1, (rows)};
  V2<double> zhnl{zhnl_p, 1, (row_length), 1, (rows)};
  V2<double> zhsc{zhsc_p, 1, (row_length), 1, (rows)};
  V3<double> we_lim{we_lim_p, 1, (row_length), 1, (rows), 1, (nlev_ent_tr_mix)};
  V3<double> t_frac{t_frac_p, 1, (row_length), 1, (rows), 1, (nlev_ent_tr_mix)};
  V3<double> zrzi{zrzi_p, 1, (row_length), 1, (rows), 1, (nlev_ent_tr_mix)};
  V3<double> we_lim_dsc{we_lim_dsc_p, 1, (row_length), 1, (rows), 1, (nlev_ent_tr_mix)};
  V3<double> t_frac_dsc{t_frac_dsc_p, 1, (row_length), 1, (rows), 1, (nlev_ent_tr_mix)};
  V3<double> zrzi_dsc{zrzi_dsc_p, 1, (row_length), 1, (rows), 1, (nlev_ent_tr_mix)};
  V3<double> z_uv{z_uv_p, 1, (row_length), 1, (rows), 1, (bl_levels)};
  V3<double> rhokh_rdz{rhokh_rdz_p, 1, (row_length), 1, (rows), 2, (bl_levels) - (2) + 1};
  V3<double> dtrdz{dtrdz_p, 1, (row_length), 1, (rows), 1, (bl_levels)};
  V3<double> field{field_p, 1, (row_length), 1, (rows), 1, (bl_levels)};
  [[maybe_unused]] A2<double> r_theta_levels_bl(1, row_length, 0, bl_levels);
  [[maybe_unused]] A2<double> r_rho_levels_bl(1, row_length, 1, bl_levels);
  [[maybe_unused]] A1<int> kent_bl(1, row_length);
  [[maybe_unused]] A1<int> kent_dsc_bl(1, row_length);
  [[maybe_unused]] A1<double> surf_em_bl(1, row_length);
  [[maybe_unused]] A1<double> zhnl_bl(1, row_length);
  [[maybe_unused]] A1<double> zhsc_bl(1, row_length);
  [[maybe_unused]] A2<double> we_lim_bl(1, row_length, 1, nlev_ent_tr_mix);
  [[maybe_unused]] A2<double> t_frac_bl(1, row_length, 1, nlev_ent_tr_mix);
  [[maybe_unused]] A2<double> zrzi_bl(1, row_length, 1, nlev_ent_tr_mix);
  [[maybe_unused]] A2<double> we_lim_dsc_bl(1, row_length, 1, nlev_ent_tr_mix);
  [[maybe_unused]] A2<double> t_frac_dsc_bl(1, row_length, 1, nlev_ent_tr_mix);
  [[maybe_unused]] A2<double> zrzi_dsc_bl(1, row_length, 1, nlev_ent_tr_mix);
  [[maybe_unused]] A2<double> z_uv_bl(1, row_length, 1, bl_levels);
  [[maybe_unused]] A2<double> rhokh_rdz_bl(1, row_length, 2, bl_levels);
  [[maybe_unused]] A2<double> dtrdz_bl(1, row_length, 1, bl_levels);
  [[maybe_unused]] A2<double> field_bl(1, row_length, 1, bl_levels);
  [[maybe_unused]] A1<double> rhokh_1(1, row_length);
  [[maybe_unused]] A1<double> res_factor(1, row_length);
  [[maybe_unused]] A2<double> f_field_bl(1, row_length, 1, bl_levels);
  [[maybe_unused]] A1<double> surf_dep_flux_bl(1, row_length);
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  { const int _e1 = row_length;
  for (i = 1; i <= _e1; ++i) {
    rhokh_1(i) = 0.0;
    res_factor(i) = 0.0;
    r_theta_levels_bl(i, 0) = r_theta_levels(i, 1, 0);
    kent_bl(i) = kent(i, 1);
    kent_dsc_bl(i) = kent_dsc(i, 1);
    surf_em_bl(i) = surf_em(i, 1);
    zhnl_bl(i) = zhnl(i, 1);
    zhsc_bl(i) = zhsc(i, 1);
  } }
  { const int _e2 = bl_levels;
  for (k = 1; k <= _e2; ++k) {
    { const int _e3 = row_length;
    for (i = 1; i <= _e3; ++i) {
      r_theta_levels_bl(i, k) = r_theta_levels(i, 1, k);
      r_rho_levels_bl(i, k) = r_rho_levels(i, 1, k);
      z_uv_bl(i, k) = z_uv(i, 1, k);
      dtrdz_bl(i, k) = dtrdz(i, 1, k);
      field_bl(i, k) = field(i, 1, k);
    } }
  } }
  { const int _e4 = bl_levels;
  for (k = 2; k <= _e4; ++k) {
    { const int _e5 = row_length;
    for (i = 1; i <= _e5; ++i) {
      rhokh_rdz_bl(i, k) = rhokh_rdz(i, 1, k);
    } }
  } }
  { const int _e6 = nlev_ent_tr_mix;
  for (k = 1; k <= _e6; ++k) {
    { const int _e7 = row_length;
    for (i = 1; i <= _e7; ++i) {
      we_lim_bl(i, k) = we_lim(i, 1, k);
      t_frac_bl(i, k) = t_frac(i, 1, k);
      zrzi_bl(i, k) = zrzi(i, 1, k);
      we_lim_dsc_bl(i, k) = we_lim_dsc(i, 1, k);
      t_frac_dsc_bl(i, k) = t_frac_dsc(i, 1, k);
      zrzi_dsc_bl(i, k) = zrzi_dsc(i, 1, k);
    } }
  } }
  tr_mix(ptr(r_theta_levels_bl), ptr(r_rho_levels_bl), pdims, bl_levels, [&]() { static thread_local std::vector<double> a; a.resize(std::size_t(bl_levels)); for (int k = 1; k <= bl_levels; ++k) a[std::size_t(k - 1)] = alpha_cd(k); return a.data(); }(),  /* hand */ rhokh_rdz_bl.view(), rhokh_1.view(), dtrdz_bl.view(), surf_em_bl.view(), res_factor.view(), kent_bl.view(), we_lim_bl.view(), t_frac_bl.view(), zrzi_bl.view(), kent_dsc_bl.view(), we_lim_dsc_bl.view(), t_frac_dsc_bl.view(), zrzi_dsc_bl.view(), zhnl_bl.view(), zhsc_bl.view(), z_uv_bl.view(), field_bl.view(), f_field_bl.view(), surf_dep_flux_bl.view());
  { const int _e8 = bl_levels;
  for (k = 1; k <= _e8; ++k) {
    { const int _e9 = row_length;
    for (i = 1; i <= _e9; ++i) {
      field(i, 1, k) = field_bl(i, k);
    } }
  } }
  return;
}

}  // namespace lfric::physics::uk
