// ex_coef (HoC boundary layer and Smith cloud), ported from the preprocessed Fortran by hoc/f2c/f2c.py
#include "science/physics_schemes/hoc/gen/ex_coef.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"
#include "science/physics_schemes/um/modules/bl_option_mod.hpp"
#include "science/physics_schemes/um/modules/conversions_mod.hpp"
#include "science/physics_schemes/um/modules/gen_phys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "jules/host/stochastic_physics_run_mod.hpp"
#include "science/physics_schemes/um/modules/turb_diff_mod.hpp"

namespace lfric::physics::hoc {

// ex_coef (ex_coef.f90 lines 36-1461)
void ex_coef(int bl_levels, int k_log_layr, strnewbldiag& bl_diag, double* sigma_h_p, double* flandg_p, double* dvdzm_p, double* ri_p, double* rho_wet_tq_p, double* z_uv_p, double* z_tq_p, double* z0m_p, double* zhnl_p, double* zhpar_p, double* zhsc_p, double* zdsc_base_p, int* ntpar_p, int* ntml_nl_p, int* ntdsc_p, int* nbdsc_p, double* cumulus_cth_p, double* rmlmax2_p, double* rneutml_sq_p, double* delta_smag_p, lg* cumulus_p, double* weight_1dbl_p, double& lambda_min, double* zh_local_p, int* ntml_local_p, double* elm_p, double* elh_p, double* elh_rho_p, double* rhokm_p, double* rhokh_p, double* fm_3d_p, double* fh_3d_p, double* tke_loc_p) {
  using atm_fields_bounds_mod::pdims;
  using atm_fields_bounds_mod::tdims;
  using atm_fields_bounds_mod::pdims_s;
  using bl_option_mod::weightlouistolong;
  using bl_option_mod::variable_ric;
  using bl_option_mod::cbl_op;
  using bl_option_mod::sg_orog_mixing;
  using bl_option_mod::ricrit_sharp;
  using bl_option_mod::pr_max;
  using bl_option_mod::local_fa;
  using bl_option_mod::prandtl;
  using bl_option_mod::ishear_bl;
  using bl_option_mod::sbl_op;
  using bl_option_mod::lockmailhot2004;
  using bl_option_mod::lem_stability;
  using bl_option_mod::lem_std;
  using bl_option_mod::lem_conven;
  using bl_option_mod::lem_adjust;
  using bl_option_mod::cbl_mix_fac_nml;
  using bl_option_mod::improved_tke_diag;
  using bl_option_mod::off;
  using bl_option_mod::on;
  using bl_option_mod::sharpest;
  using bl_option_mod::sharp_sea_long_land;
  using bl_option_mod::sharp_sea_mes_land;
  using bl_option_mod::louis_tails;
  using bl_option_mod::sharp_sea_louis_land;
  using bl_option_mod::long_tails;
  using bl_option_mod::mes_tails;
  using bl_option_mod::ritrans;
  using bl_option_mod::neut_cbl;
  using bl_option_mod::lambda_min_nml;
  using bl_option_mod::lambda_max_nml;
  using bl_option_mod::lambda_fac;
  using bl_option_mod::beta_bl;
  using bl_option_mod::beta_fa;
  using bl_option_mod::rlinfac;
  using bl_option_mod::linear0;
  using bl_option_mod::smooth_to_bdys;
  using bl_option_mod::to_sharp_across_1km;
  using bl_option_mod::ntml_level_corrn;
  using bl_option_mod::free_trop_layers;
  using bl_option_mod::two_thirds;
  using bl_option_mod::blending_option;
  using bl_option_mod::blend_except_cu;
  using bl_option_mod::blend_gridindep_fa;
  using bl_option_mod::blend_cth_shcu_only;
  using bl_option_mod::shallow_cu_maxtop;
  using bl_option_mod::extended_tail;
  using bl_option_mod::zero;
  using bl_option_mod::one;
  using bl_option_mod::one_half;
  using bl_option_mod::cap_blended_ml;
  const auto& pi = conversions_mod::pi_bl;
  using gen_phys_inputs_mod::l_mr_physics;
  const auto& vkman = planet_constants_mod::vkman_bl;
  using stochastic_physics_run_mod::l_rp2;
  using stochastic_physics_run_mod::rp_idx;
  using stochastic_physics_run_mod::par_mezcla_rp;
  using stochastic_physics_run_mod::g0_rp;
  using stochastic_physics_run_mod::ricrit_rp;
  using stochastic_physics_run_mod::lambda_min_rp;
  using stochastic_physics_run_mod::i_rp_scheme;
  using stochastic_physics_run_mod::i_rp2b;
  using stochastic_physics_run_mod::cbl_mix_fac_rp;
  using turb_diff_mod::l_subfilter_vert;
  using turb_diff_mod::l_subfilter_horiz;
  V1<double> sigma_h{sigma_h_p, pdims.i_start};
  V1<double> flandg{flandg_p, pdims_s.i_start};
  V2<double> dvdzm{dvdzm_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, 2, (bl_levels) - (2) + 1};
  V2<double> ri{ri_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, 2, (bl_levels) - (2) + 1};
  V2<double> rho_wet_tq{rho_wet_tq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, 1, (bl_levels)};
  V2<double> z_uv{z_uv_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, 1, ((bl_levels + 1))};
  V2<double> z_tq{z_tq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, 1, (bl_levels)};
  V1<double> z0m{z0m_p, pdims.i_start};
  V1<double> zhnl{zhnl_p, pdims.i_start};
  V1<double> zhpar{zhpar_p, pdims.i_start};
  V1<double> zhsc{zhsc_p, pdims.i_start};
  V1<double> zdsc_base{zdsc_base_p, pdims.i_start};
  V1<int> ntpar{ntpar_p, pdims.i_start};
  V1<int> ntml_nl{ntml_nl_p, pdims.i_start};
  V1<int> ntdsc{ntdsc_p, pdims.i_start};
  V1<int> nbdsc{nbdsc_p, pdims.i_start};
  V1<double> cumulus_cth{cumulus_cth_p, pdims.i_start};
  V2<double> rmlmax2{rmlmax2_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, 1, (bl_levels)};
  V2<double> rneutml_sq{rneutml_sq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, 1, (bl_levels)};
  V1<double> delta_smag{delta_smag_p, tdims.i_start};
  V1<lg> cumulus{cumulus_p, pdims.i_start};
  V2<double> weight_1dbl{weight_1dbl_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, 1, (bl_levels)};
  V1<double> zh_local{zh_local_p, pdims.i_start};
  V1<int> ntml_local{ntml_local_p, pdims.i_start};
  V2<double> elm{elm_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, 2, (bl_levels) - (2) + 1};
  V2<double> elh{elh_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, 2, (bl_levels) - (2) + 1};
  V2<double> elh_rho{elh_rho_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, 2, (bl_levels) - (2) + 1};
  V2<double> rhokm{rhokm_p, pdims_s.i_start, (pdims_s.i_end) - (pdims_s.i_start) + 1, 1, (bl_levels)};
  V2<double> rhokh{rhokh_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, 1, (bl_levels)};
  V2<double> fm_3d{fm_3d_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, 1, (bl_levels)};
  V2<double> fh_3d{fh_3d_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, 1, (bl_levels)};
  V2<double> tke_loc{tke_loc_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, 2, (bl_levels) - (2) + 1};
  const std::string routinename = "EX_COEF";
  const double eh = 25.0;
  const double em = 4.0;
  const double r_c_tke = (one / 0.41);
  const double subbmin = 1.43;
  const double subbmax = 40.0;
  const double subcmin = 1.43;
  const double subcmax = 16.0;
  const int j = 1;
  const int zhook_in = 0;
  const int zhook_out = 1;
  [[maybe_unused]] double g0 = uninit_value<double>();
  [[maybe_unused]] double dh = uninit_value<double>();
  [[maybe_unused]] double dm = uninit_value<double>();
  [[maybe_unused]] double a_ri = uninit_value<double>();
  [[maybe_unused]] double b_ri = uninit_value<double>();
  [[maybe_unused]] double elm_1d = uninit_value<double>();
  [[maybe_unused]] double elh_1d = uninit_value<double>();
  [[maybe_unused]] A1<double> ricrit(pdims.i_start, pdims.i_end);
  [[maybe_unused]] A1<double> func(pdims.i_start, pdims.i_end);
  [[maybe_unused]] A1<double> sharp(pdims.i_start, pdims.i_end);
  [[maybe_unused]] A1<double> prandtl_number(pdims.i_start, pdims.i_end);
  [[maybe_unused]] A2<double> bl_weight(pdims.i_start, pdims.i_end, 1, bl_levels);
  [[maybe_unused]] A2<double> turb_length(pdims.i_start, pdims.i_end, 2, (bl_levels + 1));
  [[maybe_unused]] A1<double> weight_bltop(pdims.i_start, pdims.i_end);
  [[maybe_unused]] A1<lg> topbl(pdims.i_start, pdims.i_end);
  [[maybe_unused]] double fm_louis = uninit_value<double>();
  [[maybe_unused]] double fm_sharpest = uninit_value<double>();
  [[maybe_unused]] double z_scale = uninit_value<double>();
  [[maybe_unused]] double g0_orog = uninit_value<double>();
  [[maybe_unused]] double zpr = uninit_value<double>();
  [[maybe_unused]] double rpr = uninit_value<double>();
  [[maybe_unused]] double pr_n = uninit_value<double>();
  [[maybe_unused]] double r_pr_n = uninit_value<double>();
  [[maybe_unused]] double subb = uninit_value<double>();
  [[maybe_unused]] double subc = uninit_value<double>();
  [[maybe_unused]] double subg = uninit_value<double>();
  [[maybe_unused]] double ric = uninit_value<double>();
  [[maybe_unused]] double ricinv = uninit_value<double>();
  [[maybe_unused]] double rifac = uninit_value<double>();
  [[maybe_unused]] double f_log = uninit_value<double>();
  [[maybe_unused]] double fh = uninit_value<double>();
  [[maybe_unused]] double fm = uninit_value<double>();
  [[maybe_unused]] double rtmri = uninit_value<double>();
  [[maybe_unused]] double vkz = uninit_value<double>();
  [[maybe_unused]] double lambdam = uninit_value<double>();
  [[maybe_unused]] double lambdah = uninit_value<double>();
  [[maybe_unused]] double rlambda_fac = uninit_value<double>();
  [[maybe_unused]] double turb_length_layer = uninit_value<double>();
  [[maybe_unused]] double beta = uninit_value<double>();
  [[maybe_unused]] double zht = uninit_value<double>();
  [[maybe_unused]] double zfa = uninit_value<double>();
  [[maybe_unused]] double zz = uninit_value<double>();
  [[maybe_unused]] double zbot = uninit_value<double>();
  [[maybe_unused]] double ztop = uninit_value<double>();
  [[maybe_unused]] double lambda_min_use = uninit_value<double>();
  [[maybe_unused]] double interp = uninit_value<double>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int kl = uninit_value<int>();
  [[maybe_unused]] int kb = uninit_value<int>();
  [[maybe_unused]] int kt = uninit_value<int>();
  [[maybe_unused]] lg subcrit = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if (l_rp2) {
    g0 = g0_rp(rp_idx);
    ritrans = (one / g0);
    a_ri = zero;
    b_ri = (2.0 * g0);
  } else {
    g0 = 10.0;
    a_ri = (((one - (g0 * ritrans))) / frpow(((one - ((g0 * ritrans) / 2.0))), 2.0));
    b_ri = (((g0 / 2.0)) / frpow(((one - ((g0 * ritrans) / 2.0))), 2.0));
  }
  dh = (g0 / eh);
  dm = (g0 / em);
  pr_n = one;
  if ((prandtl == lockmailhot2004)) pr_n = 0.7;
  if (((((sbl_op == lem_stability) || (cbl_op == lem_std)) || (cbl_op == lem_conven)) || (cbl_op == lem_adjust))) pr_n = 0.7;
  r_pr_n = (one / pr_n);
  if (l_rp2) {
    lambda_min = lambda_min_rp(rp_idx);
  } else {
    lambda_min = lambda_min_nml;
  }
  if ((l_rp2 && (i_rp_scheme == i_rp2b))) {
    subb = (subbmin + (((subbmax - subbmin)) * cbl_mix_fac_rp(rp_idx)));
    subc = (subcmin + (((subcmax - subcmin)) * cbl_mix_fac_rp(rp_idx)));
  } else {
    if ((cbl_op == lem_conven)) {
      subb = 1.43;
      subc = 1.43;
    } else if ((cbl_op == lem_adjust)) {
      subb = (subbmin + (((subbmax - subbmin)) * cbl_mix_fac_nml));
      subc = (subcmin + (((subcmax - subcmin)) * cbl_mix_fac_nml));
    } else {
      subb = 40.0;
      subc = 16.0;
    }
  }
  subg = 1.2;
  ric = 0.25;
  ricinv = (one / ric);
  rlambda_fac = (one / lambda_fac);
  { const int _e1 = pdims.i_end;
  for (i = pdims.i_start; i <= _e1; ++i) {
    topbl(i) = false;
    prandtl_number(i) = pr_n;
    weight_bltop(i) = one;
  } }
  if (l_rp2) {
    { const int _e2 = pdims.i_end;
    for (i = pdims.i_start; i <= _e2; ++i) {
      ricrit(i) = ricrit_rp(rp_idx);
    } }
  } else {
    { const int _e3 = pdims.i_end;
    for (i = pdims.i_start; i <= _e3; ++i) {
      ricrit(i) = one;
    } }
  }
  if ((variable_ric == on)) {
    { const auto _c4 = sbl_op;
    if (_c4 == sharpest) {
      { const int _e5 = pdims.i_end;
      for (i = pdims.i_start; i <= _e5; ++i) {
        ricrit(i) = ricrit_sharp;
      } }
    }
    else if (_c4 == lem_stability) {
      { const int _e6 = pdims.i_end;
      for (i = pdims.i_start; i <= _e6; ++i) {
        ricrit(i) = ric;
      } }
    }
    else if (_c4 == sharp_sea_long_land || _c4 == sharp_sea_mes_land || _c4 == sharp_sea_louis_land) {
      { const int _e7 = pdims.i_end;
      for (i = pdims.i_start; i <= _e7; ++i) {
        if ((flandg(i) < one_half)) {
          ricrit(i) = ricrit_sharp;
        } else {
          if (l_rp2) {
            ricrit(i) = ricrit_rp(rp_idx);
          } else {
            ricrit(i) = one;
          }
        }
      } }
    }
    }
  }
  if ((l_subfilter_vert || l_subfilter_horiz)) {
    { const int _e8 = bl_levels;
    for (k = 1; k <= _e8; ++k) {
      { const int _e9 = pdims.i_end;
      for (i = pdims.i_start; i <= _e9; ++i) {
        fm_3d(i, k) = zero;
        fh_3d(i, k) = zero;
      } }
    } }
  }
  { const int _e10 = bl_levels;
  for (k = 2; k <= _e10; ++k) {
    { const int _e11 = pdims.i_end;
    for (i = pdims.i_start; i <= _e11; ++i) {
      if (((!topbl(i)) && (((ri(i, k) > ricrit(i)) || (k == bl_levels))))) {
        topbl(i) = true;
        if ((local_fa >= ntml_level_corrn)) {
          ntml_local(i) = std::max<int>(1, (k - 2));
        } else {
          ntml_local(i) = (k - 1);
        }
        zh_local(i) = z_uv(i, (ntml_local(i) + 1));
      }
    } }
  } }
  if (bl_diag.l_zhlocal) {
    { const int _e12 = pdims.i_end;
    for (i = pdims.i_start; i <= _e12; ++i) {
      bl_diag.zhlocal(i) = zh_local(i);
    } }
  }
  { const int _e13 = pdims.i_end;
  for (i = pdims.i_start; i <= _e13; ++i) {
    if (((ishear_bl == 1) && (ntml_local(i) > ntpar(i)))) {
      cumulus(i) = false;
    }
  } }
  if ((local_fa == smooth_to_bdys)) {
    { const int _e14 = (bl_levels + 1);
    for (k = 2; k <= _e14; ++k) {
      { const int _e15 = pdims.i_end;
      for (i = pdims.i_start; i <= _e15; ++i) {
        turb_length(i, k) = zero;
      } }
    } }
    { const int _e16 = pdims.i_end;
    for (i = pdims.i_start; i <= _e16; ++i) {
      kb = 0;
      kt = 0;
      { const int _e17 = (bl_levels - 1);
      for (k = 2; k <= _e17; ++k) {
        if (((k == 2) && (ri(i, k) <= ricrit(i)))) {
          zbot = zero;
          kb = k;
        }
        if (((ri(i, k) > ricrit(i)) && (ri(i, (k + 1)) <= ricrit(i)))) {
          interp = (((ri(i, k) - ricrit(i))) / ((ri(i, k) - ri(i, (k + 1)))));
          interp = fmax2(zero, fmin2(one, interp));
          zbot = ((((one - interp)) * z_tq(i, (k - 1))) + (interp * z_tq(i, k)));
          kb = (k + 1);
        }
        if (((ri(i, k) <= ricrit(i)) && (ri(i, (k + 1)) > ricrit(i)))) {
          interp = (((ri(i, k) - ricrit(i))) / ((ri(i, k) - ri(i, (k + 1)))));
          interp = fmax2(zero, fmin2(one, interp));
          ztop = ((((one - interp)) * z_tq(i, (k - 1))) + (interp * z_tq(i, k)));
          kt = k;
        }
        if (((k == (bl_levels - 1)) && (ri(i, (k + 1)) <= ricrit(i)))) {
          ztop = z_uv(i, (k + 1));
          kt = (k + 1);
        }
        if (((kb > 0) && (kt > 0))) {
          { const int _e18 = kt;
          for (kl = kb; kl <= _e18; ++kl) {
            turb_length(i, kl) = (((((z_tq(i, (kl - 1)) - zbot)) * ((ztop - z_tq(i, (kl - 1))))) * 4.0) / ((ztop - zbot)));
          } }
          if ((kb == 2)) {
            zh_local(i) = ztop;
            { const int _e19 = kt;
            for (kl = kb; kl <= _e19; ++kl) {
              if ((z_tq(i, (kl - 1)) < (one_half * ztop))) {
                turb_length(i, kl) = ztop;
              }
            } }
          }
          kb = 0;
          kt = 0;
        }
      } }
      if ((zhnl(i) > zh_local(i))) {
        ztop = zhnl(i);
        { const int _e20 = (ntml_nl(i) + 2);
        for (kl = 2; kl <= _e20; ++kl) {
          if ((z_tq(i, (kl - 1)) < (one_half * ztop))) {
            turb_length(i, kl) = ztop;
          } else if ((z_tq(i, (kl - 1)) < ztop)) {
            turb_length(i, kl) = ((((z_tq(i, (kl - 1))) * ((ztop - z_tq(i, (kl - 1))))) * 4.0) / ztop);
          }
        } }
      }
      if ((ntdsc(i) > 0)) {
        zbot = zdsc_base(i);
        ztop = zhsc(i);
        { const int _e21 = (ntdsc(i) + 2);
        for (kl = nbdsc(i); kl <= _e21; ++kl) {
          turb_length(i, kl) = fmax2(turb_length(i, kl), (((((z_tq(i, (kl - 1)) - zbot)) * ((ztop - z_tq(i, (kl - 1))))) * 4.0) / ((ztop - zbot))));
        } }
      }
    } }
  } else {
    { const int _e22 = bl_levels;
    for (k = 2; k <= _e22; ++k) {
      { const int _e23 = pdims.i_end;
      for (i = pdims.i_start; i <= _e23; ++i) {
        turb_length(i, k) = (lambda_min * rlambda_fac);
      } }
    } }
    if ((blending_option == blend_cth_shcu_only)) {
      { const int _e24 = bl_levels;
      for (k = 2; k <= _e24; ++k) {
        { const int _e25 = pdims.i_end;
        for (i = pdims.i_start; i <= _e25; ++i) {
          turb_length(i, k) = fmin2(turb_length(i, k), std::sqrt(rmlmax2(i, k)));
        } }
      } }
    }
    if ((local_fa == free_trop_layers)) {
      { const int _e26 = pdims.i_end;
      for (i = pdims.i_start; i <= _e26; ++i) {
        subcrit = false;
        { const int _e27 = bl_levels;
        for (k = 3; k <= _e27; ++k) {
          if ((((k > (ntml_local(i) + 1)) && (ri(i, k) < ricrit(i))) && (!subcrit))) {
            kb = k;
            subcrit = true;
          }
          if (((ri(i, k) >= ricrit(i)) && subcrit)) {
            kt = (k - 1);
            subcrit = false;
            turb_length_layer = (z_uv(i, kt) - z_uv(i, (kb - 1)));
            { const int _e28 = kt;
            for (kl = kb; kl <= _e28; ++kl) {
              turb_length(i, kl) = fmax2(turb_length(i, kl), fmin2(turb_length_layer, (lambda_max_nml * rlambda_fac)));
            } }
          }
        } }
      } }
    }
    if ((blending_option != off)) {
      { const int _e29 = bl_levels;
      for (k = 2; k <= _e29; ++k) {
        { const int _e30 = pdims.i_end;
        for (i = pdims.i_start; i <= _e30; ++i) {
          if (((k - 1) <= std::max<int>(ntml_nl(i), ntml_local(i)))) {
            turb_length(i, k) = fmax2(turb_length(i, k), fmax2(z_uv(i, (ntml_nl(i) + 1)), zh_local(i)));
          }
          if ((((k - 1) >= nbdsc(i)) && ((k - 1) <= ntdsc(i)))) {
            turb_length(i, k) = fmax2(turb_length(i, k), ((z_uv(i, (ntdsc(i) + 1)) - z_uv(i, nbdsc(i)))));
          }
        } }
      } }
    }
  }
  if ((local_fa == smooth_to_bdys)) {
    lambda_min_use = 0.0;
  } else {
    lambda_min_use = lambda_min;
  }
  { const int _e31 = bl_levels;
  for (k = 2; k <= _e31; ++k) {
    { const int _e32 = pdims.i_end;
    for (i = pdims.i_start; i <= _e32; ++i) {
      if ((local_fa == smooth_to_bdys)) {
        z_scale = turb_length(i, k);
      } else {
        z_scale = zh_local(i);
      }
      if (l_rp2) {
        lambdam = fmax2(lambda_min_use, (par_mezcla_rp(rp_idx) * z_scale));
      } else {
        lambdam = fmax2(lambda_min_use, (lambda_fac * z_scale));
      }
      if ((k >= (ntml_local(i) + 2))) {
        lambdam = lambda_min_use;
      }
      if (((local_fa == free_trop_layers) || (local_fa == smooth_to_bdys))) {
        lambdam = fmax2(lambdam, (lambda_fac * turb_length(i, k)));
      }
      if ((local_fa == smooth_to_bdys)) {
        lambdam = fmax2(fmin2(lambdam, lambda_max_nml), lambda_min);
      }
      lambdah = lambdam;
      if ((k <= k_log_layr)) {
        vkz = (vkman * ((z_uv(i, k) - z_uv(i, (k - 1)))));
        f_log = std::log((((z_uv(i, k) + z0m(i))) / ((z_uv(i, (k - 1)) + z0m(i)))));
        elm(i, k) = (vkz / ((f_log + (vkz / lambdam))));
        elh(i, k) = (vkz / ((f_log + (vkz / lambdah))));
        vkz = (vkman * ((z_tq(i, k) - z_tq(i, (k - 1)))));
        f_log = std::log((((z_tq(i, k) + z0m(i))) / ((z_tq(i, (k - 1)) + z0m(i)))));
        elh_rho(i, k) = (vkz / ((f_log + (vkz / lambdah))));
      } else {
        vkz = (vkman * ((z_tq(i, (k - 1)) + z0m(i))));
        elm(i, k) = (vkz / ((one + (vkz / lambdam))));
        elh(i, k) = (vkz / ((one + (vkz / lambdah))));
        vkz = (vkman * ((z_uv(i, k) + z0m(i))));
        elh_rho(i, k) = (vkz / ((one + (vkz / lambdah))));
      }
    } }
    if ((blending_option != off)) {
      { const int _e33 = pdims.i_end;
      for (i = pdims.i_start; i <= _e33; ++i) {
        zz = z_tq(i, (k - 1));
        z_scale = fmax2(zz, turb_length(i, k));
        zht = fmax2(z_uv(i, (ntml_nl(i) + 1)), zh_local(i));
        if ((cumulus(i) && (blending_option != blend_cth_shcu_only))) {
          z_scale = fmax2(z_scale, zhpar(i));
          zht = fmax2(zht, zhpar(i));
        } else if (((cumulus(i) && (blending_option == blend_cth_shcu_only)) && (cumulus_cth(i) < shallow_cu_maxtop))) {
          z_scale = fmax2(z_scale, cumulus_cth(i));
          zht = fmax2(zht, cumulus_cth(i));
        }
        if ((ntdsc(i) > 0)) zht = fmax2(zht, z_uv(i, (ntdsc(i) + 1)));
        if (((k - 1) <= ntdsc(i))) {
          z_scale = fmin2(z_scale, fmax2(turb_length(i, k), (z_uv(i, (ntdsc(i) + 1)) - zz)));
        }
        if ((((blending_option == blend_except_cu) && cumulus(i)) && (ntdsc(i) == 0))) {
          weight_1dbl(i, k) = one;
        } else {
          if (((blending_option == blend_gridindep_fa) || (blending_option == blend_cth_shcu_only))) {
            if ((zz <= zht)) {
              weight_1dbl(i, k) = (one - (std::tanh(((beta_bl * z_scale) / delta_smag(i))) * fmax2(zero, fmin2(one, (((linear0 - (delta_smag(i) / z_scale))) * rlinfac)))));
              weight_bltop(i) = weight_1dbl(i, k);
            } else {
              zfa = fmin2((2.0 * zht), (zht + 1000.0));
              if ((zz <= zfa)) {
                weight_1dbl(i, k) = (one + ((one_half * ((weight_bltop(i) - one))) * ((one + std::cos(((pi * ((zz - zht))) / ((zfa - zht))))))));
              } else {
                weight_1dbl(i, k) = one;
              }
              if (((((local_fa == free_trop_layers) || (local_fa == smooth_to_bdys))) && (ri(i, k) < ricrit(i)))) {
                z_scale = turb_length(i, k);
                weight_1dbl(i, k) = (one - (std::tanh(((beta_bl * z_scale) / delta_smag(i))) * fmax2(zero, fmin2(one, (((linear0 - (delta_smag(i) / z_scale))) * rlinfac)))));
              }
            }
          } else {
            zfa = (zht + 1000.0);
            if ((zz <= zht)) {
              beta = beta_bl;
            } else if ((zz <= zfa)) {
              beta = (((beta_bl * ((zfa - zz))) / ((zfa - zht))) + ((beta_fa * ((zz - zht))) / ((zfa - zht))));
            } else {
              beta = beta_fa;
            }
            weight_1dbl(i, k) = (one - (std::tanh(((beta * z_scale) / delta_smag(i))) * fmax2(zero, fmin2(one, (((linear0 - (delta_smag(i) / z_scale))) * rlinfac)))));
          }
        }
        elm_1d = elm(i, k);
        elh_1d = elh(i, k);
        elm(i, k) = ((elm(i, k) * weight_1dbl(i, k)) + (std::sqrt(rneutml_sq(i, (k - 1))) * ((one - weight_1dbl(i, k)))));
        elh(i, k) = ((elh(i, k) * weight_1dbl(i, k)) + (std::sqrt(rneutml_sq(i, (k - 1))) * ((one - weight_1dbl(i, k)))));
        if (cap_blended_ml) {
          elm(i, k) = fmin2(elm_1d, elm(i, k));
          elh(i, k) = fmin2(elh_1d, elh(i, k));
        }
      } }
    }
  } }
  { const int _e34 = bl_levels;
  for (k = 1; k <= _e34; ++k) {
    { const int _e35 = pdims.i_end;
    for (i = pdims.i_start; i <= _e35; ++i) {
      bl_weight(i, k) = one;
    } }
  } }
  if ((local_fa == to_sharp_across_1km)) {
    z_scale = 1000.0;
    { const int _e36 = bl_levels;
    for (k = 2; k <= _e36; ++k) {
      { const int _e37 = pdims.i_end;
      for (i = pdims.i_start; i <= _e37; ++i) {
        zpr = (z_tq(i, (k - 1)) / z_scale);
        bl_weight(i, k) = (one_half * ((one - std::tanh((3.0 * ((zpr - one)))))));
      } }
    } }
  }
  if ((sg_orog_mixing != off)) {
    { const int _e38 = bl_levels;
    for (k = 2; k <= _e38; ++k) {
      { const int _e39 = pdims.i_end;
      for (i = pdims.i_start; i <= _e39; ++i) {
        if ((sigma_h(i) > one)) {
          zpr = (z_tq(i, (k - 1)) / sigma_h(i));
          bl_weight(i, k) = (one_half * ((one - std::tanh((4.0 * ((zpr - one)))))));
        }
      } }
    } }
  }
  { const int _e40 = bl_levels;
  for (k = 2; k <= _e40; ++k) {
    { const auto _c41 = sbl_op;
    if (_c41 == long_tails) {
      { const int _e42 = pdims.i_end;
      for (i = pdims.i_start; i <= _e42; ++i) {
        if ((ri(i, k) >= zero)) func(i) = (one / ((one + (g0 * ri(i, k)))));
      } }
    }
    else if (_c41 == sharpest) {
      { const int _e43 = pdims.i_end;
      for (i = pdims.i_start; i <= _e43; ++i) {
        if ((ri(i, k) < ritrans)) {
          func(i) = (one - ((one_half * g0) * ri(i, k)));
        } else {
          func(i) = (one / ((a_ri + (b_ri * ri(i, k)))));
        }
        func(i) = (func(i) * func(i));
      } }
    }
    else if (_c41 == lem_stability) {
      { const int _e44 = pdims.i_end;
      for (i = pdims.i_start; i <= _e44; ++i) {
        if (((ri(i, k) >= zero) && (ri(i, k) < ric))) {
          rifac = fipow(((one - (ri(i, k) * ricinv))), 4);
          func(i) = (rifac * ((one - (subg * ri(i, k)))));
        } else if ((ri(i, k) >= ric)) {
          func(i) = zero;
        }
      } }
    }
    else if (_c41 == sharp_sea_long_land) {
      { const int _e45 = pdims.i_end;
      for (i = pdims.i_start; i <= _e45; ++i) {
        if ((flandg(i) < one_half)) {
          if ((ri(i, k) < ritrans)) {
            func(i) = (one - ((one_half * g0) * ri(i, k)));
          } else {
            func(i) = (one / ((a_ri + (b_ri * ri(i, k)))));
          }
          func(i) = (func(i) * func(i));
        } else {
          if ((ri(i, k) >= zero)) func(i) = (one / ((one + (g0 * ri(i, k)))));
        }
      } }
    }
    else if (_c41 == mes_tails) {
      throw std::runtime_error("ex_coef: lines 1140-1166 not ported (not run in the BOMEX reference)");
    }
    else if (_c41 == louis_tails) {
      { const int _e46 = pdims.i_end;
      for (i = pdims.i_start; i <= _e46; ++i) {
        if ((ri(i, k) >= zero)) {
          func(i) = (one / ((one + ((one_half * g0) * ri(i, k)))));
          func(i) = (func(i) * func(i));
        }
      } }
    }
    else if (_c41 == sharp_sea_mes_land) {
      throw std::runtime_error("ex_coef: lines 1190-1227 not ported (not run in the BOMEX reference)");
    }
    else if (_c41 == sharp_sea_louis_land) {
      { const int _e47 = pdims.i_end;
      for (i = pdims.i_start; i <= _e47; ++i) {
        if ((flandg(i) < one_half)) {
          if ((ri(i, k) < ritrans)) {
            fm = (one - ((one_half * g0) * ri(i, k)));
          } else {
            fm = (one / ((a_ri + (b_ri * ri(i, k)))));
          }
          func(i) = (fm * fm);
        } else {
          if ((ri(i, k) >= zero)) {
            fm_louis = (one / ((one + ((one_half * g0) * ri(i, k)))));
            func(i) = (((((one - weightlouistolong)) * fm_louis) * fm_louis) + ((weightlouistolong * one) / ((one + (g0 * ri(i, k))))));
          }
        }
      } }
    }
    }
    if ((local_fa == to_sharp_across_1km)) {
      { const int _e48 = pdims.i_end;
      for (i = pdims.i_start; i <= _e48; ++i) {
        if ((ri(i, k) < ritrans)) {
          sharp(i) = (one - ((one_half * g0) * ri(i, k)));
        } else {
          sharp(i) = (one / ((a_ri + (b_ri * ri(i, k)))));
        }
        sharp(i) = (sharp(i) * sharp(i));
        func(i) = ((func(i) * bl_weight(i, k)) + (sharp(i) * ((one - bl_weight(i, k)))));
      } }
    }
    if ((sg_orog_mixing == extended_tail)) {
      { const int _e49 = pdims.i_end;
      for (i = pdims.i_start; i <= _e49; ++i) {
        if ((sigma_h(i) > 0.1)) {
          g0_orog = (g0 / ((one + (((sigma_h(i) / 25.0)) * bl_weight(i, k)))));
          if ((ri(i, k) < (one / g0_orog))) {
            func(i) = (one - ((one_half * g0_orog) * ri(i, k)));
          } else {
            func(i) = (one / (((2.0 * g0_orog) * ri(i, k))));
          }
          func(i) = (func(i) * func(i));
        }
      } }
    }
    if ((sbl_op == lem_stability)) {
      { const int _e50 = pdims.i_end;
      for (i = pdims.i_start; i <= _e50; ++i) {
        if (((ri(i, k) >= zero) && (ri(i, k) < ric))) {
          prandtl_number(i) = (pr_n / ((one - (subg * ri(i, k)))));
        } else if ((ri(i, k) >= ric)) {
          prandtl_number(i) = (pr_n / ((one - (subg * ric))));
        } else {
          prandtl_number(i) = pr_n;
        }
      } }
    } else if ((prandtl == lockmailhot2004)) {
      { const int _e51 = pdims.i_end;
      for (i = pdims.i_start; i <= _e51; ++i) {
        prandtl_number(i) = fmin2(pr_max, (pr_n * ((one + (2.0 * ri(i, k))))));
      } }
    }
    { const int _e52 = pdims.i_end;
    for (i = pdims.i_start; i <= _e52; ++i) {
      if (bl_diag.l_elm3d) bl_diag.elm3d(i, k) = elm(i, k);
      if ((ri(i, k) >= zero)) {
        fh = (func(i) * r_pr_n);
        fm = (fh * prandtl_number(i));
      } else {
        if ((cbl_op == neut_cbl)) {
          fm = one;
          fh = r_pr_n;
        } else if ((((cbl_op == lem_std) || (cbl_op == lem_conven)) || (cbl_op == lem_adjust))) {
          fm = std::sqrt((one - (subc * ri(i, k))));
          fh = (std::sqrt((one - (subb * ri(i, k)))) * r_pr_n);
        } else {
          rtmri = (((elm(i, k) / elh(i, k))) * std::sqrt((-ri(i, k))));
          fm = (one - (((g0 * ri(i, k)) / ((one + (dm * rtmri))))));
          fh = (((one - (((g0 * ri(i, k)) / ((one + (dh * rtmri))))))) * r_pr_n);
        }
      }
      if ((l_subfilter_vert || l_subfilter_horiz)) {
        fm_3d(i, k) = fm;
        fh_3d(i, k) = fh;
      }
      if (bl_diag.l_fm) bl_diag.fm(i, k) = fm;
      if (bl_diag.l_fh) bl_diag.fh(i, k) = fh;
      rhokm(i, k) = ((((rho_wet_tq(i, (k - 1)) * elm(i, k)) * elm(i, k)) * dvdzm(i, k)) * fm);
      if (l_mr_physics) {
        rhokh(i, k) = ((elm(i, k) * dvdzm(i, k)) * fh);
      } else {
        rhokh(i, k) = (((rho_wet_tq(i, (k - 1)) * elm(i, k)) * dvdzm(i, k)) * fh);
      }
      if (((local_fa == free_trop_layers) || (local_fa == smooth_to_bdys))) rhokh(i, k) = (rhokh(i, k) * elh(i, k));
      if (bl_diag.l_tke) {
        rpr = (fh / fmax2(fm, std::numeric_limits<double>::min()));
        if (improved_tke_diag) {
          rifac = fmax2(one_half, (one - (ri(i, k) * rpr)));
        } else {
          rifac = fmax2(one_half, fmin2(10.0, (one - (ri(i, k) * rpr))));
        }
        tke_loc(i, k) = frpow(((((((r_c_tke * elm(i, k)) * dvdzm(i, k)) * dvdzm(i, k)) * ((rhokm(i, k) / rho_wet_tq(i, (k - 1))))) * rifac)), two_thirds);
      }
    } }
  } }
  return;
}

}  // namespace lfric::physics::hoc
