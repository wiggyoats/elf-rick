// layer_cn_mod-6a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/layer_cn_mod-6a.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"
#include "science/physics_schemes/um/modules/cv_param_mod.hpp"
#include "science/physics_schemes/um/modules/cv_dependent_switch_mod.hpp"

namespace lfric::physics {

namespace {
const int deep = 1;
const int congestus = 2;
const int shallow = 3;
}  // namespace

// layer_cn_6a (layer_cn_mod-6a.f90 lines 54-767)
void layer_cn_6a(int k, int npnts, int nlev, int* ntml_p, int* ntpar_p, int* start_lev_p, double* exner_layer_centres_p, double* p_layer_boundaries_p, double* p_layer_centres_p, double* z_rho_p, double* conv_prog_precip_p, double* recip_pstar_p, double* entrain_coef_p, double* rhum_p, double* ccp_strength_p, double* zk_p, double* zkp12_p, double* zkp1_p, double* wsc_o_mb_p, double* qsat_lcl_p, double* w_max_p, int conv_indicator, lg* bconv_p, double* pk_p, double* pkp1_p, double* exk_p, double* exkp1_p, double* delpk_p, double* delpkp12_p, double* delpkp1_p, double* delp_uv_k_p, double* delp_uv_kp1_p, double* ekp14_p, double* ekp34_p, double* amdetk_p) {
  using cv_run_mod::ent_fac_sh;
  using cv_run_mod::ent_fac_dp;
  using cv_run_mod::ent_fac_md;
  using cv_run_mod::orig_mdet_fac;
  using cv_run_mod::ent_opt_dp;
  using cv_run_mod::ent_opt_md;
  using cv_run_mod::mdet_opt_md;
  using cv_run_mod::icvdiag;
  using cv_run_mod::cldbase_opt_sh;
  using cv_run_mod::c_mass_sh;
  using cv_run_mod::w_cape_limit;
  using cv_run_mod::prog_ent_grad;
  using cv_run_mod::prog_ent_int;
  using cv_run_mod::prog_ent_max;
  using cv_run_mod::prog_ent_min;
  using cv_param_mod::ae2;
  using cv_param_mod::refqsat;
  using cv_param_mod::sh_wstar_closure;
  using cv_param_mod::sh_grey_closure;
  using cv_param_mod::entcoef;
  using cv_dependent_switch_mod::l_new_det;
  V1<int> ntml{ntml_p, 1};
  V1<int> ntpar{ntpar_p, 1};
  V1<int> start_lev{start_lev_p, 1};
  V2<double> exner_layer_centres{exner_layer_centres_p, 1, (npnts), 0};
  V2<double> p_layer_boundaries{p_layer_boundaries_p, 1, (npnts), 0};
  V2<double> p_layer_centres{p_layer_centres_p, 1, (npnts), 0};
  V2<double> z_rho{z_rho_p, 1, (npnts), 1};
  V2<double> conv_prog_precip{conv_prog_precip_p, 1, (npnts), 1};
  V1<double> recip_pstar{recip_pstar_p, 1};
  V1<double> entrain_coef{entrain_coef_p, 1};
  V1<double> rhum{rhum_p, 1};
  V1<double> ccp_strength{ccp_strength_p, 1};
  V1<double> zk{zk_p, 1};
  V1<double> zkp12{zkp12_p, 1};
  V1<double> zkp1{zkp1_p, 1};
  V1<double> wsc_o_mb{wsc_o_mb_p, 1};
  V1<double> qsat_lcl{qsat_lcl_p, 1};
  V1<double> w_max{w_max_p, 1};
  V1<lg> bconv{bconv_p, 1};
  V1<double> pk{pk_p, 1};
  V1<double> pkp1{pkp1_p, 1};
  V1<double> exk{exk_p, 1};
  V1<double> exkp1{exkp1_p, 1};
  V1<double> delpk{delpk_p, 1};
  V1<double> delpkp12{delpkp12_p, 1};
  V1<double> delpkp1{delpkp1_p, 1};
  V1<double> delp_uv_k{delp_uv_k_p, 1};
  V1<double> delp_uv_kp1{delp_uv_kp1_p, 1};
  V1<double> ekp14{ekp14_p, 1};
  V1<double> ekp34{ekp34_p, 1};
  V1<double> amdetk{amdetk_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "LAYER_CN_6A";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] double aekp14 = uninit_value<double>();
  [[maybe_unused]] double aekp34 = uninit_value<double>();
  [[maybe_unused]] A1<double> pkp12(1, npnts);
  [[maybe_unused]] A1<double> pntml(1, npnts);
  [[maybe_unused]] A1<double> delp_cld(1, npnts);
  [[maybe_unused]] A1<double> delz_cld(1, npnts);
  [[maybe_unused]] A1<double> delpkp14(1, npnts);
  [[maybe_unused]] A1<double> delpkp34(1, npnts);
  [[maybe_unused]] A1<double> tmp_entrain_coef(1, npnts);
  [[maybe_unused]] double factor = uninit_value<double>();
  [[maybe_unused]] double factor1 = uninit_value<double>();
  [[maybe_unused]] double factor2 = uninit_value<double>();
  [[maybe_unused]] double entrain_ccp = uninit_value<double>();
  std::string cmessage;
  [[maybe_unused]] int icode = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = npnts;
  for (i = 1; i <= _e1; ++i) {
    ekp14(i) = 0.0;
    ekp34(i) = 0.0;
    amdetk(i) = 0.0;
  } }
  if ((conv_indicator == deep)) {
    aekp14 = (ent_fac_dp * ae2);
    aekp34 = (ent_fac_dp * ae2);
  } else {
    aekp14 = (ent_fac_md * ae2);
    aekp34 = (ent_fac_md * ae2);
  }
  { const int _e2 = npnts;
  for (i = 1; i <= _e2; ++i) {
    pk(i) = p_layer_centres(i, k);
    pkp12(i) = p_layer_boundaries(i, k);
    pkp1(i) = p_layer_centres(i, (k + 1));
    exk(i) = exner_layer_centres(i, k);
    exkp1(i) = exner_layer_centres(i, (k + 1));
    delpk(i) = (p_layer_boundaries(i, (k - 1)) - p_layer_boundaries(i, k));
    delpkp1(i) = (p_layer_boundaries(i, k) - p_layer_boundaries(i, (k + 1)));
    delpkp12(i) = (pk(i) - pkp1(i));
    delpkp14(i) = (pk(i) - p_layer_boundaries(i, k));
    delpkp34(i) = (p_layer_boundaries(i, k) - pkp1(i));
    delp_uv_k(i) = (p_layer_centres(i, (k - 1)) - p_layer_centres(i, k));
    delp_uv_kp1(i) = (p_layer_centres(i, k) - p_layer_centres(i, (k + 1)));
  } }
  if ((conv_indicator == shallow)) {
    { const int _e3 = npnts;
    for (i = 1; i <= _e3; ++i) {
      delp_cld(i) = (p_layer_boundaries(i, ntml(i)) - p_layer_boundaries(i, ntpar(i)));
      pntml(i) = p_layer_boundaries(i, ntml(i));
    } }
  }
  if ((((conv_indicator == deep)) && (((ent_opt_dp == 4) || (ent_opt_dp == 5))))) {
    throw std::runtime_error("layer_cn_6a: lines 273-275 not ported (not run in the BOMEX reference)");
  }
  if ((conv_indicator == shallow)) {
    if ((cldbase_opt_sh == sh_wstar_closure)) {
      { const int _e4 = npnts;
      for (i = 1; i <= _e4; ++i) {
        if ((k >= ntml(i))) {
          ekp14(i) = (((((ent_fac_sh * wsc_o_mb(i)) * delpkp14(i)) * c_mass_sh) * std::exp((-(1.0 * fmin2(1.0, (((pntml(i) - pk(i))) / delp_cld(i))))))) / delp_cld(i));
          ekp34(i) = (((((ent_fac_sh * wsc_o_mb(i)) * delpkp34(i)) * c_mass_sh) * std::exp((-(1.0 * fmin2(1.0, (((pntml(i) - pkp12(i))) / delp_cld(i))))))) / delp_cld(i));
        }
        if ((k == ntml(i))) ekp14(i) = 0.0;
      } }
    } else if ((cldbase_opt_sh == sh_grey_closure)) {
      throw std::runtime_error("layer_cn_6a: lines 308-318 not ported (not run in the BOMEX reference)");
    }
  } else if ((conv_indicator == congestus)) {
    throw std::runtime_error("layer_cn_6a: lines 325-331 not ported (not run in the BOMEX reference)");
  } else if ((conv_indicator == deep)) {
    throw std::runtime_error("layer_cn_6a: lines 338-485 not ported (not run in the BOMEX reference)");
  } else {
    { const auto _c5 = ent_opt_md;
    if (_c5 == 0) {
      throw std::runtime_error("layer_cn_6a: lines 495-500 not ported (not run in the BOMEX reference)");
    }
    else if (_c5 == 1) {
      throw std::runtime_error("layer_cn_6a: lines 504-507 not ported (not run in the BOMEX reference)");
    }
    else if (_c5 == 2) {
      throw std::runtime_error("layer_cn_6a: lines 511-526 not ported (not run in the BOMEX reference)");
    }
    else if (_c5 == 3) {
      throw std::runtime_error("layer_cn_6a: lines 529-534 not ported (not run in the BOMEX reference)");
    }
    else if (_c5 == 6) {
      { const int _e6 = npnts;
      for (i = 1; i <= _e6; ++i) {
        if (((w_max(i) < w_cape_limit) && (qsat_lcl(i) > 0.0))) {
          if ((conv_prog_precip(i, start_lev(i)) > 1.0e-10)) {
            tmp_entrain_coef(i) = ((prog_ent_grad * std::log10(((conv_prog_precip(i, start_lev(i)) * refqsat) / qsat_lcl(i)))) + prog_ent_int);
            tmp_entrain_coef(i) = fmin2(fmax2(tmp_entrain_coef(i), prog_ent_min), prog_ent_max);
          } else {
            tmp_entrain_coef(i) = prog_ent_max;
          }
        } else {
          tmp_entrain_coef(i) = 1.0;
        }
      } }
      { const int _e7 = npnts;
      for (i = 1; i <= _e7; ++i) {
        ekp14(i) = ((((((tmp_entrain_coef(i) * entcoef) * aekp14) * pk(i)) * delpkp14(i)) * recip_pstar(i)) * recip_pstar(i));
        ekp34(i) = ((((((tmp_entrain_coef(i) * entcoef) * aekp34) * pkp12(i)) * delpkp34(i)) * recip_pstar(i)) * recip_pstar(i));
      } }
    }
    else if (_c5 == 7) {
      throw std::runtime_error("layer_cn_6a: lines 567-592 not ported (not run in the BOMEX reference)");
    }
    else if (_c5 == 8) {
      throw std::runtime_error("layer_cn_6a: lines 596-610 not ported (not run in the BOMEX reference)");
    }
    else {
      icode = 2;
      throw std::runtime_error("layer_cn_6a: error exit (ereport)");
    }
    }
  }
  if ((((icvdiag == 4)) || ((icvdiag == 5)))) {
    throw std::runtime_error("layer_cn_6a: lines 630-661 not ported (not run in the BOMEX reference)");
  }
  if ((conv_indicator == shallow)) {
    if (l_new_det) {
      throw std::runtime_error("layer_cn_6a: lines 678-689 not ported (not run in the BOMEX reference)");
    } else if ((cldbase_opt_sh == sh_grey_closure)) {
      throw std::runtime_error("layer_cn_6a: lines 692-696 not ported (not run in the BOMEX reference)");
    } else {
      { const int _e8 = npnts;
      for (i = 1; i <= _e8; ++i) {
        if ((k > ntml(i))) {
          if ((rhum(i) <= 0.85)) {
            amdetk(i) = (((1.0 + 0.3)) * ((ekp14(i) + ekp34(i))));
          } else if ((rhum(i) > 1.0)) {
            amdetk(i) = (1.0 * ((ekp14(i) + ekp34(i))));
          } else {
            amdetk(i) = (((1.0 + (((0.3 / 0.15)) * ((1.0 - rhum(i)))))) * ((ekp14(i) + ekp34(i))));
          }
        }
      } }
    }
  } else if ((conv_indicator == congestus)) {
    throw std::runtime_error("layer_cn_6a: lines 718-722 not ported (not run in the BOMEX reference)");
  } else if ((conv_indicator == deep)) {
    throw std::runtime_error("layer_cn_6a: lines 728-741 not ported (not run in the BOMEX reference)");
  } else {
    { const auto _c9 = mdet_opt_md;
    if (_c9 == 0) {
      { const int _e10 = npnts;
      for (i = 1; i <= _e10; ++i) {
        if (bconv(i)) {
          amdetk(i) = ((orig_mdet_fac * ((ekp14(i) + ekp34(i)))) * ((1.0 - (1.0 / aekp34))));
        }
      } }
    }
    else if (_c9 == 1) {
      { const int _e11 = npnts;
      for (i = 1; i <= _e11; ++i) {
        throw std::runtime_error("layer_cn_6a: lines 756-758 not ported (not run in the BOMEX reference)");
      } }
    }
    }
  }
  return;
}

}  // namespace lfric::physics
