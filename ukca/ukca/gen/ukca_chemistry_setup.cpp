// ukca_chemistry_setup (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_chemistry_setup.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_cspecies.hpp"
#include "physics/ukca/modules/ukca_environment_fields_mod.hpp"
#include "physics/ukca/gen/asad_findreaction.hpp"
#include "physics/ukca/gen/ukca_ddepctl.hpp"
#include "physics/ukca/gen/ukca_wdeprt.hpp"
#include "physics/ukca/gen/ukca_conserve_mod.hpp"

namespace lfric::physics::uk {

// ukca_chemistry_setup (ukca_chemistry_setup.f90 lines 50-318)
void ukca_chemistry_setup(int row_length, int rows, int model_levels, int theta_field_size, int bl_levels, int ntracers, int ntype, int npft, int len_stashwork, int i_month, int i_day_number, int i_hour, int land_points, int* land_index_p, int* tile_pts_p, int* tile_index_p, int& istore_h2so4, int* nlev_with_ddep_p, double r_minute, double secs_per_step, double* latitude_p, double* longitude_p, double* sinlat_p, double* tanlat_p, double* temp_p, double* pres_p, double* rh_p, double* p_layer_boundaries_p, double* t_surf_p, double* dzl_p, double* u_s_p, double* z0m_p, double* drain_p, double* crain_p, double* frac_types_p, double* seaice_frac_p, double* stcon_p, double* surf_hf_p, double* soilmc_lp_p, double* fland_p, double* laift_lp_p, double* canhtft_lp_p, double* z0tile_lp_p, double* t0tile_lp_p, double* zbl_p, double* h_plus_p, double* zdryrt_p, double* zwetrt_p, double* tracer_p, double* stashwork_p, lg firstcall) {
  using asad_mod::advt;
  using asad_mod::ih2so4_hv;
  using asad_mod::iso2_oh;
  using asad_mod::jpcspf;
  using asad_mod::jpdd;
  using asad_mod::jpdw;
  using asad_mod::jpspt;
  using asad_mod::jptk;
  using asad_mod::ndepd;
  using asad_mod::ndepw;
  using asad_mod::ntrkx;
  using asad_mod::specf;
  using asad_mod::spt;
  using ukca_config_specification_mod::ukca_config;
  using ukca_cspecies::n_h2o;
  using ukca_cspecies::n_h2o2;
  using ukca_cspecies::n_h2so4;
  using ukca_environment_fields_mod::h2o2_offline;
  V1<int> land_index{land_index_p, 1};
  V1<int> tile_pts{tile_pts_p, 1};
  V2<int> tile_index{tile_index_p, 1, (land_points), 1, (ntype)};
  V2<int> nlev_with_ddep{nlev_with_ddep_p, 1, (row_length), 1, (rows)};
  V2<double> latitude{latitude_p, 1, (row_length), 1, (rows)};
  V2<double> longitude{longitude_p, 1, (row_length), 1, (rows)};
  V2<double> sinlat{sinlat_p, 1, (row_length), 1, (rows)};
  V2<double> tanlat{tanlat_p, 1, (row_length), 1, (rows)};
  V3<double> temp{temp_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> pres{pres_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> rh{rh_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> p_layer_boundaries{p_layer_boundaries_p, 1, (row_length), 1, (rows), 0, (model_levels) - (0) + 1};
  V2<double> t_surf{t_surf_p, 1, (row_length), 1, (rows)};
  V3<double> dzl{dzl_p, 1, (row_length), 1, (rows), 1, (bl_levels)};
  V2<double> u_s{u_s_p, 1, (row_length), 1, (rows)};
  V2<double> z0m{z0m_p, 1, (row_length), 1, (rows)};
  V3<double> drain{drain_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> crain{crain_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V2<double> frac_types{frac_types_p, 1, (land_points), 1, (ntype)};
  V2<double> seaice_frac{seaice_frac_p, 1, (row_length), 1, (rows)};
  V3<double> stcon{stcon_p, 1, (row_length), 1, (rows), 1, (npft)};
  V2<double> surf_hf{surf_hf_p, 1, (row_length), 1, (rows)};
  V1<double> soilmc_lp{soilmc_lp_p, 1};
  V1<double> fland{fland_p, 1};
  V2<double> laift_lp{laift_lp_p, 1, (land_points), 1, (npft)};
  V2<double> canhtft_lp{canhtft_lp_p, 1, (land_points), 1, (npft)};
  V2<double> z0tile_lp{z0tile_lp_p, 1, (land_points), 1, (ntype)};
  V2<double> t0tile_lp{t0tile_lp_p, 1, (land_points), 1, (ntype)};
  V2<double> zbl{zbl_p, 1, (row_length), 1, (rows)};
  V3<double> h_plus{h_plus_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> zdryrt{zdryrt_p, 1, (row_length), 1, (rows), 1, (jpdd)};
  V4<double> zwetrt{zwetrt_p, 1, (row_length), 1, (rows), 1, (model_levels), 1, (jpdw)};
  V4<double> tracer{tracer_p, 1, (row_length), 1, (rows), 1, (model_levels), 1, (ntracers)};
  V1<double> stashwork{stashwork_p, 1};
  const lg before_chem = true;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_CHEMISTRY_SETUP";
  [[maybe_unused]] int jspf = uninit_value<int>();
  [[maybe_unused]] lg tropraq = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] int errcode = uninit_value<int>();
  using asad_mod::jppj;
  using asad_mod::jpspj;
  using asad_mod::nprkx;
  using asad_mod::spj;
  using ukca_cspecies::nn_cl;
  std::string cmessage;
  [[maybe_unused]] A1<std::string> prods(1, 2, std::string());
  [[maybe_unused]] A1<std::string> prods3(1, 3, std::string());
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  tropraq = ((((ukca_config.l_ukca_trop || ukca_config.l_ukca_aerchem) || ukca_config.l_ukca_raq) || ukca_config.l_ukca_raqaero));
  if ((firstcall && ((!ukca_config.l_ukca_offline_be)))) {
    if (((ukca_config.l_ukca_advh2o) && ((n_h2o == 0)))) {
      throw std::runtime_error("ukca_chemistry_setup: lines 178-180 not ported (not run in the BOMEX reference)");
    }
    if ((!tropraq)) {
      iso2_oh = 0;
      ih2so4_hv = 0;
      istore_h2so4 = 0;
      if (ukca_config.l_ukca_nr_aqchem) {
        { const int _e1 = jpcspf;
        for (jspf = 1; jspf <= _e1; ++jspf) {
          if ((fstreq(std::string(specf(jspf)), std::string(advt(n_h2so4))))) {
            istore_h2so4 = jspf;
          }
        } }
        if (ukca_config.l_ukca_offline) {
          prods((1 + 0)) = "H2SO4     ";
          prods((1 + 1)) = "          ";
        } else {
          prods((1 + 0)) = "H2SO4     ";
          prods((1 + 1)) = "HO2       ";
        }
        iso2_oh = asad_findreaction(std::string("SO2       "), std::string("OH        "), ptr(prods), 2, ptr(spt), ptr(ntrkx), (jptk + 1), jpspt);
        if ((iso2_oh == 0)) {
          prods((1 + 0)) = "SO3       ";
          prods((1 + 1)) = "HO2       ";
          iso2_oh = asad_findreaction(std::string("SO2       "), std::string("OH        "), ptr(prods), 2, ptr(spt), ptr(ntrkx), (jptk + 1), jpspt);
          if ((ukca_config.i_ukca_chem_version >= 121)) {
            prods3((1 + 0)) = "SO3       ";
            prods3((1 + 1)) = "OH        ";
            prods3((1 + 2)) = "H         ";
            ih2so4_hv = asad_findreaction(std::string("H2SO4     "), std::string("PHOTON    "), ptr(prods3), 3, ptr(spj), ptr(nprkx), (jppj + 1), jpspj);
          } else {
            prods((1 + 0)) = "SO3       ";
            prods((1 + 1)) = "OH        ";
            ih2so4_hv = asad_findreaction(std::string("H2SO4     "), std::string("PHOTON    "), ptr(prods), 2, ptr(spj), ptr(nprkx), (jppj + 1), jpspj);
          }
        }
        if (((iso2_oh == 0) && (ih2so4_hv == 0))) {
          throw std::runtime_error("ukca_chemistry_setup: lines 226-233 not ported (not run in the BOMEX reference)");
        }
      }
    }
  }
  for (int _i6 = 1; _i6 <= jpdd; ++_i6)
    for (int _i5 = 1; _i5 <= rows; ++_i5)
      for (int _i4 = 1; _i4 <= row_length; ++_i4)
        zdryrt(_i4, _i5, _i6) = 0.0;
  if (((ndepd != 0) && (!ukca_config.l_ukca_drydep_off))) {
    if (ukca_config.l_ukca_intdd) {
      if (ukca_config.l_deposition_jules) {
        throw std::runtime_error("ukca_chemistry_setup: lines 249-257 not ported (not run in the BOMEX reference)");
      } else if ((tropraq && ((!ukca_config.l_ukca_offline_be)))) {
        throw std::runtime_error("ukca_chemistry_setup: lines 261-267 not ported (not run in the BOMEX reference)");
      } else {
        ukca_ddepctl(row_length, rows, bl_levels, ntype, npft, land_points, ptr(land_index), ptr(tile_pts), ptr(tile_index), secs_per_step, ptr(sinlat), frac_types.view(), ptr(t_surf), &p_layer_boundaries(1, 1, 0), ptr(dzl), ptr(zbl), ptr(surf_hf), ptr(u_s), &rh(1, 1, 1), ptr(stcon), ptr(soilmc_lp), ptr(fland), ptr(seaice_frac), ptr(laift_lp), ptr(canhtft_lp), ptr(z0tile_lp), ptr(t0tile_lp), ptr(nlev_with_ddep), ptr(zdryrt), len_stashwork, ptr(stashwork));
      }
    } else {
      throw std::runtime_error("ukca_chemistry_setup: lines 283-285 not ported (not run in the BOMEX reference)");
    }
  }
  for (int _i10 = 1; _i10 <= jpdw; ++_i10)
    for (int _i9 = 1; _i9 <= model_levels; ++_i9)
      for (int _i8 = 1; _i8 <= rows; ++_i8)
        for (int _i7 = 1; _i7 <= row_length; ++_i7)
          zwetrt(_i7, _i8, _i9, _i10) = 0.0;
  if (((ndepw != 0) && (!ukca_config.l_ukca_wetdep_off))) {
    ukca_wdeprt(theta_field_size, model_levels, ptr(drain), ptr(crain), ptr(temp), ptr(latitude), secs_per_step, ptr(zwetrt), ptr(h_plus));
  }
  if (ukca_config.l_ukca_offline_be) return;
  if ((((ukca_config.l_ukca_strat || ukca_config.l_ukca_stratcfc) || ukca_config.l_ukca_strattrop) || ukca_config.l_ukca_cristrat)) {
    if ((nn_cl > 0)) {
      ukca_conserve(row_length, rows, model_levels, ntracers, ptr(tracer), ptr(pres), ptr(drain), ptr(crain), before_chem);
    }
  }
  if (ukca_config.l_ukca_offline) {
    std::vector<char> _mask11(std::size_t(((row_length) - (1) + 1) * ((rows) - (1) + 1) * ((model_levels) - (1) + 1)));
    for (int _i14 = 1; _i14 <= model_levels; ++_i14)
      for (int _i13 = 1; _i13 <= rows; ++_i13)
        for (int _i12 = 1; _i12 <= row_length; ++_i12)
          _mask11[std::size_t((_i12 - (1)) + (_i13 - (1)) * ((row_length) - (1) + 1) + (_i14 - (1)) * ((row_length) - (1) + 1) * ((rows) - (1) + 1))] = ((tracer(_i12, _i13, _i14, n_h2o2) > h2o2_offline((_i12 - (1) + (h2o2_offline.lb(1))), (_i13 - (1) + (h2o2_offline.lb(2))), (_i14 - (1) + (h2o2_offline.lb(3))))));
    for (int _i17 = 1; _i17 <= model_levels; ++_i17)
      for (int _i16 = 1; _i16 <= rows; ++_i16)
        for (int _i15 = 1; _i15 <= row_length; ++_i15)
          if (_mask11[std::size_t((_i15 - (1)) + (_i16 - (1)) * ((row_length) - (1) + 1) + (_i17 - (1)) * ((row_length) - (1) + 1) * ((rows) - (1) + 1))]) tracer(_i15, _i16, _i17, n_h2o2) = h2o2_offline((_i15 - (1) + (h2o2_offline.lb(1))), (_i16 - (1) + (h2o2_offline.lb(2))), (_i17 - (1) + (h2o2_offline.lb(3))));
  }
}

}  // namespace lfric::physics::uk
