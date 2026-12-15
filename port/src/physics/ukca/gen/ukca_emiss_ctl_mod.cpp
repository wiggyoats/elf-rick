// ukca_emiss_ctl_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_emiss_ctl_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_emiss_mod.hpp"
#include "physics/ukca/modules/ukca_emiss_struct_mod.hpp"
#include "physics/ukca/modules/ukca_emiss_mode_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/ukca/modules/ukca_config_defs_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/ukca/modules/ukca_mode_verbose_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/ukca/modules/ukca_config_constants_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/gen/ukca_emiss_mod.hpp"
#include "physics/ukca/gen/ukca_emiss_struct_mod.hpp"
#include "physics/ukca/gen/ukca_emiss_factors.hpp"
#include "physics/ukca/gen/ukca_dms_flux_mod.hpp"
#include "physics/ukca/gen/ukca_prim_ss.hpp"
#include "physics/ukca/gen/ukca_prim_moc.hpp"
#include "physics/ukca/gen/ukca_prim_du_mod.hpp"
#include "physics/ukca/gen/ukca_add_emiss_mod.hpp"
#include "physics/ukca/modules/asad_chem_flux_diags.hpp"
#include "physics/ukca/gen/ukca_light_ctl.hpp"

namespace lfric::physics::uk {

// ukca_emiss_ctl (ukca_emiss_ctl_mod.f90 lines 53-1305)
void ukca_emiss_ctl(int row_length, int rows, int bl_levels, int model_levels, int n_tracers, int ndiv, double* latitude_p, double* longitude_p, double* sin_latitude_p, double* cos_latitude_p, double* tan_latitude_p, int iyear, int imonth, int iday, int ihour, double timestep, lg l_first, int land_points, int* land_index_p, int* conv_cloud_base_p, int* conv_cloud_top_p, double delta_lambda, double delta_phi, double* r_theta_levels_p, double* surf_area_p, double* cos_zenith_angle_p, double* int_zenith_angle_p, double* land_fraction_p, int* tropopause_level_p, double* r_rho_levels_p, double* t_theta_levels_p, double* p_theta_levels_p, double* p_layer_boundaries_p, double* rel_humid_frac_clr_p, double* mass_p, lg* ls_mask_p, double* rel_humid_frac_p, double* plumeria_height_p, double* theta_p, double* q_p, double* qcl_p, double* qcf_p, double* exner_rho_levels_p, double* rho_r2_p, int* kent_p, int* kent_dsc_p, double* rhokh_rdz_p, double* dtrdz_p, double* we_lim_p, double* t_frac_p, double* zrzi_p, double* we_lim_dsc_p, double* t_frac_dsc_p, double* zrzi_dsc_p, double* ml_depth_p, double* zhsc_p, double* z_half_p, double* ch4_wetl_emiss_p, double* seaice_frac_p, double* area_p, double* dust_flux_p, V2<double> u_scalar_10m_v, double* tstar_p, double* dms_sea_conc_p, double* chloro_sea_p, double* dust_div1_p, double* dust_div2_p, double* dust_div3_p, double* dust_div4_p, double* dust_div5_p, double* dust_div6_p, double* tracers_p, double* ext_cg_flash_p, double* ext_ic_flash_p, int len_stashwork38, double* stashwork38_p, int len_stashwork50, double* stashwork50_p) {
  using ukca_emiss_mod::num_em_flds;
  using ukca_emiss_mod::num_cdf_em_flds;
  using ukca_emiss_mod::emissions;
  using ukca_emiss_mod::ich4_wetl;
  using ukca_emiss_mod::idms_seaflux;
  using ukca_emiss_mod::iseasalt_first;
  using ukca_emiss_mod::ipmoc_first;
  using ukca_emiss_mod::idust_first;
  using ukca_emiss_struct_mod::ncdf_emissions;
  using ukca_emiss_mode_mod::aero_ems_species;
  const auto& rgas = planet_constants_mod::r;
  using ukca_config_defs_mod::n_chem_emissions;
  using ukca_config_defs_mod::n_3d_emissions;
  using ukca_config_defs_mod::em_chem_spec;
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::cp_cl;
  using ukca_mode_setup::cp_du;
  using ukca_mode_setup::cp_su;
  const auto& verbose = ukca_mode_verbose_mod::glob_verbose;
  using ukca_constants::m_c;
  using ukca_constants::m_ch4;
  using ukca_constants::m_dms;
  using ukca_constants::m_s;
  using ukca_config_constants_mod::boltzmann;
  using ukca_config_constants_mod::avogadro;
  using ukca_config_specification_mod::ukca_config;
  using ukca_config_specification_mod::glomap_config;
  using ukca_config_specification_mod::i_light_param_off;
  using ukca_config_specification_mod::glomap_variables;
  using ukca_config_specification_mod::i_solinsol_6mode;
  using asad_mod::advt;
  using asad_mod::jpctr;
  V2<double> latitude{latitude_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1};
  V2<double> longitude{longitude_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1};
  V2<double> sin_latitude{sin_latitude_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1};
  V2<double> cos_latitude{cos_latitude_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1};
  V2<double> tan_latitude{tan_latitude_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1};
  V1<int> land_index{land_index_p, 1};
  V2<int> conv_cloud_base{conv_cloud_base_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1};
  V2<int> conv_cloud_top{conv_cloud_top_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1};
  V3<double> r_theta_levels{r_theta_levels_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 0, (model_levels) - (0) + 1};
  V2<double> surf_area{surf_area_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1};
  V2<double> cos_zenith_angle{cos_zenith_angle_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1};
  V2<double> int_zenith_angle{int_zenith_angle_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1};
  V2<double> land_fraction{land_fraction_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1};
  V2<int> tropopause_level{tropopause_level_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1};
  V3<double> r_rho_levels{r_rho_levels_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (model_levels) - (1) + 1};
  V3<double> t_theta_levels{t_theta_levels_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (model_levels) - (1) + 1};
  V3<double> p_theta_levels{p_theta_levels_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (model_levels) - (1) + 1};
  V3<double> p_layer_boundaries{p_layer_boundaries_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 0, (model_levels) - (0) + 1};
  V3<double> rel_humid_frac_clr{rel_humid_frac_clr_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (model_levels) - (1) + 1};
  V3<double> mass{mass_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (model_levels) - (1) + 1};
  V2<lg> ls_mask{ls_mask_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1};
  V3<double> rel_humid_frac{rel_humid_frac_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (model_levels) - (1) + 1};
  V2<double> plumeria_height{plumeria_height_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1};
  V3<double> theta{theta_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (model_levels) - (1) + 1};
  V3<double> q{q_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (model_levels) - (1) + 1};
  V3<double> qcl{qcl_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (model_levels) - (1) + 1};
  V3<double> qcf{qcf_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (model_levels) - (1) + 1};
  V3<double> exner_rho_levels{exner_rho_levels_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, ((model_levels + 1)) - (1) + 1};
  V3<double> rho_r2{rho_r2_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (model_levels) - (1) + 1};
  V2<int> kent{kent_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1};
  V2<int> kent_dsc{kent_dsc_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1};
  V3<double> rhokh_rdz{rhokh_rdz_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 2, (bl_levels) - (2) + 1};
  V3<double> dtrdz{dtrdz_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (bl_levels) - (1) + 1};
  V3<double> we_lim{we_lim_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (ukca_config.nlev_ent_tr_mix) - (1) + 1};
  V3<double> t_frac{t_frac_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (ukca_config.nlev_ent_tr_mix) - (1) + 1};
  V3<double> zrzi{zrzi_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (ukca_config.nlev_ent_tr_mix) - (1) + 1};
  V3<double> we_lim_dsc{we_lim_dsc_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (ukca_config.nlev_ent_tr_mix) - (1) + 1};
  V3<double> t_frac_dsc{t_frac_dsc_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (ukca_config.nlev_ent_tr_mix) - (1) + 1};
  V3<double> zrzi_dsc{zrzi_dsc_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (ukca_config.nlev_ent_tr_mix) - (1) + 1};
  V2<double> ml_depth{ml_depth_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1};
  V2<double> zhsc{zhsc_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1};
  V3<double> z_half{z_half_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (bl_levels) - (1) + 1};
  V2<double> ch4_wetl_emiss{ch4_wetl_emiss_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1};
  V2<double> seaice_frac{seaice_frac_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1};
  V3<double> area{area_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> dust_flux{dust_flux_p, 1, (row_length), 1, (rows), 1, (ndiv)};
  V2<double> u_scalar_10m = rebase(u_scalar_10m_v, 1, 1);
  V2<double> tstar{tstar_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1};
  V2<double> dms_sea_conc{dms_sea_conc_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1};
  V2<double> chloro_sea{chloro_sea_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1};
  V3<double> dust_div1{dust_div1_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (model_levels) - (1) + 1};
  V3<double> dust_div2{dust_div2_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (model_levels) - (1) + 1};
  V3<double> dust_div3{dust_div3_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (model_levels) - (1) + 1};
  V3<double> dust_div4{dust_div4_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (model_levels) - (1) + 1};
  V3<double> dust_div5{dust_div5_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (model_levels) - (1) + 1};
  V3<double> dust_div6{dust_div6_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (model_levels) - (1) + 1};
  V4<double> tracers{tracers_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (model_levels) - (1) + 1, 1, (n_tracers) - (1) + 1};
  V2<double> ext_cg_flash{ext_cg_flash_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1};
  V2<double> ext_ic_flash{ext_ic_flash_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1};
  V1<double> stashwork38{stashwork38_p, 1};
  V1<double> stashwork50{stashwork50_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_EMISS_CTL";
  [[maybe_unused]] V2<lg> component;
  [[maybe_unused]] V1<double> mm;
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ilev = uninit_value<int>();
  [[maybe_unused]] int section = uninit_value<int>();
  [[maybe_unused]] double base_scaling = uninit_value<double>();
  [[maybe_unused]] A3<double> vert_fact_3d(1, row_length, 1, rows, 1, model_levels);
  [[maybe_unused]] A4<double> aer_emmas(1, row_length, 1, rows, 1, model_levels, 1, nmodes);
  [[maybe_unused]] A4<double> aer_emnum(1, row_length, 1, rows, 1, model_levels, 1, nmodes);
  [[maybe_unused]] A2<double> chla(1, row_length, 1, rows);
  [[maybe_unused]] A3<double> mass_pmoc(1, row_length, 1, rows, 1, 1);
  [[maybe_unused]] int emiss_levs = uninit_value<int>();
  [[maybe_unused]] int icp = uninit_value<int>();
  [[maybe_unused]] A1<lg> lmode_emiss(1, nmodes);
  [[maybe_unused]] A2<double> f_dms_sea(1, row_length, 1, rows);
  [[maybe_unused]] A4<double> aer_emmas_nh4;
  [[maybe_unused]] A4<double> aer_emnum_nh4;
  [[maybe_unused]] A4<double> aer_emmas_dust;
  [[maybe_unused]] A4<double> aer_emmas_nacl;
  [[maybe_unused]] A3<double> air_density;
  [[maybe_unused]] A3<double> air_burden;
  [[maybe_unused]] A1<double> inferno_vert_fact(1, model_levels);
  [[maybe_unused]] static A2<double> biogenic_isop;
  [[maybe_unused]] A2<double> tmp_in_em_field;
  [[maybe_unused]] A2<double> tmp_out_em_field(1, row_length, 1, rows);
  static lg testdcycl = false;
  static lg l_3dsource = false;
  [[maybe_unused]] A2<int> ils_mask(1, row_length, 1, rows);
  [[maybe_unused]] A3<double> lightningem_n_gridbox(1, row_length, 1, rows, 1, model_levels);
  [[maybe_unused]] A3<double> lightningem_no2_to_air(1, row_length, 1, rows, 1, model_levels);
  [[maybe_unused]] double mm_da = uninit_value<double>();
  [[maybe_unused]] int this_cp_cl = uninit_value<int>();
  [[maybe_unused]] int errcode = uninit_value<int>();
  using ukca_emiss_mod::inox_light;
  using ukca_constants::m_n;
  using ukca_constants::m_no;
  using asad_chem_flux_diags::l_asad_use_chem_diags;
  using asad_chem_flux_diags::l_asad_use_light_ems;
  std::string cmessage;
  [[maybe_unused]] int ierr = uninit_value<int>();
  [[maybe_unused]] static int inox = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  component = glomap_variables.component.view();
  mm = glomap_variables.mm.view();
  errcode = 0;
  for (int _i1 = 1; _i1 <= model_levels; ++_i1)
    inferno_vert_fact(_i1) = 0.0;
  if (l_first) {
    ukca_onl_emiss_init(row_length, rows, model_levels);
    if ((num_cdf_em_flds > 0)) {
      { const int _e2 = num_cdf_em_flds;
      for (k = 1; k <= _e2; ++k) {
        if ((!(ncdf_emissions(k).values.p != nullptr))) {
          throw std::runtime_error("ukca_emiss_ctl: lines 381-384 not ported (not run in the BOMEX reference)");
        }
        ukca_copy_emiss_struct(ncdf_emissions(k), emissions(k));
      } }
    }
    if (ukca_config.l_ukca_chem) {
      { const int _e3 = (n_chem_emissions + n_3d_emissions);
      for (k = 1; k <= _e3; ++k) {
        if ((![&]() { for (int _i4 = emissions.lb(1); _i4 <= emissions.ub(1); ++_i4) if ((fstreq(std::string(emissions(_i4).tracer_name), std::string(em_chem_spec(k))))) return true; return false; }())) {
          throw std::runtime_error("ukca_emiss_ctl: lines 401-413 not ported (not run in the BOMEX reference)");
        }
      } }
      { const int _e5 = jpctr;
      for (k = 1; k <= _e5; ++k) {
        { const auto _c6 = advt(k);
        if (fstreq(std::string(_c6), std::string("NOx       "))) {
          inox = k;
        }
        else if (fstreq(std::string(_c6), std::string("NO        "))) {
          inox = k;
        }
        }
      } }
      if (((inox == (-99)) && (ukca_config.i_ukca_light_param != i_light_param_off))) {
        throw std::runtime_error("ukca_emiss_ctl: lines 430-432 not ported (not run in the BOMEX reference)");
      }
    }
    { const int _e7 = num_em_flds;
    for (l = 1; l <= _e7; ++l) {
      if ((!(emissions(l).vert_scaling_3d.p != nullptr))) {
        emissions(l).vert_scaling_3d = palloc(A3<double>(1, row_length, 1, rows, 1, model_levels));
        vertical_emiss_factors(row_length, rows, model_levels, emissions(l).lowest_lev, emissions(l).highest_lev, std::string(emissions(l).vert_fact), std::string(emissions(l).var_name), ptr(vert_fact_3d));
        for (int _i10 = emissions(l).vert_scaling_3d.lb(3); _i10 <= emissions(l).vert_scaling_3d.ub(3); ++_i10)
          for (int _i9 = emissions(l).vert_scaling_3d.lb(2); _i9 <= emissions(l).vert_scaling_3d.ub(2); ++_i9)
            for (int _i8 = emissions(l).vert_scaling_3d.lb(1); _i8 <= emissions(l).vert_scaling_3d.ub(1); ++_i8)
              emissions(l).vert_scaling_3d(_i8, _i9, _i10) = vert_fact_3d((_i8 - (emissions(l).vert_scaling_3d.lb(1)) + (1)), (_i9 - (emissions(l).vert_scaling_3d.lb(2)) + (1)), (_i10 - (emissions(l).vert_scaling_3d.lb(3)) + (1)));
      }
    } }
  } else {
    if (ukca_config.l_ukca_persist_off) {
      ukca_emiss_spatial_vars_init(row_length, rows, model_levels);
      if ((num_cdf_em_flds > 0)) {
        { const int _e11 = num_cdf_em_flds;
        for (k = 1; k <= _e11; ++k) {
          if ((!(ncdf_emissions(k).values.p != nullptr))) {
            throw std::runtime_error("ukca_emiss_ctl: lines 468-471 not ported (not run in the BOMEX reference)");
          }
          ukca_copy_emiss_struct(ncdf_emissions(k), emissions(k));
        } }
      }
      { const int _e12 = num_em_flds;
      for (l = 1; l <= _e12; ++l) {
        if ((!(emissions(l).vert_scaling_3d.p != nullptr))) {
          emissions(l).vert_scaling_3d = palloc(A3<double>(1, row_length, 1, rows, 1, model_levels));
          vertical_emiss_factors(row_length, rows, model_levels, emissions(l).lowest_lev, emissions(l).highest_lev, std::string(emissions(l).vert_fact), std::string(emissions(l).var_name), ptr(vert_fact_3d));
          for (int _i15 = emissions(l).vert_scaling_3d.lb(3); _i15 <= emissions(l).vert_scaling_3d.ub(3); ++_i15)
            for (int _i14 = emissions(l).vert_scaling_3d.lb(2); _i14 <= emissions(l).vert_scaling_3d.ub(2); ++_i14)
              for (int _i13 = emissions(l).vert_scaling_3d.lb(1); _i13 <= emissions(l).vert_scaling_3d.ub(1); ++_i13)
                emissions(l).vert_scaling_3d(_i13, _i14, _i15) = vert_fact_3d((_i13 - (emissions(l).vert_scaling_3d.lb(1)) + (1)), (_i14 - (emissions(l).vert_scaling_3d.lb(2)) + (1)), (_i15 - (emissions(l).vert_scaling_3d.lb(3)) + (1)));
        }
      } }
    } else {
      throw std::runtime_error("ukca_emiss_ctl: lines 498-509 not ported (not run in the BOMEX reference)");
    }
  }
  if ((num_cdf_em_flds > 0)) {
    if ((((([&]() { for (int _i16 = ncdf_emissions.lb(1); _i16 <= ncdf_emissions.ub(1); ++_i16) if (((fstreq(std::string(ncdf_emissions(_i16).tracer_name), std::string("C5H8      "))) && (fstreq(std::string(ncdf_emissions(_i16).hourly_fact), std::string("diurnal_isopems"))))) return true; return false; }() && ukca_config.l_diurnal_isopems) && (!ukca_config.l_ukca_ibvoc)) && ((!biogenic_isop.allocated()))) && ((!ukca_config.l_ukca_persist_off)))) {
      throw std::runtime_error("ukca_emiss_ctl: lines 536-537 not ported (not run in the BOMEX reference)");
    }
    for (int _i17 = ncdf_emissions.lb(1); _i17 <= ncdf_emissions.ub(1); ++_i17)
      ncdf_emissions(_i17).l_update = false;
  }
  if ((ukca_config.i_ukca_light_param != i_light_param_off)) {
    for (int _i20 = 1; _i20 <= model_levels; ++_i20)
      for (int _i19 = 1; _i19 <= rows; ++_i19)
        for (int _i18 = 1; _i18 <= row_length; ++_i18)
          lightningem_n_gridbox(_i18, _i19, _i20) = 0.0;
    for (int _i23 = 1; _i23 <= model_levels; ++_i23)
      for (int _i22 = 1; _i22 <= rows; ++_i22)
        for (int _i21 = 1; _i21 <= row_length; ++_i21)
          lightningem_no2_to_air(_i21, _i22, _i23) = 0.0;
    { const int _e24 = rows;
    for (j = 1; j <= _e24; ++j) {
      { const int _e25 = row_length;
      for (i = 1; i <= _e25; ++i) {
        if (ls_mask(i, j)) {
          ils_mask(i, j) = 1;
        } else {
          ils_mask(i, j) = 0;
        }
      } }
    } }
    ukca_light_ctl(rows, row_length, delta_lambda, delta_phi, model_levels, ptr(conv_cloud_base), ptr(conv_cloud_top), ptr(ils_mask), ptr(latitude), ptr(surf_area), ptr(r_theta_levels), ptr(r_rho_levels), ptr(p_theta_levels), ptr(p_layer_boundaries), ptr(ext_cg_flash), ptr(ext_ic_flash), ptr(lightningem_n_gridbox), ptr(lightningem_no2_to_air));
    if ((l_asad_use_chem_diags && l_asad_use_light_ems)) {
      throw std::runtime_error("ukca_emiss_ctl: lines 587-598 not ported (not run in the BOMEX reference)");
    }
    { const int _e26 = model_levels;
    for (ilev = 1; ilev <= _e26; ++ilev) {
      for (int _i28 = emissions(inox_light).values.lb(2); _i28 <= emissions(inox_light).values.ub(2); ++_i28)
        for (int _i27 = emissions(inox_light).values.lb(1); _i27 <= emissions(inox_light).values.ub(1); ++_i27)
          emissions(inox_light).values(_i27, _i28, ilev) = (lightningem_n_gridbox((_i27 - (emissions(inox_light).values.lb(1)) + (1)), (_i28 - (emissions(inox_light).values.lb(2)) + (1)), ilev) * ((m_no / m_n)));
      for (int _i30 = emissions(inox_light).values.lb(2); _i30 <= emissions(inox_light).values.ub(2); ++_i30)
        for (int _i29 = emissions(inox_light).values.lb(1); _i29 <= emissions(inox_light).values.ub(1); ++_i29)
          emissions(inox_light).values(_i29, _i30, ilev) = (emissions(inox_light).values(_i29, _i30, ilev) / surf_area((_i29 - (emissions(inox_light).values.lb(1)) + (1)), (_i30 - (emissions(inox_light).values.lb(2)) + (1))));
    } }
  }
  std::vector<char> _mask18(std::size_t(((row_length) - (1) + 1) * ((rows) - (1) + 1)));
  for (int _i20 = 1; _i20 <= rows; ++_i20)
    for (int _i19 = 1; _i19 <= row_length; ++_i19)
      _mask18[std::size_t((_i19 - (1)) + (_i20 - (1)) * ((row_length) - (1) + 1))] = ((ch4_wetl_emiss(_i19, _i20) < 0.0));
  for (int _i22 = 1; _i22 <= rows; ++_i22)
    for (int _i21 = 1; _i21 <= row_length; ++_i21)
      if (_mask18[std::size_t((_i21 - (1)) + (_i22 - (1)) * ((row_length) - (1) + 1))]) ch4_wetl_emiss(_i21, _i22) = 0.0;
  if ((ukca_config.l_ukca_qch4inter && ((!ukca_config.l_ukca_prescribech4)))) {
    for (int _i24 = emissions(ich4_wetl).values.lb(2); _i24 <= emissions(ich4_wetl).values.ub(2); ++_i24)
      for (int _i23 = emissions(ich4_wetl).values.lb(1); _i23 <= emissions(ich4_wetl).values.ub(1); ++_i23)
        emissions(ich4_wetl).values(_i23, _i24, 1) = ((((ch4_wetl_emiss((_i23 - (emissions(ich4_wetl).values.lb(1)) + (1)), (_i24 - (emissions(ich4_wetl).values.lb(2)) + (1))) * land_fraction((_i23 - (emissions(ich4_wetl).values.lb(1)) + (1)), (_i24 - (emissions(ich4_wetl).values.lb(2)) + (1)))) * 1.0e-09) * m_ch4) / m_c);
  }
  if (ukca_config.l_ukca_ibvoc) {
    throw std::runtime_error("ukca_emiss_ctl: lines 633-668 not ported (not run in the BOMEX reference)");
  }
  if (ukca_config.l_ukca_inferno) {
    throw std::runtime_error("ukca_emiss_ctl: lines 677-763 not ported (not run in the BOMEX reference)");
  }
  if (ukca_config.l_seawater_dms) {
    ukca_dms_flux(row_length, rows, ptr(u_scalar_10m), ptr(tstar), ptr(land_fraction), ptr(dms_sea_conc), ukca_config.i_ukca_dms_flux, ptr(f_dms_sea));
    if (ukca_config.l_ukca_scale_seadms_ems) {
      for (int _i26 = 1; _i26 <= rows; ++_i26)
        for (int _i25 = 1; _i25 <= row_length; ++_i25)
          f_dms_sea(_i25, _i26) = (ukca_config.seadms_ems_scaling * f_dms_sea(_i25, _i26));
    }
    for (int _i28 = emissions(idms_seaflux).values.lb(2); _i28 <= emissions(idms_seaflux).values.ub(2); ++_i28)
      for (int _i27 = emissions(idms_seaflux).values.lb(1); _i27 <= emissions(idms_seaflux).values.ub(1); ++_i27)
        emissions(idms_seaflux).values(_i27, _i28, 1) = ((f_dms_sea((_i27 - (emissions(idms_seaflux).values.lb(1)) + (1)), (_i28 - (emissions(idms_seaflux).values.lb(2)) + (1))) * ((1.0 - land_fraction((_i27 - (emissions(idms_seaflux).values.lb(1)) + (1)), (_i28 - (emissions(idms_seaflux).values.lb(2)) + (1)))))) * ((1.0 - seaice_frac((_i27 - (emissions(idms_seaflux).values.lb(1)) + (1)), (_i28 - (emissions(idms_seaflux).values.lb(2)) + (1))))));
    for (int _i30 = emissions(idms_seaflux).values.lb(2); _i30 <= emissions(idms_seaflux).values.ub(2); ++_i30)
      for (int _i29 = emissions(idms_seaflux).values.lb(1); _i29 <= emissions(idms_seaflux).values.ub(1); ++_i29)
        emissions(idms_seaflux).values(_i29, _i30, 1) = (emissions(idms_seaflux).values(_i29, _i30, 1) * ((m_dms / m_s)));
  }
  { const int _e31 = num_em_flds;
  for (l = 1; l <= _e31; ++l) {
    if (((((fstreq(std::string(emissions(l).tracer_name), std::string("C5H8      "))) && (fstreq(std::string(emissions(l).hourly_fact), std::string("diurnal_isopems")))) && ukca_config.l_diurnal_isopems) && (!ukca_config.l_ukca_ibvoc))) {
      throw std::runtime_error("ukca_emiss_ctl: lines 804-830 not ported (not run in the BOMEX reference)");
    }
  } }
  if (ukca_config.l_ukca_inferno) {
    throw std::runtime_error("ukca_emiss_ctl: lines 849-925 not ported (not run in the BOMEX reference)");
  }
  if (glomap_config.l_ukca_primss) {
    if ((glomap_config.i_mode_setup == i_solinsol_6mode)) {
      this_cp_cl = cp_su;
    } else {
      this_cp_cl = cp_cl;
    }
    for (int _i35 = 1; _i35 <= nmodes; ++_i35)
      for (int _i34 = 1; _i34 <= model_levels; ++_i34)
        for (int _i33 = 1; _i33 <= rows; ++_i33)
          for (int _i32 = 1; _i32 <= row_length; ++_i32)
            aer_emmas(_i32, _i33, _i34, _i35) = 0.0;
    for (int _i39 = 1; _i39 <= nmodes; ++_i39)
      for (int _i38 = 1; _i38 <= model_levels; ++_i38)
        for (int _i37 = 1; _i37 <= rows; ++_i37)
          for (int _i36 = 1; _i36 <= row_length; ++_i36)
            aer_emnum(_i36, _i37, _i38, _i39) = 0.0;
    ukca_prim_ss(row_length, rows, model_levels, verbose, glomap_config.i_primss_method, ptr(land_fraction), ptr(seaice_frac), ptr(u_scalar_10m), ptr(tstar), ptr(aer_emmas), ptr(aer_emnum));
    mm_da = ((avogadro * boltzmann) / rgas);
    for (int _i43 = 1; _i43 <= nmodes; ++_i43)
      for (int _i42 = 1; _i42 <= model_levels; ++_i42)
        for (int _i41 = 1; _i41 <= rows; ++_i41)
          for (int _i40 = 1; _i40 <= row_length; ++_i40)
            aer_emmas(_i40, _i41, _i42, _i43) = ((aer_emmas(_i40, _i41, _i42, _i43) * mm(cp_cl)) / mm_da);
    for (int _i44 = 1; _i44 <= nmodes; ++_i44)
      lmode_emiss(_i44) = component((_i44 - (1) + (component.lb(1))), this_cp_cl);
    emiss_levs = 1;
    ukca_emiss_mode_map(row_length, rows, model_levels, ptr(aer_emmas), ptr(aer_emnum), emiss_levs, this_cp_cl, ptr(lmode_emiss), iseasalt_first);
  }
  if (((glomap_config.l_ukca_prim_moc && glomap_config.l_ukca_primbcoc) && glomap_config.l_ukca_primss)) {
    for (int _i46 = 1; _i46 <= rows; ++_i46)
      for (int _i45 = 1; _i45 <= row_length; ++_i45)
        chla(_i45, _i46) = (chloro_sea(_i45, _i46) * 1e6);
    ukca_prim_moc(row_length, rows, model_levels, ptr(aer_emmas), ptr(aer_emnum), ptr(chla), ptr(u_scalar_10m), ptr(mass_pmoc));
    for (int _i50 = 1; _i50 <= nmodes; ++_i50)
      for (int _i49 = 1; _i49 <= model_levels; ++_i49)
        for (int _i48 = 1; _i48 <= rows; ++_i48)
          for (int _i47 = 1; _i47 <= row_length; ++_i47)
            aer_emmas(_i47, _i48, _i49, _i50) = 0.0;
    for (int _i54 = 1; _i54 <= nmodes; ++_i54)
      for (int _i53 = 1; _i53 <= model_levels; ++_i53)
        for (int _i52 = 1; _i52 <= rows; ++_i52)
          for (int _i51 = 1; _i51 <= row_length; ++_i51)
            aer_emnum(_i51, _i52, _i53, _i54) = 0.0;
    ukca_emiss_update_mode(row_length, rows, model_levels, std::string("PMOC      "), l_3dsource, mass_pmoc.view(), ptr(aer_emmas), ptr(aer_emnum), ptr(lmode_emiss), emiss_levs, icp);
    ukca_emiss_mode_map(row_length, rows, model_levels, ptr(aer_emmas), ptr(aer_emnum), emiss_levs, icp, ptr(lmode_emiss), ipmoc_first);
  } else if ((glomap_config.l_ukca_prim_moc && ((!glomap_config.l_ukca_primss)))) {
    throw std::runtime_error("ukca_emiss_ctl: lines 996-998 not ported (not run in the BOMEX reference)");
  }
  if (glomap_config.l_ukca_primdu) {
    for (int _i58 = 1; _i58 <= nmodes; ++_i58)
      for (int _i57 = 1; _i57 <= model_levels; ++_i57)
        for (int _i56 = 1; _i56 <= rows; ++_i56)
          for (int _i55 = 1; _i55 <= row_length; ++_i55)
            aer_emmas(_i55, _i56, _i57, _i58) = 0.0;
    for (int _i62 = 1; _i62 <= nmodes; ++_i62)
      for (int _i61 = 1; _i61 <= model_levels; ++_i61)
        for (int _i60 = 1; _i60 <= rows; ++_i60)
          for (int _i59 = 1; _i59 <= row_length; ++_i59)
            aer_emnum(_i59, _i60, _i61, _i62) = 0.0;
    ukca_prim_du(row_length, rows, model_levels, ndiv, verbose, ptr(dust_flux), ptr(aer_emnum), ptr(aer_emmas));
    for (int _i63 = 1; _i63 <= nmodes; ++_i63)
      lmode_emiss(_i63) = component((_i63 - (1) + (component.lb(1))), cp_du);
    emiss_levs = 1;
    ukca_emiss_mode_map(row_length, rows, model_levels, ptr(aer_emmas), ptr(aer_emnum), emiss_levs, cp_du, ptr(lmode_emiss), idust_first);
  }
  if (((glomap_config.l_ukca_fine_no3_prod) || ((glomap_config.l_ukca_coarse_no3_prod) && ((!glomap_config.l_no3_prod_in_aero_step))))) {
    throw std::runtime_error("ukca_emiss_ctl: lines 1027-1035 not ported (not run in the BOMEX reference)");
  }
  if ((glomap_config.l_ukca_fine_no3_prod && ((!glomap_config.l_no3_prod_in_aero_step)))) {
    throw std::runtime_error("ukca_emiss_ctl: lines 1040-1071 not ported (not run in the BOMEX reference)");
  }
  if ((glomap_config.l_ukca_coarse_no3_prod && ((!glomap_config.l_no3_prod_in_aero_step)))) {
    throw std::runtime_error("ukca_emiss_ctl: lines 1077-1117 not ported (not run in the BOMEX reference)");
  }
  if (air_density.allocated()) air_density = decltype(air_density)();
  if (air_burden.allocated()) air_burden = decltype(air_burden)();
  if (aer_emmas_nh4.allocated()) aer_emmas_nh4 = decltype(aer_emmas_nh4)();
  if (aer_emnum_nh4.allocated()) aer_emnum_nh4 = decltype(aer_emnum_nh4)();
  if (aer_emmas_dust.allocated()) aer_emmas_dust = decltype(aer_emmas_dust)();
  if (aer_emmas_nacl.allocated()) aer_emmas_nacl = decltype(aer_emmas_nacl)();
  { const int _e64 = num_em_flds;
  for (l = 1; l <= _e64; ++l) {
    if ((([&]() { for (int _i65 = 1; _i65 <= 11; ++_i65) if ((fstreq(std::string(aero_ems_species(_i65)), std::string(emissions(l).tracer_name)))) return true; return false; }() && ((!(fstreq(std::string(fsubstr(emissions(l).var_name, 1, 7)), std::string("inferno")))))) && ukca_config.l_ukca_mode)) {
      for (int _i69 = 1; _i69 <= nmodes; ++_i69)
        for (int _i68 = 1; _i68 <= model_levels; ++_i68)
          for (int _i67 = 1; _i67 <= rows; ++_i67)
            for (int _i66 = 1; _i66 <= row_length; ++_i66)
              aer_emmas(_i66, _i67, _i68, _i69) = 0.0;
      for (int _i73 = 1; _i73 <= nmodes; ++_i73)
        for (int _i72 = 1; _i72 <= model_levels; ++_i72)
          for (int _i71 = 1; _i71 <= rows; ++_i71)
            for (int _i70 = 1; _i70 <= row_length; ++_i70)
              aer_emnum(_i70, _i71, _i72, _i73) = 0.0;
      ukca_emiss_update_mode(row_length, rows, model_levels, std::string(emissions(l).tracer_name), emissions(l).three_dim, V3<double>{&emissions(l).values(emissions(l).values.lb(1), emissions(l).values.lb(2), emissions(l).values.lb(3)), 1, (emissions(l).values.ub(1)) - (emissions(l).values.lb(1)) + 1, 1, (emissions(l).values.ub(2)) - (emissions(l).values.lb(2)) + 1, 1, (emissions(l).values.ub(3)) - (emissions(l).values.lb(3)) + 1}, ptr(aer_emmas), ptr(aer_emnum), ptr(lmode_emiss), emiss_levs, icp);
      ukca_emiss_mode_map(row_length, rows, model_levels, ptr(aer_emmas), ptr(aer_emnum), emiss_levs, icp, ptr(lmode_emiss), l);
    }
  } }
  if (ukca_config.l_ukca_scale_ppe) {
    throw std::runtime_error("ukca_emiss_ctl: lines 1157-1168 not ported (not run in the BOMEX reference)");
  }
  ukca_add_emiss(row_length, rows, model_levels, bl_levels, n_tracers, iyear, imonth, iday, ihour, timestep, ptr(longitude), ptr(r_theta_levels), ptr(r_rho_levels), ptr(rel_humid_frac), ptr(plumeria_height), ptr(p_theta_levels), ptr(t_theta_levels), ptr(theta), ptr(q), ptr(qcl), ptr(qcf), ptr(exner_rho_levels), ptr(rho_r2), ptr(kent), ptr(kent_dsc), ptr(rhokh_rdz), ptr(dtrdz), ptr(we_lim), ptr(t_frac), ptr(zrzi), ptr(we_lim_dsc), ptr(t_frac_dsc), ptr(zrzi_dsc), ptr(ml_depth), ptr(zhsc), ptr(z_half), ptr(surf_area), ptr(mass), ptr(tracers), len_stashwork50, ptr(stashwork50));
  if (((glomap_config.l_ukca_fine_no3_prod) || ((glomap_config.l_ukca_coarse_no3_prod) && ((!glomap_config.l_no3_prod_in_aero_step))))) {
    throw std::runtime_error("ukca_emiss_ctl: lines 1212-1215 not ported (not run in the BOMEX reference)");
  }
  if (ukca_config.l_enable_diag_um) {
    throw std::runtime_error("ukca_emiss_ctl: lines 1225-1264 not ported (not run in the BOMEX reference)");
  }
  if (ukca_config.l_ukca_persist_off) {
    { const int _e74 = 1; const int _s75 = (-1);
    for (k = num_em_flds; _s75 > 0 ? k <= _e74 : k >= _e74; k += _s75) {
      if ((emissions(k).diags.p != nullptr)) emissions(k).diags = decltype(emissions(k).diags)();
      if ((emissions(k).vert_scaling_3d.p != nullptr)) emissions(k).vert_scaling_3d = decltype(emissions(k).vert_scaling_3d)();
      if ((emissions(k).values.p != nullptr)) emissions(k).values = decltype(emissions(k).values)();
    } }
    if ((num_cdf_em_flds > 0)) {
      { const int _e76 = 1; const int _s77 = (-1);
      for (k = num_cdf_em_flds; _s77 > 0 ? k <= _e76 : k >= _e76; k += _s77) {
        if ((ncdf_emissions(k).diags.p != nullptr)) ncdf_emissions(k).diags = decltype(ncdf_emissions(k).diags)();
        if ((ncdf_emissions(k).vert_scaling_3d.p != nullptr)) ncdf_emissions(k).vert_scaling_3d = decltype(ncdf_emissions(k).vert_scaling_3d)();
        if ((ncdf_emissions(k).values.p != nullptr)) ncdf_emissions(k).values = decltype(ncdf_emissions(k).values)();
      } }
    }
  }
  return;
}

}  // namespace lfric::physics::uk
