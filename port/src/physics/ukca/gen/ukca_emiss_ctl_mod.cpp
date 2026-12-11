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
#include "physics/ukca/modules/ukca_emiss_mode_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/ukca/modules/ukca_mode_verbose_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/gen/ukca_emiss_mod.hpp"
#include "physics/ukca/gen/ukca_emiss_factors.hpp"
#include "physics/ukca/gen/ukca_prim_du_mod.hpp"
#include "physics/ukca/gen/ukca_add_emiss_mod.hpp"

namespace lfric::physics::uk {

// ukca_emiss_ctl (ukca_emiss_ctl_mod.f90 lines 53-1305)
void ukca_emiss_ctl(int row_length, int rows, int bl_levels, int model_levels, int n_tracers, int ndiv, double* latitude_p, double* longitude_p, double* sin_latitude_p, double* cos_latitude_p, double* tan_latitude_p, int iyear, int imonth, int iday, int ihour, double timestep, lg l_first, int land_points, int* land_index_p, int* conv_cloud_base_p, int* conv_cloud_top_p, double delta_lambda, double delta_phi, double* r_theta_levels_p, double* surf_area_p, double* cos_zenith_angle_p, double* int_zenith_angle_p, double* land_fraction_p, int* tropopause_level_p, double* r_rho_levels_p, double* t_theta_levels_p, double* p_theta_levels_p, double* p_layer_boundaries_p, double* rel_humid_frac_clr_p, double* mass_p, lg* ls_mask_p, double* rel_humid_frac_p, double* plumeria_height_p, double* theta_p, double* q_p, double* qcl_p, double* qcf_p, double* exner_rho_levels_p, double* rho_r2_p, int* kent_p, int* kent_dsc_p, double* rhokh_rdz_p, double* dtrdz_p, double* we_lim_p, double* t_frac_p, double* zrzi_p, double* we_lim_dsc_p, double* t_frac_dsc_p, double* zrzi_dsc_p, double* ml_depth_p, double* zhsc_p, double* z_half_p, double* ch4_wetl_emiss_p, double* seaice_frac_p, double* area_p, double* dust_flux_p, V2<double> u_scalar_10m_v, double* tstar_p, double* dms_sea_conc_p, double* chloro_sea_p, double* dust_div1_p, double* dust_div2_p, double* dust_div3_p, double* dust_div4_p, double* dust_div5_p, double* dust_div6_p, double* tracers_p, double* ext_cg_flash_p, double* ext_ic_flash_p, int len_stashwork38, double* stashwork38_p, int len_stashwork50, double* stashwork50_p) {
  using ukca_emiss_mod::num_em_flds;
  using ukca_emiss_mod::num_cdf_em_flds;
  using ukca_emiss_mod::emissions;
  using ukca_emiss_mod::ich4_wetl;
  using ukca_emiss_mod::idust_first;
  using ukca_emiss_mode_mod::aero_ems_species;
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::cp_du;
  const auto& verbose = ukca_mode_verbose_mod::glob_verbose;
  using ukca_constants::m_c;
  using ukca_constants::m_ch4;
  using ukca_config_specification_mod::ukca_config;
  using ukca_config_specification_mod::glomap_config;
  using ukca_config_specification_mod::i_light_param_off;
  using ukca_config_specification_mod::glomap_variables;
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
      throw std::runtime_error("ukca_emiss_ctl: lines 379-388 not ported (not run in the BOMEX reference)");
    }
    if (ukca_config.l_ukca_chem) {
      throw std::runtime_error("ukca_emiss_ctl: lines 399-433 not ported (not run in the BOMEX reference)");
    }
    { const int _e2 = num_em_flds;
    for (l = 1; l <= _e2; ++l) {
      if ((!(emissions(l).vert_scaling_3d.p != nullptr))) {
        emissions(l).vert_scaling_3d = palloc(A3<double>(1, row_length, 1, rows, 1, model_levels));
        vertical_emiss_factors(row_length, rows, model_levels, emissions(l).lowest_lev, emissions(l).highest_lev, std::string(emissions(l).vert_fact), std::string(emissions(l).var_name), ptr(vert_fact_3d));
        for (int _i5 = emissions(l).vert_scaling_3d.lb(3); _i5 <= emissions(l).vert_scaling_3d.ub(3); ++_i5)
          for (int _i4 = emissions(l).vert_scaling_3d.lb(2); _i4 <= emissions(l).vert_scaling_3d.ub(2); ++_i4)
            for (int _i3 = emissions(l).vert_scaling_3d.lb(1); _i3 <= emissions(l).vert_scaling_3d.ub(1); ++_i3)
              emissions(l).vert_scaling_3d(_i3, _i4, _i5) = vert_fact_3d((_i3 - (emissions(l).vert_scaling_3d.lb(1)) + (1)), (_i4 - (emissions(l).vert_scaling_3d.lb(2)) + (1)), (_i5 - (emissions(l).vert_scaling_3d.lb(3)) + (1)));
      }
    } }
  } else {
    if (ukca_config.l_ukca_persist_off) {
      ukca_emiss_spatial_vars_init(row_length, rows, model_levels);
      if ((num_cdf_em_flds > 0)) {
        throw std::runtime_error("ukca_emiss_ctl: lines 466-475 not ported (not run in the BOMEX reference)");
      }
      { const int _e6 = num_em_flds;
      for (l = 1; l <= _e6; ++l) {
        if ((!(emissions(l).vert_scaling_3d.p != nullptr))) {
          emissions(l).vert_scaling_3d = palloc(A3<double>(1, row_length, 1, rows, 1, model_levels));
          vertical_emiss_factors(row_length, rows, model_levels, emissions(l).lowest_lev, emissions(l).highest_lev, std::string(emissions(l).vert_fact), std::string(emissions(l).var_name), ptr(vert_fact_3d));
          for (int _i9 = emissions(l).vert_scaling_3d.lb(3); _i9 <= emissions(l).vert_scaling_3d.ub(3); ++_i9)
            for (int _i8 = emissions(l).vert_scaling_3d.lb(2); _i8 <= emissions(l).vert_scaling_3d.ub(2); ++_i8)
              for (int _i7 = emissions(l).vert_scaling_3d.lb(1); _i7 <= emissions(l).vert_scaling_3d.ub(1); ++_i7)
                emissions(l).vert_scaling_3d(_i7, _i8, _i9) = vert_fact_3d((_i7 - (emissions(l).vert_scaling_3d.lb(1)) + (1)), (_i8 - (emissions(l).vert_scaling_3d.lb(2)) + (1)), (_i9 - (emissions(l).vert_scaling_3d.lb(3)) + (1)));
        }
      } }
    } else {
      throw std::runtime_error("ukca_emiss_ctl: lines 498-509 not ported (not run in the BOMEX reference)");
    }
  }
  if ((num_cdf_em_flds > 0)) {
    throw std::runtime_error("ukca_emiss_ctl: lines 530-541 not ported (not run in the BOMEX reference)");
  }
  if ((ukca_config.i_ukca_light_param != i_light_param_off)) {
    throw std::runtime_error("ukca_emiss_ctl: lines 553-608 not ported (not run in the BOMEX reference)");
  }
  for (int _i11 = 1; _i11 <= rows; ++_i11)
    for (int _i10 = 1; _i10 <= row_length; ++_i10)
      if (((ch4_wetl_emiss(_i10, _i11) < 0.0))) ch4_wetl_emiss(_i10, _i11) = 0.0;
  if ((ukca_config.l_ukca_qch4inter && ((!ukca_config.l_ukca_prescribech4)))) {
    for (int _i13 = emissions(ich4_wetl).values.lb(2); _i13 <= emissions(ich4_wetl).values.ub(2); ++_i13)
      for (int _i12 = emissions(ich4_wetl).values.lb(1); _i12 <= emissions(ich4_wetl).values.ub(1); ++_i12)
        emissions(ich4_wetl).values(_i12, _i13, 1) = ((((ch4_wetl_emiss((_i12 - (emissions(ich4_wetl).values.lb(1)) + (1)), (_i13 - (emissions(ich4_wetl).values.lb(2)) + (1))) * land_fraction((_i12 - (emissions(ich4_wetl).values.lb(1)) + (1)), (_i13 - (emissions(ich4_wetl).values.lb(2)) + (1)))) * 1.0e-09) * m_ch4) / m_c);
  }
  if (ukca_config.l_ukca_ibvoc) {
    throw std::runtime_error("ukca_emiss_ctl: lines 633-668 not ported (not run in the BOMEX reference)");
  }
  if (ukca_config.l_ukca_inferno) {
    throw std::runtime_error("ukca_emiss_ctl: lines 677-763 not ported (not run in the BOMEX reference)");
  }
  if (ukca_config.l_seawater_dms) {
    throw std::runtime_error("ukca_emiss_ctl: lines 769-783 not ported (not run in the BOMEX reference)");
  }
  { const int _e14 = num_em_flds;
  for (l = 1; l <= _e14; ++l) {
    if (((((fstreq(std::string(emissions(l).tracer_name), std::string("C5H8      "))) && (fstreq(std::string(emissions(l).hourly_fact), std::string("diurnal_isopems")))) && ukca_config.l_diurnal_isopems) && (!ukca_config.l_ukca_ibvoc))) {
      throw std::runtime_error("ukca_emiss_ctl: lines 804-830 not ported (not run in the BOMEX reference)");
    }
  } }
  if (ukca_config.l_ukca_inferno) {
    throw std::runtime_error("ukca_emiss_ctl: lines 849-925 not ported (not run in the BOMEX reference)");
  }
  if (glomap_config.l_ukca_primss) {
    throw std::runtime_error("ukca_emiss_ctl: lines 935-956 not ported (not run in the BOMEX reference)");
  }
  if (((glomap_config.l_ukca_prim_moc && glomap_config.l_ukca_primbcoc) && glomap_config.l_ukca_primss)) {
    throw std::runtime_error("ukca_emiss_ctl: lines 975-992 not ported (not run in the BOMEX reference)");
  } else if ((glomap_config.l_ukca_prim_moc && ((!glomap_config.l_ukca_primss)))) {
    throw std::runtime_error("ukca_emiss_ctl: lines 996-998 not ported (not run in the BOMEX reference)");
  }
  if (glomap_config.l_ukca_primdu) {
    for (int _i18 = 1; _i18 <= nmodes; ++_i18)
      for (int _i17 = 1; _i17 <= model_levels; ++_i17)
        for (int _i16 = 1; _i16 <= rows; ++_i16)
          for (int _i15 = 1; _i15 <= row_length; ++_i15)
            aer_emmas(_i15, _i16, _i17, _i18) = 0.0;
    for (int _i22 = 1; _i22 <= nmodes; ++_i22)
      for (int _i21 = 1; _i21 <= model_levels; ++_i21)
        for (int _i20 = 1; _i20 <= rows; ++_i20)
          for (int _i19 = 1; _i19 <= row_length; ++_i19)
            aer_emnum(_i19, _i20, _i21, _i22) = 0.0;
    ukca_prim_du(row_length, rows, model_levels, ndiv, verbose, ptr(dust_flux), ptr(aer_emnum), ptr(aer_emmas));
    for (int _i23 = 1; _i23 <= nmodes; ++_i23)
      lmode_emiss(_i23) = component((_i23 - (1) + (component.lb(1))), cp_du);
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
  { const int _e24 = num_em_flds;
  for (l = 1; l <= _e24; ++l) {
    if ((([&]() { for (int _i25 = 1; _i25 <= 11; ++_i25) if ((fstreq(std::string(aero_ems_species(_i25)), std::string(emissions(l).tracer_name)))) return true; return false; }() && ((!(fstreq(std::string(fsubstr(emissions(l).var_name, 1, 7)), std::string("inferno")))))) && ukca_config.l_ukca_mode)) {
      throw std::runtime_error("ukca_emiss_ctl: lines 1136-1147 not ported (not run in the BOMEX reference)");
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
    { const int _e26 = 1; const int _s27 = (-1);
    for (k = num_em_flds; _s27 > 0 ? k <= _e26 : k >= _e26; k += _s27) {
      if ((emissions(k).diags.p != nullptr)) emissions(k).diags = decltype(emissions(k).diags)();
      if ((emissions(k).vert_scaling_3d.p != nullptr)) emissions(k).vert_scaling_3d = decltype(emissions(k).vert_scaling_3d)();
      if ((emissions(k).values.p != nullptr)) emissions(k).values = decltype(emissions(k).values)();
    } }
    if ((num_cdf_em_flds > 0)) {
      throw std::runtime_error("ukca_emiss_ctl: lines 1287-1297 not ported (not run in the BOMEX reference)");
    }
  }
  return;
}

}  // namespace lfric::physics::uk
