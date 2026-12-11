// ukca_main1-ukca_main1 (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_main1-ukca_main1.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_constants_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_environment_req_mod.hpp"
#include "physics/ukca/modules/ukca_environment_fields_mod.hpp"
#include "physics/um/modules/cderived_mod.hpp"
#include "physics/ukca/modules/atm_step_local.hpp"
#include "physics/ukca/modules/ukca_d1_defs.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_tropopause.hpp"
#include "physics/ukca/modules/ukca_mode_verbose_mod.hpp"
#include "physics/ukca/modules/ukca_config_defs_mod.hpp"
#include "physics/ukca/modules/asad_chem_flux_diags.hpp"
#include "physics/ukca/modules/ukca_mode_diags_mod.hpp"
#include "physics/um/modules/umprintmgr.hpp"
#include "physics/ukca/modules/ukca_tracers_mod.hpp"
#include "physics/ukca/modules/yomhook.hpp"
#include "physics/ukca/modules/ukca_time_mod.hpp"
#include "physics/ukca/gen/ukca_time_mod.hpp"
#include "physics/ukca/gen/ukca_environment_check_mod.hpp"
#include "physics/ukca/gen/ukca_mode_tracer_maps_mod.hpp"
#include "physics/ukca/gen/ukca_emiss_ctl_mod.hpp"
#include "physics/ukca/gen/ukca_mode_diags_mod.hpp"
#include "physics/ukca/gen/ukca_aero_ctl.hpp"
#include "physics/ukca/gen/asad_chem_flux_diags.hpp"
#include "physics/ukca/gen/ukca_environment_mod.hpp"
#include "physics/ukca/gen/ukca_diurnal_oxidant.hpp"

namespace lfric::physics::uk {

// ukca_main1 (ukca_main1-ukca_main1.f90 lines 65-3027)
void ukca_main1(int* error_code_ptr, int timestep_number, int* current_time_p, V1<env_field_ptrs_type> environ_ptrs_v, V3<double> r_theta_levels_v, V3<double> r_rho_levels_v, diagnostics_type& diagnostics, V4<double> all_tracers_v, ntp_type* all_ntp_p, int* previous_time_p, A1<double>* eta_theta_levels_p, std::string* error_message_p, std::string* error_routine_p) {
  using ukca_config_constants_mod::boltzmann;
  using ukca_config_specification_mod::ukca_config;
  using ukca_config_specification_mod::glomap_config;
  using ukca_config_specification_mod::i_ukca_activation_arg;
  using ukca_config_specification_mod::l_ukca_config_available;
  using ukca_config_specification_mod::i_age_reset_by_height;
  using ukca_environment_req_mod::l_environ_req_available;
  using ukca_environment_fields_mod::land_points;
  using ukca_environment_fields_mod::land_index;
  using ukca_environment_fields_mod::conv_cloud_base;
  using ukca_environment_fields_mod::conv_cloud_top;
  using ukca_environment_fields_mod::kent;
  using ukca_environment_fields_mod::kent_dsc;
  using ukca_environment_fields_mod::land_sea_mask;
  using ukca_environment_fields_mod::dust_flux;
  using ukca_environment_fields_mod::theta;
  using ukca_environment_fields_mod::soil_moisture_layer1;
  using ukca_environment_fields_mod::q;
  using ukca_environment_fields_mod::qcf;
  using ukca_environment_fields_mod::tstar;
  using ukca_environment_fields_mod::zbl;
  using ukca_environment_fields_mod::rough_length;
  using ukca_environment_fields_mod::seaice_frac;
  using ukca_environment_fields_mod::chloro_sea;
  using ukca_environment_fields_mod::dms_sea_conc;
  using ukca_environment_fields_mod::frac_types;
  using ukca_environment_fields_mod::laift_lp;
  using ukca_environment_fields_mod::canhtft_lp;
  using ukca_environment_fields_mod::tstar_tile;
  using ukca_environment_fields_mod::z0tile_lp;
  using ukca_environment_fields_mod::rho_r2;
  using ukca_environment_fields_mod::qcl;
  using ukca_environment_fields_mod::exner_rho_levels;
  using ukca_environment_fields_mod::cloud_frac;
  using ukca_environment_fields_mod::cloud_liq_frac;
  using ukca_environment_fields_mod::fland;
  using ukca_environment_fields_mod::exner_theta_levels;
  using ukca_environment_fields_mod::p_rho_levels;
  using ukca_environment_fields_mod::p_theta_levels;
  using ukca_environment_fields_mod::pstar;
  using ukca_environment_fields_mod::rhokh_rdz;
  using ukca_environment_fields_mod::dtrdz;
  using ukca_environment_fields_mod::we_lim;
  using ukca_environment_fields_mod::t_frac;
  using ukca_environment_fields_mod::zrzi;
  using ukca_environment_fields_mod::we_lim_dsc;
  using ukca_environment_fields_mod::t_frac_dsc;
  using ukca_environment_fields_mod::zrzi_dsc;
  using ukca_environment_fields_mod::zhsc;
  using ukca_environment_fields_mod::u_scalar_10m;
  using ukca_environment_fields_mod::surf_hf;
  using ukca_environment_fields_mod::stcon;
  using ukca_environment_fields_mod::u_s;
  using ukca_environment_fields_mod::ls_rain3d;
  using ukca_environment_fields_mod::ls_snow3d;
  using ukca_environment_fields_mod::rim_cry;
  using ukca_environment_fields_mod::rim_agg;
  using ukca_environment_fields_mod::autoconv;
  using ukca_environment_fields_mod::accretion;
  using ukca_environment_fields_mod::conv_rain3d;
  using ukca_environment_fields_mod::conv_snow3d;
  using ukca_environment_fields_mod::ch4_wetl_emiss;
  using ukca_environment_fields_mod::latitude;
  using ukca_environment_fields_mod::longitude;
  using ukca_environment_fields_mod::sin_latitude;
  using ukca_environment_fields_mod::cos_latitude;
  using ukca_environment_fields_mod::tan_latitude;
  using ukca_environment_fields_mod::dust_div1;
  using ukca_environment_fields_mod::dust_div2;
  using ukca_environment_fields_mod::dust_div3;
  using ukca_environment_fields_mod::dust_div4;
  using ukca_environment_fields_mod::dust_div5;
  using ukca_environment_fields_mod::dust_div6;
  using ukca_environment_fields_mod::grid_surf_area;
  using ukca_environment_fields_mod::grid_area_fullht;
  using ukca_environment_fields_mod::grid_volume;
  using ukca_environment_fields_mod::photol_rates;
  using ukca_environment_fields_mod::ext_cg_flash;
  using ukca_environment_fields_mod::ext_ic_flash;
  using ukca_environment_fields_mod::grid_airmass;
  using ukca_environment_fields_mod::rel_humid_frac;
  using ukca_environment_fields_mod::rel_humid_frac_clr;
  using cderived_mod::delta_lambda;
  using cderived_mod::delta_phi;
  using atm_step_local::stashwork34;
  using atm_step_local::stashwork38;
  using atm_step_local::stashwork50;
  using ukca_d1_defs::l_ukca_stratflux;
  using ukca_d1_defs::n_strat_fluxdiags;
  using ukca_d1_defs::l_ukca_mode_diags;
  using ukca_d1_defs::n_mode_diags;
  const auto& gg = planet_constants_mod::g;
  using planet_constants_mod::planet_radius;
  using asad_mod::interval;
  using asad_mod::advt;
  using asad_mod::jpdd;
  using asad_mod::jpdw;
  using asad_mod::jppj;
  using ukca_tropopause::p_tropopause;
  using ukca_tropopause::theta_trop;
  using ukca_tropopause::pv_trop;
  using ukca_tropopause::tropopause_level;
  using ukca_tropopause::l_stratosphere;
  using ukca_mode_verbose_mod::glob_verbose;
  using ukca_config_defs_mod::n_chem_tracers;
  using ukca_config_defs_mod::n_aero_tracers;
  using ukca_config_defs_mod::n_mode_tracers;
  using asad_chem_flux_diags::l_asad_use_chem_diags;
  using asad_chem_flux_diags::l_asad_use_mass_diagnostic;
  using asad_chem_flux_diags::l_asad_use_output_tracer;
  using ukca_mode_diags_mod::l_ukca_cmip6_diags;
  using ukca_mode_diags_mod::l_ukca_pm_diags;
  using umprintmgr::printstatus;
  using umprintmgr::prstatus_oper;
  using ukca_tracers_mod::all_tracers_names;
  using yomhook::lhook;
  using ukca_time_mod::i_year;
  using ukca_time_mod::i_month;
  using ukca_time_mod::i_day;
  using ukca_time_mod::i_hour;
  using ukca_time_mod::i_minute;
  using ukca_time_mod::i_day_number;
  V1<int> current_time{current_time_p, 1};
  V1<env_field_ptrs_type> environ_ptrs = rebase(environ_ptrs_v, 1);
  V3<double> r_theta_levels = rebase(r_theta_levels_v, 1, 1, 0);
  V3<double> r_rho_levels = rebase(r_rho_levels_v, 1, 1, 1);
  V4<double> all_tracers = rebase(all_tracers_v, 1, 1, 1, 1);
  V1<ntp_type> all_ntp{all_ntp_p, 1};
  V1<int> previous_time{previous_time_p, 1};
  A1<double>& eta_theta_levels = cm_opt(eta_theta_levels_p);
  const int im_index = 1;
  const double min_so4_val = 1.0e-25;
  const lg unlump_species = true;
  const lg lump_species = false;
  const double rh_min = 0.0;
  const double rh_max = 1.0;
  const double nat_limit_ht = 1000.0;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_MAIN1";
  [[maybe_unused]] int row_length = uninit_value<int>();
  [[maybe_unused]] int rows = uninit_value<int>();
  [[maybe_unused]] int model_levels = uninit_value<int>();
  [[maybe_unused]] int theta_field_size = uninit_value<int>();
  [[maybe_unused]] int tot_n_pnts = uninit_value<int>();
  [[maybe_unused]] int n_pnts = uninit_value<int>();
  [[maybe_unused]] int section = uninit_value<int>();
  [[maybe_unused]] int item = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int n = uninit_value<int>();
  [[maybe_unused]] int kk = uninit_value<int>();
  [[maybe_unused]] int icnt = uninit_value<int>();
  static int icode = 0;
  [[maybe_unused]] int n_fld_present = uninit_value<int>();
  [[maybe_unused]] int n_fld_missing = uninit_value<int>();
  [[maybe_unused]] static int wetox_in_aer = uninit_value<int>();
  [[maybe_unused]] static int uph2so4inaer = uninit_value<int>();
  [[maybe_unused]] static int k_be_top = uninit_value<int>();
  [[maybe_unused]] int nmax_diags_inc_nitr = uninit_value<int>();
  [[maybe_unused]] int n_nitrate_diags = uninit_value<int>();
  [[maybe_unused]] int n_sup_dust_diags = uninit_value<int>();
  [[maybe_unused]] int item1_nitrate = uninit_value<int>();
  [[maybe_unused]] int n_mplastic_diags = uninit_value<int>();
  [[maybe_unused]] int nmax_diags_inc_nt_du = uninit_value<int>();
  [[maybe_unused]] double r_minute = uninit_value<double>();
  [[maybe_unused]] double secondssincemidnight = uninit_value<double>();
  [[maybe_unused]] double ssmn_incr = uninit_value<double>();
  [[maybe_unused]] static double sindec_sav = uninit_value<double>();
  [[maybe_unused]] static double secondssincemidnight_sav = uninit_value<double>();
  [[maybe_unused]] static double eq_time_sav = uninit_value<double>();
  [[maybe_unused]] lg l_classic_aerosols = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] int stride_seg = uninit_value<int>();
  [[maybe_unused]] int nseg = uninit_value<int>();
  [[maybe_unused]] A1<int> nbox_s(1, (ukca_config.row_length * ukca_config.rows));
  [[maybe_unused]] A1<int> ncol_s(1, (ukca_config.row_length * ukca_config.rows));
  [[maybe_unused]] int seg_rem = uninit_value<int>();
  [[maybe_unused]] A1<int> lbase(1, (ukca_config.row_length * ukca_config.rows));
  [[maybe_unused]] int nbox_max = uninit_value<int>();
  [[maybe_unused]] int ik = uninit_value<int>();
  [[maybe_unused]] int lb = uninit_value<int>();
  [[maybe_unused]] A2<int> tile_index;
  [[maybe_unused]] A1<int> tile_pts;
  [[maybe_unused]] A3<double> ls_ppn3d;
  [[maybe_unused]] A3<double> conv_ppn3d;
  [[maybe_unused]] A3<double> delso2_wet_h2o2;
  [[maybe_unused]] A3<double> delso2_wet_o3;
  [[maybe_unused]] A3<double> delh2so4_chem;
  [[maybe_unused]] A3<double> delso2_drydep;
  [[maybe_unused]] A3<double> delso2_wetdep;
  [[maybe_unused]] A3<double> env_ozone3d;
  [[maybe_unused]] A2<double> v_latitude;
  [[maybe_unused]] A2<double> cos_zenith_angle;
  [[maybe_unused]] static A2<double> int_zenith_angle;
  [[maybe_unused]] A4<double> trmol_post_atmstep;
  [[maybe_unused]] A4<double> mode_diags;
  [[maybe_unused]] A4<double> strat_fluxdiags;
  [[maybe_unused]] A3<double> totnodens;
  [[maybe_unused]] A3<double> water_vapour_mr_sat;
  [[maybe_unused]] A3<double> water_vapour_mr;
  [[maybe_unused]] A3<double> water_vapour_mr_clr;
  [[maybe_unused]] static A3<double> z_half;
  [[maybe_unused]] static A3<double> z_half_alllevs;
  [[maybe_unused]] A3<double> h_plus_3d_arr;
  [[maybe_unused]] A2<double> plumeria_height;
  [[maybe_unused]] A3<double> nat_psc(1, ukca_config.row_length, 1, ukca_config.rows, 1, ukca_config.model_levels);
  [[maybe_unused]] A3<double> trop_ch4_mol(1, ukca_config.row_length, 1, ukca_config.rows, 1, ukca_config.model_levels);
  [[maybe_unused]] A3<double> trop_o3_mol(1, ukca_config.row_length, 1, ukca_config.rows, 1, ukca_config.model_levels);
  [[maybe_unused]] A3<double> trop_oh_mol(1, ukca_config.row_length, 1, ukca_config.rows, 1, ukca_config.model_levels);
  [[maybe_unused]] A3<double> strat_ch4_mol(1, ukca_config.row_length, 1, ukca_config.rows, 1, ukca_config.model_levels);
  [[maybe_unused]] A3<double> strat_ch4loss(1, ukca_config.row_length, 1, ukca_config.rows, 1, ukca_config.model_levels);
  [[maybe_unused]] A3<double> atm_ch4_mol(1, ukca_config.row_length, 1, ukca_config.rows, 1, ukca_config.model_levels);
  [[maybe_unused]] A3<double> atm_co_mol(1, ukca_config.row_length, 1, ukca_config.rows, 1, ukca_config.model_levels);
  [[maybe_unused]] A3<double> atm_n2o_mol(1, ukca_config.row_length, 1, ukca_config.rows, 1, ukca_config.model_levels);
  [[maybe_unused]] A3<double> atm_cf2cl2_mol(1, ukca_config.row_length, 1, ukca_config.rows, 1, ukca_config.model_levels);
  [[maybe_unused]] A3<double> atm_cfcl3_mol(1, ukca_config.row_length, 1, ukca_config.rows, 1, ukca_config.model_levels);
  [[maybe_unused]] A3<double> atm_mebr_mol(1, ukca_config.row_length, 1, ukca_config.rows, 1, ukca_config.model_levels);
  [[maybe_unused]] A3<double> atm_h2_mol(1, ukca_config.row_length, 1, ukca_config.rows, 1, ukca_config.model_levels);
  [[maybe_unused]] A2<double> land_fraction(1, ukca_config.row_length, 1, ukca_config.rows);
  [[maybe_unused]] A3<double> t_theta_levels;
  [[maybe_unused]] A3<double> thick_bl_levels;
  [[maybe_unused]] A3<double> p_layer_boundaries;
  [[maybe_unused]] A3<double> so4_sa;
  [[maybe_unused]] A3<double> t_chem;
  [[maybe_unused]] A3<double> q_chem;
  [[maybe_unused]] double z_top_of_model = uninit_value<double>();
  [[maybe_unused]] double z_top_of_model_ext = uninit_value<double>();
  [[maybe_unused]] double tol = uninit_value<double>();
  [[maybe_unused]] A3<double> cdncflag(1, ukca_config.row_length, 1, ukca_config.rows, 1, ukca_config.model_levels);
  [[maybe_unused]] A3<double> n_activ_sum(1, ukca_config.row_length, 1, ukca_config.rows, 1, ukca_config.model_levels);
  [[maybe_unused]] A3<double> cdncwt(1, ukca_config.row_length, 1, ukca_config.rows, 1, ukca_config.model_levels);
  [[maybe_unused]] static int istore_h2so4 = uninit_value<int>();
  [[maybe_unused]] A3<double> zdryrt(1, ukca_config.row_length, 1, ukca_config.rows, 1, jpdd);
  [[maybe_unused]] A4<double> zwetrt(1, ukca_config.row_length, 1, ukca_config.rows, 1, ukca_config.model_levels, 1, jpdw);
  [[maybe_unused]] A3<double> shno3_3d(1, ukca_config.row_length, 1, ukca_config.rows, 1, ukca_config.model_levels);
  [[maybe_unused]] A2<int> nlev_with_ddep(1, ukca_config.row_length, 1, ukca_config.rows);
  [[maybe_unused]] static double lambda_aitken = uninit_value<double>();
  [[maybe_unused]] static double lambda_accum = uninit_value<double>();
  [[maybe_unused]] lg l_do_bound_check = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg do_chemistry = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg do_aerosol = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  static lg l_firstchem = true;
  [[maybe_unused]] int ierr = uninit_value<int>();
  [[maybe_unused]] int stashsize = uninit_value<int>();
  [[maybe_unused]] A4<double> fluxdiag_all_tracers;
  static lg l_first_call = true;
  [[maybe_unused]] lg l_store_value = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_using_rh = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_using_rh_clr = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_using_svp = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] static A3<lg> have_nat3d;
  [[maybe_unused]] lg level_above_ht = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] double h_atmos = uninit_value<double>();
  std::string emiss_input;
  [[maybe_unused]] double factor = uninit_value<double>();
  static int errcode = 0;
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  [[maybe_unused]] int full_chunk_x = uninit_value<int>();
  [[maybe_unused]] int full_chunk_y = uninit_value<int>();
  [[maybe_unused]] int full_chunk_z = uninit_value<int>();
  (*error_code_ptr) = 0;
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  row_length = ukca_config.row_length;
  rows = ukca_config.rows;
  model_levels = ukca_config.model_levels;
  theta_field_size = (row_length * rows);
  tot_n_pnts = (theta_field_size * model_levels);
  if (ukca_config.l_ukca_asad_full) {
    throw std::runtime_error("ukca_main1: lines 590-611 not ported (not run in the BOMEX reference)");
  } else if (ukca_config.l_ukca_asad_columns) {
    n_pnts = ukca_config.ukca_chem_seg_size;
  } else {
    n_pnts = theta_field_size;
  }
  if (l_first_call) {
    if ((!l_ukca_config_available)) {
      throw std::runtime_error("ukca_main1: lines 621-626 not ported (not run in the BOMEX reference)");
    }
    if ((!l_environ_req_available)) {
      throw std::runtime_error("ukca_main1: lines 629-634 not ported (not run in the BOMEX reference)");
    }
  }
  set_time(ptr(current_time));
  if ((ukca_config.l_ukca_chem || ukca_config.l_ukca_mode)) {
    if ((previous_time_p != nullptr)) {
      set_previous_time(previous_time_p);
    } else {
      throw std::runtime_error("ukca_main1: lines 646-648 not ported (not run in the BOMEX reference)");
    }
  }
  if (((((*error_code_ptr) == 0)) && ((((0 != 0)) || ((r_theta_levels.ub(3) != ukca_config.model_levels)))))) {
    throw std::runtime_error("ukca_main1: lines 657-660 not ported (not run in the BOMEX reference)");
  }
  if (((((*error_code_ptr) == 0)) && ((((r_rho_levels.lb(3) != 1)) || ((r_rho_levels.ub(3) != ukca_config.model_levels)))))) {
    throw std::runtime_error("ukca_main1: lines 666-669 not ported (not run in the BOMEX reference)");
  }
  if (((((*error_code_ptr) == 0)) && ((((((r_theta_levels.lb(1) != 1)) || ((r_theta_levels.ub(1) != ukca_config.row_length))) || ((r_theta_levels.lb(2) != 1))) || ((r_theta_levels.ub(2) != ukca_config.rows)))))) {
    throw std::runtime_error("ukca_main1: lines 677-681 not ported (not run in the BOMEX reference)");
  }
  if (((((*error_code_ptr) == 0)) && ((((((r_rho_levels.lb(1) != 1)) || ((r_rho_levels.ub(1) != ukca_config.row_length))) || ((r_rho_levels.lb(2) != 1))) || ((r_rho_levels.ub(2) != ukca_config.rows)))))) {
    throw std::runtime_error("ukca_main1: lines 689-693 not ported (not run in the BOMEX reference)");
  }
  l_do_bound_check = false;
  if (((((*error_code_ptr) == 0)) && ((ukca_config.l_ukca_het_psc && ((ukca_config.l_ukca_sa_clim || ukca_config.l_ukca_limit_nat)))))) {
    throw std::runtime_error("ukca_main1: lines 705-712 not ported (not run in the BOMEX reference)");
  }
  if (((((*error_code_ptr) == 0)) && ((ukca_config.i_ageair_reset_method == i_age_reset_by_height)))) {
    throw std::runtime_error("ukca_main1: lines 717-724 not ported (not run in the BOMEX reference)");
  }
  if (((((*error_code_ptr) == 0)) && l_do_bound_check)) {
    throw std::runtime_error("ukca_main1: lines 728-734 not ported (not run in the BOMEX reference)");
  }
  if (((((*error_code_ptr) == 0)) && ((ukca_config.l_ukca_chem || ukca_config.l_ukca_mode)))) {
    check_environment(n_fld_present, n_fld_missing);
    if ((n_fld_missing > 0)) {
      throw std::runtime_error("ukca_main1: lines 743-746 not ported (not run in the BOMEX reference)");
    }
  }
  if (((*error_code_ptr) != 0)) {
    throw std::runtime_error("ukca_main1: lines 752-754 not ported (not run in the BOMEX reference)");
  }
  if ((!ukca_config.l_enable_diag_um)) {
    l_ukca_stratflux = false;
    l_ukca_mode_diags = false;
    l_ukca_cmip6_diags = false;
    l_ukca_pm_diags = false;
    n_strat_fluxdiags = 0;
    n_mode_diags = 0;
    if ((!stashwork34.allocated())) stashwork34 = A1<double>(1, 0);
    if ((!stashwork38.allocated())) stashwork38 = A1<double>(1, 0);
    if ((!stashwork50.allocated())) stashwork50 = A1<double>(1, 0);
  }
  z_top_of_model = (r_theta_levels(1, 1, model_levels) - planet_radius);
  r_minute = static_cast<double>(i_minute);
  glob_verbose = 0;
  if ((printstatus > prstatus_oper)) glob_verbose = 2;
  if (l_first_call) {
    if ((printstatus >= prstatus_oper)) {
      throw std::runtime_error("ukca_main1: lines 784-789 not ported (not run in the BOMEX reference)");
    }
    if (ukca_config.l_ukca_chem) {
      throw std::runtime_error("ukca_main1: lines 794-903 not ported (not run in the BOMEX reference)");
    }
  }
  if (l_asad_use_chem_diags) {
    throw std::runtime_error("ukca_main1: lines 910-910 not ported (not run in the BOMEX reference)");
  }
  if (ukca_config.l_ukca_chem) {
    do_chemistry = (((timestep_number % interval) == 0));
    do_aerosol = ((do_chemistry && ukca_config.l_ukca_mode));
  } else {
    do_chemistry = false;
    do_aerosol = (((((timestep_number % interval) == 0)) && ukca_config.l_ukca_mode));
  }
  if (((ukca_config.l_ukca_chem && ukca_config.l_ukca_persist_off) && ((!l_first_call)))) {
    throw std::runtime_error("ukca_main1: lines 926-926 not ported (not run in the BOMEX reference)");
  }
  if ((ukca_config.l_ukca_mode && l_first_call)) ukca_aero_tracer_init();
  if ((ukca_config.l_ukca_chem || ukca_config.l_ukca_mode)) {
    t_theta_levels = A3<double>(1, row_length, 1, rows, 1, model_levels);
    thick_bl_levels = A3<double>(1, row_length, 1, rows, 1, ukca_config.bl_levels);
    p_layer_boundaries = A3<double>(1, row_length, 1, rows, 0, model_levels);
    totnodens = A3<double>(1, row_length, 1, rows, 1, model_levels);
    ls_ppn3d = A3<double>(1, row_length, 1, rows, 1, model_levels);
    conv_ppn3d = A3<double>(1, row_length, 1, rows, 1, model_levels);
    tile_index = A2<int>(1, land_points, 1, ukca_config.ntype);
    tile_pts = A1<int>(1, ukca_config.ntype);
    plumeria_height = A2<double>(1, row_length, 1, rows);
    so4_sa = A3<double>(1, row_length, 1, rows, 1, model_levels);
    delso2_wet_h2o2 = A3<double>(1, row_length, 1, rows, 1, model_levels);
    delso2_wet_o3 = A3<double>(1, row_length, 1, rows, 1, model_levels);
    delh2so4_chem = A3<double>(1, row_length, 1, rows, 1, model_levels);
    delso2_drydep = A3<double>(1, row_length, 1, rows, 1, model_levels);
    delso2_wetdep = A3<double>(1, row_length, 1, rows, 1, model_levels);
    for (int _i3 = delso2_wet_h2o2.lb(3); _i3 <= delso2_wet_h2o2.ub(3); ++_i3)
      for (int _i2 = delso2_wet_h2o2.lb(2); _i2 <= delso2_wet_h2o2.ub(2); ++_i2)
        for (int _i1 = delso2_wet_h2o2.lb(1); _i1 <= delso2_wet_h2o2.ub(1); ++_i1)
          delso2_wet_h2o2(_i1, _i2, _i3) = 0.0;
    for (int _i6 = delso2_wet_o3.lb(3); _i6 <= delso2_wet_o3.ub(3); ++_i6)
      for (int _i5 = delso2_wet_o3.lb(2); _i5 <= delso2_wet_o3.ub(2); ++_i5)
        for (int _i4 = delso2_wet_o3.lb(1); _i4 <= delso2_wet_o3.ub(1); ++_i4)
          delso2_wet_o3(_i4, _i5, _i6) = 0.0;
    for (int _i9 = delh2so4_chem.lb(3); _i9 <= delh2so4_chem.ub(3); ++_i9)
      for (int _i8 = delh2so4_chem.lb(2); _i8 <= delh2so4_chem.ub(2); ++_i8)
        for (int _i7 = delh2so4_chem.lb(1); _i7 <= delh2so4_chem.ub(1); ++_i7)
          delh2so4_chem(_i7, _i8, _i9) = 0.0;
    for (int _i12 = delso2_drydep.lb(3); _i12 <= delso2_drydep.ub(3); ++_i12)
      for (int _i11 = delso2_drydep.lb(2); _i11 <= delso2_drydep.ub(2); ++_i11)
        for (int _i10 = delso2_drydep.lb(1); _i10 <= delso2_drydep.ub(1); ++_i10)
          delso2_drydep(_i10, _i11, _i12) = 0.0;
    for (int _i15 = delso2_wetdep.lb(3); _i15 <= delso2_wetdep.ub(3); ++_i15)
      for (int _i14 = delso2_wetdep.lb(2); _i14 <= delso2_wetdep.ub(2); ++_i14)
        for (int _i13 = delso2_wetdep.lb(1); _i13 <= delso2_wetdep.ub(1); ++_i13)
          delso2_wetdep(_i13, _i14, _i15) = 0.0;
    if ((!strat_fluxdiags.allocated())) {
      if ((!l_ukca_stratflux)) n_strat_fluxdiags = 0;
      if ((n_strat_fluxdiags > 0)) {
        throw std::runtime_error("ukca_main1: lines 968-970 not ported (not run in the BOMEX reference)");
      }
    }
    if ((!mode_diags.allocated())) {
      if ((!ukca_config.l_ukca_mode)) n_mode_diags = 0;
      mode_diags = A4<double>(1, row_length, 1, rows, 1, model_levels, 1, n_mode_diags);
      for (int _i19 = mode_diags.lb(4); _i19 <= mode_diags.ub(4); ++_i19)
        for (int _i18 = mode_diags.lb(3); _i18 <= mode_diags.ub(3); ++_i18)
          for (int _i17 = mode_diags.lb(2); _i17 <= mode_diags.ub(2); ++_i17)
            for (int _i16 = mode_diags.lb(1); _i16 <= mode_diags.ub(1); ++_i16)
              mode_diags(_i16, _i17, _i18, _i19) = 0.0;
    }
    if ((!ukca_config.l_ukca_emissions_off)) {
      if ((!land_index.allocated())) land_index = A1<int>(1, 0);
      if ((!latitude.allocated())) {
        throw std::runtime_error("ukca_main1: lines 986-987 not ported (not run in the BOMEX reference)");
      }
      if ((!longitude.allocated())) {
        throw std::runtime_error("ukca_main1: lines 990-991 not ported (not run in the BOMEX reference)");
      }
      if ((!sin_latitude.allocated())) {
        throw std::runtime_error("ukca_main1: lines 994-995 not ported (not run in the BOMEX reference)");
      }
      if ((!cos_latitude.allocated())) {
        throw std::runtime_error("ukca_main1: lines 998-999 not ported (not run in the BOMEX reference)");
      }
      if ((!tan_latitude.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1002-1003 not ported (not run in the BOMEX reference)");
      }
      if ((!zbl.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1006-1007 not ported (not run in the BOMEX reference)");
      }
      if ((!ch4_wetl_emiss.allocated())) {
        ch4_wetl_emiss = A2<double>(1, row_length, 1, rows);
        for (int _i21 = ch4_wetl_emiss.lb(2); _i21 <= ch4_wetl_emiss.ub(2); ++_i21)
          for (int _i20 = ch4_wetl_emiss.lb(1); _i20 <= ch4_wetl_emiss.ub(1); ++_i20)
            ch4_wetl_emiss(_i20, _i21) = 0.0;
      }
      if ((!seaice_frac.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1014-1015 not ported (not run in the BOMEX reference)");
      }
      if ((!u_scalar_10m.allocated())) {
        u_scalar_10m = A2<double>(1, row_length, 1, rows);
        for (int _i23 = u_scalar_10m.lb(2); _i23 <= u_scalar_10m.ub(2); ++_i23)
          for (int _i22 = u_scalar_10m.lb(1); _i22 <= u_scalar_10m.ub(1); ++_i22)
            u_scalar_10m(_i22, _i23) = 0.0;
      }
      if ((!tstar.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1022-1023 not ported (not run in the BOMEX reference)");
      }
      if ((!dms_sea_conc.allocated())) {
        dms_sea_conc = A2<double>(1, row_length, 1, rows);
        for (int _i25 = dms_sea_conc.lb(2); _i25 <= dms_sea_conc.ub(2); ++_i25)
          for (int _i24 = dms_sea_conc.lb(1); _i24 <= dms_sea_conc.ub(1); ++_i24)
            dms_sea_conc(_i24, _i25) = 0.0;
      }
      if ((!chloro_sea.allocated())) {
        chloro_sea = A2<double>(1, row_length, 1, rows);
        for (int _i27 = chloro_sea.lb(2); _i27 <= chloro_sea.ub(2); ++_i27)
          for (int _i26 = chloro_sea.lb(1); _i26 <= chloro_sea.ub(1); ++_i26)
            chloro_sea(_i26, _i27) = 0.0;
      }
      if ((!dust_flux.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1034-1035 not ported (not run in the BOMEX reference)");
      }
      if ((!kent.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1038-1039 not ported (not run in the BOMEX reference)");
      }
      if ((!kent_dsc.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1042-1043 not ported (not run in the BOMEX reference)");
      }
      if ((!zhsc.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1046-1047 not ported (not run in the BOMEX reference)");
      }
      if ((!rhokh_rdz.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1050-1051 not ported (not run in the BOMEX reference)");
      }
      if ((!dtrdz.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1054-1055 not ported (not run in the BOMEX reference)");
      }
      if ((!we_lim.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1058-1059 not ported (not run in the BOMEX reference)");
      }
      if ((!t_frac.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1062-1063 not ported (not run in the BOMEX reference)");
      }
      if ((!zrzi.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1066-1067 not ported (not run in the BOMEX reference)");
      }
      if ((!we_lim_dsc.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1070-1071 not ported (not run in the BOMEX reference)");
      }
      if ((!t_frac_dsc.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1074-1075 not ported (not run in the BOMEX reference)");
      }
      if ((!zrzi_dsc.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1078-1079 not ported (not run in the BOMEX reference)");
      }
      if ((!exner_rho_levels.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1082-1083 not ported (not run in the BOMEX reference)");
      }
      if ((!rho_r2.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1086-1087 not ported (not run in the BOMEX reference)");
      }
      if ((!grid_surf_area.allocated())) {
        grid_surf_area = A2<double>(1, row_length, 1, rows);
        for (int _i29 = grid_surf_area.lb(2); _i29 <= grid_surf_area.ub(2); ++_i29)
          for (int _i28 = grid_surf_area.lb(1); _i28 <= grid_surf_area.ub(1); ++_i28)
            grid_surf_area(_i28, _i29) = 0.0;
      }
      if ((!conv_cloud_base.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1094-1095 not ported (not run in the BOMEX reference)");
      }
      if ((!conv_cloud_top.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1098-1099 not ported (not run in the BOMEX reference)");
      }
      if ((!ext_cg_flash.allocated())) {
        ext_cg_flash = A2<double>(1, row_length, 1, rows);
        for (int _i31 = ext_cg_flash.lb(2); _i31 <= ext_cg_flash.ub(2); ++_i31)
          for (int _i30 = ext_cg_flash.lb(1); _i30 <= ext_cg_flash.ub(1); ++_i30)
            ext_cg_flash(_i30, _i31) = 0.0;
      }
      if ((!ext_ic_flash.allocated())) {
        ext_ic_flash = A2<double>(1, row_length, 1, rows);
        for (int _i33 = ext_ic_flash.lb(2); _i33 <= ext_ic_flash.ub(2); ++_i33)
          for (int _i32 = ext_ic_flash.lb(1); _i32 <= ext_ic_flash.ub(1); ++_i32)
            ext_ic_flash(_i32, _i33) = 0.0;
      }
      if ((!dust_div1.allocated())) {
        dust_div1 = A3<double>(1, row_length, 1, rows, 1, model_levels);
        for (int _i36 = dust_div1.lb(3); _i36 <= dust_div1.ub(3); ++_i36)
          for (int _i35 = dust_div1.lb(2); _i35 <= dust_div1.ub(2); ++_i35)
            for (int _i34 = dust_div1.lb(1); _i34 <= dust_div1.ub(1); ++_i34)
              dust_div1(_i34, _i35, _i36) = 0.0;
      }
      if ((!dust_div2.allocated())) {
        dust_div2 = A3<double>(1, row_length, 1, rows, 1, model_levels);
        for (int _i39 = dust_div2.lb(3); _i39 <= dust_div2.ub(3); ++_i39)
          for (int _i38 = dust_div2.lb(2); _i38 <= dust_div2.ub(2); ++_i38)
            for (int _i37 = dust_div2.lb(1); _i37 <= dust_div2.ub(1); ++_i37)
              dust_div2(_i37, _i38, _i39) = 0.0;
      }
      if ((!dust_div3.allocated())) {
        dust_div3 = A3<double>(1, row_length, 1, rows, 1, model_levels);
        for (int _i42 = dust_div3.lb(3); _i42 <= dust_div3.ub(3); ++_i42)
          for (int _i41 = dust_div3.lb(2); _i41 <= dust_div3.ub(2); ++_i41)
            for (int _i40 = dust_div3.lb(1); _i40 <= dust_div3.ub(1); ++_i40)
              dust_div3(_i40, _i41, _i42) = 0.0;
      }
      if ((!dust_div4.allocated())) {
        dust_div4 = A3<double>(1, row_length, 1, rows, 1, model_levels);
        for (int _i45 = dust_div4.lb(3); _i45 <= dust_div4.ub(3); ++_i45)
          for (int _i44 = dust_div4.lb(2); _i44 <= dust_div4.ub(2); ++_i44)
            for (int _i43 = dust_div4.lb(1); _i43 <= dust_div4.ub(1); ++_i43)
              dust_div4(_i43, _i44, _i45) = 0.0;
      }
      if ((!dust_div5.allocated())) {
        dust_div5 = A3<double>(1, row_length, 1, rows, 1, model_levels);
        for (int _i48 = dust_div5.lb(3); _i48 <= dust_div5.ub(3); ++_i48)
          for (int _i47 = dust_div5.lb(2); _i47 <= dust_div5.ub(2); ++_i47)
            for (int _i46 = dust_div5.lb(1); _i46 <= dust_div5.ub(1); ++_i46)
              dust_div5(_i46, _i47, _i48) = 0.0;
      }
      if ((!dust_div6.allocated())) {
        dust_div6 = A3<double>(1, row_length, 1, rows, 1, model_levels);
        for (int _i51 = dust_div6.lb(3); _i51 <= dust_div6.ub(3); ++_i51)
          for (int _i50 = dust_div6.lb(2); _i50 <= dust_div6.ub(2); ++_i50)
            for (int _i49 = dust_div6.lb(1); _i49 <= dust_div6.ub(1); ++_i49)
              dust_div6(_i49, _i50, _i51) = 0.0;
      }
      if ((!grid_area_fullht.allocated())) {
        grid_area_fullht = A3<double>(1, row_length, 1, rows, 1, model_levels);
        for (int _i54 = grid_area_fullht.lb(3); _i54 <= grid_area_fullht.ub(3); ++_i54)
          for (int _i53 = grid_area_fullht.lb(2); _i53 <= grid_area_fullht.ub(2); ++_i53)
            for (int _i52 = grid_area_fullht.lb(1); _i52 <= grid_area_fullht.ub(1); ++_i52)
              grid_area_fullht(_i52, _i53, _i54) = 0.0;
      }
    }
    if ((do_chemistry || do_aerosol)) {
      if ((!land_index.allocated())) land_index = A1<int>(1, 0);
      if ((!latitude.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1144-1145 not ported (not run in the BOMEX reference)");
      }
      if ((!longitude.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1148-1149 not ported (not run in the BOMEX reference)");
      }
      if ((!sin_latitude.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1152-1153 not ported (not run in the BOMEX reference)");
      }
      if ((!tan_latitude.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1156-1157 not ported (not run in the BOMEX reference)");
      }
      if ((!frac_types.allocated())) {
        frac_types = A2<double>(1, land_points, 1, ukca_config.ntype);
        for (int _i56 = frac_types.lb(2); _i56 <= frac_types.ub(2); ++_i56)
          for (int _i55 = frac_types.lb(1); _i55 <= frac_types.ub(1); ++_i55)
            frac_types(_i55, _i56) = 0.0;
      }
      if ((!zbl.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1164-1165 not ported (not run in the BOMEX reference)");
      }
      if ((!tstar.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1168-1169 not ported (not run in the BOMEX reference)");
      }
      if ((!rough_length.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1172-1173 not ported (not run in the BOMEX reference)");
      }
      if ((!u_s.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1176-1177 not ported (not run in the BOMEX reference)");
      }
      if ((!surf_hf.allocated())) {
        surf_hf = A2<double>(1, row_length, 1, rows);
        for (int _i58 = surf_hf.lb(2); _i58 <= surf_hf.ub(2); ++_i58)
          for (int _i57 = surf_hf.lb(1); _i57 <= surf_hf.ub(1); ++_i57)
            surf_hf(_i57, _i58) = 0.0;
      }
      if ((!seaice_frac.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1184-1185 not ported (not run in the BOMEX reference)");
      }
      if ((!stcon.allocated())) {
        stcon = A3<double>(1, row_length, 1, rows, 1, ukca_config.npft);
        for (int _i61 = stcon.lb(3); _i61 <= stcon.ub(3); ++_i61)
          for (int _i60 = stcon.lb(2); _i60 <= stcon.ub(2); ++_i60)
            for (int _i59 = stcon.lb(1); _i59 <= stcon.ub(1); ++_i59)
              stcon(_i59, _i60, _i61) = 0.0;
      }
      if ((!soil_moisture_layer1.allocated())) {
        soil_moisture_layer1 = A1<double>(1, land_points);
        for (int _i62 = soil_moisture_layer1.lb(1); _i62 <= soil_moisture_layer1.ub(1); ++_i62)
          soil_moisture_layer1(_i62) = 0.0;
      }
      if ((!laift_lp.allocated())) {
        laift_lp = A2<double>(1, land_points, 1, ukca_config.npft);
        for (int _i64 = laift_lp.lb(2); _i64 <= laift_lp.ub(2); ++_i64)
          for (int _i63 = laift_lp.lb(1); _i63 <= laift_lp.ub(1); ++_i63)
            laift_lp(_i63, _i64) = 0.0;
      }
      if ((!canhtft_lp.allocated())) {
        canhtft_lp = A2<double>(1, land_points, 1, ukca_config.npft);
        for (int _i66 = canhtft_lp.lb(2); _i66 <= canhtft_lp.ub(2); ++_i66)
          for (int _i65 = canhtft_lp.lb(1); _i65 <= canhtft_lp.ub(1); ++_i65)
            canhtft_lp(_i65, _i66) = 0.0;
      }
      if ((!z0tile_lp.allocated())) {
        z0tile_lp = A2<double>(1, land_points, 1, ukca_config.ntype);
        for (int _i68 = z0tile_lp.lb(2); _i68 <= z0tile_lp.ub(2); ++_i68)
          for (int _i67 = z0tile_lp.lb(1); _i67 <= z0tile_lp.ub(1); ++_i67)
            z0tile_lp(_i67, _i68) = 0.0;
      }
      if ((!tstar_tile.allocated())) {
        tstar_tile = A2<double>(1, land_points, 1, ukca_config.ntype);
        for (int _i70 = tstar_tile.lb(2); _i70 <= tstar_tile.ub(2); ++_i70)
          for (int _i69 = tstar_tile.lb(1); _i69 <= tstar_tile.ub(1); ++_i69)
            tstar_tile(_i69, _i70) = 0.0;
      }
      if ((!photol_rates.allocated())) {
        photol_rates = A4<double>(1, row_length, 1, rows, 1, model_levels, 1, jppj);
        for (int _i74 = photol_rates.lb(4); _i74 <= photol_rates.ub(4); ++_i74)
          for (int _i73 = photol_rates.lb(3); _i73 <= photol_rates.ub(3); ++_i73)
            for (int _i72 = photol_rates.lb(2); _i72 <= photol_rates.ub(2); ++_i72)
              for (int _i71 = photol_rates.lb(1); _i71 <= photol_rates.ub(1); ++_i71)
                photol_rates(_i71, _i72, _i73, _i74) = 0.0;
      }
      if ((!grid_volume.allocated())) {
        grid_volume = A3<double>(1, row_length, 1, rows, 1, model_levels);
        for (int _i77 = grid_volume.lb(3); _i77 <= grid_volume.ub(3); ++_i77)
          for (int _i76 = grid_volume.lb(2); _i76 <= grid_volume.ub(2); ++_i76)
            for (int _i75 = grid_volume.lb(1); _i75 <= grid_volume.ub(1); ++_i75)
              grid_volume(_i75, _i76, _i77) = 0.0;
      }
    }
    if ((((((((!ukca_config.l_ukca_emissions_off)) || do_chemistry) || do_aerosol) || l_asad_use_mass_diagnostic)) && (!grid_airmass.allocated()))) {
      grid_airmass = A3<double>(1, row_length, 1, rows, 1, model_levels);
      for (int _i80 = grid_airmass.lb(3); _i80 <= grid_airmass.ub(3); ++_i80)
        for (int _i79 = grid_airmass.lb(2); _i79 <= grid_airmass.ub(2); ++_i79)
          for (int _i78 = grid_airmass.lb(1); _i78 <= grid_airmass.ub(1); ++_i78)
            grid_airmass(_i78, _i79, _i80) = 0.0;
    }
    if (do_aerosol) {
      if ((!zbl.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1232-1233 not ported (not run in the BOMEX reference)");
      }
      if ((!seaice_frac.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1236-1237 not ported (not run in the BOMEX reference)");
      }
      if ((!rough_length.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1240-1241 not ported (not run in the BOMEX reference)");
      }
      if ((!u_s.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1244-1245 not ported (not run in the BOMEX reference)");
      }
      if ((!ls_rain3d.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1248-1249 not ported (not run in the BOMEX reference)");
      }
      if ((!conv_rain3d.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1252-1253 not ported (not run in the BOMEX reference)");
      }
      if ((!ls_snow3d.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1256-1257 not ported (not run in the BOMEX reference)");
      }
      if ((!conv_snow3d.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1260-1261 not ported (not run in the BOMEX reference)");
      }
      if ((!autoconv.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1264-1265 not ported (not run in the BOMEX reference)");
      }
      if ((!accretion.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1268-1269 not ported (not run in the BOMEX reference)");
      }
      if ((!rim_agg.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1272-1273 not ported (not run in the BOMEX reference)");
      }
      if ((!rim_cry.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1276-1277 not ported (not run in the BOMEX reference)");
      }
    }
    for (int _i83 = 1; _i83 <= ukca_config.model_levels; ++_i83)
      for (int _i82 = 1; _i82 <= ukca_config.rows; ++_i82)
        for (int _i81 = 1; _i81 <= ukca_config.row_length; ++_i81)
          nat_psc(_i81, _i82, _i83) = 0.0;
    for (int _i86 = 1; _i86 <= ukca_config.model_levels; ++_i86)
      for (int _i85 = 1; _i85 <= ukca_config.rows; ++_i85)
        for (int _i84 = 1; _i84 <= ukca_config.row_length; ++_i84)
          trop_ch4_mol(_i84, _i85, _i86) = 0.0;
    for (int _i89 = 1; _i89 <= ukca_config.model_levels; ++_i89)
      for (int _i88 = 1; _i88 <= ukca_config.rows; ++_i88)
        for (int _i87 = 1; _i87 <= ukca_config.row_length; ++_i87)
          trop_o3_mol(_i87, _i88, _i89) = 0.0;
    for (int _i92 = 1; _i92 <= ukca_config.model_levels; ++_i92)
      for (int _i91 = 1; _i91 <= ukca_config.rows; ++_i91)
        for (int _i90 = 1; _i90 <= ukca_config.row_length; ++_i90)
          trop_oh_mol(_i90, _i91, _i92) = 0.0;
    for (int _i95 = 1; _i95 <= ukca_config.model_levels; ++_i95)
      for (int _i94 = 1; _i94 <= ukca_config.rows; ++_i94)
        for (int _i93 = 1; _i93 <= ukca_config.row_length; ++_i93)
          strat_ch4_mol(_i93, _i94, _i95) = 0.0;
    for (int _i98 = 1; _i98 <= ukca_config.model_levels; ++_i98)
      for (int _i97 = 1; _i97 <= ukca_config.rows; ++_i97)
        for (int _i96 = 1; _i96 <= ukca_config.row_length; ++_i96)
          strat_ch4loss(_i96, _i97, _i98) = 0.0;
    for (int _i101 = 1; _i101 <= ukca_config.model_levels; ++_i101)
      for (int _i100 = 1; _i100 <= ukca_config.rows; ++_i100)
        for (int _i99 = 1; _i99 <= ukca_config.row_length; ++_i99)
          atm_ch4_mol(_i99, _i100, _i101) = 0.0;
    for (int _i104 = 1; _i104 <= ukca_config.model_levels; ++_i104)
      for (int _i103 = 1; _i103 <= ukca_config.rows; ++_i103)
        for (int _i102 = 1; _i102 <= ukca_config.row_length; ++_i102)
          atm_co_mol(_i102, _i103, _i104) = 0.0;
    for (int _i107 = 1; _i107 <= ukca_config.model_levels; ++_i107)
      for (int _i106 = 1; _i106 <= ukca_config.rows; ++_i106)
        for (int _i105 = 1; _i105 <= ukca_config.row_length; ++_i105)
          atm_n2o_mol(_i105, _i106, _i107) = 0.0;
    for (int _i110 = 1; _i110 <= ukca_config.model_levels; ++_i110)
      for (int _i109 = 1; _i109 <= ukca_config.rows; ++_i109)
        for (int _i108 = 1; _i108 <= ukca_config.row_length; ++_i108)
          atm_cf2cl2_mol(_i108, _i109, _i110) = 0.0;
    for (int _i113 = 1; _i113 <= ukca_config.model_levels; ++_i113)
      for (int _i112 = 1; _i112 <= ukca_config.rows; ++_i112)
        for (int _i111 = 1; _i111 <= ukca_config.row_length; ++_i111)
          atm_cfcl3_mol(_i111, _i112, _i113) = 0.0;
    for (int _i116 = 1; _i116 <= ukca_config.model_levels; ++_i116)
      for (int _i115 = 1; _i115 <= ukca_config.rows; ++_i115)
        for (int _i114 = 1; _i114 <= ukca_config.row_length; ++_i114)
          atm_mebr_mol(_i114, _i115, _i116) = 0.0;
    for (int _i119 = 1; _i119 <= ukca_config.model_levels; ++_i119)
      for (int _i118 = 1; _i118 <= ukca_config.rows; ++_i118)
        for (int _i117 = 1; _i117 <= ukca_config.row_length; ++_i117)
          atm_h2_mol(_i117, _i118, _i119) = 0.0;
    if ((l_first_call || ukca_config.l_ukca_persist_off)) {
      if ((!p_tropopause.allocated())) p_tropopause = A2<double>(1, row_length, 1, rows);
      if ((!tropopause_level.allocated())) tropopause_level = A2<int>(1, row_length, 1, rows);
      if ((!theta_trop.allocated())) theta_trop = A2<double>(1, row_length, 1, rows);
      if ((!pv_trop.allocated())) pv_trop = A2<double>(1, row_length, 1, rows);
      if ((!l_stratosphere.allocated())) l_stratosphere = A3<lg>(1, row_length, 1, rows, 1, model_levels);
      if ((!z_half.allocated())) z_half = A3<double>(1, row_length, 1, rows, 1, ukca_config.bl_levels);
      if ((!z_half_alllevs.allocated())) z_half_alllevs = A3<double>(1, row_length, 1, rows, 1, model_levels);
      { const int _e120 = model_levels;
      for (k = 1; k <= _e120; ++k) {
        { const int _e121 = rows;
        for (j = 1; j <= _e121; ++j) {
          { const int _e122 = row_length;
          for (i = 1; i <= _e122; ++i) {
            z_half_alllevs(i, j, k) = (r_rho_levels(i, j, k) - r_theta_levels(i, j, 0));
          } }
        } }
      } }
      { const int _e123 = ukca_config.bl_levels;
      for (k = 1; k <= _e123; ++k) {
        for (int _i125 = z_half.lb(2); _i125 <= z_half.ub(2); ++_i125)
          for (int _i124 = z_half.lb(1); _i124 <= z_half.ub(1); ++_i124)
            z_half(_i124, _i125, k) = z_half_alllevs((_i124 - (z_half.lb(1)) + (z_half_alllevs.lb(1))), (_i125 - (z_half.lb(2)) + (z_half_alllevs.lb(2))), k);
      } }
      k_be_top = model_levels;
      if (ukca_config.l_ukca_offline_be) {
        throw std::runtime_error("ukca_main1: lines 1329-1340 not ported (not run in the BOMEX reference)");
      }
    }
    for (int _i128 = so4_sa.lb(3); _i128 <= so4_sa.ub(3); ++_i128)
      for (int _i127 = so4_sa.lb(2); _i127 <= so4_sa.ub(2); ++_i127)
        for (int _i126 = so4_sa.lb(1); _i126 <= so4_sa.ub(1); ++_i126)
          so4_sa(_i126, _i127, _i128) = 0.0;
    cmessage = " ";
    if ((do_chemistry && ukca_config.l_ukca_het_psc)) {
      throw std::runtime_error("ukca_main1: lines 1354-1404 not ported (not run in the BOMEX reference)");
    }
    { const int _e129 = model_levels;
    for (k = 1; k <= _e129; ++k) {
      { const int _e130 = rows;
      for (j = 1; j <= _e130; ++j) {
        { const int _e131 = row_length;
        for (i = 1; i <= _e131; ++i) {
          t_theta_levels(i, j, k) = (exner_theta_levels(i, j, k) * theta(i, j, k));
        } }
      } }
    } }
    { const int _e132 = rows;
    for (j = 1; j <= _e132; ++j) {
      { const int _e133 = row_length;
      for (i = 1; i <= _e133; ++i) {
        thick_bl_levels(i, j, 1) = (2.0 * ((r_theta_levels(i, j, 1) - r_theta_levels(i, j, 0))));
      } }
    } }
    { const int _e134 = ukca_config.bl_levels;
    for (k = 2; k <= _e134; ++k) {
      { const int _e135 = rows;
      for (j = 1; j <= _e135; ++j) {
        { const int _e136 = row_length;
        for (i = 1; i <= _e136; ++i) {
          thick_bl_levels(i, j, k) = (r_rho_levels(i, j, (k + 1)) - r_rho_levels(i, j, k));
        } }
      } }
    } }
    { const int _e137 = rows;
    for (j = 1; j <= _e137; ++j) {
      { const int _e138 = row_length;
      for (i = 1; i <= _e138; ++i) {
        p_layer_boundaries(i, j, 0) = pstar(i, j);
        p_layer_boundaries(i, j, model_levels) = p_theta_levels(i, j, model_levels);
      } }
    } }
    { const int _e139 = (model_levels - 1);
    for (k = 1; k <= _e139; ++k) {
      { const int _e140 = rows;
      for (j = 1; j <= _e140; ++j) {
        { const int _e141 = row_length;
        for (i = 1; i <= _e141; ++i) {
          p_layer_boundaries(i, j, k) = p_rho_levels(i, j, (k + 1));
        } }
      } }
    } }
    if ((ukca_config.l_ukca_mode && (!ukca_config.l_use_gridbox_mass))) {
      factor = 1.0;
      { const int _e142 = model_levels;
      for (k = 1; k <= _e142; ++k) {
        { const int _e143 = rows;
        for (j = 1; j <= _e143; ++j) {
          { const int _e144 = row_length;
          for (i = 1; i <= _e144; ++i) {
            grid_airmass(i, j, k) = ((((-(factor / ((3.0 * gg))))) * ((((p_layer_boundaries(i, j, k) - p_layer_boundaries(i, j, (k - 1)))) / ((r_theta_levels(i, j, k) - r_theta_levels(i, j, (k - 1))))))) * ((frpow(r_theta_levels(i, j, k), 3.0) - frpow(r_theta_levels(i, j, (k - 1)), 3.0))));
          } }
        } }
      } }
    }
    { const int _e145 = model_levels;
    for (k = 1; k <= _e145; ++k) {
      { const int _e146 = rows;
      for (j = 1; j <= _e146; ++j) {
        { const int _e147 = row_length;
        for (i = 1; i <= _e147; ++i) {
          totnodens(i, j, k) = (p_theta_levels(i, j, k) / ((boltzmann * t_theta_levels(i, j, k))));
        } }
      } }
    } }
    if (((((((!ukca_config.l_ukca_wetdep_off)) || ukca_config.l_ukca_strat) || ukca_config.l_ukca_stratcfc) || ukca_config.l_ukca_strattrop) || ukca_config.l_ukca_cristrat)) {
      for (int _i150 = ls_ppn3d.lb(3); _i150 <= ls_ppn3d.ub(3); ++_i150)
        for (int _i149 = ls_ppn3d.lb(2); _i149 <= ls_ppn3d.ub(2); ++_i149)
          for (int _i148 = ls_ppn3d.lb(1); _i148 <= ls_ppn3d.ub(1); ++_i148)
            ls_ppn3d(_i148, _i149, _i150) = (ls_rain3d((_i148 - (ls_ppn3d.lb(1)) + (ls_rain3d.lb(1))), (_i149 - (ls_ppn3d.lb(2)) + (ls_rain3d.lb(2))), (_i150 - (ls_ppn3d.lb(3)) + (ls_rain3d.lb(3)))) + ls_snow3d((_i148 - (ls_ppn3d.lb(1)) + (ls_snow3d.lb(1))), (_i149 - (ls_ppn3d.lb(2)) + (ls_snow3d.lb(2))), (_i150 - (ls_ppn3d.lb(3)) + (ls_snow3d.lb(3)))));
      for (int _i153 = ls_ppn3d.lb(3); _i153 <= ls_ppn3d.ub(3); ++_i153)
        for (int _i152 = ls_ppn3d.lb(2); _i152 <= ls_ppn3d.ub(2); ++_i152)
          for (int _i151 = ls_ppn3d.lb(1); _i151 <= ls_ppn3d.ub(1); ++_i151)
            ls_ppn3d(_i151, _i152, _i153) = fmax2(ls_ppn3d(_i151, _i152, _i153), 0.0);
      if (ukca_config.l_param_conv) {
        for (int _i156 = conv_ppn3d.lb(3); _i156 <= conv_ppn3d.ub(3); ++_i156)
          for (int _i155 = conv_ppn3d.lb(2); _i155 <= conv_ppn3d.ub(2); ++_i155)
            for (int _i154 = conv_ppn3d.lb(1); _i154 <= conv_ppn3d.ub(1); ++_i154)
              conv_ppn3d(_i154, _i155, _i156) = (conv_rain3d((_i154 - (conv_ppn3d.lb(1)) + (conv_rain3d.lb(1))), (_i155 - (conv_ppn3d.lb(2)) + (conv_rain3d.lb(2))), (_i156 - (conv_ppn3d.lb(3)) + (conv_rain3d.lb(3)))) + conv_snow3d((_i154 - (conv_ppn3d.lb(1)) + (conv_snow3d.lb(1))), (_i155 - (conv_ppn3d.lb(2)) + (conv_snow3d.lb(2))), (_i156 - (conv_ppn3d.lb(3)) + (conv_snow3d.lb(3)))));
        for (int _i159 = conv_ppn3d.lb(3); _i159 <= conv_ppn3d.ub(3); ++_i159)
          for (int _i158 = conv_ppn3d.lb(2); _i158 <= conv_ppn3d.ub(2); ++_i158)
            for (int _i157 = conv_ppn3d.lb(1); _i157 <= conv_ppn3d.ub(1); ++_i157)
              conv_ppn3d(_i157, _i158, _i159) = fmax2(conv_ppn3d(_i157, _i158, _i159), 0.0);
      } else {
        for (int _i162 = conv_ppn3d.lb(3); _i162 <= conv_ppn3d.ub(3); ++_i162)
          for (int _i161 = conv_ppn3d.lb(2); _i161 <= conv_ppn3d.ub(2); ++_i161)
            for (int _i160 = conv_ppn3d.lb(1); _i160 <= conv_ppn3d.ub(1); ++_i160)
              conv_ppn3d(_i160, _i161, _i162) = 0.0;
      }
    } else {
      for (int _i165 = ls_ppn3d.lb(3); _i165 <= ls_ppn3d.ub(3); ++_i165)
        for (int _i164 = ls_ppn3d.lb(2); _i164 <= ls_ppn3d.ub(2); ++_i164)
          for (int _i163 = ls_ppn3d.lb(1); _i163 <= ls_ppn3d.ub(1); ++_i163)
            ls_ppn3d(_i163, _i164, _i165) = 0.0;
      for (int _i168 = conv_ppn3d.lb(3); _i168 <= conv_ppn3d.ub(3); ++_i168)
        for (int _i167 = conv_ppn3d.lb(2); _i167 <= conv_ppn3d.ub(2); ++_i167)
          for (int _i166 = conv_ppn3d.lb(1); _i166 <= conv_ppn3d.ub(1); ++_i166)
            conv_ppn3d(_i166, _i167, _i168) = 0.0;
    }
    if ((!ukca_config.l_environ_rel_humid)) {
      throw std::runtime_error("ukca_main1: lines 1510-1590 not ported (not run in the BOMEX reference)");
    }
    if ((!fland.allocated())) {
      fland = A1<double>(1, land_points);
      for (int _i169 = fland.lb(1); _i169 <= fland.ub(1); ++_i169)
        fland(_i169) = 1.0;
    }
    for (int _i171 = 1; _i171 <= ukca_config.rows; ++_i171)
      for (int _i170 = 1; _i170 <= ukca_config.row_length; ++_i170)
        land_fraction(_i170, _i171) = 0.0;
    { const int _e172 = land_points;
    for (l = 1; l <= _e172; ++l) {
      j = ((((land_index(l) - 1)) / row_length) + 1);
      i = (land_index(l) - (((j - 1)) * row_length));
      land_fraction(i, j) = fland(l);
    } }
    if ((printstatus >= prstatus_oper)) {
      throw std::runtime_error("ukca_main1: lines 1619-1628 not ported (not run in the BOMEX reference)");
    }
    if ((l_first_call && (!ukca_config.l_ukca_emissions_off))) {
      emiss_input = "NetCDF file";
      if ((ukca_config.l_ukca_qch4inter && ((!ukca_config.l_ukca_prescribech4)))) {
        throw std::runtime_error("ukca_main1: lines 1638-1642 not ported (not run in the BOMEX reference)");
      } else if (((!ukca_config.l_ukca_prescribech4) && [&]() { for (int _i173 = advt.lb(1); _i173 <= advt.ub(1); ++_i173) if ((fstreq(std::string(advt(_i173)), std::string("CH4       ")))) return true; return false; }())) {
        throw std::runtime_error("ukca_main1: lines 1645-1648 not ported (not run in the BOMEX reference)");
      }
    }
  }
  if (ukca_config.l_ukca_chem) {
    throw std::runtime_error("ukca_main1: lines 1656-1668 not ported (not run in the BOMEX reference)");
  }
  if (ukca_config.l_ukca_ageair) {
    throw std::runtime_error("ukca_main1: lines 1678-1680 not ported (not run in the BOMEX reference)");
  }
  if (ukca_config.l_ukca_chem) {
    throw std::runtime_error("ukca_main1: lines 1691-1943 not ported (not run in the BOMEX reference)");
  }
  if ((ukca_config.l_ukca_chem || ukca_config.l_ukca_mode)) {
    if (ukca_config.l_ukca_emissions_off) {
      throw std::runtime_error("ukca_main1: lines 1954-1958 not ported (not run in the BOMEX reference)");
    } else {
      if ((!cos_zenith_angle.allocated())) cos_zenith_angle = A2<double>(1, row_length, 1, rows);
      if ((!int_zenith_angle.allocated())) int_zenith_angle = A2<double>(1, row_length, 1, rows);
      if ((!rel_humid_frac.allocated())) rel_humid_frac = A3<double>(1, row_length, 1, rows, 1, model_levels);
      if ((!rel_humid_frac_clr.allocated())) rel_humid_frac_clr = A3<double>(1, row_length, 1, rows, 1, model_levels);
      ukca_emiss_ctl(row_length, rows, ukca_config.bl_levels, model_levels, ((n_chem_tracers + n_aero_tracers) + n_mode_tracers), glomap_config.n_dust_emissions, ptr(latitude), ptr(longitude), ptr(sin_latitude), ptr(cos_latitude), ptr(tan_latitude), i_year, i_month, i_day, i_hour, ukca_config.timestep, l_first_call, land_points, ptr(land_index), ptr(conv_cloud_base), ptr(conv_cloud_top), delta_lambda, delta_phi, &r_theta_levels(1, 1, 0), ptr(grid_surf_area), ptr(cos_zenith_angle), ptr(int_zenith_angle), ptr(land_fraction), ptr(tropopause_level), &r_rho_levels(1, 1, 1), ptr(t_theta_levels), ptr(p_theta_levels), ptr(p_layer_boundaries), ptr(rel_humid_frac_clr), ptr(grid_airmass), ptr(land_sea_mask), ptr(rel_humid_frac), ptr(plumeria_height), ptr(theta), ptr(q), ptr(qcl), ptr(qcf), ptr(exner_rho_levels), ptr(rho_r2), ptr(kent), ptr(kent_dsc), ptr(rhokh_rdz), ptr(dtrdz), ptr(we_lim), ptr(t_frac), ptr(zrzi), ptr(we_lim_dsc), ptr(t_frac_dsc), ptr(zrzi_dsc), ptr(zbl), ptr(zhsc), ptr(z_half), ptr(ch4_wetl_emiss), ptr(seaice_frac), ptr(grid_area_fullht), ptr(dust_flux), u_scalar_10m.view(), ptr(tstar), ptr(dms_sea_conc), ptr(chloro_sea), ptr(dust_div1), ptr(dust_div2), ptr(dust_div3), ptr(dust_div4), ptr(dust_div5), ptr(dust_div6), &all_tracers(all_tracers.lb(1), all_tracers.lb(2), all_tracers.lb(3), 1), ptr(ext_cg_flash), ptr(ext_ic_flash), stashwork38.size(), ptr(stashwork38), stashwork50.size(), ptr(stashwork50));
      if (((*error_code_ptr) > 0)) {
        if (lhook) {
        }
        return;
      }
      if (cos_zenith_angle.allocated()) cos_zenith_angle = decltype(cos_zenith_angle)();
    }
  }
  if (ukca_config.l_ukca_chem) {
    throw std::runtime_error("ukca_main1: lines 2012-2506 not ported (not run in the BOMEX reference)");
  }
  if (do_aerosol) {
    if ((l_ukca_cmip6_diags || l_ukca_pm_diags)) ukca_mode_diags_alloc((theta_field_size * model_levels));
    stride_seg = (row_length * rows);
    nbox_max = (glomap_config.ukca_mode_seg_size * model_levels);
    if ((((glomap_config.ukca_mode_seg_size < 1)) || ((glomap_config.ukca_mode_seg_size > stride_seg)))) {
      throw std::runtime_error("ukca_main1: lines 2527-2531 not ported (not run in the BOMEX reference)");
    } else {
      nseg = (stride_seg / glomap_config.ukca_mode_seg_size);
      for (int _i174 = 1; _i174 <= nseg; ++_i174)
        nbox_s(_i174) = (glomap_config.ukca_mode_seg_size * model_levels);
      for (int _i175 = (nseg + 1); _i175 <= stride_seg; ++_i175)
        nbox_s(_i175) = 0;
      for (int _i176 = 1; _i176 <= nseg; ++_i176)
        ncol_s(_i176) = glomap_config.ukca_mode_seg_size;
      for (int _i177 = (nseg + 1); _i177 <= stride_seg; ++_i177)
        ncol_s(_i177) = 0;
      seg_rem = (stride_seg % glomap_config.ukca_mode_seg_size);
      if ((seg_rem > 0)) {
        throw std::runtime_error("ukca_main1: lines 2549-2559 not ported (not run in the BOMEX reference)");
      }
      lb = 1;
      { const int _e178 = nseg;
      for (ik = 1; ik <= _e178; ++ik) {
        lbase(ik) = lb;
        lb = (lb + ncol_s(ik));
      } }
    }
    if ((!ukca_config.l_ukca_chem)) {
      uph2so4inaer = 0;
      wetox_in_aer = 0;
    }
    if ((!rel_humid_frac.allocated())) rel_humid_frac = A3<double>(1, row_length, 1, rows, 1, model_levels);
    if ((!rel_humid_frac_clr.allocated())) rel_humid_frac_clr = A3<double>(1, row_length, 1, rows, 1, model_levels);
    if ((!cloud_liq_frac.allocated())) cloud_liq_frac = A3<double>(1, row_length, 1, rows, 1, model_levels);
    ukca_aero_ctl(i_month, i_day_number, i_hour, static_cast<int>((r_minute - (ukca_config.timestep / 60.0))), static_cast<double>(ukca_config.chem_timestep), row_length, rows, model_levels, (n_chem_tracers + n_aero_tracers), n_mode_tracers, ptr(p_theta_levels), ptr(t_theta_levels), ptr(q), ptr(rel_humid_frac), ptr(rel_humid_frac_clr), ptr(p_layer_boundaries), &all_tracers_names(1), &all_tracers(all_tracers.lb(1), all_tracers.lb(2), all_tracers.lb(3), 1), ptr(seaice_frac), ptr(rough_length), ptr(u_s), ptr(ls_rain3d), ptr(conv_rain3d), ptr(ls_snow3d), ptr(conv_snow3d), ptr(autoconv), ptr(accretion), ptr(rim_agg), ptr(rim_cry), ptr(land_fraction), nbox_max, ptr(delso2_wet_h2o2), ptr(delso2_wet_o3), ptr(delh2so4_chem), ptr(mode_diags), &cloud_frac(cloud_frac.lb(1), cloud_frac.lb(2), 1), ptr(cloud_liq_frac), ptr(qcl), ptr(z_half_alllevs), ptr(grid_airmass), ptr(zbl), uph2so4inaer, wetox_in_aer, ptr(all_ntp), nseg, ptr(nbox_s), ptr(ncol_s), ptr(lbase), stride_seg);
    if ((glomap_config.i_ukca_activation_scheme == i_ukca_activation_arg)) {
      throw std::runtime_error("ukca_main1: lines 2635-2670 not ported (not run in the BOMEX reference)");
    }
  }
  if ((l_asad_use_chem_diags && l_asad_use_output_tracer)) asad_output_tracer(row_length, rows, model_levels, n_chem_tracers, ptr(all_tracers), ierr);
  if ((ukca_config.l_enable_diag_um && ukca_config.l_ukca_mode)) {
    throw std::runtime_error("ukca_main1: lines 2712-2812 not ported (not run in the BOMEX reference)");
  }
  if ((ukca_config.l_enable_diag_um && ukca_config.l_ukca_chem)) {
    throw std::runtime_error("ukca_main1: lines 2820-2864 not ported (not run in the BOMEX reference)");
  }
  if (ukca_config.l_ukca_chem) {
    throw std::runtime_error("ukca_main1: lines 2876-2889 not ported (not run in the BOMEX reference)");
  }
  if (l_asad_use_chem_diags) {
    throw std::runtime_error("ukca_main1: lines 2900-2912 not ported (not run in the BOMEX reference)");
  }
  if ((ukca_config.l_enable_diag_um && ukca_config.l_ukca_chem)) {
    throw std::runtime_error("ukca_main1: lines 2922-2928 not ported (not run in the BOMEX reference)");
  }
  if ((ukca_config.l_enable_diag_um && ((ukca_config.l_ukca_chem || ukca_config.l_ukca_mode)))) {
    throw std::runtime_error("ukca_main1: lines 2937-2946 not ported (not run in the BOMEX reference)");
  }
  if (ukca_config.l_blankout_invalid_diags) {
    throw std::runtime_error("ukca_main1: lines 2955-2961 not ported (not run in the BOMEX reference)");
  }
  clear_environment_fields();
  if (have_nat3d.allocated()) have_nat3d = decltype(have_nat3d)();
  if (h_plus_3d_arr.allocated()) h_plus_3d_arr = decltype(h_plus_3d_arr)();
  if (ukca_config.l_ukca_persist_off) {
    dealloc_diurnal_oxidant();
    if (int_zenith_angle.allocated()) int_zenith_angle = decltype(int_zenith_angle)();
    if (z_half_alllevs.allocated()) z_half_alllevs = decltype(z_half_alllevs)();
    if (z_half.allocated()) z_half = decltype(z_half)();
    if (l_stratosphere.allocated()) l_stratosphere = decltype(l_stratosphere)();
    if (pv_trop.allocated()) pv_trop = decltype(pv_trop)();
    if (theta_trop.allocated()) theta_trop = decltype(theta_trop)();
    if (tropopause_level.allocated()) tropopause_level = decltype(tropopause_level)();
    if (p_tropopause.allocated()) p_tropopause = decltype(p_tropopause)();
  }
  if (totnodens.allocated()) totnodens = decltype(totnodens)();
  if (strat_fluxdiags.allocated()) strat_fluxdiags = decltype(strat_fluxdiags)();
  if (mode_diags.allocated()) mode_diags = decltype(mode_diags)();
  if (cos_zenith_angle.allocated()) cos_zenith_angle = decltype(cos_zenith_angle)();
  if (t_chem.allocated()) t_chem = decltype(t_chem)();
  if (q_chem.allocated()) q_chem = decltype(q_chem)();
  if (fluxdiag_all_tracers.allocated()) fluxdiag_all_tracers = decltype(fluxdiag_all_tracers)();
  if (env_ozone3d.allocated()) env_ozone3d = decltype(env_ozone3d)();
  if (ls_ppn3d.allocated()) ls_ppn3d = decltype(ls_ppn3d)();
  if (conv_ppn3d.allocated()) conv_ppn3d = decltype(conv_ppn3d)();
  if (thick_bl_levels.allocated()) thick_bl_levels = decltype(thick_bl_levels)();
  if (p_layer_boundaries.allocated()) p_layer_boundaries = decltype(p_layer_boundaries)();
  if (plumeria_height.allocated()) plumeria_height = decltype(plumeria_height)();
  if (t_theta_levels.allocated()) t_theta_levels = decltype(t_theta_levels)();
  if (delso2_wet_h2o2.allocated()) delso2_wet_h2o2 = decltype(delso2_wet_h2o2)();
  if (delso2_wet_o3.allocated()) delso2_wet_o3 = decltype(delso2_wet_o3)();
  if (delh2so4_chem.allocated()) delh2so4_chem = decltype(delh2so4_chem)();
  if (delso2_drydep.allocated()) delso2_drydep = decltype(delso2_drydep)();
  if (delso2_wetdep.allocated()) delso2_wetdep = decltype(delso2_wetdep)();
  if (so4_sa.allocated()) so4_sa = decltype(so4_sa)();
  if ((ukca_config.l_ukca_chem && ukca_config.l_ukca_persist_off)) {
    throw std::runtime_error("ukca_main1: lines 3017-3017 not ported (not run in the BOMEX reference)");
  }
  l_first_call = false;
  if (do_chemistry) l_firstchem = false;
  return;
}

}  // namespace lfric::physics::uk
