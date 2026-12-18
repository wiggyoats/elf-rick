// ukca_main1-ukca_main1 (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_main1-ukca_main1.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_missing_data_mod.hpp"
#include "physics/ukca/modules/ukca_config_constants_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_environment_req_mod.hpp"
#include "physics/ukca/modules/ukca_environment_fields_mod.hpp"
#include "physics/um/modules/cderived_mod.hpp"
#include "physics/ukca/modules/c_sulchm_mod.hpp"
#include "physics/ukca/modules/atm_step_local.hpp"
#include "physics/ukca/modules/ukca_d1_defs.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_cspecies.hpp"
#include "physics/ukca/modules/ukca_tropopause.hpp"
#include "physics/ukca/modules/ukca_mode_verbose_mod.hpp"
#include "physics/ukca/modules/ukca_chem_offline.hpp"
#include "physics/ukca/modules/ukca_config_defs_mod.hpp"
#include "physics/ukca/modules/asad_chem_flux_diags.hpp"
#include "physics/ukca/modules/ukca_mode_diags_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/um/modules/umprintmgr.hpp"
#include "physics/ukca/modules/ukca_tracers_mod.hpp"
#include "physics/ukca/modules/yomhook.hpp"
#include "physics/ukca/modules/ukca_time_mod.hpp"
#include "physics/ukca/gen/ukca_time_mod.hpp"
#include "physics/ukca/gen/ukca_environment_check_mod.hpp"
#include "physics/ukca/gen/ukca_iniasad.hpp"
#include "physics/ukca/gen/ukca_cspecies.hpp"
#include "physics/ukca/gen/ukca_mode_tracer_maps_mod.hpp"
#include "physics/ukca/gen/asad_chem_flux_diags.hpp"
#include "physics/ukca/gen/ukca_solang.hpp"
#include "physics/ukca/gen/ukca_diurnal_oxidant.hpp"
#include "physics/ukca/gen/ukca_emiss_ctl_mod.hpp"
#include "physics/ukca/gen/ukca_chemistry_setup.hpp"
#include "physics/ukca/gen/ukca_chemistry_ctl_col_mod.hpp"
#include "physics/ukca/gen/ukca_chemistry_cleanup.hpp"
#include "physics/ukca/gen/ukca_diagnostics_output_mod.hpp"
#include "physics/ukca/gen/ukca_mode_diags_mod.hpp"
#include "physics/ukca/gen/ukca_aero_ctl.hpp"
#include "physics/ukca/gen/ukca_activate.hpp"
#include "physics/ukca/gen/ukca_ntp_mod.hpp"
#include "physics/ukca/gen/ukca_diags_output_ctl_mod.hpp"
#include "physics/ukca/gen/ukca_environment_mod.hpp"
#include "physics/ukca/gen/ukca_transform_halogen.hpp"
#include "physics/ukca/gen/ukca_scenario_ctl_mod.hpp"

namespace lfric::physics::uk {

// ukca_main1 (ukca_main1-ukca_main1.f90 lines 65-3027)
void ukca_main1(int* error_code_ptr, int timestep_number, int* current_time_p, V1<env_field_ptrs_type> environ_ptrs_v, V3<double> r_theta_levels_v, V3<double> r_rho_levels_v, diagnostics_type& diagnostics, V4<double> all_tracers_v, ntp_type* all_ntp_p, int* previous_time_p, A1<double>* eta_theta_levels_p, std::string* error_message_p, std::string* error_routine_p) {
  using ukca_missing_data_mod::imdi;
  using ukca_missing_data_mod::rmdi;
  using ukca_config_constants_mod::boltzmann;
  using ukca_config_constants_mod::rho_so4;
  using ukca_config_specification_mod::ukca_config;
  using ukca_config_specification_mod::glomap_config;
  using ukca_config_specification_mod::i_ukca_activation_arg;
  using ukca_config_specification_mod::l_ukca_config_available;
  using ukca_config_specification_mod::i_age_reset_by_height;
  using ukca_config_specification_mod::int_method_nr;
  using ukca_config_specification_mod::int_method_be_explicit;
  using ukca_config_specification_mod::glomap_variables;
  using ukca_environment_req_mod::l_environ_req_available;
  using ukca_environment_fields_mod::land_points;
  using ukca_environment_fields_mod::land_index;
  using ukca_environment_fields_mod::sin_declination;
  using ukca_environment_fields_mod::equation_of_time;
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
  using ukca_environment_fields_mod::vertvel;
  using ukca_environment_fields_mod::frac_types;
  using ukca_environment_fields_mod::l_tile_active;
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
  using ukca_environment_fields_mod::bl_tke;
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
  using ukca_environment_fields_mod::co2_interactive;
  using ukca_environment_fields_mod::grid_airmass;
  using ukca_environment_fields_mod::rel_humid_frac;
  using ukca_environment_fields_mod::rel_humid_frac_clr;
  using ukca_environment_fields_mod::qsvp;
  using cderived_mod::delta_lambda;
  using cderived_mod::delta_phi;
  using c_sulchm_mod::rad_ait;
  using c_sulchm_mod::rad_acc;
  using c_sulchm_mod::chi;
  using c_sulchm_mod::sigma;
  using atm_step_local::stashwork34;
  using atm_step_local::stashwork38;
  using atm_step_local::stashwork50;
  using ukca_d1_defs::l_ukca_stratflux;
  using ukca_d1_defs::n_strat_fluxdiags;
  using ukca_d1_defs::l_ukca_mode_diags;
  using ukca_d1_defs::n_mode_diags;
  const auto& gg = planet_constants_mod::g;
  using planet_constants_mod::planet_radius;
  using asad_mod::nnaf;
  using asad_mod::interval;
  using asad_mod::advt;
  using asad_mod::jpctr;
  using asad_mod::jpspec;
  using asad_mod::jpdd;
  using asad_mod::jpdw;
  using asad_mod::jppj;
  using ukca_cspecies::c_species;
  using ukca_cspecies::c_na_species;
  using ukca_cspecies::n_h2o;
  using ukca_cspecies::n_passive;
  using ukca_tropopause::p_tropopause;
  using ukca_tropopause::theta_trop;
  using ukca_tropopause::pv_trop;
  using ukca_tropopause::tropopause_level;
  using ukca_tropopause::l_stratosphere;
  using ukca_mode_verbose_mod::glob_verbose;
  using ukca_chem_offline::o3_offline_diag;
  using ukca_chem_offline::oh_offline_diag;
  using ukca_chem_offline::no3_offline_diag;
  using ukca_chem_offline::ho2_offline_diag;
  using ukca_config_defs_mod::n_chem_tracers;
  using ukca_config_defs_mod::n_aero_tracers;
  using ukca_config_defs_mod::em_chem_spec;
  using ukca_config_defs_mod::n_mode_tracers;
  using ukca_config_defs_mod::n_use_tracers;
  using asad_chem_flux_diags::calculate_ste;
  using asad_chem_flux_diags::calculate_tendency;
  using asad_chem_flux_diags::l_asad_use_chem_diags;
  using asad_chem_flux_diags::l_asad_use_ste;
  using asad_chem_flux_diags::l_asad_use_tendency;
  using asad_chem_flux_diags::l_asad_use_mass_diagnostic;
  using asad_chem_flux_diags::l_asad_use_output_tracer;
  using asad_chem_flux_diags::l_asad_use_trop_mask;
  using ukca_mode_diags_mod::l_ukca_cmip6_diags;
  using ukca_mode_diags_mod::l_ukca_pm_diags;
  using ukca_constants::h_plus;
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
  using ukca_time_mod::i_hour_previous;
  using ukca_time_mod::i_minute_previous;
  using ukca_time_mod::i_second_previous;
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
  using ukca_cspecies::n_bro;
  using ukca_cspecies::n_hcl;
  using ukca_cspecies::n_no2;
  using ukca_config_defs_mod::n_boundary_vals;
  using ukca_config_defs_mod::lbc_mmr;
  using ukca_config_defs_mod::lbc_spec;
  using ukca_tracers_mod::n_tracers;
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
      ukca_iniasad(n_pnts);
      l_classic_aerosols = ((((ukca_config.l_use_classic_so4 || ukca_config.l_use_classic_soot) || ukca_config.l_use_classic_ocff) || ukca_config.l_use_classic_biogenic) || ukca_config.l_use_classic_seasalt);
      if ((ukca_config.l_ukca_classic_hetchem && (!l_classic_aerosols))) {
        throw std::runtime_error("ukca_main1: lines 806-809 not ported (not run in the BOMEX reference)");
      }
      if ((ukca_config.l_ukca_classic_hetchem && (!ukca_config.l_ukca_raq))) {
        throw std::runtime_error("ukca_main1: lines 816-819 not ported (not run in the BOMEX reference)");
      }
      c_species = A1<double>(1, (n_chem_tracers + n_aero_tracers));
      c_na_species = A1<double>(1, (jpspec - jpctr));
      ukca_calc_cspecies();
      errcode = 0;
      { const int _e1 = jpctr;
      for (i = 1; i <= _e1; ++i) {
        if ((c_species(i) < 0.001)) {
          throw std::runtime_error("ukca_main1: lines 831-834 not ported (not run in the BOMEX reference)");
        }
      } }
      if ((errcode > 0)) {
        throw std::runtime_error("ukca_main1: lines 839-841 not ported (not run in the BOMEX reference)");
      }
      { const int _e2 = nnaf;
      for (i = 1; i <= _e2; ++i) {
        if ((c_na_species(i) < 0.001)) {
          throw std::runtime_error("ukca_main1: lines 847-849 not ported (not run in the BOMEX reference)");
        }
      } }
      if ((((n_h2o > 0)) && ((!ukca_config.l_ukca_advh2o)))) {
        throw std::runtime_error("ukca_main1: lines 854-857 not ported (not run in the BOMEX reference)");
      }
      if ((!ukca_config.l_ukca_emissions_off)) {
        if ((((([&]() { for (int _i3 = em_chem_spec.lb(1); _i3 <= em_chem_spec.ub(1); ++_i3) if ((fstreq(std::string(em_chem_spec(_i3)), std::string("SO2_high  ")))) return true; return false; }() || [&]() { for (int _i4 = em_chem_spec.lb(1); _i4 <= em_chem_spec.ub(1); ++_i4) if ((fstreq(std::string(em_chem_spec(_i4)), std::string("SO2_nat   ")))) return true; return false; }()) || [&]() { for (int _i5 = em_chem_spec.lb(1); _i5 <= em_chem_spec.ub(1); ++_i5) if ((fstreq(std::string(em_chem_spec(_i5)), std::string("SO2_low   ")))) return true; return false; }())) && (((ukca_config.mode_parfrac < 0.0) || (ukca_config.mode_parfrac > 5.0))))) {
          throw std::runtime_error("ukca_main1: lines 867-871 not ported (not run in the BOMEX reference)");
        }
      }
      if ((((ukca_config.l_ukca_strat || ukca_config.l_ukca_strattrop) || ukca_config.l_ukca_stratcfc) || ukca_config.l_ukca_cristrat)) {
        lambda_aitken = (((((3.0 / rho_so4) / chi) / rad_ait) * std::exp((-(2.5 * (fipow(std::log(sigma), 2)))))) * 0.01);
        lambda_accum = (((((3.0 / rho_so4) / chi) / rad_acc) * std::exp((-(2.5 * (fipow(std::log(sigma), 2)))))) * 0.01);
      }
      icode = 0;
      if (((ukca_config.ukca_int_method == int_method_nr) || (ukca_config.ukca_int_method == int_method_be_explicit))) {
        if ((interval == imdi)) icode = 101;
      } else {
        throw std::runtime_error("ukca_main1: lines 896-896 not ported (not run in the BOMEX reference)");
      }
      if ((icode > 0)) {
        throw std::runtime_error("ukca_main1: lines 899-902 not ported (not run in the BOMEX reference)");
      }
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
    ukca_iniasad_spatial_vars(n_pnts);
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
    for (int _i8 = delso2_wet_h2o2.lb(3); _i8 <= delso2_wet_h2o2.ub(3); ++_i8)
      for (int _i7 = delso2_wet_h2o2.lb(2); _i7 <= delso2_wet_h2o2.ub(2); ++_i7)
        for (int _i6 = delso2_wet_h2o2.lb(1); _i6 <= delso2_wet_h2o2.ub(1); ++_i6)
          delso2_wet_h2o2(_i6, _i7, _i8) = 0.0;
    for (int _i11 = delso2_wet_o3.lb(3); _i11 <= delso2_wet_o3.ub(3); ++_i11)
      for (int _i10 = delso2_wet_o3.lb(2); _i10 <= delso2_wet_o3.ub(2); ++_i10)
        for (int _i9 = delso2_wet_o3.lb(1); _i9 <= delso2_wet_o3.ub(1); ++_i9)
          delso2_wet_o3(_i9, _i10, _i11) = 0.0;
    for (int _i14 = delh2so4_chem.lb(3); _i14 <= delh2so4_chem.ub(3); ++_i14)
      for (int _i13 = delh2so4_chem.lb(2); _i13 <= delh2so4_chem.ub(2); ++_i13)
        for (int _i12 = delh2so4_chem.lb(1); _i12 <= delh2so4_chem.ub(1); ++_i12)
          delh2so4_chem(_i12, _i13, _i14) = 0.0;
    for (int _i17 = delso2_drydep.lb(3); _i17 <= delso2_drydep.ub(3); ++_i17)
      for (int _i16 = delso2_drydep.lb(2); _i16 <= delso2_drydep.ub(2); ++_i16)
        for (int _i15 = delso2_drydep.lb(1); _i15 <= delso2_drydep.ub(1); ++_i15)
          delso2_drydep(_i15, _i16, _i17) = 0.0;
    for (int _i20 = delso2_wetdep.lb(3); _i20 <= delso2_wetdep.ub(3); ++_i20)
      for (int _i19 = delso2_wetdep.lb(2); _i19 <= delso2_wetdep.ub(2); ++_i19)
        for (int _i18 = delso2_wetdep.lb(1); _i18 <= delso2_wetdep.ub(1); ++_i18)
          delso2_wetdep(_i18, _i19, _i20) = 0.0;
    if ((!strat_fluxdiags.allocated())) {
      if ((!l_ukca_stratflux)) n_strat_fluxdiags = 0;
      if ((n_strat_fluxdiags > 0)) {
        throw std::runtime_error("ukca_main1: lines 968-970 not ported (not run in the BOMEX reference)");
      }
    }
    if ((!mode_diags.allocated())) {
      if ((!ukca_config.l_ukca_mode)) n_mode_diags = 0;
      mode_diags = A4<double>(1, row_length, 1, rows, 1, model_levels, 1, n_mode_diags);
      for (int _i24 = mode_diags.lb(4); _i24 <= mode_diags.ub(4); ++_i24)
        for (int _i23 = mode_diags.lb(3); _i23 <= mode_diags.ub(3); ++_i23)
          for (int _i22 = mode_diags.lb(2); _i22 <= mode_diags.ub(2); ++_i22)
            for (int _i21 = mode_diags.lb(1); _i21 <= mode_diags.ub(1); ++_i21)
              mode_diags(_i21, _i22, _i23, _i24) = 0.0;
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
        for (int _i26 = ch4_wetl_emiss.lb(2); _i26 <= ch4_wetl_emiss.ub(2); ++_i26)
          for (int _i25 = ch4_wetl_emiss.lb(1); _i25 <= ch4_wetl_emiss.ub(1); ++_i25)
            ch4_wetl_emiss(_i25, _i26) = 0.0;
      }
      if ((!seaice_frac.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1014-1015 not ported (not run in the BOMEX reference)");
      }
      if ((!u_scalar_10m.allocated())) {
        u_scalar_10m = A2<double>(1, row_length, 1, rows);
        for (int _i28 = u_scalar_10m.lb(2); _i28 <= u_scalar_10m.ub(2); ++_i28)
          for (int _i27 = u_scalar_10m.lb(1); _i27 <= u_scalar_10m.ub(1); ++_i27)
            u_scalar_10m(_i27, _i28) = 0.0;
      }
      if ((!tstar.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1022-1023 not ported (not run in the BOMEX reference)");
      }
      if ((!dms_sea_conc.allocated())) {
        dms_sea_conc = A2<double>(1, row_length, 1, rows);
        for (int _i30 = dms_sea_conc.lb(2); _i30 <= dms_sea_conc.ub(2); ++_i30)
          for (int _i29 = dms_sea_conc.lb(1); _i29 <= dms_sea_conc.ub(1); ++_i29)
            dms_sea_conc(_i29, _i30) = 0.0;
      }
      if ((!chloro_sea.allocated())) {
        chloro_sea = A2<double>(1, row_length, 1, rows);
        for (int _i32 = chloro_sea.lb(2); _i32 <= chloro_sea.ub(2); ++_i32)
          for (int _i31 = chloro_sea.lb(1); _i31 <= chloro_sea.ub(1); ++_i31)
            chloro_sea(_i31, _i32) = 0.0;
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
        for (int _i34 = grid_surf_area.lb(2); _i34 <= grid_surf_area.ub(2); ++_i34)
          for (int _i33 = grid_surf_area.lb(1); _i33 <= grid_surf_area.ub(1); ++_i33)
            grid_surf_area(_i33, _i34) = 0.0;
      }
      if ((!conv_cloud_base.allocated())) {
        conv_cloud_base = A2<int>(1, row_length, 1, rows);
        for (int _i36 = conv_cloud_base.lb(2); _i36 <= conv_cloud_base.ub(2); ++_i36)
          for (int _i35 = conv_cloud_base.lb(1); _i35 <= conv_cloud_base.ub(1); ++_i35)
            conv_cloud_base(_i35, _i36) = 0;
      }
      if ((!conv_cloud_top.allocated())) {
        conv_cloud_top = A2<int>(1, row_length, 1, rows);
        for (int _i38 = conv_cloud_top.lb(2); _i38 <= conv_cloud_top.ub(2); ++_i38)
          for (int _i37 = conv_cloud_top.lb(1); _i37 <= conv_cloud_top.ub(1); ++_i37)
            conv_cloud_top(_i37, _i38) = 0;
      }
      if ((!ext_cg_flash.allocated())) {
        ext_cg_flash = A2<double>(1, row_length, 1, rows);
        for (int _i40 = ext_cg_flash.lb(2); _i40 <= ext_cg_flash.ub(2); ++_i40)
          for (int _i39 = ext_cg_flash.lb(1); _i39 <= ext_cg_flash.ub(1); ++_i39)
            ext_cg_flash(_i39, _i40) = 0.0;
      }
      if ((!ext_ic_flash.allocated())) {
        ext_ic_flash = A2<double>(1, row_length, 1, rows);
        for (int _i42 = ext_ic_flash.lb(2); _i42 <= ext_ic_flash.ub(2); ++_i42)
          for (int _i41 = ext_ic_flash.lb(1); _i41 <= ext_ic_flash.ub(1); ++_i41)
            ext_ic_flash(_i41, _i42) = 0.0;
      }
      if ((!dust_div1.allocated())) {
        dust_div1 = A3<double>(1, row_length, 1, rows, 1, model_levels);
        for (int _i45 = dust_div1.lb(3); _i45 <= dust_div1.ub(3); ++_i45)
          for (int _i44 = dust_div1.lb(2); _i44 <= dust_div1.ub(2); ++_i44)
            for (int _i43 = dust_div1.lb(1); _i43 <= dust_div1.ub(1); ++_i43)
              dust_div1(_i43, _i44, _i45) = 0.0;
      }
      if ((!dust_div2.allocated())) {
        dust_div2 = A3<double>(1, row_length, 1, rows, 1, model_levels);
        for (int _i48 = dust_div2.lb(3); _i48 <= dust_div2.ub(3); ++_i48)
          for (int _i47 = dust_div2.lb(2); _i47 <= dust_div2.ub(2); ++_i47)
            for (int _i46 = dust_div2.lb(1); _i46 <= dust_div2.ub(1); ++_i46)
              dust_div2(_i46, _i47, _i48) = 0.0;
      }
      if ((!dust_div3.allocated())) {
        dust_div3 = A3<double>(1, row_length, 1, rows, 1, model_levels);
        for (int _i51 = dust_div3.lb(3); _i51 <= dust_div3.ub(3); ++_i51)
          for (int _i50 = dust_div3.lb(2); _i50 <= dust_div3.ub(2); ++_i50)
            for (int _i49 = dust_div3.lb(1); _i49 <= dust_div3.ub(1); ++_i49)
              dust_div3(_i49, _i50, _i51) = 0.0;
      }
      if ((!dust_div4.allocated())) {
        dust_div4 = A3<double>(1, row_length, 1, rows, 1, model_levels);
        for (int _i54 = dust_div4.lb(3); _i54 <= dust_div4.ub(3); ++_i54)
          for (int _i53 = dust_div4.lb(2); _i53 <= dust_div4.ub(2); ++_i53)
            for (int _i52 = dust_div4.lb(1); _i52 <= dust_div4.ub(1); ++_i52)
              dust_div4(_i52, _i53, _i54) = 0.0;
      }
      if ((!dust_div5.allocated())) {
        dust_div5 = A3<double>(1, row_length, 1, rows, 1, model_levels);
        for (int _i57 = dust_div5.lb(3); _i57 <= dust_div5.ub(3); ++_i57)
          for (int _i56 = dust_div5.lb(2); _i56 <= dust_div5.ub(2); ++_i56)
            for (int _i55 = dust_div5.lb(1); _i55 <= dust_div5.ub(1); ++_i55)
              dust_div5(_i55, _i56, _i57) = 0.0;
      }
      if ((!dust_div6.allocated())) {
        dust_div6 = A3<double>(1, row_length, 1, rows, 1, model_levels);
        for (int _i60 = dust_div6.lb(3); _i60 <= dust_div6.ub(3); ++_i60)
          for (int _i59 = dust_div6.lb(2); _i59 <= dust_div6.ub(2); ++_i59)
            for (int _i58 = dust_div6.lb(1); _i58 <= dust_div6.ub(1); ++_i58)
              dust_div6(_i58, _i59, _i60) = 0.0;
      }
      if ((!grid_area_fullht.allocated())) {
        grid_area_fullht = A3<double>(1, row_length, 1, rows, 1, model_levels);
        for (int _i63 = grid_area_fullht.lb(3); _i63 <= grid_area_fullht.ub(3); ++_i63)
          for (int _i62 = grid_area_fullht.lb(2); _i62 <= grid_area_fullht.ub(2); ++_i62)
            for (int _i61 = grid_area_fullht.lb(1); _i61 <= grid_area_fullht.ub(1); ++_i61)
              grid_area_fullht(_i61, _i62, _i63) = 0.0;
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
        for (int _i65 = frac_types.lb(2); _i65 <= frac_types.ub(2); ++_i65)
          for (int _i64 = frac_types.lb(1); _i64 <= frac_types.ub(1); ++_i64)
            frac_types(_i64, _i65) = 0.0;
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
        for (int _i67 = surf_hf.lb(2); _i67 <= surf_hf.ub(2); ++_i67)
          for (int _i66 = surf_hf.lb(1); _i66 <= surf_hf.ub(1); ++_i66)
            surf_hf(_i66, _i67) = 0.0;
      }
      if ((!seaice_frac.allocated())) {
        throw std::runtime_error("ukca_main1: lines 1184-1185 not ported (not run in the BOMEX reference)");
      }
      if ((!stcon.allocated())) {
        stcon = A3<double>(1, row_length, 1, rows, 1, ukca_config.npft);
        for (int _i70 = stcon.lb(3); _i70 <= stcon.ub(3); ++_i70)
          for (int _i69 = stcon.lb(2); _i69 <= stcon.ub(2); ++_i69)
            for (int _i68 = stcon.lb(1); _i68 <= stcon.ub(1); ++_i68)
              stcon(_i68, _i69, _i70) = 0.0;
      }
      if ((!soil_moisture_layer1.allocated())) {
        soil_moisture_layer1 = A1<double>(1, land_points);
        for (int _i71 = soil_moisture_layer1.lb(1); _i71 <= soil_moisture_layer1.ub(1); ++_i71)
          soil_moisture_layer1(_i71) = 0.0;
      }
      if ((!laift_lp.allocated())) {
        laift_lp = A2<double>(1, land_points, 1, ukca_config.npft);
        for (int _i73 = laift_lp.lb(2); _i73 <= laift_lp.ub(2); ++_i73)
          for (int _i72 = laift_lp.lb(1); _i72 <= laift_lp.ub(1); ++_i72)
            laift_lp(_i72, _i73) = 0.0;
      }
      if ((!canhtft_lp.allocated())) {
        canhtft_lp = A2<double>(1, land_points, 1, ukca_config.npft);
        for (int _i75 = canhtft_lp.lb(2); _i75 <= canhtft_lp.ub(2); ++_i75)
          for (int _i74 = canhtft_lp.lb(1); _i74 <= canhtft_lp.ub(1); ++_i74)
            canhtft_lp(_i74, _i75) = 0.0;
      }
      if ((!z0tile_lp.allocated())) {
        z0tile_lp = A2<double>(1, land_points, 1, ukca_config.ntype);
        for (int _i77 = z0tile_lp.lb(2); _i77 <= z0tile_lp.ub(2); ++_i77)
          for (int _i76 = z0tile_lp.lb(1); _i76 <= z0tile_lp.ub(1); ++_i76)
            z0tile_lp(_i76, _i77) = 0.0;
      }
      if ((!tstar_tile.allocated())) {
        tstar_tile = A2<double>(1, land_points, 1, ukca_config.ntype);
        for (int _i79 = tstar_tile.lb(2); _i79 <= tstar_tile.ub(2); ++_i79)
          for (int _i78 = tstar_tile.lb(1); _i78 <= tstar_tile.ub(1); ++_i78)
            tstar_tile(_i78, _i79) = 0.0;
      }
      if ((!photol_rates.allocated())) {
        photol_rates = A4<double>(1, row_length, 1, rows, 1, model_levels, 1, jppj);
        for (int _i83 = photol_rates.lb(4); _i83 <= photol_rates.ub(4); ++_i83)
          for (int _i82 = photol_rates.lb(3); _i82 <= photol_rates.ub(3); ++_i82)
            for (int _i81 = photol_rates.lb(2); _i81 <= photol_rates.ub(2); ++_i81)
              for (int _i80 = photol_rates.lb(1); _i80 <= photol_rates.ub(1); ++_i80)
                photol_rates(_i80, _i81, _i82, _i83) = 0.0;
      }
      if ((!grid_volume.allocated())) {
        grid_volume = A3<double>(1, row_length, 1, rows, 1, model_levels);
        for (int _i86 = grid_volume.lb(3); _i86 <= grid_volume.ub(3); ++_i86)
          for (int _i85 = grid_volume.lb(2); _i85 <= grid_volume.ub(2); ++_i85)
            for (int _i84 = grid_volume.lb(1); _i84 <= grid_volume.ub(1); ++_i84)
              grid_volume(_i84, _i85, _i86) = 0.0;
      }
    }
    if ((((((((!ukca_config.l_ukca_emissions_off)) || do_chemistry) || do_aerosol) || l_asad_use_mass_diagnostic)) && (!grid_airmass.allocated()))) {
      grid_airmass = A3<double>(1, row_length, 1, rows, 1, model_levels);
      for (int _i89 = grid_airmass.lb(3); _i89 <= grid_airmass.ub(3); ++_i89)
        for (int _i88 = grid_airmass.lb(2); _i88 <= grid_airmass.ub(2); ++_i88)
          for (int _i87 = grid_airmass.lb(1); _i87 <= grid_airmass.ub(1); ++_i87)
            grid_airmass(_i87, _i88, _i89) = 0.0;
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
    for (int _i92 = 1; _i92 <= ukca_config.model_levels; ++_i92)
      for (int _i91 = 1; _i91 <= ukca_config.rows; ++_i91)
        for (int _i90 = 1; _i90 <= ukca_config.row_length; ++_i90)
          nat_psc(_i90, _i91, _i92) = 0.0;
    for (int _i95 = 1; _i95 <= ukca_config.model_levels; ++_i95)
      for (int _i94 = 1; _i94 <= ukca_config.rows; ++_i94)
        for (int _i93 = 1; _i93 <= ukca_config.row_length; ++_i93)
          trop_ch4_mol(_i93, _i94, _i95) = 0.0;
    for (int _i98 = 1; _i98 <= ukca_config.model_levels; ++_i98)
      for (int _i97 = 1; _i97 <= ukca_config.rows; ++_i97)
        for (int _i96 = 1; _i96 <= ukca_config.row_length; ++_i96)
          trop_o3_mol(_i96, _i97, _i98) = 0.0;
    for (int _i101 = 1; _i101 <= ukca_config.model_levels; ++_i101)
      for (int _i100 = 1; _i100 <= ukca_config.rows; ++_i100)
        for (int _i99 = 1; _i99 <= ukca_config.row_length; ++_i99)
          trop_oh_mol(_i99, _i100, _i101) = 0.0;
    for (int _i104 = 1; _i104 <= ukca_config.model_levels; ++_i104)
      for (int _i103 = 1; _i103 <= ukca_config.rows; ++_i103)
        for (int _i102 = 1; _i102 <= ukca_config.row_length; ++_i102)
          strat_ch4_mol(_i102, _i103, _i104) = 0.0;
    for (int _i107 = 1; _i107 <= ukca_config.model_levels; ++_i107)
      for (int _i106 = 1; _i106 <= ukca_config.rows; ++_i106)
        for (int _i105 = 1; _i105 <= ukca_config.row_length; ++_i105)
          strat_ch4loss(_i105, _i106, _i107) = 0.0;
    for (int _i110 = 1; _i110 <= ukca_config.model_levels; ++_i110)
      for (int _i109 = 1; _i109 <= ukca_config.rows; ++_i109)
        for (int _i108 = 1; _i108 <= ukca_config.row_length; ++_i108)
          atm_ch4_mol(_i108, _i109, _i110) = 0.0;
    for (int _i113 = 1; _i113 <= ukca_config.model_levels; ++_i113)
      for (int _i112 = 1; _i112 <= ukca_config.rows; ++_i112)
        for (int _i111 = 1; _i111 <= ukca_config.row_length; ++_i111)
          atm_co_mol(_i111, _i112, _i113) = 0.0;
    for (int _i116 = 1; _i116 <= ukca_config.model_levels; ++_i116)
      for (int _i115 = 1; _i115 <= ukca_config.rows; ++_i115)
        for (int _i114 = 1; _i114 <= ukca_config.row_length; ++_i114)
          atm_n2o_mol(_i114, _i115, _i116) = 0.0;
    for (int _i119 = 1; _i119 <= ukca_config.model_levels; ++_i119)
      for (int _i118 = 1; _i118 <= ukca_config.rows; ++_i118)
        for (int _i117 = 1; _i117 <= ukca_config.row_length; ++_i117)
          atm_cf2cl2_mol(_i117, _i118, _i119) = 0.0;
    for (int _i122 = 1; _i122 <= ukca_config.model_levels; ++_i122)
      for (int _i121 = 1; _i121 <= ukca_config.rows; ++_i121)
        for (int _i120 = 1; _i120 <= ukca_config.row_length; ++_i120)
          atm_cfcl3_mol(_i120, _i121, _i122) = 0.0;
    for (int _i125 = 1; _i125 <= ukca_config.model_levels; ++_i125)
      for (int _i124 = 1; _i124 <= ukca_config.rows; ++_i124)
        for (int _i123 = 1; _i123 <= ukca_config.row_length; ++_i123)
          atm_mebr_mol(_i123, _i124, _i125) = 0.0;
    for (int _i128 = 1; _i128 <= ukca_config.model_levels; ++_i128)
      for (int _i127 = 1; _i127 <= ukca_config.rows; ++_i127)
        for (int _i126 = 1; _i126 <= ukca_config.row_length; ++_i126)
          atm_h2_mol(_i126, _i127, _i128) = 0.0;
    if ((l_first_call || ukca_config.l_ukca_persist_off)) {
      if ((!p_tropopause.allocated())) p_tropopause = A2<double>(1, row_length, 1, rows);
      if ((!tropopause_level.allocated())) tropopause_level = A2<int>(1, row_length, 1, rows);
      if ((!theta_trop.allocated())) theta_trop = A2<double>(1, row_length, 1, rows);
      if ((!pv_trop.allocated())) pv_trop = A2<double>(1, row_length, 1, rows);
      if ((!l_stratosphere.allocated())) l_stratosphere = A3<lg>(1, row_length, 1, rows, 1, model_levels);
      if ((!z_half.allocated())) z_half = A3<double>(1, row_length, 1, rows, 1, ukca_config.bl_levels);
      if ((!z_half_alllevs.allocated())) z_half_alllevs = A3<double>(1, row_length, 1, rows, 1, model_levels);
      { const int _e129 = model_levels;
      for (k = 1; k <= _e129; ++k) {
        { const int _e130 = rows;
        for (j = 1; j <= _e130; ++j) {
          { const int _e131 = row_length;
          for (i = 1; i <= _e131; ++i) {
            z_half_alllevs(i, j, k) = (r_rho_levels(i, j, k) - r_theta_levels(i, j, 0));
          } }
        } }
      } }
      { const int _e132 = ukca_config.bl_levels;
      for (k = 1; k <= _e132; ++k) {
        for (int _i134 = z_half.lb(2); _i134 <= z_half.ub(2); ++_i134)
          for (int _i133 = z_half.lb(1); _i133 <= z_half.ub(1); ++_i133)
            z_half(_i133, _i134, k) = z_half_alllevs((_i133 - (z_half.lb(1)) + (z_half_alllevs.lb(1))), (_i134 - (z_half.lb(2)) + (z_half_alllevs.lb(2))), k);
      } }
      k_be_top = model_levels;
      if (ukca_config.l_ukca_offline_be) {
        throw std::runtime_error("ukca_main1: lines 1329-1340 not ported (not run in the BOMEX reference)");
      }
    }
    for (int _i137 = so4_sa.lb(3); _i137 <= so4_sa.ub(3); ++_i137)
      for (int _i136 = so4_sa.lb(2); _i136 <= so4_sa.ub(2); ++_i136)
        for (int _i135 = so4_sa.lb(1); _i135 <= so4_sa.ub(1); ++_i135)
          so4_sa(_i135, _i136, _i137) = 0.0;
    cmessage = " ";
    if ((do_chemistry && ukca_config.l_ukca_het_psc)) {
      throw std::runtime_error("ukca_main1: lines 1354-1404 not ported (not run in the BOMEX reference)");
    }
    { const int _e138 = model_levels;
    for (k = 1; k <= _e138; ++k) {
      { const int _e139 = rows;
      for (j = 1; j <= _e139; ++j) {
        { const int _e140 = row_length;
        for (i = 1; i <= _e140; ++i) {
          t_theta_levels(i, j, k) = (exner_theta_levels(i, j, k) * theta(i, j, k));
        } }
      } }
    } }
    { const int _e141 = rows;
    for (j = 1; j <= _e141; ++j) {
      { const int _e142 = row_length;
      for (i = 1; i <= _e142; ++i) {
        thick_bl_levels(i, j, 1) = (2.0 * ((r_theta_levels(i, j, 1) - r_theta_levels(i, j, 0))));
      } }
    } }
    { const int _e143 = ukca_config.bl_levels;
    for (k = 2; k <= _e143; ++k) {
      { const int _e144 = rows;
      for (j = 1; j <= _e144; ++j) {
        { const int _e145 = row_length;
        for (i = 1; i <= _e145; ++i) {
          thick_bl_levels(i, j, k) = (r_rho_levels(i, j, (k + 1)) - r_rho_levels(i, j, k));
        } }
      } }
    } }
    { const int _e146 = rows;
    for (j = 1; j <= _e146; ++j) {
      { const int _e147 = row_length;
      for (i = 1; i <= _e147; ++i) {
        p_layer_boundaries(i, j, 0) = pstar(i, j);
        p_layer_boundaries(i, j, model_levels) = p_theta_levels(i, j, model_levels);
      } }
    } }
    { const int _e148 = (model_levels - 1);
    for (k = 1; k <= _e148; ++k) {
      { const int _e149 = rows;
      for (j = 1; j <= _e149; ++j) {
        { const int _e150 = row_length;
        for (i = 1; i <= _e150; ++i) {
          p_layer_boundaries(i, j, k) = p_rho_levels(i, j, (k + 1));
        } }
      } }
    } }
    if ((ukca_config.l_ukca_mode && (!ukca_config.l_use_gridbox_mass))) {
      factor = 1.0;
      { const int _e151 = model_levels;
      for (k = 1; k <= _e151; ++k) {
        { const int _e152 = rows;
        for (j = 1; j <= _e152; ++j) {
          { const int _e153 = row_length;
          for (i = 1; i <= _e153; ++i) {
            grid_airmass(i, j, k) = ((((-(factor / ((3.0 * gg))))) * ((((p_layer_boundaries(i, j, k) - p_layer_boundaries(i, j, (k - 1)))) / ((r_theta_levels(i, j, k) - r_theta_levels(i, j, (k - 1))))))) * ((frpow(r_theta_levels(i, j, k), 3.0) - frpow(r_theta_levels(i, j, (k - 1)), 3.0))));
          } }
        } }
      } }
    }
    { const int _e154 = model_levels;
    for (k = 1; k <= _e154; ++k) {
      { const int _e155 = rows;
      for (j = 1; j <= _e155; ++j) {
        { const int _e156 = row_length;
        for (i = 1; i <= _e156; ++i) {
          totnodens(i, j, k) = (p_theta_levels(i, j, k) / ((boltzmann * t_theta_levels(i, j, k))));
        } }
      } }
    } }
    if (((((((!ukca_config.l_ukca_wetdep_off)) || ukca_config.l_ukca_strat) || ukca_config.l_ukca_stratcfc) || ukca_config.l_ukca_strattrop) || ukca_config.l_ukca_cristrat)) {
      for (int _i159 = ls_ppn3d.lb(3); _i159 <= ls_ppn3d.ub(3); ++_i159)
        for (int _i158 = ls_ppn3d.lb(2); _i158 <= ls_ppn3d.ub(2); ++_i158)
          for (int _i157 = ls_ppn3d.lb(1); _i157 <= ls_ppn3d.ub(1); ++_i157)
            ls_ppn3d(_i157, _i158, _i159) = (ls_rain3d((_i157 - (ls_ppn3d.lb(1)) + (ls_rain3d.lb(1))), (_i158 - (ls_ppn3d.lb(2)) + (ls_rain3d.lb(2))), (_i159 - (ls_ppn3d.lb(3)) + (ls_rain3d.lb(3)))) + ls_snow3d((_i157 - (ls_ppn3d.lb(1)) + (ls_snow3d.lb(1))), (_i158 - (ls_ppn3d.lb(2)) + (ls_snow3d.lb(2))), (_i159 - (ls_ppn3d.lb(3)) + (ls_snow3d.lb(3)))));
      for (int _i162 = ls_ppn3d.lb(3); _i162 <= ls_ppn3d.ub(3); ++_i162)
        for (int _i161 = ls_ppn3d.lb(2); _i161 <= ls_ppn3d.ub(2); ++_i161)
          for (int _i160 = ls_ppn3d.lb(1); _i160 <= ls_ppn3d.ub(1); ++_i160)
            ls_ppn3d(_i160, _i161, _i162) = fmax2(ls_ppn3d(_i160, _i161, _i162), 0.0);
      if (ukca_config.l_param_conv) {
        for (int _i165 = conv_ppn3d.lb(3); _i165 <= conv_ppn3d.ub(3); ++_i165)
          for (int _i164 = conv_ppn3d.lb(2); _i164 <= conv_ppn3d.ub(2); ++_i164)
            for (int _i163 = conv_ppn3d.lb(1); _i163 <= conv_ppn3d.ub(1); ++_i163)
              conv_ppn3d(_i163, _i164, _i165) = (conv_rain3d((_i163 - (conv_ppn3d.lb(1)) + (conv_rain3d.lb(1))), (_i164 - (conv_ppn3d.lb(2)) + (conv_rain3d.lb(2))), (_i165 - (conv_ppn3d.lb(3)) + (conv_rain3d.lb(3)))) + conv_snow3d((_i163 - (conv_ppn3d.lb(1)) + (conv_snow3d.lb(1))), (_i164 - (conv_ppn3d.lb(2)) + (conv_snow3d.lb(2))), (_i165 - (conv_ppn3d.lb(3)) + (conv_snow3d.lb(3)))));
        for (int _i168 = conv_ppn3d.lb(3); _i168 <= conv_ppn3d.ub(3); ++_i168)
          for (int _i167 = conv_ppn3d.lb(2); _i167 <= conv_ppn3d.ub(2); ++_i167)
            for (int _i166 = conv_ppn3d.lb(1); _i166 <= conv_ppn3d.ub(1); ++_i166)
              conv_ppn3d(_i166, _i167, _i168) = fmax2(conv_ppn3d(_i166, _i167, _i168), 0.0);
      } else {
        for (int _i171 = conv_ppn3d.lb(3); _i171 <= conv_ppn3d.ub(3); ++_i171)
          for (int _i170 = conv_ppn3d.lb(2); _i170 <= conv_ppn3d.ub(2); ++_i170)
            for (int _i169 = conv_ppn3d.lb(1); _i169 <= conv_ppn3d.ub(1); ++_i169)
              conv_ppn3d(_i169, _i170, _i171) = 0.0;
      }
    } else {
      for (int _i174 = ls_ppn3d.lb(3); _i174 <= ls_ppn3d.ub(3); ++_i174)
        for (int _i173 = ls_ppn3d.lb(2); _i173 <= ls_ppn3d.ub(2); ++_i173)
          for (int _i172 = ls_ppn3d.lb(1); _i172 <= ls_ppn3d.ub(1); ++_i172)
            ls_ppn3d(_i172, _i173, _i174) = 0.0;
      for (int _i177 = conv_ppn3d.lb(3); _i177 <= conv_ppn3d.ub(3); ++_i177)
        for (int _i176 = conv_ppn3d.lb(2); _i176 <= conv_ppn3d.ub(2); ++_i176)
          for (int _i175 = conv_ppn3d.lb(1); _i175 <= conv_ppn3d.ub(1); ++_i175)
            conv_ppn3d(_i175, _i176, _i177) = 0.0;
    }
    if ((!ukca_config.l_environ_rel_humid)) {
      throw std::runtime_error("ukca_main1: lines 1510-1590 not ported (not run in the BOMEX reference)");
    }
    if ((!fland.allocated())) {
      fland = A1<double>(1, land_points);
      for (int _i178 = fland.lb(1); _i178 <= fland.ub(1); ++_i178)
        fland(_i178) = 1.0;
    }
    for (int _i180 = 1; _i180 <= ukca_config.rows; ++_i180)
      for (int _i179 = 1; _i179 <= ukca_config.row_length; ++_i179)
        land_fraction(_i179, _i180) = 0.0;
    { const int _e181 = land_points;
    for (l = 1; l <= _e181; ++l) {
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
      } else if (((!ukca_config.l_ukca_prescribech4) && [&]() { for (int _i182 = advt.lb(1); _i182 <= advt.ub(1); ++_i182) if ((fstreq(std::string(advt(_i182)), std::string("CH4       ")))) return true; return false; }())) {
        throw std::runtime_error("ukca_main1: lines 1645-1648 not ported (not run in the BOMEX reference)");
      }
    }
  }
  if (ukca_config.l_ukca_chem) {
    for (int _i183 = tile_pts.lb(1); _i183 <= tile_pts.ub(1); ++_i183)
      tile_pts(_i183) = 0;
    for (int _i185 = tile_index.lb(2); _i185 <= tile_index.ub(2); ++_i185)
      for (int _i184 = tile_index.lb(1); _i184 <= tile_index.ub(1); ++_i184)
        tile_index(_i184, _i185) = 0;
    if (ukca_config.l_ukca_intdd) {
      { const int _e186 = ukca_config.ntype;
      for (n = 1; n <= _e186; ++n) {
        for (int _i187 = tile_index.lb(1); _i187 <= tile_index.ub(1); ++_i187)
          tile_index(_i187, n) = 0;
        { const int _e188 = land_points;
        for (l = 1; l <= _e188; ++l) {
          if (l_tile_active(l, n)) {
            tile_pts(n) = (tile_pts(n) + 1);
            tile_index(tile_pts(n), n) = l;
          }
        } }
      } }
    }
  }
  if (ukca_config.l_ukca_ageair) {
    throw std::runtime_error("ukca_main1: lines 1678-1680 not ported (not run in the BOMEX reference)");
  }
  if (ukca_config.l_ukca_chem) {
    if (ukca_config.l_tracer_lumping) {
      ukca_transform_halogen(rows, row_length, model_levels, n_tracers, unlump_species, ptr(all_tracers));
    }
    if (ukca_config.l_fix_tropopause_level) {
      k = ukca_config.fixed_tropopause_level;
      for (int _i190 = tropopause_level.lb(2); _i190 <= tropopause_level.ub(2); ++_i190)
        for (int _i189 = tropopause_level.lb(1); _i189 <= tropopause_level.ub(1); ++_i189)
          tropopause_level(_i189, _i190) = k;
      for (int _i192 = theta_trop.lb(2); _i192 <= theta_trop.ub(2); ++_i192)
        for (int _i191 = theta_trop.lb(1); _i191 <= theta_trop.ub(1); ++_i191)
          theta_trop(_i191, _i192) = rmdi;
      for (int _i194 = pv_trop.lb(2); _i194 <= pv_trop.ub(2); ++_i194)
        for (int _i193 = pv_trop.lb(1); _i193 <= pv_trop.ub(1); ++_i193)
          pv_trop(_i193, _i194) = rmdi;
      if ((model_levels > 1)) {
        for (int _i196 = p_tropopause.lb(2); _i196 <= p_tropopause.ub(2); ++_i196)
          for (int _i195 = p_tropopause.lb(1); _i195 <= p_tropopause.ub(1); ++_i195)
            p_tropopause(_i195, _i196) = p_theta_levels((_i195 - (p_tropopause.lb(1)) + (p_theta_levels.lb(1))), (_i196 - (p_tropopause.lb(2)) + (p_theta_levels.lb(2))), k);
        for (int _i199 = 1; _i199 <= k; ++_i199)
          for (int _i198 = l_stratosphere.lb(2); _i198 <= l_stratosphere.ub(2); ++_i198)
            for (int _i197 = l_stratosphere.lb(1); _i197 <= l_stratosphere.ub(1); ++_i197)
              l_stratosphere(_i197, _i198, _i199) = false;
        for (int _i202 = (k + 1); _i202 <= model_levels; ++_i202)
          for (int _i201 = l_stratosphere.lb(2); _i201 <= l_stratosphere.ub(2); ++_i201)
            for (int _i200 = l_stratosphere.lb(1); _i200 <= l_stratosphere.ub(1); ++_i200)
              l_stratosphere(_i200, _i201, _i202) = true;
      } else {
        for (int _i204 = p_tropopause.lb(2); _i204 <= p_tropopause.ub(2); ++_i204)
          for (int _i203 = p_tropopause.lb(1); _i203 <= p_tropopause.ub(1); ++_i203)
            p_tropopause(_i203, _i204) = rmdi;
        for (int _i206 = l_stratosphere.lb(2); _i206 <= l_stratosphere.ub(2); ++_i206)
          for (int _i205 = l_stratosphere.lb(1); _i205 <= l_stratosphere.ub(1); ++_i205)
            l_stratosphere(_i205, _i206, 1) = false;
      }
    } else {
      throw std::runtime_error("ukca_main1: lines 1716-1718 not ported (not run in the BOMEX reference)");
    }
    if ((l_asad_use_chem_diags && l_asad_use_trop_mask)) asad_tropospheric_mask(ierr);
    if ((l_first_call && (n_strat_fluxdiags > 0))) {
      throw std::runtime_error("ukca_main1: lines 1733-1746 not ported (not run in the BOMEX reference)");
    } else if ((((!l_first_call)) && (n_strat_fluxdiags > 0))) {
      throw std::runtime_error("ukca_main1: lines 1750-1788 not ported (not run in the BOMEX reference)");
    }
    if ((!l_first_call)) {
      l_store_value = false;
      if ((l_asad_use_chem_diags && l_asad_use_ste)) asad_tendency_ste(row_length, rows, model_levels, n_chem_tracers, &all_tracers(all_tracers.lb(1), all_tracers.lb(2), all_tracers.lb(3), 1), ptr(totnodens), ptr(grid_volume), ukca_config.timestep, std::string(calculate_ste), l_store_value, ierr);
    }
    l_store_value = true;
    if ((do_chemistry && ((l_asad_use_chem_diags && l_asad_use_tendency)))) asad_tendency_ste(row_length, rows, model_levels, n_chem_tracers, &all_tracers(all_tracers.lb(1), all_tracers.lb(2), all_tracers.lb(3), 1), ptr(totnodens), ptr(grid_volume), ukca_config.timestep, std::string(calculate_tendency), l_store_value, ierr);
    if ((do_chemistry && (!ukca_config.l_ukca_offline_be))) {
      if ((!env_ozone3d.allocated())) env_ozone3d = A3<double>(1, row_length, 1, rows, 1, model_levels);
      if ((((((ukca_config.l_ukca_trop || ukca_config.l_ukca_raq) || ukca_config.l_ukca_raqaero) || ukca_config.l_ukca_tropisop)) && (ukca_config.nlev_above_trop_o3_env < ukca_config.model_levels))) {
        throw std::runtime_error("ukca_main1: lines 1820-1826 not ported (not run in the BOMEX reference)");
      } else {
        for (int _i209 = env_ozone3d.lb(3); _i209 <= env_ozone3d.ub(3); ++_i209)
          for (int _i208 = env_ozone3d.lb(2); _i208 <= env_ozone3d.ub(2); ++_i208)
            for (int _i207 = env_ozone3d.lb(1); _i207 <= env_ozone3d.ub(1); ++_i207)
              env_ozone3d(_i207, _i208, _i209) = 0.0;
      }
    }
    if ((!ukca_config.l_ukca_emissions_off)) {
      if ((((ukca_config.l_ukca_strat || ukca_config.l_ukca_stratcfc) || ukca_config.l_ukca_strattrop) || ukca_config.l_ukca_cristrat)) {
        ukca_scenario_ctl(n_boundary_vals, ptr(lbc_spec), i_year, i_day_number, ptr(lbc_mmr), (!ukca_config.l_ukca_stratcfc));
      }
    }
    if (((ukca_config.l_ukca_offline || ukca_config.l_ukca_offline_be) || ((ukca_config.l_diurnal_isopems && (!ukca_config.l_ukca_emissions_off))))) {
      if ((!cos_zenith_angle.allocated())) cos_zenith_angle = A2<double>(1, row_length, 1, rows);
      if ((!int_zenith_angle.allocated())) int_zenith_angle = A2<double>(1, row_length, 1, rows);
      secondssincemidnight = static_cast<double>((((i_hour_previous * 3600) + (i_minute_previous * 60)) + i_second_previous));
      if ((l_first_call || (((timestep_number - 1) % ukca_config.timesteps_per_day) == 0))) {
        for (int _i211 = int_zenith_angle.lb(2); _i211 <= int_zenith_angle.ub(2); ++_i211)
          for (int _i210 = int_zenith_angle.lb(1); _i210 <= int_zenith_angle.ub(1); ++_i210)
            int_zenith_angle(_i210, _i211) = 0.0;
        secondssincemidnight_sav = secondssincemidnight;
        sindec_sav = sin_declination;
        eq_time_sav = equation_of_time;
        { const int _e212 = ((ukca_config.timesteps_per_hour * 24));
        for (kk = 1; kk <= _e212; ++kk) {
          ssmn_incr = (secondssincemidnight + (ukca_config.timestep * ((kk - 1))));
          ukca_solang(sin_declination, ssmn_incr, ukca_config.timestep, equation_of_time, ptr(sin_latitude), ptr(cos_latitude), ptr(longitude), theta_field_size, ptr(cos_zenith_angle));
          for (int _i214 = int_zenith_angle.lb(2); _i214 <= int_zenith_angle.ub(2); ++_i214)
            for (int _i213 = int_zenith_angle.lb(1); _i213 <= int_zenith_angle.ub(1); ++_i213)
              if (((cos_zenith_angle((_i213 - (int_zenith_angle.lb(1)) + (cos_zenith_angle.lb(1))), (_i214 - (int_zenith_angle.lb(2)) + (cos_zenith_angle.lb(2)))) > 0.0))) int_zenith_angle(_i213, _i214) = (int_zenith_angle(_i213, _i214) + (cos_zenith_angle((_i213 - (int_zenith_angle.lb(1)) + (cos_zenith_angle.lb(1))), (_i214 - (int_zenith_angle.lb(2)) + (cos_zenith_angle.lb(2)))) * ukca_config.timestep));
        } }
      }
      if ((ukca_config.l_ukca_persist_off && (!((l_first_call || (((timestep_number - 1) % ukca_config.timesteps_per_day) == 0)))))) {
        for (int _i216 = int_zenith_angle.lb(2); _i216 <= int_zenith_angle.ub(2); ++_i216)
          for (int _i215 = int_zenith_angle.lb(1); _i215 <= int_zenith_angle.ub(1); ++_i215)
            int_zenith_angle(_i215, _i216) = 0.0;
        { const int _e217 = ((ukca_config.timesteps_per_hour * 24));
        for (kk = 1; kk <= _e217; ++kk) {
          ssmn_incr = (secondssincemidnight_sav + (ukca_config.timestep * ((kk - 1))));
          ukca_solang(sindec_sav, ssmn_incr, ukca_config.timestep, eq_time_sav, ptr(sin_latitude), ptr(cos_latitude), ptr(longitude), theta_field_size, ptr(cos_zenith_angle));
          for (int _i219 = int_zenith_angle.lb(2); _i219 <= int_zenith_angle.ub(2); ++_i219)
            for (int _i218 = int_zenith_angle.lb(1); _i218 <= int_zenith_angle.ub(1); ++_i218)
              if (((cos_zenith_angle((_i218 - (int_zenith_angle.lb(1)) + (cos_zenith_angle.lb(1))), (_i219 - (int_zenith_angle.lb(2)) + (cos_zenith_angle.lb(2)))) > 0.0))) int_zenith_angle(_i218, _i219) = (int_zenith_angle(_i218, _i219) + (cos_zenith_angle((_i218 - (int_zenith_angle.lb(1)) + (cos_zenith_angle.lb(1))), (_i219 - (int_zenith_angle.lb(2)) + (cos_zenith_angle.lb(2)))) * ukca_config.timestep));
        } }
      }
      ukca_solang(sin_declination, secondssincemidnight, ukca_config.timestep, equation_of_time, ptr(sin_latitude), ptr(cos_latitude), ptr(longitude), theta_field_size, ptr(cos_zenith_angle));
    }
    if ((ukca_config.l_ukca_offline || ukca_config.l_ukca_offline_be)) {
      ukca_int_cosz(row_length, rows, ptr(sin_latitude), ptr(cos_latitude), ptr(tan_latitude), sin_declination, ptr(cos_zenith_angle), ptr(int_zenith_angle));
    }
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
    if ((l_asad_use_chem_diags && l_asad_use_mass_diagnostic)) asad_mass_diagnostic(row_length, rows, model_levels, ptr(grid_airmass), ierr);
    if (do_chemistry) {
      if ((!t_chem.allocated())) t_chem = A3<double>(1, row_length, 1, rows, 1, model_levels);
      if ((!q_chem.allocated())) q_chem = A3<double>(1, row_length, 1, rows, 1, model_levels);
      for (int _i222 = t_chem.lb(3); _i222 <= t_chem.ub(3); ++_i222)
        for (int _i221 = t_chem.lb(2); _i221 <= t_chem.ub(2); ++_i221)
          for (int _i220 = t_chem.lb(1); _i220 <= t_chem.ub(1); ++_i220)
            t_chem(_i220, _i221, _i222) = t_theta_levels((_i220 - (t_chem.lb(1)) + (t_theta_levels.lb(1))), (_i221 - (t_chem.lb(2)) + (t_theta_levels.lb(2))), (_i222 - (t_chem.lb(3)) + (t_theta_levels.lb(3))));
      for (int _i225 = q_chem.lb(3); _i225 <= q_chem.ub(3); ++_i225)
        for (int _i224 = q_chem.lb(2); _i224 <= q_chem.ub(2); ++_i224)
          for (int _i223 = q_chem.lb(1); _i223 <= q_chem.ub(1); ++_i223)
            q_chem(_i223, _i224, _i225) = q((_i223 - (q_chem.lb(1)) + (q.lb(1))), (_i224 - (q_chem.lb(2)) + (q.lb(2))), (_i225 - (q_chem.lb(3)) + (q.lb(3))));
      if ((n_passive > 0)) {
        throw std::runtime_error("ukca_main1: lines 2037-2041 not ported (not run in the BOMEX reference)");
      }
      l_store_value = true;
      if ((l_asad_use_chem_diags && l_asad_use_tendency)) asad_tendency_ste(row_length, rows, model_levels, n_chem_tracers, &all_tracers(all_tracers.lb(1), all_tracers.lb(2), all_tracers.lb(3), 1), ptr(totnodens), ptr(grid_volume), ukca_config.timestep, std::string(calculate_tendency), l_store_value, ierr);
      if (ukca_config.l_ukca_mode) {
        if (ukca_config.l_ukca_aerchem) {
          wetox_in_aer = 0;
          uph2so4inaer = 0;
        } else if (((ukca_config.l_ukca_nr_aqchem || ukca_config.l_ukca_offline_be) || ukca_config.l_ukca_raqaero)) {
          wetox_in_aer = 0;
          uph2so4inaer = 1;
        } else {
          wetox_in_aer = 1;
          uph2so4inaer = 1;
        }
        if ((printstatus >= prstatus_oper)) {
          throw std::runtime_error("ukca_main1: lines 2068-2073 not ported (not run in the BOMEX reference)");
        }
      } else {
        wetox_in_aer = 0;
        uph2so4inaer = 0;
      }
      if ((ukca_config.l_ukca_offline || ukca_config.l_ukca_offline_be)) {
        if ((!o3_offline_diag.allocated())) o3_offline_diag = A2<double>(1, theta_field_size, 1, model_levels);
        if ((!oh_offline_diag.allocated())) oh_offline_diag = A2<double>(1, theta_field_size, 1, model_levels);
        if ((!no3_offline_diag.allocated())) no3_offline_diag = A2<double>(1, theta_field_size, 1, model_levels);
        if ((!ho2_offline_diag.allocated())) ho2_offline_diag = A2<double>(1, theta_field_size, 1, model_levels);
        for (int _i227 = o3_offline_diag.lb(2); _i227 <= o3_offline_diag.ub(2); ++_i227)
          for (int _i226 = o3_offline_diag.lb(1); _i226 <= o3_offline_diag.ub(1); ++_i226)
            o3_offline_diag(_i226, _i227) = 0.0;
        for (int _i229 = oh_offline_diag.lb(2); _i229 <= oh_offline_diag.ub(2); ++_i229)
          for (int _i228 = oh_offline_diag.lb(1); _i228 <= oh_offline_diag.ub(1); ++_i228)
            oh_offline_diag(_i228, _i229) = 0.0;
        for (int _i231 = no3_offline_diag.lb(2); _i231 <= no3_offline_diag.ub(2); ++_i231)
          for (int _i230 = no3_offline_diag.lb(1); _i230 <= no3_offline_diag.ub(1); ++_i230)
            no3_offline_diag(_i230, _i231) = 0.0;
        for (int _i233 = ho2_offline_diag.lb(2); _i233 <= ho2_offline_diag.ub(2); ++_i233)
          for (int _i232 = ho2_offline_diag.lb(1); _i232 <= ho2_offline_diag.ub(1); ++_i232)
            ho2_offline_diag(_i232, _i233) = 0.0;
      }
      if ((!ukca_config.l_ukca_offline_be)) {
        if ((!have_nat3d.allocated())) have_nat3d = A3<lg>(1, row_length, 1, rows, 1, model_levels);
        { const int _e234 = model_levels;
        for (k = 1; k <= _e234; ++k) {
          { const int _e235 = rows;
          for (j = 1; j <= _e235; ++j) {
            { const int _e236 = row_length;
            for (i = 1; i <= _e236; ++i) {
              have_nat3d(i, j, k) = ((!ukca_config.l_ukca_limit_nat));
            } }
          } }
        } }
        if (ukca_config.l_ukca_limit_nat) {
          throw std::runtime_error("ukca_main1: lines 2117-2125 not ported (not run in the BOMEX reference)");
        }
      }
      if ((!h_plus_3d_arr.allocated())) h_plus_3d_arr = A3<double>(1, row_length, 1, rows, 1, model_levels);
      for (int _i239 = h_plus_3d_arr.lb(3); _i239 <= h_plus_3d_arr.ub(3); ++_i239)
        for (int _i238 = h_plus_3d_arr.lb(2); _i238 <= h_plus_3d_arr.ub(2); ++_i238)
          for (int _i237 = h_plus_3d_arr.lb(1); _i237 <= h_plus_3d_arr.ub(1); ++_i237)
            h_plus_3d_arr(_i237, _i238, _i239) = h_plus;
      if (ukca_config.l_ukca_intph) {
        throw std::runtime_error("ukca_main1: lines 2137-2145 not ported (not run in the BOMEX reference)");
      }
      if ((!rel_humid_frac.allocated())) rel_humid_frac = A3<double>(1, row_length, 1, rows, 1, model_levels);
      ukca_chemistry_setup(row_length, rows, model_levels, theta_field_size, ukca_config.bl_levels, (n_chem_tracers + n_aero_tracers), ukca_config.ntype, ukca_config.npft, stashwork50.size(), i_month, i_day_number, i_hour, land_points, ptr(land_index), ptr(tile_pts), ptr(tile_index), istore_h2so4, ptr(nlev_with_ddep), (r_minute - (ukca_config.timestep / 60.0)), static_cast<double>(ukca_config.chem_timestep), ptr(latitude), ptr(longitude), ptr(sin_latitude), ptr(tan_latitude), ptr(t_chem), ptr(p_theta_levels), ptr(rel_humid_frac), ptr(p_layer_boundaries), ptr(tstar), ptr(thick_bl_levels), ptr(u_s), ptr(rough_length), ptr(ls_ppn3d), ptr(conv_ppn3d), ptr(frac_types), ptr(seaice_frac), ptr(stcon), ptr(surf_hf), ptr(soil_moisture_layer1), ptr(fland), ptr(laift_lp), ptr(canhtft_lp), ptr(z0tile_lp), ptr(tstar_tile), ptr(zbl), ptr(h_plus_3d_arr), ptr(zdryrt), ptr(zwetrt), &all_tracers(all_tracers.lb(1), all_tracers.lb(2), all_tracers.lb(3), 1), ptr(stashwork50), l_firstchem);
      if (ukca_config.l_ukca_offline_be) {
        throw std::runtime_error("ukca_main1: lines 2193-2217 not ported (not run in the BOMEX reference)");
      } else if ((((ukca_config.l_ukca_trop || ukca_config.l_ukca_aerchem) || ukca_config.l_ukca_raq) || ukca_config.l_ukca_raqaero)) {
        throw std::runtime_error("ukca_main1: lines 2227-2300 not ported (not run in the BOMEX reference)");
      } else if (ukca_config.l_ukca_asad_full) {
        throw std::runtime_error("ukca_main1: lines 2304-2338 not ported (not run in the BOMEX reference)");
      } else if (ukca_config.l_ukca_asad_columns) {
        ukca_chemistry_ctl_col(row_length, rows, model_levels, theta_field_size, (n_chem_tracers + n_aero_tracers), istore_h2so4, ptr(p_theta_levels), ptr(t_chem), ptr(q_chem), ptr(qcf), ptr(qcl), &all_tracers(all_tracers.lb(1), all_tracers.lb(2), all_tracers.lb(3), 1), ptr(all_ntp), ptr(cloud_frac), ptr(photol_rates), ptr(shno3_3d), ptr(grid_volume), ptr(have_nat3d), uph2so4inaer, ptr(delso2_wet_h2o2), ptr(delso2_wet_o3), ptr(delh2so4_chem), ptr(so4_sa), ptr(atm_ch4_mol), ptr(atm_co_mol), ptr(atm_n2o_mol), ptr(atm_cf2cl2_mol), ptr(atm_cfcl3_mol), ptr(atm_mebr_mol), ptr(atm_h2_mol), ptr(h_plus_3d_arr), ptr(zdryrt), ptr(zwetrt), ptr(nlev_with_ddep), co2_interactive);
      } else {
        throw std::runtime_error("ukca_main1: lines 2379-2413 not ported (not run in the BOMEX reference)");
      }
      if ((!ukca_config.l_ukca_offline_be)) {
        ukca_chemistry_cleanup(row_length, rows, model_levels, (n_chem_tracers + n_aero_tracers), static_cast<double>(ukca_config.chem_timestep), ptr(p_theta_levels), ptr(ls_ppn3d), ptr(conv_ppn3d), ptr(latitude), ptr(env_ozone3d), ptr(qcf), &r_theta_levels(1, 1, 0), ptr(grid_airmass), z_top_of_model, ptr(shno3_3d), ptr(nat_psc), &all_tracers(all_tracers.lb(1), all_tracers.lb(2), all_tracers.lb(3), 1));
      }
      if (t_chem.allocated()) t_chem = decltype(t_chem)();
      if (q_chem.allocated()) q_chem = decltype(q_chem)();
      if ((ukca_config.l_enable_diag_um && ((ukca_config.l_ukca_offline || ukca_config.l_ukca_offline_be)))) {
        throw std::runtime_error("ukca_main1: lines 2434-2442 not ported (not run in the BOMEX reference)");
      }
    } else {
      update_skipped_diag_flags(diagnostics);
    }
    if ((n_strat_fluxdiags > 0)) {
      throw std::runtime_error("ukca_main1: lines 2455-2465 not ported (not run in the BOMEX reference)");
    }
    if (((!fluxdiag_all_tracers.allocated()) && ((l_asad_use_chem_diags && l_asad_use_ste)))) {
      throw std::runtime_error("ukca_main1: lines 2472-2473 not ported (not run in the BOMEX reference)");
    }
    l_store_value = false;
    if ((do_chemistry && ((l_asad_use_chem_diags && l_asad_use_tendency)))) asad_tendency_ste(row_length, rows, model_levels, n_chem_tracers, &all_tracers(all_tracers.lb(1), all_tracers.lb(2), all_tracers.lb(3), 1), ptr(totnodens), ptr(grid_volume), ukca_config.timestep, std::string(calculate_tendency), l_store_value, ierr);
    if (ukca_config.l_tracer_lumping) {
      i = name2ntpindex(std::string("NO2       "));
      for (int _i192 = all_ntp(i).data_3d.lb(3); _i192 <= all_ntp(i).data_3d.ub(3); ++_i192)
        for (int _i191 = all_ntp(i).data_3d.lb(2); _i191 <= all_ntp(i).data_3d.ub(2); ++_i191)
          for (int _i190 = all_ntp(i).data_3d.lb(1); _i190 <= all_ntp(i).data_3d.ub(1); ++_i190)
            all_ntp(i).data_3d(_i190, _i191, _i192) = all_tracers((_i190 - (all_ntp(i).data_3d.lb(1)) + (all_tracers.lb(1))), (_i191 - (all_ntp(i).data_3d.lb(2)) + (all_tracers.lb(2))), (_i192 - (all_ntp(i).data_3d.lb(3)) + (all_tracers.lb(3))), n_no2);
      i = name2ntpindex(std::string("BrO       "));
      for (int _i195 = all_ntp(i).data_3d.lb(3); _i195 <= all_ntp(i).data_3d.ub(3); ++_i195)
        for (int _i194 = all_ntp(i).data_3d.lb(2); _i194 <= all_ntp(i).data_3d.ub(2); ++_i194)
          for (int _i193 = all_ntp(i).data_3d.lb(1); _i193 <= all_ntp(i).data_3d.ub(1); ++_i193)
            all_ntp(i).data_3d(_i193, _i194, _i195) = all_tracers((_i193 - (all_ntp(i).data_3d.lb(1)) + (all_tracers.lb(1))), (_i194 - (all_ntp(i).data_3d.lb(2)) + (all_tracers.lb(2))), (_i195 - (all_ntp(i).data_3d.lb(3)) + (all_tracers.lb(3))), n_bro);
      i = name2ntpindex(std::string("HCl       "));
      for (int _i198 = all_ntp(i).data_3d.lb(3); _i198 <= all_ntp(i).data_3d.ub(3); ++_i198)
        for (int _i197 = all_ntp(i).data_3d.lb(2); _i197 <= all_ntp(i).data_3d.ub(2); ++_i197)
          for (int _i196 = all_ntp(i).data_3d.lb(1); _i196 <= all_ntp(i).data_3d.ub(1); ++_i196)
            all_ntp(i).data_3d(_i196, _i197, _i198) = all_tracers((_i196 - (all_ntp(i).data_3d.lb(1)) + (all_tracers.lb(1))), (_i197 - (all_ntp(i).data_3d.lb(2)) + (all_tracers.lb(2))), (_i198 - (all_ntp(i).data_3d.lb(3)) + (all_tracers.lb(3))), n_hcl);
      ukca_transform_halogen(rows, row_length, model_levels, n_tracers, lump_species, ptr(all_tracers));
    }
  }
  if (do_aerosol) {
    if ((l_ukca_cmip6_diags || l_ukca_pm_diags)) ukca_mode_diags_alloc((theta_field_size * model_levels));
    stride_seg = (row_length * rows);
    nbox_max = (glomap_config.ukca_mode_seg_size * model_levels);
    if ((((glomap_config.ukca_mode_seg_size < 1)) || ((glomap_config.ukca_mode_seg_size > stride_seg)))) {
      throw std::runtime_error("ukca_main1: lines 2527-2531 not ported (not run in the BOMEX reference)");
    } else {
      nseg = (stride_seg / glomap_config.ukca_mode_seg_size);
      for (int _i240 = 1; _i240 <= nseg; ++_i240)
        nbox_s(_i240) = (glomap_config.ukca_mode_seg_size * model_levels);
      for (int _i241 = (nseg + 1); _i241 <= stride_seg; ++_i241)
        nbox_s(_i241) = 0;
      for (int _i242 = 1; _i242 <= nseg; ++_i242)
        ncol_s(_i242) = glomap_config.ukca_mode_seg_size;
      for (int _i243 = (nseg + 1); _i243 <= stride_seg; ++_i243)
        ncol_s(_i243) = 0;
      seg_rem = (stride_seg % glomap_config.ukca_mode_seg_size);
      if ((seg_rem > 0)) {
        throw std::runtime_error("ukca_main1: lines 2549-2559 not ported (not run in the BOMEX reference)");
      }
      lb = 1;
      { const int _e244 = nseg;
      for (ik = 1; ik <= _e244; ++ik) {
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
      if ((!qsvp.allocated())) qsvp = A3<double>(1, row_length, 1, rows, 1, model_levels);
      ukca_activate(row_length, rows, model_levels, ukca_config.bl_levels, theta_field_size, n_mode_tracers, n_mode_diags, glomap_config.i_ukca_nwbins, ptr(p_theta_levels), ptr(t_theta_levels), ptr(q), ptr(qsvp), ptr(bl_tke), ptr(vertvel), ptr(cloud_liq_frac), ptr(qcl), ptr(cdncflag), ptr(n_activ_sum), ptr(cdncwt), &all_tracers(all_tracers.lb(1), all_tracers.lb(2), all_tracers.lb(3), ((n_chem_tracers + n_aero_tracers) + 1)), ptr(mode_diags), glomap_variables);
      i = name2ntpindex(std::string("cdnc      "));
      for (int _i247 = all_ntp(i).data_3d.lb(3); _i247 <= all_ntp(i).data_3d.ub(3); ++_i247)
        for (int _i246 = all_ntp(i).data_3d.lb(2); _i246 <= all_ntp(i).data_3d.ub(2); ++_i246)
          for (int _i245 = all_ntp(i).data_3d.lb(1); _i245 <= all_ntp(i).data_3d.ub(1); ++_i245)
            all_ntp(i).data_3d(_i245, _i246, _i247) = cdncflag((_i245 - (all_ntp(i).data_3d.lb(1)) + (1)), (_i246 - (all_ntp(i).data_3d.lb(2)) + (1)), (_i247 - (all_ntp(i).data_3d.lb(3)) + (1)));
      if (glomap_config.l_ntpreq_n_activ_sum) {
        i = name2ntpindex(std::string("n_activ_sum   "));
        for (int _i250 = all_ntp(i).data_3d.lb(3); _i250 <= all_ntp(i).data_3d.ub(3); ++_i250)
          for (int _i249 = all_ntp(i).data_3d.lb(2); _i249 <= all_ntp(i).data_3d.ub(2); ++_i249)
            for (int _i248 = all_ntp(i).data_3d.lb(1); _i248 <= all_ntp(i).data_3d.ub(1); ++_i248)
              all_ntp(i).data_3d(_i248, _i249, _i250) = n_activ_sum((_i248 - (all_ntp(i).data_3d.lb(1)) + (1)), (_i249 - (all_ntp(i).data_3d.lb(2)) + (1)), (_i250 - (all_ntp(i).data_3d.lb(3)) + (1)));
      }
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
    ukca_diags_output_ctl(error_code_ptr, row_length, rows, model_levels, n_use_tracers, z_top_of_model, do_chemistry, ptr(p_tropopause), ptr(p_layer_boundaries), ptr(p_theta_levels), ptr(plumeria_height), ptr(all_tracers), photol_rates, diagnostics, &(*error_message_p), &(*error_routine_p));
    if (((*error_code_ptr) > 0)) {
      if (lhook) {
      }
      return;
    }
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
    ukca_delasad_spatial_vars();
  }
  l_first_call = false;
  if (do_chemistry) l_firstchem = false;
  return;
}

}  // namespace lfric::physics::uk
