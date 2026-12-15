// photol_setup_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/photol_setup_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/ukca/hand/copy_config_value.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/photol_config_specification_mod.hpp"
#include "physics/ukca/modules/photol_constants_mod.hpp"
#include "physics/ukca/gen/photol_config_specification_mod.hpp"
#include "physics/ukca/gen/fastjx_data.hpp"
#include "physics/ukca/gen/photol_environment_mod.hpp"

namespace lfric::physics::uk {

// photol_setup (photol_setup_mod.f90 lines 52-590)
void photol_setup(int i_photol_scheme, int& error_code, int* chem_timestep_p, int* fastjx_mode_p, int* fastjx_numwl_p, int* global_row_length_p, int* i_solcylc_type_p, int* ip_aerosol_param_moist_p, int* ip_accum_sulphate_p, int* ip_aitken_sulphate_p, int* model_levels_p, int* n_cca_lev_p, int* solcylc_start_year_p, int* i_error_method_p, int* n_phot_spc_p, int* njval_p, int* nw1_p, int* nw2_p, int* jtaumx_p, int* naa_p, int* n_solcyc_ts_p, A1<int>* jind_p, lg* l_cal360_p, lg* l_cloud_pc2_p, lg* l_3d_cca_p, lg* l_enable_diag_um_p, lg* l_environ_jo2_p, lg* l_environ_jo2b_p, lg* l_environ_ztop_p, lg* l_strat_chem_p, double* fastjx_prescutoff_p, double* timestep_p, double* atau_p, double* atau0_p, A1<double>* fl_p, A2<double>* q1d_p, A2<double>* qo2_p, A2<double>* qo3_p, A3<double>* qqq_p, A1<double>* qrayl_p, A2<double>* tqq_p, A1<double>* wl_p, A1<double>* jfacta_p, A1<double>* daa_p, A3<double>* paa_p, A2<double>* qaa_p, A1<double>* raa_p, A2<double>* saa_p, A2<double>* waa_p, A1<double>* solcyc_av_p, A1<double>* solcyc_quanta_p, A1<double>* solcyc_ts_p, A1<double>* solcyc_spec_p, A1<std::string>* jlabel_p, A1<std::string>* titlej_p, double* pi_p, double* o3_mmr_vmr_p, double* molemass_sulp_p, double* molemass_nh42so4_p, double* molemass_air_p, double* planet_radius_p, std::string* error_message_p, std::string* error_routine_p) {
  using photol_config_specification_mod::photol_config;
  using photol_config_specification_mod::l_photol_config_available;
  using photol_config_specification_mod::i_scheme_nophot;
  using photol_config_specification_mod::i_scheme_photol_strat;
  using photol_config_specification_mod::i_scheme_phot2d;
  using photol_config_specification_mod::i_scheme_fastjx;
  using photol_constants_mod::const_pi;
  using photol_constants_mod::const_pi_over_180;
  using photol_constants_mod::const_recip_pi_over_180;
  using photol_constants_mod::const_o3_mmr_vmr;
  using photol_constants_mod::const_molemass_sulp;
  using photol_constants_mod::const_molemass_nh42so4;
  using photol_constants_mod::const_molemass_air;
  using photol_constants_mod::const_planet_radius;
  using photol_constants_mod::const_s2r;
  A1<int>& jind = cm_opt(jind_p);
  A1<double>& fl = cm_opt(fl_p);
  A2<double>& q1d = cm_opt(q1d_p);
  A2<double>& qo2 = cm_opt(qo2_p);
  A2<double>& qo3 = cm_opt(qo3_p);
  A3<double>& qqq = cm_opt(qqq_p);
  A1<double>& qrayl = cm_opt(qrayl_p);
  A2<double>& tqq = cm_opt(tqq_p);
  A1<double>& wl = cm_opt(wl_p);
  A1<double>& jfacta = cm_opt(jfacta_p);
  A1<double>& daa = cm_opt(daa_p);
  A3<double>& paa = cm_opt(paa_p);
  A2<double>& qaa = cm_opt(qaa_p);
  A1<double>& raa = cm_opt(raa_p);
  A2<double>& saa = cm_opt(saa_p);
  A2<double>& waa = cm_opt(waa_p);
  A1<double>& solcyc_av = cm_opt(solcyc_av_p);
  A1<double>& solcyc_quanta = cm_opt(solcyc_quanta_p);
  A1<double>& solcyc_ts = cm_opt(solcyc_ts_p);
  A1<double>& solcyc_spec = cm_opt(solcyc_spec_p);
  A1<std::string>& jlabel = cm_opt(jlabel_p);
  A1<std::string>& titlej = cm_opt(titlej_p);
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "PHOTOL_SETUP";
  [[maybe_unused]] int* error_code_ptr = nullptr;
  std::string err_message;
  std::string var_missing;
  [[maybe_unused]] lg l_missing = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] int nvar_missing = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  error_code_ptr = &error_code;
  (*error_code_ptr) = 0;
  err_message = "";
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  init_photol_configuration();
  if ((i_error_method_p != nullptr)) photol_config.i_error_method = (*i_error_method_p);
  if (((((i_photol_scheme != i_scheme_nophot) && (i_photol_scheme != i_scheme_photol_strat)) && (i_photol_scheme != i_scheme_phot2d)) && (i_photol_scheme != i_scheme_fastjx))) {
    throw std::runtime_error("photol_setup: lines 297-304 not ported (not run in the BOMEX reference)");
  } else {
    photol_config.i_photol_scheme = i_photol_scheme;
  }
  if ((chem_timestep_p != nullptr)) photol_config.chem_timestep = (*chem_timestep_p);
  if ((fastjx_mode_p != nullptr)) photol_config.fastjx_mode = (*fastjx_mode_p);
  if ((fastjx_numwl_p != nullptr)) photol_config.fastjx_numwl = (*fastjx_numwl_p);
  if ((global_row_length_p != nullptr)) photol_config.global_row_length = (*global_row_length_p);
  if ((i_solcylc_type_p != nullptr)) photol_config.i_solcylc_type = (*i_solcylc_type_p);
  if ((model_levels_p != nullptr)) photol_config.model_levels = (*model_levels_p);
  if ((n_cca_lev_p != nullptr)) photol_config.n_cca_lev = (*n_cca_lev_p);
  if ((solcylc_start_year_p != nullptr)) photol_config.solcylc_start_year = (*solcylc_start_year_p);
  if ((l_cal360_p != nullptr)) photol_config.l_cal360 = (*l_cal360_p);
  if ((l_cloud_pc2_p != nullptr)) photol_config.l_cloud_pc2 = (*l_cloud_pc2_p);
  if ((l_3d_cca_p != nullptr)) photol_config.l_3d_cca = (*l_3d_cca_p);
  if ((l_environ_jo2_p != nullptr)) photol_config.l_environ_jo2 = (*l_environ_jo2_p);
  if ((l_environ_jo2b_p != nullptr)) photol_config.l_environ_jo2b = (*l_environ_jo2b_p);
  if ((l_environ_ztop_p != nullptr)) photol_config.l_environ_ztop = (*l_environ_ztop_p);
  if ((l_enable_diag_um_p != nullptr)) photol_config.l_enable_diag_um = (*l_enable_diag_um_p);
  if ((l_strat_chem_p != nullptr)) photol_config.l_strat_chem = (*l_strat_chem_p);
  if ((fastjx_prescutoff_p != nullptr)) photol_config.fastjx_prescutoff = (*fastjx_prescutoff_p);
  if ((timestep_p != nullptr)) photol_config.timestep = (*timestep_p);
  if ((n_phot_spc_p != nullptr)) photol_config.n_phot_spc = (*n_phot_spc_p);
  if ((i_photol_scheme == i_scheme_fastjx)) {
    var_missing = "FastJX variable missing:";
    nvar_missing = 0;
    if ((!(njval_p != nullptr))) {
      throw std::runtime_error("photol_setup: lines 353-355 not ported (not run in the BOMEX reference)");
    }
    if ((!(nw1_p != nullptr))) {
      throw std::runtime_error("photol_setup: lines 358-360 not ported (not run in the BOMEX reference)");
    }
    if ((!(nw2_p != nullptr))) {
      throw std::runtime_error("photol_setup: lines 363-365 not ported (not run in the BOMEX reference)");
    }
    if ((!(jtaumx_p != nullptr))) {
      throw std::runtime_error("photol_setup: lines 368-370 not ported (not run in the BOMEX reference)");
    }
    if ((!(naa_p != nullptr))) {
      throw std::runtime_error("photol_setup: lines 373-375 not ported (not run in the BOMEX reference)");
    }
    if ((!(jind_p != nullptr))) {
      throw std::runtime_error("photol_setup: lines 378-380 not ported (not run in the BOMEX reference)");
    }
    if ((!(atau_p != nullptr))) {
      throw std::runtime_error("photol_setup: lines 383-385 not ported (not run in the BOMEX reference)");
    }
    if ((!(atau0_p != nullptr))) {
      throw std::runtime_error("photol_setup: lines 388-390 not ported (not run in the BOMEX reference)");
    }
    if ((!(fl_p != nullptr))) {
      throw std::runtime_error("photol_setup: lines 393-395 not ported (not run in the BOMEX reference)");
    }
    if ((!(q1d_p != nullptr))) {
      throw std::runtime_error("photol_setup: lines 398-400 not ported (not run in the BOMEX reference)");
    }
    if ((!(qo2_p != nullptr))) {
      throw std::runtime_error("photol_setup: lines 403-405 not ported (not run in the BOMEX reference)");
    }
    if ((!(qo3_p != nullptr))) {
      throw std::runtime_error("photol_setup: lines 408-410 not ported (not run in the BOMEX reference)");
    }
    if ((!(qqq_p != nullptr))) {
      throw std::runtime_error("photol_setup: lines 413-415 not ported (not run in the BOMEX reference)");
    }
    if ((!(qrayl_p != nullptr))) {
      throw std::runtime_error("photol_setup: lines 418-420 not ported (not run in the BOMEX reference)");
    }
    if ((!(tqq_p != nullptr))) {
      throw std::runtime_error("photol_setup: lines 423-425 not ported (not run in the BOMEX reference)");
    }
    if ((!(wl_p != nullptr))) {
      throw std::runtime_error("photol_setup: lines 428-430 not ported (not run in the BOMEX reference)");
    }
    if ((!(jfacta_p != nullptr))) {
      throw std::runtime_error("photol_setup: lines 433-435 not ported (not run in the BOMEX reference)");
    }
    if ((!(daa_p != nullptr))) {
      throw std::runtime_error("photol_setup: lines 438-440 not ported (not run in the BOMEX reference)");
    }
    if ((!(paa_p != nullptr))) {
      throw std::runtime_error("photol_setup: lines 443-445 not ported (not run in the BOMEX reference)");
    }
    if ((!(qaa_p != nullptr))) {
      throw std::runtime_error("photol_setup: lines 448-450 not ported (not run in the BOMEX reference)");
    }
    if ((!(raa_p != nullptr))) {
      throw std::runtime_error("photol_setup: lines 453-455 not ported (not run in the BOMEX reference)");
    }
    if ((!(saa_p != nullptr))) {
      throw std::runtime_error("photol_setup: lines 458-460 not ported (not run in the BOMEX reference)");
    }
    if ((!(waa_p != nullptr))) {
      throw std::runtime_error("photol_setup: lines 463-465 not ported (not run in the BOMEX reference)");
    }
    if ((!(jlabel_p != nullptr))) {
      throw std::runtime_error("photol_setup: lines 468-470 not ported (not run in the BOMEX reference)");
    }
    if ((!(titlej_p != nullptr))) {
      throw std::runtime_error("photol_setup: lines 473-475 not ported (not run in the BOMEX reference)");
    }
    if ((nvar_missing > 0)) {
      throw std::runtime_error("photol_setup: lines 478-486 not ported (not run in the BOMEX reference)");
    }
    l_missing = false;
    var_missing = "";
    if ((photol_config.i_solcylc_type > 0)) {
      throw std::runtime_error("photol_setup: lines 492-511 not ported (not run in the BOMEX reference)");
    }
    if (l_missing) {
      throw std::runtime_error("photol_setup: lines 514-522 not ported (not run in the BOMEX reference)");
    }
    photol_config.njval = (*njval_p);
    photol_config.nw1 = (*nw1_p);
    photol_config.nw2 = (*nw2_p);
    photol_config.naa = (*naa_p);
    photol_config.jtaumx = (*jtaumx_p);
    photol_config.atau = (*atau_p);
    photol_config.atau0 = (*atau0_p);
    copy_config_value(fl_p, photol_config.fl);  // hand: 532
    copy_config_value(q1d_p, photol_config.q1d);  // hand: 533
    copy_config_value(qo2_p, photol_config.qo2);  // hand: 534
    copy_config_value(qo3_p, photol_config.qo3);  // hand: 535
    copy_config_value(qqq_p, photol_config.qqq);  // hand: 536
    copy_config_value(qrayl_p, photol_config.qrayl);  // hand: 537
    copy_config_value(tqq_p, photol_config.tqq);  // hand: 538
    copy_config_value(wl_p, photol_config.wl);  // hand: 539
    copy_config_value(daa_p, photol_config.daa);  // hand: 540
    copy_config_value(paa_p, photol_config.paa);  // hand: 541
    copy_config_value(qaa_p, photol_config.qaa);  // hand: 542
    copy_config_value(raa_p, photol_config.raa);  // hand: 543
    copy_config_value(saa_p, photol_config.saa);  // hand: 544
    copy_config_value(waa_p, photol_config.waa);  // hand: 545
    copy_config_value(jind_p, photol_config.jind);  // hand: 547
    copy_config_value(jfacta_p, photol_config.jfacta);  // hand: 548
    copy_config_value(jlabel_p, photol_config.jlabel);  // hand: 549
    copy_config_value(titlej_p, photol_config.titlej);  // hand: 550
    if ((photol_config.i_solcylc_type > 0)) {
      throw std::runtime_error("photol_setup: lines 554-558 not ported (not run in the BOMEX reference)");
    }
    fastjx_set_data_from_config();
  }
  if ((pi_p != nullptr)) {
    const_pi = (*pi_p);
    const_pi_over_180 = (const_pi / 180.0);
    const_recip_pi_over_180 = (180.0 / const_pi);
    const_s2r = (((2.0 * const_pi)) / 86400.0);
  }
  if ((o3_mmr_vmr_p != nullptr)) const_o3_mmr_vmr = (*o3_mmr_vmr_p);
  if ((molemass_sulp_p != nullptr)) const_molemass_sulp = (*molemass_sulp_p);
  if ((molemass_nh42so4_p != nullptr)) const_molemass_nh42so4 = (*molemass_nh42so4_p);
  if ((molemass_air_p != nullptr)) const_molemass_air = (*molemass_air_p);
  if ((planet_radius_p != nullptr)) const_planet_radius = (*planet_radius_p);
  l_photol_config_available = true;
  photol_init_environ_req(error_code_ptr, &(*error_message_p), &(*error_routine_p));
  return;
}

}  // namespace lfric::physics::uk
