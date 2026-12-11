// ukca_aero_ctl (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_aero_ctl.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/um_stashcode_mod.hpp"
#include "physics/ukca/modules/ukca_d1_defs.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/ukca/modules/ukca_drydiam_field_mod.hpp"
#include "physics/ukca/modules/ukca_config_defs_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/ukca/modules/ukca_mode_tracer_maps_mod.hpp"
#include "physics/ukca/modules/ukca_mode_verbose_mod.hpp"
#include "physics/ukca/modules/ukca_cspecies.hpp"
#include "physics/ukca/modules/ukca_mode_diags_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_config_constants_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/ukca/modules/ukca_setup_indices.hpp"
#include "physics/ukca/modules/ukca_trop_hetchem_mod.hpp"
#include "physics/ukca/modules/ukca_environment_fields_mod.hpp"
#include "physics/ukca/modules/ukca_missing_data_mod.hpp"
#include "physics/um/modules/umprintmgr.hpp"
#include "physics/ukca/gen/ukca_check_radaer_coupling_mod.hpp"
#include "physics/ukca/gen/ukca_impc_scav.hpp"
#include "physics/ukca/gen/ukca_impc_scav_dust_mod.hpp"
#include "physics/ukca/gen/ukca_ddepaer_coeff_mod.hpp"
#include "physics/ukca/gen/ukca_ntp_mod.hpp"
#include "physics/ukca/gen/vectlib_mod.hpp"
#include "physics/ukca/gen/umprintmgr.hpp"
#include "physics/ukca/gen/ukca_mode_check_artefacts_mod.hpp"
#include "physics/ukca/gen/ukca_aero_step.hpp"
#include "physics/ukca/gen/umerf_mod.hpp"
#include "physics/ukca/gen/ukca_trop_hetchem.hpp"

namespace lfric::physics::uk {

// ukca_aero_ctl (ukca_aero_ctl.f90 lines 52-5003)
void ukca_aero_ctl(int i_month, int i_day_number, int i_hour, int i_minute, double dtc, int row_length, int rows, int model_levels, int n_chemistry_tracers, int n_mode_tracers, double* pres_p, double* temp_p, double* q_p, double* rh3d_p, double* rh3d_clr_p, double* p_bdrs_p, std::string* all_tracer_names_p, double* all_tracers_p, double* sea_ice_frac_p, double* z0m_p, double* u_s_p, double* drain_p, double* crain_p, double* dsnow_p, double* csnow_p, double* autoconv_p, double* accretion_p, double* rim_agg_p, double* rim_cry_p, double* land_fraction_p, int nbox, double* delso2_wet_h2o2_p, double* delso2_wet_o3_p, double* delso2_dry_oh_p, double* mode_diags_p, double* cloud_frac_p, double* cloud_liq_frac_p, double* cloud_liq_wat_p, double* z_half_alllevs_p, double* mass_p, double* zbl_p, int dryox_in_aer, int wetox_in_aer, ntp_type* all_ntp_p, int nseg, int* nbox_s_p, int* ncol_s_p, int* lbase_p, int stride_s) {
  using um_stashcode_mod::stashcode_glomap_sec;
  using ukca_d1_defs::n_mode_diags;
  using ukca_d1_defs::nukca_d1items;
  using ukca_d1_defs::ukcad1codes;
  using ukca_d1_defs::item1_mode_diags;
  using ukca_d1_defs::l_ukca_mode_diags;
  using ukca_d1_defs::item1_nitrate_diags;
  using ukca_d1_defs::itemn_nitrate_diags;
  using ukca_d1_defs::item1_dust3mode_diags;
  using ukca_d1_defs::itemn_dust3mode_diags;
  using ukca_d1_defs::item1_microplastic_diags;
  using ukca_d1_defs::itemn_microplastic_diags;
  const auto& rgas = planet_constants_mod::r;
  using ukca_drydiam_field_mod::drydiam;
  using ukca_config_defs_mod::nmax_mode_diags;
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::mode_nuc_sol;
  using ukca_mode_setup::mode_ait_sol;
  using ukca_mode_setup::mode_acc_sol;
  using ukca_mode_setup::mode_cor_sol;
  using ukca_mode_setup::mode_ait_insol;
  using ukca_mode_setup::mode_acc_insol;
  using ukca_mode_setup::mode_cor_insol;
  using ukca_mode_setup::mode_sup_insol;
  using ukca_mode_setup::cp_su;
  using ukca_mode_setup::cp_bc;
  using ukca_mode_setup::cp_oc;
  using ukca_mode_setup::cp_so;
  using ukca_mode_setup::cp_cl;
  using ukca_mode_setup::cp_du;
  using ukca_mode_setup::cp_no3;
  using ukca_mode_setup::cp_nh4;
  using ukca_mode_setup::cp_nn;
  using ukca_mode_setup::cp_mp;
  using ukca_mode_tracer_maps_mod::nmr_index;
  using ukca_mode_tracer_maps_mod::mmr_index;
  const auto& verbose = ukca_mode_verbose_mod::glob_verbose;
  using ukca_cspecies::n_h2so4;
  using ukca_cspecies::n_h2o2;
  using ukca_cspecies::n_so2;
  using ukca_cspecies::n_o3;
  using ukca_cspecies::n_sec_org;
  using ukca_cspecies::n_sec_org_i;
  using ukca_cspecies::n_hono2;
  using ukca_cspecies::n_nh3;
  using ukca_mode_diags_mod::l_ukca_cmip6_diags;
  using ukca_mode_diags_mod::l_ukca_pm_diags;
  using ukca_mode_diags_mod::mdwat_diag;
  using ukca_mode_diags_mod::wetdp_diag;
  using asad_mod::jpctr;
  using ukca_config_specification_mod::ukca_config;
  using ukca_config_specification_mod::glomap_config;
  using ukca_config_specification_mod::i_ukca_activation_arg;
  using ukca_config_specification_mod::i_ukca_activation_jones;
  using ukca_config_specification_mod::glomap_variables;
  using ukca_config_constants_mod::avogadro;
  using ukca_config_constants_mod::boltzmann;
  using ukca_constants::pi;
  using ukca_setup_indices::nbudaer;
  using ukca_setup_indices::mh2o2f;
  using ukca_setup_indices::mh2so4;
  using ukca_setup_indices::mm_gas;
  using ukca_setup_indices::mox;
  using ukca_setup_indices::msec_org;
  using ukca_setup_indices::msec_orgi;
  using ukca_setup_indices::msotwo;
  using ukca_setup_indices::mhno3;
  using ukca_setup_indices::mnh3;
  using ukca_setup_indices::nadvg;
  using ukca_setup_indices::nchemg;
  using ukca_setup_indices::ichem;
  using ukca_setup_indices::nmasagedsuintr52;
  using ukca_setup_indices::nmasagedbcintr52;
  using ukca_setup_indices::nmasagedocintr52;
  using ukca_setup_indices::nmasagedsointr52;
  using ukca_setup_indices::nmasagedduintr63;
  using ukca_setup_indices::nmasagedduintr74;
  using ukca_setup_indices::nmasagedduintr84;
  using ukca_setup_indices::nmasclprsuaitsol1;
  using ukca_setup_indices::nmasclprsuaccsol1;
  using ukca_setup_indices::nmasclprsucorsol1;
  using ukca_setup_indices::nmasclprsuaitsol2;
  using ukca_setup_indices::nmasclprsuaccsol2;
  using ukca_setup_indices::nmasclprsucorsol2;
  using ukca_setup_indices::nmascoagsuintr12;
  using ukca_setup_indices::nmascoagsuintr13;
  using ukca_setup_indices::nmascoagsuintr14;
  using ukca_setup_indices::nmascoagsuintr15;
  using ukca_setup_indices::nmascoagsuintr16;
  using ukca_setup_indices::nmascoagsuintr17;
  using ukca_setup_indices::nmascoagocintr12;
  using ukca_setup_indices::nmascoagocintr13;
  using ukca_setup_indices::nmascoagocintr14;
  using ukca_setup_indices::nmascoagocintr15;
  using ukca_setup_indices::nmascoagocintr16;
  using ukca_setup_indices::nmascoagocintr17;
  using ukca_setup_indices::nmascoagsointr12;
  using ukca_setup_indices::nmascoagsointr13;
  using ukca_setup_indices::nmascoagsointr14;
  using ukca_setup_indices::nmascoagsointr15;
  using ukca_setup_indices::nmascoagsointr16;
  using ukca_setup_indices::nmascoagsointr17;
  using ukca_setup_indices::nmascoagsuintr23;
  using ukca_setup_indices::nmascoagsuintr24;
  using ukca_setup_indices::nmascoagbcintr23;
  using ukca_setup_indices::nmascoagbcintr24;
  using ukca_setup_indices::nmascoagocintr23;
  using ukca_setup_indices::nmascoagocintr24;
  using ukca_setup_indices::nmascoagsointr23;
  using ukca_setup_indices::nmascoagsointr24;
  using ukca_setup_indices::nmascoagsuintr34;
  using ukca_setup_indices::nmascoagbcintr34;
  using ukca_setup_indices::nmascoagocintr34;
  using ukca_setup_indices::nmascoagssintr34;
  using ukca_setup_indices::nmascoagsointr34;
  using ukca_setup_indices::nmascoagduintr34;
  using ukca_setup_indices::nmascoagbcintr53;
  using ukca_setup_indices::nmascoagocintr53;
  using ukca_setup_indices::nmascoagbcintr54;
  using ukca_setup_indices::nmascoagocintr54;
  using ukca_setup_indices::nmascoagduintr64;
  using ukca_setup_indices::nmascondsunucsol;
  using ukca_setup_indices::nmascondsuaitsol;
  using ukca_setup_indices::nmascondsuaccsol;
  using ukca_setup_indices::nmascondsucorsol;
  using ukca_setup_indices::nmascondsuaitins;
  using ukca_setup_indices::nmascondsuaccins;
  using ukca_setup_indices::nmascondsucorins;
  using ukca_setup_indices::nmascondocnucsol;
  using ukca_setup_indices::nmascondocaitsol;
  using ukca_setup_indices::nmascondocaccsol;
  using ukca_setup_indices::nmascondoccorsol;
  using ukca_setup_indices::nmascondocaitins;
  using ukca_setup_indices::nmascondocaccins;
  using ukca_setup_indices::nmascondoccorins;
  using ukca_setup_indices::nmascondocinucsol;
  using ukca_setup_indices::nmascondociaitsol;
  using ukca_setup_indices::nmascondociaccsol;
  using ukca_setup_indices::nmascondocicorsol;
  using ukca_setup_indices::nmascondociaitins;
  using ukca_setup_indices::nmascondsonucsol;
  using ukca_setup_indices::nmascondsoaitsol;
  using ukca_setup_indices::nmascondsoaccsol;
  using ukca_setup_indices::nmascondsocorsol;
  using ukca_setup_indices::nmascondsoaitins;
  using ukca_setup_indices::nmascondsoaccins;
  using ukca_setup_indices::nmascondsocorins;
  using ukca_setup_indices::nmasddepsunucsol;
  using ukca_setup_indices::nmasddepsuaitsol;
  using ukca_setup_indices::nmasddepsuaccsol;
  using ukca_setup_indices::nmasddepsucorsol;
  using ukca_setup_indices::nmasddepssaccsol;
  using ukca_setup_indices::nmasddepsscorsol;
  using ukca_setup_indices::nmasddepbcaitsol;
  using ukca_setup_indices::nmasddepbcaccsol;
  using ukca_setup_indices::nmasddepbccorsol;
  using ukca_setup_indices::nmasddepbcaitins;
  using ukca_setup_indices::nmasddepocnucsol;
  using ukca_setup_indices::nmasddepocaitsol;
  using ukca_setup_indices::nmasddepocaccsol;
  using ukca_setup_indices::nmasddepoccorsol;
  using ukca_setup_indices::nmasddepocaitins;
  using ukca_setup_indices::nmasddepsonucsol;
  using ukca_setup_indices::nmasddepsoaitsol;
  using ukca_setup_indices::nmasddepsoaccsol;
  using ukca_setup_indices::nmasddepsocorsol;
  using ukca_setup_indices::nmasddepduaccsol;
  using ukca_setup_indices::nmasddepducorsol;
  using ukca_setup_indices::nmasddepduaccins;
  using ukca_setup_indices::nmasddepducorins;
  using ukca_setup_indices::nmasimscssaccsol;
  using ukca_setup_indices::nmasimscocaitsol;
  using ukca_setup_indices::nmasimscsscorsol;
  using ukca_setup_indices::nmasimscbcaitsol;
  using ukca_setup_indices::nmasimscbcaccsol;
  using ukca_setup_indices::nmasimscsunucsol;
  using ukca_setup_indices::nmasimscsuaitsol;
  using ukca_setup_indices::nmasimscsuaccsol;
  using ukca_setup_indices::nmasimscsucorsol;
  using ukca_setup_indices::nmasimscbccorsol;
  using ukca_setup_indices::nmasimscbcaitins;
  using ukca_setup_indices::nmasimscocnucsol;
  using ukca_setup_indices::nmasimscocaccsol;
  using ukca_setup_indices::nmasimscoccorsol;
  using ukca_setup_indices::nmasimscocaitins;
  using ukca_setup_indices::nmasimscsonucsol;
  using ukca_setup_indices::nmasimscsoaitsol;
  using ukca_setup_indices::nmasimscsoaccsol;
  using ukca_setup_indices::nmasimscsocorsol;
  using ukca_setup_indices::nmasimscduaccsol;
  using ukca_setup_indices::nmasimscducorsol;
  using ukca_setup_indices::nmasimscduaccins;
  using ukca_setup_indices::nmasimscducorins;
  using ukca_setup_indices::nmasmergsuintr12;
  using ukca_setup_indices::nmasmergocintr12;
  using ukca_setup_indices::nmasmergsointr12;
  using ukca_setup_indices::nmasmergsuintr23;
  using ukca_setup_indices::nmasmergbcintr23;
  using ukca_setup_indices::nmasmergocintr23;
  using ukca_setup_indices::nmasmergsointr23;
  using ukca_setup_indices::nmasmergsuintr34;
  using ukca_setup_indices::nmasmergbcintr34;
  using ukca_setup_indices::nmasmergocintr34;
  using ukca_setup_indices::nmasmergssintr34;
  using ukca_setup_indices::nmasmergduintr34;
  using ukca_setup_indices::nmasmergsointr34;
  using ukca_setup_indices::nmasnuclsunucsol;
  using ukca_setup_indices::nmasnuscsunucsol;
  using ukca_setup_indices::nmasnuscsuaitsol;
  using ukca_setup_indices::nmasnuscsuaccsol;
  using ukca_setup_indices::nmasnuscsucorsol;
  using ukca_setup_indices::nmasnuscssaccsol;
  using ukca_setup_indices::nmasnuscsscorsol;
  using ukca_setup_indices::nmasnuscbcaitsol;
  using ukca_setup_indices::nmasnuscbcaccsol;
  using ukca_setup_indices::nmasnuscbccorsol;
  using ukca_setup_indices::nmasnuscbcaitins;
  using ukca_setup_indices::nmasnuscocnucsol;
  using ukca_setup_indices::nmasnuscocaitsol;
  using ukca_setup_indices::nmasnuscocaccsol;
  using ukca_setup_indices::nmasnuscoccorsol;
  using ukca_setup_indices::nmasnuscocaitins;
  using ukca_setup_indices::nmasnuscsonucsol;
  using ukca_setup_indices::nmasnuscsoaitsol;
  using ukca_setup_indices::nmasnuscsoaccsol;
  using ukca_setup_indices::nmasnuscsocorsol;
  using ukca_setup_indices::nmasnuscduaccsol;
  using ukca_setup_indices::nmasnuscducorsol;
  using ukca_setup_indices::nmasnuscduaccins;
  using ukca_setup_indices::nmasnuscducorins;
  using ukca_setup_indices::nmasprocsuintr23;
  using ukca_setup_indices::nmasprocbcintr23;
  using ukca_setup_indices::nmasprococintr23;
  using ukca_setup_indices::nmasprocsointr23;
  using ukca_setup_indices::nmasprimntaitsol;
  using ukca_setup_indices::nmasprimntaccsol;
  using ukca_setup_indices::nmasprimntcorsol;
  using ukca_setup_indices::nmasprimnhaitsol;
  using ukca_setup_indices::nmasprimnhaccsol;
  using ukca_setup_indices::nmasprimnhcorsol;
  using ukca_setup_indices::nmascondnnaccsol;
  using ukca_setup_indices::nmascondnncorsol;
  using ukca_setup_indices::nmasddepntaitsol;
  using ukca_setup_indices::nmasddepntaccsol;
  using ukca_setup_indices::nmasddepntcorsol;
  using ukca_setup_indices::nmasddepnhaitsol;
  using ukca_setup_indices::nmasddepnhaccsol;
  using ukca_setup_indices::nmasddepnhcorsol;
  using ukca_setup_indices::nmasddepnnaccsol;
  using ukca_setup_indices::nmasddepnncorsol;
  using ukca_setup_indices::nmasnuscntaitsol;
  using ukca_setup_indices::nmasnuscntaccsol;
  using ukca_setup_indices::nmasnuscntcorsol;
  using ukca_setup_indices::nmasnuscnhaitsol;
  using ukca_setup_indices::nmasnuscnhaccsol;
  using ukca_setup_indices::nmasnuscnhcorsol;
  using ukca_setup_indices::nmasnuscnnaccsol;
  using ukca_setup_indices::nmasnuscnncorsol;
  using ukca_setup_indices::nmasimscntaitsol;
  using ukca_setup_indices::nmasimscntaccsol;
  using ukca_setup_indices::nmasimscntcorsol;
  using ukca_setup_indices::nmasimscnhaitsol;
  using ukca_setup_indices::nmasimscnhaccsol;
  using ukca_setup_indices::nmasimscnhcorsol;
  using ukca_setup_indices::nmasimscnnaccsol;
  using ukca_setup_indices::nmasimscnncorsol;
  using ukca_setup_indices::nmascoagntintr23;
  using ukca_setup_indices::nmascoagnhintr23;
  using ukca_setup_indices::nmascoagntintr24;
  using ukca_setup_indices::nmascoagnhintr24;
  using ukca_setup_indices::nmascoagntintr34;
  using ukca_setup_indices::nmascoagnhintr34;
  using ukca_setup_indices::nmascoagnnintr34;
  using ukca_setup_indices::nmasmergntintr23;
  using ukca_setup_indices::nmasmergnhintr23;
  using ukca_setup_indices::nmasmergntintr34;
  using ukca_setup_indices::nmasmergnhintr34;
  using ukca_setup_indices::nmasmergnnintr34;
  using ukca_setup_indices::nmasprocntintr23;
  using ukca_setup_indices::nmasprocnhintr23;
  using ukca_setup_indices::nmasddepdusupins;
  using ukca_setup_indices::nmasnuscdusupins;
  using ukca_setup_indices::nmasimscdusupins;
  using ukca_setup_indices::nmascondsusupins;
  using ukca_setup_indices::nmascondocsupins;
  using ukca_setup_indices::nmascondsosupins;
  using ukca_setup_indices::nmascoagsuintr18;
  using ukca_setup_indices::nmascoagocintr18;
  using ukca_setup_indices::nmascoagsointr18;
  using ukca_setup_indices::nmasddepmpaitins;
  using ukca_setup_indices::nmasddepmpaccins;
  using ukca_setup_indices::nmasddepmpcorins;
  using ukca_setup_indices::nmasddepmpaitsol;
  using ukca_setup_indices::nmasddepmpaccsol;
  using ukca_setup_indices::nmasddepmpcorsol;
  using ukca_setup_indices::nmasddepmpsupins;
  using ukca_setup_indices::nmasnuscmpsupins;
  using ukca_setup_indices::nmasnuscmpaitins;
  using ukca_setup_indices::nmasnuscmpaccins;
  using ukca_setup_indices::nmasnuscmpcorins;
  using ukca_setup_indices::nmasnuscmpaitsol;
  using ukca_setup_indices::nmasnuscmpaccsol;
  using ukca_setup_indices::nmasnuscmpcorsol;
  using ukca_setup_indices::nmasimscmpaitins;
  using ukca_setup_indices::nmasimscmpaccins;
  using ukca_setup_indices::nmasimscmpcorins;
  using ukca_setup_indices::nmasimscmpaitsol;
  using ukca_setup_indices::nmasimscmpaccsol;
  using ukca_setup_indices::nmasimscmpcorsol;
  using ukca_setup_indices::nmasimscmpsupins;
  using ukca_setup_indices::nmasagedmpintr84;
  using ukca_setup_indices::nmasprocmpintr23;
  using ukca_setup_indices::nmascoagmpintr23;
  using ukca_setup_indices::nmascoagmpintr24;
  using ukca_setup_indices::nmascoagmpintr34;
  using ukca_setup_indices::nmascoagmpintr53;
  using ukca_setup_indices::nmascoagmpintr54;
  using ukca_setup_indices::nmascoagmpintr64;
  using ukca_setup_indices::nmasmergmpintr23;
  using ukca_setup_indices::nmasmergmpintr34;
  using ukca_setup_indices::nmasagedmpintr52;
  using ukca_setup_indices::nmasagedmpintr63;
  using ukca_setup_indices::nmasagedmpintr74;
  using ukca_trop_hetchem_mod::ihet_n2o5;
  using ukca_trop_hetchem_mod::ihet_ho2_ho2;
  using ukca_environment_fields_mod::lscat_zhang;
  using ukca_missing_data_mod::rmdi;
  using ukca_missing_data_mod::imdi;
  using umprintmgr::ummessage;
  V3<double> pres{pres_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> temp{temp_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> q{q_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> rh3d{rh3d_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> rh3d_clr{rh3d_clr_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> p_bdrs{p_bdrs_p, 1, (row_length), 1, (rows), 0, (model_levels) - (0) + 1};
  V1<std::string> all_tracer_names{all_tracer_names_p, 1};
  V4<double> all_tracers{all_tracers_p, 1, (row_length), 1, (rows), 1, (model_levels), 1, ((n_chemistry_tracers + n_mode_tracers))};
  V2<double> sea_ice_frac{sea_ice_frac_p, 1, (row_length), 1, (rows)};
  V2<double> z0m{z0m_p, 1, (row_length), 1, (rows)};
  V2<double> u_s{u_s_p, 1, (row_length), 1, (rows)};
  V3<double> drain{drain_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> crain{crain_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> dsnow{dsnow_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> csnow{csnow_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> autoconv{autoconv_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> accretion{accretion_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> rim_agg{rim_agg_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> rim_cry{rim_cry_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V2<double> land_fraction{land_fraction_p, 1, (row_length), 1, (rows)};
  V3<double> delso2_wet_h2o2{delso2_wet_h2o2_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> delso2_wet_o3{delso2_wet_o3_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> delso2_dry_oh{delso2_dry_oh_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V4<double> mode_diags{mode_diags_p, 1, (row_length), 1, (rows), 1, (model_levels), 1, (n_mode_diags)};
  V3<double> cloud_frac{cloud_frac_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> cloud_liq_frac{cloud_liq_frac_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> cloud_liq_wat{cloud_liq_wat_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> z_half_alllevs{z_half_alllevs_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (model_levels) - (1) + 1};
  V3<double> mass{mass_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V2<double> zbl{zbl_p, 1, (row_length), 1, (rows)};
  V1<ntp_type> all_ntp{all_ntp_p, 1};
  V1<int> nbox_s{nbox_s_p, 1};
  V1<int> ncol_s{ncol_s_p, 1};
  V1<int> lbase{lbase_p, 1};
  const int nhet = 2;
  const int sedi_on = 1;
  const int iso2wetoxbyo3 = 1;
  const int icoag = 1;
  const int imerge = 2;
  const int ifuchs = 2;
  const int idcmfp = 2;
  const int icondiam = 2;
  const int i_nuc_method = 2;
  const int iddepaer = 2;
  const int checkmd_nd = 1;
  const int intraoff = 0;
  const int interoff = 0;
  const int idustems = 0;
  const double ma = 4.78e-26;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_AERO_CTL";
  [[maybe_unused]] V2<lg> component;
  [[maybe_unused]] V1<double> ddplim0;
  [[maybe_unused]] V1<double> ddplim1;
  [[maybe_unused]] V2<double> mfrac_0;
  [[maybe_unused]] V1<double> mlo;
  [[maybe_unused]] V1<double> mm;
  [[maybe_unused]] V1<double> mmid;
  [[maybe_unused]] V1<lg> mode;
  [[maybe_unused]] V1<int> modesol;
  [[maybe_unused]] V1<int> mode_choice;
  [[maybe_unused]] int* ncp = nullptr;
  [[maybe_unused]] V1<double> num_eps;
  [[maybe_unused]] V1<double> sigmag;
  [[maybe_unused]] int lb = uninit_value<int>();
  [[maybe_unused]] int ncs = uninit_value<int>();
  [[maybe_unused]] int nbs = uninit_value<int>();
  [[maybe_unused]] int ik = uninit_value<int>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int tid_omp = uninit_value<int>();
  [[maybe_unused]] A3<double> a3d_tmp(1, row_length, 1, rows, 1, model_levels);
  [[maybe_unused]] int nmts = uninit_value<int>();
  [[maybe_unused]] int nzts = uninit_value<int>();
  [[maybe_unused]] int iextra_checks = uninit_value<int>();
  [[maybe_unused]] int rainout_on = uninit_value<int>();
  [[maybe_unused]] int imscav_on = uninit_value<int>();
  [[maybe_unused]] int wetox_on = uninit_value<int>();
  [[maybe_unused]] int ddepaer_on = uninit_value<int>();
  [[maybe_unused]] int cond_on = uninit_value<int>();
  [[maybe_unused]] int nucl_on = uninit_value<int>();
  [[maybe_unused]] int bln_on = uninit_value<int>();
  [[maybe_unused]] int fine_no3_prod_on = uninit_value<int>();
  [[maybe_unused]] int coarse_no3_prod_on = uninit_value<int>();
  [[maybe_unused]] int coag_on = uninit_value<int>();
  [[maybe_unused]] int ibln = uninit_value<int>();
  [[maybe_unused]] int iactmethod = uninit_value<int>();
  [[maybe_unused]] int inucscav = uninit_value<int>();
  [[maybe_unused]] int verbose_local = uninit_value<int>();
  [[maybe_unused]] double dp0 = uninit_value<double>();
  [[maybe_unused]] double dtm = uninit_value<double>();
  [[maybe_unused]] double dtz = uninit_value<double>();
  [[maybe_unused]] A1<double> y(1, nmodes);
  [[maybe_unused]] double mm_da = uninit_value<double>();
  [[maybe_unused]] double hno3_uptake_coeff = uninit_value<double>();
  [[maybe_unused]] A2<double> mdtmin(1, nmodes, 1, nseg);
  [[maybe_unused]] int field_size = uninit_value<int>();
  [[maybe_unused]] int field_size3d = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int n = uninit_value<int>();
  [[maybe_unused]] int jl = uninit_value<int>();
  [[maybe_unused]] int jl2 = uninit_value<int>();
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] int icp = uninit_value<int>();
  [[maybe_unused]] int n_reqd_tracers = uninit_value<int>();
  [[maybe_unused]] int itra = uninit_value<int>();
  [[maybe_unused]] int iaer = uninit_value<int>();
  [[maybe_unused]] double scale_delso2 = uninit_value<double>();
  [[maybe_unused]] double act = uninit_value<double>();
  [[maybe_unused]] lg lcvrainout = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_dust_mp_slinn_impc_scav = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] static A1<lg> mode_tracer_debug;
  std::string cmessage;
  [[maybe_unused]] lg logic = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg logic1 = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg logic2 = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  static lg firstcall = true;
  [[maybe_unused]] A4<int> n_merge_3d(1, row_length, 1, rows, 1, model_levels, 1, nmodes);
  [[maybe_unused]] A1<int> sum_nbadmdt(1, nmodes);
  [[maybe_unused]] A4<int> nbadmdt_3d(1, row_length, 1, rows, 1, model_levels, 1, nmodes);
  [[maybe_unused]] int jv = uninit_value<int>();
  [[maybe_unused]] int ifirst = uninit_value<int>();
  [[maybe_unused]] int i_mode_act_method = uninit_value<int>();
  [[maybe_unused]] double root2 = uninit_value<double>();
  [[maybe_unused]] A1<double> log_sigmag(1, nmodes);
  [[maybe_unused]] int i_start = uninit_value<int>();
  [[maybe_unused]] int i_start_cp = uninit_value<int>();
  [[maybe_unused]] int i_end = uninit_value<int>();
  [[maybe_unused]] int i_end_cp = uninit_value<int>();
  [[maybe_unused]] A1<int> nbs_index(0, nmodes);
  [[maybe_unused]] A1<int> seg_iarr(1, nbox);
  [[maybe_unused]] A1<int> seg_ilscat(1, nbox);
  [[maybe_unused]] A1<int> seg_jlabove(1, nbox);
  [[maybe_unused]] A1<int> seg_karr(1, nbox);
  [[maybe_unused]] A1<int> seg_larr(1, nbox);
  [[maybe_unused]] A1<int> seg_lday(1, nbox);
  [[maybe_unused]] A1<int> seg_n_merge_1d(1, (nbox * nmodes));
  [[maybe_unused]] A1<int> seg_nbadmdt(1, (nbox * nmodes));
  [[maybe_unused]] A1<double> seg_aird(1, nbox);
  [[maybe_unused]] A1<double> seg_airdm3(1, nbox);
  [[maybe_unused]] A1<double> seg_autoconv1d(1, nbox);
  [[maybe_unused]] A1<double> seg_bud_aer_mas(1, (nbox * ((nbudaer + 1))));
  [[maybe_unused]] A1<double> seg_ccn_1(1, nbox);
  [[maybe_unused]] A1<double> seg_ccn_2(1, nbox);
  [[maybe_unused]] A1<double> seg_ccn_3(1, nbox);
  [[maybe_unused]] A1<double> seg_ccn_4(1, nbox);
  [[maybe_unused]] A1<double> seg_ccn_5(1, nbox);
  [[maybe_unused]] A1<double> seg_cdn(1, nbox);
  [[maybe_unused]] A1<double> seg_clf(1, nbox);
  [[maybe_unused]] A1<double> seg_clwc(1, nbox);
  [[maybe_unused]] A1<double> seg_cn_3nm(1, nbox);
  [[maybe_unused]] A1<double> seg_craing(1, nbox);
  [[maybe_unused]] A1<double> seg_craing_up(1, nbox);
  [[maybe_unused]] A1<double> seg_csnowg(1, nbox);
  [[maybe_unused]] A1<double> seg_delso2(1, nbox);
  [[maybe_unused]] A1<double> seg_delso2_2(1, nbox);
  [[maybe_unused]] A1<double> seg_draing(1, nbox);
  [[maybe_unused]] A1<double> seg_drydp(1, (nbox * nmodes));
  [[maybe_unused]] A1<double> seg_dsnowg(1, nbox);
  [[maybe_unused]] A1<double> seg_dvisc(1, nbox);
  [[maybe_unused]] A1<double> seg_dvol(1, (nbox * nmodes));
  [[maybe_unused]] A1<double> seg_erf_arg(1, nbox);
  [[maybe_unused]] A1<double> seg_erfterm(1, nbox);
  [[maybe_unused]] A1<double> seg_fac(1, nbox);
  [[maybe_unused]] A1<double> seg_fconv_conv(1, nbox);
  [[maybe_unused]] A1<double> seg_height(1, nbox);
  [[maybe_unused]] A1<double> seg_het_rates(1, (nbox * nhet));
  [[maybe_unused]] A1<double> seg_htpblg(1, nbox);
  [[maybe_unused]] A1<double> seg_land_frac(1, nbox);
  [[maybe_unused]] A1<double> seg_lowcloud(1, nbox);
  [[maybe_unused]] A1<double> seg_lwc(1, nbox);
  [[maybe_unused]] A1<double> seg_md(1, ((nbox * nmodes) * glomap_variables.ncp));
  [[maybe_unused]] A1<double> seg_mdt(1, (nbox * nmodes));
  [[maybe_unused]] A1<double> seg_mdtfixflag(1, (nbox * nmodes));
  [[maybe_unused]] A1<double> seg_mdtfixsink(1, (nbox * nmodes));
  [[maybe_unused]] A1<double> seg_mdwat(1, (nbox * nmodes));
  [[maybe_unused]] A1<double> seg_mfpa(1, nbox);
  [[maybe_unused]] A1<double> seg_nd(1, (nbox * nmodes));
  [[maybe_unused]] A1<double> seg_plower(1, nbox);
  [[maybe_unused]] A1<double> seg_pmid(1, nbox);
  [[maybe_unused]] A1<double> seg_pupper(1, nbox);
  [[maybe_unused]] A1<double> seg_pvol(1, ((nbox * nmodes) * glomap_variables.ncp));
  [[maybe_unused]] A1<double> seg_pvol_wat(1, (nbox * nmodes));
  [[maybe_unused]] A1<double> seg_rh(1, nbox);
  [[maybe_unused]] A1<double> seg_rh_clr(1, nbox);
  [[maybe_unused]] A1<double> seg_rhoa(1, nbox);
  [[maybe_unused]] A1<double> seg_rhopar(1, (nbox * nmodes));
  [[maybe_unused]] A1<double> seg_s(1, nbox);
  [[maybe_unused]] A1<double> seg_s0(1, (nbox * nadvg));
  [[maybe_unused]] A1<double> seg_s0_dot_condensable(1, (nbox * nchemg));
  [[maybe_unused]] A1<double> seg_sarea(1, (nbox * nmodes));
  [[maybe_unused]] A1<double> seg_seaice(1, nbox);
  [[maybe_unused]] A1<double> seg_sm(1, nbox);
  [[maybe_unused]] A1<double> seg_surtp(1, nbox);
  [[maybe_unused]] A1<double> seg_t(1, nbox);
  [[maybe_unused]] A1<double> seg_tr_rs(1, nbox);
  [[maybe_unused]] A1<double> seg_tsqrt(1, nbox);
  [[maybe_unused]] A1<double> seg_ustr(1, nbox);
  [[maybe_unused]] A1<double> seg_v1d_tmp(1, nbox);
  [[maybe_unused]] A1<double> seg_vba(1, nbox);
  [[maybe_unused]] A1<double> seg_vconc(1, (nbox * nmodes));
  [[maybe_unused]] A1<double> seg_vfac(1, nbox);
  [[maybe_unused]] A1<double> seg_wetdp(1, (nbox * nmodes));
  [[maybe_unused]] A1<double> seg_wvol(1, (nbox * nmodes));
  [[maybe_unused]] A1<double> seg_zh2o2(1, nbox);
  [[maybe_unused]] A1<double> seg_zho2(1, nbox);
  [[maybe_unused]] A1<double> seg_znotg(1, nbox);
  [[maybe_unused]] A1<double> seg_zo3(1, nbox);
  [[maybe_unused]] int errcode = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  component = glomap_variables.component.view();
  ddplim0 = glomap_variables.ddplim0.view();
  ddplim1 = glomap_variables.ddplim1.view();
  mfrac_0 = glomap_variables.mfrac_0.view();
  mlo = glomap_variables.mlo.view();
  mm = glomap_variables.mm.view();
  mmid = glomap_variables.mmid.view();
  mode = glomap_variables.mode.view();
  modesol = glomap_variables.modesol.view();
  mode_choice = glomap_variables.mode_choice.view();
  ncp = &glomap_variables.ncp;
  num_eps = glomap_variables.num_eps.view();
  sigmag = glomap_variables.sigmag.view();
  root2 = std::sqrt(2.0);
  if (glomap_config.l_ukca_radaer) {
    ukca_check_radaer_coupling(ptr(all_ntp));
  }
  mm_da = ((avogadro * boltzmann) / rgas);
  verbose_local = 0;
  ibln = glomap_config.i_mode_bln_param_method;
  ukca_mode_imscavcoff(verbose);
  if ((verbose >= 2)) {
    throw std::runtime_error("ukca_aero_ctl: lines 787-802 not ported (not run in the BOMEX reference)");
  }
  if ((firstcall && (verbose > 0))) {
    throw std::runtime_error("ukca_aero_ctl: lines 808-828 not ported (not run in the BOMEX reference)");
  }
  if (glomap_config.l_ddepaer) {
    ddepaer_on = 1;
  } else {
    ddepaer_on = 0;
  }
  if ((firstcall && (verbose > 0))) {
    throw std::runtime_error("ukca_aero_ctl: lines 838-840 not ported (not run in the BOMEX reference)");
  }
  if (glomap_config.l_aero_rainout) {
    rainout_on = 1;
  } else {
    rainout_on = 0;
  }
  if (glomap_config.l_impc_scav) {
    imscav_on = 1;
  } else {
    imscav_on = 0;
  }
  if ((firstcall && (verbose > 0))) {
    throw std::runtime_error("ukca_aero_ctl: lines 856-861 not ported (not run in the BOMEX reference)");
  }
  inucscav = glomap_config.i_mode_nucscav;
  if ((firstcall && (verbose > 0))) {
    throw std::runtime_error("ukca_aero_ctl: lines 867-869 not ported (not run in the BOMEX reference)");
  }
  lcvrainout = glomap_config.l_cv_rainout;
  if ((firstcall && (verbose > 0))) {
    throw std::runtime_error("ukca_aero_ctl: lines 875-877 not ported (not run in the BOMEX reference)");
  }
  l_dust_mp_slinn_impc_scav = glomap_config.l_dust_mp_slinn_impc_scav;
  if ((firstcall && (verbose > 0))) {
    throw std::runtime_error("ukca_aero_ctl: lines 884-886 not ported (not run in the BOMEX reference)");
  }
  if (l_dust_mp_slinn_impc_scav) ukca_impc_scav_dust_init(verbose);
  iextra_checks = 2;
  nmts = 1;
  if (((glomap_config.i_mode_setup == 6) && (!glomap_config.l_dust_mp_ageing))) {
    nmts = 0;
  }
  nzts = glomap_config.i_mode_nzts;
  if ((firstcall && (verbose > 0))) {
    throw std::runtime_error("ukca_aero_ctl: lines 919-921 not ported (not run in the BOMEX reference)");
  }
  i_mode_act_method = 1;
  if ((firstcall && (verbose > 0))) {
    throw std::runtime_error("ukca_aero_ctl: lines 926-927 not ported (not run in the BOMEX reference)");
  }
  iactmethod = i_mode_act_method;
  if ((firstcall && (verbose > 0))) {
    throw std::runtime_error("ukca_aero_ctl: lines 933-935 not ported (not run in the BOMEX reference)");
  }
  act = rmdi;
  if ((std::abs((glomap_config.mode_activation_dryr - rmdi)) < std::numeric_limits<double>::epsilon())) {
    if ((ichem == 1)) {
      throw std::runtime_error("ukca_aero_ctl: lines 942-946 not ported (not run in the BOMEX reference)");
    }
  } else {
    act = (glomap_config.mode_activation_dryr * 1.0e-9);
  }
  if ((std::abs(glomap_config.mode_incld_so2_rfrac) < std::numeric_limits<double>::epsilon())) {
    throw std::runtime_error("ukca_aero_ctl: lines 954-956 not ported (not run in the BOMEX reference)");
  }
  scale_delso2 = (1.0 - glomap_config.mode_incld_so2_rfrac);
  if ((firstcall && (verbose > 0))) {
    throw std::runtime_error("ukca_aero_ctl: lines 963-968 not ported (not run in the BOMEX reference)");
  }
  if (glomap_config.l_mode_bhn_on) {
    nucl_on = 1;
  } else {
    nucl_on = 0;
  }
  if (glomap_config.l_mode_bln_on) {
    bln_on = 1;
  } else {
    bln_on = 0;
  }
  if ((ichem == 1)) {
    wetox_on = 1;
    cond_on = 1;
    coag_on = 1;
  } else {
    wetox_on = 0;
    cond_on = 0;
    coag_on = 0;
  }
  if ((firstcall && (verbose > 0))) {
    throw std::runtime_error("ukca_aero_ctl: lines 999-1002 not ported (not run in the BOMEX reference)");
  }
  hno3_uptake_coeff = glomap_config.hno3_uptake_coeff;
  if ((glomap_config.l_no3_prod_in_aero_step && glomap_config.l_ukca_fine_no3_prod)) {
    fine_no3_prod_on = 1;
  } else {
    fine_no3_prod_on = 0;
  }
  if ((glomap_config.l_no3_prod_in_aero_step && glomap_config.l_ukca_coarse_no3_prod)) {
    coarse_no3_prod_on = 1;
  } else {
    coarse_no3_prod_on = 0;
  }
  if ((firstcall && (verbose > 0))) {
    throw std::runtime_error("ukca_aero_ctl: lines 1020-1025 not ported (not run in the BOMEX reference)");
  }
  dtm = (dtc / fmax2(static_cast<double>(nmts), 1.0));
  dtz = (dtm / static_cast<double>(nzts));
  field_size = (row_length * rows);
  field_size3d = (field_size * model_levels);
  if (firstcall) {
    mode_tracer_debug = A1<lg>(1, n_mode_tracers);
    for (int _i1 = mode_tracer_debug.lb(1); _i1 <= mode_tracer_debug.ub(1); ++_i1)
      mode_tracer_debug(_i1) = true;
  }
  if ((verbose > 1)) {
    throw std::runtime_error("ukca_aero_ctl: lines 1041-1176 not ported (not run in the BOMEX reference)");
  }
  n_reqd_tracers = 0;
  { const int _e2 = nmodes;
  for (imode = 1; imode <= _e2; ++imode) {
    { const int _e3 = (*ncp);
    for (icp = 1; icp <= _e3; ++icp) {
      if (component(imode, icp)) n_reqd_tracers = (n_reqd_tracers + 1);
    } }
  } }
  n_reqd_tracers = (n_reqd_tracers + [&]() { int _sum5 = 0; for (int _i4 = mode_choice.lb(1); _i4 <= mode_choice.ub(1); ++_i4)  _sum5 += (mode_choice(_i4)); return _sum5; }());
  if (firstcall) {
    if ((n_mode_tracers > n_reqd_tracers)) {
      throw std::runtime_error("ukca_aero_ctl: lines 1193-1197 not ported (not run in the BOMEX reference)");
    }
    if ((n_mode_tracers < n_reqd_tracers)) {
      throw std::runtime_error("ukca_aero_ctl: lines 1200-1204 not ported (not run in the BOMEX reference)");
    }
    ifirst = (jpctr + 1);
    if ((verbose > 0)) {
      throw std::runtime_error("ukca_aero_ctl: lines 1212-1215 not ported (not run in the BOMEX reference)");
    }
    { const int _e6 = nmodes;
    for (imode = 1; imode <= _e6; ++imode) {
      if (mode(imode)) {
        itra = ((nmr_index(imode) - ifirst) + 1);
        icp = 0;
        if ((verbose > 0)) {
          throw std::runtime_error("ukca_aero_ctl: lines 1222-1223 not ported (not run in the BOMEX reference)");
        }
        if (((itra <= 0) || (itra > n_mode_tracers))) {
          throw std::runtime_error("ukca_aero_ctl: lines 1226-1231 not ported (not run in the BOMEX reference)");
        }
        { const int _e7 = (*ncp);
        for (icp = 1; icp <= _e7; ++icp) {
          if (component(imode, icp)) {
            itra = ((mmr_index(imode, icp) - ifirst) + 1);
            if ((verbose > 0)) {
              throw std::runtime_error("ukca_aero_ctl: lines 1237-1239 not ported (not run in the BOMEX reference)");
            }
            if (((itra < 0) || (itra > n_mode_tracers))) {
              throw std::runtime_error("ukca_aero_ctl: lines 1242-1247 not ported (not run in the BOMEX reference)");
            }
          }
        } }
      }
    } }
    set_ddepaer_coeff(glomap_config.l_improve_aero_drydep);
  }
  i = name2ntpindex(std::string("surfarea  "));
  for (int _i10 = all_ntp(i).data_3d.lb(3); _i10 <= all_ntp(i).data_3d.ub(3); ++_i10)
    for (int _i9 = all_ntp(i).data_3d.lb(2); _i9 <= all_ntp(i).data_3d.ub(2); ++_i9)
      for (int _i8 = all_ntp(i).data_3d.lb(1); _i8 <= all_ntp(i).data_3d.ub(1); ++_i8)
        all_ntp(i).data_3d(_i8, _i9, _i10) = 0.0;
  for (int _i14 = 1; _i14 <= nmodes; ++_i14)
    for (int _i13 = 1; _i13 <= model_levels; ++_i13)
      for (int _i12 = 1; _i12 <= rows; ++_i12)
        for (int _i11 = 1; _i11 <= row_length; ++_i11)
          n_merge_3d(_i11, _i12, _i13, _i14) = 0;
  for (int _i17 = 1; _i17 <= model_levels; ++_i17)
    for (int _i16 = 1; _i16 <= rows; ++_i16)
      for (int _i15 = 1; _i15 <= row_length; ++_i15)
        a3d_tmp(_i15, _i16, _i17) = (((autoconv(_i15, _i16, _i17) + accretion(_i15, _i16, _i17)) + rim_agg(_i15, _i16, _i17)) + rim_cry(_i15, _i16, _i17));
  for (int _i21 = 1; _i21 <= nmodes; ++_i21)
    for (int _i20 = 1; _i20 <= model_levels; ++_i20)
      for (int _i19 = 1; _i19 <= rows; ++_i19)
        for (int _i18 = 1; _i18 <= row_length; ++_i18)
          nbadmdt_3d(_i18, _i19, _i20, _i21) = 0;
  log_v((*cm_tmp(nmodes)), ptr(sigmag), ptr(log_sigmag));
  if ((((glomap_config.i_ukca_activation_scheme == i_ukca_activation_arg)) && (!drydiam.allocated()))) {
    drydiam = A4<double>(1, row_length, 1, rows, 1, model_levels, 1, nmodes);
    for (int _i25 = drydiam.lb(4); _i25 <= drydiam.ub(4); ++_i25)
      for (int _i24 = drydiam.lb(3); _i24 <= drydiam.ub(3); ++_i24)
        for (int _i23 = drydiam.lb(2); _i23 <= drydiam.ub(2); ++_i23)
          for (int _i22 = drydiam.lb(1); _i22 <= drydiam.ub(1); ++_i22)
            drydiam(_i22, _i23, _i24, _i25) = 0.0;
  }
  if ((nseg > 1)) {
    if ((ncol_s(nseg) != ncol_s((nseg - 1)))) {
      umprint(std::string(ummessage), nullptr, cm_tmp(0), cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
      umprint(std::string(ummessage), nullptr, cm_tmp(0), cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
    }
  }
  { const int _e26 = nseg;
  for (ik = 1; ik <= _e26; ++ik) {
    lb = lbase(ik);
    ncs = ncol_s(ik);
    nbs = nbox_s(ik);
    if ((firstcall && (verbose > 2))) {
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
    }
    jl = 0;
    { const int _e27 = ncs;
    for (ic = 1; ic <= _e27; ++ic) {
      { const int _e28 = ((model_levels - 1));
      for (l = 1; l <= _e28; ++l) {
        jl = (jl + 1);
        seg_jlabove(jl) = (jl + 1);
        seg_karr(jl) = (((lb % row_length) + ic) - 1);
        seg_iarr(jl) = ((((((lb + ic) - 1)) / rows)) + 1);
        seg_larr(jl) = l;
      } }
      jl = (jl + 1);
      seg_jlabove(jl) = (-1);
      seg_karr(jl) = (((lb % row_length) + ic) - 1);
      seg_iarr(jl) = (lb / rows);
      seg_larr(jl) = l;
    } }
    { const int _e29 = nmodes;
    for (i = 0; i <= _e29; ++i) {
      nbs_index(i) = (i * nbs);
    } }
    { const int _e30 = (nbs * nmodes);
    for (jl = 1; jl <= _e30; ++jl) {
      seg_n_merge_1d(jl) = 0;
    } }
    extract_seg(lb, ncs, nbs, stride_s, model_levels, &temp(1, 1, 1), &seg_t(1));
    extract_seg(lb, ncs, nbs, stride_s, model_levels, &pres(1, 1, 1), &seg_pmid(1));
    extract_seg(lb, ncs, nbs, stride_s, model_levels, &p_bdrs(1, 1, 1), &seg_pupper(1));
    extract_seg(lb, ncs, nbs, stride_s, model_levels, &p_bdrs(1, 1, 0), &seg_plower(1));
    extract_seg(lb, ncs, nbs, stride_s, model_levels, &crain(1, 1, 1), &seg_craing(1));
    extract_seg(lb, ncs, nbs, stride_s, model_levels, &drain(1, 1, 1), &seg_draing(1));
    extract_seg(lb, ncs, nbs, stride_s, model_levels, &csnow(1, 1, 1), &seg_csnowg(1));
    extract_seg(lb, ncs, nbs, stride_s, model_levels, &dsnow(1, 1, 1), &seg_dsnowg(1));
    extract_seg(lb, ncs, nbs, stride_s, model_levels, &a3d_tmp(1, 1, 1), &seg_autoconv1d(1));
    { const int _e31 = nbs;
    for (jl = 1; jl <= _e31; ++jl) {
      if ((seg_jlabove(jl) > 0)) {
        seg_craing_up(jl) = seg_craing(seg_jlabove(jl));
      } else {
        seg_craing_up(jl) = 0.0;
      }
    } }
    { const int _e32 = nbs;
    for (jl = 1; jl <= _e32; ++jl) {
      seg_fconv_conv(jl) = 0.99;
      seg_aird(jl) = (seg_pmid(jl) / (((seg_t(jl) * boltzmann) * 1.0e6)));
    } }
    extract_seg(lb, ncs, nbs, stride_s, model_levels, &delso2_wet_h2o2(1, 1, 1), &seg_delso2(1));
    extract_seg(lb, ncs, nbs, stride_s, model_levels, &delso2_wet_o3(1, 1, 1), &seg_delso2_2(1));
    { const int _e33 = nbs;
    for (jl = 1; jl <= _e33; ++jl) {
      seg_delso2(jl) = (seg_delso2(jl) * scale_delso2);
      seg_delso2_2(jl) = (seg_delso2_2(jl) * scale_delso2);
    } }
    { const int _e34 = nbs;
    for (jl = 1; jl <= _e34; ++jl) {
      seg_zo3(jl) = 0.0;
      seg_zho2(jl) = 0.0;
      seg_zh2o2(jl) = 0.0;
      seg_lday(jl) = 0;
    } }
    extract_seg(lb, ncs, nbs, stride_s, model_levels, &rh3d(1, 1, 1), &seg_rh(1));
    extract_seg(lb, ncs, nbs, stride_s, model_levels, &rh3d_clr(1, 1, 1), &seg_rh_clr(1));
    extract_seg(lb, ncs, nbs, stride_s, model_levels, &q(1, 1, 1), &seg_s(1));
    extract_seg(lb, ncs, nbs, stride_s, model_levels, &cloud_liq_wat(1, 1, 1), &seg_lwc(1));
    extract_seg(lb, ncs, nbs, stride_s, model_levels, &cloud_liq_wat(1, 1, 1), &seg_clwc(1));
    { const int _e35 = nbs;
    for (jl = 1; jl <= _e35; ++jl) {
      seg_lowcloud(jl) = 0.0;
      seg_vfac(jl) = 0.0;
      seg_clf(jl) = 0.0;
    } }
    extract_seg(lb, ncs, nbs, stride_s, model_levels, &cloud_liq_frac(1, 1, 1), &seg_clf(1));
    extract_seg(lb, ncs, nbs, stride_s, model_levels, &cloud_frac(1, 1, 1), &seg_lowcloud(1));
    { const int _e36 = nbs;
    for (jl = 1; jl <= _e36; ++jl) {
      if ((seg_lowcloud(jl) > 0.0)) {
        seg_vfac(jl) = 1.0;
      }
    } }
    extract_seg(lb, ncs, nbs, stride_s, model_levels, &z_half_alllevs(1, 1, 1), &seg_height(1));
    { const int _e37 = nbs;
    for (jl = 1; jl <= _e37; ++jl) {
      if ((seg_pmid(jl) < 680.0e2)) {
        seg_lowcloud(jl) = 0.0;
        seg_lwc(jl) = 0.0;
      }
    } }
    surface_to_seg(lb, ncs, nbs, stride_s, model_levels, &u_s(1, 1), &seg_ustr(1));
    surface_to_seg(lb, ncs, nbs, stride_s, model_levels, &z0m(1, 1), &seg_znotg(1));
    surface_to_seg(lb, ncs, nbs, stride_s, model_levels, &sea_ice_frac(1, 1), &seg_seaice(1));
    surface_to_seg(lb, ncs, nbs, stride_s, model_levels, &land_fraction(1, 1), &seg_land_frac(1));
    surface_to_seg(lb, ncs, nbs, stride_s, model_levels, &zbl(1, 1), &seg_htpblg(1));
    jl = 0;
    { const int _e38 = ncs;
    for (ic = 1; ic <= _e38; ++ic) {
      jl = (jl + 1);
      if ((seg_land_frac(jl) < 0.5)) {
        seg_surtp(jl) = 0.0;
      } else {
        seg_surtp(jl) = 1.0;
      }
      { const int _e39 = model_levels;
      for (l = 2; l <= _e39; ++l) {
        jl = (jl + 1);
        if ((seg_land_frac(jl) < 0.5)) {
          seg_surtp(jl) = 2.0;
        } else {
          seg_surtp(jl) = 3.0;
        }
      } }
    } }
    { const int _e40 = nbs;
    for (jl = 1; jl <= _e40; ++jl) {
      seg_ilscat(jl) = 0;
    } }
    if (glomap_config.l_improve_aero_drydep) {
      surface_to_seg_int(lb, ncs, nbs, stride_s, model_levels, &lscat_zhang(1, 1), &seg_ilscat(1));
    } else {
      { const int _e41 = nbs;
      for (jl = 1; jl <= _e41; ++jl) {
        if ((seg_znotg(jl) < 1.0e-3)) {
          seg_ilscat(jl) = 7;
        } else if ((seg_znotg(jl) > 1.0e-1)) {
          seg_ilscat(jl) = 1;
        } else {
          seg_ilscat(jl) = 3;
        }
      } }
      { const int _e42 = nbs;
      for (jl = 1; jl <= _e42; ++jl) {
        if ((seg_seaice(jl) > 0.5)) {
          seg_ilscat(jl) = 9;
        }
      } }
    }
    { const int _e43 = nbs;
    for (jl = 1; jl <= _e43; ++jl) {
      seg_airdm3(jl) = (seg_aird(jl) * 1.0e6);
      seg_rhoa(jl) = (seg_pmid(jl) / ((seg_t(jl) * rgas)));
      seg_vba(jl) = std::sqrt((((8.0 * boltzmann) * seg_t(jl)) / ((pi * ma))));
      seg_tsqrt(jl) = std::sqrt(seg_t(jl));
      seg_dvisc(jl) = ((1.83e-5 * ((416.16 / ((seg_t(jl) + 120.0))))) * (fipow(std::sqrt((seg_t(jl) / 296.16)), 3)));
      seg_mfpa(jl) = ((2.0 * seg_dvisc(jl)) / ((seg_rhoa(jl) * seg_vba(jl))));
    } }
    extract_seg(lb, ncs, nbs, stride_s, model_levels, &mass(1, 1, 1), &seg_sm(1));
    { const int _e44 = nadvg;
    for (itra = 1; itra <= _e44; ++itra) {
      i_start = (nbs * ((itra - 1)));
      { const int _e45 = nbs;
      for (jl = 1; jl <= _e45; ++jl) {
        seg_s0((i_start + jl)) = 0.0;
      } }
    } }
    if ((dryox_in_aer == 0)) {
      { const int _e46 = nchemg;
      for (i = 1; i <= _e46; ++i) {
        i_start = (nbs * ((i - 1)));
        { const int _e47 = nbs;
        for (jl = 1; jl <= _e47; ++jl) {
          seg_s0_dot_condensable((i_start + jl)) = 0.0;
        } }
      } }
    }
    if ((dryox_in_aer == 1)) {
      { const int _e48 = nchemg;
      for (i = 1; i <= _e48; ++i) {
        i_start = (nbs * ((i - 1)));
        { const int _e49 = nbs;
        for (jl = 1; jl <= _e49; ++jl) {
          seg_s0_dot_condensable((i_start + jl)) = 0.0;
        } }
      } }
      extract_seg(lb, ncs, nbs, stride_s, model_levels, &delso2_dry_oh(1, 1, 1), &seg_v1d_tmp(1));
      if (ukca_config.l_fix_ukca_h2so4_ystore) {
        i_start = (nbs * ((mh2so4 - 1)));
        { const int _e50 = nbs;
        for (jl = 1; jl <= _e50; ++jl) {
          seg_s0_dot_condensable((i_start + jl)) = seg_v1d_tmp(jl);
        } }
      } else {
        i_start = (nbs * ((mh2so4 - 1)));
        { const int _e51 = nbs;
        for (jl = 1; jl <= _e51; ++jl) {
          seg_s0_dot_condensable((i_start + jl)) = (seg_v1d_tmp(jl) / ((seg_aird(jl) * dtc)));
        } }
      }
      if ((msec_org > 0)) {
        i_start = (nbs * ((msec_org - 1)));
        { const int _e52 = nbs;
        for (jl = 1; jl <= _e52; ++jl) {
          seg_s0_dot_condensable((i_start + jl)) = 0.0;
        } }
      }
      if ((msec_orgi > 0)) {
        i_start = (nbs * ((msec_orgi - 1)));
        { const int _e53 = nbs;
        for (jl = 1; jl <= _e53; ++jl) {
          seg_s0_dot_condensable((i_start + jl)) = 0.0;
        } }
      }
    }
    if ((wetox_in_aer == 1)) {
      if (((mh2o2f > 0) && (mm_gas(mh2o2f) > 1e-3))) {
        extract_seg(lb, ncs, nbs, stride_s, model_levels, &all_tracers(1, 1, 1, n_h2o2), &seg_v1d_tmp(1));
        i_start = (nbs * ((mh2o2f - 1)));
        { const int _e54 = nbs;
        for (jl = 1; jl <= _e54; ++jl) {
          seg_s0((i_start + jl)) = ((seg_sm(jl) * ((mm_da / mm_gas(mh2o2f)))) * seg_v1d_tmp(jl));
        } }
      } else {
        cmessage = (std::string(" H2O2 needs updating, but MH2O2F") + std::string("or MM_GAS(MH2O2F) is wrong"));
        umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
        errcode = 1;
        throw std::runtime_error("ukca_aero_ctl: error exit (ereport)");
      }
      if (((mox > 0) && (mm_gas(mox) > 1e-3))) {
        extract_seg(lb, ncs, nbs, stride_s, model_levels, &all_tracers(1, 1, 1, n_o3), &seg_v1d_tmp(1));
        { const int _e55 = nbs;
        for (jl = 1; jl <= _e55; ++jl) {
          seg_zo3(jl) = ((seg_sm(jl) * ((mm_da / mm_gas(mox)))) * seg_v1d_tmp(jl));
        } }
      } else {
        cmessage = " O3 needs updating, but MOX or MM_GAS(MOX) is wrong";
        umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
        errcode = 1;
        throw std::runtime_error("ukca_aero_ctl: error exit (ereport)");
      }
      if (((msotwo > 0) && (mm_gas(msotwo) > 1e-3))) {
        extract_seg(lb, ncs, nbs, stride_s, model_levels, &all_tracers(1, 1, 1, n_so2), &seg_v1d_tmp(1));
        i_start = (nbs * ((msotwo - 1)));
        { const int _e56 = nbs;
        for (jl = 1; jl <= _e56; ++jl) {
          seg_s0((i_start + jl)) = ((seg_sm(jl) * ((mm_da / mm_gas(msotwo)))) * seg_v1d_tmp(jl));
        } }
      } else {
        cmessage = (std::string(" SO2 needs updating, but MSOTWO or MM_GAS(MSOTWO)") + std::string("is wrong"));
        umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
        errcode = 1;
        throw std::runtime_error("ukca_aero_ctl: error exit (ereport)");
      }
    }
    if ((mh2so4 > 0)) {
      extract_seg(lb, ncs, nbs, stride_s, model_levels, &all_tracers(1, 1, 1, n_h2so4), &seg_v1d_tmp(1));
      i_start = (nbs * ((mh2so4 - 1)));
      { const int _e57 = nbs;
      for (jl = 1; jl <= _e57; ++jl) {
        seg_s0((i_start + jl)) = ((seg_sm(jl) * ((mm_da / mm_gas(mh2so4)))) * seg_v1d_tmp(jl));
      } }
    }
    if ((msec_org > 0)) {
      extract_seg(lb, ncs, nbs, stride_s, model_levels, &all_tracers(1, 1, 1, n_sec_org), &seg_v1d_tmp(1));
      i_start = (nbs * ((msec_org - 1)));
      { const int _e58 = nbs;
      for (jl = 1; jl <= _e58; ++jl) {
        seg_s0((i_start + jl)) = ((seg_sm(jl) * ((mm_da / mm_gas(msec_org)))) * seg_v1d_tmp(jl));
      } }
    }
    if ((msec_orgi > 0)) {
      extract_seg(lb, ncs, nbs, stride_s, model_levels, &all_tracers(1, 1, 1, n_sec_org_i), &seg_v1d_tmp(1));
      i_start = (nbs * ((msec_orgi - 1)));
      { const int _e59 = nbs;
      for (jl = 1; jl <= _e59; ++jl) {
        seg_s0((i_start + jl)) = ((seg_sm(jl) * ((mm_da / mm_gas(msec_orgi)))) * seg_v1d_tmp(jl));
      } }
    }
    if ((mhno3 > 0)) {
      extract_seg(lb, ncs, nbs, stride_s, model_levels, &all_tracers(1, 1, 1, n_hono2), &seg_v1d_tmp(1));
      i_start = (nbs * ((mhno3 - 1)));
      { const int _e60 = nbs;
      for (jl = 1; jl <= _e60; ++jl) {
        seg_s0((i_start + jl)) = ((seg_sm(jl) * ((mm_da / mm_gas(mhno3)))) * seg_v1d_tmp(jl));
      } }
    }
    if ((mnh3 > 0)) {
      extract_seg(lb, ncs, nbs, stride_s, model_levels, &all_tracers(1, 1, 1, n_nh3), &seg_v1d_tmp(1));
      i_start = (nbs * ((mnh3 - 1)));
      { const int _e61 = nbs;
      for (jl = 1; jl <= _e61; ++jl) {
        seg_s0((i_start + jl)) = ((seg_sm(jl) * ((mm_da / mm_gas(mnh3)))) * seg_v1d_tmp(jl));
      } }
    }
    ifirst = (jpctr + 1);
    { const int _e62 = nmodes;
    for (imode = 1; imode <= _e62; ++imode) {
      { const int _e63 = nbs;
      for (jl = 1; jl <= _e63; ++jl) {
        jl2 = (nbs_index((imode - 1)) + jl);
        seg_nbadmdt(jl2) = 0;
        seg_mdtfixflag(jl2) = 0.0;
        seg_mdtfixsink(jl2) = 0.0;
      } }
      if (mode(imode)) {
        iaer = (((n_chemistry_tracers + nmr_index(imode)) - ifirst) + 1);
        extract_seg(lb, ncs, nbs, stride_s, model_levels, &all_tracers(1, 1, 1, iaer), &seg_tr_rs(1));
        { const int _e64 = nbs;
        for (jl = 1; jl <= _e64; ++jl) {
          seg_tr_rs(jl) = fmax2(0.0, seg_tr_rs(jl));
          seg_nd((nbs_index((imode - 1)) + jl)) = (seg_tr_rs(jl) * seg_aird(jl));
        } }
        { const int _e65 = (*ncp);
        for (icp = 1; icp <= _e65; ++icp) {
          if (component(imode, icp)) {
            i_start_cp = ((((icp - 1)) * nmodes) * nbs);
            iaer = (((n_chemistry_tracers + mmr_index(imode, icp)) - ifirst) + 1);
            extract_seg(lb, ncs, nbs, stride_s, model_levels, &all_tracers(1, 1, 1, iaer), &seg_tr_rs(1));
            { const int _e66 = nbs;
            for (jl = 1; jl <= _e66; ++jl) {
              jl2 = (nbs_index((imode - 1)) + jl);
              seg_tr_rs(jl) = fmax2(0.0, seg_tr_rs(jl));
              if ((seg_nd(jl2) > num_eps(imode))) {
                seg_md((i_start_cp + jl2)) = (((((mm_da / mm(icp))) * seg_aird(jl)) * seg_tr_rs(jl)) / seg_nd(jl2));
              } else {
                seg_md((i_start_cp + jl2)) = (mmid(imode) * mfrac_0(imode, icp));
              }
            } }
          } else {
            i_start_cp = (nbs * (((imode - 1) + (((icp - 1)) * nmodes))));
            { const int _e67 = nbs;
            for (jl = 1; jl <= _e67; ++jl) {
              seg_md((i_start_cp + jl)) = 0.0;
            } }
          }
        } }
        { const int _e68 = nbs;
        for (jl = 1; jl <= _e68; ++jl) {
          seg_mdt((nbs_index((imode - 1)) + jl)) = 0.0;
        } }
        { const int _e69 = (*ncp);
        for (icp = 1; icp <= _e69; ++icp) {
          if (component(imode, icp)) {
            i_start_cp = ((((icp - 1)) * nmodes) * nbs);
            { const int _e70 = nbs;
            for (jl = 1; jl <= _e70; ++jl) {
              jl2 = (nbs_index((imode - 1)) + jl);
              seg_mdt(jl2) = (seg_mdt(jl2) + seg_md((i_start_cp + jl2)));
            } }
          }
        } }
        if ((iextra_checks == 0)) {
          mdtmin(imode, ik) = (mlo(imode) * 0.001);
          { const int _e71 = (*ncp);
          for (icp = 1; icp <= _e71; ++icp) {
            if (component(imode, icp)) {
              i_start_cp = ((((icp - 1)) * nmodes) * nbs);
              { const int _e72 = nbs;
              for (jl = 1; jl <= _e72; ++jl) {
                jl2 = (nbs_index((imode - 1)) + jl);
                if ((seg_mdt(jl2) < mdtmin(imode, ik))) {
                  seg_md((i_start_cp + jl2)) = (mmid(imode) * mfrac_0(imode, icp));
                }
              } }
            }
          } }
          { const int _e73 = nbs;
          for (jl = 1; jl <= _e73; ++jl) {
            seg_fac(jl) = (seg_sm(jl) / seg_aird(jl));
          } }
          { const int _e74 = nbs;
          for (jl = 1; jl <= _e74; ++jl) {
            jl2 = (nbs_index((imode - 1)) + jl);
            if ((seg_mdt(jl2) < mdtmin(imode, ik))) {
              seg_nbadmdt(jl2) = 1;
              seg_mdtfixflag(jl2) = 100.0;
              seg_mdtfixsink(jl2) = ((((seg_nd(jl2) * seg_mdt(jl2)) * seg_fac(jl)) / mm_da) / dtc);
            } else {
              seg_nbadmdt(jl2) = 0;
              seg_mdtfixflag(jl2) = 0.0;
              seg_mdtfixsink(jl2) = 0.0;
            }
          } }
          int_ins_seg(lb, ncs, nbs, stride_s, model_levels, &seg_nbadmdt((nbs_index((imode - 1)) + 1)), &nbadmdt_3d(1, 1, 1, imode));
          { const int _e75 = nbs;
          for (jl = 1; jl <= _e75; ++jl) {
            jl2 = (nbs_index((imode - 1)) + jl);
            if ((seg_mdt(jl2) < mdtmin(imode, ik))) {
              seg_nd(jl2) = 0.0;
              seg_mdt(jl2) = mmid(imode);
            }
          } }
        }
      } else {
        { const int _e76 = nbs;
        for (jl = 1; jl <= _e76; ++jl) {
          jl2 = (nbs_index((imode - 1)) + jl);
          seg_nd(jl2) = 0.0;
          seg_mdt(jl2) = mmid(imode);
        } }
        { const int _e77 = (*ncp);
        for (icp = 1; icp <= _e77; ++icp) {
          i_start_cp = (nbs * (((imode - 1) + (((icp - 1)) * nmodes))));
          if (component(imode, icp)) {
            { const int _e78 = nbs;
            for (jl = 1; jl <= _e78; ++jl) {
              seg_md((i_start_cp + jl)) = (mmid(imode) * mfrac_0(imode, icp));
            } }
          } else {
            { const int _e79 = nbs;
            for (jl = 1; jl <= _e79; ++jl) {
              seg_md((i_start_cp + jl)) = 0.0;
            } }
          }
        } }
      }
    } }
    if ((verbose >= 2)) {
      if ((ichem == 1)) {
        { const int _e80 = nadvg;
        for (itra = 1; itra <= _e80; ++itra) {
          select_array_segment(nbs, 1, itra, i_start, i_end, nullptr, nullptr);
          umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
        } }
      }
      { const int _e81 = nmodes;
      for (imode = 1; imode <= _e81; ++imode) {
        if (mode(imode)) {
          select_array_segment(nbs, 1, imode, i_start, i_end, nullptr, nullptr);
          umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
          umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
          { const int _e82 = (*ncp);
          for (icp = 1; icp <= _e82; ++icp) {
            if (component(imode, icp)) {
              select_array_segment(nbs, 1, imode, i_start_cp, i_end_cp, cm_tmp(nmodes), &icp);
              umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
            }
          } }
        }
      } }
    }
    if ((iextra_checks > 0)) {
      ukca_mode_check_artefacts(verbose_local, nbs, ptr(seg_nd), ptr(seg_md), ptr(seg_mdt), ptr(seg_sm), ptr(seg_aird), mm_da, dtc, ptr(seg_mdtfixflag), ptr(seg_mdtfixsink));
    }
    { const int _e83 = nbudaer;
    for (jv = 0; jv <= _e83; ++jv) {
      i_start = (jv * nbs);
      { const int _e84 = nbs;
      for (jl = 1; jl <= _e84; ++jl) {
        seg_bud_aer_mas((i_start + jl)) = 0.0;
      } }
    } }
    if ((firstcall && (verbose > 0))) {
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
    }
    ukca_aero_step(nbs, nchemg, nadvg, nbudaer, ptr(seg_nd), ptr(seg_mdt), ptr(seg_md), ptr(seg_mdwat), ptr(seg_s0), ptr(seg_drydp), ptr(seg_wetdp), ptr(seg_rhopar), ptr(seg_dvol), ptr(seg_wvol), ptr(seg_sm), ptr(seg_aird), ptr(seg_airdm3), ptr(seg_rhoa), ptr(seg_mfpa), ptr(seg_dvisc), ptr(seg_t), ptr(seg_tsqrt), ptr(seg_rh), ptr(seg_rh_clr), ptr(seg_s), ptr(seg_pmid), ptr(seg_pupper), ptr(seg_plower), ptr(seg_zo3), ptr(seg_zho2), ptr(seg_zh2o2), ptr(seg_ustr), ptr(seg_znotg), ptr(seg_surtp), ptr(seg_craing), ptr(seg_draing), ptr(seg_craing_up), ptr(seg_csnowg), ptr(seg_dsnowg), ptr(seg_fconv_conv), ptr(seg_lowcloud), ptr(seg_vfac), ptr(seg_clf), ptr(seg_autoconv1d), dtc, dtz, nmts, nzts, ptr(seg_lday), act, ptr(seg_bud_aer_mas), rainout_on, iextra_checks, imscav_on, wetox_on, ddepaer_on, sedi_on, iso2wetoxbyo3, dryox_in_aer, wetox_in_aer, ptr(seg_delso2), ptr(seg_delso2_2), cond_on, nucl_on, coag_on, bln_on, icoag, imerge, fine_no3_prod_on, coarse_no3_prod_on, hno3_uptake_coeff, ifuchs, idcmfp, icondiam, ibln, i_nuc_method, iactmethod, iddepaer, inucscav, ichem, lcvrainout, l_dust_mp_slinn_impc_scav, verbose_local, checkmd_nd, intraoff, interoff, ptr(seg_s0_dot_condensable), ptr(seg_lwc), ptr(seg_clwc), ptr(seg_pvol), ptr(seg_pvol_wat), ptr(seg_jlabove), ptr(seg_ilscat), ptr(seg_n_merge_1d), ptr(seg_height), ptr(seg_htpblg));
    if ((wetox_in_aer > 0)) {
      if ((mh2o2f > 0)) {
        i_start = (nbs * ((mh2o2f - 1)));
        { const int _e85 = nbs;
        for (jl = 1; jl <= _e85; ++jl) {
          seg_v1d_tmp(jl) = ((((mm_gas(mh2o2f) / mm_da)) * seg_s0((i_start + jl))) / seg_sm(jl));
        } }
        insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_v1d_tmp(1), &all_tracers(1, 1, 1, n_h2o2));
      }
      if ((msotwo > 0)) {
        i_start = (nbs * ((msotwo - 1)));
        { const int _e86 = nbs;
        for (jl = 1; jl <= _e86; ++jl) {
          seg_v1d_tmp(jl) = (((seg_s0((i_start + jl)) / seg_sm(jl))) * ((mm_gas(msotwo) / mm_da)));
        } }
        insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_v1d_tmp(1), &all_tracers(1, 1, 1, n_so2));
      }
    }
    if ((mh2so4 > 0)) {
      i_start = (nbs * ((mh2so4 - 1)));
      { const int _e87 = nbs;
      for (jl = 1; jl <= _e87; ++jl) {
        seg_v1d_tmp(jl) = (((seg_s0((i_start + jl)) / seg_sm(jl))) * ((mm_gas(mh2so4) / mm_da)));
      } }
      insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_v1d_tmp(1), &all_tracers(1, 1, 1, n_h2so4));
    }
    if ((msec_org > 0)) {
      i_start = (nbs * ((msec_org - 1)));
      { const int _e88 = nbs;
      for (jl = 1; jl <= _e88; ++jl) {
        seg_v1d_tmp(jl) = (((seg_s0((i_start + jl)) / seg_sm(jl))) * ((mm_gas(msec_org) / mm_da)));
      } }
      insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_v1d_tmp(1), &all_tracers(1, 1, 1, n_sec_org));
    }
    if ((msec_orgi > 0)) {
      i_start = (nbs * ((msec_orgi - 1)));
      { const int _e89 = nbs;
      for (jl = 1; jl <= _e89; ++jl) {
        seg_v1d_tmp(jl) = (((seg_s0((i_start + jl)) / seg_sm(jl))) * ((mm_gas(msec_orgi) / mm_da)));
      } }
      insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_v1d_tmp(1), &all_tracers(1, 1, 1, n_sec_org_i));
    }
    if ((mhno3 > 0)) {
      i_start = (nbs * ((mhno3 - 1)));
      { const int _e90 = nbs;
      for (jl = 1; jl <= _e90; ++jl) {
        seg_v1d_tmp(jl) = (((seg_s0((i_start + jl)) / seg_sm(jl))) * ((mm_gas(mhno3) / mm_da)));
      } }
      insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_v1d_tmp(1), &all_tracers(1, 1, 1, n_hono2));
    }
    if ((mnh3 > 0)) {
      i_start = (nbs * ((mnh3 - 1)));
      { const int _e91 = nbs;
      for (jl = 1; jl <= _e91; ++jl) {
        seg_v1d_tmp(jl) = (((seg_s0((i_start + jl)) / seg_sm(jl))) * ((mm_gas(mnh3) / mm_da)));
      } }
      insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_v1d_tmp(1), &all_tracers(1, 1, 1, n_nh3));
    }
    if ((wetox_in_aer == 1)) {
      if (((mh2o2f > 0) && (mm_gas(mh2o2f) > 1e-3))) {
        extract_seg(lb, ncs, nbs, stride_s, model_levels, &all_tracers(1, 1, 1, n_h2o2), &seg_v1d_tmp(1));
        i_start = (nbs * ((mh2o2f - 1)));
        { const int _e92 = nbs;
        for (jl = 1; jl <= _e92; ++jl) {
          seg_s0((i_start + jl)) = ((seg_sm(jl) * ((mm_da / mm_gas(mh2o2f)))) * seg_v1d_tmp(jl));
        } }
      } else {
        cmessage = (std::string(" H2O2 needs updating, but MH2O2F") + std::string("or MM_GAS(MH2O2F) is wrong"));
        umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
        errcode = 1;
        throw std::runtime_error("ukca_aero_ctl: error exit (ereport)");
      }
      if (((mox > 0) && (mm_gas(mox) > 1e-3))) {
        extract_seg(lb, ncs, nbs, stride_s, model_levels, &all_tracers(1, 1, 1, n_o3), &seg_v1d_tmp(1));
        { const int _e93 = nbs;
        for (jl = 1; jl <= _e93; ++jl) {
          seg_zo3(jl) = ((seg_sm(jl) * ((mm_da / mm_gas(mox)))) * seg_v1d_tmp(jl));
        } }
      } else {
        cmessage = " O3 needs updating, but MOX or MM_GAS(MOX) is wrong";
        umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
        errcode = 1;
        throw std::runtime_error("ukca_aero_ctl: error exit (ereport)");
      }
      if (((msotwo > 0) && (mm_gas(msotwo) > 1e-3))) {
        extract_seg(lb, ncs, nbs, stride_s, model_levels, &all_tracers(1, 1, 1, n_so2), &seg_v1d_tmp(1));
        i_start = (nbs * ((msotwo - 1)));
        { const int _e94 = nbs;
        for (jl = 1; jl <= _e94; ++jl) {
          seg_s0((i_start + jl)) = ((seg_sm(jl) * ((mm_da / mm_gas(msotwo)))) * seg_v1d_tmp(jl));
        } }
      } else {
        cmessage = (std::string(" SO2 needs updating, but MSOTWO or MM_GAS(MSOTWO)") + std::string("is wrong"));
        umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
        errcode = 1;
        throw std::runtime_error("ukca_aero_ctl: error exit (ereport)");
      }
    }
    { const int _e95 = nmodes;
    for (imode = 1; imode <= _e95; ++imode) {
      { const int _e96 = nbs;
      for (jl = 1; jl <= _e96; ++jl) {
        seg_sarea((nbs_index((imode - 1)) + jl)) = 0.0;
      } }
    } }
    { const int _e97 = nmodes;
    for (imode = 1; imode <= _e97; ++imode) {
      if (mode(imode)) {
        iaer = (((n_chemistry_tracers + nmr_index(imode)) - ifirst) + 1);
        { const int _e98 = nbs;
        for (jl = 1; jl <= _e98; ++jl) {
          seg_v1d_tmp(jl) = ((seg_nd((nbs_index((imode - 1)) + jl)) / seg_aird(jl)));
        } }
        insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_v1d_tmp(1), &all_tracers(1, 1, 1, iaer));
        { const int _e99 = (*ncp);
        for (icp = 1; icp <= _e99; ++icp) {
          if (component(imode, icp)) {
            i_start_cp = ((((icp - 1)) * nmodes) * nbs);
            { const int _e100 = nbs;
            for (jl = 1; jl <= _e100; ++jl) {
              jl2 = (nbs_index((imode - 1)) + jl);
              if ((seg_nd(jl2) <= num_eps(imode))) {
                seg_md((i_start_cp + jl2)) = (mmid(imode) * mfrac_0(imode, icp));
              }
              seg_v1d_tmp(jl) = (((mm(icp) / mm_da)) * (((seg_md((i_start_cp + jl2)) * seg_nd(jl2)) / seg_aird(jl))));
            } }
            iaer = (((n_chemistry_tracers + mmr_index(imode, icp)) - ifirst) + 1);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_v1d_tmp(1), &all_tracers(1, 1, 1, iaer));
          }
        } }
        int_ins_seg(lb, ncs, nbs, stride_s, model_levels, &seg_n_merge_1d((nbs_index((imode - 1)) + 1)), &n_merge_3d(1, 1, 1, imode));
        y(imode) = std::exp((2.0 * (fipow(log_sigmag(imode), 2))));
        { const int _e101 = nbs;
        for (jl = 1; jl <= _e101; ++jl) {
          jl2 = (nbs_index((imode - 1)) + jl);
          seg_vconc(jl2) = (seg_wvol(jl2) * seg_nd(jl2));
          seg_sarea(jl2) = ((((pi * 1.0e+4) * seg_nd(jl2)) * (fipow(seg_wetdp(jl2), 2))) * y(imode));
        } }
      }
    } }
    { const int _e102 = nbs;
    for (jl = 1; jl <= _e102; ++jl) {
      seg_cn_3nm(jl) = 0.0;
      seg_ccn_2(jl) = 0.0;
      seg_ccn_3(jl) = 0.0;
      seg_ccn_4(jl) = 0.0;
      seg_ccn_5(jl) = 0.0;
    } }
    { const int _e103 = nmodes;
    for (imode = 1; imode <= _e103; ++imode) {
      if (mode(imode)) {
        { const int _e104 = nbs;
        for (jl = 1; jl <= _e104; ++jl) {
          jl2 = (nbs_index((imode - 1)) + jl);
          dp0 = 3.0e-9;
          seg_erf_arg(jl) = (std::log((dp0 / seg_drydp(jl2))) / ((root2 * log_sigmag(imode))));
          seg_erfterm(jl) = ((0.5 * seg_nd(jl2)) * ((1.0 - umerf(seg_erf_arg(jl)))));
          seg_cn_3nm(jl) = (seg_cn_3nm(jl) + seg_erfterm(jl));
        } }
        if ((modesol(imode) == 1)) {
          { const int _e105 = nbs;
          for (jl = 1; jl <= _e105; ++jl) {
            jl2 = (nbs_index((imode - 1)) + jl);
            dp0 = 50.0e-9;
            seg_erf_arg(jl) = (std::log((dp0 / seg_drydp(jl2))) / ((root2 * log_sigmag(imode))));
            seg_erfterm(jl) = ((0.5 * seg_nd(jl2)) * ((1.0 - umerf(seg_erf_arg(jl)))));
            seg_ccn_2(jl) = (seg_ccn_2(jl) + seg_erfterm(jl));
            dp0 = 70.0e-9;
            seg_erf_arg(jl) = (std::log((dp0 / seg_drydp(jl2))) / ((root2 * log_sigmag(imode))));
            seg_erfterm(jl) = ((0.5 * seg_nd(jl2)) * ((1.0 - umerf(seg_erf_arg(jl)))));
            seg_ccn_3(jl) = (seg_ccn_3(jl) + seg_erfterm(jl));
          } }
        }
        { const int _e106 = nbs;
        for (jl = 1; jl <= _e106; ++jl) {
          jl2 = (nbs_index((imode - 1)) + jl);
          dp0 = 30.0e-9;
          seg_erf_arg(jl) = (std::log((dp0 / seg_drydp(jl2))) / ((root2 * log_sigmag(imode))));
          seg_erfterm(jl) = ((0.5 * seg_nd(jl2)) * ((1.0 - umerf(seg_erf_arg(jl)))));
          seg_ccn_4(jl) = (seg_ccn_4(jl) + seg_erfterm(jl));
          dp0 = 50.0e-9;
          seg_erf_arg(jl) = (std::log((dp0 / seg_drydp(jl2))) / ((root2 * log_sigmag(imode))));
          seg_erfterm(jl) = ((0.5 * seg_nd(jl2)) * ((1.0 - umerf(seg_erf_arg(jl)))));
          seg_ccn_5(jl) = (seg_ccn_5(jl) + seg_erfterm(jl));
        } }
      }
    } }
    for (int _i107 = 1; _i107 <= nbox; ++_i107)
      seg_ccn_1(_i107) = 0.0;
    for (int _i108 = 1; _i108 <= nbox; ++_i108)
      seg_cdn(_i108) = 0.0;
    if ((verbose > 1)) {
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
      if ((ichem == 1)) {
        { const int _e109 = nadvg;
        for (itra = 1; itra <= _e109; ++itra) {
          select_array_segment(nbs, 1, itra, i_start, i_end, nullptr, nullptr);
          umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
        } }
      }
      { const int _e110 = nmodes;
      for (imode = 1; imode <= _e110; ++imode) {
        if (mode(imode)) {
          select_array_segment(nbs, 1, imode, i_start, i_end, nullptr, nullptr);
          umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
          umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
          { const int _e111 = (*ncp);
          for (icp = 1; icp <= _e111; ++icp) {
            if (component(imode, icp)) {
              select_array_segment(nbs, 1, imode, i_start_cp, i_end_cp, cm_tmp(nmodes), &icp);
              umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
            }
          } }
        }
      } }
      { const int _e112 = nmodes;
      for (imode = 1; imode <= _e112; ++imode) {
        if (mode(imode)) {
          umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
        }
      } }
    }
    if (ukca_config.l_ukca_trophet) {
      ukca_trop_hetchem(nbs, nhet, ptr(seg_t), ptr(seg_rh), ptr(seg_aird), ptr(seg_pvol), ptr(seg_wetdp), ptr(seg_sarea), ptr(seg_het_rates));
      select_array_segment(nbs, 1, ihet_n2o5, i_start, i_end, nullptr, nullptr);
      i = name2ntpindex(std::string("het_n2o5  "));
      insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_het_rates(i_start), &all_ntp(i).data_3d(1, 1, 1));
      select_array_segment(nbs, 1, ihet_ho2_ho2, i_start, i_end, nullptr, nullptr);
      i = name2ntpindex(std::string("het_ho2   "));
      insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_het_rates(i_start), &all_ntp(i).data_3d(1, 1, 1));
    }
    { const int _e113 = nbs;
    for (jl = 1; jl <= _e113; ++jl) {
      seg_fac(jl) = (seg_sm(jl) / seg_aird(jl));
    } }
    { const int _e114 = nbudaer;
    for (jv = 1; jv <= _e114; ++jv) {
      logic1 = ((jv < nmasclprsuaitsol1));
      logic2 = ((jv > nmasclprsucorsol2));
      logic = (logic1 || logic2);
      if (logic) {
        { const int _e115 = nbs;
        for (jl = 1; jl <= _e115; ++jl) {
          seg_bud_aer_mas(((jv * nbs) + jl)) = (((seg_bud_aer_mas(((jv * nbs) + jl)) * seg_fac(jl)) / mm_da) / dtc);
        } }
      } else {
        { const int _e116 = nbs;
        for (jl = 1; jl <= _e116; ++jl) {
          seg_bud_aer_mas(((jv * nbs) + jl)) = ((seg_bud_aer_mas(((jv * nbs) + jl)) / mm_da) / dtc);
        } }
      }
    } }
    if (l_ukca_mode_diags) {
      k = 0;
      { const int _e117 = nukca_d1items;
      for (n = 1; n <= _e117; ++n) {
        if ((firstcall && (verbose > 0))) {
          umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
        }
        if ((((ukcad1codes(n).section == stashcode_glomap_sec) && (((((((ukcad1codes(n).item >= item1_mode_diags) && (ukcad1codes(n).item <= ((item1_mode_diags + nmax_mode_diags) - 1)))) || (((ukcad1codes(n).item >= item1_nitrate_diags) && (ukcad1codes(n).item <= itemn_nitrate_diags)))) || (((ukcad1codes(n).item >= item1_dust3mode_diags) && (ukcad1codes(n).item <= itemn_dust3mode_diags)))) || (((ukcad1codes(n).item >= item1_microplastic_diags) && (ukcad1codes(n).item <= itemn_microplastic_diags)))))) && (ukcad1codes(n).item != imdi))) {
          k = (k + 1);
          if ((firstcall && (verbose > 0))) {
            umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
          }
          { const auto _c118 = ukcad1codes(n).item;
          if ((_c118 >= item1_mode_diags && _c118 <= (item1_mode_diags + 12))) {
          }
          else if (_c118 == (item1_mode_diags + 13)) {
            select_array_segment(nbs, 0, nmasddepsunucsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 14)) {
            select_array_segment(nbs, 0, nmasddepsuaitsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 15)) {
            select_array_segment(nbs, 0, nmasddepsuaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 16)) {
            select_array_segment(nbs, 0, nmasddepsucorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 17)) {
            select_array_segment(nbs, 0, nmasddepssaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 18)) {
            select_array_segment(nbs, 0, nmasddepsscorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 19)) {
            select_array_segment(nbs, 0, nmasddepbcaitsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 20)) {
            select_array_segment(nbs, 0, nmasddepbcaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 21)) {
            select_array_segment(nbs, 0, nmasddepbccorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 22)) {
            select_array_segment(nbs, 0, nmasddepbcaitins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 23)) {
            select_array_segment(nbs, 0, nmasddepocnucsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 24)) {
            select_array_segment(nbs, 0, nmasddepocaitsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 25)) {
            select_array_segment(nbs, 0, nmasddepocaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 26)) {
            select_array_segment(nbs, 0, nmasddepoccorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 27)) {
            select_array_segment(nbs, 0, nmasddepocaitins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 28)) {
            select_array_segment(nbs, 0, nmasddepsonucsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 29)) {
            select_array_segment(nbs, 0, nmasddepsoaitsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 30)) {
            select_array_segment(nbs, 0, nmasddepsoaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 31)) {
            select_array_segment(nbs, 0, nmasddepsocorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 32)) {
            select_array_segment(nbs, 0, nmasddepduaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 33)) {
            select_array_segment(nbs, 0, nmasddepducorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 34)) {
            select_array_segment(nbs, 0, nmasddepduaccins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 35)) {
            select_array_segment(nbs, 0, nmasddepducorins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 36)) {
            select_array_segment(nbs, 0, nmasnuscsunucsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 37)) {
            select_array_segment(nbs, 0, nmasnuscsuaitsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 38)) {
            select_array_segment(nbs, 0, nmasnuscsuaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 39)) {
            select_array_segment(nbs, 0, nmasnuscsucorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 40)) {
            select_array_segment(nbs, 0, nmasnuscssaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 41)) {
            select_array_segment(nbs, 0, nmasnuscsscorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 42)) {
            select_array_segment(nbs, 0, nmasnuscbcaitsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 43)) {
            select_array_segment(nbs, 0, nmasnuscbcaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 44)) {
            select_array_segment(nbs, 0, nmasnuscbccorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 45)) {
            select_array_segment(nbs, 0, nmasnuscbcaitins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 46)) {
            select_array_segment(nbs, 0, nmasnuscocnucsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 47)) {
            select_array_segment(nbs, 0, nmasnuscocaitsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 48)) {
            select_array_segment(nbs, 0, nmasnuscocaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 49)) {
            select_array_segment(nbs, 0, nmasnuscoccorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 50)) {
            select_array_segment(nbs, 0, nmasnuscocaitins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 51)) {
            select_array_segment(nbs, 0, nmasnuscsonucsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 52)) {
            select_array_segment(nbs, 0, nmasnuscsoaitsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 53)) {
            select_array_segment(nbs, 0, nmasnuscsoaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 54)) {
            select_array_segment(nbs, 0, nmasnuscsocorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 55)) {
            for (int _i121 = 1; _i121 <= model_levels; ++_i121)
              for (int _i120 = 1; _i120 <= rows; ++_i120)
                for (int _i119 = 1; _i119 <= row_length; ++_i119)
                  mode_diags(_i119, _i120, _i121, k) = 0.0;
          }
          else if (_c118 == (item1_mode_diags + 56)) {
            select_array_segment(nbs, 0, nmasnuscduaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 57)) {
            select_array_segment(nbs, 0, nmasnuscducorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 58)) {
            select_array_segment(nbs, 0, nmasnuscduaccins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 59)) {
            select_array_segment(nbs, 0, nmasnuscducorins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 60)) {
            select_array_segment(nbs, 0, nmasimscsunucsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 61)) {
            select_array_segment(nbs, 0, nmasimscsuaitsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 62)) {
            select_array_segment(nbs, 0, nmasimscsuaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 63)) {
            select_array_segment(nbs, 0, nmasimscsucorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 64)) {
            select_array_segment(nbs, 0, nmasimscssaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 65)) {
            select_array_segment(nbs, 0, nmasimscsscorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 66)) {
            select_array_segment(nbs, 0, nmasimscbcaitsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 67)) {
            select_array_segment(nbs, 0, nmasimscbcaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 68)) {
            select_array_segment(nbs, 0, nmasimscbccorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 69)) {
            select_array_segment(nbs, 0, nmasimscbcaitins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 70)) {
            select_array_segment(nbs, 0, nmasimscocnucsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 71)) {
            select_array_segment(nbs, 0, nmasimscocaitsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 72)) {
            select_array_segment(nbs, 0, nmasimscocaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 73)) {
            select_array_segment(nbs, 0, nmasimscoccorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 74)) {
            select_array_segment(nbs, 0, nmasimscocaitins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 75)) {
            select_array_segment(nbs, 0, nmasimscsonucsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 76)) {
            select_array_segment(nbs, 0, nmasimscsoaitsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 77)) {
            select_array_segment(nbs, 0, nmasimscsoaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 78)) {
            select_array_segment(nbs, 0, nmasimscsocorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 79)) {
            select_array_segment(nbs, 0, nmasimscduaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 80)) {
            select_array_segment(nbs, 0, nmasimscducorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 81)) {
            select_array_segment(nbs, 0, nmasimscduaccins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 82)) {
            select_array_segment(nbs, 0, nmasimscducorins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 83)) {
            select_array_segment(nbs, 0, nmasclprsuaitsol1, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 84)) {
            select_array_segment(nbs, 0, nmasclprsuaccsol1, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 85)) {
            select_array_segment(nbs, 0, nmasclprsucorsol1, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 86)) {
            select_array_segment(nbs, 0, nmasclprsuaitsol2, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 87)) {
            select_array_segment(nbs, 0, nmasclprsuaccsol2, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 88)) {
            select_array_segment(nbs, 0, nmasclprsucorsol2, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 89)) {
            select_array_segment(nbs, 0, nmasprocsuintr23, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 90)) {
            select_array_segment(nbs, 0, nmasprocbcintr23, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 91)) {
            select_array_segment(nbs, 0, nmasprococintr23, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 92)) {
            select_array_segment(nbs, 0, nmasprocsointr23, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 93)) {
            select_array_segment(nbs, 0, nmascondsunucsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 94)) {
            select_array_segment(nbs, 0, nmascondsuaitsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 95)) {
            select_array_segment(nbs, 0, nmascondsuaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 96)) {
            select_array_segment(nbs, 0, nmascondsucorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 97)) {
            select_array_segment(nbs, 0, nmascondsuaitins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 98)) {
            select_array_segment(nbs, 0, nmascondsuaccins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 99)) {
            select_array_segment(nbs, 0, nmascondsucorins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 100)) {
            select_array_segment(nbs, 0, nmascondocnucsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 101)) {
            select_array_segment(nbs, 0, nmascondocaitsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 102)) {
            select_array_segment(nbs, 0, nmascondocaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 103)) {
            select_array_segment(nbs, 0, nmascondoccorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 104)) {
            select_array_segment(nbs, 0, nmascondocaitins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 105)) {
            select_array_segment(nbs, 0, nmascondocaccins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 106)) {
            select_array_segment(nbs, 0, nmascondoccorins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 107)) {
            select_array_segment(nbs, 0, nmascondsonucsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 108)) {
            select_array_segment(nbs, 0, nmascondsoaitsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 109)) {
            select_array_segment(nbs, 0, nmascondsoaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 110)) {
            select_array_segment(nbs, 0, nmascondsocorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 111)) {
            select_array_segment(nbs, 0, nmascondsoaitins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 112)) {
            select_array_segment(nbs, 0, nmascondsoaccins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 113)) {
            select_array_segment(nbs, 0, nmascondsocorins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 114)) {
            for (int _i124 = 1; _i124 <= model_levels; ++_i124)
              for (int _i123 = 1; _i123 <= rows; ++_i123)
                for (int _i122 = 1; _i122 <= row_length; ++_i122)
                  mode_diags(_i122, _i123, _i124, k) = 0.0;
          }
          else if (_c118 == (item1_mode_diags + 115)) {
            for (int _i127 = 1; _i127 <= model_levels; ++_i127)
              for (int _i126 = 1; _i126 <= rows; ++_i126)
                for (int _i125 = 1; _i125 <= row_length; ++_i125)
                  mode_diags(_i125, _i126, _i127, k) = 0.0;
          }
          else if (_c118 == (item1_mode_diags + 116)) {
            for (int _i130 = 1; _i130 <= model_levels; ++_i130)
              for (int _i129 = 1; _i129 <= rows; ++_i129)
                for (int _i128 = 1; _i128 <= row_length; ++_i128)
                  mode_diags(_i128, _i129, _i130, k) = 0.0;
          }
          else if (_c118 == (item1_mode_diags + 117)) {
            for (int _i133 = 1; _i133 <= model_levels; ++_i133)
              for (int _i132 = 1; _i132 <= rows; ++_i132)
                for (int _i131 = 1; _i131 <= row_length; ++_i131)
                  mode_diags(_i131, _i132, _i133, k) = 0.0;
          }
          else if (_c118 == (item1_mode_diags + 118)) {
            select_array_segment(nbs, 0, nmasnuclsunucsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 119)) {
            select_array_segment(nbs, 0, nmascoagsuintr12, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 120)) {
            select_array_segment(nbs, 0, nmascoagsuintr13, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 121)) {
            select_array_segment(nbs, 0, nmascoagsuintr14, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 122)) {
            select_array_segment(nbs, 0, nmascoagsuintr15, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 123)) {
            select_array_segment(nbs, 0, nmascoagsuintr16, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 124)) {
            select_array_segment(nbs, 0, nmascoagsuintr17, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 125)) {
            select_array_segment(nbs, 0, nmascoagocintr12, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 126)) {
            select_array_segment(nbs, 0, nmascoagocintr13, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 127)) {
            select_array_segment(nbs, 0, nmascoagocintr14, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 128)) {
            select_array_segment(nbs, 0, nmascoagocintr15, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 129)) {
            select_array_segment(nbs, 0, nmascoagocintr16, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 130)) {
            select_array_segment(nbs, 0, nmascoagocintr17, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 131)) {
            select_array_segment(nbs, 0, nmascoagsointr12, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 132)) {
            select_array_segment(nbs, 0, nmascoagsointr13, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 133)) {
            select_array_segment(nbs, 0, nmascoagsointr14, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 134)) {
            select_array_segment(nbs, 0, nmascoagsointr15, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 135)) {
            select_array_segment(nbs, 0, nmascoagsointr16, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 136)) {
            select_array_segment(nbs, 0, nmascoagsointr17, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 137)) {
            select_array_segment(nbs, 0, nmascoagsuintr23, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 138)) {
            select_array_segment(nbs, 0, nmascoagsuintr24, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 139)) {
            for (int _i136 = 1; _i136 <= model_levels; ++_i136)
              for (int _i135 = 1; _i135 <= rows; ++_i135)
                for (int _i134 = 1; _i134 <= row_length; ++_i134)
                  mode_diags(_i134, _i135, _i136, k) = 0.0;
          }
          else if (_c118 == (item1_mode_diags + 140)) {
            for (int _i139 = 1; _i139 <= model_levels; ++_i139)
              for (int _i138 = 1; _i138 <= rows; ++_i138)
                for (int _i137 = 1; _i137 <= row_length; ++_i137)
                  mode_diags(_i137, _i138, _i139, k) = 0.0;
          }
          else if (_c118 == (item1_mode_diags + 141)) {
            select_array_segment(nbs, 0, nmascoagbcintr23, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 142)) {
            select_array_segment(nbs, 0, nmascoagbcintr24, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 143)) {
            for (int _i142 = 1; _i142 <= model_levels; ++_i142)
              for (int _i141 = 1; _i141 <= rows; ++_i141)
                for (int _i140 = 1; _i140 <= row_length; ++_i140)
                  mode_diags(_i140, _i141, _i142, k) = 0.0;
          }
          else if (_c118 == (item1_mode_diags + 144)) {
            for (int _i145 = 1; _i145 <= model_levels; ++_i145)
              for (int _i144 = 1; _i144 <= rows; ++_i144)
                for (int _i143 = 1; _i143 <= row_length; ++_i143)
                  mode_diags(_i143, _i144, _i145, k) = 0.0;
          }
          else if (_c118 == (item1_mode_diags + 145)) {
            select_array_segment(nbs, 0, nmascoagocintr23, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 146)) {
            select_array_segment(nbs, 0, nmascoagocintr24, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 147)) {
            for (int _i148 = 1; _i148 <= model_levels; ++_i148)
              for (int _i147 = 1; _i147 <= rows; ++_i147)
                for (int _i146 = 1; _i146 <= row_length; ++_i146)
                  mode_diags(_i146, _i147, _i148, k) = 0.0;
          }
          else if (_c118 == (item1_mode_diags + 148)) {
            for (int _i151 = 1; _i151 <= model_levels; ++_i151)
              for (int _i150 = 1; _i150 <= rows; ++_i150)
                for (int _i149 = 1; _i149 <= row_length; ++_i149)
                  mode_diags(_i149, _i150, _i151, k) = 0.0;
          }
          else if (_c118 == (item1_mode_diags + 149)) {
            select_array_segment(nbs, 0, nmascoagsointr23, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 150)) {
            select_array_segment(nbs, 0, nmascoagsointr24, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 151)) {
            for (int _i154 = 1; _i154 <= model_levels; ++_i154)
              for (int _i153 = 1; _i153 <= rows; ++_i153)
                for (int _i152 = 1; _i152 <= row_length; ++_i152)
                  mode_diags(_i152, _i153, _i154, k) = 0.0;
          }
          else if (_c118 == (item1_mode_diags + 152)) {
            for (int _i157 = 1; _i157 <= model_levels; ++_i157)
              for (int _i156 = 1; _i156 <= rows; ++_i156)
                for (int _i155 = 1; _i155 <= row_length; ++_i155)
                  mode_diags(_i155, _i156, _i157, k) = 0.0;
          }
          else if (_c118 == (item1_mode_diags + 153)) {
            select_array_segment(nbs, 0, nmascoagsuintr34, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 154)) {
            for (int _i160 = 1; _i160 <= model_levels; ++_i160)
              for (int _i159 = 1; _i159 <= rows; ++_i159)
                for (int _i158 = 1; _i158 <= row_length; ++_i158)
                  mode_diags(_i158, _i159, _i160, k) = 0.0;
          }
          else if (_c118 == (item1_mode_diags + 155)) {
            select_array_segment(nbs, 0, nmascoagbcintr34, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 156)) {
            for (int _i163 = 1; _i163 <= model_levels; ++_i163)
              for (int _i162 = 1; _i162 <= rows; ++_i162)
                for (int _i161 = 1; _i161 <= row_length; ++_i161)
                  mode_diags(_i161, _i162, _i163, k) = 0.0;
          }
          else if (_c118 == (item1_mode_diags + 157)) {
            select_array_segment(nbs, 0, nmascoagocintr34, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 158)) {
            for (int _i166 = 1; _i166 <= model_levels; ++_i166)
              for (int _i165 = 1; _i165 <= rows; ++_i165)
                for (int _i164 = 1; _i164 <= row_length; ++_i164)
                  mode_diags(_i164, _i165, _i166, k) = 0.0;
          }
          else if (_c118 == (item1_mode_diags + 159)) {
            select_array_segment(nbs, 0, nmascoagssintr34, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 160)) {
            for (int _i169 = 1; _i169 <= model_levels; ++_i169)
              for (int _i168 = 1; _i168 <= rows; ++_i168)
                for (int _i167 = 1; _i167 <= row_length; ++_i167)
                  mode_diags(_i167, _i168, _i169, k) = 0.0;
          }
          else if (_c118 == (item1_mode_diags + 161)) {
            select_array_segment(nbs, 0, nmascoagsointr34, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 162)) {
            for (int _i172 = 1; _i172 <= model_levels; ++_i172)
              for (int _i171 = 1; _i171 <= rows; ++_i171)
                for (int _i170 = 1; _i170 <= row_length; ++_i170)
                  mode_diags(_i170, _i171, _i172, k) = 0.0;
          }
          else if (_c118 == (item1_mode_diags + 163)) {
            select_array_segment(nbs, 0, nmascoagduintr34, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 164)) {
            for (int _i175 = 1; _i175 <= model_levels; ++_i175)
              for (int _i174 = 1; _i174 <= rows; ++_i174)
                for (int _i173 = 1; _i173 <= row_length; ++_i173)
                  mode_diags(_i173, _i174, _i175, k) = 0.0;
          }
          else if (_c118 == (item1_mode_diags + 165)) {
            select_array_segment(nbs, 0, nmascoagbcintr53, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 166)) {
            select_array_segment(nbs, 0, nmascoagocintr53, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 167)) {
            select_array_segment(nbs, 0, nmascoagbcintr54, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 168)) {
            select_array_segment(nbs, 0, nmascoagocintr54, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 169)) {
            select_array_segment(nbs, 0, nmascoagduintr64, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 170)) {
            select_array_segment(nbs, 0, nmasagedsuintr52, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 171)) {
            select_array_segment(nbs, 0, nmasagedbcintr52, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 172)) {
            select_array_segment(nbs, 0, nmasagedocintr52, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 173)) {
            select_array_segment(nbs, 0, nmasagedsointr52, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 174)) {
            select_array_segment(nbs, 0, nmasmergsuintr12, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 175)) {
            select_array_segment(nbs, 0, nmasmergocintr12, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 176)) {
            select_array_segment(nbs, 0, nmasmergsointr12, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 177)) {
            select_array_segment(nbs, 0, nmasmergsuintr23, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 178)) {
            select_array_segment(nbs, 0, nmasmergbcintr23, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 179)) {
            select_array_segment(nbs, 0, nmasmergocintr23, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 180)) {
            select_array_segment(nbs, 0, nmasmergsointr23, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 181)) {
            select_array_segment(nbs, 0, nmasmergsuintr34, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 182)) {
            select_array_segment(nbs, 0, nmasmergssintr34, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 183)) {
            select_array_segment(nbs, 0, nmasmergbcintr34, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 184)) {
            select_array_segment(nbs, 0, nmasmergocintr34, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 185)) {
            select_array_segment(nbs, 0, nmasmergduintr34, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 186)) {
            select_array_segment(nbs, 0, nmasmergsointr34, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 187)) {
          }
          else if (_c118 == (item1_mode_diags + 188)) {
          }
          else if (_c118 == (item1_mode_diags + 189)) {
            select_array_segment(nbs, 0, nmascondocinucsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 190)) {
            select_array_segment(nbs, 0, nmascondociaitsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 191)) {
            select_array_segment(nbs, 0, nmascondociaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 192)) {
            select_array_segment(nbs, 0, nmascondocicorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 193)) {
            select_array_segment(nbs, 0, nmascondociaitins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 200)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_drydp(1), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 201)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_drydp((nbs_index(1) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 202)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_drydp((nbs_index(2) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 203)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_drydp((nbs_index(3) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 204)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_drydp((nbs_index(4) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 205)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_drydp((nbs_index(5) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 206)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_drydp((nbs_index(6) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 207)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_wetdp(1), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 208)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_wetdp((nbs_index(1) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 209)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_wetdp((nbs_index(2) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 210)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_wetdp((nbs_index(3) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 211)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, ([&]() { std::vector<double> _v; for (int _i176 = (nbs_index(0) + 1); _i176 <= nbs_index(1); ++_i176) _v.push_back((seg_mdwat(_i176) / avogadro)); return _v; }()).data(), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 212)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, ([&]() { std::vector<double> _v; for (int _i177 = (nbs_index(1) + 1); _i177 <= nbs_index(2); ++_i177) _v.push_back((seg_mdwat(_i177) / avogadro)); return _v; }()).data(), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 213)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, ([&]() { std::vector<double> _v; for (int _i178 = (nbs_index(2) + 1); _i178 <= nbs_index(3); ++_i178) _v.push_back((seg_mdwat(_i178) / avogadro)); return _v; }()).data(), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 214)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, ([&]() { std::vector<double> _v; for (int _i179 = (nbs_index(3) + 1); _i179 <= nbs_index(4); ++_i179) _v.push_back((seg_mdwat(_i179) / avogadro)); return _v; }()).data(), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 215)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_sarea(1), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 216)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_sarea((nbs_index(1) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 217)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_sarea((nbs_index(2) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 218)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_sarea((nbs_index(3) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 219)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_sarea((nbs_index(4) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 220)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_sarea((nbs_index(5) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 221)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_sarea((nbs_index(6) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 222)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_vconc(1), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 223)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_vconc((nbs_index(1) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 224)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_vconc((nbs_index(2) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 225)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_vconc((nbs_index(3) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 226)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_vconc((nbs_index(4) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 227)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_vconc((nbs_index(5) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 228)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_vconc((nbs_index(6) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 229)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_rhopar(1), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 230)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_rhopar((nbs_index(1) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 231)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_rhopar((nbs_index(2) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 232)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_rhopar((nbs_index(3) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 233)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_rhopar((nbs_index(4) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 234)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_rhopar((nbs_index(5) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 235)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_rhopar((nbs_index(6) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 236)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_cn_3nm(1), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 237)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_ccn_1(1), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 238)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_ccn_2(1), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 239)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_ccn_3(1), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 240)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_cdn(1), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 241)) {
            select_array_segment(nbs, 1, 1, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(1));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 242)) {
            select_array_segment(nbs, 1, 1, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(3));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 243)) {
            select_array_segment(nbs, 1, 1, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(6));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 244)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol_wat(1), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 245)) {
            select_array_segment(nbs, 1, 2, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(1));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 246)) {
            select_array_segment(nbs, 1, 2, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(2));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 247)) {
            select_array_segment(nbs, 1, 2, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(3));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 248)) {
            select_array_segment(nbs, 1, 2, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(6));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 249)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol_wat((nbs_index(1) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 250)) {
            select_array_segment(nbs, 1, 3, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(1));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 251)) {
            select_array_segment(nbs, 1, 3, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(2));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 252)) {
            select_array_segment(nbs, 1, 3, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(3));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 253)) {
            select_array_segment(nbs, 1, 3, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(4));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 254)) {
            select_array_segment(nbs, 1, 3, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(5));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 255)) {
            select_array_segment(nbs, 1, 3, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(6));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 256)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol_wat((nbs_index(2) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 257)) {
            select_array_segment(nbs, 1, 4, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(1));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 258)) {
            select_array_segment(nbs, 1, 4, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(2));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 259)) {
            select_array_segment(nbs, 1, 4, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(3));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 260)) {
            select_array_segment(nbs, 1, 4, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(4));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 261)) {
            select_array_segment(nbs, 1, 4, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(5));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 262)) {
            select_array_segment(nbs, 1, 4, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(6));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 263)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol_wat((nbs_index(3) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 264)) {
            select_array_segment(nbs, 1, 5, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(2));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 265)) {
            select_array_segment(nbs, 1, 5, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(3));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 266)) {
            select_array_segment(nbs, 1, 6, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(5));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 267)) {
            select_array_segment(nbs, 1, 7, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(5));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if ((_c118 >= (item1_mode_diags + 268) && _c118 <= (item1_mode_diags + 284))) {
          }
          else if (_c118 == (item1_mode_diags + 345)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_mdtfixsink(1), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 346)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_mdtfixsink((nbs_index(1) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 347)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_mdtfixsink((nbs_index(2) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 348)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_mdtfixsink((nbs_index(3) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 349)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_mdtfixsink((nbs_index(4) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 350)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_mdtfixsink((nbs_index(5) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 351)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_mdtfixsink((nbs_index(6) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 352)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_mdtfixflag(1), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 353)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_mdtfixflag((nbs_index(1) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 354)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_mdtfixflag((nbs_index(2) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 355)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_mdtfixflag((nbs_index(3) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 356)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_mdtfixflag((nbs_index(4) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 357)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_mdtfixflag((nbs_index(5) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 358)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_mdtfixflag((nbs_index(6) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 373)) {
          }
          else if (_c118 == (item1_mode_diags + 374)) {
            select_array_segment(nbs, 0, nmasprimnhaitsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 375)) {
            select_array_segment(nbs, 0, nmasprimnhaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 376)) {
            select_array_segment(nbs, 0, nmasprimnhcorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 377)) {
          }
          else if (_c118 == (item1_mode_diags + 378)) {
            select_array_segment(nbs, 0, nmasprimntaitsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 379)) {
            select_array_segment(nbs, 0, nmasprimntaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 380)) {
            select_array_segment(nbs, 0, nmasprimntcorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 381)) {
            select_array_segment(nbs, 0, nmascondnnaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 382)) {
            select_array_segment(nbs, 0, nmascondnncorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 383)) {
          }
          else if (_c118 == (item1_mode_diags + 384)) {
            select_array_segment(nbs, 0, nmasddepnhaitsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 385)) {
            select_array_segment(nbs, 0, nmasddepnhaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 386)) {
            select_array_segment(nbs, 0, nmasddepnhcorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 387)) {
          }
          else if (_c118 == (item1_mode_diags + 388)) {
            select_array_segment(nbs, 0, nmasddepntaitsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 389)) {
            select_array_segment(nbs, 0, nmasddepntaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 390)) {
            select_array_segment(nbs, 0, nmasddepntcorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 391)) {
            select_array_segment(nbs, 0, nmasddepnnaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 392)) {
            select_array_segment(nbs, 0, nmasddepnncorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 393)) {
          }
          else if (_c118 == (item1_mode_diags + 394)) {
            select_array_segment(nbs, 0, nmasnuscnhaitsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 395)) {
            select_array_segment(nbs, 0, nmasnuscnhaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 396)) {
            select_array_segment(nbs, 0, nmasnuscnhcorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 397)) {
          }
          else if (_c118 == (item1_mode_diags + 398)) {
            select_array_segment(nbs, 0, nmasnuscntaitsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 399)) {
            select_array_segment(nbs, 0, nmasnuscntaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 400)) {
            select_array_segment(nbs, 0, nmasnuscntcorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 401)) {
            select_array_segment(nbs, 0, nmasnuscnnaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 402)) {
            select_array_segment(nbs, 0, nmasnuscnncorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 403)) {
          }
          else if (_c118 == (item1_mode_diags + 404)) {
            select_array_segment(nbs, 0, nmasimscnhaitsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 405)) {
            select_array_segment(nbs, 0, nmasimscnhaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 406)) {
            select_array_segment(nbs, 0, nmasimscnhcorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 407)) {
          }
          else if (_c118 == (item1_mode_diags + 408)) {
            select_array_segment(nbs, 0, nmasimscntaitsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 409)) {
            select_array_segment(nbs, 0, nmasimscntaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 410)) {
            select_array_segment(nbs, 0, nmasimscntcorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 411)) {
            select_array_segment(nbs, 0, nmasimscnnaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 412)) {
            select_array_segment(nbs, 0, nmasimscnncorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 413)) {
            select_array_segment(nbs, 0, nmasprocnhintr23, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 414)) {
            select_array_segment(nbs, 0, nmasprocntintr23, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if ((_c118 >= (item1_mode_diags + 415) && _c118 <= (item1_mode_diags + 420))) {
          }
          else if (_c118 == (item1_mode_diags + 421)) {
            select_array_segment(nbs, 0, nmascoagnhintr23, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 422)) {
            select_array_segment(nbs, 0, nmascoagnhintr24, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 423)) {
            select_array_segment(nbs, 0, nmascoagntintr23, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 424)) {
            select_array_segment(nbs, 0, nmascoagntintr24, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 425)) {
            select_array_segment(nbs, 0, nmascoagnhintr34, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 426)) {
            select_array_segment(nbs, 0, nmascoagntintr34, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 427)) {
            select_array_segment(nbs, 0, nmascoagnnintr34, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 428)) {
          }
          else if (_c118 == (item1_mode_diags + 429)) {
            select_array_segment(nbs, 0, nmasmergnhintr23, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 430)) {
            select_array_segment(nbs, 0, nmasmergnhintr34, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 431)) {
          }
          else if (_c118 == (item1_mode_diags + 432)) {
            select_array_segment(nbs, 0, nmasmergntintr23, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 433)) {
            select_array_segment(nbs, 0, nmasmergntintr34, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 434)) {
            select_array_segment(nbs, 0, nmasmergnnintr34, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 435)) {
          }
          else if (_c118 == (item1_mode_diags + 436)) {
            select_array_segment(nbs, 1, 2, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(9));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 437)) {
            select_array_segment(nbs, 1, 3, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(9));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 438)) {
            select_array_segment(nbs, 1, 4, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(9));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 439)) {
          }
          else if (_c118 == (item1_mode_diags + 440)) {
            select_array_segment(nbs, 1, 2, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(7));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 441)) {
            select_array_segment(nbs, 1, 3, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(7));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 442)) {
            select_array_segment(nbs, 1, 4, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(7));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 443)) {
            select_array_segment(nbs, 1, 3, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(8));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 444)) {
            select_array_segment(nbs, 1, 4, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(8));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 474)) {
          }
          else if (_c118 == (item1_mode_diags + 475)) {
            select_array_segment(nbs, 0, nmasddepdusupins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 476)) {
            select_array_segment(nbs, 0, nmasnuscdusupins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 477)) {
            select_array_segment(nbs, 0, nmasimscdusupins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 478)) {
            select_array_segment(nbs, 0, nmascondsusupins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 479)) {
            select_array_segment(nbs, 0, nmascondocsupins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 480)) {
            select_array_segment(nbs, 0, nmascondsosupins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 481)) {
            for (int _i182 = 1; _i182 <= model_levels; ++_i182)
              for (int _i181 = 1; _i181 <= rows; ++_i181)
                for (int _i180 = 1; _i180 <= row_length; ++_i180)
                  mode_diags(_i180, _i181, _i182, k) = 0.0;
          }
          else if (_c118 == (item1_mode_diags + 482)) {
            select_array_segment(nbs, 0, nmascoagsuintr18, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 483)) {
            select_array_segment(nbs, 0, nmascoagocintr18, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 484)) {
            select_array_segment(nbs, 0, nmascoagsointr18, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 485)) {
            select_array_segment(nbs, 0, nmasagedduintr63, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 486)) {
            select_array_segment(nbs, 0, nmasagedduintr74, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 487)) {
            select_array_segment(nbs, 0, nmasagedduintr84, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 488)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_drydp((nbs_index(7) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 489)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_sarea((nbs_index(7) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 490)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_vconc((nbs_index(7) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 491)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_rhopar((nbs_index(7) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 492)) {
            select_array_segment(nbs, 1, 8, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(5));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 493)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_mdtfixsink((nbs_index(7) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 494)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_mdtfixflag((nbs_index(7) + 1)), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 499)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_ccn_4(1), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 500)) {
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_ccn_5(1), &mode_diags(1, 1, 1, k));
          }
          else if ((_c118 >= (item1_mode_diags + 501) && _c118 <= (item1_mode_diags + 504))) {
          }
          else if (_c118 == (item1_mode_diags + 505)) {
            select_array_segment(nbs, 0, nmasddepmpaitsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 506)) {
            select_array_segment(nbs, 0, nmasddepmpaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 507)) {
            select_array_segment(nbs, 0, nmasddepmpcorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 508)) {
            select_array_segment(nbs, 0, nmasddepmpaitins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 509)) {
            select_array_segment(nbs, 0, nmasddepmpaccins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 510)) {
            select_array_segment(nbs, 0, nmasddepmpcorins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 511)) {
            select_array_segment(nbs, 0, nmasddepmpsupins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 512)) {
            select_array_segment(nbs, 0, nmasnuscmpaitsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 513)) {
            select_array_segment(nbs, 0, nmasnuscmpaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 514)) {
            select_array_segment(nbs, 0, nmasnuscmpcorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 515)) {
            select_array_segment(nbs, 0, nmasnuscmpaitins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 516)) {
            select_array_segment(nbs, 0, nmasnuscmpaccins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 517)) {
            select_array_segment(nbs, 0, nmasnuscmpcorins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 518)) {
            select_array_segment(nbs, 0, nmasnuscmpsupins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 519)) {
            select_array_segment(nbs, 0, nmasimscmpaitsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 520)) {
            select_array_segment(nbs, 0, nmasimscmpaccsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 521)) {
            select_array_segment(nbs, 0, nmasimscmpcorsol, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 522)) {
            select_array_segment(nbs, 0, nmasimscmpaitins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 523)) {
            select_array_segment(nbs, 0, nmasimscmpaccins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 524)) {
            select_array_segment(nbs, 0, nmasimscmpcorins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 525)) {
            select_array_segment(nbs, 0, nmasimscmpsupins, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 526)) {
            select_array_segment(nbs, 0, nmasprocmpintr23, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 527)) {
            select_array_segment(nbs, 0, nmascoagmpintr23, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 528)) {
            select_array_segment(nbs, 0, nmascoagmpintr24, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 529)) {
            select_array_segment(nbs, 0, nmascoagmpintr34, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 530)) {
            select_array_segment(nbs, 0, nmascoagmpintr53, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 531)) {
            select_array_segment(nbs, 0, nmascoagmpintr54, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 532)) {
            select_array_segment(nbs, 0, nmascoagmpintr64, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 533)) {
            select_array_segment(nbs, 0, nmasagedmpintr52, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 534)) {
            select_array_segment(nbs, 0, nmasagedmpintr63, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 535)) {
            select_array_segment(nbs, 0, nmasagedmpintr74, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 536)) {
            select_array_segment(nbs, 0, nmasagedmpintr84, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 537)) {
            select_array_segment(nbs, 0, nmasmergmpintr23, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 538)) {
            select_array_segment(nbs, 0, nmasmergmpintr34, i_start, i_end, nullptr, nullptr);
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_bud_aer_mas(i_start), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 539)) {
            select_array_segment(nbs, 1, 2, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(10));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 540)) {
            select_array_segment(nbs, 1, 3, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(10));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 541)) {
            select_array_segment(nbs, 1, 4, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(10));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 542)) {
            select_array_segment(nbs, 1, 5, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(10));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 543)) {
            select_array_segment(nbs, 1, 6, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(10));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 544)) {
            select_array_segment(nbs, 1, 7, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(10));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else if (_c118 == (item1_mode_diags + 545)) {
            select_array_segment(nbs, 1, 8, i_start_cp, i_end_cp, cm_tmp(nmodes), cm_tmp(10));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &mode_diags(1, 1, 1, k));
          }
          else {
            cmessage = " Item not found in CASE statement";
            throw std::runtime_error("ukca_aero_ctl: error exit (ereport)");
          }
          }
          if ((verbose == 2)) {
            umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_aero_ctl")), nullptr, nullptr, nullptr, nullptr);
          }
        }
      } }
    }
    { const auto _c183 = glomap_config.i_ukca_activation_scheme;
    if (_c183 == i_ukca_activation_arg) {
      { const int _e184 = nmodes;
      for (imode = 1; imode <= _e184; ++imode) {
        if (mode(imode)) {
          insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_drydp((nbs_index((imode - 1)) + 1)), &drydiam(1, 1, 1, imode));
        }
      } }
    }
    else if (_c183 == i_ukca_activation_jones) {
      i = name2ntpindex(std::string("cdnc      "));
      { const int _e185 = nbs;
      for (jl = 1; jl <= _e185; ++jl) {
        seg_v1d_tmp(jl) = (1.0e+6 * seg_cdn(jl));
      } }
      insert_seg(lb, ncs, nbs, stride_s, model_levels, ptr(seg_v1d_tmp), &all_ntp(i).data_3d(1, 1, 1));
    }
    }
    { const int _e186 = nbs;
    for (jl = 1; jl <= _e186; ++jl) {
      seg_v1d_tmp(jl) = 0.0;
    } }
    { const int _e187 = mode_cor_sol;
    for (imode = mode_nuc_sol; imode <= _e187; ++imode) {
      { const int _e188 = nbs;
      for (jl = 1; jl <= _e188; ++jl) {
        seg_v1d_tmp(jl) = (seg_v1d_tmp(jl) + seg_sarea((nbs_index((imode - 1)) + jl)));
      } }
    } }
    i = name2ntpindex(std::string("surfarea  "));
    insert_seg(lb, ncs, nbs, stride_s, model_levels, ptr(seg_v1d_tmp), &all_ntp(i).data_3d(1, 1, 1));
    if (glomap_config.l_ukca_radaer) {
      errcode = 0;
      { const int _e189 = nmodes;
      for (imode = mode_ait_sol; imode <= _e189; ++imode) {
        i_start = (nbs_index((imode - 1)) + 1);
        select_array_segment(nbs, 1, imode, i_start, i_end, nullptr, nullptr);
        if (mode(imode)) {
          { const auto _c190 = imode;
          if (_c190 == mode_ait_sol) {
            i = name2ntpindex(std::string("drydiam_ait_sol     "));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_drydp(i_start), &all_ntp(i).data_3d(1, 1, 1));
            i = name2ntpindex(std::string("wetdiam_ait_sol     "));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_wetdp(i_start), &all_ntp(i).data_3d(1, 1, 1));
            i = name2ntpindex(std::string("aerdens_ait_sol     "));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_rhopar(i_start), &all_ntp(i).data_3d(1, 1, 1));
            i = name2ntpindex(std::string("pvol_h2o_ait_sol    "));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol_wat(i_start), &all_ntp(i).data_3d(1, 1, 1));
          }
          else if (_c190 == mode_acc_sol) {
            i = name2ntpindex(std::string("drydiam_acc_sol     "));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_drydp(i_start), &all_ntp(i).data_3d(1, 1, 1));
            i = name2ntpindex(std::string("wetdiam_acc_sol     "));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_wetdp(i_start), &all_ntp(i).data_3d(1, 1, 1));
            i = name2ntpindex(std::string("aerdens_acc_sol     "));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_rhopar(i_start), &all_ntp(i).data_3d(1, 1, 1));
            i = name2ntpindex(std::string("pvol_h2o_acc_sol    "));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol_wat(i_start), &all_ntp(i).data_3d(1, 1, 1));
          }
          else if (_c190 == mode_cor_sol) {
            i = name2ntpindex(std::string("drydiam_cor_sol     "));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_drydp(i_start), &all_ntp(i).data_3d(1, 1, 1));
            i = name2ntpindex(std::string("wetdiam_cor_sol     "));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_wetdp(i_start), &all_ntp(i).data_3d(1, 1, 1));
            i = name2ntpindex(std::string("aerdens_cor_sol     "));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_rhopar(i_start), &all_ntp(i).data_3d(1, 1, 1));
            i = name2ntpindex(std::string("pvol_h2o_cor_sol    "));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol_wat(i_start), &all_ntp(i).data_3d(1, 1, 1));
          }
          else if (_c190 == mode_ait_insol) {
            i = name2ntpindex(std::string("drydiam_ait_insol   "));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_drydp(i_start), &all_ntp(i).data_3d(1, 1, 1));
            i = name2ntpindex(std::string("aerdens_ait_insol   "));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_rhopar(i_start), &all_ntp(i).data_3d(1, 1, 1));
          }
          else if (_c190 == mode_acc_insol) {
            i = name2ntpindex(std::string("drydiam_acc_insol   "));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_drydp(i_start), &all_ntp(i).data_3d(1, 1, 1));
            i = name2ntpindex(std::string("aerdens_acc_insol   "));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_rhopar(i_start), &all_ntp(i).data_3d(1, 1, 1));
          }
          else if (_c190 == mode_cor_insol) {
            i = name2ntpindex(std::string("drydiam_cor_insol   "));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_drydp(i_start), &all_ntp(i).data_3d(1, 1, 1));
            i = name2ntpindex(std::string("aerdens_cor_insol   "));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_rhopar(i_start), &all_ntp(i).data_3d(1, 1, 1));
          }
          else if (_c190 == mode_sup_insol) {
            i = name2ntpindex(std::string("drydiam_sup_insol   "));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_drydp(i_start), &all_ntp(i).data_3d(1, 1, 1));
            i = name2ntpindex(std::string("aerdens_sup_insol   "));
            insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_rhopar(i_start), &all_ntp(i).data_3d(1, 1, 1));
          }
          else {
            cmessage = " Mode not found in RADAER coupling CASE statement";
            errcode = std::abs(imode);
            throw std::runtime_error("ukca_aero_ctl: error exit (ereport)");
          }
          }
          { const int _e191 = (*ncp);
          for (icp = 1; icp <= _e191; ++icp) {
            if (component(imode, icp)) {
              select_array_segment(nbs, 1, imode, i_start_cp, i_end_cp, cm_tmp(nmodes), &icp);
              if ((imode == mode_ait_sol)) {
                { const auto _c192 = icp;
                if (_c192 == cp_su) {
                  i = name2ntpindex(std::string("pvol_su_ait_sol    "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else if (_c192 == cp_bc) {
                  i = name2ntpindex(std::string("pvol_bc_ait_sol     "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else if (_c192 == cp_oc) {
                  i = name2ntpindex(std::string("pvol_oc_ait_sol     "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else if (_c192 == cp_so) {
                  i = name2ntpindex(std::string("pvol_so_ait_sol     "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else if (_c192 == cp_no3) {
                  i = name2ntpindex(std::string("pvol_no3_ait_sol     "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else if (_c192 == cp_nh4) {
                  i = name2ntpindex(std::string("pvol_nh4_ait_sol     "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else if (_c192 == cp_mp) {
                  i = name2ntpindex(std::string("pvol_mp_ait_sol     "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else {
                  cmessage = (std::string(" Component not found in RADAER coupling CASE") + std::string(" statement"));
                  errcode = (std::abs((imode * 100)) + std::abs(icp));
                  throw std::runtime_error("ukca_aero_ctl: error exit (ereport)");
                }
                }
              } else if ((imode == mode_acc_sol)) {
                { const auto _c193 = icp;
                if (_c193 == cp_su) {
                  i = name2ntpindex(std::string("pvol_su_acc_sol     "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else if (_c193 == cp_bc) {
                  i = name2ntpindex(std::string("pvol_bc_acc_sol     "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else if (_c193 == cp_oc) {
                  i = name2ntpindex(std::string("pvol_oc_acc_sol     "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else if (_c193 == cp_cl) {
                  i = name2ntpindex(std::string("pvol_ss_acc_sol     "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else if (_c193 == cp_no3) {
                  i = name2ntpindex(std::string("pvol_no3_acc_sol     "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else if (_c193 == cp_nh4) {
                  i = name2ntpindex(std::string("pvol_nh4_acc_sol     "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else if (_c193 == cp_nn) {
                  i = name2ntpindex(std::string("pvol_nn_acc_sol     "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else if (_c193 == cp_du) {
                  i = name2ntpindex(std::string("pvol_du_acc_sol     "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else if (_c193 == cp_so) {
                  i = name2ntpindex(std::string("pvol_so_acc_sol     "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else if (_c193 == cp_mp) {
                  i = name2ntpindex(std::string("pvol_mp_acc_sol     "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else {
                  cmessage = (std::string(" Component not found in RADAER coupling CASE") + std::string(" statement"));
                  errcode = (std::abs((imode * 100)) + std::abs(icp));
                  throw std::runtime_error("ukca_aero_ctl: error exit (ereport)");
                }
                }
              } else if ((imode == mode_cor_sol)) {
                { const auto _c194 = icp;
                if (_c194 == cp_su) {
                  i = name2ntpindex(std::string("pvol_su_cor_sol     "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else if (_c194 == cp_bc) {
                  i = name2ntpindex(std::string("pvol_bc_cor_sol     "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else if (_c194 == cp_oc) {
                  i = name2ntpindex(std::string("pvol_oc_cor_sol     "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else if (_c194 == cp_cl) {
                  i = name2ntpindex(std::string("pvol_ss_cor_sol     "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else if (_c194 == cp_no3) {
                  i = name2ntpindex(std::string("pvol_no3_cor_sol     "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else if (_c194 == cp_nh4) {
                  i = name2ntpindex(std::string("pvol_nh4_cor_sol     "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else if (_c194 == cp_nn) {
                  i = name2ntpindex(std::string("pvol_nn_cor_sol     "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else if (_c194 == cp_du) {
                  i = name2ntpindex(std::string("pvol_du_cor_sol     "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else if (_c194 == cp_so) {
                  i = name2ntpindex(std::string("pvol_so_cor_sol     "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else if (_c194 == cp_mp) {
                  i = name2ntpindex(std::string("pvol_mp_cor_sol     "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else {
                  cmessage = (std::string(" Component not found in RADAER coupling CASE") + std::string(" statement"));
                  errcode = (std::abs((imode * 100)) + std::abs(icp));
                  throw std::runtime_error("ukca_aero_ctl: error exit (ereport)");
                }
                }
              } else if ((imode == mode_ait_insol)) {
                { const auto _c195 = icp;
                if (_c195 == cp_bc) {
                  i = name2ntpindex(std::string("pvol_bc_ait_insol   "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else if (_c195 == cp_oc) {
                  i = name2ntpindex(std::string("pvol_oc_ait_insol   "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else if (_c195 == cp_mp) {
                  i = name2ntpindex(std::string("pvol_mp_ait_insol   "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else {
                  cmessage = (std::string(" Component not found in RADAER coupling CASE") + std::string(" statement"));
                  errcode = (std::abs((imode * 100)) + std::abs(icp));
                  throw std::runtime_error("ukca_aero_ctl: error exit (ereport)");
                }
                }
              } else if ((imode == mode_acc_insol)) {
                { const auto _c196 = icp;
                if (_c196 == cp_du) {
                  i = name2ntpindex(std::string("pvol_du_acc_insol   "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else if (_c196 == cp_mp) {
                  i = name2ntpindex(std::string("pvol_mp_acc_insol   "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else {
                  cmessage = (std::string(" Component not found in RADAER coupling CASE") + std::string(" statement"));
                  errcode = (std::abs((imode * 100)) + std::abs(icp));
                  throw std::runtime_error("ukca_aero_ctl: error exit (ereport)");
                }
                }
              } else if ((imode == mode_cor_insol)) {
                { const auto _c197 = icp;
                if (_c197 == cp_du) {
                  i = name2ntpindex(std::string("pvol_du_cor_insol   "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else if (_c197 == cp_mp) {
                  i = name2ntpindex(std::string("pvol_mp_cor_insol   "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else {
                  cmessage = (std::string(" Component not found in RADAER coupling CASE") + std::string(" statement"));
                  errcode = (std::abs((imode * 100)) + std::abs(icp));
                  throw std::runtime_error("ukca_aero_ctl: error exit (ereport)");
                }
                }
              } else if ((imode == mode_sup_insol)) {
                { const auto _c198 = icp;
                if (_c198 == cp_du) {
                  i = name2ntpindex(std::string("pvol_du_sup_insol   "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else if (_c198 == cp_mp) {
                  i = name2ntpindex(std::string("pvol_mp_sup_insol   "));
                  insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_pvol(i_start_cp), &all_ntp(i).data_3d(1, 1, 1));
                }
                else {
                  cmessage = (std::string(" Component not found in RADAER coupling CASE") + std::string(" statement"));
                  errcode = (std::abs((imode * 100)) + std::abs(icp));
                  throw std::runtime_error("ukca_aero_ctl: error exit (ereport)");
                }
                }
              } else {
                cmessage = " mode out of range in RADAER coupling IF clause";
                errcode = std::abs(imode);
                throw std::runtime_error("ukca_aero_ctl: error exit (ereport)");
              }
            }
          } }
        }
      } }
      if ((errcode != 0)) {
        cmessage = " Element of all_ntp array uninitialised";
        throw std::runtime_error("ukca_aero_ctl: error exit (ereport)");
      }
    }
    if (glomap_config.l_ntpreq_dryd_nuc_sol) {
      i = name2ntpindex(std::string("drydiam_nuc_sol     "));
      insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_drydp((nbs_index((mode_nuc_sol - 1)) + 1)), &all_ntp(i).data_3d(1, 1, 1));
    }
    if ((l_ukca_cmip6_diags || l_ukca_pm_diags)) {
      { const int _e199 = nmodes;
      for (imode = 1; imode <= _e199; ++imode) {
        if (mode(imode)) {
          insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_mdwat((nbs_index((imode - 1)) + 1)), &mdwat_diag(1, imode));
        }
      } }
    }
    if (l_ukca_pm_diags) {
      { const int _e200 = nmodes;
      for (imode = 1; imode <= _e200; ++imode) {
        if (mode(imode)) {
          insert_seg(lb, ncs, nbs, stride_s, model_levels, &seg_wetdp((nbs_index((imode - 1)) + 1)), &wetdp_diag(1, imode));
        }
      } }
    }
  } }
  if (l_dust_mp_slinn_impc_scav) ukca_impc_scav_dust_dealloc();
  { const int _e201 = nmodes;
  for (imode = 1; imode <= _e201; ++imode) {
    if (mode(imode)) {
      if ((verbose > 0)) {
        throw std::runtime_error("ukca_aero_ctl: lines 4917-4939 not ported (not run in the BOMEX reference)");
      }
    }
  } }
  if ((verbose > 1)) {
    throw std::runtime_error("ukca_aero_ctl: lines 4946-4996 not ported (not run in the BOMEX reference)");
  }
  if (firstcall) firstcall = false;
  return;
}

// extract_seg (ukca_aero_ctl.f90 lines 5072-5104)
void extract_seg(int lbase, int ncol, int nb, int stride, int nl, double* a_p, double* b_p) {
  V1<double> a{a_p, 1};
  V1<double> b{b_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "EXTRACT_SEG";
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ia = uninit_value<int>();
  [[maybe_unused]] int ib = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  ia = lbase;
  ib = 1;
  { const int _e1 = ncol;
  for (ic = 1; ic <= _e1; ++ic) {
    { const int _e2 = nl;
    for (l = 1; l <= _e2; ++l) {
      b(ib) = a(ia);
      ib = (ib + 1);
      ia = (ia + stride);
    } }
    ia = (lbase + ic);
  } }
}

// surface_to_seg (ukca_aero_ctl.f90 lines 5005-5036)
void surface_to_seg(int lbase, int ncol, int nb, int stride, int nl, double* a_p, double* b_p) {
  V1<double> a{a_p, 1};
  V1<double> b{b_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "SURFACE_TO_SEG";
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ia = uninit_value<int>();
  [[maybe_unused]] int ib = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  ia = lbase;
  ib = 1;
  { const int _e1 = ncol;
  for (ic = 1; ic <= _e1; ++ic) {
    { const int _e2 = nl;
    for (l = 1; l <= _e2; ++l) {
      b(ib) = a(ia);
      ib = (ib + 1);
    } }
    ia = (lbase + ic);
  } }
}

// surface_to_seg_int (ukca_aero_ctl.f90 lines 5038-5070)
void surface_to_seg_int(int lbase, int ncol, int nb, int stride, int nl, int* a_p, int* b_p) {
  V1<int> a{a_p, 1};
  V1<int> b{b_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "SURFACE_TO_SEG_INT";
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ia = uninit_value<int>();
  [[maybe_unused]] int ib = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  throw std::runtime_error("surface_to_seg_int: lines 5058-5069 not ported (not run in the BOMEX reference)");
}

// int_ins_seg (ukca_aero_ctl.f90 lines 5134-5166)
void int_ins_seg(int lbase, int ncol, int nb, int stride, int nl, int* b_p, int* a_p) {
  V1<int> b{b_p, 1};
  V1<int> a{a_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "INT_INS_SEG";
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ia = uninit_value<int>();
  [[maybe_unused]] int ib = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  ia = lbase;
  ib = 1;
  { const int _e1 = ncol;
  for (ic = 1; ic <= _e1; ++ic) {
    { const int _e2 = nl;
    for (l = 1; l <= _e2; ++l) {
      a(ia) = b(ib);
      ib = (ib + 1);
      ia = (ia + stride);
    } }
    ia = (lbase + ic);
  } }
}

// select_array_segment (ukca_aero_ctl.f90 lines 5168-5219)
void select_array_segment(int dim1_len, int dim2_start, int dim2_index, int& i_start, int& i_end, int* dim2_len_p, int* dim3_index_p) {
  if (((dim2_len_p != nullptr) && (dim3_index_p != nullptr))) {
    i_end = ((dim1_len * (*dim2_len_p)) * (((*dim3_index_p) - 1)));
  } else {
    i_end = 0;
  }
  i_end = (i_end + ((dim1_len * (((dim2_index - dim2_start) + 1)))));
  i_start = ((i_end - dim1_len) + 1);
}

// insert_seg (ukca_aero_ctl.f90 lines 5106-5132)
void insert_seg(int lbase, int ncol, int nb, int stride, int nl, double* b_p, double* a_p) {
  V1<double> b{b_p, 1};
  V1<double> a{a_p, 1};
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ia = uninit_value<int>();
  [[maybe_unused]] int ib = uninit_value<int>();
  ia = lbase;
  ib = 1;
  { const int _e1 = ncol;
  for (ic = 1; ic <= _e1; ++ic) {
    { const int _e2 = nl;
    for (l = 1; l <= _e2; ++l) {
      a(ia) = b(ib);
      ib = (ib + 1);
      ia = (ia + stride);
    } }
    ia = (lbase + ic);
  } }
}

}  // namespace lfric::physics::uk
