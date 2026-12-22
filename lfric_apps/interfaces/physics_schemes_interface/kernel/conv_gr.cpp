// conv_gr_kernel_mod (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "interfaces/physics_schemes_interface/kernel/conv_gr.hpp"
#include "support/kcap.hpp"
#include "support/device_physics.hpp"
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <Kokkos_Core.hpp>
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"
#include "science/physics_schemes/um/modules/cv_dependent_switch_mod.hpp"
#include "science/physics_schemes/um/modules/jules_control_init_mod.hpp"
#include "science/physics_schemes/um/modules/jules_surface_mod.hpp"
#include "science/physics_schemes/um/modules/mixing_config_mod.hpp"
#include "science/physics_schemes/um/modules/timestepping_config_mod.hpp"
#include "science/physics_schemes/um/modules/microphysics_config_mod.hpp"
#include "science/physics_schemes/um/modules/timestep_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/tuning_segments_mod.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"


#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/jules_control_init_mod.hpp"
#include "science/physics_schemes/um/modules/aerosol_config_mod.hpp"
#include "science/physics_schemes/um/modules/ukca_option_mod.hpp"
#include "science/physics_schemes/um/modules/bl_option_mod.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"
#include "science/physics_schemes/um/modules/cv_param_mod.hpp"
#include "science/physics_schemes/um/modules/jules_surface_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/pc2_constants_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/timestep_mod.hpp"
#include "science/physics_schemes/um/modules/free_tracers_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/wtrac_conv_mod.hpp"
#include "science/physics_schemes/um/modules/tuning_segments_mod.hpp"
#include "science/physics_schemes/um/modules/mixing_config_mod.hpp"
#include "science/physics_schemes/um/modules/timestepping_config_mod.hpp"
#include "science/physics_schemes/um/modules/microphysics_config_mod.hpp"
#include "science/physics_schemes/um/glue_conv-6a.hpp"
#include "interfaces/physics_schemes_interface/ukca/modules/um_ukca_init_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/um_ukca_init.hpp"
#ifdef KOKKOS_ENABLE_CUDA
#include "science/physics_schemes/um/conv_device_gen.hpp"
#endif

namespace lfric::physics {

// conv_gr_code (conv_gr_kernel_mod.f90 lines 502-3511)
void conv_gr_code(int nlayers, int ncells, int outer, double* rho_in_w3_p, double* rho_in_wth_p, double* wetrho_in_w3_p, double* wetrho_in_wth_p, double* exner_in_w3_p, double* exner_in_wth_p, double* w_in_wth_p, double* theta_latest_p, double* u_in_w3_latest_p, double* v_in_w3_latest_p, double* height_w3_p, double* height_wth_p, double* delta_p, int* ntml_2d_p, int* cumulus_2d_p, double* tile_fraction_p, double* dt_conv_p, double* dmv_conv_p, double* dmcl_conv_p, double* dms_conv_p, double* du_conv_p, double* dv_conv_p, double* conv_prog_precip_p, double* conv_prog_dtheta_p, double* conv_prog_dmv_p, double* m_v_p, double* m_cl_p, double* m_cf_p, double* cf_ice_p, double* cf_liq_p, double* cf_bulk_p, double* cca_p, double* ccw_p, double* cape_diluted_p, double* conv_rain_p, double* conv_snow_p, double* conv_rain_3d_p, double* conv_snow_3d_p, double* cca_2d_p, double* dd_mf_cb_p, double* massflux_up_p, double* massflux_down_p, double* tke_bl_p, double* zh_2d_p, int* shallow_flag_p, double* uw0_flux_p, double* vw0_flux_p, double* lcl_height_p, double* parcel_top_p, int* level_parcel_top_p, double* wstar_2d_p, double* thv_flux_p, double* parcel_buoyancy_p, double* qsat_at_lcl_p, double* dcfl_conv_p, double* dcff_conv_p, double* dbcf_conv_p, double* o3p_p, double* o1d_p, double* o3_p, double* nit_p, double* no_p, double* no3_p, double* lumped_n_p, double* n2o5_p, double* ho2no2_p, double* hono2_p, double* h2o2_p, double* ch4_p, double* co_p, double* hcho_p, double* meoo_p, double* meooh_p, double* h_p, double* oh_p, double* ho2_p, double* cl_p, double* cl2o2_p, double* clo_p, double* oclo_p, double* br_p, double* lumped_br_p, double* brcl_p, double* brono2_p, double* n2o_p, double* lumped_cl_p, double* hocl_p, double* hbr_p, double* hobr_p, double* clono2_p, double* cfcl3_p, double* cf2cl2_p, double* mebr_p, double* hono_p, double* c2h6_p, double* etoo_p, double* etooh_p, double* mecho_p, double* meco3_p, double* pan_p, double* c3h8_p, double* n_proo_p, double* i_proo_p, double* n_prooh_p, double* i_prooh_p, double* etcho_p, double* etco3_p, double* me2co_p, double* mecoch2oo_p, double* mecoch2ooh_p, double* ppan_p, double* meono2_p, double* c5h8_p, double* iso2_p, double* isooh_p, double* ison_p, double* macr_p, double* macro2_p, double* macrooh_p, double* mpan_p, double* hacet_p, double* mgly_p, double* nald_p, double* hcooh_p, double* meco3h_p, double* meco2h_p, double* h2_p, double* meoh_p, double* msa_p, double* nh3_p, double* cs2_p, double* csul_p, double* h2s_p, double* so3_p, double* passive_o3_p, double* age_of_air_p, double* dms_p, double* so2_p, double* h2so4_p, double* dmso_p, double* monoterpene_p, double* secondary_organic_p, double* n_nuc_sol_p, double* nuc_sol_su_p, double* nuc_sol_om_p, double* n_ait_sol_p, double* ait_sol_su_p, double* ait_sol_bc_p, double* ait_sol_om_p, double* n_acc_sol_p, double* acc_sol_su_p, double* acc_sol_bc_p, double* acc_sol_om_p, double* acc_sol_ss_p, double* n_cor_sol_p, double* cor_sol_su_p, double* cor_sol_bc_p, double* cor_sol_om_p, double* cor_sol_ss_p, double* n_ait_ins_p, double* ait_ins_bc_p, double* ait_ins_om_p, double* n_acc_ins_p, double* acc_ins_du_p, double* n_cor_ins_p, double* cor_ins_du_p, double* tnuc_p, double* tnuc_nlcl_p, double* deep_in_col_p, double* shallow_in_col_p, double* mid_in_col_p, double* freeze_level_p, double* deep_prec_p, double* shallow_prec_p, double* mid_prec_p, double* deep_term_p, double* cape_timescale_p, double* lowest_cv_base_p, double* lowest_cv_top_p, double* cv_base_p, double* cv_top_p, double* pres_cv_base_p, double* pres_cv_top_p, double* pres_lowest_cv_base_p, double* pres_lowest_cv_top_p, double* lowest_cca_2d_p, double* deep_cfl_limited_p, double* mid_cfl_limited_p, double* entrain_up_p, double* entrain_down_p, double* detrain_up_p, double* detrain_down_p, double* dd_dt_p, double* dd_dq_p, double* deep_dt_p, double* deep_dq_p, double* deep_massflux_p, double* shallow_dt_p, double* shallow_dq_p, double* shallow_massflux_p, double* mid_dt_p, double* mid_dq_p, double* mid_massflux_p, double* deep_tops_p, double* massflux_up_half_p, double* massflux_up_cmpta_p, double* cca_unadjusted_p, double* ccw_unadjusted_p, double* dth_conv_noshal_p, double* dmv_conv_noshal_p, int ndf_w3, int undf_w3, int* map_w3_p, int ndf_wth, int undf_wth, int* map_wth_p, int ndf_2d, int undf_2d, int* map_2d_p, int ndf_tile, int undf_tile, int* map_tile_p) {
  using jules_control_init_mod::n_land_tile;
  using aerosol_config_mod::glomap_mode;
  using aerosol_config_mod::glomap_mode_dust_and_clim;
  using aerosol_config_mod::glomap_mode_ukca;
  using bl_option_mod::max_tke;
  using cloud_inputs_mod::i_cld_vn;
  using cv_run_mod::n_conv_calls;
  using cv_run_mod::iconv_deep;
  using cv_run_mod::iconv_shallow;
  using cv_run_mod::l_mom;
  using cv_run_mod::qmin_conv;
  using cv_run_mod::l_safe_conv;
  using cv_run_mod::l_conv_prog_dtheta;
  using cv_run_mod::l_conv_prog_dq;
  using cv_run_mod::l_conv_prog_precip;
  using cv_run_mod::tau_conv_prog_dtheta;
  using cv_run_mod::tau_conv_prog_dq;
  using cv_run_mod::tau_conv_prog_precip;
  using cv_param_mod::dthetadt_conv_active_threshold;
  using cv_param_mod::conv_prog_precip_min_threshold;
  using jules_surface_mod::srf_ex_cnv_gust;
  using jules_surface_mod::ip_srfexwithcnv;
  using nlsizes_namelist_mod::bl_levels;
  using nlsizes_namelist_mod::n_cca_lev;
  using pc2_constants_mod::i_cld_pc2;
  using planet_constants_mod::p_zero;
  using planet_constants_mod::kappa;
  using planet_constants_mod::planet_radius;
  using planet_constants_mod::g;
  using timestep_mod::timestep;
  using free_tracers_inputs_mod::n_wtrac;
  using wtrac_conv_mod::l_wtrac_conv;
  using tuning_segments_mod::conv_gr_segment_size;
  using mixing_config_mod::smagorinsky;
  using timestepping_config_mod::outer_iterations;
  using microphysics_config_mod::prog_tnuc;
  V1<double> rho_in_w3{rho_in_w3_p, 1};
  V1<double> rho_in_wth{rho_in_wth_p, 1};
  V1<double> wetrho_in_w3{wetrho_in_w3_p, 1};
  V1<double> wetrho_in_wth{wetrho_in_wth_p, 1};
  V1<double> exner_in_w3{exner_in_w3_p, 1};
  V1<double> exner_in_wth{exner_in_wth_p, 1};
  V1<double> w_in_wth{w_in_wth_p, 1};
  V1<double> theta_latest{theta_latest_p, 1};
  V1<double> u_in_w3_latest{u_in_w3_latest_p, 1};
  V1<double> v_in_w3_latest{v_in_w3_latest_p, 1};
  V1<double> height_w3{height_w3_p, 1};
  V1<double> height_wth{height_wth_p, 1};
  V1<double> delta{delta_p, 1};
  V1<int> ntml_2d{ntml_2d_p, 1};
  V1<int> cumulus_2d{cumulus_2d_p, 1};
  V1<double> tile_fraction{tile_fraction_p, 1};
  V1<double> dt_conv{dt_conv_p, 1};
  V1<double> dmv_conv{dmv_conv_p, 1};
  V1<double> dmcl_conv{dmcl_conv_p, 1};
  V1<double> dms_conv{dms_conv_p, 1};
  V1<double> du_conv{du_conv_p, 1};
  V1<double> dv_conv{dv_conv_p, 1};
  V1<double> conv_prog_precip{conv_prog_precip_p, 1};
  V1<double> conv_prog_dtheta{conv_prog_dtheta_p, 1};
  V1<double> conv_prog_dmv{conv_prog_dmv_p, 1};
  V1<double> m_v{m_v_p, 1};
  V1<double> m_cl{m_cl_p, 1};
  V1<double> m_cf{m_cf_p, 1};
  V1<double> cf_ice{cf_ice_p, 1};
  V1<double> cf_liq{cf_liq_p, 1};
  V1<double> cf_bulk{cf_bulk_p, 1};
  V1<double> cca{cca_p, 1};
  V1<double> ccw{ccw_p, 1};
  V1<double> cape_diluted{cape_diluted_p, 1};
  V1<double> conv_rain{conv_rain_p, 1};
  V1<double> conv_snow{conv_snow_p, 1};
  V1<double> conv_rain_3d{conv_rain_3d_p, 1};
  V1<double> conv_snow_3d{conv_snow_3d_p, 1};
  V1<double> cca_2d{cca_2d_p, 1};
  V1<double> dd_mf_cb{dd_mf_cb_p, 1};
  V1<double> massflux_up{massflux_up_p, 1};
  V1<double> massflux_down{massflux_down_p, 1};
  V1<double> tke_bl{tke_bl_p, 1};
  V1<double> zh_2d{zh_2d_p, 1};
  V1<int> shallow_flag{shallow_flag_p, 1};
  V1<double> uw0_flux{uw0_flux_p, 1};
  V1<double> vw0_flux{vw0_flux_p, 1};
  V1<double> lcl_height{lcl_height_p, 1};
  V1<double> parcel_top{parcel_top_p, 1};
  V1<int> level_parcel_top{level_parcel_top_p, 1};
  V1<double> wstar_2d{wstar_2d_p, 1};
  V1<double> thv_flux{thv_flux_p, 1};
  V1<double> parcel_buoyancy{parcel_buoyancy_p, 1};
  V1<double> qsat_at_lcl{qsat_at_lcl_p, 1};
  V1<double> dcfl_conv{dcfl_conv_p, 1};
  V1<double> dcff_conv{dcff_conv_p, 1};
  V1<double> dbcf_conv{dbcf_conv_p, 1};
  V1<double> o3p{o3p_p, 1};
  V1<double> o1d{o1d_p, 1};
  V1<double> o3{o3_p, 1};
  V1<double> nit{nit_p, 1};
  V1<double> no{no_p, 1};
  V1<double> no3{no3_p, 1};
  V1<double> lumped_n{lumped_n_p, 1};
  V1<double> n2o5{n2o5_p, 1};
  V1<double> ho2no2{ho2no2_p, 1};
  V1<double> hono2{hono2_p, 1};
  V1<double> h2o2{h2o2_p, 1};
  V1<double> ch4{ch4_p, 1};
  V1<double> co{co_p, 1};
  V1<double> hcho{hcho_p, 1};
  V1<double> meoo{meoo_p, 1};
  V1<double> meooh{meooh_p, 1};
  V1<double> h{h_p, 1};
  V1<double> oh{oh_p, 1};
  V1<double> ho2{ho2_p, 1};
  V1<double> cl{cl_p, 1};
  V1<double> cl2o2{cl2o2_p, 1};
  V1<double> clo{clo_p, 1};
  V1<double> oclo{oclo_p, 1};
  V1<double> br{br_p, 1};
  V1<double> lumped_br{lumped_br_p, 1};
  V1<double> brcl{brcl_p, 1};
  V1<double> brono2{brono2_p, 1};
  V1<double> n2o{n2o_p, 1};
  V1<double> lumped_cl{lumped_cl_p, 1};
  V1<double> hocl{hocl_p, 1};
  V1<double> hbr{hbr_p, 1};
  V1<double> hobr{hobr_p, 1};
  V1<double> clono2{clono2_p, 1};
  V1<double> cfcl3{cfcl3_p, 1};
  V1<double> cf2cl2{cf2cl2_p, 1};
  V1<double> mebr{mebr_p, 1};
  V1<double> hono{hono_p, 1};
  V1<double> c2h6{c2h6_p, 1};
  V1<double> etoo{etoo_p, 1};
  V1<double> etooh{etooh_p, 1};
  V1<double> mecho{mecho_p, 1};
  V1<double> meco3{meco3_p, 1};
  V1<double> pan{pan_p, 1};
  V1<double> c3h8{c3h8_p, 1};
  V1<double> n_proo{n_proo_p, 1};
  V1<double> i_proo{i_proo_p, 1};
  V1<double> n_prooh{n_prooh_p, 1};
  V1<double> i_prooh{i_prooh_p, 1};
  V1<double> etcho{etcho_p, 1};
  V1<double> etco3{etco3_p, 1};
  V1<double> me2co{me2co_p, 1};
  V1<double> mecoch2oo{mecoch2oo_p, 1};
  V1<double> mecoch2ooh{mecoch2ooh_p, 1};
  V1<double> ppan{ppan_p, 1};
  V1<double> meono2{meono2_p, 1};
  V1<double> c5h8{c5h8_p, 1};
  V1<double> iso2{iso2_p, 1};
  V1<double> isooh{isooh_p, 1};
  V1<double> ison{ison_p, 1};
  V1<double> macr{macr_p, 1};
  V1<double> macro2{macro2_p, 1};
  V1<double> macrooh{macrooh_p, 1};
  V1<double> mpan{mpan_p, 1};
  V1<double> hacet{hacet_p, 1};
  V1<double> mgly{mgly_p, 1};
  V1<double> nald{nald_p, 1};
  V1<double> hcooh{hcooh_p, 1};
  V1<double> meco3h{meco3h_p, 1};
  V1<double> meco2h{meco2h_p, 1};
  V1<double> h2{h2_p, 1};
  V1<double> meoh{meoh_p, 1};
  V1<double> msa{msa_p, 1};
  V1<double> nh3{nh3_p, 1};
  V1<double> cs2{cs2_p, 1};
  V1<double> csul{csul_p, 1};
  V1<double> h2s{h2s_p, 1};
  V1<double> so3{so3_p, 1};
  V1<double> passive_o3{passive_o3_p, 1};
  V1<double> age_of_air{age_of_air_p, 1};
  V1<double> dms{dms_p, 1};
  V1<double> so2{so2_p, 1};
  V1<double> h2so4{h2so4_p, 1};
  V1<double> dmso{dmso_p, 1};
  V1<double> monoterpene{monoterpene_p, 1};
  V1<double> secondary_organic{secondary_organic_p, 1};
  V1<double> n_nuc_sol{n_nuc_sol_p, 1};
  V1<double> nuc_sol_su{nuc_sol_su_p, 1};
  V1<double> nuc_sol_om{nuc_sol_om_p, 1};
  V1<double> n_ait_sol{n_ait_sol_p, 1};
  V1<double> ait_sol_su{ait_sol_su_p, 1};
  V1<double> ait_sol_bc{ait_sol_bc_p, 1};
  V1<double> ait_sol_om{ait_sol_om_p, 1};
  V1<double> n_acc_sol{n_acc_sol_p, 1};
  V1<double> acc_sol_su{acc_sol_su_p, 1};
  V1<double> acc_sol_bc{acc_sol_bc_p, 1};
  V1<double> acc_sol_om{acc_sol_om_p, 1};
  V1<double> acc_sol_ss{acc_sol_ss_p, 1};
  V1<double> n_cor_sol{n_cor_sol_p, 1};
  V1<double> cor_sol_su{cor_sol_su_p, 1};
  V1<double> cor_sol_bc{cor_sol_bc_p, 1};
  V1<double> cor_sol_om{cor_sol_om_p, 1};
  V1<double> cor_sol_ss{cor_sol_ss_p, 1};
  V1<double> n_ait_ins{n_ait_ins_p, 1};
  V1<double> ait_ins_bc{ait_ins_bc_p, 1};
  V1<double> ait_ins_om{ait_ins_om_p, 1};
  V1<double> n_acc_ins{n_acc_ins_p, 1};
  V1<double> acc_ins_du{acc_ins_du_p, 1};
  V1<double> n_cor_ins{n_cor_ins_p, 1};
  V1<double> cor_ins_du{cor_ins_du_p, 1};
  V1<double> tnuc{tnuc_p, 1};
  V1<double> tnuc_nlcl{tnuc_nlcl_p, 1};
  V1<double> deep_in_col{deep_in_col_p, 1};
  V1<double> shallow_in_col{shallow_in_col_p, 1};
  V1<double> mid_in_col{mid_in_col_p, 1};
  V1<double> freeze_level{freeze_level_p, 1};
  V1<double> deep_prec{deep_prec_p, 1};
  V1<double> shallow_prec{shallow_prec_p, 1};
  V1<double> mid_prec{mid_prec_p, 1};
  V1<double> deep_term{deep_term_p, 1};
  V1<double> cape_timescale{cape_timescale_p, 1};
  V1<double> lowest_cv_base{lowest_cv_base_p, 1};
  V1<double> lowest_cv_top{lowest_cv_top_p, 1};
  V1<double> cv_base{cv_base_p, 1};
  V1<double> cv_top{cv_top_p, 1};
  V1<double> pres_cv_base{pres_cv_base_p, 1};
  V1<double> pres_cv_top{pres_cv_top_p, 1};
  V1<double> pres_lowest_cv_base{pres_lowest_cv_base_p, 1};
  V1<double> pres_lowest_cv_top{pres_lowest_cv_top_p, 1};
  V1<double> lowest_cca_2d{lowest_cca_2d_p, 1};
  V1<double> deep_cfl_limited{deep_cfl_limited_p, 1};
  V1<double> mid_cfl_limited{mid_cfl_limited_p, 1};
  V1<double> entrain_up{entrain_up_p, 1};
  V1<double> entrain_down{entrain_down_p, 1};
  V1<double> detrain_up{detrain_up_p, 1};
  V1<double> detrain_down{detrain_down_p, 1};
  V1<double> dd_dt{dd_dt_p, 1};
  V1<double> dd_dq{dd_dq_p, 1};
  V1<double> deep_dt{deep_dt_p, 1};
  V1<double> deep_dq{deep_dq_p, 1};
  V1<double> deep_massflux{deep_massflux_p, 1};
  V1<double> shallow_dt{shallow_dt_p, 1};
  V1<double> shallow_dq{shallow_dq_p, 1};
  V1<double> shallow_massflux{shallow_massflux_p, 1};
  V1<double> mid_dt{mid_dt_p, 1};
  V1<double> mid_dq{mid_dq_p, 1};
  V1<double> mid_massflux{mid_massflux_p, 1};
  V1<double> deep_tops{deep_tops_p, 1};
  V1<double> massflux_up_half{massflux_up_half_p, 1};
  V1<double> massflux_up_cmpta{massflux_up_cmpta_p, 1};
  V1<double> cca_unadjusted{cca_unadjusted_p, 1};
  V1<double> ccw_unadjusted{ccw_unadjusted_p, 1};
  V1<double> dth_conv_noshal{dth_conv_noshal_p, 1};
  V1<double> dmv_conv_noshal{dmv_conv_noshal_p, 1};
  V2<int> map_w3{map_w3_p, 1, (ndf_w3), 1};
  V2<int> map_wth{map_wth_p, 1, (ndf_wth), 1};
  V2<int> map_2d{map_2d_p, 1, (ndf_2d), 1};
  V2<int> map_tile{map_tile_p, 1, (ndf_tile), 1};
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int n = uninit_value<int>();
  [[maybe_unused]] int ii = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int n_deep = uninit_value<int>();
  [[maybe_unused]] int n_shallow = uninit_value<int>();
  [[maybe_unused]] int n_congestus = uninit_value<int>();
  [[maybe_unused]] int n_mid = uninit_value<int>();
  [[maybe_unused]] int ntra_lev = uninit_value<int>();
  [[maybe_unused]] int nml_segment_size = uninit_value<int>();
  [[maybe_unused]] int seg_size = uninit_value<int>();
  [[maybe_unused]] int n_conv_levels = uninit_value<int>();
  [[maybe_unused]] int call_number = uninit_value<int>();
  [[maybe_unused]] int ntra_fld = uninit_value<int>();
  [[maybe_unused]] int seg_num = uninit_value<int>();
  [[maybe_unused]] int num_seg = uninit_value<int>();
  [[maybe_unused]] lg l_tracer = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_calc_dxek = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_q_interact = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_scm_convss_dg = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] double timestep_conv = uninit_value<double>();
  [[maybe_unused]] double one_over_conv_calls = uninit_value<double>();
  [[maybe_unused]] double orig_value = uninit_value<double>();
  [[maybe_unused]] double decay_amount = uninit_value<double>();
  [[maybe_unused]] double conv_active = uninit_value<double>();
  [[maybe_unused]] double theta_inc_threshold = uninit_value<double>();
  [[maybe_unused]] A3<double> p_rho_levels(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> rho_wet(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> rho_dry(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> z_rho(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> z_theta(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> cca_3d(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> rho_wet_tq(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> rho_dry_theta(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> exner_rho_levels(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> r_rho_levels(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> theta_conv(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> q_conv(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> qcl_conv(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> qcf_conv(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> dtheta_conv(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> cf_liquid_conv(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> cf_frozen_conv(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> bulk_cf_conv(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> u_conv(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> v_conv(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> dq_add(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> ccw_3d(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> dthbydt(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> dqbydt(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> dqclbydt(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> dqcfbydt(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> dcflbydt(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> dcffbydt(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> dbcfbydt(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> dubydt_p(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> dvbydt_p(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_ccw(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_ccw0(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_conv_rain_3d(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_conv_snow_3d(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_cca(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_cca0(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_w2p(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_cca0_dp(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_cca0_md(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_cca0_sh(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_up_flux(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_dwn_flux(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_entrain_up(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_detrain_up(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_entrain_dwn(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_detrain_dwn(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_mf_deep(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_mf_shall(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_mf_midlev(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_up_flux_half(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_dt_deep(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_dt_shall(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_dt_midlev(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_dq_deep(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_dq_shall(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_dq_midlev(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_du_deep(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_du_shall(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_du_midlev(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_dv_deep(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_dv_shall(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_dv_midlev(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_dt_dd(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_dq_dd(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> tnuc_new(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> p_theta_levels(1, ncells, 1, 1, 0, nlayers);
  [[maybe_unused]] A3<double> p_rho_minus_one(1, ncells, 1, 1, 0, nlayers);
  [[maybe_unused]] A3<double> w(1, ncells, 1, 1, 0, nlayers);
  [[maybe_unused]] A3<double> r_theta_levels(1, ncells, 1, 1, 0, nlayers);
  [[maybe_unused]] A3<double> exner_rho_minus_one(1, ncells, 1, 1, 0, nlayers);
  [[maybe_unused]] A3<double> exner_theta_levels(1, ncells, 1, 1, 0, nlayers);
  [[maybe_unused]] A2<double> p_star(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> zhpar(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> zh(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> wstar(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> wthvs(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> zlcl_uv(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> entrain_coef(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> qsat_lcl(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> delthvu(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> flandg(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> uw0(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> vw0(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> it_lcca(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> it_cca_2d(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> it_cclwp(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> it_cclwp0(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> it_conv_rain(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> it_conv_snow(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> it_precip_dp(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> it_precip_sh(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> it_precip_md(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> it_cape_diluted(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> it_dp_cfl_limited(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> it_md_cfl_limited(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> cape_ts_used(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> it_ind_deep(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> it_ind_shall(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> it_precip_cg(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> it_wstar_up(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> it_mb1(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> it_mb2(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> tot_conv_precip_2d(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> delta_smag(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> tnuc_nlcl_um(1, ncells, 1, 1);
  [[maybe_unused]] A2<int> ntml(1, ncells, 1, 1);
  [[maybe_unused]] A2<int> ntpar(1, ncells, 1, 1);
  [[maybe_unused]] A2<int> lcbase(1, ncells, 1, 1);
  [[maybe_unused]] A2<int> it_lcbase(1, ncells, 1, 1);
  [[maybe_unused]] A2<int> it_lctop(1, ncells, 1, 1);
  [[maybe_unused]] A2<int> it_ccb(1, ncells, 1, 1);
  [[maybe_unused]] A2<int> it_cct(1, ncells, 1, 1);
  [[maybe_unused]] A2<int> it_ccb0(1, ncells, 1, 1);
  [[maybe_unused]] A2<int> it_cct0(1, ncells, 1, 1);
  [[maybe_unused]] A2<int> it_kterm_deep(1, ncells, 1, 1);
  [[maybe_unused]] A2<int> it_kterm_shall(1, ncells, 1, 1);
  [[maybe_unused]] A2<int> it_cg_term(1, ncells, 1, 1);
  [[maybe_unused]] A2<int> it_lcbase0(1, ncells, 1, 1);
  [[maybe_unused]] A2<int> freeze_lev(1, ncells, 1, 1);
  [[maybe_unused]] A2<int> ccb(1, ncells, 1, 1);
  [[maybe_unused]] A2<int> cct(1, ncells, 1, 1);
  [[maybe_unused]] A2<int> lctop(1, ncells, 1, 1);
  [[maybe_unused]] A2<lg> land_sea_mask(1, ncells, 1, 1);
  [[maybe_unused]] A2<lg> cumulus(1, ncells, 1, 1);
  [[maybe_unused]] A2<lg> l_shallow(1, ncells, 1, 1);
  [[maybe_unused]] A2<lg> l_congestus(1, ncells, 1, 1);
  [[maybe_unused]] A2<lg> it_mid_level(1, ncells, 1, 1);
  [[maybe_unused]] A2<lg> l_mid(1, ncells, 1, 1);
  // tot_tracer(ncells, 1, ntra_lev, ntra_fld): the UKCA tracers convection carries (with dust_and_clim the
  // local_dust_tracer_list: Acc_INS_N, Acc_INS_DU, Cor_INS_N, Cor_INS_DU), or a dummy (ncells,1,1,1)
  std::vector<double> tot_tracer;
  auto TT = [&](int i, int k, int n) -> double& {
    return tot_tracer[std::size_t(i - 1) + std::size_t(ncells) * (std::size_t(k - 1) + std::size_t(ntra_lev) * (n - 1))];
  };
  // the UKCA tracers convection carries: with dust_and_clim local_dust_tracer_list, else ukca_get_tracer_varlist
  // (glomap_mode ukca); each name selects its field as conv_gr_kernel_mod's select case does
  std::vector<V1<double>*> tracers;
  auto tracer_field = [&](const std::string& nm) -> V1<double>* {
    static_cast<void>(0);
    const std::pair<const std::string&, V1<double>*> tab[] = {
      {uk::um_ukca_init_mod::fldname_o3p, &o3p},
      {uk::um_ukca_init_mod::fldname_o1d, &o1d},
      {uk::um_ukca_init_mod::fldname_o3, &o3},
      {uk::um_ukca_init_mod::fldname_n, &nit},
      {uk::um_ukca_init_mod::fldname_no, &no},
      {uk::um_ukca_init_mod::fldname_no3, &no3},
      {uk::um_ukca_init_mod::fldname_lumped_n, &lumped_n},
      {uk::um_ukca_init_mod::fldname_n2o5, &n2o5},
      {uk::um_ukca_init_mod::fldname_ho2no2, &ho2no2},
      {uk::um_ukca_init_mod::fldname_hono2, &hono2},
      {uk::um_ukca_init_mod::fldname_h2o2, &h2o2},
      {uk::um_ukca_init_mod::fldname_ch4, &ch4},
      {uk::um_ukca_init_mod::fldname_co, &co},
      {uk::um_ukca_init_mod::fldname_hcho, &hcho},
      {uk::um_ukca_init_mod::fldname_meoo, &meoo},
      {uk::um_ukca_init_mod::fldname_meooh, &meooh},
      {uk::um_ukca_init_mod::fldname_h, &h},
      {uk::um_ukca_init_mod::fldname_oh, &oh},
      {uk::um_ukca_init_mod::fldname_ho2, &ho2},
      {uk::um_ukca_init_mod::fldname_cl, &cl},
      {uk::um_ukca_init_mod::fldname_cl2o2, &cl2o2},
      {uk::um_ukca_init_mod::fldname_clo, &clo},
      {uk::um_ukca_init_mod::fldname_oclo, &oclo},
      {uk::um_ukca_init_mod::fldname_br, &br},
      {uk::um_ukca_init_mod::fldname_lumped_br, &lumped_br},
      {uk::um_ukca_init_mod::fldname_brcl, &brcl},
      {uk::um_ukca_init_mod::fldname_brono2, &brono2},
      {uk::um_ukca_init_mod::fldname_n2o, &n2o},
      {uk::um_ukca_init_mod::fldname_lumped_cl, &lumped_cl},
      {uk::um_ukca_init_mod::fldname_hocl, &hocl},
      {uk::um_ukca_init_mod::fldname_hbr, &hbr},
      {uk::um_ukca_init_mod::fldname_hobr, &hobr},
      {uk::um_ukca_init_mod::fldname_clono2, &clono2},
      {uk::um_ukca_init_mod::fldname_cfcl3, &cfcl3},
      {uk::um_ukca_init_mod::fldname_cf2cl2, &cf2cl2},
      {uk::um_ukca_init_mod::fldname_mebr, &mebr},
      {uk::um_ukca_init_mod::fldname_hono, &hono},
      {uk::um_ukca_init_mod::fldname_c2h6, &c2h6},
      {uk::um_ukca_init_mod::fldname_etoo, &etoo},
      {uk::um_ukca_init_mod::fldname_etooh, &etooh},
      {uk::um_ukca_init_mod::fldname_mecho, &mecho},
      {uk::um_ukca_init_mod::fldname_meco3, &meco3},
      {uk::um_ukca_init_mod::fldname_pan, &pan},
      {uk::um_ukca_init_mod::fldname_c3h8, &c3h8},
      {uk::um_ukca_init_mod::fldname_n_proo, &n_proo},
      {uk::um_ukca_init_mod::fldname_i_proo, &i_proo},
      {uk::um_ukca_init_mod::fldname_n_prooh, &n_prooh},
      {uk::um_ukca_init_mod::fldname_i_prooh, &i_prooh},
      {uk::um_ukca_init_mod::fldname_etcho, &etcho},
      {uk::um_ukca_init_mod::fldname_etco3, &etco3},
      {uk::um_ukca_init_mod::fldname_me2co, &me2co},
      {uk::um_ukca_init_mod::fldname_mecoch2oo, &mecoch2oo},
      {uk::um_ukca_init_mod::fldname_mecoch2ooh, &mecoch2ooh},
      {uk::um_ukca_init_mod::fldname_ppan, &ppan},
      {uk::um_ukca_init_mod::fldname_meono2, &meono2},
      {uk::um_ukca_init_mod::fldname_c5h8, &c5h8},
      {uk::um_ukca_init_mod::fldname_iso2, &iso2},
      {uk::um_ukca_init_mod::fldname_isooh, &isooh},
      {uk::um_ukca_init_mod::fldname_ison, &ison},
      {uk::um_ukca_init_mod::fldname_macr, &macr},
      {uk::um_ukca_init_mod::fldname_macro2, &macro2},
      {uk::um_ukca_init_mod::fldname_macrooh, &macrooh},
      {uk::um_ukca_init_mod::fldname_mpan, &mpan},
      {uk::um_ukca_init_mod::fldname_hacet, &hacet},
      {uk::um_ukca_init_mod::fldname_mgly, &mgly},
      {uk::um_ukca_init_mod::fldname_nald, &nald},
      {uk::um_ukca_init_mod::fldname_hcooh, &hcooh},
      {uk::um_ukca_init_mod::fldname_meco3h, &meco3h},
      {uk::um_ukca_init_mod::fldname_meco2h, &meco2h},
      {uk::um_ukca_init_mod::fldname_h2, &h2},
      {uk::um_ukca_init_mod::fldname_meoh, &meoh},
      {uk::um_ukca_init_mod::fldname_msa, &msa},
      {uk::um_ukca_init_mod::fldname_nh3, &nh3},
      {uk::um_ukca_init_mod::fldname_cs2, &cs2},
      {uk::um_ukca_init_mod::fldname_csul, &csul},
      {uk::um_ukca_init_mod::fldname_h2s, &h2s},
      {uk::um_ukca_init_mod::fldname_so3, &so3},
      {uk::um_ukca_init_mod::fldname_passive_o3, &passive_o3},
      {uk::um_ukca_init_mod::fldname_age_of_air, &age_of_air},
      {uk::um_ukca_init_mod::fldname_dms, &dms},
      {uk::um_ukca_init_mod::fldname_so2, &so2},
      {uk::um_ukca_init_mod::fldname_h2so4, &h2so4},
      {uk::um_ukca_init_mod::fldname_dmso, &dmso},
      {uk::um_ukca_init_mod::fldname_monoterpene, &monoterpene},
      {uk::um_ukca_init_mod::fldname_secondary_organic, &secondary_organic},
      {uk::um_ukca_init_mod::fldname_n_nuc_sol, &n_nuc_sol},
      {uk::um_ukca_init_mod::fldname_nuc_sol_su, &nuc_sol_su},
      {uk::um_ukca_init_mod::fldname_nuc_sol_om, &nuc_sol_om},
      {uk::um_ukca_init_mod::fldname_n_ait_sol, &n_ait_sol},
      {uk::um_ukca_init_mod::fldname_ait_sol_su, &ait_sol_su},
      {uk::um_ukca_init_mod::fldname_ait_sol_bc, &ait_sol_bc},
      {uk::um_ukca_init_mod::fldname_ait_sol_om, &ait_sol_om},
      {uk::um_ukca_init_mod::fldname_n_acc_sol, &n_acc_sol},
      {uk::um_ukca_init_mod::fldname_acc_sol_su, &acc_sol_su},
      {uk::um_ukca_init_mod::fldname_acc_sol_bc, &acc_sol_bc},
      {uk::um_ukca_init_mod::fldname_acc_sol_om, &acc_sol_om},
      {uk::um_ukca_init_mod::fldname_acc_sol_ss, &acc_sol_ss},
      {uk::um_ukca_init_mod::fldname_n_cor_sol, &n_cor_sol},
      {uk::um_ukca_init_mod::fldname_cor_sol_su, &cor_sol_su},
      {uk::um_ukca_init_mod::fldname_cor_sol_bc, &cor_sol_bc},
      {uk::um_ukca_init_mod::fldname_cor_sol_om, &cor_sol_om},
      {uk::um_ukca_init_mod::fldname_cor_sol_ss, &cor_sol_ss},
      {uk::um_ukca_init_mod::fldname_n_ait_ins, &n_ait_ins},
      {uk::um_ukca_init_mod::fldname_ait_ins_bc, &ait_ins_bc},
      {uk::um_ukca_init_mod::fldname_ait_ins_om, &ait_ins_om},
      {uk::um_ukca_init_mod::fldname_n_acc_ins, &n_acc_ins},
      {uk::um_ukca_init_mod::fldname_acc_ins_du, &acc_ins_du},
      {uk::um_ukca_init_mod::fldname_n_cor_ins, &n_cor_ins},
      {uk::um_ukca_init_mod::fldname_cor_ins_du, &cor_ins_du}};
    for (const auto& e : tab) {
      std::string k = e.first;
      while (!k.empty() && k.back() == ' ') k.pop_back();
      if (k == nm) return e.second;
    }
    // acc_sol_du, cor_sol_du: no prognostic field; ch2o (H2O, from the chemistry: not transported): copied in as zero, not copied out
    for (const std::string& z : {uk::um_ukca_init_mod::fldname_acc_sol_du, uk::um_ukca_init_mod::fldname_cor_sol_du, uk::um_ukca_init_mod::fldname_ch2o}) {
      std::string k = z;
      while (!k.empty() && k.back() == ' ') k.pop_back();
      if (k == nm) return nullptr;
    }
    throw std::runtime_error("conv_gr: Missing required UKCA tracer field: " + nm);
  };
  [[maybe_unused]] int ukca_errcode = uninit_value<int>();
  [[maybe_unused]] A3<double> it_mf_congest(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_dt_congest(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_dq_congest(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_du_congest(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_dv_congest(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_du_dd(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_dv_dd(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_area_ud(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_area_dd(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_uw_dp(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_vw_dp(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_uw_shall(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_vw_shall(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_uw_mid(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_vw_mid(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_wqt_flux(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_wthetal_flux(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_wthetav_flux(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> it_wql_flux(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> conv_prog_flx(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A2<double> fqw(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> ftl(1, ncells, 1, 1);
  [[maybe_unused]] A3<double> conv_prog_precip_conv(1, ncells, 1, 1, 1, nlayers);
  [[maybe_unused]] A2<double> zlcl(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> t1_sd(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> q1_sd(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> w_max(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> deep_flag(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> past_conv_ht(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> ql_ad(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> ind_cape_reduced(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> it_wstar_dn(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> g_ccp(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> h_ccp(1, ncells, 1, 1);
  [[maybe_unused]] A2<double> ccp_strength(1, ncells, 1, 1);
  [[maybe_unused]] A2<int> conv_type(1, ncells, 1, 1);
  [[maybe_unused]] A3<double> q_wtrac(1, ncells, 1, nlayers, 1, n_wtrac);
  [[maybe_unused]] A3<double> qcl_wtrac(1, ncells, 1, nlayers, 1, n_wtrac);
  [[maybe_unused]] A3<double> qcf_wtrac(1, ncells, 1, nlayers, 1, n_wtrac);
  [[maybe_unused]] A3<double> dqbydt_wtrac(1, ncells, 1, nlayers, 1, n_wtrac);
  [[maybe_unused]] A3<double> dqclbydt_wtrac(1, ncells, 1, nlayers, 1, n_wtrac);
  [[maybe_unused]] A3<double> dqcfbydt_wtrac(1, ncells, 1, nlayers, 1, n_wtrac);
  [[maybe_unused]] A2<double> rain_wtrac(1, ncells, 1, n_wtrac);
  [[maybe_unused]] A2<double> snow_wtrac(1, ncells, 1, n_wtrac);
  if ((outer == outer_iterations)) {
    if ((glomap_mode == glomap_mode_dust_and_clim)) {
      l_tracer = true;  // the tracer list is local_dust_tracer_list
      tracers = {&n_acc_ins, &acc_ins_du, &n_cor_ins, &cor_ins_du};
    } else if (glomap_mode == glomap_mode_ukca) {
      std::vector<std::string> names;
      ukca_errcode = uk::ukca_tracer_names(names) ? 0 : 1;
      l_tracer = ((ukca_errcode == 0));
      for (const auto& nm : names) tracers.push_back(tracer_field(nm));
    } else {
      ukca_errcode = 1;  // no UKCA configuration set up (ukca_get_tracer_varlist's errcode /= 0)
      l_tracer = ((ukca_errcode == 0));
    }
  } else {
    l_tracer = false;
  }
  if (((outer == outer_iterations) && l_tracer)) {
    ntra_fld = int(tracers.size());  // size(ukca_tracer_names)
    ntra_lev = nlayers;
  } else {
    ntra_fld = 1;
    ntra_lev = 1;
  }
  tot_tracer.assign(std::size_t(ncells) * ntra_lev * ntra_fld, 0.0);
  { const int _e1 = ncells;
  for (i = 1; i <= _e1; ++i) {
    flandg(i, 1) = 0.0;
    { const int _e2 = n_land_tile;
    for (n = 1; n <= _e2; ++n) {
      flandg(i, 1) = (flandg(i, 1) + static_cast<double>(tile_fraction(((map_tile(1, i) + n) - 1))));
    } }
  } }
  { const int _e3 = ncells;
  for (i = 1; i <= _e3; ++i) {
    if ((flandg(i, 1) > 0.0)) {
      land_sea_mask(i, 1) = true;
    } else {
      land_sea_mask(i, 1) = false;
    }
  } }
  { const int _e4 = nlayers;
  for (k = 0; k <= _e4; ++k) {
    { const int _e5 = ncells;
    for (i = 1; i <= _e5; ++i) {
      p_theta_levels(i, 1, k) = (p_zero * frpow((exner_in_wth((map_wth(1, i) + k))), ((1.0 / kappa))));
      exner_theta_levels(i, 1, k) = exner_in_wth((map_wth(1, i) + k));
      r_theta_levels(i, 1, k) = (height_wth((map_wth(1, i) + k)) + planet_radius);
      w(i, 1, k) = w_in_wth((map_wth(1, i) + k));
    } }
  } }
  { const int _e6 = nlayers;
  for (k = 1; k <= _e6; ++k) {
    { const int _e7 = ncells;
    for (i = 1; i <= _e7; ++i) {
      rho_wet_tq(i, 1, k) = wetrho_in_wth((map_wth(1, i) + k));
      rho_wet(i, 1, k) = wetrho_in_w3(((map_w3(1, i) + k) - 1));
      rho_dry_theta(i, 1, k) = rho_in_wth((map_wth(1, i) + k));
      rho_dry(i, 1, k) = rho_in_w3(((map_w3(1, i) + k) - 1));
      p_rho_levels(i, 1, k) = (p_zero * frpow((exner_in_w3(((map_w3(1, i) + k) - 1))), ((1.0 / kappa))));
      exner_rho_levels(i, 1, k) = exner_in_w3(((map_w3(1, i) + k) - 1));
      r_rho_levels(i, 1, k) = (height_w3(((map_w3(1, i) + k) - 1)) + planet_radius);
    } }
  } }
  if (smagorinsky) {
    for (i = 1; i <= ncells; ++i) {
      delta_smag(i, 1) = delta(map_wth(1, i));
    }
  }
  { const int _e8 = ncells;
  for (i = 1; i <= _e8; ++i) {
    p_star(i, 1) = p_theta_levels(i, 1, 0);
    p_rho_minus_one(i, 1, 0) = p_theta_levels(i, 1, 0);
    { const int _e9 = (nlayers - 1);
    for (k = 1; k <= _e9; ++k) {
      p_rho_minus_one(i, 1, k) = p_rho_levels(i, 1, (k + 1));
    } }
    p_rho_minus_one(i, 1, nlayers) = 0.0;
    exner_rho_minus_one(i, 1, 0) = exner_theta_levels(i, 1, 0);
    { const int _e10 = (nlayers - 1);
    for (k = 1; k <= _e10; ++k) {
      exner_rho_minus_one(i, 1, k) = exner_rho_levels(i, 1, (k + 1));
    } }
    exner_rho_minus_one(i, 1, nlayers) = 0.0;
    { const int _e11 = nlayers;
    for (k = 1; k <= _e11; ++k) {
      z_rho(i, 1, k) = (r_rho_levels(i, 1, k) - r_theta_levels(i, 1, 0));
      z_theta(i, 1, k) = (r_theta_levels(i, 1, k) - r_theta_levels(i, 1, 0));
    } }
  } }
  { const int _e12 = ncells;
  for (i = 1; i <= _e12; ++i) {
    cumulus(i, 1) = ((cumulus_2d(map_2d(1, i)) == 1));
    ntml(i, 1) = ntml_2d(map_2d(1, i));
    zh(i, 1) = zh_2d(map_2d(1, i));
    l_shallow(i, 1) = ((shallow_flag(map_2d(1, i)) == 1));
    uw0(i, 1) = uw0_flux(map_2d(1, i));
    vw0(i, 1) = vw0_flux(map_2d(1, i));
    zlcl_uv(i, 1) = lcl_height(map_2d(1, i));
    zhpar(i, 1) = parcel_top(map_2d(1, i));
    ntpar(i, 1) = level_parcel_top(map_2d(1, i));
    wstar(i, 1) = wstar_2d(map_2d(1, i));
    wthvs(i, 1) = thv_flux(map_2d(1, i));
    delthvu(i, 1) = parcel_buoyancy(map_2d(1, i));
    qsat_lcl(i, 1) = qsat_at_lcl(map_2d(1, i));
  } }
  l_calc_dxek = ((i_cld_vn == i_cld_pc2));
  l_q_interact = l_calc_dxek;
  for (int _i14 = 1; _i14 <= 1; ++_i14)
    for (int _i13 = 1; _i13 <= ncells; ++_i13)
      l_congestus(_i13, _i14) = false;
  for (int _i16 = 1; _i16 <= 1; ++_i16)
    for (int _i15 = 1; _i15 <= ncells; ++_i15)
      entrain_coef(_i15, _i16) = (-99.0);
  n_conv_levels = nlayers;
  if (l_mom) {
    if ((n_conv_levels > (nlayers - 1))) {
      n_conv_levels = (nlayers - 1);
    }
  }
  timestep_conv = (timestep / static_cast<double>(n_conv_calls));
  one_over_conv_calls = (1.0 / static_cast<double>(n_conv_calls));
  { const int _e17 = ncells;
  for (i = 1; i <= _e17; ++i) {
    l_mid(i, 1) = true;
  } }
  { const int _e18 = nlayers;
  for (k = 1; k <= _e18; ++k) {
    { const int _e19 = ncells;
    for (i = 1; i <= _e19; ++i) {
      theta_conv(i, 1, k) = theta_latest((map_wth(1, i) + k));
      q_conv(i, 1, k) = m_v((map_wth(1, i) + k));
      qcl_conv(i, 1, k) = m_cl((map_wth(1, i) + k));
      qcf_conv(i, 1, k) = m_cf((map_wth(1, i) + k));
      cf_liquid_conv(i, 1, k) = cf_liq((map_wth(1, i) + k));
      cf_frozen_conv(i, 1, k) = cf_ice((map_wth(1, i) + k));
      bulk_cf_conv(i, 1, k) = cf_bulk((map_wth(1, i) + k));
      dtheta_conv(i, 1, k) = 0.0;
      cca_3d(i, 1, k) = 0.0;
      ccw_3d(i, 1, k) = 0.0;
    } }
  } }
  if (l_conv_prog_precip) {
    { const int _e20 = nlayers;
    for (k = 1; k <= _e20; ++k) {
      { const int _e21 = ncells;
      for (i = 1; i <= _e21; ++i) {
        conv_prog_precip_conv(i, 1, k) = conv_prog_precip((map_wth(1, i) + k));
      } }
    } }
  }
  { const int _e22 = ncells;
  for (i = 1; i <= _e22; ++i) {
    ccb(i, 1) = 0;
    cct(i, 1) = 0;
    lctop(i, 1) = 0;
    lcbase(i, 1) = 0;
    w_max(i, 1) = 0.0;
  } }
  l_wtrac_conv = false;
  { const int _e23 = n_wtrac;
  for (k = 1; k <= _e23; ++k) {
    { const int _e24 = nlayers;
    for (j = 1; j <= _e24; ++j) {
      { const int _e25 = ncells;
      for (i = 1; i <= _e25; ++i) {
        q_wtrac(i, j, k) = 0.0;
        qcl_wtrac(i, j, k) = 0.0;
        qcf_wtrac(i, j, k) = 0.0;
        dqbydt_wtrac(i, j, k) = 0.0;
        dqclbydt_wtrac(i, j, k) = 0.0;
        dqcfbydt_wtrac(i, j, k) = 0.0;
      } }
    } }
  } }
  { const int _e26 = n_wtrac;
  for (j = 1; j <= _e26; ++j) {
    { const int _e27 = ncells;
    for (i = 1; i <= _e27; ++i) {
      rain_wtrac(i, j) = 0.0;
      snow_wtrac(i, j) = 0.0;
    } }
  } }
  if (l_safe_conv) {
    { const int _e28 = nlayers;
    for (k = 1; k <= _e28; ++k) {
      { const int _e29 = ncells;
      for (i = 1; i <= _e29; ++i) {
        if ((q_conv(i, 1, k) < qmin_conv)) {
          dq_add(i, 1, k) = (qmin_conv - q_conv(i, 1, k));
          q_conv(i, 1, k) = qmin_conv;
        } else {
          dq_add(i, 1, k) = 0.0;
        }
      } }
    } }
  }
  if (l_mom) {
    { const int _e30 = nlayers;
    for (k = 1; k <= _e30; ++k) {
      { const int _e31 = ncells;
      for (i = 1; i <= _e31; ++i) {
        u_conv(i, 1, k) = u_in_w3_latest(((map_w3(1, i) + k) - 1));
        v_conv(i, 1, k) = v_in_w3_latest(((map_w3(1, i) + k) - 1));
      } }
    } }
  }
  if (((outer == outer_iterations) && l_tracer)) {
    // tot_tracer(i,1,:,n) = real(<tracer n>(map_wth(1,i)+1 : map_wth(1,i)+ntra_lev), r_um)
    for (n = 1; n <= ntra_fld; ++n) {
      if (!tracers[std::size_t(n - 1)]) {  // always zero
        for (i = 1; i <= ncells; ++i)
          for (int k = 1; k <= ntra_lev; ++k) TT(i, k, n) = 0.0;
        continue;
      }
      V1<double>& f = *tracers[std::size_t(n - 1)];
      for (i = 1; i <= ncells; ++i)
        for (int k = 1; k <= ntra_lev; ++k) TT(i, k, n) = f(map_wth(1, i) + k);
    }
  }
  l_scm_convss_dg = false;
  { const int _e32 = n_conv_calls;
  for (call_number = 1; call_number <= _e32; ++call_number) {
    { const int _e33 = n_cca_lev;
    for (k = 1; k <= _e33; ++k) {
      { const int _e34 = ncells;
      for (i = 1; i <= _e34; ++i) {
        it_cca(i, 1, k) = 0.0;
        it_cca0(i, 1, k) = 0.0;
        it_cca0_dp(i, 1, k) = 0.0;
        it_cca0_sh(i, 1, k) = 0.0;
        it_cca0_md(i, 1, k) = 0.0;
      } }
    } }
    { const int _e35 = nlayers;
    for (k = 1; k <= _e35; ++k) {
      { const int _e36 = ncells;
      for (i = 1; i <= _e36; ++i) {
        it_ccw(i, 1, k) = 0.0;
        it_ccw0(i, 1, k) = 0.0;
        it_conv_rain_3d(i, 1, k) = 0.0;
        it_conv_snow_3d(i, 1, k) = 0.0;
        it_w2p(i, 1, k) = 0.0;
        it_up_flux(i, 1, k) = 0.0;
      } }
    } }
    { const int _e37 = ncells;
    for (i = 1; i <= _e37; ++i) {
      it_lcca(i, 1) = 0.0;
      it_lcbase(i, 1) = 0;
      it_lctop(i, 1) = 0;
      it_ccb(i, 1) = 0;
      it_cct(i, 1) = 0;
      it_cca_2d(i, 1) = 0.0;
      it_cclwp(i, 1) = 0.0;
      it_ccb0(i, 1) = 0;
      it_cct0(i, 1) = 0;
      it_cclwp0(i, 1) = 0.0;
      it_conv_rain(i, 1) = 0.0;
      it_conv_snow(i, 1) = 0.0;
      it_precip_dp(i, 1) = 0.0;
      it_precip_sh(i, 1) = 0.0;
      it_precip_md(i, 1) = 0.0;
      it_cape_diluted(i, 1) = 0.0;
      it_kterm_deep(i, 1) = 0;
      it_kterm_shall(i, 1) = 0;
      it_mid_level(i, 1) = false;
      it_dp_cfl_limited(i, 1) = 0.0;
      it_md_cfl_limited(i, 1) = 0.0;
      it_precip_cg(i, 1) = 0.0;
      it_wstar_up(i, 1) = 0.0;
      it_mb1(i, 1) = 0.0;
      it_mb2(i, 1) = 0.0;
      it_cg_term(i, 1) = 0;
    } }
    if (prog_tnuc) {
      // tnuc from LFRic onto tnuc_new, and tnuc_nlcl (from bl_exp) onto tnuc_nlcl_um, for glue_conv_6a
      for (int k = 1; k <= nlayers; ++k)
        for (int i = 1; i <= ncells; ++i) tnuc_new(i, 1, k) = tnuc((map_wth(1, i) + k));
      for (int i = 1; i <= ncells; ++i) tnuc_nlcl_um(i, 1) = tnuc_nlcl(map_2d(1, i));
    }
    nml_segment_size = std::min<int>(conv_gr_segment_size, ncells);
    num_seg = static_cast<int>(std::ceil((static_cast<double>(ncells) / static_cast<double>(nml_segment_size))));
    // The segments run in parallel, as the Fortran's OpenMP (transmute conv_gr_kernel_mod.py, schedule dynamic):
    // each writes only its own columns, and the convection scheme keeps no state between calls.
    Kokkos::parallel_for("conv_gr_segments",
                         Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace, Kokkos::Schedule<Kokkos::Dynamic>>(1, num_seg + 1),
                         [&](const int i) {
      int ii, seg_size, seg_num, n_deep, n_shallow, n_congestus, n_mid, j;
      ii = ((((i - 1)) * nml_segment_size) + 1);
      seg_size = ((std::min<int>(ncells, ((ii + nml_segment_size) - 1)) - ii) + 1);
      seg_num = map_wth(1, ii);
      n_deep = 0;
      if ((iconv_deep > 0)) {
        throw std::runtime_error("conv_gr_code: lines 2109-2113 not ported (not run in the BOMEX reference)");
      }
      n_shallow = 0;
      if ((iconv_shallow > 0)) {
        { const int _e39 = ((ii + seg_size) - 1);
        for (j = ii; j <= _e39; ++j) {
          if ((cumulus(j, 1) && l_shallow(j, 1))) {
            n_shallow = (n_shallow + 1);
          }
        } }
      }
      n_congestus = 0;
      { const int _e40 = ((ii + seg_size) - 1);
      for (j = ii; j <= _e40; ++j) {
        if (cumulus(j, 1)) {
          n_congestus = (n_congestus + 1);
        }
      } }
      n_mid = 0;
      { const int _e41 = ((ii + seg_size) - 1);
      for (j = ii; j <= _e41; ++j) {
        if (l_mid(j, 1)) {
          n_mid = (n_mid + 1);
        }
      } }
      glue_conv_6a(ncells, seg_size, n_conv_levels, n_wtrac, bl_levels, call_number, seg_num, &theta_conv(ii, 1, 1), &q_conv(ii, 1, 1), &qcl_conv(ii, 1, 1), &qcf_conv(ii, 1, 1), &q_wtrac(ii, 1, 1), &qcl_wtrac(ii, 1, 1), &qcf_wtrac(ii, 1, 1), &cf_liquid_conv(ii, 1, 1), &cf_frozen_conv(ii, 1, 1), &bulk_cf_conv(ii, 1, 1), &p_star(ii, 1), &land_sea_mask(ii, 1), &u_conv(ii, 1, 1), &v_conv(ii, 1, 1), &w(ii, 1, 1), &TT(ii, 1, 1), &dthbydt(ii, 1, 1), &dqbydt(ii, 1, 1), &dqclbydt(ii, 1, 1), &dqcfbydt(ii, 1, 1), &dcflbydt(ii, 1, 1), &dcffbydt(ii, 1, 1), &dbcfbydt(ii, 1, 1), &dubydt_p(ii, 1, 1), &dvbydt_p(ii, 1, 1), &dqbydt_wtrac(ii, 1, 1), &dqclbydt_wtrac(ii, 1, 1), &dqcfbydt_wtrac(ii, 1, 1), &it_conv_rain(ii, 1), &it_conv_snow(ii, 1), &it_conv_rain_3d(ii, 1, 1), &it_conv_snow_3d(ii, 1, 1), &rain_wtrac(ii, 1), &snow_wtrac(ii, 1), &it_cca0_dp(ii, 1, 1), &it_cca0_md(ii, 1, 1), &it_cca0_sh(ii, 1, 1), &it_cca0(ii, 1, 1), &it_ccb0(ii, 1), &it_cct0(ii, 1), &it_cclwp0(ii, 1), &it_ccw0(ii, 1, 1), &it_lcbase0(ii, 1), &it_lctop(ii, 1), &it_lcca(ii, 1), &it_cca(ii, 1, 1), &it_ccb(ii, 1), &it_cct(ii, 1), &it_cclwp(ii, 1), &it_ccw(ii, 1, 1), &it_lcbase(ii, 1), &it_cca_2d(ii, 1), &freeze_lev(ii, 1), &it_dp_cfl_limited(ii, 1), &it_md_cfl_limited(ii, 1), &it_mid_level(ii, 1), &it_kterm_deep(ii, 1), &it_kterm_shall(ii, 1), &it_precip_dp(ii, 1), &it_precip_sh(ii, 1), &it_precip_md(ii, 1), &it_precip_cg(ii, 1), &it_wstar_dn(ii, 1), &it_wstar_up(ii, 1), &it_mb1(ii, 1), &it_mb2(ii, 1), &it_cg_term(ii, 1), &uw0(ii, 1), &vw0(ii, 1), &w_max(ii, 1), &zlcl(ii, 1), &zlcl_uv(ii, 1), &tnuc_new(ii, 1, 1), &tnuc_nlcl_um(ii, 1), &zhpar(ii, 1), &entrain_coef(ii, 1), &conv_prog_precip_conv(ii, 1, 1), &conv_prog_flx(ii, 1, 1), &deep_flag(ii, 1), &past_conv_ht(ii, 1), &it_cape_diluted(ii, 1), n_deep, n_congestus, n_shallow, n_mid, &r_rho_levels(ii, 1, 1), &r_theta_levels(ii, 1, 0), &rho_wet(ii, 1, 1), &rho_wet_tq(ii, 1, 1), &rho_dry(ii, 1, 1), &rho_dry_theta(ii, 1, 1), &delta_smag(ii, 1), &exner_rho_levels(ii, 1, 1), &exner_rho_minus_one(ii, 1, 0), &exner_theta_levels(ii, 1, 0), &p_rho_minus_one(ii, 1, 0), &p_theta_levels(ii, 1, 0), &z_theta(ii, 1, 1), &z_rho(ii, 1, 1), timestep_conv, &t1_sd(ii, 1), &q1_sd(ii, 1), &ntml(ii, 1), &ntpar(ii, 1), &conv_type(ii, 1), &l_shallow(ii, 1), &l_congestus(ii, 1), &l_mid(ii, 1), &cumulus(ii, 1), &wstar(ii, 1), &wthvs(ii, 1), &delthvu(ii, 1), &ql_ad(ii, 1), &qsat_lcl(ii, 1), &ftl(ii, 1), &fqw(ii, 1), l_tracer, ntra_fld, ntra_lev, n_cca_lev, l_calc_dxek, l_q_interact, &it_up_flux_half(ii, 1, 1), &it_up_flux(ii, 1, 1), &it_dwn_flux(ii, 1, 1), &it_entrain_up(ii, 1, 1), &it_detrain_up(ii, 1, 1), &it_entrain_dwn(ii, 1, 1), &it_detrain_dwn(ii, 1, 1), &it_uw_dp(ii, 1, 1), &it_vw_dp(ii, 1, 1), &it_uw_shall(ii, 1, 1), &it_vw_shall(ii, 1, 1), &it_uw_mid(ii, 1, 1), &it_vw_mid(ii, 1, 1), &it_wqt_flux(ii, 1, 1), &it_wthetal_flux(ii, 1, 1), &it_wthetav_flux(ii, 1, 1), &it_wql_flux(ii, 1, 1), &it_mf_deep(ii, 1, 1), &it_mf_congest(ii, 1, 1), &it_mf_shall(ii, 1, 1), &it_mf_midlev(ii, 1, 1), &it_dt_deep(ii, 1, 1), &it_dt_congest(ii, 1, 1), &it_dt_shall(ii, 1, 1), &it_dt_midlev(ii, 1, 1), &it_dq_deep(ii, 1, 1), &it_dq_congest(ii, 1, 1), &it_dq_shall(ii, 1, 1), &it_dq_midlev(ii, 1, 1), &it_du_deep(ii, 1, 1), &it_du_congest(ii, 1, 1), &it_du_shall(ii, 1, 1), &it_du_midlev(ii, 1, 1), &it_dv_deep(ii, 1, 1), &it_dv_congest(ii, 1, 1), &it_dv_shall(ii, 1, 1), &it_dv_midlev(ii, 1, 1), &ind_cape_reduced(ii, 1), &cape_ts_used(ii, 1), &it_ind_deep(ii, 1), &it_ind_shall(ii, 1), &it_w2p(ii, 1, 1), &it_dt_dd(ii, 1, 1), &it_dq_dd(ii, 1, 1), &it_du_dd(ii, 1, 1), &it_dv_dd(ii, 1, 1), &it_area_ud(ii, 1, 1), &it_area_dd(ii, 1, 1), nullptr, l_scm_convss_dg, &g_ccp(ii, 1), &h_ccp(ii, 1), &ccp_strength(ii, 1));
    });
    { const int _e42 = ncells;
    for (i = 1; i <= _e42; ++i) {
      l_mid(i, 1) = (it_mid_level(i, 1) || cumulus(i, 1));
    } }
    { const int _e43 = ncells;
    for (i = 1; i <= _e43; ++i) {
      cct(i, 1) = std::max<int>(cct(i, 1), it_cct(i, 1));
      if (((ccb(i, 1) > 0) && (it_ccb(i, 1) > 0))) {
        ccb(i, 1) = std::min<int>(ccb(i, 1), it_ccb(i, 1));
      } else {
        ccb(i, 1) = std::max<int>(ccb(i, 1), it_ccb(i, 1));
      }
    } }
    { const int _e44 = ncells;
    for (i = 1; i <= _e44; ++i) {
      lctop(i, 1) = std::max<int>(lctop(i, 1), it_lctop(i, 1));
      if (((lcbase(i, 1) > 0) && (it_lcbase(i, 1) > 0))) {
        lcbase(i, 1) = std::min<int>(lcbase(i, 1), it_lcbase(i, 1));
      } else {
        lcbase(i, 1) = std::max<int>(lcbase(i, 1), it_lcbase(i, 1));
      }
    } }
    { const int _e45 = nlayers;
    for (k = 1; k <= _e45; ++k) {
      { const int _e46 = ncells;
      for (i = 1; i <= _e46; ++i) {
        ccw_3d(i, 1, k) = (ccw_3d(i, 1, k) + (one_over_conv_calls * it_ccw0(i, 1, k)));
        cca_3d(i, 1, k) = (cca_3d(i, 1, k) + (one_over_conv_calls * it_cca0(i, 1, k)));
        cca_3d(i, 1, k) = fmin2(cca_3d(i, 1, k), 1.0);
      } }
    } }
    { const int _e47 = ncells;
    for (i = 1; i <= _e47; ++i) {
      conv_rain(map_2d(1, i)) = (conv_rain(map_2d(1, i)) + (it_conv_rain(i, 1) * one_over_conv_calls));
      conv_snow(map_2d(1, i)) = (conv_snow(map_2d(1, i)) + (it_conv_snow(i, 1) * one_over_conv_calls));
      cca_2d(map_2d(1, i)) = (cca_2d(map_2d(1, i)) + (it_cca_2d(i, 1) * one_over_conv_calls));
      cape_diluted(map_2d(1, i)) = (cape_diluted(map_2d(1, i)) + (it_cape_diluted(i, 1) * one_over_conv_calls));
    } }
    if ((outer == outer_iterations)) {
      if ((!(lowest_cca_2d_p == nullptr))) {
        for (i = 1; i <= ncells; ++i) {
          lowest_cca_2d(map_2d(1, i)) = (lowest_cca_2d(map_2d(1, i)) + (it_lcca(i, 1) * one_over_conv_calls));
        }
      }
      if ((!(deep_in_col_p == nullptr))) {
        for (i = 1; i <= ncells; ++i) {
          deep_in_col(map_2d(1, i)) = (deep_in_col(map_2d(1, i)) + (it_ind_deep(i, 1) * one_over_conv_calls));
        }
      }
      if ((!(shallow_in_col_p == nullptr))) {
        for (i = 1; i <= ncells; ++i) {
          shallow_in_col(map_2d(1, i)) = (shallow_in_col(map_2d(1, i)) + (it_ind_shall(i, 1) * one_over_conv_calls));
        }
      }
      if ((!(mid_in_col_p == nullptr))) {
        for (i = 1; i <= ncells; ++i) {
          if (it_mid_level(i, 1)) {
            mid_in_col(map_2d(1, i)) = (mid_in_col(map_2d(1, i)) + one_over_conv_calls);
          }
        }
      }
      if ((!(freeze_level_p == nullptr))) {
        for (i = 1; i <= ncells; ++i) {
          freeze_level(map_2d(1, i)) = (freeze_level(map_2d(1, i)) + (static_cast<double>(freeze_lev(i, 1)) * one_over_conv_calls));
        }
      }
      if ((!(deep_prec_p == nullptr))) {
        for (i = 1; i <= ncells; ++i) {
          deep_prec(map_2d(1, i)) = (deep_prec(map_2d(1, i)) + (it_precip_dp(i, 1) * one_over_conv_calls));
        }
      }
      if ((!(shallow_prec_p == nullptr))) {
        for (i = 1; i <= ncells; ++i) {
          shallow_prec(map_2d(1, i)) = (shallow_prec(map_2d(1, i)) + (it_precip_sh(i, 1) * one_over_conv_calls));
        }
      }
      if ((!(mid_prec_p == nullptr))) {
        for (i = 1; i <= ncells; ++i) {
          mid_prec(map_2d(1, i)) = (mid_prec(map_2d(1, i)) + (it_precip_md(i, 1) * one_over_conv_calls));
        }
      }
      if ((!(deep_term_p == nullptr))) {
        for (i = 1; i <= ncells; ++i) {
          deep_term(map_2d(1, i)) = (deep_term(map_2d(1, i)) + (static_cast<double>(it_kterm_deep(i, 1)) * one_over_conv_calls));
        }
      }
      if ((!(cape_timescale_p == nullptr))) {
        for (i = 1; i <= ncells; ++i) {
          cape_timescale(map_2d(1, i)) = (cape_timescale(map_2d(1, i)) + (cape_ts_used(i, 1) * one_over_conv_calls));
        }
      }
      if ((!(deep_cfl_limited_p == nullptr))) {
        for (i = 1; i <= ncells; ++i) {
          deep_cfl_limited(map_2d(1, i)) = (deep_cfl_limited(map_2d(1, i)) + (it_dp_cfl_limited(i, 1) * one_over_conv_calls));
        }
      }
      if ((!(mid_cfl_limited_p == nullptr))) {
        for (i = 1; i <= ncells; ++i) {
          mid_cfl_limited(map_2d(1, i)) = (mid_cfl_limited(map_2d(1, i)) + (it_md_cfl_limited(i, 1) * one_over_conv_calls));
        }
      }
      if ((!(deep_tops_p == nullptr))) {
        for (i = 1; i <= ncells; ++i) {
          if ((it_ind_deep(i, 1) == 1.0)) {
            k = it_kterm_deep(i, 1);
            if ((k > 0)) {  // in case still get a zero value
              deep_tops((map_wth(1, i) + k)) = (deep_tops((map_wth(1, i) + k)) + one_over_conv_calls);
            }
          }
        }
      }
    }
    { const int _e48 = n_conv_levels;
    for (k = 1; k <= _e48; ++k) {
      { const int _e49 = ncells;
      for (i = 1; i <= _e49; ++i) {
        theta_conv(i, 1, k) = (theta_conv(i, 1, k) + (dthbydt(i, 1, k) * timestep_conv));
        q_conv(i, 1, k) = (q_conv(i, 1, k) + (dqbydt(i, 1, k) * timestep_conv));
        qcl_conv(i, 1, k) = (qcl_conv(i, 1, k) + ((dqclbydt(i, 1, k) * timestep_conv)));
        qcf_conv(i, 1, k) = (qcf_conv(i, 1, k) + ((dqcfbydt(i, 1, k) * timestep_conv)));
        cf_liquid_conv(i, 1, k) = (cf_liquid_conv(i, 1, k) + ((dcflbydt(i, 1, k) * timestep_conv)));
        cf_frozen_conv(i, 1, k) = (cf_frozen_conv(i, 1, k) + ((dcffbydt(i, 1, k) * timestep_conv)));
        bulk_cf_conv(i, 1, k) = (bulk_cf_conv(i, 1, k) + ((dbcfbydt(i, 1, k) * timestep_conv)));
        dtheta_conv(i, 1, k) = (dtheta_conv(i, 1, k) + (dthbydt(i, 1, k) * timestep_conv));
        dt_conv((map_wth(1, i) + k)) = (dt_conv((map_wth(1, i) + k)) + ((dthbydt(i, 1, k) * timestep_conv) * exner_theta_levels(i, 1, k)));
        dmv_conv((map_wth(1, i) + k)) = (dmv_conv((map_wth(1, i) + k)) + (dqbydt(i, 1, k) * timestep_conv));
        dmcl_conv((map_wth(1, i) + k)) = (dmcl_conv((map_wth(1, i) + k)) + (dqclbydt(i, 1, k) * timestep_conv));
        dms_conv((map_wth(1, i) + k)) = (dms_conv((map_wth(1, i) + k)) + (dqcfbydt(i, 1, k) * timestep_conv));
        massflux_up((map_wth(1, i) + k)) = (massflux_up((map_wth(1, i) + k)) + (it_up_flux(i, 1, k) * one_over_conv_calls));
        massflux_down((map_wth(1, i) + k)) = (massflux_down((map_wth(1, i) + k)) + (it_dwn_flux(i, 1, k) * one_over_conv_calls));
        conv_rain_3d((map_wth(1, i) + k)) = (conv_rain_3d((map_wth(1, i) + k)) + (it_conv_rain_3d(i, 1, k) * one_over_conv_calls));
        conv_snow_3d((map_wth(1, i) + k)) = (conv_snow_3d((map_wth(1, i) + k)) + (it_conv_snow_3d(i, 1, k) * one_over_conv_calls));
      } }
    } }
    if ((outer == outer_iterations)) {
      if ((!(entrain_up_p == nullptr))) {
        for (k = 1; k <= n_conv_levels; ++k) {
          for (i = 1; i <= ncells; ++i) {
            entrain_up((map_wth(1, i) + k)) = (entrain_up((map_wth(1, i) + k)) + (it_entrain_up(i, 1, k) * one_over_conv_calls));
          }
        }
      }
      if ((!(entrain_down_p == nullptr))) {
        for (k = 1; k <= n_conv_levels; ++k) {
          for (i = 1; i <= ncells; ++i) {
            entrain_down((map_wth(1, i) + k)) = (entrain_down((map_wth(1, i) + k)) + (it_entrain_dwn(i, 1, k) * one_over_conv_calls));
          }
        }
      }
      if ((!(detrain_up_p == nullptr))) {
        for (k = 1; k <= n_conv_levels; ++k) {
          for (i = 1; i <= ncells; ++i) {
            detrain_up((map_wth(1, i) + k)) = (detrain_up((map_wth(1, i) + k)) + (it_detrain_up(i, 1, k) * one_over_conv_calls));
          }
        }
      }
      if ((!(detrain_down_p == nullptr))) {
        for (k = 1; k <= n_conv_levels; ++k) {
          for (i = 1; i <= ncells; ++i) {
            detrain_down((map_wth(1, i) + k)) = (detrain_down((map_wth(1, i) + k)) + (it_detrain_dwn(i, 1, k) * one_over_conv_calls));
          }
        }
      }
      if ((!(dd_dt_p == nullptr))) {
        for (k = 1; k <= n_conv_levels; ++k) {
          for (i = 1; i <= ncells; ++i) {
            dd_dt((map_wth(1, i) + k)) = (dd_dt((map_wth(1, i) + k)) + (it_dt_dd(i, 1, k) * one_over_conv_calls));
          }
        }
      }
      if ((!(dd_dq_p == nullptr))) {
        for (k = 1; k <= n_conv_levels; ++k) {
          for (i = 1; i <= ncells; ++i) {
            dd_dq((map_wth(1, i) + k)) = (dd_dq((map_wth(1, i) + k)) + (it_dq_dd(i, 1, k) * one_over_conv_calls));
          }
        }
      }
      if ((!(deep_massflux_p == nullptr))) {
        for (k = 1; k <= n_conv_levels; ++k) {
          for (i = 1; i <= ncells; ++i) {
            deep_massflux((map_wth(1, i) + k)) = (deep_massflux((map_wth(1, i) + k)) + (it_mf_deep(i, 1, k) * one_over_conv_calls));
          }
        }
      }
      if ((!(deep_dt_p == nullptr))) {
        for (k = 1; k <= n_conv_levels; ++k) {
          for (i = 1; i <= ncells; ++i) {
            deep_dt((map_wth(1, i) + k)) = (deep_dt((map_wth(1, i) + k)) + (it_dt_deep(i, 1, k) * one_over_conv_calls));
          }
        }
      }
      if ((!(deep_dq_p == nullptr))) {
        for (k = 1; k <= n_conv_levels; ++k) {
          for (i = 1; i <= ncells; ++i) {
            deep_dq((map_wth(1, i) + k)) = (deep_dq((map_wth(1, i) + k)) + (it_dq_deep(i, 1, k) * one_over_conv_calls));
          }
        }
      }
      if ((!(shallow_massflux_p == nullptr))) {
        for (k = 1; k <= n_conv_levels; ++k) {
          for (i = 1; i <= ncells; ++i) {
            shallow_massflux((map_wth(1, i) + k)) = (shallow_massflux((map_wth(1, i) + k)) + (it_mf_shall(i, 1, k) * one_over_conv_calls));
          }
        }
      }
      if ((!(shallow_dt_p == nullptr))) {
        for (k = 1; k <= n_conv_levels; ++k) {
          for (i = 1; i <= ncells; ++i) {
            shallow_dt((map_wth(1, i) + k)) = (shallow_dt((map_wth(1, i) + k)) + (it_dt_shall(i, 1, k) * one_over_conv_calls));
          }
        }
      }
      if ((!(shallow_dq_p == nullptr))) {
        for (k = 1; k <= n_conv_levels; ++k) {
          for (i = 1; i <= ncells; ++i) {
            shallow_dq((map_wth(1, i) + k)) = (shallow_dq((map_wth(1, i) + k)) + (it_dq_shall(i, 1, k) * one_over_conv_calls));
          }
        }
      }
      if ((!(mid_massflux_p == nullptr))) {
        for (k = 1; k <= n_conv_levels; ++k) {
          for (i = 1; i <= ncells; ++i) {
            mid_massflux((map_wth(1, i) + k)) = (mid_massflux((map_wth(1, i) + k)) + (it_mf_midlev(i, 1, k) * one_over_conv_calls));
          }
        }
      }
      if ((!(mid_dt_p == nullptr))) {
        for (k = 1; k <= n_conv_levels; ++k) {
          for (i = 1; i <= ncells; ++i) {
            mid_dt((map_wth(1, i) + k)) = (mid_dt((map_wth(1, i) + k)) + (it_dt_midlev(i, 1, k) * one_over_conv_calls));
          }
        }
      }
      if ((!(mid_dq_p == nullptr))) {
        for (k = 1; k <= n_conv_levels; ++k) {
          for (i = 1; i <= ncells; ++i) {
            mid_dq((map_wth(1, i) + k)) = (mid_dq((map_wth(1, i) + k)) + (it_dq_midlev(i, 1, k) * one_over_conv_calls));
          }
        }
      }
      if ((!(cca_unadjusted_p == nullptr))) {
        for (k = 1; k <= n_conv_levels; ++k) {
          for (i = 1; i <= ncells; ++i) {
            cca_unadjusted((map_wth(1, i) + k)) = (cca_unadjusted((map_wth(1, i) + k)) + (it_cca(i, 1, k) * one_over_conv_calls));
          }
        }
      }
      if ((!(ccw_unadjusted_p == nullptr))) {
        for (k = 1; k <= n_conv_levels; ++k) {
          for (i = 1; i <= ncells; ++i) {
            ccw_unadjusted((map_wth(1, i) + k)) = (ccw_unadjusted((map_wth(1, i) + k)) + (it_ccw(i, 1, k) * one_over_conv_calls));
          }
        }
      }
      if ((!(massflux_up_half_p == nullptr))) {
        for (k = 1; k <= n_conv_levels; ++k) {
          for (i = 1; i <= ncells; ++i) {
            massflux_up_half(((map_w3(1, i) + k) - 1)) = (massflux_up_half(((map_w3(1, i) + k) - 1)) + (it_up_flux_half(i, 1, k) * one_over_conv_calls));
          }
        }
      }
    }
    if (l_mom) {
      { const int _e50 = n_conv_levels;
      for (k = 1; k <= _e50; ++k) {
        { const int _e51 = ncells;
        for (i = 1; i <= _e51; ++i) {
          u_conv(i, 1, k) = (u_conv(i, 1, k) + (dubydt_p(i, 1, k) * timestep_conv));
          v_conv(i, 1, k) = (v_conv(i, 1, k) + (dvbydt_p(i, 1, k) * timestep_conv));
          du_conv(((map_w3(1, i) + k) - 1)) = (du_conv(((map_w3(1, i) + k) - 1)) + (dubydt_p(i, 1, k) * timestep_conv));
          dv_conv(((map_w3(1, i) + k) - 1)) = (dv_conv(((map_w3(1, i) + k) - 1)) + (dvbydt_p(i, 1, k) * timestep_conv));
        } }
      } }
    }
  } }
  if (l_safe_conv) {
    { const int _e52 = n_conv_levels;
    for (k = 1; k <= _e52; ++k) {
      { const int _e53 = ncells;
      for (i = 1; i <= _e53; ++i) {
        dmv_conv((map_wth(1, i) + k)) = (dmv_conv((map_wth(1, i) + k)) + dq_add(i, 1, k));
      } }
    } }
  }
  if ((l_conv_prog_precip && (outer == outer_iterations))) {
    decay_amount = (timestep / tau_conv_prog_precip);
    theta_inc_threshold = (dthetadt_conv_active_threshold * timestep_conv);
    { const int _e54 = ncells;
    for (i = 1; i <= _e54; ++i) {
      tot_conv_precip_2d(i, 1) = fmax2((conv_rain(map_2d(1, i)) + conv_snow(map_2d(1, i))), conv_prog_precip_min_threshold);
    } }
    conv_active = 0.0;
    { const int _e55 = n_conv_levels;
    for (k = 1; k <= _e55; ++k) {
      { const int _e56 = ncells;
      for (i = 1; i <= _e56; ++i) {
        if ((std::abs(dtheta_conv(i, 1, k)) > theta_inc_threshold)) {
          conv_active = 1.0;
        } else {
          conv_active = 0.0;
        }
        conv_prog_precip((map_wth(1, i) + k)) = (((decay_amount * tot_conv_precip_2d(i, 1)) * conv_active) + (((1.0 - decay_amount)) * conv_prog_precip((map_wth(1, i) + k))));
      } }
    } }
    { const int _e57 = ncells;
    for (i = 1; i <= _e57; ++i) {
      conv_prog_precip((map_wth(1, i) + 0)) = conv_prog_precip((map_wth(1, i) + 1));
    } }
  }
  if (l_conv_prog_dtheta) {
    decay_amount = (timestep / tau_conv_prog_dtheta);
    { const int _e58 = n_conv_levels;
    for (k = 1; k <= _e58; ++k) {
      { const int _e59 = ncells;
      for (i = 1; i <= _e59; ++i) {
        dt_conv((map_wth(1, i) + k)) = ((((decay_amount * dtheta_conv(i, 1, k)) + (((1.0 - decay_amount)) * conv_prog_dtheta((map_wth(1, i) + k))))) * exner_in_wth((map_wth(1, i) + k)));
      } }
    } }
    if ((outer == outer_iterations)) {
      { const int _e60 = n_conv_levels;
      for (k = 1; k <= _e60; ++k) {
        { const int _e61 = ncells;
        for (i = 1; i <= _e61; ++i) {
          conv_prog_dtheta((map_wth(1, i) + k)) = (dt_conv((map_wth(1, i) + k)) / exner_in_wth((map_wth(1, i) + k)));
        } }
      } }
      { const int _e62 = ncells;
      for (i = 1; i <= _e62; ++i) {
        conv_prog_dtheta((map_wth(1, i) + 0)) = conv_prog_dtheta((map_wth(1, i) + 1));
      } }
    }
  }
  if (l_conv_prog_dq) {
    decay_amount = (timestep / tau_conv_prog_dq);
    { const int _e63 = n_conv_levels;
    for (k = 1; k <= _e63; ++k) {
      { const int _e64 = ncells;
      for (i = 1; i <= _e64; ++i) {
        dmv_conv((map_wth(1, i) + k)) = ((decay_amount * dmv_conv((map_wth(1, i) + k))) + (((1.0 - decay_amount)) * conv_prog_dmv((map_wth(1, i) + k))));
      } }
    } }
    if ((outer == outer_iterations)) {
      { const int _e65 = n_conv_levels;
      for (k = 1; k <= _e65; ++k) {
        { const int _e66 = ncells;
        for (i = 1; i <= _e66; ++i) {
          conv_prog_dmv((map_wth(1, i) + k)) = dmv_conv((map_wth(1, i) + k));
        } }
      } }
      { const int _e67 = ncells;
      for (i = 1; i <= _e67; ++i) {
        conv_prog_dmv((map_wth(1, i) + 0)) = conv_prog_dmv((map_wth(1, i) + 1));
      } }
    }
  }
  orig_value = 0.0;
  { const int _e68 = n_conv_levels;
  for (k = 1; k <= _e68; ++k) {
    { const int _e69 = ncells;
    for (i = 1; i <= _e69; ++i) {
      if ((cf_liquid_conv(i, 1, k) > 0.0)) {
        if ((((qcl_conv(i, 1, k) / cf_liquid_conv(i, 1, k))) > 2.0e-3)) {
          orig_value = cf_liquid_conv(i, 1, k);
          cf_liquid_conv(i, 1, k) = fmin2(1.0, (qcl_conv(i, 1, k) / 2.0e-3));
          bulk_cf_conv(i, 1, k) = ((bulk_cf_conv(i, 1, k) + cf_liquid_conv(i, 1, k)) - orig_value);
        }
      }
      if ((cf_frozen_conv(i, 1, k) > 0.0)) {
        if ((((qcf_conv(i, 1, k) / cf_frozen_conv(i, 1, k))) > 2.0e-3)) {
          orig_value = cf_frozen_conv(i, 1, k);
          cf_frozen_conv(i, 1, k) = fmin2(1.0, (qcf_conv(i, 1, k) / 2.0e-3));
          bulk_cf_conv(i, 1, k) = ((bulk_cf_conv(i, 1, k) + cf_frozen_conv(i, 1, k)) - orig_value);
        }
      }
    } }
  } }
  { const int _e70 = n_conv_levels;
  for (k = 1; k <= _e70; ++k) {
    { const int _e71 = ncells;
    for (i = 1; i <= _e71; ++i) {
      dcfl_conv((map_wth(1, i) + k)) = (cf_liquid_conv(i, 1, k) - cf_liq((map_wth(1, i) + k)));
      dcff_conv((map_wth(1, i) + k)) = (cf_frozen_conv(i, 1, k) - cf_ice((map_wth(1, i) + k)));
      dbcf_conv((map_wth(1, i) + k)) = (bulk_cf_conv(i, 1, k) - cf_bulk((map_wth(1, i) + k)));
    } }
  } }
  { const int _e72 = ncells;
  for (i = 1; i <= _e72; ++i) {
    dcfl_conv((map_wth(1, i) + 0)) = dcfl_conv((map_wth(1, i) + 1));
    dcff_conv((map_wth(1, i) + 0)) = dcff_conv((map_wth(1, i) + 1));
    dbcf_conv((map_wth(1, i) + 0)) = dbcf_conv((map_wth(1, i) + 1));
  } }
  { const int _e73 = ncells;
  for (i = 1; i <= _e73; ++i) {
    dt_conv((map_wth(1, i) + 0)) = ((dt_conv((map_wth(1, i) + 1)) * exner_in_wth((map_wth(1, i) + 0))) / exner_in_wth((map_wth(1, i) + 1)));
    dmv_conv((map_wth(1, i) + 0)) = dmv_conv((map_wth(1, i) + 1));
    dmcl_conv((map_wth(1, i) + 0)) = dmcl_conv((map_wth(1, i) + 1));
    dms_conv((map_wth(1, i) + 0)) = dms_conv((map_wth(1, i) + 1));
  } }
  if ((srf_ex_cnv_gust == ip_srfexwithcnv)) {
    { const int _e74 = ncells;
    for (i = 1; i <= _e74; ++i) {
      if ((ccb(i, 1) > 0)) {
        dd_mf_cb(map_2d(1, i)) = massflux_down((map_wth(1, i) + ccb(i, 1)));
      } else {
        dd_mf_cb(map_2d(1, i)) = 0.0;
      }
    } }
  }
  { const int _e75 = n_conv_levels;
  for (k = 1; k <= _e75; ++k) {
    { const int _e76 = ncells;
    for (i = 1; i <= _e76; ++i) {
      cca((map_wth(1, i) + k)) = fmin2(cca_3d(i, 1, k), 1.0);
      ccw((map_wth(1, i) + k)) = ccw_3d(i, 1, k);
    } }
  } }
  if ((outer == outer_iterations)) {
    if ((!(cv_top_p == nullptr))) {
      { const int _e77 = ncells;
      for (i = 1; i <= _e77; ++i) {
        cv_top(map_2d(1, i)) = static_cast<double>(cct(i, 1));
      } }
    }
    if ((!(cv_base_p == nullptr))) {
      { const int _e78 = ncells;
      for (i = 1; i <= _e78; ++i) {
        cv_base(map_2d(1, i)) = static_cast<double>(ccb(i, 1));
      } }
    }
    if ((!(lowest_cv_top_p == nullptr))) {
      for (i = 1; i <= ncells; ++i) {
        lowest_cv_top(map_2d(1, i)) = static_cast<double>(lctop(i, 1));
      }
    }
    if ((!(lowest_cv_base_p == nullptr))) {
      for (i = 1; i <= ncells; ++i) {
        lowest_cv_base(map_2d(1, i)) = static_cast<double>(lcbase(i, 1));
      }
    }
    if ((!(pres_cv_top_p == nullptr))) {
      for (i = 1; i <= ncells; ++i) {
        if ((cct(i, 1) > 0)) {
          pres_cv_top(map_2d(1, i)) = p_rho_levels(i, 1, cct(i, 1));
        } else {
          pres_cv_top(map_2d(1, i)) = cv_run_mod::rmdi;
        }
      }
    }
    if ((!(pres_cv_base_p == nullptr))) {
      for (i = 1; i <= ncells; ++i) {
        if ((ccb(i, 1) > 0)) {
          pres_cv_base(map_2d(1, i)) = p_rho_levels(i, 1, ccb(i, 1));
        } else {
          pres_cv_base(map_2d(1, i)) = cv_run_mod::rmdi;
        }
      }
    }
    if ((!(pres_lowest_cv_top_p == nullptr))) {
      for (i = 1; i <= ncells; ++i) {
        if ((lctop(i, 1) > 0)) {
          pres_lowest_cv_top(map_2d(1, i)) = p_rho_levels(i, 1, lctop(i, 1));
        } else {
          pres_lowest_cv_top(map_2d(1, i)) = cv_run_mod::rmdi;
        }
      }
    }
    if ((!(pres_lowest_cv_base_p == nullptr))) {
      for (i = 1; i <= ncells; ++i) {
        if ((lcbase(i, 1) > 0)) {
          pres_lowest_cv_base(map_2d(1, i)) = p_rho_levels(i, 1, lcbase(i, 1));
        } else {
          pres_lowest_cv_base(map_2d(1, i)) = cv_run_mod::rmdi;
        }
      }
    }
    if ((!(massflux_up_cmpta_p == nullptr))) {
      // max_mf_fall (cv_param_mod) = 0.3
      if (massflux_up_half_p == nullptr || shallow_in_col_p == nullptr)
        throw std::runtime_error("conv_gr_code: massflux_up_cmpta needs massflux_up_half and shallow_in_col");
      for (k = 1; k <= (n_conv_levels - 1); ++k) {
        for (i = 1; i <= ncells; ++i) {
          if (((1.0 - 0.3) * massflux_up_half(((map_w3(1, i) + k) - 1))) < massflux_up_half((map_w3(1, i) + k))) {
            massflux_up_cmpta(((map_w3(1, i) + k) - 1)) = (massflux_up_half(((map_w3(1, i) + k) - 1)) * (1.0 - shallow_in_col(map_2d(1, i))));
          } else {
            massflux_up_cmpta(((map_w3(1, i) + k) - 1)) = 0.0;
          }
        }
      }
    }
    if ((!(dth_conv_noshal_p == nullptr))) {
      if (shallow_in_col_p == nullptr) throw std::runtime_error("conv_gr_code: dth_conv_noshal needs shallow_in_col");
      for (k = 0; k <= nlayers; ++k) {
        for (i = 1; i <= ncells; ++i) {
          dth_conv_noshal((map_wth(1, i) + k)) = ((dt_conv((map_wth(1, i) + k)) / exner_in_wth((map_wth(1, i) + k))) * (1.0 - shallow_in_col(map_2d(1, i))));
        }
      }
    }
    if ((!(dmv_conv_noshal_p == nullptr))) {
      if (shallow_in_col_p == nullptr) throw std::runtime_error("conv_gr_code: dmv_conv_noshal needs shallow_in_col");
      for (k = 0; k <= nlayers; ++k) {
        for (i = 1; i <= ncells; ++i) {
          dmv_conv_noshal((map_wth(1, i) + k)) = (dmv_conv((map_wth(1, i) + k)) * (1.0 - shallow_in_col(map_2d(1, i))));
        }
      }
    }
    { const int _e79 = bl_levels;
    for (k = 1; k <= _e79; ++k) {
      { const int _e80 = ncells;
      for (i = 1; i <= _e80; ++i) {
        tke_bl((map_wth(1, i) + k)) = fmin2(max_tke, fmax2(tke_bl((map_wth(1, i) + k)), fipow(((massflux_up((map_wth(1, i) + k)) / (((g * rho_wet_tq(i, 1, k)) * fmin2(0.5, fmax2(0.05, cca_2d(map_2d(1, i)))))))), 2)));
      } }
    } }
  }
  if (((outer == outer_iterations) && l_tracer)) {
    // <tracer n>(map_wth(1,i)+1 : +ntra_lev) = tot_tracer(i,1,:,n); level 0 copies level 1
    for (n = 1; n <= ntra_fld; ++n) {
      if (!tracers[std::size_t(n - 1)]) continue;  // no field to update (always zero)
      V1<double>& f = *tracers[std::size_t(n - 1)];
      for (i = 1; i <= ncells; ++i) {
        for (int k = 1; k <= ntra_lev; ++k) f(map_wth(1, i) + k) = TT(i, k, n);
        f(map_wth(1, i) + 0) = f(map_wth(1, i) + 1);
      }
    }
  }
}


// Module state the conv_gr kernel reads (um_physics_init_mod, jules init, um_sizes_init, ...).
void init_conv_gr(const lfric::NamelistFile& nml, int ncells) {
  using namespace lfric::physics;
  planet_constants_mod::init(nml);
  planet_constants_mod::init_radius(nml);
  cv_run_mod::init_gr(nml);
  cv_dependent_switch_mod::init(cv_run_mod::adapt, cv_run_mod::termconv, cv_run_mod::icvdiag,
                                cv_run_mod::l_cv_conserve_check);
  jules_control_init_mod::init(nml);
  jules_surface_mod::init_srf_ex_cnv_gust(nml);
  mixing_config_mod::init(nml);
  timestepping_config_mod::init(nml);
  microphysics_config_mod::init(nml);
  aerosol_config_mod::init(nml);
  ukca_option_mod::init(nml);
  // full UKCA: the model runs um_ukca_init after um_physics_init (here: the conv_gr cells; once)
  if (aerosol_config_mod::glomap_mode == aerosol_config_mod::glomap_mode_ukca) {
    uk::um_ukca_init(nml, ncells, nml.get_real("timestepping", "dt"));
  }
  timestep_mod::init(nml);
  nlsizes_namelist_mod::init_bl_levels(nml);
  nlsizes_namelist_mod::init_n_cca_lev(nml);
  tuning_segments_mod::init_conv_gr_segment(nml, ncells);
  const std::string cld_scheme = nml.get_string("cloud", "scheme");
  if (cld_scheme != "pc2" && cld_scheme != "bimodal") throw std::runtime_error("conv_gr: cloud scheme /= pc2, bimodal not ported");
  cloud_inputs_mod::allicetdegc = -20.0;
  cloud_inputs_mod::starticetkelvin = 263.15;
  if (cld_scheme == "pc2") {
    cloud_inputs_mod::i_cld_vn = cloud_inputs_mod::i_cld_pc2;
    cloud_inputs_mod::i_pc2_conv_coupling = 3;
  } else {  // scheme_bimodal: i_pc2_conv_coupling keeps its default (imdi)
    cloud_inputs_mod::i_cld_vn = cloud_inputs_mod::i_cld_bimodal;
    cloud_inputs_mod::i_pc2_conv_coupling = -32768;
  }
}

namespace {

// Optional outputs written from the Fortran that no reference case covers yet (tools/gen_conv_device.py checks the list
// against the call below: every optional array but the verified cv_top and cv_base).
constexpr const char* unverified_outputs[] = {
    "deep_in_col_data", "shallow_in_col_data", "mid_in_col_data", "freeze_level_data", "deep_prec_data", "shallow_prec_data",
    "mid_prec_data", "deep_term_data", "cape_timescale_data", "lowest_cv_base_data", "lowest_cv_top_data",
    "pres_cv_base_data", "pres_cv_top_data", "pres_lowest_cv_base_data", "pres_lowest_cv_top_data", "lowest_cca_2d_data",
    "deep_cfl_limited_data", "mid_cfl_limited_data", "entrain_up_data", "entrain_down_data", "detrain_up_data",
    "detrain_down_data", "dd_dt_data", "dd_dq_data", "deep_dt_data", "deep_dq_data", "deep_massflux_data", "shallow_dt_data",
    "shallow_dq_data", "shallow_massflux_data", "mid_dt_data", "mid_dq_data", "mid_massflux_data", "deep_tops_data",
    "massflux_up_half_data", "massflux_up_cmpta_data", "cca_unadjusted_data", "ccw_unadjusted_data", "dth_conv_noshal_data",
    "dmv_conv_noshal_data"};

// Refuses the options whose code has not been compared with the Fortran, unless LFRIC_UNVERIFIED=1 (then warns once). The same
// for the host and the device.
void check_unverified_options(kcap::Record& r) {
  std::string used;
  if (mixing_config_mod::smagorinsky) used = " smagorinsky (delta_smag)";
  if (r.i4s("outer") == timestepping_config_mod::outer_iterations)
    for (const char* name : unverified_outputs)
      if (r.get(name).count() != 1) used += std::string(" ") + name;
  if (used.empty()) return;
  const char* e = std::getenv("LFRIC_UNVERIFIED");
  if (!e || std::string(e) != "1")
    throw std::runtime_error("conv_gr: not verified against the Fortran:" + used + " (LFRIC_UNVERIFIED=1 runs them all the same)");
  static bool warned = false;
  if (!warned) std::fprintf(stderr, "conv_gr: warning: LFRIC_UNVERIFIED=1, results not verified against the Fortran:%s\n", used.c_str());
  warned = true;
}

// The device path is opt-in, LFRIC_CONV_DEVICE=1 (CUDA builds, and not with LFRIC_PHYS_DEVICE=0): it has not yet given a
// result to compare with the Fortran. Without it the host path gets the record it always got.
bool device_wanted() {
  static const bool on = [] {
    const char* e = std::getenv("LFRIC_CONV_DEVICE");
    return e && e[0] == '1' && devphys::enabled();
  }();
  return on;
}
[[maybe_unused]] const bool device_registered = device_wanted() && kcap::device_kernels().insert("conv_gr").second;

#ifdef KOKKOS_ENABLE_CUDA
// Whether this call can run on the device: one thread per column with the device copy of conv_gr_code
// (science/physics_schemes/um/conv_device_gen.hpp, generated by tools/gen_conv_device.py). Not the UKCA tracer convection
// (only on the last outer iteration, as conv_gr_code tests it), nor an option that can lead to a refusal of the host code.
bool device_ok(kcap::Record& r) {
  using namespace lfric::physics;
  if (r.i4s("outer") == timestepping_config_mod::outer_iterations &&
      (aerosol_config_mod::glomap_mode == aerosol_config_mod::glomap_mode_dust_and_clim ||
       aerosol_config_mod::glomap_mode == aerosol_config_mod::glomap_mode_ukca))
    return false;
  // the refusals the module options can lead to, each a trap in the device copy
  if (const char* why = conv_dev::host_only_option()) {
    static bool told = false;
    if (!told && std::getenv("LFRIC_CONV_ARENA_REPORT")) std::fprintf(stderr, "conv_gr device: host code used (%s)\n", why);
    told = true;
    return false;
  }
  // conv_gr_code throws when a diagnostic is asked for without the ones it is made from: the host reports that
  const auto wanted = [&r](const char* name) { return r.get(name).count() != 1; };
  const bool cmpta = wanted("massflux_up_cmpta_data");
  if ((cmpta || wanted("dth_conv_noshal_data") || wanted("dmv_conv_noshal_data")) && !wanted("shallow_in_col_data")) return false;
  if (cmpta && !wanted("massflux_up_half_data")) return false;
  return true;
}

// The arena (bytes) of one column thread. The arrays declared along the deepest call chain (conv_gr_code, glue_conv_6a,
// mid_conv_6a, cor_engy_6a), counted from the generated source for one column, need about 2.9 kB per level plus 16 kB; an
// arena that is too small traps, and LFRIC_CONV_ARENA_REPORT=1 prints the peak.
std::size_t device_arena_bytes(const int nlayers) {
  if (const char* e = std::getenv("LFRIC_CONV_ARENA_BYTES")) return std::strtoull(e, nullptr, 10) / 16 * 16;
  return std::size_t(32768) + std::size_t(nlayers) * 4096;
}
#endif

void run(kcap::Record& r, const kcap::Context& ctx) {
  init_conv_gr(ctx.config, r.i4s("ncell_2d_no_halos"));
  // Without l_mom the scheme runs on nlayers levels and init_6a_npnts, as in the Fortran, zeroes du_deep .. dv_midlev one level
  // past their end (UPSTREAM_ISSUES N61). No configuration can ask for it: um_physics_init_mod sets l_mom, as init_gr does.
  if (!cv_run_mod::l_mom)
    throw std::runtime_error("conv_gr: l_mom = .false. is refused: init_6a_npnts would write past the end of du_deep .. dv_midlev");
  check_unverified_options(r);
#ifdef KOKKOS_ENABLE_CUDA
  if (device_wanted() && device_ok(r)) {
    wtrac_conv_mod::l_wtrac_conv = false;  // conv_gr_code sets it; the device reads the uploaded copy
    if (conv_dev::run_device(r, device_arena_bytes(r.i4s("nlayers_rho")), std::size_t(1) << 30)) return;
  }
#endif
  conv_gr_code(
      r.i4s("nlayers_rho"),
      r.i4s("ncell_2d_no_halos"),
      r.i4s("outer"),
      r.r8("rho_data"),
      r.r8("rho_in_wth_data"),
      r.r8("wetrho_in_w3_data"),
      r.r8("wetrho_in_wth_data"),
      r.r8("exner_data"),
      r.r8("exner_in_wth_data"),
      r.r8("w_in_wth_data"),
      r.r8("theta_latest_data"),
      r.r8("u_in_w3_latest_data"),
      r.r8("v_in_w3_latest_data"),
      r.r8("height_w3_data"),
      r.r8("height_wth_data"),
      r.r8("delta_data"),
      r.i4("ntml_data"),
      r.i4("cumulus_data"),
      r.r8("tile_fraction_data"),
      r.r8("dt_conv_data"),
      r.r8("dmv_conv_data"),
      r.r8("dmcl_conv_data"),
      r.r8("dms_conv_data"),
      r.r8("du_conv_data"),
      r.r8("dv_conv_data"),
      r.r8("conv_prog_precip_data"),
      r.r8("conv_prog_dtheta_data"),
      r.r8("conv_prog_dmv_data"),
      r.r8("mr_data"),
      r.r8("mr_1_data"),
      r.r8("mr_ice_data"),
      r.r8("cf_fro_data"),
      r.r8("cf_liq_data"),
      r.r8("cf_bulk_data"),
      r.r8("cca_data"),
      r.r8("ccw_data"),
      r.r8("cape_diluted_data"),
      r.r8("conv_rain_data"),
      r.r8("conv_snow_data"),
      r.r8("conv_rain_3d_data"),
      r.r8("conv_snow_3d_data"),
      r.r8("cca_2d_data"),
      r.r8("dd_mf_cb_data"),
      r.r8("massflux_up_data"),
      r.r8("massflux_down_data"),
      r.r8("tke_bl_data"),
      r.r8("zh_data"),
      r.i4("shallow_flag_data"),
      r.r8("uw0_flux_data"),
      r.r8("vw0_flux_data"),
      r.r8("lcl_height_data"),
      r.r8("parcel_top_data"),
      r.i4("level_parcel_top_data"),
      r.r8("wstar_data"),
      r.r8("thv_flux_data"),
      r.r8("parcel_buoyancy_data"),
      r.r8("qsat_at_lcl_data"),
      r.r8("dcfl_conv_data"),
      r.r8("dcff_conv_data"),
      r.r8("dbcf_conv_data"),
      r.r8("o3p_data"),
      r.r8("o1d_data"),
      r.r8("o3_data"),
      r.r8("n_data"),
      r.r8("no_data"),
      r.r8("no3_data"),
      r.r8("lumped_n_data"),
      r.r8("n2o5_data"),
      r.r8("ho2no2_data"),
      r.r8("hono2_data"),
      r.r8("h2o2_data"),
      r.r8("ch4_data"),
      r.r8("co_data"),
      r.r8("hcho_data"),
      r.r8("meoo_data"),
      r.r8("meooh_data"),
      r.r8("h_data"),
      r.r8("oh_data"),
      r.r8("ho2_data"),
      r.r8("cl_data"),
      r.r8("cl2o2_data"),
      r.r8("clo_data"),
      r.r8("oclo_data"),
      r.r8("br_data"),
      r.r8("lumped_br_data"),
      r.r8("brcl_data"),
      r.r8("brono2_data"),
      r.r8("n2o_data"),
      r.r8("lumped_cl_data"),
      r.r8("hocl_data"),
      r.r8("hbr_data"),
      r.r8("hobr_data"),
      r.r8("clono2_data"),
      r.r8("cfcl3_data"),
      r.r8("cf2cl2_data"),
      r.r8("mebr_data"),
      r.r8("hono_data"),
      r.r8("c2h6_data"),
      r.r8("etoo_data"),
      r.r8("etooh_data"),
      r.r8("mecho_data"),
      r.r8("meco3_data"),
      r.r8("pan_data"),
      r.r8("c3h8_data"),
      r.r8("n_proo_data"),
      r.r8("i_proo_data"),
      r.r8("n_prooh_data"),
      r.r8("i_prooh_data"),
      r.r8("etcho_data"),
      r.r8("etco3_data"),
      r.r8("me2co_data"),
      r.r8("mecoch2oo_data"),
      r.r8("mecoch2ooh_data"),
      r.r8("ppan_data"),
      r.r8("meono2_data"),
      r.r8("c5h8_data"),
      r.r8("iso2_data"),
      r.r8("isooh_data"),
      r.r8("ison_data"),
      r.r8("macr_data"),
      r.r8("macro2_data"),
      r.r8("macrooh_data"),
      r.r8("mpan_data"),
      r.r8("hacet_data"),
      r.r8("mgly_data"),
      r.r8("nald_data"),
      r.r8("hcooh_data"),
      r.r8("meco3h_data"),
      r.r8("meco2h_data"),
      r.r8("h2_data"),
      r.r8("meoh_data"),
      r.r8("msa_data"),
      r.r8("nh3_data"),
      r.r8("cs2_data"),
      r.r8("csul_data"),
      r.r8("h2s_data"),
      r.r8("so3_data"),
      r.r8("passive_o3_data"),
      r.r8("age_of_air_data"),
      r.r8("dms_data"),
      r.r8("so2_data"),
      r.r8("h2so4_data"),
      r.r8("dmso_data"),
      r.r8("monoterpene_data"),
      r.r8("secondary_organic_data"),
      r.r8("n_nuc_sol_data"),
      r.r8("nuc_sol_su_data"),
      r.r8("nuc_sol_om_data"),
      r.r8("n_ait_sol_data"),
      r.r8("ait_sol_su_data"),
      r.r8("ait_sol_bc_data"),
      r.r8("ait_sol_om_data"),
      r.r8("n_acc_sol_data"),
      r.r8("acc_sol_su_data"),
      r.r8("acc_sol_bc_data"),
      r.r8("acc_sol_om_data"),
      r.r8("acc_sol_ss_data"),
      r.r8("n_cor_sol_data"),
      r.r8("cor_sol_su_data"),
      r.r8("cor_sol_bc_data"),
      r.r8("cor_sol_om_data"),
      r.r8("cor_sol_ss_data"),
      r.r8("n_ait_ins_data"),
      r.r8("ait_ins_bc_data"),
      r.r8("ait_ins_om_data"),
      r.r8("n_acc_ins_data"),
      r.r8("acc_ins_du_data"),
      r.r8("n_cor_ins_data"),
      r.r8("cor_ins_du_data"),
      r.r8("tnuc_data"),
      r.r8("tnuc_nlcl_data"),
      r.get("deep_in_col_data").count() == 1 ? nullptr : r.r8("deep_in_col_data"),
      r.get("shallow_in_col_data").count() == 1 ? nullptr : r.r8("shallow_in_col_data"),
      r.get("mid_in_col_data").count() == 1 ? nullptr : r.r8("mid_in_col_data"),
      r.get("freeze_level_data").count() == 1 ? nullptr : r.r8("freeze_level_data"),
      r.get("deep_prec_data").count() == 1 ? nullptr : r.r8("deep_prec_data"),
      r.get("shallow_prec_data").count() == 1 ? nullptr : r.r8("shallow_prec_data"),
      r.get("mid_prec_data").count() == 1 ? nullptr : r.r8("mid_prec_data"),
      r.get("deep_term_data").count() == 1 ? nullptr : r.r8("deep_term_data"),
      r.get("cape_timescale_data").count() == 1 ? nullptr : r.r8("cape_timescale_data"),
      r.get("lowest_cv_base_data").count() == 1 ? nullptr : r.r8("lowest_cv_base_data"),
      r.get("lowest_cv_top_data").count() == 1 ? nullptr : r.r8("lowest_cv_top_data"),
      r.get("cv_base_data").count() == 1 ? nullptr : r.r8("cv_base_data"),
      r.get("cv_top_data").count() == 1 ? nullptr : r.r8("cv_top_data"),
      r.get("pres_cv_base_data").count() == 1 ? nullptr : r.r8("pres_cv_base_data"),
      r.get("pres_cv_top_data").count() == 1 ? nullptr : r.r8("pres_cv_top_data"),
      r.get("pres_lowest_cv_base_data").count() == 1 ? nullptr : r.r8("pres_lowest_cv_base_data"),
      r.get("pres_lowest_cv_top_data").count() == 1 ? nullptr : r.r8("pres_lowest_cv_top_data"),
      r.get("lowest_cca_2d_data").count() == 1 ? nullptr : r.r8("lowest_cca_2d_data"),
      r.get("deep_cfl_limited_data").count() == 1 ? nullptr : r.r8("deep_cfl_limited_data"),
      r.get("mid_cfl_limited_data").count() == 1 ? nullptr : r.r8("mid_cfl_limited_data"),
      r.get("entrain_up_data").count() == 1 ? nullptr : r.r8("entrain_up_data"),
      r.get("entrain_down_data").count() == 1 ? nullptr : r.r8("entrain_down_data"),
      r.get("detrain_up_data").count() == 1 ? nullptr : r.r8("detrain_up_data"),
      r.get("detrain_down_data").count() == 1 ? nullptr : r.r8("detrain_down_data"),
      r.get("dd_dt_data").count() == 1 ? nullptr : r.r8("dd_dt_data"),
      r.get("dd_dq_data").count() == 1 ? nullptr : r.r8("dd_dq_data"),
      r.get("deep_dt_data").count() == 1 ? nullptr : r.r8("deep_dt_data"),
      r.get("deep_dq_data").count() == 1 ? nullptr : r.r8("deep_dq_data"),
      r.get("deep_massflux_data").count() == 1 ? nullptr : r.r8("deep_massflux_data"),
      r.get("shallow_dt_data").count() == 1 ? nullptr : r.r8("shallow_dt_data"),
      r.get("shallow_dq_data").count() == 1 ? nullptr : r.r8("shallow_dq_data"),
      r.get("shallow_massflux_data").count() == 1 ? nullptr : r.r8("shallow_massflux_data"),
      r.get("mid_dt_data").count() == 1 ? nullptr : r.r8("mid_dt_data"),
      r.get("mid_dq_data").count() == 1 ? nullptr : r.r8("mid_dq_data"),
      r.get("mid_massflux_data").count() == 1 ? nullptr : r.r8("mid_massflux_data"),
      r.get("deep_tops_data").count() == 1 ? nullptr : r.r8("deep_tops_data"),
      r.get("massflux_up_half_data").count() == 1 ? nullptr : r.r8("massflux_up_half_data"),
      r.get("massflux_up_cmpta_data").count() == 1 ? nullptr : r.r8("massflux_up_cmpta_data"),
      r.get("cca_unadjusted_data").count() == 1 ? nullptr : r.r8("cca_unadjusted_data"),
      r.get("ccw_unadjusted_data").count() == 1 ? nullptr : r.r8("ccw_unadjusted_data"),
      r.get("dth_conv_noshal_data").count() == 1 ? nullptr : r.r8("dth_conv_noshal_data"),
      r.get("dmv_conv_noshal_data").count() == 1 ? nullptr : r.r8("dmv_conv_noshal_data"),
      r.i4s("ndf_w3"),
      r.i4s("undf_w3"),
      r.i4("map_w3"),
      r.i4s("ndf_wtheta"),
      r.i4s("undf_wtheta"),
      r.i4("map_wtheta"),
      r.i4s("ndf_ads1_ntml"),
      r.i4s("undf_ads1_ntml"),
      r.i4("map_ads1_ntml"),
      r.i4s("ndf_ads2_tile_fraction"),
      r.i4s("undf_ads2_tile_fraction"),
      r.i4("map_ads2_tile_fraction"));
}

}  // namespace

LFRIC_KCAP_KERNEL("conv_gr", run);

}  // namespace lfric::physics
