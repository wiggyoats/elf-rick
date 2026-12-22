// radaer_kernel_mod: RADAER's modal optical properties (kernel/radaer_kernel_mod.f90, translated by ukca/f2c into
// physics/ukca/gen; the look-up tables and the mode set-up are ukca/radaer_init.cpp).
#include <string>
#include <vector>

#include "support/kcap.hpp"
#include "interfaces/socrates_interface/socrates_setup.hpp"
#include "interfaces/physics_schemes_interface/ukca/gen/radaer_kernel_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/modules/socrates_init_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/radaer_init.hpp"
#include "science/physics_schemes/um/modules/aerosol_config_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  // the SOCRATES set-up first (band counts and wavelengths), then RADAER's; both idempotent
  const int ncells = r.i4s("kcap_loop_stop");
  socrates_setup::init(ctx.config, ncells);
  uk::radaer_init(ctx.config);
  planet_constants_mod::init(ctx.config);
  uk::socrates_init_mod::sync();
  // um_sizes_init(1) holds here: the kernel works on single columns (row_length * rows = 1)
  nlsizes_namelist_mod::row_length = 1;
  nlsizes_namelist_mod::rows = 1;
  // the optional diagnostics (aod, aaod): an array of one value is the Fortran's empty field, a diagnostic that was not requested
  std::vector<V1<double>> depth;
  for (const char* m : {"ait_sol", "acc_sol", "cor_sol", "ait_ins", "acc_ins", "cor_ins"})
    for (const char* q : {"aod_ukca_", "aaod_ukca_"}) {
      const std::string name = std::string(q) + m + "_data";
      const bool requested = r.has(name) && r.get(name).count() > 1;
      depth.push_back(V1<double>{requested ? r.r8(name) : nullptr, 1});
    }
  const int32_t ndf_wth = r.i4s("ndf_wtheta"), ndf_w3 = r.i4s("ndf_w3"), ndf_2d = r.i4s("ndf_ads1_trop_level"),
                ndf_mode = r.i4s("ndf_a2_ar_mx_ro_ao"), ndf_rsw = r.i4s("ndf_a3_ar_sw_an_ao"),
                ndf_rlw = r.i4s("ndf_a4_ar_lw_an_ao"), ndf_aod = r.i4s("ndf_a5_ad_ua_at_sl");
  for (int32_t cell = r.i4s("kcap_loop_start"); cell <= r.i4s("kcap_loop_stop"); ++cell) {
    const std::size_t c = std::size_t(cell - 1);
    uk::radaer_code(r.i4s("nlayers_theta_in_wth"),
        r.r8("theta_in_wth_data"),
        r.r8("exner_in_wth_data"),
        r.r8("exner_in_w3_data"),
        r.r8("rho_in_wth_data"),
        r.r8("dz_in_wth_data"),
        r.i4("trop_level_data"),
        r.r8("lit_fraction_rts_aero_data"),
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
        r.r8("n_acc_ins_aero_data"),
        r.r8("acc_ins_du_aero_data"),
        r.r8("n_cor_ins_aero_data"),
        r.r8("cor_ins_du_aero_data"),
        r.r8("drydp_ait_sol_data"),
        r.r8("drydp_acc_sol_data"),
        r.r8("drydp_cor_sol_data"),
        r.r8("drydp_ait_ins_data"),
        r.r8("drydp_acc_ins_data"),
        r.r8("drydp_cor_ins_data"),
        r.r8("wetdp_ait_sol_data"),
        r.r8("wetdp_acc_sol_data"),
        r.r8("wetdp_cor_sol_data"),
        r.r8("rhopar_ait_sol_data"),
        r.r8("rhopar_acc_sol_data"),
        r.r8("rhopar_cor_sol_data"),
        r.r8("rhopar_ait_ins_data"),
        r.r8("rhopar_acc_ins_data"),
        r.r8("rhopar_cor_ins_data"),
        r.r8("pvol_wat_ait_sol_data"),
        r.r8("pvol_wat_acc_sol_data"),
        r.r8("pvol_wat_cor_sol_data"),
        r.r8("pvol_su_ait_sol_data"),
        r.r8("pvol_bc_ait_sol_data"),
        r.r8("pvol_om_ait_sol_data"),
        r.r8("pvol_su_acc_sol_data"),
        r.r8("pvol_bc_acc_sol_data"),
        r.r8("pvol_om_acc_sol_data"),
        r.r8("pvol_ss_acc_sol_data"),
        r.r8("pvol_su_cor_sol_data"),
        r.r8("pvol_bc_cor_sol_data"),
        r.r8("pvol_om_cor_sol_data"),
        r.r8("pvol_ss_cor_sol_data"),
        r.r8("pvol_bc_ait_ins_data"),
        r.r8("pvol_om_ait_ins_data"),
        r.r8("pvol_du_acc_ins_data"),
        r.r8("pvol_du_cor_ins_data"),
        r.r8("aer_mix_ratio_aero_data"),
        r.r8("aer_sw_absorption_aero_data"),
        r.r8("aer_sw_scattering_aero_data"),
        r.r8("aer_sw_asymmetry_aero_data"),
        r.r8("aer_lw_absorption_aero_data"),
        r.r8("aer_lw_scattering_aero_data"),
        r.r8("aer_lw_asymmetry_aero_data"),
        depth[0],
        depth[1],
        depth[2],
        depth[3],
        depth[4],
        depth[5],
        depth[6],
        depth[7],
        depth[8],
        depth[9],
        depth[10],
        depth[11],
        ndf_wth, r.i4s("undf_wtheta"), r.i4("map_wtheta") + c * ndf_wth,
        ndf_w3, r.i4s("undf_w3"), r.i4("map_w3") + c * ndf_w3,
        ndf_2d, r.i4s("undf_ads1_trop_level"), r.i4("map_ads1_trop_level") + c * ndf_2d,
        ndf_mode, r.i4s("undf_a2_ar_mx_ro_ao"), r.i4("map_a2_ar_mx_ro_ao") + c * ndf_mode,
        ndf_rsw, r.i4s("undf_a3_ar_sw_an_ao"), r.i4("map_a3_ar_sw_an_ao") + c * ndf_rsw,
        ndf_rlw, r.i4s("undf_a4_ar_lw_an_ao"), r.i4("map_a4_ar_lw_an_ao") + c * ndf_rlw,
        ndf_aod, r.i4s("undf_a5_ad_ua_at_sl"), r.i4("map_a5_ad_ua_at_sl") + c * ndf_aod);
  }
}

}  // namespace

LFRIC_KCAP_KERNEL("radaer", run);

}  // namespace lfric::physics
