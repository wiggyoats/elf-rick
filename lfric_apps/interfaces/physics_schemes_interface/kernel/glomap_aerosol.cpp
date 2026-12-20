// glomap_aerosol_kernel_mod: the GLOMAP-mode climatology aerosol fields and the cloud droplet number
// (kernel/glomap_aerosol_kernel_mod.f90, translated by ukca/f2c into physics/ukca/gen).
#include "support/kcap.hpp"
#include "interfaces/physics_schemes_interface/ukca/gen/glomap_aerosol_kernel_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/glomap_clim_init.hpp"
#include "science/physics_schemes/um/modules/aerosol_config_mod.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  planet_constants_mod::init(ctx.config);
  aerosol_config_mod::init(ctx.config);
  cloud_inputs_mod::init_precip_cloud(ctx.config);
  uk::glomap_clim_init(ctx.config);
  const int32_t ndf = r.i4s("ndf_wtheta");
  for (int32_t cell = r.i4s("kcap_loop_start"); cell <= r.i4s("kcap_loop_stop"); ++cell)
    uk::glomap_aerosol_code(r.i4s("nlayers_theta_in_wth"), r.l4s("rad_this_tstep"),
                        r.r8("theta_in_wth_data"),
                        r.r8("exner_in_wth_data"),
                        r.r8("cf_bulk_aero_data"),
                        r.r8("cf_liquid_aero_data"),
                        r.r8("mr_n_data"),
                        r.r8("mr_ice_data"),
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
                        r.r8("cloud_drop_no_conc_aero_data"),
                        ndf, r.i4s("undf_wtheta"), r.i4("map_wtheta") + std::size_t(cell - 1) * ndf);
}

}  // namespace

LFRIC_KCAP_KERNEL("glomap_aerosol", run);

}  // namespace lfric::physics
