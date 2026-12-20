// set_thermodynamic_kernel_mod: layer mass, heat capacity and boundary temperatures.
#include "interfaces/socrates_interface/kernel/set_thermodynamic.hpp"

#include "support/fortran.hpp"
#include "support/column_chunks.hpp"
#include "support/kcap.hpp"

namespace lfric::physics {

void set_thermodynamic_code(int32_t nlayers, const double* exner_w3, const double* exner_wtheta,
                            const double* theta_wtheta, const double* theta_w3, const double* rho_wtheta,
                            const double* dz_wtheta, const double* temperature_wth, const double* moist_mass_fac,
                            double* d_mass_wtheta, double* layer_heat_capacity_wtheta,
                            double* t_layer_boundaries, double p_zero, double kappa, double gravity, double cp,
                            int32_t, int32_t, const int32_t* map_w3, int32_t, int32_t,
                            const int32_t* map_wtheta, int32_t, int32_t, const int32_t* map_flux) {
  const int mw1 = map_wtheta[0], mw2 = map_wtheta[1], m3 = map_w3[0], mf = map_flux[0];
  d_mass_wtheta[mw1 - 1] = 0.0;
  layer_heat_capacity_wtheta[mw1 - 1] = 0.0;

  d_mass_wtheta[mw2 - 1] = rho_wtheta[mw2 - 1] * (dz_wtheta[mw2 - 1] + dz_wtheta[mw1 - 1]);
  for (int k = 2; k <= nlayers - 1; ++k)
    d_mass_wtheta[mw1 + k - 1] = rho_wtheta[mw1 + k - 1] * dz_wtheta[mw1 + k - 1];
  d_mass_wtheta[mw2 + nlayers - 2] = p_zero * frpow(exner_w3[m3 + nlayers - 2], 1.0 / kappa) / gravity;

  for (int k = 1; k <= nlayers; ++k)
    layer_heat_capacity_wtheta[mw1 + k - 1] = d_mass_wtheta[mw1 + k - 1] * cp * moist_mass_fac[mw1 + k - 1];

  t_layer_boundaries[mf - 1] = theta_wtheta[mw1 - 1] * exner_wtheta[mw1 - 1];
  for (int k = 1; k <= nlayers - 1; ++k)
    t_layer_boundaries[mf + k - 1] = theta_w3[m3 + k - 1] * exner_w3[m3 + k - 1];
  t_layer_boundaries[mf + nlayers - 1] = temperature_wth[mw1 + nlayers - 1];
}

namespace {

void run(kcap::Record& r, const kcap::Context&) {
  const int32_t ndf3 = r.i4s("ndf_w3"), ndfw = r.i4s("ndf_wtheta"), ndff = r.i4s("ndf_a1_t_lr_bs");
  // The cells are independent (each writes only its own column), so they run in parallel.
  host_parallel_for("set_thermodynamic_cells", r.i4s("kcap_loop_start"), r.i4s("kcap_loop_stop") + 1, [&](const int32_t cell) {
    set_thermodynamic_code(
        r.i4s("nlayers_exner"), r.r8("exner_data"), r.r8("exner_in_wth_data"), r.r8("theta_data"),
        r.r8("theta_in_w3_data"), r.r8("rho_in_wth_data"), r.r8("dz_in_wth_data"),
        r.r8("temperature_in_wth_data"), r.r8("moist_dyn_data"), r.r8("d_mass_data"),
        r.r8("layer_heat_capacity_data"), r.r8("t_layer_boundaries_data"), r.r8s("p_zero"), r.r8s("kappa"),
        r.r8s("gravity"), r.r8s("cp"), ndf3, r.i4s("undf_w3"), r.i4("map_w3") + std::size_t(cell - 1) * ndf3,
        ndfw, r.i4s("undf_wtheta"), r.i4("map_wtheta") + std::size_t(cell - 1) * ndfw, ndff,
        r.i4s("undf_a1_t_lr_bs"), r.i4("map_a1_t_lr_bs") + std::size_t(cell - 1) * ndff);
  });
}

}  // namespace

LFRIC_KCAP_KERNEL("set_thermodynamic", run);

}  // namespace lfric::physics
