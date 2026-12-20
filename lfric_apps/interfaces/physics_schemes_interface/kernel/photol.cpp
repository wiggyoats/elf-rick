// photol_kernel_mod (FastJX photolysis, DOMAIN kernel), calc_albedo_kernel_mod and msat_kernel_mod: the kernels
// aerosol_ukca_alg runs on a chemistry time step before the UKCA kernel (invoke_8, invoke_9). photol_code is the
// translation in ukca/gen (photol_kernel_mod); the other two are small enough to write by hand.
#include <algorithm>
#include <cmath>

#include "support/fortran.hpp"
#include "interfaces/jules_interface/modules/jules_control_init_mod.hpp"
#include "support/kcap.hpp"
#include "interfaces/physics_schemes_interface/ukca/gen/photol_kernel_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/um_ukca_init.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"

namespace lfric::physics {

namespace {

void run_photol(kcap::Record& r, const kcap::Context& ctx) {
  const int ncells = r.i4s("ncell_2d_no_halos");
  uk::um_ukca_init(ctx.config, ncells, ctx.config.get_real("timestepping", "dt"));
  nlsizes_namelist_mod::row_length = ncells;
  nlsizes_namelist_mod::rows = 1;
  atm_fields_bounds_mod::set_bounds_all(ncells, 1, r.i4s("nlayers_photol_rates"));
  uk::photol_code(
      r.i4s("nlayers_photol_rates"),
      r.i4s("ncell_2d_no_halos"),
      r.r8("photol_rates_data"),
      r.i4s("current_time_year"), r.i4s("current_time_month"), r.i4s("current_time_day"), r.i4s("current_time_hour"),
      r.i4s("current_time_minute"), r.i4s("current_time_second"), r.i4s("current_time_daynum"),
      r.i4s("previous_time_hour"), r.i4s("previous_time_minute"), r.i4s("previous_time_second"),
      r.r8("o3_data"), r.r8("state_data"), r.r8("exner_in_wth_data"), r.r8("height_wth_data"), r.r8("mr_data"),
      r.r8("mr_ice_data"), r.r8("rel_humid_frac_data"), r.r8("cca_data"), r.r8("area_fraction_data"),
      r.r8("sulp_accum_data"), r.r8("sulp_aitken_data"), r.r8("aod_sulp_accum_data"), r.r8("aod_sulp_aitken_data"),
      r.r8("photol_rates_rts_jo2_data"), r.r8("photol_rates_rts_jo2b_data"), r.r8("height_w3_data"),
      r.r8("state_1_data"), r.r8("tile_fraction_data"), r.r8("latitude_w3_data"), r.r8("longitude_w3_data"),
      r.r8("sin_stellar_declination_rts_data"), r.r8("stellar_eqn_of_time_rts_data"), r.r8("conv_cloud_lwp_data"),
      r.r8("surf_albedo_data"), r.r8("cv_base_data"), r.r8("cv_top_data"),
      r.i4s("ndf_ads1_photol_rates"), r.i4s("undf_ads1_photol_rates"), r.i4("map_ads1_photol_rates"),
      r.i4s("ndf_wtheta"), r.i4s("undf_wtheta"), r.i4("map_wtheta"),
      r.i4s("ndf_w3"), r.i4s("undf_w3"), r.i4("map_w3"),
      r.i4s("ndf_ads3_tile_fraction"), r.i4s("undf_ads3_tile_fraction"), r.i4("map_ads3_tile_fraction"),
      r.i4s("ndf_ads4_latitude_w3"), r.i4s("undf_ads4_latitude_w3"), r.i4("map_ads4_latitude_w3"));
}

// calc_albedo_code over the columns (one call per cell): the grid-box albedo is the upward over the downward
// shortwave flux at the surface
void run_calc_albedo(kcap::Record& r, const kcap::Context&) {
  const int nlayers = r.i4s("nlayers_surf_albedo");
  (void)nlayers;
  double* surf_albedo = r.r8("surf_albedo_data");
  const double* sw_down_surf = r.r8("sw_down_surf_data");
  const double* tile_fraction = r.r8("tile_fraction_data");
  const double* sw_up_tile = r.r8("sw_up_tile_data");
  const int ndf_2d = r.i4s("ndf_ads1_surf_albedo"), ndf_tile = r.i4s("ndf_ads2_tile_fraction");
  const int32_t* map_2d = r.i4("map_ads1_surf_albedo");
  const int32_t* map_tile = r.i4("map_ads2_tile_fraction");
  for (int c = r.i4s("kcap_loop_start") - 1; c < r.i4s("kcap_loop_stop"); ++c) {
    const int m2 = map_2d[c * ndf_2d] - 1, mt = map_tile[c * ndf_tile] - 1;
    double sw_up_gb = 0.0;
    for (int i = 1; i <= jules_control_init_mod::n_surf_tile; ++i) sw_up_gb = sw_up_gb + (tile_fraction[mt + i - 1] * sw_up_tile[mt + i - 1]);
    if (sw_down_surf[m2] > 0.0) surf_albedo[m2] = sw_up_gb / sw_down_surf[m2];
    surf_albedo[m2] = std::max(surf_albedo[m2], 0.0);
    surf_albedo[m2] = std::min(surf_albedo[m2], 0.99);
  }
}

// msat_code over the columns: the saturation mixing ratio at every level 0..nlayers (liquid water only when water_only)
void run_msat(kcap::Record& r, const kcap::Context& ctx) {
  planet_constants_mod::init(ctx.config);
  const int nlayers = r.i4s("nlayers_msat");
  double* msat = r.r8("msat_data");
  const double* exner = r.r8("exner_in_wth_data");
  const double* theta = r.r8("state_data");
  const bool water_only = r.l4s("water_only");
  const int ndf = r.i4s("ndf_ads1_msat");
  const int32_t* map = r.i4("map_ads1_msat");
  for (int c = r.i4s("kcap_loop_start") - 1; c < r.i4s("kcap_loop_stop"); ++c) {
    const int m = map[c * ndf] - 1;
    for (int k = 0; k <= nlayers; ++k) {
      const double pressure = planet_constants_mod::p_zero * frpow(exner[m + k], planet_constants_mod::recip_kappa);
      const double temperature = theta[m + k] * exner[m + k];
      if (water_only)
        qsat_wat_mix(&msat[m + k], &temperature, &pressure, 1);
      else
        qsat_mix(&msat[m + k], &temperature, &pressure, 1);
    }
  }
}

}  // namespace

LFRIC_KCAP_KERNEL("photol", run_photol);
LFRIC_KCAP_KERNEL("calc_albedo", run_calc_albedo);
LFRIC_KCAP_KERNEL("msat", run_msat);

}  // namespace lfric::physics
