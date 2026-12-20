// lw_mts_kernel_mod (Fortran lines 98-196). Updates the model-timestep LW fluxes from
// the radiation-timestep fluxes: a copy on radiation timesteps, else the "bones"
// grey-emissivity surface-temperature correction; then the level-0 (theta increment)
// scaling by exner.
#include "interfaces/socrates_interface/kernel/lw_mts.hpp"

#include "interfaces/jules_interface/modules/jules_control_init_mod.hpp"
#include "support/kcap.hpp"
#include "socrates/bones.hpp"

namespace lfric::physics {

void lw_mts_code(int32_t nlayers, int32_t n_profile,
                 double* lw_heating_rate, double* lw_down_surf, double* lw_up_surf, double* lw_up_toa,
                 double* lw_up_tile,
                 const double* lw_heating_rate_rts, const double* lw_down_surf_rts,
                 const double* lw_up_surf_rts, const double* lw_up_toa_rts, const double* lw_up_tile_rts,
                 const double* exner_in_wth,
                 const double* tile_fraction, const double* tile_temperature,
                 const double* tile_lw_grey_albedo,
                 bool rad_this_tstep,
                 int32_t ndf_wth, int32_t /*undf_wth*/, const int32_t* map_wth,
                 int32_t ndf_2d, int32_t /*undf_2d*/, const int32_t* map_2d,
                 int32_t ndf_tile, int32_t /*undf_tile*/, const int32_t* map_tile) {
  const int n_surf_tile = jules_control_init_mod::n_surf_tile;
  auto map1 = [](const int32_t* m, int ndf, int i) { return m[std::size_t(i - 1) * ndf]; };  // map(1,i)

  const int wth_0 = map1(map_wth, ndf_wth, 1);
  const int wth_1 = wth_0 + 1;
  const int wth_last = map1(map_wth, ndf_wth, 1) + n_profile * (nlayers + 1) - 1;
  const int tile_1 = map1(map_tile, ndf_tile, 1);
  const int tile_last = tile_1 + n_profile * n_surf_tile - 1;
  const int twod_1 = map1(map_2d, ndf_2d, 1);
  const int twod_last = twod_1 + n_profile - 1;

  if (rad_this_tstep) {
    // No corrections needed for the model timestep
    for (int j = wth_0; j <= wth_last; ++j) lw_heating_rate[j - 1] = lw_heating_rate_rts[j - 1];
    for (int j = twod_1; j <= twod_last; ++j) {
      lw_down_surf[j - 1] = lw_down_surf_rts[j - 1];
      lw_up_surf[j - 1] = lw_up_surf_rts[j - 1];
      lw_up_toa[j - 1] = lw_up_toa_rts[j - 1];
    }
    for (int j = tile_1; j <= tile_last; ++j) lw_up_tile[j - 1] = lw_up_tile_rts[j - 1];
  } else {
    // Not a radiation timestep: apply the grey-emissivity correction
    bones_grey_emis_1d(n_profile, nlayers, nlayers + 1, n_surf_tile, true,
                       tile_lw_grey_albedo + (tile_1 - 1), tile_fraction + (tile_1 - 1),
                       tile_temperature + (tile_1 - 1),
                       lw_heating_rate_rts + (wth_1 - 1), lw_heating_rate + (wth_1 - 1),
                       lw_down_surf_rts + (twod_1 - 1), lw_down_surf + (twod_1 - 1),
                       lw_up_surf_rts + (twod_1 - 1), lw_up_surf + (twod_1 - 1),
                       lw_up_toa_rts + (twod_1 - 1), lw_up_toa + (twod_1 - 1),
                       lw_up_tile + (tile_1 - 1));
  }

  // Set level 0 increment such that the theta increment equals level 1
  for (int k = wth_0; k <= wth_last; k += nlayers + 1)
    lw_heating_rate[k - 1] = lw_heating_rate[(k + 1) - 1] * exner_in_wth[k - 1] / exner_in_wth[(k + 1) - 1];
}

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  jules_control_init_mod::init(ctx.config);
  lw_mts_code(r.i4s("nlayers_lw_heating_rate"), r.i4s("ncell_2d_no_halos"),
              r.r8("lw_heating_rate_data"), r.r8("lw_down_surf_data"), r.r8("lw_up_surf_data"),
              r.r8("lw_up_toa_data"), r.r8("lw_up_tile_data"),
              r.r8("lw_heating_rate_rts_data"), r.r8("lw_down_surf_rts_data"),
              r.r8("lw_up_surf_rts_data"), r.r8("lw_up_toa_rts_data"), r.r8("lw_up_tile_rts_data"),
              r.r8("exner_in_wth_data"), r.r8("tile_fraction_data"), r.r8("tile_temperature_data"),
              r.r8("tile_lw_grey_albedo_data"),
              r.l4s("rad_this_tstep"),
              r.i4s("ndf_wtheta"), r.i4s("undf_wtheta"), r.i4("map_wtheta"),
              r.i4s("ndf_ads1_lw_down_surf"), r.i4s("undf_ads1_lw_down_surf"), r.i4("map_ads1_lw_down_surf"),
              r.i4s("ndf_ads2_lw_up_tile"), r.i4s("undf_ads2_lw_up_tile"), r.i4("map_ads2_lw_up_tile"));
}

}  // namespace

LFRIC_KCAP_KERNEL("lw_mts", run);

}  // namespace lfric::physics
