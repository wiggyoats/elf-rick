// sw_mts_kernel_mod (Fortran lines 120-255). Model-timestep SW fluxes from the
// radiation-timestep fluxes: copy when radiation is every step, else the "bones"
// solar-zenith-angle correction; then the level-0 (theta increment) exner scaling.
#include "physics/kernels/sw_mts.hpp"

#include "physics/jules/modules/jules_control_init_mod.hpp"
#include "physics/kcap.hpp"
#include "physics/socrates/bones.hpp"
#include "physics/socrates/modules/radiation_config_mod_all.hpp"
#include "physics/socrates/modules/socrates_init_mod.hpp"

namespace lfric::physics {

void sw_mts_code(int32_t nlayers, int32_t n_profile,
                 double* sw_heating_rate, double* sw_down_surf, double* sw_direct_surf,
                 double* sw_down_blue_surf, double* sw_direct_blue_surf, double* sw_up_surf,
                 double* sw_up_toa, double* sw_direct_toa, double* sw_up_tile, double* sw_up_blue_tile,
                 const double* sw_heating_rate_rts, const double* sw_down_surf_rts,
                 const double* sw_direct_surf_rts, const double* sw_down_blue_surf_rts,
                 const double* sw_direct_blue_surf_rts, const double* sw_up_surf_rts,
                 const double* sw_up_toa_rts, const double* sw_direct_toa_rts, const double* sw_up_tile_rts,
                 const double* sw_up_blue_tile_rts,
                 const double* exner_in_wth, const double* cos_zenith_angle, const double* lit_fraction,
                 const double* cos_zenith_angle_rts, const double* lit_fraction_rts,
                 const double* orographic_correction_rts,
                 int32_t ndf_wth, int32_t /*undf_wth*/, const int32_t* map_wth,
                 int32_t ndf_2d, int32_t /*undf_2d*/, const int32_t* map_2d,
                 int32_t ndf_tile, int32_t /*undf_tile*/, const int32_t* map_tile) {
  using radiation_config_mod_all::l_trans_zen_correction;
  using radiation_config_mod_all::n_radstep;
  using socrates_init_mod::l_orog;
  const int n_surf_tile = jules_control_init_mod::n_surf_tile;
  auto map1 = [](const int32_t* m, int ndf, int i) { return m[std::size_t(i - 1) * ndf]; };

  const int wth_0 = map1(map_wth, ndf_wth, 1);
  const int wth_1 = wth_0 + 1;
  const int wth_last = wth_0 + n_profile * (nlayers + 1) - 1;
  const int tile_1 = map1(map_tile, ndf_tile, 1);
  const int tile_last = tile_1 + n_profile * n_surf_tile - 1;
  const int twod_1 = map1(map_2d, ndf_2d, 1);
  const int twod_last = twod_1 + n_profile - 1;

  if (n_radstep == 1) {
    // Radiation timestep equals the model timestep
    for (int j = wth_0; j <= wth_last; ++j) sw_heating_rate[j - 1] = sw_heating_rate_rts[j - 1];
    for (int j = twod_1; j <= twod_last; ++j) {
      sw_down_surf[j - 1] = sw_down_surf_rts[j - 1];
      sw_up_surf[j - 1] = sw_up_surf_rts[j - 1];
      sw_up_toa[j - 1] = sw_up_toa_rts[j - 1];
      sw_direct_surf[j - 1] = sw_direct_surf_rts[j - 1];
      sw_direct_toa[j - 1] = sw_direct_toa_rts[j - 1];
      sw_down_blue_surf[j - 1] = sw_down_blue_surf_rts[j - 1];
      sw_direct_blue_surf[j - 1] = sw_direct_blue_surf_rts[j - 1];
    }
    for (int j = tile_1; j <= tile_last; ++j) {
      sw_up_tile[j - 1] = sw_up_tile_rts[j - 1];
      sw_up_blue_tile[j - 1] = sw_up_blue_tile_rts[j - 1];
    }
  } else {
    bones_solar_1d(
        n_profile, nlayers, nlayers + 1, n_surf_tile, true,
        cos_zenith_angle_rts + (twod_1 - 1), lit_fraction_rts + (twod_1 - 1),
        cos_zenith_angle + (twod_1 - 1), lit_fraction + (twod_1 - 1), l_trans_zen_correction, l_orog,
        orographic_correction_rts + (twod_1 - 1),
        sw_heating_rate_rts + (wth_1 - 1), sw_heating_rate + (wth_1 - 1),
        sw_up_tile_rts + (tile_1 - 1), sw_up_tile + (tile_1 - 1),
        sw_up_blue_tile_rts + (tile_1 - 1), sw_up_blue_tile + (tile_1 - 1),
        sw_direct_toa_rts + (twod_1 - 1), sw_direct_toa + (twod_1 - 1),
        sw_up_toa_rts + (twod_1 - 1), sw_up_toa + (twod_1 - 1),
        sw_direct_surf_rts + (twod_1 - 1), sw_direct_surf + (twod_1 - 1),
        sw_down_surf_rts + (twod_1 - 1), sw_down_surf + (twod_1 - 1),
        sw_up_surf_rts + (twod_1 - 1), sw_up_surf + (twod_1 - 1),
        sw_direct_blue_surf_rts + (twod_1 - 1), sw_direct_blue_surf + (twod_1 - 1),
        sw_down_blue_surf_rts + (twod_1 - 1), sw_down_blue_surf + (twod_1 - 1));
  }

  for (int k = wth_0; k <= wth_last; k += nlayers + 1)
    sw_heating_rate[k - 1] = sw_heating_rate[k] * exner_in_wth[k - 1] / exner_in_wth[k];
}

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  radiation_config_mod_all::init(ctx.config);  // n_radstep, l_trans_zen_correction
  jules_control_init_mod::init(ctx.config);    // n_surf_tile
  socrates_init_mod::l_orog = false;           // flat single-column cases; orography handled elsewhere
  sw_mts_code(r.i4s("nlayers_sw_heating_rate"), r.i4s("ncell_2d_no_halos"),
              r.r8("sw_heating_rate_data"), r.r8("sw_down_surf_data"), r.r8("sw_direct_surf_data"),
              r.r8("sw_down_blue_surf_data"), r.r8("sw_direct_blue_surf_data"), r.r8("sw_up_surf_data"),
              r.r8("sw_up_toa_data"), r.r8("sw_direct_toa_data"), r.r8("sw_up_tile_data"),
              r.r8("sw_up_blue_tile_data"),
              r.r8("sw_heating_rate_rts_data"), r.r8("sw_down_surf_rts_data"),
              r.r8("sw_direct_surf_rts_data"), r.r8("sw_down_blue_surf_rts_data"),
              r.r8("sw_direct_blue_surf_rts_data"), r.r8("sw_up_surf_rts_data"),
              r.r8("sw_up_toa_rts_data"), r.r8("sw_direct_toa_rts_data"), r.r8("sw_up_tile_rts_data"),
              r.r8("sw_up_blue_tile_rts_data"),
              r.r8("exner_in_wth_data"), r.r8("cos_zenith_angle_data"), r.r8("lit_fraction_data"),
              r.r8("cos_zenith_angle_rts_data"), r.r8("lit_fraction_rts_data"),
              r.r8("orographic_correction_rts_data"),
              r.i4s("ndf_wtheta"), r.i4s("undf_wtheta"), r.i4("map_wtheta"),
              r.i4s("ndf_ads1_sw_down_surf"), r.i4s("undf_ads1_sw_down_surf"), r.i4("map_ads1_sw_down_surf"),
              r.i4s("ndf_ads2_sw_up_tile"), r.i4s("undf_ads2_sw_up_tile"), r.i4("map_ads2_sw_up_tile"));
}

}  // namespace

LFRIC_KCAP_KERNEL("sw_mts", run);

}  // namespace lfric::physics
