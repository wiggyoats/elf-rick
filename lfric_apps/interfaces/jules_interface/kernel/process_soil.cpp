// process_soil_kernel_mod: topographic saturation fit parameters, soil moisture limits, frozen/unfrozen fractions.
#include "interfaces/jules_interface/kernel/process_soil.hpp"

#include "jules/calc_fit_fsat.hpp"
#include "jules/calc_fsat_mod.hpp"
#include "jules/freeze_soil.hpp"
#include "jules/modules/jules_soil_mod.hpp"
#include <limits>

#include "support/kcap.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"

namespace lfric::physics {

namespace {
// jules_physics_init_mod: decrease_sath_cond
constexpr double decrease_sath_cond = 1.0;
}  // namespace

void process_soil_code(int32_t /*nlayers*/, const double* soil_moist_sat, const double* soil_moist_wilt,
                       const double* mean_topog_index, const double* stdev_topog_index, double* a_sat_frac,
                       double* c_sat_frac, double* a_wet_frac, double* c_wet_frac, const double* clapp_horn_b,
                       const double* soil_suction_sat, const double* soil_temperature, double* soil_moisture,
                       double* unfrozen_soil_moisture, double* frozen_soil_moisture, int32_t /*ndf_2d*/,
                       int32_t /*undf_2d*/, const int32_t* map_2d, int32_t /*ndf_soil*/, int32_t /*undf_soil*/,
                       const int32_t* map_soil) {
  const int sm_levels = nlsizes_namelist_mod::sm_levels;
  const double* dzsoil = jules_soil_mod::dzsoil;
  const double rho_water = water_constants_mod::rho_water;
  // Fortran x(map(1) + k) is x[map[0] + k - 1]
  const int m2 = map_2d[0] - 1, ms = map_soil[0] - 1;

  // Uninitialised in the Fortran (signalling NaN in the reference build); dummy is passed as unused arguments.
  const double snan = std::numeric_limits<double>::signaling_NaN();
  double fexp[1], ti_mean[1], ti_sig[1], gamtot[1], a_fsat[1], c_fsat[1], a_fwet[1], c_fwet[1], dummy[1] = {snan},
         cl_h_b[1], soil_suc_sat[1], soil_m_sat[1];
  double sthu[4], sthf[4], soil_temp[4], soil_moist[4];
  int soil_index[1];
  a_fsat[0] = c_fsat[0] = a_fwet[0] = c_fwet[0] = snan;

  if (soil_moist_sat[m2] > 0.0) {
    const int soil_pts = 1;
    soil_index[0] = 1;

    double zdepth = 0.0;
    for (int n = 1; n <= sm_levels; ++n) zdepth = zdepth + dzsoil[n - 1];

    ti_mean[0] = mean_topog_index[m2];
    ti_sig[0] = stdev_topog_index[m2];

    gamtot[0] = 0.0;
    calc_fsat(soil_pts, soil_pts, true, soil_index, ti_mean, ti_sig, dummy, dummy, gamtot, dummy, dummy);

    fexp[0] = decrease_sath_cond;
    calc_fit_fsat(soil_pts, soil_index, soil_pts, fexp, ti_mean, ti_sig, gamtot, zdepth, a_fsat, c_fsat, a_fwet,
                  c_fwet);

    a_sat_frac[m2] = a_fsat[0];
    c_sat_frac[m2] = c_fsat[0];
    a_wet_frac[m2] = a_fwet[0];
    c_wet_frac[m2] = c_fwet[0];

    // as rcf_soil_moist_chk
    for (int n = 1; n <= sm_levels; ++n) {
      const double smc_min = 0.1 * soil_moist_wilt[m2] * dzsoil[n - 1] * rho_water;
      const double smc_max = soil_moist_sat[m2] * dzsoil[n - 1] * rho_water;
      if (soil_moisture[ms + n - 1] < smc_min) {
        soil_moisture[ms + n - 1] = smc_min;
      } else if (soil_moisture[ms + n - 1] > smc_max) {
        soil_moisture[ms + n - 1] = smc_max;
      }
    }

    cl_h_b[0] = clapp_horn_b[m2];
    soil_suc_sat[0] = soil_suction_sat[m2];
    for (int n = 0; n < sm_levels; ++n) {
      soil_moist[n] = soil_moisture[ms + n];
      soil_temp[n] = soil_temperature[ms + n];
    }
    soil_m_sat[0] = soil_moist_sat[m2];
    freeze_soil(soil_pts, sm_levels, cl_h_b, dzsoil, soil_suc_sat, soil_moist, soil_temp, soil_m_sat, sthu, sthf);

    for (int n = 0; n < sm_levels; ++n) {
      unfrozen_soil_moisture[ms + n] = sthu[n];
      frozen_soil_moisture[ms + n] = sthf[n];
    }
  } else {
    a_sat_frac[m2] = 0.0;
    c_sat_frac[m2] = 0.0;
    a_wet_frac[m2] = 0.0;
    c_wet_frac[m2] = 0.0;
    for (int n = 0; n < sm_levels; ++n) {
      soil_moisture[ms + n] = 0.0;
      unfrozen_soil_moisture[ms + n] = 0.0;
      frozen_soil_moisture[ms + n] = 0.0;
    }
  }
}

namespace {

void run(kcap::Record& r, const kcap::Context& /*ctx*/) {
  const int32_t ndf2 = r.i4s("ndf_ads1_soil_moist_sat"), ndfs = r.i4s("ndf_a2_sl_te");
  for (int32_t cell = r.i4s("kcap_loop_start"); cell <= r.i4s("kcap_loop_stop"); ++cell)
    process_soil_code(r.i4s("nlayers_soil_moist_sat"), r.r8("soil_moist_sat_data"), r.r8("soil_moist_wilt_data"),
                      r.r8("mean_topog_index_data"), r.r8("stdev_topog_index_data"), r.r8("a_sat_frac_data"),
                      r.r8("c_sat_frac_data"), r.r8("a_wet_frac_data"), r.r8("c_wet_frac_data"),
                      r.r8("clapp_horn_b_data"), r.r8("soil_suction_sat_data"), r.r8("soil_temperature_data"),
                      r.r8("soil_moisture_data"), r.r8("unfrozen_soil_moisture_data"),
                      r.r8("frozen_soil_moisture_data"), ndf2, r.i4s("undf_ads1_soil_moist_sat"),
                      r.i4("map_ads1_soil_moist_sat") + std::size_t(cell - 1) * ndf2, ndfs, r.i4s("undf_a2_sl_te"),
                      r.i4("map_a2_sl_te") + std::size_t(cell - 1) * ndfs);
}

}  // namespace

LFRIC_KCAP_KERNEL("process_soil", run);

}  // namespace lfric::physics
