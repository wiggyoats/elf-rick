// illuminate_kernel_mod: illumination of the atmosphere by the star (cos zenith angle, lit fraction).
#include "interfaces/socrates_interface/kernel/illuminate.hpp"

#include <stdexcept>

#include "support/column_chunks.hpp"
#include "support/kcap.hpp"
#include "socrates/illumination/socrates_illuminate.hpp"
#include "science/physics_schemes/um/modules/cosp_config_mod.hpp"
#include "science/physics_schemes/um/modules/orbit_config_mod.hpp"
#include "science/physics_schemes/um/modules/radiation_config_mod.hpp"
#include "science/physics_schemes/um/modules/star_config_mod.hpp"

namespace lfric::physics {

void illuminate_code(int32_t /*nlayers*/, double* cos_zenith_angle, double* lit_fraction,
                     double* cos_zenith_angle_rts, double* lit_fraction_rts, double* lit_fraction_cosp,
                     double* stellar_irradiance_rts, double* sin_stellar_declination_rts,
                     double* stellar_eqn_of_time_rts, double* orographic_correction_rts,
                     const double* slope_angle, const double* slope_aspect,
                     const double* horizon_angle, const double* horizon_aspect, const double* latitude,
                     const double* longitude, int32_t timestep, double dt, int32_t current_year,
                     int32_t day_of_year, double second_of_day, int32_t /*ndf_2d*/, int32_t /*undf_2d*/,
                     const int32_t* map_2d, int32_t, int32_t, const int32_t* map_h_ang, int32_t, int32_t,
                     const int32_t* map_h_asp) {
  using namespace radiation_config_mod;
  namespace soc = socrates;
  const int n_profile = 1;
  const int m = map_2d[0] - 1;  // map_2d(1) as a 0-based index

  // Set orbital elements
  int i_elements;
  if (orbit_config_mod::elements == "user") i_elements = soc::ip_elements_user;
  else if (orbit_config_mod::elements == "earth_fixed") i_elements = soc::ip_elements_earth_fixed;
  else if (orbit_config_mod::elements == "earth_secular_variation")
    i_elements = soc::ip_elements_earth_secular_variation;
  else i_elements = soc::ip_elements_earth_fixed;

  // Set motion of sun across the sky
  int i_spin;
  if (orbit_config_mod::spin == "user") i_spin = soc::ip_spin_user;
  else if (orbit_config_mod::spin == "earth_day") i_spin = soc::ip_spin_earth_day;
  else if (orbit_config_mod::spin == "fixed_sun") i_spin = soc::ip_spin_fixed_sun;
  else i_spin = soc::ip_spin_earth_day;

  // Orographic correction
  bool l_slope, l_shading;
  int n_horizon_angle = 0, n_horizon_layer = 0;
  if (topography == "horizon") {
    l_slope = true;
    l_shading = true;
    n_horizon_angle = n_horiz_ang;
    n_horizon_layer = n_horiz_layer;
  } else if (topography == "slope") {
    l_slope = true;
    l_shading = false;
  } else {
    l_slope = false;
    l_shading = false;
  }

  if ((timestep - 1) % n_radstep == 0) {
    // Calculate parameters for external illumination of the atmosphere over the radiation timestep
    soc::IlluminateArgs a;
    a.l_stellar_position = true;
    a.l_stellar_angle = true;
    a.l_slope = l_slope;
    a.l_shading = l_shading;
    a.has_slope_flags = true;
    a.n_profile = n_profile;
    a.i_elements = i_elements;
    a.i_spin = i_spin;
    a.year = current_year;
    a.day_of_year = day_of_year;
    a.second_of_day = second_of_day;
    a.length_of_timestep = dt * double(n_radstep);
    a.observer_lat = orbit_config_mod::observer_lat;
    a.observer_lon = orbit_config_mod::observer_lon;
    a.latitude = latitude + m;
    a.longitude = longitude + m;
    a.stellar_constant = star_config_mod::stellar_constant;
    a.has_stellar_constant = true;
    a.sin_stellar_declination = sin_stellar_declination_rts + m;
    a.stellar_eqn_of_time = stellar_eqn_of_time_rts + m;
    a.cos_zenith_angle = cos_zenith_angle_rts + m;
    a.lit_fraction = lit_fraction_rts + m;
    a.stellar_irradiance = stellar_irradiance_rts + m;
    a.orographic_correction = orographic_correction_rts + m;
    a.slope_angle = slope_angle + m;
    a.slope_aspect = slope_aspect + m;
    if (l_shading) {
      a.n_horiz_ang = n_horizon_angle;
      a.n_horiz_layer = n_horizon_layer;
      a.horizon_angle = horizon_angle + (map_h_ang[0] - 1);  // horizon_angle(map_h_ang(1):...)
      a.horizon_aspect = horizon_aspect + (map_h_asp[0] - 1);
    }
    {
      using namespace orbit_config_mod;
      a.elements = {epoch, eccentricity, eccentricity_inc, arg_periapsis, arg_periapsis_inc, obliquity,
                    obliquity_inc, semimajor_axis, semimajor_axis_inc, mean_anomaly, mean_anomaly_inc, hour_angle,
                    hour_angle_inc};
    }
    soc::illuminate(a);
  }

  if (n_radstep == 1) {
    cos_zenith_angle[m] = cos_zenith_angle_rts[m];
    lit_fraction[m] = lit_fraction_rts[m];
  } else {
    // Calculate parameters for external illumination of the atmosphere over the model timestep
    soc::IlluminateArgs a;
    a.l_stellar_angle = true;
    a.n_profile = n_profile;
    a.i_spin = i_spin;
    // (the Fortran passes no elements here, so set_orbit uses its defaults: user elements, all unset; the
    // elements do not matter for solang)
    a.elements.hour_angle_inc = orbit_config_mod::hour_angle_inc;
    a.second_of_day = second_of_day;
    a.length_of_timestep = dt;
    a.observer_lat = orbit_config_mod::observer_lat;
    a.observer_lon = orbit_config_mod::observer_lon;
    a.latitude = latitude + m;
    a.longitude = longitude + m;
    a.sin_stellar_declination = sin_stellar_declination_rts + m;
    a.stellar_eqn_of_time = stellar_eqn_of_time_rts + m;
    a.cos_zenith_angle = cos_zenith_angle + m;
    a.lit_fraction = lit_fraction + m;
    soc::illuminate(a);
  }

  if (cosp_config_mod::l_cosp) {
    // lit_fraction_cosp only feeds cosp_alg, which the port refuses to run; the other n_cosp_step values would
    // illuminate over n_cosp_step steps into cos_zenith_angle_cosp (not an argument here), so are not ported
    if (cosp_config_mod::n_cosp_step == 1) lit_fraction_cosp[m] = lit_fraction[m];
    else if (cosp_config_mod::n_cosp_step == n_radstep) lit_fraction_cosp[m] = lit_fraction_rts[m];
    else throw std::runtime_error("illuminate: n_cosp_step other than 1 or n_radstep not ported");
  }
}

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  radiation_config_mod::init_illumination(ctx.config);
  orbit_config_mod::init(ctx.config);
  star_config_mod::init(ctx.config);
  cosp_config_mod::init(ctx.config);
  const int32_t ndf = r.i4s("ndf_a1_cs_zh_ae"), nha = r.i4s("ndf_ads2_horizon_angle"),
                nhs = r.i4s("ndf_ads3_horizon_aspect");
  // The cells are independent (each writes only its own column), so they run in parallel.
  host_parallel_for("illuminate_cells", r.i4s("kcap_loop_start"), r.i4s("kcap_loop_stop") + 1, [&](const int32_t cell) {
    illuminate_code(r.i4s("nlayers_cos_zenith_angle"), r.r8("cos_zenith_angle_data"), r.r8("lit_fraction_data"),
                    r.r8("cos_zenith_angle_rts_data"), r.r8("lit_fraction_rts_data"),
                    r.r8("lit_fraction_cosp_data"), r.r8("stellar_irradiance_rts_data"),
                    r.r8("sin_stellar_declination_rts_data"), r.r8("stellar_eqn_of_time_rts_data"),
                    r.r8("orographic_correction_rts_data"), r.r8("slope_angle_data"), r.r8("slope_aspect_data"),
                    r.r8("horizon_angle_data"), r.r8("horizon_aspect_data"), r.r8("latitude_data"),
                    r.r8("longitude_data"), r.i4s("timestep"), r.r8s("dt"), r.i4s("current_year"),
                    r.i4s("day_of_year"), r.r8s("second_of_day"), ndf, r.i4s("undf_a1_cs_zh_ae"),
                    r.i4("map_a1_cs_zh_ae") + std::size_t(cell - 1) * ndf, nha,
                    r.i4s("undf_ads2_horizon_angle"), r.i4("map_ads2_horizon_angle") + std::size_t(cell - 1) * nha,
                    nhs, r.i4s("undf_ads3_horizon_aspect"),
                    r.i4("map_ads3_horizon_aspect") + std::size_t(cell - 1) * nhs);
  });
}

}  // namespace

LFRIC_KCAP_KERNEL("illuminate", run);

}  // namespace lfric::physics
