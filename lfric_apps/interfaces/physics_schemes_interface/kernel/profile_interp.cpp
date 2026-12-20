// profile_interp_kernel_mod: interpolate a specified profile (module data) onto the model levels.
#include "interfaces/physics_schemes_interface/kernel/profile_interp.hpp"

#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/column_chunks.hpp"
#include "support/kcap.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

void profile_interp_code(int32_t nlayers, double* field, const double* height, bool profile_extrap, int32_t ndf,
                         int32_t /*undf*/, const int32_t* map) {
  // Fortran field(kp) with kp = map(1) + k is field[kp - 1]
  double coord_lowest, coord_highest, data_at_lowest, data_at_highest;

  if (profile_heights[profile_size - 1] < profile_heights[0]) {
    coord_lowest = profile_heights[profile_size - 1];
    data_at_lowest = profile_data[profile_size - 1];
    coord_highest = profile_heights[0];
    data_at_highest = profile_data[0];
  } else {
    coord_lowest = profile_heights[0];
    data_at_lowest = profile_data[0];
    coord_highest = profile_heights[profile_size - 1];
    data_at_highest = profile_data[profile_size - 1];
  }

  const int top_df = nlayers + ndf - 2;

  if (top_df + 1 == profile_size) {
    for (int k = 0; k <= top_df; ++k) {
      const int kp = map[0] + k;
      field[kp - 1] = profile_data[k];
    }
  } else {
    for (int k = 0; k <= top_df; ++k) {
      const int kp = map[0] + k;
      const double h = height[kp - 1];
      if (h <= coord_lowest) {
        if (profile_extrap) field[kp - 1] = data_at_lowest;
      } else if (h >= coord_highest) {
        if (profile_extrap) field[kp - 1] = data_at_highest;
      } else {
        int input_pt;
        for (input_pt = 1; input_pt <= profile_size - 1; ++input_pt) {
          const double cell_check = (profile_heights[input_pt] - h) * (h - profile_heights[input_pt - 1]);
          if (cell_check >= 0.0) break;
        }
        const double interp_weight = (h - profile_heights[input_pt - 1]) /
                                     (profile_heights[input_pt] - profile_heights[input_pt - 1]);
        field[kp - 1] = (1.0 - interp_weight) * profile_data[input_pt - 1] + interp_weight * profile_data[input_pt];
      }
    }
  }
}

namespace {

// Sets the module profile as the calling algorithm of each captured call site does.
void set_profile(const kcap::Context& ctx) {
  const lfric::NamelistFile& c = ctx.config;
  auto load = [&](const std::string& group, const char* data, const char* heights, const char* size) {
    profile_size = c.get_int(group, size);
    if (profile_size == 1) throw std::runtime_error("profile_interp: profile_size == 1 uses another kernel");
    const auto d = c.get_real_list(group, data), h = c.get_real_list(group, heights);
    for (int i = 0; i < profile_size; ++i) {
      profile_data[i] = d.at(i);
      profile_heights[i] = h.at(i);
    }
  };
  // A timed profile (number_times x number_heights): the alg copies the data of the
  // single time (prof_temporal_interp otherwise) and converts heights from pressure.
  auto load_timed = [&](const std::string& group) {
    if (c.get_int(group, "number_times") != 1)
      throw std::runtime_error("profile_interp: " + group + " with several times not ported");
    const int number_heights = c.get_int(group, "number_heights");
    if (number_heights == 1) throw std::runtime_error("profile_interp: profile_size == 1 uses another kernel");
    const std::string coordinate = c.get_string(group, "coordinate");
    if (coordinate != "height" && coordinate != "pressure")
      throw std::runtime_error("profile_interp: unknown coordinate " + coordinate);
    const auto d = c.get_real_list(group, "profile_data"), h = c.get_real_list(group, "heights");
    profile_size = number_heights;
    for (int i = 0; i < profile_size; ++i) {
      profile_data[i] = d.at(i);
      profile_heights[i] = h.at(i);
    }
    if (coordinate == "pressure") {
      const double p_zero = planet_constants_mod::p_zero, kappa = planet_constants_mod::kappa;
      for (int i = 0; i < number_heights; ++i) profile_heights[i] = frpow(profile_heights[i] / p_zero, kappa);
    }
  };
  // vertadvect's w profile: the alg copies profile_data_w of the single time onto heights.
  auto load_vertadvect_w = [&]() {
    if (c.get_int("vertadvect", "number_times") != 1)
      throw std::runtime_error("profile_interp: vertadvect with several times not ported");
    const int number_heights = c.get_int("vertadvect", "number_heights");
    if (number_heights == 1) throw std::runtime_error("profile_interp: profile_size == 1 uses another kernel");
    const auto d = c.get_real_list("vertadvect", "profile_data_w"), h = c.get_real_list("vertadvect", "heights");
    profile_size = number_heights;
    for (int i = 0; i < profile_size; ++i) {
      profile_data[i] = d.at(i);
      profile_heights[i] = h.at(i);
    }
  };

  const std::string& k = ctx.key;
  if (k == "profile_interp.1")
    load("radiative_gases", "o3_profile_data", "o3_profile_heights", "o3_profile_size");  // init_radiation_fields_alg
  else if (k == "profile_interp.2") load("initial_temperature", "profile_data", "profile_heights", "profile_size");
  else if (k == "profile_interp.3") load("initial_vapour", "profile_data", "profile_heights", "profile_size");
  else if (k == "profile_interp.4") load("initial_wind", "profile_data_u", "profile_heights_uv", "profile_size_uv");
  else if (k == "profile_interp.5") load("initial_wind", "profile_data_v", "profile_heights_uv", "profile_size_uv");
  else if (k == "profile_interp.6") load("initial_wind", "profile_data_w", "profile_heights_w", "profile_size_w");
  else if (k == "profile_interp.9")
    load_timed("temp_tend_data");  // temp_tend_profile_alg
  else if (k == "profile_interp.10")
    load_timed("theta_relax");  // theta_relax_alg
  else if (k == "profile_interp.13" || k == "profile_interp.14" || k == "profile_interp.15" ||
           k == "profile_interp.16" || k == "profile_interp.17")
    load_vertadvect_w();  // vertadvect_forcing_alg (w_rholev on W3 / w_thlev on Wtheta)
  else
    throw std::runtime_error("profile_interp: call site " + k + " not ported");
}

void run(kcap::Record& r, const kcap::Context& ctx) {
  planet_constants_mod::init(ctx.config);
  set_profile(ctx);
  // argument names of this call site: nlayers, field, height, profile_extrap, ndf, undf, map
  const auto& a = ctx.args;
  const int32_t ndf = r.i4s(a[4].name);
  // The cells are independent (each writes only its own column), so they run in parallel.
  host_parallel_for("profile_interp_cells", r.i4s("kcap_loop_start"), r.i4s("kcap_loop_stop") + 1, [&](const int32_t cell) {
    profile_interp_code(r.i4s(a[0].name), r.r8(a[1].name), r.r8(a[2].name), r.l4s(a[3].name), ndf,
                        r.i4s(a[5].name), r.i4(a[6].name) + std::size_t(cell - 1) * ndf);
  });
}

}  // namespace

LFRIC_KCAP_KERNEL("profile_interp", run);

}  // namespace lfric::physics
