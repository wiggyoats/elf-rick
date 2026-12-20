// kcap runners for lfric_atm's stochastic physics kernels (kernel/stph), run on
// calls captured from the Fortran (case glob-gal10-stph). The kernels are in
// science/physics_schemes/stph/stph_kernels.cpp. Every loop runs the cells in order, one after
// another, as the Fortran's PSy layer does: several kernels write dofs that
// neighbouring cells share (W1 edges, W2 faces), so the order decides which
// cell's value stays.
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>

#include "support/kcap.hpp"
#include "science/physics_schemes/stph/stph_kernels.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"

namespace lfric::physics::stph {

namespace {

// The cell's dofmap: map(:, cell) of a captured (ndf, ncells) map.
const int32_t* cmap(kcap::Record& r, const char* map, const char* ndf, int cell) {
  return r.i4(map) + std::size_t(cell - 1) * r.i4s(ndf);
}

// A cell's stencil dofmap, (ndf, stencil cell), from a captured (ndf, max size, ncells) one.
const int32_t* smap(kcap::Record& r, const std::string& name, int cell) {
  kcap::Array& a = r.get(name);
  return a.i4() + std::size_t(cell - 1) * a.shape[0] * a.shape[1];
}

template <class F>
void cells(kcap::Record& r, F&& f) {
  for (int cell = r.i4s("kcap_loop_start"); cell <= r.i4s("kcap_loop_stop"); ++cell) f(cell);
}

// get_Pnm_star's table, rebuilt from the 2D latitude that rand_seed's capture holds (get_latitude_fv on the 2D mesh's
// W3, as get_Pnm_star reads it), the cells in order. The table has one value too few per cell (UPSTREAM_ISSUES
// N14): each cell's last value, P(n_max, n_max), is the next cell's first, and the last cell's lies one past the
// end of the array, so the capture cannot hold it. The rebuilt table is checked against every captured value and
// gives the kernel that last one.
std::vector<double> pnm_star_table(kcap::Record& r, const kcap::Context& ctx) {
  kcap::Array& cap = r.get("pnm_star");
  const std::size_t undf = cap.count();
  std::vector<double> t(undf + 1, 0.0);
  if (ctx.dir.empty()) throw std::runtime_error("spectral_2_cs: the latitude needs the capture directory");
  kcap::Record lat = kcap::read(ctx.dir + "/rand_seed_1_in.bin");
  const double* latitude = lat.r8("latitude_data");
  const int32_t ncells = r.i4s("kcap_loop_stop");
  for (int c = 1; c <= ncells; ++c)
    get_Pnm_star_code(t.data(), latitude, r.i4s("stph_n_max"),
                      cmap(r, "map_adspc2_pnm_star", "ndf_adspc2_pnm_star", c), lat.i4("map_ads1_rand_seed") + (c - 1));
  for (std::size_t i = 0; i < undf; ++i)
    if (std::memcmp(&t[i], &cap.r8()[i], sizeof(double)) != 0)
      throw std::runtime_error("spectral_2_cs: get_Pnm_star differs from the captured table at " + std::to_string(i));
  return t;
}

void run_spectral_2_cs(kcap::Record& r, const kcap::Context& ctx) {
  const int32_t dim1 = r.i4("dims_array")[0];
  const std::vector<double> pnm = pnm_star_table(r, ctx);
  cells(r, [&](int c) {
    spectral_2_cs_code(r.r8("fp"), r.r8("longitude"), pnm.data(), dim1, r.r8("coeffc_phase"),
                       r.r8("coeffs_phase"), r.i4s("stph_level_bottom"), r.i4s("stph_level_top"), r.i4s("stph_n_min"),
                       r.i4s("stph_n_max"), cmap(r, "map_wspace", "ndf_wspace", c),
                       cmap(r, "map_adspc1_longitude", "ndf_adspc1_longitude", c),
                       cmap(r, "map_adspc2_pnm_star", "ndf_adspc2_pnm_star", c));
  });
}

void run_cfl_cap(kcap::Record& r, const kcap::Context&) {
  // (the field is dt_conv_cfl or dmv_conv_cfl, by call site)
  const std::string f = r.has("dmv_conv_cfl_data") ? "dmv_conv_cfl" : "dt_conv_cfl";
  cells(r, [&](int c) {
    spt_convection_cfl_limit_cap_code(r.i4s("nlayers_" + f), r.r8(f + "_data"), r.r8("massflux_up_data"),
                                      r.r8("fp_spt_data"), r.r8("pressure_data"), r.i4s("spt_level_bottom"),
                                      r.i4s("spt_level_top"), r.r8s("timestepping_config_mod_dt"),
                                      cmap(r, "map_wtheta", "ndf_wtheta", c));
  });
}

void run_spt_levels_cap(kcap::Record& r, const kcap::Context&) {
  const std::string f = r.has("dmv_spt_data") ? "dmv_spt" : "dtheta_spt";
  cells(r, [&](int c) {
    spt_levels_cap_code(r.i4s("nlayers_" + f), r.r8(f + "_data"), r.i4s("spt_level_bottom"), r.i4s("spt_level_top"),
                        r.i4s("spt_level_begin_tapering_bottom"), r.i4s("spt_level_begin_tapering_top"),
                        cmap(r, "map_wtheta", "ndf_wtheta", c));
  });
}

void run_spt_orog_cap(kcap::Record& r, const kcap::Context&) {
  const std::string f = r.has("dmv_spt_data") ? "dmv_spt" : "dtheta_spt";
  cells(r, [&](int c) {
    spt_orog_cap_code(r.r8(f + "_data"), r.r8("fp_spt_data"), r.r8("sd_orog_data"), r.i4s("spt_level_bottom"),
                      r.i4s("spt_level_top"), r.r8s("spt_orog_forcing_pattern_thresh"),
                      r.r8s("spt_stddev_orog_thres"), cmap(r, "map_wtheta", "ndf_wtheta", c),
                      cmap(r, "map_ads1_sd_orog", "ndf_ads1_sd_orog", c));
  });
}

void run_spt_saturation_cap(kcap::Record& r, const kcap::Context& ctx) {
  const bool mse = ctx.config.get_logical("stochastic_physics", "spt_mse_conservation", false);
  const int32_t bottom = ctx.config.get_int("stochastic_physics", "spt_level_bottom");
  const int32_t top = ctx.config.get_int("stochastic_physics", "spt_level_top");
  planet_constants_mod::init(ctx.config);
  cells(r, [&](int c) {
    spt_saturation_cap_code(r.r8("dtheta_spt_data"), r.r8("dmv_spt_data"), r.r8("t_latest_data"), r.r8("mv_data"),
                            r.r8("pressure_data"), mse, bottom, top, cmap(r, "map_wtheta", "ndf_wtheta", c));
  });
}

void run_spt_moisture_conservation(kcap::Record& r, const kcap::Context&) {
  // (spt_main_alg passes dz_wth where the kernel declares rho_wth, and rho_in_wth for dz_wth: the arguments go in
  // the order the invoke gives them)
  cells(r, [&](int c) {
    spt_moisture_conservation_code(r.r8("dmv_spt_data"), r.r8("mv_data"), r.r8("dz_wth_data"),
                                   r.r8("rho_in_wth_data"), r.i4s("spt_level_bottom"), r.i4s("spt_level_top"),
                                   cmap(r, "map_wtheta", "ndf_wtheta", c));
  });
}

void run_skeb_conv_disp(kcap::Record& r, const kcap::Context&) {
  cells(r, [&](int c) {
    skeb_conv_disp_code(r.r8("cdisp_data"), r.r8("wetrho_w3_data"), r.r8("massflux_diff_data"), r.r8("cape_data"),
                        r.r8("height_wth_data"), r.i4s("skeb_level_bottom"), r.i4s("skeb_level_top"),
                        r.r8s("gravity"), cmap(r, "map_w3", "ndf_w3", c), cmap(r, "map_wtheta", "ndf_wtheta", c),
                        cmap(r, "map_ads1_cape", "ndf_ads1_cape", c));
  });
}

void run_skeb_vort_div(kcap::Record& r, const kcap::Context&) {
  cells(r, [&](int c) {
    skeb_vort_div_code(r.r8("vorticity_data"), r.r8("divergence_data"), r.r8("u_phys_data"),
                       r.i4("u_phys_stencil_size")[c - 1], smap(r, "u_phys_stencil_dofmap", c), r.r8("dx_at_w2_data"),
                       r.r8("wetrho_w3_data"), r.r8("wetrho_wth_data"), r.r8("w_in_wth_data"), r.r8("rdz_w3_data"),
                       r.i4s("skeb_level_bottom"), r.i4s("skeb_level_top"), r.r8("panel_id_data"),
                       smap(r, "panel_id_stencil_dofmap", c), cmap(r, "map_w1", "ndf_w1", c),
                       cmap(r, "map_w3", "ndf_w3", c), cmap(r, "map_w2", "ndf_w2", c),
                       cmap(r, "map_wtheta", "ndf_wtheta", c), cmap(r, "map_ads9_panel_id", "ndf_ads9_panel_id", c),
                       r.i4s("ndf_w2"));
  });
}

void run_skeb_biharm_diss(kcap::Record& r, const kcap::Context&) {
  cells(r, [&](int c) {
    skeb_biharm_diss_code(r.r8("ndisp_data"), r.r8("vorticity_data"), r.r8("divergence_data"),
                          smap(r, "divergence_stencil_dofmap", c), r.r8("dx_at_w2_data"), r.i4s("skeb_level_bottom"),
                          r.i4s("skeb_level_top"), r.r8s("dt"), r.r8("norm_xi_data"), r.r8("norm_div_data"),
                          r.l4s("norm_xi_flag"), r.l4s("norm_div_flag"), cmap(r, "map_w3", "ndf_w3", c),
                          cmap(r, "map_w1", "ndf_w1", c), cmap(r, "map_w2", "ndf_w2", c));
  });
}

void run_enforce_crit(kcap::Record& r, const kcap::Context&) {
  // (the enforced value is the literal 0.0_r_def of skeb_main_alg)
  cells(r, [&](int c) {
    enforce_crit_code(r.i4s("nlayers_total_disp"), r.r8("total_disp_data"), r.r8("total_disp_temp_data"),
                      r.i4("total_disp_temp_stencil_size")[c - 1], smap(r, "total_disp_temp_stencil_dofmap", c),
                      r.r8s("crit_backscatter"), 0.0, r.i4s("level2km"), r.i4s("ndf_ads1_total_disp"),
                      cmap(r, "map_ads1_total_disp", "ndf_ads1_total_disp", c));
  });
}

void run_skeb_durot(kcap::Record& r, const kcap::Context&) {
  cells(r, [&](int c) {
    skeb_durot_code(r.r8("du_rot_w2_data"), r.r8("field_w1_data"), r.r8("dx_at_w2_data"), r.i4s("skeb_level_bottom"),
                    r.i4s("skeb_level_top"), cmap(r, "map_w2", "ndf_w2", c), cmap(r, "map_w1", "ndf_w1", c));
  });
}

void run_skeb_dudiv(kcap::Record& r, const kcap::Context&) {
  cells(r, [&](int c) {
    skeb_dudiv_code(r.r8("du_div_w2_data"), r.r8("psif_hat_data"), smap(r, "psif_hat_stencil_dofmap", c),
                    r.r8("dx_at_w2_data"), r.r8("latitude_data"), r.i4s("skeb_level_bottom"), r.i4s("skeb_level_top"),
                    cmap(r, "map_w2", "ndf_w2", c), cmap(r, "map_ads1_latitude", "ndf_ads1_latitude", c));
  });
}

void run_skeb_levels_cap(kcap::Record& r, const kcap::Context&) {
  // (two call sites under one key: the rotational or the divergent increment)
  const std::string f = r.has("du_rot_w2_data") ? "du_rot_w2" : "du_div_w2";
  cells(r, [&](int c) {
    skeb_levels_cap_code(r.i4s("nlayers_" + f), r.r8(f + "_data"), r.r8("field_w2_data"),
                         r.i4s("skeb_level_bottom_cap"), r.i4s("skeb_level_top"), r.i4s("level2km"), r.i4s("ndf_w2"),
                         cmap(r, "map_w2", "ndf_w2", c));
  });
}

}  // namespace

LFRIC_KCAP_KERNEL("spectral_2_cs", run_spectral_2_cs);
LFRIC_KCAP_KERNEL("spt_convection_cfl_limit_cap", run_cfl_cap);
LFRIC_KCAP_KERNEL("spt_levels_cap", run_spt_levels_cap);
LFRIC_KCAP_KERNEL("spt_orog_cap", run_spt_orog_cap);
LFRIC_KCAP_KERNEL("spt_saturation_cap", run_spt_saturation_cap);
LFRIC_KCAP_KERNEL("spt_moisture_conservation", run_spt_moisture_conservation);
LFRIC_KCAP_KERNEL("skeb_conv_disp", run_skeb_conv_disp);
LFRIC_KCAP_KERNEL("skeb_vort_div", run_skeb_vort_div);
LFRIC_KCAP_KERNEL("skeb_biharm_diss", run_skeb_biharm_diss);
LFRIC_KCAP_KERNEL("enforce_crit", run_enforce_crit);
LFRIC_KCAP_KERNEL("skeb_durot", run_skeb_durot);
LFRIC_KCAP_KERNEL("skeb_dudiv", run_skeb_dudiv);
LFRIC_KCAP_KERNEL("skeb_levels_cap", run_skeb_levels_cap);

}  // namespace lfric::physics::stph
