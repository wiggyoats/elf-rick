// The kernels of lfric_atm's stochastic physics (kernel/stph: SPT and SKEB) and
// the science kernels its algorithms call (the W0/W1 averaging and the upper
// bound), as the Fortran writes them: one column, the field arrays whole, and
// the 1-based dofmaps of the cell (map[0] is the Fortran's map(1)). Stencil
// dofmaps are (ndf, stencil cell) column-major; stencil cell 1 is the cell
// itself, then W, S, E, N for a CROSS stencil.
#pragma once

#include <cstdint>

namespace lfric::physics::stph {

// get_Pnm_star_kernel: the normalised associated Legendre functions at the
// cell's latitude, P(n, m) at offset n(n+1)/2 + m from map_sp(1), n = 0..n_max.
void get_Pnm_star_code(double* Pnm_star, const double* latitude, int32_t stph_n_max, const int32_t* map_sp,
                       const int32_t* map_2d);

// spectral_2_cs_kernel: adds the spectral coefficients' pattern (coeff*_phase(level, n_row + m), dims (dim1, *)) at
// levels stph_level_bottom..stph_level_top of fp.
void spectral_2_cs_code(double* fp, const double* longitude, const double* Pnm_star, int32_t dim1,
                        const double* coeffc_phase, const double* coeffs_phase, int32_t stph_level_bottom,
                        int32_t stph_level_top, int32_t stph_n_min, int32_t stph_n_max, const int32_t* map_hgt,
                        const int32_t* map_2d, const int32_t* map_sp);

// SPT
void spt_convection_cfl_limit_cap_code(int32_t nlayers, double* dX_conv_cfl, const double* massflux_up,
                                       const double* fp_spt, const double* pressure, int32_t spt_level_bottom,
                                       int32_t spt_level_top, double dt, const int32_t* map_wth);
void spt_levels_cap_code(int32_t nlayers, double* dX, int32_t spt_level_bottom, int32_t spt_level_top,
                         int32_t spt_level_begin_tapering_bottom, int32_t spt_level_begin_tapering_top,
                         const int32_t* map_wth);
void spt_orog_cap_code(double* dX, const double* fp_spt, const double* sd_orog, int32_t spt_level_bottom,
                       int32_t spt_level_top, double spt_orog_forcing_pattern_thresh, double spt_stddev_orog_thres,
                       const int32_t* map_wth, const int32_t* map_2d);
// (spt_mse_conservation and the levels come from the configuration in the Fortran)
void spt_saturation_cap_code(double* dtheta, double* dmv, const double* T_latest, const double* mv,
                             const double* pressure, bool spt_mse_conservation, int32_t spt_level_bottom,
                             int32_t spt_level_top, const int32_t* map_wth);
void spt_moisture_conservation_code(double* dmv, const double* mv, const double* rho_wth, const double* dz_wth,
                                    int32_t spt_level_bottom, int32_t spt_level_top, const int32_t* map_wth);

// SKEB
void skeb_conv_disp_code(double* cdisp, const double* rho, const double* diff_flux, const double* cape,
                         const double* height_wth, int32_t skeb_level_bottom, int32_t skeb_level_top, double gravity,
                         const int32_t* map_w3, const int32_t* map_wth, const int32_t* map_2d);
// map_w2_sten (ndf_w2, sten_size), map_pid_sten (1, sten_size)
void skeb_vort_div_code(double* vorticity, double* divergence, const double* u_n, int32_t map_w2_sten_size,
                        const int32_t* map_w2_sten, const double* dx_at_w2, const double* wetrho_w3,
                        const double* wetrho_wth, const double* w_in_wth, const double* rdz_w3,
                        int32_t skeb_level_bottom, int32_t skeb_level_top, const double* panel_id,
                        const int32_t* map_pid_sten, const int32_t* map_w1, const int32_t* map_w3,
                        const int32_t* map_w2, const int32_t* map_wth, const int32_t* map_pid, int32_t ndf_w2);
// map_w3_sten (1, sten_size)
void skeb_biharm_diss_code(double* ndisp, const double* vorticity, const double* divergence,
                           const int32_t* map_w3_sten, const double* dx_at_w2, int32_t skeb_level_bottom,
                           int32_t skeb_level_top, double dt, double* norm_xi, double* norm_div, bool norm_xi_flag,
                           bool norm_div_flag, const int32_t* map_w3, const int32_t* map_w1, const int32_t* map_w2);
// stencil_map (ndf, stencil_size)
void enforce_crit_code(int32_t nlayers, double* field_out, const double* field_in, int32_t stencil_size,
                       const int32_t* stencil_map, double crit, double enforce_val, int32_t level2km, int32_t ndf,
                       const int32_t* map);
void skeb_durot_code(double* du_rot_w2, const double* psif_hat, const double* dx_at_w2, int32_t skeb_level_bottom,
                     int32_t skeb_level_top, const int32_t* map_w2, const int32_t* map_w1);
// map_w3_sten (1, sten_size)
void skeb_dudiv_code(double* du_div_w2, const double* psif_hat, const int32_t* map_w3_sten, const double* dx_at_w2,
                     const double* latitude, int32_t skeb_level_bottom, int32_t skeb_level_top,
                     const int32_t* map_w2, const int32_t* map_2d);
void skeb_levels_cap_code(int32_t nlayers, double* field_out, const double* field_in, int32_t skeb_level_bottom,
                          int32_t skeb_level_top, int32_t level2km, int32_t ndf_w2, const int32_t* map_w2);

// Science kernels (sci_*_kernel_mod)
void wth_to_w0_average_code(int32_t nlayers, double* field_w0, const double* field_wth,
                            const double* rmultiplicity_w0, const int32_t* map_w0, const int32_t* map_wtheta);
void w0_to_wth_average_code(int32_t nlayers, double* field_wth, const double* field_w0, const int32_t* map_wtheta,
                            const int32_t* map_w0);
void w3_to_w1_average_code(int32_t nlayers, double* field_w1, const double* field_w3, const double* rmultiplicity_w1,
                           const int32_t* map_w1, const int32_t* map_w3);
void w1_to_w3_average_code(int32_t nlayers, double* field_w3, const double* field_w1, const int32_t* map_w3,
                           const int32_t* map_w1);
void enforce_upper_bound_code(int32_t nlayers, double* field, double upper_bound, double enforce_val, int32_t ndf,
                              const int32_t* map);

}  // namespace lfric::physics::stph
