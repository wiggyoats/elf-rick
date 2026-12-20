// Mirror of mphys_inputs_mod (UM): the run_precip items the large-scale precipitation uses, plus
// the values LFRic sets for them in um_physics_init_mod (UM microphysics, not CASIM).
#pragma once

#include <stdexcept>
#include <string>

#include "infrastructure/namelist.hpp"
#include "science/physics_schemes/um/modules/mphys_constants_mod.hpp"

namespace lfric::physics::mphys_inputs_mod {

constexpr int imdi = -32768;
constexpr int i_mcr_iter_none = 0, i_mcr_iter_niters = 1, i_mcr_iter_tstep = 2;
constexpr int no_graupel = 0, gr_orig = 1, gr_srcols = 2, gr_field_psd = 3;
constexpr int all_sed_start = 1, fall_end = 2, all_sed_end = 3, rain_sed_end = 4, warm_sed_end = 5;
constexpr int i_homog_areas = 1, i_sg_correl = 2;
constexpr bool not_generic_size_dist = false;

inline int i_mcr_iter = imdi;
inline int niters_mp = imdi;
inline int timestep_mp_in = imdi;
inline int graupel_option = imdi;
inline int sediment_loc = imdi;
inline int i_update_precfrac = imdi;
inline bool l_warm_new = false, l_psd = false, l_autoconv_murk = false, l_droplet_tpr = false;
inline bool l_mcr_arcl = false, l_mcr_qrain = false, l_rain = false, l_orograin = false, l_orogrime = false;
inline bool l_orograin_block = false, l_fsd_generator = false, l_diff_icevt = false;
inline bool l_use_sulphate_autoconv = false, l_use_seasalt_autoconv = false, l_use_bmass_autoconv = false;
inline bool l_use_ocff_autoconv = false, l_use_nitrate_autoconv = false, l_auto_debias = false;
inline bool l_subgrid_qcl_mp = false, l_ice_shape_parameter = false, l_progn_tnuc = false, l_shape_rime = false;
inline bool l_casim = false, l_het_freezing_rain = false, l_mphys_nonshallow = false, l_mcr_precfrac = false;
inline bool l_subgrid_graupel_frac = false, l_improve_precfrac_checks = false, l_proc_fluxes = false;
inline bool l_mcr_qcf2 = false, l_mcr_qgraup = false, l_no_cf = false;
using mphys_constants_mod::rmdi;
inline double x1r = rmdi, x2r = rmdi, ai = rmdi, bi = rmdi, cic_input = rmdi, dic_input = rmdi, ci_input = rmdi;
inline double di_input = rmdi, ndrop_surf = rmdi, z_surf = rmdi, c_r_correl = rmdi, aut_qc = rmdi;
inline double arcl_inhom_sc = rmdi, ar = rmdi, arc = rmdi, mp_dz_scal = rmdi, qclrime = rmdi;
inline double a_ratio_fac = rmdi, a_ratio_exp = rmdi, fcrit = rmdi, nsigmasf = rmdi, nscalesf = rmdi;
inline double wvarfac = rmdi, mp_czero = rmdi, mp_tau_lim = rmdi, heavy_rain_evap_fac = rmdi;

// The assignments of um_physics_init_mod for the items the bimodal cloud scheme needs (idempotent).
inline void init(const lfric::NamelistFile& nml) {
  ai = nml.has_group("microphysics") ? nml.get_real("microphysics", "ai") : rmdi;  // ai_in is rmdi when absent
  bi = 2.00;
  mphys_constants_mod::cx[84] = 1.0;
  mphys_constants_mod::constp[35] = 1.0;
  mp_czero = 10.0;
  mp_tau_lim = 1200.0;
  // mp_dz_scal_in stays rmdi when the &microphysics namelist omits it (microphysics_config_mod initialises it
  // to rmdi and the namelist read leaves absent items alone); only mphys_turb_gen_mixed_phase uses it.
  if (nml.get_string("section_choice", "microphysics", "none") == "um")
    mp_dz_scal = nml.raw("microphysics", "mp_dz_scal") ? nml.get_real("microphysics", "mp_dz_scal") : rmdi;
  l_casim = nml.get_logical("microphysics", "microphysics_casim", false);
}

// The rest of the UM microphysics assignments of um_physics_init_mod and check_run_precip (idempotent).
// Only the UM (not CASIM) microphysics with graupel_scheme 'none' or 'modified' is ported.
inline void init_precip(const lfric::NamelistFile& nml) {
  init(nml);
  x1r = 2.2000e-1;
  x2r = 2.2000;
  if (l_casim) throw std::runtime_error("mphys_inputs_mod: microphysics_casim not ported");
  l_mcr_qrain = true;
  l_mphys_nonshallow = true;
  l_rain = true;
  l_subgrid_qcl_mp = nml.get_logical("microphysics", "turb_gen_mixph", false);
  l_progn_tnuc = nml.get_logical("microphysics", "prog_tnuc", false);  // default .false.
  l_proc_fluxes = nml.get_logical("microphysics", "l_proc_fluxes");
  l_mcr_precfrac = nml.get_logical("microphysics", "l_mcr_precfrac");
  if (l_mcr_precfrac) {
    const std::string up = nml.get_string("microphysics", "update_precfrac_opt");
    if (up == "homog") i_update_precfrac = i_homog_areas;
    else if (up == "correl") i_update_precfrac = i_sg_correl;
    else throw std::runtime_error("mphys_inputs_mod: update_precfrac_opt " + up + " not ported");
    l_improve_precfrac_checks = nml.get_logical("microphysics", "l_improve_precfrac_checks");
  }
  const std::string gs = nml.get_string("microphysics", "graupel_scheme");
  if (gs == "none") {
    graupel_option = no_graupel;
  } else if (gs == "modified") {
    graupel_option = gr_srcols;
    l_subgrid_graupel_frac = l_mcr_precfrac;
  } else {
    throw std::runtime_error("mphys_inputs_mod: graupel_scheme " + gs + " not ported");
  }
  a_ratio_exp = nml.get_real("microphysics", "a_ratio_exp");
  a_ratio_fac = nml.get_real("microphysics", "a_ratio_fac");
  ar = 1.00;
  c_r_correl = nml.get_real("microphysics", "c_r_correl");
  ci_input = nml.get_real("microphysics", "ci_input");
  cic_input = nml.get_real("microphysics", "cic_input");
  di_input = 0.416;
  dic_input = 1.0;
  i_mcr_iter = i_mcr_iter_tstep;
  heavy_rain_evap_fac = nml.get_real("microphysics", "heavy_rain_evap_fac");
  l_diff_icevt = true;
  l_droplet_tpr = nml.get_logical("microphysics", "droplet_tpr");
  l_fsd_generator = nml.get_logical("cloud", "cld_fsd_hill");
  l_psd = true;
  l_shape_rime = nml.get_logical("microphysics", "shape_rime");
  l_warm_new = true;
  // ndrop_surf, z_surf: only used with droplet_tpr (not ported)
  qclrime = nml.get_real("microphysics", "qcl_rime");
  sediment_loc = all_sed_start;
  timestep_mp_in = 120;
  aut_qc = nml.get_real("microphysics", "aut_qc");
  l_orograin = nml.get_logical("microphysics", "orog_rain");  // the orographic items below default to rmdi / false when absent
  l_orogrime = nml.get_logical("microphysics", "orog_rime", false);  // absent: default .false.
  l_orograin_block = nml.get_logical("microphysics", "orog_block", false);
  nsigmasf = nml.raw("microphysics", "nsigmasf").has_value() ? nml.get_real("microphysics", "nsigmasf") : rmdi;
  nscalesf = nml.raw("microphysics", "nscalesf").has_value() ? nml.get_real("microphysics", "nscalesf") : rmdi;
  fcrit = nml.raw("microphysics", "fcrit").has_value() ? nml.get_real("microphysics", "fcrit") : rmdi;
  // check_run_precip
  if (!l_rain) graupel_option = no_graupel;
  l_mcr_qgraup = graupel_option != no_graupel;
}

// (added for CASIM: casim_set_dependent_switches / casim_init; Fortran defaults of mphys_inputs_mod)
// Choice for each microphysical species for CASIM
inline int casim_moments_choice = imdi;
// Activation option for CASIM (0 fixed number, 3 ukca/murk/arcl aerosol, 4 tracers)
inline int casim_iopt_act = imdi;
constexpr int fixed_number = 0, abdul_razzak_ghan = 3, arg_dust_ft = 4;
// CASIM options (values known to work with CASIM)
inline int casim_aerosol_option = 0;
inline int casim_aerosol_couple_choice = 0;
inline int casim_aerosol_process_level = 0;
constexpr double fixed_accum_sol_mass = 1.5e-9;
constexpr double fixed_accum_sol_number = 100.0e6;
constexpr double casim_max_sed_length = 120.0;
inline int casim_iopt_inuc = 1;
constexpr bool l_separate_process_rain = false;

}  // namespace lfric::physics::mphys_inputs_mod
