// Mirror of pftparm (JULES): emis_pft.
//
// The jules_pftparm namelist group is repeated once per plant functional type
// in configuration.nml; jules_pftparm_init_mod places occurrence n at the pft
// index named by its pft_name_io.
#pragma once

#include <stdexcept>
#include <string>
#include <vector>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::pftparm {

inline std::vector<double> emis_pft;
// sparm (pft_sparm_jls_mod): roughness and canopy capacity parameters
inline std::vector<double> dz0v_dh, z0v, catch0, dcatch_dlai;

// ---- added for physiol (sf_stom, leaf, leaf_limits, smc_ext, root_frac, leaf_lit, cancap, albpft) ----
// 0-based like the vectors above: element i-1 is pft i. Items absent from a &jules_pftparm group stay at
// rmdi (c3 / fsmc_mod / orient at imdi), as in the Fortran config reader (jules_pftparm_init).
inline std::vector<double> a_wl, a_ws, b_wl, eta_sl, sigl, lma, nmass, nl0, nr_nl, ns_nl, nr, nsw, hw_sw, kn, knl, kpar,
    kext, omega, omnir, alpar, alnir, can_struct_a, alpha, f0, dqcrit, g1_stomata, fd, neff, vint, vsl, tupp, tlow,
    q10_leaf, r_grow, glmin, g_leaf_0, dgl_dm, dgl_dt, tleaf_of, fsmc_of, fsmc_p0, rootd_ft, gsoil_f, psi_open,
    psi_close, dust_veg_scj;
inline std::vector<int> c3, fsmc_mod, orient;

// jules_pftparm_init for the items above (idempotent).
inline void init_physiol(const lfric::NamelistFile& nml) {
  constexpr double rmdi = -32768.0 * 32768.0;
  constexpr int imdi = -32768;
  const int npft = nml.get_int("jules_surface_types", "npft");
  std::vector<double>* const reals[] = {&a_wl, &a_ws, &b_wl, &eta_sl, &sigl, &lma, &nmass, &nl0, &nr_nl, &ns_nl, &nr,
                                        &nsw, &hw_sw, &kn, &knl, &kpar, &kext, &omega, &omnir, &alpar, &alnir,
                                        &can_struct_a, &alpha, &f0, &dqcrit, &g1_stomata, &fd, &neff, &vint, &vsl,
                                        &tupp, &tlow, &q10_leaf, &r_grow, &glmin, &g_leaf_0, &dgl_dm, &dgl_dt,
                                        &tleaf_of, &fsmc_of, &fsmc_p0, &rootd_ft, &gsoil_f, &psi_open, &psi_close, &dust_veg_scj};
  const char* const keys[] = {"a_wl_io", "a_ws_io", "b_wl_io", "eta_sl_io", "sigl_io", "lma_io", "nmass_io", "nl0_io",
                              "nr_nl_io", "ns_nl_io", "nr_io", "nsw_io", "hw_sw_io", "kn_io", "knl_io", "kpar_io",
                              "kext_io", "omega_io", "omnir_io", "alpar_io", "alnir_io", "can_struct_a_io",
                              "alpha_io", "f0_io", "dqcrit_io", "g1_stomata_io", "fd_io", "neff_io", "vint_io",
                              "vsl_io", "tupp_io", "tlow_io", "q10_leaf_io", "r_grow_io", "glmin_io", "g_leaf_0_io",
                              "dgl_dm_io", "dgl_dt_io", "tleaf_of_io", "fsmc_of_io", "fsmc_p0_io", "rootd_ft_io",
                              "gsoil_f_io", "psi_open_io", "psi_close_io", "dust_veg_scj_io"};
  static_assert(sizeof(reals) / sizeof(reals[0]) == sizeof(keys) / sizeof(keys[0]));
  for (auto* v : reals) v->assign(npft, rmdi);
  c3.assign(npft, imdi);
  fsmc_mod.assign(npft, imdi);
  orient.assign(npft, imdi);
  for (int n = 0; n < nml.group_count("jules_pftparm"); ++n) {
    const lfric::NamelistFile g = nml.instance("jules_pftparm", n);
    const std::string name = g.get_string("jules_pftparm", "pft_name_io");
    int i = 0;
    for (const char* k : {"brd_leaf", "ndl_leaf", "c3_grass", "c4_grass", "shrub"})
      if (name == k) i = nml.get_int("jules_surface_types", k);
    if (i < 1 || i > npft) throw std::runtime_error("pftparm: pft name " + name + " not recognised");
    for (std::size_t q = 0; q < sizeof(keys) / sizeof(keys[0]); ++q)
      if (g.raw("jules_pftparm", keys[q])) (*reals[q])[i - 1] = g.get_real("jules_pftparm", keys[q]);
    if (g.raw("jules_pftparm", "c3_io")) {
      const std::string s = g.get_string("jules_pftparm", "c3_io");
      if (s == "no") c3[i - 1] = 0;
      else if (s == "yes") c3[i - 1] = 1;
    }
    if (g.raw("jules_pftparm", "fsmc_mod_io")) {
      const std::string s = g.get_string("jules_pftparm", "fsmc_mod_io");
      if (s == "weight") fsmc_mod[i - 1] = 0;
      else if (s == "average") fsmc_mod[i - 1] = 1;
    }
    if (g.raw("jules_pftparm", "orient_io")) {
      const std::string s = g.get_string("jules_pftparm", "orient_io");
      if (s == "spherical") orient[i - 1] = 0;
      else if (s == "horizontal") orient[i - 1] = 1;
    }
  }
}

// emis_pft(i) from the &jules_pftparm groups; idempotent.
inline void init(const lfric::NamelistFile& nml) {
  init_physiol(nml);
  emis_pft.assign(nml.get_int("jules_surface_types", "npft"), 0.0);
  dz0v_dh.assign(emis_pft.size(), 0.0);
  z0v.assign(emis_pft.size(), 0.0);
  catch0.assign(emis_pft.size(), 0.0);
  dcatch_dlai.assign(emis_pft.size(), 0.0);
  for (int n = 0; n < nml.group_count("jules_pftparm"); ++n) {
    const lfric::NamelistFile g = nml.instance("jules_pftparm", n);
    const std::string name = g.get_string("jules_pftparm", "pft_name_io");
    int i = 0;
    for (const char* k : {"brd_leaf", "ndl_leaf", "c3_grass", "c4_grass", "shrub"})
      if (name == k) i = nml.get_int("jules_surface_types", k);
    if (i < 1 || i > int(emis_pft.size())) throw std::runtime_error("pftparm: pft name " + name + " not recognised");
    emis_pft[i - 1] = g.get_real("jules_pftparm", "emis_pft_io");
    dz0v_dh[i - 1] = g.get_real("jules_pftparm", "dz0v_dh_io");
    z0v[i - 1] = g.get_real("jules_pftparm", "z0v_io");
    catch0[i - 1] = g.get_real("jules_pftparm", "catch0_io");
    dcatch_dlai[i - 1] = g.get_real("jules_pftparm", "dcatch_dlai_io");
  }
}

}  // namespace lfric::physics::pftparm

// ---- added for infiltration_rate (HYD_A) ----
namespace lfric::physics::pftparm {
inline std::vector<double> infil_f;  // 0-based: element i-1 is pft i
// jules_pftparm_init for infil_f (idempotent): occurrence n of &jules_pftparm goes to the pft named by pft_name_io.
inline void init_infil(const lfric::NamelistFile& nml) {
  constexpr double rmdi = -32768.0 * 32768.0;
  const int npft = nml.get_int("jules_surface_types", "npft");
  infil_f.assign(npft, rmdi);
  for (int n = 0; n < nml.group_count("jules_pftparm"); ++n) {
    const lfric::NamelistFile g = nml.instance("jules_pftparm", n);
    const std::string name = g.get_string("jules_pftparm", "pft_name_io");
    int i = 0;
    for (const char* k : {"brd_leaf", "ndl_leaf", "c3_grass", "c4_grass", "shrub"})
      if (name == k) i = nml.get_int("jules_surface_types", k);
    if (i < 1 || i > npft) throw std::runtime_error("pftparm: pft name " + name + " not recognised");
    if (g.raw("jules_pftparm", "infil_f_io")) infil_f[i - 1] = g.get_real("jules_pftparm", "infil_f_io");
  }
}
}  // namespace lfric::physics::pftparm
