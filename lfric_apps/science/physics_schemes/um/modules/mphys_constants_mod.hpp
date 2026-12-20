// Mirror of mphys_constants_mod (UM): cx, constp (set in um_physics_init) and the parameters used so far.
#pragma once

namespace lfric::physics::mphys_constants_mod {

constexpr double rmdi = -1073741824.0;  // -32768*32768
namespace detail {
struct RmdiArray {
  double v[201];
  RmdiArray() { for (double& x : v) x = rmdi; }
};
}  // namespace detail
// cx(1:200) = rmdi, constp(1:200) = rmdi in the Fortran; Fortran index n is [n] (element 0 unused)
inline detail::RmdiArray cx_store, constp_store;
inline double (&cx)[201] = cx_store.v;
inline double (&constp)[201] = constp_store.v;
constexpr double mp_smallnum = 2.2e-14;
constexpr double mp_one_third = 1.0 / 3.0;

// Items used by the large-scale precipitation (lspcon, lsprec_mod, ls_ppn, ...).
inline double m_ci_sav = 1.0;
inline double rho_q_veloc = 3.0e-4;
inline bool l_calc_mp_const = true;
constexpr bool l_inhomog = true;
constexpr double mprog_min = 1.0e-8;
constexpr double mprog_abs = 0.01 * mprog_min;
constexpr double tnuc = -10.00;
constexpr double acc_pref = 67.0, acc_qc = 1.15, acc_qr = 1.15;
constexpr double lsp_ei = 0.2072, lsp_fi = 0.638, lsp_eic = 6.049000e-2, lsp_fic = 8.3100e-1;
inline double x1i = 2.0e6;
inline double x1ic = 4.0e7;
constexpr double x4r = 0.00;
inline double ec_auto = 0.55;
constexpr double ntot_land = 3.0e8, ntot_sea = 1.0e8, max_drop = 375.0e6;
inline double n0_murk = rmdi, m0_murk = rmdi;
constexpr double iter_z = 3380.0;
inline double timestep_mp = rmdi;
inline double lam_evap_enh = 343.9988;
constexpr double max_as_enh = 50.0;
inline double qclmin_rime = rmdi, area_ratio_prefac = rmdi, area_ratio_expn = rmdi;

}  // namespace lfric::physics::mphys_constants_mod
