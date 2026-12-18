// Mirror of stochastic_physics_run_mod (UM): the random-parameter (RP) items the
// physics reads. um_physics_init sets them from the stochastic_physics namelist
// when use_random_parameters is on (l_rp2, with the RP2b scheme), and
// stph_rp_main_alg overwrites them with the perturbed values every rp_callfreq
// seconds (setting each three-entry array to the one perturbed value, as the
// Fortran's whole-array assignment does).
#pragma once

#include <array>

namespace lfric::physics::stochastic_physics_run_mod {

inline constexpr double rmdi = -1073741824.0;
inline constexpr int n_rp = 3, npft_max = 20;
inline constexpr int rp_min_idx = 1, rp_idx = 2, rp_max_idx = 3;
inline constexpr int i_rp2 = 0, i_rp2b = 1;

// std::arrays that the translated code can also index as Fortran does, a(i) with i from 1
template <std::size_t N>
struct FArr : std::array<double, N> {
  double& operator()(int i) { return (*this)[std::size_t(i - 1)]; }
  const double& operator()(int i) const { return (*this)[std::size_t(i - 1)]; }
};
using Rp = FArr<n_rp>;
using RpPft = FArr<npft_max>;
constexpr Rp rp_unset() { return Rp{{rmdi, rmdi, rmdi}}; }
constexpr RpPft pft_unset() {
  RpPft a{};
  for (double& x : a) x = rmdi;
  return a;
}

inline bool l_rp2 = false;
inline int i_rp_scheme = -32768;  // imdi: um_physics_init sets 1 (RP2b) only with random parameters

// (index with [rp_idx - 1] etc.)
inline Rp m_ci_rp = rp_unset(), x1r_rp = rp_unset(), ndrop_surf_rp = rp_unset(), snow_fspd_rp = rp_unset(),
          ice_fspd_rp = rp_unset(), mpof_rp = rp_unset(), fxd_cld_num_rp = rp_unset(), mp_czero_rp = rp_unset(),
          par_mezcla_rp = rp_unset(), g0_rp = rp_unset(), lambda_min_rp = rp_unset(), ricrit_rp = rp_unset(),
          a_ent_1_rp = rp_unset(), g1_rp = rp_unset(), cbl_mix_fac_rp = rp_unset(), cs_rp = rp_unset(),
          zhloc_depth_fac_rp = rp_unset(), orog_drag_param_rp = rp_unset(), z0_soil_rp = rp_unset(),
          z0_urban_mult_rp = rp_unset(), z0hm_soil_rp = rp_unset();
inline double a_ent_shr_rp = rmdi, a_ent_shr_rp_max = rmdi;
// (by pft, index n - 1)
inline RpPft z0v_rp = pft_unset(), z0hm_pft_rp = pft_unset(), lai_mult_rp = pft_unset(), alnir_rp = pft_unset(),
             alpar_rp = pft_unset(), omega_rp = pft_unset(), omnir_rp = pft_unset();

}  // namespace lfric::physics::stochastic_physics_run_mod
