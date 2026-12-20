// sparm / pft_sparm / nvg_sparm (JULES jules/science/vegetation/{sparm,pft_sparm,nvg_sparm}_jls_mod.f90).
#include "physics/jules/sparm_jls.hpp"

#include <stdexcept>

#include "physics/jules/modules/dust_parameters_mod.hpp"
#include "physics/jules/modules/jules_snow_mod.hpp"
#include "physics/jules/modules/jules_surface_mod.hpp"
#include "physics/jules/modules/jules_surface_types_mod.hpp"
#include "physics/jules/modules/jules_urban_mod.hpp"
#include "physics/jules/modules/jules_vegetation_mod.hpp"
#include "physics/jules/modules/nvegparm_mod.hpp"
#include "physics/jules/modules/pftparm_mod.hpp"
#include "physics/um/modules/stochastic_physics_run_mod.hpp"

namespace lfric::physics {

namespace {
template <class T>
V1<T> column(V2<T> a, int n) {
  return {&a(a.lo1, n), a.lo1};
}
}  // namespace

// pft_sparm (pft_sparm_jls_mod)
void pft_sparm(int /*land_pts*/, int ipft, int surft_pts, V1<int> surft_index, V1<double> canht, V1<double> lai,
               V1<double> catch_, V1<double> z0) {
  const double z0_soil = 3.0e-4;  // Roughness length for soil (m).
  if (jules_vegetation_mod::l_spec_veg_z0) {
    for (int j = 1; j <= surft_pts; ++j) {
      const int l = surft_index(j);
      z0(l) = pftparm::z0v[ipft - 1];
    }
  } else {
    if (jules_vegetation_mod::l_vegdrag_pft[ipft - 1]) throw std::runtime_error("pft_sparm: l_vegdrag_pft (can_drag_z0) not ported");
    for (int j = 1; j <= surft_pts; ++j) {
      const int l = surft_index(j);
      z0(l) = pftparm::dz0v_dh[ipft - 1] * canht(l);
    }
  }
  for (int j = 1; j <= surft_pts; ++j) {
    const int l = surft_index(j);
    if (z0(l) < z0_soil) z0(l) = z0_soil;
    catch_(l) = pftparm::catch0[ipft - 1] + pftparm::dcatch_dlai[ipft - 1] * lai(l);
  }
}

// nvg_sparm (nvg_sparm_jls_mod)
void nvg_sparm(int /*land_pts*/, V1<int> surft_pts, V2<int> surft_index, V1<double> z0m_soil_gb,
               V1<double> ztm_gb, V2<double> catch_t, V2<double> z0_t) {
  using jules_surface_types_mod::npft;
  using jules_surface_types_mod::ntype;
  using jules_surface_types_mod::soil;
  const bool l_moruses = jules_urban_mod::l_moruses;

  for (int n = npft + 1; n <= ntype; ++n)
    for (int j = 1; j <= surft_pts(n); ++j) {
      const int l = surft_index(j, n);
      catch_t(l, n) = nvegparm::catch_nvg[n - npft - 1];
    }
  for (int n = npft + 1; n <= ntype; ++n)
    if (nvegparm::l_z0_nvg[n - npft - 1])
      for (int j = 1; j <= surft_pts(n); ++j) {
        const int l = surft_index(j, n);
        z0_t(l, n) = nvegparm::z0_nvg[n - npft - 1];
      }
  if (jules_surface_mod::l_vary_z0m_soil) {
    const int n = soil;
    for (int j = 1; j <= surft_pts(n); ++j) {
      const int l = surft_index(j, n);
      z0_t(l, n) = z0m_soil_gb(l);
    }
  }
  if (l_moruses) {  // MORUSES: canyon and roof roughness length
    const int n = jules_surface_types_mod::urban_canyon;
    for (int j = 1; j <= surft_pts(n); ++j) {
      const int l = surft_index(j, n);
      z0_t(l, n) = ztm_gb(l);
      z0_t(l, jules_surface_types_mod::urban_roof) = ztm_gb(l);
    }
  }
  dust_parameters_mod::z0_soil = nvegparm::z0_nvg[soil - npft - 1];
}

// sparm (sparm_jls_mod)
void sparm(int land_pts, int nsurft, V1<int> surft_pts, V2<int> surft_index, V2<double> /*frac_surft*/,
           V2<double> canht_pft, V2<double> lai_pft, V1<double> z0m_soil_gb, V2<double> catch_snow_surft,
           V2<double> catch_surft, V2<double> z0_surft, V2<double> /*z0h_bare_surft*/, V1<double> ztm_gb) {
  (void)nsurft;
  using jules_surface_types_mod::npft;
  if (jules_surface_mod::l_aggregate) throw std::runtime_error("sparm: l_aggregate not ported");

  for (int n = 1; n <= npft; ++n)
    pft_sparm(land_pts, n, surft_pts(n), column(surft_index, n), column(canht_pft, n), column(lai_pft, n),
              column(catch_surft, n), column(z0_surft, n));

  if (jules_vegetation_mod::can_model == 4) {
    for (int n = 1; n <= npft; ++n) {
      const bool cansnow = n <= int(jules_snow_mod::cansnowtile.size()) && jules_snow_mod::cansnowtile[n - 1];
      if (cansnow)
        for (int j = 1; j <= surft_pts(n); ++j) {
          const int l = surft_index(j, n);
          catch_snow_surft(l, n) = jules_snow_mod::snowloadlai * lai_pft(l, n);
        }
    }
  }

  nvg_sparm(land_pts, surft_pts, surft_index, z0m_soil_gb, ztm_gb, catch_surft, z0_surft);

  // the random-parameter (RP2b) perturbations, on every land point
  namespace rp = stochastic_physics_run_mod;
  if (rp::l_rp2 && rp::i_rp_scheme == rp::i_rp2b) {
    if (jules_vegetation_mod::l_spec_veg_z0)
      for (int i = 1; i <= npft; ++i)
        for (int l = 1; l <= land_pts; ++l) z0_surft(l, i) = rp::z0v_rp[i - 1];
    const int soil = jules_surface_types_mod::soil;
    for (int l = 1; l <= land_pts; ++l) z0_surft(l, soil) = rp::z0_soil_rp[rp::rp_idx - 1];
    if (jules_urban_mod::l_moruses) throw std::runtime_error("sparm: random parameters with MORUSES not ported");
  }
}

}  // namespace lfric::physics
