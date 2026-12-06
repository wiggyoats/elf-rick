// surf_couple_implicit (JULES jules/control/shared/surf_couple_implicit_mod.f90): the implicit
// surface scheme (lsm_id = jules), for a domain with no land points and no sea ice.
#pragma once

#include "physics/jules/land_state.hpp"
#include "physics/jules/modules/jules_exp_types_mod.hpp"
#include "physics/jules/sf_diags_mod.hpp"
#include "physics/um/farray.hpp"

namespace lfric::physics {

// The arguments of surf_couple_implicit that are not members of the JULES types.
struct SurfCoupleImplicitFields {
  V2<double> rhokh, alpha1_sea, ashtf_prime_sea, rhokh_sea, z0hssi, z0mssi, chr1p5m_sice, dtstar_sea, olr, ctctq1,
      dqw1_1, dtl1_1, fqw_1, ftl_1, flandg, tstar_land, tstar_sice, rhokh_mix, ti_gb, tscrndcl_ssi, tstbtrans, rho1, f3_at_p, u_s;
  LandState* land = nullptr;
  V3<double> alpha1_sice, ashtf_prime, rhokh_sice, dtstar_sice, radnet_sice;
};

void surf_couple_implicit(bool l_correct, double r_gamma, int nsurft, int land_pts, int ssi_pts, int sice_pts,
                          int sea_pts, strnewsfdiag& sf_diag, SurfCoupleImplicitFields& f, ainfo_type& ainfo,
                          coastal_type& coast, jules_vars_type& jules_vars, fluxes_type& fluxes,
                          forcing_type& forcing, progs_type& progs);

}  // namespace lfric::physics
