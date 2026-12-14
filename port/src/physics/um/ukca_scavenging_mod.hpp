// ukca_scavenging_mod (UM convection/ukca_scavenging_mod.f90): plume scavenging of UKCA aerosol tracers.
#pragma once

#include <string>
#include <vector>

namespace lfric::physics {

// The UKCA state ukca_plume_scav reads: tracer_info%i_ukca_first/last, nm_spec_active (the tracer names
// convection carries) and glomap_variables%topmode. Set by init_ukca_plume_scav (um_ukca_init's
// aerosol_ukca_dust_only_init with l_ukca_plume_scav).
struct UkcaPlumeScavState {
  int i_ukca_first = 0, i_ukca_last = -1, topmode = 0;
  std::vector<std::string> nm_spec_active;
  // StratTrop with GLOMAP-mode aerosol while UKCA's own set-up is not ported (um_ukca_init_strattrop_tracers): the
  // generated ukca_plume_scav needs UKCA's mode set-up, so the hand version runs; it scavenges only zero mode tracers
  bool tracers_only = false;
};
inline UkcaPlumeScavState ukca_plume_scav_state;

// glomap_mode dust_and_clim: the four dust tracers Acc_INS_N, Acc_INS_DU, Cor_INS_N, Cor_INS_DU, and
// topmode = mode_ait_insol (ukca_mode_duonly_2mode with l_dust_mp_ageing false).
void init_ukca_plume_scav_dust_only();

// ukca_plume_scav: trapkp1(npnts, ntra) is the parcel tracer content in layer k+1.
void ukca_plume_scav(int ntra, int npnts, double* trapkp1_p, double* xpkp1_p, double* prekp1_p, double* flxkp1_p);

}  // namespace lfric::physics
