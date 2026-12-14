// ukca_scavenging_mod (UM convection/ukca_scavenging_mod.f90): ukca_plume_scav, by hand.
//
// A tracer is scavenged only when its name's first seven characters are one of mode_names(1:topmode).
// With dust_and_clim, topmode is Ait_INS and the tracers are accumulation and coarse insoluble dust, so no
// tracer is scavenged and the routine leaves trapkp1 unchanged (ukca_calc_aqueous_6a's result is then
// unused, so it is not computed). A configuration that does scavenge a tracer stops with "not ported".
#include "physics/um/ukca_scavenging_mod.hpp"

#include <stdexcept>

#include "physics/um/modules/aerosol_config_mod.hpp"
#include "physics/um/modules/cv_run_mod.hpp"
#include "physics/um/modules/ukca_option_mod.hpp"
#include "physics/ukca/gen/ukca_scavenging_mod.hpp"

namespace lfric::physics {

namespace {
const double precip_lim = 1e-50;
const char* const mode_names[8] = {"Nuc_SOL", "Ait_SOL", "Acc_SOL", "Cor_SOL", "Ait_INS", "Acc_INS", "Cor_INS",
                                   "Sup_INS"};
constexpr int mode_ait_insol = 5;
}  // namespace

void init_ukca_plume_scav_dust_only() {
  auto& s = ukca_plume_scav_state;
  s.nm_spec_active = {"Acc_INS_N", "Acc_INS_DU", "Cor_INS_N", "Cor_INS_DU"};
  s.i_ukca_first = 1;
  s.i_ukca_last = int(s.nm_spec_active.size());
  s.topmode = mode_ait_insol;
}

void ukca_plume_scav(int ntra, int npnts, double* trapkp1_p, double* xpkp1_p, double* prekp1_p,
                     double* flxkp1_p) {
  if (aerosol_config_mod::glomap_mode == aerosol_config_mod::glomap_mode_ukca && !ukca_plume_scav_state.tracers_only) {
    uk::ukca_plume_scav(ntra, npnts, trapkp1_p, xpkp1_p, prekp1_p, flxkp1_p);
    return;
  }
  const auto& s = ukca_plume_scav_state;
  bool any_precip = false;
  for (int i = 0; i < npnts; ++i) any_precip = any_precip || prekp1_p[i] > precip_lim;
  if (!any_precip) return;
  if (cv_run_mod::i_convection_vn != cv_run_mod::i_convection_vn_6a &&
      cv_run_mod::i_convection_vn != cv_run_mod::i_cv_comorph)
    throw std::runtime_error("ukca_plume_scav: only convection 6a / comorph ported");
  for (int ktra = s.i_ukca_first; ktra <= s.i_ukca_last; ++ktra) {
    const std::string nm = (s.nm_spec_active[ktra - s.i_ukca_first] + "       ").substr(0, 7);
    for (int m = 0; m < s.topmode; ++m)
      if (nm == mode_names[m]) {
        // scavenging only removes tracer (trapkp1 stays zero where it is zero): a zero mode tracer is left as it is
        if (s.tracers_only) {
          bool zero = true;
          for (int i = 0; i < npnts; ++i) zero = zero && trapkp1_p[i + std::size_t(npnts) * std::size_t(ktra - 1)] == 0.0;
          if (zero) continue;
        }
        throw std::runtime_error("ukca_plume_scav: scavenging of mode tracer " + nm + " not ported");
      }
  }
}

}  // namespace lfric::physics

namespace lfric::physics::ukca_option_mod {

void init(const lfric::NamelistFile& nml) {
  aerosol_config_mod::init(nml);
  const bool um = nml.get_string("section_choice", "aerosol", "none") == "um";
  const bool on = (um && aerosol_config_mod::glomap_mode == aerosol_config_mod::glomap_mode_ukca) ||
                  aerosol_config_mod::glomap_mode == aerosol_config_mod::glomap_mode_dust_and_clim;
  l_ukca = l_ukca_plume_scav = on;
  if (!on) return;
  mode_aitsol_cvscav = 0.5;  // plume scavenging fraction for soluble Aitken mode aerosol
  if (aerosol_config_mod::glomap_mode != aerosol_config_mod::glomap_mode_dust_and_clim) {
    uk::ukca_mode_scavcoeff();  // full UKCA: the translated ukca_plume_scav reads its ratios
    return;
  }
  init_ukca_plume_scav_dust_only();
}

}  // namespace lfric::physics::ukca_option_mod
