// The Leonard term (leonard_term_alg): the sub-filter fluxes of the
// resolved flow, as increments to the wind, the liquid-water potential
// temperature and the total water, over the boundary-layer levels. Called
// by the slow physics with the UM boundary layer.
#pragma once

#include "applications/gungho_model/gungho_model.hpp"

namespace gungho_model {

struct LeonardInputs {
  const lfric::Field *mr_v, *mr_cl, *mr_s;  // the mixing ratios at the start of the step
  const lfric::Field *theta, *u, *rho;      // the state at the start of the step
  const lfric::Field *exner_in_wth, *wetrho_in_w2, *wetrho_in_w3, *velocity_w2v;  // derived fields
  const lfric::Field* dtrdz_tq_bl;  // turbulence field
  const lfric::Field* dtrdz_fd2;    // physics constant (W2)
  // leonard_tke: the boundary-layer scheme's coefficients (bl_hoc_exp: momentum on Wtheta, heat on W3); else null
  const lfric::Field *klm_tke = nullptr, *klh_tke = nullptr;
};

// leonard_term_alg: mt_inc and thetal_inc on Wtheta, u_inc on W2.
void leonard_term(Model& model, const LeonardInputs& in, const lfric::Field& mt_inc, const lfric::Field& thetal_inc,
                  const lfric::Field& u_inc, lfric::r_def leonard_kl, bool leonard_inc_ice, int bl_levels,
                  lfric::r_def dt);

}  // namespace gungho_model
