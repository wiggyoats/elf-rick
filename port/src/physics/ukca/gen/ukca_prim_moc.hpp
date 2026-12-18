// ukca_prim_moc (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_prim_moc(int row_length, int rows, int model_levels, double* aer_emmas_p, double* aer_emnum_p, double* chla_p, double* u_scalar_10m_p, double* mass_pmoc_p);

}  // namespace lfric::physics::uk
