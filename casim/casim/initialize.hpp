// Port of casim/initialize.f90 (module initialize): public mphys_init, mphys_finalise (plus the module's
// private routines, declared here for completeness).
// mphys_init: the optional dummies (is_in ... ke_in, l_tendency) are all present in our use, so they are
// plain ints and a bool (the "default to full grid" logic of the Fortran is therefore not needed).
#pragma once

#include "physics/casim/casim_common.hpp"

namespace lfric::physics::casim {

void mphys_init(int il, int iu, int jl, int ju, int kl, int ku, int is_in, int ie_in, int js_in, int je_in,
                int ks_in, int ke_in, bool l_tendency);
void mphys_finalise();
void initialise_lookup_tables();
void check_options();
void gamma_initialize();

}  // namespace lfric::physics::casim
