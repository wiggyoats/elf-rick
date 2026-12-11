// asad_prls (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void asad_prls(int kl, int knspec, int* kspec_p, lg ldepem);

}  // namespace lfric::physics::uk
