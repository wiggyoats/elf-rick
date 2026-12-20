// ukca_check_md_nd (UKCA)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_check_md_nd(int nbox, std::string process, double* nd_p, double* md_p, double* mdt_p);

}  // namespace lfric::physics::uk
