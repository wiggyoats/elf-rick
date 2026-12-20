// umprintmgr (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void umprint(std::string line, int* level_p, int* pe_p, std::string* src_p, std::string* model_p, std::string* usrprefix_p, std::string* hangindent_p, lg* stderrortoo_p);

}  // namespace lfric::physics::uk
