// umprintmgr (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void umprint(std::string line, int* level_p, int* pe_p, std::string src, std::string model, std::string usrprefix, std::string hangindent, lg* stderrortoo_p);

}  // namespace lfric::physics
