// umprintmgr (HoC boundary layer and Smith cloud), ported from the preprocessed Fortran by hoc/f2c/f2c.py
#include "science/physics_schemes/hoc/gen/umprintmgr.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"

namespace lfric::physics::hoc {

// umprint (umprintmgr.f90 lines 50-68)
void umprint(std::string line, int* level_p, int* pe_p, std::string* src_p, std::string* model_p, std::string* usrprefix_p, std::string* hangindent_p, lg* stderrortoo_p) {
}

}  // namespace lfric::physics::hoc
