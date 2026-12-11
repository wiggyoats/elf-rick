// umprintmgr (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/umprintmgr.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// umprint (umprintmgr.f90 lines 50-68)
void umprint(std::string line, int* level_p, int* pe_p, std::string* src_p, std::string* model_p, std::string* usrprefix_p, std::string* hangindent_p, lg* stderrortoo_p) {
}

}  // namespace lfric::physics::uk
