// umprintmgr (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/umprintmgr.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"

namespace lfric::physics {

// umprint (umprintmgr.f90 lines 50-68)
void umprint(std::string line, int* level_p, int* pe_p, std::string src, std::string model, std::string usrprefix, std::string hangindent, lg* stderrortoo_p) {
  // the message goes to LFRic's log only (log_event), which the port does not reproduce
  (void)line; (void)level_p; (void)pe_p; (void)src; (void)model; (void)usrprefix; (void)hangindent; (void)stderrortoo_p;
}

}  // namespace lfric::physics
