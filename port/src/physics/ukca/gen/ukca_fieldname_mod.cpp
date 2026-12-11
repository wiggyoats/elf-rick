// ukca_fieldname_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_fieldname_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// is_mode_ntp (ukca_fieldname_mod.f90 lines 625-652)
lg is_mode_ntp(std::string varname) {
  lg is_mode_ntp = uninit_value<lg>();
  if ((int(std::string(varname).size()) < 8)) {
    is_mode_ntp = false;
  } else {
    if ((((((fstreq(std::string(varname), std::string("surfarea"))) || (fstreq(std::string(fsubstr(varname, 1, 7)), std::string("drydiam")))) || (fstreq(std::string(fsubstr(varname, 1, 7)), std::string("wetdiam")))) || (fstreq(std::string(fsubstr(varname, 1, 7)), std::string("aerdens")))) || (fstreq(std::string(fsubstr(varname, 1, 4)), std::string("pvol"))))) {
      is_mode_ntp = true;
    } else {
      is_mode_ntp = false;
    }
  }
  return is_mode_ntp;
  return is_mode_ntp;
}

}  // namespace lfric::physics::uk
