// asad_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/asad_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"

namespace lfric::physics::uk {

// asad_mod_pre_setup_init (asad_mod.f90 lines 382-417)
void asad_mod_pre_setup_init() {
  using asad_mod::jpctr;
  using asad_mod::jpspec;
  using asad_mod::jpro2;
  using asad_mod::jpcspf;
  using asad_mod::nodd;
  using asad_mod::nltrf;
  using asad_mod::nltr3;
  using asad_mod::nlnaro2;
  using asad_mod::nlfro2;
  using asad_mod::advt;
  using asad_mod::nadvt;
  using asad_mod::family;
  using asad_mod::speci;
  using asad_mod::spro2;
  using asad_mod::specf;
  using asad_mod::ctype;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_MOD_PRE_SETUP_INIT";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ((!nodd.allocated())) nodd = A1<int>(1, jpspec);
  if ((!nltrf.allocated())) nltrf = A1<int>(1, jpcspf);
  if ((!nltr3.allocated())) nltr3 = A1<int>(1, jpcspf);
  if ((!nlnaro2.allocated())) nlnaro2 = A1<int>(1, jpro2);
  if ((!nlfro2.allocated())) nlfro2 = A1<int>(1, jpro2);
  if ((!advt.allocated())) advt = A1<std::string>(1, jpctr);
  if ((!nadvt.allocated())) nadvt = A1<std::string>(1, (jpspec - jpctr));
  if ((!spro2.allocated())) spro2 = A1<std::string>(1, jpro2);
  if ((!specf.allocated())) specf = A1<std::string>(1, jpcspf);
  if ((!family.allocated())) family = A1<std::string>(1, jpspec);
  if ((!speci.allocated())) speci = A1<std::string>(1, jpspec);
  if ((!ctype.allocated())) ctype = A1<std::string>(1, jpspec);
  return;
}

}  // namespace lfric::physics::uk
