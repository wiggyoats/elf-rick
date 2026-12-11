// ukca_diurnal_oxidant (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_diurnal_oxidant.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_diurnal_oxidant.hpp"

namespace lfric::physics::uk {

// dealloc_diurnal_oxidant (ukca_diurnal_oxidant.f90 lines 350-369)
void dealloc_diurnal_oxidant() {
  using ukca_diurnal_oxidant::cosza;
  using ukca_diurnal_oxidant::intcosza;
  using ukca_diurnal_oxidant::daylength1d;
  const std::string routinename = "DEALLOC_DIURNAL_OXIDANT";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if (daylength1d.allocated()) daylength1d = decltype(daylength1d)();
  if (cosza.allocated()) cosza = decltype(cosza)();
  if (intcosza.allocated()) intcosza = decltype(intcosza)();
}

}  // namespace lfric::physics::uk
