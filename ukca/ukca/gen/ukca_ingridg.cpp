// ukca_ingridg (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_ingridg.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// ukca_ingridg (ukca_ingridg.f90 lines 47-107)
void ukca_ingridg(int nbins, double mbsmall, double mblarge, double* mbmid_p, double* mblo_p, double* mbhi_p) {
  V1<double> mbmid{mbmid_p, 1};
  V1<double> mblo{mblo_p, 1};
  V1<double> mbhi{mbhi_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_INGRIDG";
  [[maybe_unused]] int jv = uninit_value<int>();
  [[maybe_unused]] double lgmrange = uninit_value<double>();
  [[maybe_unused]] double lgmgrid = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  lgmrange = (std::log(mblarge) - std::log(mbsmall));
  { const int _e1 = (nbins + 1);
  for (jv = 1; jv <= _e1; ++jv) {
    lgmgrid = (std::log(mbsmall) + ((lgmrange * static_cast<double>((jv - 1))) / static_cast<double>(nbins)));
    if ((jv < ((nbins + 1)))) mblo(jv) = std::exp(lgmgrid);
    if ((jv > 1)) mbhi((jv - 1)) = std::exp(lgmgrid);
  } }
  { const int _e2 = nbins;
  for (jv = 1; jv <= _e2; ++jv) {
    mbmid(jv) = std::exp((0.5 * std::log((mblo(jv) * mbhi(jv)))));
  } }
  return;
}

}  // namespace lfric::physics::uk
