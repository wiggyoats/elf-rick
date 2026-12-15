// fastjx_extral (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/fastjx_extral.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// fastjx_extral (fastjx_extral.f90 lines 92-200)
void fastjx_extral(double* dtaux_p, int l1x, int l2x, int nx, int jtaumx, double atau, double atau0, int* jxtra_p) {
  V1<double> dtaux{dtaux_p, 1};
  V1<int> jxtra{jxtra_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "FASTJX_EXTRAL";
  [[maybe_unused]] int jtotl = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int l2 = uninit_value<int>();
  [[maybe_unused]] A1<double> ttau(1, (l2x + 1));
  [[maybe_unused]] double dtauj = uninit_value<double>();
  [[maybe_unused]] double atauln = uninit_value<double>();
  [[maybe_unused]] double ataum = uninit_value<double>();
  [[maybe_unused]] double ataun1 = uninit_value<double>();
  [[maybe_unused]] int errcode = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  for (int _i1 = 1; _i1 <= (l2x + 1); ++_i1)
    ttau(_i1) = 0.0e0;
  for (int _i2 = 1; _i2 <= (l2x + 1); ++_i2)
    jxtra(_i2) = 0;
  atauln = std::log(atau);
  ttau((l2x + 1)) = 0.0e0;
  { const int _e3 = 1; const int _s4 = (-1);
  for (l2 = l2x; _s4 > 0 ? l2 <= _e3 : l2 >= _e3; l2 += _s4) {
    l = (((l2 + 1)) / 2);
    dtauj = (0.5e0 * dtaux(l));
    ttau(l2) = (ttau((l2 + 1)) + dtauj);
    if ((ttau(l2) < atau0)) {
      jxtra(l2) = 0;
    } else {
      ataum = fmax2(atau0, ttau((l2 + 1)));
      ataun1 = (std::log((ttau(l2) / ataum)) / atauln);
      jxtra(l2) = std::min<int>(jtaumx, std::max<int>(0, static_cast<int>((ataun1 - 0.5e0))));
    }
  } }
  jtotl = (l2x + 2);
  { const int _e5 = 1; const int _s6 = (-1);
  for (l2 = l2x; _s6 > 0 ? l2 <= _e5 : l2 >= _e5; l2 += _s6) {
    jtotl = (jtotl + jxtra(l2));
    if ((jtotl > (nx / 2))) {
      throw std::runtime_error("fastjx_extral: lines 184-194 not ported (not run in the BOMEX reference)");
    }
  } }
  return;
}

}  // namespace lfric::physics::uk
