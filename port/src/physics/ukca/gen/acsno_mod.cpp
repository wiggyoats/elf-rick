// acsno_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/acsno_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/photol_constants_mod.hpp"

namespace lfric::physics::uk {

// acsno (acsno_mod.f90 lines 54-210)
void acsno(double angle, double p, double vc, double* ano_p) {
  const auto& pi_over_180 = photol_constants_mod::const_pi_over_180;
  V1<double> ano{ano_p, 1};
  const int jpnob = 9;
  const int jpnoz = 5;
  A1<double> band00 = mk1<double>(1, {(-1.790868e1), (-1.924701e-1), (-7.217717e-2), 5.648282e-2, 4.569175e-2, 8.353572e-3, 0.0, 0.0, 0.0});
  A1<double> zen00 = mk1<double>(1, {7836.832, (-1549.88), 114.8342, (-3.777754), 4.655696e-2});
  A1<double> band01 = mk1<double>(1, {(-1.654245e1), 5.836899e-1, 3.449436e-1, 1.700653e-1, (-3.324717e-2), (-4.952424e-2), 1.579306e-2, 1.835462e-2, 3.368125e-3});
  A1<double> zen01 = mk1<double>(1, {12975.81, (-2582.981), 192.7709, (-6.393008), 7.949835e-2});
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ACSNO";
  [[maybe_unused]] double cz0 = uninit_value<double>();
  [[maybe_unused]] double cz1 = uninit_value<double>();
  [[maybe_unused]] double sec = uninit_value<double>();
  [[maybe_unused]] double sigmae0 = uninit_value<double>();
  [[maybe_unused]] double sigmae1 = uninit_value<double>();
  [[maybe_unused]] double zlogn = uninit_value<double>();
  [[maybe_unused]] double zlogn2 = uninit_value<double>();
  [[maybe_unused]] double zlogn3 = uninit_value<double>();
  [[maybe_unused]] double zlogn4 = uninit_value<double>();
  [[maybe_unused]] double zlogp = uninit_value<double>();
  [[maybe_unused]] double zlogp2 = uninit_value<double>();
  [[maybe_unused]] double zlogp3 = uninit_value<double>();
  [[maybe_unused]] double zlogp4 = uninit_value<double>();
  [[maybe_unused]] double zlogp5 = uninit_value<double>();
  [[maybe_unused]] double zlogp6 = uninit_value<double>();
  [[maybe_unused]] double zlogp7 = uninit_value<double>();
  [[maybe_unused]] double zlogp8 = uninit_value<double>();
  [[maybe_unused]] double c00 = uninit_value<double>();
  [[maybe_unused]] double c01 = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  for (int _i1 = 49; _i1 <= 50; ++_i1)
    ano(_i1) = 0.0;
  for (int _i2 = 54; _i2 <= 55; ++_i2)
    ano(_i2) = 0.0;
  if ((((p <= 50.0)) && ((angle <= ((84.0 * pi_over_180)))))) {
    zlogp = std::log10(p);
    zlogn = std::log10(vc);
    c00 = 0.0;
    c01 = 0.0;
    sec = ((1 / std::cos(angle)));
    zlogp2 = (zlogp * zlogp);
    zlogp3 = (zlogp2 * zlogp);
    zlogp4 = (zlogp3 * zlogp);
    zlogp5 = (zlogp4 * zlogp);
    zlogp6 = (zlogp5 * zlogp);
    zlogp7 = (zlogp6 * zlogp);
    zlogp8 = (zlogp7 * zlogp);
    zlogn2 = (zlogn * zlogn);
    zlogn3 = (zlogn2 * zlogn);
    zlogn4 = (zlogn3 * zlogn);
    sigmae1 = ((((((((band01(1) + (band01(2) * zlogp)) + (band01(3) * zlogp2)) + (band01(4) * zlogp3)) + (band01(5) * zlogp4)) + (band01(6) * zlogp5)) + (band01(7) * zlogp6)) + (band01(8) * zlogp7)) + (band01(9) * zlogp8));
    sigmae1 = frpow(10.0, sigmae1);
    cz1 = ((((zen01(1) + (zen01(2) * zlogn)) + (zen01(3) * zlogn2)) + (zen01(4) * zlogn3)) + (zen01(5) * zlogn4));
    c01 = frpow((sec), cz1);
    ano(49) = (sigmae1 * c01);
    ano(50) = ano(49);
    sigmae0 = (((((band00(1) + (band00(2) * zlogp)) + (band00(3) * zlogp2)) + (band00(4) * zlogp3)) + (band00(5) * zlogp4)) + (band00(6) * zlogp5));
    sigmae0 = frpow(10.0, sigmae0);
    cz0 = ((((zen00(1) + (zen00(2) * zlogn)) + (zen00(3) * zlogn2)) + (zen00(4) * zlogn3)) + (zen00(5) * zlogn4));
    c00 = frpow((sec), cz0);
    ano(54) = (sigmae0 * c00);
    ano(55) = ano(54);
  }
  return;
}

}  // namespace lfric::physics::uk
