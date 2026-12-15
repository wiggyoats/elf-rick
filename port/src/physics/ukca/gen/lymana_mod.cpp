// lymana_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/lymana_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_parpho_mod.hpp"

namespace lfric::physics::uk {

// lymana (lymana_mod.f90 lines 50-107)
void lymana(double* tspo2_p, double* tabj2_p, double* tabjh2o_p, double* tabjch4_p, double* quanta_p, int jo) {
  using ukca_parpho_mod::jplev;
  using ukca_parpho_mod::jpchi;
  using ukca_parpho_mod::jpchin;
  using ukca_parpho_mod::jptem;
  using ukca_parpho_mod::jpo3p;
  V2<double> tspo2{tspo2_p, 1, (jplev), 1, (jpchi)};
  V4<double> tabj2{tabj2_p, 1, (jplev), 1, (jpchi), 1, (jptem), 1, (jpo3p)};
  V4<double> tabjh2o{tabjh2o_p, 1, (jplev), 1, (jpchi), 1, (jptem), 1, (jpo3p)};
  V4<double> tabjch4{tabjch4_p, 1, (jplev), 1, (jpchi), 1, (jptem), 1, (jpo3p)};
  V1<double> quanta{quanta_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "LYMANA";
  [[maybe_unused]] double expfac = uninit_value<double>();
  [[maybe_unused]] double quly = uninit_value<double>();
  [[maybe_unused]] double siglya = uninit_value<double>();
  [[maybe_unused]] double ply = uninit_value<double>();
  [[maybe_unused]] int jc = uninit_value<int>();
  [[maybe_unused]] int jl = uninit_value<int>();
  [[maybe_unused]] int jt = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = jptem;
  for (jt = 1; jt <= _e1; ++jt) {
    { const int _e2 = (jpchin - 1);
    for (jc = 1; jc <= _e2; ++jc) {
      { const int _e3 = jplev;
      for (jl = 1; jl <= _e3; ++jl) {
        ply = tspo2(jl, jc);
        expfac = (4.17e-19 * (frpow(ply, 0.917)));
        siglya = (expfac / ply);
        quly = (quanta(1) * std::exp((-expfac)));
        tabj2(jl, jc, jt, jo) = (siglya * quly);
        tabjh2o(jl, jc, jt, jo) = ((1.40e-17 * 0.85) * quly);
        tabjch4(jl, jc, jt, jo) = ((1.37e-17 * 0.85) * quly);
      } }
    } }
  } }
  return;
}

}  // namespace lfric::physics::uk
