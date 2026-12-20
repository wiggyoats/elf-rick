// breakup (breakup.f90)
#include "physics/casim/breakup.hpp"

#include "physics/casim/distributions.hpp"
#include "physics/casim/mphys_parameters.hpp"
#include "physics/casim/process_routines.hpp"
#include "physics/casim/thresholds.hpp"

namespace lfric::physics::casim {

// ice_breakup (breakup.f90)
void ice_breakup(int nz, V1<lg> l_Tcold, const hydro_params& params, V2<double> qfields, V2<process_rate> procs) {
  using mphys_parameters::DSbrk;
  using mphys_parameters::tau_sbrk;
  using process_routines::i_sbrk;
  using thresholds::thresh_small;
  using distributions::dist_lambda;
  using distributions::dist_mu;

  process_name iproc;
  double dnumber = uninit_value<double>();
  double num = uninit_value<double>(), mass = uninit_value<double>();
  double lam = uninit_value<double>(), mu = uninit_value<double>();
  double Dm = uninit_value<double>();

  for (int k = 1; k <= nz; ++k) {
    if (l_Tcold(k)) {
      switch (params.id) {
        case 4:  // snow
          iproc = i_sbrk;
          break;
        default:
          break;
      }

      mass = qfields(k, params.i_1m);

      if (mass > thresh_small(params.i_1m) && params.l_2m) {
        num = qfields(k, params.i_2m);
        mu = dist_mu(k, params.id);
        lam = dist_lambda(k, params.id);
        Dm = ((1.0 + params.d_x) + mu) / lam;

        if (Dm > DSbrk) {
          dnumber = (frpow(Dm / DSbrk - 1.0, params.d_x) * num) / tau_sbrk;
          procs(params.i_2m, iproc.id).column_data(k) = dnumber;
        }
      }
    }
  }
}

}  // namespace lfric::physics::casim
