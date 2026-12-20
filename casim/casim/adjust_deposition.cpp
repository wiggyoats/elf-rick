// adjust_deposition (adjust_deposition.f90)
#include "physics/casim/adjust_deposition.hpp"

#include "physics/casim/distributions.hpp"
#include "physics/casim/mphys_parameters.hpp"
#include "physics/casim/process_routines.hpp"

namespace lfric::physics::casim {

// adjust_dep (adjust_deposition.f90)
void adjust_dep(int nz, V1<lg> l_Tcold, V2<process_rate> procs) {
  using mphys_parameters::DImax;
  using mphys_parameters::ice_params;
  using mphys_parameters::snow_params;
  using process_routines::i_idep;
  using process_routines::i_saut;
  using process_routines::i_sdep;
  using distributions::dist_lambda;

  double lam = uninit_value<double>(), frac = uninit_value<double>(), dmass = uninit_value<double>();

  for (int k = 1; k <= nz; ++k) {
    if (l_Tcold(k)) {
      if (procs(ice_params.i_1m, i_saut.id).column_data(k) > 0) {
        lam = dist_lambda(k, ice_params.id);
        frac = 1.0 - std::exp(-lam * DImax) * (1.0 + lam * DImax);
        dmass = frac * procs(ice_params.i_1m, i_idep.id).column_data(k);

        procs(ice_params.i_1m, i_idep.id).column_data(k) =
            procs(ice_params.i_1m, i_idep.id).column_data(k) - dmass;
        procs(snow_params.i_1m, i_sdep.id).column_data(k) =
            procs(snow_params.i_1m, i_sdep.id).column_data(k) + dmass;
      }
    }
  }
}

}  // namespace lfric::physics::casim
