// Port of casim/preconditioning.f90.
#include "physics/casim/preconditioning.hpp"

#include "physics/casim/mphys_parameters.hpp"
#include "physics/casim/mphys_switches.hpp"
#include "physics/casim/passive_fields.hpp"
#include "physics/casim/thresholds.hpp"

namespace lfric::physics::casim {

// preconditioner (preconditioning.f90)
void preconditioner(int ixy_inner, V2<double> qfields) {
  using mphys_switches::i_qv;
  using mphys_switches::i_ql;
  using mphys_switches::i_qr;
  using mphys_switches::i_qi;
  using mphys_switches::i_qs;
  using mphys_switches::i_qg;
  using mphys_switches::l_cfrac_casim_diag_scheme;
  using mphys_parameters::cloud_params;
  using mphys_parameters::rain_params;
  using mphys_parameters::ice_params;
  using mphys_parameters::snow_params;
  using mphys_parameters::graupel_params;
  using passive_fields::qws;
  using thresholds::thresh_tidy;
  using preconditioning::precondition;

  bool l_temp = false;

  const int ub1 = precondition.lo1 + precondition.n1 - 1;
  for (int k = ub1 - 1; k >= 1; --k) {
    // Do we have any existing hydrometeor mass?
    l_temp = false;
    if (cloud_params.l_1m) l_temp = l_temp || qfields(k, i_ql) > thresh_tidy(i_ql);
    if (rain_params.l_1m) l_temp = l_temp || qfields(k, i_qr) > thresh_tidy(i_qr);
    if (ice_params.l_1m) l_temp = l_temp || qfields(k, i_qi) > thresh_tidy(i_qi);
    if (snow_params.l_1m) l_temp = l_temp || qfields(k, i_qs) > thresh_tidy(i_qs);
    if (graupel_params.l_1m) l_temp = l_temp || qfields(k, i_qg) > thresh_tidy(i_qg);
    // Do we have supersaturation
    l_temp = l_temp || qws(k, ixy_inner) < qfields(k, i_qv);
    // Do we have something above which might fall down
    l_temp = l_temp || precondition(k + 1, ixy_inner) != 0;
    l_temp = l_temp || l_cfrac_casim_diag_scheme;
    // qsat doesn't work at very low pressures, so if qsaturation is 0.0 then don't do microphysics
    if (qws(k, ixy_inner) <= 1.0e-6) l_temp = false;
    if (qfields(k, i_qv) <= 3.0e-6) l_temp = false;

    precondition(k, ixy_inner) = l_temp;
  }
}

}  // namespace lfric::physics::casim
