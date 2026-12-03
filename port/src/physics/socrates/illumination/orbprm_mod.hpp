#pragma once

namespace lfric::physics::socrates {

// orbprm_mod: orbprm (without secular variations: l_sec_var = false, 365/366-day calendar).
void orbprm(int day, int year, bool l_sec_var, bool lcal360, double& e, double& gamph, double& oblq,
            double& mean_anomaly);

}  // namespace lfric::physics::socrates
