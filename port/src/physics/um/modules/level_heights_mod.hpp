// Mirror of level_heights_mod (UM): eta_theta_levels(0:model_levels), the eta values of
// the extrusion (um_L85_50t_35s_85km, um_L70_61t_9s_40km; other extrusions throw).
#pragma once

#include <stdexcept>
#include <string>
#include <vector>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::level_heights_mod {

inline double eta_theta_levels[86] = {
    0.0000000E+00, 0.2352941E-03, 0.6274510E-03, 0.1176471E-02, 0.1882353E-02, 0.2745098E-02,
    0.3764706E-02, 0.4941176E-02, 0.6274510E-02, 0.7764705E-02, 0.9411764E-02, 0.1121569E-01,
    0.1317647E-01, 0.1529412E-01, 0.1756863E-01, 0.2000000E-01, 0.2258823E-01, 0.2533333E-01,
    0.2823529E-01, 0.3129411E-01, 0.3450980E-01, 0.3788235E-01, 0.4141176E-01, 0.4509804E-01,
    0.4894118E-01, 0.5294117E-01, 0.5709804E-01, 0.6141176E-01, 0.6588235E-01, 0.7050980E-01,
    0.7529411E-01, 0.8023529E-01, 0.8533333E-01, 0.9058823E-01, 0.9600001E-01, 0.1015687E+00,
    0.1072942E+00, 0.1131767E+00, 0.1192161E+00, 0.1254127E+00, 0.1317666E+00, 0.1382781E+00,
    0.1449476E+00, 0.1517757E+00, 0.1587633E+00, 0.1659115E+00, 0.1732221E+00, 0.1806969E+00,
    0.1883390E+00, 0.1961518E+00, 0.2041400E+00, 0.2123093E+00, 0.2206671E+00, 0.2292222E+00,
    0.2379856E+00, 0.2469709E+00, 0.2561942E+00, 0.2656752E+00, 0.2754372E+00, 0.2855080E+00,
    0.2959203E+00, 0.3067128E+00, 0.3179307E+00, 0.3296266E+00, 0.3418615E+00, 0.3547061E+00,
    0.3682416E+00, 0.3825613E+00, 0.3977717E+00, 0.4139944E+00, 0.4313675E+00, 0.4500474E+00,
    0.4702109E+00, 0.4920571E+00, 0.5158098E+00, 0.5417201E+00, 0.5700686E+00, 0.6011688E+00,
    0.6353697E+00, 0.6730590E+00, 0.7146671E+00, 0.7606701E+00, 0.8115944E+00, 0.8680208E+00,
    0.9305884E+00, 0.1000000E+01};

inline const double eta_theta_levels_l70[71] = {
    0.0000000E+00, 0.1250000E-03, 0.5416666E-03, 0.1125000E-02, 0.1875000E-02, 0.2791667E-02,
    0.3875000E-02, 0.5125000E-02, 0.6541667E-02, 0.8125000E-02, 0.9875000E-02, 0.1179167E-01,
    0.1387500E-01, 0.1612500E-01, 0.1854167E-01, 0.2112500E-01, 0.2387500E-01, 0.2679167E-01,
    0.2987500E-01, 0.3312500E-01, 0.3654167E-01, 0.4012500E-01, 0.4387500E-01, 0.4779167E-01,
    0.5187500E-01, 0.5612501E-01, 0.6054167E-01, 0.6512500E-01, 0.6987500E-01, 0.7479167E-01,
    0.7987500E-01, 0.8512500E-01, 0.9054167E-01, 0.9612500E-01, 0.1018750E+00, 0.1077917E+00,
    0.1138750E+00, 0.1201250E+00, 0.1265417E+00, 0.1331250E+00, 0.1398750E+00, 0.1467917E+00,
    0.1538752E+00, 0.1611287E+00, 0.1685623E+00, 0.1761954E+00, 0.1840590E+00, 0.1921980E+00,
    0.2006732E+00, 0.2095645E+00, 0.2189729E+00, 0.2290236E+00, 0.2398690E+00, 0.2516917E+00,
    0.2647077E+00, 0.2791699E+00, 0.2953717E+00, 0.3136506E+00, 0.3343919E+00, 0.3580330E+00,
    0.3850676E+00, 0.4160496E+00, 0.4515977E+00, 0.4924007E+00, 0.5392213E+00, 0.5929016E+00,
    0.6543679E+00, 0.7246365E+00, 0.8048183E+00, 0.8961251E+00, 0.1000000E+01};

// eta_theta_levels(0:model_levels) of the extrusion (um_domain_init).  Idempotent.
inline void init(const lfric::NamelistFile& nml) {
  const std::string m = nml.get_string("extrusion", "method");
  if (m == "um_L85_50t_35s_85km") return;  // the initial values
  if (m == "um_L70_61t_9s_40km") {
    for (int k = 0; k <= 70; ++k) eta_theta_levels[k] = eta_theta_levels_l70[k];
    return;
  }
  if (m == "specified_values") {  // specified_values_extrude: 0, the namelist eta_values, 1
    const int n = nml.get_int("extrusion", "number_of_layers");
    const std::vector<double> ev = nml.get_real_list("extrusion", "eta_values");
    if (n > 85 || int(ev.size()) < n - 1) throw std::runtime_error("level_heights_mod: eta_values do not fit");
    eta_theta_levels[0] = 0.0;
    for (int k = 1; k <= n - 1; ++k) eta_theta_levels[k] = ev[k - 1];
    eta_theta_levels[n] = 1.0;
    return;
  }
  throw std::runtime_error("level_heights_mod: extrusion " + m + " not ported");
}

}  // namespace lfric::physics::level_heights_mod
