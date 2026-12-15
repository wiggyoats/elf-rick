// photol_config_specification_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/photol_config_specification_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/photol_constants_mod.hpp"
#include "physics/ukca/modules/ukca_error_mod.hpp"
#include "physics/ukca/modules/missing_data_mod.hpp"
#include "physics/ukca/modules/photol_config_specification_mod.hpp"

namespace lfric::physics::uk {

// init_photol_configuration (photol_config_specification_mod.f90 lines 231-356)
void init_photol_configuration() {
  using photol_constants_mod::const_pi;
  using photol_constants_mod::const_pi_over_180;
  using photol_constants_mod::const_recip_pi_over_180;
  using photol_constants_mod::const_rhour_per_day;
  using photol_constants_mod::const_o3_mmr_vmr;
  using photol_constants_mod::const_molemass_sulp;
  using photol_constants_mod::const_molemass_nh42so4;
  using photol_constants_mod::const_molemass_air;
  using photol_constants_mod::const_planet_radius;
  using photol_constants_mod::const_g;
  using photol_constants_mod::const_r;
  using photol_constants_mod::const_avogadro;
  using photol_constants_mod::const_tm;
  using photol_constants_mod::const_s2r;
  using ukca_error_mod::i_error_method_abort;
  using missing_data_mod::imdi;
  using missing_data_mod::rmdi;
  using photol_config_specification_mod::photol_config;
  using photol_config_specification_mod::l_photol_config_available;
  l_photol_config_available = false;
  photol_config.chem_timestep = imdi;
  photol_config.fastjx_mode = imdi;
  photol_config.fastjx_numwl = imdi;
  photol_config.global_row_length = imdi;
  photol_config.i_photol_scheme = imdi;
  photol_config.i_solcylc_type = imdi;
  photol_config.model_levels = imdi;
  photol_config.n_cca_lev = imdi;
  photol_config.solcylc_start_year = imdi;
  photol_config.i_error_method = i_error_method_abort;
  photol_config.njval = imdi;
  photol_config.nw1 = imdi;
  photol_config.nw2 = imdi;
  photol_config.jtaumx = imdi;
  photol_config.naa = imdi;
  photol_config.n_solcyc_ts = imdi;
  if (photol_config.jind.allocated()) photol_config.jind = decltype(photol_config.jind)();
  photol_config.l_cal360 = false;
  photol_config.l_cloud_pc2 = false;
  photol_config.l_3d_cca = false;
  photol_config.l_enable_diag_um = false;
  photol_config.l_environ_jo2 = false;
  photol_config.l_environ_jo2b = false;
  photol_config.l_environ_ztop = false;
  photol_config.l_strat_chem = false;
  photol_config.fastjx_prescutoff = rmdi;
  photol_config.timestep = rmdi;
  photol_config.atau = rmdi;
  photol_config.atau0 = rmdi;
  if (photol_config.fl.allocated()) photol_config.fl = decltype(photol_config.fl)();
  if (photol_config.q1d.allocated()) photol_config.q1d = decltype(photol_config.q1d)();
  if (photol_config.qo2.allocated()) photol_config.qo2 = decltype(photol_config.qo2)();
  if (photol_config.qo3.allocated()) photol_config.qo3 = decltype(photol_config.qo3)();
  if (photol_config.qqq.allocated()) photol_config.qqq = decltype(photol_config.qqq)();
  if (photol_config.qrayl.allocated()) photol_config.qrayl = decltype(photol_config.qrayl)();
  if (photol_config.tqq.allocated()) photol_config.tqq = decltype(photol_config.tqq)();
  if (photol_config.wl.allocated()) photol_config.wl = decltype(photol_config.wl)();
  if (photol_config.daa.allocated()) photol_config.daa = decltype(photol_config.daa)();
  if (photol_config.paa.allocated()) photol_config.paa = decltype(photol_config.paa)();
  if (photol_config.qaa.allocated()) photol_config.qaa = decltype(photol_config.qaa)();
  if (photol_config.raa.allocated()) photol_config.raa = decltype(photol_config.raa)();
  if (photol_config.saa.allocated()) photol_config.saa = decltype(photol_config.saa)();
  if (photol_config.waa.allocated()) photol_config.waa = decltype(photol_config.waa)();
  if (photol_config.solcyc_av.allocated()) photol_config.solcyc_av = decltype(photol_config.solcyc_av)();
  if (photol_config.solcyc_quanta.allocated()) photol_config.solcyc_quanta = decltype(photol_config.solcyc_quanta)();
  if (photol_config.solcyc_ts.allocated()) photol_config.solcyc_ts = decltype(photol_config.solcyc_ts)();
  if (photol_config.solcyc_spec.allocated()) photol_config.solcyc_spec = decltype(photol_config.solcyc_spec)();
  if (photol_config.jfacta.allocated()) photol_config.jfacta = decltype(photol_config.jfacta)();
  if (photol_config.jlabel.allocated()) photol_config.jlabel = decltype(photol_config.jlabel)();
  if (photol_config.titlej.allocated()) photol_config.titlej = decltype(photol_config.titlej)();
  const_pi = 3.14159265358979323846;
  const_pi_over_180 = (const_pi / 180.0);
  const_recip_pi_over_180 = (180.0 / const_pi);
  const_o3_mmr_vmr = 1.657;
  const_molemass_sulp = 32.07;
  const_molemass_nh42so4 = 132.16;
  const_molemass_air = 0.02897;
  const_planet_radius = 6371229.0;
  const_s2r = (((2.0 * const_pi)) / 86400.0);
  const_rhour_per_day = 24.0;
  const_g = 9.80665;
  const_r = 287.05;
  const_avogadro = 6.022e23;
  const_tm = 273.15;
  return;
}

}  // namespace lfric::physics::uk
