// ses_rescale_contm (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/ses_rescale_contm.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/rad_ccf.hpp"

namespace lfric::physics {

// ses_rescale_contm (ses_rescale_contm.f90 lines 25-123)
void ses_rescale_contm(int nd_profile, int nd_layer, int i_continuum, int n_profile, int n_layer, double* p_p, double* t_p, double* gas_mix_ratio_p, double* amount_continuum_p) {
  using rad_pcf::ip_cont_h2o;
  using rad_pcf::ip_cont_o4;
  using rad_ccf::mol_weight_air;
  using rad_ccf::n_avogadro;
  using rad_ccf::k_boltzmann;
  Fa<double, 2> p(p_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> t(t_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> gas_mix_ratio(gas_mix_ratio_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> amount_continuum(amount_continuum_p, 1, nd_profile, 1, nd_layer);
  constexpr double o2mix = 0.2315e-23;
  constexpr double n2mix = 0.7552e-23;
  constexpr double o2n2 = (((1.0e-10 * n_avogadro) * o2mix) * n2mix);
  constexpr double o2o2 = (((1.0e-10 * n_avogadro) * o2mix) * o2mix);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "SES_RESCALE_CONTM";
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] double k_m_air = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  k_m_air = (k_boltzmann * mol_weight_air);
  if ((i_continuum == ip_cont_h2o)) {
    { const int _e1 = n_layer;
    for (i = 1; i <= _e1; ++i) {
      { const int _e2 = n_profile;
      for (l = 1; l <= _e2; ++l) {
        amount_continuum(l, i) = gas_mix_ratio(l, i);
      } }
    } }
  } else if ((i_continuum == ip_cont_o4)) {
    { const int _e3 = n_layer;
    for (i = 1; i <= _e3; ++i) {
      { const int _e4 = n_profile;
      for (l = 1; l <= _e4; ++l) {
        amount_continuum(l, i) = ((p(l, i) * o2o2) / ((t(l, i) * k_m_air)));
      } }
    } }
  } else {
    { const int _e5 = n_layer;
    for (i = 1; i <= _e5; ++i) {
      { const int _e6 = n_profile;
      for (l = 1; l <= _e6; ++l) {
        amount_continuum(l, i) = ((p(l, i) * o2n2) / ((t(l, i) * k_m_air)));
      } }
    } }
  }
}

}  // namespace lfric::physics
