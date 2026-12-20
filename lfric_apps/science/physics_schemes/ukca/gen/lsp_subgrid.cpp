// lsp_subgrid (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "ukca/gen/lsp_subgrid.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/modules/um_types.hpp"

namespace lfric::physics::uk {

// lsp_qclear_64b (lsp_subgrid.f90 lines 497-647)
void lsp_qclear_64b(double* q_p, double* qsmr_p, double* qsmr_wat_p, double* qcf_p, double* cloud_liq_frac_p, double* cloud_frac_p, double* rhcrit_p, double* q_clear_p, int npnts) {
  using cloud_inputs_mod::l_subgrid_qv;
  using cloud_inputs_mod::ice_width;
  using um_types::real_64;
  V1<double> q{q_p, 1};
  V1<double> qsmr{qsmr_p, 1};
  V1<double> qsmr_wat{qsmr_wat_p, 1};
  V1<double> qcf{qcf_p, 1};
  V1<double> cloud_liq_frac{cloud_liq_frac_p, 1};
  V1<double> cloud_frac{cloud_frac_p, 1};
  V1<double> rhcrit{rhcrit_p, 1};
  V1<double> q_clear{q_clear_p, 1};
  const int prec = real_64;
  const std::string routinename = "LSP_QCLEAR_64B";
  const int zhook_in = 0;
  const int zhook_out = 1;
  [[maybe_unused]] double area_ice = uninit_value<double>();
  [[maybe_unused]] double width = uninit_value<double>();
  [[maybe_unused]] double qa = uninit_value<double>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = npnts;
  for (k = 1; k <= _e1; ++k) {
    area_ice = fmax2((cloud_frac(k) - cloud_liq_frac(k)), 0.0);
    if ((cloud_liq_frac(k) < 1.0)) {
      qa = (((q(k) - (cloud_liq_frac(k) * qsmr_wat(k)))) / ((1.0 - cloud_liq_frac(k))));
      width = (((2.0 * ((1.0 - rhcrit(k)))) * qsmr_wat(k)) * fmax2(((1.0 - ((0.5 * qcf(k)) / ((static_cast<double>(ice_width) * qsmr_wat(k)))))), 0.001));
      width = fmin2(width, fmax2((2.0 * q(k)), (0.001 * qsmr(k))));
      if ((area_ice > 0.0)) {
        if (l_subgrid_qv) {
          q_clear(k) = (qa - ((0.5 * width) * area_ice));
        } else {
          q_clear(k) = qa;
        }
      } else {
        q_clear(k) = qa;
      }
    } else {
      q_clear(k) = q(k);
    }
  } }
  return;
}

}  // namespace lfric::physics::uk
