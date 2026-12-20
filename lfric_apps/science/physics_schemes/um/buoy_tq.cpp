// buoy_tq_64b (UM boundary_layer/buoy_tq.f90), ported for l_mr_physics, l_noice_in_turb either way.
#include "science/physics_schemes/um/buoy_tq.hpp"

#include <stdexcept>

#include "science/physics_schemes/um/modules/bl_option_mod.hpp"
#include "science/physics_schemes/um/modules/gen_phys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"

namespace lfric::physics {

void buoy_tq(int n, int bl_levels, V2<double> p, V2<double> t, V2<double> q, V2<double> qcf, V2<double> qcl,
             V2<double> cf_bulk, V2<double> bt, V2<double> bq, V2<double> bt_cld, V2<double> bq_cld, V2<double> bt_gb,
             V2<double> bq_gb, V2<double> a_qs, V2<double> a_dqsdt, V2<double> dqsdt) {
  using namespace planet_constants_mod;
  using water_constants_mod::lc;
  using water_constants_mod::tm;
  const bool l_noice_in_turb = bl_option_mod::l_noice_in_turb;
  if (!gen_phys_inputs_mod::l_mr_physics) throw std::runtime_error("buoy_tq: l_mr_physics false not ported");
  A1<double> qs(1, n), tmp1(1, n), tmp2(1, n);
  // t(:,k) and p(:,k) are contiguous columns of n values
  for (int k = 1; k <= bl_levels; ++k) {
    if (l_noice_in_turb)
      qsat_wat_mix(&qs(1), &t(1, k), &p(1, k), n);
    else
      qsat_mix(&qs(1), &t(1, k), &p(1, k), n);
    for (int i = 1; i <= n; ++i) {
      if (t(i, k) > tm || l_noice_in_turb) {
        tmp1(i) = lc;
        tmp2(i) = lcrcp;
      } else {
        tmp1(i) = ls;
        tmp2(i) = lsrcp;
      }
    }
    for (int i = 1; i <= n; ++i) {
      bt(i, k) = 1.0 / t(i, k);
      bq(i, k) = c_virtual / (1.0 + c_virtual * q(i, k) - qcl(i, k) - qcf(i, k));
      dqsdt(i, k) = (repsilon * tmp1(i) * qs(i)) / (r * t(i, k) * t(i, k));
      a_qs(i, k) = 1.0 / (1.0 + tmp2(i) * dqsdt(i, k));
      a_dqsdt(i, k) = a_qs(i, k) * dqsdt(i, k);
      const double bc = tmp2(i) * bt(i, k) - etar * bq(i, k);
      bt_cld(i, k) = bt(i, k) - a_dqsdt(i, k) * bc;
      bq_cld(i, k) = bq(i, k) + a_qs(i, k) * bc;
      bt_gb(i, k) = bt(i, k) + cf_bulk(i, k) * (bt_cld(i, k) - bt(i, k));
      bq_gb(i, k) = bq(i, k) + cf_bulk(i, k) * (bq_cld(i, k) - bq(i, k));
    }
  }
}

}  // namespace lfric::physics
