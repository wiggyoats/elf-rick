// btq_int (UM boundary_layer/btq_int.f90).
#include "science/physics_schemes/um/btq_int.hpp"

namespace lfric::physics {

void btq_int(int n, int bl_levels, V2<double> z_tq, V2<double> z_uv, V2<double> bq, V2<double> bt, V2<double> bq_cld,
             V2<double> bt_cld, V2<double> a_qs, V2<double> a_dqsdt, V2<double> bqm, V2<double> btm,
             V2<double> bqm_cld, V2<double> btm_cld, V2<double> a_qsm, V2<double> a_dqsdtm) {
  for (int k = 2; k <= bl_levels; ++k) {
    for (int i = 1; i <= n; ++i) {
      const double weight1 = 1.0 / (z_tq(i, k) - z_tq(i, k - 1));
      const double weight2 = z_tq(i, k) - z_uv(i, k);
      const double weight3 = z_uv(i, k) - z_tq(i, k - 1);
      const double wkm1 = weight3 * weight1;
      const double wk = weight2 * weight1;
      btm(i, k - 1) = wkm1 * bt(i, k) + wk * bt(i, k - 1);
      bqm(i, k - 1) = wkm1 * bq(i, k) + wk * bq(i, k - 1);
      btm_cld(i, k - 1) = wkm1 * bt_cld(i, k) + wk * bt_cld(i, k - 1);
      bqm_cld(i, k - 1) = wkm1 * bq_cld(i, k) + wk * bq_cld(i, k - 1);
      a_qsm(i, k - 1) = wkm1 * a_qs(i, k) + wk * a_qs(i, k - 1);
      a_dqsdtm(i, k - 1) = wkm1 * a_dqsdt(i, k) + wk * a_dqsdt(i, k - 1);
    }
  }
}

}  // namespace lfric::physics
