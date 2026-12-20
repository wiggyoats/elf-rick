// leaf_lit (JULES jules/science/surface/leaf_lit_jls.f90).
#include "physics/jules/leaf_lit.hpp"

#include "physics/jules/modules/pftparm_mod.hpp"

namespace lfric::physics {

void leaf_lit(int /*land_pts*/, int veg_pts, V1<int> veg_index, int n, V1<double> fsmc, V1<double> tstar,
              V1<double> g_leaf) {
  const double tleaf_of = pftparm::tleaf_of[n - 1], fsmc_of = pftparm::fsmc_of[n - 1],
               g_leaf_0 = pftparm::g_leaf_0[n - 1], dgl_dm = pftparm::dgl_dm[n - 1], dgl_dt = pftparm::dgl_dt[n - 1];
  for (int j = 1; j <= veg_pts; ++j) {
    const int l = veg_index(j);
    double ft = 1.0;
    double fm = 1.0;
    if (tstar(l) < tleaf_of) {
      ft = 1.0 + dgl_dt * (tleaf_of - tstar(l));
    } else if (fsmc(l) < fsmc_of) {
      fm = 1.0 + dgl_dm * (fsmc_of - fsmc(l));
    }
    g_leaf(l) = g_leaf_0 * ft * fm;
  }
}

}  // namespace lfric::physics
