// smc_ext (JULES jules/science/surface/smc_ext_jls_mod.f90).
#include "physics/jules/smc_ext.hpp"

#include <cmath>
#include <stdexcept>

#include "physics/fortran.hpp"
#include "physics/jules/modules/jules_vegetation_mod.hpp"
#include "physics/jules/modules/pftparm_mod.hpp"
#include "physics/jules/physiol_util.hpp"

namespace lfric::physics {

namespace {

// calc_norm_weights: weights normalised over the soil layers at the tile points.
void calc_norm_weights(int nshyd, int surft_pts, V1<int> surft_index, V2<double> weights, V2<double> norm_weights,
                       int npnts) {
  for (int n = 1; n <= nshyd; ++n)
    for (int i = 1; i <= npnts; ++i) norm_weights(i, n) = 0.0;
  for (int n = 1; n <= nshyd; ++n) {
    for (int j = 1; j <= surft_pts; ++j) {
      const int i = surft_index(j);
      // SUM(weights(i,:))
      double norm_factor = 0.0;
      for (int k = 1; k <= nshyd; ++k) norm_factor = norm_factor + weights(i, k);
      if (norm_factor > 0.0) norm_weights(i, n) = weights(i, n) / norm_factor;
    }
  }
}

// calc_weighted_mean
void calc_weighted_mean(int npnts, int nshyd, int surft_pts, V1<int> surft_index, V2<double> var,
                        V2<double> norm_weights, V1<double> weighted_mean) {
  for (int i = 1; i <= npnts; ++i) weighted_mean(i) = 0.0;
  for (int n = 1; n <= nshyd; ++n) {
    for (int j = 1; j <= surft_pts; ++j) {
      const int i = surft_index(j);
      weighted_mean(i) = weighted_mean(i) + norm_weights(i, n) * var(i, n);
    }
  }
}

// fsmc_layer (fsmc_shape == 0 only); fsmc_l is set at the tile points only.
void fsmc_layer(int surft_pts, V1<int> surft_index, V1<double> v, V1<double> v_close, V1<double> v_open,
                V1<double> extra_factor, V1<double> fsmc_l) {
  for (int j = 1; j <= surft_pts; ++j) {
    const int i = surft_index(j);
    const double x_open = v_open(i);
    const double x_close = v_close(i);
    const double x = v(i);
    if (std::fabs(x_open - x_close) > 0.0) {
      fsmc_l(i) = (x * extra_factor(i) - x_close) / (x_open - x_close);
    } else {
      fsmc_l(i) = 0.0;
    }
    fsmc_l(i) = fmax2(fsmc_l(i), 0.0);
    fsmc_l(i) = fmin2(fsmc_l(i), 1.0);
  }
}

}  // namespace

void smc_ext(int npnts, int nshyd, int surft_pts, V1<int> surft_index, int ft, V2<double> f_root, V2<double> sthu,
             V2<double> v_open, V2<double> v_sat, V2<double> v_close, V2<double> /*bexp*/, V2<double> /*sathh*/,
             V2<double> wt_ext, V1<double> fsmc, V1<double> psi_root_zone_sox) {
  using namespace jules_vegetation_mod;
  if (fsmc_shape != 0) throw std::runtime_error("smc_ext: fsmc_shape /= 0 not ported");
  if (stomata_model == stomata_sox) throw std::runtime_error("smc_ext: stomata_model sox not ported");

  A2<double> fsmc_l(1, npnts, 1, nshyd), v_layer(1, npnts, 1, nshyd), psi(1, npnts, 1, nshyd);
  A1<double> psi_root_zone(1, npnts), ones(1, npnts);

  for (int n = 1; n <= nshyd; ++n) {
    for (int i = 1; i <= npnts; ++i) {
      psi(i, n) = 0.0;
      v_layer(i, n) = sthu(i, n) * v_sat(i, n);
      wt_ext(i, n) = 0.0;
    }
  }
  for (int i = 1; i <= npnts; ++i) {
    psi_root_zone(i) = 0.0;
    psi_root_zone_sox(i) = 0.0;
    fsmc(i) = 0.0;
    ones(i) = 1.0;
  }

  if (pftparm::fsmc_mod[ft - 1] == 1) {
    // Root-zone mean soil moisture
    A1<double> v_root_zone(1, npnts), v_close_root_zone(1, npnts), v_open_root_zone(1, npnts);
    // calc_weighted_mean(var, f_root)
    calc_weighted_mean(npnts, nshyd, surft_pts, surft_index, v_layer, f_root, v_root_zone);
    calc_weighted_mean(npnts, nshyd, surft_pts, surft_index, v_close, f_root, v_close_root_zone);
    calc_weighted_mean(npnts, nshyd, surft_pts, surft_index, v_open, f_root, v_open_root_zone);
    // fsmc = fsmc_layer(...): the function result is undefined (signalling NaN) off the tile points
    A1<double> fsmc_fn(1, npnts);
    fsmc_layer(surft_pts, surft_index, v_root_zone, v_close_root_zone, v_open_root_zone, ones, fsmc_fn);
    for (int i = 1; i <= npnts; ++i) fsmc(i) = fsmc_fn(i);
    for (int n = 1; n <= nshyd; ++n) {
      for (int j = 1; j <= surft_pts; ++j) {
        const int i = surft_index(j);
        wt_ext(i, n) = fmax2(f_root(i, n) * (v_layer(i, n) - v_close(i, n)), 0.0);
      }
    }
    A2<double> wt_norm(1, npnts, 1, nshyd);
    calc_norm_weights(nshyd, surft_pts, surft_index, wt_ext, wt_norm, npnts);
    for (int n = 1; n <= nshyd; ++n)
      for (int i = 1; i <= npnts; ++i) wt_ext(i, n) = wt_norm(i, n);
  } else {
    // Layer-by-layer availability, weighted by the root fraction
    for (int n = 1; n <= nshyd; ++n) {
      A1<double> fl(1, npnts);  // function result (undefined off the tile points)
      fsmc_layer(surft_pts, surft_index, col(sthu, n), col(v_close, n), col(v_open, n), col(v_sat, n), fl);
      for (int i = 1; i <= npnts; ++i) fsmc_l(i, n) = fl(i);
    }
    calc_weighted_mean(npnts, nshyd, surft_pts, surft_index, fsmc_l, f_root, fsmc);
    for (int n = 1; n <= nshyd; ++n) {
      for (int j = 1; j <= surft_pts; ++j) {
        const int i = surft_index(j);
        if (fsmc(i) > 0.0) wt_ext(i, n) = f_root(i, n) * fsmc_l(i, n) / fsmc(i);
      }
    }
  }
}

}  // namespace lfric::physics
