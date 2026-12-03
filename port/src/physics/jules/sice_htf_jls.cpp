// sice_htf (JULES jules/science/surface/sice_htf_jls.f90).
#include "physics/jules/sice_htf_jls.hpp"

#include <stdexcept>
#include <vector>

#include "physics/jules/modules/theta_field_sizes_mod.hpp"
#include "physics/um/modules/water_constants_mod.hpp"

namespace lfric::physics {

void sice_htf(V2<double> flandg, int nice, V3<double> di_ncat, V2<double> ice_fraction, V3<double> ice_fract_ncat,
              V3<double> surf_ht_flux_sice_ncat, V2<double> sstfrz, V2<int> ocn_cpl_point, V3<double> ti,
              strnewsfdiag& sf_diag, V2<double> ti_gb, V3<double> sea_ice_htf) {
  using water_constants_mod::tfs;
  (void)di_ncat;
  (void)surf_ht_flux_sice_ncat;
  (void)sstfrz;
  (void)sf_diag;
  const int ni = theta_field_sizes::t_i_length, nj = theta_field_sizes::t_j_length;
  constexpr double rmdi = -32768.0 * 32768.0;
  std::vector<double> ti_gb_local(ni * nj);
  auto ix = [&](int i, int j) { return (i - 1) + (j - 1) * ni; };

  for (int j = 1; j <= nj; ++j)
    for (int i = 1; i <= ni; ++i) {
      if (!ocn_cpl_point(i, j)) {
        if (flandg(i, j) == 1.0) {
          for (int n = 1; n <= nice; ++n) {
            sea_ice_htf(i, j, n) = 0.0;
            ti(i, j, n) = rmdi;
          }
          ti_gb_local[ix(i, j)] = rmdi;
        } else if (ice_fraction(i, j) <= 0.0) {
          for (int n = 1; n <= nice; ++n) {
            sea_ice_htf(i, j, n) = 0.0;
            ti(i, j, n) = tfs;
          }
          ti_gb_local[ix(i, j)] = tfs;
        } else {
          for (int n = 1; n <= nice; ++n)
            if (ice_fract_ncat(i, j, n) > 0.0) throw std::runtime_error("sice_htf: sea ice not ported");
          throw std::runtime_error("sice_htf: sea ice not ported");
        }
      }
    }

  for (int j = 1; j <= nj; ++j)
    for (int i = 1; i <= ni; ++i) {
      if (!ocn_cpl_point(i, j)) {
        if (ti_gb_local[ix(i, j)] == 0.0) {
          // (the Fortran prints a warning)
          ti_gb_local[ix(i, j)] = tfs;
        }
        ti_gb(i, j) = ti_gb_local[ix(i, j)];
      }
    }
}

}  // namespace lfric::physics
