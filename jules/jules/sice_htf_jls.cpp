// sice_htf (JULES jules/science/surface/sice_htf_jls.f90).
#include "physics/jules/sice_htf_jls.hpp"

#include <stdexcept>
#include <vector>

#include "physics/jules/modules/c_kappai_mod.hpp"
#include "physics/jules/modules/jules_sea_seaice_mod.hpp"
#include "physics/jules/modules/theta_field_sizes_mod.hpp"
#include "physics/um/modules/timestep_mod.hpp"
#include "physics/um/modules/water_constants_mod.hpp"

namespace lfric::physics {

void sice_htf(V2<double> flandg, int nice, V3<double> di_ncat, V2<double> ice_fraction, V3<double> ice_fract_ncat,
              V3<double> surf_ht_flux_sice_ncat, V2<double> sstfrz, V2<int> ocn_cpl_point, V3<double> ti,
              strnewsfdiag& sf_diag, V2<double> ti_gb, V3<double> sea_ice_htf) {
  using c_kappai_mod::ai;
  using jules_sea_seaice_mod::kappai;
  using jules_sea_seaice_mod::l_saldep_freeze;
  using jules_sea_seaice_mod::l_sice_heatflux;
  using water_constants_mod::tfs;
  using water_constants_mod::tm;
  const double timestep = timestep_mod::timestep;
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
          ti_gb_local[ix(i, j)] = 0.0;
          for (int n = 1; n <= nice; ++n) {
            if (ice_fract_ncat(i, j, n) > 0.0) {
              if (l_sice_heatflux) {
                const double tsave = ti(i, j, n);
                if (l_saldep_freeze) {
                  ti(i, j, n) = (ti(i, j, n) + ai * timestep *
                                                   (surf_ht_flux_sice_ncat(i, j, n) +
                                                    ((sstfrz(i, j) - tsave * 0.5) * kappai / di_ncat(i, j, n)))) /
                                (1.0 + kappai * ai * timestep * 0.5 / di_ncat(i, j, n));
                  sea_ice_htf(i, j, n) = kappai * ((ti(i, j, n) + tsave) * 0.5 - sstfrz(i, j)) / di_ncat(i, j, n);
                } else {
                  ti(i, j, n) = (ti(i, j, n) + ai * timestep *
                                                   (surf_ht_flux_sice_ncat(i, j, n) +
                                                    ((tfs - tsave * 0.5) * kappai / di_ncat(i, j, n)))) /
                                (1.0 + kappai * ai * timestep * 0.5 / di_ncat(i, j, n));
                  sea_ice_htf(i, j, n) = kappai * ((ti(i, j, n) + tsave) * 0.5 - tfs) / di_ncat(i, j, n);
                }
              } else {
                if (l_saldep_freeze) {
                  sea_ice_htf(i, j, n) = kappai * (ti(i, j, n) - sstfrz(i, j)) / di_ncat(i, j, n);
                } else {
                  sea_ice_htf(i, j, n) = kappai * (ti(i, j, n) - tfs) / di_ncat(i, j, n);
                }
                ti(i, j, n) = ti(i, j, n) + ai * timestep * (surf_ht_flux_sice_ncat(i, j, n) - sea_ice_htf(i, j, n));
              }
              if (ti(i, j, n) > tm) {
                if (sf_diag.simlt) throw std::runtime_error("sice_htf: sf_diag%simlt not ported");
                ti(i, j, n) = tm;
              }
              ti_gb_local[ix(i, j)] =
                  ti_gb_local[ix(i, j)] + (ice_fract_ncat(i, j, n) / ice_fraction(i, j)) * ti(i, j, n);
            } else {
              sea_ice_htf(i, j, n) = 0.0;
              ti(i, j, n) = tfs;
            }
          }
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
