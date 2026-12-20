// jules_gridinit_sf_explicit (JULES jules/science/surface/jules_gridinit_sf_explicit_jls.f90).
#include "physics/jules/jules_gridinit_sf_explicit_jls.hpp"

#include <cmath>
#include <stdexcept>

#include "physics/fortran.hpp"
#include "physics/jules/modules/jules_sea_seaice_mod.hpp"
#include "physics/jules/modules/theta_field_sizes_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

void jules_gridinit_sf_explicit(V2<double> flandg, V2<double> pstar, V2<double> tstar, V2<double> u_1_px,
                                V2<double> v_1_px, V2<double> u_0_px, V2<double> v_0_px, strnewsfdiag& sf_diag,
                                V2<double> fqw_1, V2<double> ftl_1, V2<double> flandfac, V2<double> fseafac,
                                V2<double> cdr10m, V2<double> t1_sd, V2<double> q1_sd, V2<double> rhostar,
                                V2<double> vshr, V2<double> vshr_land, V2<double> vshr_ssi, V2<int> mapi, V2<int> mapj,
                                int stencil_i, int stencil_j, V2<double> flandg_all, V2<double> u_1_all,
                                V2<double> v_1_all, V2<double> u_0_all, V2<double> v_0_all) {
  using planet_constants_mod::r;
  const int t_i_length = theta_field_sizes::t_i_length;
  const int t_j_length = theta_field_sizes::t_j_length;

  for (int j = 1; j <= t_j_length; ++j) {
    for (int i = 1; i <= t_i_length; ++i) {
      rhostar(i, j) = pstar(i, j) / (r * tstar(i, j));
      ftl_1(i, j) = 0.0;
      fqw_1(i, j) = 0.0;
      q1_sd(i, j) = 0.0;
      t1_sd(i, j) = 0.0;
      cdr10m(i, j) = 0.0;
    }
  }
  if (sf_diag.l_tau_1) throw std::runtime_error("jules_gridinit_sf_explicit: sf_diag%l_tau_1 not ported");

  for (int j = 1; j <= t_j_length; ++j) {
    for (int i = 1; i <= t_i_length; ++i) {
      if (flandg(i, j) < 1.0) {
        const double ushear = u_1_px(i, j) - u_0_px(i, j);
        const double vshear = v_1_px(i, j) - v_0_px(i, j);
        const double vshr2 = fmax2(1.0e-6, ushear * ushear + vshear * vshear);
        vshr_ssi(i, j) = std::sqrt(vshr2);
      } else {
        vshr_ssi(i, j) = 0.0;
      }
      if (flandg(i, j) > 0.0) {
        const double vshr2 = fmax2(1.0e-6, u_1_px(i, j) * u_1_px(i, j) + v_1_px(i, j) * v_1_px(i, j));
        vshr_land(i, j) = std::sqrt(vshr2);
      } else {
        vshr_land(i, j) = 0.0;
      }
      vshr(i, j) = flandg(i, j) * vshr_land(i, j) + (1.0 - flandg(i, j)) * vshr_ssi(i, j);
    }
  }

  if (jules_sea_seaice_mod::l_ctile && jules_sea_seaice_mod::buddy_sea_on) {
    constexpr double flandmin = 0.2;
    // The stencil map holds cell numbers of the whole domain: the whole-domain fields when the caller works on a
    // chunk of columns (then flandg and the winds are chunk-local), else the caller's own arrays.
    const bool whole = flandg_all.p != nullptr;
    const V2<double> flandg_m = whole ? flandg_all : flandg;
    const V2<double> u_1_m = whole ? u_1_all : u_1_px, v_1_m = whole ? v_1_all : v_1_px;
    const V2<double> u_0_m = whole ? u_0_all : u_0_px, v_0_m = whole ? v_0_all : v_0_px;
    for (int j = 1; j <= t_j_length; ++j) {
      for (int i = 1; i <= t_i_length; ++i) {
        fseafac(i, j) = 1.0;
        flandfac(i, j) = 1.0;
        if (flandg(i, j) > 0.01 && flandg(i, j) < 0.99) {
          // Average windspeed over the adjacent sea points
          double seawind = 0.0;
          int n_av_ws = 0;
          for (int i_s = 1; i_s <= stencil_i; ++i_s) {
            for (int j_s = 1; j_s <= stencil_j; ++j_s) {
              if (flandg_m(mapi(i, i_s), mapj(j, j_s)) < 0.001) {  // basically a sea point
                const double ushear = u_1_m(mapi(i, i_s), mapj(j, j_s)) - u_0_m(mapi(i, i_s), mapj(j, j_s));
                const double vshear = v_1_m(mapi(i, i_s), mapj(j, j_s)) - v_0_m(mapi(i, i_s), mapj(j, j_s));
                const double vshr2 = fmax2(1.0e-10, ushear * ushear + vshear * vshear);
                seawind = seawind + std::sqrt(vshr2);
                n_av_ws = n_av_ws + 1;
              }
            }
          }
          // Multiplicative factor fseafac: from the grid-box mean vshr to a marine one
          if (n_av_ws > 0) {
            seawind = seawind / double(n_av_ws);
            const double fseamax = fmin2(1.0 / flandmin, (1.0 - flandmin * flandg(i, j)) / (1.0 - flandg(i, j)));
            fseafac(i, j) = fmax2(1.0, fmin2(fseamax, seawind / vshr(i, j)));
          }
          vshr_ssi(i, j) = vshr(i, j) * fseafac(i, j);
          flandfac(i, j) = (1.0 - fseafac(i, j) * (1.0 - flandg(i, j))) / flandg(i, j);
          vshr_land(i, j) = vshr(i, j) * flandfac(i, j);
          vshr(i, j) = flandg(i, j) * vshr_land(i, j) + (1.0 - flandg(i, j)) * vshr_ssi(i, j);
        }
      }
    }
  }
}

}  // namespace lfric::physics
