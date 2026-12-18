// albpft (JULES jules/science/radiation/albpft_jls_mod.f90).
#include "physics/jules/albpft.hpp"

#include <cmath>
#include <stdexcept>

#include "physics/fortran.hpp"
#include "physics/jules/modules/jules_radiation_mod.hpp"
#include "physics/jules/modules/jules_surface_types_mod.hpp"
#include "physics/jules/modules/pftparm_mod.hpp"
#include "physics/um/modules/stochastic_physics_run_mod.hpp"

namespace lfric::physics {

void albpft(bool l_getprofile, int land_pts, int ilayers, int albpft_call, int can_rad_mod, V1<int> surft_pts,
            V2<int> surft_index, V1<double> cosz_gb, V2<double> lai_physical, V3<double> albudir, V3<double> albudif,
            V3<double> alb_type, V3<double> fapar_dir, V3<double> fapar_dif, V3<double> fapar_dir2dif,
            V3<double> fapar_dif2dif, V3<double> fapar_dir2dir, V3<double> fsun) {
  const int npft = jules_surface_types_mod::npft;
  const bool l_niso_direct = jules_radiation_mod::l_niso_direct;
  if (albpft_call < 0 || albpft_call > 2) throw std::runtime_error("albpft: albpft_call must be 0, 1 or 2");
  if (albpft_call != 0) throw std::runtime_error("albpft: albpft_call /= 0 (l_albedo_obs) not ported");
  namespace rp = stochastic_physics_run_mod;
  const bool rp2b = rp::l_rp2 && rp::i_rp_scheme == rp::i_rp2b;  // (alnir, alpar, omega, omnir perturbed)

  double alpl = 0.0, om = 0.0, taul = 0.0;
  A1<double> rnet_dir(0, ilayers), rnet_dif(0, ilayers), dabeer_dla(0, ilayers);
  A2<double> lai(1, land_pts, 1, npft);

  for (int n = 1; n <= npft; ++n)
    for (int l = 1; l <= land_pts; ++l) lai(l, n) = 0.0;

  for (int i = 1; i <= ilayers; ++i) {
    for (int n = 1; n <= npft; ++n) {
      for (int l = 1; l <= land_pts; ++l) {
        fapar_dir2dir(l, n, i) = 0.0;
        fapar_dir2dif(l, n, i) = 0.0;
        fapar_dif2dif(l, n, i) = 0.0;
        fsun(l, n, i) = 0.0;
      }
    }
  }

  for (int n = 1; n <= npft; ++n) {
    const double omega_arr[2] = {rp2b ? rp::omega_rp[n - 1] : pftparm::omega[n - 1],
                                 rp2b ? rp::omnir_rp[n - 1] : pftparm::omnir[n - 1]};
    const double alpa_arr[2] = {rp2b ? rp::alpar_rp[n - 1] : pftparm::alpar[n - 1],
                                rp2b ? rp::alnir_rp[n - 1] : pftparm::alnir[n - 1]};
    const double can_struct_a = pftparm::can_struct_a[n - 1];
    const int orient = pftparm::orient[n - 1];

    for (int j = 1; j <= surft_pts(n); ++j) {
      const int l = surft_index(j, n);
      lai(l, n) = lai_physical(l, n) * can_struct_a;
    }

    for (int band = 1; band <= 2; ++band) {
      // albpft_call == 0: the PFT-parameter albedos
      om = omega_arr[band - 1];
      alpl = alpa_arr[band - 1];

      for (int j = 1; j <= surft_pts(n); ++j) {
        const int l = surft_index(j, n);

        taul = om - alpl;

        double sqcost, coszm, k, salb, g = 0.0;
        if (orient == 0) {
          // spherical leaf angle distribution
          sqcost = 1.0 / 3.0;
          g = 0.5;
          coszm = 1.0;
          k = g / 0.01;
          salb = 0.5 * om;
          if (cosz_gb(l) > 0.01) {
            k = g / cosz_gb(l);
            if (l_niso_direct) {
              salb = (4.0 / 9.0) * (om - 2.0 * alpl) / om;
              salb = 0.5 * om *
                     ((1.0 + 3.0 * salb * fipow(cosz_gb(l), 2)) *
                          (1.0 - cosz_gb(l) * std::log((cosz_gb(l) + 1.0) / cosz_gb(l))) -
                      1.5 * salb * cosz_gb(l));
            } else {
              salb = 0.5 * om * (1.0 - cosz_gb(l) * std::log((cosz_gb(l) + 1.0) / cosz_gb(l)));
            }
          }
        } else if (orient == 1) {
          // horizontal leaves
          sqcost = 1.0;
          coszm = 1.0;
          k = 1.0;
          if (l_niso_direct) {
            salb = alpl * 0.5;
          } else {
            salb = om * 0.25;
          }
        } else {
          throw std::runtime_error("albpft: orient other than spherical / horizontal not ported");
        }

        const double betadir = (1.0 + coszm * k) / (om * coszm * k) * salb;
        const double c = 0.5 * (alpl + taul + (alpl - taul) * sqcost);
        const double betadif = c / om;
        const double b = 1.0 - (1.0 - betadif) * om;
        const double d = om * coszm * k * betadir;
        const double f = om * coszm * k * (1.0 - betadir);
        const double h = std::sqrt(b * b - c * c) / coszm;
        double sig = fipow(coszm * k, 2) + c * c - b * b;
        if (std::fabs(sig) < 1.0e-4) {
          sig = fsign(1.0e-4, sig);
        }
        const double u1 = b - c / albudif(l, band, n);
        const double ca = c * albudir(l, band, n) / albudif(l, band, n);
        const double s1 = std::exp(-h * lai(l, n));
        const double s2 = std::exp(-k * lai(l, n));
        const double p1 = b + coszm * h;
        const double p2 = b - coszm * h;
        const double p3 = b + coszm * k;
        const double p4 = b - coszm * k;
        const double d1 = p1 * (u1 - coszm * h) / s1 - p2 * (u1 + coszm * h) * s1;
        const double h1 = -d * p4 - c * f;
        const double h2 = ((d - p3 * h1 / sig) * (u1 - coszm * h) / s1 -
                           (d - ca - (u1 + coszm * k) * h1 / sig) * p2 * s2) /
                          d1;
        const double h3 = -((d - p3 * h1 / sig) * (u1 + coszm * h) * s1 -
                            (d - ca - (u1 + coszm * k) * h1 / sig) * p1 * s2) /
                          d1;
        const double h7 = (c / d1) * (u1 - coszm * h) / s1;
        const double h8 = -(c / d1) * (u1 + coszm * h) * s1;

        // Albedo of the canopy (direct, diffuse)
        alb_type(l, n, 2 * band - 1) = h1 / sig + h2 + h3;
        alb_type(l, n, 2 * band) = h7 + h8;

        // Profile of absorbed PAR (first band only)
        if (l_getprofile && band == 1) {
          const double u2 = b - c * albudif(l, band, n);
          const double u3 = f + c * albudif(l, band, n);
          const double d2 = (u2 + coszm * h) / s1 - (u2 - coszm * h) * s1;
          const double h4 = -f * p3 - c * d;
          const double h5 = -1.0 / d2 *
                            (h4 / sig * (u2 + coszm * h) / s1 + (u3 - h4 / sig * (u2 - coszm * k)) * s2);
          const double h6 = 1.0 / d2 *
                            (h4 / sig * (u2 - coszm * h) * s1 + (u3 - h4 / sig * (u2 - coszm * k)) * s2);
          const double h9 = 1.0 / d2 * (u2 + coszm * h) / s1;
          const double h10 = -1.0 / d2 * (u2 - coszm * h) * s1;

          const double dlai = lai(l, n) / double(ilayers);
          if (can_rad_mod != 5 && can_rad_mod != 6) {
            double la = 0.5 * dlai;
            for (int i = 1; i <= ilayers; ++i) {
              const double exp_hla = std::exp(h * la);
              const double exp_minus_hla = std::exp(-h * la);
              const double exp_minus_kla = std::exp(-k * la);
              const double drdiru_dlai = -k * h1 / sig * exp_minus_kla - h * h2 * exp_minus_hla + h * h3 * exp_hla;
              const double drdird_dlai =
                  -k * (h4 / sig + 1) * exp_minus_kla - h * h5 * exp_minus_hla + h * h6 * exp_hla;
              const double drdifu_dlai = -h * h7 * exp_minus_hla + h * h8 * exp_hla;
              const double drdifd_dlai = -h * h9 * exp_minus_hla + h * h10 * exp_hla;
              fapar_dir(l, n, i) = (-drdird_dlai + drdiru_dlai) * can_struct_a;
              fapar_dif(l, n, i) = (-drdifd_dlai + drdifu_dlai) * can_struct_a;
              la = la + dlai;
            }
          } else {
            // Net radiation at the layer interfaces
            double la = dlai;
            rnet_dir(0) = (h4 - h1) / sig + (h5 - h2) + (h6 - h3);
            rnet_dif(0) = (h9 - h7) + (h10 - h8);
            for (int i = 1; i <= ilayers; ++i) {
              const double exp_hla = std::exp(h * la);
              const double exp_minus_hla = std::exp(-h * la);
              const double exp_minus_kla = std::exp(-k * la);
              const double exp_k_dlai_min_la = std::exp(k * (dlai - la));
              const double rdiru = h1 / sig * exp_minus_kla + h2 * exp_minus_hla + h3 * exp_hla;
              const double rdird = h4 / sig * exp_minus_kla + h5 * exp_minus_hla + h6 * exp_hla;
              const double rdifu = h7 * exp_minus_hla + h8 * exp_hla;
              const double rdifd = h9 * exp_minus_hla + h10 * exp_hla;
              rnet_dir(i) = rdird - rdiru;
              rnet_dif(i) = rdifd - rdifu;
              fapar_dir(l, n, i) = (rnet_dir(i - 1) - rnet_dir(i)) / dlai;
              fapar_dif(l, n, i) = (rnet_dif(i - 1) - rnet_dif(i)) / dlai;
              dabeer_dla(i) = (exp_k_dlai_min_la - exp_minus_kla) / dlai;
              fapar_dir2dir(l, n, i) = (1.0 - om) * dabeer_dla(i);
              fapar_dir2dif(l, n, i) = om * dabeer_dla(i) + fapar_dir(l, n, i);
              fapar_dif2dif(l, n, i) = fapar_dif(l, n, i);
              fsun(l, n, i) = (exp_k_dlai_min_la - exp_minus_kla) / (k * dlai);
              fapar_dir(l, n, i) = fapar_dir(l, n, i) * can_struct_a;
              fapar_dif(l, n, i) = fapar_dif(l, n, i) * can_struct_a;
              fapar_dir2dir(l, n, i) = fapar_dir2dir(l, n, i) * can_struct_a;
              fapar_dir2dif(l, n, i) = fapar_dir2dif(l, n, i) * can_struct_a;
              fapar_dif2dif(l, n, i) = fapar_dif2dif(l, n, i) * can_struct_a;
              la = la + dlai;
            }
          }
        }
      }
    }
  }
}

}  // namespace lfric::physics
