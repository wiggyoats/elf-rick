// gw_ussp_core_mod (UM), ported from gw_ussp_core_mod.f90 (single precision, real_usprec = real32)
#include "science/physics_schemes/um/gw_ussp_core_mod.hpp"

#include <cmath>
#include <vector>

namespace lfric::physics {

namespace {
// x**y with a real exponent in single precision: libm powf (the Fortran build does not fold it)
inline float frpowf(float x, float y) {
  // x**twomtt (a PARAMETER exponent of -1.0) is compiled as 1/x; the exponents 2.0 (ttm1, ssp1) still reach powf
  // (checked against the captures: powf(x, 2.0f) and x*x differ in places, and powf matches the reference there)
  if (y == -1.0f) return 1.0f / x;
  volatile float e = y;
  return powf(x, static_cast<float>(e));
}
inline float fmaxf2(float a, float b) { return (b > a || std::isnan(a)) ? b : a; }
inline float fminf2(float a, float b) { return (b < a || std::isnan(a)) ? b : a; }
}  // namespace

// gw_ussp_core (gw_ussp_core_mod.f90)
void gw_ussp_core(int points, int launchlev, int k_start, int k_end, float ussp_launch_factor, float wavelstar,
                  float cgw_scale_factor, float two_omega, const float* sin_theta_latitude_p, const float* rho_th_p,
                  const float* nbv_p, const float* udotk_p, const float* totalppn_p, float* fptot_p, bool l_add_cgw) {
  constexpr int idir = 4;
  constexpr int maxwhile = 9;
  const float pi = static_cast<float>(3.141592653589793238462643383279502884197);
  const float zero = 0.0f;
  const float one = 1.0f;
  const float beta_e0 = 1.0227987125e-1f;
  const float psat = 5.0f / 3.0f;
  const float psatm1 = psat - 1.0f;
  const float twompsat = 2.0f - psat;
  const float lminl = 1.0f / 20000.0f;
  const float ss = 1.0f;
  const float ssp1 = ss + 1.0f;
  const float tt = 3.0f;
  const float ttm1 = tt - 1.0f;
  const float ttm2 = tt - 2.0f;
  const float rttm2 = 1.0f / ttm2;
  const float ttrat = (tt - 3.0f) * rttm2;
  const float twomtt = 2.0f - tt;
  const float ssptt = ss + tt;
  const float rssptt = 1.0f / ssptt;
  const float mweight = 0.8f;
  const float ccl0 = 3.41910625e-9f;
  const float cor2flux = 7.20507e-04f;
  const float rppnmin = 1.0f / 1.1574e-06f;
  const float asecp = 1.0e-20f;
  const float asecn = -(asecp);

  const int nk = k_end - k_start + 1;
  auto sin_theta_latitude = [&](int i) { return sin_theta_latitude_p[i - 1]; };
  auto rho_th = [&](int i, int k) { return rho_th_p[(i - 1) + std::size_t(k - k_start) * points]; };
  auto nbv = [&](int i, int k) { return nbv_p[(i - 1) + std::size_t(k - k_start) * points]; };
  auto udotk = [&](int i, int k, int d) {
    return udotk_p[(i - 1) + std::size_t(k - k_start) * points + std::size_t(d - 1) * points * nk];
  };
  auto totalppn = [&](int i) { return totalppn_p[i - 1]; };
  auto fptot = [&](int i, int k, int d) -> float& {
    return fptot_p[(i - 1) + std::size_t(k - k_start) * points + std::size_t(d - 1) * points * nk];
  };

  const float mstar = 2.0f * pi / wavelstar;
  const float rmstar = one / mstar;
  const float rmstarsq = rmstar * rmstar;
  const float beta_eq_rmstar = 2.3e-11f * rmstar;
  const float mnlmin = wavelstar * lminl;
  const float fminus = frpowf(mnlmin, ssptt);
  const float tail_chop2b = ssp1 / frpowf(mnlmin, ttm1);
  const float head_chop2a = ttm1 * frpowf(mnlmin, ssp1);
  const float a0_r_sp1tm1 = one / (ss + tt - head_chop2a);
  const float a0_r_1mt = (-(ssp1)) * a0_r_sp1tm1;
  const float ddphir2 = pi / static_cast<float>(idir);
  const float ccs0rmstarsq = rmstarsq * beta_e0 * sinf(ddphir2) * psatm1 / (pi * twompsat);
  float glob_launch_flux, cgw_convert_factor;
  if (l_add_cgw) {
    glob_launch_flux = zero;
    cgw_convert_factor = cor2flux * cgw_scale_factor;
  } else {
    glob_launch_flux = rmstarsq * ccl0 * ussp_launch_factor;
    cgw_convert_factor = zero;
  }

  std::vector<float> omin(points + 1), cgwll(points + 1), rhocl(points + 1), fpfac(points + 1), curvature(points + 1),
      attenuation(points + 1), intercept1(points + 1), mintercept(points + 1), mguess_a(points + 1),
      atte_c(points + 1), curv_c(points + 1), wgtn(points + 1);
  std::vector<float> mnlx(std::size_t(points + 1) * (maxwhile + 1));
  auto MN = [&](int i, int j) -> float& { return mnlx[(i - 1) + std::size_t(j) * points]; };
  std::vector<int> indexi(points + 1);
  std::vector<char> l_ftheng(points + 1);
  const int nlev_f = k_end - launchlev;
  std::vector<float> fsatk_scale(std::size_t(points) * (nlev_f > 0 ? nlev_f : 1));
  auto FS = [&](int i, int k) -> float& { return fsatk_scale[(i - 1) + std::size_t(k - launchlev - 1) * points]; };

  for (int i = 1; i <= points; ++i) {
    const float f_f = [&] { float t = two_omega * sin_theta_latitude(i); return t * t; }();
    omin[i] = nbv(i, launchlev) * beta_eq_rmstar;
    omin[i] = fmaxf2(omin[i], f_f);
    omin[i] = sqrtf(omin[i]);
    cgwll[i] = totalppn(i) * rppnmin;
    cgwll[i] = fmaxf2(cgwll[i], one);
    cgwll[i] = sqrtf(cgwll[i]) * cgw_convert_factor;
  }
  for (int k = launchlev + 1; k <= k_end; ++k)
    for (int i = 1; i <= points; ++i) {
      const float ominrnbv = omin[i] / nbv(i, k);
      const float nb = nbv(i, k);
      FS(i, k) = rho_th(i, k) * ccs0rmstarsq * (nb * nb) * frpowf(ominrnbv, psatm1) *
                 (one - frpowf(ominrnbv, twompsat)) / (one - frpowf(ominrnbv, psatm1));
    }
  for (int i = 1; i <= points; ++i) rhocl[i] = rho_th(i, launchlev) * (glob_launch_flux + cgwll[i]);

  for (int jdir = 1; jdir <= idir; ++jdir) {
    for (int k = k_start; k <= launchlev - 1; ++k)
      for (int i = 1; i <= points; ++i) fptot(i, k, jdir) = zero;
    for (int k = launchlev; k <= k_end; ++k)
      for (int i = 1; i <= points; ++i) {
        if (k == launchlev)
          fptot(i, k, jdir) = rhocl[i];
        else
          fptot(i, k, jdir) = zero;
        fptot(i, k, jdir) = fptot(i, k - 1, jdir) + fptot(i, k, jdir);
      }
  }

  for (int jdir = 1; jdir <= idir; ++jdir) {
    for (int k = launchlev + 1; k <= k_end; ++k) {
      bool l_chop2 = false;
      for (int i = 1; i <= points; ++i) {
        mguess_a[i] = zero;
        if (fptot(i, k - 1, jdir) > zero) {
          const float ddu_a = udotk(i, launchlev, jdir) - udotk(i, k, jdir);
          attenuation[i] = (FS(i, k) / fptot(i, k, jdir)) * frpowf(nbv(i, launchlev) / nbv(i, k), ttm1);
          curvature[i] = ddu_a * mstar / nbv(i, launchlev);
          const float acoeff = curvature[i] * attenuation[i];
          mintercept[i] = attenuation[i] * frpowf((mnlmin * curvature[i]) + one, ttm2);
          if (curvature[i] < asecn) {
            const float mkill = one / fabsf(curvature[i]);
            if (mkill <= mnlmin) {
              fptot(i, k, jdir) = zero;
            } else {
              if (mkill > one)
                intercept1[i] = attenuation[i] * frpowf(one + curvature[i], ttm2);
              else
                intercept1[i] = zero;
              if (intercept1[i] >= one) {
                const float mnly = (frpowf(attenuation[i], ttrat) - attenuation[i]) / acoeff;
                fptot(i, k, jdir) = fptot(i, k, jdir) * (one - (a0_r_1mt * curvature[i] * frpowf(mnly, twomtt)));
              } else {
                if (mintercept[i] <= fminus) {
                  fptot(i, k, jdir) = fptot(i, k, jdir) * a0_r_sp1tm1 * tail_chop2b * mintercept[i] *
                                      ((mnlmin * curvature[i]) + one);
                } else {
                  l_chop2 = true;
                  mguess_a[i] = fminf2(mkill, one);
                  fpfac[i] = fptot(i, k, jdir) * a0_r_sp1tm1;
                  fptot(i, k, jdir) = zero;
                }
              }
            }
          } else if (curvature[i] > asecp) {
            intercept1[i] = attenuation[i] * frpowf(one + curvature[i], ttm2);
            if (intercept1[i] < one) {
              fpfac[i] = fptot(i, k, jdir) * a0_r_sp1tm1;
              const float mnly = (frpowf(attenuation[i], ttrat) - attenuation[i]) / acoeff;
              fptot(i, k, jdir) = fptot(i, k, jdir) * a0_r_1mt * curvature[i] * frpowf(mnly, twomtt);
              if (mintercept[i] <= fminus) {
                fptot(i, k, jdir) = fptot(i, k, jdir) +
                                    (fpfac[i] * tail_chop2b * mintercept[i] * ((mnlmin * curvature[i]) + one));
              } else {
                l_chop2 = true;
                mguess_a[i] = one;
              }
            }
          } else {
            const float mnly = frpowf(attenuation[i], rssptt);
            if (mnly <= mnlmin) {
              fptot(i, k, jdir) = fptot(i, k, jdir) * a0_r_sp1tm1 * tail_chop2b * attenuation[i];
            } else {
              if (mnly < one)
                fptot(i, k, jdir) =
                    fptot(i, k, jdir) * a0_r_sp1tm1 * ((ssptt * frpowf(mnly, ssp1)) - head_chop2a);
            }
          }
        }
      }
      if (l_chop2) {
        int nchop2 = 0;
        for (int i = 1; i <= points; ++i)
          if (mguess_a[i] > zero) {
            nchop2 = nchop2 + 1;
            indexi[nchop2] = i;
          }
        for (int i = 1; i <= nchop2; ++i) {
          const int nni = indexi[i];
          const float fplus = frpowf(mguess_a[nni], ssptt);
          float gplus = intercept1[nni];
          const float gminus = mintercept[nni];
          atte_c[i] = attenuation[nni];
          curv_c[i] = curvature[nni];
          float fterm = (frpowf(fminus / atte_c[i], rttm2) - one) / curv_c[i];
          float gterm = frpowf(gminus, rssptt);
          l_ftheng[i] = false;
          if (curvature[nni] > asecp) {
            wgtn[i] = zero;
          } else {
            wgtn[i] = one - mweight;
            if (fplus <= gminus && gplus > fminus) {
              fterm = (frpowf(fplus / atte_c[i], rttm2) - one) / curv_c[i];
              gterm = frpowf(gplus, rssptt);
              l_ftheng[i] = (gterm < fterm);
            } else if (fplus > gminus && gplus <= fminus) {
              l_ftheng[i] = (gterm >= fterm);
            } else if (fplus <= gminus && gplus <= fminus) {
              l_ftheng[i] = true;
            }
          }
          if (l_ftheng[i])
            MN(i, 0) = fterm;
          else
            MN(i, 0) = gterm;
        }
        for (int jwhile = 0; jwhile <= maxwhile - 1; ++jwhile)
          for (int i = 1; i <= nchop2; ++i) {
            if (l_ftheng[i])
              MN(i, jwhile + 1) = (frpowf(frpowf(MN(i, jwhile), ssptt) / atte_c[i], rttm2) - one) / curv_c[i];
            else
              MN(i, jwhile + 1) = frpowf(atte_c[i] * frpowf(one + (curv_c[i] * MN(i, jwhile)), ttm2), rssptt);
            MN(i, jwhile + 1) = ((one - wgtn[i]) * MN(i, jwhile + 1)) + (wgtn[i] * MN(i, jwhile));
          }
        for (int i = 1; i <= nchop2; ++i) {
          const int nni = indexi[i];
          fptot(nni, k, jdir) =
              fptot(nni, k, jdir) +
              (fpfac[nni] * ((frpowf(MN(i, maxwhile), ssp1) * (ssptt + (ssp1 * MN(i, maxwhile) * curv_c[i]))) -
                             head_chop2a));
        }
      }
      for (int i = 1; i <= points; ++i) fptot(i, k, jdir) = fminf2(fptot(i, k, jdir), fptot(i, k - 1, jdir));
    }
  }
  for (int jdir = 1; jdir <= idir; ++jdir)
    for (int i = 1; i <= points; ++i) fptot(i, k_end, jdir) = zero;
}

}  // namespace lfric::physics
