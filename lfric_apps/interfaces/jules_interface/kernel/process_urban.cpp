// process_urban_kernel_mod (JULES urban surface): canyon roughness lengths and
// emissivity. Ports the kernel plus calc_urban_aero_fields (calc_urban_aero_fields_mod),
// urbanemis + matinv (urbanemis_mod / matinv_mod), and the urban_param_mod constants.
#include "interfaces/jules_interface/kernel/process_urban.hpp"

#include <cmath>

#include "support/fortran.hpp"
#include "support/kcap.hpp"
#include "science/physics_schemes/um/modules/conversions_mod.hpp"

namespace lfric::physics {

namespace {

// urban_param_mod
constexpr double urb_a = 4.43;       // a
constexpr double urb_cdz = 1.2;      // cdz
constexpr double urb_kappa2 = 0.16;  // kappa2
constexpr double urb_z0m_mat = 0.05; // z0m_mat
constexpr double urb_emiss = 1.0;    // emiss (sky emissivity)

bool l_moruses_emissivity = false;

// matinv_mod (Numerical Recipes gaussj): inverts a(n,n) in place by Gauss-Jordan
// with full pivoting. 1-based array `a[4][4]` to mirror the Fortran exactly.
void matinv(double a[4][4], int n) {
  int indxc[4], indxr[4], ipiv[4];
  int irow = 0, icol = 0;
  double big, pivinv, dum;
  const double tol = 1.0e-6;
  for (int i = 1; i <= n; ++i) ipiv[i] = 0;
  for (int k = 1; k <= n; ++k) {
    big = 0.0;
    for (int i = 1; i <= n; ++i) {
      if (ipiv[i] != 1) {
        for (int j = 1; j <= n; ++j) {
          if (ipiv[j] == 0) {
            if (std::fabs(a[i][j]) >= big) {
              big = std::fabs(a[i][j]);
              irow = i;
              icol = j;
            }
          }
        }
      }
    }
    ipiv[icol] = ipiv[icol] + 1;
    if (irow != icol) {
      for (int j = 1; j <= n; ++j) {
        dum = a[irow][j];
        a[irow][j] = a[icol][j];
        a[icol][j] = dum;
      }
    }
    indxr[k] = irow;
    indxc[k] = icol;
    pivinv = 1.0 / a[icol][icol];
    a[icol][icol] = 1.0;
    for (int j = 1; j <= n; ++j) a[icol][j] = a[icol][j] * pivinv;
    for (int i = 1; i <= n; ++i) {
      if (i != icol) {
        dum = a[i][icol];
        a[i][icol] = 0.0;
        for (int j = 1; j <= n; ++j) a[i][j] = a[i][j] - a[icol][j] * dum;
      }
    }
  }
  for (int k = n; k >= 1; --k) {
    if (indxr[k] != indxc[k]) {
      for (int i = 1; i <= n; ++i) {
        dum = a[i][indxr[k]];
        a[i][indxr[k]] = a[i][indxc[k]];
        a[i][indxc[k]] = dum;
      }
    }
  }
}

// calc_urban_aero_fields (1 point)
void calc_urban_aero_fields(double wrr, double hwr, double hgt, double& ztm, double& disp) {
  const double sc_hwr = hwr / conversions_mod::pi;
  const double d_h = 1.0 - wrr * frpow(urb_a, wrr - 1.0);
  disp = d_h * hgt;
  ztm = frpow(urb_cdz * (1.0 - d_h) * sc_hwr * wrr / urb_kappa2, -0.5);
  ztm = (1.0 - d_h) * std::exp(-1.0 * ztm);
  ztm = ztm * hgt;
  ztm = fmax2(ztm, urb_z0m_mat);
}

// urbanemis: effective emissivity of the urban canyon
double urbanemis(double hwr, double emisr, double emiss, double emisw) {
  const int n = 3;
  double g[4][4];
  const double aa = frpow(1.0 + frpow(hwr, 2.0), 0.5) - hwr;
  const double bb = frpow(1.0 + frpow(1.0 / hwr, 2.0), 0.5) - (1.0 / hwr);
  const double cc = 1.0 - aa;
  const double dd = (1.0 - bb) / 2.0;
  g[1][1] = 1.0;
  g[1][2] = -cc * (1.0 - emisr);
  g[1][3] = -aa * (1.0 - emisr);
  g[2][1] = -dd * (1.0 - emisw);
  g[2][2] = 1.0 - (bb * (1.0 - emisw));
  g[2][3] = -dd * (1.0 - emisw);
  g[3][1] = -aa * (1.0 - emiss);
  g[3][2] = -cc * (1.0 - emiss);
  g[3][3] = 1.0;
  matinv(g, n);
  const double emisrratio = emisr / (1.0 - emisr);
  const double emiswratio = emisw / (1.0 - emisw);
  const double sigmalw = (emisrratio * g[1][3]) + (2.0 * hwr * emiswratio * g[2][3]);
  return sigmalw;
}

}  // namespace

void process_urban_code(int32_t /*nlayers*/, const double* urbwrr, const double* urbhwr,
                        const double* urbhgt, double* urbztm, double* urbdisp, const double* urbemisw,
                        const double* urbemisr, double* urbemisc, int32_t ndf_2d, int32_t undf_2d,
                        const int32_t* map_2d) {
  const int np = ndf_2d > 0 ? undf_2d / ndf_2d : 1;
  for (int i = 1; i <= np; ++i) {
    const int m = map_2d[(i - 1) * ndf_2d];  // map_2d(1,i): base dof, 1-based
    double ztm, disp;
    calc_urban_aero_fields(urbwrr[m - 1], urbhwr[m - 1], urbhgt[m - 1], ztm, disp);
    urbztm[m - 1] = ztm;
    urbdisp[m - 1] = disp;
    if (l_moruses_emissivity && urbhwr[m - 1] > 0.0)
      urbemisc[m - 1] = urbanemis(urbhwr[m - 1], urbemisr[m - 1], urb_emiss, urbemisw[m - 1]);
  }
}

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  l_moruses_emissivity = ctx.config.get_logical("jules_urban", "l_moruses_emissivity", false);
  process_urban_code(r.i4s("nlayers_urbwrr"), r.r8("urbwrr_data"), r.r8("urbhwr_data"), r.r8("urbhgt_data"),
                     r.r8("urbztm_data"), r.r8("urbdisp_data"), r.r8("urbemisw_data"), r.r8("urbemisr_data"),
                     r.r8("urbemisc_data"), r.i4s("ndf_ads1_urbwrr"), r.i4s("undf_ads1_urbwrr"),
                     r.i4("map_ads1_urbwrr"));
}

}  // namespace

LFRIC_KCAP_KERNEL("process_urban", run);

}  // namespace lfric::physics
