// cosp_mod (cosp_mod.f90 `cosp`), with the parts of the COSP driver it reaches for the ISCCP simulator:
//   cosp.f90 cosp_simulator (ISCCP branch: Lisccp_subcolumn / Lisccp_column), cosp_init (cosp_isccp_init),
//   icarus.f90 icarus_subcolumn and icarus_column, cosp_stats.f90 hist2D.
// Hand-ported (whole-array expressions written per profile, same order of the floating-point operations).
// COSP works in single precision (cosp_kinds: wp = sp): every `real(wp)` here is a float, with the mixed
// float/double expressions typed as gfortran types them.
// CALIPSO (phase 3): cosp_radiative_properties -> lidar_optics, lidar_subcolumn, lidar_column with
// cosp_change_vertical_grid and cosp_cldfrac, and the cosp_mod fill of the CALIPSO diagnostics.
// Not ported (never run in glob-gal10-clim-cosp): CloudSat, MODIS, MISR, PARASOL, RTTOV, cosp_errorCheck (input validation only), the
// isccp outputs nothing reads (mean albedo, mean cloud-top pressure, mean tau, total cloud area, mean TB, box TB).
#include "interfaces/socrates_interface/kernel/cosp_mod.hpp"

#include <cmath>
#include <limits>
#include <cstdlib>
#include <stdexcept>
#include <vector>

#include "support/fortran32.hpp"

namespace lfric::physics::cosp_mod {

namespace {

using wp = float;

// mod_cosp_config
constexpr wp r_undef = -1.0e30f;
constexpr int numISCCPTauBins = 7;
constexpr int numISCCPPresBins = 7;
constexpr wp isccp_histTau[numISCCPTauBins + 1] = {0.0f, 0.3f, 1.3f, 3.6f, 9.4f, 23.0f, 60.0f, 10000.0f};
constexpr wp isccp_histPres[numISCCPPresBins + 1] = {0.0f, 180.0f, 310.0f, 440.0f, 560.0f, 680.0f, 800.0f, 10000.0f};

// cosp_input_mod defaults (LFRic never sets them)
constexpr int cosp_isccp_topheight = 1;
constexpr int cosp_isccp_topheight_direction = 2;
constexpr wp cosp_emsfc_lw = 0.99f;

// cosp_isccp_init: the cloud-top height determination
int isccp_top_height = 0;
int isccp_top_height_direction = 0;

// cosp_phys_constants
constexpr wp amw = 18.01534f;
constexpr wp amd = 28.9644f;
constexpr wp avo = 6.023e23f;
constexpr wp grav = 9.806650f;

// icarus parameters
// tauchk = -1._wp*log(0.9999999_wp): a compile-time constant in the Fortran (correctly rounded)
inline wp tauchk_value() { return static_cast<wp>(-std::log(static_cast<double>(0.9999999f))); }
const wp tauchk = tauchk_value();
constexpr wp isccp_taumin = 0.3f;
constexpr wp pstd = 1013250.0f;
constexpr wp isccp_t0 = 296.0f;
constexpr wp output_missing_value = -1.0e30f;

// ICARUS_SUBCOLUMN for isccp_top_height = 1 (the only one that runs). (np, ncol, nlev) arrays are index
// l + np*(c + ncol*k) (0-based); (np, nlev) are l + np*k; the 1-based Fortran levels are written with lambdas.
// meantbclr, boxttop and levmatch are not stored (nothing reads them); the clear-sky brightness temperature is
// still computed since the clear boxes take it as their cloud-top temperature.
void icarus_subcolumn(int np, int ncol, int nlev, const std::vector<int>& sunlit, const std::vector<wp>& dtau,
                      const std::vector<wp>& demIN, const std::vector<wp>& skt, wp emsfc_lw, const std::vector<wp>& qv,
                      const std::vector<wp>& at, const std::vector<wp>& pfull, const std::vector<wp>& phalf,
                      std::vector<wp>& boxtau, std::vector<wp>& boxptop) {
  if (isccp_top_height != 1) throw std::runtime_error("cosp: ISCCP cloud-top height methods other than 1 are not ported");
  std::vector<wp> dem_wv(nlev + 1), tau(ncol), fluxtop(ncol), trans_layers_above(ncol), tb(ncol), ptop(ncol);
  std::vector<int> match(nlev);

  for (int j = 0; j < np; ++j) {
    auto AT = [&](int k) { return at[j + std::size_t(np) * (k - 1)]; };
    auto PF = [&](int k) { return pfull[j + std::size_t(np) * (k - 1)]; };
    auto PH = [&](int k) { return phalf[j + std::size_t(np) * (k - 1)]; };
    auto QV = [&](int k) { return qv[j + std::size_t(np) * (k - 1)]; };
    auto DTAU = [&](int c, int k) { return dtau[j + std::size_t(np) * ((c - 1) + std::size_t(ncol) * (k - 1))]; };
    auto DEM = [&](int c, int k) { return demIN[j + std::size_t(np) * ((c - 1) + std::size_t(ncol) * (k - 1))]; };

    // Compute cloud optical depth for each column by summing up subcolumns
    for (int c = 1; c <= ncol; ++c) {
      wp s = 0.0f;
      for (int k = 1; k <= nlev; ++k) s = s + DTAU(c, k);
      tau[c - 1] = s;
    }
    // Set tropopause values
    wp ptrop = 5000.0f, attropmin = 400.0f, atmax = 0.0f, attrop = 120.0f;
    int itrop = 1;
    for (int ilev = 1; ilev <= nlev; ++ilev) {
      if (PF(ilev) < 40000.0f && PF(ilev) > 5000.0f && AT(ilev) < attropmin) {
        ptrop = PF(ilev);
        attropmin = AT(ilev);
        attrop = attropmin;
        itrop = ilev;
      }
    }
    for (int ilev = 1; ilev <= nlev; ++ilev)
      atmax = (AT(ilev) > atmax && ilev >= itrop) ? AT(ilev) : atmax;

    // Clear-sky radiance calculation: water vapour continuum emissivity
    for (int ilev = 1; ilev <= nlev; ++ilev) {
      const wp press = PF(ilev) * 10.0f;
      const wp dpress = (PH(ilev + 1) - PH(ilev)) * 10.0f;
      const wp atmden = dpress / (grav * 100.0f);
      const wp rvh20 = QV(ilev) * amd / amw;
      const wp wk = rvh20 * avo * atmden / amd;
      const wp rhoave = (press / pstd) * (isccp_t0 / AT(ilev));
      const wp rh20s = rvh20 * rhoave;
      const wp rfrgn = rhoave - rh20s;
      const wp tmpexp = std::exp(-0.02f * (AT(ilev) - isccp_t0));
      const wp tauwv = wk * 1.e-20f * ((0.0224697f * rh20s * tmpexp) + (3.41817e-7f * rfrgn)) * 0.98f;
      dem_wv[ilev] = 1.0f - std::exp(-1.0f * tauwv);
    }
    wp fluxtop_clrsky = 0.0f;
    wp trans_layers_above_clrsky = 1.0f;
    for (int ilev = 1; ilev <= nlev; ++ilev) {
      // Black body emission at temperature of the layer
      const wp bb = 1.0f / (std::exp(1307.27f / AT(ilev)) - 1.0f);
      fluxtop_clrsky = fluxtop_clrsky + dem_wv[ilev] * bb * trans_layers_above_clrsky;
      trans_layers_above_clrsky = trans_layers_above_clrsky * (1.0f - dem_wv[ilev]);
    }
    // Add in surface emission
    {
      const wp bb = 1.0f / (std::exp(1307.27f / skt[j]) - 1.0f);
      fluxtop_clrsky = fluxtop_clrsky + emsfc_lw * bb * trans_layers_above_clrsky;
    }
    const wp meantbclr = 1307.27f / (std::log(1.0f + (1.0f / fluxtop_clrsky)));

    // All-sky radiance calculation
    for (int c = 0; c < ncol; ++c) {
      fluxtop[c] = 0.0f;
      trans_layers_above[c] = 1.0f;
    }
    for (int ilev = 1; ilev <= nlev; ++ilev) {
      const wp bb = 1.0f / (std::exp(1307.27f / AT(ilev)) - 1.0f);
      for (int ibox = 1; ibox <= ncol; ++ibox) {
        const wp dem = (DEM(ibox, ilev) == 0.0f) ? dem_wv[ilev] : 1.0f - (1.0f - DEM(ibox, ilev)) * (1.0f - dem_wv[ilev]);
        fluxtop[ibox - 1] = fluxtop[ibox - 1] + dem * bb * trans_layers_above[ibox - 1];
        trans_layers_above[ibox - 1] = trans_layers_above[ibox - 1] * (1.0f - dem);
      }
    }
    {
      const wp bb = 1.0f / (std::exp(1307.27f / skt[j]) - 1.0f);
      for (int ibox = 1; ibox <= ncol; ++ibox)
        fluxtop[ibox - 1] = fluxtop[ibox - 1] + emsfc_lw * bb * trans_layers_above[ibox - 1];
    }

    // Cloud-top temperature: minimum brightness temperature and optical depth
    const wp btcmin = 1.0f / (std::exp(1307.27f / (attrop - 5.0f)) - 1.0f);
    for (int ibox = 1; ibox <= ncol; ++ibox) {
      const int c = ibox - 1;
      const wp transmax = (fluxtop[c] - btcmin) / (fluxtop_clrsky - btcmin);
      wp tauir = tau[c] / 2.13f;
      const wp taumin = -std::log(fmax2(fmin2(transmax, 0.9999999f), 0.001f));
      wp fluxtopinit = 0.0f;
      if (transmax > 0.001f && transmax <= 0.9999999f) {
        fluxtopinit = fluxtop[c];
        tauir = tau[c] / 2.13f;
      }
      for (int icycle = 1; icycle <= 2; ++icycle) {
        if (tau[c] > tauchk) {
          if (transmax > 0.001f && transmax <= 0.9999999f) {
            const wp emcld = 1.0f - std::exp(-1.0f * tauir);
            // The Fortran is built with -fdefault-real-8, so the unsuffixed literal 1. is a double and this whole
            // statement is evaluated in double precision, then rounded to wp (icarus.f90 line 373). With a tiny
            // emcld the float evaluation differs in the last bits and the cloud-top temperature with it.
            fluxtop[c] = static_cast<wp>(static_cast<double>(fluxtopinit) -
                                         ((1.0 - static_cast<double>(emcld)) * static_cast<double>(fluxtop_clrsky)));
            fluxtop[c] = fmax2(1.0e-06f, (fluxtop[c] / emcld));
            tb[c] = 1307.27f / (std::log(1.0f + (1.0f / fluxtop[c])));
            if (tb[c] > 260.0f) tauir = tau[c] / 2.56f;
          }
        }
      }
      if (tau[c] > tauchk) {
        tb[c] = 1307.27f / (std::log(1.0f + (1.0f / fluxtop[c])));
        if (tauir < taumin) {
          tb[c] = attrop - 5.0f;
          tau[c] = 2.13f * taumin;
        }
      }
      // Clear-sky brightness temperature
      if (tau[c] <= tauchk) tb[c] = meantbclr;
    }

    // Cloud-top pressure (radiatively determined)
    for (int ibox = 1; ibox <= ncol; ++ibox) {
      const int c = ibox - 1;
      // Find level whose temperature most closely matches brightness temperature
      int nmatch = 0;
      for (int k1 = 1; k1 <= nlev - 1; ++k1) {
        const int ilev = (isccp_top_height_direction == 2) ? nlev - k1 : k1;
        if (ilev >= itrop && ((AT(ilev) >= tb[c] && AT(ilev + 1) <= tb[c]) || (AT(ilev) <= tb[c] && AT(ilev + 1) >= tb[c]))) {
          nmatch = nmatch + 1;
          match[nmatch - 1] = ilev;
        }
      }
      if (nmatch >= 1) {
        const int k1 = match[nmatch - 1];
        const int k2 = k1 + 1;
        const wp logp1 = std::log(PF(k1));
        const wp logp2 = std::log(PF(k2));
        const wp atd = fmax2(tauchk, std::fabs(AT(k2) - AT(k1)));
        const wp logp = logp1 + (logp2 - logp1) * std::fabs(tb[c] - AT(k1)) / atd;
        ptop[c] = std::exp(logp);
      } else {
        ptop[c] = 0.0f;
        if (tb[c] <= attrop) ptop[c] = ptrop;
        if (tb[c] >= atmax) ptop[c] = PF(nlev);
      }
      if (tau[c] <= tauchk) ptop[c] = 0.0f;
    }

    // Compute subcolumn pressure and optical depth
    for (int ibox = 1; ibox <= ncol; ++ibox) {
      const std::size_t o = std::size_t(j) + std::size_t(np) * (ibox - 1);
      boxtau[o] = output_missing_value;
      boxptop[o] = output_missing_value;
      if (tau[ibox - 1] > tauchk && ptop[ibox - 1] > 0.0f) {
        if (sunlit[j] == 1) {
          boxtau[o] = tau[ibox - 1];
          boxptop[o] = ptop[ibox - 1];
        }
      }
    }
  }
}

// hist2D (cosp_stats): joint histogram of (var1, var2) over npts points
void hist2D(const wp* var1, const wp* var2, int npts, const wp* bin1, int nbin1, const wp* bin2, int nbin2,
            wp* jointHist /* (nbin1, nbin2) */) {
  for (int ij = 2; ij <= nbin1 + 1; ++ij) {
    for (int ik = 2; ik <= nbin2 + 1; ++ik) {
      int cnt = 0;
      for (int q = 0; q < npts; ++q)
        if (var1[q] >= bin1[ij - 2] && var1[q] < bin1[ij - 1] && var2[q] >= bin2[ik - 2] && var2[q] < bin2[ik - 1]) ++cnt;
      jointHist[(ij - 2) + nbin1 * (ik - 2)] = static_cast<wp>(cnt);
    }
  }
}

// ICARUS_column, the joint-histogram part: fq_isccp(npoints, 7, 7), index j + np*(a + 7*b)
void icarus_column_fq(int np, int ncol, const std::vector<wp>& boxtau, const std::vector<wp>& boxptop_hPa,
                      const std::vector<int>& sunlit, std::vector<wp>& fq_isccp) {
  std::vector<wp> boxtau_tmp(ncol), boxptop_tmp(ncol), fq_isccp_tmp(numISCCPTauBins * numISCCPPresBins);
  // Reset frequencies
  for (int ilev = 0; ilev < 7; ++ilev)
    for (int ilev2 = 0; ilev2 < 7; ++ilev2)
      for (int j = 0; j < np; ++j)
        fq_isccp[j + std::size_t(np) * (ilev + 7 * ilev2)] = (sunlit[j] == 1) ? 0.0f : output_missing_value;
  // Compute the joint-histogram for the points that are sunlit
  for (int j = 0; j < np; ++j) {
    if (sunlit[j] == 1) {
      for (int c = 0; c < ncol; ++c) {
        boxtau_tmp[c] = boxtau[j + std::size_t(np) * c];
        boxptop_tmp[c] = boxptop_hPa[j + std::size_t(np) * c];
      }
      hist2D(boxtau_tmp.data(), boxptop_tmp.data(), ncol, isccp_histTau, numISCCPTauBins, isccp_histPres,
             numISCCPPresBins, fq_isccp_tmp.data());
      for (int b = 0; b < numISCCPPresBins; ++b)
        for (int a = 0; a < numISCCPTauBins; ++a)
          fq_isccp[j + std::size_t(np) * (a + 7 * b)] = fq_isccp_tmp[a + numISCCPTauBins * b] / static_cast<wp>(ncol);
    }
  }
  // Represent in percent
  for (auto& v : fq_isccp)
    if (v != output_missing_value) v = v * 100.0f;
}


// ======================================================================================================
// CALIPSO (phase 3): cosp_calipso_init, cosp_init's vertical grid, lidar_optics (cosp_optics.f90),
// lidar_subcolumn / lidar_column / cosp_cldfrac (lidar_simulator.f90), cosp_change_vertical_grid and hist1D
// (cosp_stats.f90). (np, ...) arrays have the point index fastest: (np, nlev) l + np*k, (np, ncol, nlev)
// l + np*(c + ncol*k) (0-based k, c, l).
// Not ported because nothing reads their results in LFRic: cosp_opaq (the OPAQ cloud types), the cloud
// temperature and low/mid/high phase diagnostics of cosp_cldfrac (lidarcldtemp, cldlayerphase, phases 4-6 of
// lidarcldphase), lidarcld, tautot_S_liq/ice (PARASOL), the ground-based and ATLID variants (not run).
// ======================================================================================================
constexpr int SR_BINS = 15;
constexpr int Nlvgrid = 40;
constexpr wp r_ground = -1.0e20f;
constexpr wp S_cld = 5.0f, S_att = 0.01f, S_cld_att = 30.0f;
constexpr wp calipso_histBsct[SR_BINS + 1] = {-1.0f, 0.01f, 1.2f, 3.0f,  5.0f,  7.0f,  10.0f, 15.0f,
                                              20.0f, 25.0f, 30.0f, 40.0f, 50.0f, 60.0f, 80.0f, 999.0f};
// cosp_phys_constants (rd, km, rholiq; grav is above) and cosp_math_constants pi = acos(-1._wp)
constexpr wp rholiq = 1000.0f;
constexpr wp rd = 287.04f;
constexpr wp km = 1.38e-23f;
const wp pi_wp = static_cast<wp>(std::acos(-1.0f));
// cosp_calipso_init
constexpr wp calipso_Alpha = 0.2904f, calipso_Beta = 0.4099f, calipso_Gamma = 0.009f;

inline bool cldy_at_(wp xv) { return xv > S_cld && xv != r_undef; }

// cosp_init: Nlvgrid = 40 levels on the CloudSat grid (zstep = 480 m), stored top first as in the Fortran
struct VGrid {
  wp zl[Nlvgrid], zu[Nlvgrid];
  VGrid() {
    const wp zstep = 480.0f;
    for (int i = 1; i <= Nlvgrid; ++i) {
      zl[Nlvgrid - i] = static_cast<wp>(i - 1) * zstep;
      zu[Nlvgrid - i] = static_cast<wp>(i) * zstep;
    }
  }
};

// lidar_optics for lidar_freq = 532, ice_type = 0, spaceborne (the only case that runs), npart = 4 with the
// convective liquid and ice (q_cvliq, q_cvice, cv_radliq, cv_radice) all zero in LFRic.
void lidar_optics(int np, int ncol, int nlev, int ice_type, const std::vector<wp>& q_lsliq, const std::vector<wp>& q_lsice,
                  const std::vector<wp>& ls_radliq, const std::vector<wp>& ls_radice, const std::vector<wp>& pres,
                  const std::vector<wp>& presf, const std::vector<wp>& temp, std::vector<wp>& beta_mol,
                  std::vector<wp>& betatot, std::vector<wp>& tau_mol, std::vector<wp>& tautot,
                  std::vector<wp>& betatot_ice, std::vector<wp>& betatot_liq, std::vector<wp>& tautot_ice,
                  std::vector<wp>& tautot_liq) {
  if (ice_type != 0) throw std::runtime_error("cosp: lidar_optics with non-spherical ice (ice_type 1) is not ported");
  constexpr int npart = 4;
  constexpr wp rhoice = 0.5e+03f;
  constexpr wp Cmol_532nm = 6.2446e-32f;
  constexpr wp rdiffm_532nm = 0.7f;
  constexpr wp Qscat = 2.0f;
  const wp Cmol = Cmol_532nm, rdiffm = rdiffm_532nm;
  const wp rhopart[npart] = {rholiq, rhoice, rholiq, rhoice};
  const wp polpart[npart][5] = {{2.6980e-8f, -3.7701e-6f, 1.6594e-4f, -0.0024f, 0.0626f},
                                {-1.0176e-8f, 1.7615e-6f, -1.0480e-4f, 0.0019f, 0.0460f},
                                {2.6980e-8f, -3.7701e-6f, 1.6594e-4f, -0.0024f, 0.0626f},
                                {-1.0176e-8f, 1.7615e-6f, -1.0480e-4f, 0.0019f, 0.0460f}};
  const wp c_alpha_mol = 8.0f * pi_wp / 3.0f;
  const wp c34 = 3.0f / 4.0f * Qscat;
  const std::size_t NP = np;
  auto P3 = [&](int j, int c, int k) { return std::size_t(j) + NP * (std::size_t(c) + std::size_t(ncol) * k); };

  std::vector<wp> rhoair(nlev), zheight(nlev + 1), alpha_mol(nlev);
  std::vector<wp> rad_part(npart * nlev), kp_part(npart * nlev), alpha_part(npart * nlev), tau_part(npart * nlev),
      qpart(npart * nlev);
  auto I = [&](int i, int k) { return std::size_t(i) * nlev + k; };

  for (int j = 0; j < np; ++j) {
    auto PR = [&](int k) { return pres[j + NP * k]; };
    auto TE = [&](int k) { return temp[j + NP * k]; };
    auto PF = [&](int k) { return presf[j + NP * k]; };  // (np, nlev+1)
    // Effective radius particles (the convective ones are zero)
    for (int k = 0; k < nlev; ++k) {
      rad_part[I(0, k)] = ls_radliq[j + NP * k];
      rad_part[I(1, k)] = ls_radice[j + NP * k];
      rad_part[I(2, k)] = 0.0f;
      rad_part[I(3, k)] = 0.0f;
    }
    for (int i = 0; i < npart; ++i)
      for (int k = 0; k < nlev; ++k) {
        rad_part[I(i, k)] = fmax2(rad_part[I(i, k)], 0.0f);
        rad_part[I(i, k)] = fmin2(rad_part[I(i, k)], 70.0e-6f);
      }
    // Density (clear-sky air)
    for (int k = 0; k < nlev; ++k) rhoair[k] = PR(k) / (rd * TE(k));
    // Altitude at half pressure levels
    zheight[nlev] = 0.0f;
    for (int k = nlev - 1; k >= 0; --k) zheight[k] = zheight[k + 1] - (PF(k) - PF(k + 1)) / (rhoair[k] * grav);
    // Molecular alpha, beta and optical thickness
    for (int k = 0; k < nlev; ++k) {
      beta_mol[j + NP * k] = PR(k) / km / TE(k) * Cmol;
      alpha_mol[k] = c_alpha_mol * beta_mol[j + NP * k];
      tau_mol[j + NP * k] = alpha_mol[k] * (zheight[k] - zheight[k + 1]);
    }
    for (int k = 1; k < nlev; ++k) tau_mol[j + NP * k] = tau_mol[j + NP * k] + tau_mol[j + NP * (k - 1)];
    for (int c = 0; c < ncol; ++c)
      for (int k = 0; k < nlev; ++k) {
        betatot[P3(j, c, k)] = beta_mol[j + NP * k];
        tautot[P3(j, c, k)] = tau_mol[j + NP * k];
        betatot_liq[P3(j, c, k)] = betatot[P3(j, c, k)];
        betatot_ice[P3(j, c, k)] = betatot[P3(j, c, k)];
        tautot_liq[P3(j, c, k)] = tautot[P3(j, c, k)];
        tautot_ice[P3(j, c, k)] = tautot[P3(j, c, k)];
      }
    // Polynomials kp_lidar derived from Mie theory
    for (int i = 0; i < npart; ++i)
      for (int k = 0; k < nlev; ++k) {
        if (rad_part[I(i, k)] > 0.0f) {
          const wp x = rad_part[I(i, k)] * 1.0e6f;
          const wp x2 = x * x;
          const wp x4 = x2 * x2;
          const wp x3 = x2 * x;
          kp_part[I(i, k)] = polpart[i][0] * x4 + polpart[i][1] * x3 + polpart[i][2] * x2 + polpart[i][3] * x + polpart[i][4];
        } else {
          kp_part[I(i, k)] = 0.0f;
        }
      }
    // Loop over all subcolumns
    for (int c = 0; c < ncol; ++c) {
      for (int k = 0; k < nlev; ++k) {
        qpart[I(0, k)] = q_lsliq[P3(j, c, k)];
        qpart[I(1, k)] = q_lsice[P3(j, c, k)];
        qpart[I(2, k)] = 0.0f;
        qpart[I(3, k)] = 0.0f;
      }
      for (int i = 0; i < npart; ++i)
        for (int k = 0; k < nlev; ++k) {
          if (rad_part[I(i, k)] > 0.0f)
            alpha_part[I(i, k)] = c34 * rhoair[k] * qpart[I(i, k)] / (rhopart[i] * rad_part[I(i, k)]);
          else
            alpha_part[I(i, k)] = 0.0f;
        }
      for (int i = 0; i < npart; ++i)
        for (int k = 0; k < nlev; ++k) tau_part[I(i, k)] = rdiffm * alpha_part[I(i, k)];
      for (int i = 0; i < npart; ++i) {
        for (int k = 0; k < nlev; ++k) tau_part[I(i, k)] = tau_part[I(i, k)] * (zheight[k] - zheight[k + 1]);
        for (int k = 1; k < nlev; ++k) tau_part[I(i, k)] = tau_part[I(i, k)] + tau_part[I(i, k - 1)];
      }
      for (int i = 0; i < npart; ++i)
        for (int k = 0; k < nlev; ++k) {
          betatot[P3(j, c, k)] = betatot[P3(j, c, k)] + kp_part[I(i, k)] * alpha_part[I(i, k)];
          tautot[P3(j, c, k)] = tautot[P3(j, c, k)] + tau_part[I(i, k)];
        }
      for (int k = 0; k < nlev; ++k) {
        const std::size_t o = P3(j, c, k);
        betatot_ice[o] = betatot_ice[o] + kp_part[I(1, k)] * alpha_part[I(1, k)] + kp_part[I(3, k)] * alpha_part[I(3, k)];
        tautot_ice[o] = tautot_ice[o] + tau_part[I(1, k)] + tau_part[I(3, k)];
        betatot_liq[o] = betatot_liq[o] + kp_part[I(0, k)] * alpha_part[I(0, k)] + kp_part[I(2, k)] * alpha_part[I(2, k)];
        tautot_liq[o] = tautot_liq[o] + tau_part[I(0, k)] + tau_part[I(2, k)];
      }
    }
  }
}

// cmp_backsignal on one profile (contiguous levels)
void cmp_backsignal(int nlev, const wp* beta, const wp* tau, wp* pnorm) {
  pnorm[0] = beta[0] / (2.0f * tau[0]) * (1.0f - std::exp(-2.0f * tau[0]));
  for (int k = 1; k < nlev; ++k) {
    const wp tautot_lay = tau[k] - tau[k - 1];
    if (tautot_lay > 0.0f)
      pnorm[k] = beta[k] * std::exp(-2.0f * tau[k - 1]) / (2.0f * tautot_lay) * (1.0f - std::exp(-2.0f * tautot_lay));
    else
      // This must never happen, but just in case, to avoid div. by 0
      pnorm[k] = beta[k] * std::exp(-2.0f * tau[k - 1]);
  }
}

// cmp_beta on one profile
void cmp_beta(int nlev, const wp* pnorm, const wp* tau, wp* beta) {
  const wp epsrealwp = std::numeric_limits<wp>::epsilon();
  beta[0] = pnorm[0] * (2.0f * tau[0]) / (1.0f - std::exp(-2.0f * tau[0]));
  for (int k = 1; k < nlev; ++k) {
    const wp tautot_lay = tau[k] - tau[k - 1];
    if (std::exp(-2.0f * tau[k - 1]) > epsrealwp) {
      if (tautot_lay > 0.0f)
        beta[k] = pnorm[k] / std::exp(-2.0f * tau[k - 1]) * (2.0f * tautot_lay) / (1.0f - std::exp(-2.0f * tautot_lay));
      else
        beta[k] = pnorm[k] / std::exp(-2.0f * tau[k - 1]);
    } else {
      beta[k] = pnorm[k] / epsrealwp;
    }
  }
}

// lidar_subcolumn (spaceborne, with the phase optics): pmol (np, nlev), pnorm and pnorm_perp_tot (np, ncol, nlev)
void lidar_subcolumn(int np, int ncol, int nlev, const std::vector<wp>& beta_mol, const std::vector<wp>& tau_mol,
                     const std::vector<wp>& betatot, const std::vector<wp>& tautot, const std::vector<wp>& betatot_ice,
                     const std::vector<wp>& tautot_ice, const std::vector<wp>& betatot_liq,
                     const std::vector<wp>& tautot_liq, std::vector<wp>& pmol, std::vector<wp>& pnorm,
                     std::vector<wp>& pnorm_perp_tot) {
  const std::size_t NP = np;
  auto P3 = [&](int j, int c, int k) { return std::size_t(j) + NP * (std::size_t(c) + std::size_t(ncol) * k); };
  const wp mol_perp_denom = 1.0f + 1.0f / 0.0284f;
  std::vector<wp> b(nlev), t(nlev), tice(nlev), tliq(nlev), pm(nlev), pn(nlev), pn_ice(nlev), pn_liq(nlev), pp_ice(nlev),
      pp_liq(nlev), bp_ice(nlev), bp_liq(nlev);
  for (int j = 0; j < np; ++j) {
    // Molecular signal
    for (int k = 0; k < nlev; ++k) {
      b[k] = beta_mol[j + NP * k];
      t[k] = tau_mol[j + NP * k];
    }
    cmp_backsignal(nlev, b.data(), t.data(), pm.data());
    for (int k = 0; k < nlev; ++k) pmol[j + NP * k] = pm[k];
    for (int c = 0; c < ncol; ++c) {
      // Total, ice only and liquid only backscatter signal
      for (int k = 0; k < nlev; ++k) {
        b[k] = betatot[P3(j, c, k)];
        t[k] = tautot[P3(j, c, k)];
      }
      cmp_backsignal(nlev, b.data(), t.data(), pn.data());
      for (int k = 0; k < nlev; ++k) pnorm[P3(j, c, k)] = pn[k];
      for (int k = 0; k < nlev; ++k) {
        b[k] = betatot_ice[P3(j, c, k)];
        tice[k] = tautot_ice[P3(j, c, k)];
      }
      cmp_backsignal(nlev, b.data(), tice.data(), pn_ice.data());
      for (int k = 0; k < nlev; ++k) {
        b[k] = betatot_liq[P3(j, c, k)];
        tliq[k] = tautot_liq[P3(j, c, k)];
      }
      cmp_backsignal(nlev, b.data(), tliq.data(), pn_liq.data());
      // Perpendicular fields
      for (int k = 0; k < nlev; ++k) {
        pp_ice[k] = calipso_Alpha * pn_ice[k];
        pp_liq[k] = 1000.0f * calipso_Beta * (pn_liq[k] * pn_liq[k]) + calipso_Gamma * pn_liq[k];
      }
      cmp_beta(nlev, pp_ice.data(), tice.data(), bp_ice.data());
      cmp_beta(nlev, pp_liq.data(), tliq.data(), bp_liq.data());
      // Total perpendicular lidar signal: upper layer
      {
        const wp tt = tautot[P3(j, c, 0)];
        if (tt > 0.0f)
          pnorm_perp_tot[P3(j, c, 0)] =
              (bp_ice[0] + bp_liq[0] - (beta_mol[j] / mol_perp_denom)) / (2.0f * tt) * (1.0f - std::exp(-2.0f * tt));
        else
          pnorm_perp_tot[P3(j, c, 0)] = 0.0f;
      }
      // Other layers
      for (int k = 1; k < nlev; ++k) {
        const wp tautot_lay = tautot[P3(j, c, k)] - tautot[P3(j, c, k - 1)];
        if (pnorm[P3(j, c, k)] == 0.0f) {
          pnorm_perp_tot[P3(j, c, k)] = 0.0f;
        } else if (tautot_lay > 0.0f) {
          pnorm_perp_tot[P3(j, c, k)] = (bp_ice[k] + bp_liq[k] - (beta_mol[j + NP * k] / mol_perp_denom)) *
                                        std::exp(-2.0f * tautot[P3(j, c, k - 1)]) / (2.0f * tautot_lay) *
                                        (1.0f - std::exp(-2.0f * tautot_lay));
        } else {
          pnorm_perp_tot[P3(j, c, k)] = (bp_ice[k] + bp_liq[k] - (beta_mol[j + NP * k] / mol_perp_denom)) *
                                        std::exp(-2.0f * tautot[P3(j, c, k - 1)]);
        }
      }
    }
  }
}

// cosp_change_vertical_grid (no log units): y (np, ncol, nlev) on the old grid (zfull, zhalf (np, nlev)) to
// r (np, ncol, ng) on the new grid
void cosp_change_vertical_grid(int np, int ncol, int nlev, const std::vector<wp>& zfull, const std::vector<wp>& zhalf,
                               const std::vector<wp>& y, int ng, const wp* newgrid_bot, const wp* newgrid_top,
                               std::vector<wp>& r) {
  const std::size_t NP = np;
  auto P3 = [&](int j, int c, int k) { return std::size_t(j) + NP * (std::size_t(c) + std::size_t(ncol) * k); };
  r.assign(NP * ncol * ng, 0.0f);
  std::vector<wp> oldgrid_bot(nlev), oldgrid_top(nlev);
  for (int i = 0; i < np; ++i) {
    // Calculate tops and bottoms of new and old grids
    for (int l = 0; l < nlev; ++l) oldgrid_bot[l] = zhalf[i + NP * l];
    for (int l = 0; l < nlev - 1; ++l) oldgrid_top[l] = oldgrid_bot[l + 1];
    oldgrid_top[nlev - 1] = zfull[i + NP * (nlev - 1)] + zfull[i + NP * (nlev - 1)] - zhalf[i + NP * (nlev - 1)];
    int l = 0;  // Fortran index of level in the old grid
    for (int k = 1; k <= ng; ++k) {
      int Nw = 0;
      wp wt = 0.0f;
      for (;;) {
        l = l + 1;
        wp w = 0.0f;
        if (l > nlev) break;
        const wp dbb = oldgrid_bot[l - 1] - newgrid_bot[k - 1];
        const wp dtb = oldgrid_top[l - 1] - newgrid_bot[k - 1];
        const wp dbt = oldgrid_bot[l - 1] - newgrid_top[k - 1];
        const wp dtt = oldgrid_top[l - 1] - newgrid_top[k - 1];
        if (dbt >= 0.0f) break;  // Do next level in the new grid
        if (dtb > 0.0f) {
          if (dbb <= 0.0f) {
            if (dtt <= 0.0f) w = dtb;
            else w = newgrid_top[k - 1] - newgrid_bot[k - 1];
          } else {
            if (dtt <= 0.0f) w = oldgrid_top[l - 1] - oldgrid_bot[l - 1];
            else w = -dbt;
          }
          // If layers overlap (w/=0), then accumulate
          if (w != 0.0f) {
            Nw = Nw + 1;
            wt = wt + w;
            for (int j = 0; j < ncol; ++j) r[P3(i, j, k - 1)] = r[P3(i, j, k - 1)] + w * y[P3(i, j, l - 1)];
          }
        }
      }
      l = l - 2;
      if (l < 1) l = 0;
      // Calculate average in new grid
      if (Nw > 0)
        for (int j = 0; j < ncol; ++j) r[P3(i, j, k - 1)] = r[P3(i, j, k - 1)] / wt;
    }
  }
  // Set points under surface to R_GROUND
  for (int k = 1; k <= ng; ++k)
    for (int j = 0; j < ncol; ++j)
      for (int i = 0; i < np; ++i)
        if (!(newgrid_top[k - 1] > zhalf[i])) r[P3(i, j, k - 1)] = r_ground;
}

// hist1D: histogram of var (npts values) into the bins; R_UNDEF everywhere if any value is R_GROUND
void hist1d(int npts, const wp* var, int nbins, const wp* bins, wp* out) {
  for (int ij = 2; ij <= nbins + 1; ++ij) {
    int cnt = 0;
    for (int q = 0; q < npts; ++q)
      if (var[q] >= bins[ij - 2] && var[q] < bins[ij - 1]) ++cnt;
    out[ij - 2] = static_cast<wp>(cnt);
    int cg = 0;
    for (int q = 0; q < npts; ++q)
      if (var[q] == r_ground) ++cg;
    if (cg >= 1) out[ij - 2] = r_undef;
  }
}

// lidar_column for 'calipso' with use_vgrid: inputs on the model grid (level 1 = top), pnorm/pnorm_perp
// (np, ncol, nlev), pmol/pplay/zlev/zlev_half/tmp (np, nlev); outputs cfad2 (np, SR_BINS, Nlvgrid), cldlayer
// (np, 4: low, mid, high, total), lidarcldphase (np, Nlvgrid, 3: ice, liquid, undefined), cloud fractions in percent.
void lidar_column(const VGrid& vg, int np, int ncol, int nlev, const std::vector<wp>& pnorm, const std::vector<wp>& pmol,
                  const std::vector<wp>& pplay, const std::vector<wp>& zlev, const std::vector<wp>& zlev_half,
                  const std::vector<wp>& tmp, const std::vector<wp>& pnorm_perp, std::vector<wp>& cfad2,
                  std::vector<wp>& cldlayer, std::vector<wp>& lidarcldphase) {
  const int llm = Nlvgrid;
  const std::size_t NP = np;
  auto P3 = [&](int j, int c, int k) { return std::size_t(j) + NP * (std::size_t(c) + std::size_t(ncol) * k); };
  // Vertically regrid input data (the old grid is flipped to bottom first)
  std::vector<wp> zlev_tmp(NP * nlev), zlev_half_tmp(NP * nlev), ph_in(NP * nlev), betamol_in(NP * nlev), t_in(NP * nlev),
      pnorm_in(NP * ncol * nlev), pnorm_perp_in(NP * ncol * nlev);
  for (int k = 0; k < nlev; ++k)
    for (int j = 0; j < np; ++j) {
      const std::size_t src = j + NP * (nlev - 1 - k), dst = j + NP * k;
      ph_in[dst] = pplay[src];
      zlev_tmp[dst] = zlev[src];
      zlev_half_tmp[dst] = zlev_half[src];
      betamol_in[dst] = pmol[src];
      t_in[dst] = tmp[src];
    }
  for (int k = 0; k < nlev; ++k)
    for (int c = 0; c < ncol; ++c)
      for (int j = 0; j < np; ++j) {
        pnorm_in[P3(j, c, k)] = pnorm[P3(j, c, nlev - 1 - k)];
        pnorm_perp_in[P3(j, c, k)] = pnorm_perp[P3(j, c, nlev - 1 - k)];
      }
  wp vgrid_zl_tmp[Nlvgrid], vgrid_zu_tmp[Nlvgrid];
  for (int k = 0; k < llm; ++k) {
    vgrid_zl_tmp[k] = vg.zl[llm - 1 - k];
    vgrid_zu_tmp[k] = vg.zu[llm - 1 - k];
  }
  std::vector<wp> pplayFlip_tmp, betamolFlip_tmp, pnormFlip_tmp, tmpFlip_tmp, pnorm_perpFlip_tmp;
  cosp_change_vertical_grid(np, 1, nlev, zlev_tmp, zlev_half_tmp, ph_in, llm, vgrid_zl_tmp, vgrid_zu_tmp, pplayFlip_tmp);
  cosp_change_vertical_grid(np, 1, nlev, zlev_tmp, zlev_half_tmp, betamol_in, llm, vgrid_zl_tmp, vgrid_zu_tmp,
                            betamolFlip_tmp);
  cosp_change_vertical_grid(np, ncol, nlev, zlev_tmp, zlev_half_tmp, pnorm_in, llm, vgrid_zl_tmp, vgrid_zu_tmp,
                            pnormFlip_tmp);
  cosp_change_vertical_grid(np, 1, nlev, zlev_tmp, zlev_half_tmp, t_in, llm, vgrid_zl_tmp, vgrid_zu_tmp, tmpFlip_tmp);
  cosp_change_vertical_grid(np, ncol, nlev, zlev_tmp, zlev_half_tmp, pnorm_perp_in, llm, vgrid_zl_tmp, vgrid_zu_tmp,
                            pnorm_perpFlip_tmp);
  // (np, 1, llm) and (np, ncol, llm) with the new grid flipped back to top first
  std::vector<wp> pplayFlip(NP * llm), betamolFlip(NP * llm), tmpFlip(NP * llm), pnormFlip(NP * ncol * llm),
      pnorm_perpFlip(NP * ncol * llm);
  for (int k = 0; k < llm; ++k)
    for (int j = 0; j < np; ++j) {
      pplayFlip[j + NP * (llm - 1 - k)] = pplayFlip_tmp[j + NP * k];
      betamolFlip[j + NP * (llm - 1 - k)] = betamolFlip_tmp[j + NP * k];
      tmpFlip[j + NP * (llm - 1 - k)] = tmpFlip_tmp[j + NP * k];
    }
  for (int k = 0; k < llm; ++k)
    for (int c = 0; c < ncol; ++c)
      for (int j = 0; j < np; ++j) {
        pnormFlip[P3(j, c, llm - 1 - k)] = pnormFlip_tmp[P3(j, c, k)];
        pnorm_perpFlip[P3(j, c, llm - 1 - k)] = pnorm_perpFlip_tmp[P3(j, c, k)];
      }

  // Compute LIDAR scattering ratio
  const wp xmax = 999.0f;  // maxval(calipso_histBsct)
  std::vector<wp> x3d(NP * ncol * llm);
  for (int k = 0; k < llm; ++k)
    for (int c = 0; c < ncol; ++c)
      for (int j = 0; j < np; ++j) {
        const wp pn = pnormFlip[P3(j, c, k)], bm = betamolFlip[j + NP * k];
        if (pn < xmax && bm < xmax && bm > 0.0f) x3d[P3(j, c, k)] = pn / bm;
        else x3d[P3(j, c, k)] = r_undef;
      }

  // cosp_cldfrac (cloud detection, layered cloud fractions and cloud phase), per profile
  cldlayer.assign(NP * 4, 0.0f);
  lidarcldphase.assign(NP * llm * 3, 0.0f);
  for (int ip = 0; ip < np; ++ip) {
    int nsub[Nlvgrid] = {};
    int cldlayc[4] = {}, nsublayc[4] = {};
    int ph[3][Nlvgrid] = {};
    for (int ic = 0; ic < ncol; ++ic) {
      bool cldlay[4] = {false, false, false, false}, nsublay[4] = {false, false, false, false};
      for (int k = 0; k < llm; ++k) {
        const wp xv = x3d[P3(ip, ic, k)];
        const bool cldy = (xv > S_cld) && (xv != r_undef);
        const bool srok = (xv > S_att) && (xv != r_undef);
        int iz = 0;
        const wp p1 = pplayFlip[ip + NP * k];
        if (p1 > 0.0f && p1 < (440.0f * 100.0f)) iz = 2;  // high clouds
        else if (p1 >= (440.0f * 100.0f) && p1 < (680.0f * 100.0f)) iz = 1;  // mid clouds
        cldlay[iz] = cldlay[iz] || cldy;
        cldlay[3] = cldlay[3] || cldy;
        nsublay[iz] = nsublay[iz] || srok;
        nsublay[3] = nsublay[3] || srok;
        nsub[k] += srok ? 1 : 0;
      }
      for (int z = 0; z < 4; ++z) {
        cldlayc[z] += cldlay[z] ? 1 : 0;
        nsublayc[z] += nsublay[z] ? 1 : 0;
      }
      // Grid-box 3D cloud phase: 4.1) 8.16 km < z < 19.2 km (levels 1-23), 4.2) 0 km < z < 8.16 km
      auto classify = [&](int k) {
        const wp atbperp = pnorm_perpFlip[P3(ip, ic, k)], atb = pnormFlip[P3(ip, ic, k)];
        const wp tmpk = tmpFlip[ip + NP * k];
        // Computation of the ATBperp along the phase discrimination line
        constexpr wp alpha50 = 9.0322e+15f, beta50 = -2.1358e+12f, gamma50 = 173.3963e06f, delta50 = -3.9514e03f,
                     epsilon50 = 0.2559f, zeta50 = -9.4776e-07f;
        const wp a2 = atb * atb, a3 = a2 * atb, a4 = a2 * a2, a5 = a4 * atb;
        const wp atbperp_tmp = a5 * alpha50 + a4 * beta50 + a3 * gamma50 + a2 * delta50 + atb * epsilon50 + zeta50;
        if ((atbperp - atbperp_tmp) >= 0.0f) {  // Ice clouds
          if (tmpk > 273.15f) ph[1][k] += 1;    // false ice ==> liquid
          else ph[0][k] += 1;
        } else {  // Liquid clouds
          if (tmpk > 231.15f) ph[1][k] += 1;
          else ph[0][k] += 1;  // false liquid ==> ice
        }
      };
      for (int k = 0; k < 23; ++k) {
        if (cldy_at_(x3d[P3(ip, ic, k)]) && pnorm_perpFlip[P3(ip, ic, k)] > 0.0f) classify(k);
      }
      int toplvlsat = 0;  // Fortran level index (1-based); 0 = none
      for (int k = 23; k < llm; ++k) {
        if (cldy_at_(x3d[P3(ip, ic, k)]) && pnorm_perpFlip[P3(ip, ic, k)] > 0.0f) {
          classify(k);
          toplvlsat = 0;
          // Find the level of the highest cloud with SR>30
          if (x3d[P3(ip, ic, k)] > S_cld_att) {
            toplvlsat = (k + 1) + 1;
            break;
          }
        }
      }
      // Undefined phase: for a cloud located below another cloud with SR>30
      if (toplvlsat != 0)
        for (int k = toplvlsat - 1; k < llm; ++k)
          if (cldy_at_(x3d[P3(ip, ic, k)])) ph[2][k] += 1;
    }
    // Layered cloud fractions
    for (int z = 0; z < 4; ++z) {
      const wp cl = static_cast<wp>(cldlayc[z]), ns = static_cast<wp>(nsublayc[z]);
      cldlayer[ip + NP * z] = (ns > 0.0f) ? cl / ns : r_undef;
    }
    // Phase 3D cloud fraction
    for (int k = 0; k < llm; ++k)
      for (int p = 0; p < 3; ++p) {
        const wp n = static_cast<wp>(nsub[k]);
        lidarcldphase[ip + NP * (k + std::size_t(llm) * p)] = (n > 0.0f) ? static_cast<wp>(ph[p][k]) / n : r_undef;
      }
  }

  // CFADs of subgrid-scale lidar scattering ratios
  cfad2.assign(NP * SR_BINS * llm, 0.0f);
  {
    std::vector<wp> x3d_tmp(ncol), h(SR_BINS);
    for (int i = 0; i < np; ++i)
      for (int j = 0; j < llm; ++j) {
        for (int c = 0; c < ncol; ++c) x3d_tmp[c] = x3d[P3(i, c, j)];
        hist1d(ncol, x3d_tmp.data(), SR_BINS, calipso_histBsct, h.data());
        for (int b = 0; b < SR_BINS; ++b) cfad2[i + NP * (b + std::size_t(SR_BINS) * j)] = h[b];
      }
    for (auto& v : cfad2)
      if (v != r_undef) v = v / static_cast<wp>(ncol);
  }

  // Unit conversions
  for (auto& v : cldlayer)
    if (v != r_undef) v = v * 100.0f;
  for (auto& v : lidarcldphase)
    if (v != r_undef) v = v * 100.0f;
}

}  // namespace

void cosp(int nlevels, int npoints, int ncolumns, int nclds, const Fa<int, 1>& ncldy, const Fa<double, 2>& p_full_levels,
          const Fa<double, 2>& p_half_levels, const Fa<double, 2>& hgt_full_levels, const Fa<double, 2>& hgt_half_levels,
          const Fa<double, 2>& d_mass, const Fa<double, 2>& t_n, const Fa<double, 2>& q_n, const Fa<double, 2>& w_cloud,
          const Fa<double, 2>& condensed_mix_ratio_water, const Fa<double, 2>& condensed_mix_ratio_ice,
          [[maybe_unused]] const Fa<double, 2>& cosp_crain, [[maybe_unused]] const Fa<double, 2>& cosp_csnow,
          const Fa<double, 2>& condensed_re_water, const Fa<double, 2>& condensed_re_ice,
          const Fa<double, 2>& cloud_extinction, const Fa<double, 2>& cloud_absorptivity,
          const Fa<double, 2>& frac_cloud_water, const Fa<double, 2>& frac_cloud_ice, const Fa<double, 3>& clw_sub_full,
          const Fa<double, 1>& t_surf, const Fa<double, 1>& p_surf, const Fa<double, 1>& hgt_surf,
          const Fa<double, 1>& cosp_sunlit, [[maybe_unused]] double x1r, [[maybe_unused]] double x1g,
          [[maybe_unused]] double x2r, [[maybe_unused]] double x2g, [[maybe_unused]] double x4g, CospDiag& cosp_diag,
          const Fa<int, 1>& profile_list) {
  // Logicals for outputs (cosp_mod: only the diagnostics the kernel sets up are ever on)
  const bool lclisccp = cosp_diag.ctp_tau_histogram != nullptr;
  const bool lcalipso = cosp_diag.calipso_tot_backscatter || cosp_diag.calipso_cfad_sr_40 || cosp_diag.calipso_low_level_cl ||
                        cosp_diag.calipso_low_level_cl_mask || cosp_diag.calipso_mid_level_cl ||
                        cosp_diag.calipso_mid_level_cl_mask || cosp_diag.calipso_high_level_cl ||
                        cosp_diag.calipso_high_level_cl_mask || cosp_diag.calipso_cf_40_liq ||
                        cosp_diag.calipso_cf_40_mask || cosp_diag.calipso_cf_40_ice || cosp_diag.calipso_cf_40_undet;
  const bool lisccp = lclisccp;
  if (!lisccp && !lcalipso) return;  // no simulator requested (the Fortran runs the setup and fills nothing)

  // cosp_init: the ISCCP cloud-top height determination (cosp_isccp_init)
  isccp_top_height = cosp_isccp_topheight;
  isccp_top_height_direction = cosp_isccp_topheight_direction;

  const std::size_t np = npoints;
  const std::size_t n2 = np * nlevels;
  // cosp_column_in (np, nlevels) / (np, nlevels+1)
  std::vector<wp> qv(n2), pfull(n2), at(n2), hgt_matrix(n2), phalf(np * (nlevels + 1)), hgt_matrix_half(np * (nlevels + 1));
  std::vector<wp> skt(np), surfelev(np);
  std::vector<int> sunlit(np);
  // cosp_optical_in (np, ncolumns, nlevels)
  std::vector<wp> tau_067(np * ncolumns * nlevels, 0.0f), emiss_11(np * ncolumns * nlevels, 0.0f);

  // Profile list
  std::vector<int> list(np);
  for (std::size_t l = 0; l < np; ++l) list[l] = profile_list(int(l) + 1);

  // Populate COSP types: l_profile_last = .true.
  for (int i = 1; i <= nlevels; ++i) {
    const int ii = nlevels - i + 1;
    for (int l = 1; l <= npoints; ++l) {
      const std::size_t o = std::size_t(l - 1) + np * (i - 1), oh = std::size_t(l - 1) + np * i;
      qv[o] = static_cast<wp>(q_n(ii, list[l - 1]));
      pfull[o] = static_cast<wp>(p_full_levels(ii, list[l - 1]));
      phalf[oh] = static_cast<wp>(p_half_levels(ii, list[l - 1]));
      hgt_matrix[o] = static_cast<wp>(hgt_full_levels(ii, list[l - 1]));
      hgt_matrix_half[oh] = static_cast<wp>(hgt_half_levels(ii, list[l - 1]));
      at[o] = static_cast<wp>(t_n(ii, list[l - 1]));
      // (cosp_hmodel%mr_gbx for convective rain and snow: read by the CloudSat simulator only)
    }
  }
  for (int l = 1; l <= npoints; ++l) {
    const std::size_t o = l - 1;
    phalf[o] = 0.0f;
    phalf[o + np * nlevels] = static_cast<wp>(p_surf(list[l - 1]));
    surfelev[o] = static_cast<wp>(hgt_surf(list[l - 1]));
    hgt_matrix_half[o + np * nlevels] = surfelev[o];
    hgt_matrix_half[o] = hgt_matrix[o] + hgt_matrix[o] - hgt_matrix_half[o + np];
    skt[o] = static_cast<wp>(t_surf(list[l - 1]));
  }

  // Populate COSP types from SOCRATES radiation LW: the host model's cloud water and ice, read by the CALIPSO
  // optics (lidar_optics) only: mr_hydro(lscliq, lscice), reff_gbx(lscliq, lscice) (np, ncolumns, nlevels), tca_gbx.
  std::vector<wp> mr_hydro_lscliq, mr_hydro_lscice, reff_gbx_lscliq, reff_gbx_lscice, tca_gbx;
  if (lcalipso) {
    mr_hydro_lscliq.assign(np * ncolumns * nlevels, 0.0f);
    mr_hydro_lscice.assign(np * ncolumns * nlevels, 0.0f);
    reff_gbx_lscliq.assign(n2, 0.0f);
    reff_gbx_lscice.assign(n2, 0.0f);
    tca_gbx.assign(n2, 0.0f);
    for (int ii = 1; ii <= nclds; ++ii) {
      const int i = nlevels - ii + 1;
      for (int l = 1; l <= npoints; ++l) {
        const wp cosp_temp1 =
            static_cast<wp>(condensed_mix_ratio_water(ii, list[l - 1]) * frac_cloud_water(ii, list[l - 1]));
        const wp cosp_temp2 = static_cast<wp>(condensed_mix_ratio_ice(ii, list[l - 1]) * frac_cloud_ice(ii, list[l - 1]));
        for (int lll = 1; lll <= ncldy(list[l - 1]); ++lll) {
          const std::size_t o = std::size_t(l - 1) + np * ((lll - 1) + std::size_t(ncolumns) * (i - 1));
          mr_hydro_lscliq[o] = static_cast<wp>(clw_sub_full(ii, lll, list[l - 1]) * static_cast<double>(cosp_temp1));
          mr_hydro_lscice[o] = static_cast<wp>(clw_sub_full(ii, lll, list[l - 1]) * static_cast<double>(cosp_temp2));
        }
        const std::size_t o2 = std::size_t(l - 1) + np * (i - 1);
        tca_gbx[o2] = static_cast<wp>(w_cloud(ii, list[l - 1]));
        reff_gbx_lscliq[o2] = static_cast<wp>(condensed_re_water(ii, list[l - 1]));
        reff_gbx_lscice[o2] = static_cast<wp>(condensed_re_ice(ii, list[l - 1]));
      }
    }
  }

  // Populate COSP types from SOCRATES radiation SW and LW (ISCCP)
  for (int ii = 1; ii <= nclds; ++ii) {
    const int i = nlevels - ii + 1;
    for (int l = 1; l <= npoints; ++l) {
      // sub-grid cloud optical depth and emissivity for cosp assumes same generated sub-columns for liquid and ice
      const wp cosp_temp = static_cast<wp>(cloud_extinction(ii, list[l - 1]) * d_mass(ii, list[l - 1]));
      const wp cosp_temp1 = static_cast<wp>(cloud_absorptivity(ii, list[l - 1]) * d_mass(ii, list[l - 1]));
      for (int lll = 1; lll <= ncldy(list[l - 1]); ++lll) {
        const std::size_t o = std::size_t(l - 1) + np * ((lll - 1) + std::size_t(ncolumns) * (i - 1));
        const double clw = clw_sub_full(ii, lll, list[l - 1]);
        tau_067[o] = static_cast<wp>(clw * static_cast<double>(cosp_temp));
        emiss_11[o] = static_cast<wp>(1.0f - std::exp(-(static_cast<double>(1.666f * cosp_temp1) * clw)));
      }
    }
  }

  for (int l = 1; l <= npoints; ++l) sunlit[l - 1] = static_cast<int>(std::lround(cosp_sunlit(list[l - 1])));

  // Call to COSP: cosp_simulator, the ISCCP branch
  if (lisccp) {
  //   icarus_subcolumn
  std::vector<wp> isccp_boxtau(np * ncolumns), isccp_boxptop(np * ncolumns);
  icarus_subcolumn(npoints, ncolumns, nlevels, sunlit, tau_067, emiss_11, skt, cosp_emsfc_lw, qv, at, pfull, phalf,
                   isccp_boxtau, isccp_boxptop);
  //   icarus_column (boxptop in hPa), then the pressure bins are reversed
  for (auto& v : isccp_boxptop) v = v / 100.0f;
  std::vector<wp> fq(np * 49);
  icarus_column_fq(npoints, ncolumns, isccp_boxtau, isccp_boxptop, sunlit, fq);

  // COSP: ISCCP CTP-TAU HISTOGRAM (was 2337): isccp_fq(l, j, i) = fq(l, j, 8 - i)
  for (int i = 1; i <= numISCCPPresBins; ++i) {
    for (int j = 1; j <= numISCCPTauBins; ++j) {
      for (int l = 1; l <= npoints; ++l) {
        const wp f = fq[(l - 1) + np * ((j - 1) + 7 * (7 - i))];
        double* out = cosp_diag.ctp_tau_histogram + (j - 1) + numISCCPTauBins * ((i - 1) + std::size_t(numISCCPPresBins) * (list[l - 1] - 1));
        if (f == r_undef) *out = 0.0;
        else *out = 0.01 * static_cast<double>(f);
      }
    }
  }
  }

  if (lcalipso) {
    static const VGrid vgrid;  // cosp_init: the 40-level CloudSat grid (cosp_calipso_init sets alpha, beta, gamma)
    const std::size_t n3 = np * ncolumns * nlevels;
    // cosp_radiative_properties: lidar_optics (cosp_lidar_ice_type = 0, calipso_frequency = 532)
    std::vector<wp> beta_mol_c(n2), tau_mol_c(n2), betatot(n3), tautot(n3), betatot_ice(n3), betatot_liq(n3),
        tautot_ice(n3), tautot_liq(n3);
    lidar_optics(npoints, ncolumns, nlevels, 0, mr_hydro_lscliq, mr_hydro_lscice, reff_gbx_lscliq, reff_gbx_lscice, pfull,
                 phalf, at, beta_mol_c, betatot, tau_mol_c, tautot, betatot_ice, betatot_liq, tautot_ice, tautot_liq);
    // cosp_simulator: lidar_subcolumn (calipso_beta_tot(l, c, level) with level 1 = the model top)
    std::vector<wp> calipso_beta_mol(n2), calipso_beta_tot(n3), calipso_betaperp_tot(n3);
    lidar_subcolumn(npoints, ncolumns, nlevels, beta_mol_c, tau_mol_c, betatot, tautot, betatot_ice, tautot_ice, betatot_liq,
                    tautot_liq, calipso_beta_mol, calipso_beta_tot, calipso_betaperp_tot);

    // lidar_column (only when a diagnostic other than the total backscatter is requested)
    const bool lcolumn = cosp_diag.calipso_cfad_sr_40 || cosp_diag.calipso_low_level_cl ||
                         cosp_diag.calipso_low_level_cl_mask || cosp_diag.calipso_mid_level_cl ||
                         cosp_diag.calipso_mid_level_cl_mask || cosp_diag.calipso_high_level_cl ||
                         cosp_diag.calipso_high_level_cl_mask || cosp_diag.calipso_cf_40_liq || cosp_diag.calipso_cf_40_mask ||
                         cosp_diag.calipso_cf_40_ice || cosp_diag.calipso_cf_40_undet;
    std::vector<wp> cfad_sr, cldlayer, lidarcldphase;
    if (lcolumn) {
      std::vector<wp> pplay(n2);  // phalf(:, 2:nlevels+1)
      for (int k = 0; k < nlevels; ++k)
        for (std::size_t l = 0; l < np; ++l) pplay[l + np * k] = phalf[l + np * (k + 1)];
      // zlev_half: the first nlevels columns of hgt_matrix_half (explicit-shape dummy in the Fortran)
      lidar_column(vgrid, npoints, ncolumns, nlevels, calipso_beta_tot, calipso_beta_mol, pplay, hgt_matrix, hgt_matrix_half,
                   at, calipso_betaperp_tot, cfad_sr, cldlayer, lidarcldphase);
    }

    // cosp_mod: the diagnostics. create_mask(r_undef, x, y) sets y to 0 and x to 0 where x is undefined, else y to 1.
    auto create_mask = [](wp& x, double& y) {
      if (x == r_undef) {
        x = 0.0f;
        y = 0.0;
      } else {
        y = 1.0;
      }
    };
    auto cl_diag = [&](double* mask, double* val, int cat) {
      if (mask)
        for (int l = 1; l <= npoints; ++l) create_mask(cldlayer[(l - 1) + np * cat], mask[list[l - 1] - 1]);
      if (val)
        for (int l = 1; l <= npoints; ++l) val[list[l - 1] - 1] = 0.01 * static_cast<double>(cldlayer[(l - 1) + np * cat]);
    };
    cl_diag(cosp_diag.calipso_low_level_cl_mask, cosp_diag.calipso_low_level_cl, 0);
    cl_diag(cosp_diag.calipso_mid_level_cl_mask, cosp_diag.calipso_mid_level_cl, 1);
    cl_diag(cosp_diag.calipso_high_level_cl_mask, cosp_diag.calipso_high_level_cl, 2);

    // COSP: CALIPSO TOTAL BACKSCATTER (the array is (0:nlevels, n_subcol_gen, n_profile))
    if (cosp_diag.calipso_tot_backscatter) {
      const std::size_t nl1 = std::size_t(nlevels) + 1;
      for (int i = 1; i <= nlevels; ++i) {
        const int ii = nlevels - i + 1;
        for (int lll = 1; lll <= ncolumns; ++lll)
          for (int l = 1; l <= npoints; ++l)
            cosp_diag.calipso_tot_backscatter[ii + nl1 * ((lll - 1) + std::size_t(cosp_diag.n_subcol_gen) * (list[l - 1] - 1))] =
                static_cast<double>(calipso_beta_tot[(l - 1) + np * ((lll - 1) + std::size_t(ncolumns) * (ii - 1))]);
      }
      // Fill uncalculated sub-columns with zeros
      for (int l = 1; l <= npoints; ++l)
        for (int lll = ncolumns + 1; lll <= cosp_diag.n_subcol_gen; ++lll)
          for (int ii = 1; ii <= nlevels; ++ii)
            cosp_diag.calipso_tot_backscatter[ii + nl1 * ((lll - 1) + std::size_t(cosp_diag.n_subcol_gen) * (list[l - 1] - 1))] =
                0.0;
    }

    // COSP CALIPSO CFAD SR 40 CSAT LEVELS
    if (cosp_diag.calipso_cfad_sr_40)
      for (int i = 1; i <= Nlvgrid; ++i)
        for (int j = 1; j <= SR_BINS; ++j)
          for (int l = 1; l <= npoints; ++l)
            cosp_diag.calipso_cfad_sr_40[(j - 1) + SR_BINS * ((i - 1) + std::size_t(Nlvgrid) * (list[l - 1] - 1))] =
                static_cast<double>(cfad_sr[(l - 1) + np * ((j - 1) + std::size_t(SR_BINS) * (i - 1))]);

    // COSP: MASK FOR CALIPSO CF 40 LVLS (create_mask is called for all phases in turn; the last, liquid, wins)
    auto phase = [&](int l, int i, int p) -> wp& { return lidarcldphase[(l - 1) + np * ((i - 1) + std::size_t(Nlvgrid) * p)]; };
    if (cosp_diag.calipso_cf_40_mask) {
      auto mask_phase = [&](int p) {
        for (int i = 1; i <= Nlvgrid; ++i)
          for (int l = 1; l <= npoints; ++l)
            create_mask(phase(l, i, p), cosp_diag.calipso_cf_40_mask[(i - 1) + std::size_t(Nlvgrid) * (list[l - 1] - 1)]);
      };
      if (cosp_diag.calipso_cf_40_ice) mask_phase(0);
      if (cosp_diag.calipso_cf_40_undet) mask_phase(2);
      // The liquid phase will always be calculated if the mask is requested
      mask_phase(1);
    }
    auto cf40 = [&](double* out, int p) {
      if (out)
        for (int i = 1; i <= Nlvgrid; ++i)
          for (int l = 1; l <= npoints; ++l)
            out[(i - 1) + std::size_t(Nlvgrid) * (list[l - 1] - 1)] = 0.01 * static_cast<double>(phase(l, i, p));
    };
    cf40(cosp_diag.calipso_cf_40_liq, 1);
    cf40(cosp_diag.calipso_cf_40_ice, 0);
    cf40(cosp_diag.calipso_cf_40_undet, 2);
  }
}

}  // namespace lfric::physics::cosp_mod
