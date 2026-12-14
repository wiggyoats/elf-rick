// cosp_mod (cosp_mod.f90 `cosp`), with the parts of the COSP driver it reaches for the ISCCP simulator:
//   cosp.f90 cosp_simulator (ISCCP branch: Lisccp_subcolumn / Lisccp_column), cosp_init (cosp_isccp_init),
//   icarus.f90 icarus_subcolumn and icarus_column, cosp_stats.f90 hist2D.
// Hand-ported (whole-array expressions written per profile, same order of the floating-point operations).
// COSP works in single precision (cosp_kinds: wp = sp): every `real(wp)` here is a float, with the mixed
// float/double expressions typed as gfortran types them.
// Not ported (never run in glob-gal10-clim-cosp, or phase 3): CALIPSO (lidar_optics, lidar_subcolumn/column,
// cosp_stats vertical grid), CloudSat, MODIS, MISR, PARASOL, RTTOV, cosp_errorCheck (input validation only), the
// isccp outputs nothing reads (mean albedo, mean cloud-top pressure, mean tau, total cloud area, mean TB, box TB).
#include "physics/kernels/cosp_mod.hpp"

#include <cmath>
#include <cstdlib>
#include <stdexcept>
#include <vector>

#include "physics/fortran32.hpp"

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
            fluxtop[c] = fluxtopinit - ((1.0f - emcld) * fluxtop_clrsky);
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
  if (lcalipso && !std::getenv("LFRIC_COSP_PHASE2_ONLY"))
    throw std::runtime_error("cosp: the CALIPSO simulator is not ported (phase 3); LFRIC_COSP_PHASE2_ONLY=1 skips it");
  if (!lisccp) return;  // no simulator requested (the Fortran runs the setup and fills nothing)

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
  // Phase 3 consumes them; ISCCP does not.
  [[maybe_unused]] std::vector<wp> mr_hydro_lscliq, mr_hydro_lscice, reff_gbx_lscliq, reff_gbx_lscice, tca_gbx;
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

  // (cosp_radiative_properties: the CALIPSO optics, phase 3; CloudSat is off)

  // Call to COSP: cosp_simulator, the ISCCP branch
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

  // CALIPSO (phase 3): with LFRIC_COSP_PHASE2_ONLY the CALIPSO diagnostics are left as they are.
}

}  // namespace lfric::physics::cosp_mod
