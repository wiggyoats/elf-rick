// fastjx_set_arrays (ukca_fastjx.f90:487-699, a subroutine CONTAINed in ukca_fastjx that reads the host's dummy
// arguments): fills the FastJX module arrays (fastjx_data) from the environment fields. Written by hand because the
// translator does not resolve host association; the arithmetic is the Fortran's, element by element, in its order.
// The convective cloud is added to the water and ice columns when PC2 is not the cloud scheme (l_cloud_pc2 false, :540-584;
// case glob-gal10-dump-strattrop-nopc2).
#pragma once

#include <stdexcept>

#include "physics/comorph/cm_rt.hpp"
#include "physics/fortran.hpp"
#include "physics/ukca/modules/fastjx_data.hpp"
#include "physics/ukca/modules/photol_config_specification_mod.hpp"
#include "physics/ukca/modules/photol_constants_mod.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

inline void fastjx_set_arrays(int row_length, int rows, int model_levels, const V3<double>& p_layer_boundaries,
                              const V3<double>& t_theta_levels, const V3<double>& r_theta_levels,
                              const V3<double>& r_rho_levels, const V3<double>& sulph_aitk, const V3<double>& sulph_accu,
                              const V3<double>& qcl, const V3<double>& qcf, const V3<double>& area_cloud_fraction,
                              const V3<double>& aod_sulph_accum, const V3<double>& aod_sulph_aitk,
                              const V3<double>& ozone, const V2<double>& surf_albedo, const V2<double>& land_fraction,
                              const V2<int>& conv_cloud_top, const V2<int>& conv_cloud_base,
                              const V2<double>& conv_cloud_lwp, const V3<double>& conv_cloud_amount) {
  using namespace fastjx_data;
  using photol_config_specification_mod::photol_config;
  const double gg = photol_constants_mod::const_g;
  const double m_s = photol_constants_mod::const_molemass_sulp;
  const double m_nh42so4 = photol_constants_mod::const_molemass_nh42so4;
  const double avogadro = photol_constants_mod::const_avogadro;
  const double m_air = photol_constants_mod::const_molemass_air;
  const double c_o3 = photol_constants_mod::const_o3_mmr_vmr;
  const double zzht = 5.0e5;  // fastjx_data
  const int nl = model_levels;
  // mass column per layer, total mass within convective clouds
  A3<double> d_mass(1, row_length, 1, rows, 1, nl, 0.0);
  A2<double> total_mass(1, row_length, 1, rows, 0.0);
  A3<double> odw(1, row_length, 1, rows, 1, nl, 0.0), odi(1, row_length, 1, rows, 1, nl, 0.0);
  for (int j = 1; j <= rows; ++j)
    for (int i = 1; i <= row_length; ++i) {
      // rz in cm
      rz_3d(i, j, 1) = r_theta_levels(i, j, 0) * 100.0;
      for (int k = 2; k <= nl; ++k) rz_3d(i, j, k) = r_rho_levels(i, j, k) * 100.0;
      rz_3d(i, j, nl + 1) = r_theta_levels(i, j, nl) * 100.0;
      // pressure at box edges
      for (int k = 1; k <= nl; ++k) pz_3d(i, j, k) = p_layer_boundaries(i, j, k);
      pz_3d(i, j, nl + 1) = 0.0;
      // mass in box from pressure differences (hydrostatic)
      for (int k = 1; k <= nl; ++k) d_mass(i, j, k) = (pz_3d(i, j, k) - pz_3d(i, j, k + 1)) / gg;
      // total mass within convective clouds
      total_mass(i, j) = 0.0;
      for (int k = 1; k <= nl; ++k)
        if (k <= conv_cloud_top(i, j) && k >= conv_cloud_base(i, j)) total_mass(i, j) = total_mass(i, j) + d_mass(i, j, k);
      for (int k = 1; k <= nl; ++k) {
        odw(i, j, k) = qcl(i, j, k);
        odi(i, j, k) = qcf(i, j, k);
      }
    }
  // convective cloud is only added when PC2 cloud is not in use
  if (!photol_config.l_cloud_pc2) {
    const double tm = photol_constants_mod::const_tm;
    if (photol_config.l_3d_cca) {
      for (int k = 1; k <= photol_config.n_cca_lev; ++k)
        for (int j = 1; j <= rows; ++j)
          for (int i = 1; i <= row_length; ++i) {
            if (conv_cloud_top(i, j) > 0 && t_theta_levels(i, j, k) > tm)
              odw(i, j, k) = odw(i, j, k) + (conv_cloud_lwp(i, j) * conv_cloud_amount(i, j, k)) / total_mass(i, j);
            else if (conv_cloud_top(i, j) > 0)
              odi(i, j, k) = odi(i, j, k) + (conv_cloud_lwp(i, j) * conv_cloud_amount(i, j, k)) / total_mass(i, j);
          }
    } else {
      for (int k = 1; k <= nl; ++k)
        for (int j = 1; j <= rows; ++j)
          for (int i = 1; i <= row_length; ++i) {
            if (conv_cloud_top(i, j) >= k && conv_cloud_base(i, j) <= k && t_theta_levels(i, j, k) > tm)
              odw(i, j, k) = odw(i, j, k) + (conv_cloud_lwp(i, j) * conv_cloud_amount(i, j, 1)) / total_mass(i, j);
            else if (conv_cloud_top(i, j) >= k && conv_cloud_base(i, j) <= k)
              odi(i, j, k) = odi(i, j, k) + (conv_cloud_lwp(i, j) * conv_cloud_amount(i, j, 1)) / total_mass(i, j);
          }
    }
  }
  // column densities
  for (int k = 1; k <= nl; ++k)
    for (int j = 1; j <= rows; ++j)
      for (int i = 1; i <= row_length; ++i) {
        odw(i, j, k) = odw(i, j, k) * d_mass(i, j, k);
        odi(i, j, k) = odi(i, j, k) * d_mass(i, j, k);
      }
  // optical depths (land and sea drops, ice crystals of effective diameter d_eff microns)
  const double d_eff = 100.0;
  for (int k = 1; k <= nl; ++k)
    for (int j = 1; j <= rows; ++j)
      for (int i = 1; i <= row_length; ++i) {
        if (land_fraction(i, j) > 0.5)
          odw(i, j, k) = odw(i, j, k) * (-8.86964 + 1.67373e3 / 6.0);
        else
          odw(i, j, k) = odw(i, j, k) * (-8.86964 + 1.67373e3 / 12.0);
      }
  const double ice_fac = (-2.189e-3 + 3.311e3 / d_eff) + 3.611 / (d_eff * d_eff);
  for (int k = 1; k <= nl; ++k)
    for (int j = 1; j <= rows; ++j)
      for (int i = 1; i <= row_length; ++i) odi(i, j, k) = odi(i, j, k) * ice_fac;
  // random overlap of cloud layers (Briegleb 1992), then the top layer copies the one below
  for (int k = 1; k <= nl; ++k)
    for (int j = 1; j <= rows; ++j)
      for (int i = 1; i <= row_length; ++i) {
        odw(i, j, k) = odw(i, j, k) * frpow(area_cloud_fraction(i, j, k), 1.5);
        odi(i, j, k) = odi(i, j, k) * frpow(area_cloud_fraction(i, j, k), 1.5);
        odw_3d(i, j, k) = odw(i, j, k);
        odi_3d(i, j, k) = odi(i, j, k);
      }
  for (int j = 1; j <= rows; ++j)
    for (int i = 1; i <= row_length; ++i) {
      odw_3d(i, j, nl + 1) = odw_3d(i, j, nl);
      odi_3d(i, j, nl + 1) = odi_3d(i, j, nl);
    }
  // sulphate aerosol optical depth at 600 nm from the concentrations: mass of ammonium sulphate, times the optical depth
  for (int k = 1; k <= nl; ++k)
    for (int j = 1; j <= rows; ++j)
      for (int i = 1; i <= row_length; ++i) {
        double accu = sulph_accu(i, j, k) * d_mass(i, j, k) * m_nh42so4 / m_s;
        double aitk = sulph_aitk(i, j, k) * d_mass(i, j, k) * m_nh42so4 / m_s;
        accu = accu * aod_sulph_accum(i, j, k);
        aitk = aitk * aod_sulph_aitk(i, j, k);
        ods_3d(i, j, k) = aitk + accu;
      }
  for (int j = 1; j <= rows; ++j)
    for (int i = 1; i <= row_length; ++i) ods_3d(i, j, nl + 1) = ods_3d(i, j, nl);
  // surface albedo; pressure (hPa) and heights at box edges including the box to TOA; temperature, air mass, ozone
  const double masfac = avogadro / (m_air * 1.0e4);
  for (int j = 1; j <= rows; ++j)
    for (int i = 1; i <= row_length; ++i) {
      sa_2d(i, j) = surf_albedo(i, j);
      for (int k = 1; k <= nl + 1; ++k) pz_all(i, j, k) = p_layer_boundaries(i, j, k) / 100.0;
      pz_all(i, j, nl + 2) = 0.0e0;
      for (int k = 1; k <= nl + 1; ++k) rz_all(i, j, k) = rz_3d(i, j, k);
      rz_all(i, j, nl + 2) = rz_all(i, j, nl + 1) + zzht;
      for (int k = 1; k <= nl; ++k) tz_3d(i, j, k) = t_theta_levels(i, j, k);
      tz_3d(i, j, nl + 1) = t_theta_levels(i, j, nl);
      for (int k = 1; k <= nl; ++k) dm_3d(i, j, k) = d_mass(i, j, k);
      dm_3d(i, j, nl + 1) = pz_3d(i, j, nl) / gg;
      for (int k = 1; k <= nl + 1; ++k) dm_3d(i, j, k) = dm_3d(i, j, k) * masfac;
      for (int k = 1; k <= nl; ++k) o3_3d(i, j, k) = ozone(i, j, k) / c_o3;
      o3_3d(i, j, nl + 1) = o3_3d(i, j, nl);
      for (int k = 1; k <= nl + 1; ++k) o3_3d(i, j, k) = o3_3d(i, j, k) * dm_3d(i, j, k);
    }
}

}  // namespace lfric::physics::uk
