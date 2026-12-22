// cld_diags_kernel_mod (cld_diags_code) for one column, by hand: total cloud amounts, cloud bases and tops, and the cloud in ranges of height,
// from the combined (large-scale and convective) cloud amount.
#pragma once
#include <algorithm>
#include <cfloat>
#include <cmath>
#include <vector>

namespace lfric::physics {

// A diagnostic that was not requested (the Fortran's empty field) is a null pointer.
struct CldDiags {
  double *cld_amount_max = nullptr, *cld_amount_rnd = nullptr, *cld_amount_maxrnd = nullptr, *ceil_cld_amount_maxrnd = nullptr,
         *cld_base_0p1_okta = nullptr, *cld_base_2p5_okta = nullptr, *cld_base_4p5_okta = nullptr, *cld_base_7p9_okta = nullptr,
         *cld_top_2p5_okta = nullptr, *low_cld_base_altitude = nullptr, *very_low_cld_amount = nullptr, *low_cld_amount = nullptr,
         *medium_cld_amount = nullptr, *high_cld_amount = nullptr, *very_high_cld_amount = nullptr, *cloud_fraction_below_1000feet_asl = nullptr;
};

// The Wtheta arrays point at the column's level 0, height_w3 at its lowest layer. height_above_top is the value after the column's last in the
// Fortran's height_w3, which the optical depth of the top layer reads (UPSTREAM_ISSUES N55).
inline void cld_diags_code(const int nlayers, const double* combined_cld_amount_wth, const CldDiags& out, const double* mi_wth, const double* cf_frozen,
                           const double* height_wth, const double* rho_wth, const double* height_w3, const double height_above_top,
                           const double opt_depth_thresh, const bool filter_optical_depth) {
  constexpr double feet_to_metres = 0.3048, rmdi = -32768.0 * 32768.0;
  constexpr double very_low_to_low = 111.0, low_to_medium = 1949.0, medium_to_high = 5574.0, high_to_very_high = 13608.0;  // metres
  constexpr double low_cld_cover_for_cld_base = 0.05, m_to_kfeet = 0.001 / feet_to_metres, ceilometer_range = 6.0e3, cld_mdi = -0.999, cld_tol = 0.001;
  const std::size_t n1 = static_cast<std::size_t>(nlayers) + 1;
  std::vector<double> cld(n1, 0.0), z_base(n1, 0.0), z_centre(n1, 0.0);  // (levels from 1)
  for (int k = 1; k <= nlayers; ++k) cld[k] = combined_cld_amount_wth[k];

  if (filter_optical_depth) {
    // sub-visual (optically thin) ice cloud is taken out first
    for (int k = 1; k <= nlayers; ++k) {
      if (cld[k] > cld_tol) {
        const double sigma = std::pow((mi_wth[k] * rho_wth[k] * 1000.0) / cld[k], 0.9) * 0.02;
        const double tau = sigma * ((k == nlayers ? height_above_top : height_w3[k]) - height_w3[k - 1]);
        const double filtered_cloud = tau < opt_depth_thresh ? 0.0 : cld[k];
        const double ice_fraction = cf_frozen[k] / cld[k];
        cld[k] = (ice_fraction * filtered_cloud) + ((1.0 - ice_fraction) * cld[k]);
      } else {
        cld[k] = 0.0;
      }
    }
  }

  const auto maxval = [&](const int from, const int to) {
    double m = -DBL_MAX;  // (Fortran's maxval of nothing)
    for (int k = from; k <= to; ++k) m = std::max(m, cld[k]);
    return m;
  };
  // Raisanen (1998), MWR, vol 126, eqn 2
  const auto maximum_random = [&](const std::vector<double>& c) {
    double work = 1.0 - c[nlayers];
    for (int k = 1; k <= nlayers - 1; ++k)
      work = c[k + 1] < 1.0 ? work * (1.0 - std::max(c[k + 1], c[k])) / (1.0 - c[k + 1]) : 0.0;
    return 1.0 - work;
  };
  if (out.cld_amount_max) *out.cld_amount_max = maxval(1, nlayers);
  if (out.cld_amount_rnd) {
    double work = 1.0;
    for (int k = 1; k <= nlayers; ++k) work = work * (1.0 - cld[k]);
    *out.cld_amount_rnd = 1.0 - work;
  }
  if (out.cld_amount_maxrnd) *out.cld_amount_maxrnd = maximum_random(cld);
  if (out.ceil_cld_amount_maxrnd) {
    std::vector<double> seen(n1, 0.0);
    for (int k = 1; k <= nlayers; ++k) seen[k] = height_wth[k] - height_wth[0] <= ceilometer_range ? cld[k] : 0.0;
    *out.ceil_cld_amount_maxrnd = maximum_random(seen);
  }

  z_base[1] = height_wth[0];
  z_centre[1] = height_wth[1];
  for (int k = 2; k <= nlayers; ++k) {
    z_base[k] = height_w3[k - 1];
    z_centre[k] = height_wth[k];
  }
  const auto cloud_base = [&](double* const base, const double cover) {  // (in kilofeet)
    if (!base) return;
    *base = 1.1 * z_centre[nlayers] * m_to_kfeet;  // (above the model top: no cloud)
    for (int k = 1; k <= nlayers; ++k)
      if (cld[k] >= cover) {
        *base = z_base[k] * m_to_kfeet;
        break;
      }
  };
  cloud_base(out.cld_base_0p1_okta, 0.1 / 8.0);
  cloud_base(out.cld_base_2p5_okta, 2.5 / 8.0);
  cloud_base(out.cld_base_4p5_okta, 4.5 / 8.0);
  cloud_base(out.cld_base_7p9_okta, 7.9 / 8.0);
  if (out.cld_top_2p5_okta) {
    *out.cld_top_2p5_okta = rmdi;
    for (int k = nlayers - 1; k >= 1; --k)
      if (cld[k] >= 2.5 / 8.0) {
        *out.cld_top_2p5_okta = z_base[k + 1] * m_to_kfeet;
        break;
      }
  }
  if (out.low_cld_base_altitude) {  // (in feet)
    *out.low_cld_base_altitude = 1.1 * z_centre[nlayers] / feet_to_metres;
    for (int k = 1; k <= nlayers; ++k)
      if (cld[k] >= low_cld_cover_for_cld_base) {
        *out.low_cld_base_altitude = z_base[k] / feet_to_metres;
        break;
      }
  }

  // the first level at or above a height (1 if there is none), and the last below one (0 if there is none)
  const auto first_from = [&](const double height) {
    for (int k = 1; k <= nlayers; ++k)
      if (z_centre[k] >= height) return k;
    return 1;
  };
  const auto last_below = [&](const double height) {
    for (int k = nlayers; k >= 1; --k)
      if (z_centre[k] < height) return k;
    return 0;
  };
  const auto range = [&](double* const amount, const int k_bot, const double upper) {
    if (!amount) return;
    const int k_top = last_below(upper);
    *amount = k_top > 0 ? maxval(k_bot, k_top) : cld_mdi;  // (the ground is above the range)
  };
  range(out.very_low_cld_amount, 1, very_low_to_low);
  range(out.low_cld_amount, first_from(very_low_to_low), low_to_medium);
  range(out.medium_cld_amount, first_from(low_to_medium), medium_to_high);
  range(out.high_cld_amount, first_from(medium_to_high), high_to_very_high);
  if (out.very_high_cld_amount) *out.very_high_cld_amount = maxval(first_from(high_to_very_high), nlayers);

  if (out.cloud_fraction_below_1000feet_asl) {
    if (z_base[1] * m_to_kfeet <= 1.0) {
      double work_scalar = 0.0, work_counter = 0.0;
      for (int k = 1; k <= nlayers - 1; ++k) {
        const double top = std::min(z_base[k + 1] * m_to_kfeet, 1.0);
        const double dz = top - (z_base[k] * m_to_kfeet);
        if (dz <= 0.0) break;
        work_scalar = work_scalar + (dz * cld[k]);
        work_counter = work_counter + dz;
      }
      *out.cloud_fraction_below_1000feet_asl = work_scalar / work_counter;
    } else {
      *out.cloud_fraction_below_1000feet_asl = cld_mdi;
    }
  }
}

}  // namespace lfric::physics
