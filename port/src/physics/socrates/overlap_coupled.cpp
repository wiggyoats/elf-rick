// overlap_coupled (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/overlap_coupled.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"

namespace lfric::physics {

// overlap_coupled (overlap_coupled.f90 lines 40-464)
void overlap_coupled(int n_profile, int n_layer, int n_cloud_top, double* w_cloud_p, double* w_free_p, int n_region, int* type_region_p, double* frac_region_p, double* p_p, int i_cloud, double* cloud_overlap_p, int nd_profile, int nd_layer, int nd_overlap_coeff, int nd_region, int id_ct, double dp_corr_strat, double dp_corr_conv, double* tot_cloud_cover_p) {
  using rad_pcf::ip_cloud_mix_max;
  using rad_pcf::ip_cloud_mix_random;
  using rad_pcf::ip_cloud_part_corr;
  using rad_pcf::ip_cloud_part_corr_cnv;
  using rad_pcf::ip_cloud_triple;
  using rad_pcf::ip_region_clear;
  using rad_pcf::ip_region_conv;
  using rad_pcf::ip_region_strat;
  Fa<double, 2> w_cloud(w_cloud_p, 1, nd_profile, id_ct, nd_layer);
  Fa<double, 2> w_free(w_free_p, 1, nd_profile, id_ct, nd_layer);
  Fa<int, 1> type_region(type_region_p, 1, nd_region);
  Fa<double, 3> frac_region(frac_region_p, 1, nd_profile, id_ct, nd_layer, 1, nd_region);
  Fa<double, 2> p(p_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 3> cloud_overlap(cloud_overlap_p, 1, nd_profile, (id_ct - 1), nd_layer, 1, nd_overlap_coeff);
  Fa<double, 1> tot_cloud_cover(tot_cloud_cover_p, 1, nd_profile);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "OVERLAP_COUPLED";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] double dp_corr = uninit_value<double>();
  [[maybe_unused]] Fal<double, 2> corr_factor; corr_factor.allocate(1, nd_profile, 1, nd_region);
  [[maybe_unused]] Fal<double, 2> area_lower; area_lower.allocate(1, nd_profile, 1, nd_region);
  [[maybe_unused]] Fal<double, 2> area_upper; area_upper.allocate(1, nd_profile, 1, nd_region);
  [[maybe_unused]] Fal<double, 3> area_overlap; area_overlap.allocate(1, nd_profile, 1, nd_region, 1, nd_region);
  [[maybe_unused]] Fal<double, 2> area_random_upper; area_random_upper.allocate(1, nd_profile, 1, nd_region);
  [[maybe_unused]] Fal<double, 2> area_random_lower; area_random_lower.allocate(1, nd_profile, 1, nd_region);
  [[maybe_unused]] Fal<double, 1> area_random_tot; area_random_tot.allocate(1, nd_profile);
  [[maybe_unused]] double tol_cloud = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  tol_cloud = (1.0e+02 * std::numeric_limits<double>::epsilon());
  { const int _e1 = n_layer;
  for (i = n_cloud_top; i <= _e1; ++i) {
    { const int _e2 = n_profile;
    for (l = 1; l <= _e2; ++l) {
      w_free(l, i) = (1.0e+00 - w_cloud(l, i));
    } }
  } }
  { const int _e3 = n_profile;
  for (l = 1; l <= _e3; ++l) {
    if ((w_free(l, n_cloud_top) > tol_cloud)) {
      tot_cloud_cover(l) = w_free(l, n_cloud_top);
    } else {
      tot_cloud_cover(l) = 0.0e+00;
    }
  } }
  { const int _e4 = n_region;
  for (k = 1; k <= _e4; ++k) {
    if ((type_region(k) == ip_region_clear)) {
      { const int _e5 = n_profile;
      for (l = 1; l <= _e5; ++l) {
        area_upper(l, k) = 1.0e+00;
      } }
    } else {
      { const int _e6 = n_profile;
      for (l = 1; l <= _e6; ++l) {
        area_upper(l, k) = 0.0e+00;
      } }
    }
  } }
  { const int _e7 = n_layer;
  for (i = (n_cloud_top - 1); i <= _e7; ++i) {
    if ((((i_cloud == ip_cloud_triple)) || ((i_cloud == ip_cloud_mix_max)))) {
      { const int _e8 = n_region;
      for (k = 1; k <= _e8; ++k) {
        { const int _e9 = n_profile;
        for (l = 1; l <= _e9; ++l) {
          corr_factor(l, k) = 1.0e+00;
        } }
      } }
    } else if ((i_cloud == ip_cloud_mix_random)) {
      { const int _e10 = n_region;
      for (k = 1; k <= _e10; ++k) {
        { const int _e11 = n_profile;
        for (l = 1; l <= _e11; ++l) {
          corr_factor(l, k) = 0.0e+00;
        } }
      } }
    } else if ((((i_cloud == ip_cloud_part_corr)) || ((i_cloud == ip_cloud_part_corr_cnv)))) {
      { const int _e12 = n_region;
      for (k = 1; k <= _e12; ++k) {
        if ((type_region(k) == ip_region_clear)) {
          dp_corr = 1.0e+00;
        } else if ((type_region(k) == ip_region_strat)) {
          dp_corr = dp_corr_strat;
        } else if ((type_region(k) == ip_region_conv)) {
          dp_corr = dp_corr_conv;
        }
        if ((((i < n_layer)) && ((i > 1)))) {
          { const int _e13 = n_profile;
          for (l = 1; l <= _e13; ++l) {
            corr_factor(l, k) = std::exp((((p(l, i) - p(l, (i + 1)))) / dp_corr));
          } }
        } else {
          { const int _e14 = n_profile;
          for (l = 1; l <= _e14; ++l) {
            corr_factor(l, k) = 1.0e+00;
          } }
        }
      } }
    }
    { const int _e15 = n_region;
    for (k = 1; k <= _e15; ++k) {
      if ((i < n_layer)) {
        if ((type_region(k) == ip_region_clear)) {
          { const int _e16 = n_profile;
          for (l = 1; l <= _e16; ++l) {
            area_lower(l, k) = w_free(l, (i + 1));
          } }
        } else {
          { const int _e17 = n_profile;
          for (l = 1; l <= _e17; ++l) {
            area_lower(l, k) = (w_cloud(l, (i + 1)) * frac_region(l, (i + 1), k));
          } }
        }
      } else {
        if ((type_region(k) == ip_region_clear)) {
          { const int _e18 = n_profile;
          for (l = 1; l <= _e18; ++l) {
            area_lower(l, k) = 1.0e+00;
          } }
        } else {
          { const int _e19 = n_profile;
          for (l = 1; l <= _e19; ++l) {
            area_lower(l, k) = 0.0e+00;
          } }
        }
      }
      { const int _e20 = n_profile;
      for (l = 1; l <= _e20; ++l) {
        area_overlap(l, k, k) = (corr_factor(l, k) * fmin2(area_lower(l, k), area_upper(l, k)));
      } }
    } }
    if (((((i_cloud == ip_cloud_mix_max)) || ((i_cloud == ip_cloud_mix_random))) || ((i_cloud == ip_cloud_part_corr)))) {
      if ((((i >= n_cloud_top)) && ((i < n_layer)))) {
        { const int _e21 = n_profile;
        for (l = 1; l <= _e21; ++l) {
          if ((w_free(l, (i + 1)) > tol_cloud)) {
            tot_cloud_cover(l) = ((tot_cloud_cover(l) * w_free(l, (i + 1))) / ((1.0e+00 - area_overlap(l, 2, 2))));
          } else {
            tot_cloud_cover(l) = 0.0e+00;
          }
        } }
      }
    } else if ((((i_cloud == ip_cloud_triple)) || ((i_cloud == ip_cloud_part_corr_cnv)))) {
      if ((((i >= n_cloud_top)) && ((i < n_layer)))) {
        { const int _e22 = n_profile;
        for (l = 1; l <= _e22; ++l) {
          if ((w_free(l, (i + 1)) > tol_cloud)) {
            tot_cloud_cover(l) = ((tot_cloud_cover(l) * w_free(l, (i + 1))) / (((1.0e+00 - area_overlap(l, 2, 2)) - area_overlap(l, 3, 3))));
          } else {
            tot_cloud_cover(l) = 0.0e+00;
          }
        } }
      }
    }
    { const int _e23 = n_region;
    for (k = 1; k <= _e23; ++k) {
      { const int _e24 = (k - 1);
      for (j = 1; j <= _e24; ++j) {
        { const int _e25 = n_profile;
        for (l = 1; l <= _e25; ++l) {
          area_overlap(l, k, j) = 0.0e+00;
          area_overlap(l, j, k) = 0.0e+00;
        } }
      } }
    } }
    { const int _e26 = n_profile;
    for (l = 1; l <= _e26; ++l) {
      area_random_tot(l) = (1.0e+00 - area_overlap(l, 1, 1));
    } }
    { const int _e27 = n_region;
    for (k = 2; k <= _e27; ++k) {
      { const int _e28 = n_profile;
      for (l = 1; l <= _e28; ++l) {
        area_random_tot(l) = (area_random_tot(l) - area_overlap(l, k, k));
      } }
    } }
    { const int _e29 = n_region;
    for (k = 1; k <= _e29; ++k) {
      { const int _e30 = n_profile;
      for (l = 1; l <= _e30; ++l) {
        area_random_upper(l, k) = (area_upper(l, k) - area_overlap(l, k, k));
        area_random_lower(l, k) = (area_lower(l, k) - area_overlap(l, k, k));
      } }
    } }
    { const int _e31 = n_region;
    for (k = 1; k <= _e31; ++k) {
      { const int _e32 = n_region;
      for (j = 1; j <= _e32; ++j) {
        { const int _e33 = n_profile;
        for (l = 1; l <= _e33; ++l) {
          if ((area_random_tot(l) > tol_cloud)) {
            area_overlap(l, k, j) = (area_overlap(l, k, j) + ((area_random_upper(l, k) * area_random_lower(l, j)) / area_random_tot(l)));
          }
        } }
      } }
    } }
    { const int _e34 = n_region;
    for (k = 1; k <= _e34; ++k) {
      { const int _e35 = n_profile;
      for (l = 1; l <= _e35; ++l) {
        cloud_overlap(l, i, ((n_region * ((k - 1))) + k)) = 1.0e+00;
      } }
      { const int _e36 = (k - 1);
      for (j = 1; j <= _e36; ++j) {
        { const int _e37 = n_profile;
        for (l = 1; l <= _e37; ++l) {
          cloud_overlap(l, i, ((n_region * ((j - 1))) + k)) = 0.0e+00;
          cloud_overlap(l, i, ((n_region * ((k - 1))) + j)) = 0.0e+00;
        } }
      } }
    } }
    { const int _e38 = n_region;
    for (k = 1; k <= _e38; ++k) {
      { const int _e39 = n_profile;
      for (l = 1; l <= _e39; ++l) {
        if ((area_upper(l, k) > tol_cloud)) {
          { const int _e40 = n_region;
          for (j = 1; j <= _e40; ++j) {
            cloud_overlap(l, i, ((n_region * ((j - 1))) + k)) = (area_overlap(l, k, j) / area_upper(l, k));
          } }
        }
      } }
    } }
    { const int _e41 = n_region;
    for (k = 1; k <= _e41; ++k) {
      { const int _e42 = n_profile;
      for (l = 1; l <= _e42; ++l) {
        cloud_overlap(l, i, ((n_region * (((n_region + k) - 1))) + k)) = 1.0e+00;
      } }
      { const int _e43 = (k - 1);
      for (j = 1; j <= _e43; ++j) {
        { const int _e44 = n_profile;
        for (l = 1; l <= _e44; ++l) {
          cloud_overlap(l, i, ((n_region * (((n_region + j) - 1))) + k)) = 0.0e+00;
          cloud_overlap(l, i, ((n_region * (((n_region + k) - 1))) + j)) = 0.0e+00;
        } }
      } }
    } }
    { const int _e45 = n_region;
    for (k = 1; k <= _e45; ++k) {
      { const int _e46 = n_profile;
      for (l = 1; l <= _e46; ++l) {
        if ((area_lower(l, k) > tol_cloud)) {
          { const int _e47 = n_region;
          for (j = 1; j <= _e47; ++j) {
            cloud_overlap(l, i, ((n_region * (((n_region + j) - 1))) + k)) = (area_overlap(l, j, k) / area_lower(l, k));
          } }
        }
      } }
    } }
    if ((i < n_layer)) {
      { const int _e48 = n_region;
      for (k = 1; k <= _e48; ++k) {
        { const int _e49 = n_profile;
        for (l = 1; l <= _e49; ++l) {
          area_upper(l, k) = area_lower(l, k);
        } }
      } }
    }
  } }
  { const int _e50 = n_profile;
  for (l = 1; l <= _e50; ++l) {
    tot_cloud_cover(l) = (1.0e+00 - tot_cloud_cover(l));
  } }
}

}  // namespace lfric::physics
