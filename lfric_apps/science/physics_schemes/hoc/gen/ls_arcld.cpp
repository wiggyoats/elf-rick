// ls_arcld (HoC boundary layer and Smith cloud), ported from the preprocessed Fortran by hoc/f2c/f2c.py
#include "science/physics_schemes/hoc/gen/ls_arcld.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/pc2_constants_mod.hpp"
#include "science/physics_schemes/hoc/gen/ls_cld.hpp"

namespace lfric::physics::hoc {

// ls_arcld (ls_arcld.f90 lines 30-645)
void ls_arcld(double* p_layer_centres_p, double* rhcrit_p, double* p_layer_boundaries_p, int rhc_row_length, int rhc_rows, int bl_levels, int levels_per_level, int large_levels, double* fv_cos_theta_latitude_p, int* ntml_p, lg* cumulus_p, lg l_mixing_ratio, double* qcf_latest_p, double* t_latest_p, double* q_latest_p, double* qcl_latest_p, double* area_cloud_fraction_p, double* bulk_cloud_fraction_p, double* cloud_fraction_liquid_p, double* cloud_fraction_frozen_p, int& error_code) {
  using planet_constants_mod::lcrcp;
  using atm_fields_bounds_mod::tdims;
  using atm_fields_bounds_mod::pdims;
  using atm_fields_bounds_mod::tdims_s;
  using cloud_inputs_mod::i_cld_area;
  using pc2_constants_mod::acf_off;
  using pc2_constants_mod::acf_cusack;
  using pc2_constants_mod::acf_brooks;
  V3<double> p_layer_centres{p_layer_centres_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 0, (pdims.k_end) - (0) + 1};
  V3<double> rhcrit{rhcrit_p, 1, (rhc_row_length), 1, (rhc_rows), 1, (tdims.k_end) - (1) + 1};
  V3<double> p_layer_boundaries{p_layer_boundaries_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 0, (pdims.k_end) - (0) + 1};
  V2<double> fv_cos_theta_latitude{fv_cos_theta_latitude_p, tdims_s.i_start, (tdims_s.i_end) - (tdims_s.i_start) + 1, tdims_s.j_start, (tdims_s.j_end) - (tdims_s.j_start) + 1};
  V2<int> ntml{ntml_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V2<lg> cumulus{cumulus_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1};
  V3<double> qcf_latest{qcf_latest_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> t_latest{t_latest_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> q_latest{q_latest_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> qcl_latest{qcl_latest_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> area_cloud_fraction{area_cloud_fraction_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> bulk_cloud_fraction{bulk_cloud_fraction_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> cloud_fraction_liquid{cloud_fraction_liquid_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> cloud_fraction_frozen{cloud_fraction_frozen_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  const double drat_thresh = 3.0e-1;
  const double tol_test = 1.0e-11;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "LS_ARCLD";
  [[maybe_unused]] double qt_norm_next = uninit_value<double>();
  [[maybe_unused]] double stretcher = uninit_value<double>();
  [[maybe_unused]] double inverse_level = uninit_value<double>();
  [[maybe_unused]] double delta_p = uninit_value<double>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int k_index = uninit_value<int>();
  [[maybe_unused]] A2<double> qsl(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end);
  [[maybe_unused]] A2<double> qt_norm(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end);
  [[maybe_unused]] A3<double> rhcrit_large(1, rhc_row_length, 1, rhc_rows, 1, large_levels);
  [[maybe_unused]] A3<double> p_large(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, large_levels);
  [[maybe_unused]] A3<double> t_large(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, large_levels);
  [[maybe_unused]] A3<double> q_large(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, large_levels);
  [[maybe_unused]] A3<double> qcf_large(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, large_levels);
  [[maybe_unused]] A3<double> cloud_fraction_large(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, large_levels);
  [[maybe_unused]] A3<double> qcl_large(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, large_levels);
  [[maybe_unused]] A3<double> cloud_fraction_liquid_large(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, large_levels);
  [[maybe_unused]] A3<double> cloud_fraction_frozen_large(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, large_levels);
  [[maybe_unused]] A2<int> ntml_large(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end);
  [[maybe_unused]] A3<lg> linked(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tdims.k_end);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  error_code = 0;
  if ((i_cld_area == acf_off)) {
    throw std::runtime_error("ls_arcld: lines 265-280 not ported (not run in the BOMEX reference)");
  } else if ((i_cld_area == acf_cusack)) {
    inverse_level = (1.0 / levels_per_level);
    { const int _e1 = tdims.j_end;
    for (j = tdims.j_start; j <= _e1; ++j) {
      if (l_mixing_ratio) {
        qsat_wat_mix(&qsl(tdims.i_start, j), &t_latest(tdims.i_start, j, 1), &p_layer_centres(pdims.i_start, j, 1), tdims.i_len);
      } else {
        qsat_wat(&qsl(tdims.i_start, j), &t_latest(tdims.i_start, j, 1), &p_layer_centres(pdims.i_start, j, 1), tdims.i_len);
      }
      { const int _e2 = tdims.i_end;
      for (i = tdims.i_start; i <= _e2; ++i) {
        qt_norm(i, j) = (((q_latest(i, j, 1) + qcf_latest(i, j, 1))) / qsl(i, j));
      } }
      if (l_mixing_ratio) {
        qsat_wat_mix(&qsl(tdims.i_start, j), &t_latest(tdims.i_start, j, 2), &p_layer_centres(pdims.i_start, j, 2), tdims.i_len);
      } else {
        qsat_wat(&qsl(tdims.i_start, j), &t_latest(tdims.i_start, j, 1), &p_layer_centres(pdims.i_start, j, 1), tdims.i_len);
      }
    } }
    { const int _e3 = rhc_rows;
    for (j = 1; j <= _e3; ++j) {
      { const int _e4 = rhc_row_length;
      for (i = 1; i <= _e4; ++i) {
        rhcrit_large(i, j, 1) = rhcrit(i, j, 1);
        rhcrit_large(i, j, large_levels) = rhcrit(i, j, tdims.k_end);
      } }
    } }
    { const int _e5 = tdims.j_end;
    for (j = tdims.j_start; j <= _e5; ++j) {
      { const int _e6 = tdims.i_end;
      for (i = tdims.i_start; i <= _e6; ++i) {
        p_large(i, j, 1) = p_layer_centres(i, j, 1);
        t_large(i, j, 1) = t_latest(i, j, 1);
        q_large(i, j, 1) = q_latest(i, j, 1);
        qcf_large(i, j, 1) = qcf_latest(i, j, 1);
        p_large(i, j, large_levels) = p_layer_centres(i, j, tdims.k_end);
        t_large(i, j, large_levels) = t_latest(i, j, tdims.k_end);
        q_large(i, j, large_levels) = q_latest(i, j, tdims.k_end);
        qcf_large(i, j, large_levels) = qcf_latest(i, j, tdims.k_end);
        qt_norm_next = (((q_latest(i, j, 2) + qcf_latest(i, j, 2))) / qsl(i, j));
        linked(i, j, 1) = ((drat_thresh >= std::abs((qt_norm(i, j) - qt_norm_next))));
        qt_norm(i, j) = qt_norm_next;
      } }
    } }
    { const int _e7 = ((tdims.k_end - 1));
    for (k = 2; k <= _e7; ++k) {
      if (l_mixing_ratio) {
        qsat_wat_mix(ptr(qsl), &t_latest(tdims.i_start, tdims.j_start, ((k + 1))), &p_layer_centres(pdims.i_start, pdims.j_start, ((k + 1))), tdims.i_len);
      } else {
        qsat_wat(ptr(qsl), &t_latest(tdims.i_start, tdims.j_start, ((k + 1))), &p_layer_centres(pdims.i_start, pdims.j_start, ((k + 1))), tdims.i_len);
      }
      { const int _e8 = tdims.j_end;
      for (j = tdims.j_start; j <= _e8; ++j) {
        { const int _e9 = tdims.i_end;
        for (i = tdims.i_start; i <= _e9; ++i) {
          qt_norm_next = (((q_latest(i, j, ((k + 1))) + qcf_latest(i, j, ((k + 1))))) / qsl(i, j));
          linked(i, j, k) = ((drat_thresh >= std::abs((qt_norm(i, j) - qt_norm_next))));
          qt_norm(i, j) = qt_norm_next;
        } }
      } }
    } }
    { const int _e10 = ((tdims.k_end - 1));
    for (k = 2; k <= _e10; ++k) {
      k_index = (3 + ((levels_per_level * ((k - 2)))));
      { const int _e11 = rhc_rows;
      for (j = 1; j <= _e11; ++j) {
        { const int _e12 = rhc_row_length;
        for (i = 1; i <= _e12; ++i) {
          rhcrit_large(i, j, (k_index - 1)) = rhcrit(i, j, k);
          rhcrit_large(i, j, k_index) = rhcrit(i, j, k);
          rhcrit_large(i, j, (k_index + 1)) = rhcrit(i, j, k);
        } }
      } }
      { const int _e13 = tdims.j_end;
      for (j = tdims.j_start; j <= _e13; ++j) {
        { const int _e14 = tdims.i_end;
        for (i = tdims.i_start; i <= _e14; ++i) {
          delta_p = (((p_layer_boundaries(i, j, ((k - 1))) - p_layer_boundaries(i, j, k))) * inverse_level);
          if ((p_layer_centres(i, j, k) >= ((p_layer_boundaries(i, j, k) + delta_p)))) {
            p_large(i, j, k_index) = p_layer_centres(i, j, k);
          } else {
            p_large(i, j, k_index) = (0.5 * ((p_layer_boundaries(i, j, k) + p_layer_boundaries(i, j, ((k - 1))))));
          }
          p_large(i, j, ((k_index - 1))) = (p_large(i, j, k_index) + delta_p);
          p_large(i, j, ((k_index + 1))) = (p_large(i, j, k_index) - delta_p);
          t_large(i, j, k_index) = t_latest(i, j, k);
          q_large(i, j, k_index) = q_latest(i, j, k);
          qcf_large(i, j, k_index) = qcf_latest(i, j, k);
          if (linked(i, j, ((k - 1)))) {
            if (linked(i, j, k)) {
              stretcher = (delta_p / ((p_layer_centres(i, j, (k - 1)) - p_layer_centres(i, j, (k + 1)))));
              t_large(i, j, ((k_index + 1))) = (stretcher * ((t_latest(i, j, ((k + 1))) - t_latest(i, j, ((k - 1))))));
              q_large(i, j, ((k_index + 1))) = (stretcher * ((q_latest(i, j, ((k + 1))) - q_latest(i, j, ((k - 1))))));
              qcf_large(i, j, ((k_index + 1))) = (stretcher * ((qcf_latest(i, j, ((k + 1))) - qcf_latest(i, j, ((k - 1))))));
            } else {
              stretcher = (delta_p / ((p_layer_centres(i, j, (k - 1)) - p_large(i, j, k_index))));
              t_large(i, j, ((k_index + 1))) = (stretcher * ((t_large(i, j, k_index) - t_latest(i, j, ((k - 1))))));
              q_large(i, j, ((k_index + 1))) = (stretcher * ((q_large(i, j, k_index) - q_latest(i, j, ((k - 1))))));
              qcf_large(i, j, ((k_index + 1))) = (stretcher * ((qcf_large(i, j, k_index) - qcf_latest(i, j, ((k - 1))))));
            }
          } else {
            if (linked(i, j, k)) {
              stretcher = (delta_p / ((p_large(i, j, k_index) - p_layer_centres(i, j, (k + 1)))));
              t_large(i, j, ((k_index + 1))) = (stretcher * ((t_latest(i, j, ((k + 1))) - t_large(i, j, k_index))));
              q_large(i, j, ((k_index + 1))) = (stretcher * ((q_latest(i, j, ((k + 1))) - q_large(i, j, k_index))));
              qcf_large(i, j, ((k_index + 1))) = (stretcher * ((qcf_latest(i, j, ((k + 1))) - qcf_large(i, j, k_index))));
            } else {
              t_large(i, j, ((k_index + 1))) = 0.0;
              q_large(i, j, ((k_index + 1))) = 0.0;
              qcf_large(i, j, ((k_index + 1))) = 0.0;
            }
          }
          if ((q_large(i, j, k_index) < ((std::abs(q_large(i, j, ((k_index + 1)))) + tol_test)))) q_large(i, j, ((k_index + 1))) = 0.0;
          if ((qcf_large(i, j, k_index) < ((std::abs(qcf_large(i, j, ((k_index + 1)))) + tol_test)))) qcf_large(i, j, ((k_index + 1))) = 0.0;
          t_large(i, j, ((k_index - 1))) = (t_large(i, j, k_index) - t_large(i, j, ((k_index + 1))));
          q_large(i, j, ((k_index - 1))) = (q_large(i, j, k_index) - q_large(i, j, ((k_index + 1))));
          qcf_large(i, j, ((k_index - 1))) = (qcf_large(i, j, k_index) - qcf_large(i, j, ((k_index + 1))));
          t_large(i, j, ((k_index + 1))) = (t_large(i, j, ((k_index + 1))) + t_large(i, j, k_index));
          q_large(i, j, ((k_index + 1))) = (q_large(i, j, ((k_index + 1))) + q_large(i, j, k_index));
          qcf_large(i, j, ((k_index + 1))) = (qcf_large(i, j, ((k_index + 1))) + qcf_large(i, j, k_index));
        } }
      } }
    } }
    { const int _e15 = tdims.j_end;
    for (j = tdims.j_start; j <= _e15; ++j) {
      { const int _e16 = tdims.i_end;
      for (i = tdims.i_start; i <= _e16; ++i) {
        ntml_large(i, j) = (3 + ((levels_per_level * ((ntml(i, j) - 1)))));
      } }
    } }
    ls_cld(ptr(p_large), ptr(rhcrit_large), large_levels, bl_levels, rhc_row_length, rhc_rows, ptr(ntml_large), ptr(cumulus), l_mixing_ratio, ptr(t_large), ptr(cloud_fraction_large), ptr(q_large), ptr(qcf_large), ptr(qcl_large), ptr(cloud_fraction_liquid_large), ptr(cloud_fraction_frozen_large), error_code);
    { const int _e17 = tdims.j_end;
    for (j = tdims.j_start; j <= _e17; ++j) {
      { const int _e18 = tdims.i_end;
      for (i = tdims.i_start; i <= _e18; ++i) {
        t_latest(i, j, 1) = t_large(i, j, 1);
        q_latest(i, j, 1) = q_large(i, j, 1);
        area_cloud_fraction(i, j, 1) = cloud_fraction_large(i, j, 1);
        bulk_cloud_fraction(i, j, 1) = cloud_fraction_large(i, j, 1);
        qcl_latest(i, j, 1) = qcl_large(i, j, 1);
        cloud_fraction_liquid(i, j, 1) = cloud_fraction_liquid_large(i, j, 1);
        cloud_fraction_frozen(i, j, 1) = cloud_fraction_frozen_large(i, j, 1);
        t_latest(i, j, tdims.k_end) = t_large(i, j, large_levels);
        q_latest(i, j, tdims.k_end) = q_large(i, j, large_levels);
        area_cloud_fraction(i, j, tdims.k_end) = cloud_fraction_large(i, j, large_levels);
        bulk_cloud_fraction(i, j, tdims.k_end) = cloud_fraction_large(i, j, large_levels);
        qcl_latest(i, j, tdims.k_end) = qcl_large(i, j, large_levels);
        cloud_fraction_liquid(i, j, tdims.k_end) = cloud_fraction_liquid_large(i, j, large_levels);
        cloud_fraction_frozen(i, j, tdims.k_end) = cloud_fraction_frozen_large(i, j, large_levels);
      } }
    } }
    { const int _e19 = ((tdims.k_end - 1));
    for (k = 2; k <= _e19; ++k) {
      k_index = (3 + ((levels_per_level * ((k - 2)))));
      { const int _e20 = tdims.j_end;
      for (j = tdims.j_start; j <= _e20; ++j) {
        { const int _e21 = tdims.i_end;
        for (i = tdims.i_start; i <= _e21; ++i) {
          area_cloud_fraction(i, j, k) = fmax2(cloud_fraction_large(i, j, k_index), (fmax2(cloud_fraction_large(i, j, ((k_index + 1))), cloud_fraction_large(i, j, ((k_index - 1))))));
          bulk_cloud_fraction(i, j, k) = (inverse_level * (((cloud_fraction_large(i, j, ((k_index - 1))) + cloud_fraction_large(i, j, k_index)) + cloud_fraction_large(i, j, ((k_index + 1))))));
          qcl_latest(i, j, k) = (inverse_level * (((qcl_large(i, j, ((k_index - 1))) + qcl_large(i, j, k_index)) + qcl_large(i, j, ((k_index + 1))))));
          cloud_fraction_liquid(i, j, k) = (inverse_level * (((cloud_fraction_liquid_large(i, j, ((k_index - 1))) + cloud_fraction_liquid_large(i, j, k_index)) + cloud_fraction_liquid_large(i, j, ((k_index + 1))))));
          cloud_fraction_frozen(i, j, k) = (inverse_level * (((cloud_fraction_frozen_large(i, j, ((k_index - 1))) + cloud_fraction_frozen_large(i, j, k_index)) + cloud_fraction_frozen_large(i, j, ((k_index + 1))))));
          q_latest(i, j, k) = (q_latest(i, j, k) - qcl_latest(i, j, k));
          t_latest(i, j, k) = (t_latest(i, j, k) + ((qcl_latest(i, j, k) * lcrcp)));
        } }
      } }
    } }
  } else if ((i_cld_area == acf_brooks)) {
    throw std::runtime_error("ls_arcld: lines 624-639 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics::hoc
