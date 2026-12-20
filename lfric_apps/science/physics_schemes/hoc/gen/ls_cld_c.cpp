// ls_cld_c (HoC boundary layer and Smith cloud), ported from the preprocessed Fortran by hoc/f2c/f2c.py
#include "science/physics_schemes/hoc/gen/ls_cld_c.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"

namespace lfric::physics::hoc {

// ls_cld_c (ls_cld_c.f90 lines 32-368)
void ls_cld_c(double* p_f_p, double* rhcrit_p, double* qsl_f_p, double* qn_f_p, double* q_f_p, double* t_f_p, double* qcl_f_p, double* cf_f_p, double* grid_qc_f_p, double* bs_f_p, int* indx_p, int& points, int& rhc_row_length, int& rhc_rows, int& bl_levels, int& k, lg& l_mixing_ratio) {
  using water_constants_mod::lc;
  using planet_constants_mod::lcrcp;
  using planet_constants_mod::r;
  using planet_constants_mod::repsilon;
  using atm_fields_bounds_mod::tdims;
  using cloud_inputs_mod::i_eacf;
  using cloud_inputs_mod::all_clouds;
  V2<double> p_f{p_f_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1};
  V2<double> rhcrit{rhcrit_p, 1, (rhc_row_length), 1, (rhc_rows)};
  V2<double> qsl_f{qsl_f_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1};
  V2<double> qn_f{qn_f_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1};
  V2<double> q_f{q_f_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1};
  V2<double> t_f{t_f_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1};
  V2<double> qcl_f{qcl_f_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1};
  V2<double> cf_f{cf_f_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1};
  V2<double> grid_qc_f{grid_qc_f_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1};
  V2<double> bs_f{bs_f_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1};
  V2<int> indx{indx_p, 1, ((tdims.j_len * tdims.i_len)), 1, (2)};
  const double wtn = 0.75;
  const int its = 5;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "LS_CLD_C";
  [[maybe_unused]] double alphl = uninit_value<double>();
  [[maybe_unused]] double al = uninit_value<double>();
  [[maybe_unused]] double alphal = uninit_value<double>();
  [[maybe_unused]] double qn_adj = uninit_value<double>();
  [[maybe_unused]] double rhcritx = uninit_value<double>();
  [[maybe_unused]] int multrhc = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int ii = uninit_value<int>();
  [[maybe_unused]] int ij = uninit_value<int>();
  [[maybe_unused]] int n = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  [[maybe_unused]] double qs = uninit_value<double>();
  [[maybe_unused]] A1<double> qcn(1, points);
  [[maybe_unused]] A1<double> t(1, points);
  [[maybe_unused]] A1<double> q(1, points);
  [[maybe_unused]] A1<double> bs(1, points);
  [[maybe_unused]] A1<double> alphal_nm1(1, points);
  if ((((rhc_row_length * rhc_rows)) > 1)) {
    multrhc = 1;
  } else {
    multrhc = 0;
  }
  alphl = ((repsilon * lc) / r);
  { const int _e1 = points;
  for (i = 1; i <= _e1; ++i) {
    ii = indx(i, 1);
    ij = indx(i, 2);
    if ((multrhc == 1)) {
      rhcritx = rhcrit(ii, ij);
    } else {
      rhcritx = rhcrit(1, 1);
    }
    qcn(i) = qn_f(ii, ij);
    alphal = ((alphl * qsl_f(ii, ij)) / ((t_f(ii, ij) * t_f(ii, ij))));
    al = (1.0 / ((1.0 + ((lcrcp * alphal)))));
    alphal_nm1(i) = alphal;
    if ((rhcritx < 1.0)) {
      bs(i) = ((((1.0 - rhcritx)) * al) * qsl_f(ii, ij));
      if ((qcn(i) <= 0.0)) {
        cf_f(ii, ij) = ((0.5 * ((1.0 + qcn(i)))) * ((1.0 + qcn(i))));
        qcn(i) = (((((1.0 + qcn(i))) * ((1.0 + qcn(i)))) * ((1.0 + qcn(i)))) / 6.0);
      } else if ((qcn(i) < 1.0)) {
        cf_f(ii, ij) = (1.0 - ((0.5 * ((1.0 - qcn(i)))) * ((1.0 - qcn(i)))));
        qcn(i) = (qcn(i) + (((((1.0 - qcn(i))) * ((1.0 - qcn(i)))) * ((1.0 - qcn(i)))) / 6.0));
      } else {
        cf_f(ii, ij) = 1.0;
      }
      if ((i_eacf >= all_clouds)) {
        if ((k <= bl_levels)) {
          qn_adj = (((qn_f(ii, ij) + 0.184)) / ((1.0 - 0.184)));
        } else {
          qn_adj = (((qn_f(ii, ij) + 0.0955)) / ((1.0 - 0.0955)));
        }
        if ((qn_adj <= 0.0)) {
          cf_f(ii, ij) = ((0.5 * ((1.0 + qn_adj))) * ((1.0 + qn_adj)));
        } else if ((qn_adj < 1.0)) {
          cf_f(ii, ij) = (1.0 - ((0.5 * ((1.0 - qn_adj))) * ((1.0 - qn_adj))));
        } else {
          cf_f(ii, ij) = 1.0;
        }
      }
    } else {
      bs(i) = al;
      cf_f(ii, ij) = 1.0;
    }
    qcl_f(ii, ij) = (qcn(i) * bs(i));
    q(i) = (q_f(ii, ij) - qcl_f(ii, ij));
    t(i) = (t_f(ii, ij) + (lcrcp * qcl_f(ii, ij)));
  } }
  if ((its >= 2)) {
    { const int _e2 = its;
    for (n = 2; n <= _e2; ++n) {
      rhcritx = rhcrit(1, 1);
      { const int _e3 = points;
      for (i = 1; i <= _e3; ++i) {
        ii = indx(i, 1);
        ij = indx(i, 2);
        if ((multrhc == 1)) {
          rhcritx = rhcrit(ii, ij);
        } else {
          rhcritx = rhcrit(1, 1);
        }
        if ((t(i) > t_f(ii, ij))) {
          if (l_mixing_ratio) {
            qsat_wat_mix(&qs, &t(i), &p_f(ii, ij), 1);
          } else {
            qsat_wat(&qs, &t(i), &p_f(ii, ij), 1);
          }
          alphal = (((qs - qsl_f(ii, ij))) / ((t(i) - t_f(ii, ij))));
          alphal = ((wtn * alphal) + (((1.0 - wtn)) * alphal_nm1(i)));
          alphal_nm1(i) = alphal;
          al = (1.0 / ((1.0 + ((lcrcp * alphal)))));
          if ((rhcritx < 1.0)) {
            bs(i) = ((((1.0 - rhcritx)) * al) * qsl_f(ii, ij));
          } else {
            bs(i) = al;
          }
          qcl_f(ii, ij) = (qcn(i) * bs(i));
          q(i) = (q_f(ii, ij) - qcl_f(ii, ij));
          t(i) = (t_f(ii, ij) + (lcrcp * qcl_f(ii, ij)));
        }
      } }
    } }
  }
  { const int _e4 = points;
  for (i = 1; i <= _e4; ++i) {
    ii = indx(i, 1);
    ij = indx(i, 2);
    q_f(ii, ij) = q(i);
    t_f(ii, ij) = t(i);
    grid_qc_f(ii, ij) = (bs(i) * qn_f(ii, ij));
    bs_f(ii, ij) = bs(i);
  } }
  return;
}

}  // namespace lfric::physics::hoc
