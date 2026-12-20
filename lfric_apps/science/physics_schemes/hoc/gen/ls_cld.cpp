// ls_cld (HoC boundary layer and Smith cloud), ported from the preprocessed Fortran by hoc/f2c/f2c.py
#include "science/physics_schemes/hoc/gen/ls_cld.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"
#include "science/physics_schemes/um/modules/conversions_mod.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/hoc/modules/c_cldsgs_mod.hpp"
#include "science/physics_schemes/hoc/modules/missing_data_mod.hpp"
#include "science/physics_schemes/hoc/gen/ls_cld_c.hpp"
#include "science/physics_schemes/hoc/gen/vectlib_mod.hpp"

namespace lfric::physics::hoc {

// ls_cld (ls_cld.f90 lines 30-695)
void ls_cld(double* p_theta_levels_p, double* rhcrit_p, int& levels, int& bl_levels, int& rhc_row_length, int& rhc_rows, int* ntml_p, lg* cumulus_p, lg& l_mixing_ratio, double* t_p, double* cf_p, double* q_p, double* qcf_p, double* qcl_p, double* cfl_p, double* cff_p, int& i_err) {
  using cv_run_mod::l_param_conv;
  using conversions_mod::pi;
  using atm_fields_bounds_mod::pdims;
  using atm_fields_bounds_mod::tdims;
  using cloud_inputs_mod::cloud_fraction_method;
  using cloud_inputs_mod::ice_fraction_method;
  using cloud_inputs_mod::i_eacf;
  using cloud_inputs_mod::overlap_ice_liquid;
  using cloud_inputs_mod::ctt_weight;
  using cloud_inputs_mod::t_weight;
  using cloud_inputs_mod::qsat_fixed;
  using cloud_inputs_mod::sub_cld;
  using cloud_inputs_mod::smith_orig;
  using cloud_inputs_mod::cloud_top_temp;
  using cloud_inputs_mod::min_liq_overlap;
  using cloud_inputs_mod::all_clouds;
  using cloud_inputs_mod::not_mixph;
  using c_cldsgs_mod::qcfmin;
  using missing_data_mod::rmdi;
  V3<double> p_theta_levels{p_theta_levels_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (levels)};
  V3<double> rhcrit{rhcrit_p, 1, (rhc_row_length), 1, (rhc_rows), 1, (levels)};
  V2<int> ntml{ntml_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1};
  V2<lg> cumulus{cumulus_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1};
  V3<double> t{t_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (levels)};
  V3<double> cf{cf_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (levels)};
  V3<double> q{q_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (levels)};
  V3<double> qcf{qcf_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (levels)};
  V3<double> qcl{qcl_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (levels)};
  V3<double> cfl{cfl_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (levels)};
  V3<double> cff{cff_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (levels)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "LS_CLD";
  [[maybe_unused]] double rootwo = uninit_value<double>();
  [[maybe_unused]] double subgrid = uninit_value<double>();
  [[maybe_unused]] double phiqcf = uninit_value<double>();
  [[maybe_unused]] double cosqcf = uninit_value<double>();
  [[maybe_unused]] double overlap_max = uninit_value<double>();
  [[maybe_unused]] double overlap_min = uninit_value<double>();
  [[maybe_unused]] double overlap_random = uninit_value<double>();
  [[maybe_unused]] double temp0 = uninit_value<double>();
  [[maybe_unused]] double temp1 = uninit_value<double>();
  [[maybe_unused]] double temp2 = uninit_value<double>();
  [[maybe_unused]] double qn_imp = uninit_value<double>();
  [[maybe_unused]] double qn_adj = uninit_value<double>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int qc_points = uninit_value<int>();
  [[maybe_unused]] int multrhc = uninit_value<int>();
  [[maybe_unused]] A2<double> qcfrbs(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end);
  [[maybe_unused]] A2<double> qsl(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end);
  [[maybe_unused]] A2<double> qsl_out(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end);
  [[maybe_unused]] A2<double> qsl_ctt(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end);
  [[maybe_unused]] A2<double> qsl_ctt_out(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end);
  [[maybe_unused]] A2<double> qn(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end);
  [[maybe_unused]] A3<double> grid_qc(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, levels);
  [[maybe_unused]] A3<double> bs(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, levels);
  [[maybe_unused]] A3<double> ctt(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, levels);
  [[maybe_unused]] A3<double> cfl_max;
  [[maybe_unused]] A2<lg> lqc(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end);
  [[maybe_unused]] A2<int> idx(1, (tdims.j_len * tdims.i_len), 1, 2);
  [[maybe_unused]] A2<int> llwic(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end);
  [[maybe_unused]] double rhcritx = uninit_value<double>();
  [[maybe_unused]] int jj = uninit_value<int>();
  [[maybe_unused]] int jblock = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  jblock = 4;
  i_err = 0;
  if ((((rhc_row_length * rhc_rows)) > 1)) {
    multrhc = 1;
  } else {
    multrhc = 0;
  }
  if ((ice_fraction_method == min_liq_overlap)) {
    cfl_max = A3<double>(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, levels);
  } else {
    throw std::runtime_error("ls_cld: lines 271-271 not ported (not run in the BOMEX reference)");
  }
  if ((ice_fraction_method == cloud_top_temp)) {
    { const int _e1 = tdims.j_end; const int _s2 = jblock;
    for (jj = tdims.j_start; _s2 > 0 ? jj <= _e1 : jj >= _e1; jj += _s2) {
      { const int _e3 = std::min<int>((((jj + jblock)) - 1), tdims.j_len);
      for (j = jj; j <= _e3; ++j) {
        { const int _e4 = tdims.i_end;
        for (i = tdims.i_start; i <= _e4; ++i) {
          llwic(i, j) = 0;
        } }
      } }
      { const int _e5 = 1; const int _s6 = (-1);
      for (k = levels; _s6 > 0 ? k <= _e5 : k >= _e5; k += _s6) {
        { const int _e7 = std::min<int>((((jj + jblock)) - 1), tdims.j_len);
        for (j = jj; j <= _e7; ++j) {
          { const int _e8 = tdims.i_end;
          for (i = tdims.i_start; i <= _e8; ++i) {
            if ((llwic(i, j) != (k + 1))) {
              ctt(i, j, k) = t(i, j, k);
            } else {
              ctt(i, j, k) = ctt(i, j, (k + 1));
            }
            if ((qcf(i, j, k) > qcfmin)) {
              llwic(i, j) = k;
            }
          } }
        } }
      } }
    } }
  }
  { const int _e9 = levels;
  for (k = 1; k <= _e9; ++k) {
    { const int _e10 = tdims.j_end;
    for (j = tdims.j_start; j <= _e10; ++j) {
      { const int _e11 = tdims.i_end;
      for (i = tdims.i_start; i <= _e11; ++i) {
        qcl(i, j, k) = 0.0;
        cfl(i, j, k) = 0.0;
        grid_qc(i, j, k) = rmdi;
        bs(i, j, k) = rmdi;
      } }
    } }
    if (l_mixing_ratio) {
      qsat_wat_mix(ptr(qsl), &t(tdims.i_start, tdims.j_start, k), &p_theta_levels(pdims.i_start, pdims.j_start, k), tdims.i_len);
    } else {
      qsat_wat(ptr(qsl), &t(tdims.i_start, tdims.j_start, k), &p_theta_levels(pdims.i_start, pdims.j_start, k), tdims.i_len);
    }
    { const int _e12 = tdims.j_end;
    for (j = tdims.j_start; j <= _e12; ++j) {
      { const int _e13 = tdims.i_end;
      for (i = tdims.i_start; i <= _e13; ++i) {
        if ((multrhc == 1)) {
          rhcritx = rhcrit(i, j, k);
        } else {
          rhcritx = rhcrit(1, 1, k);
        }
        if (((!l_param_conv) || ((l_param_conv && (((!cumulus(i, j)) || ((cumulus(i, j) && ((k > (ntml(i, j) + 1))))))))))) {
          if ((rhcritx < 1.0)) {
            qn(i, j) = ((((q(i, j, k) / qsl(i, j)) - 1.0)) / ((1.0 - rhcritx)));
            lqc(i, j) = ((qn(i, j) > (-1.0)));
          } else {
            qn(i, j) = (q(i, j, k) - qsl(i, j));
            lqc(i, j) = ((qn(i, j) > 0.0));
          }
        } else if (l_param_conv) {
          lqc(i, j) = false;
        }
      } }
    } }
    qc_points = 0;
    { const int _e14 = tdims.j_end;
    for (j = tdims.j_start; j <= _e14; ++j) {
      { const int _e15 = tdims.i_end;
      for (i = tdims.i_start; i <= _e15; ++i) {
        if (lqc(i, j)) {
          qc_points = (qc_points + 1);
          idx(qc_points, 1) = i;
          idx(qc_points, 2) = j;
        }
      } }
    } }
    if ((qc_points > 0)) {
      ls_cld_c(&p_theta_levels(1, 1, k), &rhcrit(1, 1, k), ptr(qsl), ptr(qn), &q(1, 1, k), &t(1, 1, k), &qcl(1, 1, k), &cfl(1, 1, k), &grid_qc(1, 1, k), &bs(1, 1, k), ptr(idx), qc_points, rhc_row_length, rhc_rows, bl_levels, k, l_mixing_ratio);
    }
  } }
  if ((ice_fraction_method == min_liq_overlap)) {
    k = levels;
    { const int _e16 = tdims.j_end;
    for (j = tdims.j_start; j <= _e16; ++j) {
      { const int _e17 = tdims.i_end;
      for (i = tdims.i_start; i <= _e17; ++i) {
        cfl_max(i, j, k) = cfl(i, j, k);
      } }
    } }
    { const int _e18 = tdims.j_end;
    for (j = tdims.j_start; j <= _e18; ++j) {
      { const int _e19 = 1; const int _s20 = (-1);
      for (k = (levels - 1); _s20 > 0 ? k <= _e19 : k >= _e19; k += _s20) {
        { const int _e21 = tdims.i_end;
        for (i = tdims.i_start; i <= _e21; ++i) {
          if ((cfl(i, j, k) > cfl_max(i, j, (k + 1)))) {
            cfl_max(i, j, k) = cfl(i, j, k);
          } else {
            cfl_max(i, j, k) = cfl_max(i, j, (k + 1));
          }
        } }
      } }
    } }
  }
  rootwo = std::sqrt(2.0);
  { const int _e22 = levels;
  for (k = 1; k <= _e22; ++k) {
    if (l_mixing_ratio) {
      qsat_wat_mix(ptr(qsl), &t(tdims.i_start, tdims.j_start, k), &p_theta_levels(pdims.i_start, pdims.j_start, k), tdims.i_len);
    } else {
      qsat_wat(ptr(qsl), &t(tdims.i_start, tdims.j_start, k), &p_theta_levels(pdims.i_start, pdims.j_start, k), tdims.i_len);
    }
    if ((ice_fraction_method == cloud_top_temp)) {
      if (l_mixing_ratio) {
        qsat_wat_mix(ptr(qsl_ctt), &ctt(tdims.i_start, tdims.j_start, k), &p_theta_levels(pdims.i_start, pdims.j_start, k), tdims.i_len);
      } else {
        qsat_wat(ptr(qsl_ctt), &ctt(tdims.i_start, tdims.j_start, k), &p_theta_levels(pdims.i_start, pdims.j_start, k), tdims.i_len);
      }
      powr_v((*cm_tmp((tdims.i_len * tdims.j_len))), ptr(qsl_ctt), ctt_weight, ptr(qsl_ctt_out));
      for (int _i24 = tdims.j_start; _i24 <= tdims.j_end; ++_i24)
        for (int _i23 = tdims.i_start; _i23 <= tdims.i_end; ++_i23)
          qsl_ctt(_i23, _i24) = qsl_ctt_out(_i23, _i24);
      powr_v((*cm_tmp((tdims.i_len * tdims.j_len))), ptr(qsl), t_weight, ptr(qsl_out));
      for (int _i26 = tdims.j_start; _i26 <= tdims.j_end; ++_i26)
        for (int _i25 = tdims.i_start; _i25 <= tdims.i_end; ++_i25)
          qsl(_i25, _i26) = qsl_out(_i25, _i26);
      subgrid = (frpow(sub_cld, ((1.0 - t_weight))) / frpow(qsat_fixed, (((1.0 - t_weight) - ctt_weight))));
    }
    { const int _e27 = tdims.j_end;
    for (j = tdims.j_start; j <= _e27; ++j) {
      { const int _e28 = tdims.i_end;
      for (i = tdims.i_start; i <= _e28; ++i) {
        if ((multrhc == 1)) {
          rhcritx = rhcrit(i, j, k);
        } else {
          rhcritx = rhcrit(1, 1, k);
        }
        if ((rhcritx < 1.0)) {
          if ((ice_fraction_method == smith_orig)) {
            qcfrbs(i, j) = (qcf(i, j, k) / ((((1.0 - rhcritx)) * qsl(i, j))));
          } else if ((ice_fraction_method == cloud_top_temp)) {
            qcfrbs(i, j) = ((subgrid * qcf(i, j, k)) / (((((1.0 - rhcritx)) * qsl_ctt(i, j)) * qsl(i, j))));
          } else if ((ice_fraction_method == min_liq_overlap)) {
            qcfrbs(i, j) = ((fmax2((1.0 - cfl_max(i, j, k)), 0.05) * qcf(i, j, k)) / ((((1.0 - rhcritx)) * qsl(i, j))));
          } else {
          }
          if ((qcfrbs(i, j) <= 0.0)) {
            cff(i, j, k) = 0.0;
          } else if (((0.0 < qcfrbs(i, j)) && (((6.0 * qcfrbs(i, j))) <= 1.0))) {
            cff(i, j, k) = (0.5 * (frpow(((6.0 * qcfrbs(i, j))), ((2.0 / 3.0)))));
          } else if (((1.0 < ((6.0 * qcfrbs(i, j)))) && (qcfrbs(i, j) < 1.0))) {
            phiqcf = std::acos(((rootwo * 0.75) * ((1.0 - qcfrbs(i, j)))));
            cosqcf = std::cos((((phiqcf + ((4.0 * pi)))) / 3.0));
            cff(i, j, k) = (1.0 - (((4.0 * cosqcf) * cosqcf)));
          } else if ((qcfrbs(i, j) >= 1.0)) {
            cff(i, j, k) = 1.0;
          }
          if (((i_eacf == all_clouds) || (((i_eacf == not_mixph) && (cfl(i, j, k) < 0.05))))) {
            if (((0.0 < qcfrbs(i, j)) && (((6.0 * qcfrbs(i, j))) <= 1.0))) {
              qn_imp = (std::sqrt((2.0 * cff(i, j, k))) - 1.0);
            } else if (((1.0 < ((6.0 * qcfrbs(i, j)))) && (qcfrbs(i, j) < 1.0))) {
              qn_imp = (1.0 - std::sqrt((((1.0 - cff(i, j, k))) * 2.0)));
            } else {
              qn_imp = 1.0;
            }
            if ((k > bl_levels)) {
              qn_adj = (((qn_imp + 0.0955)) / ((1.0 - 0.0955)));
            } else {
              qn_adj = (((qn_imp + 0.184)) / ((1.0 - 0.184)));
            }
            if ((qcfrbs(i, j) <= 0.0)) {
              cff(i, j, k) = 0.0;
            } else if ((qn_adj <= 0.0)) {
              cff(i, j, k) = ((0.5 * ((1.0 + qn_adj))) * ((1.0 + qn_adj)));
            } else if ((qn_adj < 1.0)) {
              cff(i, j, k) = (1.0 - ((0.5 * ((1.0 - qn_adj))) * ((1.0 - qn_adj))));
            } else {
              cff(i, j, k) = 1.0;
            }
          }
        } else {
          if ((qcf(i, j, k) > 0.0)) {
            cff(i, j, k) = 1.0;
          } else {
            cff(i, j, k) = 0.0;
          }
        }
      } }
    } }
    if ((cloud_fraction_method == 1)) {
      { const int _e29 = tdims.j_end;
      for (j = tdims.j_start; j <= _e29; ++j) {
        { const int _e30 = tdims.i_end;
        for (i = tdims.i_start; i <= _e30; ++i) {
          cf(i, j, k) = fmin2((cfl(i, j, k) + cff(i, j, k)), 1.0);
        } }
      } }
    } else if ((cloud_fraction_method == 2)) {
      { const int _e31 = (tdims.j_len - (tdims.j_len % 2)); const int _s32 = 2;
      for (j = tdims.j_start; _s32 > 0 ? j <= _e31 : j >= _e31; j += _s32) {
        { const int _e33 = tdims.i_end;
        for (i = tdims.i_start; i <= _e33; ++i) {
          overlap_max = fmin2(cfl(i, j, k), cff(i, j, k));
          overlap_min = fmax2(((cfl(i, j, k) + cff(i, j, k)) - 1.0), 0.0);
          overlap_random = (cfl(i, j, k) * cff(i, j, k));
          temp0 = overlap_random;
          temp1 = (0.5 * ((overlap_max - overlap_min)));
          temp2 = ((0.5 * ((overlap_max + overlap_min))) - overlap_random);
          cf(i, j, k) = ((cfl(i, j, k) + cff(i, j, k)) - (((temp0 + (temp1 * overlap_ice_liquid)) + ((temp2 * overlap_ice_liquid) * overlap_ice_liquid))));
          cf(i, j, k) = fmin2(cf(i, j, k), (cfl(i, j, k) + cff(i, j, k)));
        } }
        { const int _e34 = tdims.i_end;
        for (i = tdims.i_start; i <= _e34; ++i) {
          overlap_max = fmin2(cfl(i, (j + 1), k), cff(i, (j + 1), k));
          overlap_min = fmax2(((cfl(i, (j + 1), k) + cff(i, (j + 1), k)) - 1.0), 0.0);
          overlap_random = (cfl(i, (j + 1), k) * cff(i, (j + 1), k));
          temp0 = overlap_random;
          temp1 = (0.5 * ((overlap_max - overlap_min)));
          temp2 = ((0.5 * ((overlap_max + overlap_min))) - overlap_random);
          cf(i, (j + 1), k) = ((cfl(i, (j + 1), k) + cff(i, (j + 1), k)) - (((temp0 + (temp1 * overlap_ice_liquid)) + ((temp2 * overlap_ice_liquid) * overlap_ice_liquid))));
          cf(i, (j + 1), k) = fmin2(cf(i, (j + 1), k), (cfl(i, (j + 1), k) + cff(i, (j + 1), k)));
        } }
      } }
      if (((tdims.j_len % 2) == 1)) {
        { const int _e35 = tdims.i_end;
        for (i = tdims.i_start; i <= _e35; ++i) {
          overlap_max = fmin2(cfl(i, tdims.j_len, k), cff(i, tdims.j_len, k));
          overlap_min = fmax2(((cfl(i, tdims.j_len, k) + cff(i, tdims.j_len, k)) - 1.0), 0.0);
          overlap_random = (cfl(i, tdims.j_len, k) * cff(i, tdims.j_len, k));
          temp0 = overlap_random;
          temp1 = (0.5 * ((overlap_max - overlap_min)));
          temp2 = ((0.5 * ((overlap_max + overlap_min))) - overlap_random);
          cf(i, tdims.j_len, k) = ((cfl(i, tdims.j_len, k) + cff(i, tdims.j_len, k)) - (((temp0 + (temp1 * overlap_ice_liquid)) + ((temp2 * overlap_ice_liquid) * overlap_ice_liquid))));
          cf(i, tdims.j_len, k) = fmin2(cf(i, tdims.j_len, k), (cfl(i, tdims.j_len, k) + cff(i, tdims.j_len, k)));
        } }
      }
      { const int _e36 = tdims.j_end;
      for (j = tdims.j_start; j <= _e36; ++j) {
        { const int _e37 = tdims.i_end;
        for (i = tdims.i_start; i <= _e37; ++i) {
          if (((cfl(i, j, k) + cff(i, j, k)) >= 1.0)) cf(i, j, k) = 1.0;
        } }
      } }
    } else {
    }
  } }
  cfl_max = decltype(cfl_max)();
  return;
}

}  // namespace lfric::physics::hoc
