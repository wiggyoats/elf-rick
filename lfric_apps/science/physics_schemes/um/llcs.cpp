// llcs (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/llcs.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"
#include "science/physics_schemes/um/modules/gen_phys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"
#include "science/physics_schemes/um/modules/timestep_mod.hpp"

namespace lfric::physics {

void time_relax(int nlevels, double* theta_start_p, double* theta_adjust_p, double* q_start_p,
                double* q_adjust_p, double* theta_adj_rlx_p, double* q_adj_rlx_p) {
  using cv_run_mod::llcs_timescale;
  using timestep_mod::timestep;
  V1<double> theta_start{theta_start_p, 1}, theta_adjust{theta_adjust_p, 1}, q_start{q_start_p, 1},
             q_adjust{q_adjust_p, 1}, theta_adj_rlx{theta_adj_rlx_p, 1}, q_adj_rlx{q_adj_rlx_p, 1};
  const double exp_fac = 1.0 - std::exp(-timestep / llcs_timescale);
  for (int i = 1; i <= nlevels; ++i) theta_adj_rlx(i) = theta_start(i) + (theta_adjust(i) - theta_start(i)) * exp_fac;
  for (int i = 1; i <= nlevels; ++i) q_adj_rlx(i) = q_start(i) + (q_adjust(i) - q_start(i)) * exp_fac;
}

// llcs_control (llcs.f90 lines 60-122)
void llcs_control(int row_length, int rows, double* t_s_arr_p, double* q_s_arr_p, double* qcl_s_arr_p, double* p_half_arr_p, double* p_full_arr_p, double* t_f_arr_p, double* q_f_arr_p, double* qcl_inc_arr_p, double* cfl_arr_p, double* rain_arr_p) {
  using nlsizes_namelist_mod::model_levels;
  V3<double> t_s_arr{t_s_arr_p, 1, (row_length), 1, (rows), 1};
  V3<double> q_s_arr{q_s_arr_p, 1, (row_length), 1, (rows), 1};
  V3<double> qcl_s_arr{qcl_s_arr_p, 1, (row_length), 1, (rows), 1};
  V3<double> p_half_arr{p_half_arr_p, 1, (row_length), 1, (rows), 1};
  V3<double> p_full_arr{p_full_arr_p, 1, (row_length), 1, (rows), 1};
  V3<double> t_f_arr{t_f_arr_p, 1, (row_length), 1, (rows), 1};
  V3<double> q_f_arr{q_f_arr_p, 1, (row_length), 1, (rows), 1};
  V3<double> qcl_inc_arr{qcl_inc_arr_p, 1, (row_length), 1, (rows), 1};
  V3<double> cfl_arr{cfl_arr_p, 1, (row_length), 1, (rows), 1};
  V2<double> rain_arr{rain_arr_p, 1, (row_length), 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "LLCS_CONTROL";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int nlevels = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  nlevels = model_levels;
  { const int _e1 = rows;
  for (j = 1; j <= _e1; ++j) {
    { const int _e2 = row_length;
    for (i = 1; i <= _e2; ++i) {
      convection_scheme(nlevels, &t_s_arr(i, j, 1), &q_s_arr(i, j, 1), &qcl_s_arr(i, j, 1), &p_half_arr(i, j, 1), &p_full_arr(i, j, 1), &t_f_arr(i, j, 1), &q_f_arr(i, j, 1), &qcl_inc_arr(i, j, 1), &cfl_arr(i, j, 1), rain_arr(i, j));
    } }
  } }
}

// convection_scheme (llcs.f90 lines 127-326)
void convection_scheme(int nlevels, double* theta_start_p, double* q_start_p, double* qcl_start_p, double* p_half_p, double* p_full_p, double* theta_final_p, double* q_final_p, double* qcl_inc_p, double* cloud_frac_p, double& rain_sec) {
  using cv_run_mod::llcs_cloud_precip;
  using cv_run_mod::llcs_opt_crit_condens;
  V1<double> theta_start{theta_start_p, 1};
  V1<double> q_start{q_start_p, 1};
  V1<double> qcl_start{qcl_start_p, 1};
  V1<double> p_half{p_half_p, 1};
  V1<double> p_full{p_full_p, 1};
  V1<double> theta_final{theta_final_p, 1};
  V1<double> q_final{q_final_p, 1};
  V1<double> qcl_inc{qcl_inc_p, 1};
  V1<double> cloud_frac{cloud_frac_p, 1};
  [[maybe_unused]] int j_lev = uninit_value<int>();
  [[maybe_unused]] int convbase = uninit_value<int>();
  [[maybe_unused]] int cloudbase = uninit_value<int>();
  [[maybe_unused]] int final_level = uninit_value<int>();
  [[maybe_unused]] A1<double> theta_adjust(1, nlevels);
  [[maybe_unused]] A1<double> theta_noq_adjust(1, nlevels);
  [[maybe_unused]] A1<double> theta_adj_rlx(1, nlevels);
  [[maybe_unused]] A1<double> theta_noq_adj_rlx(1, nlevels);
  [[maybe_unused]] A1<double> q_adjust(1, nlevels);
  [[maybe_unused]] A1<double> q_adj_rlx(1, nlevels);
  [[maybe_unused]] A1<double> q_conserve(1, nlevels);
  [[maybe_unused]] A1<double> q_dummy(1, nlevels);
  [[maybe_unused]] A1<double> delta_p(1, nlevels);
  [[maybe_unused]] A1<double> xmin(1, nlevels);
  [[maybe_unused]] double rh_use = uninit_value<double>();
  [[maybe_unused]] lg convection_flag = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg moist_has_happened = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg moist_trigger = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  for (int _i1 = 1; _i1 <= nlevels; ++_i1)
    delta_p(_i1) = (p_half(_i1) - p_half((_i1 - (1) + (2))));
  initialise(nlevels, ptr(theta_start), ptr(q_start), final_level, ptr(theta_adjust), ptr(theta_noq_adjust), ptr(theta_adj_rlx), ptr(theta_noq_adj_rlx), ptr(theta_final), ptr(q_adjust), ptr(q_adj_rlx), ptr(q_conserve), ptr(q_dummy), ptr(q_final), ptr(qcl_inc), ptr(cloud_frac), ptr(xmin), rain_sec, moist_has_happened, convection_flag);
  if ((llcs_cloud_precip == llcs_opt_crit_condens)) {
    throw std::runtime_error("convection_scheme: lines 224-228 not ported (not run in the BOMEX reference)");
  }
  { const int _e2 = (nlevels - 1);
  for (j_lev = 1; j_lev <= _e2; ++j_lev) {
    if ((final_level == j_lev)) {
      diagnose(nlevels, j_lev, ptr(theta_adjust), ptr(q_adjust), ptr(p_full), convection_flag, convbase, cloudbase, final_level, moist_trigger, rh_use);
      if ((convbase != (-1))) {
        if ((cloudbase == (-1))) {
          dry_convection(nlevels, convbase, ptr(theta_adjust), ptr(theta_noq_adjust), ptr(q_adjust), final_level);
        } else {
          moist_convection(nlevels, convbase, cloudbase, rh_use, ptr(p_full), ptr(theta_adjust), ptr(theta_noq_adjust), ptr(q_adjust), moist_has_happened, moist_trigger, final_level);
        }
      }
    }
  } }
  if (convection_flag) {
    time_relax(nlevels, ptr(theta_start), ptr(theta_adjust), ptr(q_start), ptr(q_adjust), ptr(theta_adj_rlx), ptr(q_adj_rlx));
    if (moist_has_happened) {
      time_relax(nlevels, ptr(theta_start), ptr(theta_noq_adjust), ptr(q_start), ptr(q_adjust), ptr(theta_noq_adj_rlx), ptr(q_dummy));
    }
    conserve_moisture(nlevels, ptr(delta_p), ptr(q_start), ptr(q_adj_rlx), ptr(q_conserve));
    if (moist_has_happened) {
      rain(nlevels, ptr(theta_start), ptr(theta_noq_adj_rlx), ptr(q_conserve), ptr(qcl_start), ptr(xmin), ptr(p_full), ptr(delta_p), ptr(theta_adj_rlx), rain_sec, ptr(q_final), ptr(qcl_inc), ptr(cloud_frac));
    }
    if (moist_has_happened) {
      conserve_enthalpy(nlevels, ptr(theta_start), ptr(theta_adj_rlx), ptr(theta_noq_adj_rlx), ptr(p_full), ptr(delta_p), ptr(theta_final));
    } else {
      conserve_enthalpy(nlevels, ptr(theta_start), ptr(theta_adj_rlx), ptr(theta_adj_rlx), ptr(p_full), ptr(delta_p), ptr(theta_final));
    }
  }
}

// initialise (llcs.f90 lines 335-405)
void initialise(int nlevels, double* theta_start_p, double* q_start_p, int& final_level, double* theta_adjust_p, double* theta_noq_adjust_p, double* theta_adj_rlx_p, double* theta_noq_adj_rlx_p, double* theta_final_p, double* q_adjust_p, double* q_adj_rlx_p, double* q_conserve_p, double* q_dummy_p, double* q_final_p, double* qcl_inc_p, double* cloud_frac_p, double* xmin_p, double& rain_sec, lg& moist_has_happened, lg& convection_flag) {
  V1<double> theta_start{theta_start_p, 1};
  V1<double> q_start{q_start_p, 1};
  V1<double> theta_adjust{theta_adjust_p, 1};
  V1<double> theta_noq_adjust{theta_noq_adjust_p, 1};
  V1<double> theta_adj_rlx{theta_adj_rlx_p, 1};
  V1<double> theta_noq_adj_rlx{theta_noq_adj_rlx_p, 1};
  V1<double> theta_final{theta_final_p, 1};
  V1<double> q_adjust{q_adjust_p, 1};
  V1<double> q_adj_rlx{q_adj_rlx_p, 1};
  V1<double> q_conserve{q_conserve_p, 1};
  V1<double> q_dummy{q_dummy_p, 1};
  V1<double> q_final{q_final_p, 1};
  V1<double> qcl_inc{qcl_inc_p, 1};
  V1<double> cloud_frac{cloud_frac_p, 1};
  V1<double> xmin{xmin_p, 1};
  for (int _i1 = 1; _i1 <= nlevels; ++_i1)
    theta_adjust(_i1) = theta_start(_i1);
  for (int _i2 = 1; _i2 <= nlevels; ++_i2)
    theta_noq_adjust(_i2) = theta_start(_i2);
  for (int _i3 = 1; _i3 <= nlevels; ++_i3)
    theta_adj_rlx(_i3) = theta_start(_i3);
  for (int _i4 = 1; _i4 <= nlevels; ++_i4)
    theta_noq_adj_rlx(_i4) = theta_start(_i4);
  for (int _i5 = 1; _i5 <= nlevels; ++_i5)
    theta_final(_i5) = theta_start(_i5);
  for (int _i6 = 1; _i6 <= nlevels; ++_i6)
    q_adjust(_i6) = q_start(_i6);
  for (int _i7 = 1; _i7 <= nlevels; ++_i7)
    q_adj_rlx(_i7) = q_start(_i7);
  for (int _i8 = 1; _i8 <= nlevels; ++_i8)
    q_conserve(_i8) = q_start(_i8);
  for (int _i9 = 1; _i9 <= nlevels; ++_i9)
    q_final(_i9) = q_start(_i9);
  for (int _i10 = 1; _i10 <= nlevels; ++_i10)
    q_dummy(_i10) = q_start(_i10);
  for (int _i11 = 1; _i11 <= nlevels; ++_i11)
    qcl_inc(_i11) = 0.0;
  for (int _i12 = 1; _i12 <= nlevels; ++_i12)
    cloud_frac(_i12) = 0.0;
  for (int _i13 = 1; _i13 <= nlevels; ++_i13)
    xmin(_i13) = 0.0;
  rain_sec = 0.0;
  final_level = 1;
  moist_has_happened = false;
  convection_flag = false;
}

// diagnose (llcs.f90 lines 408-530)
void diagnose(int nlevels, int current_level, double* theta_start_p, double* q_start_p, double* p_full_p, lg& convection_flag, int& convbase, int& cloudbase, int& final_level, lg& moist_trigger, double& rh_use) {
  using cv_run_mod::llcs_rhcrit;
  using gen_phys_inputs_mod::l_mr_physics;
  V1<double> theta_start{theta_start_p, 1};
  V1<double> q_start{q_start_p, 1};
  V1<double> p_full{p_full_p, 1};
  [[maybe_unused]] int j_lev = uninit_value<int>();
  [[maybe_unused]] double temp = uninit_value<double>();
  [[maybe_unused]] double q_sat = uninit_value<double>();
  [[maybe_unused]] double q_crit = uninit_value<double>();
  cloudbase = (-1);
  convbase = (-1);
  final_level = (-1);
  rh_use = 1.0;
  moist_trigger = false;
  temp = real_temp(theta_start(current_level), p_full(current_level));
  if (l_mr_physics) {
    qsat_wat_mix(&q_sat, &temp, &p_full(current_level), 1);
  } else {
    throw std::runtime_error("diagnose: lines 473-473 not ported (not run in the BOMEX reference)");
  }
  q_crit = (llcs_rhcrit * q_sat);
  moist_trigger = ((q_start(current_level) >= q_crit));
  if ((((theta_start(current_level) >= theta_start((current_level + 1)))) || moist_trigger)) {
    if ((q_start(current_level) >= 0.0)) {
      convbase = current_level;
      convection_flag = true;
      { const int _e1 = (nlevels - 1);
      for (j_lev = current_level; j_lev <= _e1; ++j_lev) {
        temp = real_temp(theta_start(j_lev), p_full(j_lev));
        if (l_mr_physics) {
          qsat_wat_mix(&q_sat, &temp, &p_full(j_lev), 1);
        } else {
          throw std::runtime_error("diagnose: lines 495-495 not ported (not run in the BOMEX reference)");
        }
        q_crit = (llcs_rhcrit * q_sat);
        if ((q_start(j_lev) >= q_crit)) {
          cloudbase = std::max<int>(j_lev, (convbase + 1));
          break;
        }
      } }
    } else {
      final_level = (current_level + 1);
    }
  } else {
    final_level = (current_level + 1);
  }
}

// dry_convection (llcs.f90 lines 533-600)
void dry_convection(int nlevels, int convbase, double* theta_adjust_p, double* theta_noq_adjust_p, double* q_adjust_p, int& final_level) {
  V1<double> theta_adjust{theta_adjust_p, 1};
  V1<double> theta_noq_adjust{theta_noq_adjust_p, 1};
  V1<double> q_adjust{q_adjust_p, 1};
  [[maybe_unused]] int j_lev = uninit_value<int>();
  final_level = (-1);
  { const int _e1 = nlevels;
  for (j_lev = (convbase + 1); j_lev <= _e1; ++j_lev) {
    if ((((theta_adjust((j_lev - 1)) >= theta_adjust(j_lev))) && ((q_adjust((j_lev - 1)) >= 0.0)))) {
      theta_adjust(j_lev) = theta_adjust((j_lev - 1));
      theta_noq_adjust(j_lev) = theta_noq_adjust((j_lev - 1));
      if ((((q_adjust((j_lev - 1)) >= 0.0)) && ((q_adjust((j_lev - 1)) > q_adjust(j_lev))))) {
        q_adjust(j_lev) = q_adjust((j_lev - 1));
      }
    } else {
      final_level = j_lev;
      break;
    }
  } }
}

// moist_convection (llcs.f90 lines 604-768)
void moist_convection(int nlevels, int convbase, int cloudbase, double rh_use, double* p_full_p, double* theta_adjust_p, double* theta_noq_adjust_p, double* q_adjust_p, lg& moist_has_happened, lg& moist_trigger, int& final_level) {
  using gen_phys_inputs_mod::l_mr_physics;
  using planet_constants_mod::cp;
  using planet_constants_mod::r;
  using planet_constants_mod::g;
  using planet_constants_mod::repsilon;
  using water_constants_mod::lc;
  using water_constants_mod::hcapv;
  V1<double> p_full{p_full_p, 1};
  V1<double> theta_adjust{theta_adjust_p, 1};
  V1<double> theta_noq_adjust{theta_noq_adjust_p, 1};
  V1<double> q_adjust{q_adjust_p, 1};
  [[maybe_unused]] int j_lev = uninit_value<int>();
  [[maybe_unused]] A1<double> temp(1, nlevels);
  [[maybe_unused]] double q_sat = uninit_value<double>();
  [[maybe_unused]] double r_sat = uninit_value<double>();
  [[maybe_unused]] double temp_v = uninit_value<double>();
  [[maybe_unused]] double gamma_s = uninit_value<double>();
  [[maybe_unused]] double gamma_p = uninit_value<double>();
  [[maybe_unused]] double rho = uninit_value<double>();
  [[maybe_unused]] double q_adjust_save = uninit_value<double>();
  final_level = (-1);
  for (int _i1 = 1; _i1 <= nlevels; ++_i1)
    temp(_i1) = real_temp(theta_adjust(_i1), p_full(_i1));
  if ((((cloudbase - convbase)) >= 2)) {
    dry_convection((cloudbase - 1), convbase, ptr(theta_adjust), ptr(theta_noq_adjust), ptr(q_adjust), final_level);
    for (int _i2 = 1; _i2 <= nlevels; ++_i2)
      temp(_i2) = real_temp(theta_adjust(_i2), p_full(_i2));
  }
  if ((final_level == (-1))) {
    { const int _e3 = nlevels;
    for (j_lev = cloudbase; j_lev <= _e3; ++j_lev) {
      if ((((theta_adjust((j_lev - 1)) >= theta_adjust(j_lev))) || moist_trigger)) {
        moist_trigger = false;
        if ((q_adjust((j_lev - 1)) >= 0.0)) {
          if (l_mr_physics) {
            qsat_wat_mix(&q_sat, &temp(j_lev), &p_full(j_lev), 1);
          } else {
            throw std::runtime_error("moist_convection: lines 710-710 not ported (not run in the BOMEX reference)");
          }
          q_sat = (rh_use * q_sat);
          q_adjust_save = q_adjust(j_lev);
          q_adjust(j_lev) = fmax2(q_adjust(j_lev), q_sat);
          qsat_wat_mix(&r_sat, &temp(j_lev), &p_full(j_lev), 1);
          r_sat = (rh_use * r_sat);
          gamma_s = (-((g * ((((1 + r_sat)) * ((1 + (((lc * r_sat)) / ((r * temp((j_lev - 1)))))))))) / (((cp + (r_sat * hcapv)) + (((repsilon + r_sat)) * ((((r_sat * fipow(lc, 2))) / ((r * fipow(temp((j_lev - 1)), 2))))))))));
          qsat_wat_mix(&r_sat, &temp((j_lev - 1)), &p_full((j_lev - 1)), 1);
          r_sat = (rh_use * r_sat);
          temp_v = ((temp((j_lev - 1)) * ((1 + (r_sat / repsilon)))) / ((1 + r_sat)));
          rho = (p_full((j_lev - 1)) / ((r * temp_v)));
          gamma_p = (((1.0 / ((rho * g)))) * gamma_s);
          if ((((temp((j_lev - 1)) + ((gamma_p * ((p_full((j_lev - 1)) - p_full(j_lev))))))) <= temp(j_lev))) {
            final_level = j_lev;
            q_adjust(j_lev) = q_adjust_save;
            break;
          }
          temp(j_lev) = (temp((j_lev - 1)) + (gamma_p * ((p_full((j_lev - 1)) - p_full(j_lev)))));
          theta_adjust(j_lev) = potential_temp(temp(j_lev), p_full(j_lev));
          moist_has_happened = true;
          theta_noq_adjust(j_lev) = fmax2(theta_noq_adjust((j_lev - 1)), theta_noq_adjust(j_lev));
        } else {
          final_level = j_lev;
          break;
        }
      } else {
        final_level = j_lev;
        break;
      }
    } }
  }
}

// conserve_moisture (llcs.f90 lines 813-913)
void conserve_moisture(int nlevels, double* delta_p_p, double* q_start_p, double* q_adj_rlx_p, double* q_conserve_p) {
  using planet_constants_mod::g;
  V1<double> delta_p{delta_p_p, 1};
  V1<double> q_start{q_start_p, 1};
  V1<double> q_adj_rlx{q_adj_rlx_p, 1};
  V1<double> q_conserve{q_conserve_p, 1};
  [[maybe_unused]] int bottom = uninit_value<int>();
  [[maybe_unused]] int top = uninit_value<int>();
  [[maybe_unused]] int j_lev = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int n = uninit_value<int>();
  [[maybe_unused]] double q_start_total_mass = uninit_value<double>();
  [[maybe_unused]] double q_adj_rlx_total_mass = uninit_value<double>();
  [[maybe_unused]] double q_inc_ratio = uninit_value<double>();
  [[maybe_unused]] A1<double> q_start_mass(1, nlevels);
  [[maybe_unused]] A1<double> q_adj_rlx_mass(1, nlevels);
  [[maybe_unused]] A1<double> q_inc(1, nlevels);
  [[maybe_unused]] lg stopnow = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  stopnow = false;
  for (int _i1 = 1; _i1 <= nlevels; ++_i1)
    q_conserve(_i1) = q_adj_rlx(_i1);
  for (int _i2 = 1; _i2 <= nlevels; ++_i2)
    q_inc(_i2) = std::abs((q_adj_rlx(_i2) - q_start(_i2)));
  n = 2;
  { const int _e3 = nlevels;
  for (j_lev = 1; j_lev <= _e3; ++j_lev) {
    for (int _i4 = 1; _i4 <= nlevels; ++_i4)
      q_start_mass(_i4) = 0.0;
    for (int _i5 = 1; _i5 <= nlevels; ++_i5)
      q_adj_rlx_mass(_i5) = 0.0;
    if ((j_lev == n)) {
      find_bounds(nlevels, ptr(q_inc), n, stopnow, bottom, top);
      if ((!stopnow)) {
        { const int _e6 = top;
        for (k = bottom; k <= _e6; ++k) {
          q_start_mass(k) = ((std::abs(q_start(k)) * delta_p(k)) / g);
          q_adj_rlx_mass(k) = ((std::abs(q_adj_rlx(k)) * delta_p(k)) / g);
        } }
        q_start_total_mass = [&]() { double _sum8 = 0.0; for (int _i7 = bottom; _i7 <= top; ++_i7)  _sum8 += (q_start_mass(_i7)); return _sum8; }();
        q_adj_rlx_total_mass = [&]() { double _sum10 = 0.0; for (int _i9 = bottom; _i9 <= top; ++_i9)  _sum10 += (q_adj_rlx_mass(_i9)); return _sum10; }();
        q_inc_ratio = (q_start_total_mass / q_adj_rlx_total_mass);
        { const int _e11 = top;
        for (k = bottom; k <= _e11; ++k) {
          q_conserve(k) = (std::abs(q_adj_rlx(k)) * q_inc_ratio);
        } }
      } else {
        break;
      }
    }
  } }
}

// rain (llcs.f90 lines 916-1129)
void rain(int nlevels, double* theta_start_p, double* theta_noq_adj_rlx_p, double* q_conserve_p, double* qcl_start_p, double* xmin_p, double* p_full_p, double* delta_p_p, double* theta_adj_rlx_p, double& rain_sec, double* q_final_p, double* qcl_inc_p, double* cloud_frac_p) {
  using cv_run_mod::llcs_cloud_precip;
  using cv_run_mod::llcs_opt_all_rain;
  using cv_run_mod::llcs_opt_all_cloud;
  using cv_run_mod::llcs_opt_crit_condens;
  using cv_run_mod::llcs_opt_const_frac;
  using cv_run_mod::llcs_detrain_coef;
  using cv_run_mod::llcs_timescale;
  using cv_run_mod::llcs_rain_frac;
  using planet_constants_mod::cp;
  using planet_constants_mod::g;
  using timestep_mod::timestep;
  using water_constants_mod::lc;
  V1<double> theta_start{theta_start_p, 1};
  V1<double> theta_noq_adj_rlx{theta_noq_adj_rlx_p, 1};
  V1<double> q_conserve{q_conserve_p, 1};
  V1<double> qcl_start{qcl_start_p, 1};
  V1<double> xmin{xmin_p, 1};
  V1<double> p_full{p_full_p, 1};
  V1<double> delta_p{delta_p_p, 1};
  V1<double> theta_adj_rlx{theta_adj_rlx_p, 1};
  V1<double> q_final{q_final_p, 1};
  V1<double> qcl_inc{qcl_inc_p, 1};
  V1<double> cloud_frac{cloud_frac_p, 1};
  [[maybe_unused]] int j_lev = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int n = uninit_value<int>();
  [[maybe_unused]] int bottom = uninit_value<int>();
  [[maybe_unused]] int top = uninit_value<int>();
  [[maybe_unused]] double event_q_total = uninit_value<double>();
  [[maybe_unused]] double total_latent = uninit_value<double>();
  [[maybe_unused]] double total_latent_new = uninit_value<double>();
  [[maybe_unused]] double rain_out = uninit_value<double>();
  [[maybe_unused]] double rain_out_new = uninit_value<double>();
  [[maybe_unused]] double latent_ratio = uninit_value<double>();
  [[maybe_unused]] double temp_new = uninit_value<double>();
  [[maybe_unused]] A1<double> q_level(1, nlevels);
  [[maybe_unused]] A1<double> latent(1, nlevels);
  [[maybe_unused]] A1<double> temp(1, nlevels);
  [[maybe_unused]] A1<double> temp_noq(1, nlevels);
  [[maybe_unused]] A1<double> theta_inc(1, nlevels);
  [[maybe_unused]] A1<double> qcl_excess(1, nlevels);
  [[maybe_unused]] double qcl_tot = uninit_value<double>();
  [[maybe_unused]] lg stopnow = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] A1<lg> is_conv(1, nlevels);
  stopnow = false;
  for (int _i1 = 1; _i1 <= nlevels; ++_i1)
    is_conv(_i1) = false;
  rain_sec = 0.0;
  for (int _i2 = 1; _i2 <= nlevels; ++_i2)
    q_final(_i2) = q_conserve(_i2);
  for (int _i3 = 1; _i3 <= nlevels; ++_i3)
    theta_inc(_i3) = std::abs((theta_adj_rlx(_i3) - theta_start(_i3)));
  for (int _i4 = 1; _i4 <= nlevels; ++_i4)
    qcl_inc(_i4) = 0.0;
  for (int _i5 = 1; _i5 <= nlevels; ++_i5)
    qcl_excess(_i5) = 0.0;
  for (int _i6 = 1; _i6 <= nlevels; ++_i6)
    cloud_frac(_i6) = 0.0;
  qcl_tot = 0.0;
  n = 2;
  for (int _i7 = 1; _i7 <= nlevels; ++_i7)
    temp_noq(_i7) = real_temp(theta_noq_adj_rlx(_i7), p_full(_i7));
  { const int _e8 = nlevels;
  for (j_lev = 1; j_lev <= _e8; ++j_lev) {
    if ((j_lev == n)) {
      find_bounds(nlevels, ptr(theta_inc), n, stopnow, bottom, top);
      if (stopnow) {
        break;
      }
      for (int _i9 = 1; _i9 <= nlevels; ++_i9)
        temp(_i9) = real_temp(theta_adj_rlx(_i9), p_full(_i9));
      for (int _i10 = 1; _i10 <= nlevels; ++_i10)
        latent(_i10) = 0.0;
      for (int _i11 = 1; _i11 <= nlevels; ++_i11)
        q_level(_i11) = 0.0;
      event_q_total = 0.0;
      total_latent = 0.0;
      total_latent_new = 0.0;
      latent_ratio = 0.0;
      rain_out = 0.0;
      rain_out_new = 0.0;
      { const int _e12 = top;
      for (k = bottom; k <= _e12; ++k) {
        latent(k) = (((delta_p(k) / g) * cp) * ((temp(k) - temp_noq(k))));
        is_conv(k) = true;
      } }
      total_latent = [&]() { double _sum14 = 0.0; for (int _i13 = bottom; _i13 <= top; ++_i13)  _sum14 += (latent(_i13)); return _sum14; }();
      if ((total_latent > 0.0)) {
        { const int _e15 = top;
        for (k = bottom; k <= _e15; ++k) {
          qcl_inc(k) = ((latent(k) * ((g / delta_p(k)))) / lc);
          if ((qcl_inc(k) > 0.0)) {
            cloud_frac(k) = ((llcs_detrain_coef * timestep) / llcs_timescale);
          }
        } }
        rain_out = (total_latent / lc);
        { const int _e16 = top;
        for (k = bottom; k <= _e16; ++k) {
          q_level(k) = (((delta_p(k) / g)) * q_conserve(k));
        } }
        event_q_total = [&]() { double _sum18 = 0.0; for (int _i17 = bottom; _i17 <= top; ++_i17)  _sum18 += (q_level(_i17)); return _sum18; }();
        if ((rain_out > event_q_total)) {
          throw std::runtime_error("rain: lines 1072-1082 not ported (not run in the BOMEX reference)");
        }
        { const int _e19 = top;
        for (k = bottom; k <= _e19; ++k) {
          q_level(k) = ((q_level(k) * ((event_q_total - rain_out))) / event_q_total);
          q_final(k) = (((g / delta_p(k))) * q_level(k));
        } }
      }
    }
  } }
  { const auto _c20 = llcs_cloud_precip;
  if (_c20 == llcs_opt_all_rain) {
    rain_sec = ([&]() { double _sum22 = 0.0; for (int _i21 = 1; _i21 <= nlevels; ++_i21)  _sum22 += (((qcl_inc(_i21) * delta_p(_i21)) / g)); return _sum22; }() / timestep);
    for (int _i23 = 1; _i23 <= nlevels; ++_i23)
      qcl_inc(_i23) = 0.0;
    for (int _i24 = 1; _i24 <= nlevels; ++_i24)
      cloud_frac(_i24) = 0.0;
  }
  else if (_c20 == llcs_opt_all_cloud) {
    rain_sec = 0.0;
  }
  else if (_c20 == llcs_opt_crit_condens) {
    throw std::runtime_error("rain: lines 1110-1120 not ported (not run in the BOMEX reference)");
  }
  else if (_c20 == llcs_opt_const_frac) {
    rain_sec = ([&]() { double _sum26 = 0.0; for (int _i25 = 1; _i25 <= nlevels; ++_i25)  _sum26 += ((((qcl_inc(_i25) * llcs_rain_frac) * delta_p(_i25)) / g)); return _sum26; }() / timestep);
    for (int _i27 = 1; _i27 <= nlevels; ++_i27)
      qcl_inc(_i27) = (qcl_inc(_i27) * ((1 - llcs_rain_frac)));
    for (int _i28 = 1; _i28 <= nlevels; ++_i28)
      cloud_frac(_i28) = (cloud_frac(_i28) * ((1 - llcs_rain_frac)));
  }
  }
}

// conserve_enthalpy (llcs.f90 lines 1132-1226)
void conserve_enthalpy(int nlevels, double* theta_start_p, double* theta_adj_rlx_p, double* theta_noq_adj_rlx_p, double* p_full_p, double* delta_p_p, double* theta_final_p) {
  using planet_constants_mod::cp;
  using planet_constants_mod::g;
  V1<double> theta_start{theta_start_p, 1};
  V1<double> theta_adj_rlx{theta_adj_rlx_p, 1};
  V1<double> theta_noq_adj_rlx{theta_noq_adj_rlx_p, 1};
  V1<double> p_full{p_full_p, 1};
  V1<double> delta_p{delta_p_p, 1};
  V1<double> theta_final{theta_final_p, 1};
  [[maybe_unused]] int bottom = uninit_value<int>();
  [[maybe_unused]] int top = uninit_value<int>();
  [[maybe_unused]] int n = uninit_value<int>();
  [[maybe_unused]] int j_lev = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] double total_heating = uninit_value<double>();
  [[maybe_unused]] double total_mass = uninit_value<double>();
  [[maybe_unused]] double temp_correction = uninit_value<double>();
  [[maybe_unused]] A1<double> temp_start(1, nlevels);
  [[maybe_unused]] A1<double> temp_adj_rlx(1, nlevels);
  [[maybe_unused]] A1<double> temp_noq_adj_rlx(1, nlevels);
  [[maybe_unused]] A1<double> temp_final(1, nlevels);
  [[maybe_unused]] A1<double> dry_heating(1, nlevels);
  [[maybe_unused]] A1<double> mass(1, nlevels);
  [[maybe_unused]] A1<double> theta_dry_inc(1, nlevels);
  [[maybe_unused]] lg stopnow = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  for (int _i1 = 1; _i1 <= nlevels; ++_i1)
    temp_start(_i1) = real_temp(theta_start(_i1), p_full(_i1));
  for (int _i2 = 1; _i2 <= nlevels; ++_i2)
    temp_adj_rlx(_i2) = real_temp(theta_adj_rlx(_i2), p_full(_i2));
  for (int _i3 = 1; _i3 <= nlevels; ++_i3)
    temp_noq_adj_rlx(_i3) = real_temp(theta_noq_adj_rlx(_i3), p_full(_i3));
  for (int _i4 = 1; _i4 <= nlevels; ++_i4)
    temp_final(_i4) = real_temp(theta_final(_i4), p_full(_i4));
  stopnow = false;
  for (int _i5 = 1; _i5 <= nlevels; ++_i5)
    theta_dry_inc(_i5) = (theta_noq_adj_rlx(_i5) - theta_start(_i5));
  for (int _i6 = 1; _i6 <= nlevels; ++_i6)
    theta_final(_i6) = theta_adj_rlx(_i6);
  n = 2;
  { const int _e7 = nlevels;
  for (j_lev = 1; j_lev <= _e7; ++j_lev) {
    if ((j_lev == n)) {
      find_bounds(nlevels, ptr(theta_dry_inc), n, stopnow, bottom, top);
      if ((!stopnow)) {
        { const int _e8 = top;
        for (k = bottom; k <= _e8; ++k) {
          mass(k) = 0.0;
          dry_heating(k) = 0.0;
          mass(k) = (delta_p(k) / g);
          dry_heating(k) = ((cp * ((temp_noq_adj_rlx(k) - temp_start(k)))) * mass(k));
        } }
        total_mass = [&]() { double _sum10 = 0.0; for (int _i9 = bottom; _i9 <= top; ++_i9)  _sum10 += (mass(_i9)); return _sum10; }();
        total_heating = [&]() { double _sum12 = 0.0; for (int _i11 = bottom; _i11 <= top; ++_i11)  _sum12 += (dry_heating(_i11)); return _sum12; }();
        temp_correction = (total_heating / ((cp * total_mass)));
        { const int _e13 = top;
        for (k = bottom; k <= _e13; ++k) {
          temp_final(k) = (temp_adj_rlx(k) - temp_correction);
          theta_final(k) = potential_temp(temp_final(k), p_full(k));
        } }
      } else {
        break;
      }
    }
  } }
}

// real_temp (llcs.f90 lines 1352-1366)
double real_temp(double theta, double p) {
  using planet_constants_mod::kappa;
  using planet_constants_mod::p_zero;
  double real_temp = uninit_value<double>();
  real_temp = (theta * frpow(((p / p_zero)), kappa));
  return real_temp;
}

// potential_temp (llcs.f90 lines 1369-1383)
double potential_temp(double t, double p) {
  using planet_constants_mod::kappa;
  using planet_constants_mod::p_zero;
  double potential_temp = uninit_value<double>();
  potential_temp = (t * frpow(((p_zero / p)), kappa));
  return potential_temp;
}

// find_bounds (llcs.f90 lines 1284-1349)
void find_bounds(int nlevels, double* inc_p, int& n, lg& stopnow, int& bottom, int& top) {
  V1<double> inc{inc_p, 1};
  [[maybe_unused]] int j_lev = uninit_value<int>();
  bottom = (-1);
  { const int _e1 = nlevels;
  for (j_lev = n; j_lev <= _e1; ++j_lev) {
    if ((bottom == (-1))) {
      if ((inc(j_lev) > 0)) {
        bottom = (j_lev - 1);
      } else if ((j_lev == nlevels)) {
        stopnow = true;
        break;
      }
    }
    if ((j_lev == nlevels)) {
      top = (j_lev - 1);
      break;
    }
    if (((((j_lev - 1) != bottom)) && ((inc(j_lev) == 0)))) {
      if ((bottom != (-1))) {
        top = (j_lev - 1);
        break;
      }
    }
  } }
  n = (top + 1);
}

}  // namespace lfric::physics
