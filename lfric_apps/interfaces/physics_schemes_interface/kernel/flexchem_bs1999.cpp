// flexchem_bs1999_kernel_mod (physics_schemes_interface/source/kernel/flexchem_bs1999_kernel_mod.F90): Burrows and Sharp
// (1999) gas abundances for hot Jupiters. The arithmetic keeps the Fortran's order of operations (gfortran, -Og, no
// reassociation, no fused multiply-adds).
#include "interfaces/physics_schemes_interface/kernel/flexchem_bs1999.hpp"

#include <cmath>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "socrates/fio.hpp"
#include "socrates/modules/gas_list_pcf.hpp"

namespace lfric::physics {

namespace {

using namespace gas_list_pcf;

constexpr double hydrogen_num_frac = 0.91183;
constexpr double helium_num_frac = 1.0 - hydrogen_num_frac;
constexpr double r_gas = 8.3143;
constexpr double r_gas_cal = 1.9858775;
constexpr double atm_per_pa = 1.0 / 1.01325e+05;
constexpr double x_si = 3.28;
constexpr double t_remove_o = 1500.0;
constexpr double t_trans_scale_remove_o = 10.0;
constexpr double t_trans_scale_tio = 10.0, t_trans_scale_vo = 10.0, t_trans_scale_na = 20.0, t_trans_scale_k = 20.0,
                 t_trans_scale_li = 20.0, t_trans_scale_rb = 20.0, t_trans_scale_cs = 20.0;

// num_atoms_z = 10**(log_eps_z - 12): PARAMETERs the Fortran compiler folds with MPFR (correctly rounded); libm's pow gives the
// same values for these eleven (checked against exact arithmetic).
double num_atoms(const double log_eps) { return frpow(10.0, log_eps - 12.0); }
const double num_atoms_c = num_atoms(9.50), num_atoms_n = num_atoms(8.86), num_atoms_o = num_atoms(9.76),
             num_atoms_na = num_atoms(7.24), num_atoms_si = num_atoms(8.51), num_atoms_k = num_atoms(6.03),
             num_atoms_ti = num_atoms(5.95), num_atoms_v = num_atoms(4.93), num_atoms_li = num_atoms(4.26),
             num_atoms_rb = num_atoms(3.52), num_atoms_cs = num_atoms(2.08);

// Polynomial fits to the condensation curves: {slope, intercept} for high and low pressure.
constexpr double poly_highp_tio_vo[2] = {-3.96274342e-05, 5.20741797e-04};
constexpr double poly_highp_na[2] = {-5.58256919e-05, 8.81851644e-04};
constexpr double poly_highp_k[2] = {-5.46977180e-05, 8.19104478e-04};
constexpr double poly_highp_li[2] = {-3.50995394e-05, 6.51993843e-04};
constexpr double poly_highp_rb[2] = {-6.06654087e-05, 8.09569974e-04};
constexpr double poly_highp_cs[2] = {-5.29210264e-05, 7.71577097e-04};
constexpr double poly_lowp_tio_vo[2] = {-2.91788901e-05, 5.11801742e-04};
constexpr double poly_lowp_na[2] = {-6.69921629e-05, 8.90116829e-04};
constexpr double poly_lowp_k[2] = {-6.46633572e-05, 8.29549449e-04};
constexpr double poly_lowp_li[2] = {-3.55469185e-05, 6.52116945e-04};
constexpr double poly_lowp_rb[2] = {-3.19328287e-05, 8.69542964e-04};
constexpr double poly_lowp_cs[2] = {-3.85306167e-05, 7.63040762e-04};

constexpr double log_p_trans_tio_vo = 1.0, log_p_trans_na = 1.0, log_p_trans_k = 1.0, log_p_trans_li = 1.0,
                 log_p_trans_rb = -2.0, log_p_trans_cs = 1.0;
constexpr double max_exp = 50.0;

double calc_cond_temp(const double log_p_bar, const double log_p_trans, const double* poly_highp, const double* poly_lowp) {
  const double work = 1.0 / (std::exp(fmin2(-(log_p_bar - log_p_trans) / 0.1, max_exp)) + 1.0);
  return 1.0 / ((poly_lowp[0] * log_p_bar + poly_lowp[1])) * (1.0 - work) +
         1.0 / ((poly_highp[0] * log_p_bar + poly_highp[1])) * work;
}

double calc_k1(const double t) {
  constexpr double eqcoeff_1[5] = {1.106131e+06, -5.6895e+04, 62.565, -5.81396e-04, 2.346515e-08};
  return std::exp((eqcoeff_1[0] / t + eqcoeff_1[1] + eqcoeff_1[2] * t + eqcoeff_1[3] * fipow(t, 2) + eqcoeff_1[4] * fipow(t, 3)) /
                  (r_gas_cal * t));
}

double calc_k2(const double t) {
  constexpr double eqcoeff_2[5] = {8.16413e+05, -2.9109e+04, 58.5878, -7.8284e-04, 4.729048e-08};
  return std::exp((eqcoeff_2[0] / t + eqcoeff_2[1] + eqcoeff_2[2] * t + eqcoeff_2[3] * fipow(t, 2) + eqcoeff_2[4] * fipow(t, 3)) /
                  (r_gas_cal * t));
}

// The condensation of a metal or oxide: its abundance switches on below the condensation temperature.
double condensing(const double num_atoms_z, const double t, const double log_p_bar, const double log_p_trans,
                  const double* poly_highp, const double* poly_lowp, const double t_trans_scale) {
  const double t_cond = calc_cond_temp(log_p_bar, log_p_trans, poly_highp, poly_lowp);
  return 2.0 * num_atoms_z / (std::exp(fmin2(-(t - t_cond) / t_trans_scale, max_exp)) + 1.0);
}

double calc_mmr_bs1999(const double p, const double t, const int iump) {
  double mmr = 0.0;
  const double log_p_bar = std::log10(p / 1.0e+05);
  const double oxygen_frac_remove = 1.0 / (std::exp(fmin2((t - t_remove_o) / t_trans_scale_remove_o, max_exp)) + 1.0);
  const double pp_h2 = p * (hydrogen_num_frac / 2.0) / (hydrogen_num_frac / 2.0 + helium_num_frac);
  const double pp_he = p * helium_num_frac / (hydrogen_num_frac / 2.0 + helium_num_frac);
  const double tot_mass_dens = 1.0e-3 * (molar_weight(ip_h2) * pp_h2 + molar_weight(ip_he) * pp_he) / (r_gas * t);

  if (iump == ip_h2) {
    mmr = 1.0;
  } else if (iump == ip_he) {
    mmr = pp_he / pp_h2;
  } else if (iump == ip_co || iump == ip_ch4 || iump == ip_h2o) {
    const double eq_coef = calc_k1(t);
    const double oxygen_atoms_once_depleted = num_atoms_o - x_si * num_atoms_si * oxygen_frac_remove;
    const double co_work = num_atoms_c + oxygen_atoms_once_depleted + fipow(pp_h2 * atm_per_pa, 2) / (2.0 * eq_coef);
    mmr = co_work - std::sqrt(fipow(co_work, 2) - 4.0 * num_atoms_c * oxygen_atoms_once_depleted);
    if (iump == ip_ch4) mmr = 2.0 * num_atoms_c - mmr;
    if (iump == ip_h2o) mmr = 2.0 * oxygen_atoms_once_depleted - mmr;
  } else if (iump == ip_nh3) {
    const double eq_coef = calc_k2(t);
    const double nh3_work = fipow(pp_h2 * atm_per_pa, 2) / (8.0 * eq_coef);
    if (num_atoms_n / nh3_work < 1.0e-10)
      mmr = 2.0 * num_atoms_n;
    else
      mmr = 2.0 * (std::sqrt(nh3_work * (2.0 * num_atoms_n + nh3_work)) - nh3_work);
  } else if (iump == ip_tio) {
    mmr = condensing(num_atoms_ti, t, log_p_bar, log_p_trans_tio_vo, poly_highp_tio_vo, poly_lowp_tio_vo, t_trans_scale_tio);
  } else if (iump == ip_vo) {
    mmr = condensing(num_atoms_v, t, log_p_bar, log_p_trans_tio_vo, poly_highp_tio_vo, poly_lowp_tio_vo, t_trans_scale_vo);
  } else if (iump == ip_na) {
    mmr = condensing(num_atoms_na, t, log_p_bar, log_p_trans_na, poly_highp_na, poly_lowp_na, t_trans_scale_na);
  } else if (iump == ip_k) {
    mmr = condensing(num_atoms_k, t, log_p_bar, log_p_trans_k, poly_highp_k, poly_lowp_k, t_trans_scale_k);
  } else if (iump == ip_li) {
    mmr = condensing(num_atoms_li, t, log_p_bar, log_p_trans_li, poly_highp_li, poly_lowp_li, t_trans_scale_li);
  } else if (iump == ip_rb) {
    mmr = condensing(num_atoms_rb, t, log_p_bar, log_p_trans_rb, poly_highp_rb, poly_lowp_rb, t_trans_scale_rb);
  } else if (iump == ip_cs) {
    mmr = condensing(num_atoms_cs, t, log_p_bar, log_p_trans_cs, poly_highp_cs, poly_lowp_cs, t_trans_scale_cs);
  } else {
    throw std::runtime_error("Gas " + std::to_string(iump) + " is not part of the BS1999 scheme");
  }
  // Convert to actual pressure (not relative to the H2 partial pressure), and to mass density, then to a mass fraction
  mmr = mmr * pp_h2 * molar_weight(iump) * 1.0e-3 / (r_gas * t);
  return fmax2(0.0, mmr / tot_mass_dens);
}

}  // namespace

void flexchem_bs1999_code(int32_t nlayers, const double* pressure_in_wth, const double* temperature_in_wth, double* h2o,
                          double* co, double* ch4, double* nh3, double* h2, double* he, double* tio, double* vo, double* na,
                          double* k, double* li, double* rb, double* cs, int32_t, int32_t, const int32_t* map_wth) {
  for (int k_layer = 0; k_layer <= nlayers; ++k_layer) {
    const int j = map_wth[0] + k_layer - 1;
    const double p = pressure_in_wth[j];
    const double t = fmax2(temperature_in_wth[j], 300.0);
    h2[j] = calc_mmr_bs1999(p, t, ip_h2);
    he[j] = calc_mmr_bs1999(p, t, ip_he);
    co[j] = calc_mmr_bs1999(p, t, ip_co);
    ch4[j] = calc_mmr_bs1999(p, t, ip_ch4);
    h2o[j] = calc_mmr_bs1999(p, t, ip_h2o);
    nh3[j] = calc_mmr_bs1999(p, t, ip_nh3);
    cs[j] = calc_mmr_bs1999(p, t, ip_cs);
    k[j] = calc_mmr_bs1999(p, t, ip_k);
    li[j] = calc_mmr_bs1999(p, t, ip_li);
    na[j] = calc_mmr_bs1999(p, t, ip_na);
    rb[j] = calc_mmr_bs1999(p, t, ip_rb);
    tio[j] = calc_mmr_bs1999(p, t, ip_tio);
    vo[j] = calc_mmr_bs1999(p, t, ip_vo);
  }
}

}  // namespace lfric::physics
