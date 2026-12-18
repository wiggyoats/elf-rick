// asad_trimol (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/asad_trimol.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/gen/vectlib_mod.hpp"

namespace lfric::physics::uk {

// asad_trimol (asad_trimol.f90 lines 64-257)
void asad_trimol(int n_points) {
  using asad_mod::rk;
  using asad_mod::at;
  using asad_mod::ntrkx;
  using asad_mod::spt;
  using asad_mod::t300;
  using asad_mod::t;
  using asad_mod::peps;
  using asad_mod::tnd;
  using asad_mod::f;
  using asad_mod::specf;
  using asad_mod::jpcspf;
  using asad_mod::jptk;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_TRIMOL";
  [[maybe_unused]] static int ih2o = uninit_value<int>();
  [[maybe_unused]] int iho2 = uninit_value<int>();
  [[maybe_unused]] int in2o5 = uninit_value<int>();
  [[maybe_unused]] int ino2no3 = uninit_value<int>();
  [[maybe_unused]] int idmsoho2_a = uninit_value<int>();
  [[maybe_unused]] int idmsoho2_b = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int jl = uninit_value<int>();
  [[maybe_unused]] int jtr = uninit_value<int>();
  [[maybe_unused]] int jr = uninit_value<int>();
  [[maybe_unused]] double zo = uninit_value<double>();
  [[maybe_unused]] double zi = uninit_value<double>();
  [[maybe_unused]] double zfc = uninit_value<double>();
  [[maybe_unused]] double zr = uninit_value<double>();
  [[maybe_unused]] static A1<double> nf;
  [[maybe_unused]] double nf2 = uninit_value<double>();
  static lg first = true;
  static lg first_pass = true;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  [[maybe_unused]] A1<double> tmp(1, n_points);
  [[maybe_unused]] A1<double> tmp_out(1, n_points);
  [[maybe_unused]] A1<double> inv_t_power4(1, n_points);
  [[maybe_unused]] A1<double> inv_t_power7(1, n_points);
  [[maybe_unused]] A1<double> inv_t_power4_out(1, n_points);
  [[maybe_unused]] A1<double> inv_t_power7_out(1, n_points);
  [[maybe_unused]] A1<double> t_power3(1, n_points);
  [[maybe_unused]] A1<double> t_power6(1, n_points);
  [[maybe_unused]] A1<double> inv_t(1, n_points);
  iho2 = 0;
  in2o5 = 0;
  ino2no3 = 0;
  idmsoho2_a = 0;
  idmsoho2_b = 0;
  nf2 = 0.0;
  zfc = 0.0;
  zr = 0.0;
  zi = 0.0;
  zo = 0.0;
  oneover_v(n_points, ptr(t), ptr(inv_t));
  if (first_pass) {
    if (first) {
      nf = A1<double>(1, jptk);
      for (int _i1 = nf.lb(1); _i1 <= nf.ub(1); ++_i1)
        nf(_i1) = 1.0;
      for (int _i2 = nf.lb(1); _i2 <= nf.ub(1); ++_i2)
        if (((at((_i2 - (nf.lb(1)) + (at.lb(1))), 1) > 1e-3))) nf(_i2) = (0.75 - (1.27 * std::log10(at((_i2 - (nf.lb(1)) + (at.lb(1))), 1))));
      ih2o = 0;
      { const int _e3 = jpcspf;
      for (jtr = 1; jtr <= _e3; ++jtr) {
        if ((fstreq(std::string(specf(jtr)), std::string("H2O       ")))) ih2o = jtr;
      } }
      first = false;
    }
    first_pass = false;
  }
  { const int _e4 = jptk;
  for (j = 1; j <= _e4; ++j) {
    jr = ntrkx(j);
    if (((fstreq(std::string(spt(j, 1)), std::string("HO2    "))) && (fstreq(std::string(spt(j, 2)), std::string("HO2    "))))) iho2 = jr;
    in2o5 = 0;
    if ((fstreq(std::string(spt(j, 1)), std::string("N2O5      ")))) in2o5 = jr;
    ino2no3 = 0;
    if (((((fstreq(std::string(spt(j, 1)), std::string("NO2       "))) && (fstreq(std::string(spt(j, 2)), std::string("NO3       "))))) || (((fstreq(std::string(spt(j, 2)), std::string("NO2       "))) && (fstreq(std::string(spt(j, 1)), std::string("NO3       "))))))) ino2no3 = jr;
    idmsoho2_a = 0;
    if (((((fstreq(std::string(spt(j, 1)), std::string("DMS       "))) && (fstreq(std::string(spt(j, 2)), std::string("OH        ")))) && (fstreq(std::string(spt(j, 3)), std::string("DMSO      ")))) && (fstreq(std::string(spt(j, 4)), std::string("HO2       "))))) idmsoho2_a = jr;
    idmsoho2_b = 0;
    if (((((fstreq(std::string(spt(j, 1)), std::string("DMS       "))) && (fstreq(std::string(spt(j, 2)), std::string("OH        ")))) && (fstreq(std::string(spt(j, 3)), std::string("SO2       ")))) && (fstreq(std::string(spt(j, 4)), std::string("MeOO      "))))) idmsoho2_b = jr;
    powr_v(n_points, ptr(t300), at(j, 3), ptr(t_power3));
    powr_v(n_points, ptr(t300), at(j, 6), ptr(t_power6));
    for (int _i5 = 1; _i5 <= n_points; ++_i5)
      inv_t_power4(_i5) = (-(at(j, 4) * inv_t(_i5)));
    for (int _i6 = 1; _i6 <= n_points; ++_i6)
      inv_t_power7(_i6) = (-(at(j, 7) * inv_t(_i6)));
    exp_v(n_points, ptr(inv_t_power4), ptr(inv_t_power4_out));
    exp_v(n_points, ptr(inv_t_power7), ptr(inv_t_power7_out));
    { const int _e7 = n_points;
    for (jl = 1; jl <= _e7; ++jl) {
      zo = (((at(j, 2) * t_power3(jl)) * inv_t_power4_out(jl)) * tnd(jl));
      zi = ((at(j, 5) * t_power6(jl)) * inv_t_power7_out(jl));
      if ((zo < peps)) {
        rk(jl, jr) = zi;
      } else if ((zi < peps)) {
        rk(jl, jr) = zo;
      } else {
        if (((idmsoho2_a != 0) || (idmsoho2_b != 0))) {
          zo = (zo * 0.2095);
          zi = ((zi * 0.2095) * tnd(jl));
          rk(jl, jr) = (zo / ((1 + zi)));
        } else {
          nf2 = nf(j);
          if ((at(j, 1) <= 1.0)) {
            zfc = at(j, 1);
          } else if (((in2o5 != 0) || (ino2no3 != 0))) {
            zfc = ((2.5 * std::exp((-(1950.0 / t(jl))))) + (0.9 * std::exp((-(t(jl) / at(j, 1))))));
          } else {
            zfc = std::exp((-(t(jl) / at(j, 1))));
            nf2 = (0.75 - (1.27 * std::log10(zfc)));
          }
          zr = (zo / zi);
          rk(jl, jr) = (((zo / ((1.0 + zr)))) * frpow(zfc, ((1.0 / ((1.0 + fipow(((std::log10(zr) / nf2)), 2)))))));
        }
      }
    } }
  } }
  if (((ih2o != 0) && (iho2 != 0))) {
    for (int _i8 = 1; _i8 <= n_points; ++_i8)
      tmp(_i8) = (2200.0 * inv_t(_i8));
    exp_v(n_points, ptr(tmp), ptr(tmp_out));
    { const int _e9 = n_points;
    for (jl = 1; jl <= _e9; ++jl) {
      rk(jl, iho2) = (rk(jl, iho2) * ((1.0 + ((1.4e-21 * f(jl, ih2o)) * tmp_out(jl)))));
    } }
  } else if (((ih2o == 0) && (iho2 != 0))) {
    throw std::runtime_error("asad_trimol: lines 247-252 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics::uk
