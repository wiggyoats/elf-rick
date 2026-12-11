// asad_ftoy (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/asad_ftoy.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/gen/asad_fyinit.hpp"
#include "physics/ukca/gen/asad_fyself.hpp"

namespace lfric::physics::uk {

// asad_ftoy (asad_ftoy.f90 lines 147-559)
void asad_ftoy(lg ofirst, int& iter, int num_iter, int n_points, int ix, int jy, int nlev) {
  using asad_mod::cdt;
  using asad_mod::nstst;
  using asad_mod::jpfm;
  using asad_mod::jpif;
  using asad_mod::jpna;
  using asad_mod::ilstmin;
  using asad_mod::ilft;
  using asad_mod::nlstst;
  using asad_mod::ctype;
  using asad_mod::jpspec;
  using ukca_config_specification_mod::ukca_config;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_FTOY";
  [[maybe_unused]] A1<double> fro2(1, n_points);
  [[maybe_unused]] A1<double> fro2_old(1, n_points);
  [[maybe_unused]] double damp_ro2 = uninit_value<double>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int jit = uninit_value<int>();
  [[maybe_unused]] int jl = uninit_value<int>();
  [[maybe_unused]] int js = uninit_value<int>();
  [[maybe_unused]] int ifam = uninit_value<int>();
  [[maybe_unused]] int imaj = uninit_value<int>();
  [[maybe_unused]] int istart = uninit_value<int>();
  [[maybe_unused]] int iend = uninit_value<int>();
  [[maybe_unused]] int iodd = uninit_value<int>();
  [[maybe_unused]] int itr = uninit_value<int>();
  [[maybe_unused]] int icode = uninit_value<int>();
  [[maybe_unused]] int iro2 = uninit_value<int>();
  [[maybe_unused]] static int istmin = uninit_value<int>();
  [[maybe_unused]] static int ift = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] int errcode = uninit_value<int>();
  [[maybe_unused]] A1<int> errcodes(1, nstst);
  [[maybe_unused]] double zthresh = uninit_value<double>();
  [[maybe_unused]] double sl = uninit_value<double>();
  [[maybe_unused]] A2<double> zy(1, n_points, 1, jpspec);
  [[maybe_unused]] A1<double> zb(1, n_points);
  [[maybe_unused]] A1<double> zc(1, n_points);
  [[maybe_unused]] A1<double> zd(1, n_points);
  [[maybe_unused]] lg gconv = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  static lg gonce = true;
  static lg first_pass = true;
  static lg gdepem = false;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  ifam = 0;
  imaj = 0;
  sl = 0.0;
  zthresh = (2.0 / cdt);
  for (int _i2 = 1; _i2 <= jpspec; ++_i2)
    for (int _i1 = 1; _i1 <= n_points; ++_i1)
      zy(_i1, _i2) = 0.0;
  for (int _i3 = 1; _i3 <= n_points; ++_i3)
    zb(_i3) = 0.0;
  for (int _i4 = 1; _i4 <= n_points; ++_i4)
    zc(_i4) = 0.0;
  for (int _i5 = 1; _i5 <= n_points; ++_i5)
    zd(_i5) = 0.0;
  for (int _i6 = 1; _i6 <= nstst; ++_i6)
    errcodes(_i6) = 0;
  if (first_pass) {
    if (gonce) {
      gonce = false;
      istmin = 0;
      ift = 0;
      { const int _e7 = jpspec;
      for (j = 1; j <= _e7; ++j) {
        ilstmin(j) = 0;
        ilft(j) = 0;
      } }
      { const int _e8 = nstst;
      for (j = 1; j <= _e8; ++j) {
        js = nlstst(j);
        if ((fstreq(std::string(ctype(js)), std::string(jpfm)))) {
          throw std::runtime_error("asad_ftoy: lines 266-271 not ported (not run in the BOMEX reference)");
        } else if ((fstreq(std::string(ctype(js)), std::string(jpif)))) {
          istmin = (istmin + 1);
          ilstmin(istmin) = js;
          ift = (ift + 1);
          ilft(ift) = js;
        } else if ((fstreq(std::string(ctype(js)), std::string(jpna)))) {
          istmin = (istmin + 1);
          ilstmin(istmin) = js;
        } else {
          errcodes(j) = js;
        }
      } }
    }
    first_pass = false;
  }
  if ([&]() { for (int _i9 = 1; _i9 <= nstst; ++_i9) if ((errcodes(_i9) != 0)) return true; return false; }()) {
    throw std::runtime_error("asad_ftoy: lines 292-296 not ported (not run in the BOMEX reference)");
  }
  asad_fyinit(ofirst, n_points, ix, jy, nlev);
  if (ukca_config.l_ukca_ro2_perm) {
    throw std::runtime_error("asad_ftoy: lines 308-336 not ported (not run in the BOMEX reference)");
  }
  if ((nstst == 0)) {
    return;
  }
  if ((ofirst && (iter < 5))) {
    throw std::runtime_error("asad_ftoy: lines 350-353 not ported (not run in the BOMEX reference)");
  }
  if (ofirst) asad_fyself(n_points);
  if ((iter == 0)) {
    throw std::runtime_error("asad_ftoy: lines 365-367 not ported (not run in the BOMEX reference)");
  }
  { const int _e10 = iter;
  for (jit = 1; jit <= _e10; ++jit) {
    throw std::runtime_error("asad_ftoy: lines 380-551 not ported (not run in the BOMEX reference)");
  } }
  return;
}

}  // namespace lfric::physics::uk
