// asad_prls (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/asad_prls.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"

namespace lfric::physics::uk {

// asad_prls (asad_prls.f90 lines 127-314)
void asad_prls(int kl, int knspec, int* kspec_p, lg ldepem) {
  using asad_mod::prod;
  using asad_mod::slos;
  using asad_mod::y;
  using asad_mod::rk;
  using asad_mod::prk;
  using asad_mod::dpd;
  using asad_mod::dpw;
  using asad_mod::pd;
  using asad_mod::nuni;
  using asad_mod::nspi;
  using asad_mod::ngrp;
  using asad_mod::nprdx1;
  using asad_mod::nprdx2;
  using asad_mod::nprdx3;
  using asad_mod::ntabfp;
  using asad_mod::frpx;
  using asad_mod::nldepx;
  using asad_mod::nnfrp;
  using asad_mod::jpspec;
  using asad_mod::jpnr;
  V1<int> kspec{kspec_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_PRLS";
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int j1 = uninit_value<int>();
  [[maybe_unused]] int j2 = uninit_value<int>();
  [[maybe_unused]] int j3 = uninit_value<int>();
  [[maybe_unused]] int jl = uninit_value<int>();
  [[maybe_unused]] int jr = uninit_value<int>();
  [[maybe_unused]] int js = uninit_value<int>();
  [[maybe_unused]] int jskip = uninit_value<int>();
  [[maybe_unused]] int i1 = uninit_value<int>();
  [[maybe_unused]] int i2 = uninit_value<int>();
  [[maybe_unused]] int i3 = uninit_value<int>();
  [[maybe_unused]] int ir1 = uninit_value<int>();
  [[maybe_unused]] int ir2 = uninit_value<int>();
  [[maybe_unused]] int ip1 = uninit_value<int>();
  [[maybe_unused]] int ip2 = uninit_value<int>();
  [[maybe_unused]] int ip3 = uninit_value<int>();
  [[maybe_unused]] int iunip1 = uninit_value<int>();
  [[maybe_unused]] int iss = uninit_value<int>();
  [[maybe_unused]] int ir = uninit_value<int>();
  [[maybe_unused]] int ix = uninit_value<int>();
  [[maybe_unused]] int istart = uninit_value<int>();
  [[maybe_unused]] int iend = uninit_value<int>();
  [[maybe_unused]] double fr = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = jpspec;
  for (js = 1; js <= _e1; ++js) {
    { const int _e2 = kl;
    for (jl = 1; jl <= _e2; ++jl) {
      prod(jl, js) = 0.0;
      slos(jl, js) = 0.0;
    } }
  } }
  { const int _e3 = nuni;
  for (jr = 1; jr <= _e3; ++jr) {
    ir1 = nspi(jr, 1);
    { const int _e4 = kl;
    for (jl = 1; jl <= _e4; ++jl) {
      prk(jl, jr) = (rk(jl, jr) * y(jl, ir1));
    } }
  } }
  iunip1 = (nuni + 1);
  { const int _e5 = jpnr;
  for (jr = iunip1; jr <= _e5; ++jr) {
    ir1 = nspi(jr, 1);
    ir2 = nspi(jr, 2);
    { const int _e6 = kl;
    for (jl = 1; jl <= _e6; ++jl) {
      prk(jl, jr) = ((rk(jl, jr) * y(jl, ir1)) * y(jl, ir2));
    } }
  } }
  { const int _e7 = jpspec; const int _s8 = jpspec;
  for (jskip = 0; _s8 > 0 ? jskip <= _e7 : jskip >= _e7; jskip += _s8) {
    { const int _e9 = knspec;
    for (j = 1; j <= _e9; ++j) {
      js = (kspec(j) + jskip);
      ip3 = ngrp(js, 3);
      ip2 = ngrp(js, 2);
      ip1 = ngrp(js, 1);
      { const int _e10 = ip3;
      for (j3 = 1; j3 <= _e10; ++j3) {
        i1 = nprdx3(1, j3, js);
        i2 = nprdx3(2, j3, js);
        i3 = nprdx3(3, j3, js);
        { const int _e11 = kl;
        for (jl = 1; jl <= _e11; ++jl) {
          pd(jl, js) = (((pd(jl, js) + prk(jl, i1)) + prk(jl, i2)) + prk(jl, i3));
        } }
      } }
      { const int _e12 = ip2;
      for (j2 = 1; j2 <= _e12; ++j2) {
        i1 = nprdx2(1, js);
        i2 = nprdx2(2, js);
        { const int _e13 = kl;
        for (jl = 1; jl <= _e13; ++jl) {
          pd(jl, js) = ((pd(jl, js) + prk(jl, i1)) + prk(jl, i2));
        } }
      } }
      { const int _e14 = ip1;
      for (j1 = 1; j1 <= _e14; ++j1) {
        i1 = nprdx1(js);
        { const int _e15 = kl;
        for (jl = 1; jl <= _e15; ++jl) {
          pd(jl, js) = (pd(jl, js) + prk(jl, i1));
        } }
      } }
    } }
  } }
  { const int _e16 = nnfrp;
  for (jr = 1; jr <= _e16; ++jr) {
    iss = ntabfp(jr, 1);
    ir = ntabfp(jr, 2);
    ix = ntabfp(jr, 3);
    fr = frpx(ix);
    { const int _e17 = kl;
    for (jl = 1; jl <= _e17; ++jl) {
      pd(jl, iss) = (pd(jl, iss) + (fr * prk(jl, ir)));
    } }
  } }
  if (ldepem) {
    istart = nldepx(1);
    iend = nldepx(2);
    { const int _e18 = iend;
    for (j = istart; j <= _e18; ++j) {
      js = nldepx(j);
      { const int _e19 = kl;
      for (jl = 1; jl <= _e19; ++jl) {
        slos(jl, js) = (slos(jl, js) + (((dpd(jl, js) + dpw(jl, js))) * y(jl, js)));
      } }
    } }
    istart = nldepx(3);
    iend = nldepx(4);
    { const int _e20 = iend;
    for (j = istart; j <= _e20; ++j) {
      js = nldepx(j);
      { const int _e21 = kl;
      for (jl = 1; jl <= _e21; ++jl) {
        slos(jl, js) = (slos(jl, js) + (dpd(jl, js) * y(jl, js)));
      } }
    } }
    istart = nldepx(5);
    iend = nldepx(6);
    { const int _e22 = iend;
    for (j = istart; j <= _e22; ++j) {
      js = nldepx(j);
      { const int _e23 = kl;
      for (jl = 1; jl <= _e23; ++jl) {
        slos(jl, js) = (slos(jl, js) + (dpw(jl, js) * y(jl, js)));
      } }
    } }
  }
  return;
}

}  // namespace lfric::physics::uk
