// Port of casim/passive_fields.f90 (module passive_fields).
#include "physics/casim/passive_fields.hpp"

#include <stdexcept>

#include "physics/casim/mphys_parameters.hpp"
#include "physics/casim/mphys_switches.hpp"
#include "physics/casim/qsat_casim_func.hpp"

namespace lfric::physics::casim {

// initialise_passive_fields (passive_fields.f90)
void initialise_passive_fields(int kl_arg, int ku_arg) {
  using namespace passive_fields;
  const int nxy_inner = mphys_parameters::nxy_inner;
  kl = kl_arg;
  ku = ku_arg;
  nz = ku - kl + 1;
  rho = A2<double>(1, nz, 1, nxy_inner);
  pressure = A2<double>(1, nz, 1, nxy_inner);
  exner = A2<double>(1, nz, 1, nxy_inner);
  rexner = A2<double>(1, nz, 1, nxy_inner);
  dz = A2<double>(1, nz, 1, nxy_inner);
  w = A2<double>(1, nz, 1, nxy_inner);
  tke = A1<double>(1, nz);  // tke(:) is not used in other subroutines
  rdz_on_rho = A2<double>(1, nz, 1, nxy_inner);
  qws = A2<double>(1, nz, 1, nxy_inner);
  qws0 = A2<double>(1, nz, 1, nxy_inner);
  tdegk = A2<double>(1, nz, 1, nxy_inner);
  tdegc = A2<double>(1, nz, 1, nxy_inner);
  min_dz = A1<double>(1, nxy_inner);
}

// set_passive_fields (passive_fields.f90)
void set_passive_fields(int nxy_inner_loop, int ixy_outer, int is_in, int js_in, int je_in, double dt_in,
                        V3<double> rho_in, V3<double> p_in, V3<double> exner_in, V3<double> dz_in,
                        V3<double> w_in, V3<double> tke_in, V3<double> qfields) {
  using namespace passive_fields;
  using mphys_switches::i_th;
  (void)tke_in;
  const int nxy_inner = mphys_parameters::nxy_inner;

  dt = dt_in;

  for (int ixy_inner = 1; ixy_inner <= nxy_inner_loop; ++ixy_inner) {
    const int ixy = (ixy_outer - 1) * nxy_inner + ixy_inner;
    // modulo(ixy-1, je-js+1): both arguments positive here
    const int jy = (((ixy - 1) % (je_in - js_in + 1)) + (je_in - js_in + 1)) % (je_in - js_in + 1) + js_in;
    const int ix = (ixy - 1) / (je_in - js_in + 1) + is_in;
    for (int k = 1; k <= nz; ++k) {
      rho(k, ixy_inner) = rho_in(k, ix, jy);
      pressure(k, ixy_inner) = p_in(k, ix, jy);
      exner(k, ixy_inner) = exner_in(k, ix, jy);
      rexner(k, ixy_inner) = 1.0 / exner(k, ixy_inner);
      w(k, ixy_inner) = w_in(k, ix, jy);
      // tke(k)=tke_in(kl:ku) is commented out
      dz(k, ixy_inner) = dz_in(k, ix, jy);
      rdz_on_rho(k, ixy_inner) = 1.0 / (dz_in(k, ix, jy) * rho_in(k, ix, jy));

      tdegk(k, ixy_inner) = qfields(k, i_th, ixy_inner) * exner(k, ixy_inner);
      tdegc(k, ixy_inner) = tdegk(k, ixy_inner) - 273.15;
      qws(k, ixy_inner) = qsaturation(tdegk(k, ixy_inner), pressure(k, ixy_inner) / 100.0);
      qws0(k, ixy_inner) = qsaturation(273.15, pressure(k, ixy_inner) / 100.0);
    }  // k
    qws(nz, ixy_inner) = 1.0e-8;
    // min_dz = minval(dz(:,ixy_inner))
    {
      double mn = dz(1, ixy_inner);
      for (int k = 2; k <= nz; ++k) {
        if (dz(k, ixy_inner) < mn) mn = dz(k, ixy_inner);
      }
      min_dz(ixy_inner) = mn;
    }
    bool any_zero = false;
    for (int k = 1; k <= nz; ++k) {
      if (qws(k, ixy_inner) == 0.0) any_zero = true;
    }
    if (any_zero) {
      throw std::runtime_error("passive_fields:set_passive_fields: Error in saturation calculation - qws is zero");
    }
  }  // ixy_inner
}

}  // namespace lfric::physics::casim
