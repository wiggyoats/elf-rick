// The k-term loop of solve_band_k_eqv_scl for the device: gas optical depths, equivalent extinction of the minor gases,
// two-stream coefficients, the McICA sub-columns, the solver and the flux sums, for every column of a batch at once.
//
// Each kernel is a functor over a flat index with the column running fastest (all arrays are [column + nc * (...)], so
// neighbouring threads read neighbouring memory):
//
//   MinorLayer      column x layer x minor k-term   the exponentials of the minor gases
//   MinorColumn     column x minor gas              their fluxes, and the k- and flux-weighted sums over the k-terms
//   GreyLayer       column x layer                  k_eqv and k_grey, added to the grey extinction (and adjust_solar_ke)
//   ClearLayer      column x layer x k-term         two-stream coefficients without cloud
//   ClearSolve      column x k-term                 clear-sky fluxes
//   CloudLayer      column x layer x sub-column     two-stream coefficients of the McICA sub-columns
//   CloudSolve      column x sub-column             their fluxes
//   Combine         column x level x k-term         the sum over the sub-columns, weighted with the cloudy fraction
//   SumFields       column x (level of a sum)       the running totals of augment_radiance / augment_tiled_radiance
//
// The arithmetic is that of the host routines named at each step, operation by operation and in the same order; only the
// loops are rearranged, and every sum runs over its terms in the host's order. Supported: what rad_device.cpp accepts
// (two-stream, k_eqv_scl gas overlap, McICA or no cloud, plane-parallel geometry). The kernels also run on the host.
#pragma once

#include <Kokkos_Core.hpp>

#include <limits>

#include "socrates/modules/rad_pcf.hpp"
#include "socrates/modules/diffusivity_factor.hpp"
#include "support/device_libm.hpp"
#include "support/fortran.hpp"

namespace lfric::physics::rad_dev {

inline constexpr double eps_r = std::numeric_limits<double>::epsilon();
inline constexpr double tiny_r = std::numeric_limits<double>::min();
inline constexpr double huge_r = std::numeric_limits<double>::max();
inline constexpr double sq_eps_r = 0x1p-26;  // sqrt(epsilon) = sqrt(2**-52), exact
inline constexpr double tol_quad = 0x1p-13;  // sqrt(sq_eps_r), exact

// a(c, i, k) = p[c + nc * (i + n2 * k)], all from 0
template <class T>
struct Arr {
  T* p = nullptr;
  long nc = 0, n2 = 0;
  KOKKOS_INLINE_FUNCTION T& operator()(const int c, const int i = 0, const int k = 0) const { return p[c + nc * (i + n2 * k)]; }
};
using D = Arr<double>;

// Everything the kernels read and write for one band of one batch (passed by value).
struct Band {
  // sizes
  int nc = 0, nl = 0;       // columns, layers
  int n_term = 0;           // k-terms of the major gas
  int n_sub = 0;            // McICA sub-columns over all the k-terms (0: no cloudy column)
  int n_minor = 0;          // other gases
  int n_minor_term = 0;     // their k-terms in all
  int n_type = 0;           // cloud types
  // options
  bool solar = false;
  bool rescale = false;     // l_rescale
  bool quad = false;        // l_ir_source_quad
  bool orog = false, orog_fix = false;
  bool pifm80 = false;      // i_2stream: ip_pifm80, else ip_elsasser
  double temp_max = 0.0;    // log(1 / epsilon)

  // integer tables
  const int* term_scatter = nullptr;      // [term] i_scatter_method
  const int* term_first_sub = nullptr;    // [term + 1] first sub-column of the term
  const int* sub_term = nullptr;          // [sub] its k-term
  const int* sub_index = nullptr;         // [sub] sub-column of c_sub (from 0)
  const int* minor_first = nullptr;       // [minor + 1] first k-term of the gas
  const int* minor_grey = nullptr;        // [minor] a single term added to k_grey
  const int* type_comp = nullptr;         // [type] the cloud component that sets its properties
  const int* cloud_top = nullptr;         // [column] first layer that may hold cloud (from 0)
  const int* cloudy = nullptr;            // [column] McICA column (else no cloud in its segment)
  // real tables
  const double* term_sub_inv = nullptr;   // [term] 1 / number of sub-columns
  const double* minor_weight = nullptr;   // [minor k-term]

  // inputs that do not depend on the band
  D mass, sec_0, orog_corr, c_sub, frac_cloud, frac_cloudy;  // c_sub(c, i, sub + n_subcol * type)
  int n_subcol = 0;
  // inputs of the band
  D k_major, k_minor;                     // (c, i, term)
  D k_grey_tot;                           // (c, i): in: grey extinction; GreyLayer adds the minor gases
  D k_ext_scat, asym, forward;            // (c, i) without cloud
  D asym_no_cloud, forward_no_cloud;      // (c, i) before division (mcica_sample)
  D ext_cmp, scat_cmp, asym_cmp, forward_cmp;  // (c, i, component)
  D diff_planck, diff_planck_2;           // (c, i)
  D inc_down, d_planck_surf, alb_diff, alb_dir;  // (c)

  // work
  D m_trans, m_source;                    // (c, i, minor k-term); shortwave: only m_trans
  D m_sum;                                // (c, i, 5 * minor + ...): see MinorColumn
  D m_add;                                // (c, i, minor): the gas's contribution to k_eqv
  D m_flux;                               // (c, 0..nl, minor): flux_gas (shortwave)
  D adjust;                               // (c, i): adjust_solar_ke (shortwave)
  D trans, reflect, s1, s2, trans_0;      // (c, i, term): without cloud. Longwave: s1 = s_up, s2 = s_down; shortwave:
                                          // s1, s2 = source_coeff(ip_scf_solar_up), (ip_scf_solar_down)
  D c_trans, c_reflect, c_s1, c_s2, c_trans_0;  // (c, i, sub)
  D w_beta, w_gamma, w_h, w_s_up, w_s_down;     // (c, i, term or sub): the solver's (the last two shortwave only)
  D sub_total, sub_direct;                // (c, level, sub)

  // outputs (c, level, term)
  D total, direct, total_clear, direct_clear;
};

KOKKOS_INLINE_FUNCTION bool scatters(const int method) { return method == rad_pcf::ip_scatter_full || method == rad_pcf::ip_scatter_approx; }

// ---------------------------------------------------------------------------------------------------------------------
// Minor gases (the first part of solve_band_k_eqv_scl)

struct MinorLayer {
  Band b;
  KOKKOS_INLINE_FUNCTION void operator()(const long n) const {
    const int c = int(n % b.nc), i = int((n / b.nc) % b.nl), t = int(n / (long(b.nc) * b.nl));
    if (b.solar) {
      b.m_trans(c, i, t) = dlibm::exp(-((b.k_minor(c, i, t) * b.mass(c, i)) * b.sec_0(c)));
      return;
    }
    // monochromatic_gas_flux
    constexpr double dif = diffusivity_factor::diffusivity_factor_minor;
    const double tau_gas = b.k_minor(c, i, t) * b.mass(c, i);
    const double trans = dlibm::exp(-(dif * tau_gas));
    b.m_trans(c, i, t) = trans;
    b.m_source(c, i, t) = (((1.0 - trans) + sq_eps_r) * b.diff_planck(c, i)) / ((dif * tau_gas) + sq_eps_r);  // source_up
  }
};

struct MinorColumn {
  Band b;
  static constexpr int n_work = 5;  // longwave: k-flux and flux sums of flux_term(2 i) and (2 i + 1), k_min; shortwave: k-flux, k_min
  KOKKOS_INLINE_FUNCTION void operator()(const long n) const {
    const int c = int(n % b.nc), j = int(n / b.nc);
    if (b.minor_grey[j]) return;  // GreyLayer takes its k directly
    if (b.solar) shortwave(c, j);
    else longwave(c, j);
  }
  KOKKOS_INLINE_FUNCTION void longwave(const int c, const int j) const {
    const int w = n_work * j;
    for (int i = 0; i < b.nl; ++i) {
      for (int q = 0; q < 4; ++q) b.m_sum(c, i, w + q) = 0.0;
      b.m_sum(c, i, w + 4) = huge_r;
    }
    const double albedo = b.alb_diff(c);
    for (int t = b.minor_first[j]; t < b.minor_first[j + 1]; ++t) {
      const double weight = b.minor_weight[t];
      // flux_term(2 i + 2) from flux_term(2 i), downwards
      double flux = b.inc_down(c);
      for (int i = 0; i < b.nl; ++i) {
        const double k = b.k_minor(c, i, t);
        b.m_sum(c, i, w + 4) = fmin2(b.m_sum(c, i, w + 4), k);
        b.m_sum(c, i, w + 0) = b.m_sum(c, i, w + 0) + ((k * weight) * Kokkos::fabs(flux));
        b.m_sum(c, i, w + 1) = b.m_sum(c, i, w + 1) + (weight * Kokkos::fabs(flux));
        flux = (b.m_trans(c, i, t) * flux) + (-b.m_source(c, i, t));
      }
      // flux_term(2 i - 1) from flux_term(2 i + 1), upwards
      flux = b.d_planck_surf(c) + (albedo * flux);
      for (int i = b.nl - 1; i >= 0; --i) {
        const double k = b.k_minor(c, i, t);
        b.m_sum(c, i, w + 2) = b.m_sum(c, i, w + 2) + ((k * weight) * Kokkos::fabs(flux));
        b.m_sum(c, i, w + 3) = b.m_sum(c, i, w + 3) + (weight * Kokkos::fabs(flux));
        flux = (b.m_trans(c, i, t) * flux) + b.m_source(c, i, t);
      }
    }
    for (int i = 0; i < b.nl; ++i) {
      const double layer_inc_k_flux = b.m_sum(c, i, w + 0) + b.m_sum(c, i, w + 2);
      const double layer_inc_flux = b.m_sum(c, i, w + 1) + b.m_sum(c, i, w + 3);
      b.m_add(c, i, j) = layer_inc_flux > 0.0 ? layer_inc_k_flux / layer_inc_flux : b.m_sum(c, i, w + 4);
    }
  }
  KOKKOS_INLINE_FUNCTION void shortwave(const int c, const int j) const {
    const int w = n_work * j;
    double sum_flux = 0.0;
    b.m_flux(c, 0, j) = 1.0;
    for (int i = 0; i < b.nl; ++i) {
      b.m_flux(c, i + 1, j) = 0.0;
      b.m_sum(c, i, w + 0) = 0.0;
      b.m_sum(c, i, w + 4) = huge_r;
    }
    for (int t = b.minor_first[j]; t < b.minor_first[j + 1]; ++t) {
      double term = b.minor_weight[t];  // flux_direct_term
      for (int i = 0; i < b.nl; ++i) {
        term = term * b.m_trans(c, i, t);
        b.m_flux(c, i + 1, j) = b.m_flux(c, i + 1, j) + term;
      }
      for (int i = 0; i < b.nl; ++i) {
        const double k = b.k_minor(c, i, t);
        b.m_sum(c, i, w + 0) = b.m_sum(c, i, w + 0) + (k * term);
        b.m_sum(c, i, w + 4) = fmin2(b.m_sum(c, i, w + 4), k);
      }
      sum_flux = sum_flux + term;
    }
    for (int i = 0; i < b.nl; ++i) b.m_add(c, i, j) = sum_flux > 0.0 ? b.m_sum(c, i, w + 0) / sum_flux : b.m_sum(c, i, w + 4);
  }
};

struct GreyLayer {
  Band b;
  KOKKOS_INLINE_FUNCTION void operator()(const long n) const {
    const int c = int(n % b.nc), i = int(n / b.nc);
    double k_eqv = 0.0, k_grey = 0.0, adjust = 1.0;
    for (int j = 0; j < b.n_minor; ++j) {
      if (b.minor_grey[j]) {
        k_grey = k_grey + b.k_minor(c, i, b.minor_first[j]);
        continue;
      }
      k_eqv = k_eqv + b.m_add(c, i, j);
      if (b.solar && b.m_flux(c, i, j) > 0.0) adjust = (adjust * b.m_flux(c, i + 1, j)) / b.m_flux(c, i, j);
    }
    b.k_grey_tot(c, i) = (b.k_grey_tot(c, i) + k_eqv) + k_grey;
    if (b.solar) b.adjust(c, i) = adjust * dlibm::exp(fmin2((k_eqv * b.mass(c, i)) * b.sec_0(c), b.temp_max));
  }
};

// ---------------------------------------------------------------------------------------------------------------------
// Layer coefficients

struct Coef {
  double trans, reflect, trans_0, sc1, sc2;  // sc1, sc2: source_coeff(l, i, 1), (l, i, 2)
};

// single_scattering, rescale_tau_omega, and two_coeff (two_coeff_basic, solar_coefficient_basic, trans_source_coeff) or
// two_coeff_fast_lw, for one layer.
KOKKOS_INLINE_FUNCTION Coef layer_coef(const Band& b, const int method, const double k_grey_tot, const double k_ext_scat, const double k_gas,
                                       const double mass, const double forward, const double asym, const double sec_0) {
  Coef r{0.0, 0.0, 0.0, 0.0, 0.0};
  if (!scatters(method)) {
    // (omega is zero: rescale_tau_omega multiplies tau by one)
    const double tau = method == rad_pcf::ip_no_scatter_abs ? ((k_grey_tot + k_gas) - k_ext_scat) * mass : (k_grey_tot + k_gas) * mass;
    r.trans = dlibm::exp(-(1.66 * tau));
    r.sc1 = ((1.0 - r.trans) + sq_eps_r) / ((1.66 * tau) + sq_eps_r);
    if (b.quad) {
      if (tau > tol_quad) r.sc2 = -(((1.0 + r.trans) - (2.0 * r.sc1)) / ((1.66 * tau) + sq_eps_r));
      else r.sc2 = -((((1.0 + r.trans) - 2.0) + (1.66 * tau)) / ((1.66 * tau) + sq_eps_r));
    }
    return r;
  }
  const double k_total = k_grey_tot + k_gas;
  double tau = k_total * mass;
  double omega = k_ext_scat / (k_total + tiny_r);
  omega = fmin2(omega, 1.0 - (3.2e+01 * eps_r));
  if (b.rescale) {
    tau = tau * (1.0 - (omega * forward));
    omega = (omega * (1.0 - forward)) / (1.0 - (omega * forward));
  }
  double sum, diff;
  if (b.pifm80) {
    sum = (2.0 - ((1.5 * omega) * asym)) - (0.5 * omega);
    diff = 2.0 * (1.0 - omega);
  } else {
    constexpr double els = diffusivity_factor::elsasser_factor;
    sum = els - ((1.5 * omega) * asym);
    diff = els * (1.0 - omega);
  }
  double lambda = Kokkos::sqrt(sum * diff);
  double gamma_up = 0.0, gamma_down = 0.0;
  if (b.solar) {
    constexpr double tol_perturb = 3.2e+01 * eps_r;
    if (Kokkos::fabs(lambda - sec_0) < tol_perturb) {
      sum = (1.0 + tol_perturb) * sum;
      diff = (1.0 + tol_perturb) * diff;
      lambda = (1.0 + tol_perturb) * lambda;
    }
    const double ksi_0 = (1.5 * asym) / sec_0;
    const double factor = ((0.5 * omega) * sec_0) / ((lambda - sec_0) * (lambda + sec_0));
    gamma_up = factor * ((sum - sec_0) - (ksi_0 * (diff - sec_0)));
    gamma_down = factor * ((sum + sec_0) + (ksi_0 * (diff + sec_0)));
  }
  const double exponential = dlibm::exp(-(lambda * tau));
  const double exponential2 = exponential * exponential;
  const double gamma = (sum - lambda) / (sum + lambda);
  const double gamma2 = gamma * gamma;
  const double tmp_inv = 1.0 / (1.0 - (exponential2 * gamma2));
  r.trans = (exponential * (1.0 - gamma2)) * tmp_inv;
  r.reflect = (gamma * (1.0 - exponential2)) * tmp_inv;
  if (b.solar) {
    r.trans_0 = dlibm::exp(-(tau * sec_0));
    r.sc1 = (gamma_up - (r.reflect * (1.0 + gamma_down))) - ((gamma_up * r.trans) * r.trans_0);
    r.sc2 = (r.trans_0 * ((1.0 + gamma_down) - (gamma_up * r.reflect))) - ((1.0 + gamma_down) * r.trans);
  } else {
    r.sc1 = (((1.0 - r.trans) + r.reflect) + sq_eps_r) / (sq_eps_r + (tau * sum));
    if (b.quad) {
      if (tau > tol_quad) r.sc2 = -((2.0 * (((1.0 - r.trans) - r.reflect) + sq_eps_r)) / ((diff * tau) + sq_eps_r));
      else r.sc2 = (-2.0) + (diff * tau);
      r.sc2 = -((((1.0 + r.reflect) + r.trans) + r.sc2) / ((sum * tau) + sq_eps_r));
    }
  }
  return r;
}

// Stores a layer's coefficients (longwave: ir_source applied to them) at slot q.
KOKKOS_INLINE_FUNCTION void store_coef(const Band& b, const Coef& r, const int c, const int i, const int q, const D& trans, const D& reflect,
                                       const D& s1, const D& s2, const D& trans_0) {
  trans(c, i, q) = r.trans;
  reflect(c, i, q) = r.reflect;
  if (b.solar) {
    trans_0(c, i, q) = r.trans_0;
    s1(c, i, q) = r.sc1;
    s2(c, i, q) = r.sc2;
  } else if (b.quad) {
    s1(c, i, q) = (r.sc1 * b.diff_planck(c, i)) + (r.sc2 * b.diff_planck_2(c, i));
    s2(c, i, q) = (-(r.sc1 * b.diff_planck(c, i))) + (r.sc2 * b.diff_planck_2(c, i));
  } else {
    s1(c, i, q) = r.sc1 * b.diff_planck(c, i);
    s2(c, i, q) = -s1(c, i, q);
  }
}

struct ClearLayer {
  Band b;
  KOKKOS_INLINE_FUNCTION void operator()(const long n) const {
    const int c = int(n % b.nc), i = int((n / b.nc) % b.nl), t = int(n / (long(b.nc) * b.nl));
    const Coef r = layer_coef(b, b.term_scatter[t], b.k_grey_tot(c, i), b.k_ext_scat(c, i), b.k_major(c, i, t), b.mass(c, i), b.forward(c, i),
                              b.asym(c, i), b.solar ? b.sec_0(c) : 0.0);
    store_coef(b, r, c, i, t, b.trans, b.reflect, b.s1, b.s2, b.trans_0);
  }
};

// mcica_sample's optical properties of a sub-column and mcica_column's mixture of its cloud types; layers without cloud
// take the coefficients of ClearLayer.
struct CloudLayer {
  Band b;
  KOKKOS_INLINE_FUNCTION void operator()(const long n) const {
    const int c = int(n % b.nc), i = int((n / b.nc) % b.nl), s = int(n / (long(b.nc) * b.nl));
    if (!b.cloudy[c]) return;
    const int t = b.sub_term[s];
    const int method = b.term_scatter[t];
    Coef r{0.0, 0.0, 0.0, 0.0, 0.0};
    bool any = false;
    if (i >= b.cloud_top[c]) {
      for (int type = 0; type < b.n_type; ++type) {
        const double cs = b.c_sub(c, i, b.sub_index[s] + b.n_subcol * type);
        const double frac = b.frac_cloud(c, i, type);
        if (!((cs * frac) > 0.0)) continue;
        any = true;
        const int m = b.type_comp[type];
        const double k_grey_tot = b.k_grey_tot(c, i) + (b.ext_cmp(c, i, m) * cs);
        const double k_ext_scat = b.k_ext_scat(c, i) + (b.scat_cmp(c, i, m) * cs);
        double forward = 0.0, asym = 0.0;
        if (scatters(method)) {
          if (b.rescale) {
            forward = b.forward_no_cloud(c, i) + (b.forward_cmp(c, i, m) * cs);
            asym = ((b.asym_no_cloud(c, i) + (b.asym_cmp(c, i, m) * cs)) - forward) / fmax2(k_ext_scat - forward, eps_r);
            forward = forward / fmax2(k_ext_scat, eps_r);
          } else {
            asym = (b.asym_no_cloud(c, i) + (b.asym_cmp(c, i, m) * cs)) / fmax2(k_ext_scat, eps_r);
          }
        }
        const Coef k = layer_coef(b, method, k_grey_tot, k_ext_scat, b.k_major(c, i, t), b.mass(c, i), forward, asym, b.solar ? b.sec_0(c) : 0.0);
        r.trans = r.trans + (frac * k.trans);
        r.reflect = r.reflect + (frac * k.reflect);
        r.sc1 = r.sc1 + (frac * k.sc1);
        r.sc2 = r.sc2 + (frac * k.sc2);
        r.trans_0 = r.trans_0 + (frac * k.trans_0);
      }
    }
    if (any) {
      store_coef(b, r, c, i, s, b.c_trans, b.c_reflect, b.c_s1, b.c_s2, b.c_trans_0);
      return;
    }
    b.c_trans(c, i, s) = b.trans(c, i, t);
    b.c_reflect(c, i, s) = b.reflect(c, i, t);
    b.c_s1(c, i, s) = b.s1(c, i, t);
    b.c_s2(c, i, s) = b.s2(c, i, t);
    if (b.solar) b.c_trans_0(c, i, s) = b.trans_0(c, i, t);
  }
};

// ---------------------------------------------------------------------------------------------------------------------
// Solver

// column_solver for one column: solar_source, then solver_homogen_direct or solver_no_scat. Level 2 i of `total` is
// flux_total(2 i + 1) (upward at the bottom of layer i, 0 the top), level 2 i + 1 flux_total(2 i + 2) (downward).
KOKKOS_INLINE_FUNCTION void column_solve(const Band& b, const int method, const int c, const int q, const D& trans, const D& reflect, const D& s1,
                                         const D& s2, const D& trans_0, const D& beta, const D& gamma, const D& h, const D& w_s_up,
                                         const D& w_s_down, const D& direct, const D& total) {
  const int nl = b.nl;
  double source_ground;
  if (b.solar) {
    // solar_source (l_scale_solar is true)
    direct(c, 0, q) = b.inc_down(c);
    for (int i = 0; i < nl; ++i) {
      const double above = direct(c, i, q);
      direct(c, i + 1, q) = (above * trans_0(c, i, q)) * b.adjust(c, i);
      w_s_up(c, i, q) = s1(c, i, q) * above;
      w_s_down(c, i, q) = ((s2(c, i, q) - trans_0(c, i, q)) * above) + direct(c, i + 1, q);
    }
    if (b.orog) {
      if (b.orog_fix) {
        w_s_down(c, nl - 1, q) = w_s_down(c, nl - 1, q) + (direct(c, nl, q) * (b.orog_corr(c) - 1.0));
        direct(c, nl, q) = direct(c, nl, q) * b.orog_corr(c);
      } else {
        direct(c, nl, q) = direct(c, nl, q) * b.orog_corr(c);
        w_s_down(c, nl - 1, q) = w_s_down(c, nl - 1, q) + (direct(c, nl, q) * (b.orog_corr(c) - 1.0));
      }
    }
    source_ground = (b.alb_dir(c) - b.alb_diff(c)) * direct(c, nl, q);
  } else {
    source_ground = (1.0 - b.alb_diff(c)) * b.d_planck_surf(c);
  }
  const D& s_up = b.solar ? w_s_up : s1;
  const D& s_down = b.solar ? w_s_down : s2;
  if (!scatters(method)) {
    // solver_no_scat
    double flux = b.inc_down(c);
    total(c, 1, q) = flux;
    for (int i = 0; i < nl; ++i) {
      flux = s_down(c, i, q) + (trans(c, i, q) * flux);
      total(c, 2 * i + 3, q) = flux;
    }
    flux = ((1.0 - b.alb_diff(c)) * b.d_planck_surf(c)) + (b.alb_diff(c) * flux);
    total(c, 2 * nl, q) = flux;
    for (int i = nl - 1; i >= 0; --i) {
      flux = s_up(c, i, q) + (trans(c, i, q) * flux);
      total(c, 2 * i, q) = flux;
    }
    return;
  }
  // solver_homogen_direct
  double alpha = b.alb_diff(c), s_up_prime = source_ground;
  for (int i = nl - 1; i >= 0; --i) {
    const double tr = trans(c, i, q), re = reflect(c, i, q);
    const double be = 1.0 / (1.0 - (alpha * re));
    const double ga = alpha * tr;
    const double hh = s_up_prime + (alpha * s_down(c, i, q));
    alpha = re + ((be * ga) * tr);
    s_up_prime = s_up(c, i, q) + ((be * tr) * hh);
    beta(c, i, q) = be;
    gamma(c, i, q) = ga;
    h(c, i, q) = hh;
  }
  double down = b.inc_down(c);
  total(c, 1, q) = down;
  total(c, 0, q) = (alpha * down) + s_up_prime;
  for (int i = 0; i < nl; ++i) {
    const double up = beta(c, i, q) * (h(c, i, q) + (gamma(c, i, q) * down));
    down = (s_down(c, i, q) + (trans(c, i, q) * down)) + (reflect(c, i, q) * up);
    total(c, 2 * i + 2, q) = up;
    total(c, 2 * i + 3, q) = down;
  }
}

struct ClearSolve {
  Band b;
  KOKKOS_INLINE_FUNCTION void operator()(const long n) const {
    const int c = int(n % b.nc), t = int(n / b.nc);
    column_solve(b, b.term_scatter[t], c, t, b.trans, b.reflect, b.s1, b.s2, b.trans_0, b.w_beta, b.w_gamma, b.w_h, b.w_s_up, b.w_s_down,
                 b.direct_clear, b.total_clear);
  }
};

struct CloudSolve {
  Band b;
  KOKKOS_INLINE_FUNCTION void operator()(const long n) const {
    const int c = int(n % b.nc), s = int(n / b.nc);
    if (!b.cloudy[c]) return;
    column_solve(b, b.term_scatter[b.sub_term[s]], c, s, b.c_trans, b.c_reflect, b.c_s1, b.c_s2, b.c_trans_0, b.w_beta, b.w_gamma, b.w_h,
                 b.w_s_up, b.w_s_down, b.sub_direct, b.sub_total);
  }
};

// The end of mcica_sample; a column without cloud has the clear-sky fluxes (monochromatic_radiance_tseq).
struct Combine {
  Band b;
  KOKKOS_INLINE_FUNCTION double mix(const D& sub, const double clear, const int c, const int lev, const int t) const {
    if (!b.cloudy[c]) return clear;
    if (b.term_first_sub[t + 1] == b.term_first_sub[t]) return clear;  // (the column's segment is solved by the host)
    double x = sub(c, lev, b.term_first_sub[t]);
    for (int s = b.term_first_sub[t] + 1; s < b.term_first_sub[t + 1]; ++s) x = x + sub(c, lev, s);
    x = x * b.term_sub_inv[t];
    return (b.frac_cloudy(c) * x) + ((1.0 - b.frac_cloudy(c)) * clear);
  }
  KOKKOS_INLINE_FUNCTION void operator()(const long n) const {
    const int n_level = 2 * b.nl + 2;
    const int c = int(n % b.nc), lev = int((n / b.nc) % n_level), t = int(n / (long(b.nc) * n_level));
    b.total(c, lev, t) = mix(b.sub_total, b.total_clear(c, lev, t), c, lev, t);
    if (b.solar && lev <= b.nl) b.direct(c, lev, t) = mix(b.sub_direct, b.direct_clear(c, lev, t), c, lev, t);
  }
};

// ---------------------------------------------------------------------------------------------------------------------
// The sums over the k-terms

// What a sum adds for a k-term: an upward or downward flux, the flux divergence of a layer, the direct flux, or a tile's
// upward flux (longwave, shortwave).
enum SumKind : int { sum_up, sum_down, sum_div, sum_direct, sum_tile_lw, sum_tile_sw };

struct Sums {
  int n_row = 0;                       // the levels (or tiles) of all the sums, one after the other
  const int* row_field = nullptr;      // [row]
  const int* row_level = nullptr;      // [row] level; layer (from 0) for sum_div; tile
  const int* kind = nullptr;           // [field] SumKind
  const int* clear = nullptr;          // [field] from the clear-sky fluxes
  const int* first = nullptr;          // [field] this k-term is the first ever added (l_initial...): it sets the value
  const int* weight = nullptr;         // [field] row of w
  const double* w = nullptr;           // [term + n_term * row]
  D value;                             // (c, row): the totals so far, and with this band
  D tile_diff, tile_dir, tile_planck;  // (c, tile): rho_alb_tile, planck.flux_tile
  D air_planck;                        // (c): planck.flux(l, n_layer)
};

// augment_channel, augment_radiance and augment_channel_tile for one column and level: the k-terms in their order, on top of the
// bands before.
struct SumFields {
  Band b;
  Sums s;
  KOKKOS_INLINE_FUNCTION double increment(const int kind, const D& total, const D& direct, const int c, const int i, const int t) const {
    switch (kind) {
      case sum_up: return total(c, 2 * i, t);
      case sum_down: return total(c, 2 * i + 1, t);
      case sum_div: return ((total(c, 2 * i + 2, t) - total(c, 2 * i, t)) + total(c, 2 * i + 1, t)) - total(c, 2 * i + 3, t);
      case sum_direct: return direct(c, i, t);
      case sum_tile_lw:
        return s.tile_planck(c, i) + (s.tile_diff(c, i) * ((total(c, 2 * b.nl + 1, t) + s.air_planck(c)) - s.tile_planck(c, i)));
      default:  // sum_tile_sw
        return (s.tile_diff(c, i) * total(c, 2 * b.nl + 1, t)) + ((s.tile_dir(c, i) - s.tile_diff(c, i)) * direct(c, b.nl, t));
    }
  }
  KOKKOS_INLINE_FUNCTION void operator()(const long n) const {
    const int c = int(n % b.nc), row = int(n / b.nc);
    const int f = s.row_field[row], i = s.row_level[row], kind = s.kind[f];
    const D& total = s.clear[f] ? b.total_clear : b.total;
    const D& direct = s.clear[f] ? b.direct_clear : b.direct;
    const bool slope = kind == sum_div && b.solar && b.orog && i == b.nl - 1;
    double x = s.value(c, row);
    for (int t = 0; t < b.n_term; ++t) {
      const double weight = s.w[t + b.n_term * s.weight[f]];
      const double add = weight * increment(kind, total, direct, c, i, t);
      if (t == 0 && s.first[f]) x = add;
      else x = x + add;
      if (slope) x = x + (((weight * direct(c, b.nl, t)) * (b.orog_corr(c) - 1.0)) / b.orog_corr(c));
    }
    s.value(c, row) = x;
  }
};

}  // namespace lfric::physics::rad_dev
