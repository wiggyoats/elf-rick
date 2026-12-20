// lsp_moments (UM large_scale_precipitation/lsp_moments.f90), 64-bit version.
#include "support/scratch_alloc.hpp"
#include "science/physics_schemes/um/lsp_moments.hpp"

#include <cmath>
#include <vector>

#include "support/fortran.hpp"
#include "support/fortran32.hpp"
#include "science/physics_schemes/um/modules/conversions_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"

namespace lfric::physics {

// lsp_moments_64b
void lsp_moments(int points, const double* rho, const double* t, const double* qcf, const double* cficei,
                 double n_out, double* moment_out) {
  const double zerodegc = conversions_mod::zerodegc;
  const double gl_a[3] = {13.6078, -7.76062, 0.478694};
  const double gl_b[3] = {-0.0360722, 0.0150830, 0.00149453};
  const double gl_c[3] = {0.806856, 0.00581022, 0.0456723};
  const double smallnum = 2.2e-14;

  svec<double> temp_in(points + 1), tc_1_in(points + 1), tc_2_in(points + 1);
  svec<double> temp_out(points + 1), tc_1_out(points + 1), tc_2_out(points + 1);

  const double ai = mphys_inputs_mod::ai;
  const double bi = mphys_inputs_mod::bi;

  const double one_over_ai = 1.0 / ai;

  double a_tot_1 = gl_a[0] + gl_a[1] * bi + gl_a[2] * fipow(bi, 2);
  double b_tot_1 = gl_b[0] + gl_b[1] * bi + gl_b[2] * fipow(bi, 2);
  double c_tot_1 = gl_c[0] + gl_c[1] * bi + gl_c[2] * fipow(bi, 2);

  a_tot_1 = std::exp(a_tot_1);
  c_tot_1 = 1.0 / c_tot_1;

  double a_tot_2 = gl_a[0] + gl_a[1] * n_out + gl_a[2] * fipow(n_out, 2);
  double b_tot_2 = gl_b[0] + gl_b[1] * n_out + gl_b[2] * fipow(n_out, 2);
  double c_tot_2 = gl_c[0] + gl_c[1] * n_out + gl_c[2] * fipow(n_out, 2);

  a_tot_2 = std::exp(a_tot_2);

  int j = 0;
  for (int i = 1; i <= points; ++i) {
    if (qcf[i - 1] > smallnum) {
      j = j + 1;
      tc_1_in[j] = (t[i - 1] - zerodegc) * b_tot_1;
      tc_2_in[j] = (t[i - 1] - zerodegc) * b_tot_2;
      temp_in[j] = rho[i - 1] * qcf[i - 1] * cficei[i - 1] * one_over_ai;
      temp_in[j] = fmax2(temp_in[j], 0.0);
    }
  }

  // exp_v
  for (int i = 1; i <= j; ++i) tc_1_out[i] = std::exp(tc_1_in[i]);
  for (int i = 1; i <= j; ++i) tc_2_out[i] = std::exp(tc_2_in[i]);

  for (int i = 1; i <= j; ++i) tc_1_in[i] = a_tot_1 * tc_1_out[i];
  // oneover_v
  for (int i = 1; i <= j; ++i) tc_1_out[i] = 1.0 / tc_1_in[i];
  for (int i = 1; i <= j; ++i) temp_in[i] = temp_in[i] * tc_1_out[i];

  // powr_v
  for (int i = 1; i <= j; ++i) temp_out[i] = frpow(temp_in[i], c_tot_1);
  for (int i = 1; i <= j; ++i) temp_in[i] = temp_out[i];

  for (int i = 1; i <= j; ++i) temp_out[i] = frpow(temp_in[i], c_tot_2);

  for (int i = 1; i <= j; ++i) temp_out[i] = a_tot_2 * tc_2_out[i] * temp_out[i];
  j = 0;
  for (int i = 1; i <= points; ++i) {
    if (qcf[i - 1] > smallnum) {
      j = j + 1;
      moment_out[i - 1] = temp_out[j];
    } else {
      moment_out[i - 1] = 0.0;
    }
  }
}

// lsp_moments_32b
void lsp_moments(int points, const float* rho, const float* t, const float* qcf, const float* cficei, float n_out,
                 float* moment_out) {
  const float zerodegc = float(conversions_mod::zerodegc);  // zerodegc_32
  const float gl_a[3] = {13.6078f, -7.76062f, 0.478694f};
  const float gl_b[3] = {-0.0360722f, 0.0150830f, 0.00149453f};
  const float gl_c[3] = {0.806856f, 0.00581022f, 0.0456723f};
  const float smallnum = 2.2e-14f;

  svec<float> temp_in(points + 1), tc_1_in(points + 1), tc_2_in(points + 1);
  svec<float> temp_out(points + 1), tc_1_out(points + 1), tc_2_out(points + 1);

  const float ai = float(mphys_inputs_mod::ai);
  const float bi = float(mphys_inputs_mod::bi);

  const float one_over_ai = 1.0f / ai;

  float a_tot_1 = gl_a[0] + gl_a[1] * bi + gl_a[2] * fipow(bi, 2);
  float b_tot_1 = gl_b[0] + gl_b[1] * bi + gl_b[2] * fipow(bi, 2);
  float c_tot_1 = gl_c[0] + gl_c[1] * bi + gl_c[2] * fipow(bi, 2);

  a_tot_1 = std::exp(a_tot_1);
  c_tot_1 = 1.0f / c_tot_1;

  float a_tot_2 = gl_a[0] + gl_a[1] * n_out + gl_a[2] * fipow(n_out, 2);
  float b_tot_2 = gl_b[0] + gl_b[1] * n_out + gl_b[2] * fipow(n_out, 2);
  float c_tot_2 = gl_c[0] + gl_c[1] * n_out + gl_c[2] * fipow(n_out, 2);

  a_tot_2 = std::exp(a_tot_2);

  int j = 0;
  for (int i = 1; i <= points; ++i) {
    if (qcf[i - 1] > smallnum) {
      j = j + 1;
      tc_1_in[j] = (t[i - 1] - zerodegc) * b_tot_1;
      tc_2_in[j] = (t[i - 1] - zerodegc) * b_tot_2;
      temp_in[j] = rho[i - 1] * qcf[i - 1] * cficei[i - 1] * one_over_ai;
      temp_in[j] = fmax2(temp_in[j], 0.0f);
    }
  }

  for (int i = 1; i <= j; ++i) tc_1_out[i] = std::exp(tc_1_in[i]);
  for (int i = 1; i <= j; ++i) tc_2_out[i] = std::exp(tc_2_in[i]);

  for (int i = 1; i <= j; ++i) tc_1_in[i] = a_tot_1 * tc_1_out[i];
  for (int i = 1; i <= j; ++i) tc_1_out[i] = 1.0f / tc_1_in[i];
  for (int i = 1; i <= j; ++i) temp_in[i] = temp_in[i] * tc_1_out[i];

  for (int i = 1; i <= j; ++i) temp_out[i] = frpow(temp_in[i], c_tot_1);
  for (int i = 1; i <= j; ++i) temp_in[i] = temp_out[i];

  for (int i = 1; i <= j; ++i) temp_out[i] = frpow(temp_in[i], c_tot_2);

  for (int i = 1; i <= j; ++i) temp_out[i] = a_tot_2 * tc_2_out[i] * temp_out[i];
  j = 0;
  for (int i = 1; i <= points; ++i) {
    if (qcf[i - 1] > smallnum) {
      j = j + 1;
      moment_out[i - 1] = temp_out[j];
    } else {
      moment_out[i - 1] = 0.0f;
    }
  }
}

}  // namespace lfric::physics
