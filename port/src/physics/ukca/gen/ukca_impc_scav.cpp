// ukca_impc_scav (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_impc_scav.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_impc_scav_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/ukca/modules/ukca_setup_indices.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"

namespace lfric::physics::uk {

// ukca_mode_imscavcoff (ukca_impc_scav.f90 lines 61-220)
void ukca_mode_imscavcoff(int verbose) {
  using ukca_impc_scav_mod::colleff4;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_MODE_IMSCAVCOFF";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  colleff4(1, (1 + 0)) = 0.522e+05;
  colleff4(1, (1 + 1)) = 0.139e+05;
  colleff4(1, (1 + 2)) = 0.328e+04;
  colleff4(1, (1 + 3)) = 0.775e+03;
  colleff4(1, (1 + 4)) = 0.183e+03;
  colleff4(1, (1 + 5)) = 0.432e+02;
  colleff4(1, (1 + 6)) = 0.102e+02;
  colleff4(1, (1 + 7)) = 0.291e+01;
  colleff4(1, (1 + 8)) = 0.108e+01;
  colleff4(1, (1 + 9)) = 0.439e+00;
  colleff4(1, (1 + 10)) = 0.201e+00;
  colleff4(1, (1 + 11)) = 0.110e+00;
  colleff4(1, (1 + 12)) = 0.633e-01;
  colleff4(1, (1 + 13)) = 0.366e-01;
  colleff4(1, (1 + 14)) = 0.815e-02;
  colleff4(1, (1 + 15)) = 0.168e-02;
  colleff4(1, (1 + 16)) = 0.394e-03;
  colleff4(1, (1 + 17)) = 0.591e-04;
  colleff4(1, (1 + 18)) = 0.132e-04;
  colleff4(2, (1 + 0)) = 0.126e+05;
  colleff4(2, (1 + 1)) = 0.373e+04;
  colleff4(2, (1 + 2)) = 0.985e+03;
  colleff4(2, (1 + 3)) = 0.260e+03;
  colleff4(2, (1 + 4)) = 0.687e+02;
  colleff4(2, (1 + 5)) = 0.182e+02;
  colleff4(2, (1 + 6)) = 0.480e+01;
  colleff4(2, (1 + 7)) = 0.150e+01;
  colleff4(2, (1 + 8)) = 0.536e+00;
  colleff4(2, (1 + 9)) = 0.224e+00;
  colleff4(2, (1 + 10)) = 0.107e+00;
  colleff4(2, (1 + 11)) = 0.608e-01;
  colleff4(2, (1 + 12)) = 0.364e-01;
  colleff4(2, (1 + 13)) = 0.236e-01;
  colleff4(2, (1 + 14)) = 0.731e-02;
  colleff4(2, (1 + 15)) = 0.167e-02;
  colleff4(2, (1 + 16)) = 0.395e-03;
  colleff4(2, (1 + 17)) = 0.592e-04;
  colleff4(2, (1 + 18)) = 0.133e-04;
  colleff4(3, (1 + 0)) = 0.445e+04;
  colleff4(3, (1 + 1)) = 0.139e+04;
  colleff4(3, (1 + 2)) = 0.390e+03;
  colleff4(3, (1 + 3)) = 0.110e+03;
  colleff4(3, (1 + 4)) = 0.308e+02;
  colleff4(3, (1 + 5)) = 0.864e+01;
  colleff4(3, (1 + 6)) = 0.243e+01;
  colleff4(3, (1 + 7)) = 0.783e+00;
  colleff4(3, (1 + 8)) = 0.270e+00;
  colleff4(3, (1 + 9)) = 0.117e+00;
  colleff4(3, (1 + 10)) = 0.564e-01;
  colleff4(3, (1 + 11)) = 0.325e-01;
  colleff4(3, (1 + 12)) = 0.203e-01;
  colleff4(3, (1 + 13)) = 0.136e-01;
  colleff4(3, (1 + 14)) = 0.595e-02;
  colleff4(3, (1 + 15)) = 0.166e-02;
  colleff4(3, (1 + 16)) = 0.396e-03;
  colleff4(3, (1 + 17)) = 0.594e-04;
  colleff4(3, (1 + 18)) = 0.133e-04;
  colleff4(4, (1 + 0)) = 0.259e+04;
  colleff4(4, (1 + 1)) = 0.810e+03;
  colleff4(4, (1 + 2)) = 0.227e+03;
  colleff4(4, (1 + 3)) = 0.639e+02;
  colleff4(4, (1 + 4)) = 0.179e+02;
  colleff4(4, (1 + 5)) = 0.503e+01;
  colleff4(4, (1 + 6)) = 0.141e+01;
  colleff4(4, (1 + 7)) = 0.440e+00;
  colleff4(4, (1 + 8)) = 0.146e+00;
  colleff4(4, (1 + 9)) = 0.662e-01;
  colleff4(4, (1 + 10)) = 0.309e-01;
  colleff4(4, (1 + 11)) = 0.177e-01;
  colleff4(4, (1 + 12)) = 0.115e-01;
  colleff4(4, (1 + 13)) = 0.728e-02;
  colleff4(4, (1 + 14)) = 0.446e-02;
  colleff4(4, (1 + 15)) = 0.164e-02;
  colleff4(4, (1 + 16)) = 0.399e-03;
  colleff4(4, (1 + 17)) = 0.597e-04;
  colleff4(4, (1 + 18)) = 0.134e-04;
  colleff4(5, (1 + 0)) = 0.196e+04;
  colleff4(5, (1 + 1)) = 0.602e+03;
  colleff4(5, (1 + 2)) = 0.166e+03;
  colleff4(5, (1 + 3)) = 0.457e+02;
  colleff4(5, (1 + 4)) = 0.126e+02;
  colleff4(5, (1 + 5)) = 0.346e+01;
  colleff4(5, (1 + 6)) = 0.953e+00;
  colleff4(5, (1 + 7)) = 0.280e+00;
  colleff4(5, (1 + 8)) = 0.927e-01;
  colleff4(5, (1 + 9)) = 0.410e-01;
  colleff4(5, (1 + 10)) = 0.183e-01;
  colleff4(5, (1 + 11)) = 0.990e-02;
  colleff4(5, (1 + 12)) = 0.655e-02;
  colleff4(5, (1 + 13)) = 0.444e-02;
  colleff4(5, (1 + 14)) = 0.389e-02;
  colleff4(5, (1 + 15)) = 0.164e-02;
  colleff4(5, (1 + 16)) = 0.402e-03;
  colleff4(5, (1 + 17)) = 0.604e-04;
  colleff4(5, (1 + 18)) = 0.135e-04;
  colleff4(6, (1 + 0)) = 0.192e+04;
  colleff4(6, (1 + 1)) = 0.569e+03;
  colleff4(6, (1 + 2)) = 0.151e+03;
  colleff4(6, (1 + 3)) = 0.401e+02;
  colleff4(6, (1 + 4)) = 0.106e+02;
  colleff4(6, (1 + 5)) = 0.282e+01;
  colleff4(6, (1 + 6)) = 0.749e+00;
  colleff4(6, (1 + 7)) = 0.206e+00;
  colleff4(6, (1 + 8)) = 0.689e-01;
  colleff4(6, (1 + 9)) = 0.280e-01;
  colleff4(6, (1 + 10)) = 0.119e-01;
  colleff4(6, (1 + 11)) = 0.580e-02;
  colleff4(6, (1 + 12)) = 0.384e-02;
  colleff4(6, (1 + 13)) = 0.304e-02;
  colleff4(6, (1 + 14)) = 0.393e-02;
  colleff4(6, (1 + 15)) = 0.165e-02;
  colleff4(6, (1 + 16)) = 0.406e-03;
  colleff4(6, (1 + 17)) = 0.612e-04;
  colleff4(6, (1 + 18)) = 0.138e-04;
  colleff4(7, (1 + 0)) = 0.208e+04;
  colleff4(7, (1 + 1)) = 0.604e+03;
  colleff4(7, (1 + 2)) = 0.156e+03;
  colleff4(7, (1 + 3)) = 0.405e+02;
  colleff4(7, (1 + 4)) = 0.105e+02;
  colleff4(7, (1 + 5)) = 0.271e+01;
  colleff4(7, (1 + 6)) = 0.703e+00;
  colleff4(7, (1 + 7)) = 0.185e+00;
  colleff4(7, (1 + 8)) = 0.572e-01;
  colleff4(7, (1 + 9)) = 0.217e-01;
  colleff4(7, (1 + 10)) = 0.903e-02;
  colleff4(7, (1 + 11)) = 0.462e-02;
  colleff4(7, (1 + 12)) = 0.280e-02;
  colleff4(7, (1 + 13)) = 0.208e-02;
  colleff4(7, (1 + 14)) = 0.398e-02;
  colleff4(7, (1 + 15)) = 0.168e-02;
  colleff4(7, (1 + 16)) = 0.415e-03;
  colleff4(7, (1 + 17)) = 0.628e-04;
  colleff4(7, (1 + 18)) = 0.142e-04;
  colleff4(8, (1 + 0)) = 0.233e+04;
  colleff4(8, (1 + 1)) = 0.636e+03;
  colleff4(8, (1 + 2)) = 0.162e+03;
  colleff4(8, (1 + 3)) = 0.410e+02;
  colleff4(8, (1 + 4)) = 0.104e+02;
  colleff4(8, (1 + 5)) = 0.264e+01;
  colleff4(8, (1 + 6)) = 0.671e+00;
  colleff4(8, (1 + 7)) = 0.174e+00;
  colleff4(8, (1 + 8)) = 0.513e-01;
  colleff4(8, (1 + 9)) = 0.184e-01;
  colleff4(8, (1 + 10)) = 0.747e-02;
  colleff4(8, (1 + 11)) = 0.384e-02;
  colleff4(8, (1 + 12)) = 0.222e-02;
  colleff4(8, (1 + 13)) = 0.161e-02;
  colleff4(8, (1 + 14)) = 0.408e-02;
  colleff4(8, (1 + 15)) = 0.173e-02;
  colleff4(8, (1 + 16)) = 0.430e-03;
  colleff4(8, (1 + 17)) = 0.657e-04;
  colleff4(8, (1 + 18)) = 0.149e-04;
  colleff4(9, (1 + 0)) = 0.235e+04;
  colleff4(9, (1 + 1)) = 0.659e+03;
  colleff4(9, (1 + 2)) = 0.165e+03;
  colleff4(9, (1 + 3)) = 0.412e+02;
  colleff4(9, (1 + 4)) = 0.103e+02;
  colleff4(9, (1 + 5)) = 0.257e+01;
  colleff4(9, (1 + 6)) = 0.643e+00;
  colleff4(9, (1 + 7)) = 0.168e+00;
  colleff4(9, (1 + 8)) = 0.490e-01;
  colleff4(9, (1 + 9)) = 0.168e-01;
  colleff4(9, (1 + 10)) = 0.661e-02;
  colleff4(9, (1 + 11)) = 0.326e-02;
  colleff4(9, (1 + 12)) = 0.188e-02;
  colleff4(9, (1 + 13)) = 0.140e-02;
  colleff4(9, (1 + 14)) = 0.422e-02;
  colleff4(9, (1 + 15)) = 0.180e-02;
  colleff4(9, (1 + 16)) = 0.452e-03;
  colleff4(9, (1 + 17)) = 0.698e-04;
  colleff4(9, (1 + 18)) = 0.160e-04;
  colleff4(10, (1 + 0)) = 0.165e+04;
  colleff4(10, (1 + 1)) = 0.457e+03;
  colleff4(10, (1 + 2)) = 0.112e+03;
  colleff4(10, (1 + 3)) = 0.277e+02;
  colleff4(10, (1 + 4)) = 0.680e+01;
  colleff4(10, (1 + 5)) = 0.167e+01;
  colleff4(10, (1 + 6)) = 0.412e+00;
  colleff4(10, (1 + 7)) = 0.106e+00;
  colleff4(10, (1 + 8)) = 0.304e-01;
  colleff4(10, (1 + 9)) = 0.999e-02;
  colleff4(10, (1 + 10)) = 0.386e-02;
  colleff4(10, (1 + 11)) = 0.186e-02;
  colleff4(10, (1 + 12)) = 0.124e-02;
  colleff4(10, (1 + 13)) = 0.140e-02;
  colleff4(10, (1 + 14)) = 0.447e-02;
  colleff4(10, (1 + 15)) = 0.193e-02;
  colleff4(10, (1 + 16)) = 0.491e-03;
  colleff4(10, (1 + 17)) = 0.771e-04;
  colleff4(10, (1 + 18)) = 0.179e-04;
  colleff4(11, (1 + 0)) = 0.899e+03;
  colleff4(11, (1 + 1)) = 0.246e+03;
  colleff4(11, (1 + 2)) = 0.597e+02;
  colleff4(11, (1 + 3)) = 0.145e+02;
  colleff4(11, (1 + 4)) = 0.352e+01;
  colleff4(11, (1 + 5)) = 0.856e+00;
  colleff4(11, (1 + 6)) = 0.208e+00;
  colleff4(11, (1 + 7)) = 0.524e-01;
  colleff4(11, (1 + 8)) = 0.145e-01;
  colleff4(11, (1 + 9)) = 0.466e-02;
  colleff4(11, (1 + 10)) = 0.179e-02;
  colleff4(11, (1 + 11)) = 0.860e-03;
  colleff4(11, (1 + 12)) = 0.719e-03;
  colleff4(11, (1 + 13)) = 0.165e-02;
  colleff4(11, (1 + 14)) = 0.486e-02;
  colleff4(11, (1 + 15)) = 0.213e-02;
  colleff4(11, (1 + 16)) = 0.554e-03;
  colleff4(11, (1 + 17)) = 0.891e-04;
  colleff4(11, (1 + 18)) = 0.211e-04;
  colleff4(12, (1 + 0)) = 0.117e+04;
  colleff4(12, (1 + 1)) = 0.326e+03;
  colleff4(12, (1 + 2)) = 0.807e+02;
  colleff4(12, (1 + 3)) = 0.200e+02;
  colleff4(12, (1 + 4)) = 0.496e+01;
  colleff4(12, (1 + 5)) = 0.123e+01;
  colleff4(12, (1 + 6)) = 0.305e+00;
  colleff4(12, (1 + 7)) = 0.777e-01;
  colleff4(12, (1 + 8)) = 0.219e-01;
  colleff4(12, (1 + 9)) = 0.720e-02;
  colleff4(12, (1 + 10)) = 0.281e-02;
  colleff4(12, (1 + 11)) = 0.137e-02;
  colleff4(12, (1 + 12)) = 0.941e-03;
  colleff4(12, (1 + 13)) = 0.330e-02;
  colleff4(12, (1 + 14)) = 0.563e-02;
  colleff4(12, (1 + 15)) = 0.255e-02;
  colleff4(12, (1 + 16)) = 0.686e-03;
  colleff4(12, (1 + 17)) = 0.116e-03;
  colleff4(12, (1 + 18)) = 0.283e-04;
  colleff4(13, (1 + 0)) = 0.130e+04;
  colleff4(13, (1 + 1)) = 0.371e+03;
  colleff4(13, (1 + 2)) = 0.938e+02;
  colleff4(13, (1 + 3)) = 0.237e+02;
  colleff4(13, (1 + 4)) = 0.601e+01;
  colleff4(13, (1 + 5)) = 0.152e+01;
  colleff4(13, (1 + 6)) = 0.385e+00;
  colleff4(13, (1 + 7)) = 0.979e-01;
  colleff4(13, (1 + 8)) = 0.276e-01;
  colleff4(13, (1 + 9)) = 0.926e-02;
  colleff4(13, (1 + 10)) = 0.364e-02;
  colleff4(13, (1 + 11)) = 0.173e-02;
  colleff4(13, (1 + 12)) = 0.101e-02;
  colleff4(13, (1 + 13)) = 0.406e-02;
  colleff4(13, (1 + 14)) = 0.694e-02;
  colleff4(13, (1 + 15)) = 0.327e-02;
  colleff4(13, (1 + 16)) = 0.930e-03;
  colleff4(13, (1 + 17)) = 0.167e-03;
  colleff4(13, (1 + 18)) = 0.429e-04;
  colleff4(14, (1 + 0)) = 0.118e+04;
  colleff4(14, (1 + 1)) = 0.333e+03;
  colleff4(14, (1 + 2)) = 0.842e+02;
  colleff4(14, (1 + 3)) = 0.213e+02;
  colleff4(14, (1 + 4)) = 0.537e+01;
  colleff4(14, (1 + 5)) = 0.136e+01;
  colleff4(14, (1 + 6)) = 0.342e+00;
  colleff4(14, (1 + 7)) = 0.876e-01;
  colleff4(14, (1 + 8)) = 0.250e-01;
  colleff4(14, (1 + 9)) = 0.841e-02;
  colleff4(14, (1 + 10)) = 0.330e-02;
  colleff4(14, (1 + 11)) = 0.153e-02;
  colleff4(14, (1 + 12)) = 0.801e-03;
  colleff4(14, (1 + 13)) = 0.260e-02;
  colleff4(14, (1 + 14)) = 0.973e-02;
  colleff4(14, (1 + 15)) = 0.490e-02;
  colleff4(14, (1 + 16)) = 0.152e-02;
  colleff4(14, (1 + 17)) = 0.303e-03;
  colleff4(14, (1 + 18)) = 0.842e-04;
  colleff4(15, (1 + 0)) = 0.774e+03;
  colleff4(15, (1 + 1)) = 0.223e+03;
  colleff4(15, (1 + 2)) = 0.572e+02;
  colleff4(15, (1 + 3)) = 0.147e+02;
  colleff4(15, (1 + 4)) = 0.378e+01;
  colleff4(15, (1 + 5)) = 0.970e+00;
  colleff4(15, (1 + 6)) = 0.249e+00;
  colleff4(15, (1 + 7)) = 0.636e-01;
  colleff4(15, (1 + 8)) = 0.180e-01;
  colleff4(15, (1 + 9)) = 0.606e-02;
  colleff4(15, (1 + 10)) = 0.238e-02;
  colleff4(15, (1 + 11)) = 0.110e-02;
  colleff4(15, (1 + 12)) = 0.658e-03;
  colleff4(15, (1 + 13)) = 0.107e-02;
  colleff4(15, (1 + 14)) = 0.167e-01;
  colleff4(15, (1 + 15)) = 0.940e-02;
  colleff4(15, (1 + 16)) = 0.335e-02;
  colleff4(15, (1 + 17)) = 0.791e-03;
  colleff4(15, (1 + 18)) = 0.249e-03;
  colleff4(16, (1 + 0)) = 0.372e+01;
  colleff4(16, (1 + 1)) = 0.177e+01;
  colleff4(16, (1 + 2)) = 0.781e+00;
  colleff4(16, (1 + 3)) = 0.345e+00;
  colleff4(16, (1 + 4)) = 0.153e+00;
  colleff4(16, (1 + 5)) = 0.675e-01;
  colleff4(16, (1 + 6)) = 0.299e-01;
  colleff4(16, (1 + 7)) = 0.130e-01;
  colleff4(16, (1 + 8)) = 0.624e-02;
  colleff4(16, (1 + 9)) = 0.346e-02;
  colleff4(16, (1 + 10)) = 0.179e-02;
  colleff4(16, (1 + 11)) = 0.142e-02;
  colleff4(16, (1 + 12)) = 0.164e-02;
  colleff4(16, (1 + 13)) = 0.401e-02;
  colleff4(16, (1 + 14)) = 0.413e-01;
  colleff4(16, (1 + 15)) = 0.277e-01;
  colleff4(16, (1 + 16)) = 0.124e-01;
  colleff4(16, (1 + 17)) = 0.389e-02;
  colleff4(16, (1 + 18)) = 0.152e-02;
  colleff4(17, (1 + 0)) = 0.234e-18;
  colleff4(17, (1 + 1)) = 0.108e-16;
  colleff4(17, (1 + 2)) = 0.705e-15;
  colleff4(17, (1 + 3)) = 0.462e-13;
  colleff4(17, (1 + 4)) = 0.302e-11;
  colleff4(17, (1 + 5)) = 0.198e-09;
  colleff4(17, (1 + 6)) = 0.129e-07;
  colleff4(17, (1 + 7)) = 0.844e-06;
  colleff4(17, (1 + 8)) = 0.568e-04;
  colleff4(17, (1 + 9)) = 0.386e-02;
  colleff4(17, (1 + 10)) = 0.286e-01;
  colleff4(17, (1 + 11)) = 0.448e-01;
  colleff4(17, (1 + 12)) = 0.569e-01;
  colleff4(17, (1 + 13)) = 0.859e-01;
  colleff4(17, (1 + 14)) = 0.183e+00;
  colleff4(17, (1 + 15)) = 0.165e+00;
  colleff4(17, (1 + 16)) = 0.108e+00;
  colleff4(17, (1 + 17)) = 0.536e-01;
  colleff4(17, (1 + 18)) = 0.295e-01;
  colleff4(18, (1 + 0)) = 0.902e-37;
  colleff4(18, (1 + 1)) = 0.794e-33;
  colleff4(18, (1 + 2)) = 0.160e-28;
  colleff4(18, (1 + 3)) = 0.324e-24;
  colleff4(18, (1 + 4)) = 0.655e-20;
  colleff4(18, (1 + 5)) = 0.132e-15;
  colleff4(18, (1 + 6)) = 0.267e-11;
  colleff4(18, (1 + 7)) = 0.540e-07;
  colleff4(18, (1 + 8)) = 0.816e-03;
  colleff4(18, (1 + 9)) = 0.482e-01;
  colleff4(18, (1 + 10)) = 0.245e+00;
  colleff4(18, (1 + 11)) = 0.372e+00;
  colleff4(18, (1 + 12)) = 0.436e+00;
  colleff4(18, (1 + 13)) = 0.473e+00;
  colleff4(18, (1 + 14)) = 0.493e+00;
  colleff4(18, (1 + 15)) = 0.497e+00;
  colleff4(18, (1 + 16)) = 0.414e+00;
  colleff4(18, (1 + 17)) = 0.299e+00;
  colleff4(18, (1 + 18)) = 0.225e+00;
  colleff4(19, (1 + 0)) = 0.275e-30;
  colleff4(19, (1 + 1)) = 0.136e-26;
  colleff4(19, (1 + 2)) = 0.146e-22;
  colleff4(19, (1 + 3)) = 0.156e-18;
  colleff4(19, (1 + 4)) = 0.167e-14;
  colleff4(19, (1 + 5)) = 0.178e-10;
  colleff4(19, (1 + 6)) = 0.191e-06;
  colleff4(19, (1 + 7)) = 0.202e-02;
  colleff4(19, (1 + 8)) = 0.203e+00;
  colleff4(19, (1 + 9)) = 0.427e+00;
  colleff4(19, (1 + 10)) = 0.586e+00;
  colleff4(19, (1 + 11)) = 0.669e+00;
  colleff4(19, (1 + 12)) = 0.708e+00;
  colleff4(19, (1 + 13)) = 0.730e+00;
  colleff4(19, (1 + 14)) = 0.746e+00;
  colleff4(19, (1 + 15)) = 0.738e+00;
  colleff4(19, (1 + 16)) = 0.679e+00;
  colleff4(19, (1 + 17)) = 0.588e+00;
  colleff4(19, (1 + 18)) = 0.520e+00;
  colleff4(20, (1 + 0)) = 0.136e-33;
  colleff4(20, (1 + 1)) = 0.238e-29;
  colleff4(20, (1 + 2)) = 0.102e-24;
  colleff4(20, (1 + 3)) = 0.436e-20;
  colleff4(20, (1 + 4)) = 0.186e-15;
  colleff4(20, (1 + 5)) = 0.797e-11;
  colleff4(20, (1 + 6)) = 0.341e-06;
  colleff4(20, (1 + 7)) = 0.143e-01;
  colleff4(20, (1 + 8)) = 0.722e+00;
  colleff4(20, (1 + 9)) = 0.805e+00;
  colleff4(20, (1 + 10)) = 0.869e+00;
  colleff4(20, (1 + 11)) = 0.902e+00;
  colleff4(20, (1 + 12)) = 0.915e+00;
  colleff4(20, (1 + 13)) = 0.932e+00;
  colleff4(20, (1 + 14)) = 0.104e+01;
  colleff4(20, (1 + 15)) = 0.927e+00;
  colleff4(20, (1 + 16)) = 0.904e+00;
  colleff4(20, (1 + 17)) = 0.871e+00;
  colleff4(20, (1 + 18)) = 0.842e+00;
  if ((verbose >= 2)) {
    throw std::runtime_error("ukca_mode_imscavcoff: lines 205-215 not ported (not run in the BOMEX reference)");
  }
  return;
}

// ukca_impc_scav (ukca_impc_scav.f90 lines 222-1291)
void ukca_impc_scav(int nbox, int nbudaer, double* nd_p, double* md_p, double* crain_p, double* drain_p, double* csnow_p, double* dsnow_p, double* wetdp_p, double dtc, lg l_dust_mp_slinn_impc_scav, double* bud_aer_mas_p) {
  using ukca_constants::pi;
  using ukca_mode_setup::cp_su;
  using ukca_mode_setup::cp_bc;
  using ukca_mode_setup::cp_oc;
  using ukca_mode_setup::cp_cl;
  using ukca_mode_setup::cp_so;
  using ukca_mode_setup::cp_du;
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::mode_nuc_sol;
  using ukca_mode_setup::mode_ait_sol;
  using ukca_mode_setup::mode_acc_sol;
  using ukca_mode_setup::mode_cor_sol;
  using ukca_mode_setup::mode_ait_insol;
  using ukca_mode_setup::mode_acc_insol;
  using ukca_mode_setup::mode_cor_insol;
  using ukca_mode_setup::mode_sup_insol;
  using ukca_mode_setup::cp_no3;
  using ukca_mode_setup::cp_nh4;
  using ukca_mode_setup::cp_nn;
  using ukca_mode_setup::cp_mp;
  using ukca_setup_indices::nmasimscbcaccsol;
  using ukca_setup_indices::nmasimscbcaitins;
  using ukca_setup_indices::nmasimscbcaitsol;
  using ukca_setup_indices::nmasimscbccorsol;
  using ukca_setup_indices::nmasimscduaccins;
  using ukca_setup_indices::nmasimscduaccsol;
  using ukca_setup_indices::nmasimscducorins;
  using ukca_setup_indices::nmasimscducorsol;
  using ukca_setup_indices::nmasimscocaccsol;
  using ukca_setup_indices::nmasimscocaitins;
  using ukca_setup_indices::nmasimscocaitsol;
  using ukca_setup_indices::nmasimscoccorsol;
  using ukca_setup_indices::nmasimscocnucsol;
  using ukca_setup_indices::nmasimscssaccsol;
  using ukca_setup_indices::nmasimscsscorsol;
  using ukca_setup_indices::nmasimscsuaccsol;
  using ukca_setup_indices::nmasimscsuaitsol;
  using ukca_setup_indices::nmasimscsucorsol;
  using ukca_setup_indices::nmasimscsunucsol;
  using ukca_setup_indices::nmasimscdusupins;
  using ukca_config_specification_mod::glomap_config;
  using ukca_config_specification_mod::glomap_variables;
  using ukca_impc_scav_mod::raddrop;
  using ukca_impc_scav_mod::colleff4;
  V2<double> nd{nd_p, 1, (nbox), 1, (nmodes)};
  V3<double> md{md_p, 1, (nbox), 1, (nmodes), 1, (glomap_variables.ncp)};
  V1<double> crain{crain_p, 1};
  V1<double> drain{drain_p, 1};
  V1<double> csnow{csnow_p, 1};
  V1<double> dsnow{dsnow_p, 1};
  V2<double> wetdp{wetdp_p, 1, (nbox), 1, (nmodes)};
  V2<double> bud_aer_mas{bud_aer_mas_p, 1, (nbox), 0, (nbudaer) - (0) + 1};
  const int nrbins = 7;
  const double bsnow = 0.96;
  const double fc = 0.3;
  const double fd = 1.0;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_IMPC_SCAV";
  [[maybe_unused]] V2<lg> component;
  [[maybe_unused]] V1<lg> mode;
  [[maybe_unused]] int* ncp = nullptr;
  [[maybe_unused]] V1<double> num_eps;
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] int icp = uninit_value<int>();
  [[maybe_unused]] int jl = uninit_value<int>();
  [[maybe_unused]] int jvr = uninit_value<int>();
  [[maybe_unused]] int irow = uninit_value<int>();
  [[maybe_unused]] int icoll = uninit_value<int>();
  [[maybe_unused]] int iprecip = uninit_value<int>();
  [[maybe_unused]] A2<int> countcoll(1, nbox, 1, nmodes);
  [[maybe_unused]] int topmode = uninit_value<int>();
  [[maybe_unused]] double r1 = uninit_value<double>();
  [[maybe_unused]] double factor = uninit_value<double>();
  [[maybe_unused]] A2<double> interzz(1, nbox, 1, nrbins);
  [[maybe_unused]] A3<double> scav(1, nbox, 1, nmodes, 1, nrbins);
  [[maybe_unused]] A2<double> scavcoeff(1, nbox, 1, nmodes);
  [[maybe_unused]] A3<double> scavcoeff_count(1, nbox, 1, nmodes, 1, nrbins);
  [[maybe_unused]] A2<double> interc(1, nbox, 1, nrbins);
  [[maybe_unused]] double interb = uninit_value<double>();
  [[maybe_unused]] A1<double> veldr_ms(1, nrbins);
  [[maybe_unused]] A1<double> veldr_cms(1, nrbins);
  [[maybe_unused]] A1<double> rndpdiam_cm(1, nrbins);
  [[maybe_unused]] A1<double> rndpdiam_mm(1, nrbins);
  [[maybe_unused]] A1<double> rndpdiam_m(1, nrbins);
  [[maybe_unused]] A2<double> ndrain(1, nbox, 1, nrbins);
  [[maybe_unused]] A1<double> nrainmax(1, nbox);
  [[maybe_unused]] A2<double> rscav_snow(1, nbox, 1, nmodes);
  [[maybe_unused]] A2<double> rscav_snowh(1, nbox, 1, nmodes);
  [[maybe_unused]] A1<double> asnow(1, nmodes);
  [[maybe_unused]] A1<double> totrain(1, nbox);
  [[maybe_unused]] A1<double> totsnow(1, nbox);
  [[maybe_unused]] A1<double> totppn(1, nbox);
  [[maybe_unused]] A2<double> allrain(1, 2, 1, nbox);
  [[maybe_unused]] A2<double> allsnow(1, 2, 1, nbox);
  [[maybe_unused]] A3<double> allscavcoeff(1, 2, 1, nbox, 1, nmodes);
  [[maybe_unused]] A3<double> allrscav_snow(1, 2, 1, nbox, 1, nmodes);
  [[maybe_unused]] A1<double> allfrac(1, 2);
  [[maybe_unused]] double deln = uninit_value<double>();
  [[maybe_unused]] double deln1 = uninit_value<double>();
  [[maybe_unused]] double deln2 = uninit_value<double>();
  [[maybe_unused]] double deln3 = uninit_value<double>();
  [[maybe_unused]] double deln4 = uninit_value<double>();
  [[maybe_unused]] A1<double> dm(1, glomap_variables.ncp);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  allfrac(1) = fc;
  allfrac(2) = fd;
  component = glomap_variables.component.view();
  mode = glomap_variables.mode.view();
  ncp = &glomap_variables.ncp;
  num_eps = glomap_variables.num_eps.view();
  if (l_dust_mp_slinn_impc_scav) {
    topmode = mode_ait_insol;
  } else {
    topmode = nmodes;
  }
  if (glomap_config.l_fix_ukca_impscav) {
    { const int _e1 = nbox;
    for (jl = 1; jl <= _e1; ++jl) {
      totrain(jl) = (((crain(jl) * 3600.0)) + ((drain(jl) * 3600.0)));
      totsnow(jl) = (((csnow(jl) * 3600.0)) + ((dsnow(jl) * 3600.0)));
      totppn(jl) = (totrain(jl) + totsnow(jl));
      allrain(1, jl) = ((crain(jl) * 3600.0) / allfrac(1));
      allrain(2, jl) = ((drain(jl) * 3600.0) / allfrac(2));
      allsnow(1, jl) = ((csnow(jl) * 3600.0) / allfrac(1));
      allsnow(2, jl) = ((dsnow(jl) * 3600.0) / allfrac(2));
    } }
    jvr = 0;
    { const int _e2 = 16; const int _s3 = 2;
    for (irow = 4; _s3 > 0 ? irow <= _e2 : irow >= _e2; irow += _s3) {
      jvr = (jvr + 1);
      rndpdiam_cm(jvr) = ((raddrop(irow) * 2.0) / 10000.0);
      rndpdiam_mm(jvr) = (rndpdiam_cm(jvr) * 10.0);
      rndpdiam_m(jvr) = (rndpdiam_mm(jvr) / 1000.0);
    } }
    for (int _i6 = 1; _i6 <= nrbins; ++_i6)
      for (int _i5 = 1; _i5 <= nmodes; ++_i5)
        for (int _i4 = 1; _i4 <= nbox; ++_i4)
          scavcoeff_count(_i4, _i5, _i6) = 0.0;
    for (int _i8 = 1; _i8 <= nmodes; ++_i8)
      for (int _i7 = 1; _i7 <= nbox; ++_i7)
        scavcoeff(_i7, _i8) = 0.0;
    for (int _i11 = 1; _i11 <= nmodes; ++_i11)
      for (int _i10 = 1; _i10 <= nbox; ++_i10)
        for (int _i9 = 1; _i9 <= 2; ++_i9)
          allscavcoeff(_i9, _i10, _i11) = 0.0;
    for (int _i14 = 1; _i14 <= nmodes; ++_i14)
      for (int _i13 = 1; _i13 <= nbox; ++_i13)
        for (int _i12 = 1; _i12 <= 2; ++_i12)
          allrscav_snow(_i12, _i13, _i14) = 0.0;
    for (int _i16 = 1; _i16 <= nmodes; ++_i16)
      for (int _i15 = 1; _i15 <= nbox; ++_i15)
        countcoll(_i15, _i16) = 0;
    for (int _i18 = 1; _i18 <= nrbins; ++_i18)
      for (int _i17 = 1; _i17 <= nbox; ++_i17)
        interzz(_i17, _i18) = 0.0;
    { const int _e19 = topmode;
    for (imode = 1; imode <= _e19; ++imode) {
      if (mode(imode)) {
        { const int _e20 = nbox;
        for (jl = 1; jl <= _e20; ++jl) {
          if ((totrain(jl) > 0.0)) {
            if (((0.5 * wetdp(jl, imode)) < 0.001e-6)) {
              countcoll(jl, imode) = 1;
            } else if (((0.5 * wetdp(jl, imode)) > 9.0e-6)) {
              countcoll(jl, imode) = 10;
            } else {
              factor = 0.457;
              r1 = 0.001;
              interb = (((((0.5 * wetdp(jl, imode)) * 1.0e6)) / r1));
              countcoll(jl, imode) = static_cast<int>((((std::log(interb) / factor)) + 1.0));
            }
          }
        } }
      }
    } }
    { const int _e21 = nrbins;
    for (jvr = 1; jvr <= _e21; ++jvr) {
      if ((rndpdiam_cm(jvr) <= 0.10)) {
        veldr_cms(jvr) = (4055.0 * rndpdiam_cm(jvr));
      } else if ((rndpdiam_cm(jvr) > 0.10)) {
        veldr_cms(jvr) = (13000.0 * (frpow(rndpdiam_m(jvr), 0.5)));
      }
      veldr_ms(jvr) = (veldr_cms(jvr) / 100.0);
    } }
    { const int _e22 = 2;
    for (iprecip = 1; iprecip <= _e22; ++iprecip) {
      { const int _e23 = nbox;
      for (jl = 1; jl <= _e23; ++jl) {
        if ((allrain(iprecip, jl) > 0.0)) {
          { const int _e24 = nrbins;
          for (jvr = 1; jvr <= _e24; ++jvr) {
            nrainmax(jl) = (7000.0 * frpow(allrain(iprecip, jl), 0.37));
            interc(jl, jvr) = ((3.8 * frpow(allrain(iprecip, jl), ((-0.14)))) * rndpdiam_mm(jvr));
            ndrain(jl, jvr) = (((nrainmax(jl) * rndpdiam_mm(jvr)) * 0.924) * std::exp((-interc(jl, jvr))));
            interzz(jl, jvr) = (((pi / 4.0)) * (((((rndpdiam_m(jvr) * rndpdiam_m(jvr))) * veldr_ms(jvr)) * ndrain(jl, jvr))));
          } }
        }
      } }
      { const int _e25 = nbox;
      for (jl = 1; jl <= _e25; ++jl) {
        if ((allrain(iprecip, jl) > 0.0)) {
          { const int _e26 = topmode;
          for (imode = 1; imode <= _e26; ++imode) {
            if (mode(imode)) {
              if ((nd(jl, imode) > num_eps(imode))) {
                { const int _e27 = nrbins;
                for (jvr = 1; jvr <= _e27; ++jvr) {
                  irow = (((jvr * 2)) + 2);
                  icoll = countcoll(jl, imode);
                  if ((countcoll(jl, imode) == 0)) icoll = 1;
                  scav(jl, imode, jvr) = (colleff4(icoll, irow) * interzz(jl, jvr));
                  if ((jvr == 1)) {
                    scavcoeff_count(jl, imode, jvr) = scav(jl, imode, jvr);
                  }
                  if ((jvr > 1)) {
                    scavcoeff_count(jl, imode, jvr) = (scavcoeff_count(jl, imode, (jvr - 1)) + scav(jl, imode, jvr));
                  }
                  if ((jvr == nrbins)) {
                    allscavcoeff(iprecip, jl, imode) = scavcoeff_count(jl, imode, jvr);
                  }
                } }
              }
            }
          } }
        }
        if ((totsnow(jl) > 0.0)) {
          asnow((1 + 0)) = 0.014;
          asnow((1 + 1)) = 0.014;
          asnow((1 + 2)) = 0.014;
          asnow((1 + 3)) = 0.10;
          asnow((1 + 4)) = 0.014;
          asnow((1 + 5)) = 0.014;
          asnow((1 + 6)) = 0.10;
          asnow((1 + 7)) = 0.50;
          { const int _e29 = nmodes;
          for (imode = 1; imode <= _e29; ++imode) {
            if (mode(imode)) {
              if ((nd(jl, imode) > num_eps(imode))) {
                allrscav_snow(iprecip, jl, imode) = (((asnow(imode) * frpow(allsnow(iprecip, jl), bsnow))) / 3600.0);
              }
            }
          } }
        }
      } }
    } }
    { const int _e30 = nbox;
    for (jl = 1; jl <= _e30; ++jl) {
      if ((totppn(jl) > 0.0)) {
        { const int _e31 = nmodes;
        for (imode = 1; imode <= _e31; ++imode) {
          if (mode(imode)) {
            if ((nd(jl, imode) > num_eps(imode))) {
              if ((crain(jl) > 0.0)) {
                deln1 = ((allfrac(1) * nd(jl, imode)) * ((1.0 - std::exp((-(allscavcoeff(1, jl, imode) * dtc))))));
                nd(jl, imode) = (nd(jl, imode) - deln1);
                if ((nd(jl, imode) < 0.0)) nd(jl, imode) = 0.0;
              } else {
                deln1 = 0.0;
              }
              if ((drain(jl) > 0.0)) {
                deln2 = ((allfrac(2) * nd(jl, imode)) * ((1.0 - std::exp((-(allscavcoeff(2, jl, imode) * dtc))))));
                nd(jl, imode) = (nd(jl, imode) - deln2);
                if ((nd(jl, imode) < 0.0)) nd(jl, imode) = 0.0;
              } else {
                deln2 = 0.0;
              }
              if ((csnow(jl) > 0.0)) {
                deln3 = ((allfrac(1) * nd(jl, imode)) * ((1.0 - std::exp((-(allrscav_snow(1, jl, imode) * dtc))))));
                nd(jl, imode) = (nd(jl, imode) - deln3);
                if ((nd(jl, imode) < 0.0)) nd(jl, imode) = 0.0;
              } else {
                deln3 = 0.0;
              }
              if ((dsnow(jl) > 0.0)) {
                deln4 = ((allfrac(2) * nd(jl, imode)) * ((1.0 - std::exp((-(allrscav_snow(2, jl, imode) * dtc))))));
                nd(jl, imode) = (nd(jl, imode) - deln4);
                if ((nd(jl, imode) < 0.0)) nd(jl, imode) = 0.0;
              } else {
                deln4 = 0.0;
              }
              deln = (((deln1 + deln2) + deln3) + deln4);
              for (int _i32 = 1; _i32 <= glomap_variables.ncp; ++_i32)
                dm(_i32) = 0.0;
              { const int _e33 = (*ncp);
              for (icp = 1; icp <= _e33; ++icp) {
                if (component(imode, icp)) {
                  dm(icp) = (deln * md(jl, imode, icp));
                }
              } }
              { const int _e34 = (*ncp);
              for (icp = 1; icp <= _e34; ++icp) {
                if (component(imode, icp)) {
                  if ((icp == cp_su)) {
                    if ((((imode == mode_nuc_sol)) && ((nmasimscsunucsol > 0)))) bud_aer_mas(jl, nmasimscsunucsol) = (bud_aer_mas(jl, nmasimscsunucsol) + dm(icp));
                    if ((((imode == mode_ait_sol)) && ((nmasimscsuaitsol > 0)))) bud_aer_mas(jl, nmasimscsuaitsol) = (bud_aer_mas(jl, nmasimscsuaitsol) + dm(icp));
                    if ((((imode == mode_acc_sol)) && ((nmasimscsuaccsol > 0)))) bud_aer_mas(jl, nmasimscsuaccsol) = (bud_aer_mas(jl, nmasimscsuaccsol) + dm(icp));
                    if ((((imode == mode_cor_sol)) && ((nmasimscsucorsol > 0)))) bud_aer_mas(jl, nmasimscsucorsol) = (bud_aer_mas(jl, nmasimscsucorsol) + dm(icp));
                  }
                  if ((icp == cp_bc)) {
                    if ((((imode == mode_ait_sol)) && ((nmasimscbcaitsol > 0)))) bud_aer_mas(jl, nmasimscbcaitsol) = (bud_aer_mas(jl, nmasimscbcaitsol) + dm(icp));
                    if ((((imode == mode_acc_sol)) && ((nmasimscbcaccsol > 0)))) bud_aer_mas(jl, nmasimscbcaccsol) = (bud_aer_mas(jl, nmasimscbcaccsol) + dm(icp));
                    if ((((imode == mode_cor_sol)) && ((nmasimscbccorsol > 0)))) bud_aer_mas(jl, nmasimscbccorsol) = (bud_aer_mas(jl, nmasimscbccorsol) + dm(icp));
                    if ((((imode == mode_ait_insol)) && ((nmasimscbcaitins > 0)))) bud_aer_mas(jl, nmasimscbcaitins) = (bud_aer_mas(jl, nmasimscbcaitins) + dm(icp));
                  }
                  if ((icp == cp_oc)) {
                    if ((((imode == mode_nuc_sol)) && ((nmasimscocnucsol > 0)))) bud_aer_mas(jl, nmasimscocnucsol) = (bud_aer_mas(jl, nmasimscocnucsol) + dm(icp));
                    if ((((imode == mode_ait_sol)) && ((nmasimscocaitsol > 0)))) bud_aer_mas(jl, nmasimscocaitsol) = (bud_aer_mas(jl, nmasimscocaitsol) + dm(icp));
                    if ((((imode == mode_acc_sol)) && ((nmasimscocaccsol > 0)))) bud_aer_mas(jl, nmasimscocaccsol) = (bud_aer_mas(jl, nmasimscocaccsol) + dm(icp));
                    if ((((imode == mode_cor_sol)) && ((nmasimscoccorsol > 0)))) bud_aer_mas(jl, nmasimscoccorsol) = (bud_aer_mas(jl, nmasimscoccorsol) + dm(icp));
                    if ((((imode == mode_ait_insol)) && ((nmasimscocaitins > 0)))) bud_aer_mas(jl, nmasimscocaitins) = (bud_aer_mas(jl, nmasimscocaitins) + dm(icp));
                  }
                  if ((icp == cp_cl)) {
                    if ((((imode == mode_acc_sol)) && ((nmasimscssaccsol > 0)))) bud_aer_mas(jl, nmasimscssaccsol) = (bud_aer_mas(jl, nmasimscssaccsol) + dm(icp));
                    if ((((imode == mode_cor_sol)) && ((nmasimscsscorsol > 0)))) bud_aer_mas(jl, nmasimscsscorsol) = (bud_aer_mas(jl, nmasimscsscorsol) + dm(icp));
                  }
                  if ((icp == cp_so)) {
                    throw std::runtime_error("ukca_impc_scav: lines 825-836 not ported (not run in the BOMEX reference)");
                  }
                  if ((icp == cp_du)) {
                    if ((((imode == mode_acc_sol)) && ((nmasimscduaccsol > 0)))) bud_aer_mas(jl, nmasimscduaccsol) = (bud_aer_mas(jl, nmasimscduaccsol) + dm(icp));
                    if ((((imode == mode_cor_sol)) && ((nmasimscducorsol > 0)))) bud_aer_mas(jl, nmasimscducorsol) = (bud_aer_mas(jl, nmasimscducorsol) + dm(icp));
                    if ((((imode == mode_acc_insol)) && ((nmasimscduaccins > 0)))) bud_aer_mas(jl, nmasimscduaccins) = (bud_aer_mas(jl, nmasimscduaccins) + dm(icp));
                    if ((((imode == mode_cor_insol)) && ((nmasimscducorins > 0)))) bud_aer_mas(jl, nmasimscducorins) = (bud_aer_mas(jl, nmasimscducorins) + dm(icp));
                    if ((((imode == mode_sup_insol)) && ((nmasimscdusupins > 0)))) bud_aer_mas(jl, nmasimscdusupins) = (bud_aer_mas(jl, nmasimscdusupins) + dm(icp));
                  }
                  if ((icp == cp_no3)) {
                    throw std::runtime_error("ukca_impc_scav: lines 856-864 not ported (not run in the BOMEX reference)");
                  }
                  if ((icp == cp_nn)) {
                    throw std::runtime_error("ukca_impc_scav: lines 867-872 not ported (not run in the BOMEX reference)");
                  }
                  if ((icp == cp_nh4)) {
                    throw std::runtime_error("ukca_impc_scav: lines 875-883 not ported (not run in the BOMEX reference)");
                  }
                  if ((icp == cp_mp)) {
                    throw std::runtime_error("ukca_impc_scav: lines 886-906 not ported (not run in the BOMEX reference)");
                  }
                }
              } }
            }
          }
        } }
      }
    } }
  } else {
    throw std::runtime_error("ukca_impc_scav: lines 926-1283 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics::uk
