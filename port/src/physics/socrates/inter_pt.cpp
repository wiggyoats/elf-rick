// inter_pt (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/inter_pt.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

// inter_pt (inter_pt.f90 lines 31-328)
void inter_pt(int nd_profile, int nd_layer, int n_profile, int n_layer, double* gas_mix_ratio_p, double* p_p, double* t_p, double* fac00_p, double* fac01_p, double* fac10_p, double* fac11_p, double* fac00c_p, double* fac01c_p, double* fac10c_p, double* fac11c_p, double* facc00_p, double* facc01_p, int* jp_p, int* jph2oc_p, int* jt_p, int* jtt_p, int* jto2c_p, int* jtswo3_p) {
  Fa<double, 2> gas_mix_ratio(gas_mix_ratio_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> p(p_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> t(t_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> fac00(fac00_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> fac01(fac01_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> fac10(fac10_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> fac11(fac11_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> fac00c(fac00c_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> fac01c(fac01c_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> fac10c(fac10c_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> fac11c(fac11c_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> facc00(facc00_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> facc01(facc01_p, 1, nd_profile, 1, nd_layer);
  Fa<int, 2> jp(jp_p, 1, nd_profile, 1, nd_layer);
  Fa<int, 2> jph2oc(jph2oc_p, 1, nd_profile, 1, nd_layer);
  Fa<int, 2> jt(jt_p, 1, nd_profile, 1, nd_layer);
  Fa<int, 2> jtt(jtt_p, 1, nd_profile, 1, nd_layer);
  Fa<int, 2> jto2c(jto2c_p, 1, nd_profile, 1, nd_layer);
  Fa<int, 2> jtswo3(jtswo3_p, 1, nd_profile, 1, nd_layer);
  constexpr double dt = (1.0 / 15);
  constexpr double dtc = 0.02;
  constexpr double dtswo3 = (1.0 / 35);
  constexpr double dwvp = 0.4;
  constexpr double ratio_air_h2o = 1.60777e-02;
  static const double t_ref_data[] = {1.8434e+02, 1.9934e+02, 2.1434e+02, 2.2934e+02, 2.4434e+02, 1.8466e+02, 1.9966e+02, 2.1466e+02, 2.2966e+02, 2.4466e+02, 1.8498e+02, 1.9998e+02, 2.1498e+02, 2.2998e+02, 2.4498e+02, 1.8530e+02, 2.0030e+02, 2.1530e+02, 2.3030e+02, 2.4530e+02, 1.8563e+02, 2.0063e+02, 2.1563e+02, 2.3063e+02, 2.4563e+02, 1.8595e+02, 2.0095e+02, 2.1595e+02, 2.3095e+02, 2.4595e+02, 1.8627e+02, 2.0127e+02, 2.1627e+02, 2.3127e+02, 2.4627e+02, 1.8661e+02, 2.0161e+02, 2.1661e+02, 2.3161e+02, 2.4661e+02, 1.8703e+02, 2.0203e+02, 2.1703e+02, 2.3203e+02, 2.4703e+02, 1.8805e+02, 2.0305e+02, 2.1805e+02, 2.3305e+02, 2.4805e+02, 1.9045e+02, 2.0545e+02, 2.2045e+02, 2.3545e+02, 2.5045e+02, 1.9409e+02, 2.0909e+02, 2.2409e+02, 2.3909e+02, 2.5409e+02, 1.9809e+02, 2.1309e+02, 2.2809e+02, 2.4309e+02, 2.5809e+02, 2.0222e+02, 2.1722e+02, 2.3222e+02, 2.4722e+02, 2.6222e+02, 2.0646e+02, 2.2146e+02, 2.3646e+02, 2.5146e+02, 2.6646e+02, 2.1068e+02, 2.2568e+02, 2.4068e+02, 2.5568e+02, 2.7068e+02, 2.1503e+02, 2.3003e+02, 2.4503e+02, 2.6003e+02, 2.7503e+02, 2.1949e+02, 2.3449e+02, 2.4949e+02, 2.6449e+02, 2.7949e+02, 2.2397e+02, 2.3897e+02, 2.5397e+02, 2.6897e+02, 2.8397e+02, 2.2852e+02, 2.4352e+02, 2.5852e+02, 2.7352e+02, 2.8852e+02, 2.3320e+02, 2.4820e+02, 2.6320e+02, 2.7820e+02, 2.9320e+02, 2.3790e+02, 2.5290e+02, 2.6790e+02, 2.8290e+02, 2.9790e+02, 2.4242e+02, 2.5742e+02, 2.7242e+02, 2.8742e+02, 3.0242e+02, 2.4552e+02, 2.6052e+02, 2.7552e+02, 2.9052e+02, 3.0552e+02, 2.4532e+02, 2.6032e+02, 2.7532e+02, 2.9032e+02, 3.0532e+02, 2.4288e+02, 2.5788e+02, 2.7288e+02, 2.8788e+02, 3.0288e+02, 2.3956e+02, 2.5456e+02, 2.6956e+02, 2.8456e+02, 2.9956e+02, 2.3580e+02, 2.5080e+02, 2.6580e+02, 2.8080e+02, 2.9580e+02, 2.3198e+02, 2.4698e+02, 2.6198e+02, 2.7698e+02, 2.9198e+02, 2.2816e+02, 2.4316e+02, 2.5816e+02, 2.7316e+02, 2.8816e+02, 2.2434e+02, 2.3934e+02, 2.5434e+02, 2.6934e+02, 2.8434e+02, 2.2063e+02, 2.3563e+02, 2.5063e+02, 2.6563e+02, 2.8063e+02, 2.1712e+02, 2.3212e+02, 2.4712e+02, 2.6212e+02, 2.7712e+02, 2.1381e+02, 2.2881e+02, 2.4381e+02, 2.5881e+02, 2.7381e+02, 2.1062e+02, 2.2562e+02, 2.4062e+02, 2.5562e+02, 2.7062e+02, 2.0754e+02, 2.2254e+02, 2.3754e+02, 2.5254e+02, 2.6754e+02, 2.0447e+02, 2.1947e+02, 2.3447e+02, 2.4947e+02, 2.6447e+02, 2.0141e+02, 2.1641e+02, 2.3141e+02, 2.4641e+02, 2.6141e+02, 1.9852e+02, 2.1352e+02, 2.2852e+02, 2.4352e+02, 2.5852e+02, 1.9594e+02, 2.1094e+02, 2.2594e+02, 2.4094e+02, 2.5594e+02, 1.9391e+02, 2.0891e+02, 2.2391e+02, 2.3891e+02, 2.5391e+02, 1.9226e+02, 2.0726e+02, 2.2226e+02, 2.3726e+02, 2.5226e+02, 1.9070e+02, 2.0570e+02, 2.2070e+02, 2.3570e+02, 2.5070e+02, 1.8913e+02, 2.0413e+02, 2.1913e+02, 2.3413e+02, 2.4913e+02, 1.8760e+02, 2.0260e+02, 2.1760e+02, 2.3260e+02, 2.4760e+02, 1.8635e+02, 2.0135e+02, 2.1635e+02, 2.3135e+02, 2.4635e+02, 1.8581e+02, 2.0081e+02, 2.1581e+02, 2.3081e+02, 2.4581e+02, 1.8575e+02, 2.0075e+02, 2.1575e+02, 2.3075e+02, 2.4575e+02, 1.8580e+02, 2.0080e+02, 2.1580e+02, 2.3080e+02, 2.4580e+02, 1.8710e+02, 2.0210e+02, 2.1710e+02, 2.3210e+02, 2.4710e+02, 1.9321e+02, 2.0821e+02, 2.2321e+02, 2.3821e+02, 2.5321e+02, 2.0187e+02, 2.1687e+02, 2.3187e+02, 2.4687e+02, 2.6187e+02, 2.1090e+02, 2.2590e+02, 2.4090e+02, 2.5590e+02, 2.7090e+02, 2.2025e+02, 2.3525e+02, 2.5025e+02, 2.6525e+02, 2.8025e+02, 2.2974e+02, 2.4474e+02, 2.5974e+02, 2.7474e+02, 2.8974e+02, 2.3916e+02, 2.5416e+02, 2.6916e+02, 2.8416e+02, 2.9916e+02, 2.4880e+02, 2.6380e+02, 2.7880e+02, 2.9380e+02, 3.0880e+02, 2.5827e+02, 2.7327e+02, 2.8827e+02, 3.0327e+02, 3.1827e+02, 2.6400e+02, 2.7900e+02, 2.9400e+02, 3.0900e+02, 3.2400e+02}; [[maybe_unused]] const Fa<double, 2> t_ref = Fa<double, 2>(const_cast<double*>(t_ref_data), 1, 59, 1, 5);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "INTER_PT";
  [[maybe_unused]] int jp1 = uninit_value<int>();
  [[maybe_unused]] Fal<double, 2> facswoz00; facswoz00.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> facswoz01; facswoz01.allocate(1, nd_profile, 1, nd_layer);
  static double p_reflog_data[] = {(-4.64000e+00), (-4.44000e+00), (-4.24000e+00), (-4.04000e+00), (-3.84000e+00), (-3.64000e+00), (-3.44000e+00), (-3.24000e+00), (-3.04000e+00), (-2.84000e+00), (-2.64000e+00), (-2.44000e+00), (-2.24000e+00), (-2.04000e+00), (-1.84000e+00), (-1.64000e+00), (-1.44000e+00), (-1.24000e+00), (-1.04000e+00), (-8.40001e-01), (-6.40001e-01), (-4.40001e-01), (-2.40000e-01), (-4.00004e-02), 1.59999e-01, 3.60000e-01, 5.59999e-01, 7.60002e-01, 9.60001e-01, 1.16000e+00, 1.36000e+00, 1.56000e+00, 1.76000e+00, 1.96000e+00, 2.16000e+00, 2.36000e+00, 2.56000e+00, 2.76000e+00, 2.96000e+00, 3.16000e+00, 3.36000e+00, 3.56000e+00, 3.76000e+00, 3.96000e+00, 4.16000e+00, 4.36000e+00, 4.56000e+00, 4.76000e+00, 4.96000e+00, 5.16000e+00, 5.36000e+00, 5.56000e+00, 5.76000e+00, 5.96000e+00, 6.16000e+00, 6.36000e+00, 6.56000e+00, 6.76000e+00, 6.96000e+00}; [[maybe_unused]] Fa<double, 1> p_reflog(p_reflog_data, 1, 59);
  static double t_refc_data[] = {200.0, 250.0, 300.0}; [[maybe_unused]] Fa<double, 1> t_refc(t_refc_data, 1, 3);
  static double t_ref_swo3_data[] = {180.0, 215.0, 250.0, 285.0, 320}; [[maybe_unused]] Fa<double, 1> t_ref_swo3(t_ref_swo3_data, 1, 5);
  static double wvp_ref_data[] = {0.005, 2.5, 5.0, 7.5, 10.0, 12.5, 15.0, 17.5, 20.0, 22.5, 25.0, 27.5, 30.0, 32.5, 35.0, 37.5, 40.0, 42.5, 45.0, 47.5, 50.0}; [[maybe_unused]] Fa<double, 1> wvp_ref(wvp_ref_data, 1, 21);
  [[maybe_unused]] double fp = uninit_value<double>();
  [[maybe_unused]] double fph2oc = uninit_value<double>();
  [[maybe_unused]] double ft = uninit_value<double>();
  [[maybe_unused]] double ft1 = uninit_value<double>();
  [[maybe_unused]] double compfp = uninit_value<double>();
  [[maybe_unused]] double compft = uninit_value<double>();
  [[maybe_unused]] double plog = uninit_value<double>();
  [[maybe_unused]] double wvp = uninit_value<double>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = n_layer;
  for (i = 1; i <= _e1; ++i) {
    { const int _e2 = n_profile;
    for (l = 1; l <= _e2; ++l) {
      jto2c(l, i) = static_cast<int>((1.0 + (dtc * ((t(l, i) - 200.0)))));
      jto2c(l, i) = std::min<int>(2, std::max<int>(1, jto2c(l, i)));
      facc00(l, i) = (dtc * ((t_refc((jto2c(l, i) + 1)) - t(l, i))));
      facc01(l, i) = (1.0 - facc00(l, i));
      jtswo3(l, i) = static_cast<int>((1.0 + (dtswo3 * ((t(l, i) - 180.0)))));
      jtswo3(l, i) = std::min<int>(4, std::max<int>(1, jtswo3(l, i)));
      facswoz00(l, i) = (dtswo3 * ((t_ref_swo3((jtswo3(l, i) + 1)) - t(l, i))));
      facswoz01(l, i) = (1.0 - facswoz00(l, i));
    } }
    { const int _e3 = n_profile;
    for (l = 1; l <= _e3; ++l) {
      plog = std::log((p(l, i) / 100.0));
      jp(l, i) = static_cast<int>((24 + (5 * ((plog + 0.04)))));
      jp(l, i) = std::max<int>(1, std::min<int>(58, jp(l, i)));
      jp1 = (jp(l, i) + 1);
      fp = (5.0 * ((p_reflog(jp1) - plog)));
      wvp = ((ratio_air_h2o * p(l, i)) * gas_mix_ratio(l, i));
      jph2oc(l, i) = static_cast<int>((1 + (dwvp * wvp)));
      jph2oc(l, i) = std::max<int>(1, std::min<int>(20, jph2oc(l, i)));
      fph2oc = (dwvp * ((wvp_ref((jph2oc(l, i) + 1)) - wvp)));
      jt(l, i) = static_cast<int>((3.0 + (dt * ((t(l, i) - t_ref(jp(l, i), 3))))));
      jt(l, i) = std::max<int>(1, std::min<int>(4, jt(l, i)));
      ft = (dt * ((t_ref(jp(l, i), (jt(l, i) + 1)) - t(l, i))));
      jtt(l, i) = static_cast<int>((3.0 + (dt * ((t(l, i) - t_ref(jp1, 3))))));
      jtt(l, i) = std::max<int>(1, std::min<int>(4, jtt(l, i)));
      ft1 = (dt * ((t_ref(jp1, (jtt(l, i) + 1)) - t(l, i))));
      compfp = (1.0 - fp);
      compft = (1.0 - ft);
      fac00(l, i) = (fp * ft);
      fac10(l, i) = (compfp * ft1);
      fac01(l, i) = (fp * compft);
      fac11(l, i) = (compfp * ((1.0 - ft1)));
      fac00c(l, i) = (fph2oc * facswoz00(l, i));
      fac10c(l, i) = (((1.0 - fph2oc)) * facswoz00(l, i));
      fac01c(l, i) = (fph2oc * facswoz01(l, i));
      fac11c(l, i) = (((1.0 - fph2oc)) * ((1.0 - facswoz00(l, i))));
    } }
  } }
}

}  // namespace lfric::physics
