// socrates_cloud_gen (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/socrates_cloud_gen.hpp"

#include <cmath>
#include <cstdlib>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

namespace {
constexpr int m = 86436;
constexpr int a = 1093;
constexpr int c = 18257;
}  // namespace

// cloud_gen (socrates_cloud_gen.f90 lines 65-489)
void cloud_gen(int nd_layer, int cloud_top, int n_layer, int nd_profile, int il1, int il2, int n_subcol, int n1, int n2, int ipph, int ioverlap, int* rand_seed_p, double* rlc_cf_p, double* rlc_cw_p, double* sigma_qcw_p, double* avg_cf_p, double* c_cloud_p, double* c_ratio_p, double* zf_p, double* xcw_p, int* n_subcol_cld_p, double* c_sub_p) {
  Fa<int, 1> rand_seed(rand_seed_p, 1, nd_profile);
  Fa<double, 2> rlc_cf(rlc_cf_p, 1, nd_profile, cloud_top, nd_layer);
  Fa<double, 2> rlc_cw(rlc_cw_p, 1, nd_profile, cloud_top, nd_layer);
  Fa<double, 2> sigma_qcw(sigma_qcw_p, 1, nd_profile, cloud_top, nd_layer);
  Fa<double, 2> avg_cf(avg_cf_p, 1, nd_profile, cloud_top, nd_layer);
  Fa<double, 2> c_cloud(c_cloud_p, 1, nd_profile, cloud_top, nd_layer);
  Fa<double, 2> c_ratio(c_ratio_p, 1, nd_profile, cloud_top, nd_layer);
  Fa<double, 2> zf(zf_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> xcw(xcw_p, 1, n1, 1, n2);
  Fa<int, 1> n_subcol_cld(n_subcol_cld_p, 1, nd_profile);
  Fa<double, 3> c_sub(c_sub_p, 1, nd_profile, cloud_top, nd_layer, 1, n_subcol);
  const std::string routinename = "CLOUD_GEN";
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  constexpr int rand_seed_max = (((2147483647 - c)) / a);
  constexpr double rm = (1.0 / static_cast<double>(m));
  [[maybe_unused]] Fal<double, 2> ls_ratio; ls_ratio.allocate(1, nd_profile, cloud_top, nd_layer);
  [[maybe_unused]] Fal<double, 2> sigma_ccw; sigma_ccw.allocate(1, nd_profile, cloud_top, nd_layer);
  [[maybe_unused]] Fal<int, 1> int_x; int_x.allocate(1, nd_profile);
  [[maybe_unused]] Fal<int, 1> int_y; int_y.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> x; x.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> y; y.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> x1; x1.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> y1; y1.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 2> alpha; alpha.allocate(1, nd_profile, 0, nd_layer);
  [[maybe_unused]] Fal<double, 2> rcorr; rcorr.allocate(1, nd_profile, 0, nd_layer);
  [[maybe_unused]] Fal<int, 2> rand_seed_x; rand_seed_x.allocate(il1, il2, 1, n_subcol);
  [[maybe_unused]] Fal<int, 2> rand_seed_y; rand_seed_y.allocate(il1, il2, 1, n_subcol);
  [[maybe_unused]] Fal<int, 1> random_dummy; random_dummy.allocate(il1, il2);
  [[maybe_unused]] Fal<int, 1> i_loc; i_loc.allocate(1, nd_profile);
  [[maybe_unused]] Fal<lg, 1> l_cld; l_cld.allocate(1, nd_profile);
  [[maybe_unused]] int il = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int k_top = uninit_value<int>();
  [[maybe_unused]] int k_base = uninit_value<int>();
  [[maybe_unused]] int ind1 = uninit_value<int>();
  [[maybe_unused]] int ind2 = uninit_value<int>();
  [[maybe_unused]] int errorstatus = uninit_value<int>();
  [[maybe_unused]] double rind1 = uninit_value<double>();
  [[maybe_unused]] double rind2 = uninit_value<double>();
  [[maybe_unused]] double zcw = uninit_value<double>();
  [[maybe_unused]] lg l_top = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_bot = 1;  // uninitialised logicals are .true. in the reference build
  std::string cmessage(80, ' ');
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  [[maybe_unused]] int temp = uninit_value<int>();
  static double cut = std::numeric_limits<double>::epsilon();
  { const int _e1 = il2;
  for (il = il1; il <= _e1; ++il) {
    random_dummy(il) = (std::abs(rand_seed(il)) % rand_seed_max);  // modulo of non-negative integers
  } }
  { const int _e2 = n_subcol;
  for (i = 1; i <= _e2; ++i) {
    { const int _e3 = il2;
    for (il = il1; il <= _e3; ++il) {
      temp = ((random_dummy(il) * a) + c);
      random_dummy(il) = (temp - (static_cast<int>((static_cast<double>(temp) * rm)) * m));
    } }
  } }
  { const int _e4 = n_subcol;
  for (i = 1; i <= _e4; ++i) {
    { const int _e5 = il2;
    for (il = il1; il <= _e5; ++il) {
      temp = ((random_dummy(il) * a) + c);
      random_dummy(il) = (temp - (static_cast<int>((static_cast<double>(temp) * rm)) * m));
      rand_seed_x(il, i) = random_dummy(il);
    } }
  } }
  { const int _e6 = n_subcol;
  for (i = 1; i <= _e6; ++i) {
    { const int _e7 = il2;
    for (il = il1; il <= _e7; ++il) {
      temp = ((random_dummy(il) * a) + c);
      random_dummy(il) = (temp - (static_cast<int>((static_cast<double>(temp) * rm)) * m));
      rand_seed_y(il, i) = random_dummy(il);
    } }
  } }
  {
    const auto _l23 = fview(ls_ratio);
    const auto _v15 = fview(c_cloud);
    const auto _v16 = fview(c_cloud);
    const auto _v17 = fview(avg_cf);
    const auto _v18 = fview(avg_cf);
    const auto _v19 = fview(c_ratio);
    const auto _v20 = fview(c_cloud);
    const auto _v21 = fview(avg_cf);
    const auto _v22 = fview(c_cloud);
    for (int _i9 = 1; _i9 <= _l23.ext[1]; ++_i9)
      for (int _i8 = 1; _i8 <= _l23.ext[0]; ++_i8)
        if ((((_v15.at(_i8, _i9) > 0.0) && (_v16.at(_i8, _i9) < _v17.at(_i8, _i9))))) _l23.at(_i8, _i9) = (fmax2(0.0, ((_v18.at(_i8, _i9) - (_v19.at(_i8, _i9) * _v20.at(_i8, _i9))))) / ((_v21.at(_i8, _i9) - _v22.at(_i8, _i9))));
  }
  {
    const auto _l34 = fview(ls_ratio);
    const auto _v31 = fview(c_cloud);
    const auto _v32 = fview(c_cloud);
    const auto _v33 = fview(avg_cf);
    for (int _i25 = 1; _i25 <= _l34.ext[1]; ++_i25)
      for (int _i24 = 1; _i24 <= _l34.ext[0]; ++_i24)
        if ((true) && !(((_v31.at(_i24, _i25) > 0.0) && (_v32.at(_i24, _i25) < _v33.at(_i24, _i25))))) _l34.at(_i24, _i25) = 1.0;
  }
  {
    const auto _l43 = fview(sigma_ccw);
    const auto _v42 = fview(sigma_qcw);
    for (int _i36 = 1; _i36 <= _l43.ext[1]; ++_i36)
      for (int _i35 = 1; _i35 <= _l43.ext[0]; ++_i35)
        _l43.at(_i35, _i36) = _v42.at(_i35, _i36);
  }
  { const int _e44 = il2;
  for (il = il1; il <= _e44; ++il) {
    i_loc(il) = 1;
    l_cld(il) = false;
  } }
  {
    const auto _l52 = fview(c_sub.sec<3>(RG(il1, il2, 1), RG(c_sub.lbound(2), c_sub.ubound(2), 1), RG(c_sub.lbound(3), c_sub.ubound(3), 1)));
    for (int _i47 = 1; _i47 <= _l52.ext[2]; ++_i47)
      for (int _i46 = 1; _i46 <= _l52.ext[1]; ++_i46)
        for (int _i45 = 1; _i45 <= _l52.ext[0]; ++_i45)
          _l52.at(_i45, _i46, _i47) = 0.0;
  }
  l_top = false;
  k_top = 0;
  { const int _e53 = n_layer;
  for (k = cloud_top; k <= _e53; ++k) {
    { const int _e54 = il2;
    for (il = il1; il <= _e54; ++il) {
      k_top = k;
      if ((avg_cf(il, k) > cut)) l_top = true;
    } }
    if (l_top) break;
  } }
  if ((k_top == 0)) {
    return;
  }
  l_bot = false;
  k_base = 0;
  { const int _e55 = cloud_top; const int _s56 = (-1);
  for (k = n_layer; _s56 > 0 ? k <= _e55 : k >= _e55; k += _s56) {
    { const int _e57 = il2;
    for (il = il1; il <= _e57; ++il) {
      k_base = k;
      if ((avg_cf(il, k) >= cut)) l_bot = true;
    } }
    if (l_bot) break;
  } }
  { const auto _c58 = ioverlap;
  if (_c58 == 0) {
    { const int _e59 = n_subcol;
    for (i = 1; i <= _e59; ++i) {
      { const int _e60 = il2;
      for (il = il1; il <= _e60; ++il) {
        int_x(il) = rand_seed_x(il, i);
        int_y(il) = rand_seed_y(il, i);
      } }
      { const int _e61 = k_base;
      for (k = k_top; k <= _e61; ++k) {
        { const int _e62 = il2;
        for (il = il1; il <= _e62; ++il) {
          if ((avg_cf(il, k) > 0.0)) {
            temp = ((int_x(il) * a) + c);
            int_x(il) = (temp - (static_cast<int>((static_cast<double>(temp) * rm)) * m));
            x(il) = (static_cast<double>(int_x(il)) * rm);
            temp = ((int_y(il) * a) + c);
            int_y(il) = (temp - (static_cast<int>((static_cast<double>(temp) * rm)) * m));
            y(il) = (static_cast<double>(int_y(il)) * rm);
            if ((k == cloud_top)) {
              temp = ((int_x(il) * a) + c);
              int_x(il) = (temp - (static_cast<int>((static_cast<double>(temp) * rm)) * m));
              x(il) = (static_cast<double>(int_x(il)) * rm);
              temp = ((int_y(il) * a) + c);
              int_y(il) = (temp - (static_cast<int>((static_cast<double>(temp) * rm)) * m));
              y(il) = (static_cast<double>(int_y(il)) * rm);
            } else if ((x(il) < ((1.0 - avg_cf(il, (k - 1)))))) {
              temp = ((int_x(il) * a) + c);
              int_x(il) = (temp - (static_cast<int>((static_cast<double>(temp) * rm)) * m));
              x1(il) = (static_cast<double>(int_x(il)) * rm);
              temp = ((int_y(il) * a) + c);
              int_y(il) = (temp - (static_cast<int>((static_cast<double>(temp) * rm)) * m));
              y1(il) = (static_cast<double>(int_y(il)) * rm);
              x(il) = (x1(il) * ((1.0 - avg_cf(il, (k - 1)))));
              y(il) = y1(il);
            }
            if ((x(il) < avg_cf(il, k))) {
              if ((ipph == 0)) {
                zcw = 1.0;
              } else {
                rind1 = ((y(il) * ((n1 - 1))) + 1.0);
                ind1 = std::max<int>(1, std::min<int>(static_cast<int>(rind1), (n1 - 1)));
                rind1 = fmax2(0.0, fmin2((rind1 - static_cast<double>(ind1)), 1.0));
                rind2 = ((40.0 * sigma_qcw(il, k)) - 3.0);
                ind2 = std::max<int>(1, std::min<int>(static_cast<int>(rind2), (n2 - 1)));
                rind2 = fmax2(0.0, fmin2((rind2 - static_cast<double>(ind2)), 1.0));
                zcw = (((((((1.0 - rind1)) * ((1.0 - rind2))) * xcw(ind1, ind2)) + ((((1.0 - rind1)) * rind2) * xcw(ind1, (ind2 + 1)))) + ((rind1 * ((1.0 - rind2))) * xcw((ind1 + 1), ind2))) + ((rind1 * rind2) * xcw((ind1 + 1), (ind2 + 1))));
              }
              l_cld(il) = true;
              c_sub(il, k, i_loc(il)) = zcw;
            }
          }
        } }
      } }
      { const int _e63 = il2;
      for (il = il1; il <= _e63; ++il) {
        if (l_cld(il)) {
          i_loc(il) = (i_loc(il) + 1);
          l_cld(il) = false;
        }
      } }
    } }
  }
  else if (_c58 == 1 || _c58 == 2 || _c58 == 3) {
    { const int _e64 = (k_base - 1);
    for (k = (k_top - 1); k <= _e64; ++k) {
      if (((ioverlap == 1) || (k < cloud_top))) {
        {
          const auto _l72 = fview(alpha.sec<1>(RG(alpha.lbound(1), alpha.ubound(1), 1), IX(k)));
          for (int _i65 = 1; _i65 <= _l72.ext[0]; ++_i65)
            _l72.at(_i65) = 0.0;
        }
        {
          const auto _l80 = fview(rcorr.sec<1>(RG(rcorr.lbound(1), rcorr.ubound(1), 1), IX(k)));
          for (int _i73 = 1; _i73 <= _l80.ext[0]; ++_i73)
            _l80.at(_i73) = 0.0;
        }
      } else {
        { const int _e81 = il2;
        for (il = il1; il <= _e81; ++il) {
          if (((ioverlap == 2) || (avg_cf(il, k) > 0.0))) {
            if ((rlc_cf(il, k) > 0.0)) {
              alpha(il, k) = std::exp((((zf(il, k) - zf(il, (k + 1)))) / rlc_cf(il, k)));
            } else {
              alpha(il, k) = 0.0;
            }
            if ((rlc_cw(il, k) > 0.0)) {
              rcorr(il, k) = std::exp((((zf(il, k) - zf(il, (k + 1)))) / rlc_cw(il, k)));
            } else {
              rcorr(il, k) = 0.0;
            }
          } else {
            alpha(il, k) = 0.0;
            rcorr(il, k) = 0.0;
          }
        } }
      }
    } }
    { const int _e82 = n_subcol;
    for (i = 1; i <= _e82; ++i) {
      { const int _e83 = il2;
      for (il = il1; il <= _e83; ++il) {
        int_x(il) = rand_seed_x(il, i);
        int_y(il) = rand_seed_y(il, i);
      } }
      { const int _e84 = k_base;
      for (k = k_top; k <= _e84; ++k) {
        { const int _e85 = il2;
        for (il = il1; il <= _e85; ++il) {
          if ((avg_cf(il, k) > 0.0)) {
            temp = ((int_x(il) * a) + c);
            int_x(il) = (temp - (static_cast<int>((static_cast<double>(temp) * rm)) * m));
            x1(il) = (static_cast<double>(int_x(il)) * rm);
            temp = ((int_y(il) * a) + c);
            int_y(il) = (temp - (static_cast<int>((static_cast<double>(temp) * rm)) * m));
            y1(il) = (static_cast<double>(int_y(il)) * rm);
            if ((x1(il) >= alpha(il, (k - 1)))) {
              temp = ((int_x(il) * a) + c);
              int_x(il) = (temp - (static_cast<int>((static_cast<double>(temp) * rm)) * m));
              x(il) = (static_cast<double>(int_x(il)) * rm);
            }
            if ((y1(il) >= rcorr(il, (k - 1)))) {
              temp = ((int_y(il) * a) + c);
              int_y(il) = (temp - (static_cast<int>((static_cast<double>(temp) * rm)) * m));
              y(il) = (static_cast<double>(int_y(il)) * rm);
            }
            if ((x(il) < avg_cf(il, k))) {
              if ((ipph == 0)) {
                zcw = 1.0;
              } else if ((x(il) < c_cloud(il, k))) {
                rind1 = ((y(il) * ((n1 - 1))) + 1.0);
                ind1 = std::max<int>(1, std::min<int>(static_cast<int>(rind1), (n1 - 1)));
                rind1 = fmax2(0.0, fmin2((rind1 - static_cast<double>(ind1)), 1.0));
                rind2 = ((40.0 * sigma_ccw(il, k)) - 3.0);
                ind2 = std::max<int>(1, std::min<int>(static_cast<int>(rind2), (n2 - 1)));
                rind2 = fmax2(0.0, fmin2((rind2 - static_cast<double>(ind2)), 1.0));
                zcw = (((((((1.0 - rind1)) * ((1.0 - rind2))) * xcw(ind1, ind2)) + ((((1.0 - rind1)) * rind2) * xcw(ind1, (ind2 + 1)))) + ((rind1 * ((1.0 - rind2))) * xcw((ind1 + 1), ind2))) + ((rind1 * rind2) * xcw((ind1 + 1), (ind2 + 1))));
                zcw = (zcw * c_ratio(il, k));
              } else {
                rind1 = ((y(il) * ((n1 - 1))) + 1.0);
                ind1 = std::max<int>(1, std::min<int>(static_cast<int>(rind1), (n1 - 1)));
                rind1 = fmax2(0.0, fmin2((rind1 - static_cast<double>(ind1)), 1.0));
                rind2 = ((40.0 * sigma_qcw(il, k)) - 3.0);
                ind2 = std::max<int>(1, std::min<int>(static_cast<int>(rind2), (n2 - 1)));
                rind2 = fmax2(0.0, fmin2((rind2 - static_cast<double>(ind2)), 1.0));
                zcw = (((((((1.0 - rind1)) * ((1.0 - rind2))) * xcw(ind1, ind2)) + ((((1.0 - rind1)) * rind2) * xcw(ind1, (ind2 + 1)))) + ((rind1 * ((1.0 - rind2))) * xcw((ind1 + 1), ind2))) + ((rind1 * rind2) * xcw((ind1 + 1), (ind2 + 1))));
                zcw = (zcw * ls_ratio(il, k));
              }
              l_cld(il) = true;
              c_sub(il, k, i_loc(il)) = zcw;
            }
          }
        } }
      } }
      { const int _e86 = il2;
      for (il = il1; il <= _e86; ++il) {
        if (l_cld(il)) {
          i_loc(il) = (i_loc(il) + 1);
          l_cld(il) = false;
        }
      } }
    } }
  }
  else {
    cmessage = "Choice of overlap not compatible with cloud generator";
    errorstatus = 1;
    throw std::runtime_error("cloud_gen: error exit (ereport): " + ftrim(cmessage));
  }
  }
  { const int _e87 = il2;
  for (il = il1; il <= _e87; ++il) {
    n_subcol_cld(il) = (i_loc(il) - 1);
  } }
}

}  // namespace lfric::physics
