// diags_2d_type_mod (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/diags_2d_type_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_2d_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/gen/diag_type_mod.hpp"

namespace lfric::physics::cm {

// diags_2d_assign (diags_2d_type_mod.f90 lines 76-198)
void diags_2d_assign(std::string parent_name, lg l_count_diags, diags_2d_type& diags_2d, V1<diag_list_type> parent_list_v, int& parent_i_diag) {
  using fields_2d_mod::i_cape;
  using fields_2d_mod::i_mfw_cape;
  using fields_2d_mod::i_term_height;
  using fields_2d_mod::i_ccb_height;
  using fields_2d_mod::i_ccb_area;
  using fields_2d_mod::i_ccb_massflux_d;
  using fields_2d_mod::i_ccb_mean_tv_ex;
  using fields_2d_mod::i_ccb_core_tv_ex;
  V1<diag_list_type> parent_list = rebase(parent_list_v, 1);
  dom_type doms;
  std::string diag_name;
  [[maybe_unused]] int i_diag = uninit_value<int>();
  [[maybe_unused]] int i_dummy = uninit_value<int>();
  if (l_count_diags) {
    diags_2d.list = parent_list.view();
  } else {
    diags_2d.list = V1<diag_list_type>{&parent_list((parent_i_diag + 1)), 1, ((parent_i_diag + diags_2d.n_diags)) - ((parent_i_diag + 1)) + 1};
  }
  doms.x_y = true;
  doms.x_y_typ = true;
  doms.x_y_lay_typ = true;
  i_diag = 0;
  i_dummy = 0;
  diag_name = (std::string(ftrim(std::string(fadjustl(std::string(parent_name))))) + std::string("_cape"));
  diag_assign(std::string(diag_name), l_count_diags, doms, diags_2d.cape, diags_2d.list.view(), i_diag, i_dummy, &i_cape);
  diag_name = (std::string(ftrim(std::string(fadjustl(std::string(parent_name))))) + std::string("_mfw_cape"));
  diag_assign(std::string(diag_name), l_count_diags, doms, diags_2d.mfw_cape, diags_2d.list.view(), i_diag, i_dummy, &i_mfw_cape);
  diag_name = (std::string(ftrim(std::string(fadjustl(std::string(parent_name))))) + std::string("_term_height"));
  diag_assign(std::string(diag_name), l_count_diags, doms, diags_2d.term_height, diags_2d.list.view(), i_diag, i_dummy, &i_term_height);
  diag_name = (std::string(ftrim(std::string(fadjustl(std::string(parent_name))))) + std::string("_ccb_height"));
  diag_assign(std::string(diag_name), l_count_diags, doms, diags_2d.ccb_height, diags_2d.list.view(), i_diag, i_dummy, &i_ccb_height);
  diag_name = (std::string(ftrim(std::string(fadjustl(std::string(parent_name))))) + std::string("_ccb_area"));
  diag_assign(std::string(diag_name), l_count_diags, doms, diags_2d.ccb_area, diags_2d.list.view(), i_diag, i_dummy, &i_ccb_area);
  diag_name = (std::string(ftrim(std::string(fadjustl(std::string(parent_name))))) + std::string("_ccb_massflux_d"));
  diag_assign(std::string(diag_name), l_count_diags, doms, diags_2d.ccb_massflux_d, diags_2d.list.view(), i_diag, i_dummy, &i_ccb_massflux_d);
  diag_name = (std::string(ftrim(std::string(fadjustl(std::string(parent_name))))) + std::string("_ccb_mean_tv_ex"));
  diag_assign(std::string(diag_name), l_count_diags, doms, diags_2d.ccb_mean_tv_ex, diags_2d.list.view(), i_diag, i_dummy, &i_ccb_mean_tv_ex);
  diag_name = (std::string(ftrim(std::string(fadjustl(std::string(parent_name))))) + std::string("_ccb_core_tv_ex"));
  diag_assign(std::string(diag_name), l_count_diags, doms, diags_2d.ccb_core_tv_ex, diags_2d.list.view(), i_diag, i_dummy, &i_ccb_core_tv_ex);
  parent_i_diag = (parent_i_diag + i_diag);
  if (l_count_diags) {
    diags_2d.n_diags = i_diag;
    diags_2d.list = decltype(diags_2d.list){};
  }
  return;
}

// diags_2d_compute_means (diags_2d_type_mod.f90 lines 205-445)
void diags_2d_compute_means(int n_conv_types, int n_conv_layers, int ij_first, int ij_last, lg l_down, diags_2d_type& diags_2d, float* fields_2d_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::min_float;
  using comorph_constants_mod::nx_full;
  using fields_2d_mod::n_fields_2d;
  using fields_2d_mod::i_m_ref;
  using fields_2d_mod::i_mfw_cape;
  using fields_2d_mod::i_cape;
  using fields_2d_mod::i_term_height;
  using fields_2d_mod::i_ccb_height;
  using fields_2d_mod::i_ccb_area;
  using fields_2d_mod::i_ccb_massflux_d;
  using fields_2d_mod::i_ccb_mean_tv_ex;
  using fields_2d_mod::i_ccb_core_tv_ex;
  V4<float> fields_2d{fields_2d_p, ij_first, (ij_last) - (ij_first) + 1, 1, (n_fields_2d), 1, (n_conv_types), 1, (n_conv_layers)};
  const int i_weight_max = (-1);
  const int i_weight_min = (-2);
  const int i_weight_sum = (-3);
  [[maybe_unused]] A2<float> diag_mean1(ij_first, ij_last, 1, n_conv_types);
  [[maybe_unused]] A1<float> diag_mean2(ij_first, ij_last);
  [[maybe_unused]] A2<float> mass_sum1(ij_first, ij_last, 1, n_conv_types);
  [[maybe_unused]] A1<float> mass_sum2(ij_first, ij_last);
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int ij = uninit_value<int>();
  [[maybe_unused]] int i_type = uninit_value<int>();
  [[maybe_unused]] int i_layr = uninit_value<int>();
  [[maybe_unused]] int i_diag = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  [[maybe_unused]] int i_weight = uninit_value<int>();
  { const int _e1 = diags_2d.n_diags;
  for (i_diag = 1; i_diag <= _e1; ++i_diag) {
    i_field = diags_2d.list(i_diag).pt->i_field;
    if (diags_2d.list(i_diag).pt->request.x_y_lay_typ) {
      throw std::runtime_error("diags_2d_compute_means: lines 264-274 not ported (not run in the BOMEX reference)");
    }
    if ((diags_2d.list(i_diag).pt->request.x_y || diags_2d.list(i_diag).pt->request.x_y_typ)) {
      if (((i_field == i_cape) || (((i_field == i_term_height) && ((!l_down)))))) {
        i_weight = i_weight_max;
      } else if (((i_field == i_ccb_height) || (((i_field == i_term_height) && l_down)))) {
        i_weight = i_weight_min;
      } else if (((i_field == i_ccb_area) || (i_field == i_ccb_massflux_d))) {
        i_weight = i_weight_sum;
      } else if ((i_field == i_mfw_cape)) {
        i_weight = i_m_ref;
      } else if (((i_field == i_ccb_mean_tv_ex) || (i_field == i_ccb_core_tv_ex))) {
        i_weight = i_ccb_massflux_d;
      }
      { const int _e2 = n_conv_types;
      for (i_type = 1; i_type <= _e2; ++i_type) {
        { const int _e3 = ij_last;
        for (ij = ij_first; ij <= _e3; ++ij) {
          diag_mean1(ij, i_type) = zero;
        } }
        if ((i_weight == i_weight_max)) {
          throw std::runtime_error("diags_2d_compute_means: lines 314-319 not ported (not run in the BOMEX reference)");
        } else if ((i_weight == i_weight_min)) {
          throw std::runtime_error("diags_2d_compute_means: lines 322-331 not ported (not run in the BOMEX reference)");
        } else if ((i_weight == i_weight_sum)) {
          throw std::runtime_error("diags_2d_compute_means: lines 334-339 not ported (not run in the BOMEX reference)");
        } else if ((i_weight > 0)) {
          { const int _e4 = ij_last;
          for (ij = ij_first; ij <= _e4; ++ij) {
            mass_sum1(ij, i_type) = zero;
          } }
          { const int _e5 = n_conv_layers;
          for (i_layr = 1; i_layr <= _e5; ++i_layr) {
            { const int _e6 = ij_last;
            for (ij = ij_first; ij <= _e6; ++ij) {
              diag_mean1(ij, i_type) = (diag_mean1(ij, i_type) + (fields_2d(ij, i_field, i_type, i_layr) * fields_2d(ij, i_weight, i_type, i_layr)));
              mass_sum1(ij, i_type) = (mass_sum1(ij, i_type) + fields_2d(ij, i_weight, i_type, i_layr));
            } }
          } }
          { const int _e7 = ij_last;
          for (ij = ij_first; ij <= _e7; ++ij) {
            diag_mean1(ij, i_type) = (diag_mean1(ij, i_type) / fmax2(mass_sum1(ij, i_type), min_float));
          } }
        }
      } }
      if (diags_2d.list(i_diag).pt->request.x_y_typ) {
        throw std::runtime_error("diags_2d_compute_means: lines 366-374 not ported (not run in the BOMEX reference)");
      }
      if (diags_2d.list(i_diag).pt->request.x_y) {
        { const int _e8 = ij_last;
        for (ij = ij_first; ij <= _e8; ++ij) {
          diag_mean2(ij) = zero;
        } }
        if ((i_weight == i_weight_max)) {
          throw std::runtime_error("diags_2d_compute_means: lines 388-392 not ported (not run in the BOMEX reference)");
        } else if ((i_weight == i_weight_min)) {
          throw std::runtime_error("diags_2d_compute_means: lines 395-403 not ported (not run in the BOMEX reference)");
        } else if ((i_weight == i_weight_sum)) {
          throw std::runtime_error("diags_2d_compute_means: lines 406-410 not ported (not run in the BOMEX reference)");
        } else if ((i_weight > 0)) {
          { const int _e9 = ij_last;
          for (ij = ij_first; ij <= _e9; ++ij) {
            mass_sum2(ij) = zero;
          } }
          { const int _e10 = n_conv_types;
          for (i_type = 1; i_type <= _e10; ++i_type) {
            { const int _e11 = ij_last;
            for (ij = ij_first; ij <= _e11; ++ij) {
              diag_mean2(ij) = (diag_mean2(ij) + (diag_mean1(ij, i_type) * mass_sum1(ij, i_type)));
              mass_sum2(ij) = (mass_sum2(ij) + mass_sum1(ij, i_type));
            } }
          } }
          { const int _e12 = ij_last;
          for (ij = ij_first; ij <= _e12; ++ij) {
            diag_mean2(ij) = (diag_mean2(ij) / fmax2(mass_sum2(ij), min_float));
          } }
        }
        { const int _e13 = ij_last;
        for (ij = ij_first; ij <= _e13; ++ij) {
          j = (1 + (((ij - 1)) / nx_full));
          i = (ij - (nx_full * ((j - 1))));
          diags_2d.list(i_diag).pt->field_2d(i, j) = static_cast<double>(diag_mean2(ij));
        } }
      }
    }
  } }
  return;
}

}  // namespace lfric::physics::cm
