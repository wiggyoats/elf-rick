// cloud_maxcs_split (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/cloud_maxcs_split.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"
#include "physics/socrates/shell_sort.hpp"

namespace lfric::physics {

// cloud_maxcs_split (cloud_maxcs_split.f90 lines 29-346)
void cloud_maxcs_split(int& ierr, int n_profile, int n_layer, int n_cloud_top, double* w_cloud_p, double* frac_cloud_p, int n_cloud_type, int* n_column_cld_p, int* n_column_slv_p, int* list_column_slv_p, int* i_clm_lyr_chn_p, int* i_clm_cld_typ_p, double* area_column_p, int nd_profile, int nd_layer, int id_ct, int nd_column, int nd_cloud_type) {
  using rad_pcf::i_err_fatal;
  using rad_pcf::i_normal;
  using rad_pcf::ip_cloud_type_conv;
  using rad_pcf::ip_cloud_type_strat;
  using errormessagelength_mod::errormessagelength;
  Fa<double, 2> w_cloud(w_cloud_p, 1, nd_profile, id_ct, nd_layer);
  Fa<double, 3> frac_cloud(frac_cloud_p, 1, nd_profile, id_ct, nd_layer, 1, nd_cloud_type);
  Fa<int, 1> n_column_cld(n_column_cld_p, 1, nd_profile);
  Fa<int, 1> n_column_slv(n_column_slv_p, 1, nd_profile);
  Fa<int, 2> list_column_slv(list_column_slv_p, 1, nd_profile, 1, nd_column);
  Fa<int, 2> i_clm_lyr_chn(i_clm_lyr_chn_p, 1, nd_profile, 1, nd_column);
  Fa<int, 2> i_clm_cld_typ(i_clm_cld_typ_p, 1, nd_profile, 1, nd_column);
  Fa<double, 2> area_column(area_column_p, 1, nd_profile, 1, nd_column);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "CLOUD_MAXCS_SPLIT";
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int ii = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int n_cld_layer = uninit_value<int>();
  [[maybe_unused]] int ptr_st = uninit_value<int>();
  [[maybe_unused]] int ptr_cnv = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> key_st; key_st.allocate(1, ((nd_layer + 1) - id_ct));
  [[maybe_unused]] Fal<int, 1> key_cnv; key_cnv.allocate(1, ((nd_layer + 1) - id_ct));
  [[maybe_unused]] int i_key_cnv = uninit_value<int>();
  [[maybe_unused]] int i_key_st = uninit_value<int>();
  [[maybe_unused]] Fal<double, 1> cnv_right; cnv_right.allocate(1, ((nd_layer + 1) - id_ct));
  [[maybe_unused]] Fal<double, 1> strat_left; strat_left.allocate(1, ((nd_layer + 1) - id_ct));
  [[maybe_unused]] double x_cnv = uninit_value<double>();
  [[maybe_unused]] double x_st = uninit_value<double>();
  [[maybe_unused]] double x_done = uninit_value<double>();
  [[maybe_unused]] double x_new_done = uninit_value<double>();
  [[maybe_unused]] double dx_col = uninit_value<double>();
  [[maybe_unused]] double tol_cloud = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  std::string cmessage(errormessagelength, ' ');
  tol_cloud = (1.0e+04 * std::numeric_limits<double>::epsilon());
  if ((n_cloud_type == 2)) {
    ptr_st = 0;
    ptr_cnv = 0;
    { const int _e1 = n_cloud_type;
    for (k = 1; k <= _e1; ++k) {
      if ((k == ip_cloud_type_strat)) ptr_st = k;
      if ((k == ip_cloud_type_conv)) ptr_cnv = k;
    } }
    if ((((ptr_st == 0)) || ((ptr_cnv == 0)))) {
      cmessage = "*** Error: A type of cloud is missing.";
      ierr = i_err_fatal;
      /* F2C-UNSUPPORTED (line 165): statement kind goto */
      throw std::runtime_error("cloud_maxcs_split: line 165 not ported (statement kind goto)");
    }
  } else if ((n_cloud_type == 1)) {
    ptr_cnv = 0;
    ptr_st = 1;
  } else {
    cmessage = (std::string("*** Error: There are too many types of cloud for ") + std::string("the type of overlap."));
    ierr = i_err_fatal;
    /* F2C-UNSUPPORTED (line 175): statement kind goto */
    throw std::runtime_error("cloud_maxcs_split: line 175 not ported (statement kind goto)");
  }
  n_cld_layer = ((n_layer + 1) - n_cloud_top);
  { const int _e2 = n_profile;
  for (l = 1; l <= _e2; ++l) {
    { const int _e3 = n_layer;
    for (i = n_cloud_top; i <= _e3; ++i) {
      ii = ((i + 1) - n_cloud_top);
      if ((n_cloud_type == 2)) {
        cnv_right(ii) = (w_cloud(l, i) * frac_cloud(l, i, ptr_cnv));
      } else {
        cnv_right(ii) = 0.0e+00;
      }
      strat_left(ii) = (1.0e+00 - (w_cloud(l, i) * frac_cloud(l, i, ptr_st)));
      key_st(ii) = ii;
      key_cnv(ii) = ii;
    } }
    shell_sort(n_cld_layer, key_cnv.p, cnv_right.p);
    shell_sort(n_cld_layer, key_st.p, strat_left.p);
    n_column_cld(l) = 0;
    n_column_slv(l) = 0;
    { const int _e4 = n_layer;
    for (i = n_cloud_top; i <= _e4; ++i) {
      ii = ((i + 1) - n_cloud_top);
      if ((cnv_right(ii) > tol_cloud)) {
        if ((n_column_cld(l) < nd_column)) {
          n_column_cld(l) = (n_column_cld(l) + 1);
        } else {
          cmessage = (std::string("*** Error: ND_COLUMN is too small for the cloud ") + std::string("geometry selected."));
          ierr = i_err_fatal;
          /* F2C-UNSUPPORTED (line 227): statement kind goto */
          throw std::runtime_error("cloud_maxcs_split: line 227 not ported (statement kind goto)");
        }
        i_clm_lyr_chn(l, n_column_cld(l)) = i;
        i_clm_cld_typ(l, n_column_cld(l)) = ptr_cnv;
        area_column(l, n_column_cld(l)) = 0.0e+00;
      }
      if ((strat_left(ii) <= tol_cloud)) {
        if ((n_column_cld(l) < nd_column)) {
          n_column_cld(l) = (n_column_cld(l) + 1);
        } else {
          cmessage = (std::string("*** Error: ND_COLUMN is too small for the cloud ") + std::string("geometry selected."));
          ierr = i_err_fatal;
          /* F2C-UNSUPPORTED (line 240): statement kind goto */
          throw std::runtime_error("cloud_maxcs_split: line 240 not ported (statement kind goto)");
        }
        i_clm_lyr_chn(l, n_column_cld(l)) = i;
        i_clm_cld_typ(l, n_column_cld(l)) = ptr_st;
        area_column(l, n_column_cld(l)) = 0.0e+00;
      }
    } }
    x_done = 0.0e+00;
    i_key_cnv = 1;
    x_cnv = cnv_right(key_cnv(1));
    { while ((((i_key_cnv < n_cld_layer)) && ((x_cnv < tol_cloud)))) {
      i_key_cnv = (i_key_cnv + 1);
      x_cnv = cnv_right(key_cnv(i_key_cnv));
    } }
    i_key_st = 1;
    x_st = strat_left(key_st(1));
    { while ((((i_key_st < n_cld_layer)) && ((x_st < tol_cloud)))) {
      i_key_st = (i_key_st + 1);
      x_st = strat_left(key_st(i_key_st));
    } }
    { while ((x_done < (1.0e+00 - tol_cloud))) {
      if ((x_cnv <= x_st)) {
        if ((n_column_cld(l) < nd_column)) {
          n_column_cld(l) = (n_column_cld(l) + 1);
        } else {
          cmessage = (std::string("*** Error: ND_COLUMN is too small for the cloud ") + std::string("geometry selected."));
          ierr = i_err_fatal;
          /* F2C-UNSUPPORTED (line 277): statement kind goto */
          throw std::runtime_error("cloud_maxcs_split: line 277 not ported (statement kind goto)");
        }
        i_clm_lyr_chn(l, n_column_cld(l)) = ((key_cnv(i_key_cnv) + n_cloud_top) - 1);
        i_clm_cld_typ(l, n_column_cld(l)) = 0;
        x_new_done = x_cnv;
        i_key_cnv = (i_key_cnv + 1);
        if ((i_key_cnv <= n_cld_layer)) {
          x_cnv = cnv_right(key_cnv(i_key_cnv));
        } else {
          x_cnv = 1.0e+00;
        }
      } else if ((x_cnv > x_st)) {
        if ((n_column_cld(l) < nd_column)) {
          n_column_cld(l) = (n_column_cld(l) + 1);
        } else {
          cmessage = (std::string("*** Error: ND_COLUMN is too small for the cloud ") + std::string("geometry selected."));
          ierr = i_err_fatal;
          /* F2C-UNSUPPORTED (line 299): statement kind goto */
          throw std::runtime_error("cloud_maxcs_split: line 299 not ported (statement kind goto)");
        }
        i_clm_lyr_chn(l, n_column_cld(l)) = ((key_st(i_key_st) + n_cloud_top) - 1);
        i_clm_cld_typ(l, n_column_cld(l)) = ptr_st;
        x_new_done = x_st;
        i_key_st = (i_key_st + 1);
        if ((i_key_st <= n_cld_layer)) {
          x_st = strat_left(key_st(i_key_st));
        } else {
          x_st = 1.0e+00;
        }
      }
      if ((((x_st > (1.0e+00 - tol_cloud))) && ((x_cnv > (1.0e+00 - tol_cloud))))) x_new_done = 1.0e+00;
      dx_col = (x_new_done - x_done);
      if ((dx_col > tol_cloud)) {
        n_column_slv(l) = (n_column_slv(l) + 1);
        list_column_slv(l, n_column_slv(l)) = n_column_cld(l);
        area_column(l, n_column_cld(l)) = dx_col;
        x_done = x_new_done;
      } else {
        area_column(l, n_column_cld(l)) = 0.0e+00;
      }
    } }
  } }
  if ((ierr != i_normal)) {
    throw std::runtime_error("cloud_maxcs_split: error exit (ereport): " + ftrim(cmessage));
  }
}

}  // namespace lfric::physics
