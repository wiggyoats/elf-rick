// urban_param_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "interfaces/physics_schemes_interface/ukca/gen/urban_param_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// urban_param_alloc (urban_param_mod.f90 lines 138-197)
void urban_param_alloc(int land_pts, lg l_urban2t, lg l_moruses, urban_param_data_type& urban_param_data) {
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "URBAN_PARAM_ALLOC";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ((l_urban2t || l_moruses)) {
    throw std::runtime_error("urban_param_alloc: lines 164-182 not ported (not run in the BOMEX reference)");
  } else {
    urban_param_data.wrr_gb = A1<double>(1, 1);
    urban_param_data.hgt_gb = A1<double>(1, 1);
    urban_param_data.hwr_gb = A1<double>(1, 1);
    urban_param_data.disp_gb = A1<double>(1, 1);
    urban_param_data.ztm_gb = A1<double>(1, 1);
    urban_param_data.albwl_gb = A1<double>(1, 1);
    urban_param_data.albrd_gb = A1<double>(1, 1);
    urban_param_data.emisw_gb = A1<double>(1, 1);
    urban_param_data.emisr_gb = A1<double>(1, 1);
  }
  return;
}

// urban_param_assoc (urban_param_mod.f90 lines 237-274)
void urban_param_assoc(urban_param_type& urban_param, urban_param_data_type& urban_param_data) {
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "URBAN_PARAM_ASSOC";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  urban_param_nullify(urban_param);
  urban_param.wrr_gb = urban_param_data.wrr_gb.view();
  urban_param.hgt_gb = urban_param_data.hgt_gb.view();
  urban_param.hwr_gb = urban_param_data.hwr_gb.view();
  urban_param.disp_gb = urban_param_data.disp_gb.view();
  urban_param.ztm_gb = urban_param_data.ztm_gb.view();
  urban_param.albwl_gb = urban_param_data.albwl_gb.view();
  urban_param.albrd_gb = urban_param_data.albrd_gb.view();
  urban_param.emisw_gb = urban_param_data.emisw_gb.view();
  urban_param.emisr_gb = urban_param_data.emisr_gb.view();
  return;
}

// urban_param_nullify (urban_param_mod.f90 lines 277-310)
void urban_param_nullify(urban_param_type& urban_param) {
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "URBAN_PARAM_NULLIFY";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  return;
}

// urban_param_dealloc (urban_param_mod.f90 lines 200-234)
void urban_param_dealloc(urban_param_data_type& urban_param_data) {
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "URBAN_PARAM_DEALLOC";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  urban_param_data.wrr_gb = decltype(urban_param_data.wrr_gb)();
  urban_param_data.hgt_gb = decltype(urban_param_data.hgt_gb)();
  urban_param_data.hwr_gb = decltype(urban_param_data.hwr_gb)();
  urban_param_data.disp_gb = decltype(urban_param_data.disp_gb)();
  urban_param_data.ztm_gb = decltype(urban_param_data.ztm_gb)();
  urban_param_data.albwl_gb = decltype(urban_param_data.albwl_gb)();
  urban_param_data.albrd_gb = decltype(urban_param_data.albrd_gb)();
  urban_param_data.emisw_gb = decltype(urban_param_data.emisw_gb)();
  urban_param_data.emisr_gb = decltype(urban_param_data.emisr_gb)();
  return;
}

}  // namespace lfric::physics::uk
