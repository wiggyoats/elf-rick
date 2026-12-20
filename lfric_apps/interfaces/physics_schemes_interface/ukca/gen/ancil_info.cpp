// ancil_info (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "interfaces/physics_schemes_interface/ukca/gen/ancil_info.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// ancil_info_alloc (ancil_info.f90 lines 240-335)
void ancil_info_alloc(int land_pts, int t_i_length, int t_j_length, int nice, int nsoilt, int ntype, ainfo_data_type& ainfo_data) {
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ANCIL_INFO_ALLOC";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  ainfo_data.l_lice_surft = A1<lg>(1, ntype);
  ainfo_data.soilt_pts = A1<int>(1, nsoilt);
  ainfo_data.surft_pts = A1<int>(1, ntype);
  ainfo_data.sice_pts_ncat = A1<int>(1, nice);
  ainfo_data.ssi_index = A1<int>(1, (t_i_length * t_j_length));
  ainfo_data.sea_index = A1<int>(1, (t_i_length * t_j_length));
  ainfo_data.sice_index = A1<int>(1, (t_i_length * t_j_length));
  ainfo_data.fssi_ij = A2<double>(1, t_i_length, 1, t_j_length);
  ainfo_data.sea_frac = A1<double>(1, (t_i_length * t_j_length));
  ainfo_data.sice_frac = A1<double>(1, (t_i_length * t_j_length));
  ainfo_data.sice_frac_ncat = A2<double>(1, (t_i_length * t_j_length), 1, nice);
  ainfo_data.sice_index_ncat = A2<int>(1, (t_i_length * t_j_length), 1, nice);
  ainfo_data.l_lice_point = A1<lg>(1, land_pts);
  ainfo_data.l_soil_point = A1<lg>(1, land_pts);
  ainfo_data.soilt_index = A2<int>(1, land_pts, 1, nsoilt);
  ainfo_data.frac_soilt = A2<double>(1, land_pts, 1, nsoilt);
  ainfo_data.land_mask = A2<lg>(1, t_i_length, 1, t_j_length);
  ainfo_data.ocn_cpl_point = A2<lg>(1, t_i_length, 1, t_j_length);
  ainfo_data.land_index = A1<int>(1, land_pts);
  ainfo_data.surft_index = A2<int>(1, land_pts, 1, ntype);
  ainfo_data.soil_index = A1<int>(1, land_pts);
  ainfo_data.lice_index = A1<int>(1, land_pts);
  ainfo_data.ice_fract_ij = A2<double>(1, t_i_length, 1, t_j_length);
  ainfo_data.ice_fract_ncat_sicat = A3<double>(1, t_i_length, 1, t_j_length, 1, nice);
  ainfo_data.ti_cat_sicat = A3<double>(1, t_i_length, 1, t_j_length, 1, nice);
  ainfo_data.pond_frac_cat_sicat = A3<double>(1, t_i_length, 1, t_j_length, 1, nice);
  ainfo_data.pond_depth_cat_sicat = A3<double>(1, t_i_length, 1, t_j_length, 1, nice);
  ainfo_data.sstfrz_ij = A2<double>(1, t_i_length, 1, t_j_length);
  ainfo_data.z1_uv_ij = A2<double>(1, t_i_length, 1, t_j_length);
  ainfo_data.z1_tq_ij = A2<double>(1, t_i_length, 1, t_j_length);
  ainfo_data.frac_surft = A2<double>(1, land_pts, 1, ntype);
  ainfo_data.latitude = A2<double>(1, t_i_length, 1, t_j_length);
  ainfo_data.longitude = A2<double>(1, t_i_length, 1, t_j_length);
  ainfo_data.non_irrig_frac = A1<double>(1, land_pts);
  for (int _i1 = ainfo_data.l_lice_surft.lb(1); _i1 <= ainfo_data.l_lice_surft.ub(1); ++_i1)
    ainfo_data.l_lice_surft(_i1) = false;
  for (int _i2 = ainfo_data.soilt_pts.lb(1); _i2 <= ainfo_data.soilt_pts.ub(1); ++_i2)
    ainfo_data.soilt_pts(_i2) = 0;
  for (int _i3 = ainfo_data.surft_pts.lb(1); _i3 <= ainfo_data.surft_pts.ub(1); ++_i3)
    ainfo_data.surft_pts(_i3) = 0;
  for (int _i4 = ainfo_data.sice_pts_ncat.lb(1); _i4 <= ainfo_data.sice_pts_ncat.ub(1); ++_i4)
    ainfo_data.sice_pts_ncat(_i4) = 0;
  for (int _i5 = ainfo_data.ssi_index.lb(1); _i5 <= ainfo_data.ssi_index.ub(1); ++_i5)
    ainfo_data.ssi_index(_i5) = 0;
  for (int _i6 = ainfo_data.sea_index.lb(1); _i6 <= ainfo_data.sea_index.ub(1); ++_i6)
    ainfo_data.sea_index(_i6) = 0;
  for (int _i7 = ainfo_data.sice_index.lb(1); _i7 <= ainfo_data.sice_index.ub(1); ++_i7)
    ainfo_data.sice_index(_i7) = 0;
  for (int _i9 = ainfo_data.fssi_ij.lb(2); _i9 <= ainfo_data.fssi_ij.ub(2); ++_i9)
    for (int _i8 = ainfo_data.fssi_ij.lb(1); _i8 <= ainfo_data.fssi_ij.ub(1); ++_i8)
      ainfo_data.fssi_ij(_i8, _i9) = 0.0;
  for (int _i10 = ainfo_data.sea_frac.lb(1); _i10 <= ainfo_data.sea_frac.ub(1); ++_i10)
    ainfo_data.sea_frac(_i10) = 0.0;
  for (int _i11 = ainfo_data.sice_frac.lb(1); _i11 <= ainfo_data.sice_frac.ub(1); ++_i11)
    ainfo_data.sice_frac(_i11) = 0.0;
  for (int _i13 = ainfo_data.sice_frac_ncat.lb(2); _i13 <= ainfo_data.sice_frac_ncat.ub(2); ++_i13)
    for (int _i12 = ainfo_data.sice_frac_ncat.lb(1); _i12 <= ainfo_data.sice_frac_ncat.ub(1); ++_i12)
      ainfo_data.sice_frac_ncat(_i12, _i13) = 0.0;
  for (int _i15 = ainfo_data.sice_index_ncat.lb(2); _i15 <= ainfo_data.sice_index_ncat.ub(2); ++_i15)
    for (int _i14 = ainfo_data.sice_index_ncat.lb(1); _i14 <= ainfo_data.sice_index_ncat.ub(1); ++_i14)
      ainfo_data.sice_index_ncat(_i14, _i15) = 0;
  for (int _i16 = ainfo_data.l_lice_point.lb(1); _i16 <= ainfo_data.l_lice_point.ub(1); ++_i16)
    ainfo_data.l_lice_point(_i16) = false;
  for (int _i17 = ainfo_data.l_soil_point.lb(1); _i17 <= ainfo_data.l_soil_point.ub(1); ++_i17)
    ainfo_data.l_soil_point(_i17) = false;
  for (int _i19 = ainfo_data.soilt_index.lb(2); _i19 <= ainfo_data.soilt_index.ub(2); ++_i19)
    for (int _i18 = ainfo_data.soilt_index.lb(1); _i18 <= ainfo_data.soilt_index.ub(1); ++_i18)
      ainfo_data.soilt_index(_i18, _i19) = 0;
  for (int _i21 = ainfo_data.frac_soilt.lb(2); _i21 <= ainfo_data.frac_soilt.ub(2); ++_i21)
    for (int _i20 = ainfo_data.frac_soilt.lb(1); _i20 <= ainfo_data.frac_soilt.ub(1); ++_i20)
      ainfo_data.frac_soilt(_i20, _i21) = 0.0;
  for (int _i23 = ainfo_data.surft_index.lb(2); _i23 <= ainfo_data.surft_index.ub(2); ++_i23)
    for (int _i22 = ainfo_data.surft_index.lb(1); _i22 <= ainfo_data.surft_index.ub(1); ++_i22)
      ainfo_data.surft_index(_i22, _i23) = 0;
  for (int _i24 = ainfo_data.soil_index.lb(1); _i24 <= ainfo_data.soil_index.ub(1); ++_i24)
    ainfo_data.soil_index(_i24) = 0;
  for (int _i25 = ainfo_data.lice_index.lb(1); _i25 <= ainfo_data.lice_index.ub(1); ++_i25)
    ainfo_data.lice_index(_i25) = 0;
  for (int _i27 = ainfo_data.ice_fract_ij.lb(2); _i27 <= ainfo_data.ice_fract_ij.ub(2); ++_i27)
    for (int _i26 = ainfo_data.ice_fract_ij.lb(1); _i26 <= ainfo_data.ice_fract_ij.ub(1); ++_i26)
      ainfo_data.ice_fract_ij(_i26, _i27) = 0.0;
  for (int _i30 = ainfo_data.ice_fract_ncat_sicat.lb(3); _i30 <= ainfo_data.ice_fract_ncat_sicat.ub(3); ++_i30)
    for (int _i29 = ainfo_data.ice_fract_ncat_sicat.lb(2); _i29 <= ainfo_data.ice_fract_ncat_sicat.ub(2); ++_i29)
      for (int _i28 = ainfo_data.ice_fract_ncat_sicat.lb(1); _i28 <= ainfo_data.ice_fract_ncat_sicat.ub(1); ++_i28)
        ainfo_data.ice_fract_ncat_sicat(_i28, _i29, _i30) = 0.0;
  for (int _i33 = ainfo_data.ti_cat_sicat.lb(3); _i33 <= ainfo_data.ti_cat_sicat.ub(3); ++_i33)
    for (int _i32 = ainfo_data.ti_cat_sicat.lb(2); _i32 <= ainfo_data.ti_cat_sicat.ub(2); ++_i32)
      for (int _i31 = ainfo_data.ti_cat_sicat.lb(1); _i31 <= ainfo_data.ti_cat_sicat.ub(1); ++_i31)
        ainfo_data.ti_cat_sicat(_i31, _i32, _i33) = 0.0;
  for (int _i36 = ainfo_data.pond_frac_cat_sicat.lb(3); _i36 <= ainfo_data.pond_frac_cat_sicat.ub(3); ++_i36)
    for (int _i35 = ainfo_data.pond_frac_cat_sicat.lb(2); _i35 <= ainfo_data.pond_frac_cat_sicat.ub(2); ++_i35)
      for (int _i34 = ainfo_data.pond_frac_cat_sicat.lb(1); _i34 <= ainfo_data.pond_frac_cat_sicat.ub(1); ++_i34)
        ainfo_data.pond_frac_cat_sicat(_i34, _i35, _i36) = 0.0;
  for (int _i39 = ainfo_data.pond_depth_cat_sicat.lb(3); _i39 <= ainfo_data.pond_depth_cat_sicat.ub(3); ++_i39)
    for (int _i38 = ainfo_data.pond_depth_cat_sicat.lb(2); _i38 <= ainfo_data.pond_depth_cat_sicat.ub(2); ++_i38)
      for (int _i37 = ainfo_data.pond_depth_cat_sicat.lb(1); _i37 <= ainfo_data.pond_depth_cat_sicat.ub(1); ++_i37)
        ainfo_data.pond_depth_cat_sicat(_i37, _i38, _i39) = 0.0;
  for (int _i41 = ainfo_data.sstfrz_ij.lb(2); _i41 <= ainfo_data.sstfrz_ij.ub(2); ++_i41)
    for (int _i40 = ainfo_data.sstfrz_ij.lb(1); _i40 <= ainfo_data.sstfrz_ij.ub(1); ++_i40)
      ainfo_data.sstfrz_ij(_i40, _i41) = 0.0;
  for (int _i43 = ainfo_data.z1_uv_ij.lb(2); _i43 <= ainfo_data.z1_uv_ij.ub(2); ++_i43)
    for (int _i42 = ainfo_data.z1_uv_ij.lb(1); _i42 <= ainfo_data.z1_uv_ij.ub(1); ++_i42)
      ainfo_data.z1_uv_ij(_i42, _i43) = 0.0;
  for (int _i45 = ainfo_data.z1_tq_ij.lb(2); _i45 <= ainfo_data.z1_tq_ij.ub(2); ++_i45)
    for (int _i44 = ainfo_data.z1_tq_ij.lb(1); _i44 <= ainfo_data.z1_tq_ij.ub(1); ++_i44)
      ainfo_data.z1_tq_ij(_i44, _i45) = 0.0;
  for (int _i47 = ainfo_data.frac_surft.lb(2); _i47 <= ainfo_data.frac_surft.ub(2); ++_i47)
    for (int _i46 = ainfo_data.frac_surft.lb(1); _i46 <= ainfo_data.frac_surft.ub(1); ++_i46)
      ainfo_data.frac_surft(_i46, _i47) = 0.0;
  for (int _i49 = ainfo_data.latitude.lb(2); _i49 <= ainfo_data.latitude.ub(2); ++_i49)
    for (int _i48 = ainfo_data.latitude.lb(1); _i48 <= ainfo_data.latitude.ub(1); ++_i48)
      ainfo_data.latitude(_i48, _i49) = 0.0;
  for (int _i51 = ainfo_data.longitude.lb(2); _i51 <= ainfo_data.longitude.ub(2); ++_i51)
    for (int _i50 = ainfo_data.longitude.lb(1); _i50 <= ainfo_data.longitude.ub(1); ++_i50)
      ainfo_data.longitude(_i50, _i51) = 0.0;
  for (int _i52 = ainfo_data.non_irrig_frac.lb(1); _i52 <= ainfo_data.non_irrig_frac.ub(1); ++_i52)
    ainfo_data.non_irrig_frac(_i52) = 1.0;
  return;
}

// ancil_info_assoc (ancil_info.f90 lines 399-463)
void ancil_info_assoc(ainfo_type& ainfo, ainfo_data_type& ainfo_data) {
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ANCIL_INFO_ASSOC";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  ancil_info_nullify(ainfo);
  ainfo.l_lice_surft = ainfo_data.l_lice_surft.view();
  ainfo.soilt_pts = ainfo_data.soilt_pts.view();
  ainfo.surft_pts = ainfo_data.surft_pts.view();
  ainfo.sice_pts_ncat = ainfo_data.sice_pts_ncat.view();
  ainfo.ssi_index = ainfo_data.ssi_index.view();
  ainfo.sea_index = ainfo_data.sea_index.view();
  ainfo.sice_index = ainfo_data.sice_index.view();
  ainfo.fssi_ij = ainfo_data.fssi_ij.view();
  ainfo.sea_frac = ainfo_data.sea_frac.view();
  ainfo.sice_frac = ainfo_data.sice_frac.view();
  ainfo.sice_frac_ncat = ainfo_data.sice_frac_ncat.view();
  ainfo.sice_index_ncat = ainfo_data.sice_index_ncat.view();
  ainfo.l_lice_point = ainfo_data.l_lice_point.view();
  ainfo.l_soil_point = ainfo_data.l_soil_point.view();
  ainfo.soilt_index = ainfo_data.soilt_index.view();
  ainfo.frac_soilt = ainfo_data.frac_soilt.view();
  ainfo.land_mask = ainfo_data.land_mask.view();
  ainfo.ocn_cpl_point = ainfo_data.ocn_cpl_point.view();
  ainfo.land_index = ainfo_data.land_index.view();
  ainfo.surft_index = ainfo_data.surft_index.view();
  ainfo.soil_index = ainfo_data.soil_index.view();
  ainfo.lice_index = ainfo_data.lice_index.view();
  ainfo.ice_fract_ij = ainfo_data.ice_fract_ij.view();
  ainfo.ice_fract_ncat_sicat = ainfo_data.ice_fract_ncat_sicat.view();
  ainfo.ti_cat_sicat = ainfo_data.ti_cat_sicat.view();
  ainfo.pond_frac_cat_sicat = ainfo_data.pond_frac_cat_sicat.view();
  ainfo.pond_depth_cat_sicat = ainfo_data.pond_depth_cat_sicat.view();
  ainfo.sstfrz_ij = ainfo_data.sstfrz_ij.view();
  ainfo.z1_uv_ij = ainfo_data.z1_uv_ij.view();
  ainfo.z1_tq_ij = ainfo_data.z1_tq_ij.view();
  ainfo.frac_surft = ainfo_data.frac_surft.view();
  ainfo.latitude = ainfo_data.latitude.view();
  ainfo.longitude = ainfo_data.longitude.view();
  ainfo.non_irrig_frac = ainfo_data.non_irrig_frac.view();
  return;
}

// ancil_info_nullify (ancil_info.f90 lines 467-526)
void ancil_info_nullify(ainfo_type& ainfo) {
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ANCIL_INFO_NULLIFY";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  return;
}

// ancil_info_dealloc (ancil_info.f90 lines 338-396)
void ancil_info_dealloc(ainfo_data_type& ainfo_data) {
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ANCIL_INFO_DEALLOC";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  ainfo_data.l_lice_surft = decltype(ainfo_data.l_lice_surft)();
  ainfo_data.soilt_pts = decltype(ainfo_data.soilt_pts)();
  ainfo_data.surft_pts = decltype(ainfo_data.surft_pts)();
  ainfo_data.sice_pts_ncat = decltype(ainfo_data.sice_pts_ncat)();
  ainfo_data.ssi_index = decltype(ainfo_data.ssi_index)();
  ainfo_data.sea_index = decltype(ainfo_data.sea_index)();
  ainfo_data.sice_index = decltype(ainfo_data.sice_index)();
  ainfo_data.fssi_ij = decltype(ainfo_data.fssi_ij)();
  ainfo_data.sea_frac = decltype(ainfo_data.sea_frac)();
  ainfo_data.sice_frac = decltype(ainfo_data.sice_frac)();
  ainfo_data.sice_frac_ncat = decltype(ainfo_data.sice_frac_ncat)();
  ainfo_data.sice_index_ncat = decltype(ainfo_data.sice_index_ncat)();
  ainfo_data.l_lice_point = decltype(ainfo_data.l_lice_point)();
  ainfo_data.l_soil_point = decltype(ainfo_data.l_soil_point)();
  ainfo_data.soilt_index = decltype(ainfo_data.soilt_index)();
  ainfo_data.frac_soilt = decltype(ainfo_data.frac_soilt)();
  ainfo_data.land_mask = decltype(ainfo_data.land_mask)();
  ainfo_data.ocn_cpl_point = decltype(ainfo_data.ocn_cpl_point)();
  ainfo_data.land_index = decltype(ainfo_data.land_index)();
  ainfo_data.surft_index = decltype(ainfo_data.surft_index)();
  ainfo_data.soil_index = decltype(ainfo_data.soil_index)();
  ainfo_data.lice_index = decltype(ainfo_data.lice_index)();
  ainfo_data.ice_fract_ij = decltype(ainfo_data.ice_fract_ij)();
  ainfo_data.ice_fract_ncat_sicat = decltype(ainfo_data.ice_fract_ncat_sicat)();
  ainfo_data.ti_cat_sicat = decltype(ainfo_data.ti_cat_sicat)();
  ainfo_data.pond_frac_cat_sicat = decltype(ainfo_data.pond_frac_cat_sicat)();
  ainfo_data.pond_depth_cat_sicat = decltype(ainfo_data.pond_depth_cat_sicat)();
  ainfo_data.sstfrz_ij = decltype(ainfo_data.sstfrz_ij)();
  ainfo_data.z1_uv_ij = decltype(ainfo_data.z1_uv_ij)();
  ainfo_data.z1_tq_ij = decltype(ainfo_data.z1_tq_ij)();
  ainfo_data.frac_surft = decltype(ainfo_data.frac_surft)();
  ainfo_data.latitude = decltype(ainfo_data.latitude)();
  ainfo_data.longitude = decltype(ainfo_data.longitude)();
  ainfo_data.non_irrig_frac = decltype(ainfo_data.non_irrig_frac)();
}

}  // namespace lfric::physics::uk
