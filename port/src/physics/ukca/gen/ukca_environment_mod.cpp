// ukca_environment_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_environment_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_environment_fields_mod.hpp"
#include "physics/ukca/modules/ukca_fieldname_mod.hpp"
#include "physics/ukca/modules/ukca_environment_req_mod.hpp"
#include "physics/ukca/modules/ukca_error_mod.hpp"
#include "physics/ukca/gen/ukca_environment_fields_mod.hpp"
#include "physics/ukca/gen/ukca_environment_req_mod.hpp"
#include "physics/ukca/gen/ukca_environment_rdim_mod.hpp"

namespace lfric::physics::uk {

// clear_environment_fields (ukca_environment_mod.f90 lines 2082-2251)
void clear_environment_fields() {
  using ukca_environment_fields_mod::environ_field_ptrs;
  using ukca_environment_fields_mod::l_environ_field_available;
  using ukca_environment_fields_mod::land_points;
  using ukca_environment_fields_mod::land_index;
  using ukca_environment_fields_mod::no_data_value;
  using ukca_environment_fields_mod::sin_declination;
  using ukca_environment_fields_mod::equation_of_time;
  using ukca_environment_fields_mod::atmospheric_ch4;
  using ukca_environment_fields_mod::atmospheric_co2;
  using ukca_environment_fields_mod::atmospheric_h2;
  using ukca_environment_fields_mod::atmospheric_n2;
  using ukca_environment_fields_mod::atmospheric_o2;
  using ukca_environment_fields_mod::atmospheric_n2o;
  using ukca_environment_fields_mod::atmospheric_cfc11;
  using ukca_environment_fields_mod::atmospheric_cfc12;
  using ukca_environment_fields_mod::atmospheric_cfc113;
  using ukca_environment_fields_mod::atmospheric_hcfc22;
  using ukca_environment_fields_mod::atmospheric_hfc125;
  using ukca_environment_fields_mod::atmospheric_hfc134a;
  using ukca_environment_fields_mod::atmospheric_mebr;
  using ukca_environment_fields_mod::atmospheric_mecl;
  using ukca_environment_fields_mod::atmospheric_ch2br2;
  using ukca_environment_fields_mod::atmospheric_chbr3;
  using ukca_environment_fields_mod::atmospheric_cfc114;
  using ukca_environment_fields_mod::atmospheric_cfc115;
  using ukca_environment_fields_mod::atmospheric_ccl4;
  using ukca_environment_fields_mod::atmospheric_meccl3;
  using ukca_environment_fields_mod::atmospheric_hcfc141b;
  using ukca_environment_fields_mod::atmospheric_hcfc142b;
  using ukca_environment_fields_mod::atmospheric_h1211;
  using ukca_environment_fields_mod::atmospheric_h1202;
  using ukca_environment_fields_mod::atmospheric_h1301;
  using ukca_environment_fields_mod::atmospheric_h2402;
  using ukca_environment_fields_mod::atmospheric_cos;
  using ukca_environment_fields_mod::latitude;
  using ukca_environment_fields_mod::longitude;
  using ukca_environment_fields_mod::sin_latitude;
  using ukca_environment_fields_mod::cos_latitude;
  using ukca_environment_fields_mod::tan_latitude;
  using ukca_environment_fields_mod::conv_cloud_lwp;
  using ukca_environment_fields_mod::tstar;
  using ukca_environment_fields_mod::zbl;
  using ukca_environment_fields_mod::rough_length;
  using ukca_environment_fields_mod::seaice_frac;
  using ukca_environment_fields_mod::pstar;
  using ukca_environment_fields_mod::surf_albedo;
  using ukca_environment_fields_mod::zhsc;
  using ukca_environment_fields_mod::u_scalar_10m;
  using ukca_environment_fields_mod::surf_hf;
  using ukca_environment_fields_mod::u_s;
  using ukca_environment_fields_mod::ch4_wetl_emiss;
  using ukca_environment_fields_mod::dms_sea_conc;
  using ukca_environment_fields_mod::chloro_sea;
  using ukca_environment_fields_mod::dust_flux;
  using ukca_environment_fields_mod::surf_wetness;
  using ukca_environment_fields_mod::kent;
  using ukca_environment_fields_mod::kent_dsc;
  using ukca_environment_fields_mod::conv_cloud_base;
  using ukca_environment_fields_mod::conv_cloud_top;
  using ukca_environment_fields_mod::ext_cg_flash;
  using ukca_environment_fields_mod::ext_ic_flash;
  using ukca_environment_fields_mod::land_sea_mask;
  using ukca_environment_fields_mod::u_rho_levels;
  using ukca_environment_fields_mod::v_rho_levels;
  using ukca_environment_fields_mod::geoph_on_theta_mlevs;
  using ukca_environment_fields_mod::theta;
  using ukca_environment_fields_mod::q;
  using ukca_environment_fields_mod::qcf;
  using ukca_environment_fields_mod::conv_cloud_amount;
  using ukca_environment_fields_mod::rho_r2;
  using ukca_environment_fields_mod::qcl;
  using ukca_environment_fields_mod::exner_rho_levels;
  using ukca_environment_fields_mod::area_cloud_fraction;
  using ukca_environment_fields_mod::cloud_frac;
  using ukca_environment_fields_mod::cloud_liq_frac;
  using ukca_environment_fields_mod::exner_theta_levels;
  using ukca_environment_fields_mod::p_rho_levels;
  using ukca_environment_fields_mod::p_theta_levels;
  using ukca_environment_fields_mod::rhokh_rdz;
  using ukca_environment_fields_mod::dtrdz;
  using ukca_environment_fields_mod::we_lim;
  using ukca_environment_fields_mod::t_frac;
  using ukca_environment_fields_mod::zrzi;
  using ukca_environment_fields_mod::we_lim_dsc;
  using ukca_environment_fields_mod::t_frac_dsc;
  using ukca_environment_fields_mod::zrzi_dsc;
  using ukca_environment_fields_mod::stcon;
  using ukca_environment_fields_mod::ls_rain3d;
  using ukca_environment_fields_mod::ls_snow3d;
  using ukca_environment_fields_mod::autoconv;
  using ukca_environment_fields_mod::accretion;
  using ukca_environment_fields_mod::pv_on_theta_mlevs;
  using ukca_environment_fields_mod::conv_rain3d;
  using ukca_environment_fields_mod::conv_snow3d;
  using ukca_environment_fields_mod::so4_sa_clim;
  using ukca_environment_fields_mod::so4_aitken;
  using ukca_environment_fields_mod::so4_accum;
  using ukca_environment_fields_mod::soot_fresh;
  using ukca_environment_fields_mod::soot_aged;
  using ukca_environment_fields_mod::ocff_fresh;
  using ukca_environment_fields_mod::ocff_aged;
  using ukca_environment_fields_mod::biogenic;
  using ukca_environment_fields_mod::sea_salt_film;
  using ukca_environment_fields_mod::sea_salt_jet;
  using ukca_environment_fields_mod::co2_interactive;
  using ukca_environment_fields_mod::rim_cry;
  using ukca_environment_fields_mod::rim_agg;
  using ukca_environment_fields_mod::vertvel;
  using ukca_environment_fields_mod::bl_tke;
  using ukca_environment_fields_mod::h2o2_offline;
  using ukca_environment_fields_mod::ho2_offline;
  using ukca_environment_fields_mod::no3_offline;
  using ukca_environment_fields_mod::o3_offline;
  using ukca_environment_fields_mod::oh_offline;
  using ukca_environment_fields_mod::dust_div1;
  using ukca_environment_fields_mod::dust_div2;
  using ukca_environment_fields_mod::dust_div3;
  using ukca_environment_fields_mod::dust_div4;
  using ukca_environment_fields_mod::dust_div5;
  using ukca_environment_fields_mod::dust_div6;
  using ukca_environment_fields_mod::interf_z;
  using ukca_environment_fields_mod::grid_surf_area;
  using ukca_environment_fields_mod::photol_rates;
  using ukca_environment_fields_mod::lscat_zhang;
  using ukca_environment_fields_mod::grid_area_fullht;
  using ukca_environment_fields_mod::grid_volume;
  using ukca_environment_fields_mod::grid_airmass;
  using ukca_environment_fields_mod::rel_humid_frac;
  using ukca_environment_fields_mod::rel_humid_frac_clr;
  using ukca_environment_fields_mod::qsvp;
  const std::string routinename = "CLEAR_ENVIRONMENT_FIELDS";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = environ_field_ptrs.size();
  for (i = 1; i <= _e1; ++i) {
  } }
  clear_land_only_fields();
  sin_declination = no_data_value;
  equation_of_time = no_data_value;
  atmospheric_ch4 = no_data_value;
  atmospheric_co2 = no_data_value;
  atmospheric_h2 = no_data_value;
  atmospheric_n2 = no_data_value;
  atmospheric_o2 = no_data_value;
  atmospheric_n2o = no_data_value;
  atmospheric_cfc11 = no_data_value;
  atmospheric_cfc12 = no_data_value;
  atmospheric_cfc113 = no_data_value;
  atmospheric_hcfc22 = no_data_value;
  atmospheric_hfc125 = no_data_value;
  atmospheric_hfc134a = no_data_value;
  atmospheric_mebr = no_data_value;
  atmospheric_mecl = no_data_value;
  atmospheric_ch2br2 = no_data_value;
  atmospheric_chbr3 = no_data_value;
  atmospheric_cfc114 = no_data_value;
  atmospheric_cfc115 = no_data_value;
  atmospheric_ccl4 = no_data_value;
  atmospheric_meccl3 = no_data_value;
  atmospheric_hcfc141b = no_data_value;
  atmospheric_hcfc142b = no_data_value;
  atmospheric_h1211 = no_data_value;
  atmospheric_h1202 = no_data_value;
  atmospheric_h1301 = no_data_value;
  atmospheric_h2402 = no_data_value;
  atmospheric_cos = no_data_value;
  if (latitude.allocated()) latitude = decltype(latitude)();
  if (longitude.allocated()) longitude = decltype(longitude)();
  if (sin_latitude.allocated()) sin_latitude = decltype(sin_latitude)();
  if (cos_latitude.allocated()) cos_latitude = decltype(cos_latitude)();
  if (tan_latitude.allocated()) tan_latitude = decltype(tan_latitude)();
  if (conv_cloud_lwp.allocated()) conv_cloud_lwp = decltype(conv_cloud_lwp)();
  if (tstar.allocated()) tstar = decltype(tstar)();
  if (zbl.allocated()) zbl = decltype(zbl)();
  if (rough_length.allocated()) rough_length = decltype(rough_length)();
  if (seaice_frac.allocated()) seaice_frac = decltype(seaice_frac)();
  if (pstar.allocated()) pstar = decltype(pstar)();
  if (surf_albedo.allocated()) surf_albedo = decltype(surf_albedo)();
  if (zhsc.allocated()) zhsc = decltype(zhsc)();
  if (u_scalar_10m.allocated()) u_scalar_10m = decltype(u_scalar_10m)();
  if (surf_hf.allocated()) surf_hf = decltype(surf_hf)();
  if (u_s.allocated()) u_s = decltype(u_s)();
  if (ch4_wetl_emiss.allocated()) ch4_wetl_emiss = decltype(ch4_wetl_emiss)();
  if (dms_sea_conc.allocated()) dms_sea_conc = decltype(dms_sea_conc)();
  if (chloro_sea.allocated()) chloro_sea = decltype(chloro_sea)();
  if (dust_flux.allocated()) dust_flux = decltype(dust_flux)();
  if (surf_wetness.allocated()) surf_wetness = decltype(surf_wetness)();
  if (kent.allocated()) kent = decltype(kent)();
  if (kent_dsc.allocated()) kent_dsc = decltype(kent_dsc)();
  if (conv_cloud_base.allocated()) conv_cloud_base = decltype(conv_cloud_base)();
  if (conv_cloud_top.allocated()) conv_cloud_top = decltype(conv_cloud_top)();
  if (land_sea_mask.allocated()) land_sea_mask = decltype(land_sea_mask)();
  if (u_rho_levels.allocated()) u_rho_levels = decltype(u_rho_levels)();
  if (v_rho_levels.allocated()) v_rho_levels = decltype(v_rho_levels)();
  if (geoph_on_theta_mlevs.allocated()) geoph_on_theta_mlevs = decltype(geoph_on_theta_mlevs)();
  if (theta.allocated()) theta = decltype(theta)();
  if (q.allocated()) q = decltype(q)();
  if (qcf.allocated()) qcf = decltype(qcf)();
  if (conv_cloud_amount.allocated()) conv_cloud_amount = decltype(conv_cloud_amount)();
  if (rho_r2.allocated()) rho_r2 = decltype(rho_r2)();
  if (qcl.allocated()) qcl = decltype(qcl)();
  if (exner_rho_levels.allocated()) exner_rho_levels = decltype(exner_rho_levels)();
  if (area_cloud_fraction.allocated()) area_cloud_fraction = decltype(area_cloud_fraction)();
  if (cloud_frac.allocated()) cloud_frac = decltype(cloud_frac)();
  if (cloud_liq_frac.allocated()) cloud_liq_frac = decltype(cloud_liq_frac)();
  if (exner_theta_levels.allocated()) exner_theta_levels = decltype(exner_theta_levels)();
  if (p_rho_levels.allocated()) p_rho_levels = decltype(p_rho_levels)();
  if (p_theta_levels.allocated()) p_theta_levels = decltype(p_theta_levels)();
  if (rhokh_rdz.allocated()) rhokh_rdz = decltype(rhokh_rdz)();
  if (dtrdz.allocated()) dtrdz = decltype(dtrdz)();
  if (we_lim.allocated()) we_lim = decltype(we_lim)();
  if (t_frac.allocated()) t_frac = decltype(t_frac)();
  if (zrzi.allocated()) zrzi = decltype(zrzi)();
  if (we_lim_dsc.allocated()) we_lim_dsc = decltype(we_lim_dsc)();
  if (t_frac_dsc.allocated()) t_frac_dsc = decltype(t_frac_dsc)();
  if (zrzi_dsc.allocated()) zrzi_dsc = decltype(zrzi_dsc)();
  if (stcon.allocated()) stcon = decltype(stcon)();
  if (ls_rain3d.allocated()) ls_rain3d = decltype(ls_rain3d)();
  if (ls_snow3d.allocated()) ls_snow3d = decltype(ls_snow3d)();
  if (autoconv.allocated()) autoconv = decltype(autoconv)();
  if (accretion.allocated()) accretion = decltype(accretion)();
  if (pv_on_theta_mlevs.allocated()) pv_on_theta_mlevs = decltype(pv_on_theta_mlevs)();
  if (conv_rain3d.allocated()) conv_rain3d = decltype(conv_rain3d)();
  if (conv_snow3d.allocated()) conv_snow3d = decltype(conv_snow3d)();
  if (so4_sa_clim.allocated()) so4_sa_clim = decltype(so4_sa_clim)();
  if (so4_aitken.allocated()) so4_aitken = decltype(so4_aitken)();
  if (so4_accum.allocated()) so4_accum = decltype(so4_accum)();
  if (soot_fresh.allocated()) soot_fresh = decltype(soot_fresh)();
  if (soot_aged.allocated()) soot_aged = decltype(soot_aged)();
  if (ocff_fresh.allocated()) ocff_fresh = decltype(ocff_fresh)();
  if (ocff_aged.allocated()) ocff_aged = decltype(ocff_aged)();
  if (biogenic.allocated()) biogenic = decltype(biogenic)();
  if (dust_div1.allocated()) dust_div1 = decltype(dust_div1)();
  if (dust_div2.allocated()) dust_div2 = decltype(dust_div2)();
  if (dust_div3.allocated()) dust_div3 = decltype(dust_div3)();
  if (dust_div4.allocated()) dust_div4 = decltype(dust_div4)();
  if (dust_div5.allocated()) dust_div5 = decltype(dust_div5)();
  if (dust_div6.allocated()) dust_div6 = decltype(dust_div6)();
  if (sea_salt_film.allocated()) sea_salt_film = decltype(sea_salt_film)();
  if (sea_salt_jet.allocated()) sea_salt_jet = decltype(sea_salt_jet)();
  if (co2_interactive.allocated()) co2_interactive = decltype(co2_interactive)();
  if (rim_cry.allocated()) rim_cry = decltype(rim_cry)();
  if (rim_agg.allocated()) rim_agg = decltype(rim_agg)();
  if (vertvel.allocated()) vertvel = decltype(vertvel)();
  if (bl_tke.allocated()) bl_tke = decltype(bl_tke)();
  if (h2o2_offline.allocated()) h2o2_offline = decltype(h2o2_offline)();
  if (ho2_offline.allocated()) ho2_offline = decltype(ho2_offline)();
  if (no3_offline.allocated()) no3_offline = decltype(no3_offline)();
  if (o3_offline.allocated()) o3_offline = decltype(o3_offline)();
  if (oh_offline.allocated()) oh_offline = decltype(oh_offline)();
  if (interf_z.allocated()) interf_z = decltype(interf_z)();
  if (grid_surf_area.allocated()) grid_surf_area = decltype(grid_surf_area)();
  if (ext_cg_flash.allocated()) ext_cg_flash = decltype(ext_cg_flash)();
  if (ext_ic_flash.allocated()) ext_ic_flash = decltype(ext_ic_flash)();
  if (photol_rates.allocated()) photol_rates = decltype(photol_rates)();
  if (lscat_zhang.allocated()) lscat_zhang = decltype(lscat_zhang)();
  if (grid_area_fullht.allocated()) grid_area_fullht = decltype(grid_area_fullht)();
  if (grid_volume.allocated()) grid_volume = decltype(grid_volume)();
  if (grid_airmass.allocated()) grid_airmass = decltype(grid_airmass)();
  if (rel_humid_frac.allocated()) rel_humid_frac = decltype(rel_humid_frac)();
  if (rel_humid_frac_clr.allocated()) rel_humid_frac_clr = decltype(rel_humid_frac_clr)();
  if (qsvp.allocated()) qsvp = decltype(qsvp)();
  for (int _i2 = l_environ_field_available.lb(1); _i2 <= l_environ_field_available.ub(1); ++_i2)
    l_environ_field_available(_i2) = false;
  if (land_index.allocated()) land_index = decltype(land_index)();
  land_points = 0;
  return;
}

// ukca_set_environment_2d_logical (ukca_environment_mod.f90 lines 1315-1436)
void ukca_set_environment_2d_logical(std::string varname, A2<lg>& field_data, int& error_code, std::string* error_message_p, std::string* error_routine_p, int* field_index_p) {
  using ukca_fieldname_mod::fldname_land_sea_mask;
  using ukca_fieldname_mod::fldname_l_tile_active;
  using ukca_environment_fields_mod::environ_field_info;
  using ukca_environment_fields_mod::l_environ_field_available;
  using ukca_environment_fields_mod::land_sea_mask;
  using ukca_environment_req_mod::l_environ_req_available;
  using ukca_error_mod::errcode_env_field_unknown;
  const std::string routinename = "UKCA_SET_ENVIRONMENT_2D_LOGICAL";
  [[maybe_unused]] int i_field = uninit_value<int>();
  [[maybe_unused]] int i1 = uninit_value<int>();
  [[maybe_unused]] int i2 = uninit_value<int>();
  [[maybe_unused]] int j1 = uninit_value<int>();
  [[maybe_unused]] int j2 = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  error_code = 0;
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  if ((!l_environ_req_available)) {
    throw std::runtime_error("ukca_set_environment_2d_logical: lines 1362-1367 not ported (not run in the BOMEX reference)");
  }
  i_field = environ_field_index(std::string(varname));
  if ((field_index_p != nullptr)) (*field_index_p) = i_field;
  if ((i_field != 0)) {
    if ((!field_data.allocated())) {
      throw std::runtime_error("ukca_set_environment_2d_logical: lines 1380-1386 not ported (not run in the BOMEX reference)");
    }
    i1 = environ_field_info(i_field).lbound_dim1;
    i2 = environ_field_info(i_field).ubound_dim1;
    j1 = environ_field_info(i_field).lbound_dim2;
    j2 = environ_field_info(i_field).ubound_dim2;
    if (((((field_data.lb(1) > i1) || (field_data.ub(1) < i2)) || (field_data.lb(2) > j1)) || (field_data.ub(2) < j2))) {
      throw std::runtime_error("ukca_set_environment_2d_logical: lines 1394-1400 not ported (not run in the BOMEX reference)");
    }
  }
  { const auto _c1 = varname;
  if (_c1 == fldname_land_sea_mask) {
    if ((i_field != 0)) {
      set_field_2d_logical(i_field, i1, i2, j1, j2, field_data, land_sea_mask);
      locate_land_points();
      clear_land_only_fields();
    }
  }
  else if (_c1 == fldname_l_tile_active) {
    throw std::runtime_error("ukca_set_environment_2d_logical: lines 1419-1419 not ported (not run in the BOMEX reference)");
  }
  else {
    error_code = errcode_env_field_unknown;
    if ((error_message_p != nullptr)) (*error_message_p) = (std::string((std::string("Unknown name for 2D logical environmental input field: ''") + std::string(ftrim(std::string(varname))))) + std::string("''"));
    if ((error_routine_p != nullptr)) (*error_routine_p) = routinename;
    return;
  }
  }
  if ((i_field != 0)) l_environ_field_available(i_field) = true;
  return;
}

// ukca_set_environment_0d_real (ukca_environment_mod.f90 lines 420-580)
void ukca_set_environment_0d_real(std::string varname, double field_data, int& error_code, std::string* error_message_p, std::string* error_routine_p, int* field_index_p) {
  using ukca_fieldname_mod::fldname_sin_declination;
  using ukca_fieldname_mod::fldname_equation_of_time;
  using ukca_fieldname_mod::fldname_atmospheric_ch4;
  using ukca_fieldname_mod::fldname_atmospheric_co2;
  using ukca_fieldname_mod::fldname_atmospheric_h2;
  using ukca_fieldname_mod::fldname_atmospheric_n2;
  using ukca_fieldname_mod::fldname_atmospheric_o2;
  using ukca_fieldname_mod::fldname_atmospheric_n2o;
  using ukca_fieldname_mod::fldname_atmospheric_cfc11;
  using ukca_fieldname_mod::fldname_atmospheric_cfc12;
  using ukca_fieldname_mod::fldname_atmospheric_cfc113;
  using ukca_fieldname_mod::fldname_atmospheric_hcfc22;
  using ukca_fieldname_mod::fldname_atmospheric_hfc125;
  using ukca_fieldname_mod::fldname_atmospheric_hfc134a;
  using ukca_fieldname_mod::fldname_atmospheric_mebr;
  using ukca_fieldname_mod::fldname_atmospheric_mecl;
  using ukca_fieldname_mod::fldname_atmospheric_ch2br2;
  using ukca_fieldname_mod::fldname_atmospheric_chbr3;
  using ukca_fieldname_mod::fldname_atmospheric_cfc114;
  using ukca_fieldname_mod::fldname_atmospheric_cfc115;
  using ukca_fieldname_mod::fldname_atmospheric_ccl4;
  using ukca_fieldname_mod::fldname_atmospheric_meccl3;
  using ukca_fieldname_mod::fldname_atmospheric_hcfc141b;
  using ukca_fieldname_mod::fldname_atmospheric_hcfc142b;
  using ukca_fieldname_mod::fldname_atmospheric_h1211;
  using ukca_fieldname_mod::fldname_atmospheric_h1202;
  using ukca_fieldname_mod::fldname_atmospheric_h1301;
  using ukca_fieldname_mod::fldname_atmospheric_h2402;
  using ukca_fieldname_mod::fldname_atmospheric_cos;
  using ukca_environment_fields_mod::l_environ_field_available;
  using ukca_environment_fields_mod::sin_declination;
  using ukca_environment_fields_mod::equation_of_time;
  using ukca_environment_req_mod::l_environ_req_available;
  using ukca_error_mod::errcode_env_field_unknown;
  const std::string routinename = "UKCA_SET_ENVIRONMENT_0D_REAL";
  [[maybe_unused]] int i_field = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  error_code = 0;
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  if ((!l_environ_req_available)) {
    throw std::runtime_error("ukca_set_environment_0d_real: lines 489-494 not ported (not run in the BOMEX reference)");
  }
  i_field = environ_field_index(std::string(varname));
  if ((field_index_p != nullptr)) (*field_index_p) = i_field;
  { const auto _c1 = varname;
  if (_c1 == fldname_sin_declination) {
    set_field_0d_real(i_field, field_data, sin_declination);
  }
  else if (_c1 == fldname_equation_of_time) {
    set_field_0d_real(i_field, field_data, equation_of_time);
  }
  else if (_c1 == fldname_atmospheric_ch4) {
    throw std::runtime_error("ukca_set_environment_0d_real: lines 508-508 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_atmospheric_co2) {
    throw std::runtime_error("ukca_set_environment_0d_real: lines 510-510 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_atmospheric_h2) {
    throw std::runtime_error("ukca_set_environment_0d_real: lines 512-512 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_atmospheric_n2) {
    throw std::runtime_error("ukca_set_environment_0d_real: lines 514-514 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_atmospheric_o2) {
    throw std::runtime_error("ukca_set_environment_0d_real: lines 516-516 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_atmospheric_n2o) {
    throw std::runtime_error("ukca_set_environment_0d_real: lines 518-518 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_atmospheric_cfc11) {
    throw std::runtime_error("ukca_set_environment_0d_real: lines 520-520 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_atmospheric_cfc12) {
    throw std::runtime_error("ukca_set_environment_0d_real: lines 522-522 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_atmospheric_cfc113) {
    throw std::runtime_error("ukca_set_environment_0d_real: lines 524-524 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_atmospheric_hcfc22) {
    throw std::runtime_error("ukca_set_environment_0d_real: lines 526-526 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_atmospheric_hfc125) {
    throw std::runtime_error("ukca_set_environment_0d_real: lines 528-528 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_atmospheric_hfc134a) {
    throw std::runtime_error("ukca_set_environment_0d_real: lines 530-530 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_atmospheric_mebr) {
    throw std::runtime_error("ukca_set_environment_0d_real: lines 532-532 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_atmospheric_mecl) {
    throw std::runtime_error("ukca_set_environment_0d_real: lines 534-534 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_atmospheric_ch2br2) {
    throw std::runtime_error("ukca_set_environment_0d_real: lines 536-536 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_atmospheric_chbr3) {
    throw std::runtime_error("ukca_set_environment_0d_real: lines 538-538 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_atmospheric_cfc114) {
    throw std::runtime_error("ukca_set_environment_0d_real: lines 540-540 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_atmospheric_cfc115) {
    throw std::runtime_error("ukca_set_environment_0d_real: lines 542-542 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_atmospheric_ccl4) {
    throw std::runtime_error("ukca_set_environment_0d_real: lines 544-544 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_atmospheric_meccl3) {
    throw std::runtime_error("ukca_set_environment_0d_real: lines 546-546 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_atmospheric_hcfc141b) {
    throw std::runtime_error("ukca_set_environment_0d_real: lines 548-548 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_atmospheric_hcfc142b) {
    throw std::runtime_error("ukca_set_environment_0d_real: lines 550-550 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_atmospheric_h1211) {
    throw std::runtime_error("ukca_set_environment_0d_real: lines 552-552 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_atmospheric_h1202) {
    throw std::runtime_error("ukca_set_environment_0d_real: lines 554-554 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_atmospheric_h1301) {
    throw std::runtime_error("ukca_set_environment_0d_real: lines 556-556 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_atmospheric_h2402) {
    throw std::runtime_error("ukca_set_environment_0d_real: lines 558-558 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_atmospheric_cos) {
    throw std::runtime_error("ukca_set_environment_0d_real: lines 560-560 not ported (not run in the BOMEX reference)");
  }
  else {
    set_env_2d_from_0d_real(std::string(varname), i_field, field_data, error_code);
  }
  }
  if ((error_code == errcode_env_field_unknown)) {
    throw std::runtime_error("ukca_set_environment_0d_real: lines 567-572 not ported (not run in the BOMEX reference)");
  }
  if ((i_field != 0)) l_environ_field_available(i_field) = true;
  return;
}

// ukca_set_environment_2d_integer (ukca_environment_mod.f90 lines 1195-1311)
void ukca_set_environment_2d_integer(std::string varname, A2<int>& field_data, int& error_code, std::string* error_message_p, std::string* error_routine_p, int* field_index_p) {
  using ukca_fieldname_mod::fldname_kent;
  using ukca_fieldname_mod::fldname_kent_dsc;
  using ukca_fieldname_mod::fldname_conv_cloud_base;
  using ukca_fieldname_mod::fldname_conv_cloud_top;
  using ukca_fieldname_mod::fldname_lscat_zhang;
  using ukca_environment_fields_mod::environ_field_info;
  using ukca_environment_fields_mod::l_environ_field_available;
  using ukca_environment_fields_mod::kent;
  using ukca_environment_fields_mod::kent_dsc;
  using ukca_environment_fields_mod::conv_cloud_base;
  using ukca_environment_fields_mod::conv_cloud_top;
  using ukca_environment_req_mod::l_environ_req_available;
  using ukca_error_mod::errcode_env_field_unknown;
  const std::string routinename = "UKCA_SET_ENVIRONMENT_2D_INTEGER";
  [[maybe_unused]] int i_field = uninit_value<int>();
  [[maybe_unused]] int i1 = uninit_value<int>();
  [[maybe_unused]] int i2 = uninit_value<int>();
  [[maybe_unused]] int j1 = uninit_value<int>();
  [[maybe_unused]] int j2 = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  error_code = 0;
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  if ((!l_environ_req_available)) {
    throw std::runtime_error("ukca_set_environment_2d_integer: lines 1239-1244 not ported (not run in the BOMEX reference)");
  }
  i_field = environ_field_index(std::string(varname));
  if ((field_index_p != nullptr)) (*field_index_p) = i_field;
  if ((i_field != 0)) {
    if ((!field_data.allocated())) {
      throw std::runtime_error("ukca_set_environment_2d_integer: lines 1257-1263 not ported (not run in the BOMEX reference)");
    }
    i1 = environ_field_info(i_field).lbound_dim1;
    i2 = environ_field_info(i_field).ubound_dim1;
    j1 = environ_field_info(i_field).lbound_dim2;
    j2 = environ_field_info(i_field).ubound_dim2;
    if (((((field_data.lb(1) > i1) || (field_data.ub(1) < i2)) || (field_data.lb(2) > j1)) || (field_data.ub(2) < j2))) {
      throw std::runtime_error("ukca_set_environment_2d_integer: lines 1271-1277 not ported (not run in the BOMEX reference)");
    }
  }
  { const auto _c1 = varname;
  if (_c1 == fldname_kent) {
    set_field_2d_integer(i_field, i1, i2, j1, j2, field_data, kent);
  }
  else if (_c1 == fldname_kent_dsc) {
    set_field_2d_integer(i_field, i1, i2, j1, j2, field_data, kent_dsc);
  }
  else if (_c1 == fldname_conv_cloud_base) {
    set_field_2d_integer(i_field, i1, i2, j1, j2, field_data, conv_cloud_base);
  }
  else if (_c1 == fldname_conv_cloud_top) {
    set_field_2d_integer(i_field, i1, i2, j1, j2, field_data, conv_cloud_top);
  }
  else if (_c1 == fldname_lscat_zhang) {
    throw std::runtime_error("ukca_set_environment_2d_integer: lines 1294-1294 not ported (not run in the BOMEX reference)");
  }
  else {
    error_code = errcode_env_field_unknown;
    if ((error_message_p != nullptr)) (*error_message_p) = (std::string((std::string("Unknown name for 2D integer environmental input field: ''") + std::string(ftrim(std::string(varname))))) + std::string("''"));
    if ((error_routine_p != nullptr)) (*error_routine_p) = routinename;
    return;
  }
  }
  if ((i_field != 0)) l_environ_field_available(i_field) = true;
  return;
}

// ukca_set_environment_2d_real (ukca_environment_mod.f90 lines 943-1191)
void ukca_set_environment_2d_real(std::string varname, A2<double>& field_data, int& error_code, std::string* error_message_p, std::string* error_routine_p, int* field_index_p) {
  using ukca_fieldname_mod::fldname_latitude;
  using ukca_fieldname_mod::fldname_longitude;
  using ukca_fieldname_mod::fldname_sin_latitude;
  using ukca_fieldname_mod::fldname_cos_latitude;
  using ukca_fieldname_mod::fldname_tan_latitude;
  using ukca_fieldname_mod::fldname_conv_cloud_lwp;
  using ukca_fieldname_mod::fldname_tstar;
  using ukca_fieldname_mod::fldname_zbl;
  using ukca_fieldname_mod::fldname_rough_length;
  using ukca_fieldname_mod::fldname_seaice_frac;
  using ukca_fieldname_mod::fldname_frac_types;
  using ukca_fieldname_mod::fldname_laift_lp;
  using ukca_fieldname_mod::fldname_canhtft_lp;
  using ukca_fieldname_mod::fldname_tstar_tile;
  using ukca_fieldname_mod::fldname_z0tile_lp;
  using ukca_fieldname_mod::fldname_pstar;
  using ukca_fieldname_mod::fldname_surf_albedo;
  using ukca_fieldname_mod::fldname_zhsc;
  using ukca_fieldname_mod::fldname_u_scalar_10m;
  using ukca_fieldname_mod::fldname_surf_hf;
  using ukca_fieldname_mod::fldname_u_s;
  using ukca_fieldname_mod::fldname_ch4_wetl_emiss;
  using ukca_fieldname_mod::fldname_dms_sea_conc;
  using ukca_fieldname_mod::fldname_chloro_sea;
  using ukca_fieldname_mod::fldname_dust_flux_div1;
  using ukca_fieldname_mod::fldname_dust_flux_div2;
  using ukca_fieldname_mod::fldname_dust_flux_div3;
  using ukca_fieldname_mod::fldname_dust_flux_div4;
  using ukca_fieldname_mod::fldname_dust_flux_div5;
  using ukca_fieldname_mod::fldname_dust_flux_div6;
  using ukca_fieldname_mod::fldname_surf_wetness;
  using ukca_fieldname_mod::fldname_ext_cg_flash;
  using ukca_fieldname_mod::fldname_ext_ic_flash;
  using ukca_fieldname_mod::fldname_grid_surf_area;
  using ukca_fieldname_mod::fldname_photol_rates;
  using ukca_environment_fields_mod::environ_field_info;
  using ukca_environment_fields_mod::l_environ_field_available;
  using ukca_environment_fields_mod::no_bound_value;
  using ukca_environment_fields_mod::k1_dust_flux;
  using ukca_environment_fields_mod::k2_dust_flux;
  using ukca_environment_fields_mod::latitude;
  using ukca_environment_fields_mod::longitude;
  using ukca_environment_fields_mod::sin_latitude;
  using ukca_environment_fields_mod::cos_latitude;
  using ukca_environment_fields_mod::tan_latitude;
  using ukca_environment_fields_mod::conv_cloud_lwp;
  using ukca_environment_fields_mod::tstar;
  using ukca_environment_fields_mod::zbl;
  using ukca_environment_fields_mod::rough_length;
  using ukca_environment_fields_mod::seaice_frac;
  using ukca_environment_fields_mod::pstar;
  using ukca_environment_fields_mod::surf_albedo;
  using ukca_environment_fields_mod::zhsc;
  using ukca_environment_fields_mod::u_s;
  using ukca_environment_fields_mod::dust_flux;
  using ukca_environment_req_mod::l_environ_req_available;
  const std::string routinename = "UKCA_SET_ENVIRONMENT_2D_REAL";
  static A1<std::string> fldnames_4d_real = mk1<std::string>(1, {std::string(fldname_photol_rates)});
  [[maybe_unused]] int i_field = uninit_value<int>();
  [[maybe_unused]] int i1 = uninit_value<int>();
  [[maybe_unused]] int i2 = uninit_value<int>();
  [[maybe_unused]] int j1 = uninit_value<int>();
  [[maybe_unused]] int j2 = uninit_value<int>();
  [[maybe_unused]] int k1 = uninit_value<int>();
  [[maybe_unused]] int k2 = uninit_value<int>();
  [[maybe_unused]] int n1 = uninit_value<int>();
  [[maybe_unused]] int n2 = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  error_code = 0;
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  if ((!l_environ_req_available)) {
    throw std::runtime_error("ukca_set_environment_2d_real: lines 995-1000 not ported (not run in the BOMEX reference)");
  }
  i_field = environ_field_index(std::string(varname));
  if ((field_index_p != nullptr)) (*field_index_p) = i_field;
  if ((i_field != 0)) {
    if ((!field_data.allocated())) {
      throw std::runtime_error("ukca_set_environment_2d_real: lines 1010-1015 not ported (not run in the BOMEX reference)");
    }
  }
  if ([&]() { for (int _i1 = 1; _i1 <= 1; ++_i1) if ((fstreq(std::string(fldnames_4d_real(_i1)), std::string(varname)))) return true; return false; }()) {
    throw std::runtime_error("ukca_set_environment_2d_real: lines 1023-1055 not ported (not run in the BOMEX reference)");
  }
  if ((i_field != 0)) {
    i1 = environ_field_info(i_field).lbound_dim1;
    i2 = environ_field_info(i_field).ubound_dim1;
    j1 = environ_field_info(i_field).lbound_dim2;
    j2 = environ_field_info(i_field).ubound_dim2;
    if ((i2 == no_bound_value)) {
      throw std::runtime_error("ukca_set_environment_2d_real: lines 1071-1074 not ported (not run in the BOMEX reference)");
    } else if ((((((field_data.lb(1) > i1) || (field_data.ub(1) < i2)) || (field_data.lb(2) > j1)) || (field_data.ub(2) < j2)) || ((environ_field_info(i_field).l_land_only && (((field_data.lb(1) != i1) || (field_data.ub(1) != i2))))))) {
      throw std::runtime_error("ukca_set_environment_2d_real: lines 1082-1085 not ported (not run in the BOMEX reference)");
    }
    if ((error_code != 0)) {
      throw std::runtime_error("ukca_set_environment_2d_real: lines 1088-1090 not ported (not run in the BOMEX reference)");
    }
  }
  { const auto _c2 = varname;
  if (_c2 == fldname_latitude) {
    set_field_2d_real(i_field, i1, i2, j1, j2, field_data, latitude);
  }
  else if (_c2 == fldname_longitude) {
    set_field_2d_real(i_field, i1, i2, j1, j2, field_data, longitude);
  }
  else if (_c2 == fldname_sin_latitude) {
    set_field_2d_real(i_field, i1, i2, j1, j2, field_data, sin_latitude);
  }
  else if (_c2 == fldname_cos_latitude) {
    set_field_2d_real(i_field, i1, i2, j1, j2, field_data, cos_latitude);
  }
  else if (_c2 == fldname_tan_latitude) {
    set_field_2d_real(i_field, i1, i2, j1, j2, field_data, tan_latitude);
  }
  else if (_c2 == fldname_conv_cloud_lwp) {
    set_field_2d_real(i_field, i1, i2, j1, j2, field_data, conv_cloud_lwp);
  }
  else if (_c2 == fldname_tstar) {
    set_field_2d_real(i_field, i1, i2, j1, j2, field_data, tstar);
  }
  else if (_c2 == fldname_zbl) {
    set_field_2d_real(i_field, i1, i2, j1, j2, field_data, zbl);
  }
  else if (_c2 == fldname_rough_length) {
    set_field_2d_real(i_field, i1, i2, j1, j2, field_data, rough_length);
  }
  else if (_c2 == fldname_seaice_frac) {
    set_field_2d_real(i_field, i1, i2, j1, j2, field_data, seaice_frac);
  }
  else if (_c2 == fldname_frac_types) {
    throw std::runtime_error("ukca_set_environment_2d_real: lines 1118-1118 not ported (not run in the BOMEX reference)");
  }
  else if (_c2 == fldname_laift_lp) {
    throw std::runtime_error("ukca_set_environment_2d_real: lines 1120-1120 not ported (not run in the BOMEX reference)");
  }
  else if (_c2 == fldname_canhtft_lp) {
    throw std::runtime_error("ukca_set_environment_2d_real: lines 1122-1122 not ported (not run in the BOMEX reference)");
  }
  else if (_c2 == fldname_tstar_tile) {
    throw std::runtime_error("ukca_set_environment_2d_real: lines 1124-1124 not ported (not run in the BOMEX reference)");
  }
  else if (_c2 == fldname_z0tile_lp) {
    throw std::runtime_error("ukca_set_environment_2d_real: lines 1126-1126 not ported (not run in the BOMEX reference)");
  }
  else if (_c2 == fldname_pstar) {
    set_field_2d_real(i_field, i1, i2, j1, j2, field_data, pstar);
  }
  else if (_c2 == fldname_surf_albedo) {
    set_field_2d_real(i_field, i1, i2, j1, j2, field_data, surf_albedo);
  }
  else if (_c2 == fldname_zhsc) {
    set_field_2d_real(i_field, i1, i2, j1, j2, field_data, zhsc);
  }
  else if (_c2 == fldname_u_scalar_10m) {
    throw std::runtime_error("ukca_set_environment_2d_real: lines 1134-1134 not ported (not run in the BOMEX reference)");
  }
  else if (_c2 == fldname_surf_hf) {
    throw std::runtime_error("ukca_set_environment_2d_real: lines 1136-1136 not ported (not run in the BOMEX reference)");
  }
  else if (_c2 == fldname_u_s) {
    set_field_2d_real(i_field, i1, i2, j1, j2, field_data, u_s);
  }
  else if (_c2 == fldname_ch4_wetl_emiss) {
    throw std::runtime_error("ukca_set_environment_2d_real: lines 1140-1140 not ported (not run in the BOMEX reference)");
  }
  else if (_c2 == fldname_dms_sea_conc) {
    throw std::runtime_error("ukca_set_environment_2d_real: lines 1142-1142 not ported (not run in the BOMEX reference)");
  }
  else if (_c2 == fldname_chloro_sea) {
    throw std::runtime_error("ukca_set_environment_2d_real: lines 1144-1144 not ported (not run in the BOMEX reference)");
  }
  else if (_c2 == fldname_dust_flux_div1) {
    set_field_2d_real_k(i_field, i1, i2, j1, j2, k1_dust_flux, k2_dust_flux, 1, field_data, dust_flux);
  }
  else if (_c2 == fldname_dust_flux_div2) {
    set_field_2d_real_k(i_field, i1, i2, j1, j2, k1_dust_flux, k2_dust_flux, 2, field_data, dust_flux);
  }
  else if (_c2 == fldname_dust_flux_div3) {
    set_field_2d_real_k(i_field, i1, i2, j1, j2, k1_dust_flux, k2_dust_flux, 3, field_data, dust_flux);
  }
  else if (_c2 == fldname_dust_flux_div4) {
    set_field_2d_real_k(i_field, i1, i2, j1, j2, k1_dust_flux, k2_dust_flux, 4, field_data, dust_flux);
  }
  else if (_c2 == fldname_dust_flux_div5) {
    set_field_2d_real_k(i_field, i1, i2, j1, j2, k1_dust_flux, k2_dust_flux, 5, field_data, dust_flux);
  }
  else if (_c2 == fldname_dust_flux_div6) {
    set_field_2d_real_k(i_field, i1, i2, j1, j2, k1_dust_flux, k2_dust_flux, 6, field_data, dust_flux);
  }
  else if (_c2 == fldname_surf_wetness) {
    throw std::runtime_error("ukca_set_environment_2d_real: lines 1166-1166 not ported (not run in the BOMEX reference)");
  }
  else if (_c2 == fldname_grid_surf_area) {
    throw std::runtime_error("ukca_set_environment_2d_real: lines 1168-1168 not ported (not run in the BOMEX reference)");
  }
  else if (_c2 == fldname_ext_cg_flash) {
    throw std::runtime_error("ukca_set_environment_2d_real: lines 1170-1170 not ported (not run in the BOMEX reference)");
  }
  else if (_c2 == fldname_ext_ic_flash) {
    throw std::runtime_error("ukca_set_environment_2d_real: lines 1172-1172 not ported (not run in the BOMEX reference)");
  }
  else {
    if ((!([&]() { for (int _i3 = 1; _i3 <= 1; ++_i3) if ((fstreq(std::string(fldnames_4d_real(_i3)), std::string(varname)))) return true; return false; }()))) {
      throw std::runtime_error("ukca_set_environment_2d_real: lines 1176-1182 not ported (not run in the BOMEX reference)");
    }
  }
  }
  if ((i_field != 0)) l_environ_field_available(i_field) = true;
  return;
}

// ukca_set_environment_3d_real (ukca_environment_mod.f90 lines 1440-1712)
void ukca_set_environment_3d_real(std::string varname, A3<double>& field_data, int& error_code, std::string* error_message_p, std::string* error_routine_p, int* field_index_p) {
  using ukca_fieldname_mod::fldname_u_rho_levels;
  using ukca_fieldname_mod::fldname_v_rho_levels;
  using ukca_fieldname_mod::fldname_geoph_on_theta_mlevs;
  using ukca_fieldname_mod::fldname_theta;
  using ukca_fieldname_mod::fldname_q;
  using ukca_fieldname_mod::fldname_qcf;
  using ukca_fieldname_mod::fldname_conv_cloud_amount;
  using ukca_fieldname_mod::fldname_rho_r2;
  using ukca_fieldname_mod::fldname_qcl;
  using ukca_fieldname_mod::fldname_exner_rho_levels;
  using ukca_fieldname_mod::fldname_area_cloud_fraction;
  using ukca_fieldname_mod::fldname_cloud_frac;
  using ukca_fieldname_mod::fldname_cloud_liq_frac;
  using ukca_fieldname_mod::fldname_exner_theta_levels;
  using ukca_fieldname_mod::fldname_p_rho_levels;
  using ukca_fieldname_mod::fldname_p_theta_levels;
  using ukca_fieldname_mod::fldname_rhokh_rdz;
  using ukca_fieldname_mod::fldname_dtrdz;
  using ukca_fieldname_mod::fldname_we_lim;
  using ukca_fieldname_mod::fldname_t_frac;
  using ukca_fieldname_mod::fldname_zrzi;
  using ukca_fieldname_mod::fldname_we_lim_dsc;
  using ukca_fieldname_mod::fldname_t_frac_dsc;
  using ukca_fieldname_mod::fldname_zrzi_dsc;
  using ukca_fieldname_mod::fldname_stcon;
  using ukca_fieldname_mod::fldname_ls_rain3d;
  using ukca_fieldname_mod::fldname_ls_snow3d;
  using ukca_fieldname_mod::fldname_autoconv;
  using ukca_fieldname_mod::fldname_accretion;
  using ukca_fieldname_mod::fldname_pv_on_theta_mlevs;
  using ukca_fieldname_mod::fldname_conv_rain3d;
  using ukca_fieldname_mod::fldname_conv_snow3d;
  using ukca_fieldname_mod::fldname_so4_sa_clim;
  using ukca_fieldname_mod::fldname_so4_aitken;
  using ukca_fieldname_mod::fldname_so4_accum;
  using ukca_fieldname_mod::fldname_soot_fresh;
  using ukca_fieldname_mod::fldname_soot_aged;
  using ukca_fieldname_mod::fldname_ocff_fresh;
  using ukca_fieldname_mod::fldname_ocff_aged;
  using ukca_fieldname_mod::fldname_biogenic;
  using ukca_fieldname_mod::fldname_sea_salt_film;
  using ukca_fieldname_mod::fldname_sea_salt_jet;
  using ukca_fieldname_mod::fldname_co2_interactive;
  using ukca_fieldname_mod::fldname_rim_cry;
  using ukca_fieldname_mod::fldname_rim_agg;
  using ukca_fieldname_mod::fldname_vertvel;
  using ukca_fieldname_mod::fldname_bl_tke;
  using ukca_fieldname_mod::fldname_h2o2_offline;
  using ukca_fieldname_mod::fldname_ho2_offline;
  using ukca_fieldname_mod::fldname_no3_offline;
  using ukca_fieldname_mod::fldname_o3_offline;
  using ukca_fieldname_mod::fldname_oh_offline;
  using ukca_fieldname_mod::fldname_dust_div1;
  using ukca_fieldname_mod::fldname_dust_div2;
  using ukca_fieldname_mod::fldname_dust_div3;
  using ukca_fieldname_mod::fldname_dust_div4;
  using ukca_fieldname_mod::fldname_dust_div5;
  using ukca_fieldname_mod::fldname_dust_div6;
  using ukca_fieldname_mod::fldname_interf_z;
  using ukca_fieldname_mod::fldname_grid_area_fullht;
  using ukca_fieldname_mod::fldname_grid_volume;
  using ukca_fieldname_mod::fldname_grid_airmass;
  using ukca_fieldname_mod::fldname_rel_humid_frac;
  using ukca_fieldname_mod::fldname_rel_humid_frac_clr;
  using ukca_fieldname_mod::fldname_qsvp;
  using ukca_environment_fields_mod::environ_field_info;
  using ukca_environment_fields_mod::l_environ_field_available;
  using ukca_environment_fields_mod::theta;
  using ukca_environment_fields_mod::q;
  using ukca_environment_fields_mod::qcf;
  using ukca_environment_fields_mod::conv_cloud_amount;
  using ukca_environment_fields_mod::rho_r2;
  using ukca_environment_fields_mod::qcl;
  using ukca_environment_fields_mod::exner_rho_levels;
  using ukca_environment_fields_mod::area_cloud_fraction;
  using ukca_environment_fields_mod::cloud_frac;
  using ukca_environment_fields_mod::cloud_liq_frac;
  using ukca_environment_fields_mod::exner_theta_levels;
  using ukca_environment_fields_mod::p_rho_levels;
  using ukca_environment_fields_mod::p_theta_levels;
  using ukca_environment_fields_mod::rhokh_rdz;
  using ukca_environment_fields_mod::dtrdz;
  using ukca_environment_fields_mod::we_lim;
  using ukca_environment_fields_mod::t_frac;
  using ukca_environment_fields_mod::zrzi;
  using ukca_environment_fields_mod::we_lim_dsc;
  using ukca_environment_fields_mod::t_frac_dsc;
  using ukca_environment_fields_mod::zrzi_dsc;
  using ukca_environment_fields_mod::ls_rain3d;
  using ukca_environment_fields_mod::ls_snow3d;
  using ukca_environment_fields_mod::autoconv;
  using ukca_environment_fields_mod::accretion;
  using ukca_environment_fields_mod::conv_rain3d;
  using ukca_environment_fields_mod::conv_snow3d;
  using ukca_environment_fields_mod::rim_cry;
  using ukca_environment_fields_mod::rim_agg;
  using ukca_environment_fields_mod::rel_humid_frac_clr;
  using ukca_environment_req_mod::l_environ_req_available;
  using ukca_error_mod::errcode_env_field_unknown;
  const std::string routinename = "UKCA_SET_ENVIRONMENT_3D_REAL";
  [[maybe_unused]] int i_field = uninit_value<int>();
  [[maybe_unused]] int i1 = uninit_value<int>();
  [[maybe_unused]] int i2 = uninit_value<int>();
  [[maybe_unused]] int j1 = uninit_value<int>();
  [[maybe_unused]] int j2 = uninit_value<int>();
  [[maybe_unused]] int k1 = uninit_value<int>();
  [[maybe_unused]] int k2 = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  error_code = 0;
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  if ((!l_environ_req_available)) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1486-1491 not ported (not run in the BOMEX reference)");
  }
  i_field = environ_field_index(std::string(varname));
  if ((field_index_p != nullptr)) (*field_index_p) = i_field;
  if ((i_field != 0)) {
    if ((!field_data.allocated())) {
      throw std::runtime_error("ukca_set_environment_3d_real: lines 1504-1509 not ported (not run in the BOMEX reference)");
    }
    i1 = environ_field_info(i_field).lbound_dim1;
    i2 = environ_field_info(i_field).ubound_dim1;
    j1 = environ_field_info(i_field).lbound_dim2;
    j2 = environ_field_info(i_field).ubound_dim2;
    k1 = environ_field_info(i_field).lbound_dim3;
    k2 = environ_field_info(i_field).ubound_dim3;
    if (((((((field_data.lb(1) > i1) || (field_data.ub(1) < i2)) || (field_data.lb(2) > j1)) || (field_data.ub(2) < j2)) || (field_data.lb(3) > k1)) || (field_data.ub(3) < k2))) {
      throw std::runtime_error("ukca_set_environment_3d_real: lines 1520-1526 not ported (not run in the BOMEX reference)");
    }
  }
  { const auto _c1 = varname;
  if (_c1 == fldname_u_rho_levels) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1534-1535 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_v_rho_levels) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1537-1538 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_geoph_on_theta_mlevs) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1540-1541 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_theta) {
    set_field_3d_real(i_field, i1, i2, j1, j2, k1, k2, field_data, theta);
  }
  else if (_c1 == fldname_q) {
    set_field_3d_real(i_field, i1, i2, j1, j2, k1, k2, field_data, q);
  }
  else if (_c1 == fldname_qcf) {
    set_field_3d_real(i_field, i1, i2, j1, j2, k1, k2, field_data, qcf);
  }
  else if (_c1 == fldname_conv_cloud_amount) {
    set_field_3d_real(i_field, i1, i2, j1, j2, k1, k2, field_data, conv_cloud_amount);
  }
  else if (_c1 == fldname_rho_r2) {
    set_field_3d_real(i_field, i1, i2, j1, j2, k1, k2, field_data, rho_r2);
  }
  else if (_c1 == fldname_qcl) {
    set_field_3d_real(i_field, i1, i2, j1, j2, k1, k2, field_data, qcl);
  }
  else if (_c1 == fldname_exner_rho_levels) {
    set_field_3d_real(i_field, i1, i2, j1, j2, k1, k2, field_data, exner_rho_levels);
  }
  else if (_c1 == fldname_area_cloud_fraction) {
    set_field_3d_real(i_field, i1, i2, j1, j2, k1, k2, field_data, area_cloud_fraction);
  }
  else if (_c1 == fldname_cloud_frac) {
    set_field_3d_real(i_field, i1, i2, j1, j2, k1, k2, field_data, cloud_frac);
  }
  else if (_c1 == fldname_cloud_liq_frac) {
    set_field_3d_real(i_field, i1, i2, j1, j2, k1, k2, field_data, cloud_liq_frac);
  }
  else if (_c1 == fldname_exner_theta_levels) {
    set_field_3d_real(i_field, i1, i2, j1, j2, k1, k2, field_data, exner_theta_levels);
  }
  else if (_c1 == fldname_p_rho_levels) {
    set_field_3d_real(i_field, i1, i2, j1, j2, k1, k2, field_data, p_rho_levels);
  }
  else if (_c1 == fldname_p_theta_levels) {
    set_field_3d_real(i_field, i1, i2, j1, j2, k1, k2, field_data, p_theta_levels);
  }
  else if (_c1 == fldname_rhokh_rdz) {
    set_field_3d_real(i_field, i1, i2, j1, j2, k1, k2, field_data, rhokh_rdz);
  }
  else if (_c1 == fldname_dtrdz) {
    set_field_3d_real(i_field, i1, i2, j1, j2, k1, k2, field_data, dtrdz);
  }
  else if (_c1 == fldname_we_lim) {
    set_field_3d_real(i_field, i1, i2, j1, j2, k1, k2, field_data, we_lim);
  }
  else if (_c1 == fldname_t_frac) {
    set_field_3d_real(i_field, i1, i2, j1, j2, k1, k2, field_data, t_frac);
  }
  else if (_c1 == fldname_zrzi) {
    set_field_3d_real(i_field, i1, i2, j1, j2, k1, k2, field_data, zrzi);
  }
  else if (_c1 == fldname_we_lim_dsc) {
    set_field_3d_real(i_field, i1, i2, j1, j2, k1, k2, field_data, we_lim_dsc);
  }
  else if (_c1 == fldname_t_frac_dsc) {
    set_field_3d_real(i_field, i1, i2, j1, j2, k1, k2, field_data, t_frac_dsc);
  }
  else if (_c1 == fldname_zrzi_dsc) {
    set_field_3d_real(i_field, i1, i2, j1, j2, k1, k2, field_data, zrzi_dsc);
  }
  else if (_c1 == fldname_stcon) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1595-1595 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_ls_rain3d) {
    set_field_3d_real(i_field, i1, i2, j1, j2, k1, k2, field_data, ls_rain3d);
  }
  else if (_c1 == fldname_ls_snow3d) {
    set_field_3d_real(i_field, i1, i2, j1, j2, k1, k2, field_data, ls_snow3d);
  }
  else if (_c1 == fldname_autoconv) {
    set_field_3d_real(i_field, i1, i2, j1, j2, k1, k2, field_data, autoconv);
  }
  else if (_c1 == fldname_accretion) {
    set_field_3d_real(i_field, i1, i2, j1, j2, k1, k2, field_data, accretion);
  }
  else if (_c1 == fldname_pv_on_theta_mlevs) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1605-1606 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_conv_rain3d) {
    set_field_3d_real(i_field, i1, i2, j1, j2, k1, k2, field_data, conv_rain3d);
  }
  else if (_c1 == fldname_conv_snow3d) {
    set_field_3d_real(i_field, i1, i2, j1, j2, k1, k2, field_data, conv_snow3d);
  }
  else if (_c1 == fldname_so4_sa_clim) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1614-1615 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_so4_aitken) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1617-1618 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_so4_accum) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1620-1620 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_soot_fresh) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1622-1623 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_soot_aged) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1625-1625 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_ocff_fresh) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1627-1628 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_ocff_aged) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1630-1630 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_biogenic) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1632-1632 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_dust_div1) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1634-1634 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_dust_div2) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1636-1636 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_dust_div3) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1638-1638 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_dust_div4) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1640-1640 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_dust_div5) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1642-1642 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_dust_div6) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1644-1644 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_sea_salt_film) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1646-1647 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_sea_salt_jet) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1649-1650 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_co2_interactive) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1652-1653 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_rim_cry) {
    set_field_3d_real(i_field, i1, i2, j1, j2, k1, k2, field_data, rim_cry);
  }
  else if (_c1 == fldname_rim_agg) {
    set_field_3d_real(i_field, i1, i2, j1, j2, k1, k2, field_data, rim_agg);
  }
  else if (_c1 == fldname_vertvel) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1659-1659 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_bl_tke) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1661-1661 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_interf_z) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1663-1663 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_h2o2_offline) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1665-1666 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_ho2_offline) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1668-1669 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_no3_offline) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1671-1672 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_o3_offline) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1674-1675 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_oh_offline) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1677-1678 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_grid_area_fullht) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1680-1681 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_grid_volume) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1683-1684 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_grid_airmass) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1686-1687 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_rel_humid_frac) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1689-1690 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == fldname_rel_humid_frac_clr) {
    set_field_3d_real(i_field, i1, i2, j1, j2, k1, k2, field_data, rel_humid_frac_clr);
  }
  else if (_c1 == fldname_qsvp) {
    throw std::runtime_error("ukca_set_environment_3d_real: lines 1695-1695 not ported (not run in the BOMEX reference)");
  }
  else {
    error_code = errcode_env_field_unknown;
    if ((error_message_p != nullptr)) (*error_message_p) = (std::string((std::string("Unknown name for 3D real environmental input field: ''") + std::string(ftrim(std::string(varname))))) + std::string("''"));
    if ((error_routine_p != nullptr)) (*error_routine_p) = routinename;
    return;
  }
  }
  if ((i_field != 0)) l_environ_field_available(i_field) = true;
  return;
}

// set_field_2d_logical (ukca_environment_mod.f90 lines 1984-2010)
void set_field_2d_logical(int i_field, int i1, int i2, int j1, int j2, A2<lg>& field_data, A2<lg>& env_field) {
  using ukca_environment_fields_mod::environ_field_ptrs;
  if ((i_field != 0)) {
    if ((!env_field.allocated())) env_field = A2<lg>(i1, i2, j1, j2);
    for (int _i2 = env_field.lb(2); _i2 <= env_field.ub(2); ++_i2)
      for (int _i1 = env_field.lb(1); _i1 <= env_field.ub(1); ++_i1)
        env_field(_i1, _i2) = field_data((_i1 - (env_field.lb(1)) + (i1)), (_i2 - (env_field.lb(2)) + (j1)));
    environ_field_ptrs(i_field).value_2d_logical = env_field.view();
  }
  return;
}

// set_field_0d_real (ukca_environment_mod.f90 lines 1838-1858)
void set_field_0d_real(int i_field, double field_data, double& env_field) {
  using ukca_environment_fields_mod::environ_field_ptrs;
  if ((i_field != 0)) {
    env_field = field_data;
    environ_field_ptrs(i_field).value_0d_real = &env_field;
  }
  return;
}

// set_field_2d_integer (ukca_environment_mod.f90 lines 1954-1980)
void set_field_2d_integer(int i_field, int i1, int i2, int j1, int j2, A2<int>& field_data, A2<int>& env_field) {
  using ukca_environment_fields_mod::environ_field_ptrs;
  if ((i_field != 0)) {
    if ((!env_field.allocated())) env_field = A2<int>(i1, i2, j1, j2);
    for (int _i2 = env_field.lb(2); _i2 <= env_field.ub(2); ++_i2)
      for (int _i1 = env_field.lb(1); _i1 <= env_field.ub(1); ++_i1)
        env_field(_i1, _i2) = field_data((_i1 - (env_field.lb(1)) + (i1)), (_i2 - (env_field.lb(2)) + (j1)));
    environ_field_ptrs(i_field).value_2d_integer = env_field.view();
  }
  return;
}

// set_field_2d_real (ukca_environment_mod.f90 lines 1889-1914)
void set_field_2d_real(int i_field, int i1, int i2, int j1, int j2, A2<double>& field_data, A2<double>& env_field) {
  using ukca_environment_fields_mod::environ_field_ptrs;
  if ((i_field != 0)) {
    if ((!env_field.allocated())) env_field = A2<double>(i1, i2, j1, j2);
    for (int _i2 = env_field.lb(2); _i2 <= env_field.ub(2); ++_i2)
      for (int _i1 = env_field.lb(1); _i1 <= env_field.ub(1); ++_i1)
        env_field(_i1, _i2) = field_data((_i1 - (env_field.lb(1)) + (i1)), (_i2 - (env_field.lb(2)) + (j1)));
    environ_field_ptrs(i_field).value_2d_real = env_field.view();
  }
  return;
}

// set_field_2d_real_k (ukca_environment_mod.f90 lines 1918-1950)
void set_field_2d_real_k(int i_field, int i1, int i2, int j1, int j2, int k1, int k2, int k, A2<double>& field_data, A3<double>& env_field) {
  using ukca_environment_fields_mod::environ_field_ptrs;
  if ((i_field != 0)) {
    if ((!env_field.allocated())) env_field = A3<double>(i1, i2, j1, j2, k1, k2);
    for (int _i2 = env_field.lb(2); _i2 <= env_field.ub(2); ++_i2)
      for (int _i1 = env_field.lb(1); _i1 <= env_field.ub(1); ++_i1)
        env_field(_i1, _i2, k) = field_data((_i1 - (env_field.lb(1)) + (i1)), (_i2 - (env_field.lb(2)) + (j1)));
    environ_field_ptrs(i_field).value_2d_real = V2<double>{&env_field(env_field.lb(1), env_field.lb(2), k), 1, (env_field.ub(1)) - (env_field.lb(1)) + 1, 1, (env_field.ub(2)) - (env_field.lb(2)) + 1};
  }
  return;
}

// set_field_3d_real (ukca_environment_mod.f90 lines 2014-2043)
void set_field_3d_real(int i_field, int i1, int i2, int j1, int j2, int k1, int k2, A3<double>& field_data, A3<double>& env_field) {
  using ukca_environment_fields_mod::environ_field_ptrs;
  if ((i_field != 0)) {
    if ((!env_field.allocated())) env_field = A3<double>(i1, i2, j1, j2, k1, k2);
    for (int _i3 = env_field.lb(3); _i3 <= env_field.ub(3); ++_i3)
      for (int _i2 = env_field.lb(2); _i2 <= env_field.ub(2); ++_i2)
        for (int _i1 = env_field.lb(1); _i1 <= env_field.ub(1); ++_i1)
          env_field(_i1, _i2, _i3) = field_data((_i1 - (env_field.lb(1)) + (i1)), (_i2 - (env_field.lb(2)) + (j1)), (_i3 - (env_field.lb(3)) + (k1)));
    environ_field_ptrs(i_field).value_3d_real = env_field.view();
  }
  return;
}

}  // namespace lfric::physics::uk
