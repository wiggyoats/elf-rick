// ukca_emiss_api_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_emiss_api_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_defs_mod.hpp"
#include "physics/ukca/modules/ukca_emiss_mode_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_emiss_struct_mod.hpp"
#include "physics/ukca/modules/ukca_emiss_api_mod.hpp"
#include "physics/ukca/gen/ukca_emiss_mode_mod.hpp"
#include "physics/ukca/gen/ukca_emiss_struct_mod.hpp"
#include "physics/ukca/gen/ukca_emiss_factors.hpp"

namespace lfric::physics::uk {

// ukca_get_emission_varlist (ukca_emiss_api_mod.f90 lines 99-194)
void ukca_get_emission_varlist(V1<std::string>& emiss_species, V1<int>& num_per_species, int& error_code, std::string* error_message_p, std::string* error_routine_p) {
  using ukca_config_defs_mod::em_chem_spec;
  using ukca_emiss_mode_mod::aero_ems_species;
  using ukca_mode_setup::nmodes;
  using ukca_config_specification_mod::ukca_config;
  using ukca_config_specification_mod::l_ukca_config_available;
  const std::string routinename = "UKCA_GET_EMISSION_VARLIST";
  [[maybe_unused]] static A1<std::string> em_spec;
  [[maybe_unused]] static A1<int> n_per_species;
  [[maybe_unused]] int n = uninit_value<int>();
  [[maybe_unused]] int n_species = uninit_value<int>();
  [[maybe_unused]] int icp = uninit_value<int>();
  [[maybe_unused]] A1<lg> lmode_emiss(1, nmodes);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  emiss_species = std::remove_reference_t<decltype(emiss_species)>{};
  num_per_species = std::remove_reference_t<decltype(num_per_species)>{};
  error_code = 0;
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  if ((!l_ukca_config_available)) {
    throw std::runtime_error("ukca_get_emission_varlist: lines 146-152 not ported (not run in the BOMEX reference)");
  }
  if ((ukca_config.l_ukca_emissions_off || ((!ukca_config.l_ukca_chem)))) {
    n_species = 0;
  } else {
    n_species = em_chem_spec.size();
  }
  em_spec = A1<std::string>(1, n_species);
  n_per_species = A1<int>(1, n_species);
  if ((n_species > 0)) {
    for (int _i1 = em_spec.lb(1); _i1 <= em_spec.ub(1); ++_i1)
      em_spec(_i1) = "";
    for (int _i2 = n_per_species.lb(1); _i2 <= n_per_species.ub(1); ++_i2)
      n_per_species(_i2) = 0;
  }
  { const int _e3 = n_species;
  for (n = 1; n <= _e3; ++n) {
    em_spec(n) = em_chem_spec(n);
    if ((ukca_config.l_ukca_mode && [&]() { for (int _i4 = 1; _i4 <= 11; ++_i4) if ((fstreq(std::string(aero_ems_species(_i4)), std::string(em_spec(n))))) return true; return false; }())) {
      for (int _i5 = 1; _i5 <= nmodes; ++_i5)
        lmode_emiss(_i5) = false;
      ukca_def_mode_emiss(std::string(em_spec(n)), ptr(lmode_emiss), icp, nullptr, nullptr, nullptr, nullptr);
      n_per_species(n) = (1 + (2 * [&]() { int _sum7 = 0; for (int _i6 = 1; _i6 <= nmodes; ++_i6)  if (lmode_emiss(_i6)) ++_sum7; return _sum7; }()));
    } else {
      n_per_species(n) = 1;
    }
  } }
  emiss_species = em_spec.view();
  num_per_species = n_per_species.view();
  return;
}

// ukca_register_emission (ukca_emiss_api_mod.f90 lines 203-384)
void ukca_register_emission(int num_tot, std::string varname, std::string tracer_name, std::string units, lg three_dim, int& emiss_id, lg* l_omit_std_name_p, std::string* std_name_p, std::string* long_name_p, std::string* vert_fact_p, int* lowest_lev_p, int* highest_lev_p, std::string* hourly_fact_p, std::string* daily_fact_p) {
  using ukca_emiss_struct_mod::ncdf_emissions;
  using ukca_config_defs_mod::em_chem_spec;
  using ukca_emiss_mode_mod::aero_ems_species;
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::moment_number;
  using ukca_mode_setup::moment_mass;
  using ukca_config_specification_mod::ukca_config;
  using ukca_config_specification_mod::l_ukca_config_available;
  using ukca_emiss_api_mod::n_ems_registered;
  using ukca_emiss_api_mod::ecount;
  using ukca_emiss_api_mod::n_cdf_emiss;
  using ukca_emiss_api_mod::emiss_map;
  const std::string routinename = "UKCA_REGISTER_EMISSION";
  [[maybe_unused]] int icp = uninit_value<int>();
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] int imoment = uninit_value<int>();
  [[maybe_unused]] int from_emiss = uninit_value<int>();
  [[maybe_unused]] A1<lg> lmode_emiss(1, nmodes);
  static int moment_step = (moment_mass - moment_number);
  [[maybe_unused]] int errcode = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ((!l_ukca_config_available)) {
    throw std::runtime_error("ukca_register_emission: lines 264-266 not ported (not run in the BOMEX reference)");
  }
  if ((ukca_config.l_ukca_emissions_off || ((!ukca_config.l_ukca_chem)))) {
    throw std::runtime_error("ukca_register_emission: lines 270-273 not ported (not run in the BOMEX reference)");
  }
  if ((![&]() { for (int _i1 = em_chem_spec.lb(1); _i1 <= em_chem_spec.ub(1); ++_i1) if ((fstreq(std::string(tracer_name), std::string(em_chem_spec(_i1))))) return true; return false; }())) {
    throw std::runtime_error("ukca_register_emission: lines 278-281 not ported (not run in the BOMEX reference)");
  }
  if ((!ncdf_emissions.allocated())) {
    if ((num_tot < 0)) {
      throw std::runtime_error("ukca_register_emission: lines 288-291 not ported (not run in the BOMEX reference)");
    }
    ncdf_emissions = A1<ukca_em_struct>(1, num_tot);
    ukca_em_struct_init(ncdf_emissions.view());
    n_cdf_emiss = num_tot;
  }
  if ((!emiss_map.allocated())) {
    emiss_map = A1<int>(1, num_tot);
    for (int _i2 = emiss_map.lb(1); _i2 <= emiss_map.ub(1); ++_i2)
      emiss_map(_i2) = (-99);
  }
  n_ems_registered = (n_ems_registered + 1);
  ecount = (ecount + 1);
  if ((ecount > n_cdf_emiss)) {
    throw std::runtime_error("ukca_register_emission: lines 309-312 not ported (not run in the BOMEX reference)");
  }
  emiss_map(n_ems_registered) = ecount;
  emiss_id = n_ems_registered;
  ncdf_emissions(ecount).var_name = varname;
  ncdf_emissions(ecount).tracer_name = tracer_name;
  ncdf_emissions(ecount).units = units;
  ncdf_emissions(ecount).three_dim = three_dim;
  ncdf_emissions(ecount).l_update = false;
  if ((l_omit_std_name_p != nullptr)) ncdf_emissions(ecount).l_omit_std_name = (*l_omit_std_name_p);
  if ((std_name_p != nullptr)) ncdf_emissions(ecount).std_name = (*std_name_p);
  if ((long_name_p != nullptr)) ncdf_emissions(ecount).lng_name = (*long_name_p);
  if ((vert_fact_p != nullptr)) ncdf_emissions(ecount).vert_fact = (*vert_fact_p);
  if ((lowest_lev_p != nullptr)) ncdf_emissions(ecount).lowest_lev = (*lowest_lev_p);
  if ((highest_lev_p != nullptr)) ncdf_emissions(ecount).highest_lev = (*highest_lev_p);
  if ((hourly_fact_p != nullptr)) ncdf_emissions(ecount).hourly_fact = (*hourly_fact_p);
  if ((daily_fact_p != nullptr)) ncdf_emissions(ecount).daily_fact = (*daily_fact_p);
  if ([&]() { for (int _i3 = 1; _i3 <= 11; ++_i3) if ((fstreq(std::string(aero_ems_species(_i3)), std::string(tracer_name)))) return true; return false; }()) {
    ukca_def_mode_emiss(std::string(tracer_name), ptr(lmode_emiss), icp, nullptr, nullptr, nullptr, nullptr);
    from_emiss = ecount;
    { const int _e4 = nmodes;
    for (imode = 1; imode <= _e4; ++imode) {
      if (lmode_emiss(imode)) {
        { const int _e5 = moment_mass; const int _s6 = moment_step;
        for (imoment = moment_number; _s6 > 0 ? imoment <= _e5 : imoment >= _e5; imoment += _s6) {
          ecount = (ecount + 1);
          ncdf_emissions(ecount) = ncdf_emissions(from_emiss);
          ncdf_emissions(ecount).l_mode = true;
          ncdf_emissions(ecount).l_online = true;
          ncdf_emissions(ecount).mode = imode;
          ncdf_emissions(ecount).moment = imoment;
          ncdf_emissions(ecount).component = icp;
          ncdf_emissions(ecount).tracer_name = "mode_emiss";
          ncdf_emissions(ecount).from_emiss = from_emiss;
          ncdf_emissions(ecount).l_update = false;
          if ((imoment == moment_number)) {
            ncdf_emissions(ecount).units = "kg(air) m-2 s-1";
          } else {
            ncdf_emissions(ecount).units = "kg m-2 s-1";
          }
          if ((findex(std::string(tracer_name), std::string("SO2")) != 0)) {
            ncdf_emissions(ecount).l_mode_so2 = true;
          } else if ((findex(std::string(tracer_name), std::string("biomass")) != 0)) {
            ncdf_emissions(ecount).l_mode_biom = true;
          }
        } }
      }
    } }
  }
  return;
}

// get_registered_ems_info (ukca_emiss_api_mod.f90 lines 392-436)
void get_registered_ems_info(int& n_2d_ems, int& n_3d_ems, lg& l_ndim_order) {
  using ukca_emiss_struct_mod::ncdf_emissions;
  using ukca_emiss_api_mod::n_ems_registered;
  using ukca_emiss_api_mod::emiss_map;
  const std::string routinename = "GET_REGISTERED_EMS_INFO";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int ecount = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  n_2d_ems = 0;
  n_3d_ems = 0;
  l_ndim_order = true;
  { const int _e1 = n_ems_registered;
  for (i = 1; i <= _e1; ++i) {
    ecount = emiss_map(i);
    if ((ecount > 0)) {
      if (ncdf_emissions(ecount).three_dim) {
        n_3d_ems = (n_3d_ems + 1);
      } else {
        n_2d_ems = (n_2d_ems + 1);
        if ((n_3d_ems > 0)) l_ndim_order = false;
      }
    }
  } }
  return;
}

// ukca_set_emission (ukca_emiss_api_mod.f90 lines 450-649)
void ukca_set_emission(int emiss_id, V3<double> emiss_value_v, A3<double>* vert_scaling_p) {
  using ukca_emiss_struct_mod::ncdf_emissions;
  using ukca_config_specification_mod::ukca_config;
  using ukca_emiss_api_mod::n_ems_registered;
  using ukca_emiss_api_mod::n_cdf_emiss;
  using ukca_emiss_api_mod::emiss_map;
  V3<double> emiss_value = rebase(emiss_value_v, 1, 1, 1);
  A3<double>& vert_scaling = cm_opt(vert_scaling_p);
  const std::string routinename = "UKCA_SET_EMISSION";
  [[maybe_unused]] int idx = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ilev = uninit_value<int>();
  [[maybe_unused]] int em_rowlen = uninit_value<int>();
  [[maybe_unused]] int em_rows = uninit_value<int>();
  [[maybe_unused]] int em_levs = uninit_value<int>();
  [[maybe_unused]] double base_scaling = uninit_value<double>();
  [[maybe_unused]] lg gridbox_emiss = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg vert_scaling_present_allocated = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] int errcode = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ((emiss_id < 1)) {
    throw std::runtime_error("ukca_set_emission: lines 490-493 not ported (not run in the BOMEX reference)");
  }
  if ((emiss_id > n_ems_registered)) {
    throw std::runtime_error("ukca_set_emission: lines 497-501 not ported (not run in the BOMEX reference)");
  }
  idx = emiss_map(emiss_id);
  if (((idx < 1) || (idx > n_cdf_emiss))) {
    throw std::runtime_error("ukca_set_emission: lines 508-512 not ported (not run in the BOMEX reference)");
  }
  if (((ncdf_emissions.size() > 0) && (fstreq(std::string(ncdf_emissions(idx).var_name), std::string(" "))))) {
    throw std::runtime_error("ukca_set_emission: lines 518-521 not ported (not run in the BOMEX reference)");
  }
  em_rowlen = emiss_value.size(1);
  em_rows = emiss_value.size(2);
  em_levs = emiss_value.size(3);
  if (((em_rowlen != ukca_config.row_length) || (em_rows != ukca_config.rows))) {
    throw std::runtime_error("ukca_set_emission: lines 530-534 not ported (not run in the BOMEX reference)");
  }
  if ((!(ncdf_emissions(idx).values.p != nullptr))) {
    ncdf_emissions(idx).values = palloc(A3<double>(1, em_rowlen, 1, em_rows, 1, em_levs));
  }
  for (int _i3 = ncdf_emissions(idx).values.lb(3); _i3 <= ncdf_emissions(idx).values.ub(3); ++_i3)
    for (int _i2 = ncdf_emissions(idx).values.lb(2); _i2 <= ncdf_emissions(idx).values.ub(2); ++_i2)
      for (int _i1 = ncdf_emissions(idx).values.lb(1); _i1 <= ncdf_emissions(idx).values.ub(1); ++_i1)
        ncdf_emissions(idx).values(_i1, _i2, _i3) = emiss_value((_i1 - (ncdf_emissions(idx).values.lb(1)) + (emiss_value.lb(1))), (_i2 - (ncdf_emissions(idx).values.lb(2)) + (emiss_value.lb(2))), (_i3 - (ncdf_emissions(idx).values.lb(3)) + (emiss_value.lb(3))));
  ncdf_emissions(idx).l_update = true;
  base_emiss_factors(ncdf_emissions(idx).l_omit_std_name, std::string(ncdf_emissions(idx).tracer_name), std::string(ncdf_emissions(idx).units), std::string(ncdf_emissions(idx).var_name), std::string(ncdf_emissions(idx).std_name), std::string(ncdf_emissions(idx).lng_name), base_scaling, gridbox_emiss);
  for (int _i6 = ncdf_emissions(idx).values.lb(3); _i6 <= ncdf_emissions(idx).values.ub(3); ++_i6)
    for (int _i5 = ncdf_emissions(idx).values.lb(2); _i5 <= ncdf_emissions(idx).values.ub(2); ++_i5)
      for (int _i4 = ncdf_emissions(idx).values.lb(1); _i4 <= ncdf_emissions(idx).values.ub(1); ++_i4)
        ncdf_emissions(idx).values(_i4, _i5, _i6) = (ncdf_emissions(idx).values(_i4, _i5, _i6) * base_scaling);
  if (gridbox_emiss) {
    throw std::runtime_error("ukca_set_emission: lines 560-580 not ported (not run in the BOMEX reference)");
  }
  { const int _e7 = n_cdf_emiss;
  for (l = 1; l <= _e7; ++l) {
    if (((ncdf_emissions(l).l_mode && (ncdf_emissions(l).from_emiss == idx)) && (!(ncdf_emissions(l).values.p != nullptr)))) {
      ncdf_emissions(l).values = palloc(A3<double>(1, ukca_config.row_length, 1, ukca_config.rows, 1, em_levs));
      for (int _i10 = ncdf_emissions(l).values.lb(3); _i10 <= ncdf_emissions(l).values.ub(3); ++_i10)
        for (int _i9 = ncdf_emissions(l).values.lb(2); _i9 <= ncdf_emissions(l).values.ub(2); ++_i9)
          for (int _i8 = ncdf_emissions(l).values.lb(1); _i8 <= ncdf_emissions(l).values.ub(1); ++_i8)
            ncdf_emissions(l).values(_i8, _i9, _i10) = 0.0;
    }
  } }
  vert_scaling_present_allocated = false;
  if ((vert_scaling_p != nullptr)) {
    throw std::runtime_error("ukca_set_emission: lines 605-607 not ported (not run in the BOMEX reference)");
  }
  if (vert_scaling_present_allocated) {
    throw std::runtime_error("ukca_set_emission: lines 611-622 not ported (not run in the BOMEX reference)");
  } else {
    if ((!(ncdf_emissions(idx).vert_scaling_3d.p != nullptr))) {
      ncdf_emissions(idx).vert_scaling_3d = palloc(A3<double>(1, ukca_config.row_length, 1, ukca_config.rows, 1, ukca_config.model_levels));
      vertical_emiss_factors(ukca_config.row_length, ukca_config.rows, ukca_config.model_levels, ncdf_emissions(idx).lowest_lev, ncdf_emissions(idx).highest_lev, std::string(ncdf_emissions(idx).vert_fact), std::string(ncdf_emissions(idx).tracer_name), ptr(ncdf_emissions(idx).vert_scaling_3d));
    }
  }
  if ((vert_scaling_p != nullptr)) {
    throw std::runtime_error("ukca_set_emission: lines 638-643 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics::uk
