// socrates_set_spectrum (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "socrates/socrates_set_spectrum.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "socrates/fio.hpp"
#include "socrates/modules/errormessagelength_mod.hpp"
#include "socrates/modules/rad_pcf.hpp"
#include "socrates/modules/missing_data_mod.hpp"
#include "socrates/modules/gas_list_pcf.hpp"
#include "socrates/modules/socrates_set_spectrum.hpp"
#include "socrates/read_spectrum.hpp"
#include "socrates/map_sub_bands_mod.hpp"
#include "socrates/def_mcica.hpp"
#include "socrates/def_spectrum.hpp"

namespace lfric::physics {

namespace {
using socrates_set_spectrum::spectrum_array_name;
using socrates_set_spectrum::spectrum_array;
using socrates_set_spectrum::mcica_spectrum_name;
using socrates_set_spectrum::mcica_data_array;
}  // namespace

// set_spectrum (socrates_set_spectrum.f90 lines 40-180)
void set_spectrum(int* n_instances_p, strspecdata* spectrum_p, std::string* spectrum_name_p, std::string* spectral_file_p, lg* l_h2o_p, lg* l_co2_p, lg* l_o3_p, lg* l_n2o_p, lg* l_co_p, lg* l_ch4_p, lg* l_o2_p, lg* l_no_p, lg* l_so2_p, lg* l_no2_p, lg* l_nh3_p, lg* l_hno3_p, lg* l_n2_p, lg* l_cfc11_p, lg* l_cfc12_p, lg* l_cfc113_p, lg* l_hcfc22_p, lg* l_hfc125_p, lg* l_hfc134a_p, lg* l_cfc114_p, lg* l_tio_p, lg* l_vo_p, lg* l_h2_p, lg* l_he_p, lg* l_ocs_p, lg* l_na_p, lg* l_k_p, lg* l_feh_p, lg* l_crh_p, lg* l_li_p, lg* l_rb_p, lg* l_cs_p, lg* l_ph3_p, lg* l_c2h2_p, lg* l_hcn_p, lg* l_h2s_p, lg* l_ar_p, lg* l_air_p, lg* l_o_p, lg* l_n_p, lg* l_no3_p, lg* l_n2o5_p, lg* l_hono_p, lg* l_ho2no2_p, lg* l_h2o2_p, lg* l_c2h6_p, lg* l_ch3_p, lg* l_h2co_p, lg* l_ho2_p, lg* l_hdo_p, lg* l_hcl_p, lg* l_hf_p, lg* l_cosso_p, lg* l_tosso_p, lg* l_yosos_p, lg* l_ch3cho_p, lg* l_ch3ooh_p, lg* l_ch3coch3_p, lg* l_ch3cocho_p, lg* l_chocho_p, lg* l_c2h5cho_p, lg* l_hoch2cho_p, lg* l_c2h5coch3_p, lg* l_mvk_p, lg* l_macr_p, lg* l_pan_p, lg* l_ch3ono2_p, lg* l_c2h3_p, lg* l_c2h4_p, lg* l_oh_p, lg* l_hco_p, lg* l_n2o4_p, lg* l_c2n2_p, lg* l_n2h4_p, lg* l_n2o3_p, lg* l_si_p, lg* l_sio_p, lg* l_sio2_p, lg* l_mg_p, lg* l_mg2_p, lg* l_mgo_p, lg* l_tio2_p, lg* l_fe_p, lg* l_feo_p, lg* l_ca_p, lg* l_cao_p, lg* l_alo_p, lg* l_na2_p, lg* l_nao_p, lg* l_naoh_p, lg* l_koh_p, lg* l_hminus_p, lg* l_ps_p, lg* l_po_p, lg* l_pn_p, lg* l_ch3sh_p, lg* l_ch3s_p, lg* l_c2h6s_p, lg* l_c2h6s2_p, lg* l_c3h4_p, lg* l_c4h3_p, lg* l_sih4_p, lg* l_s2_p, lg* l_sf6_p, lg* l_cs2_p, lg* l_s8_p, lg* l_cn_p, lg* l_ch3cl_p, lg* l_ch3f_p, lg* l_ch3br_p, lg* l_all_gases_p, double* wavelength_blue_p) {
  using errormessagelength_mod::errormessagelength;
  using rad_pcf::i_normal;
  using missing_data_mod::rmdi;
  constexpr int nd_instances = 2;
  const std::string routinename = "SET_SPECTRUM";
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  strspecdata* spec = nullptr;
  [[maybe_unused]] Fal<double, 1> weight_blue;
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int id_spec = uninit_value<int>();
  static int ierr = i_normal;
  std::string cmessage(errormessagelength, ' ');
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  spec = nullptr;
  if ((!spectrum_array.allocated())) {
    if ((n_instances_p != nullptr)) {
      spectrum_array.allocate(1, (*n_instances_p));
      spectrum_array_name.allocate(1, (*n_instances_p));
      {
        const auto _l8 = fview(spectrum_array_name);
        for (int _i1 = 1; _i1 <= _l8.ext[0]; ++_i1)
          _l8.at(_i1) = "";
      }
    } else {
      spectrum_array.allocate(1, nd_instances);
      spectrum_array_name.allocate(1, nd_instances);
      {
        const auto _l8 = fview(spectrum_array_name);
        for (int _i1 = 1; _i1 <= _l8.ext[0]; ++_i1)
          _l8.at(_i1) = "";
      }
    }
  }
  if ((spectrum_name_p != nullptr)) {
    { const int _e9 = fsize(spectrum_array);
    for (id_spec = 1; id_spec <= _e9; ++id_spec) {
      if ((fseq(spectrum_array_name(id_spec), (*spectrum_name_p)))) break;
      if ((fseq(spectrum_array_name(id_spec), ""))) {
        spectrum_array_name(id_spec) = (*spectrum_name_p);
        break;
      }
      if ((id_spec == fsize(spectrum_array))) {
        throw std::runtime_error("set_spectrum: lines 134-136 not ported (not run in the reference cases)");
      }
    } }
    spec = &spectrum_array(id_spec);
  } else if ((spectrum_p != nullptr)) {
    throw std::runtime_error("set_spectrum: lines 141-141 not ported (not run in the reference cases)");
  }
  if (((spectrum_name_p != nullptr) && (spectrum_p != nullptr))) {
    throw std::runtime_error("set_spectrum: lines 145-145 not ported (not run in the reference cases)");
  } else if (((spectrum_name_p != nullptr) || (spectrum_p != nullptr))) {
    read_spectrum(std::string((*spectral_file_p)), (*spec));
    if (((*spec).solar.weight_blue(1) == rmdi)) {
      weight_blue.allocate(1, (*spec).basic.n_band);
      set_weight_blue((*spec), weight_blue, wavelength_blue_p);
      { const int _e10 = (*spec).basic.n_band;
      for (i = 1; i <= _e10; ++i) {
        (*spec).solar.weight_blue(i) = weight_blue(i);
      } }
      weight_blue.deallocate();
    }
    compress_spectrum((*spec), l_h2o_p, l_co2_p, l_o3_p, l_n2o_p, l_co_p, l_ch4_p, l_o2_p, l_no_p, l_so2_p, l_no2_p, l_nh3_p, l_hno3_p, l_n2_p, l_cfc11_p, l_cfc12_p, l_cfc113_p, l_hcfc22_p, l_hfc125_p, l_hfc134a_p, l_cfc114_p, l_tio_p, l_vo_p, l_h2_p, l_he_p, l_ocs_p, l_na_p, l_k_p, l_feh_p, l_crh_p, l_li_p, l_rb_p, l_cs_p, l_ph3_p, l_c2h2_p, l_hcn_p, l_h2s_p, l_ar_p, l_air_p, l_o_p, l_n_p, l_no3_p, l_n2o5_p, l_hono_p, l_ho2no2_p, l_h2o2_p, l_c2h6_p, l_ch3_p, l_h2co_p, l_ho2_p, l_hdo_p, l_hcl_p, l_hf_p, l_cosso_p, l_tosso_p, l_yosos_p, l_ch3cho_p, l_ch3ooh_p, l_ch3coch3_p, l_ch3cocho_p, l_chocho_p, l_c2h5cho_p, l_hoch2cho_p, l_c2h5coch3_p, l_mvk_p, l_macr_p, l_pan_p, l_ch3ono2_p, l_c2h3_p, l_c2h4_p, l_oh_p, l_hco_p, l_n2o4_p, l_c2n2_p, l_n2h4_p, l_n2o3_p, l_si_p, l_sio_p, l_sio2_p, l_mg_p, l_mg2_p, l_mgo_p, l_tio2_p, l_fe_p, l_feo_p, l_ca_p, l_cao_p, l_alo_p, l_na2_p, l_nao_p, l_naoh_p, l_koh_p, l_hminus_p, l_ps_p, l_po_p, l_pn_p, l_ch3sh_p, l_ch3s_p, l_c2h6s_p, l_c2h6s2_p, l_c3h4_p, l_c4h3_p, l_sih4_p, l_s2_p, l_sf6_p, l_cs2_p, l_s8_p, l_cn_p, l_ch3cl_p, l_ch3f_p, l_ch3br_p, l_all_gases_p);
    map_sub_bands((*spec));
  }
}

// set_mcica (socrates_set_spectrum.f90 lines 646-789)
void set_mcica(std::string mcica_data_file, std::string* sw_spectrum_name_p, std::string* lw_spectrum_name_p) {
  using errormessagelength_mod::errormessagelength;
  using rad_pcf::i_normal;
  const std::string routinename = "SET_MCICA";
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  strspecdata* sw_spec = nullptr;
  strspecdata* lw_spec = nullptr;
  strmcica* mcica = nullptr;
  [[maybe_unused]] lg l_sw = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_lw = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] int id_spec = uninit_value<int>();
  [[maybe_unused]] int id_mcica = uninit_value<int>();
  static int ierr = i_normal;
  std::string cmessage(errormessagelength, ' ');
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  sw_spec = nullptr;
  lw_spec = nullptr;
  mcica = nullptr;
  if (spectrum_array.allocated()) {
    if ((!mcica_data_array.allocated())) {
      mcica_data_array.allocate(1, fsize(spectrum_array));
      mcica_spectrum_name.allocate(1, 2, 1, fsize(spectrum_array));
      {
        const auto _l8 = fview(mcica_spectrum_name);
        for (int _i2 = 1; _i2 <= _l8.ext[1]; ++_i2)
          for (int _i1 = 1; _i1 <= _l8.ext[0]; ++_i1)
            _l8.at(_i1, _i2) = "";
      }
    }
  } else if (((sw_spectrum_name_p != nullptr) || (lw_spectrum_name_p != nullptr))) {
    throw std::runtime_error("set_mcica: lines 688-690 not ported (not run in the reference cases)");
  }
  if (((sw_spectrum_name_p != nullptr) && (lw_spectrum_name_p != nullptr))) {
    { const int _e9 = fsize(mcica_data_array);
    for (id_mcica = 1; id_mcica <= _e9; ++id_mcica) {
      if ((((fseq(mcica_spectrum_name(1, id_mcica), (*sw_spectrum_name_p)))) && ((fseq(mcica_spectrum_name(2, id_mcica), (*lw_spectrum_name_p)))))) break;
      if ((((fseq(mcica_spectrum_name(1, id_mcica), ""))) && ((fseq(mcica_spectrum_name(2, id_mcica), ""))))) {
        mcica_spectrum_name(1, id_mcica) = (*sw_spectrum_name_p);
        mcica_spectrum_name(2, id_mcica) = (*lw_spectrum_name_p);
        break;
      }
      if ((id_mcica == fsize(mcica_data_array))) {
        throw std::runtime_error("set_mcica: lines 704-706 not ported (not run in the reference cases)");
      }
    } }
    mcica = &mcica_data_array(id_mcica);
    l_sw = false;
    l_lw = false;
    { const int _e10 = fsize(spectrum_array);
    for (id_spec = 1; id_spec <= _e10; ++id_spec) {
      if ((fseq(spectrum_array_name(id_spec), (*sw_spectrum_name_p)))) {
        sw_spec = &spectrum_array(id_spec);
        l_sw = true;
      }
      if ((fseq(spectrum_array_name(id_spec), (*lw_spectrum_name_p)))) {
        lw_spec = &spectrum_array(id_spec);
        l_lw = true;
      }
    } }
    if ((l_sw && l_lw)) {
      read_mcica_data((*mcica), std::string(mcica_data_file), &(*sw_spec), &(*lw_spec));
    } else {
      throw std::runtime_error("set_mcica: lines 725-727 not ported (not run in the reference cases)");
    }
  } else if ((sw_spectrum_name_p != nullptr)) {
    throw std::runtime_error("set_mcica: lines 730-756 not ported (not run in the reference cases)");
  } else if ((lw_spectrum_name_p != nullptr)) {
    throw std::runtime_error("set_mcica: lines 758-784 not ported (not run in the reference cases)");
  }
}

// set_weight_blue (socrates_set_spectrum.f90 lines 419-470)
void set_weight_blue(strspecdata& spec, Fa<double, 1> weight_blue_a, double* wavelength_blue_p) {
  Fa<double, 1> weight_blue = weight_blue_a.rebase(1);
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int i_exclude = uninit_value<int>();
  [[maybe_unused]] double total_energy_range = uninit_value<double>();
  [[maybe_unused]] double blue_energy_range = uninit_value<double>();
  [[maybe_unused]] double wl_blue = uninit_value<double>();
  if ((wavelength_blue_p != nullptr)) {
    wl_blue = (*wavelength_blue_p);
  } else {
    wl_blue = 6.9e-07;
  }
  { const int _e1 = spec.basic.n_band;
  for (i = 1; i <= _e1; ++i) {
    if ((spec.basic.wavelength_long(i) < wl_blue)) {
      weight_blue(i) = 1.0;
    } else if ((spec.basic.wavelength_short(i) > wl_blue)) {
      weight_blue(i) = 0.0;
    } else {
      blue_energy_range = ((1.0 / spec.basic.wavelength_short(i)) - (1.0 / wl_blue));
      total_energy_range = ((1.0 / spec.basic.wavelength_short(i)) - (1.0 / spec.basic.wavelength_long(i)));
      if (spec.basic.l_present(14)) {
        // Remove contributions from excluded bands.
        { const int _e2 = spec.basic.n_band_exclude(i);
        for (j = 1; j <= _e2; ++j) {
          i_exclude = spec.basic.index_exclude(j, i);
          if ((spec.basic.wavelength_long(i_exclude) < wl_blue)) {
            blue_energy_range = ((blue_energy_range - (1.0 / spec.basic.wavelength_short(i_exclude))) + (1.0 / spec.basic.wavelength_long(i_exclude)));
          } else if ((spec.basic.wavelength_short(i_exclude) < wl_blue)) {
            blue_energy_range = ((blue_energy_range - (1.0 / spec.basic.wavelength_short(i_exclude))) + (1.0 / wl_blue));
          }
          total_energy_range = ((total_energy_range - (1.0 / spec.basic.wavelength_short(i_exclude))) + (1.0 / spec.basic.wavelength_long(i_exclude)));
        } }
      }
      weight_blue(i) = (blue_energy_range / total_energy_range);
    }
  } }
}

// compress_spectrum (socrates_set_spectrum.f90 lines 183-416)
void compress_spectrum(strspecdata& spec, lg* l_h2o_p, lg* l_co2_p, lg* l_o3_p, lg* l_n2o_p, lg* l_co_p, lg* l_ch4_p, lg* l_o2_p, lg* l_no_p, lg* l_so2_p, lg* l_no2_p, lg* l_nh3_p, lg* l_hno3_p, lg* l_n2_p, lg* l_cfc11_p, lg* l_cfc12_p, lg* l_cfc113_p, lg* l_hcfc22_p, lg* l_hfc125_p, lg* l_hfc134a_p, lg* l_cfc114_p, lg* l_tio_p, lg* l_vo_p, lg* l_h2_p, lg* l_he_p, lg* l_ocs_p, lg* l_na_p, lg* l_k_p, lg* l_feh_p, lg* l_crh_p, lg* l_li_p, lg* l_rb_p, lg* l_cs_p, lg* l_ph3_p, lg* l_c2h2_p, lg* l_hcn_p, lg* l_h2s_p, lg* l_ar_p, lg* l_air_p, lg* l_o_p, lg* l_n_p, lg* l_no3_p, lg* l_n2o5_p, lg* l_hono_p, lg* l_ho2no2_p, lg* l_h2o2_p, lg* l_c2h6_p, lg* l_ch3_p, lg* l_h2co_p, lg* l_ho2_p, lg* l_hdo_p, lg* l_hcl_p, lg* l_hf_p, lg* l_cosso_p, lg* l_tosso_p, lg* l_yosos_p, lg* l_ch3cho_p, lg* l_ch3ooh_p, lg* l_ch3coch3_p, lg* l_ch3cocho_p, lg* l_chocho_p, lg* l_c2h5cho_p, lg* l_hoch2cho_p, lg* l_c2h5coch3_p, lg* l_mvk_p, lg* l_macr_p, lg* l_pan_p, lg* l_ch3ono2_p, lg* l_c2h3_p, lg* l_c2h4_p, lg* l_oh_p, lg* l_hco_p, lg* l_n2o4_p, lg* l_c2n2_p, lg* l_n2h4_p, lg* l_n2o3_p, lg* l_si_p, lg* l_sio_p, lg* l_sio2_p, lg* l_mg_p, lg* l_mg2_p, lg* l_mgo_p, lg* l_tio2_p, lg* l_fe_p, lg* l_feo_p, lg* l_ca_p, lg* l_cao_p, lg* l_alo_p, lg* l_na2_p, lg* l_nao_p, lg* l_naoh_p, lg* l_koh_p, lg* l_hminus_p, lg* l_ps_p, lg* l_po_p, lg* l_pn_p, lg* l_ch3sh_p, lg* l_ch3s_p, lg* l_c2h6s_p, lg* l_c2h6s2_p, lg* l_c3h4_p, lg* l_c4h3_p, lg* l_sih4_p, lg* l_s2_p, lg* l_sf6_p, lg* l_cs2_p, lg* l_s8_p, lg* l_cn_p, lg* l_ch3cl_p, lg* l_ch3f_p, lg* l_ch3br_p, lg* l_all_gases_p) {
  using gas_list_pcf::ip_h2o;
  using gas_list_pcf::ip_co2;
  using gas_list_pcf::ip_o3;
  using gas_list_pcf::ip_n2o;
  using gas_list_pcf::ip_co;
  using gas_list_pcf::ip_ch4;
  using gas_list_pcf::ip_o2;
  using gas_list_pcf::ip_no;
  using gas_list_pcf::ip_so2;
  using gas_list_pcf::ip_no2;
  using gas_list_pcf::ip_nh3;
  using gas_list_pcf::ip_hno3;
  using gas_list_pcf::ip_n2;
  using gas_list_pcf::ip_cfc11;
  using gas_list_pcf::ip_cfc12;
  using gas_list_pcf::ip_cfc113;
  using gas_list_pcf::ip_hcfc22;
  using gas_list_pcf::ip_hfc125;
  using gas_list_pcf::ip_hfc134a;
  using gas_list_pcf::ip_cfc114;
  using gas_list_pcf::ip_tio;
  using gas_list_pcf::ip_vo;
  using gas_list_pcf::ip_h2;
  using gas_list_pcf::ip_he;
  using gas_list_pcf::ip_ocs;
  using gas_list_pcf::ip_na;
  using gas_list_pcf::ip_k;
  using gas_list_pcf::ip_feh;
  using gas_list_pcf::ip_crh;
  using gas_list_pcf::ip_li;
  using gas_list_pcf::ip_rb;
  using gas_list_pcf::ip_cs;
  using gas_list_pcf::ip_ph3;
  using gas_list_pcf::ip_c2h2;
  using gas_list_pcf::ip_hcn;
  using gas_list_pcf::ip_h2s;
  using gas_list_pcf::ip_ar;
  using gas_list_pcf::ip_air;
  using gas_list_pcf::ip_o;
  using gas_list_pcf::ip_n;
  using gas_list_pcf::ip_no3;
  using gas_list_pcf::ip_n2o5;
  using gas_list_pcf::ip_hono;
  using gas_list_pcf::ip_ho2no2;
  using gas_list_pcf::ip_h2o2;
  using gas_list_pcf::ip_c2h6;
  using gas_list_pcf::ip_ch3;
  using gas_list_pcf::ip_h2co;
  using gas_list_pcf::ip_ho2;
  using gas_list_pcf::ip_hdo;
  using gas_list_pcf::ip_hcl;
  using gas_list_pcf::ip_hf;
  using gas_list_pcf::ip_cosso;
  using gas_list_pcf::ip_tosso;
  using gas_list_pcf::ip_yosos;
  using gas_list_pcf::ip_ch3cho;
  using gas_list_pcf::ip_ch3ooh;
  using gas_list_pcf::ip_ch3coch3;
  using gas_list_pcf::ip_ch3cocho;
  using gas_list_pcf::ip_chocho;
  using gas_list_pcf::ip_c2h5cho;
  using gas_list_pcf::ip_hoch2cho;
  using gas_list_pcf::ip_c2h5coch3;
  using gas_list_pcf::ip_mvk;
  using gas_list_pcf::ip_macr;
  using gas_list_pcf::ip_pan;
  using gas_list_pcf::ip_ch3ono2;
  using gas_list_pcf::ip_c2h3;
  using gas_list_pcf::ip_c2h4;
  using gas_list_pcf::ip_oh;
  using gas_list_pcf::ip_hco;
  using gas_list_pcf::ip_n2o4;
  using gas_list_pcf::ip_c2n2;
  using gas_list_pcf::ip_n2h4;
  using gas_list_pcf::ip_n2o3;
  using gas_list_pcf::ip_si;
  using gas_list_pcf::ip_sio;
  using gas_list_pcf::ip_sio2;
  using gas_list_pcf::ip_mg;
  using gas_list_pcf::ip_mg2;
  using gas_list_pcf::ip_mgo;
  using gas_list_pcf::ip_tio2;
  using gas_list_pcf::ip_fe;
  using gas_list_pcf::ip_feo;
  using gas_list_pcf::ip_ca;
  using gas_list_pcf::ip_cao;
  using gas_list_pcf::ip_alo;
  using gas_list_pcf::ip_na2;
  using gas_list_pcf::ip_nao;
  using gas_list_pcf::ip_naoh;
  using gas_list_pcf::ip_koh;
  using gas_list_pcf::ip_hminus;
  using gas_list_pcf::ip_ps;
  using gas_list_pcf::ip_po;
  using gas_list_pcf::ip_pn;
  using gas_list_pcf::ip_ch3sh;
  using gas_list_pcf::ip_ch3s;
  using gas_list_pcf::ip_c2h6s;
  using gas_list_pcf::ip_c2h6s2;
  using gas_list_pcf::ip_c3h4;
  using gas_list_pcf::ip_c4h3;
  using gas_list_pcf::ip_sih4;
  using gas_list_pcf::ip_s2;
  using gas_list_pcf::ip_sf6;
  using gas_list_pcf::ip_cs2;
  using gas_list_pcf::ip_s8;
  using gas_list_pcf::ip_cn;
  using gas_list_pcf::ip_ch3cl;
  using gas_list_pcf::ip_ch3f;
  using gas_list_pcf::ip_ch3br;
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int i_sub = uninit_value<int>();
  [[maybe_unused]] int n_band_absorb = uninit_value<int>();
  [[maybe_unused]] Fal<lg, 1> l_retain_absorb; l_retain_absorb.allocate(1, spec.gas.n_absorb);
  [[maybe_unused]] lg l_retain_major = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_retain_all = 1;  // uninitialised logicals are .true. in the reference build
  auto retain_absorber = [&](int ip_absorber, lg* l_absorber_p) -> lg {
    lg retain_absorber = uninit_value<lg>();
    if ((l_absorber_p != nullptr)) {
      retain_absorber = (((spec.gas.type_absorb(i) == ip_absorber)) && (*l_absorber_p));
    } else {
      retain_absorber = false;
    }
    return retain_absorber;
  };
  if ((l_all_gases_p != nullptr)) {
    throw std::runtime_error("compress_spectrum: lines 243-243 not ported (not run in the reference cases)");
  } else {
    l_retain_all = false;
  }
  if ((!l_retain_all)) {
    {
      const auto _l8 = fview(l_retain_absorb);
      for (int _i1 = 1; _i1 <= _l8.ext[0]; ++_i1)
        _l8.at(_i1) = false;
    }
    { const int _e9 = spec.gas.n_absorb;
    for (i = 1; i <= _e9; ++i) {
      if ((((((((((((((((((((((((((((((((((((((((((((((((((((((((((((((((((((((((((((((((((((((((((((((((((((((((((((((retain_absorber(ip_h2o, l_h2o_p) || retain_absorber(ip_co2, l_co2_p)) || retain_absorber(ip_o3, l_o3_p)) || retain_absorber(ip_n2o, l_n2o_p)) || retain_absorber(ip_co, l_co_p)) || retain_absorber(ip_ch4, l_ch4_p)) || retain_absorber(ip_o2, l_o2_p)) || retain_absorber(ip_no, l_no_p)) || retain_absorber(ip_so2, l_so2_p)) || retain_absorber(ip_no2, l_no2_p)) || retain_absorber(ip_nh3, l_nh3_p)) || retain_absorber(ip_hno3, l_hno3_p)) || retain_absorber(ip_n2, l_n2_p)) || retain_absorber(ip_cfc11, l_cfc11_p)) || retain_absorber(ip_cfc12, l_cfc12_p)) || retain_absorber(ip_cfc113, l_cfc113_p)) || retain_absorber(ip_hcfc22, l_hcfc22_p)) || retain_absorber(ip_hfc125, l_hfc125_p)) || retain_absorber(ip_hfc134a, l_hfc134a_p)) || retain_absorber(ip_cfc114, l_cfc114_p)) || retain_absorber(ip_tio, l_tio_p)) || retain_absorber(ip_vo, l_vo_p)) || retain_absorber(ip_h2, l_h2_p)) || retain_absorber(ip_he, l_he_p)) || retain_absorber(ip_ocs, l_ocs_p)) || retain_absorber(ip_na, l_na_p)) || retain_absorber(ip_k, l_k_p)) || retain_absorber(ip_feh, l_feh_p)) || retain_absorber(ip_crh, l_crh_p)) || retain_absorber(ip_li, l_li_p)) || retain_absorber(ip_rb, l_rb_p)) || retain_absorber(ip_cs, l_cs_p)) || retain_absorber(ip_ph3, l_ph3_p)) || retain_absorber(ip_c2h2, l_c2h2_p)) || retain_absorber(ip_hcn, l_hcn_p)) || retain_absorber(ip_h2s, l_h2s_p)) || retain_absorber(ip_ar, l_ar_p)) || retain_absorber(ip_air, l_air_p)) || retain_absorber(ip_o, l_o_p)) || retain_absorber(ip_n, l_n_p)) || retain_absorber(ip_no3, l_no3_p)) || retain_absorber(ip_n2o5, l_n2o5_p)) || retain_absorber(ip_hono, l_hono_p)) || retain_absorber(ip_ho2no2, l_ho2no2_p)) || retain_absorber(ip_h2o2, l_h2o2_p)) || retain_absorber(ip_c2h6, l_c2h6_p)) || retain_absorber(ip_ch3, l_ch3_p)) || retain_absorber(ip_h2co, l_h2co_p)) || retain_absorber(ip_ho2, l_ho2_p)) || retain_absorber(ip_hdo, l_hdo_p)) || retain_absorber(ip_hcl, l_hcl_p)) || retain_absorber(ip_hf, l_hf_p)) || retain_absorber(ip_cosso, l_cosso_p)) || retain_absorber(ip_tosso, l_tosso_p)) || retain_absorber(ip_yosos, l_yosos_p)) || retain_absorber(ip_ch3cho, l_ch3cho_p)) || retain_absorber(ip_ch3ooh, l_ch3ooh_p)) || retain_absorber(ip_ch3coch3, l_ch3coch3_p)) || retain_absorber(ip_ch3cocho, l_ch3cocho_p)) || retain_absorber(ip_chocho, l_chocho_p)) || retain_absorber(ip_c2h5cho, l_c2h5cho_p)) || retain_absorber(ip_hoch2cho, l_hoch2cho_p)) || retain_absorber(ip_c2h5coch3, l_c2h5coch3_p)) || retain_absorber(ip_mvk, l_mvk_p)) || retain_absorber(ip_macr, l_macr_p)) || retain_absorber(ip_pan, l_pan_p)) || retain_absorber(ip_ch3ono2, l_ch3ono2_p)) || retain_absorber(ip_c2h3, l_c2h3_p)) || retain_absorber(ip_c2h4, l_c2h4_p)) || retain_absorber(ip_oh, l_oh_p)) || retain_absorber(ip_hco, l_hco_p)) || retain_absorber(ip_n2o4, l_n2o4_p)) || retain_absorber(ip_c2n2, l_c2n2_p)) || retain_absorber(ip_n2h4, l_n2h4_p)) || retain_absorber(ip_n2o3, l_n2o3_p)) || retain_absorber(ip_si, l_si_p)) || retain_absorber(ip_sio, l_sio_p)) || retain_absorber(ip_sio2, l_sio2_p)) || retain_absorber(ip_mg, l_mg_p)) || retain_absorber(ip_mg2, l_mg2_p)) || retain_absorber(ip_mgo, l_mgo_p)) || retain_absorber(ip_tio2, l_tio2_p)) || retain_absorber(ip_fe, l_fe_p)) || retain_absorber(ip_feo, l_feo_p)) || retain_absorber(ip_ca, l_ca_p)) || retain_absorber(ip_cao, l_cao_p)) || retain_absorber(ip_alo, l_alo_p)) || retain_absorber(ip_na2, l_na2_p)) || retain_absorber(ip_nao, l_nao_p)) || retain_absorber(ip_naoh, l_naoh_p)) || retain_absorber(ip_koh, l_koh_p)) || retain_absorber(ip_hminus, l_hminus_p)) || retain_absorber(ip_ps, l_ps_p)) || retain_absorber(ip_po, l_po_p)) || retain_absorber(ip_pn, l_pn_p)) || retain_absorber(ip_ch3sh, l_ch3sh_p)) || retain_absorber(ip_ch3s, l_ch3s_p)) || retain_absorber(ip_c2h6s, l_c2h6s_p)) || retain_absorber(ip_c2h6s2, l_c2h6s2_p)) || retain_absorber(ip_c3h4, l_c3h4_p)) || retain_absorber(ip_c4h3, l_c4h3_p)) || retain_absorber(ip_sih4, l_sih4_p)) || retain_absorber(ip_s2, l_s2_p)) || retain_absorber(ip_sf6, l_sf6_p)) || retain_absorber(ip_cs2, l_cs2_p)) || retain_absorber(ip_s8, l_s8_p)) || retain_absorber(ip_cn, l_cn_p)) || retain_absorber(ip_ch3cl, l_ch3cl_p)) || retain_absorber(ip_ch3f, l_ch3f_p)) || retain_absorber(ip_ch3br, l_ch3br_p))) {
        l_retain_absorb(i) = true;
      }
    } }
    i_sub = 0;
    { const int _e10 = spec.basic.n_band;
    for (i = 1; i <= _e10; ++i) {
      l_retain_major = false;
      { for (;;) {
        i_sub = (i_sub + 1);
        if ((i_sub > spec.var.n_sub_band)) {
          goto sub_bands_exit;
        }
        if ((spec.var.index_sub_band(1, i_sub) == i)) {
          if ((spec.var.index_sub_band(2, i_sub) > 0)) {
            l_retain_major = true;
          }
          goto sub_bands_exit;
        }
      } }
      sub_bands_exit:;
      n_band_absorb = 0;
      { const int _e11 = spec.gas.n_band_absorb(i);
      for (j = 1; j <= _e11; ++j) {
        if ((l_retain_absorb(spec.gas.index_absorb(j, i)) || (((j == 1) && l_retain_major)))) {
          n_band_absorb = (n_band_absorb + 1);
          spec.gas.index_absorb(n_band_absorb, i) = spec.gas.index_absorb(j, i);
        }
      } }
      spec.gas.n_band_absorb(i) = n_band_absorb;
    } }
  }
}

// get_spectrum (socrates_set_spectrum.f90 lines 473-572)
void get_spectrum(std::string spectrum_name, strspecdata* spectrum_p, int* n_band_p, int* n_pathway_p, Fal<int, 1>* n_band_exclude_p, Fal<int, 2>* index_exclude_p, Fal<int, 1>* photol_absorber_p, Fal<int, 1>* photol_products_p, std::string* photol_fieldname_p, Fal<double, 1>* wavelength_short_p, Fal<double, 1>* wavelength_long_p, Fal<double, 1>* weight_blue_p) {
  using errormessagelength_mod::errormessagelength;
  using rad_pcf::i_normal;
  const std::string routinename = "GET_SPECTRUM";
  strspecdata* spec = nullptr;
  [[maybe_unused]] int id_spec = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  static int ierr = i_normal;
  std::string cmessage(errormessagelength, ' ');
  spec = nullptr;
  { const int _e1 = fsize(spectrum_array);
  for (id_spec = 1; id_spec <= _e1; ++id_spec) {
    if ((fseq(spectrum_array_name(id_spec), spectrum_name))) break;
    if ((id_spec == fsize(spectrum_array))) {
      throw std::runtime_error("get_spectrum: lines 511-513 not ported (not run in the reference cases)");
    }
  } }
  spec = &spectrum_array(id_spec);
  if ((spectrum_p != nullptr)) (*spectrum_p) = (*spec);
  if ((n_band_p != nullptr)) (*n_band_p) = (*spec).basic.n_band;
  if ((n_pathway_p != nullptr)) (*n_pathway_p) = (*spec).photol.n_pathway;
  if ((n_band_exclude_p != nullptr)) {
    if ((*n_band_exclude_p).allocated()) (*n_band_exclude_p).deallocate();
    (*n_band_exclude_p).allocate(1, (*spec).dim.nd_band);
    {
      const auto _l10 = fview((*n_band_exclude_p));
      const auto _v9 = fview((*spec).basic.n_band_exclude);
      for (int _i2 = 1; _i2 <= _l10.ext[0]; ++_i2)
        _l10.at(_i2) = _v9.at(_i2);
    }
  }
  if ((index_exclude_p != nullptr)) {
    if ((*index_exclude_p).allocated()) (*index_exclude_p).deallocate();
    (*index_exclude_p).allocate(1, (*spec).dim.nd_exclude, 1, (*spec).dim.nd_band);
    {
      const auto _l19 = fview((*index_exclude_p));
      const auto _v18 = fview((*spec).basic.index_exclude);
      for (int _i12 = 1; _i12 <= _l19.ext[1]; ++_i12)
        for (int _i11 = 1; _i11 <= _l19.ext[0]; ++_i11)
          _l19.at(_i11, _i12) = _v18.at(_i11, _i12);
    }
  }
  if ((photol_absorber_p != nullptr)) {
    throw std::runtime_error("get_spectrum: lines 534-538 not ported (not run in the reference cases)");
  }
  if ((photol_products_p != nullptr)) {
    throw std::runtime_error("get_spectrum: lines 541-545 not ported (not run in the reference cases)");
  }
  if ((photol_fieldname_p != nullptr)) {
    throw std::runtime_error("get_spectrum: lines 548-553 not ported (not run in the reference cases)");
  }
  if ((wavelength_short_p != nullptr)) {
    if ((*wavelength_short_p).allocated()) (*wavelength_short_p).deallocate();
    (*wavelength_short_p).allocate(1, (*spec).dim.nd_band);
    {
      const auto _l28 = fview((*wavelength_short_p));
      const auto _v27 = fview((*spec).basic.wavelength_short);
      for (int _i20 = 1; _i20 <= _l28.ext[0]; ++_i20)
        _l28.at(_i20) = static_cast<double>(_v27.at(_i20));
    }
  }
  if ((wavelength_long_p != nullptr)) {
    if ((*wavelength_long_p).allocated()) (*wavelength_long_p).deallocate();
    (*wavelength_long_p).allocate(1, (*spec).dim.nd_band);
    {
      const auto _l37 = fview((*wavelength_long_p));
      const auto _v36 = fview((*spec).basic.wavelength_long);
      for (int _i29 = 1; _i29 <= _l37.ext[0]; ++_i29)
        _l37.at(_i29) = static_cast<double>(_v36.at(_i29));
    }
  }
  if ((weight_blue_p != nullptr)) {
    if ((*weight_blue_p).allocated()) (*weight_blue_p).deallocate();
    (*weight_blue_p).allocate(1, (*spec).dim.nd_band);
    {
      const auto _l46 = fview((*weight_blue_p));
      const auto _v45 = fview((*spec).solar.weight_blue);
      for (int _i38 = 1; _i38 <= _l46.ext[0]; ++_i38)
        _l46.at(_i38) = static_cast<double>(_v45.at(_i38));
    }
  }
}

// get_spectral_band (socrates_set_spectrum.f90 lines 575-643)
int get_spectral_band(double wavelength, std::string* spectrum_name_p, strspecdata* spectrum_p) {
  using errormessagelength_mod::errormessagelength;
  using rad_pcf::i_normal;
  const std::string routinename = "GET_SPECTRAL_BAND";
  strspecdata* spec = nullptr;
  [[maybe_unused]] int id_spec = uninit_value<int>();
  [[maybe_unused]] int i_band = uninit_value<int>();
  [[maybe_unused]] int i_band_exclude = uninit_value<int>();
  [[maybe_unused]] int index_exclude = uninit_value<int>();
  static int ierr = i_normal;
  std::string cmessage(errormessagelength, ' ');
  int band = uninit_value<int>();
  spec = nullptr;
  if ((spectrum_name_p != nullptr)) {
    { const int _e1 = fsize(spectrum_array);
    for (id_spec = 1; id_spec <= _e1; ++id_spec) {
      if ((fseq(spectrum_array_name(id_spec), (*spectrum_name_p)))) break;
      if ((id_spec == fsize(spectrum_array))) {
        throw std::runtime_error("get_spectral_band: lines 606-608 not ported (not run in the reference cases)");
      }
    } }
    spec = &spectrum_array(id_spec);
  } else if ((spectrum_p != nullptr)) {
    spec = spectrum_p;
  } else {
    throw std::runtime_error("get_spectral_band: lines 615-617 not ported (not run in the reference cases)");
  }
  band = 0;
  { const int _e2 = (*spec).basic.n_band;
  for (i_band = 1; i_band <= _e2; ++i_band) {
    if (((*spec).basic.wavelength_short(i_band) > wavelength)) goto outer_cycle;
    if (((*spec).basic.wavelength_long(i_band) <= wavelength)) goto outer_cycle;
    { const int _e3 = (*spec).basic.n_band_exclude(i_band);
    for (i_band_exclude = 1; i_band_exclude <= _e3; ++i_band_exclude) {
      index_exclude = (*spec).basic.index_exclude(i_band_exclude, i_band);
      if ((((*spec).basic.wavelength_short(index_exclude) <= wavelength) && ((*spec).basic.wavelength_long(index_exclude) > wavelength))) goto outer_cycle;
    } }
    if ((band > 0)) {
      throw std::runtime_error("get_spectral_band: lines 630-632 not ported (not run in the reference cases)");
    }
    band = i_band;
    outer_cycle:;
  } }
  if ((band == 0)) {
    throw std::runtime_error("get_spectral_band: lines 638-640 not ported (not run in the reference cases)");
  }
  return band;
}

}  // namespace lfric::physics
