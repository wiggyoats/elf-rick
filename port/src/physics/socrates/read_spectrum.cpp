// read_spectrum (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/read_spectrum.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/dimensions_spec_ucf.hpp"
#include "physics/socrates/modules/gas_list_pcf.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

// read_spectrum (read_spectrum.f90 lines 28-3694)
void read_spectrum(std::string file_spectral, strspecdata& sp) {
  using rad_pcf::i_err_fatal;
  using rad_pcf::i_normal;
  using rad_pcf::ip_rayleigh_total;
  using rad_pcf::ip_ice_adt;
  using rad_pcf::ip_ice_adt_10;
  using rad_pcf::ip_ice_baran;
  using rad_pcf::ip_ice_fu_ir;
  using rad_pcf::ip_ice_fu_phf;
  using rad_pcf::ip_ice_fu_solar;
  using rad_pcf::ip_ice_iwc_only;
  using rad_pcf::ip_ice_t_iwc;
  using rad_pcf::ip_slingo_schr_ice_phf;
  using rad_pcf::ip_slingo_schrecker_ice;
  using rad_pcf::ip_sun_shine_vn2_ir;
  using rad_pcf::ip_sun_shine_vn2_vis;
  using rad_pcf::ip_ice_pade_2_phf;
  using rad_pcf::ip_scale_power_law;
  using rad_pcf::ip_scale_power_quad;
  using rad_pcf::ip_scale_doppler_quad;
  using rad_pcf::ip_scale_wenyi;
  using rad_pcf::ip_scale_dbl_pow_law;
  using rad_pcf::ip_scale_lookup;
  using rad_pcf::ip_scale_t_lookup;
  using rad_pcf::ip_scale_dbl_pow_quad;
  using rad_pcf::ip_scale_dbl_dop_quad;
  using rad_pcf::ip_scale_fnc_null;
  using rad_pcf::n_scale_variable;
  using rad_pcf::ip_slingo_schrecker;
  using rad_pcf::ip_ackerman_stephens;
  using rad_pcf::ip_drop_pade_2;
  using rad_pcf::ip_aerosol_param_dry;
  using rad_pcf::ip_aerosol_param_moist;
  using rad_pcf::ip_slingo_schr_phf;
  using rad_pcf::ip_ps_size_phf;
  using dimensions_spec_ucf::npd_type;
  using dimensions_spec_ucf::npd_k_term;
  using dimensions_spec_ucf::npd_scale_variable;
  using dimensions_spec_ucf::npd_drop_type;
  using dimensions_spec_ucf::npd_ice_type;
  using dimensions_spec_ucf::npd_cloud_parameter;
  using dimensions_spec_ucf::npd_humidities;
  using gas_list_pcf::ip_h2o;
  using errormessagelength_mod::errormessagelength;
  const std::string routinename = "READ_SPECTRUM";
  std::string line(80, ' ');
  std::string char_dum(80, ' ');
  std::string spectral_k(256, ' ');
  std::string spectral_var(256, ' ');
  std::string iomessage(errormessagelength, ' ');
  [[maybe_unused]] int ios = uninit_value<int>();
  static int ierr = i_normal;
  [[maybe_unused]] int iu_spc = uninit_value<int>();
  [[maybe_unused]] int iu_spc1 = uninit_value<int>();
  [[maybe_unused]] int iu_spc2 = uninit_value<int>();
  [[maybe_unused]] int i_type = uninit_value<int>();
  [[maybe_unused]] int i_subtype = uninit_value<int>();
  [[maybe_unused]] int i_version = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] lg l_exist_k = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] int nd_band = uninit_value<int>();
  [[maybe_unused]] int nd_exclude = uninit_value<int>();
  [[maybe_unused]] int nd_k_term = uninit_value<int>();
  [[maybe_unused]] int nd_species = uninit_value<int>();
  [[maybe_unused]] int nd_scale_variable = uninit_value<int>();
  [[maybe_unused]] int nd_continuum = uninit_value<int>();
  [[maybe_unused]] int nd_drop_type = uninit_value<int>();
  [[maybe_unused]] int nd_ice_type = uninit_value<int>();
  [[maybe_unused]] int nd_aerosol_species = uninit_value<int>();
  [[maybe_unused]] int nd_thermal_coeff = uninit_value<int>();
  [[maybe_unused]] int nd_cloud_parameter = uninit_value<int>();
  [[maybe_unused]] int nd_humidity = uninit_value<int>();
  [[maybe_unused]] int nd_aod_wavel = uninit_value<int>();
  [[maybe_unused]] int nd_phase_term = uninit_value<int>();
  [[maybe_unused]] int nd_tmp = uninit_value<int>();
  [[maybe_unused]] int nd_pre = uninit_value<int>();
  [[maybe_unused]] int nd_mix = uninit_value<int>();
  [[maybe_unused]] int nd_band_mix_gas = uninit_value<int>();
  [[maybe_unused]] int nd_sub_band_k = uninit_value<int>();
  [[maybe_unused]] int nd_sub_band_gas = uninit_value<int>();
  [[maybe_unused]] int nd_sub_band = uninit_value<int>();
  [[maybe_unused]] int nd_times = uninit_value<int>();
  [[maybe_unused]] int nd_cont = uninit_value<int>();
  [[maybe_unused]] int nd_t_lookup_cont = uninit_value<int>();
  [[maybe_unused]] int nd_k_term_cont = uninit_value<int>();
  [[maybe_unused]] int nd_species_sb = uninit_value<int>();
  [[maybe_unused]] int nd_gas_frac = uninit_value<int>();
  std::string cmessage(errormessagelength, ' ');
  auto read_block_0_0_1_int = [&]() -> void {
    std::string chdum;
    [[maybe_unused]] int idum = uninit_value<int>();
    throw std::runtime_error("read_block_0_0_1_int: lines 580-630 not ported (not run in the reference cases)");
  };
  auto read_block_0_0_2_int = [&]() -> void {
    [[maybe_unused]] int desc_end = uninit_value<int>();
    std::string chdum;
    [[maybe_unused]] int idum = uninit_value<int>();
    { for (;;) {
      { FRead _r(iu_spc, "(a80)");
        _r.get(line);
        ios = _r.finish(); }
      if ((fseq(fsub(line, 1, 4), "*END"))) {
        fio_backspace(iu_spc);
        break;
      }
      desc_end = fscan(line, "=", true);
      if ((desc_end == 0)) desc_end = (flen_trim(line) + 1);
      { const auto _c1 = fsub(line, 1, (desc_end - 1));
      if (fseq(_c1, "Number of spectral bands") || fseq(_c1, "nd_band")) {
        { FRead _r(fsub_from(line, (desc_end + 1)), "*");
          _r.get(sp.basic.n_band);
          ios = _r.finish(); }
        nd_band = sp.basic.n_band;
      }
      else if (fseq(_c1, "Total number of gaseous absorbers") || fseq(_c1, "nd_species")) {
        { FRead _r(fsub_from(line, (desc_end + 1)), "*");
          _r.get(sp.gas.n_absorb);
          ios = _r.finish(); }
        nd_species = std::max<int>(sp.gas.n_absorb, 1);
      }
      else if (fseq(_c1, "Total number of aerosols") || fseq(_c1, "nd_aerosol_species")) {
        { FRead _r(fsub_from(line, (desc_end + 1)), "*");
          _r.get(sp.aerosol.n_aerosol);
          ios = _r.finish(); }
        nd_aerosol_species = std::max<int>(sp.aerosol.n_aerosol, 1);
      }
      else if (fseq(_c1, "Total number of generalised continua") || fseq(_c1, "nd_cont")) {
        throw std::runtime_error("read_block_0_0_2_int: lines 670-671 not ported (not run in the reference cases)");
      }
      else if (fseq(_c1, "Total number of photolysis pathways") || fseq(_c1, "nd_pathway")) {
        throw std::runtime_error("read_block_0_0_2_int: lines 673-674 not ported (not run in the reference cases)");
      }
      else if (fseq(_c1, "List of indexing numbers and absorbers.")) {
        sp.gas.type_absorb.allocate(1, nd_species);
        { FRead _r(iu_spc, "*");
          const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_0_0_2_int: read error line 677"); }
        { const int _e2 = sp.gas.n_absorb;
        for (i = 1; i <= _e2; ++i) {
          { FRead _r(iu_spc, "(i5, 7x, i5, 7x, a)");
            _r.get(idum);
            _r.get(sp.gas.type_absorb(i));
            _r.get(chdum);
            const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_0_0_2_int: read error line 679"); }
        } }
      }
      else if (fseq(_c1, "List of indexing numbers of aerosols.")) {
        sp.aerosol.type_aerosol.allocate(1, nd_aerosol_species);
        { FRead _r(iu_spc, "*");
          const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_0_0_2_int: read error line 684"); }
        { const int _e3 = sp.aerosol.n_aerosol;
        for (i = 1; i <= _e3; ++i) {
          { FRead _r(iu_spc, "(i5, 7x, i5, 7x, a)");
            _r.get(idum);
            _r.get(sp.aerosol.type_aerosol(i));
            _r.get(chdum);
            const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_0_0_2_int: read error line 686"); }
        } }
      }
      else if (fseq(_c1, "Listing of continuum indexing numbers and gases.")) {
        throw std::runtime_error("read_block_0_0_2_int: lines 690-697 not ported (not run in the reference cases)");
      }
      else if (fseq(_c1, "List of photolysis pathways.")) {
        throw std::runtime_error("read_block_0_0_2_int: lines 699-716 not ported (not run in the reference cases)");
      }
      else if (fseq(_c1, "Maximum number of k-terms in a band") || fseq(_c1, "nd_k_term")) {
        { FRead _r(fsub_from(line, (desc_end + 1)), "*");
          _r.get(nd_k_term);
          ios = _r.finish(); }
      }
      else if (fseq(_c1, "Maximum number of spectral sub-bands in a band") || fseq(_c1, "nd_sub_band_gas")) {
        { FRead _r(fsub_from(line, (desc_end + 1)), "*");
          _r.get(nd_sub_band_gas);
          ios = _r.finish(); }
      }
      else if (fseq(_c1, "Maximum number of continuum k-terms in a band") || fseq(_c1, "nd_k_term_cont")) {
        { FRead _r(fsub_from(line, (desc_end + 1)), "*");
          _r.get(nd_k_term_cont);
          ios = _r.finish(); }
      }
      }
      if ((ios != 0)) {
        throw std::runtime_error("read_block_0_0_2_int: lines 726-729 not ported (not run in the reference cases)");
      }
    } }
    sp.basic.n_band_exclude.allocate(1, nd_band);
    {
      const auto _l11 = fview(sp.basic.n_band_exclude.sec<1>(RG(1, nd_band, 1)));
      for (int _i4 = 1; _i4 <= _l11.ext[0]; ++_i4)
        _l11.at(_i4) = 0;
    }
  };
  auto read_block_1_0_0_int = [&]() -> void {
    [[maybe_unused]] int idum = uninit_value<int>();
    { FRead _r(iu_spc, "(//)");
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_1_0_0_int: read error line 753"); }
    sp.basic.wavelength_short.allocate(1, nd_band);
    sp.basic.wavelength_long.allocate(1, nd_band);
    { const int _e12 = sp.basic.n_band;
    for (i = 1; i <= _e12; ++i) {
      { FRead _r(iu_spc, "(i5, 7x, 1pe16.9, 4x, 1pe16.9)");
        _r.get(idum);
        _r.get(sp.basic.wavelength_short(i));
        _r.get(sp.basic.wavelength_long(i));
        ios = _r.finish(); }
      if ((ios != 0)) {
        throw std::runtime_error("read_block_1_0_0_int: lines 764-767 not ported (not run in the reference cases)");
      }
    } }
  };
  auto read_block_2_0_0_int = [&]() -> void {
    [[maybe_unused]] int idum = uninit_value<int>();
    { FRead _r(iu_spc, "(/)");
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_2_0_0_int: read error line 785"); }
    sp.solar.solar_flux_band.allocate(1, nd_band);
    { const int _e13 = sp.basic.n_band;
    for (i = 1; i <= _e13; ++i) {
      { FRead _r(iu_spc, "(i5, 7x, 1pe16.9)");
        _r.get(idum);
        _r.get(sp.solar.solar_flux_band(i));
        ios = _r.finish(); }
      if ((ios != 0)) {
        throw std::runtime_error("read_block_2_0_0_int: lines 793-796 not ported (not run in the reference cases)");
      }
    } }
  };
  auto read_block_2_0_1_int = [&]() -> void {
    [[maybe_unused]] int idum = uninit_value<int>();
    throw std::runtime_error("read_block_2_0_1_int: lines 814-830 not ported (not run in the reference cases)");
  };
  auto read_block_2_1_0_int = [&]() -> void {
    [[maybe_unused]] int iss = uninit_value<int>();
    [[maybe_unused]] int k = uninit_value<int>();
    [[maybe_unused]] int i_band = uninit_value<int>();
    [[maybe_unused]] int n_term = uninit_value<int>();
    static int i_solar_src = 3;
    throw std::runtime_error("read_block_2_1_0_int: lines 850-877 not ported (not run in the reference cases)");
  };
  auto read_block_3_0_0_int = [&]() -> void {
    [[maybe_unused]] int idum = uninit_value<int>();
    { FRead _r(iu_spc, "(//)");
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_3_0_0_int: read error line 893"); }
    sp.rayleigh.i_rayleigh_scheme = ip_rayleigh_total;
    sp.rayleigh.rayleigh_coeff.allocate(1, nd_band);
    { const int _e14 = sp.basic.n_band;
    for (i = 1; i <= _e14; ++i) {
      { FRead _r(iu_spc, "(i5, 7x, 1pe16.9)");
        _r.get(idum);
        _r.get(sp.rayleigh.rayleigh_coeff(i));
        ios = _r.finish(); }
      if ((ios != 0)) {
        throw std::runtime_error("read_block_3_0_0_int: lines 904-907 not ported (not run in the reference cases)");
      }
    } }
  };
  auto read_block_3_1_0_int = [&]() -> void {
    throw std::runtime_error("read_block_3_1_0_int: lines 920-956 not ported (not run in the reference cases)");
  };
  auto read_block_4_0_0_int = [&]() -> void {
    [[maybe_unused]] int idum = uninit_value<int>();
    [[maybe_unused]] int j = uninit_value<int>();
    throw std::runtime_error("read_block_4_0_0_int: lines 974-1001 not ported (not run in the reference cases)");
  };
  auto read_block_4_0_1_int = [&]() -> void {
    [[maybe_unused]] int idum = uninit_value<int>();
    [[maybe_unused]] int j = uninit_value<int>();
    { FRead _r(iu_spc, "(////)");
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_4_0_1_int: read error line 1019"); }
    sp.gas.n_band_absorb.allocate(1, nd_band);
    sp.gas.i_overlap.allocate(1, nd_band);
    sp.gas.index_absorb.allocate(1, nd_species, 1, nd_band);
    { const int _e15 = sp.basic.n_band;
    for (i = 1; i <= _e15; ++i) {
      { FRead _r(iu_spc, "(i5, 2(7x, i5))");
        _r.get(idum);
        _r.get(sp.gas.n_band_absorb(i));
        _r.get(sp.gas.i_overlap(i));
        ios = _r.finish(); }
      if ((ios != 0)) {
        throw std::runtime_error("read_block_4_0_1_int: lines 1029-1032 not ported (not run in the reference cases)");
      }
      if ((sp.gas.n_band_absorb(i) > 0)) {
        { FRead _r(iu_spc, "(5x, 12(2x, i3))");
          for (j = 1; j <= sp.gas.n_band_absorb(i); j += 1) {
            _r.get(sp.gas.index_absorb(j, i));
          }
          ios = _r.finish(); }
      }
      if ((ios != 0)) {
        throw std::runtime_error("read_block_4_0_1_int: lines 1040-1043 not ported (not run in the reference cases)");
      }
    } }
  };
  auto read_block_5_0_0_int = [&]() -> void {
    [[maybe_unused]] int idum_band = uninit_value<int>();
    [[maybe_unused]] int idum_species = uninit_value<int>();
    [[maybe_unused]] Fal<int, 2> jspecies; jspecies.allocate(1, nd_species, 1, nd_band);
    [[maybe_unused]] int idum_scale = uninit_value<int>();
    [[maybe_unused]] int idum_fnc = uninit_value<int>();
    [[maybe_unused]] int number_term = uninit_value<int>();
    [[maybe_unused]] int j = uninit_value<int>();
    [[maybe_unused]] int i_term = uninit_value<int>();
    [[maybe_unused]] int l = uninit_value<int>();
    [[maybe_unused]] int it = uninit_value<int>();
    [[maybe_unused]] int ip = uninit_value<int>();
    [[maybe_unused]] lg l_lookup = 1;  // uninitialised logicals are .true. in the reference build
    throw std::runtime_error("read_block_5_0_0_int: lines 1072-1223 not ported (not run in the reference cases)");
  };
  auto read_block_5_0_1_int = [&]() -> void {
    [[maybe_unused]] int idum_band = uninit_value<int>();
    [[maybe_unused]] int idum_species = uninit_value<int>();
    [[maybe_unused]] Fal<int, 2> jspecies; jspecies.allocate(1, nd_species, 1, nd_band);
    [[maybe_unused]] int idum_species_sb = uninit_value<int>();
    [[maybe_unused]] int idum_scale = uninit_value<int>();
    [[maybe_unused]] int idum_fnc = uninit_value<int>();
    [[maybe_unused]] int number_term = uninit_value<int>();
    [[maybe_unused]] int n_sub_band_gas = uninit_value<int>();
    [[maybe_unused]] int j = uninit_value<int>();
    [[maybe_unused]] int i_term = uninit_value<int>();
    [[maybe_unused]] int l = uninit_value<int>();
    [[maybe_unused]] int it = uninit_value<int>();
    [[maybe_unused]] int ip = uninit_value<int>();
    [[maybe_unused]] int igf = uninit_value<int>();
    [[maybe_unused]] int isb = uninit_value<int>();
    [[maybe_unused]] lg l_lookup = 1;  // uninitialised logicals are .true. in the reference build
    [[maybe_unused]] lg l_t_lookup = 1;  // uninitialised logicals are .true. in the reference build
    [[maybe_unused]] lg l_k_table_exists = 1;  // uninitialised logicals are .true. in the reference build
    [[maybe_unused]] lg l_sub_band_data_exists = 1;  // uninitialised logicals are .true. in the reference build
    sp.gas.i_band_k.allocate(1, nd_band, 1, nd_species);
    sp.gas.i_scale_k.allocate(1, nd_band, 1, nd_species);
    sp.gas.i_scale_fnc.allocate(1, nd_band, 1, nd_species);
    {
      const auto _l23 = fview(sp.gas.i_scale_fnc);
      for (int _i17 = 1; _i17 <= _l23.ext[1]; ++_i17)
        for (int _i16 = 1; _i16 <= _l23.ext[0]; ++_i16)
          _l23.at(_i16, _i17) = 0;
    }
    sp.gas.k.allocate(1, nd_k_term, 1, nd_band, 1, nd_species);
    sp.gas.w.allocate(1, nd_k_term, 1, nd_band, 1, nd_species);
    sp.gas.p_ref.allocate(1, nd_species, 1, nd_band);
    sp.gas.t_ref.allocate(1, nd_species, 1, nd_band);
    sp.gas.scale.allocate(1, nd_scale_variable, 1, nd_k_term, 1, nd_band, 1, nd_species);
    sp.gas.i_scat.allocate(1, nd_k_term, 1, nd_band, 1, nd_species);
    sp.gas.num_ref_p.allocate(1, nd_species, 1, nd_band);
    sp.gas.num_ref_t.allocate(1, nd_species, 1, nd_band);
    sp.gas.n_t_lookup_gas.allocate(1, nd_species);
    sp.gas.index_sb.allocate(1, nd_species);
    sp.gas.l_self_broadening.allocate(1, nd_species);
    sp.gas.n_sub_band_gas.allocate(1, nd_band, 1, nd_species);
    sp.gas.sub_band_k.allocate(1, nd_sub_band_gas, 1, nd_band, 1, nd_species);
    sp.gas.sub_band_w.allocate(1, nd_sub_band_gas, 1, nd_band, 1, nd_species);
    sp.gas.wavelength_sub_band.allocate(1, 2, 1, nd_sub_band_gas, 1, nd_band, 1, nd_species);
    {
      const auto _l31 = fview(sp.gas.num_ref_p);
      for (int _i25 = 1; _i25 <= _l31.ext[1]; ++_i25)
        for (int _i24 = 1; _i24 <= _l31.ext[0]; ++_i24)
          _l31.at(_i24, _i25) = 0;
    }
    {
      const auto _l39 = fview(sp.gas.num_ref_t);
      for (int _i33 = 1; _i33 <= _l39.ext[1]; ++_i33)
        for (int _i32 = 1; _i32 <= _l39.ext[0]; ++_i32)
          _l39.at(_i32, _i33) = 0;
    }
    {
      const auto _l47 = fview(sp.gas.n_t_lookup_gas);
      for (int _i40 = 1; _i40 <= _l47.ext[0]; ++_i40)
        _l47.at(_i40) = 0;
    }
    {
      const auto _l55 = fview(sp.gas.index_sb);
      for (int _i48 = 1; _i48 <= _l55.ext[0]; ++_i48)
        _l55.at(_i48) = 0;
    }
    {
      const auto _l63 = fview(sp.gas.n_sub_band_gas);
      for (int _i57 = 1; _i57 <= _l63.ext[1]; ++_i57)
        for (int _i56 = 1; _i56 <= _l63.ext[0]; ++_i56)
          _l63.at(_i56, _i57) = 1;
    }
    {
      const auto _l71 = fview(sp.gas.sub_band_k);
      for (int _i66 = 1; _i66 <= _l71.ext[2]; ++_i66)
        for (int _i65 = 1; _i65 <= _l71.ext[1]; ++_i65)
          for (int _i64 = 1; _i64 <= _l71.ext[0]; ++_i64)
            _l71.at(_i64, _i65, _i66) = 0;
    }
    l_lookup = false;
    l_t_lookup = false;
    { for (;;) {
      { FRead _r(iu_spc, "(a80)");
        _r.get(line);
        ios = _r.finish(); }
      if ((fseq(fsub(line, 1, 4), "*END"))) {
        throw std::runtime_error("read_block_5_0_1_int: lines 1287-1290 not ported (not run in the reference cases)");
      }
      { const auto _c72 = ftrim(line);
      if (fseq(_c72, "Self-broadened indexing numbers of all absorbers.")) {
        throw std::runtime_error("read_block_5_0_1_int: lines 1296-1297 not ported (not run in the reference cases)");
      }
      else if (fseq(_c72, (std::string("Band        Gas, Number of k-terms, ") + std::string("Scaling type and scaling function,")))) {
        break;
      }
      }
      if ((ios != 0)) {
        throw std::runtime_error("read_block_5_0_1_int: lines 1305-1308 not ported (not run in the reference cases)");
      }
    } }
    {
      const auto _l81 = fview(sp.gas.l_self_broadening);
      const auto _v80 = fview(sp.gas.index_sb);
      for (int _i73 = 1; _i73 <= _l81.ext[0]; ++_i73)
        _l81.at(_i73) = (_v80.at(_i73) > 0);
    }
    sp.gas.n_absorb_sb = [&]() { const auto _v89 = fview(sp.gas.l_self_broadening); int _acc = 0; for (int _i82 = 1; _i82 <= _v89.ext[0]; ++_i82) { if (_v89.at(_i82)) ++_acc; } return _acc; }();
    nd_species_sb = sp.gas.n_absorb_sb;
    { FRead _r(iu_spc, "(/)");
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_5_0_1_int: read error line 1318"); }
    { const int _e90 = sp.basic.n_band;
    for (i = 1; i <= _e90; ++i) {
      { const int _e91 = sp.gas.n_band_absorb(i);
      for (j = 1; j <= _e91; ++j) {
        { FRead _r(iu_spc, "(i5, 5(7x, i5))");
          _r.get(idum_band);
          _r.get(idum_species);
          _r.get(number_term);
          _r.get(idum_scale);
          _r.get(idum_fnc);
          ios = _r.finish(); }
        if ((ios != 0)) {
          throw std::runtime_error("read_block_5_0_1_int: lines 1325-1329 not ported (not run in the reference cases)");
        }
        jspecies(j, i) = idum_species;
        if ((((((((((((idum_fnc != ip_scale_power_law)) && ((idum_fnc != ip_scale_power_quad))) && ((idum_fnc != ip_scale_doppler_quad))) && ((idum_fnc != ip_scale_wenyi))) && ((idum_fnc != ip_scale_dbl_pow_law))) && ((idum_fnc != ip_scale_dbl_pow_quad))) && ((idum_fnc != ip_scale_dbl_dop_quad))) && ((idum_fnc != ip_scale_lookup))) && ((idum_fnc != ip_scale_t_lookup))) && ((idum_fnc != ip_scale_fnc_null)))) {
          throw std::runtime_error("read_block_5_0_1_int: lines 1342-1345 not ported (not run in the reference cases)");
        }
        if ((number_term > nd_k_term)) {
          throw std::runtime_error("read_block_5_0_1_int: lines 1348-1352 not ported (not run in the reference cases)");
        }
        sp.gas.i_band_k(idum_band, idum_species) = number_term;
        sp.gas.i_scale_k(idum_band, idum_species) = idum_scale;
        sp.gas.i_scale_fnc(idum_band, idum_species) = idum_fnc;
        if ((idum_fnc == ip_scale_lookup)) {
          { FRead _r(iu_spc, "(2(7x, i5))");
            _r.get(sp.gas.num_ref_p(idum_species, idum_band));
            _r.get(sp.gas.num_ref_t(idum_species, idum_band));
            const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_5_0_1_int: read error line 1360"); }
          if (((nd_pre == 0) && (nd_tmp == 0))) {
            nd_pre = sp.gas.num_ref_p(idum_species, idum_band);
            nd_tmp = sp.gas.num_ref_t(idum_species, idum_band);
          } else if (((sp.gas.num_ref_p(idum_species, idum_band) != nd_pre) || (sp.gas.num_ref_t(idum_species, idum_band) != nd_tmp))) {
            throw std::runtime_error("read_block_5_0_1_int: lines 1368-1371 not ported (not run in the reference cases)");
          }
          l_lookup = true;
        } else if ((idum_fnc == ip_scale_t_lookup)) {
          throw std::runtime_error("read_block_5_0_1_int: lines 1375-1378 not ported (not run in the reference cases)");
        } else {
          { FRead _r(iu_spc, "(2(6x, 1pe16.9))");
            _r.get(sp.gas.p_ref(idum_species, idum_band));
            _r.get(sp.gas.t_ref(idum_species, idum_band));
            const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_5_0_1_int: read error line 1380"); }
        }
        { const int _e92 = number_term;
        for (i_term = 1; i_term <= _e92; ++i_term) {
          { FRead _r(iu_spc, "(2(3x, 1pe16.9),i3,:,(t42, 1pe16.9,3x,1pe16.9))");
            _r.get(sp.gas.k(i_term, idum_band, idum_species));
            _r.get(sp.gas.w(i_term, idum_band, idum_species));
            _r.get(sp.gas.i_scat(i_term, idum_band, idum_species));
            for (l = 1; l <= n_scale_variable(idum_fnc); l += 1) {
              _r.get(sp.gas.scale(l, i_term, idum_band, idum_species));
            }
            ios = _r.finish(); }
          if ((ios != 0)) {
            throw std::runtime_error("read_block_5_0_1_int: lines 1394-1398 not ported (not run in the reference cases)");
          }
        } }
      } }
    } }
    if ((((l_lookup || l_t_lookup)) && (!l_exist_k))) {
      throw std::runtime_error("read_block_5_0_1_int: lines 1406-1409 not ported (not run in the reference cases)");
    }
    if (l_lookup) {
      sp.gas.p_lookup.allocate(1, nd_pre);
      sp.gas.t_lookup.allocate(1, nd_tmp, 1, nd_pre);
      sp.gas.k_lookup.allocate(1, nd_tmp, 1, nd_pre, 1, nd_k_term, 1, nd_species, 1, nd_band);
      l_k_table_exists = false;
      fio_rewind(iu_spc1);
      { for (;;) {
        { FRead _r(iu_spc1, "(a80)");
          _r.get(char_dum);
          const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_5_0_1_int: read error line 1422"); }
        if ((fseq(fsub(char_dum, 1, 6), "*BLOCK"))) {
          if ((fseq(fsub(char_dum, 9, 16), "k-table"))) {
            l_k_table_exists = true;
            break;
          }
        }
      } }
      if ((!l_k_table_exists)) {
        cmessage = "No k-table in extended spectral file.";
        ierr = i_err_fatal;
        return;
      }
      { FRead _r(iu_spc1, "(/)");
        const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_5_0_1_int: read error line 1439"); }
      { const int _e93 = nd_pre;
      for (ip = 1; ip <= _e93; ++ip) {
        { FRead _r(iu_spc1, "(6(1PE13.6))");
          _r.get(sp.gas.p_lookup(ip));
          for (it = 1; it <= nd_tmp; it += 1) {
            _r.get(sp.gas.t_lookup(it, ip));
          }
          ios = _r.finish(); }
        if ((ios != 0)) {
          throw std::runtime_error("read_block_5_0_1_int: lines 1446-1450 not ported (not run in the reference cases)");
        }
        sp.gas.p_lookup(ip) = std::log(sp.gas.p_lookup(ip));
      } }
      if ([&]() { const auto _v101 = fview(sp.gas.l_self_broadening); bool _acc = false; for (int _i94 = 1; _i94 <= _v101.ext[0]; ++_i94) { if (_v101.at(_i94)) _acc = true; } return _acc; }()) {
        throw std::runtime_error("read_block_5_0_1_int: lines 1457-1470 not ported (not run in the reference cases)");
      }
      { const int _e102 = sp.basic.n_band;
      for (i = 1; i <= _e102; ++i) {
        { const int _e103 = sp.gas.n_band_absorb(i);
        for (j = 1; j <= _e103; ++j) {
          idum_species = jspecies(j, i);
          if ((sp.gas.i_scale_fnc(i, idum_species) == ip_scale_lookup)) {
            { FRead _r(iu_spc1, "(/)");
              const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_5_0_1_int: read error line 1479"); }
            if (sp.gas.l_self_broadening(idum_species)) {
              throw std::runtime_error("read_block_5_0_1_int: lines 1481-1498 not ported (not run in the reference cases)");
            } else {
              { const int _e104 = sp.gas.i_band_k(i, idum_species);
              for (i_term = 1; i_term <= _e104; ++i_term) {
                { const int _e105 = nd_pre;
                for (ip = 1; ip <= _e105; ++ip) {
                  { FRead _r(iu_spc1, "(6(1PE13.6))");
                    for (it = 1; it <= nd_tmp; it += 1) {
                      _r.get(sp.gas.k_lookup(it, ip, i_term, idum_species, i));
                    }
                    ios = _r.finish(); }
                  if ((ios != 0)) {
                    throw std::runtime_error("read_block_5_0_1_int: lines 1506-1511 not ported (not run in the reference cases)");
                  }
                } }
              } }
            }
          }
        } }
      } }
    }
    if (l_t_lookup) {
      throw std::runtime_error("read_block_5_0_1_int: lines 1524-1594 not ported (not run in the reference cases)");
    }
    if ((nd_sub_band_gas > 1)) {
      l_sub_band_data_exists = false;
      fio_rewind(iu_spc1);
      { for (;;) {
        { FRead _r(iu_spc1, "(a80)");
          _r.get(char_dum);
          const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_5_0_1_int: read error line 1603"); }
        if ((fseq(fsub(char_dum, 1, 6), "*BLOCK"))) {
          if ((fseq(fsub(char_dum, 9, 24), "sub-band mapping"))) {
            l_sub_band_data_exists = true;
            break;
          }
        }
      } }
      if ((!l_sub_band_data_exists)) {
        cmessage = "No sub-band data per band in extended spectral file.";
        ierr = i_err_fatal;
        return;
      }
      { for (;;) {
        { FRead _r(iu_spc1, "(a80)");
          _r.get(char_dum);
          ios = _r.finish(); }
        if ((ios != 0)) {
          throw std::runtime_error("read_block_5_0_1_int: lines 1622-1624 not ported (not run in the reference cases)");
        }
        if ((fseq(fsub(char_dum, 1, 4), "*END"))) break;
        if ((fseq(fsub(char_dum, 1, 4), "Band"))) {
          fio_backspace(iu_spc1);
          { FRead _r(iu_spc1, "(6x,i4,7x,i4,13x,i6)");
            _r.get(idum_band);
            _r.get(idum_species);
            _r.get(n_sub_band_gas);
            const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_5_0_1_int: read error line 1629"); }
          sp.gas.n_sub_band_gas(idum_band, idum_species) = n_sub_band_gas;
          { FRead _r(iu_spc1, "*");
            const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_5_0_1_int: read error line 1632"); }
          { const int _e106 = n_sub_band_gas;
          for (isb = 1; isb <= _e106; ++isb) {
            { FRead _r(iu_spc1, "(8x, i8, 3(2x,1PE16.9))");
              _r.get(sp.gas.sub_band_k(isb, idum_band, idum_species));
              _r.get(sp.gas.sub_band_w(isb, idum_band, idum_species));
              { const auto _v107 = fview(sp.gas.wavelength_sub_band.sec<1>(RG(sp.gas.wavelength_sub_band.lbound(1), sp.gas.wavelength_sub_band.ubound(1), 1), IX(isb), IX(idum_band), IX(idum_species)));
                for (int _i108 = 1; _i108 <= _v107.ext[0]; ++_i108)
                  _r.get(_v107.at(_i108));
              }
              ios = _r.finish(); }
          } }
          if (([&]() { const auto _v116 = fview(sp.gas.sub_band_k.sec<1>(RG(1, n_sub_band_gas, 1), IX(idum_band), IX(idum_species))); int _acc = std::numeric_limits<int>::lowest(); for (int _i109 = 1; _i109 <= _v116.ext[0]; ++_i109) { { const auto _x = _v116.at(_i109); if (_x > _acc) _acc = _x; } } return _acc; }() > sp.gas.i_band_k(idum_band, idum_species))) {
            throw std::runtime_error("read_block_5_0_1_int: lines 1641-1646 not ported (not run in the reference cases)");
          }
        }
      } }
    }
  };
  auto read_block_5_1_0_int = [&]() -> void {
    [[maybe_unused]] int idum_band = uninit_value<int>();
    [[maybe_unused]] int i_band_k_ses = uninit_value<int>();
    [[maybe_unused]] int num_ref_p = uninit_value<int>();
    [[maybe_unused]] int num_mix = uninit_value<int>();
    [[maybe_unused]] double f_mix = uninit_value<double>();
    [[maybe_unused]] int k = uninit_value<int>();
    [[maybe_unused]] int it = uninit_value<int>();
    [[maybe_unused]] int ip = uninit_value<int>();
    [[maybe_unused]] int i_gas = uninit_value<int>();
    [[maybe_unused]] int i_term = uninit_value<int>();
    throw std::runtime_error("read_block_5_1_0_int: lines 1676-1751 not ported (not run in the reference cases)");
  };
  auto read_block_6_0_0_int = [&]() -> void {
    [[maybe_unused]] int k = uninit_value<int>();
    [[maybe_unused]] int i_band = uninit_value<int>();
    throw std::runtime_error("read_block_6_0_0_int: lines 1768-1786 not ported (not run in the reference cases)");
  };
  auto read_block_6_0_1_int = [&]() -> void {
    [[maybe_unused]] int k = uninit_value<int>();
    [[maybe_unused]] int it = uninit_value<int>();
    [[maybe_unused]] int i_band = uninit_value<int>();
    std::string planck_data_type(10, ' ');
    [[maybe_unused]] lg l_planck_table_exists = 1;  // uninitialised logicals are .true. in the reference build
    { FRead _r(iu_spc, "(/,14x, a10)");
      _r.get(planck_data_type);
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_6_0_1_int: read error line 1806"); }
    if ((fseq(fsub(planck_data_type, 1, 5), "table"))) {
      throw std::runtime_error("read_block_6_0_1_int: lines 1808-1808 not ported (not run in the reference cases)");
    } else {
      sp.planck.l_planck_tbl = false;
    }
    { FRead _r(iu_spc, "(24x, i5, 26x, 1pe16.9)");
      _r.get(sp.planck.n_deg_fit);
      _r.get(sp.planck.t_ref_planck);
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_6_0_1_int: read error line 1813"); }
    if (sp.planck.l_planck_tbl) {
      throw std::runtime_error("read_block_6_0_1_int: lines 1816-1816 not ported (not run in the reference cases)");
    }
    nd_thermal_coeff = (sp.planck.n_deg_fit + 1);
    sp.planck.thermal_coeff.allocate(0, (nd_thermal_coeff - 1), 1, nd_band);
    if (sp.planck.l_planck_tbl) {
      throw std::runtime_error("read_block_6_0_1_int: lines 1825-1870 not ported (not run in the reference cases)");
    } else {
      { FRead _r(iu_spc, "(/)");
        const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_6_0_1_int: read error line 1872"); }
      { const int _e117 = sp.basic.n_band;
      for (i = 1; i <= _e117; ++i) {
        { FRead _r(iu_spc, "(i5, 7x, (t13, 3(1pe16.9, 4x)))");
          _r.get(i_band);
          for (k = 0; k <= sp.planck.n_deg_fit; k += 1) {
            _r.get(sp.planck.thermal_coeff(k, i));
          }
          ios = _r.finish(); }
        if ((ios != 0)) {
          throw std::runtime_error("read_block_6_0_1_int: lines 1879-1883 not ported (not run in the reference cases)");
        }
      } }
    }
  };
  auto read_block_8_0_0_int = [&]() -> void {
    [[maybe_unused]] int idum = uninit_value<int>();
    [[maybe_unused]] int j = uninit_value<int>();
    [[maybe_unused]] Fal<int, 2> index_continuum;
    sp.cont.n_band_continuum.allocate(1, nd_band);
    sp.cont.index_continuum.allocate(1, nd_band, 1, nd_continuum);
    { FRead _r(iu_spc, "(////)");
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_8_0_0_int: read error line 1908"); }
    { const int _e118 = sp.basic.n_band;
    for (i = 1; i <= _e118; ++i) {
      { FRead _r(iu_spc, "(i5, 7x, i5)");
        _r.get(idum);
        _r.get(sp.cont.n_band_continuum(i));
        ios = _r.finish(); }
      if ((ios != 0)) {
        throw std::runtime_error("read_block_8_0_0_int: lines 1915-1918 not ported (not run in the reference cases)");
      }
      if ((sp.cont.n_band_continuum(i) > nd_continuum)) {
        throw std::runtime_error("read_block_8_0_0_int: lines 1921-1928 not ported (not run in the reference cases)");
      }
      if ((sp.cont.n_band_continuum(i) > 0)) {
        { FRead _r(iu_spc, "(5x, 4(2x, i3))");
          for (j = 1; j <= sp.cont.n_band_continuum(i); j += 1) {
            _r.get(sp.cont.index_continuum(i, j));
          }
          const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_8_0_0_int: read error line 1931"); }
      }
      if ((ios != 0)) {
        throw std::runtime_error("read_block_8_0_0_int: lines 1936-1939 not ported (not run in the reference cases)");
      }
    } }
    { FRead _r(iu_spc, "(/, 22x, i5)");
      _r.get(sp.cont.index_water);
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_8_0_0_int: read error line 1944"); }
  };
  auto read_block_9_0_0_int = [&]() -> void {
    [[maybe_unused]] int idum_band = uninit_value<int>();
    [[maybe_unused]] int idum_continuum = uninit_value<int>();
    [[maybe_unused]] int idum_fnc = uninit_value<int>();
    [[maybe_unused]] int j = uninit_value<int>();
    [[maybe_unused]] int l = uninit_value<int>();
    sp.cont.k_cont.allocate(1, nd_band, 1, nd_continuum);
    sp.cont.i_scale_fnc_cont.allocate(1, nd_band, 1, nd_continuum);
    sp.cont.scale_cont.allocate(1, nd_scale_variable, 1, nd_band, 1, nd_continuum);
    sp.cont.t_ref_cont.allocate(1, nd_continuum, 1, nd_band);
    sp.cont.p_ref_cont.allocate(1, nd_continuum, 1, nd_band);
    { FRead _r(iu_spc, "(//)");
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_9_0_0_int: read error line 1976"); }
    { const int _e119 = sp.basic.n_band;
    for (i = 1; i <= _e119; ++i) {
      { const int _e120 = sp.cont.n_band_continuum(i);
      for (j = 1; j <= _e120; ++j) {
        { FRead _r(iu_spc, "(i5, 2(7x, i5))");
          _r.get(idum_band);
          _r.get(idum_continuum);
          _r.get(idum_fnc);
          ios = _r.finish(); }
        if ((ios != 0)) {
          throw std::runtime_error("read_block_9_0_0_int: lines 1983-1986 not ported (not run in the reference cases)");
        }
        sp.cont.i_scale_fnc_cont(idum_band, idum_continuum) = idum_fnc;
        { FRead _r(iu_spc, "(2(6x, 1pe16.9))");
          _r.get(sp.cont.p_ref_cont(idum_continuum, idum_band));
          _r.get(sp.cont.t_ref_cont(idum_continuum, idum_band));
          const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_9_0_0_int: read error line 1990"); }
        { FRead _r(iu_spc, "(6x, 1pe16.9, (t23, 2(6x, 1pe16.9)))");
          _r.get(sp.cont.k_cont(idum_band, idum_continuum));
          for (l = 1; l <= n_scale_variable(idum_fnc); l += 1) {
            _r.get(sp.cont.scale_cont(l, idum_band, idum_continuum));
          }
          ios = _r.finish(); }
        if ((ios != 0)) {
          throw std::runtime_error("read_block_9_0_0_int: lines 2000-2003 not ported (not run in the reference cases)");
        }
      } }
    } }
  };
  auto read_block_9_1_0_int = [&]() -> void {
    [[maybe_unused]] int idum_band = uninit_value<int>();
    [[maybe_unused]] int idum_continuum = uninit_value<int>();
    [[maybe_unused]] int n_term = uninit_value<int>();
    [[maybe_unused]] int num_t = uninit_value<int>();
    [[maybe_unused]] int j = uninit_value<int>();
    [[maybe_unused]] int i_term = uninit_value<int>();
    [[maybe_unused]] int ip = uninit_value<int>();
    [[maybe_unused]] int it = uninit_value<int>();
    throw std::runtime_error("read_block_9_1_0_int: lines 2028-2071 not ported (not run in the reference cases)");
  };
  auto read_block_10_0_0_int = [&]() -> void {
    [[maybe_unused]] int i_drop = uninit_value<int>();
    [[maybe_unused]] int i_parametrization_drop = uninit_value<int>();
    [[maybe_unused]] int n_parameter = uninit_value<int>();
    [[maybe_unused]] int k = uninit_value<int>();
    [[maybe_unused]] int i_dummy = uninit_value<int>();
    throw std::runtime_error("read_block_10_0_0_int: lines 2097-2159 not ported (not run in the reference cases)");
  };
  auto read_block_10_0_1_int = [&]() -> void {
    [[maybe_unused]] int i_drop = uninit_value<int>();
    [[maybe_unused]] int i_parametrization_drop = uninit_value<int>();
    [[maybe_unused]] int n_parameter = uninit_value<int>();
    [[maybe_unused]] int i = uninit_value<int>();
    [[maybe_unused]] int k = uninit_value<int>();
    [[maybe_unused]] int ios = uninit_value<int>();
    [[maybe_unused]] int i_dummy = uninit_value<int>();
    throw std::runtime_error("read_block_10_0_1_int: lines 2189-2250 not ported (not run in the reference cases)");
  };
  auto read_block_10_0_2_int = [&]() -> void {
    [[maybe_unused]] int i_drop = uninit_value<int>();
    [[maybe_unused]] int i_parametrization_drop = uninit_value<int>();
    [[maybe_unused]] int n_parameter = uninit_value<int>();
    [[maybe_unused]] int i = uninit_value<int>();
    [[maybe_unused]] int k = uninit_value<int>();
    [[maybe_unused]] int ios = uninit_value<int>();
    [[maybe_unused]] int i_dummy = uninit_value<int>();
    if ((!sp.drop.l_drop_type.allocated())) {
      sp.drop.l_drop_type.allocate(1, nd_drop_type);
      {
        const auto _l128 = fview(sp.drop.l_drop_type.sec<1>(RG(1, nd_drop_type, 1)));
        for (int _i121 = 1; _i121 <= _l128.ext[0]; ++_i121)
          _l128.at(_i121) = false;
      }
      sp.drop.i_drop_parm.allocate(1, nd_drop_type);
      sp.drop.parm_min_dim.allocate(1, nd_drop_type);
      sp.drop.parm_max_dim.allocate(1, nd_drop_type);
      sp.drop.n_phf.allocate(1, nd_drop_type);
      sp.drop.parm_list.allocate(1, nd_cloud_parameter, 1, nd_band, 1, nd_drop_type);
    }
    { FRead _r(iu_spc, "(/, 27x, i5, /, 34x, i5, 27x, i5)");
      _r.get(i_drop);
      _r.get(i_parametrization_drop);
      _r.get(i_dummy);
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_10_0_2_int: read error line 2292"); }
    if ((i_drop > nd_drop_type)) {
      throw std::runtime_error("read_block_10_0_2_int: lines 2295-2299 not ported (not run in the reference cases)");
    }
    if (((((((i_parametrization_drop == ip_slingo_schrecker)) || ((i_parametrization_drop == ip_slingo_schr_phf))) || ((i_parametrization_drop == ip_ps_size_phf))) || ((i_parametrization_drop == ip_ackerman_stephens))) || ((i_parametrization_drop == ip_drop_pade_2)))) {
      { FRead _r(iu_spc, "(42x, i5)");
        _r.get(sp.drop.n_phf(i_drop));
        const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_10_0_2_int: read error line 2309"); }
      { FRead _r(iu_spc, "(39x, 1pe12.5, 4x, 1pe12.5)");
        _r.get(sp.drop.parm_min_dim(i_drop));
        _r.get(sp.drop.parm_max_dim(i_drop));
        const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_10_0_2_int: read error line 2311"); }
      n_parameter = i_dummy;
      { const int _e129 = sp.basic.n_band;
      for (i = 1; i <= _e129; ++i) {
        { FRead _r(iu_spc, "(/, (4(4x, 1pe12.5)))");
          for (k = 1; k <= n_parameter; k += 1) {
            _r.get(sp.drop.parm_list(k, i, i_drop));
          }
          ios = _r.finish(); }
        if ((ios != 0)) {
          throw std::runtime_error("read_block_10_0_2_int: lines 2322-2326 not ported (not run in the reference cases)");
        }
      } }
    } else {
      throw std::runtime_error("read_block_10_0_2_int: lines 2331-2334 not ported (not run in the reference cases)");
    }
    sp.drop.l_drop_type(i_drop) = true;
    sp.drop.i_drop_parm(i_drop) = i_parametrization_drop;
  };
  auto read_block_11_0_1_int = [&]() -> void {
    [[maybe_unused]] int i_species = uninit_value<int>();
    [[maybe_unused]] int idum = uninit_value<int>();
    throw std::runtime_error("read_block_11_0_1_int: lines 2359-2399 not ported (not run in the reference cases)");
  };
  auto read_block_11_0_2_int = [&]() -> void {
    [[maybe_unused]] int l = uninit_value<int>();
    [[maybe_unused]] int i_species = uninit_value<int>();
    [[maybe_unused]] int idum = uninit_value<int>();
    [[maybe_unused]] Fal<double, 4> phf_fnc;
    if ((!sp.aerosol.l_aero_spec.allocated())) {
      sp.aerosol.l_aero_spec.allocate(1, nd_aerosol_species);
      {
        const auto _l137 = fview(sp.aerosol.l_aero_spec.sec<1>(RG(1, nd_aerosol_species, 1)));
        for (int _i130 = 1; _i130 <= _l137.ext[0]; ++_i130)
          _l137.at(_i130) = false;
      }
      sp.aerosol.i_aerosol_parm.allocate(1, nd_aerosol_species);
      sp.aerosol.nhumidity.allocate(1, nd_aerosol_species);
      sp.aerosol.n_aerosol_phf_term.allocate(1, nd_aerosol_species);
      sp.aerosol.humidities.allocate(1, nd_humidity, 1, nd_aerosol_species);
    }
    { FRead _r(iu_spc, "(/, 19x, i5)");
      _r.get(i_species);
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_11_0_2_int: read error line 2430"); }
    if ((i_species > nd_aerosol_species)) {
      throw std::runtime_error("read_block_11_0_2_int: lines 2432-2436 not ported (not run in the reference cases)");
    }
    { FRead _r(iu_spc, "(36x, i5, //)");
      _r.get(sp.aerosol.n_aerosol_phf_term(i_species));
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_11_0_2_int: read error line 2438"); }
    if ((sp.aerosol.n_aerosol_phf_term(i_species) > nd_phase_term)) {
      throw std::runtime_error("read_block_11_0_2_int: lines 2442-2453 not ported (not run in the reference cases)");
    }
    if ((!sp.aerosol.abs_.allocated())) {
      sp.aerosol.abs_.allocate(1, nd_humidity, 1, nd_aerosol_species, 1, nd_band);
      sp.aerosol.scat.allocate(1, nd_humidity, 1, nd_aerosol_species, 1, nd_band);
      sp.aerosol.phf_fnc.allocate(1, nd_humidity, 1, nd_phase_term, 1, nd_aerosol_species, 1, nd_band);
    }
    { const int _e138 = sp.basic.n_band;
    for (i = 1; i <= _e138; ++i) {
      { FRead _r(iu_spc, "*");
        _r.get(idum);
        _r.get(sp.aerosol.abs_(1, i_species, i));
        _r.get(sp.aerosol.scat(1, i_species, i));
        for (l = 1; l <= sp.aerosol.n_aerosol_phf_term(i_species); l += 1) {
          _r.get(sp.aerosol.phf_fnc(1, l, i_species, i));
        }
        ios = _r.finish(); }
      if ((ios != 0)) {
        throw std::runtime_error("read_block_11_0_2_int: lines 2473-2477 not ported (not run in the reference cases)");
      }
    } }
    sp.aerosol.nhumidity(i_species) = 0;
    if ((sp.aerosol.n_aerosol_phf_term(i_species) == 1)) {
      sp.aerosol.i_aerosol_parm(i_species) = ip_aerosol_param_dry;
    } else if ((sp.aerosol.n_aerosol_phf_term(i_species) > 1)) {
      throw std::runtime_error("read_block_11_0_2_int: lines 2484-2484 not ported (not run in the reference cases)");
    }
    sp.aerosol.l_aero_spec(i_species) = true;
  };
  auto read_block_11_1_0_int = [&]() -> void {
    [[maybe_unused]] int k = uninit_value<int>();
    [[maybe_unused]] int i_component = uninit_value<int>();
    throw std::runtime_error("read_block_11_1_0_int: lines 2506-2557 not ported (not run in the reference cases)");
  };
  auto read_block_11_1_1_int = [&]() -> void {
    [[maybe_unused]] int k = uninit_value<int>();
    [[maybe_unused]] int i_species = uninit_value<int>();
    throw std::runtime_error("read_block_11_1_1_int: lines 2574-2626 not ported (not run in the reference cases)");
  };
  auto read_block_11_1_2_int = [&]() -> void {
    [[maybe_unused]] int k = uninit_value<int>();
    [[maybe_unused]] int l = uninit_value<int>();
    [[maybe_unused]] int i_species = uninit_value<int>();
    [[maybe_unused]] Fal<double, 4> phf_fnc;
    if ((!sp.aerosol.l_aero_spec.allocated())) {
      throw std::runtime_error("read_block_11_1_2_int: lines 2649-2654 not ported (not run in the reference cases)");
    }
    { FRead _r(iu_spc, "(/, 19x, i5 )");
      _r.get(i_species);
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_11_1_2_int: read error line 2657"); }
    if ((i_species > nd_aerosol_species)) {
      throw std::runtime_error("read_block_11_1_2_int: lines 2659-2663 not ported (not run in the reference cases)");
    }
    { FRead _r(iu_spc, "(28x, i3)");
      _r.get(sp.aerosol.nhumidity(i_species));
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_11_1_2_int: read error line 2665"); }
    { FRead _r(iu_spc, "(36x, i5)");
      _r.get(sp.aerosol.n_aerosol_phf_term(i_species));
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_11_1_2_int: read error line 2666"); }
    if ((sp.aerosol.n_aerosol_phf_term(i_species) > nd_phase_term)) {
      throw std::runtime_error("read_block_11_1_2_int: lines 2669-2680 not ported (not run in the reference cases)");
    }
    if ((!sp.aerosol.abs_.allocated())) {
      throw std::runtime_error("read_block_11_1_2_int: lines 2684-2689 not ported (not run in the reference cases)");
    }
    { const int _e139 = sp.basic.n_band;
    for (i = 1; i <= _e139; ++i) {
      { FRead _r(iu_spc, "(//)");
        const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_11_1_2_int: read error line 2694"); }
      { const int _e140 = sp.aerosol.nhumidity(i_species);
      for (k = 1; k <= _e140; ++k) {
        { FRead _r(iu_spc, "*");
          _r.get(sp.aerosol.humidities(k, i_species));
          _r.get(sp.aerosol.abs_(k, i_species, i));
          _r.get(sp.aerosol.scat(k, i_species, i));
          for (l = 1; l <= sp.aerosol.n_aerosol_phf_term(i_species); l += 1) {
            _r.get(sp.aerosol.phf_fnc(k, l, i_species, i));
          }
          ios = _r.finish(); }
        if ((ios != 0)) {
          throw std::runtime_error("read_block_11_1_2_int: lines 2703-2707 not ported (not run in the reference cases)");
        }
      } }
    } }
    if ((sp.aerosol.n_aerosol_phf_term(i_species) == 1)) {
      sp.aerosol.i_aerosol_parm(i_species) = ip_aerosol_param_moist;
    } else if ((sp.aerosol.n_aerosol_phf_term(i_species) > 1)) {
      throw std::runtime_error("read_block_11_1_2_int: lines 2715-2715 not ported (not run in the reference cases)");
    }
    sp.aerosol.l_aero_spec(i_species) = true;
  };
  auto read_block_12_0_0_int = [&]() -> void {
    [[maybe_unused]] int i_ice = uninit_value<int>();
    [[maybe_unused]] int i_parametrization_ice = uninit_value<int>();
    [[maybe_unused]] int n_parameter = uninit_value<int>();
    [[maybe_unused]] int k = uninit_value<int>();
    [[maybe_unused]] int i_dummy = uninit_value<int>();
    throw std::runtime_error("read_block_12_0_0_int: lines 2743-2808 not ported (not run in the reference cases)");
  };
  auto read_block_12_0_1_int = [&]() -> void {
    [[maybe_unused]] int i_ice = uninit_value<int>();
    [[maybe_unused]] int i_parametrization_ice = uninit_value<int>();
    [[maybe_unused]] int n_parameter = uninit_value<int>();
    [[maybe_unused]] int i_dummy = uninit_value<int>();
    throw std::runtime_error("read_block_12_0_1_int: lines 2830-2894 not ported (not run in the reference cases)");
  };
  auto read_block_12_0_2_int = [&]() -> void {
    [[maybe_unused]] int i_ice = uninit_value<int>();
    [[maybe_unused]] int i_parametrization_ice = uninit_value<int>();
    [[maybe_unused]] int n_parameter = uninit_value<int>();
    [[maybe_unused]] int i_dummy = uninit_value<int>();
    if ((!sp.ice.l_ice_type.allocated())) {
      sp.ice.l_ice_type.allocate(1, nd_ice_type);
      {
        const auto _l148 = fview(sp.ice.l_ice_type.sec<1>(RG(1, nd_ice_type, 1)));
        for (int _i141 = 1; _i141 <= _l148.ext[0]; ++_i141)
          _l148.at(_i141) = false;
      }
      sp.ice.i_ice_parm.allocate(1, nd_ice_type);
      sp.ice.parm_min_dim.allocate(1, nd_ice_type);
      sp.ice.parm_max_dim.allocate(1, nd_ice_type);
      sp.ice.n_phf.allocate(1, nd_ice_type);
      sp.ice.parm_list.allocate(1, nd_cloud_parameter, 1, nd_band, 1, nd_ice_type);
    }
    { FRead _r(iu_spc, "(/, 31x, i5, /, 34x, i5, 27x, i5)");
      _r.get(i_ice);
      _r.get(i_parametrization_ice);
      _r.get(i_dummy);
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_12_0_2_int: read error line 2928"); }
    if ((i_ice > nd_ice_type)) {
      throw std::runtime_error("read_block_12_0_2_int: lines 2931-2935 not ported (not run in the reference cases)");
    }
    if (((((((((((((((i_parametrization_ice == ip_slingo_schrecker_ice)) || ((i_parametrization_ice == ip_ice_adt))) || ((i_parametrization_ice == ip_ice_adt_10))) || ((i_parametrization_ice == ip_ice_fu_solar))) || ((i_parametrization_ice == ip_ice_fu_ir))) || ((i_parametrization_ice == ip_slingo_schr_ice_phf))) || ((i_parametrization_ice == ip_ice_fu_phf))) || ((i_parametrization_ice == ip_sun_shine_vn2_vis))) || ((i_parametrization_ice == ip_sun_shine_vn2_ir))) || ((i_parametrization_ice == ip_ice_t_iwc))) || ((i_parametrization_ice == ip_ice_iwc_only))) || ((i_parametrization_ice == ip_ice_baran))) || ((i_parametrization_ice == ip_ice_pade_2_phf)))) {
      n_parameter = i_dummy;
      { FRead _r(iu_spc, "(42x, i5)");
        _r.get(sp.ice.n_phf(i_ice));
        const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_12_0_2_int: read error line 2954"); }
      { FRead _r(iu_spc, "(39x, 1pe12.5, 4x, 1pe12.5)");
        _r.get(sp.ice.parm_min_dim(i_ice));
        _r.get(sp.ice.parm_max_dim(i_ice));
        const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_12_0_2_int: read error line 2956"); }
      { const int _e149 = sp.basic.n_band;
      for (i = 1; i <= _e149; ++i) {
        { FRead _r(iu_spc, "()");
          const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_12_0_2_int: read error line 2961"); }
        { FRead _r(iu_spc, "*");
          { const auto _v150 = fview(sp.ice.parm_list.sec<1>(RG(1, n_parameter, 1), IX(i), IX(i_ice)));
            for (int _i151 = 1; _i151 <= _v150.ext[0]; ++_i151)
              _r.get(_v150.at(_i151));
          }
          ios = _r.finish(); }
        if ((ios != 0)) {
          throw std::runtime_error("read_block_12_0_2_int: lines 2966-2970 not ported (not run in the reference cases)");
        }
      } }
    } else {
      throw std::runtime_error("read_block_12_0_2_int: lines 2975-2978 not ported (not run in the reference cases)");
    }
    sp.ice.l_ice_type(i_ice) = true;
    sp.ice.i_ice_parm(i_ice) = i_parametrization_ice;
  };
  auto read_block_13_0_0_int = [&]() -> void {
    [[maybe_unused]] int idum = uninit_value<int>();
    [[maybe_unused]] lg l_dum = 1;  // uninitialised logicals are .true. in the reference build
    [[maybe_unused]] double r_dum = uninit_value<double>();
    throw std::runtime_error("read_block_13_0_0_int: lines 3002-3020 not ported (not run in the reference cases)");
  };
  auto read_block_14_0_0_int = [&]() -> void {
    [[maybe_unused]] int idum = uninit_value<int>();
    [[maybe_unused]] int j = uninit_value<int>();
    [[maybe_unused]] Fal<int, 2> index_exclude;
    index_exclude.allocate(1, nd_band, 1, nd_band);
    { FRead _r(iu_spc, "(//)");
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_14_0_0_int: read error line 3041"); }
    { const int _e152 = sp.basic.n_band;
    for (i = 1; i <= _e152; ++i) {
      { FRead _r(iu_spc, "(i5, 7x, i5)");
        _r.get(idum);
        _r.get(sp.basic.n_band_exclude(i));
        ios = _r.finish(); }
      if ((ios != 0)) {
        throw std::runtime_error("read_block_14_0_0_int: lines 3048-3051 not ported (not run in the reference cases)");
      }
      if ((sp.basic.n_band_exclude(i) > 0)) {
        nd_exclude = std::max<int>(nd_exclude, sp.basic.n_band_exclude(i));
        { FRead _r(iu_spc, "(14x, 8(3x, i5))");
          for (j = 1; j <= sp.basic.n_band_exclude(i); j += 1) {
            _r.get(index_exclude(j, i));
          }
          const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_14_0_0_int: read error line 3055"); }
      }
      if ((ios != 0)) {
        throw std::runtime_error("read_block_14_0_0_int: lines 3060-3063 not ported (not run in the reference cases)");
      }
    } }
    sp.basic.index_exclude.allocate(1, nd_exclude, 1, nd_band);
    { const int _e153 = sp.basic.n_band;
    for (i = 1; i <= _e153; ++i) {
      { const int _e154 = sp.basic.n_band_exclude(i);
      for (j = 1; j <= _e154; ++j) {
        sp.basic.index_exclude(j, i) = index_exclude(j, i);
      } }
    } }
    index_exclude.deallocate();
  };
  auto read_block_15_0_0 = [&]() -> void {
    [[maybe_unused]] int idum_band = uninit_value<int>();
    [[maybe_unused]] int j = uninit_value<int>();
    [[maybe_unused]] int k = uninit_value<int>();
    { FRead _r(iu_spc, "(/14X, I5)");
      _r.get(sp.aerosol.n_aod_wavel);
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_15_0_0: read error line 3091"); }
    if ((!sp.aerosol.i_aod_type.allocated())) {
      if ((sp.aerosol.n_aod_wavel != 6)) {
        throw std::runtime_error("read_block_15_0_0: lines 3095-3098 not ported (not run in the reference cases)");
      }
      nd_aod_wavel = sp.aerosol.n_aod_wavel;
      sp.aerosol.i_aod_type.allocate(1, nd_aerosol_species);
      sp.aerosol.aod_wavel.allocate(1, nd_aod_wavel);
      sp.aerosol.aod_abs.allocate(1, nd_humidity, 1, nd_aerosol_species, 1, nd_aod_wavel);
      sp.aerosol.aod_scat.allocate(1, nd_humidity, 1, nd_aerosol_species, 1, nd_aod_wavel);
      {
        const auto _l163 = fview(sp.aerosol.aod_wavel.sec<1>(RG(1, 6, 1)));
        const auto _v162 = fview([&]() { static double _d[] = {380.0, 440.0, 550.0, 670.0, 865.0, 1020.0}; return Fa<double, 1>(_d, 1, 6); }());
        for (int _i155 = 1; _i155 <= _l163.ext[0]; ++_i155)
          _l163.at(_i155) = (1.0e-9 * _v162.at(_i155));
      }
    }
    { FRead _r(iu_spc, "(19x,I5, 15x, I5)");
      _r.get(i);
      _r.get(j);
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_15_0_0: read error line 3113"); }
    sp.aerosol.i_aod_type(i) = j;
    { FRead _r(iu_spc, "*");
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_15_0_0: read error line 3116"); }
    { const int _e164 = sp.aerosol.n_aod_wavel;
    for (k = 1; k <= _e164; ++k) {
      { FRead _r(iu_spc, "(I5,2(4X, 1PE12.5))");
        _r.get(idum_band);
        _r.get(sp.aerosol.aod_abs(1, i, k));
        _r.get(sp.aerosol.aod_scat(1, i, k));
        ios = _r.finish(); }
      if ((ios != 0)) {
        throw std::runtime_error("read_block_15_0_0: lines 3122-3125 not ported (not run in the reference cases)");
      }
    } }
  };
  auto read_block_15_1_0 = [&]() -> void {
    [[maybe_unused]] int j = uninit_value<int>();
    [[maybe_unused]] int k = uninit_value<int>();
    { FRead _r(iu_spc, "(/14X, I5)");
      _r.get(sp.aerosol.n_aod_wavel);
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_15_1_0: read error line 3143"); }
    if ((!sp.aerosol.i_aod_type.allocated())) {
      throw std::runtime_error("read_block_15_1_0: lines 3146-3162 not ported (not run in the reference cases)");
    }
    { FRead _r(iu_spc, "(19x,I5, 15x, I5)");
      _r.get(i);
      _r.get(j);
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_15_1_0: read error line 3165"); }
    sp.aerosol.i_aod_type(i) = j;
    { const int _e165 = sp.aerosol.n_aod_wavel;
    for (k = 1; k <= _e165; ++k) {
      { FRead _r(iu_spc, "(/)");
        const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_15_1_0: read error line 3169"); }
      { const int _e166 = sp.aerosol.nhumidity(i);
      for (j = 1; j <= _e166; ++j) {
        { FRead _r(iu_spc, "(2(4X, 1PE12.5))");
          _r.get(sp.aerosol.aod_abs(j, i, k));
          _r.get(sp.aerosol.aod_scat(j, i, k));
          ios = _r.finish(); }
        if ((ios != 0)) {
          throw std::runtime_error("read_block_15_1_0: lines 3175-3178 not ported (not run in the reference cases)");
        }
      } }
    } }
  };
  auto read_block_16_0_0_int = [&]() -> void {
    [[maybe_unused]] int idum_band = uninit_value<int>();
    [[maybe_unused]] int i_band = uninit_value<int>();
    [[maybe_unused]] int j = uninit_value<int>();
    [[maybe_unused]] int i_term = uninit_value<int>();
    [[maybe_unused]] int i_mix = uninit_value<int>();
    [[maybe_unused]] int ip = uninit_value<int>();
    [[maybe_unused]] int it = uninit_value<int>();
    throw std::runtime_error("read_block_16_0_0_int: lines 3202-3253 not ported (not run in the reference cases)");
  };
  auto read_block_17_0_0 = [&]() -> void {
    [[maybe_unused]] int desc_end = uninit_value<int>();
    [[maybe_unused]] int idum = uninit_value<int>();
    [[maybe_unused]] int i_band = uninit_value<int>();
    [[maybe_unused]] lg l_exist_var = 1;  // uninitialised logicals are .true. in the reference build
    [[maybe_unused]] Fal<double, 1> rayleigh_coeff;
    { for (;;) {
      { FRead _r(iu_spc, "(a80)");
        _r.get(line);
        ios = _r.finish(); }
      if ((fseq(fsub(line, 1, 4), "*END"))) {
        fio_backspace(iu_spc);
        break;
      }
      desc_end = fscan(line, "=", true);
      if ((desc_end == 0)) desc_end = (flen_trim(line) + 1);
      { const auto _c167 = fsub(line, 1, (desc_end - 1));
      if (fseq(_c167, "Number of spectral sub-bands") || fseq(_c167, "nd_sub_band")) {
        { FRead _r(fsub_from(line, (desc_end + 1)), "*");
          _r.get(sp.var.n_sub_band);
          ios = _r.finish(); }
        nd_sub_band = sp.var.n_sub_band;
        sp.var.index_sub_band.allocate(1, 2, 1, nd_sub_band);
        sp.var.wavelength_sub_band.allocate(0, 2, 1, nd_sub_band);
        rayleigh_coeff.allocate(1, nd_sub_band);
        if ((sp.var.n_sub_band > sp.basic.n_band)) {
          { FRead _r(iu_spc, "(a80)");
            _r.get(line);
            ios = _r.finish(); }
          { const int _e168 = sp.var.n_sub_band;
          for (i = 1; i <= _e168; ++i) {
            { FRead _r(iu_spc, "(3i7, 2x, 1pe16.9, 2(4x, 1pe16.9))");
              _r.get(idum);
              { const auto _v169 = fview(sp.var.index_sub_band.sec<1>(RG(sp.var.index_sub_band.lbound(1), sp.var.index_sub_band.ubound(1), 1), IX(i)));
                for (int _i170 = 1; _i170 <= _v169.ext[0]; ++_i170)
                  _r.get(_v169.at(_i170));
              }
              { const auto _v171 = fview(sp.var.wavelength_sub_band.sec<1>(RG(1, 2, 1), IX(i)));
                for (int _i172 = 1; _i172 <= _v171.ext[0]; ++_i172)
                  _r.get(_v171.at(_i172));
              }
              _r.get(rayleigh_coeff(i));
              ios = _r.finish(); }
            sp.var.wavelength_sub_band(0, i) = (1.0 / (((0.5 / sp.var.wavelength_sub_band(1, i)) + (0.5 / sp.var.wavelength_sub_band(2, i)))));
          } }
        } else if ((sp.var.n_sub_band == sp.basic.n_band)) {
          throw std::runtime_error("read_block_17_0_0: lines 3310-3336 not ported (not run in the reference cases)");
        } else {
          throw std::runtime_error("read_block_17_0_0: lines 3338-3340 not ported (not run in the reference cases)");
        }
        i = flen_trim(file_spectral);
        spectral_var = (std::string(fsub(file_spectral, 1, i)) + std::string("_var"));
        iu_spc2 = fio_new_unit();
        ios = fio_open(iu_spc2, spectral_var);
        iomessage = "";
        if ((ios == 0)) {
          l_exist_var = true;
        } else {
          l_exist_var = false;
          ios = 0;
        }
        sp.var.n_times = 0;
        nd_times = 0;
        sp.var.n_repeat_times = 0;
        sp.var.n_rayleigh_coeff = 0;
        if (l_exist_var) {
          throw std::runtime_error("read_block_17_0_0: lines 3365-3401 not ported (not run in the reference cases)");
        } else {
          sp.var.rayleigh_coeff.allocate(1, nd_sub_band, 0, nd_times);
        }
        {
          const auto _l181 = fview(sp.var.rayleigh_coeff.sec<1>(RG(sp.var.rayleigh_coeff.lbound(1), sp.var.rayleigh_coeff.ubound(1), 1), IX(0)));
          const auto _v180 = fview(rayleigh_coeff);
          for (int _i173 = 1; _i173 <= _l181.ext[0]; ++_i173)
            _l181.at(_i173) = _v180.at(_i173);
        }
        { const int _e182 = sp.var.n_times;
        for (i = 1; i <= _e182; ++i) {
          {
            const auto _l191 = fview(sp.var.rayleigh_coeff.sec<1>(RG((sp.var.n_rayleigh_coeff + 1), sp.var.rayleigh_coeff.ubound(1), 1), IX(i)));
            const auto _v190 = fview(rayleigh_coeff.sec<1>(RG((sp.var.n_rayleigh_coeff + 1), rayleigh_coeff.ubound(1), 1)));
            for (int _i183 = 1; _i183 <= _l191.ext[0]; ++_i183)
              _l191.at(_i183) = _v190.at(_i183);
          }
        } }
        rayleigh_coeff.deallocate();
      }
      }
      if ((ios != 0)) {
        throw std::runtime_error("read_block_17_0_0: lines 3417-3420 not ported (not run in the reference cases)");
      }
    } }
  };
  auto read_block_18_0_0 = [&]() -> void {
    [[maybe_unused]] int i_band = uninit_value<int>();
    [[maybe_unused]] int i_cont = uninit_value<int>();
    throw std::runtime_error("read_block_18_0_0: lines 3436-3463 not ported (not run in the reference cases)");
  };
  auto read_block_19_0_0 = [&]() -> void {
    [[maybe_unused]] int i_band = uninit_value<int>();
    [[maybe_unused]] int i_index = uninit_value<int>();
    [[maybe_unused]] Fal<int, 2> index_cont; index_cont.allocate(1, nd_cont, 1, nd_band);
    [[maybe_unused]] int number_term = uninit_value<int>();
    [[maybe_unused]] int i_cont_overlap = uninit_value<int>();
    [[maybe_unused]] int j = uninit_value<int>();
    [[maybe_unused]] int i_term = uninit_value<int>();
    [[maybe_unused]] int it = uninit_value<int>();
    [[maybe_unused]] lg l_k_cont_table_exists = 1;  // uninitialised logicals are .true. in the reference build
    throw std::runtime_error("read_block_19_0_0: lines 3489-3614 not ported (not run in the reference cases)");
  };
  auto read_block_20_0_0 = [&]() -> void {
    [[maybe_unused]] int i_path = uninit_value<int>();
    [[maybe_unused]] int i_wl = uninit_value<int>();
    [[maybe_unused]] int i_sub = uninit_value<int>();
    [[maybe_unused]] double sub_band_wn = uninit_value<double>();
    throw std::runtime_error("read_block_20_0_0: lines 3626-3690 not ported (not run in the reference cases)");
  };
  auto read_block_int = [&]() -> void {
    [[maybe_unused]] lg l_block_read = 1;  // uninitialised logicals are .true. in the reference build
    std::string line_temp(80, ' ');
    l_block_read = false;
    if ((i_type == 0)) {
      if ((i_subtype == 0)) {
        if ((i_version == 1)) {
          throw std::runtime_error("read_block_int: lines 339-340 not ported (not run in the reference cases)");
        } else if ((i_version == 2)) {
          read_block_0_0_2_int();
          l_block_read = true;
        }
      }
    } else if ((i_type == 1)) {
      if ((i_subtype == 0)) {
        if ((i_version == 0)) {
          read_block_1_0_0_int();
          l_block_read = true;
        }
      }
    } else if ((i_type == 2)) {
      if ((i_subtype == 0)) {
        if ((i_version == 0)) {
          read_block_2_0_0_int();
          l_block_read = true;
        } else if ((i_version == 1)) {
          throw std::runtime_error("read_block_int: lines 359-360 not ported (not run in the reference cases)");
        }
      } else if ((i_subtype == 1)) {
        throw std::runtime_error("read_block_int: lines 363-366 not ported (not run in the reference cases)");
      }
    } else if ((i_type == 3)) {
      if ((i_subtype == 0)) {
        if ((i_version == 0)) {
          read_block_3_0_0_int();
          l_block_read = true;
        }
      } else if ((i_subtype == 1)) {
        throw std::runtime_error("read_block_int: lines 375-378 not ported (not run in the reference cases)");
      }
    } else if ((i_type == 4)) {
      if ((i_subtype == 0)) {
        if ((i_version == 0)) {
          throw std::runtime_error("read_block_int: lines 383-384 not ported (not run in the reference cases)");
        } else if ((i_version == 1)) {
          read_block_4_0_1_int();
          l_block_read = true;
        }
      }
    } else if ((i_type == 5)) {
      if ((i_subtype == 0)) {
        if ((i_version == 0)) {
          throw std::runtime_error("read_block_int: lines 393-394 not ported (not run in the reference cases)");
        } else if ((i_version == 1)) {
          read_block_5_0_1_int();
          l_block_read = true;
        }
      } else if ((i_subtype == 1)) {
        throw std::runtime_error("read_block_int: lines 400-403 not ported (not run in the reference cases)");
      }
    } else if ((i_type == 6)) {
      if ((i_subtype == 0)) {
        if ((i_version == 0)) {
          throw std::runtime_error("read_block_int: lines 408-409 not ported (not run in the reference cases)");
        } else if ((i_version == 1)) {
          read_block_6_0_1_int();
          l_block_read = true;
        }
      }
    } else if ((i_type == 8)) {
      if ((i_subtype == 0)) {
        if ((i_version == 0)) {
          read_block_8_0_0_int();
          l_block_read = true;
        }
      }
    } else if ((i_type == 9)) {
      if ((i_subtype == 0)) {
        if ((i_version == 0)) {
          read_block_9_0_0_int();
          l_block_read = true;
        }
      } else if ((i_subtype == 1)) {
        throw std::runtime_error("read_block_int: lines 429-432 not ported (not run in the reference cases)");
      }
    } else if ((i_type == 10)) {
      if ((i_subtype == 0)) {
        if ((i_version == 0)) {
          throw std::runtime_error("read_block_int: lines 437-438 not ported (not run in the reference cases)");
        } else if ((i_version == 1)) {
          throw std::runtime_error("read_block_int: lines 440-441 not ported (not run in the reference cases)");
        } else if ((i_version == 2)) {
          read_block_10_0_2_int();
          l_block_read = true;
        }
      }
    } else if ((i_type == 11)) {
      if ((i_subtype == 0)) {
        if ((i_version == 1)) {
          throw std::runtime_error("read_block_int: lines 450-451 not ported (not run in the reference cases)");
        } else if ((i_version == 2)) {
          read_block_11_0_2_int();
          l_block_read = true;
        }
      } else if ((i_subtype == 1)) {
        if ((i_version == 0)) {
          throw std::runtime_error("read_block_int: lines 458-459 not ported (not run in the reference cases)");
        } else if ((i_version == 1)) {
          throw std::runtime_error("read_block_int: lines 461-462 not ported (not run in the reference cases)");
        } else if ((i_version == 2)) {
          read_block_11_1_2_int();
          l_block_read = true;
        }
      }
    } else if ((i_type == 12)) {
      if ((i_subtype == 0)) {
        if ((i_version == 0)) {
          throw std::runtime_error("read_block_int: lines 471-472 not ported (not run in the reference cases)");
        } else if ((i_version == 1)) {
          throw std::runtime_error("read_block_int: lines 474-475 not ported (not run in the reference cases)");
        } else if ((i_version == 2)) {
          read_block_12_0_2_int();
          l_block_read = true;
        }
      }
    } else if ((i_type == 13)) {
      throw std::runtime_error("read_block_int: lines 482-487 not ported (not run in the reference cases)");
    } else if ((i_type == 14)) {
      if ((i_subtype == 0)) {
        if ((i_version == 0)) {
          read_block_14_0_0_int();
          l_block_read = true;
        }
      }
    } else if ((i_type == 15)) {
      if ((i_subtype == 0)) {
        read_block_15_0_0();
        l_block_read = true;
      } else if ((i_subtype == 1)) {
        read_block_15_1_0();
        l_block_read = true;
      }
    } else if ((i_type == 16)) {
      throw std::runtime_error("read_block_int: lines 504-509 not ported (not run in the reference cases)");
    } else if ((i_type == 17)) {
      if ((i_subtype == 0)) {
        if ((i_version == 0)) {
          read_block_17_0_0();
          l_block_read = true;
        }
      }
    } else if ((i_type == 18)) {
      throw std::runtime_error("read_block_int: lines 518-523 not ported (not run in the reference cases)");
    } else if ((i_type == 19)) {
      throw std::runtime_error("read_block_int: lines 525-530 not ported (not run in the reference cases)");
    } else if ((i_type == 20)) {
      throw std::runtime_error("read_block_int: lines 532-537 not ported (not run in the reference cases)");
    }
    if ((ierr != i_normal)) {
      throw std::runtime_error("read_block_int: lines 541-542 not ported (not run in the reference cases)");
    }
    if ((!l_block_read)) {
      throw std::runtime_error("read_block_int: lines 547-561 not ported (not run in the reference cases)");
    }
  };
  nd_band = 1;
  nd_exclude = 1;
  nd_k_term = npd_k_term;
  nd_species = 1;
  nd_scale_variable = npd_scale_variable;
  nd_continuum = 1;
  nd_drop_type = npd_drop_type;
  nd_ice_type = npd_ice_type;
  nd_aerosol_species = 1;
  nd_thermal_coeff = 1;
  nd_cloud_parameter = npd_cloud_parameter;
  nd_humidity = npd_humidities;
  nd_aod_wavel = 0;
  nd_phase_term = 1;
  nd_tmp = 0;
  nd_pre = 0;
  nd_mix = 0;
  nd_band_mix_gas = 0;
  nd_sub_band_k = 0;
  nd_sub_band_gas = 1;
  nd_sub_band = 0;
  nd_times = 0;
  nd_cont = 0;
  nd_t_lookup_cont = 0;
  nd_k_term_cont = 0;
  nd_species_sb = 0;
  nd_gas_frac = 0;
  sp.dim.nd_type = npd_type;
  sp.basic.l_present.allocate(0, sp.dim.nd_type);
  {
    const auto _l199 = fview(sp.basic.l_present);
    for (int _i192 = 1; _i192 <= _l199.ext[0]; ++_i192)
      _l199.at(_i192) = false;
  }
  iu_spc = fio_new_unit();
  ios = fio_open(iu_spc, file_spectral);
  iomessage = "";
  if ((ios != 0)) {
    throw std::runtime_error("read_spectrum: lines 196-198 not ported (not run in the reference cases)");
  }
  i = flen_trim(file_spectral);
  spectral_k = (std::string(fsub(file_spectral, 1, i)) + std::string("_k"));
  l_exist_k = fio_exists(spectral_k);
  if (l_exist_k) {
    iu_spc1 = fio_new_unit();
    ios = fio_open(iu_spc1, spectral_k);
    iomessage = "";
    if ((ios != 0)) {
      throw std::runtime_error("read_spectrum: lines 210-214 not ported (not run in the reference cases)");
    }
    { for (;;) {
      { FRead _r(iu_spc1, "(a1)");
        _r.get(char_dum);
        const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_spectrum: read error line 218"); }
      if ((fseq(fsub(char_dum, 1, 1), "*"))) break;
    } }
  }
  { for (;;) {
    { FRead _r(iu_spc, "(a80)");
      _r.get(line);
      ios = _r.finish(); }
    if ((ios != 0)) break;
    if ((fseq(fsub(line, 1, 6), "*BLOCK"))) {
      { FRead _r(line, "(a15, i4, 12x, i4, 12x, i4)");
        _r.get(char_dum);
        _r.get(i_type);
        _r.get(i_subtype);
        _r.get(i_version);
        ios = _r.finish(); }
      if ((ios != 0)) {
        throw std::runtime_error("read_spectrum: lines 236-238 not ported (not run in the reference cases)");
      }
      read_block_int();
      if ((ierr != i_normal)) {
        throw std::runtime_error("read_spectrum: lines 244-244 not ported (not run in the reference cases)");
      }
      { FRead _r(iu_spc, "(a4)");
        _r.get(char_dum);
        const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_spectrum: read error line 248"); }
      if ((!fseq(fsub(char_dum, 1, 4), "*END"))) {
        throw std::runtime_error("read_spectrum: lines 250-255 not ported (not run in the reference cases)");
      }
      sp.basic.l_present(i_type) = true;
    }
  } }
  fio_close(iu_spc);
  if (l_exist_k) {
    fio_close(iu_spc1);
  }
  sp.dim.nd_aerosol_mr = nd_aerosol_species;
  sp.aerosol.n_aerosol_mr = sp.aerosol.n_aerosol;
  { const int _e200 = sp.gas.n_absorb;
  for (i = 1; i <= _e200; ++i) {
    if ((sp.gas.type_absorb(i) == ip_h2o)) sp.cont.index_water = i;
  } }
  sp.dim.nd_band = nd_band;
  sp.dim.nd_exclude = nd_exclude;
  sp.dim.nd_k_term = nd_k_term;
  sp.dim.nd_species = nd_species;
  sp.dim.nd_scale_variable = nd_scale_variable;
  sp.dim.nd_continuum = nd_continuum;
  sp.dim.nd_drop_type = nd_drop_type;
  sp.dim.nd_ice_type = nd_ice_type;
  sp.dim.nd_aerosol_species = nd_aerosol_species;
  sp.dim.nd_thermal_coeff = nd_thermal_coeff;
  sp.dim.nd_cloud_parameter = nd_cloud_parameter;
  sp.dim.nd_humidity = nd_humidity;
  sp.dim.nd_aod_wavel = nd_aod_wavel;
  sp.dim.nd_phase_term = nd_phase_term;
  sp.dim.nd_tmp = nd_tmp;
  sp.dim.nd_pre = nd_pre;
  sp.dim.nd_mix = nd_mix;
  sp.dim.nd_band_mix_gas = nd_band_mix_gas;
  sp.dim.nd_sub_band_k = nd_sub_band_k;
  sp.dim.nd_sub_band_gas = nd_sub_band_gas;
  sp.dim.nd_sub_band = nd_sub_band;
  sp.dim.nd_times = nd_times;
  sp.dim.nd_cont = nd_cont;
  sp.dim.nd_t_lookup_cont = nd_t_lookup_cont;
  sp.dim.nd_k_term_cont = nd_k_term_cont;
  sp.dim.nd_species_sb = nd_species_sb;
  sp.dim.nd_gas_frac = nd_gas_frac;
  allocate_spectrum(sp);
}

}  // namespace lfric::physics
