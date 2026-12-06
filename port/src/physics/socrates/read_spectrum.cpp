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
  using rad_pcf::i_warning;
  using rad_pcf::ip_rayleigh_total;
  using rad_pcf::ip_rayleigh_custom;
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
  using rad_pcf::ip_scale_ses2;
  using rad_pcf::ip_scale_power_quad;
  using rad_pcf::ip_scale_doppler_quad;
  using rad_pcf::ip_scale_null;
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
  using rad_pcf::ip_aerosol_param_phf_moist;
  using rad_pcf::ip_aerosol_param_phf_dry;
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
    { FRead _r(iu_spc, "*");
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_0_0_1_int: read error line 580"); }
    { FRead _r(iu_spc, "(27x, i5)");
      _r.get(sp.basic.n_band);
      ios = _r.finish(); }
    if ((ios != 0)) {
      cmessage = (std::string((std::string("*** Error in subroutine read_block_0_0_1.\n") + std::string("Number of bands could not be read: "))) + std::string(ftrim(iomessage)));
      ierr = i_err_fatal;
      return;
    }
    nd_band = sp.basic.n_band;
    sp.basic.n_band_exclude.allocate(1, nd_band);
    {
      const auto _l8 = fview(sp.basic.n_band_exclude.sec<1>(RG(1, nd_band, 1)));
      for (int _i1 = 1; _i1 <= _l8.ext[0]; ++_i1)
        _l8.at(_i1) = 0;
    }
    { FRead _r(iu_spc, "(36x, i5)");
      _r.get(sp.gas.n_absorb);
      ios = _r.finish(); }
    if ((ios != 0)) {
      cmessage = (std::string((std::string("*** Error in subroutine read_block_0_0_1.\n") + std::string("Number of absorbers could not be read: "))) + std::string(ftrim(iomessage)));
      ierr = i_err_fatal;
      return;
    }
    nd_species = std::max<int>(sp.gas.n_absorb, 1);
    { FRead _r(iu_spc, "(27x, i5)");
      _r.get(sp.aerosol.n_aerosol);
      ios = _r.finish(); }
    if ((ios != 0)) {
      cmessage = (std::string((std::string("*** Error in subroutine read_block_0_0_1. ") + std::string("Number of aerosols could not be read: "))) + std::string(ftrim(iomessage)));
      ierr = i_err_fatal;
      return;
    }
    nd_aerosol_species = std::max<int>(sp.aerosol.n_aerosol, 1);
    sp.gas.type_absorb.allocate(1, nd_species);
    { FRead _r(iu_spc, "(/)");
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_0_0_1_int: read error line 618"); }
    { const int _e9 = sp.gas.n_absorb;
    for (i = 1; i <= _e9; ++i) {
      { FRead _r(iu_spc, "(i5, 7x, i5, 7x, a)");
        _r.get(idum);
        _r.get(sp.gas.type_absorb(i));
        _r.get(chdum);
        const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_0_0_1_int: read error line 620"); }
    } }
    sp.aerosol.type_aerosol.allocate(1, nd_aerosol_species);
    { FRead _r(iu_spc, "(/)");
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_0_0_1_int: read error line 626"); }
    { const int _e10 = sp.aerosol.n_aerosol;
    for (i = 1; i <= _e10; ++i) {
      { FRead _r(iu_spc, "(i5, 7x, i5, 7x, a)");
        _r.get(idum);
        _r.get(sp.aerosol.type_aerosol(i));
        _r.get(chdum);
        const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_0_0_1_int: read error line 628"); }
    } }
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
      { const auto _c11 = fsub(line, 1, (desc_end - 1));
      if (fseq(_c11, "Number of spectral bands") || fseq(_c11, "nd_band")) {
        { FRead _r(fsub_from(line, (desc_end + 1)), "*");
          _r.get(sp.basic.n_band);
          ios = _r.finish(); }
        nd_band = sp.basic.n_band;
      }
      else if (fseq(_c11, "Total number of gaseous absorbers") || fseq(_c11, "nd_species")) {
        { FRead _r(fsub_from(line, (desc_end + 1)), "*");
          _r.get(sp.gas.n_absorb);
          ios = _r.finish(); }
        nd_species = std::max<int>(sp.gas.n_absorb, 1);
      }
      else if (fseq(_c11, "Total number of aerosols") || fseq(_c11, "nd_aerosol_species")) {
        { FRead _r(fsub_from(line, (desc_end + 1)), "*");
          _r.get(sp.aerosol.n_aerosol);
          ios = _r.finish(); }
        nd_aerosol_species = std::max<int>(sp.aerosol.n_aerosol, 1);
      }
      else if (fseq(_c11, "Total number of generalised continua") || fseq(_c11, "nd_cont")) {
        { FRead _r(fsub_from(line, (desc_end + 1)), "*");
          _r.get(sp.contgen.n_cont);
          ios = _r.finish(); }
        nd_cont = sp.contgen.n_cont;
      }
      else if (fseq(_c11, "Total number of photolysis pathways") || fseq(_c11, "nd_pathway")) {
        { FRead _r(fsub_from(line, (desc_end + 1)), "*");
          _r.get(sp.photol.n_pathway);
          ios = _r.finish(); }
        sp.dim.nd_pathway = sp.photol.n_pathway;
      }
      else if (fseq(_c11, "List of indexing numbers and absorbers.")) {
        sp.gas.type_absorb.allocate(1, nd_species);
        { FRead _r(iu_spc, "*");
          const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_0_0_2_int: read error line 677"); }
        { const int _e12 = sp.gas.n_absorb;
        for (i = 1; i <= _e12; ++i) {
          { FRead _r(iu_spc, "(i5, 7x, i5, 7x, a)");
            _r.get(idum);
            _r.get(sp.gas.type_absorb(i));
            _r.get(chdum);
            const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_0_0_2_int: read error line 679"); }
        } }
      }
      else if (fseq(_c11, "List of indexing numbers of aerosols.")) {
        sp.aerosol.type_aerosol.allocate(1, nd_aerosol_species);
        { FRead _r(iu_spc, "*");
          const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_0_0_2_int: read error line 684"); }
        { const int _e13 = sp.aerosol.n_aerosol;
        for (i = 1; i <= _e13; ++i) {
          { FRead _r(iu_spc, "(i5, 7x, i5, 7x, a)");
            _r.get(idum);
            _r.get(sp.aerosol.type_aerosol(i));
            _r.get(chdum);
            const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_0_0_2_int: read error line 686"); }
        } }
      }
      else if (fseq(_c11, "Listing of continuum indexing numbers and gases.")) {
        sp.contgen.index_cont_gas_1.allocate(1, nd_cont);
        sp.contgen.index_cont_gas_2.allocate(1, nd_cont);
        { FRead _r(iu_spc, "*");
          const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_0_0_2_int: read error line 692"); }
        { const int _e14 = sp.contgen.n_cont;
        for (i = 1; i <= _e14; ++i) {
          { FRead _r(iu_spc, "(i5, 5x, i5, 5x, 20x, 5x, i5)");
            _r.get(idum);
            _r.get(sp.contgen.index_cont_gas_1(i));
            _r.get(sp.contgen.index_cont_gas_2(i));
            const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_0_0_2_int: read error line 694"); }
        } }
      }
      else if (fseq(_c11, "List of photolysis pathways.")) {
        sp.photol.pathway_absorber.allocate(1, sp.dim.nd_pathway);
        sp.photol.pathway_products.allocate(1, sp.dim.nd_pathway);
        sp.photol.l_thermalise.allocate(1, sp.dim.nd_pathway);
        { FRead _r(iu_spc, "*");
          const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_0_0_2_int: read error line 702"); }
        { const int _e15 = sp.photol.n_pathway;
        for (i = 1; i <= _e15; ++i) {
          { FRead _r(iu_spc, "(2(i5, 7x),i5,l5)");
            _r.get(idum);
            _r.get(sp.photol.pathway_absorber(i));
            _r.get(sp.photol.pathway_products(i));
            _r.get(sp.photol.l_thermalise(i));
            ios = _r.finish(); }
          if ((ios > 0)) {
            ios = 0;
            fio_backspace(iu_spc);
            { FRead _r(iu_spc, "(2(i5, 7x),i5)");
              _r.get(idum);
              _r.get(sp.photol.pathway_absorber(i));
              _r.get(sp.photol.pathway_products(i));
              ios = _r.finish(); }
            sp.photol.l_thermalise(i) = false;
          }
        } }
      }
      else if (fseq(_c11, "Maximum number of k-terms in a band") || fseq(_c11, "nd_k_term")) {
        { FRead _r(fsub_from(line, (desc_end + 1)), "*");
          _r.get(nd_k_term);
          ios = _r.finish(); }
      }
      else if (fseq(_c11, "Maximum number of spectral sub-bands in a band") || fseq(_c11, "nd_sub_band_gas")) {
        { FRead _r(fsub_from(line, (desc_end + 1)), "*");
          _r.get(nd_sub_band_gas);
          ios = _r.finish(); }
      }
      else if (fseq(_c11, "Maximum number of continuum k-terms in a band") || fseq(_c11, "nd_k_term_cont")) {
        { FRead _r(fsub_from(line, (desc_end + 1)), "*");
          _r.get(nd_k_term_cont);
          ios = _r.finish(); }
      }
      }
      if ((ios != 0)) {
        cmessage = (std::string("Error in subroutine read_block_0_0_2_int: ") + std::string(ftrim(iomessage)));
        ierr = i_err_fatal;
        return;
      }
    } }
    sp.basic.n_band_exclude.allocate(1, nd_band);
    {
      const auto _l23 = fview(sp.basic.n_band_exclude.sec<1>(RG(1, nd_band, 1)));
      for (int _i16 = 1; _i16 <= _l23.ext[0]; ++_i16)
        _l23.at(_i16) = 0;
    }
  };
  auto read_block_1_0_0_int = [&]() -> void {
    [[maybe_unused]] int idum = uninit_value<int>();
    { FRead _r(iu_spc, "(//)");
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_1_0_0_int: read error line 753"); }
    sp.basic.wavelength_short.allocate(1, nd_band);
    sp.basic.wavelength_long.allocate(1, nd_band);
    { const int _e24 = sp.basic.n_band;
    for (i = 1; i <= _e24; ++i) {
      { FRead _r(iu_spc, "(i5, 7x, 1pe16.9, 4x, 1pe16.9)");
        _r.get(idum);
        _r.get(sp.basic.wavelength_short(i));
        _r.get(sp.basic.wavelength_long(i));
        ios = _r.finish(); }
      if ((ios != 0)) {
        cmessage = (std::string((std::string("*** Error in subroutine read_block_1_0_0.\n") + std::string("Wavelength limits of bands could not be read: "))) + std::string(ftrim(iomessage)));
        ierr = i_err_fatal;
        return;
      }
    } }
  };
  auto read_block_2_0_0_int = [&]() -> void {
    [[maybe_unused]] int idum = uninit_value<int>();
    { FRead _r(iu_spc, "(/)");
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_2_0_0_int: read error line 785"); }
    sp.solar.solar_flux_band.allocate(1, nd_band);
    { const int _e25 = sp.basic.n_band;
    for (i = 1; i <= _e25; ++i) {
      { FRead _r(iu_spc, "(i5, 7x, 1pe16.9)");
        _r.get(idum);
        _r.get(sp.solar.solar_flux_band(i));
        ios = _r.finish(); }
      if ((ios != 0)) {
        cmessage = (std::string("*** Error: solar spectral data are not correct: ") + std::string(ftrim(iomessage)));
        ierr = i_err_fatal;
        return;
      }
    } }
  };
  auto read_block_2_0_1_int = [&]() -> void {
    [[maybe_unused]] int idum = uninit_value<int>();
    { FRead _r(iu_spc, "(/)");
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_2_0_1_int: read error line 814"); }
    sp.solar.solar_flux_band.allocate(1, nd_band);
    sp.solar.weight_blue.allocate(1, nd_band);
    { const int _e26 = sp.basic.n_band;
    for (i = 1; i <= _e26; ++i) {
      { FRead _r(iu_spc, "(i5, 7x, 1pe16.9, 4x, 1pe16.9)");
        _r.get(idum);
        _r.get(sp.solar.solar_flux_band(i));
        _r.get(sp.solar.weight_blue(i));
        ios = _r.finish(); }
      if ((ios != 0)) {
        cmessage = (std::string("*** Error: solar spectral data are not correct: ") + std::string(ftrim(iomessage)));
        ierr = i_err_fatal;
        return;
      }
    } }
  };
  auto read_block_2_1_0_int = [&]() -> void {
    [[maybe_unused]] int iss = uninit_value<int>();
    [[maybe_unused]] int k = uninit_value<int>();
    [[maybe_unused]] int i_band = uninit_value<int>();
    [[maybe_unused]] int n_term = uninit_value<int>();
    static int i_solar_src = 3;
    sp.solar.solar_flux_band_ses.allocate(1, nd_k_term, 1, nd_band);
    { const int _e27 = i_solar_src;
    for (iss = 1; iss <= _e27; ++iss) {
      { FRead _r(iu_spc, "(/)");
        const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_2_1_0_int: read error line 855"); }
      { const int _e28 = sp.basic.n_band;
      for (i = 1; i <= _e28; ++i) {
        { FRead _r(iu_spc, "(I5, 7X, I5)");
          _r.get(i_band);
          _r.get(n_term);
          ios = _r.finish(); }
        { FRead _r(iu_spc, "(4(1X,1PE16.9))");
          for (k = 1; k <= n_term; k += 1) {
            _r.get(sp.solar.solar_flux_band_ses(k, i));
          }
          ios = _r.finish(); }
        if ((ios != 0)) {
          cmessage = (std::string("*** Error: solar spectral data are not correct: ") + std::string(ftrim(iomessage)));
          ierr = i_err_fatal;
          return;
        }
      } }
    } }
    { for (;;) {
      { FRead _r(iu_spc, "(a)");
        _r.get(char_dum);
        const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_2_1_0_int: read error line 872"); }
      if ((fseq(fsub(char_dum, 1, 4), "*END"))) {
        fio_backspace(iu_spc);
        break;
      }
    } }
  };
  auto read_block_3_0_0_int = [&]() -> void {
    [[maybe_unused]] int idum = uninit_value<int>();
    { FRead _r(iu_spc, "(//)");
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_3_0_0_int: read error line 893"); }
    sp.rayleigh.i_rayleigh_scheme = ip_rayleigh_total;
    sp.rayleigh.rayleigh_coeff.allocate(1, nd_band);
    { const int _e29 = sp.basic.n_band;
    for (i = 1; i <= _e29; ++i) {
      { FRead _r(iu_spc, "(i5, 7x, 1pe16.9)");
        _r.get(idum);
        _r.get(sp.rayleigh.rayleigh_coeff(i));
        ios = _r.finish(); }
      if ((ios != 0)) {
        cmessage = (std::string("*** Error: rayleigh scattering data are not correct: ") + std::string(ftrim(iomessage)));
        ierr = i_err_fatal;
        return;
      }
    } }
  };
  auto read_block_3_1_0_int = [&]() -> void {
    { FRead _r(iu_spc, "*");
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_3_1_0_int: read error line 920"); }
    sp.rayleigh.i_rayleigh_scheme = ip_rayleigh_custom;
    { FRead _r(iu_spc, "(38X, I5)");
      _r.get(sp.rayleigh.n_gas_rayleigh);
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_3_1_0_int: read error line 926"); }
    if ((ios != 0)) {
      cmessage = (std::string("*** Error: rayleigh scattering data are not correct: ") + std::string(ftrim(iomessage)));
      ierr = i_err_fatal;
      return;
    }
    sp.rayleigh.index_rayleigh.allocate(1, nd_species);
    { FRead _r(iu_spc, "(/, 15(2X, I3))");
      { const auto _v30 = fview(sp.rayleigh.index_rayleigh.sec<1>(RG(1, sp.rayleigh.n_gas_rayleigh, 1)));
        for (int _i31 = 1; _i31 <= _v30.ext[0]; ++_i31)
          _r.get(_v30.at(_i31));
      }
      ios = _r.finish(); }
    if ((ios != 0)) {
      cmessage = (std::string("*** Error: rayleigh scattering data are not correct: ") + std::string(ftrim(iomessage)));
      ierr = i_err_fatal;
      return;
    }
    sp.rayleigh.rayleigh_coeff_gas.allocate(1, nd_species, 1, nd_band);
    { const int _e32 = sp.basic.n_band;
    for (i = 1; i <= _e32; ++i) {
      { FRead _r(iu_spc, "(/, (4(3X, 1PE16.9)))");
        { const auto _v33 = fview(sp.rayleigh.rayleigh_coeff_gas.sec<1>(RG(1, sp.rayleigh.n_gas_rayleigh, 1), IX(i)));
          for (int _i34 = 1; _i34 <= _v33.ext[0]; ++_i34)
            _r.get(_v33.at(_i34));
        }
        ios = _r.finish(); }
      if ((ios != 0)) {
        cmessage = (std::string("*** Error: rayleigh scattering data are not correct: ") + std::string(ftrim(iomessage)));
        ierr = i_err_fatal;
        return;
      }
    } }
  };
  auto read_block_4_0_0_int = [&]() -> void {
    [[maybe_unused]] int idum = uninit_value<int>();
    [[maybe_unused]] int j = uninit_value<int>();
    { FRead _r(iu_spc, "(////)");
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_4_0_0_int: read error line 974"); }
    sp.gas.n_band_absorb.allocate(1, nd_band);
    sp.gas.i_overlap.allocate(1, nd_band);
    {
      const auto _l42 = fview(sp.gas.i_overlap);
      for (int _i35 = 1; _i35 <= _l42.ext[0]; ++_i35)
        _l42.at(_i35) = 0;
    }
    sp.gas.index_absorb.allocate(1, nd_species, 1, nd_band);
    { const int _e43 = sp.basic.n_band;
    for (i = 1; i <= _e43; ++i) {
      { FRead _r(iu_spc, "(i5, 7x, i5)");
        _r.get(idum);
        _r.get(sp.gas.n_band_absorb(i));
        ios = _r.finish(); }
      if ((ios != 0)) {
        cmessage = (std::string((std::string("*** Error in subroutine read_block_4_0_0.\n") + std::string("The list of absorbers is not correct: "))) + std::string(ftrim(iomessage)));
        ierr = i_err_fatal;
        return;
      }
      if ((sp.gas.n_band_absorb(i) > 0)) {
        { FRead _r(iu_spc, "(5x, 4(2x, i3))");
          for (j = 1; j <= sp.gas.n_band_absorb(i); j += 1) {
            _r.get(sp.gas.index_absorb(j, i));
          }
          ios = _r.finish(); }
      }
      if ((ios != 0)) {
        cmessage = (std::string((std::string("*** Error in subroutine read_block_4_0_0. ") + std::string("The index of absorbers is not correct: "))) + std::string(ftrim(iomessage)));
        ierr = i_err_fatal;
        return;
      }
    } }
  };
  auto read_block_4_0_1_int = [&]() -> void {
    [[maybe_unused]] int idum = uninit_value<int>();
    [[maybe_unused]] int j = uninit_value<int>();
    { FRead _r(iu_spc, "(////)");
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_4_0_1_int: read error line 1019"); }
    sp.gas.n_band_absorb.allocate(1, nd_band);
    sp.gas.i_overlap.allocate(1, nd_band);
    sp.gas.index_absorb.allocate(1, nd_species, 1, nd_band);
    { const int _e44 = sp.basic.n_band;
    for (i = 1; i <= _e44; ++i) {
      { FRead _r(iu_spc, "(i5, 2(7x, i5))");
        _r.get(idum);
        _r.get(sp.gas.n_band_absorb(i));
        _r.get(sp.gas.i_overlap(i));
        ios = _r.finish(); }
      if ((ios != 0)) {
        cmessage = (std::string((std::string("*** Error in subroutine read_block_4_0_1. ") + std::string("The list of absorbers is not correct: "))) + std::string(ftrim(iomessage)));
        ierr = i_err_fatal;
        return;
      }
      if ((sp.gas.n_band_absorb(i) > 0)) {
        { FRead _r(iu_spc, "(5x, 12(2x, i3))");
          for (j = 1; j <= sp.gas.n_band_absorb(i); j += 1) {
            _r.get(sp.gas.index_absorb(j, i));
          }
          ios = _r.finish(); }
      }
      if ((ios != 0)) {
        cmessage = (std::string((std::string("*** Error in subroutine read_block_4_0_1. ") + std::string("The index of absorbers is not correct: "))) + std::string(ftrim(iomessage)));
        ierr = i_err_fatal;
        return;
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
    sp.gas.i_band_k.allocate(1, nd_band, 1, nd_species);
    sp.gas.i_scale_k.allocate(1, nd_band, 1, nd_species);
    sp.gas.i_scale_fnc.allocate(1, nd_band, 1, nd_species);
    {
      const auto _l52 = fview(sp.gas.i_scale_fnc);
      for (int _i46 = 1; _i46 <= _l52.ext[1]; ++_i46)
        for (int _i45 = 1; _i45 <= _l52.ext[0]; ++_i45)
          _l52.at(_i45, _i46) = 0;
    }
    sp.gas.k.allocate(1, nd_k_term, 1, nd_band, 1, nd_species);
    sp.gas.w.allocate(1, nd_k_term, 1, nd_band, 1, nd_species);
    sp.gas.p_ref.allocate(1, nd_species, 1, nd_band);
    sp.gas.t_ref.allocate(1, nd_species, 1, nd_band);
    sp.gas.scale.allocate(1, nd_scale_variable, 1, nd_k_term, 1, nd_band, 1, nd_species);
    sp.gas.i_scat.allocate(1, nd_k_term, 1, nd_band, 1, nd_species);
    sp.gas.num_ref_p.allocate(1, nd_species, 1, nd_band);
    sp.gas.num_ref_t.allocate(1, nd_species, 1, nd_band);
    {
      const auto _l60 = fview(sp.gas.num_ref_p);
      for (int _i54 = 1; _i54 <= _l60.ext[1]; ++_i54)
        for (int _i53 = 1; _i53 <= _l60.ext[0]; ++_i53)
          _l60.at(_i53, _i54) = 0;
    }
    {
      const auto _l68 = fview(sp.gas.num_ref_t);
      for (int _i62 = 1; _i62 <= _l68.ext[1]; ++_i62)
        for (int _i61 = 1; _i61 <= _l68.ext[0]; ++_i61)
          _l68.at(_i61, _i62) = 0;
    }
    l_lookup = false;
    { FRead _r(iu_spc, "(///)");
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_5_0_0_int: read error line 1090"); }
    { const int _e69 = sp.basic.n_band;
    for (i = 1; i <= _e69; ++i) {
      { const int _e70 = sp.gas.n_band_absorb(i);
      for (j = 1; j <= _e70; ++j) {
        { FRead _r(iu_spc, "(i5, 5(7x, i5))");
          _r.get(idum_band);
          _r.get(idum_species);
          _r.get(number_term);
          _r.get(idum_scale);
          _r.get(idum_fnc);
          ios = _r.finish(); }
        if ((ios != 0)) {
          cmessage = (std::string((std::string("*** Error in subroutine read_block_5_0_0.\n") + std::string("k-distribution data are not consistent with the summary: "))) + std::string(ftrim(iomessage)));
          ierr = i_err_fatal;
          return;
        }
        jspecies(j, i) = idum_species;
        if (((((((((((idum_fnc != ip_scale_power_law)) && ((idum_fnc != ip_scale_power_quad))) && ((idum_fnc != ip_scale_doppler_quad))) && ((idum_fnc != ip_scale_wenyi))) && ((idum_fnc != ip_scale_dbl_pow_law))) && ((idum_fnc != ip_scale_dbl_pow_quad))) && ((idum_fnc != ip_scale_dbl_dop_quad))) && ((idum_fnc != ip_scale_lookup))) && ((idum_fnc != ip_scale_fnc_null)))) {
          cmessage = (std::string("*** Error in subroutine read_block_5_0_0. ") + std::string("an illegal scaling function has been specified."));
          ierr = i_err_fatal;
          return;
        }
        if ((number_term > nd_k_term)) {
          cmessage = (std::string((std::string("*** Error in subroutine read_block_5_0_0. ") + std::string("Too many esft terms have been given. "))) + std::string("Increase npd_k_term and recompile."));
          ierr = i_err_fatal;
          return;
        }
        sp.gas.i_band_k(idum_band, idum_species) = number_term;
        sp.gas.i_scale_k(idum_band, idum_species) = idum_scale;
        sp.gas.i_scale_fnc(idum_band, idum_species) = idum_fnc;
        if ((idum_fnc == ip_scale_lookup)) {
          if ((!l_exist_k)) {
            cmessage = (std::string("Extended spectral file cannot be opened, ") + std::string("k-term lookup table for BLOCK 5 cannot be read."));
            ierr = i_err_fatal;
            return;
          }
          { FRead _r(iu_spc, "(2(7x, i5))");
            _r.get(sp.gas.num_ref_p(idum_species, idum_band));
            _r.get(sp.gas.num_ref_t(idum_species, idum_band));
            const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_5_0_0_int: read error line 1138"); }
          l_lookup = true;
        } else {
          { FRead _r(iu_spc, "(2(6x, 1pe16.9))");
            _r.get(sp.gas.p_ref(idum_species, idum_band));
            _r.get(sp.gas.t_ref(idum_species, idum_band));
            const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_5_0_0_int: read error line 1143"); }
        }
        { const int _e71 = number_term;
        for (i_term = 1; i_term <= _e71; ++i_term) {
          { FRead _r(iu_spc, "(2(3x, 1pe16.9),i3,:,(t42, 1pe16.9,3x,1pe16.9))");
            _r.get(sp.gas.k(i_term, idum_band, idum_species));
            _r.get(sp.gas.w(i_term, idum_band, idum_species));
            _r.get(sp.gas.i_scat(i_term, idum_band, idum_species));
            for (l = 1; l <= n_scale_variable(idum_fnc); l += 1) {
              _r.get(sp.gas.scale(l, i_term, idum_band, idum_species));
            }
            ios = _r.finish(); }
          if ((ios != 0)) {
            cmessage = (std::string((std::string("*** Error in subroutine read_block_5_0_0.\n") + std::string("k-distribution data are not consistent with the summary: "))) + std::string(ftrim(iomessage)));
            ierr = i_err_fatal;
            return;
          }
        } }
      } }
    } }
    if (l_lookup) {
      nd_pre = [&]() { const auto _v79 = fview(sp.gas.num_ref_p); int _acc = std::numeric_limits<int>::lowest(); for (int _i73 = 1; _i73 <= _v79.ext[1]; ++_i73) for (int _i72 = 1; _i72 <= _v79.ext[0]; ++_i72) { { const auto _x = _v79.at(_i72, _i73); if (_x > _acc) _acc = _x; } } return _acc; }();
      nd_tmp = [&]() { const auto _v87 = fview(sp.gas.num_ref_t); int _acc = std::numeric_limits<int>::lowest(); for (int _i81 = 1; _i81 <= _v87.ext[1]; ++_i81) for (int _i80 = 1; _i80 <= _v87.ext[0]; ++_i80) { { const auto _x = _v87.at(_i80, _i81); if (_x > _acc) _acc = _x; } } return _acc; }();
      sp.gas.p_lookup.allocate(1, nd_pre);
      sp.gas.t_lookup.allocate(1, nd_tmp, 1, nd_pre);
      sp.gas.k_lookup.allocate(1, nd_tmp, 1, nd_pre, 1, nd_k_term, 1, nd_species, 1, nd_band);
      { FRead _r(iu_spc1, "(/)");
        const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_5_0_0_int: read error line 1178"); }
      { const int _e88 = nd_pre;
      for (ip = 1; ip <= _e88; ++ip) {
        { FRead _r(iu_spc1, "(6(1PE13.6))");
          _r.get(sp.gas.p_lookup(ip));
          for (it = 1; it <= nd_tmp; it += 1) {
            _r.get(sp.gas.t_lookup(it, ip));
          }
          ios = _r.finish(); }
        if ((ios != 0)) {
          ierr = i_err_fatal;
          return;
        }
        sp.gas.p_lookup(ip) = std::log(sp.gas.p_lookup(ip));
      } }
      { const int _e89 = sp.basic.n_band;
      for (i = 1; i <= _e89; ++i) {
        { const int _e90 = sp.gas.n_band_absorb(i);
        for (j = 1; j <= _e90; ++j) {
          idum_species = jspecies(j, i);
          if ((sp.gas.i_scale_fnc(i, idum_species) == ip_scale_lookup)) {
            if (((sp.gas.num_ref_p(idum_species, i) != nd_pre) || (sp.gas.num_ref_t(idum_species, i) != nd_tmp))) {
              cmessage = (std::string("*** Error in subroutine read_block_5_0_0: ") + std::string("P/T lookup table size is not consistent."));
              ierr = i_err_fatal;
              return;
            }
            { FRead _r(iu_spc1, "(/)");
              const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_5_0_0_int: read error line 1204"); }
            { const int _e91 = sp.gas.i_band_k(i, idum_species);
            for (i_term = 1; i_term <= _e91; ++i_term) {
              { const int _e92 = nd_pre;
              for (ip = 1; ip <= _e92; ++ip) {
                { FRead _r(iu_spc1, "(6(1PE13.6))");
                  for (it = 1; it <= nd_tmp; it += 1) {
                    _r.get(sp.gas.k_lookup(it, ip, i_term, idum_species, i));
                  }
                  ios = _r.finish(); }
                if ((ios != 0)) {
                  ierr = i_err_fatal;
                  return;
                }
              } }
            } }
          }
        } }
      } }
    }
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
      const auto _l100 = fview(sp.gas.i_scale_fnc);
      for (int _i94 = 1; _i94 <= _l100.ext[1]; ++_i94)
        for (int _i93 = 1; _i93 <= _l100.ext[0]; ++_i93)
          _l100.at(_i93, _i94) = 0;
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
      const auto _l108 = fview(sp.gas.num_ref_p);
      for (int _i102 = 1; _i102 <= _l108.ext[1]; ++_i102)
        for (int _i101 = 1; _i101 <= _l108.ext[0]; ++_i101)
          _l108.at(_i101, _i102) = 0;
    }
    {
      const auto _l116 = fview(sp.gas.num_ref_t);
      for (int _i110 = 1; _i110 <= _l116.ext[1]; ++_i110)
        for (int _i109 = 1; _i109 <= _l116.ext[0]; ++_i109)
          _l116.at(_i109, _i110) = 0;
    }
    {
      const auto _l124 = fview(sp.gas.n_t_lookup_gas);
      for (int _i117 = 1; _i117 <= _l124.ext[0]; ++_i117)
        _l124.at(_i117) = 0;
    }
    {
      const auto _l132 = fview(sp.gas.index_sb);
      for (int _i125 = 1; _i125 <= _l132.ext[0]; ++_i125)
        _l132.at(_i125) = 0;
    }
    {
      const auto _l140 = fview(sp.gas.n_sub_band_gas);
      for (int _i134 = 1; _i134 <= _l140.ext[1]; ++_i134)
        for (int _i133 = 1; _i133 <= _l140.ext[0]; ++_i133)
          _l140.at(_i133, _i134) = 1;
    }
    {
      const auto _l148 = fview(sp.gas.sub_band_k);
      for (int _i143 = 1; _i143 <= _l148.ext[2]; ++_i143)
        for (int _i142 = 1; _i142 <= _l148.ext[1]; ++_i142)
          for (int _i141 = 1; _i141 <= _l148.ext[0]; ++_i141)
            _l148.at(_i141, _i142, _i143) = 0;
    }
    l_lookup = false;
    l_t_lookup = false;
    { for (;;) {
      { FRead _r(iu_spc, "(a80)");
        _r.get(line);
        ios = _r.finish(); }
      if ((fseq(fsub(line, 1, 4), "*END"))) {
        cmessage = (std::string("*** Error in subroutine read_block_5_0_1.\n") + std::string("No data found."));
        ierr = i_err_fatal;
        return;
      }
      { const auto _c149 = ftrim(line);
      if (fseq(_c149, "Self-broadened indexing numbers of all absorbers.")) {
        { FRead _r(iu_spc, "(/,6(2x, i3))");
          { const auto _v150 = fview(sp.gas.index_sb.sec<1>(RG(1, sp.gas.n_absorb, 1)));
            for (int _i151 = 1; _i151 <= _v150.ext[0]; ++_i151)
              _r.get(_v150.at(_i151));
          }
          ios = _r.finish(); }
      }
      else if (fseq(_c149, (std::string("Band        Gas, Number of k-terms, ") + std::string("Scaling type and scaling function,")))) {
        break;
      }
      }
      if ((ios != 0)) {
        cmessage = (std::string("Error in subroutine read_block_5_0_1: ") + std::string(ftrim(iomessage)));
        ierr = i_err_fatal;
        return;
      }
    } }
    {
      const auto _l160 = fview(sp.gas.l_self_broadening);
      const auto _v159 = fview(sp.gas.index_sb);
      for (int _i152 = 1; _i152 <= _l160.ext[0]; ++_i152)
        _l160.at(_i152) = (_v159.at(_i152) > 0);
    }
    sp.gas.n_absorb_sb = [&]() { const auto _v168 = fview(sp.gas.l_self_broadening); int _acc = 0; for (int _i161 = 1; _i161 <= _v168.ext[0]; ++_i161) { if (_v168.at(_i161)) ++_acc; } return _acc; }();
    nd_species_sb = sp.gas.n_absorb_sb;
    { FRead _r(iu_spc, "(/)");
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_5_0_1_int: read error line 1318"); }
    { const int _e169 = sp.basic.n_band;
    for (i = 1; i <= _e169; ++i) {
      { const int _e170 = sp.gas.n_band_absorb(i);
      for (j = 1; j <= _e170; ++j) {
        { FRead _r(iu_spc, "(i5, 5(7x, i5))");
          _r.get(idum_band);
          _r.get(idum_species);
          _r.get(number_term);
          _r.get(idum_scale);
          _r.get(idum_fnc);
          ios = _r.finish(); }
        if ((ios != 0)) {
          cmessage = (std::string((std::string((std::string("*** Error in subroutine read_block_5_0_1.\n") + std::string("k-distribution data are not consistent with the summary: "))) + std::string("\nError: "))) + std::string(ftrim(iomessage)));
          ierr = i_err_fatal;
          return;
        }
        jspecies(j, i) = idum_species;
        if ((((((((((((idum_fnc != ip_scale_power_law)) && ((idum_fnc != ip_scale_power_quad))) && ((idum_fnc != ip_scale_doppler_quad))) && ((idum_fnc != ip_scale_wenyi))) && ((idum_fnc != ip_scale_dbl_pow_law))) && ((idum_fnc != ip_scale_dbl_pow_quad))) && ((idum_fnc != ip_scale_dbl_dop_quad))) && ((idum_fnc != ip_scale_lookup))) && ((idum_fnc != ip_scale_t_lookup))) && ((idum_fnc != ip_scale_fnc_null)))) {
          cmessage = (std::string("*** Error in subroutine read_block_5_0_1. ") + std::string("an illegal scaling function has been specified."));
          ierr = i_err_fatal;
          return;
        }
        if ((number_term > nd_k_term)) {
          cmessage = (std::string((std::string("*** Error in subroutine read_block_5_0_1. ") + std::string("Too many esft terms have been given. "))) + std::string("Increase npd_k_term and recompile."));
          ierr = i_err_fatal;
          return;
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
            cmessage = (std::string("*** Error in subroutine read_block_5_0_1: ") + std::string("P/T lookup table size is not consistent."));
            ierr = i_err_fatal;
            return;
          }
          l_lookup = true;
        } else if ((idum_fnc == ip_scale_t_lookup)) {
          sp.gas.num_ref_p(idum_species, idum_band) = 1;
          { FRead _r(iu_spc, "(14x, i5)");
            _r.get(sp.gas.num_ref_t(idum_species, idum_band));
            const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_5_0_1_int: read error line 1376"); }
          l_t_lookup = true;
        } else {
          { FRead _r(iu_spc, "(2(6x, 1pe16.9))");
            _r.get(sp.gas.p_ref(idum_species, idum_band));
            _r.get(sp.gas.t_ref(idum_species, idum_band));
            const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_5_0_1_int: read error line 1380"); }
        }
        { const int _e171 = number_term;
        for (i_term = 1; i_term <= _e171; ++i_term) {
          { FRead _r(iu_spc, "(2(3x, 1pe16.9),i3,:,(t42, 1pe16.9,3x,1pe16.9))");
            _r.get(sp.gas.k(i_term, idum_band, idum_species));
            _r.get(sp.gas.w(i_term, idum_band, idum_species));
            _r.get(sp.gas.i_scat(i_term, idum_band, idum_species));
            for (l = 1; l <= n_scale_variable(idum_fnc); l += 1) {
              _r.get(sp.gas.scale(l, i_term, idum_band, idum_species));
            }
            ios = _r.finish(); }
          if ((ios != 0)) {
            cmessage = (std::string((std::string((std::string("*** Error in subroutine read_block_5_0_1.\n") + std::string("k-distribution data are not consistent with the summary: "))) + std::string("\nError: "))) + std::string(ftrim(iomessage)));
            ierr = i_err_fatal;
            return;
          }
        } }
      } }
    } }
    if ((((l_lookup || l_t_lookup)) && (!l_exist_k))) {
      cmessage = (std::string("Extended spectral file cannot be opened, ") + std::string("k-term lookup table for BLOCK 5 cannot be read."));
      ierr = i_err_fatal;
      return;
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
      { const int _e172 = nd_pre;
      for (ip = 1; ip <= _e172; ++ip) {
        { FRead _r(iu_spc1, "(6(1PE13.6))");
          _r.get(sp.gas.p_lookup(ip));
          for (it = 1; it <= nd_tmp; it += 1) {
            _r.get(sp.gas.t_lookup(it, ip));
          }
          ios = _r.finish(); }
        if ((ios != 0)) {
          ierr = i_err_fatal;
          return;
        }
        sp.gas.p_lookup(ip) = std::log(sp.gas.p_lookup(ip));
      } }
      if ([&]() { const auto _v180 = fview(sp.gas.l_self_broadening); bool _acc = false; for (int _i173 = 1; _i173 <= _v180.ext[0]; ++_i173) { if (_v180.at(_i173)) _acc = true; } return _acc; }()) {
        { FRead _r(iu_spc1, "(/,14X,I4)");
          _r.get(sp.gas.n_gas_frac);
          const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_5_0_1_int: read error line 1457"); }
        nd_gas_frac = sp.gas.n_gas_frac;
        sp.gas.gf_lookup.allocate(1, nd_gas_frac);
        sp.gas.k_lookup_sb.allocate(1, nd_tmp, 1, nd_pre, 1, nd_gas_frac, 1, nd_k_term, 1, nd_species_sb, 1, nd_band);
        { FRead _r(iu_spc1, "(6(1PE13.6))");
          { const auto _v181 = fview(sp.gas.gf_lookup.sec<1>(RG(1, sp.gas.n_gas_frac, 1)));
            for (int _i182 = 1; _i182 <= _v181.ext[0]; ++_i182)
              _r.get(_v181.at(_i182));
          }
          ios = _r.finish(); }
        if ((ios != 0)) {
          ierr = i_err_fatal;
          return;
        }
      }
      { const int _e183 = sp.basic.n_band;
      for (i = 1; i <= _e183; ++i) {
        { const int _e184 = sp.gas.n_band_absorb(i);
        for (j = 1; j <= _e184; ++j) {
          idum_species = jspecies(j, i);
          if ((sp.gas.i_scale_fnc(i, idum_species) == ip_scale_lookup)) {
            { FRead _r(iu_spc1, "(/)");
              const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_5_0_1_int: read error line 1479"); }
            if (sp.gas.l_self_broadening(idum_species)) {
              idum_species_sb = sp.gas.index_sb(idum_species);
              { const int _e185 = sp.gas.i_band_k(i, idum_species);
              for (i_term = 1; i_term <= _e185; ++i_term) {
                { const int _e186 = sp.gas.n_gas_frac;
                for (igf = 1; igf <= _e186; ++igf) {
                  { const int _e187 = nd_pre;
                  for (ip = 1; ip <= _e187; ++ip) {
                    { FRead _r(iu_spc1, "(6(1PE13.6))");
                      for (it = 1; it <= nd_tmp; it += 1) {
                        _r.get(sp.gas.k_lookup_sb(it, ip, igf, i_term, idum_species_sb, i));
                      }
                      ios = _r.finish(); }
                    if ((ios != 0)) {
                      ierr = i_err_fatal;
                      return;
                    }
                  } }
                } }
              } }
            } else {
              { const int _e188 = sp.gas.i_band_k(i, idum_species);
              for (i_term = 1; i_term <= _e188; ++i_term) {
                { const int _e189 = nd_pre;
                for (ip = 1; ip <= _e189; ++ip) {
                  { FRead _r(iu_spc1, "(6(1PE13.6))");
                    for (it = 1; it <= nd_tmp; it += 1) {
                      _r.get(sp.gas.k_lookup(it, ip, i_term, idum_species, i));
                    }
                    ios = _r.finish(); }
                  if ((ios != 0)) {
                    ierr = i_err_fatal;
                    return;
                  }
                } }
              } }
            }
          }
        } }
      } }
    }
    if (l_t_lookup) {
      l_k_table_exists = false;
      fio_rewind(iu_spc1);
      { for (;;) {
        { FRead _r(iu_spc1, "(a80)");
          _r.get(char_dum);
          const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_5_0_1_int: read error line 1527"); }
        if ((fseq(fsub(char_dum, 1, 6), "*BLOCK"))) {
          if ((fseq(fsub(char_dum, 9, 28), "temperature k-tables"))) {
            l_k_table_exists = true;
            break;
          }
        }
      } }
      if ((!l_k_table_exists)) {
        cmessage = "No temperature k-tables in extended spectral file.";
        ierr = i_err_fatal;
        return;
      }
      { FRead _r(iu_spc1, "(/, 9x, i4)");
        _r.get(sp.dim.nd_t_lookup_gas);
        ios = _r.finish(); }
      if ((ios != 0)) {
        ierr = i_err_fatal;
        return;
      }
      sp.gas.t_lookup_gas.allocate(1, sp.dim.nd_t_lookup_gas, 1, nd_species);
      sp.gas.k_t_lookup_gas.allocate(1, sp.dim.nd_t_lookup_gas, 1, nd_k_term, 1, nd_species, 1, nd_band);
      { const int _e190 = sp.gas.n_absorb;
      for (idum_species = 1; idum_species <= _e190; ++idum_species) {
        if ([&]() { const auto _v198 = fview(sp.gas.i_scale_fnc.sec<1>(RG(sp.gas.i_scale_fnc.lbound(1), sp.gas.i_scale_fnc.ubound(1), 1), IX(idum_species))); bool _acc = false; for (int _i191 = 1; _i191 <= _v198.ext[0]; ++_i191) { if ((_v198.at(_i191) == ip_scale_t_lookup)) _acc = true; } return _acc; }()) {
          { FRead _r(iu_spc1, "(/,27x,i4)");
            _r.get(sp.gas.n_t_lookup_gas(idum_species));
            ios = _r.finish(); }
          { FRead _r(iu_spc1, "(6(1PE13.6))");
            { const auto _v199 = fview(sp.gas.t_lookup_gas.sec<1>(RG(1, sp.gas.n_t_lookup_gas(idum_species), 1), IX(idum_species)));
              for (int _i200 = 1; _i200 <= _v199.ext[0]; ++_i200)
                _r.get(_v199.at(_i200));
            }
            ios = _r.finish(); }
          if ((ios != 0)) {
            ierr = i_err_fatal;
            return;
          }
        }
      } }
      { const int _e201 = sp.basic.n_band;
      for (i = 1; i <= _e201; ++i) {
        { const int _e202 = sp.gas.n_band_absorb(i);
        for (j = 1; j <= _e202; ++j) {
          idum_species = sp.gas.index_absorb(j, i);
          if ((sp.gas.i_scale_fnc(i, idum_species) == ip_scale_t_lookup)) {
            { FRead _r(iu_spc1, "(/)");
              const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_5_0_1_int: read error line 1578"); }
            { const int _e203 = sp.gas.i_band_k(i, idum_species);
            for (i_term = 1; i_term <= _e203; ++i_term) {
              { FRead _r(iu_spc1, "(6(1PE13.6))");
                { const auto _v204 = fview(sp.gas.k_t_lookup_gas.sec<1>(RG(1, sp.gas.n_t_lookup_gas(idum_species), 1), IX(i_term), IX(idum_species), IX(i)));
                  for (int _i205 = 1; _i205 <= _v204.ext[0]; ++_i205)
                    _r.get(_v204.at(_i205));
                }
                ios = _r.finish(); }
              if ((ios != 0)) {
                ierr = i_err_fatal;
                return;
              }
            } }
          }
        } }
      } }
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
          cmessage = "Sub-band data block not correctly terminated.";
          ierr = i_err_fatal;
          return;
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
          { const int _e206 = n_sub_band_gas;
          for (isb = 1; isb <= _e206; ++isb) {
            { FRead _r(iu_spc1, "(8x, i8, 3(2x,1PE16.9))");
              _r.get(sp.gas.sub_band_k(isb, idum_band, idum_species));
              _r.get(sp.gas.sub_band_w(isb, idum_band, idum_species));
              { const auto _v207 = fview(sp.gas.wavelength_sub_band.sec<1>(RG(sp.gas.wavelength_sub_band.lbound(1), sp.gas.wavelength_sub_band.ubound(1), 1), IX(isb), IX(idum_band), IX(idum_species)));
                for (int _i208 = 1; _i208 <= _v207.ext[0]; ++_i208)
                  _r.get(_v207.at(_i208));
              }
              ios = _r.finish(); }
          } }
          if (([&]() { const auto _v216 = fview(sp.gas.sub_band_k.sec<1>(RG(1, n_sub_band_gas, 1), IX(idum_band), IX(idum_species))); int _acc = std::numeric_limits<int>::lowest(); for (int _i209 = 1; _i209 <= _v216.ext[0]; ++_i209) { { const auto _x = _v216.at(_i209); if (_x > _acc) _acc = _x; } } return _acc; }() > sp.gas.i_band_k(idum_band, idum_species))) {
            ierr = i_err_fatal;
            return;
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
    if ((!l_exist_k)) {
      cmessage = (std::string("Extended spectral file cannot be opened, ") + std::string("k-terms for BLOCK 5 cannot be read."));
      ierr = i_err_fatal;
      return;
    }
    sp.gas.i_band_k_ses.allocate(1, nd_band);
    sp.gas.num_ref_p.allocate(1, 1, 1, nd_band);
    sp.gas.num_mix.allocate(1, nd_band);
    sp.gas.f_mix.allocate(1, nd_band);
    sp.gas.w_ses.allocate(1, nd_k_term, 1, nd_band);
    sp.gas.i_scale_fnc.allocate(1, nd_band, 1, nd_species);
    sp.gas.i_scale_k.allocate(1, nd_band, 1, nd_species);
    {
      const auto _l224 = fview(sp.gas.i_scale_fnc);
      for (int _i218 = 1; _i218 <= _l224.ext[1]; ++_i218)
        for (int _i217 = 1; _i217 <= _l224.ext[0]; ++_i217)
          _l224.at(_i217, _i218) = ip_scale_ses2;
    }
    {
      const auto _l232 = fview(sp.gas.i_scale_k);
      for (int _i226 = 1; _i226 <= _l232.ext[1]; ++_i226)
        for (int _i225 = 1; _i225 <= _l232.ext[0]; ++_i225)
          _l232.at(_i225, _i226) = ip_scale_null;
    }
    { FRead _r(iu_spc, "(/)");
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_5_1_0_int: read error line 1695"); }
    { const int _e233 = sp.basic.n_band;
    for (i = 1; i <= _e233; ++i) {
      { FRead _r(iu_spc, "(4I5, 1x, 1PE16.9 )");
        _r.get(idum_band);
        _r.get(i_band_k_ses);
        _r.get(num_ref_p);
        _r.get(num_mix);
        _r.get(f_mix);
        ios = _r.finish(); }
      if ((ios != 0)) {
        cmessage = (std::string((std::string("*** 1st error in subroutine read_block_5_1_0.\n") + std::string(" ESFT data is not consistent with summary: "))) + std::string(ftrim(iomessage)));
        ierr = i_err_fatal;
        return;
      }
      sp.gas.i_band_k_ses(idum_band) = i_band_k_ses;
      sp.gas.num_ref_p(1, idum_band) = num_ref_p;
      sp.gas.num_mix(idum_band) = num_mix;
      sp.gas.f_mix(idum_band) = f_mix;
      { FRead _r(iu_spc, "(4(1X,1PE16.9))");
        for (k = 1; k <= i_band_k_ses; k += 1) {
          _r.get(sp.gas.w_ses(k, idum_band));
        }
        ios = _r.finish(); }
      if ((ios != 0)) {
        cmessage = (std::string((std::string("*** 2nd error in subroutine read_block_5_1_0.\n") + std::string(" ESFT data is not consistent with summary: "))) + std::string(ftrim(iomessage)));
        ierr = i_err_fatal;
        return;
      }
    } }
    nd_pre = [&]() { const auto _v241 = fview(sp.gas.num_ref_p.sec<1>(IX(1), RG(1, sp.basic.n_band, 1))); int _acc = std::numeric_limits<int>::lowest(); for (int _i234 = 1; _i234 <= _v241.ext[0]; ++_i234) { { const auto _x = _v241.at(_i234); if (_x > _acc) _acc = _x; } } return _acc; }();
    nd_tmp = 5;
    nd_mix = [&]() { const auto _v249 = fview(sp.gas.num_mix.sec<1>(RG(1, sp.basic.n_band, 1))); int _acc = std::numeric_limits<int>::lowest(); for (int _i242 = 1; _i242 <= _v249.ext[0]; ++_i242) { { const auto _x = _v249.at(_i242); if (_x > _acc) _acc = _x; } } return _acc; }();
    nd_band_mix_gas = [&]() { const auto _v257 = fview(sp.gas.num_mix.sec<1>(RG(1, sp.basic.n_band, 1))); int _acc = 0; for (int _i250 = 1; _i250 <= _v257.ext[0]; ++_i250) { if ((_v257.at(_i250) > 1)) ++_acc; } return _acc; }();
    sp.gas.k_lookup.allocate(1, nd_tmp, 1, nd_pre, 1, nd_k_term, 1, nd_species, 1, nd_band);
    { const int _e258 = sp.basic.n_band;
    for (i = 1; i <= _e258; ++i) {
      { FRead _r(iu_spc1, "(/)");
        const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_5_1_0_int: read error line 1733"); }
      { const int _e259 = sp.gas.n_band_absorb(i);
      for (i_gas = 1; i_gas <= _e259; ++i_gas) {
        { const int _e260 = sp.gas.i_band_k_ses(i);
        for (i_term = 1; i_term <= _e260; ++i_term) {
          { const int _e261 = sp.gas.num_ref_p(1, i);
          for (ip = 1; ip <= _e261; ++ip) {
            { FRead _r(iu_spc1, "(5(1PE12.6,1x))");
              for (it = 1; it <= nd_tmp; it += 1) {
                _r.get(sp.gas.k_lookup(it, ip, i_term, i_gas, i));
              }
              ios = _r.finish(); }
            if ((ios != 0)) {
              ierr = i_err_fatal;
              return;
            }
          } }
        } }
      } }
    } }
  };
  auto read_block_6_0_0_int = [&]() -> void {
    [[maybe_unused]] int k = uninit_value<int>();
    [[maybe_unused]] int i_band = uninit_value<int>();
    { FRead _r(iu_spc, "(/, 23x, i5, 26x, 1pe16.9)");
      _r.get(sp.planck.n_deg_fit);
      _r.get(sp.planck.t_ref_planck);
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_6_0_0_int: read error line 1768"); }
    nd_thermal_coeff = (sp.planck.n_deg_fit + 1);
    sp.planck.thermal_coeff.allocate(0, (nd_thermal_coeff - 1), 1, nd_band);
    { FRead _r(iu_spc, "(/)");
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_6_0_0_int: read error line 1773"); }
    { const int _e262 = sp.basic.n_band;
    for (i = 1; i <= _e262; ++i) {
      { FRead _r(iu_spc, "(i5, 7x, (t13, 3(1pe16.9, 4x)))");
        _r.get(i_band);
        for (k = 0; k <= sp.planck.n_deg_fit; k += 1) {
          _r.get(sp.planck.thermal_coeff(k, i));
        }
        ios = _r.finish(); }
      if ((ios != 0)) {
        cmessage = (std::string((std::string("*** Error in subroutine read_block_6_0_0. ") + std::string("The data for the thermal source function could not be read: "))) + std::string(ftrim(iomessage)));
        ierr = i_err_fatal;
        return;
      }
    } }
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
      sp.planck.l_planck_tbl = true;
    } else {
      sp.planck.l_planck_tbl = false;
    }
    { FRead _r(iu_spc, "(24x, i5, 26x, 1pe16.9)");
      _r.get(sp.planck.n_deg_fit);
      _r.get(sp.planck.t_ref_planck);
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_6_0_1_int: read error line 1813"); }
    if (sp.planck.l_planck_tbl) {
      sp.planck.n_deg_fit = (sp.planck.n_deg_fit - 1);
    }
    nd_thermal_coeff = (sp.planck.n_deg_fit + 1);
    sp.planck.thermal_coeff.allocate(0, (nd_thermal_coeff - 1), 1, nd_band);
    if (sp.planck.l_planck_tbl) {
      sp.planck.theta_planck_tbl.allocate(0, (nd_thermal_coeff - 1));
      l_planck_table_exists = false;
      fio_rewind(iu_spc1);
      { for (;;) {
        { FRead _r(iu_spc1, "(a80)");
          _r.get(char_dum);
          const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_6_0_1_int: read error line 1831"); }
        if ((fseq(fsub(char_dum, 1, 6), "*BLOCK"))) {
          if ((fseq(fsub(char_dum, 9, 20), "Planck table"))) {
            l_planck_table_exists = true;
            break;
          }
        }
      } }
      if ((!l_planck_table_exists)) {
        cmessage = "No table of Planck function in extended spectral file.";
        ierr = i_err_fatal;
        return;
      }
      { FRead _r(iu_spc1, "(/,5(1PE16.8E3))");
        for (it = 0; it <= sp.planck.n_deg_fit; it += 1) {
          _r.get(sp.planck.theta_planck_tbl(it));
        }
        ios = _r.finish(); }
      if ((ios != 0)) {
        cmessage = (std::string((std::string("*** Error in subroutine read_block_6_0_1.\n") + std::string("Planck table temperatures could not be read: "))) + std::string(ftrim(iomessage)));
        ierr = i_err_fatal;
        return;
      }
      { const int _e263 = sp.basic.n_band;
      for (i = 1; i <= _e263; ++i) {
        { FRead _r(iu_spc1, "(/)");
          const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_6_0_1_int: read error line 1860"); }
        { FRead _r(iu_spc1, "(5(1PE16.8E3))");
          for (it = 0; it <= sp.planck.n_deg_fit; it += 1) {
            _r.get(sp.planck.thermal_coeff(it, i));
          }
          ios = _r.finish(); }
        if ((ios != 0)) {
          cmessage = (std::string((std::string("*** Error in subroutine read_block_6_0_1.\n") + std::string("Planck table could not be read: "))) + std::string(ftrim(iomessage)));
          ierr = i_err_fatal;
          return;
        }
      } }
    } else {
      { FRead _r(iu_spc, "(/)");
        const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_6_0_1_int: read error line 1872"); }
      { const int _e264 = sp.basic.n_band;
      for (i = 1; i <= _e264; ++i) {
        { FRead _r(iu_spc, "(i5, 7x, (t13, 3(1pe16.9, 4x)))");
          _r.get(i_band);
          for (k = 0; k <= sp.planck.n_deg_fit; k += 1) {
            _r.get(sp.planck.thermal_coeff(k, i));
          }
          ios = _r.finish(); }
        if ((ios != 0)) {
          cmessage = (std::string((std::string("*** Error in subroutine read_block_6_0_1. ") + std::string("The data for the thermal source function could not be read: "))) + std::string(ftrim(iomessage)));
          ierr = i_err_fatal;
          return;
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
    { const int _e265 = sp.basic.n_band;
    for (i = 1; i <= _e265; ++i) {
      { FRead _r(iu_spc, "(i5, 7x, i5)");
        _r.get(idum);
        _r.get(sp.cont.n_band_continuum(i));
        ios = _r.finish(); }
      if ((ios != 0)) {
        cmessage = (std::string((std::string("*** Error in subroutine read_block_8_0_0:\n") + std::string("the list of continua is not correct: "))) + std::string(ftrim(iomessage)));
        ierr = i_err_fatal;
        return;
      }
      if ((sp.cont.n_band_continuum(i) > nd_continuum)) {
        index_continuum.allocate(1, nd_band, 1, sp.cont.n_band_continuum(i));
        {
          const auto _l274 = fview(index_continuum.sec<2>(RG(index_continuum.lbound(1), index_continuum.ubound(1), 1), RG(1, nd_continuum, 1)));
          const auto _v273 = fview(sp.cont.index_continuum);
          for (int _i267 = 1; _i267 <= _l274.ext[1]; ++_i267)
            for (int _i266 = 1; _i266 <= _l274.ext[0]; ++_i266)
              _l274.at(_i266, _i267) = _v273.at(_i266, _i267);
        }
        sp.cont.index_continuum.deallocate();
        sp.cont.index_continuum.allocate(1, nd_band, 1, sp.cont.n_band_continuum(i));
        {
          const auto _l283 = fview(sp.cont.index_continuum.sec<2>(RG(sp.cont.index_continuum.lbound(1), sp.cont.index_continuum.ubound(1), 1), RG(1, nd_continuum, 1)));
          const auto _v282 = fview(index_continuum.sec<2>(RG(index_continuum.lbound(1), index_continuum.ubound(1), 1), RG(1, nd_continuum, 1)));
          for (int _i276 = 1; _i276 <= _l283.ext[1]; ++_i276)
            for (int _i275 = 1; _i275 <= _l283.ext[0]; ++_i275)
              _l283.at(_i275, _i276) = _v282.at(_i275, _i276);
        }
        index_continuum.deallocate();
        nd_continuum = sp.cont.n_band_continuum(i);
      }
      if ((sp.cont.n_band_continuum(i) > 0)) {
        { FRead _r(iu_spc, "(5x, 4(2x, i3))");
          for (j = 1; j <= sp.cont.n_band_continuum(i); j += 1) {
            _r.get(sp.cont.index_continuum(i, j));
          }
          const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_8_0_0_int: read error line 1931"); }
      }
      if ((ios != 0)) {
        cmessage = (std::string("*** Error in subroutine read_block_8_0_0. ") + std::string("The list of continua is not correct."));
        ierr = i_err_fatal;
        return;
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
    { const int _e284 = sp.basic.n_band;
    for (i = 1; i <= _e284; ++i) {
      { const int _e285 = sp.cont.n_band_continuum(i);
      for (j = 1; j <= _e285; ++j) {
        { FRead _r(iu_spc, "(i5, 2(7x, i5))");
          _r.get(idum_band);
          _r.get(idum_continuum);
          _r.get(idum_fnc);
          ios = _r.finish(); }
        if ((ios != 0)) {
          cmessage = (std::string((std::string("*** Error in subroutine read_block_9_0_0:\n") + std::string("continua in band could not be read: "))) + std::string(ftrim(iomessage)));
          ierr = i_err_fatal;
          return;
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
          cmessage = (std::string((std::string("*** Error in subroutine read_block_9_0_0: ") + std::string("continuum data could not be read: "))) + std::string(ftrim(iomessage)));
          ierr = i_err_fatal;
          return;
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
    sp.cont.k_h2oc.allocate(1, nd_pre, 1, nd_tmp, 1, nd_k_term, 1, nd_band);
    sp.cont.k_cont_ses.allocate(1, nd_k_term, 1, nd_tmp, 1, nd_band, 1, nd_continuum);
    sp.cont.i_scale_fnc_cont.allocate(1, nd_band, 1, nd_continuum);
    {
      const auto _l293 = fview(sp.cont.i_scale_fnc_cont);
      for (int _i287 = 1; _i287 <= _l293.ext[1]; ++_i287)
        for (int _i286 = 1; _i286 <= _l293.ext[0]; ++_i286)
          _l293.at(_i286, _i287) = ip_scale_ses2;
    }
    { FRead _r(iu_spc, "(/)");
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_9_1_0_int: read error line 2035"); }
    { const int _e294 = sp.basic.n_band;
    for (i = 1; i <= _e294; ++i) {
      { const int _e295 = sp.cont.n_band_continuum(i);
      for (j = 1; j <= _e295; ++j) {
        { FRead _r(iu_spc, "*");
          _r.get(idum_band);
          _r.get(idum_continuum);
          _r.get(n_term);
          _r.get(num_t);
          ios = _r.finish(); }
        if ((ios != 0)) {
          cmessage = (std::string((std::string("*** Error in subroutine read_block_9_1_0:\n") + std::string("continua in band could not be read: "))) + std::string(ftrim(iomessage)));
          ierr = i_err_fatal;
          return;
        }
        if ((idum_continuum == 1)) {
          { FRead _r(iu_spc1, "(/)");
            const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_9_1_0_int: read error line 2049"); }
          { const int _e296 = n_term;
          for (i_term = 1; i_term <= _e296; ++i_term) {
            { const int _e297 = 21;
            for (ip = 1; ip <= _e297; ++ip) {
              { FRead _r(iu_spc1, "(5(1PE12.6,1x))");
                for (it = 1; it <= nd_tmp; it += 1) {
                  _r.get(sp.cont.k_h2oc(ip, it, i_term, i));
                }
                ios = _r.finish(); }
              if ((ios != 0)) {
                ierr = i_err_fatal;
                return;
              }
            } }
          } }
        } else {
          { const int _e298 = n_term;
          for (i_term = 1; i_term <= _e298; ++i_term) {
            { FRead _r(iu_spc, "(6X, 5(1x, 1PE16.9))");
              for (it = 1; it <= num_t; it += 1) {
                _r.get(sp.cont.k_cont_ses(i_term, it, idum_band, j));
              }
              ios = _r.finish(); }
          } }
        }
      } }
    } }
  };
  auto read_block_10_0_0_int = [&]() -> void {
    [[maybe_unused]] int i_drop = uninit_value<int>();
    [[maybe_unused]] int i_parametrization_drop = uninit_value<int>();
    [[maybe_unused]] int n_parameter = uninit_value<int>();
    [[maybe_unused]] int k = uninit_value<int>();
    [[maybe_unused]] int i_dummy = uninit_value<int>();
    if ((!sp.drop.l_drop_type.allocated())) {
      sp.drop.l_drop_type.allocate(1, nd_drop_type);
      {
        const auto _l306 = fview(sp.drop.l_drop_type.sec<1>(RG(1, nd_drop_type, 1)));
        for (int _i299 = 1; _i299 <= _l306.ext[0]; ++_i299)
          _l306.at(_i299) = false;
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
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_10_0_0_int: read error line 2109"); }
    if ((i_drop > nd_drop_type)) {
      cmessage = (std::string((std::string("*** Error in subroutine read_block_10_0_0. ") + std::string("Indexing number of droplet exceeds maximum permitted value: "))) + std::string("Increase npd_drop_type and recompile."));
      ierr = i_err_fatal;
      return;
    }
    if (((((i_parametrization_drop == ip_slingo_schrecker)) || ((i_parametrization_drop == ip_ackerman_stephens))) || ((i_parametrization_drop == ip_drop_pade_2)))) {
      sp.drop.parm_min_dim(i_drop) = 0.0;
      sp.drop.parm_max_dim(i_drop) = 0.0;
      sp.drop.n_phf(i_drop) = 1;
      n_parameter = i_dummy;
      { const int _e307 = sp.basic.n_band;
      for (i = 1; i <= _e307; ++i) {
        { FRead _r(iu_spc, "(/, (4(4x, 1pe12.5)))");
          for (k = 1; k <= n_parameter; k += 1) {
            _r.get(sp.drop.parm_list(k, i, i_drop));
          }
          ios = _r.finish(); }
        if ((ios != 0)) {
          cmessage = (std::string((std::string("*** Error in subroutine read_block_10_0_0:\n") + std::string("data for droplets are not in the correct format: "))) + std::string(ftrim(iomessage)));
          ierr = i_err_fatal;
          return;
        }
      } }
    } else {
      cmessage = (std::string("*** Error in subroutine read_block_10_0_0:\n") + std::string("an unknown parametrization scheme has been specified."));
      ierr = i_err_fatal;
      return;
    }
    sp.drop.l_drop_type(i_drop) = true;
    sp.drop.i_drop_parm(i_drop) = i_parametrization_drop;
  };
  auto read_block_10_0_1_int = [&]() -> void {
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
        const auto _l315 = fview(sp.drop.l_drop_type.sec<1>(RG(1, nd_drop_type, 1)));
        for (int _i308 = 1; _i308 <= _l315.ext[0]; ++_i308)
          _l315.at(_i308) = false;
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
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_10_0_1_int: read error line 2201"); }
    if ((i_drop > nd_drop_type)) {
      cmessage = (std::string((std::string((std::string("*** Error in subroutine read_block_10_0_1.\n") + std::string("The indexing number of a droplet exceeds the "))) + std::string("maximum permitted value: "))) + std::string("increase npd_drop_type and recompile."));
      ierr = i_err_fatal;
      return;
    }
    if (((((i_parametrization_drop == ip_slingo_schrecker)) || ((i_parametrization_drop == ip_ackerman_stephens))) || ((i_parametrization_drop == ip_drop_pade_2)))) {
      sp.drop.n_phf(i_drop) = 1;
      { FRead _r(iu_spc, "(39x, 1pe12.5, 4x, 1pe12.5)");
        _r.get(sp.drop.parm_min_dim(i_drop));
        _r.get(sp.drop.parm_max_dim(i_drop));
        const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_10_0_1_int: read error line 2221"); }
      n_parameter = i_dummy;
      { const int _e316 = sp.basic.n_band;
      for (i = 1; i <= _e316; ++i) {
        { FRead _r(iu_spc, "(/, (4(4x, 1pe12.5)))");
          for (k = 1; k <= n_parameter; k += 1) {
            _r.get(sp.drop.parm_list(k, i, i_drop));
          }
          ios = _r.finish(); }
        if ((ios != 0)) {
          cmessage = (std::string((std::string("*** Error in subroutine read_block_10_0_1.\n") + std::string("Data for droplets are not in the correct format: "))) + std::string(ftrim(iomessage)));
          ierr = i_err_fatal;
          return;
        }
      } }
    } else {
      cmessage = (std::string("*** Error in subroutine read_block_10_0_1.\n") + std::string("An unknown parametrization scheme has been specified."));
      ierr = i_err_fatal;
      return;
    }
    sp.drop.l_drop_type(i_drop) = true;
    sp.drop.i_drop_parm(i_drop) = i_parametrization_drop;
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
        const auto _l324 = fview(sp.drop.l_drop_type.sec<1>(RG(1, nd_drop_type, 1)));
        for (int _i317 = 1; _i317 <= _l324.ext[0]; ++_i317)
          _l324.at(_i317) = false;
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
      cmessage = (std::string((std::string("*** Error in subroutine read_block_10_0_2.\n") + std::string("The indexing number of a droplet exceeds the maximum "))) + std::string("permitted value: increase npd_drop_type and recompile."));
      ierr = i_err_fatal;
      return;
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
      { const int _e325 = sp.basic.n_band;
      for (i = 1; i <= _e325; ++i) {
        { FRead _r(iu_spc, "(/, (4(4x, 1pe12.5)))");
          for (k = 1; k <= n_parameter; k += 1) {
            _r.get(sp.drop.parm_list(k, i, i_drop));
          }
          ios = _r.finish(); }
        if ((ios != 0)) {
          cmessage = (std::string((std::string("*** Error in subroutine read_block_10_0_2.\n") + std::string("Data for droplets are not in the correct format: "))) + std::string(ftrim(iomessage)));
          ierr = i_err_fatal;
          return;
        }
      } }
    } else {
      cmessage = (std::string("*** Error in subroutine read_block_10_0_2.\n") + std::string("An unknown parametrization scheme has been specified."));
      ierr = i_err_fatal;
      return;
    }
    sp.drop.l_drop_type(i_drop) = true;
    sp.drop.i_drop_parm(i_drop) = i_parametrization_drop;
  };
  auto read_block_11_0_1_int = [&]() -> void {
    [[maybe_unused]] int i_species = uninit_value<int>();
    [[maybe_unused]] int idum = uninit_value<int>();
    if ((!sp.aerosol.l_aero_spec.allocated())) {
      sp.aerosol.l_aero_spec.allocate(1, nd_aerosol_species);
      {
        const auto _l333 = fview(sp.aerosol.l_aero_spec.sec<1>(RG(1, nd_aerosol_species, 1)));
        for (int _i326 = 1; _i326 <= _l333.ext[0]; ++_i326)
          _l333.at(_i326) = false;
      }
      sp.aerosol.i_aerosol_parm.allocate(1, nd_aerosol_species);
      sp.aerosol.nhumidity.allocate(1, nd_aerosol_species);
      sp.aerosol.humidities.allocate(1, nd_humidity, 1, nd_aerosol_species);
      sp.aerosol.n_aerosol_phf_term.allocate(1, nd_aerosol_species);
      sp.aerosol.abs_.allocate(1, nd_humidity, 1, nd_aerosol_species, 1, nd_band);
      sp.aerosol.scat.allocate(1, nd_humidity, 1, nd_aerosol_species, 1, nd_band);
      sp.aerosol.phf_fnc.allocate(1, nd_humidity, 1, nd_phase_term, 1, nd_aerosol_species, 1, nd_band);
    }
    { FRead _r(iu_spc, "(/, 19x, i5, //)");
      _r.get(i_species);
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_11_0_1_int: read error line 2371"); }
    if ((i_species > nd_aerosol_species)) {
      ierr = i_err_fatal;
      return;
    }
    { const int _e334 = sp.basic.n_band;
    for (i = 1; i <= _e334; ++i) {
      { FRead _r(iu_spc, "*");
        _r.get(idum);
        _r.get(sp.aerosol.abs_(1, i_species, i));
        _r.get(sp.aerosol.scat(1, i_species, i));
        _r.get(sp.aerosol.phf_fnc(1, 1, i_species, i));
        ios = _r.finish(); }
      if ((ios != 0)) {
        cmessage = (std::string((std::string("*** Error in subroutine read_block_11_0_1.\n") + std::string("Dry aerosol scattering data are not in the correct format: "))) + std::string(ftrim(iomessage)));
        ierr = i_err_fatal;
        return;
      }
    } }
    sp.aerosol.nhumidity(i_species) = 0;
    sp.aerosol.i_aerosol_parm(i_species) = ip_aerosol_param_dry;
    sp.aerosol.n_aerosol_phf_term(i_species) = 1;
    sp.aerosol.l_aero_spec(i_species) = true;
  };
  auto read_block_11_0_2_int = [&]() -> void {
    [[maybe_unused]] int l = uninit_value<int>();
    [[maybe_unused]] int i_species = uninit_value<int>();
    [[maybe_unused]] int idum = uninit_value<int>();
    [[maybe_unused]] Fal<double, 4> phf_fnc;
    if ((!sp.aerosol.l_aero_spec.allocated())) {
      sp.aerosol.l_aero_spec.allocate(1, nd_aerosol_species);
      {
        const auto _l342 = fview(sp.aerosol.l_aero_spec.sec<1>(RG(1, nd_aerosol_species, 1)));
        for (int _i335 = 1; _i335 <= _l342.ext[0]; ++_i335)
          _l342.at(_i335) = false;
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
      ierr = i_err_fatal;
      return;
    }
    { FRead _r(iu_spc, "(36x, i5, //)");
      _r.get(sp.aerosol.n_aerosol_phf_term(i_species));
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_11_0_2_int: read error line 2438"); }
    if ((sp.aerosol.n_aerosol_phf_term(i_species) > nd_phase_term)) {
      if (sp.aerosol.phf_fnc.allocated()) {
        phf_fnc.allocate(1, nd_humidity, 1, nd_phase_term, 1, nd_aerosol_species, 1, nd_band);
        {
          const auto _l351 = fview(phf_fnc);
          const auto _v350 = fview(sp.aerosol.phf_fnc);
          for (int _i346 = 1; _i346 <= _l351.ext[3]; ++_i346)
            for (int _i345 = 1; _i345 <= _l351.ext[2]; ++_i345)
              for (int _i344 = 1; _i344 <= _l351.ext[1]; ++_i344)
                for (int _i343 = 1; _i343 <= _l351.ext[0]; ++_i343)
                  _l351.at(_i343, _i344, _i345, _i346) = _v350.at(_i343, _i344, _i345, _i346);
        }
        sp.aerosol.phf_fnc.deallocate();
        sp.aerosol.phf_fnc.allocate(1, nd_humidity, 1, sp.aerosol.n_aerosol_phf_term(i_species), 1, nd_aerosol_species, 1, nd_band);
        {
          const auto _l360 = fview(sp.aerosol.phf_fnc.sec<4>(RG(sp.aerosol.phf_fnc.lbound(1), sp.aerosol.phf_fnc.ubound(1), 1), RG(1, nd_phase_term, 1), RG(sp.aerosol.phf_fnc.lbound(3), sp.aerosol.phf_fnc.ubound(3), 1), RG(sp.aerosol.phf_fnc.lbound(4), sp.aerosol.phf_fnc.ubound(4), 1)));
          const auto _v359 = fview(phf_fnc);
          for (int _i355 = 1; _i355 <= _l360.ext[3]; ++_i355)
            for (int _i354 = 1; _i354 <= _l360.ext[2]; ++_i354)
              for (int _i353 = 1; _i353 <= _l360.ext[1]; ++_i353)
                for (int _i352 = 1; _i352 <= _l360.ext[0]; ++_i352)
                  _l360.at(_i352, _i353, _i354, _i355) = _v359.at(_i352, _i353, _i354, _i355);
        }
        phf_fnc.deallocate();
      }
      nd_phase_term = sp.aerosol.n_aerosol_phf_term(i_species);
    }
    if ((!sp.aerosol.abs_.allocated())) {
      sp.aerosol.abs_.allocate(1, nd_humidity, 1, nd_aerosol_species, 1, nd_band);
      sp.aerosol.scat.allocate(1, nd_humidity, 1, nd_aerosol_species, 1, nd_band);
      sp.aerosol.phf_fnc.allocate(1, nd_humidity, 1, nd_phase_term, 1, nd_aerosol_species, 1, nd_band);
    }
    { const int _e361 = sp.basic.n_band;
    for (i = 1; i <= _e361; ++i) {
      { FRead _r(iu_spc, "*");
        _r.get(idum);
        _r.get(sp.aerosol.abs_(1, i_species, i));
        _r.get(sp.aerosol.scat(1, i_species, i));
        for (l = 1; l <= sp.aerosol.n_aerosol_phf_term(i_species); l += 1) {
          _r.get(sp.aerosol.phf_fnc(1, l, i_species, i));
        }
        ios = _r.finish(); }
      if ((ios != 0)) {
        cmessage = (std::string((std::string("*** Error in subroutine read_block_11_0_2.\n") + std::string("Dry aerosol scattering data are not in the correct format: "))) + std::string(ftrim(iomessage)));
        ierr = i_err_fatal;
        return;
      }
    } }
    sp.aerosol.nhumidity(i_species) = 0;
    if ((sp.aerosol.n_aerosol_phf_term(i_species) == 1)) {
      sp.aerosol.i_aerosol_parm(i_species) = ip_aerosol_param_dry;
    } else if ((sp.aerosol.n_aerosol_phf_term(i_species) > 1)) {
      sp.aerosol.i_aerosol_parm(i_species) = ip_aerosol_param_phf_dry;
    }
    sp.aerosol.l_aero_spec(i_species) = true;
  };
  auto read_block_11_1_0_int = [&]() -> void {
    [[maybe_unused]] int k = uninit_value<int>();
    [[maybe_unused]] int i_component = uninit_value<int>();
    if ((!sp.aerosol.l_aero_spec.allocated())) {
      sp.aerosol.l_aero_spec.allocate(1, nd_aerosol_species);
      {
        const auto _l369 = fview(sp.aerosol.l_aero_spec.sec<1>(RG(1, nd_aerosol_species, 1)));
        for (int _i362 = 1; _i362 <= _l369.ext[0]; ++_i362)
          _l369.at(_i362) = false;
      }
      sp.aerosol.i_aerosol_parm.allocate(1, nd_aerosol_species);
      sp.aerosol.n_aerosol_phf_term.allocate(1, nd_aerosol_species);
      sp.aerosol.nhumidity.allocate(1, nd_aerosol_species);
      sp.aerosol.humidities.allocate(1, nd_humidity, 1, nd_aerosol_species);
    }
    { FRead _r(iu_spc, "(/, 19x, i5 )");
      _r.get(i_component);
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_11_1_0_int: read error line 2515"); }
    if ((i_component > nd_aerosol_species)) {
      ierr = i_err_fatal;
      return;
    }
    { FRead _r(iu_spc, "(28x, i3)");
      _r.get(sp.aerosol.nhumidity(i_component));
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_11_1_0_int: read error line 2523"); }
    if ((!sp.aerosol.abs_.allocated())) {
      sp.aerosol.abs_.allocate(1, nd_humidity, 1, nd_aerosol_species, 1, nd_band);
      sp.aerosol.scat.allocate(1, nd_humidity, 1, nd_aerosol_species, 1, nd_band);
      sp.aerosol.phf_fnc.allocate(1, nd_humidity, 1, nd_phase_term, 1, nd_aerosol_species, 1, nd_band);
    }
    { const int _e370 = sp.basic.n_band;
    for (i = 1; i <= _e370; ++i) {
      { FRead _r(iu_spc, "(//)");
        const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_11_1_0_int: read error line 2536"); }
      { const int _e371 = sp.aerosol.nhumidity(i_component);
      for (k = 1; k <= _e371; ++k) {
        { FRead _r(iu_spc, "*");
          _r.get(sp.aerosol.humidities(k, i_component));
          _r.get(sp.aerosol.abs_(k, i_component, i));
          _r.get(sp.aerosol.scat(k, i_component, i));
          _r.get(sp.aerosol.phf_fnc(k, 1, i_component, i));
          ios = _r.finish(); }
        if ((ios != 0)) {
          cmessage = (std::string((std::string("*** Error in subroutine read_block_11_1_0.\n") + std::string("Moist aerosol scattering data are not in the correct format: "))) + std::string(ftrim(iomessage)));
          ierr = i_err_fatal;
          return;
        }
      } }
    } }
    sp.aerosol.i_aerosol_parm(i_component) = ip_aerosol_param_moist;
    sp.aerosol.n_aerosol_phf_term(i_component) = 1;
    sp.aerosol.l_aero_spec(i_component) = true;
  };
  auto read_block_11_1_1_int = [&]() -> void {
    [[maybe_unused]] int k = uninit_value<int>();
    [[maybe_unused]] int i_species = uninit_value<int>();
    if ((!sp.aerosol.l_aero_spec.allocated())) {
      sp.aerosol.l_aero_spec.allocate(1, nd_aerosol_species);
      {
        const auto _l379 = fview(sp.aerosol.l_aero_spec.sec<1>(RG(1, nd_aerosol_species, 1)));
        for (int _i372 = 1; _i372 <= _l379.ext[0]; ++_i372)
          _l379.at(_i372) = false;
      }
      sp.aerosol.i_aerosol_parm.allocate(1, nd_aerosol_species);
      sp.aerosol.n_aerosol_phf_term.allocate(1, nd_aerosol_species);
      sp.aerosol.nhumidity.allocate(1, nd_aerosol_species);
      sp.aerosol.humidities.allocate(1, nd_humidity, 1, nd_aerosol_species);
    }
    { FRead _r(iu_spc, "(/, 19x, i5 )");
      _r.get(i_species);
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_11_1_1_int: read error line 2583"); }
    if ((i_species > nd_aerosol_species)) {
      ierr = i_err_fatal;
      return;
    }
    { FRead _r(iu_spc, "(28x, i3)");
      _r.get(sp.aerosol.nhumidity(i_species));
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_11_1_1_int: read error line 2591"); }
    if ((!sp.aerosol.abs_.allocated())) {
      sp.aerosol.abs_.allocate(1, nd_humidity, 1, nd_aerosol_species, 1, nd_band);
      sp.aerosol.scat.allocate(1, nd_humidity, 1, nd_aerosol_species, 1, nd_band);
      sp.aerosol.phf_fnc.allocate(1, nd_humidity, 1, nd_phase_term, 1, nd_aerosol_species, 1, nd_band);
    }
    { const int _e380 = sp.basic.n_band;
    for (i = 1; i <= _e380; ++i) {
      { FRead _r(iu_spc, "(//)");
        const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_11_1_1_int: read error line 2605"); }
      { const int _e381 = sp.aerosol.nhumidity(i_species);
      for (k = 1; k <= _e381; ++k) {
        { FRead _r(iu_spc, "*");
          _r.get(sp.aerosol.humidities(k, i_species));
          _r.get(sp.aerosol.abs_(k, i_species, i));
          _r.get(sp.aerosol.scat(k, i_species, i));
          _r.get(sp.aerosol.phf_fnc(k, 1, i_species, i));
          ios = _r.finish(); }
        if ((ios != 0)) {
          cmessage = (std::string((std::string("*** Error in subroutine read_block_11_1_1.\n") + std::string("Moist aerosol scattering data are not in the correct format: "))) + std::string(ftrim(iomessage)));
          ierr = i_err_fatal;
          return;
        }
      } }
    } }
    sp.aerosol.i_aerosol_parm(i_species) = ip_aerosol_param_moist;
    sp.aerosol.n_aerosol_phf_term(i_species) = 1;
    sp.aerosol.l_aero_spec(i_species) = true;
  };
  auto read_block_11_1_2_int = [&]() -> void {
    [[maybe_unused]] int k = uninit_value<int>();
    [[maybe_unused]] int l = uninit_value<int>();
    [[maybe_unused]] int i_species = uninit_value<int>();
    [[maybe_unused]] Fal<double, 4> phf_fnc;
    if ((!sp.aerosol.l_aero_spec.allocated())) {
      sp.aerosol.l_aero_spec.allocate(1, nd_aerosol_species);
      {
        const auto _l389 = fview(sp.aerosol.l_aero_spec.sec<1>(RG(1, nd_aerosol_species, 1)));
        for (int _i382 = 1; _i382 <= _l389.ext[0]; ++_i382)
          _l389.at(_i382) = false;
      }
      sp.aerosol.i_aerosol_parm.allocate(1, nd_aerosol_species);
      sp.aerosol.n_aerosol_phf_term.allocate(1, nd_aerosol_species);
      sp.aerosol.nhumidity.allocate(1, nd_aerosol_species);
      sp.aerosol.humidities.allocate(1, nd_humidity, 1, nd_aerosol_species);
    }
    { FRead _r(iu_spc, "(/, 19x, i5 )");
      _r.get(i_species);
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_11_1_2_int: read error line 2657"); }
    if ((i_species > nd_aerosol_species)) {
      ierr = i_err_fatal;
      return;
    }
    { FRead _r(iu_spc, "(28x, i3)");
      _r.get(sp.aerosol.nhumidity(i_species));
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_11_1_2_int: read error line 2665"); }
    { FRead _r(iu_spc, "(36x, i5)");
      _r.get(sp.aerosol.n_aerosol_phf_term(i_species));
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_11_1_2_int: read error line 2666"); }
    if ((sp.aerosol.n_aerosol_phf_term(i_species) > nd_phase_term)) {
      if (sp.aerosol.phf_fnc.allocated()) {
        phf_fnc.allocate(1, nd_humidity, 1, nd_phase_term, 1, nd_aerosol_species, 1, nd_band);
        {
          const auto _l398 = fview(phf_fnc);
          const auto _v397 = fview(sp.aerosol.phf_fnc);
          for (int _i393 = 1; _i393 <= _l398.ext[3]; ++_i393)
            for (int _i392 = 1; _i392 <= _l398.ext[2]; ++_i392)
              for (int _i391 = 1; _i391 <= _l398.ext[1]; ++_i391)
                for (int _i390 = 1; _i390 <= _l398.ext[0]; ++_i390)
                  _l398.at(_i390, _i391, _i392, _i393) = _v397.at(_i390, _i391, _i392, _i393);
        }
        sp.aerosol.phf_fnc.deallocate();
        sp.aerosol.phf_fnc.allocate(1, nd_humidity, 1, sp.aerosol.n_aerosol_phf_term(i_species), 1, nd_aerosol_species, 1, nd_band);
        {
          const auto _l407 = fview(sp.aerosol.phf_fnc.sec<4>(RG(sp.aerosol.phf_fnc.lbound(1), sp.aerosol.phf_fnc.ubound(1), 1), RG(1, nd_phase_term, 1), RG(sp.aerosol.phf_fnc.lbound(3), sp.aerosol.phf_fnc.ubound(3), 1), RG(sp.aerosol.phf_fnc.lbound(4), sp.aerosol.phf_fnc.ubound(4), 1)));
          const auto _v406 = fview(phf_fnc);
          for (int _i402 = 1; _i402 <= _l407.ext[3]; ++_i402)
            for (int _i401 = 1; _i401 <= _l407.ext[2]; ++_i401)
              for (int _i400 = 1; _i400 <= _l407.ext[1]; ++_i400)
                for (int _i399 = 1; _i399 <= _l407.ext[0]; ++_i399)
                  _l407.at(_i399, _i400, _i401, _i402) = _v406.at(_i399, _i400, _i401, _i402);
        }
        phf_fnc.deallocate();
      }
      nd_phase_term = sp.aerosol.n_aerosol_phf_term(i_species);
    }
    if ((!sp.aerosol.abs_.allocated())) {
      sp.aerosol.abs_.allocate(1, nd_humidity, 1, nd_aerosol_species, 1, nd_band);
      sp.aerosol.scat.allocate(1, nd_humidity, 1, nd_aerosol_species, 1, nd_band);
      sp.aerosol.phf_fnc.allocate(1, nd_humidity, 1, nd_phase_term, 1, nd_aerosol_species, 1, nd_band);
    }
    { const int _e408 = sp.basic.n_band;
    for (i = 1; i <= _e408; ++i) {
      { FRead _r(iu_spc, "(//)");
        const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_11_1_2_int: read error line 2694"); }
      { const int _e409 = sp.aerosol.nhumidity(i_species);
      for (k = 1; k <= _e409; ++k) {
        { FRead _r(iu_spc, "*");
          _r.get(sp.aerosol.humidities(k, i_species));
          _r.get(sp.aerosol.abs_(k, i_species, i));
          _r.get(sp.aerosol.scat(k, i_species, i));
          for (l = 1; l <= sp.aerosol.n_aerosol_phf_term(i_species); l += 1) {
            _r.get(sp.aerosol.phf_fnc(k, l, i_species, i));
          }
          ios = _r.finish(); }
        if ((ios != 0)) {
          cmessage = (std::string((std::string("*** Error in subroutine read_block_11_1_2.\n") + std::string("Moist aerosol scattering data are not in the correct format:"))) + std::string(ftrim(iomessage)));
          ierr = i_err_fatal;
          return;
        }
      } }
    } }
    if ((sp.aerosol.n_aerosol_phf_term(i_species) == 1)) {
      sp.aerosol.i_aerosol_parm(i_species) = ip_aerosol_param_moist;
    } else if ((sp.aerosol.n_aerosol_phf_term(i_species) > 1)) {
      sp.aerosol.i_aerosol_parm(i_species) = ip_aerosol_param_phf_moist;
    }
    sp.aerosol.l_aero_spec(i_species) = true;
  };
  auto read_block_12_0_0_int = [&]() -> void {
    [[maybe_unused]] int i_ice = uninit_value<int>();
    [[maybe_unused]] int i_parametrization_ice = uninit_value<int>();
    [[maybe_unused]] int n_parameter = uninit_value<int>();
    [[maybe_unused]] int k = uninit_value<int>();
    [[maybe_unused]] int i_dummy = uninit_value<int>();
    if ((!sp.ice.l_ice_type.allocated())) {
      sp.ice.l_ice_type.allocate(1, nd_ice_type);
      {
        const auto _l417 = fview(sp.ice.l_ice_type.sec<1>(RG(1, nd_ice_type, 1)));
        for (int _i410 = 1; _i410 <= _l417.ext[0]; ++_i410)
          _l417.at(_i410) = false;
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
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_12_0_0_int: read error line 2755"); }
    if ((i_ice > nd_ice_type)) {
      cmessage = (std::string((std::string("*** Error in subroutine read_block_12_0_0.\n") + std::string("Type of ice crystal exceeds maximum permitted value: "))) + std::string("Increase npd_ice_type and recompile."));
      ierr = i_err_fatal;
      return;
    }
    if (((((((((i_parametrization_ice == ip_slingo_schrecker_ice)) || ((i_parametrization_ice == ip_ice_adt))) || ((i_parametrization_ice == ip_ice_adt_10))) || ((i_parametrization_ice == ip_ice_fu_solar))) || ((i_parametrization_ice == ip_ice_fu_ir))) || ((i_parametrization_ice == ip_sun_shine_vn2_vis))) || ((i_parametrization_ice == ip_sun_shine_vn2_ir)))) {
      n_parameter = i_dummy;
      sp.ice.parm_min_dim(i_ice) = 0.0;
      sp.ice.parm_max_dim(i_ice) = 0.0;
      sp.ice.n_phf(i_ice) = 1;
      { const int _e418 = sp.basic.n_band;
      for (i = 1; i <= _e418; ++i) {
        { FRead _r(iu_spc, "()");
          const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_12_0_0_int: read error line 2785"); }
        { FRead _r(iu_spc, "*");
          for (k = 1; k <= n_parameter; k += 1) {
            _r.get(sp.ice.parm_list(k, i, i_ice));
          }
          ios = _r.finish(); }
        if ((ios != 0)) {
          cmessage = (std::string((std::string("*** Error in subroutine read_block_12_0_0:\n") + std::string("Data for ice crystals are not in the correct format: "))) + std::string(ftrim(iomessage)));
          ierr = i_err_fatal;
          return;
        }
      } }
    } else {
      cmessage = (std::string("*** Error in subroutine read_block_12_0_0:\n") + std::string("An unknown parametrization scheme has been specified."));
      ierr = i_err_fatal;
      return;
    }
    sp.ice.l_ice_type(i_ice) = true;
    sp.ice.i_ice_parm(i_ice) = i_parametrization_ice;
  };
  auto read_block_12_0_1_int = [&]() -> void {
    [[maybe_unused]] int i_ice = uninit_value<int>();
    [[maybe_unused]] int i_parametrization_ice = uninit_value<int>();
    [[maybe_unused]] int n_parameter = uninit_value<int>();
    [[maybe_unused]] int i_dummy = uninit_value<int>();
    if ((!sp.ice.l_ice_type.allocated())) {
      sp.ice.l_ice_type.allocate(1, nd_ice_type);
      {
        const auto _l426 = fview(sp.ice.l_ice_type.sec<1>(RG(1, nd_ice_type, 1)));
        for (int _i419 = 1; _i419 <= _l426.ext[0]; ++_i419)
          _l426.at(_i419) = false;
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
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_12_0_1_int: read error line 2842"); }
    if ((i_ice > nd_ice_type)) {
      cmessage = (std::string((std::string("*** Error in subroutine read_block_12_0_1.\n") + std::string("Type of ice crystal exceeds maximum permitted value: "))) + std::string("Increase npd_ice_type and recompile."));
      ierr = i_err_fatal;
      return;
    }
    if (((((((((i_parametrization_ice == ip_slingo_schrecker_ice)) || ((i_parametrization_ice == ip_ice_adt))) || ((i_parametrization_ice == ip_ice_adt_10))) || ((i_parametrization_ice == ip_ice_fu_solar))) || ((i_parametrization_ice == ip_ice_fu_ir))) || ((i_parametrization_ice == ip_sun_shine_vn2_vis))) || ((i_parametrization_ice == ip_sun_shine_vn2_ir)))) {
      n_parameter = i_dummy;
      sp.ice.n_phf(i_ice) = 1;
      { FRead _r(iu_spc, "(39x, 1pe12.5, 4x, 1pe12.5)");
        _r.get(sp.ice.parm_min_dim(i_ice));
        _r.get(sp.ice.parm_max_dim(i_ice));
        const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_12_0_1_int: read error line 2866"); }
      { const int _e427 = sp.basic.n_band;
      for (i = 1; i <= _e427; ++i) {
        { FRead _r(iu_spc, "()");
          const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_12_0_1_int: read error line 2871"); }
        { FRead _r(iu_spc, "*");
          { const auto _v428 = fview(sp.ice.parm_list.sec<1>(RG(1, n_parameter, 1), IX(i), IX(i_ice)));
            for (int _i429 = 1; _i429 <= _v428.ext[0]; ++_i429)
              _r.get(_v428.at(_i429));
          }
          ios = _r.finish(); }
        if ((ios != 0)) {
          cmessage = (std::string((std::string("*** Error in subroutine read_block_12_0_1:\n") + std::string("Data for ice crystals are not in the correct format: "))) + std::string(ftrim(iomessage)));
          ierr = i_err_fatal;
          return;
        }
      } }
    } else {
      cmessage = (std::string("*** Error in subroutine read_block_12_0_1:\n") + std::string("An unknown parametrization scheme has been specified."));
      ierr = i_err_fatal;
      return;
    }
    sp.ice.l_ice_type(i_ice) = true;
    sp.ice.i_ice_parm(i_ice) = i_parametrization_ice;
  };
  auto read_block_12_0_2_int = [&]() -> void {
    [[maybe_unused]] int i_ice = uninit_value<int>();
    [[maybe_unused]] int i_parametrization_ice = uninit_value<int>();
    [[maybe_unused]] int n_parameter = uninit_value<int>();
    [[maybe_unused]] int i_dummy = uninit_value<int>();
    if ((!sp.ice.l_ice_type.allocated())) {
      sp.ice.l_ice_type.allocate(1, nd_ice_type);
      {
        const auto _l437 = fview(sp.ice.l_ice_type.sec<1>(RG(1, nd_ice_type, 1)));
        for (int _i430 = 1; _i430 <= _l437.ext[0]; ++_i430)
          _l437.at(_i430) = false;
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
      cmessage = (std::string((std::string("*** Error in subroutine read_block_12_0_2.\n") + std::string("Type of ice crystal exceeds maximum permitted value: "))) + std::string("Increase npd_ice_type and recompile."));
      ierr = i_err_fatal;
      return;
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
      { const int _e438 = sp.basic.n_band;
      for (i = 1; i <= _e438; ++i) {
        { FRead _r(iu_spc, "()");
          const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_12_0_2_int: read error line 2961"); }
        { FRead _r(iu_spc, "*");
          { const auto _v439 = fview(sp.ice.parm_list.sec<1>(RG(1, n_parameter, 1), IX(i), IX(i_ice)));
            for (int _i440 = 1; _i440 <= _v439.ext[0]; ++_i440)
              _r.get(_v439.at(_i440));
          }
          ios = _r.finish(); }
        if ((ios != 0)) {
          cmessage = (std::string((std::string("*** Error in subroutine read_block_12_0_2:\n") + std::string("Data for ice crystals are not in the correct format: "))) + std::string(ftrim(iomessage)));
          ierr = i_err_fatal;
          return;
        }
      } }
    } else {
      cmessage = (std::string("*** Error in subroutine read_block_12_0_2:\n") + std::string("An unknown parametrization scheme has been specified."));
      ierr = i_err_fatal;
      return;
    }
    sp.ice.l_ice_type(i_ice) = true;
    sp.ice.i_ice_parm(i_ice) = i_parametrization_ice;
  };
  auto read_block_13_0_0_int = [&]() -> void {
    [[maybe_unused]] int idum = uninit_value<int>();
    [[maybe_unused]] lg l_dum = 1;  // uninitialised logicals are .true. in the reference build
    [[maybe_unused]] double r_dum = uninit_value<double>();
    sp.gas.l_doppler.allocate(1, nd_species);
    sp.gas.doppler_cor.allocate(1, nd_species);
    { FRead _r(iu_spc, "(/)");
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_13_0_0_int: read error line 3005"); }
    { const int _e441 = sp.gas.n_absorb;
    for (i = 1; i <= _e441; ++i) {
      { FRead _r(iu_spc, "(i5, 7x, l6, 9x, 1pe12.5)");
        _r.get(idum);
        _r.get(l_dum);
        _r.get(r_dum);
        ios = _r.finish(); }
      if ((ios != 0)) {
        cmessage = (std::string((std::string("*** Error: doppler broadening data are not in ") + std::string("the correct format: "))) + std::string(ftrim(iomessage)));
        ierr = i_err_fatal;
        return;
      }
      sp.gas.l_doppler(idum) = l_dum;
      sp.gas.doppler_cor(idum) = r_dum;
    } }
  };
  auto read_block_14_0_0_int = [&]() -> void {
    [[maybe_unused]] int idum = uninit_value<int>();
    [[maybe_unused]] int j = uninit_value<int>();
    [[maybe_unused]] Fal<int, 2> index_exclude;
    index_exclude.allocate(1, nd_band, 1, nd_band);
    { FRead _r(iu_spc, "(//)");
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_14_0_0_int: read error line 3041"); }
    { const int _e442 = sp.basic.n_band;
    for (i = 1; i <= _e442; ++i) {
      { FRead _r(iu_spc, "(i5, 7x, i5)");
        _r.get(idum);
        _r.get(sp.basic.n_band_exclude(i));
        ios = _r.finish(); }
      if ((ios != 0)) {
        cmessage = (std::string((std::string("*** Error in subroutine read_block_14_0_0.\n") + std::string("The list of excluded bands is not correct: "))) + std::string(ftrim(iomessage)));
        ierr = i_err_fatal;
        return;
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
        cmessage = (std::string("*** Error in subroutine read_block_14_0_0. ") + std::string("The index of excluded bands is not correct."));
        ierr = i_err_fatal;
        return;
      }
    } }
    sp.basic.index_exclude.allocate(1, nd_exclude, 1, nd_band);
    { const int _e443 = sp.basic.n_band;
    for (i = 1; i <= _e443; ++i) {
      { const int _e444 = sp.basic.n_band_exclude(i);
      for (j = 1; j <= _e444; ++j) {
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
        cmessage = (std::string("*** Error in subroutine read_block_15_0_0. ") + std::string("This version of block 15 requires 6 AOD wavelengths"));
        ierr = i_err_fatal;
        return;
      }
      nd_aod_wavel = sp.aerosol.n_aod_wavel;
      sp.aerosol.i_aod_type.allocate(1, nd_aerosol_species);
      sp.aerosol.aod_wavel.allocate(1, nd_aod_wavel);
      sp.aerosol.aod_abs.allocate(1, nd_humidity, 1, nd_aerosol_species, 1, nd_aod_wavel);
      sp.aerosol.aod_scat.allocate(1, nd_humidity, 1, nd_aerosol_species, 1, nd_aod_wavel);
      {
        const auto _l453 = fview(sp.aerosol.aod_wavel.sec<1>(RG(1, 6, 1)));
        const auto _v452 = fview([&]() { static double _d[] = {380.0, 440.0, 550.0, 670.0, 865.0, 1020.0}; return Fa<double, 1>(_d, 1, 6); }());
        for (int _i445 = 1; _i445 <= _l453.ext[0]; ++_i445)
          _l453.at(_i445) = (1.0e-9 * _v452.at(_i445));
      }
    }
    { FRead _r(iu_spc, "(19x,I5, 15x, I5)");
      _r.get(i);
      _r.get(j);
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_15_0_0: read error line 3113"); }
    sp.aerosol.i_aod_type(i) = j;
    { FRead _r(iu_spc, "*");
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_15_0_0: read error line 3116"); }
    { const int _e454 = sp.aerosol.n_aod_wavel;
    for (k = 1; k <= _e454; ++k) {
      { FRead _r(iu_spc, "(I5,2(4X, 1PE12.5))");
        _r.get(idum_band);
        _r.get(sp.aerosol.aod_abs(1, i, k));
        _r.get(sp.aerosol.aod_scat(1, i, k));
        ios = _r.finish(); }
      if ((ios != 0)) {
        cmessage = (std::string((std::string("*** Error in subroutine read_block_15_0_0.\n") + std::string("AOD data is not consistent with summary: "))) + std::string(ftrim(iomessage)));
        ierr = i_err_fatal;
        return;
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
      if ((sp.aerosol.n_aod_wavel != 6)) {
        cmessage = (std::string("*** Error in subroutine read_block_15_1_0.\n") + std::string("This version of block 15 requires 6 AOD wavelengths"));
        ierr = i_err_fatal;
        return;
      }
      nd_aod_wavel = sp.aerosol.n_aod_wavel;
      sp.aerosol.i_aod_type.allocate(1, nd_aerosol_species);
      sp.aerosol.aod_wavel.allocate(1, nd_aod_wavel);
      sp.aerosol.aod_abs.allocate(1, nd_humidity, 1, nd_aerosol_species, 1, nd_aod_wavel);
      sp.aerosol.aod_scat.allocate(1, nd_humidity, 1, nd_aerosol_species, 1, nd_aod_wavel);
      {
        const auto _l463 = fview(sp.aerosol.aod_wavel.sec<1>(RG(1, 6, 1)));
        const auto _v462 = fview([&]() { static double _d[] = {380.0, 440.0, 550.0, 670.0, 865.0, 1020.0}; return Fa<double, 1>(_d, 1, 6); }());
        for (int _i455 = 1; _i455 <= _l463.ext[0]; ++_i455)
          _l463.at(_i455) = (1.0e-9 * _v462.at(_i455));
      }
    }
    { FRead _r(iu_spc, "(19x,I5, 15x, I5)");
      _r.get(i);
      _r.get(j);
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_15_1_0: read error line 3165"); }
    sp.aerosol.i_aod_type(i) = j;
    { const int _e464 = sp.aerosol.n_aod_wavel;
    for (k = 1; k <= _e464; ++k) {
      { FRead _r(iu_spc, "(/)");
        const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_15_1_0: read error line 3169"); }
      { const int _e465 = sp.aerosol.nhumidity(i);
      for (j = 1; j <= _e465; ++j) {
        { FRead _r(iu_spc, "(2(4X, 1PE12.5))");
          _r.get(sp.aerosol.aod_abs(j, i, k));
          _r.get(sp.aerosol.aod_scat(j, i, k));
          ios = _r.finish(); }
        if ((ios != 0)) {
          cmessage = (std::string((std::string("*** Error in subroutine ses_block_15_1_0.\n") + std::string("AOD data is not consistent with summary: "))) + std::string(ftrim(iomessage)));
          ierr = i_err_fatal;
          return;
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
    sp.gas.mix_gas_band.allocate(1, nd_band);
    sp.gas.n_mix_gas.allocate(1, nd_band);
    sp.gas.index_mix_gas.allocate(1, 2, 1, nd_band_mix_gas);
    sp.gas.k_mix_gas.allocate(1, nd_pre, 1, nd_tmp, 1, nd_mix, 1, nd_k_term, 1, nd_band_mix_gas);
    { FRead _r(iu_spc, "(/)");
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_16_0_0_int: read error line 3209"); }
    i = 0;
    {
      const auto _l473 = fview(sp.gas.mix_gas_band.sec<1>(RG(1, nd_band, 1)));
      for (int _i466 = 1; _i466 <= _l473.ext[0]; ++_i466)
        _l473.at(_i466) = 0;
    }
    { const int _e474 = sp.basic.n_band;
    for (i_band = 1; i_band <= _e474; ++i_band) {
      { FRead _r(iu_spc, "(I5, 7X, I5)");
        _r.get(idum_band);
        _r.get(sp.gas.n_mix_gas(i_band));
        ios = _r.finish(); }
      if ((ios != 0)) {
        cmessage = (std::string((std::string("*** Error in subroutine read_block_16_0_0.\n") + std::string("ESFT data is not consistent with summary: "))) + std::string(ftrim(iomessage)));
        ierr = i_err_fatal;
        return;
      }
      if ((sp.gas.n_mix_gas(i_band) != 0)) {
        i = (i + 1);
        sp.gas.mix_gas_band(i_band) = i;
        { FRead _r(iu_spc, "*");
          for (j = 1; j <= sp.gas.n_mix_gas(i_band); j += 1) {
            _r.get(sp.gas.index_mix_gas(j, i));
          }
          const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_16_0_0_int: read error line 3229"); }
        { FRead _r(iu_spc1, "(/)");
          const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_16_0_0_int: read error line 3232"); }
        { const int _e475 = sp.gas.i_band_k_ses(i_band);
        for (i_term = 1; i_term <= _e475; ++i_term) {
          { const int _e476 = sp.gas.num_mix(i_band);
          for (i_mix = 1; i_mix <= _e476; ++i_mix) {
            { const int _e477 = sp.gas.num_ref_p(1, i_band);
            for (ip = 1; ip <= _e477; ++ip) {
              { FRead _r(iu_spc1, "*");
                for (it = 1; it <= nd_tmp; it += 1) {
                  _r.get(sp.gas.k_mix_gas(ip, it, i_mix, i_term, i));
                }
                ios = _r.finish(); }
            } }
          } }
        } }
        if ((ios != 0)) {
          ierr = i_err_fatal;
          return;
        }
      }
    } }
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
      { const auto _c478 = fsub(line, 1, (desc_end - 1));
      if (fseq(_c478, "Number of spectral sub-bands") || fseq(_c478, "nd_sub_band")) {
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
          { const int _e479 = sp.var.n_sub_band;
          for (i = 1; i <= _e479; ++i) {
            { FRead _r(iu_spc, "(3i7, 2x, 1pe16.9, 2(4x, 1pe16.9))");
              _r.get(idum);
              { const auto _v480 = fview(sp.var.index_sub_band.sec<1>(RG(sp.var.index_sub_band.lbound(1), sp.var.index_sub_band.ubound(1), 1), IX(i)));
                for (int _i481 = 1; _i481 <= _v480.ext[0]; ++_i481)
                  _r.get(_v480.at(_i481));
              }
              { const auto _v482 = fview(sp.var.wavelength_sub_band.sec<1>(RG(1, 2, 1), IX(i)));
                for (int _i483 = 1; _i483 <= _v482.ext[0]; ++_i483)
                  _r.get(_v482.at(_i483));
              }
              _r.get(rayleigh_coeff(i));
              ios = _r.finish(); }
            sp.var.wavelength_sub_band(0, i) = (1.0 / (((0.5 / sp.var.wavelength_sub_band(1, i)) + (0.5 / sp.var.wavelength_sub_band(2, i)))));
          } }
        } else if ((sp.var.n_sub_band == sp.basic.n_band)) {
          if ((sp.basic.wavelength_short(1) > sp.basic.wavelength_short(sp.basic.n_band))) {
            { const int _e484 = sp.var.n_sub_band;
            for (i = 1; i <= _e484; ++i) {
              i_band = ((sp.basic.n_band + 1) - i);
              sp.var.index_sub_band(1, i) = i_band;
              sp.var.index_sub_band(2, i) = 0;
              sp.var.wavelength_sub_band(1, i) = sp.basic.wavelength_short(i_band);
              sp.var.wavelength_sub_band(2, i) = sp.basic.wavelength_long(i_band);
              sp.var.wavelength_sub_band(0, i) = (1.0 / (((0.5 / sp.var.wavelength_sub_band(1, i)) + (0.5 / sp.var.wavelength_sub_band(2, i)))));
              rayleigh_coeff(i) = sp.rayleigh.rayleigh_coeff(i_band);
            } }
          } else {
            { const int _e485 = sp.var.n_sub_band;
            for (i = 1; i <= _e485; ++i) {
              sp.var.index_sub_band(1, i) = i;
              sp.var.index_sub_band(2, i) = 0;
              sp.var.wavelength_sub_band(1, i) = sp.basic.wavelength_short(i);
              sp.var.wavelength_sub_band(2, i) = sp.basic.wavelength_long(i);
              sp.var.wavelength_sub_band(0, i) = (1.0 / (((0.5 / sp.var.wavelength_sub_band(1, i)) + (0.5 / sp.var.wavelength_sub_band(2, i)))));
              rayleigh_coeff(i) = sp.rayleigh.rayleigh_coeff(i);
            } }
          }
        } else {
          cmessage = "Not enough sub-bands in block 17 (should be >= n_band).";
          ierr = i_err_fatal;
          return;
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
          { for (;;) {
            { FRead _r(iu_spc2, "(a80)");
              _r.get(line);
              ios = _r.finish(); }
            if ((ios != 0)) {
              cmessage = (std::string("Error reading spectral variability file: ") + std::string(ftrim(iomessage)));
              ierr = i_err_fatal;
              return;
            }
            desc_end = fscan(line, "=", true);
            if (((fseq(fsub(line, 1, (desc_end - 1)), "Number of times in look-up table")) || (fseq(fsub(line, 1, (desc_end - 1)), "nd_times")))) {
              { FRead _r(fsub_from(line, (desc_end + 1)), "*");
                _r.get(sp.var.n_times);
                ios = _r.finish(); }
              nd_times = sp.var.n_times;
            }
            if ((fseq(fsub(line, 1, (desc_end - 1)), "Number of times for periodic repetition"))) {
              { FRead _r(fsub_from(line, (desc_end + 1)), "*");
                _r.get(sp.var.n_repeat_times);
                ios = _r.finish(); }
            }
            if ((fseq(fsub(line, 1, (desc_end - 1)), "Number of Rayleigh coefficients given"))) {
              { FRead _r(fsub_from(line, (desc_end + 1)), "*");
                _r.get(sp.var.n_rayleigh_coeff);
                ios = _r.finish(); }
            }
            if ((fseq(fsub(line, 1, 6), "*BEGIN"))) break;
          } }
          sp.var.time.allocate(1, 4, 1, nd_times);
          sp.var.total_solar_flux.allocate(1, nd_times);
          sp.var.solar_flux_sub_band.allocate(1, nd_sub_band, 1, nd_times);
          sp.var.rayleigh_coeff.allocate(1, nd_sub_band, 0, nd_times);
          { const int _e486 = sp.var.n_times;
          for (i = 1; i <= _e486; ++i) {
            { FRead _r(iu_spc2, "(4(i6),4x,1pe16.9)");
              { const auto _v487 = fview(sp.var.time.sec<1>(RG(sp.var.time.lbound(1), sp.var.time.ubound(1), 1), IX(i)));
                for (int _i488 = 1; _i488 <= _v487.ext[0]; ++_i488)
                  _r.get(_v487.at(_i488));
              }
              _r.get(sp.var.total_solar_flux(i));
              const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_17_0_0: read error line 3394"); }
            { FRead _r(iu_spc2, "(5(1pe16.9))");
              { const auto _v489 = fview(sp.var.solar_flux_sub_band.sec<1>(RG(sp.var.solar_flux_sub_band.lbound(1), sp.var.solar_flux_sub_band.ubound(1), 1), IX(i)));
                for (int _i490 = 1; _i490 <= _v489.ext[0]; ++_i490)
                  _r.get(_v489.at(_i490));
              }
              const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_17_0_0: read error line 3396"); }
            if ((sp.var.n_rayleigh_coeff > 0)) {
              { FRead _r(iu_spc2, "(5(1pe16.9))");
                { const auto _v491 = fview(sp.var.rayleigh_coeff.sec<1>(RG(1, sp.var.n_rayleigh_coeff, 1), IX(i)));
                  for (int _i492 = 1; _i492 <= _v491.ext[0]; ++_i492)
                    _r.get(_v491.at(_i492));
                }
                const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_17_0_0: read error line 3397"); }
            }
          } }
          fio_close(iu_spc2);
        } else {
          sp.var.rayleigh_coeff.allocate(1, nd_sub_band, 0, nd_times);
        }
        {
          const auto _l501 = fview(sp.var.rayleigh_coeff.sec<1>(RG(sp.var.rayleigh_coeff.lbound(1), sp.var.rayleigh_coeff.ubound(1), 1), IX(0)));
          const auto _v500 = fview(rayleigh_coeff);
          for (int _i493 = 1; _i493 <= _l501.ext[0]; ++_i493)
            _l501.at(_i493) = _v500.at(_i493);
        }
        { const int _e502 = sp.var.n_times;
        for (i = 1; i <= _e502; ++i) {
          {
            const auto _l511 = fview(sp.var.rayleigh_coeff.sec<1>(RG((sp.var.n_rayleigh_coeff + 1), sp.var.rayleigh_coeff.ubound(1), 1), IX(i)));
            const auto _v510 = fview(rayleigh_coeff.sec<1>(RG((sp.var.n_rayleigh_coeff + 1), rayleigh_coeff.ubound(1), 1)));
            for (int _i503 = 1; _i503 <= _l511.ext[0]; ++_i503)
              _l511.at(_i503) = _v510.at(_i503);
          }
        } }
        rayleigh_coeff.deallocate();
      }
      }
      if ((ios != 0)) {
        cmessage = (std::string("Error in subroutine read_block_17_0_0: ") + std::string(ftrim(iomessage)));
        ierr = i_err_fatal;
        return;
      }
    } }
  };
  auto read_block_18_0_0 = [&]() -> void {
    [[maybe_unused]] int i_band = uninit_value<int>();
    [[maybe_unused]] int i_cont = uninit_value<int>();
    { FRead _r(iu_spc, "(/////)");
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_18_0_0: read error line 3436"); }
    sp.contgen.n_band_cont.allocate(1, nd_band);
    sp.contgen.index_cont.allocate(1, nd_cont, 1, nd_band);
    sp.contgen.l_cont_major.allocate(1, nd_band);
    { const int _e512 = sp.basic.n_band;
    for (i_band = 1; i_band <= _e512; ++i_band) {
      sp.contgen.l_cont_major(i_band) = false;
      { FRead _r(iu_spc, "(12x, i5, 7x, l5)");
        _r.get(sp.contgen.n_band_cont(i_band));
        _r.get(sp.contgen.l_cont_major(i_band));
        ios = _r.finish(); }
      if ((ios != 0)) {
        cmessage = (std::string((std::string("*** Error in subroutine read_block_18_0_0. ") + std::string("The list of continua is not correct: "))) + std::string(ftrim(iomessage)));
        ierr = i_err_fatal;
        return;
      }
      if ((sp.contgen.n_band_cont(i_band) > 0)) {
        { FRead _r(iu_spc, "(5x, 4(2x, i3))");
          for (i_cont = 1; i_cont <= sp.contgen.n_band_cont(i_band); i_cont += 1) {
            _r.get(sp.contgen.index_cont(i_cont, i_band));
          }
          ios = _r.finish(); }
      }
      if ((ios != 0)) {
        cmessage = (std::string((std::string("*** Error in subroutine read_block_18_0_0. ") + std::string("The index of continua is not correct: "))) + std::string(ftrim(iomessage)));
        ierr = i_err_fatal;
        return;
      }
    } }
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
    sp.contgen.i_band_k_cont.allocate(1, nd_band, 1, nd_cont);
    sp.contgen.k_cont.allocate(1, nd_k_term_cont, 1, nd_band, 1, nd_cont);
    sp.contgen.w_cont.allocate(1, nd_k_term_cont, 1, nd_band, 1, nd_cont);
    sp.contgen.i_scat_cont.allocate(1, nd_k_term_cont, 1, nd_band, 1, nd_cont);
    sp.contgen.i_cont_overlap_band.allocate(1, nd_band, 1, nd_cont);
    { FRead _r(iu_spc, "*");
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_19_0_0: read error line 3495"); }
    { FRead _r(iu_spc, "(42x, i5)");
      _r.get(sp.contgen.n_t_lookup_cont);
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_19_0_0: read error line 3497"); }
    nd_t_lookup_cont = sp.contgen.n_t_lookup_cont;
    { FRead _r(iu_spc, "(/)");
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_19_0_0: read error line 3500"); }
    { const int _e513 = sp.basic.n_band;
    for (i = 1; i <= _e513; ++i) {
      { const int _e514 = sp.contgen.n_band_cont(i);
      for (j = 1; j <= _e514; ++j) {
        { FRead _r(iu_spc, "(i5, 3(7x, i5))");
          _r.get(i_band);
          _r.get(i_index);
          _r.get(number_term);
          _r.get(i_cont_overlap);
          ios = _r.finish(); }
        if ((ios != 0)) {
          cmessage = (std::string((std::string((std::string("*** Error in subroutine read_block_19_0_0.\n") + std::string("k-distribution data are not consistent with the summary: "))) + std::string("\nError: "))) + std::string(ftrim(iomessage)));
          ierr = i_err_fatal;
          return;
        }
        index_cont(j, i) = i_index;
        if ((number_term > nd_k_term_cont)) {
          cmessage = (std::string((std::string("*** Error in subroutine read_block_19_0_0. ") + std::string("Too many esft terms have been given. "))) + std::string("Increase npd_k_term and recompile."));
          ierr = i_err_fatal;
          return;
        }
        sp.contgen.i_band_k_cont(i_band, i_index) = number_term;
        if (((i_cont_overlap != 0) && (((i_cont_overlap < 0) || (i_cont_overlap > sp.gas.n_absorb))))) {
          cmessage = (std::string("*** Error in subroutine read_block_19_0_0. ") + std::string("Invalid overlap method for continuum."));
          ierr = i_err_fatal;
          return;
        }
        sp.contgen.i_cont_overlap_band(i_band, i_index) = i_cont_overlap;
        if ((!l_exist_k)) {
          cmessage = (std::string("Extended spectral file cannot be opened, ") + std::string("Continuum k-term lookup table for BLOCK 19 cannot be read."));
          ierr = i_err_fatal;
          return;
        }
        { const int _e515 = number_term;
        for (i_term = 1; i_term <= _e515; ++i_term) {
          { FRead _r(iu_spc, "(2(3x, 1pe16.9),i3)");
            _r.get(sp.contgen.k_cont(i_term, i_band, i_index));
            _r.get(sp.contgen.w_cont(i_term, i_band, i_index));
            _r.get(sp.contgen.i_scat_cont(i_term, i_band, i_index));
            ios = _r.finish(); }
          if ((ios != 0)) {
            cmessage = (std::string((std::string((std::string("*** Error in subroutine read_block_19_0_0.\n") + std::string("Continuum k-distribution data are not consistent with "))) + std::string("the summary:\nError: "))) + std::string(ftrim(iomessage)));
            ierr = i_err_fatal;
            return;
          }
        } }
      } }
    } }
    sp.contgen.t_lookup_cont.allocate(1, nd_t_lookup_cont);
    sp.contgen.k_lookup_cont.allocate(1, nd_t_lookup_cont, 1, nd_k_term_cont, 1, nd_cont, 1, nd_band);
    l_k_cont_table_exists = false;
    fio_rewind(iu_spc1);
    { for (;;) {
      { FRead _r(iu_spc1, "(a80)");
        _r.get(char_dum);
        const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_19_0_0: read error line 3566"); }
      if ((fseq(fsub(char_dum, 1, 6), "*BLOCK"))) {
        if ((fseq(fsub(char_dum, 9, 25), "continuum k-table"))) {
          l_k_cont_table_exists = true;
          break;
        }
      }
    } }
    if ((!l_k_cont_table_exists)) {
      cmessage = "No continuum k-table in extended spectral file.";
      ierr = i_err_fatal;
      return;
    }
    { FRead _r(iu_spc1, "(/)");
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_19_0_0: read error line 3583"); }
    { FRead _r(iu_spc1, "(6(1PE13.6))");
      for (it = 1; it <= sp.contgen.n_t_lookup_cont; it += 1) {
        _r.get(sp.contgen.t_lookup_cont(it));
      }
      ios = _r.finish(); }
    if ((ios != 0)) {
      ierr = i_err_fatal;
      return;
    }
    { const int _e516 = sp.basic.n_band;
    for (i = 1; i <= _e516; ++i) {
      { const int _e517 = sp.contgen.n_band_cont(i);
      for (j = 1; j <= _e517; ++j) {
        i_index = index_cont(j, i);
        { FRead _r(iu_spc1, "(/)");
          const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_19_0_0: read error line 3599"); }
        { const int _e518 = sp.contgen.i_band_k_cont(i, i_index);
        for (i_term = 1; i_term <= _e518; ++i_term) {
          { FRead _r(iu_spc1, "(6(1PE13.6))");
            for (it = 1; it <= sp.contgen.n_t_lookup_cont; it += 1) {
              _r.get(sp.contgen.k_lookup_cont(it, i_term, i_index, i));
            }
            ios = _r.finish(); }
          if ((ios != 0)) {
            ierr = i_err_fatal;
            return;
          }
        } }
      } }
    } }
  };
  auto read_block_20_0_0 = [&]() -> void {
    [[maybe_unused]] int i_path = uninit_value<int>();
    [[maybe_unused]] int i_wl = uninit_value<int>();
    [[maybe_unused]] int i_sub = uninit_value<int>();
    [[maybe_unused]] double sub_band_wn = uninit_value<double>();
    { FRead _r(iu_spc, "*");
      const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_20_0_0: read error line 3626"); }
    { FRead _r(iu_spc, "(27x,i5)");
      _r.get(sp.dim.nd_t_lookup_photol);
      ios = _r.finish(); }
    { FRead _r(iu_spc, "(26x,i6)");
      _r.get(sp.dim.nd_wl_lookup_photol);
      ios = _r.finish(); }
    sp.photol.n_t_lookup_photol.allocate(1, sp.dim.nd_pathway);
    sp.photol.n_wl_lookup_photol.allocate(1, sp.dim.nd_pathway);
    sp.photol.qy_sub.allocate(1, nd_sub_band, 1, sp.dim.nd_pathway);
    sp.photol.t_lookup_photol.allocate(1, sp.dim.nd_t_lookup_photol, 1, sp.dim.nd_pathway);
    sp.photol.wl_lookup_photol.allocate(1, sp.dim.nd_wl_lookup_photol, 1, sp.dim.nd_pathway);
    sp.photol.quantum_yield.allocate(1, sp.dim.nd_t_lookup_photol, 1, sp.dim.nd_wl_lookup_photol, 1, sp.dim.nd_pathway);
    sp.photol.threshold_wavelength.allocate(1, sp.dim.nd_pathway);
    { const int _e519 = sp.photol.n_pathway;
    for (i = 1; i <= _e519; ++i) {
      { FRead _r(iu_spc, "*");
        const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_20_0_0: read error line 3645"); }
      { FRead _r(iu_spc, "(14x, i4, 23x, 1pe16.9)");
        _r.get(i_path);
        _r.get(sp.photol.threshold_wavelength(i));
        ios = _r.finish(); }
      if ((ios != 0)) {
        cmessage = (std::string("*** Error in subroutine read_block_20_0_0. ") + std::string(ftrim(iomessage)));
        ierr = i_err_fatal;
        return;
      }
      { FRead _r(iu_spc, "(13x,i5)");
        _r.get(sp.photol.n_t_lookup_photol(i));
        ios = _r.finish(); }
      fio_backspace(iu_spc);
      { FRead _r(iu_spc, "((19x, 3(3x,1pe16.9)))");
        { const auto _v520 = fview(sp.photol.t_lookup_photol.sec<1>(RG(1, sp.photol.n_t_lookup_photol(i), 1), IX(i)));
          for (int _i521 = 1; _i521 <= _v520.ext[0]; ++_i521)
            _r.get(_v520.at(_i521));
        }
        ios = _r.finish(); }
      { FRead _r(iu_spc, "(12x,i6)");
        _r.get(sp.photol.n_wl_lookup_photol(i));
        ios = _r.finish(); }
      { const int _e522 = sp.photol.n_wl_lookup_photol(i);
      for (i_wl = 1; i_wl <= _e522; ++i_wl) {
        { FRead _r(iu_spc, "(3x,1pe16.9)");
          _r.get(sp.photol.wl_lookup_photol(i_wl, i));
          ios = _r.finish(); }
        fio_backspace(iu_spc);
        { FRead _r(iu_spc, "((19x, 3(3x,1pe16.9)))");
          { const auto _v523 = fview(sp.photol.quantum_yield.sec<1>(RG(1, sp.photol.n_t_lookup_photol(i), 1), IX(i_wl), IX(i)));
            for (int _i524 = 1; _i524 <= _v523.ext[0]; ++_i524)
              _r.get(_v523.at(_i524));
          }
          ios = _r.finish(); }
      } }
      if (sp.basic.l_present(17)) {
        i_wl = 1;
        { const int _e525 = sp.var.n_sub_band;
        for (i_sub = 1; i_sub <= _e525; ++i_sub) {
          sub_band_wn = ((0.5 / sp.var.wavelength_sub_band(1, i_sub)) + (0.5 / sp.var.wavelength_sub_band(2, i_sub)));
          { for (;;) {
            if (((sp.photol.wl_lookup_photol(i_wl, i) * sub_band_wn) > 1.0)) {
              if (([&]() { const auto _v533 = fview(sp.photol.quantum_yield.sec<1>(RG(1, sp.photol.n_t_lookup_photol(i), 1), IX(i_wl), IX(i))); double _acc = -std::numeric_limits<double>::infinity(); for (int _i526 = 1; _i526 <= _v533.ext[0]; ++_i526) { { const auto _x = _v533.at(_i526); if (_x > _acc) _acc = _x; } } return _acc; }() > 1.0e-9)) {
                sp.photol.qy_sub(i_sub, i) = i_wl;
              } else {
                {
                  const auto _l541 = fview(sp.photol.qy_sub.sec<1>(RG(i_sub, sp.var.n_sub_band, 1), IX(i)));
                  for (int _i534 = 1; _i534 <= _l541.ext[0]; ++_i534)
                    _l541.at(_i534) = 0;
                }
              }
              goto inner_exit;
            } else if ((i_wl == sp.photol.n_wl_lookup_photol(i))) {
              {
                const auto _l549 = fview(sp.photol.qy_sub.sec<1>(RG(i_sub, sp.var.n_sub_band, 1), IX(i)));
                for (int _i542 = 1; _i542 <= _l549.ext[0]; ++_i542)
                  _l549.at(_i542) = 0;
              }
              goto outer_exit;
            }
            i_wl = (i_wl + 1);
          } }
          inner_exit:;
        } }
        outer_exit:;
      }
    } }
  };
  auto read_block_int = [&]() -> void {
    [[maybe_unused]] lg l_block_read = 1;  // uninitialised logicals are .true. in the reference build
    std::string line_temp(80, ' ');
    l_block_read = false;
    if ((i_type == 0)) {
      if ((i_subtype == 0)) {
        if ((i_version == 1)) {
          read_block_0_0_1_int();
          l_block_read = true;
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
          read_block_2_0_1_int();
          l_block_read = true;
        }
      } else if ((i_subtype == 1)) {
        if ((i_version == 0)) {
          read_block_2_1_0_int();
          l_block_read = true;
        }
      }
    } else if ((i_type == 3)) {
      if ((i_subtype == 0)) {
        if ((i_version == 0)) {
          read_block_3_0_0_int();
          l_block_read = true;
        }
      } else if ((i_subtype == 1)) {
        if ((i_version == 0)) {
          read_block_3_1_0_int();
          l_block_read = true;
        }
      }
    } else if ((i_type == 4)) {
      if ((i_subtype == 0)) {
        if ((i_version == 0)) {
          read_block_4_0_0_int();
          l_block_read = true;
        } else if ((i_version == 1)) {
          read_block_4_0_1_int();
          l_block_read = true;
        }
      }
    } else if ((i_type == 5)) {
      if ((i_subtype == 0)) {
        if ((i_version == 0)) {
          read_block_5_0_0_int();
          l_block_read = true;
        } else if ((i_version == 1)) {
          read_block_5_0_1_int();
          l_block_read = true;
        }
      } else if ((i_subtype == 1)) {
        if ((i_version == 0)) {
          read_block_5_1_0_int();
          l_block_read = true;
        }
      }
    } else if ((i_type == 6)) {
      if ((i_subtype == 0)) {
        if ((i_version == 0)) {
          read_block_6_0_0_int();
          l_block_read = true;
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
        if ((i_version == 0)) {
          read_block_9_1_0_int();
          l_block_read = true;
        }
      }
    } else if ((i_type == 10)) {
      if ((i_subtype == 0)) {
        if ((i_version == 0)) {
          read_block_10_0_0_int();
          l_block_read = true;
        } else if ((i_version == 1)) {
          read_block_10_0_1_int();
          l_block_read = true;
        } else if ((i_version == 2)) {
          read_block_10_0_2_int();
          l_block_read = true;
        }
      }
    } else if ((i_type == 11)) {
      if ((i_subtype == 0)) {
        if ((i_version == 1)) {
          read_block_11_0_1_int();
          l_block_read = true;
        } else if ((i_version == 2)) {
          read_block_11_0_2_int();
          l_block_read = true;
        }
      } else if ((i_subtype == 1)) {
        if ((i_version == 0)) {
          read_block_11_1_0_int();
          l_block_read = true;
        } else if ((i_version == 1)) {
          read_block_11_1_1_int();
          l_block_read = true;
        } else if ((i_version == 2)) {
          read_block_11_1_2_int();
          l_block_read = true;
        }
      }
    } else if ((i_type == 12)) {
      if ((i_subtype == 0)) {
        if ((i_version == 0)) {
          read_block_12_0_0_int();
          l_block_read = true;
        } else if ((i_version == 1)) {
          read_block_12_0_1_int();
          l_block_read = true;
        } else if ((i_version == 2)) {
          read_block_12_0_2_int();
          l_block_read = true;
        }
      }
    } else if ((i_type == 13)) {
      if ((i_subtype == 0)) {
        if ((i_version == 0)) {
          read_block_13_0_0_int();
          l_block_read = true;
        }
      }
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
      if ((i_subtype == 0)) {
        if ((i_version == 0)) {
          read_block_16_0_0_int();
          l_block_read = true;
        }
      }
    } else if ((i_type == 17)) {
      if ((i_subtype == 0)) {
        if ((i_version == 0)) {
          read_block_17_0_0();
          l_block_read = true;
        }
      }
    } else if ((i_type == 18)) {
      if ((i_subtype == 0)) {
        if ((i_version == 0)) {
          read_block_18_0_0();
          l_block_read = true;
        }
      }
    } else if ((i_type == 19)) {
      if ((i_subtype == 0)) {
        if ((i_version == 0)) {
          read_block_19_0_0();
          l_block_read = true;
        }
      }
    } else if ((i_type == 20)) {
      if ((i_subtype == 0)) {
        if ((i_version == 0)) {
          read_block_20_0_0();
          l_block_read = true;
        }
      }
    }
    if ((ierr != i_normal)) {
      l_block_read = false;
      return;
    }
    if ((!l_block_read)) {
      ierr = i_warning;
      throw std::runtime_error("read_block_int: error exit (ereport): " + ftrim(cmessage));
      { for (;;) {
        { FRead _r(iu_spc, "(a)");
          _r.get(line_temp);
          const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_block_int: read error line 555"); }
        if ((fseq(fsub(line_temp, 1, 4), "*END"))) {
          fio_backspace(iu_spc);
          break;
        }
      } }
      return;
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
    const auto _l557 = fview(sp.basic.l_present);
    for (int _i550 = 1; _i550 <= _l557.ext[0]; ++_i550)
      _l557.at(_i550) = false;
  }
  iu_spc = fio_new_unit();
  ios = fio_open(iu_spc, file_spectral);
  iomessage = "";
  if ((ios != 0)) {
    cmessage = (std::string("Spectral file could not be opened: ") + std::string(ftrim(iomessage)));
    ierr = i_err_fatal;
    throw std::runtime_error("read_spectrum: error exit (ereport): " + ftrim(cmessage));
  }
  i = flen_trim(file_spectral);
  spectral_k = (std::string(fsub(file_spectral, 1, i)) + std::string("_k"));
  l_exist_k = fio_exists(spectral_k);
  if (l_exist_k) {
    iu_spc1 = fio_new_unit();
    ios = fio_open(iu_spc1, spectral_k);
    iomessage = "";
    if ((ios != 0)) {
      cmessage = (std::string("Extended spectral file exists but could not be opened: ") + std::string(ftrim(iomessage)));
      ierr = i_warning;
      throw std::runtime_error("read_spectrum: error exit (ereport): " + ftrim(cmessage));
      l_exist_k = false;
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
        cmessage = (std::string("Block header in spectrum is incorrect: ") + std::string(ftrim(iomessage)));
        ierr = i_err_fatal;
        throw std::runtime_error("read_spectrum: error exit (ereport): " + ftrim(cmessage));
      }
      read_block_int();
      if ((ierr != i_normal)) {
        throw std::runtime_error("read_spectrum: error exit (ereport): " + ftrim(cmessage));
      }
      { FRead _r(iu_spc, "(a4)");
        _r.get(char_dum);
        const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("read_spectrum: read error line 248"); }
      if ((!fseq(fsub(char_dum, 1, 4), "*END"))) {
        ierr = i_err_fatal;
        throw std::runtime_error("read_spectrum: error exit (ereport): " + ftrim(cmessage));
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
  { const int _e558 = sp.gas.n_absorb;
  for (i = 1; i <= _e558; ++i) {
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
