// def_spectrum (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/def_spectrum.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/missing_data_mod.hpp"

namespace lfric::physics {

namespace {
constexpr int n_int = 18;
constexpr int n_real = 1;
constexpr int n_log = 1;
}  // namespace

// allocate_spectrum (def_spectrum.f90 lines 488-1206)
void allocate_spectrum(strspecdata& sp) {
  using missing_data_mod::rmdi;
  sp.dim.nd_alloc_int = n_int;
  sp.dim.nd_alloc_real = n_real;
  sp.dim.nd_alloc_log = n_log;
  if ((!sp.basic.l_present.allocated())) {
    sp.basic.l_present.allocate(0, sp.dim.nd_type);
    {
      const auto _l8 = fview(sp.basic.l_present);
      for (int _i1 = 1; _i1 <= _l8.ext[0]; ++_i1)
        _l8.at(_i1) = false;
    }
  }
  sp.dim.nd_alloc_log = (sp.dim.nd_alloc_log + fsize(sp.basic.l_present));
  if ((!sp.basic.wavelength_long.allocated())) sp.basic.wavelength_long.allocate(1, sp.dim.nd_band);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.basic.wavelength_long));
  if ((!sp.basic.wavelength_short.allocated())) sp.basic.wavelength_short.allocate(1, sp.dim.nd_band);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.basic.wavelength_short));
  if ((!sp.basic.n_band_exclude.allocated())) sp.basic.n_band_exclude.allocate(1, sp.dim.nd_band);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.basic.n_band_exclude));
  if ((!sp.basic.index_exclude.allocated())) sp.basic.index_exclude.allocate(1, sp.dim.nd_exclude, 1, sp.dim.nd_band);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.basic.index_exclude));
  if ((!sp.solar.solar_flux_band.allocated())) sp.solar.solar_flux_band.allocate(1, sp.dim.nd_band);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.solar.solar_flux_band));
  if ((!sp.solar.solar_flux_band_ses.allocated())) sp.solar.solar_flux_band_ses.allocate(1, sp.dim.nd_k_term, 1, sp.dim.nd_band);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.solar.solar_flux_band_ses));
  if ((!sp.solar.weight_blue.allocated())) {
    sp.solar.weight_blue.allocate(1, sp.dim.nd_band);
    {
      const auto _l16 = fview(sp.solar.weight_blue);
      for (int _i9 = 1; _i9 <= _l16.ext[0]; ++_i9)
        _l16.at(_i9) = rmdi;
    }
  }
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.solar.weight_blue));
  if ((!sp.rayleigh.rayleigh_coeff.allocated())) sp.rayleigh.rayleigh_coeff.allocate(1, sp.dim.nd_band);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.rayleigh.rayleigh_coeff));
  if ((!sp.rayleigh.index_rayleigh.allocated())) sp.rayleigh.index_rayleigh.allocate(1, sp.dim.nd_species);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.rayleigh.index_rayleigh));
  if ((!sp.rayleigh.rayleigh_coeff_gas.allocated())) sp.rayleigh.rayleigh_coeff_gas.allocate(1, sp.dim.nd_species, 1, sp.dim.nd_band);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.rayleigh.rayleigh_coeff_gas));
  if ((!sp.gas.n_band_absorb.allocated())) sp.gas.n_band_absorb.allocate(1, sp.dim.nd_band);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.gas.n_band_absorb));
  if ((!sp.gas.index_absorb.allocated())) sp.gas.index_absorb.allocate(1, sp.dim.nd_species, 1, sp.dim.nd_band);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.gas.index_absorb));
  if ((!sp.gas.index_sb.allocated())) {
    sp.gas.index_sb.allocate(1, sp.dim.nd_species);
    {
      const auto _l24 = fview(sp.gas.index_sb);
      for (int _i17 = 1; _i17 <= _l24.ext[0]; ++_i17)
        _l24.at(_i17) = 0;
    }
  }
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.gas.index_sb));
  if ((!sp.gas.type_absorb.allocated())) sp.gas.type_absorb.allocate(1, sp.dim.nd_species);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.gas.type_absorb));
  if ((!sp.gas.n_mix_gas.allocated())) sp.gas.n_mix_gas.allocate(1, sp.dim.nd_band);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.gas.n_mix_gas));
  if ((!sp.gas.index_mix_gas.allocated())) sp.gas.index_mix_gas.allocate(1, 2, 1, sp.dim.nd_band_mix_gas);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.gas.index_mix_gas));
  if ((!sp.gas.num_mix.allocated())) sp.gas.num_mix.allocate(1, sp.dim.nd_band);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.gas.num_mix));
  if ((!sp.gas.mix_gas_band.allocated())) sp.gas.mix_gas_band.allocate(1, sp.dim.nd_band);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.gas.mix_gas_band));
  if ((!sp.gas.num_ref_p.allocated())) sp.gas.num_ref_p.allocate(1, sp.dim.nd_species, 1, sp.dim.nd_band);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.gas.num_ref_p));
  if ((!sp.gas.num_ref_t.allocated())) sp.gas.num_ref_t.allocate(1, sp.dim.nd_species, 1, sp.dim.nd_band);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.gas.num_ref_t));
  if ((!sp.gas.i_band_k.allocated())) {
    sp.gas.i_band_k.allocate(1, sp.dim.nd_band, 1, sp.dim.nd_species);
    {
      const auto _l32 = fview(sp.gas.i_band_k);
      for (int _i26 = 1; _i26 <= _l32.ext[1]; ++_i26)
        for (int _i25 = 1; _i25 <= _l32.ext[0]; ++_i25)
          _l32.at(_i25, _i26) = 0;
    }
  }
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.gas.i_band_k));
  if ((!sp.gas.i_band_k_ses.allocated())) {
    sp.gas.i_band_k_ses.allocate(1, sp.dim.nd_band);
    {
      const auto _l40 = fview(sp.gas.i_band_k_ses);
      for (int _i33 = 1; _i33 <= _l40.ext[0]; ++_i33)
        _l40.at(_i33) = 0;
    }
  }
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.gas.i_band_k_ses));
  if ((!sp.gas.i_scale_k.allocated())) sp.gas.i_scale_k.allocate(1, sp.dim.nd_band, 1, sp.dim.nd_species);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.gas.i_scale_k));
  if ((!sp.gas.i_scale_fnc.allocated())) sp.gas.i_scale_fnc.allocate(1, sp.dim.nd_band, 1, sp.dim.nd_species);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.gas.i_scale_fnc));
  if ((!sp.gas.i_scat.allocated())) sp.gas.i_scat.allocate(1, sp.dim.nd_k_term, 1, sp.dim.nd_band, 1, sp.dim.nd_species);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.gas.i_scat));
  if ((!sp.gas.i_overlap.allocated())) sp.gas.i_overlap.allocate(1, sp.dim.nd_band);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.gas.i_overlap));
  if ((!sp.gas.l_self_broadening.allocated())) {
    sp.gas.l_self_broadening.allocate(1, sp.dim.nd_species);
    {
      const auto _l48 = fview(sp.gas.l_self_broadening);
      for (int _i41 = 1; _i41 <= _l48.ext[0]; ++_i41)
        _l48.at(_i41) = false;
    }
  }
  sp.dim.nd_alloc_log = (sp.dim.nd_alloc_log + fsize(sp.gas.l_self_broadening));
  if ((!sp.gas.k.allocated())) sp.gas.k.allocate(1, sp.dim.nd_k_term, 1, sp.dim.nd_band, 1, sp.dim.nd_species);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.gas.k));
  if ((!sp.gas.w.allocated())) sp.gas.w.allocate(1, sp.dim.nd_k_term, 1, sp.dim.nd_band, 1, sp.dim.nd_species);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.gas.w));
  if ((!sp.gas.scale.allocated())) sp.gas.scale.allocate(1, sp.dim.nd_scale_variable, 1, sp.dim.nd_k_term, 1, sp.dim.nd_band, 1, sp.dim.nd_species);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.gas.scale));
  if ((!sp.gas.p_ref.allocated())) sp.gas.p_ref.allocate(1, sp.dim.nd_species, 1, sp.dim.nd_band);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.gas.p_ref));
  if ((!sp.gas.t_ref.allocated())) sp.gas.t_ref.allocate(1, sp.dim.nd_species, 1, sp.dim.nd_band);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.gas.t_ref));
  if ((!sp.gas.p_lookup.allocated())) sp.gas.p_lookup.allocate(1, sp.dim.nd_pre);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.gas.p_lookup));
  if ((!sp.gas.t_lookup.allocated())) sp.gas.t_lookup.allocate(1, sp.dim.nd_tmp, 1, sp.dim.nd_pre);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.gas.t_lookup));
  if ((!sp.gas.gf_lookup.allocated())) sp.gas.gf_lookup.allocate(1, sp.dim.nd_gas_frac);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.gas.gf_lookup));
  if ((!sp.gas.k_lookup.allocated())) sp.gas.k_lookup.allocate(1, sp.dim.nd_tmp, 1, sp.dim.nd_pre, 1, sp.dim.nd_k_term, 1, sp.dim.nd_species, 1, sp.dim.nd_band);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.gas.k_lookup));
  if ((!sp.gas.k_lookup_sb.allocated())) sp.gas.k_lookup_sb.allocate(1, sp.dim.nd_tmp, 1, sp.dim.nd_pre, 1, sp.dim.nd_gas_frac, 1, sp.dim.nd_k_term, 1, sp.dim.nd_species_sb, 1, sp.dim.nd_band);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.gas.k_lookup_sb));
  if ((!sp.gas.w_ses.allocated())) sp.gas.w_ses.allocate(1, sp.dim.nd_k_term, 1, sp.dim.nd_band);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.gas.w_ses));
  if ((!sp.gas.k_mix_gas.allocated())) sp.gas.k_mix_gas.allocate(1, sp.dim.nd_pre, 1, sp.dim.nd_tmp, 1, sp.dim.nd_mix, 1, sp.dim.nd_k_term, 1, sp.dim.nd_band_mix_gas);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.gas.k_mix_gas));
  if ((!sp.gas.f_mix.allocated())) sp.gas.f_mix.allocate(1, sp.dim.nd_band);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.gas.f_mix));
  if ((!sp.gas.n_t_lookup_gas.allocated())) {
    sp.gas.n_t_lookup_gas.allocate(1, sp.dim.nd_species);
    {
      const auto _l56 = fview(sp.gas.n_t_lookup_gas);
      for (int _i49 = 1; _i49 <= _l56.ext[0]; ++_i49)
        _l56.at(_i49) = 0;
    }
  }
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.gas.n_t_lookup_gas));
  if ((!sp.gas.t_lookup_gas.allocated())) sp.gas.t_lookup_gas.allocate(1, sp.dim.nd_t_lookup_gas, 1, sp.dim.nd_species);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.gas.t_lookup_gas));
  if ((!sp.gas.k_t_lookup_gas.allocated())) sp.gas.k_t_lookup_gas.allocate(1, sp.dim.nd_t_lookup_gas, 1, sp.dim.nd_k_term, 1, sp.dim.nd_species, 1, sp.dim.nd_band);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.gas.k_t_lookup_gas));
  if ((!sp.gas.l_doppler.allocated())) {
    sp.gas.l_doppler.allocate(1, sp.dim.nd_species);
    {
      const auto _l64 = fview(sp.gas.l_doppler);
      for (int _i57 = 1; _i57 <= _l64.ext[0]; ++_i57)
        _l64.at(_i57) = false;
    }
  }
  sp.dim.nd_alloc_log = (sp.dim.nd_alloc_log + fsize(sp.gas.l_doppler));
  if ((!sp.gas.doppler_cor.allocated())) sp.gas.doppler_cor.allocate(1, sp.dim.nd_species);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.gas.doppler_cor));
  if ((!sp.gas.n_sub_band_gas.allocated())) {
    sp.gas.n_sub_band_gas.allocate(1, sp.dim.nd_band, 1, sp.dim.nd_species);
    {
      const auto _l72 = fview(sp.gas.n_sub_band_gas);
      for (int _i66 = 1; _i66 <= _l72.ext[1]; ++_i66)
        for (int _i65 = 1; _i65 <= _l72.ext[0]; ++_i65)
          _l72.at(_i65, _i66) = 1;
    }
  }
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.gas.n_sub_band_gas));
  if ((!sp.gas.sub_band_k.allocated())) {
    sp.gas.sub_band_k.allocate(1, sp.dim.nd_sub_band_gas, 1, sp.dim.nd_band, 1, sp.dim.nd_species);
    {
      const auto _l80 = fview(sp.gas.sub_band_k);
      for (int _i75 = 1; _i75 <= _l80.ext[2]; ++_i75)
        for (int _i74 = 1; _i74 <= _l80.ext[1]; ++_i74)
          for (int _i73 = 1; _i73 <= _l80.ext[0]; ++_i73)
            _l80.at(_i73, _i74, _i75) = 0;
    }
  }
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.gas.sub_band_k));
  if ((!sp.gas.sub_band_w.allocated())) sp.gas.sub_band_w.allocate(1, sp.dim.nd_sub_band_gas, 1, sp.dim.nd_band, 1, sp.dim.nd_species);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.gas.sub_band_w));
  if ((!sp.gas.wavelength_sub_band.allocated())) sp.gas.wavelength_sub_band.allocate(1, 2, 1, sp.dim.nd_sub_band_gas, 1, sp.dim.nd_band, 1, sp.dim.nd_species);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.gas.wavelength_sub_band));
  if ((!sp.planck.thermal_coeff.allocated())) sp.planck.thermal_coeff.allocate(0, (sp.dim.nd_thermal_coeff - 1), 1, sp.dim.nd_band);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.planck.thermal_coeff));
  if ((!sp.planck.theta_planck_tbl.allocated())) sp.planck.theta_planck_tbl.allocate(0, (sp.dim.nd_thermal_coeff - 1));
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.planck.theta_planck_tbl));
  if ((!sp.cont.n_band_continuum.allocated())) sp.cont.n_band_continuum.allocate(1, sp.dim.nd_band);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.cont.n_band_continuum));
  if ((!sp.cont.index_continuum.allocated())) sp.cont.index_continuum.allocate(1, sp.dim.nd_band, 1, sp.dim.nd_continuum);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.cont.index_continuum));
  if ((!sp.cont.i_scale_fnc_cont.allocated())) sp.cont.i_scale_fnc_cont.allocate(1, sp.dim.nd_band, 1, sp.dim.nd_continuum);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.cont.i_scale_fnc_cont));
  if ((!sp.cont.k_cont.allocated())) sp.cont.k_cont.allocate(1, sp.dim.nd_band, 1, sp.dim.nd_continuum);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.cont.k_cont));
  if ((!sp.cont.scale_cont.allocated())) sp.cont.scale_cont.allocate(1, sp.dim.nd_scale_variable, 1, sp.dim.nd_band, 1, sp.dim.nd_continuum);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.cont.scale_cont));
  if ((!sp.cont.p_ref_cont.allocated())) sp.cont.p_ref_cont.allocate(1, sp.dim.nd_continuum, 1, sp.dim.nd_band);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.cont.p_ref_cont));
  if ((!sp.cont.t_ref_cont.allocated())) sp.cont.t_ref_cont.allocate(1, sp.dim.nd_continuum, 1, sp.dim.nd_band);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.cont.t_ref_cont));
  if ((!sp.cont.k_cont_ses.allocated())) sp.cont.k_cont_ses.allocate(1, sp.dim.nd_k_term, 1, sp.dim.nd_tmp, 1, sp.dim.nd_band, 1, sp.dim.nd_continuum);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.cont.k_cont_ses));
  if ((!sp.cont.k_h2oc.allocated())) sp.cont.k_h2oc.allocate(1, sp.dim.nd_pre, 1, sp.dim.nd_tmp, 1, sp.dim.nd_k_term, 1, sp.dim.nd_band);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.cont.k_h2oc));
  if ((!sp.contgen.n_band_cont.allocated())) {
    sp.contgen.n_band_cont.allocate(1, sp.dim.nd_band);
    {
      const auto _l88 = fview(sp.contgen.n_band_cont);
      for (int _i81 = 1; _i81 <= _l88.ext[0]; ++_i81)
        _l88.at(_i81) = 0;
    }
  }
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.contgen.n_band_cont));
  if ((!sp.contgen.index_cont.allocated())) sp.contgen.index_cont.allocate(1, sp.dim.nd_cont, 1, sp.dim.nd_band);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.contgen.index_cont));
  if ((!sp.contgen.index_cont_gas_1.allocated())) sp.contgen.index_cont_gas_1.allocate(1, sp.dim.nd_cont);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.contgen.index_cont_gas_1));
  if ((!sp.contgen.index_cont_gas_2.allocated())) sp.contgen.index_cont_gas_2.allocate(1, sp.dim.nd_cont);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.contgen.index_cont_gas_2));
  if ((!sp.contgen.i_band_k_cont.allocated())) {
    sp.contgen.i_band_k_cont.allocate(1, sp.dim.nd_band, 1, sp.dim.nd_cont);
    {
      const auto _l96 = fview(sp.contgen.i_band_k_cont);
      for (int _i90 = 1; _i90 <= _l96.ext[1]; ++_i90)
        for (int _i89 = 1; _i89 <= _l96.ext[0]; ++_i89)
          _l96.at(_i89, _i90) = 0;
    }
  }
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.contgen.i_band_k_cont));
  if ((!sp.contgen.i_cont_overlap_band.allocated())) {
    sp.contgen.i_cont_overlap_band.allocate(1, sp.dim.nd_band, 1, sp.dim.nd_cont);
    {
      const auto _l104 = fview(sp.contgen.i_cont_overlap_band);
      for (int _i98 = 1; _i98 <= _l104.ext[1]; ++_i98)
        for (int _i97 = 1; _i97 <= _l104.ext[0]; ++_i97)
          _l104.at(_i97, _i98) = 0;
    }
  }
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.contgen.i_cont_overlap_band));
  if ((!sp.contgen.i_scat_cont.allocated())) sp.contgen.i_scat_cont.allocate(1, sp.dim.nd_k_term_cont, 1, sp.dim.nd_band, 1, sp.dim.nd_cont);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.contgen.i_scat_cont));
  if ((!sp.contgen.l_cont_major.allocated())) {
    sp.contgen.l_cont_major.allocate(1, sp.dim.nd_band);
    {
      const auto _l112 = fview(sp.contgen.l_cont_major);
      for (int _i105 = 1; _i105 <= _l112.ext[0]; ++_i105)
        _l112.at(_i105) = false;
    }
  }
  sp.dim.nd_alloc_log = (sp.dim.nd_alloc_log + fsize(sp.contgen.l_cont_major));
  if ((!sp.contgen.k_cont.allocated())) sp.contgen.k_cont.allocate(1, sp.dim.nd_k_term_cont, 1, sp.dim.nd_band, 1, sp.dim.nd_cont);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.contgen.k_cont));
  if ((!sp.contgen.w_cont.allocated())) sp.contgen.w_cont.allocate(1, sp.dim.nd_k_term_cont, 1, sp.dim.nd_band, 1, sp.dim.nd_cont);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.contgen.w_cont));
  if ((!sp.contgen.t_lookup_cont.allocated())) sp.contgen.t_lookup_cont.allocate(1, sp.dim.nd_t_lookup_cont);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.contgen.t_lookup_cont));
  if ((!sp.contgen.k_lookup_cont.allocated())) sp.contgen.k_lookup_cont.allocate(1, sp.dim.nd_t_lookup_cont, 1, sp.dim.nd_k_term_cont, 1, sp.dim.nd_cont, 1, sp.dim.nd_band);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.contgen.k_lookup_cont));
  if ((!sp.drop.l_drop_type.allocated())) {
    sp.drop.l_drop_type.allocate(1, sp.dim.nd_drop_type);
    {
      const auto _l120 = fview(sp.drop.l_drop_type);
      for (int _i113 = 1; _i113 <= _l120.ext[0]; ++_i113)
        _l120.at(_i113) = false;
    }
  }
  sp.dim.nd_alloc_log = (sp.dim.nd_alloc_log + fsize(sp.drop.l_drop_type));
  if ((!sp.drop.i_drop_parm.allocated())) sp.drop.i_drop_parm.allocate(1, sp.dim.nd_drop_type);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.drop.i_drop_parm));
  if ((!sp.drop.n_phf.allocated())) sp.drop.n_phf.allocate(1, sp.dim.nd_drop_type);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.drop.n_phf));
  if ((!sp.drop.parm_list.allocated())) sp.drop.parm_list.allocate(1, sp.dim.nd_cloud_parameter, 1, sp.dim.nd_band, 1, sp.dim.nd_drop_type);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.drop.parm_list));
  if ((!sp.drop.parm_min_dim.allocated())) sp.drop.parm_min_dim.allocate(1, sp.dim.nd_drop_type);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.drop.parm_min_dim));
  if ((!sp.drop.parm_max_dim.allocated())) sp.drop.parm_max_dim.allocate(1, sp.dim.nd_drop_type);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.drop.parm_max_dim));
  if ((!sp.aerosol.l_aero_spec.allocated())) {
    sp.aerosol.l_aero_spec.allocate(1, sp.dim.nd_aerosol_species);
    {
      const auto _l128 = fview(sp.aerosol.l_aero_spec);
      for (int _i121 = 1; _i121 <= _l128.ext[0]; ++_i121)
        _l128.at(_i121) = false;
    }
  }
  sp.dim.nd_alloc_log = (sp.dim.nd_alloc_log + fsize(sp.aerosol.l_aero_spec));
  if ((!sp.aerosol.type_aerosol.allocated())) sp.aerosol.type_aerosol.allocate(1, sp.dim.nd_aerosol_species);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.aerosol.type_aerosol));
  if ((!sp.aerosol.i_aerosol_parm.allocated())) sp.aerosol.i_aerosol_parm.allocate(1, sp.dim.nd_aerosol_species);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.aerosol.i_aerosol_parm));
  if ((!sp.aerosol.n_aerosol_phf_term.allocated())) sp.aerosol.n_aerosol_phf_term.allocate(1, sp.dim.nd_aerosol_species);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.aerosol.n_aerosol_phf_term));
  if ((!sp.aerosol.nhumidity.allocated())) sp.aerosol.nhumidity.allocate(1, sp.dim.nd_aerosol_species);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.aerosol.nhumidity));
  if ((!sp.aerosol.abs_.allocated())) sp.aerosol.abs_.allocate(1, sp.dim.nd_humidity, 1, sp.dim.nd_aerosol_species, 1, sp.dim.nd_band);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.aerosol.abs_));
  if ((!sp.aerosol.scat.allocated())) sp.aerosol.scat.allocate(1, sp.dim.nd_humidity, 1, sp.dim.nd_aerosol_species, 1, sp.dim.nd_band);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.aerosol.scat));
  if ((!sp.aerosol.phf_fnc.allocated())) sp.aerosol.phf_fnc.allocate(1, sp.dim.nd_humidity, 1, sp.dim.nd_phase_term, 1, sp.dim.nd_aerosol_species, 1, sp.dim.nd_band);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.aerosol.phf_fnc));
  if ((!sp.aerosol.humidities.allocated())) sp.aerosol.humidities.allocate(1, sp.dim.nd_humidity, 1, sp.dim.nd_aerosol_species);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.aerosol.humidities));
  if ((!sp.aerosol.i_aod_type.allocated())) sp.aerosol.i_aod_type.allocate(1, sp.dim.nd_aerosol_species);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.aerosol.i_aod_type));
  if ((!sp.aerosol.aod_wavel.allocated())) sp.aerosol.aod_wavel.allocate(1, sp.dim.nd_aod_wavel);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.aerosol.aod_wavel));
  if ((!sp.aerosol.aod_abs.allocated())) sp.aerosol.aod_abs.allocate(1, sp.dim.nd_humidity, 1, sp.dim.nd_aerosol_species, 1, sp.dim.nd_aod_wavel);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.aerosol.aod_abs));
  if ((!sp.aerosol.aod_scat.allocated())) sp.aerosol.aod_scat.allocate(1, sp.dim.nd_humidity, 1, sp.dim.nd_aerosol_species, 1, sp.dim.nd_aod_wavel);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.aerosol.aod_scat));
  if ((!sp.ice.l_ice_type.allocated())) {
    sp.ice.l_ice_type.allocate(1, sp.dim.nd_ice_type);
    {
      const auto _l136 = fview(sp.ice.l_ice_type);
      for (int _i129 = 1; _i129 <= _l136.ext[0]; ++_i129)
        _l136.at(_i129) = false;
    }
  }
  sp.dim.nd_alloc_log = (sp.dim.nd_alloc_log + fsize(sp.ice.l_ice_type));
  if ((!sp.ice.i_ice_parm.allocated())) sp.ice.i_ice_parm.allocate(1, sp.dim.nd_ice_type);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.ice.i_ice_parm));
  if ((!sp.ice.n_phf.allocated())) sp.ice.n_phf.allocate(1, sp.dim.nd_ice_type);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.ice.n_phf));
  if ((!sp.ice.parm_list.allocated())) sp.ice.parm_list.allocate(1, sp.dim.nd_cloud_parameter, 1, sp.dim.nd_band, 1, sp.dim.nd_ice_type);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.ice.parm_list));
  if ((!sp.ice.parm_min_dim.allocated())) sp.ice.parm_min_dim.allocate(1, sp.dim.nd_ice_type);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.ice.parm_min_dim));
  if ((!sp.ice.parm_max_dim.allocated())) sp.ice.parm_max_dim.allocate(1, sp.dim.nd_ice_type);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.ice.parm_max_dim));
  if ((!sp.var.index_sub_band.allocated())) sp.var.index_sub_band.allocate(1, 2, 1, sp.dim.nd_sub_band);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.var.index_sub_band));
  if ((!sp.var.wavelength_sub_band.allocated())) sp.var.wavelength_sub_band.allocate(0, 2, 1, sp.dim.nd_sub_band);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.var.wavelength_sub_band));
  if ((!sp.var.time.allocated())) sp.var.time.allocate(1, 4, 1, sp.dim.nd_times);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.var.time));
  if ((!sp.var.total_solar_flux.allocated())) sp.var.total_solar_flux.allocate(1, sp.dim.nd_times);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.var.total_solar_flux));
  if ((!sp.var.solar_flux_sub_band.allocated())) sp.var.solar_flux_sub_band.allocate(1, sp.dim.nd_sub_band, 1, sp.dim.nd_times);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.var.solar_flux_sub_band));
  if ((!sp.var.rayleigh_coeff.allocated())) sp.var.rayleigh_coeff.allocate(1, sp.dim.nd_sub_band, 0, sp.dim.nd_times);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.var.rayleigh_coeff));
  if ((!sp.photol.l_thermalise.allocated())) {
    sp.photol.l_thermalise.allocate(1, sp.dim.nd_pathway);
    {
      const auto _l144 = fview(sp.photol.l_thermalise);
      for (int _i137 = 1; _i137 <= _l144.ext[0]; ++_i137)
        _l144.at(_i137) = false;
    }
  }
  sp.dim.nd_alloc_log = (sp.dim.nd_alloc_log + fsize(sp.photol.l_thermalise));
  if ((!sp.photol.pathway_absorber.allocated())) sp.photol.pathway_absorber.allocate(1, sp.dim.nd_pathway);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.photol.pathway_absorber));
  if ((!sp.photol.pathway_products.allocated())) sp.photol.pathway_products.allocate(1, sp.dim.nd_pathway);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.photol.pathway_products));
  if ((!sp.photol.n_t_lookup_photol.allocated())) sp.photol.n_t_lookup_photol.allocate(1, sp.dim.nd_pathway);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.photol.n_t_lookup_photol));
  if ((!sp.photol.n_wl_lookup_photol.allocated())) sp.photol.n_wl_lookup_photol.allocate(1, sp.dim.nd_pathway);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.photol.n_wl_lookup_photol));
  if ((!sp.photol.qy_sub.allocated())) sp.photol.qy_sub.allocate(1, sp.dim.nd_sub_band, 1, sp.dim.nd_pathway);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.photol.qy_sub));
  if ((!sp.photol.t_lookup_photol.allocated())) sp.photol.t_lookup_photol.allocate(1, sp.dim.nd_t_lookup_photol, 1, sp.dim.nd_pathway);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.photol.t_lookup_photol));
  if ((!sp.photol.wl_lookup_photol.allocated())) sp.photol.wl_lookup_photol.allocate(1, sp.dim.nd_wl_lookup_photol, 1, sp.dim.nd_pathway);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.photol.wl_lookup_photol));
  if ((!sp.photol.quantum_yield.allocated())) sp.photol.quantum_yield.allocate(1, sp.dim.nd_t_lookup_photol, 1, sp.dim.nd_wl_lookup_photol, 1, sp.dim.nd_pathway);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.photol.quantum_yield));
  if ((!sp.photol.threshold_wavelength.allocated())) sp.photol.threshold_wavelength.allocate(1, sp.dim.nd_pathway);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.photol.threshold_wavelength));
  if ((!sp.map.n_sub_band_k.allocated())) {
    sp.map.n_sub_band_k.allocate(1, sp.dim.nd_k_term, 1, sp.dim.nd_band);
    {
      const auto _l152 = fview(sp.map.n_sub_band_k);
      for (int _i146 = 1; _i146 <= _l152.ext[1]; ++_i146)
        for (int _i145 = 1; _i145 <= _l152.ext[0]; ++_i145)
          _l152.at(_i145, _i146) = 0;
    }
  }
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.map.n_sub_band_k));
  if ((!sp.map.list_sub_band_k.allocated())) sp.map.list_sub_band_k.allocate(1, sp.dim.nd_sub_band_k, 1, sp.dim.nd_k_term, 1, sp.dim.nd_band);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.map.list_sub_band_k));
  if ((!sp.map.weight_sub_band_k.allocated())) sp.map.weight_sub_band_k.allocate(1, sp.dim.nd_sub_band_k, 1, sp.dim.nd_k_term, 1, sp.dim.nd_band);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.map.weight_sub_band_k));
  if ((!sp.map.n_k_sub_band.allocated())) sp.map.n_k_sub_band.allocate(1, sp.dim.nd_species, 1, sp.dim.nd_sub_band);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.map.n_k_sub_band));
  if ((!sp.map.list_k_sub_band.allocated())) sp.map.list_k_sub_band.allocate(1, sp.dim.nd_k_sub_band, 1, sp.dim.nd_species, 1, sp.dim.nd_sub_band);
  sp.dim.nd_alloc_int = (sp.dim.nd_alloc_int + fsize(sp.map.list_k_sub_band));
  if ((!sp.map.weight_k_sub_band.allocated())) sp.map.weight_k_sub_band.allocate(1, sp.dim.nd_k_sub_band, 1, sp.dim.nd_species, 1, sp.dim.nd_sub_band);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.map.weight_k_sub_band));
  if ((!sp.map.weight_k_major.allocated())) sp.map.weight_k_major.allocate(1, sp.dim.nd_k_term_map, 1, sp.dim.nd_species, 1, sp.dim.nd_k_term_map, 1, sp.dim.nd_band);
  sp.dim.nd_alloc_real = (sp.dim.nd_alloc_real + fsize(sp.map.weight_k_major));
}

}  // namespace lfric::physics
