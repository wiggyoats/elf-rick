// socrates_set_aer (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/socrates_set_aer.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/def_aer.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

// set_aer (socrates_set_aer.f90 lines 26-580)
void set_aer(straer& aer, strctrl& control, strdim& dimen, strspecdata& spectrum, int n_profile, int n_layer, int* n_aer_mode_p, Fa<int, 1> profile_list_a, int* n_layer_stride_p, int* n_aer_layer_p, Fa<double, 3> aer_mix_ratio_a, Fa<double, 4> aer_absorption_a, Fa<double, 4> aer_scattering_a, Fa<double, 4> aer_asymmetry_a, Fa<double, 1> aer_mix_ratio_1d_a, Fa<double, 1> aer_absorption_1d_a, Fa<double, 1> aer_scattering_1d_a, Fa<double, 1> aer_asymmetry_1d_a, Fa<double, 2> mean_rel_humidity_a, Fa<double, 1> mean_rel_humidity_1d_a, lg* l_water_soluble_p, Fa<double, 2> water_soluble_a, Fa<double, 1> water_soluble_1d_a, lg* l_dust_like_p, Fa<double, 2> dust_like_a, Fa<double, 1> dust_like_1d_a, lg* l_oceanic_p, Fa<double, 2> oceanic_a, Fa<double, 1> oceanic_1d_a, lg* l_soot_p, Fa<double, 2> soot_a, Fa<double, 1> soot_1d_a, lg* l_ash_p, Fa<double, 2> ash_a, Fa<double, 1> ash_1d_a, lg* l_sulphuric_p, Fa<double, 2> sulphuric_a, Fa<double, 1> sulphuric_1d_a, lg* l_ammonium_sulphate_p, Fa<double, 2> ammonium_sulphate_a, Fa<double, 1> ammonium_sulphate_1d_a, lg* l_saharan_dust_p, Fa<double, 2> saharan_dust_a, Fa<double, 1> saharan_dust_1d_a, lg* l_accum_sulphate_p, Fa<double, 2> accum_sulphate_a, Fa<double, 1> accum_sulphate_1d_a, lg* l_aitken_sulphate_p, Fa<double, 2> aitken_sulphate_a, Fa<double, 1> aitken_sulphate_1d_a, lg* l_fresh_soot_p, Fa<double, 2> fresh_soot_a, Fa<double, 1> fresh_soot_1d_a, lg* l_aged_soot_p, Fa<double, 2> aged_soot_a, Fa<double, 1> aged_soot_1d_a, lg* l_sodium_chloride_p, Fa<double, 2> sodium_chloride_a, Fa<double, 1> sodium_chloride_1d_a, lg* l_seasalt_film_p, Fa<double, 2> seasalt_film_a, Fa<double, 1> seasalt_film_1d_a, lg* l_seasalt_jet_p, Fa<double, 2> seasalt_jet_a, Fa<double, 1> seasalt_jet_1d_a, lg* l_dust_div1_p, Fa<double, 2> dust_div1_a, Fa<double, 1> dust_div1_1d_a, lg* l_dust_div2_p, Fa<double, 2> dust_div2_a, Fa<double, 1> dust_div2_1d_a, lg* l_dust_div3_p, Fa<double, 2> dust_div3_a, Fa<double, 1> dust_div3_1d_a, lg* l_dust_div4_p, Fa<double, 2> dust_div4_a, Fa<double, 1> dust_div4_1d_a, lg* l_dust_div5_p, Fa<double, 2> dust_div5_a, Fa<double, 1> dust_div5_1d_a, lg* l_dust_div6_p, Fa<double, 2> dust_div6_a, Fa<double, 1> dust_div6_1d_a, lg* l_biomass_1_p, Fa<double, 2> biomass_1_a, Fa<double, 1> biomass_1_1d_a, lg* l_biomass_2_p, Fa<double, 2> biomass_2_a, Fa<double, 1> biomass_2_1d_a, lg* l_biogenic_p, Fa<double, 2> biogenic_a, Fa<double, 1> biogenic_1d_a, lg* l_ocff_fresh_p, Fa<double, 2> ocff_fresh_a, Fa<double, 1> ocff_fresh_1d_a, lg* l_ocff_aged_p, Fa<double, 2> ocff_aged_a, Fa<double, 1> ocff_aged_1d_a, lg* l_delta_p, Fa<double, 2> delta_a, Fa<double, 1> delta_1d_a, lg* l_murk_p, Fa<double, 2> murk_a, Fa<double, 1> murk_1d_a, lg* l_nitrate_p, Fa<double, 2> nitrate_a, Fa<double, 1> nitrate_1d_a, lg* l_twobindust_1_p, Fa<double, 2> twobindust_1_a, Fa<double, 1> twobindust_1_1d_a, lg* l_twobindust_2_p, Fa<double, 2> twobindust_2_a, Fa<double, 1> twobindust_2_1d_a, lg* l_invert_p, lg* l_profile_last_p) {
  using rad_pcf::ip_aersrc_classic_roff;
  using rad_pcf::ip_water_soluble;
  using rad_pcf::ip_dust_like;
  using rad_pcf::ip_oceanic;
  using rad_pcf::ip_soot;
  using rad_pcf::ip_ash;
  using rad_pcf::ip_sulphuric;
  using rad_pcf::ip_ammonium_sulphate;
  using rad_pcf::ip_saharan_dust;
  using rad_pcf::ip_accum_sulphate;
  using rad_pcf::ip_aitken_sulphate;
  using rad_pcf::ip_fresh_soot;
  using rad_pcf::ip_aged_soot;
  using rad_pcf::ip_sodium_chloride;
  using rad_pcf::ip_seasalt_film;
  using rad_pcf::ip_seasalt_jet;
  using rad_pcf::ip_dust_div1;
  using rad_pcf::ip_dust_div2;
  using rad_pcf::ip_dust_div3;
  using rad_pcf::ip_dust_div4;
  using rad_pcf::ip_dust_div5;
  using rad_pcf::ip_dust_div6;
  using rad_pcf::ip_biomass_1;
  using rad_pcf::ip_biomass_2;
  using rad_pcf::ip_biogenic;
  using rad_pcf::ip_ocff_fresh;
  using rad_pcf::ip_ocff_aged;
  using rad_pcf::ip_delta;
  using rad_pcf::ip_murk;
  using rad_pcf::ip_nitrate;
  using rad_pcf::ip_twobindust_1;
  using rad_pcf::ip_twobindust_2;
  Fa<int, 1> profile_list = profile_list_a.rebase(1);
  Fa<double, 3> aer_mix_ratio = aer_mix_ratio_a.rebase(1, 1, 1);
  Fa<double, 4> aer_absorption = aer_absorption_a.rebase(1, 1, 1, 1);
  Fa<double, 4> aer_scattering = aer_scattering_a.rebase(1, 1, 1, 1);
  Fa<double, 4> aer_asymmetry = aer_asymmetry_a.rebase(1, 1, 1, 1);
  Fa<double, 1> aer_mix_ratio_1d = aer_mix_ratio_1d_a.rebase(1);
  Fa<double, 1> aer_absorption_1d = aer_absorption_1d_a.rebase(1);
  Fa<double, 1> aer_scattering_1d = aer_scattering_1d_a.rebase(1);
  Fa<double, 1> aer_asymmetry_1d = aer_asymmetry_1d_a.rebase(1);
  Fa<double, 2> mean_rel_humidity = mean_rel_humidity_a.rebase(1, 1);
  Fa<double, 1> mean_rel_humidity_1d = mean_rel_humidity_1d_a.rebase(1);
  Fa<double, 2> water_soluble = water_soluble_a.rebase(1, 1);
  Fa<double, 1> water_soluble_1d = water_soluble_1d_a.rebase(1);
  Fa<double, 2> dust_like = dust_like_a.rebase(1, 1);
  Fa<double, 1> dust_like_1d = dust_like_1d_a.rebase(1);
  Fa<double, 2> oceanic = oceanic_a.rebase(1, 1);
  Fa<double, 1> oceanic_1d = oceanic_1d_a.rebase(1);
  Fa<double, 2> soot = soot_a.rebase(1, 1);
  Fa<double, 1> soot_1d = soot_1d_a.rebase(1);
  Fa<double, 2> ash = ash_a.rebase(1, 1);
  Fa<double, 1> ash_1d = ash_1d_a.rebase(1);
  Fa<double, 2> sulphuric = sulphuric_a.rebase(1, 1);
  Fa<double, 1> sulphuric_1d = sulphuric_1d_a.rebase(1);
  Fa<double, 2> ammonium_sulphate = ammonium_sulphate_a.rebase(1, 1);
  Fa<double, 1> ammonium_sulphate_1d = ammonium_sulphate_1d_a.rebase(1);
  Fa<double, 2> saharan_dust = saharan_dust_a.rebase(1, 1);
  Fa<double, 1> saharan_dust_1d = saharan_dust_1d_a.rebase(1);
  Fa<double, 2> accum_sulphate = accum_sulphate_a.rebase(1, 1);
  Fa<double, 1> accum_sulphate_1d = accum_sulphate_1d_a.rebase(1);
  Fa<double, 2> aitken_sulphate = aitken_sulphate_a.rebase(1, 1);
  Fa<double, 1> aitken_sulphate_1d = aitken_sulphate_1d_a.rebase(1);
  Fa<double, 2> fresh_soot = fresh_soot_a.rebase(1, 1);
  Fa<double, 1> fresh_soot_1d = fresh_soot_1d_a.rebase(1);
  Fa<double, 2> aged_soot = aged_soot_a.rebase(1, 1);
  Fa<double, 1> aged_soot_1d = aged_soot_1d_a.rebase(1);
  Fa<double, 2> sodium_chloride = sodium_chloride_a.rebase(1, 1);
  Fa<double, 1> sodium_chloride_1d = sodium_chloride_1d_a.rebase(1);
  Fa<double, 2> seasalt_film = seasalt_film_a.rebase(1, 1);
  Fa<double, 1> seasalt_film_1d = seasalt_film_1d_a.rebase(1);
  Fa<double, 2> seasalt_jet = seasalt_jet_a.rebase(1, 1);
  Fa<double, 1> seasalt_jet_1d = seasalt_jet_1d_a.rebase(1);
  Fa<double, 2> dust_div1 = dust_div1_a.rebase(1, 1);
  Fa<double, 1> dust_div1_1d = dust_div1_1d_a.rebase(1);
  Fa<double, 2> dust_div2 = dust_div2_a.rebase(1, 1);
  Fa<double, 1> dust_div2_1d = dust_div2_1d_a.rebase(1);
  Fa<double, 2> dust_div3 = dust_div3_a.rebase(1, 1);
  Fa<double, 1> dust_div3_1d = dust_div3_1d_a.rebase(1);
  Fa<double, 2> dust_div4 = dust_div4_a.rebase(1, 1);
  Fa<double, 1> dust_div4_1d = dust_div4_1d_a.rebase(1);
  Fa<double, 2> dust_div5 = dust_div5_a.rebase(1, 1);
  Fa<double, 1> dust_div5_1d = dust_div5_1d_a.rebase(1);
  Fa<double, 2> dust_div6 = dust_div6_a.rebase(1, 1);
  Fa<double, 1> dust_div6_1d = dust_div6_1d_a.rebase(1);
  Fa<double, 2> biomass_1 = biomass_1_a.rebase(1, 1);
  Fa<double, 1> biomass_1_1d = biomass_1_1d_a.rebase(1);
  Fa<double, 2> biomass_2 = biomass_2_a.rebase(1, 1);
  Fa<double, 1> biomass_2_1d = biomass_2_1d_a.rebase(1);
  Fa<double, 2> biogenic = biogenic_a.rebase(1, 1);
  Fa<double, 1> biogenic_1d = biogenic_1d_a.rebase(1);
  Fa<double, 2> ocff_fresh = ocff_fresh_a.rebase(1, 1);
  Fa<double, 1> ocff_fresh_1d = ocff_fresh_1d_a.rebase(1);
  Fa<double, 2> ocff_aged = ocff_aged_a.rebase(1, 1);
  Fa<double, 1> ocff_aged_1d = ocff_aged_1d_a.rebase(1);
  Fa<double, 2> delta = delta_a.rebase(1, 1);
  Fa<double, 1> delta_1d = delta_1d_a.rebase(1);
  Fa<double, 2> murk = murk_a.rebase(1, 1);
  Fa<double, 1> murk_1d = murk_1d_a.rebase(1);
  Fa<double, 2> nitrate = nitrate_a.rebase(1, 1);
  Fa<double, 1> nitrate_1d = nitrate_1d_a.rebase(1);
  Fa<double, 2> twobindust_1 = twobindust_1_a.rebase(1, 1);
  Fa<double, 1> twobindust_1_1d = twobindust_1_1d_a.rebase(1);
  Fa<double, 2> twobindust_2 = twobindust_2_a.rebase(1, 1);
  Fa<double, 1> twobindust_2_1d = twobindust_2_1d_a.rebase(1);
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int ii = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ll = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> list; list.allocate(1, n_profile);
  [[maybe_unused]] int layer_offset = uninit_value<int>();
  [[maybe_unused]] int stride_layer = uninit_value<int>();
  [[maybe_unused]] lg l_last = 1;  // uninitialised logicals are .true. in the reference build
  auto set_aer_field = [&](Fa<double, 2> out_field_a, Fa<double, 2> full_field_a, Fa<double, 1> oned_field_a) -> void {
    Fa<double, 2> out_field = out_field_a.rebase(1, 1);
    Fa<double, 2> full_field = full_field_a.rebase(1, 1);
    Fa<double, 1> oned_field = oned_field_a.rebase(1);
    if ((full_field.p != nullptr)) {
      throw std::runtime_error("set_aer_field: lines 337-351 not ported (not run in the reference cases)");
    } else if ((oned_field.p != nullptr)) {
      throw std::runtime_error("set_aer_field: lines 353-369 not ported (not run in the reference cases)");
    } else {
      {
        const auto _l8 = fview(out_field);
        for (int _i2 = 1; _i2 <= _l8.ext[1]; ++_i2)
          for (int _i1 = 1; _i1 <= _l8.ext[0]; ++_i1)
            _l8.at(_i1, _i2) = 0.0;
      }
    }
  };
  auto set_aer_mix_ratio = [&](lg* l_field_p, Fa<double, 2> full_field_a, Fa<double, 1> oned_field_a) -> void {
    Fa<double, 2> full_field = full_field_a.rebase(1, 1);
    Fa<double, 1> oned_field = oned_field_a.rebase(1);
    [[maybe_unused]] lg l_use_field = 1;  // uninitialised logicals are .true. in the reference build
    if ((l_field_p != nullptr)) {
      l_use_field = (*l_field_p);
    } else {
      l_use_field = false;
    }
    if (l_use_field) {
      throw std::runtime_error("set_aer_mix_ratio: lines 397-435 not ported (not run in the reference cases)");
    } else {
      aer.mr_source(j) = ip_aersrc_classic_roff;
    }
  };
  auto set_mode_field = [&](Fa<double, 3> out_field_a, Fa<double, 3> full_field_a, Fa<double, 1> oned_field_a) -> void {
    Fa<double, 3> out_field = out_field_a.rebase(1, 1, 1);
    Fa<double, 3> full_field = full_field_a.rebase(1, 1, 1);
    Fa<double, 1> oned_field = oned_field_a.rebase(1);
    throw std::runtime_error("set_mode_field: lines 454-500 not ported (not run in the reference cases)");
  };
  auto set_mode_opt_prop = [&](Fa<double, 4> out_field_a, Fa<double, 4> full_field_a, Fa<double, 1> oned_field_a) -> void {
    Fa<double, 4> out_field = out_field_a.rebase(1, 1, 1, 1);
    Fa<double, 4> full_field = full_field_a.rebase(1, 1, 1, 1);
    Fa<double, 1> oned_field = oned_field_a.rebase(1);
    [[maybe_unused]] int band = uninit_value<int>();
    throw std::runtime_error("set_mode_opt_prop: lines 517-575 not ported (not run in the reference cases)");
  };
  allocate_aer(aer, dimen, spectrum);
  allocate_aer_prsc(aer, dimen, spectrum);
  if ((profile_list.p != nullptr)) {
    {
      const auto _l17 = fview(list);
      const auto _v16 = fview(profile_list.sec<1>(RG(1, n_profile, 1)));
      for (int _i9 = 1; _i9 <= _l17.ext[0]; ++_i9)
        _l17.at(_i9) = _v16.at(_i9);
    }
  } else {
    throw std::runtime_error("set_aer: lines 199-201 not ported (not run in the reference cases)");
  }
  layer_offset = 0;
  if ((l_invert_p != nullptr)) {
    if ((*l_invert_p)) {
      layer_offset = (n_layer + 1);
    }
  }
  if ((l_profile_last_p != nullptr)) {
    l_last = (*l_profile_last_p);
  } else {
    throw std::runtime_error("set_aer: lines 215-215 not ported (not run in the reference cases)");
  }
  if ((n_aer_layer_p != nullptr)) {
    throw std::runtime_error("set_aer: lines 220-220 not ported (not run in the reference cases)");
  } else if ((n_layer_stride_p != nullptr)) {
    stride_layer = (*n_layer_stride_p);
  } else {
    throw std::runtime_error("set_aer: lines 224-224 not ported (not run in the reference cases)");
  }
  if (control.l_aerosol) {
    set_aer_field(aer.mean_rel_humidity, mean_rel_humidity, mean_rel_humidity_1d);
    { const int _e18 = spectrum.aerosol.n_aerosol;
    for (j = 1; j <= _e18; ++j) {
      aer.mr_type_index(j) = j;
      { const auto _c19 = spectrum.aerosol.type_aerosol(j);
      if (_c19 == ip_water_soluble) {
        set_aer_mix_ratio(l_water_soluble_p, water_soluble, water_soluble_1d);
      }
      else if (_c19 == ip_dust_like) {
        set_aer_mix_ratio(l_dust_like_p, dust_like, dust_like_1d);
      }
      else if (_c19 == ip_oceanic) {
        set_aer_mix_ratio(l_oceanic_p, oceanic, oceanic_1d);
      }
      else if (_c19 == ip_soot) {
        set_aer_mix_ratio(l_soot_p, soot, soot_1d);
      }
      else if (_c19 == ip_ash) {
        throw std::runtime_error("set_aer: lines 246-246 not ported (not run in the reference cases)");
      }
      else if (_c19 == ip_sulphuric) {
        set_aer_mix_ratio(l_sulphuric_p, sulphuric, sulphuric_1d);
      }
      else if (_c19 == ip_ammonium_sulphate) {
        throw std::runtime_error("set_aer: lines 250-251 not ported (not run in the reference cases)");
      }
      else if (_c19 == ip_saharan_dust) {
        throw std::runtime_error("set_aer: lines 253-253 not ported (not run in the reference cases)");
      }
      else if (_c19 == ip_accum_sulphate) {
        set_aer_mix_ratio(l_accum_sulphate_p, accum_sulphate, accum_sulphate_1d);
      }
      else if (_c19 == ip_aitken_sulphate) {
        set_aer_mix_ratio(l_aitken_sulphate_p, aitken_sulphate, aitken_sulphate_1d);
      }
      else if (_c19 == ip_fresh_soot) {
        set_aer_mix_ratio(l_fresh_soot_p, fresh_soot, fresh_soot_1d);
      }
      else if (_c19 == ip_aged_soot) {
        set_aer_mix_ratio(l_aged_soot_p, aged_soot, aged_soot_1d);
      }
      else if (_c19 == ip_sodium_chloride) {
        throw std::runtime_error("set_aer: lines 265-266 not ported (not run in the reference cases)");
      }
      else if (_c19 == ip_seasalt_film) {
        set_aer_mix_ratio(l_seasalt_film_p, seasalt_film, seasalt_film_1d);
      }
      else if (_c19 == ip_seasalt_jet) {
        set_aer_mix_ratio(l_seasalt_jet_p, seasalt_jet, seasalt_jet_1d);
      }
      else if (_c19 == ip_dust_div1) {
        set_aer_mix_ratio(l_dust_div1_p, dust_div1, dust_div1_1d);
      }
      else if (_c19 == ip_dust_div2) {
        set_aer_mix_ratio(l_dust_div2_p, dust_div2, dust_div2_1d);
      }
      else if (_c19 == ip_dust_div3) {
        set_aer_mix_ratio(l_dust_div3_p, dust_div3, dust_div3_1d);
      }
      else if (_c19 == ip_dust_div4) {
        set_aer_mix_ratio(l_dust_div4_p, dust_div4, dust_div4_1d);
      }
      else if (_c19 == ip_dust_div5) {
        set_aer_mix_ratio(l_dust_div5_p, dust_div5, dust_div5_1d);
      }
      else if (_c19 == ip_dust_div6) {
        set_aer_mix_ratio(l_dust_div6_p, dust_div6, dust_div6_1d);
      }
      else if (_c19 == ip_biomass_1) {
        set_aer_mix_ratio(l_biomass_1_p, biomass_1, biomass_1_1d);
      }
      else if (_c19 == ip_biomass_2) {
        set_aer_mix_ratio(l_biomass_2_p, biomass_2, biomass_2_1d);
      }
      else if (_c19 == ip_biogenic) {
        set_aer_mix_ratio(l_biogenic_p, biogenic, biogenic_1d);
      }
      else if (_c19 == ip_ocff_fresh) {
        set_aer_mix_ratio(l_ocff_fresh_p, ocff_fresh, ocff_fresh_1d);
      }
      else if (_c19 == ip_ocff_aged) {
        set_aer_mix_ratio(l_ocff_aged_p, ocff_aged, ocff_aged_1d);
      }
      else if (_c19 == ip_delta) {
        set_aer_mix_ratio(l_delta_p, delta, delta_1d);
      }
      else if (_c19 == ip_murk) {
        throw std::runtime_error("set_aer: lines 296-296 not ported (not run in the reference cases)");
      }
      else if (_c19 == ip_nitrate) {
        set_aer_mix_ratio(l_nitrate_p, nitrate, nitrate_1d);
      }
      else if (_c19 == ip_twobindust_1) {
        set_aer_mix_ratio(l_twobindust_1_p, twobindust_1, twobindust_1_1d);
      }
      else if (_c19 == ip_twobindust_2) {
        set_aer_mix_ratio(l_twobindust_2_p, twobindust_2, twobindust_2_1d);
      }
      else {
        aer.mr_source(j) = ip_aersrc_classic_roff;
      }
      }
    } }
  }
  if (((n_aer_mode_p != nullptr) && control.l_aerosol_mode)) {
    throw std::runtime_error("set_aer: lines 311-311 not ported (not run in the reference cases)");
  } else {
    aer.n_mode = 0;
  }
  if ((aer.n_mode > 0)) {
    throw std::runtime_error("set_aer: lines 317-320 not ported (not run in the reference cases)");
  }
}

}  // namespace lfric::physics
