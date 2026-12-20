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
  using rad_pcf::ip_aersrc_classic_ron;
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
      if (l_last) {
        { const int _e1 = n_layer;
        for (i = 1; i <= _e1; ++i) {
          ii = std::abs((layer_offset - i));
          { const int _e2 = n_profile;
          for (l = 1; l <= _e2; ++l) {
            out_field(l, i) = static_cast<double>(full_field(ii, list(l)));
          } }
        } }
      } else {
        { const int _e3 = n_layer;
        for (i = 1; i <= _e3; ++i) {
          ii = std::abs((layer_offset - i));
          { const int _e4 = n_profile;
          for (l = 1; l <= _e4; ++l) {
            out_field(l, i) = static_cast<double>(full_field(list(l), ii));
          } }
        } }
      }
    } else if ((oned_field.p != nullptr)) {
      if (l_last) {
        { const int _e5 = n_layer;
        for (i = 1; i <= _e5; ++i) {
          ii = std::abs((layer_offset - i));
          { const int _e6 = n_profile;
          for (l = 1; l <= _e6; ++l) {
            ll = ((stride_layer * ((list(l) - 1))) + ii);
            out_field(l, i) = static_cast<double>(oned_field(ll));
          } }
        } }
      } else {
        { const int _e7 = n_layer;
        for (i = 1; i <= _e7; ++i) {
          ii = std::abs((layer_offset - i));
          { const int _e8 = n_profile;
          for (l = 1; l <= _e8; ++l) {
            ll = ((n_profile * ((ii - 1))) + list(l));
            out_field(l, i) = static_cast<double>(oned_field(ll));
          } }
        } }
      }
    } else {
      {
        const auto _l16 = fview(out_field);
        for (int _i10 = 1; _i10 <= _l16.ext[1]; ++_i10)
          for (int _i9 = 1; _i9 <= _l16.ext[0]; ++_i9)
            _l16.at(_i9, _i10) = 0.0;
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
      aer.mr_source(j) = ip_aersrc_classic_ron;
      if ((full_field.p != nullptr)) {
        if (l_last) {
          { const int _e17 = n_layer;
          for (i = 1; i <= _e17; ++i) {
            ii = std::abs((layer_offset - i));
            { const int _e18 = n_profile;
            for (l = 1; l <= _e18; ++l) {
              aer.mix_ratio(l, i, j) = static_cast<double>(full_field(ii, list(l)));
            } }
          } }
        } else {
          { const int _e19 = n_layer;
          for (i = 1; i <= _e19; ++i) {
            ii = std::abs((layer_offset - i));
            { const int _e20 = n_profile;
            for (l = 1; l <= _e20; ++l) {
              aer.mix_ratio(l, i, j) = static_cast<double>(full_field(list(l), ii));
            } }
          } }
        }
      } else if ((oned_field.p != nullptr)) {
        if (l_last) {
          { const int _e21 = n_layer;
          for (i = 1; i <= _e21; ++i) {
            ii = std::abs((layer_offset - i));
            { const int _e22 = n_profile;
            for (l = 1; l <= _e22; ++l) {
              ll = ((stride_layer * ((list(l) - 1))) + ii);
              aer.mix_ratio(l, i, j) = static_cast<double>(oned_field(ll));
            } }
          } }
        } else {
          { const int _e23 = n_layer;
          for (i = 1; i <= _e23; ++i) {
            ii = std::abs((layer_offset - i));
            { const int _e24 = n_profile;
            for (l = 1; l <= _e24; ++l) {
              ll = ((n_profile * ((ii - 1))) + list(l));
              aer.mix_ratio(l, i, j) = static_cast<double>(oned_field(ll));
            } }
          } }
        }
      } else {
        aer.mr_source(j) = ip_aersrc_classic_roff;
      }
    } else {
      aer.mr_source(j) = ip_aersrc_classic_roff;
    }
  };
  auto set_mode_field = [&](Fa<double, 3> out_field_a, Fa<double, 3> full_field_a, Fa<double, 1> oned_field_a) -> void {
    Fa<double, 3> out_field = out_field_a.rebase(1, 1, 1);
    Fa<double, 3> full_field = full_field_a.rebase(1, 1, 1);
    Fa<double, 1> oned_field = oned_field_a.rebase(1);
    if ((full_field.p != nullptr)) {
      if (l_last) {
        { const int _e25 = aer.n_mode;
        for (j = 1; j <= _e25; ++j) {
          { const int _e26 = n_layer;
          for (i = 1; i <= _e26; ++i) {
            ii = std::abs((layer_offset - i));
            { const int _e27 = n_profile;
            for (l = 1; l <= _e27; ++l) {
              out_field(l, i, j) = static_cast<double>(full_field(ii, j, list(l)));
            } }
          } }
        } }
      } else {
        { const int _e28 = aer.n_mode;
        for (j = 1; j <= _e28; ++j) {
          { const int _e29 = n_layer;
          for (i = 1; i <= _e29; ++i) {
            ii = std::abs((layer_offset - i));
            { const int _e30 = n_profile;
            for (l = 1; l <= _e30; ++l) {
              out_field(l, i, j) = static_cast<double>(full_field(list(l), ii, j));
            } }
          } }
        } }
      }
    } else if ((oned_field.p != nullptr)) {
      if (l_last) {
        { const int _e31 = aer.n_mode;
        for (j = 1; j <= _e31; ++j) {
          { const int _e32 = n_layer;
          for (i = 1; i <= _e32; ++i) {
            ii = std::abs((layer_offset - i));
            { const int _e33 = n_profile;
            for (l = 1; l <= _e33; ++l) {
              ll = ((((aer.n_mode * stride_layer) * ((list(l) - 1))) + (stride_layer * ((j - 1)))) + ii);
              out_field(l, i, j) = static_cast<double>(oned_field(ll));
            } }
          } }
        } }
      } else {
        { const int _e34 = aer.n_mode;
        for (j = 1; j <= _e34; ++j) {
          { const int _e35 = n_layer;
          for (i = 1; i <= _e35; ++i) {
            ii = std::abs((layer_offset - i));
            { const int _e36 = n_profile;
            for (l = 1; l <= _e36; ++l) {
              ll = ((((n_profile * stride_layer) * ((j - 1))) + (n_profile * ((ii - 1)))) + list(l));
              out_field(l, i, j) = static_cast<double>(oned_field(ll));
            } }
          } }
        } }
      }
    } else {
      {
        const auto _l44 = fview(out_field);
        for (int _i39 = 1; _i39 <= _l44.ext[2]; ++_i39)
          for (int _i38 = 1; _i38 <= _l44.ext[1]; ++_i38)
            for (int _i37 = 1; _i37 <= _l44.ext[0]; ++_i37)
              _l44.at(_i37, _i38, _i39) = 0.0;
      }
    }
  };
  auto set_mode_opt_prop = [&](Fa<double, 4> out_field_a, Fa<double, 4> full_field_a, Fa<double, 1> oned_field_a) -> void {
    Fa<double, 4> out_field = out_field_a.rebase(1, 1, 1, 1);
    Fa<double, 4> full_field = full_field_a.rebase(1, 1, 1, 1);
    Fa<double, 1> oned_field = oned_field_a.rebase(1);
    [[maybe_unused]] int band = uninit_value<int>();
    if ((full_field.p != nullptr)) {
      if (l_last) {
        { const int _e45 = control.last_band;
        for (band = control.first_band; band <= _e45; ++band) {
          { const int _e46 = aer.n_mode;
          for (j = 1; j <= _e46; ++j) {
            { const int _e47 = n_layer;
            for (i = 1; i <= _e47; ++i) {
              ii = std::abs((layer_offset - i));
              { const int _e48 = n_profile;
              for (l = 1; l <= _e48; ++l) {
                out_field(l, i, j, band) = static_cast<double>(full_field(ii, j, band, list(l)));
              } }
            } }
          } }
        } }
      } else {
        { const int _e49 = control.last_band;
        for (band = control.first_band; band <= _e49; ++band) {
          { const int _e50 = aer.n_mode;
          for (j = 1; j <= _e50; ++j) {
            { const int _e51 = n_layer;
            for (i = 1; i <= _e51; ++i) {
              ii = std::abs((layer_offset - i));
              { const int _e52 = n_profile;
              for (l = 1; l <= _e52; ++l) {
                out_field(l, i, j, band) = static_cast<double>(full_field(list(l), ii, j, band));
              } }
            } }
          } }
        } }
      }
    } else if ((oned_field.p != nullptr)) {
      if (l_last) {
        { const int _e53 = control.last_band;
        for (band = control.first_band; band <= _e53; ++band) {
          { const int _e54 = aer.n_mode;
          for (j = 1; j <= _e54; ++j) {
            { const int _e55 = n_layer;
            for (i = 1; i <= _e55; ++i) {
              ii = std::abs((layer_offset - i));
              { const int _e56 = n_profile;
              for (l = 1; l <= _e56; ++l) {
                ll = ((((((spectrum.basic.n_band * aer.n_mode) * stride_layer) * ((list(l) - 1))) + ((aer.n_mode * stride_layer) * ((band - 1)))) + (stride_layer * ((j - 1)))) + ii);
                out_field(l, i, j, band) = static_cast<double>(oned_field(ll));
              } }
            } }
          } }
        } }
      } else {
        { const int _e57 = control.last_band;
        for (band = control.first_band; band <= _e57; ++band) {
          { const int _e58 = aer.n_mode;
          for (j = 1; j <= _e58; ++j) {
            { const int _e59 = n_layer;
            for (i = 1; i <= _e59; ++i) {
              ii = std::abs((layer_offset - i));
              { const int _e60 = n_profile;
              for (l = 1; l <= _e60; ++l) {
                ll = ((((((aer.n_mode * stride_layer) * n_profile) * ((band - 1))) + ((stride_layer * n_profile) * ((j - 1)))) + (n_profile * ((ii - 1)))) + list(l));
                out_field(l, i, j, band) = static_cast<double>(oned_field(ll));
              } }
            } }
          } }
        } }
      }
    } else {
      {
        const auto _l68 = fview(out_field);
        for (int _i64 = 1; _i64 <= _l68.ext[3]; ++_i64)
          for (int _i63 = 1; _i63 <= _l68.ext[2]; ++_i63)
            for (int _i62 = 1; _i62 <= _l68.ext[1]; ++_i62)
              for (int _i61 = 1; _i61 <= _l68.ext[0]; ++_i61)
                _l68.at(_i61, _i62, _i63, _i64) = 0.0;
      }
    }
  };
  allocate_aer(aer, dimen, spectrum);
  allocate_aer_prsc(aer, dimen, spectrum);
  if ((profile_list.p != nullptr)) {
    {
      const auto _l77 = fview(list);
      const auto _v76 = fview(profile_list.sec<1>(RG(1, n_profile, 1)));
      for (int _i69 = 1; _i69 <= _l77.ext[0]; ++_i69)
        _l77.at(_i69) = _v76.at(_i69);
    }
  } else {
    { const int _e78 = n_profile;
    for (l = 1; l <= _e78; ++l) {
      list(l) = l;
    } }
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
    l_last = false;
  }
  if ((n_aer_layer_p != nullptr)) {
    stride_layer = (*n_aer_layer_p);
  } else if ((n_layer_stride_p != nullptr)) {
    stride_layer = (*n_layer_stride_p);
  } else {
    stride_layer = n_layer;
  }
  if (control.l_aerosol) {
    set_aer_field(aer.mean_rel_humidity, mean_rel_humidity, mean_rel_humidity_1d);
    { const int _e79 = spectrum.aerosol.n_aerosol;
    for (j = 1; j <= _e79; ++j) {
      aer.mr_type_index(j) = j;
      { const auto _c80 = spectrum.aerosol.type_aerosol(j);
      if (_c80 == ip_water_soluble) {
        set_aer_mix_ratio(l_water_soluble_p, water_soluble, water_soluble_1d);
      }
      else if (_c80 == ip_dust_like) {
        set_aer_mix_ratio(l_dust_like_p, dust_like, dust_like_1d);
      }
      else if (_c80 == ip_oceanic) {
        set_aer_mix_ratio(l_oceanic_p, oceanic, oceanic_1d);
      }
      else if (_c80 == ip_soot) {
        set_aer_mix_ratio(l_soot_p, soot, soot_1d);
      }
      else if (_c80 == ip_ash) {
        set_aer_mix_ratio(l_ash_p, ash, ash_1d);
      }
      else if (_c80 == ip_sulphuric) {
        set_aer_mix_ratio(l_sulphuric_p, sulphuric, sulphuric_1d);
      }
      else if (_c80 == ip_ammonium_sulphate) {
        set_aer_mix_ratio(l_ammonium_sulphate_p, ammonium_sulphate, ammonium_sulphate_1d);
      }
      else if (_c80 == ip_saharan_dust) {
        set_aer_mix_ratio(l_saharan_dust_p, saharan_dust, saharan_dust_1d);
      }
      else if (_c80 == ip_accum_sulphate) {
        set_aer_mix_ratio(l_accum_sulphate_p, accum_sulphate, accum_sulphate_1d);
      }
      else if (_c80 == ip_aitken_sulphate) {
        set_aer_mix_ratio(l_aitken_sulphate_p, aitken_sulphate, aitken_sulphate_1d);
      }
      else if (_c80 == ip_fresh_soot) {
        set_aer_mix_ratio(l_fresh_soot_p, fresh_soot, fresh_soot_1d);
      }
      else if (_c80 == ip_aged_soot) {
        set_aer_mix_ratio(l_aged_soot_p, aged_soot, aged_soot_1d);
      }
      else if (_c80 == ip_sodium_chloride) {
        set_aer_mix_ratio(l_sodium_chloride_p, sodium_chloride, sodium_chloride_1d);
      }
      else if (_c80 == ip_seasalt_film) {
        set_aer_mix_ratio(l_seasalt_film_p, seasalt_film, seasalt_film_1d);
      }
      else if (_c80 == ip_seasalt_jet) {
        set_aer_mix_ratio(l_seasalt_jet_p, seasalt_jet, seasalt_jet_1d);
      }
      else if (_c80 == ip_dust_div1) {
        set_aer_mix_ratio(l_dust_div1_p, dust_div1, dust_div1_1d);
      }
      else if (_c80 == ip_dust_div2) {
        set_aer_mix_ratio(l_dust_div2_p, dust_div2, dust_div2_1d);
      }
      else if (_c80 == ip_dust_div3) {
        set_aer_mix_ratio(l_dust_div3_p, dust_div3, dust_div3_1d);
      }
      else if (_c80 == ip_dust_div4) {
        set_aer_mix_ratio(l_dust_div4_p, dust_div4, dust_div4_1d);
      }
      else if (_c80 == ip_dust_div5) {
        set_aer_mix_ratio(l_dust_div5_p, dust_div5, dust_div5_1d);
      }
      else if (_c80 == ip_dust_div6) {
        set_aer_mix_ratio(l_dust_div6_p, dust_div6, dust_div6_1d);
      }
      else if (_c80 == ip_biomass_1) {
        set_aer_mix_ratio(l_biomass_1_p, biomass_1, biomass_1_1d);
      }
      else if (_c80 == ip_biomass_2) {
        set_aer_mix_ratio(l_biomass_2_p, biomass_2, biomass_2_1d);
      }
      else if (_c80 == ip_biogenic) {
        set_aer_mix_ratio(l_biogenic_p, biogenic, biogenic_1d);
      }
      else if (_c80 == ip_ocff_fresh) {
        set_aer_mix_ratio(l_ocff_fresh_p, ocff_fresh, ocff_fresh_1d);
      }
      else if (_c80 == ip_ocff_aged) {
        set_aer_mix_ratio(l_ocff_aged_p, ocff_aged, ocff_aged_1d);
      }
      else if (_c80 == ip_delta) {
        set_aer_mix_ratio(l_delta_p, delta, delta_1d);
      }
      else if (_c80 == ip_murk) {
        set_aer_mix_ratio(l_murk_p, murk, murk_1d);
      }
      else if (_c80 == ip_nitrate) {
        set_aer_mix_ratio(l_nitrate_p, nitrate, nitrate_1d);
      }
      else if (_c80 == ip_twobindust_1) {
        set_aer_mix_ratio(l_twobindust_1_p, twobindust_1, twobindust_1_1d);
      }
      else if (_c80 == ip_twobindust_2) {
        set_aer_mix_ratio(l_twobindust_2_p, twobindust_2, twobindust_2_1d);
      }
      else {
        aer.mr_source(j) = ip_aersrc_classic_roff;
      }
      }
    } }
  }
  if (((n_aer_mode_p != nullptr) && control.l_aerosol_mode)) {
    aer.n_mode = (*n_aer_mode_p);
  } else {
    aer.n_mode = 0;
  }
  if ((aer.n_mode > 0)) {
    set_mode_field(aer.mode_mix_ratio, aer_mix_ratio, aer_mix_ratio_1d);
    set_mode_opt_prop(aer.mode_absorption, aer_absorption, aer_absorption_1d);
    set_mode_opt_prop(aer.mode_scattering, aer_scattering, aer_scattering_1d);
    set_mode_opt_prop(aer.mode_asymmetry, aer_asymmetry, aer_asymmetry_1d);
  }
}

}  // namespace lfric::physics
