// socrates_set_bound (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/socrates_set_bound.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

// set_bound (socrates_set_bound.f90 lines 26-667)
void set_bound(strbound& bound, strctrl& control, strdim& dimen, strspecdata& spectrum, int n_profile, Fa<int, 1> profile_list_a, int* n_tile_p, Fa<double, 1> t_ground_a, Fa<double, 2> flux_ground_a, Fa<double, 1> flux_ground_1d_a, Fa<double, 1> cos_zenith_angle_a, Fa<double, 1> solar_irrad_a, Fa<double, 1> orog_corr_a, lg* l_grey_albedo_p, double* grey_albedo_p, Fa<double, 2> albedo_diff_a, Fa<double, 2> albedo_dir_a, Fa<double, 1> albedo_diff_1d_a, Fa<double, 1> albedo_dir_1d_a, Fa<double, 2> frac_tile_a, Fa<double, 2> t_tile_a, Fa<double, 3> flux_tile_a, Fa<double, 3> albedo_diff_tile_a, Fa<double, 3> albedo_dir_tile_a, Fa<double, 1> frac_tile_1d_a, Fa<double, 1> t_tile_1d_a, Fa<double, 1> flux_tile_1d_a, Fa<double, 1> albedo_diff_tile_1d_a, Fa<double, 1> albedo_dir_tile_1d_a, lg* l_profile_last_p, lg* l_debug_p, int* i_profile_debug_p) {
  using rad_pcf::ip_surf_alb_diff;
  using rad_pcf::ip_surf_alb_dir;
  Fa<int, 1> profile_list = profile_list_a.rebase(1);
  Fa<double, 1> t_ground = t_ground_a.rebase(1);
  Fa<double, 2> flux_ground = flux_ground_a.rebase(1, 1);
  Fa<double, 1> flux_ground_1d = flux_ground_1d_a.rebase(1);
  Fa<double, 1> cos_zenith_angle = cos_zenith_angle_a.rebase(1);
  Fa<double, 1> solar_irrad = solar_irrad_a.rebase(1);
  Fa<double, 1> orog_corr = orog_corr_a.rebase(1);
  Fa<double, 2> albedo_diff = albedo_diff_a.rebase(1, 1);
  Fa<double, 2> albedo_dir = albedo_dir_a.rebase(1, 1);
  Fa<double, 1> albedo_diff_1d = albedo_diff_1d_a.rebase(1);
  Fa<double, 1> albedo_dir_1d = albedo_dir_1d_a.rebase(1);
  Fa<double, 2> frac_tile = frac_tile_a.rebase(1, 1);
  Fa<double, 2> t_tile = t_tile_a.rebase(1, 1);
  Fa<double, 3> flux_tile = flux_tile_a.rebase(1, 1, 1);
  Fa<double, 3> albedo_diff_tile = albedo_diff_tile_a.rebase(1, 1, 1);
  Fa<double, 3> albedo_dir_tile = albedo_dir_tile_a.rebase(1, 1, 1);
  Fa<double, 1> frac_tile_1d = frac_tile_1d_a.rebase(1);
  Fa<double, 1> t_tile_1d = t_tile_1d_a.rebase(1);
  Fa<double, 1> flux_tile_1d = flux_tile_1d_a.rebase(1);
  Fa<double, 1> albedo_diff_tile_1d = albedo_diff_tile_1d_a.rebase(1);
  Fa<double, 1> albedo_dir_tile_1d = albedo_dir_tile_1d_a.rebase(1);
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ll = uninit_value<int>();
  [[maybe_unused]] int i_band = uninit_value<int>();
  [[maybe_unused]] int i_tile = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> list; list.allocate(1, n_profile);
  [[maybe_unused]] lg l_grey_alb = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_last = 1;  // uninitialised logicals are .true. in the reference build
  allocate_bound(bound, dimen, spectrum);
  if ((profile_list.p != nullptr)) {
    {
      const auto _l9 = fview(list);
      const auto _v8 = fview(profile_list.sec<1>(RG(1, n_profile, 1)));
      for (int _i1 = 1; _i1 <= _l9.ext[0]; ++_i1)
        _l9.at(_i1) = _v8.at(_i1);
    }
  } else {
    throw std::runtime_error("set_bound: lines 138-140 not ported (not run in the reference cases)");
  }
  if ((l_profile_last_p != nullptr)) {
    l_last = (*l_profile_last_p);
  } else {
    l_last = false;
  }
  if ((l_grey_albedo_p != nullptr)) {
    throw std::runtime_error("set_bound: lines 150-150 not ported (not run in the reference cases)");
  } else {
    l_grey_alb = false;
  }
  if ((l_grey_alb && (grey_albedo_p != nullptr))) {
    throw std::runtime_error("set_bound: lines 157-164 not ported (not run in the reference cases)");
  } else {
    if ((albedo_diff.p != nullptr)) {
      throw std::runtime_error("set_bound: lines 167-181 not ported (not run in the reference cases)");
    } else if ((albedo_diff_1d.p != nullptr)) {
      throw std::runtime_error("set_bound: lines 183-199 not ported (not run in the reference cases)");
    } else {
      { const int _e10 = spectrum.basic.n_band;
      for (i_band = 1; i_band <= _e10; ++i_band) {
        { const int _e11 = n_profile;
        for (l = 1; l <= _e11; ++l) {
          bound.rho_alb(l, ip_surf_alb_diff, i_band) = 0.0;
        } }
      } }
    }
    if ((albedo_dir.p != nullptr)) {
      throw std::runtime_error("set_bound: lines 208-222 not ported (not run in the reference cases)");
    } else if ((albedo_dir_1d.p != nullptr)) {
      throw std::runtime_error("set_bound: lines 224-240 not ported (not run in the reference cases)");
    } else {
      { const int _e12 = spectrum.basic.n_band;
      for (i_band = 1; i_band <= _e12; ++i_band) {
        { const int _e13 = n_profile;
        for (l = 1; l <= _e13; ++l) {
          bound.rho_alb(l, ip_surf_alb_dir, i_band) = 0.0;
        } }
      } }
    }
  }
  if ((t_ground.p != nullptr)) {
    throw std::runtime_error("set_bound: lines 252-254 not ported (not run in the reference cases)");
  } else {
    { const int _e14 = n_profile;
    for (l = 1; l <= _e14; ++l) {
      bound.t_ground(l) = 0.0;
    } }
  }
  if (control.l_flux_ground) {
    throw std::runtime_error("set_bound: lines 263-303 not ported (not run in the reference cases)");
  }
  bound.n_point_tile = 0;
  bound.n_tile = 1;
  if (((control.l_tile && (n_tile_p != nullptr)) && (((frac_tile.p != nullptr) || (frac_tile_1d.p != nullptr))))) {
    bound.n_tile = (*n_tile_p);
    bound.n_point_tile = n_profile;
    { const int _e15 = n_profile;
    for (l = 1; l <= _e15; ++l) {
      bound.list_tile(l) = l;
    } }
    if ((frac_tile.p != nullptr)) {
      throw std::runtime_error("set_bound: lines 320-332 not ported (not run in the reference cases)");
    } else {
      if (l_last) {
        { const int _e16 = (*n_tile_p);
        for (i_tile = 1; i_tile <= _e16; ++i_tile) {
          { const int _e17 = n_profile;
          for (l = 1; l <= _e17; ++l) {
            ll = (((*n_tile_p) * ((list(l) - 1))) + i_tile);
            bound.frac_tile(l, i_tile) = static_cast<double>(frac_tile_1d(ll));
          } }
        } }
      } else {
        throw std::runtime_error("set_bound: lines 342-347 not ported (not run in the reference cases)");
      }
    }
    if (((((albedo_diff_tile.p != nullptr) || (albedo_diff_tile_1d.p != nullptr))) && (!l_grey_alb))) {
      if ((albedo_diff_tile.p != nullptr)) {
        throw std::runtime_error("set_bound: lines 355-373 not ported (not run in the reference cases)");
      } else {
        if (l_last) {
          { const int _e18 = spectrum.basic.n_band;
          for (i_band = 1; i_band <= _e18; ++i_band) {
            { const int _e19 = (*n_tile_p);
            for (i_tile = 1; i_tile <= _e19; ++i_tile) {
              { const int _e20 = n_profile;
              for (l = 1; l <= _e20; ++l) {
                ll = ((((spectrum.basic.n_band * (*n_tile_p)) * ((list(l) - 1))) + ((*n_tile_p) * ((i_band - 1)))) + i_tile);
                bound.rho_alb_tile(l, ip_surf_alb_diff, i_tile, i_band) = static_cast<double>(albedo_diff_tile_1d(ll));
              } }
            } }
          } }
        } else {
          throw std::runtime_error("set_bound: lines 387-396 not ported (not run in the reference cases)");
        }
      }
      { const int _e21 = spectrum.basic.n_band;
      for (i_band = 1; i_band <= _e21; ++i_band) {
        { const int _e22 = n_profile;
        for (l = 1; l <= _e22; ++l) {
          bound.rho_alb(l, ip_surf_alb_diff, i_band) = 0.0;
        } }
        { const int _e23 = (*n_tile_p);
        for (i_tile = 1; i_tile <= _e23; ++i_tile) {
          { const int _e24 = n_profile;
          for (l = 1; l <= _e24; ++l) {
            bound.rho_alb(l, ip_surf_alb_diff, i_band) = (bound.rho_alb(l, ip_surf_alb_diff, i_band) + (bound.rho_alb_tile(l, ip_surf_alb_diff, i_tile, i_band) * bound.frac_tile(l, i_tile)));
          } }
        } }
      } }
    } else {
      throw std::runtime_error("set_bound: lines 415-422 not ported (not run in the reference cases)");
    }
    if (((((albedo_dir_tile.p != nullptr) || (albedo_dir_tile_1d.p != nullptr))) && (!l_grey_alb))) {
      if ((albedo_dir_tile.p != nullptr)) {
        throw std::runtime_error("set_bound: lines 429-447 not ported (not run in the reference cases)");
      } else {
        if (l_last) {
          { const int _e25 = spectrum.basic.n_band;
          for (i_band = 1; i_band <= _e25; ++i_band) {
            { const int _e26 = (*n_tile_p);
            for (i_tile = 1; i_tile <= _e26; ++i_tile) {
              { const int _e27 = n_profile;
              for (l = 1; l <= _e27; ++l) {
                ll = ((((spectrum.basic.n_band * (*n_tile_p)) * ((list(l) - 1))) + ((*n_tile_p) * ((i_band - 1)))) + i_tile);
                bound.rho_alb_tile(l, ip_surf_alb_dir, i_tile, i_band) = static_cast<double>(albedo_dir_tile_1d(ll));
              } }
            } }
          } }
        } else {
          throw std::runtime_error("set_bound: lines 461-470 not ported (not run in the reference cases)");
        }
      }
      { const int _e28 = spectrum.basic.n_band;
      for (i_band = 1; i_band <= _e28; ++i_band) {
        { const int _e29 = n_profile;
        for (l = 1; l <= _e29; ++l) {
          bound.rho_alb(l, ip_surf_alb_dir, i_band) = 0.0;
        } }
        { const int _e30 = (*n_tile_p);
        for (i_tile = 1; i_tile <= _e30; ++i_tile) {
          { const int _e31 = n_profile;
          for (l = 1; l <= _e31; ++l) {
            bound.rho_alb(l, ip_surf_alb_dir, i_band) = (bound.rho_alb(l, ip_surf_alb_dir, i_band) + (bound.rho_alb_tile(l, ip_surf_alb_dir, i_tile, i_band) * bound.frac_tile(l, i_tile)));
          } }
        } }
      } }
    } else {
      { const int _e32 = spectrum.basic.n_band;
      for (i_band = 1; i_band <= _e32; ++i_band) {
        { const int _e33 = (*n_tile_p);
        for (i_tile = 1; i_tile <= _e33; ++i_tile) {
          { const int _e34 = n_profile;
          for (l = 1; l <= _e34; ++l) {
            bound.rho_alb_tile(l, ip_surf_alb_dir, i_tile, i_band) = bound.rho_alb(l, ip_surf_alb_dir, i_band);
          } }
        } }
      } }
    }
    if ((t_tile.p != nullptr)) {
      throw std::runtime_error("set_bound: lines 501-513 not ported (not run in the reference cases)");
    } else if ((t_tile_1d.p != nullptr)) {
      if (l_last) {
        { const int _e35 = (*n_tile_p);
        for (i_tile = 1; i_tile <= _e35; ++i_tile) {
          { const int _e36 = n_profile;
          for (l = 1; l <= _e36; ++l) {
            ll = (((*n_tile_p) * ((list(l) - 1))) + i_tile);
            bound.t_tile(l, i_tile) = static_cast<double>(t_tile_1d(ll));
          } }
        } }
      } else {
        throw std::runtime_error("set_bound: lines 524-529 not ported (not run in the reference cases)");
      }
    } else {
      { const int _e37 = (*n_tile_p);
      for (i_tile = 1; i_tile <= _e37; ++i_tile) {
        { const int _e38 = n_profile;
        for (l = 1; l <= _e38; ++l) {
          bound.t_tile(l, i_tile) = bound.t_ground(l);
        } }
      } }
    }
    if ((flux_tile.p != nullptr)) {
      throw std::runtime_error("set_bound: lines 542-564 not ported (not run in the reference cases)");
    } else if ((flux_tile_1d.p != nullptr)) {
      throw std::runtime_error("set_bound: lines 566-592 not ported (not run in the reference cases)");
    } else {
      { const int _e39 = spectrum.basic.n_band;
      for (i_band = 1; i_band <= _e39; ++i_band) {
        { const int _e40 = (*n_tile_p);
        for (i_tile = 1; i_tile <= _e40; ++i_tile) {
          { const int _e41 = n_profile;
          for (l = 1; l <= _e41; ++l) {
            bound.flux_tile(l, i_tile, i_band) = 0.0;
          } }
        } }
      } }
    }
  }
  bound.n_brdf_basis_fnc = 1;
  bound.f_brdf(1, 0, 0, 0) = 4.0;
  if ((orog_corr.p != nullptr)) {
    { const int _e42 = n_profile;
    for (l = 1; l <= _e42; ++l) {
      bound.orog_corr(l) = fmax2(static_cast<double>(orog_corr(list(l))), std::numeric_limits<double>::epsilon());
    } }
  }
  if (((cos_zenith_angle.p != nullptr) && (solar_irrad.p != nullptr))) {
    { const int _e43 = n_profile;
    for (l = 1; l <= _e43; ++l) {
      if ((cos_zenith_angle(list(l)) > 0.0)) {
        bound.solar_irrad(l) = static_cast<double>(solar_irrad(list(l)));
        bound.zen_0(l) = (1.0 / static_cast<double>(cos_zenith_angle(list(l))));
      } else {
        throw std::runtime_error("set_bound: lines 628-629 not ported (not run in the reference cases)");
      }
    } }
  }
  if ((l_debug_p != nullptr)) {
    throw std::runtime_error("set_bound: lines 636-663 not ported (not run in the reference cases)");
  }
}

}  // namespace lfric::physics
