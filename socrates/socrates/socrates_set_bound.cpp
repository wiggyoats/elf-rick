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
    { const int _e10 = n_profile;
    for (l = 1; l <= _e10; ++l) {
      list(l) = l;
    } }
  }
  if ((l_profile_last_p != nullptr)) {
    l_last = (*l_profile_last_p);
  } else {
    l_last = false;
  }
  if ((l_grey_albedo_p != nullptr)) {
    l_grey_alb = (*l_grey_albedo_p);
  } else {
    l_grey_alb = false;
  }
  if ((l_grey_alb && (grey_albedo_p != nullptr))) {
    { const int _e11 = spectrum.basic.n_band;
    for (i_band = 1; i_band <= _e11; ++i_band) {
      { const int _e12 = n_profile;
      for (l = 1; l <= _e12; ++l) {
        bound.rho_alb(l, ip_surf_alb_diff, i_band) = static_cast<double>((*grey_albedo_p));
      } }
      { const int _e13 = n_profile;
      for (l = 1; l <= _e13; ++l) {
        bound.rho_alb(l, ip_surf_alb_dir, i_band) = static_cast<double>((*grey_albedo_p));
      } }
    } }
  } else {
    if ((albedo_diff.p != nullptr)) {
      if (l_last) {
        { const int _e14 = spectrum.basic.n_band;
        for (i_band = 1; i_band <= _e14; ++i_band) {
          { const int _e15 = n_profile;
          for (l = 1; l <= _e15; ++l) {
            bound.rho_alb(l, ip_surf_alb_diff, i_band) = static_cast<double>(albedo_diff(i_band, list(l)));
          } }
        } }
      } else {
        { const int _e16 = spectrum.basic.n_band;
        for (i_band = 1; i_band <= _e16; ++i_band) {
          { const int _e17 = n_profile;
          for (l = 1; l <= _e17; ++l) {
            bound.rho_alb(l, ip_surf_alb_diff, i_band) = static_cast<double>(albedo_diff(list(l), i_band));
          } }
        } }
      }
    } else if ((albedo_diff_1d.p != nullptr)) {
      if (l_last) {
        { const int _e18 = spectrum.basic.n_band;
        for (i_band = 1; i_band <= _e18; ++i_band) {
          { const int _e19 = n_profile;
          for (l = 1; l <= _e19; ++l) {
            ll = ((spectrum.basic.n_band * ((list(l) - 1))) + i_band);
            bound.rho_alb(l, ip_surf_alb_diff, i_band) = static_cast<double>(albedo_diff_1d(ll));
          } }
        } }
      } else {
        { const int _e20 = spectrum.basic.n_band;
        for (i_band = 1; i_band <= _e20; ++i_band) {
          { const int _e21 = n_profile;
          for (l = 1; l <= _e21; ++l) {
            ll = ((n_profile * ((i_band - 1))) + list(l));
            bound.rho_alb(l, ip_surf_alb_diff, i_band) = static_cast<double>(albedo_diff_1d(ll));
          } }
        } }
      }
    } else {
      { const int _e22 = spectrum.basic.n_band;
      for (i_band = 1; i_band <= _e22; ++i_band) {
        { const int _e23 = n_profile;
        for (l = 1; l <= _e23; ++l) {
          bound.rho_alb(l, ip_surf_alb_diff, i_band) = 0.0;
        } }
      } }
    }
    if ((albedo_dir.p != nullptr)) {
      if (l_last) {
        { const int _e24 = spectrum.basic.n_band;
        for (i_band = 1; i_band <= _e24; ++i_band) {
          { const int _e25 = n_profile;
          for (l = 1; l <= _e25; ++l) {
            bound.rho_alb(l, ip_surf_alb_dir, i_band) = static_cast<double>(albedo_dir(i_band, list(l)));
          } }
        } }
      } else {
        { const int _e26 = spectrum.basic.n_band;
        for (i_band = 1; i_band <= _e26; ++i_band) {
          { const int _e27 = n_profile;
          for (l = 1; l <= _e27; ++l) {
            bound.rho_alb(l, ip_surf_alb_dir, i_band) = static_cast<double>(albedo_dir(list(l), i_band));
          } }
        } }
      }
    } else if ((albedo_dir_1d.p != nullptr)) {
      if (l_last) {
        { const int _e28 = spectrum.basic.n_band;
        for (i_band = 1; i_band <= _e28; ++i_band) {
          { const int _e29 = n_profile;
          for (l = 1; l <= _e29; ++l) {
            ll = ((spectrum.basic.n_band * ((list(l) - 1))) + i_band);
            bound.rho_alb(l, ip_surf_alb_dir, i_band) = static_cast<double>(albedo_dir_1d(ll));
          } }
        } }
      } else {
        { const int _e30 = spectrum.basic.n_band;
        for (i_band = 1; i_band <= _e30; ++i_band) {
          { const int _e31 = n_profile;
          for (l = 1; l <= _e31; ++l) {
            ll = ((n_profile * ((i_band - 1))) + list(l));
            bound.rho_alb(l, ip_surf_alb_dir, i_band) = static_cast<double>(albedo_dir_1d(ll));
          } }
        } }
      }
    } else {
      { const int _e32 = spectrum.basic.n_band;
      for (i_band = 1; i_band <= _e32; ++i_band) {
        { const int _e33 = n_profile;
        for (l = 1; l <= _e33; ++l) {
          bound.rho_alb(l, ip_surf_alb_dir, i_band) = 0.0;
        } }
      } }
    }
  }
  if ((t_ground.p != nullptr)) {
    { const int _e34 = n_profile;
    for (l = 1; l <= _e34; ++l) {
      bound.t_ground(l) = static_cast<double>(t_ground(list(l)));
    } }
  } else {
    { const int _e35 = n_profile;
    for (l = 1; l <= _e35; ++l) {
      bound.t_ground(l) = 0.0;
    } }
  }
  if (control.l_flux_ground) {
    if ((flux_ground.p != nullptr)) {
      if (l_last) {
        { const int _e36 = spectrum.basic.n_band;
        for (i_band = 1; i_band <= _e36; ++i_band) {
          { const int _e37 = n_profile;
          for (l = 1; l <= _e37; ++l) {
            bound.flux_ground(l, i_band) = static_cast<double>(flux_ground(i_band, list(l)));
          } }
        } }
      } else {
        { const int _e38 = spectrum.basic.n_band;
        for (i_band = 1; i_band <= _e38; ++i_band) {
          { const int _e39 = n_profile;
          for (l = 1; l <= _e39; ++l) {
            bound.flux_ground(l, i_band) = static_cast<double>(flux_ground(list(l), i_band));
          } }
        } }
      }
    } else if ((flux_ground_1d.p != nullptr)) {
      if (l_last) {
        { const int _e40 = spectrum.basic.n_band;
        for (i_band = 1; i_band <= _e40; ++i_band) {
          { const int _e41 = n_profile;
          for (l = 1; l <= _e41; ++l) {
            ll = ((spectrum.basic.n_band * ((list(l) - 1))) + i_band);
            bound.flux_ground(l, i_band) = static_cast<double>(flux_ground_1d(ll));
          } }
        } }
      } else {
        { const int _e42 = spectrum.basic.n_band;
        for (i_band = 1; i_band <= _e42; ++i_band) {
          { const int _e43 = n_profile;
          for (l = 1; l <= _e43; ++l) {
            ll = ((n_profile * ((i_band - 1))) + list(l));
            bound.flux_ground(l, i_band) = static_cast<double>(flux_ground_1d(ll));
          } }
        } }
      }
    } else {
      { const int _e44 = spectrum.basic.n_band;
      for (i_band = 1; i_band <= _e44; ++i_band) {
        { const int _e45 = n_profile;
        for (l = 1; l <= _e45; ++l) {
          bound.flux_ground(l, i_band) = 0.0;
        } }
      } }
    }
  }
  bound.n_point_tile = 0;
  bound.n_tile = 1;
  if (((control.l_tile && (n_tile_p != nullptr)) && (((frac_tile.p != nullptr) || (frac_tile_1d.p != nullptr))))) {
    bound.n_tile = (*n_tile_p);
    bound.n_point_tile = n_profile;
    { const int _e46 = n_profile;
    for (l = 1; l <= _e46; ++l) {
      bound.list_tile(l) = l;
    } }
    if ((frac_tile.p != nullptr)) {
      if (l_last) {
        { const int _e47 = (*n_tile_p);
        for (i_tile = 1; i_tile <= _e47; ++i_tile) {
          { const int _e48 = n_profile;
          for (l = 1; l <= _e48; ++l) {
            bound.frac_tile(l, i_tile) = static_cast<double>(frac_tile(i_tile, list(l)));
          } }
        } }
      } else {
        { const int _e49 = (*n_tile_p);
        for (i_tile = 1; i_tile <= _e49; ++i_tile) {
          { const int _e50 = n_profile;
          for (l = 1; l <= _e50; ++l) {
            bound.frac_tile(l, i_tile) = static_cast<double>(frac_tile(list(l), i_tile));
          } }
        } }
      }
    } else {
      if (l_last) {
        { const int _e51 = (*n_tile_p);
        for (i_tile = 1; i_tile <= _e51; ++i_tile) {
          { const int _e52 = n_profile;
          for (l = 1; l <= _e52; ++l) {
            ll = (((*n_tile_p) * ((list(l) - 1))) + i_tile);
            bound.frac_tile(l, i_tile) = static_cast<double>(frac_tile_1d(ll));
          } }
        } }
      } else {
        { const int _e53 = (*n_tile_p);
        for (i_tile = 1; i_tile <= _e53; ++i_tile) {
          { const int _e54 = n_profile;
          for (l = 1; l <= _e54; ++l) {
            ll = ((n_profile * ((i_tile - 1))) + list(l));
            bound.frac_tile(l, i_tile) = static_cast<double>(frac_tile_1d(ll));
          } }
        } }
      }
    }
    if (((((albedo_diff_tile.p != nullptr) || (albedo_diff_tile_1d.p != nullptr))) && (!l_grey_alb))) {
      if ((albedo_diff_tile.p != nullptr)) {
        if (l_last) {
          { const int _e55 = spectrum.basic.n_band;
          for (i_band = 1; i_band <= _e55; ++i_band) {
            { const int _e56 = (*n_tile_p);
            for (i_tile = 1; i_tile <= _e56; ++i_tile) {
              { const int _e57 = n_profile;
              for (l = 1; l <= _e57; ++l) {
                bound.rho_alb_tile(l, ip_surf_alb_diff, i_tile, i_band) = static_cast<double>(albedo_diff_tile(i_tile, i_band, list(l)));
              } }
            } }
          } }
        } else {
          { const int _e58 = spectrum.basic.n_band;
          for (i_band = 1; i_band <= _e58; ++i_band) {
            { const int _e59 = (*n_tile_p);
            for (i_tile = 1; i_tile <= _e59; ++i_tile) {
              { const int _e60 = n_profile;
              for (l = 1; l <= _e60; ++l) {
                bound.rho_alb_tile(l, ip_surf_alb_diff, i_tile, i_band) = static_cast<double>(albedo_diff_tile(list(l), i_tile, i_band));
              } }
            } }
          } }
        }
      } else {
        if (l_last) {
          { const int _e61 = spectrum.basic.n_band;
          for (i_band = 1; i_band <= _e61; ++i_band) {
            { const int _e62 = (*n_tile_p);
            for (i_tile = 1; i_tile <= _e62; ++i_tile) {
              { const int _e63 = n_profile;
              for (l = 1; l <= _e63; ++l) {
                ll = ((((spectrum.basic.n_band * (*n_tile_p)) * ((list(l) - 1))) + ((*n_tile_p) * ((i_band - 1)))) + i_tile);
                bound.rho_alb_tile(l, ip_surf_alb_diff, i_tile, i_band) = static_cast<double>(albedo_diff_tile_1d(ll));
              } }
            } }
          } }
        } else {
          { const int _e64 = spectrum.basic.n_band;
          for (i_band = 1; i_band <= _e64; ++i_band) {
            { const int _e65 = (*n_tile_p);
            for (i_tile = 1; i_tile <= _e65; ++i_tile) {
              { const int _e66 = n_profile;
              for (l = 1; l <= _e66; ++l) {
                ll = ((((n_profile * (*n_tile_p)) * ((i_band - 1))) + (n_profile * ((i_tile - 1)))) + list(l));
                bound.rho_alb_tile(l, ip_surf_alb_diff, i_tile, i_band) = static_cast<double>(albedo_diff_tile_1d(ll));
              } }
            } }
          } }
        }
      }
      { const int _e67 = spectrum.basic.n_band;
      for (i_band = 1; i_band <= _e67; ++i_band) {
        { const int _e68 = n_profile;
        for (l = 1; l <= _e68; ++l) {
          bound.rho_alb(l, ip_surf_alb_diff, i_band) = 0.0;
        } }
        { const int _e69 = (*n_tile_p);
        for (i_tile = 1; i_tile <= _e69; ++i_tile) {
          { const int _e70 = n_profile;
          for (l = 1; l <= _e70; ++l) {
            bound.rho_alb(l, ip_surf_alb_diff, i_band) = (bound.rho_alb(l, ip_surf_alb_diff, i_band) + (bound.rho_alb_tile(l, ip_surf_alb_diff, i_tile, i_band) * bound.frac_tile(l, i_tile)));
          } }
        } }
      } }
    } else {
      { const int _e71 = spectrum.basic.n_band;
      for (i_band = 1; i_band <= _e71; ++i_band) {
        { const int _e72 = (*n_tile_p);
        for (i_tile = 1; i_tile <= _e72; ++i_tile) {
          { const int _e73 = n_profile;
          for (l = 1; l <= _e73; ++l) {
            bound.rho_alb_tile(l, ip_surf_alb_diff, i_tile, i_band) = bound.rho_alb(l, ip_surf_alb_diff, i_band);
          } }
        } }
      } }
    }
    if (((((albedo_dir_tile.p != nullptr) || (albedo_dir_tile_1d.p != nullptr))) && (!l_grey_alb))) {
      if ((albedo_dir_tile.p != nullptr)) {
        if (l_last) {
          { const int _e74 = spectrum.basic.n_band;
          for (i_band = 1; i_band <= _e74; ++i_band) {
            { const int _e75 = (*n_tile_p);
            for (i_tile = 1; i_tile <= _e75; ++i_tile) {
              { const int _e76 = n_profile;
              for (l = 1; l <= _e76; ++l) {
                bound.rho_alb_tile(l, ip_surf_alb_dir, i_tile, i_band) = static_cast<double>(albedo_dir_tile(i_tile, i_band, list(l)));
              } }
            } }
          } }
        } else {
          { const int _e77 = spectrum.basic.n_band;
          for (i_band = 1; i_band <= _e77; ++i_band) {
            { const int _e78 = (*n_tile_p);
            for (i_tile = 1; i_tile <= _e78; ++i_tile) {
              { const int _e79 = n_profile;
              for (l = 1; l <= _e79; ++l) {
                bound.rho_alb_tile(l, ip_surf_alb_dir, i_tile, i_band) = static_cast<double>(albedo_dir_tile(list(l), i_tile, i_band));
              } }
            } }
          } }
        }
      } else {
        if (l_last) {
          { const int _e80 = spectrum.basic.n_band;
          for (i_band = 1; i_band <= _e80; ++i_band) {
            { const int _e81 = (*n_tile_p);
            for (i_tile = 1; i_tile <= _e81; ++i_tile) {
              { const int _e82 = n_profile;
              for (l = 1; l <= _e82; ++l) {
                ll = ((((spectrum.basic.n_band * (*n_tile_p)) * ((list(l) - 1))) + ((*n_tile_p) * ((i_band - 1)))) + i_tile);
                bound.rho_alb_tile(l, ip_surf_alb_dir, i_tile, i_band) = static_cast<double>(albedo_dir_tile_1d(ll));
              } }
            } }
          } }
        } else {
          { const int _e83 = spectrum.basic.n_band;
          for (i_band = 1; i_band <= _e83; ++i_band) {
            { const int _e84 = (*n_tile_p);
            for (i_tile = 1; i_tile <= _e84; ++i_tile) {
              { const int _e85 = n_profile;
              for (l = 1; l <= _e85; ++l) {
                ll = ((((n_profile * (*n_tile_p)) * ((i_band - 1))) + (n_profile * ((i_tile - 1)))) + list(l));
                bound.rho_alb_tile(l, ip_surf_alb_dir, i_tile, i_band) = static_cast<double>(albedo_dir_tile_1d(ll));
              } }
            } }
          } }
        }
      }
      { const int _e86 = spectrum.basic.n_band;
      for (i_band = 1; i_band <= _e86; ++i_band) {
        { const int _e87 = n_profile;
        for (l = 1; l <= _e87; ++l) {
          bound.rho_alb(l, ip_surf_alb_dir, i_band) = 0.0;
        } }
        { const int _e88 = (*n_tile_p);
        for (i_tile = 1; i_tile <= _e88; ++i_tile) {
          { const int _e89 = n_profile;
          for (l = 1; l <= _e89; ++l) {
            bound.rho_alb(l, ip_surf_alb_dir, i_band) = (bound.rho_alb(l, ip_surf_alb_dir, i_band) + (bound.rho_alb_tile(l, ip_surf_alb_dir, i_tile, i_band) * bound.frac_tile(l, i_tile)));
          } }
        } }
      } }
    } else {
      { const int _e90 = spectrum.basic.n_band;
      for (i_band = 1; i_band <= _e90; ++i_band) {
        { const int _e91 = (*n_tile_p);
        for (i_tile = 1; i_tile <= _e91; ++i_tile) {
          { const int _e92 = n_profile;
          for (l = 1; l <= _e92; ++l) {
            bound.rho_alb_tile(l, ip_surf_alb_dir, i_tile, i_band) = bound.rho_alb(l, ip_surf_alb_dir, i_band);
          } }
        } }
      } }
    }
    if ((t_tile.p != nullptr)) {
      if (l_last) {
        { const int _e93 = (*n_tile_p);
        for (i_tile = 1; i_tile <= _e93; ++i_tile) {
          { const int _e94 = n_profile;
          for (l = 1; l <= _e94; ++l) {
            bound.t_tile(l, i_tile) = static_cast<double>(t_tile(i_tile, list(l)));
          } }
        } }
      } else {
        { const int _e95 = (*n_tile_p);
        for (i_tile = 1; i_tile <= _e95; ++i_tile) {
          { const int _e96 = n_profile;
          for (l = 1; l <= _e96; ++l) {
            bound.t_tile(l, i_tile) = static_cast<double>(t_tile(list(l), i_tile));
          } }
        } }
      }
    } else if ((t_tile_1d.p != nullptr)) {
      if (l_last) {
        { const int _e97 = (*n_tile_p);
        for (i_tile = 1; i_tile <= _e97; ++i_tile) {
          { const int _e98 = n_profile;
          for (l = 1; l <= _e98; ++l) {
            ll = (((*n_tile_p) * ((list(l) - 1))) + i_tile);
            bound.t_tile(l, i_tile) = static_cast<double>(t_tile_1d(ll));
          } }
        } }
      } else {
        { const int _e99 = (*n_tile_p);
        for (i_tile = 1; i_tile <= _e99; ++i_tile) {
          { const int _e100 = n_profile;
          for (l = 1; l <= _e100; ++l) {
            ll = ((n_profile * ((i_tile - 1))) + list(l));
            bound.t_tile(l, i_tile) = static_cast<double>(t_tile_1d(ll));
          } }
        } }
      }
    } else {
      { const int _e101 = (*n_tile_p);
      for (i_tile = 1; i_tile <= _e101; ++i_tile) {
        { const int _e102 = n_profile;
        for (l = 1; l <= _e102; ++l) {
          bound.t_tile(l, i_tile) = bound.t_ground(l);
        } }
      } }
    }
    if ((flux_tile.p != nullptr)) {
      if (l_last) {
        { const int _e103 = spectrum.basic.n_band;
        for (i_band = 1; i_band <= _e103; ++i_band) {
          { const int _e104 = (*n_tile_p);
          for (i_tile = 1; i_tile <= _e104; ++i_tile) {
            if (control.l_flux_tile(i_tile)) {
              { const int _e105 = n_profile;
              for (l = 1; l <= _e105; ++l) {
                bound.flux_tile(l, i_tile, i_band) = static_cast<double>(flux_tile(i_tile, i_band, list(l)));
              } }
            }
          } }
        } }
      } else {
        { const int _e106 = spectrum.basic.n_band;
        for (i_band = 1; i_band <= _e106; ++i_band) {
          { const int _e107 = (*n_tile_p);
          for (i_tile = 1; i_tile <= _e107; ++i_tile) {
            if (control.l_flux_tile(i_tile)) {
              { const int _e108 = n_profile;
              for (l = 1; l <= _e108; ++l) {
                bound.flux_tile(l, i_tile, i_band) = static_cast<double>(flux_tile(list(l), i_tile, i_band));
              } }
            }
          } }
        } }
      }
    } else if ((flux_tile_1d.p != nullptr)) {
      if (l_last) {
        { const int _e109 = spectrum.basic.n_band;
        for (i_band = 1; i_band <= _e109; ++i_band) {
          { const int _e110 = (*n_tile_p);
          for (i_tile = 1; i_tile <= _e110; ++i_tile) {
            if (control.l_flux_tile(i_tile)) {
              { const int _e111 = n_profile;
              for (l = 1; l <= _e111; ++l) {
                ll = ((((spectrum.basic.n_band * (*n_tile_p)) * ((list(l) - 1))) + ((*n_tile_p) * ((i_band - 1)))) + i_tile);
                bound.flux_tile(l, i_tile, i_band) = static_cast<double>(flux_tile_1d(ll));
              } }
            }
          } }
        } }
      } else {
        { const int _e112 = spectrum.basic.n_band;
        for (i_band = 1; i_band <= _e112; ++i_band) {
          { const int _e113 = (*n_tile_p);
          for (i_tile = 1; i_tile <= _e113; ++i_tile) {
            if (control.l_flux_tile(i_tile)) {
              { const int _e114 = n_profile;
              for (l = 1; l <= _e114; ++l) {
                ll = ((((n_profile * (*n_tile_p)) * ((i_band - 1))) + (n_profile * ((i_tile - 1)))) + list(l));
                bound.flux_tile(l, i_tile, i_band) = static_cast<double>(flux_tile_1d(ll));
              } }
            }
          } }
        } }
      }
    } else {
      { const int _e115 = spectrum.basic.n_band;
      for (i_band = 1; i_band <= _e115; ++i_band) {
        { const int _e116 = (*n_tile_p);
        for (i_tile = 1; i_tile <= _e116; ++i_tile) {
          { const int _e117 = n_profile;
          for (l = 1; l <= _e117; ++l) {
            bound.flux_tile(l, i_tile, i_band) = 0.0;
          } }
        } }
      } }
    }
  }
  bound.n_brdf_basis_fnc = 1;
  bound.f_brdf(1, 0, 0, 0) = 4.0;
  if ((orog_corr.p != nullptr)) {
    { const int _e118 = n_profile;
    for (l = 1; l <= _e118; ++l) {
      bound.orog_corr(l) = fmax2(static_cast<double>(orog_corr(list(l))), std::numeric_limits<double>::epsilon());
    } }
  }
  if (((cos_zenith_angle.p != nullptr) && (solar_irrad.p != nullptr))) {
    { const int _e119 = n_profile;
    for (l = 1; l <= _e119; ++l) {
      if ((cos_zenith_angle(list(l)) > 0.0)) {
        bound.solar_irrad(l) = static_cast<double>(solar_irrad(list(l)));
        bound.zen_0(l) = (1.0 / static_cast<double>(cos_zenith_angle(list(l))));
      } else {
        bound.solar_irrad(l) = 0.0;
        bound.zen_0(l) = 1.0;
      }
    } }
  }
  if ((l_debug_p != nullptr)) {
    if ((*l_debug_p)) {
      if ((i_profile_debug_p != nullptr)) {
        l = (*i_profile_debug_p);
      } else {
        l = 1;
      }
      { const int _e120 = spectrum.basic.n_band;
      for (i_band = 1; i_band <= _e120; ++i_band) {
      } }
      if ((control.l_tile && (n_tile_p != nullptr))) {
        { const int _e121 = bound.n_point_tile;
        for (ll = 1; ll <= _e121; ++ll) {
          if ((bound.list_tile(ll) == l)) {
            { const int _e122 = (*n_tile_p);
            for (i_tile = 1; i_tile <= _e122; ++i_tile) {
            } }
          }
        } }
      }
    }
  }
}

}  // namespace lfric::physics
