// augment_tiled_radiance (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/augment_tiled_radiance.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_out.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

// augment_tiled_radiance (augment_tiled_radiance.f90 lines 31-368)
void augment_tiled_radiance(strctrl& control, strspecdata& spectrum, strout& radout, int i_band, int iex, int* iex_minor_p, int n_point_tile, int n_tile, int* list_tile_p, lg* l_initial_channel_tile_p, double weight_incr, double weight_blue_incr, double weight_sub_band_incr, double* rho_alb_p, double* flux_direct_incr_p, double* flux_down_incr_p, double* planck_flux_tile_p, double* planck_flux_air_p, int nd_flux_profile, int nd_point_tile, int nd_tile, int nd_brdf_basis_fnc, int nd_channel, int nd_abs) {
  using rad_pcf::ip_infra_red;
  using rad_pcf::ip_ir_gauss;
  using rad_pcf::ip_solar;
  using rad_pcf::ip_spherical_harmonic;
  using rad_pcf::ip_surf_alb_diff;
  using rad_pcf::ip_surf_alb_dir;
  using rad_pcf::ip_two_stream;
  using errormessagelength_mod::errormessagelength;
  Fa<int, 1> iex_minor(iex_minor_p, 1, nd_abs);
  Fa<int, 1> list_tile(list_tile_p, 1, nd_point_tile);
  Fa<lg, 1> l_initial_channel_tile(l_initial_channel_tile_p, 1, nd_channel);
  Fa<double, 3> rho_alb(rho_alb_p, 1, nd_point_tile, 1, nd_brdf_basis_fnc, 1, nd_tile);
  Fa<double, 1> flux_direct_incr(flux_direct_incr_p, 1, nd_flux_profile);
  Fa<double, 1> flux_down_incr(flux_down_incr_p, 1, nd_flux_profile);
  Fa<double, 2> planck_flux_tile(planck_flux_tile_p, 1, nd_point_tile, 1, nd_tile);
  Fa<double, 1> planck_flux_air(planck_flux_air_p, 1, nd_flux_profile);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "AUGMENT_TILED_RADIANCE";
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ll = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int i_sub_k = uninit_value<int>();
  [[maybe_unused]] int i_sub = uninit_value<int>();
  [[maybe_unused]] int i_channel = uninit_value<int>();
  [[maybe_unused]] int i_abs = uninit_value<int>();
  [[maybe_unused]] int i_gas = uninit_value<int>();
  [[maybe_unused]] int i_k_sub = uninit_value<int>();
  [[maybe_unused]] int i_k = uninit_value<int>();
  [[maybe_unused]] double weight_channel_incr = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  [[maybe_unused]] int ierr = uninit_value<int>();
  std::string cmessage(errormessagelength, ' ');
  auto augment_channel_tile = [&]() -> void {
    if (l_initial_channel_tile(i_channel)) {
      if ((((control.i_angular_integration == ip_two_stream)) || ((control.i_angular_integration == ip_ir_gauss)))) {
        if ((control.isolir == ip_solar)) {
          if (control.l_spherical_solar) {
            throw std::runtime_error("augment_channel_tile: lines 207-226 not ported (not run in the reference cases)");
          } else {
            { const int _e1 = n_tile;
            for (k = 1; k <= _e1; ++k) {
              { const int _e2 = n_point_tile;
              for (ll = 1; ll <= _e2; ++ll) {
                l = list_tile(ll);
                radout.flux_up_tile(ll, k, i_channel) = (weight_channel_incr * (((rho_alb(ll, ip_surf_alb_diff, k) * flux_down_incr(l)) + (((rho_alb(ll, ip_surf_alb_dir, k) - rho_alb(ll, ip_surf_alb_diff, k))) * flux_direct_incr(l)))));
              } }
            } }
            if ((control.l_blue_flux_surf && (!control.l_map_sub_bands))) {
              { const int _e3 = n_tile;
              for (k = 1; k <= _e3; ++k) {
                { const int _e4 = n_point_tile;
                for (ll = 1; ll <= _e4; ++ll) {
                  l = list_tile(ll);
                  radout.flux_up_blue_tile(ll, k, i_channel) = (weight_blue_incr * (((rho_alb(ll, ip_surf_alb_diff, k) * flux_down_incr(l)) + (((rho_alb(ll, ip_surf_alb_dir, k) - rho_alb(ll, ip_surf_alb_diff, k))) * flux_direct_incr(l)))));
                } }
              } }
            }
          }
        } else if ((control.isolir == ip_infra_red)) {
          { const int _e5 = n_tile;
          for (k = 1; k <= _e5; ++k) {
            { const int _e6 = n_point_tile;
            for (ll = 1; ll <= _e6; ++ll) {
              l = list_tile(ll);
              radout.flux_up_tile(ll, k, i_channel) = (weight_channel_incr * ((planck_flux_tile(ll, k) + (rho_alb(ll, ip_surf_alb_diff, k) * (((flux_down_incr(l) + planck_flux_air(l)) - planck_flux_tile(ll, k)))))));
            } }
          } }
        }
      } else if ((control.i_angular_integration == ip_spherical_harmonic)) {
        throw std::runtime_error("augment_channel_tile: lines 271-274 not ported (not run in the reference cases)");
      }
      l_initial_channel_tile(i_channel) = false;
    } else {
      if ((((control.i_angular_integration == ip_two_stream)) || ((control.i_angular_integration == ip_ir_gauss)))) {
        if ((control.isolir == ip_solar)) {
          if (control.l_spherical_solar) {
            throw std::runtime_error("augment_channel_tile: lines 290-311 not ported (not run in the reference cases)");
          } else {
            { const int _e7 = n_tile;
            for (k = 1; k <= _e7; ++k) {
              { const int _e8 = n_point_tile;
              for (ll = 1; ll <= _e8; ++ll) {
                l = list_tile(ll);
                radout.flux_up_tile(ll, k, i_channel) = (radout.flux_up_tile(ll, k, i_channel) + (weight_channel_incr * (((rho_alb(ll, ip_surf_alb_diff, k) * flux_down_incr(l)) + (((rho_alb(ll, ip_surf_alb_dir, k) - rho_alb(ll, ip_surf_alb_diff, k))) * flux_direct_incr(l))))));
              } }
            } }
            if ((control.l_blue_flux_surf && (!control.l_map_sub_bands))) {
              { const int _e9 = n_tile;
              for (k = 1; k <= _e9; ++k) {
                { const int _e10 = n_point_tile;
                for (ll = 1; ll <= _e10; ++ll) {
                  l = list_tile(ll);
                  radout.flux_up_blue_tile(ll, k, i_channel) = (radout.flux_up_blue_tile(ll, k, i_channel) + (weight_blue_incr * (((rho_alb(ll, ip_surf_alb_diff, k) * flux_down_incr(l)) + (((rho_alb(ll, ip_surf_alb_dir, k) - rho_alb(ll, ip_surf_alb_diff, k))) * flux_direct_incr(l))))));
                } }
              } }
            }
          }
        } else if ((control.isolir == ip_infra_red)) {
          { const int _e11 = n_tile;
          for (k = 1; k <= _e11; ++k) {
            { const int _e12 = n_point_tile;
            for (ll = 1; ll <= _e12; ++ll) {
              l = list_tile(ll);
              radout.flux_up_tile(ll, k, i_channel) = (radout.flux_up_tile(ll, k, i_channel) + (weight_channel_incr * ((planck_flux_tile(ll, k) + (rho_alb(ll, ip_surf_alb_diff, k) * (((flux_down_incr(l) + planck_flux_air(l)) - planck_flux_tile(ll, k))))))));
            } }
          } }
        }
      } else if ((control.i_angular_integration == ip_spherical_harmonic)) {
        throw std::runtime_error("augment_channel_tile: lines 358-361 not ported (not run in the reference cases)");
      }
    }
  };
  if (control.l_map_sub_bands) {
    throw std::runtime_error("augment_tiled_radiance: lines 147-178 not ported (not run in the reference cases)");
  } else {
    i_channel = control.map_channel(i_band);
    weight_channel_incr = weight_incr;
    augment_channel_tile();
  }
}

}  // namespace lfric::physics
