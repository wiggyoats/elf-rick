// def_out (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/def_out.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

// deallocate_out (def_out.f90 lines 555-684)
void deallocate_out(strout& radout) {
  if (radout.contrib_funcf_band.allocated()) radout.contrib_funcf_band.deallocate();
  if (radout.contrib_funci_band.allocated()) radout.contrib_funci_band.deallocate();
  if (radout.contrib_funcf.allocated()) radout.contrib_funcf.deallocate();
  if (radout.contrib_funci.allocated()) radout.contrib_funci.deallocate();
  if (radout.spherical_path.allocated()) radout.spherical_path.deallocate();
  if (radout.aerosol_asymmetry_band.allocated()) radout.aerosol_asymmetry_band.deallocate();
  if (radout.aerosol_scattering_band.allocated()) radout.aerosol_scattering_band.deallocate();
  if (radout.aerosol_absorption_band.allocated()) radout.aerosol_absorption_band.deallocate();
  if (radout.cnv_cloud_weight_extinction.allocated()) radout.cnv_cloud_weight_extinction.deallocate();
  if (radout.cnv_cloud_extinction.allocated()) radout.cnv_cloud_extinction.deallocate();
  if (radout.ls_cloud_weight_extinction.allocated()) radout.ls_cloud_weight_extinction.deallocate();
  if (radout.ls_cloud_extinction.allocated()) radout.ls_cloud_extinction.deallocate();
  if (radout.cloud_weight_extinction.allocated()) radout.cloud_weight_extinction.deallocate();
  if (radout.cloud_extinction.allocated()) radout.cloud_extinction.deallocate();
  if (radout.cnv_cloud_weight_absorptivity.allocated()) radout.cnv_cloud_weight_absorptivity.deallocate();
  if (radout.cnv_cloud_absorptivity.allocated()) radout.cnv_cloud_absorptivity.deallocate();
  if (radout.ls_cloud_weight_absorptivity.allocated()) radout.ls_cloud_weight_absorptivity.deallocate();
  if (radout.ls_cloud_absorptivity.allocated()) radout.ls_cloud_absorptivity.deallocate();
  if (radout.cloud_weight_absorptivity.allocated()) radout.cloud_weight_absorptivity.deallocate();
  if (radout.cloud_absorptivity.allocated()) radout.cloud_absorptivity.deallocate();
  if (radout.tot_cloud_cover.allocated()) radout.tot_cloud_cover.deallocate();
  if (radout.photolysis_div_clear.allocated()) radout.photolysis_div_clear.deallocate();
  if (radout.photolysis_div.allocated()) radout.photolysis_div.deallocate();
  if (radout.photolysis_rate_clear.allocated()) radout.photolysis_rate_clear.deallocate();
  if (radout.photolysis_rate.allocated()) radout.photolysis_rate.deallocate();
  if (radout.actinic_flux_clear_band.allocated()) radout.actinic_flux_clear_band.deallocate();
  if (radout.actinic_flux_band.allocated()) radout.actinic_flux_band.deallocate();
  if (radout.actinic_flux_clear.allocated()) radout.actinic_flux_clear.deallocate();
  if (radout.actinic_flux.allocated()) radout.actinic_flux.deallocate();
  if (radout.flux_div_clear_band.allocated()) radout.flux_div_clear_band.deallocate();
  if (radout.flux_up_clear_band.allocated()) radout.flux_up_clear_band.deallocate();
  if (radout.flux_down_clear_band.allocated()) radout.flux_down_clear_band.deallocate();
  if (radout.flux_direct_clear_sph_band.allocated()) radout.flux_direct_clear_sph_band.deallocate();
  if (radout.flux_direct_clear_div_band.allocated()) radout.flux_direct_clear_div_band.deallocate();
  if (radout.flux_direct_clear_band.allocated()) radout.flux_direct_clear_band.deallocate();
  if (radout.flux_div_band.allocated()) radout.flux_div_band.deallocate();
  if (radout.flux_up_band.allocated()) radout.flux_up_band.deallocate();
  if (radout.flux_down_band.allocated()) radout.flux_down_band.deallocate();
  if (radout.flux_direct_sph_band.allocated()) radout.flux_direct_sph_band.deallocate();
  if (radout.flux_direct_div_band.allocated()) radout.flux_direct_div_band.deallocate();
  if (radout.flux_direct_band.allocated()) radout.flux_direct_band.deallocate();
  if (radout.flux_up_blue_surf.allocated()) radout.flux_up_blue_surf.deallocate();
  if (radout.flux_down_blue_surf.allocated()) radout.flux_down_blue_surf.deallocate();
  if (radout.flux_direct_blue_surf.allocated()) radout.flux_direct_blue_surf.deallocate();
  if (radout.flux_up_blue_tile.allocated()) radout.flux_up_blue_tile.deallocate();
  if (radout.flux_up_tile.allocated()) radout.flux_up_tile.deallocate();
  if (radout.solar_tail_flux.allocated()) radout.solar_tail_flux.deallocate();
  if (radout.photolysis.allocated()) radout.photolysis.deallocate();
  if (radout.radiance.allocated()) radout.radiance.deallocate();
  if (radout.flux_direct_clear_sph.allocated()) radout.flux_direct_clear_sph.deallocate();
  if (radout.flux_direct_clear_div.allocated()) radout.flux_direct_clear_div.deallocate();
  if (radout.flux_direct_sph.allocated()) radout.flux_direct_sph.deallocate();
  if (radout.flux_direct_div.allocated()) radout.flux_direct_div.deallocate();
  if (radout.flux_div_clear.allocated()) radout.flux_div_clear.deallocate();
  if (radout.flux_up_clear.allocated()) radout.flux_up_clear.deallocate();
  if (radout.flux_down_clear.allocated()) radout.flux_down_clear.deallocate();
  if (radout.flux_direct_clear.allocated()) radout.flux_direct_clear.deallocate();
  if (radout.flux_div.allocated()) radout.flux_div.deallocate();
  if (radout.flux_up.allocated()) radout.flux_up.deallocate();
  if (radout.flux_down.allocated()) radout.flux_down.deallocate();
  if (radout.flux_direct.allocated()) radout.flux_direct.deallocate();
}

// allocate_out (def_out.f90 lines 179-553)
void allocate_out(strout& radout, strctrl& control, strdim& dimen, strspecdata& sp) {
  if ((!radout.flux_direct.allocated())) radout.flux_direct.allocate(1, dimen.nd_flux_profile, 0, dimen.nd_layer, 1, dimen.nd_channel);
  if ((!radout.flux_down.allocated())) radout.flux_down.allocate(1, dimen.nd_flux_profile, 0, dimen.nd_layer, 1, dimen.nd_channel);
  if ((!radout.flux_up.allocated())) radout.flux_up.allocate(1, dimen.nd_flux_profile, 0, dimen.nd_layer, 1, dimen.nd_channel);
  if (control.l_flux_div) {
    if ((!radout.flux_div.allocated())) radout.flux_div.allocate(1, dimen.nd_flux_profile, 1, dimen.nd_layer, 1, dimen.nd_channel);
  }
  if ((!radout.flux_direct_clear.allocated())) radout.flux_direct_clear.allocate(1, dimen.nd_2sg_profile, 0, dimen.nd_layer, 1, dimen.nd_channel);
  if ((!radout.flux_down_clear.allocated())) radout.flux_down_clear.allocate(1, dimen.nd_2sg_profile, 0, dimen.nd_layer, 1, dimen.nd_channel);
  if ((!radout.flux_up_clear.allocated())) radout.flux_up_clear.allocate(1, dimen.nd_2sg_profile, 0, dimen.nd_layer, 1, dimen.nd_channel);
  if (control.l_flux_div) {
    if ((!radout.flux_div_clear.allocated())) radout.flux_div_clear.allocate(1, dimen.nd_flux_profile, 1, dimen.nd_layer, 1, dimen.nd_channel);
  }
  if ((!radout.flux_direct_div.allocated())) radout.flux_direct_div.allocate(1, dimen.nd_flux_profile, 1, dimen.nd_layer, 1, dimen.nd_channel);
  if ((!radout.flux_direct_sph.allocated())) radout.flux_direct_sph.allocate(1, dimen.nd_flux_profile, 0, (dimen.nd_layer + 1), 1, dimen.nd_channel);
  if ((!radout.flux_direct_clear_div.allocated())) radout.flux_direct_clear_div.allocate(1, dimen.nd_flux_profile, 1, dimen.nd_layer, 1, dimen.nd_channel);
  if ((!radout.flux_direct_clear_sph.allocated())) radout.flux_direct_clear_sph.allocate(1, dimen.nd_flux_profile, 0, (dimen.nd_layer + 1), 1, dimen.nd_channel);
  if ((!radout.radiance.allocated())) radout.radiance.allocate(1, dimen.nd_radiance_profile, 1, dimen.nd_viewing_level, 1, dimen.nd_direction, 1, dimen.nd_channel);
  if ((!radout.photolysis.allocated())) radout.photolysis.allocate(1, dimen.nd_j_profile, 1, dimen.nd_viewing_level, 1, dimen.nd_channel);
  if ((!radout.solar_tail_flux.allocated())) radout.solar_tail_flux.allocate(1, dimen.nd_profile);
  if ((!radout.flux_up_tile.allocated())) radout.flux_up_tile.allocate(1, dimen.nd_point_tile, 1, dimen.nd_tile, 1, dimen.nd_channel);
  if ((!radout.flux_up_blue_tile.allocated())) radout.flux_up_blue_tile.allocate(1, dimen.nd_point_tile, 1, dimen.nd_tile, 1, dimen.nd_channel);
  if ((!radout.flux_direct_blue_surf.allocated())) radout.flux_direct_blue_surf.allocate(1, dimen.nd_flux_profile);
  if ((!radout.flux_down_blue_surf.allocated())) radout.flux_down_blue_surf.allocate(1, dimen.nd_flux_profile);
  if ((!radout.flux_up_blue_surf.allocated())) radout.flux_up_blue_surf.allocate(1, dimen.nd_flux_profile);
  if (control.l_flux_direct_band) {
    if ((!radout.flux_direct_band.allocated())) radout.flux_direct_band.allocate(1, dimen.nd_flux_profile, 0, dimen.nd_layer, 1, sp.dim.nd_band);
  }
  if (control.l_flux_direct_div_band) {
    if ((!radout.flux_direct_div_band.allocated())) radout.flux_direct_div_band.allocate(1, dimen.nd_flux_profile, 1, dimen.nd_layer, 1, sp.dim.nd_band);
  }
  if (control.l_flux_direct_sph_band) {
    if ((!radout.flux_direct_sph_band.allocated())) radout.flux_direct_sph_band.allocate(1, dimen.nd_flux_profile, 0, (dimen.nd_layer + 1), 1, sp.dim.nd_band);
  }
  if (control.l_flux_down_band) {
    if ((!radout.flux_down_band.allocated())) radout.flux_down_band.allocate(1, dimen.nd_flux_profile, 0, dimen.nd_layer, 1, sp.dim.nd_band);
  }
  if (control.l_flux_up_band) {
    if ((!radout.flux_up_band.allocated())) radout.flux_up_band.allocate(1, dimen.nd_flux_profile, 0, dimen.nd_layer, 1, sp.dim.nd_band);
  }
  if (control.l_flux_div_band) {
    if ((!radout.flux_div_band.allocated())) radout.flux_div_band.allocate(1, dimen.nd_flux_profile, 1, dimen.nd_layer, 1, sp.dim.nd_band);
  }
  if ((control.l_flux_direct_clear_band || (((!control.l_spherical_solar) && (((control.l_cloud_extinction || control.l_ls_cloud_extinction) || control.l_cnv_cloud_extinction)))))) {
    if ((!radout.flux_direct_clear_band.allocated())) radout.flux_direct_clear_band.allocate(1, dimen.nd_2sg_profile, 0, dimen.nd_layer, 1, sp.dim.nd_band);
  }
  if (control.l_flux_direct_clear_div_band) {
    if ((!radout.flux_direct_clear_div_band.allocated())) radout.flux_direct_clear_div_band.allocate(1, dimen.nd_flux_profile, 1, dimen.nd_layer, 1, sp.dim.nd_band);
  }
  if ((control.l_flux_direct_clear_sph_band || ((control.l_spherical_solar && (((control.l_cloud_extinction || control.l_ls_cloud_extinction) || control.l_cnv_cloud_extinction)))))) {
    if ((!radout.flux_direct_clear_sph_band.allocated())) radout.flux_direct_clear_sph_band.allocate(1, dimen.nd_flux_profile, 0, (dimen.nd_layer + 1), 1, sp.dim.nd_band);
  }
  if (control.l_flux_down_clear_band) {
    if ((!radout.flux_down_clear_band.allocated())) radout.flux_down_clear_band.allocate(1, dimen.nd_2sg_profile, 0, dimen.nd_layer, 1, sp.dim.nd_band);
  }
  if ((((control.l_flux_up_clear_band || control.l_cloud_absorptivity) || control.l_ls_cloud_absorptivity) || control.l_cnv_cloud_absorptivity)) {
    if ((!radout.flux_up_clear_band.allocated())) radout.flux_up_clear_band.allocate(1, dimen.nd_2sg_profile, 0, dimen.nd_layer, 1, sp.dim.nd_band);
  }
  if (control.l_flux_div_clear_band) {
    if ((!radout.flux_div_clear_band.allocated())) radout.flux_div_clear_band.allocate(1, dimen.nd_flux_profile, 1, dimen.nd_layer, 1, sp.dim.nd_band);
  }
  if (control.l_actinic_flux) {
    if ((!radout.actinic_flux.allocated())) radout.actinic_flux.allocate(1, dimen.nd_flux_profile, 1, dimen.nd_layer, 1, dimen.nd_channel);
  }
  if (control.l_actinic_flux_clear) {
    if ((!radout.actinic_flux_clear.allocated())) radout.actinic_flux_clear.allocate(1, dimen.nd_flux_profile, 1, dimen.nd_layer, 1, dimen.nd_channel);
  }
  if (control.l_actinic_flux_band) {
    if ((!radout.actinic_flux_band.allocated())) radout.actinic_flux_band.allocate(1, dimen.nd_flux_profile, 1, dimen.nd_layer, 1, sp.dim.nd_band);
  }
  if (control.l_actinic_flux_clear_band) {
    if ((!radout.actinic_flux_clear_band.allocated())) radout.actinic_flux_clear_band.allocate(1, dimen.nd_flux_profile, 1, dimen.nd_layer, 1, sp.dim.nd_band);
  }
  if (control.l_photolysis_rate) {
    if ((!radout.photolysis_rate.allocated())) radout.photolysis_rate.allocate(1, dimen.nd_flux_profile, 1, dimen.nd_layer, 1, sp.dim.nd_pathway, 1, dimen.nd_channel);
  }
  if (control.l_photolysis_rate_clear) {
    if ((!radout.photolysis_rate_clear.allocated())) radout.photolysis_rate_clear.allocate(1, dimen.nd_flux_profile, 1, dimen.nd_layer, 1, sp.dim.nd_pathway, 1, dimen.nd_channel);
  }
  if (control.l_photolysis_div) {
    if ((!radout.photolysis_div.allocated())) radout.photolysis_div.allocate(1, dimen.nd_flux_profile, 1, dimen.nd_layer, 1, sp.dim.nd_pathway, 1, dimen.nd_channel);
  }
  if (control.l_photolysis_div_clear) {
    if ((!radout.photolysis_div_clear.allocated())) radout.photolysis_div_clear.allocate(1, dimen.nd_flux_profile, 1, dimen.nd_layer, 1, sp.dim.nd_pathway, 1, dimen.nd_channel);
  }
  if ((!radout.tot_cloud_cover.allocated())) radout.tot_cloud_cover.allocate(1, dimen.nd_profile);
  if (control.l_cloud_absorptivity) {
    if ((!radout.cloud_absorptivity.allocated())) radout.cloud_absorptivity.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
    if ((!radout.cloud_weight_absorptivity.allocated())) radout.cloud_weight_absorptivity.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  }
  if (control.l_ls_cloud_absorptivity) {
    if ((!radout.ls_cloud_absorptivity.allocated())) radout.ls_cloud_absorptivity.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
    if ((!radout.ls_cloud_weight_absorptivity.allocated())) radout.ls_cloud_weight_absorptivity.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  }
  if (control.l_cnv_cloud_absorptivity) {
    if ((!radout.cnv_cloud_absorptivity.allocated())) radout.cnv_cloud_absorptivity.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
    if ((!radout.cnv_cloud_weight_absorptivity.allocated())) radout.cnv_cloud_weight_absorptivity.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  }
  if (control.l_cloud_extinction) {
    if ((!radout.cloud_extinction.allocated())) radout.cloud_extinction.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
    if ((!radout.cloud_weight_extinction.allocated())) radout.cloud_weight_extinction.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  }
  if (control.l_ls_cloud_extinction) {
    if ((!radout.ls_cloud_extinction.allocated())) radout.ls_cloud_extinction.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
    if ((!radout.ls_cloud_weight_extinction.allocated())) radout.ls_cloud_weight_extinction.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  }
  if (control.l_cnv_cloud_extinction) {
    if ((!radout.cnv_cloud_extinction.allocated())) radout.cnv_cloud_extinction.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
    if ((!radout.cnv_cloud_weight_extinction.allocated())) radout.cnv_cloud_weight_extinction.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  }
  if (control.l_aerosol_absorption_band) {
    if ((!radout.aerosol_absorption_band.allocated())) radout.aerosol_absorption_band.allocate(1, dimen.nd_profile, 1, dimen.nd_layer, 1, sp.dim.nd_band);
  }
  if (control.l_aerosol_scattering_band) {
    if ((!radout.aerosol_scattering_band.allocated())) radout.aerosol_scattering_band.allocate(1, dimen.nd_profile, 1, dimen.nd_layer, 1, sp.dim.nd_band);
  }
  if (control.l_aerosol_asymmetry_band) {
    if ((!radout.aerosol_asymmetry_band.allocated())) radout.aerosol_asymmetry_band.allocate(1, dimen.nd_profile, 1, dimen.nd_layer, 1, sp.dim.nd_band);
  }
  if (control.l_spherical_path_diag) {
    if ((!radout.spherical_path.allocated())) radout.spherical_path.allocate(1, dimen.nd_profile, 1, dimen.nd_layer, 0, (dimen.nd_layer + 1));
  }
  if (control.l_contrib_func) {
    if ((!radout.contrib_funci.allocated())) radout.contrib_funci.allocate(1, dimen.nd_flux_profile, 1, dimen.nd_layer, 1, dimen.nd_channel);
    if ((!radout.contrib_funcf.allocated())) radout.contrib_funcf.allocate(1, dimen.nd_flux_profile, 1, dimen.nd_layer, 1, dimen.nd_channel);
  }
  if (control.l_contrib_func_band) {
    if ((!radout.contrib_funci_band.allocated())) radout.contrib_funci_band.allocate(1, dimen.nd_flux_profile, 1, dimen.nd_layer, 1, sp.dim.nd_band);
    if ((!radout.contrib_funcf_band.allocated())) radout.contrib_funcf_band.allocate(1, dimen.nd_flux_profile, 1, dimen.nd_layer, 1, sp.dim.nd_band);
  }
}

}  // namespace lfric::physics
