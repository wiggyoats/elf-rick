#include "applications/gungho_model/atm_fields.hpp"

#include <algorithm>
#include <vector>
#include <map>
#include <set>
#include <cstdlib>
#include <cstdio>
#include <chrono>
#include <cctype>
#include <cstring>
#include <initializer_list>
#include <stdexcept>
#include <utility>

#include "support/device_nan.hpp"
#include "support/device_physics.hpp"

namespace gungho_model::atm {
namespace kcap = lfric::kcap;
namespace resident = lfric::physics::resident;

namespace {
// The 1-based dof of the Fortran's map for dof df of cell c of a field with ndata values per dof: layer first, so
// a dof on top of another (the upper dof of Wtheta, the vertical faces of W2, the upper edges of W1) is the lower
// one plus one and the stack of the lower one begins at ndata times its unit-ndata index.
int fortran_map(const Fld& f, int c, int df) {
  const int b = f.fs->dofmap_host(c, df);
  if (f.ndata == 1) return b + 1;
  int ref = df;
  if (f.ndf == 2 && df == 1) ref = 0;
  if (f.ndf == 6 && df == 5) ref = 4;
  if (f.ndf == 12 && df >= 8) ref = df - 8;
  const int bb = f.fs->dofmap_host(c, ref);
  return bb * f.ndata + 1 + (b - bb);
}
}  // namespace

namespace {
#include "applications/gungho_model/atm_sites.inc"
#include "applications/gungho_model/atm_access.inc"

// Call sites the generator leaves to code (tools/gen_atm_sites.py "bound in code"): their argument rows as the
// manifest lists the call. interp_edge.1 is bl_hoc_exp_alg's one key for three calls (rhokm, wetrho_in_w3 and
// surf_interp to W2); the port binds the other fields by alias and the switch and level count as scalars.
static const std::vector<SiteInfo> hand_site_table = {
 // aerosol_ukca_alg's invoke_8 (the glob captures have none of msat: the call site of the manifest, in the layout of invoke_9's fields)
 {"msat.1", {
  {"msat", "msat", "msat", 1, 344, 2, "wtheta"},
  {"exner_in_wth", "exner_in_wth", "exner_in_wth", 1, 344, 2, "wtheta"},
  {"state", "state(igh_t)", "state(igh_t)", 1, 344, 2, "wtheta"},
  {"water_only", "water_only", "", 0, 0, 0, ""},
 }},
 // output_diags_for_bl_extra's one invoke (bl_extra_diags_mod.x90): the diagnostics are its local fields, held in the store as
 // bl_extra__<name> (an empty field when the diagnostic is not sampled); the dry density is the caller's rho, ms and mr the
 // snow and rain mixing ratios (renamed in the call)
 {"bl_extra_diags", {
  {"rho_in_w3", "rho_in_w3", "rho", 1, 340, 1, "w3"},
  {"wetrho_in_w3", "wetrho_in_w3", "wetrho_in_w3", 1, 340, 1, "w3"},
  {"heat_flux_bl", "heat_flux_bl", "heat_flux_bl", 1, 340, 1, "w3"},
  {"moist_flux_bl", "moist_flux_bl", "moist_flux_bl", 1, 340, 1, "w3"},
  {"exner_in_wth", "exner_in_wth", "exner_in_wth", 1, 344, 2, "wtheta"},
  {"ms", "ms", "ms", 1, 344, 2, "wtheta"},
  {"mr", "mr", "mr", 1, 344, 2, "wtheta"},
  {"nr_mphys", "nr_mphys", "nr_mphys", 1, 1, 2, "wtheta"},
  {"ns_mphys", "ns_mphys", "ns_mphys", 1, 1, 2, "wtheta"},
  {"murk", "murk", "murk", 1, 344, 2, "wtheta"},
  {"acc_ins_du", "acc_ins_du", "acc_ins_du", 1, 344, 2, "wtheta"},
  {"cor_ins_du", "cor_ins_du", "cor_ins_du", 1, 344, 2, "wtheta"},
  {"zh", "zh", "zh", 1, 4, 1, "any_discontinuous_space_1"},
  {"t1p5m", "t1p5m", "t1p5m", 1, 4, 1, "any_discontinuous_space_1"},
  {"q1p5m", "q1p5m", "q1p5m", 1, 4, 1, "any_discontinuous_space_1"},
  {"qcl1p5m", "qcl1p5m", "qcl1p5m", 1, 4, 1, "any_discontinuous_space_1"},
  {"t1p5m_ssi", "t1p5m_ssi", "t1p5m_ssi", 1, 4, 1, "any_discontinuous_space_1"},
  {"q1p5m_ssi", "q1p5m_ssi", "q1p5m_ssi", 1, 4, 1, "any_discontinuous_space_1"},
  {"qcl1p5m_ssi", "qcl1p5m_ssi", "qcl1p5m_ssi", 1, 4, 1, "any_discontinuous_space_1"},
  {"t1p5m_land", "t1p5m_land", "t1p5m_land", 1, 4, 1, "any_discontinuous_space_1"},
  {"q1p5m_land", "q1p5m_land", "q1p5m_land", 1, 4, 1, "any_discontinuous_space_1"},
  {"qcl1p5m_land", "qcl1p5m_land", "qcl1p5m_land", 1, 4, 1, "any_discontinuous_space_1"},
  {"wspd10m", "wspd10m", "wspd10m", 1, 4, 1, "any_discontinuous_space_1"},
  {"z0m_eff", "z0m_eff", "z0m_eff", 1, 4, 1, "any_discontinuous_space_1"},
  {"bl_weight_1dbl", "bl_weight_1dbl", "bl_weight_1dbl", 1, 4, 1, "any_discontinuous_space_1"},
  {"ls_rain", "ls_rain", "ls_rain", 1, 4, 1, "any_discontinuous_space_1"},
  {"ls_snow", "ls_snow", "ls_snow", 1, 4, 1, "any_discontinuous_space_1"},
  {"lsca_2d", "lsca_2d", "lsca_2d", 1, 4, 1, "any_discontinuous_space_1"},
  {"conv_rain", "conv_rain", "conv_rain", 1, 4, 1, "any_discontinuous_space_1"},
  {"conv_snow", "conv_snow", "conv_snow", 1, 4, 1, "any_discontinuous_space_1"},
  {"cca_2d", "cca_2d", "cca_2d", 1, 4, 1, "any_discontinuous_space_1"},
  {"ustar_implicit", "ustar_implicit", "ustar_implicit", 1, 4, 1, "any_discontinuous_space_1"},
  {"thermal_speed", "thermal_speed", "bl_extra__thermal_speed", 1, 4, 1, "any_discontinuous_space_1"},
  {"wind_gust", "wind_gust", "bl_extra__wind_gust", 1, 4, 1, "any_discontinuous_space_1"},
  {"scale_dep_wind_gust", "scale_dep_wind_gust", "bl_extra__scale_dep_wind_gust", 1, 4, 1, "any_discontinuous_space_1"},
  {"fog_fraction", "fog_fraction", "bl_extra__fog_fraction", 1, 4, 1, "any_discontinuous_space_1"},
  {"fog_fraction_ssi", "fog_fraction_ssi", "bl_extra__fog_fraction_ssi", 1, 4, 1, "any_discontinuous_space_1"},
  {"fog_fraction_land", "fog_fraction_land", "bl_extra__fog_fraction_land", 1, 4, 1, "any_discontinuous_space_1"},
  {"vis_prob_5km", "vis_prob_5km", "bl_extra__vis_prob_5km", 1, 4, 1, "any_discontinuous_space_1"},
  {"dew_point", "dew_point", "bl_extra__dew_point", 1, 4, 1, "any_discontinuous_space_1"},
  {"dew_point_ssi", "dew_point_ssi", "bl_extra__dew_point_ssi", 1, 4, 1, "any_discontinuous_space_1"},
  {"dew_point_land", "dew_point_land", "bl_extra__dew_point_land", 1, 4, 1, "any_discontinuous_space_1"},
  {"visibility_with_precip", "visibility_with_precip", "bl_extra__visibility_with_precip", 1, 4, 1, "any_discontinuous_space_1"},
  {"visibility_no_precip", "visibility_no_precip", "bl_extra__visibility_no_precip", 1, 4, 1, "any_discontinuous_space_1"},
  {"vis_with_precip_land", "vis_with_precip_land", "bl_extra__vis_with_precip_land", 1, 4, 1, "any_discontinuous_space_1"},
  {"vis_with_precip_ssi", "vis_with_precip_ssi", "bl_extra__vis_with_precip_ssi", 1, 4, 1, "any_discontinuous_space_1"},
  {"visibility_with_dust", "visibility_with_dust", "bl_extra__visibility_with_dust", 1, 4, 1, "any_discontinuous_space_1"},
  {"visibility_with_precip_dust", "visibility_with_precip_dust", "bl_extra__visibility_with_precip_dust", 1, 4, 1, "any_discontinuous_space_1"},
 }},
 // cosp_alg's one invoke (cosp_alg_mod.x90): the diagnostics are cosp_alg's local fields, held in the store as cosp__<name>
 // (an empty field when the diagnostic is not sampled); the layouts are the Fortran's (cosp.args of the capture).
 {"cosp", {
  {"pressure_in_wth", "pressure_in_wth", "pressure_in_wth", 1, 61344, 2, "wtheta"},
  {"temperature_in_wth", "temperature_in_wth", "temperature_in_wth", 1, 61344, 2, "wtheta"},
  {"rho_in_wth", "rho_in_wth", "rho_in_wth", 1, 61344, 2, "wtheta"},
  {"height_wth", "height_wth", "height_wth", 1, 61344, 2, "wtheta"},
  {"pressure_in_w3", "pressure_in_w3", "pressure_in_w3", 1, 60480, 1, "w3"},
  {"height_w3", "height_w3", "height_w3", 1, 60480, 1, "w3"},
  {"mr", "mr", "mr_n(imr_v)", 1, 61344, 2, "wtheta"},
  {"mr_1", "mr_1", "mr_n(imr_cl)", 1, 61344, 2, "wtheta"},
  {"mr_ice", "mr_ice", "mr_ice", 1, 61344, 2, "wtheta"},
  {"n_ice", "n_ice", "n_ice", 1, 61344, 2, "wtheta"},
  {"radiative_cloud_fraction", "radiative_cloud_fraction", "radiative_cloud_fraction", 1, 61344, 2, "wtheta"},
  {"liquid_fraction", "liquid_fraction", "liquid_fraction", 1, 61344, 2, "wtheta"},
  {"frozen_fraction", "frozen_fraction", "frozen_fraction", 1, 61344, 2, "wtheta"},
  {"radiative_conv_fraction", "radiative_conv_fraction", "radiative_conv_fraction", 1, 61344, 2, "wtheta"},
  {"conv_liquid_fraction", "conv_liquid_fraction", "conv_liquid_fraction", 1, 61344, 2, "wtheta"},
  {"conv_frozen_fraction", "conv_frozen_fraction", "conv_frozen_fraction", 1, 61344, 2, "wtheta"},
  {"conv_liquid_mmr", "conv_liquid_mmr", "conv_liquid_mmr", 1, 61344, 2, "wtheta"},
  {"conv_frozen_mmr", "conv_frozen_mmr", "conv_frozen_mmr", 1, 61344, 2, "wtheta"},
  {"conv_frozen_number", "conv_frozen_number", "conv_frozen_number", 1, 61344, 2, "wtheta"},
  {"sigma_ml", "sigma_ml", "sigma_ml", 1, 61344, 2, "wtheta"},
  {"sigma_mi", "sigma_mi", "sigma_mi", 1, 61344, 2, "wtheta"},
  {"cloud_drop_no_conc", "cloud_drop_no_conc", "cloud_drop_no_conc", 1, 61344, 2, "wtheta"},
  {"ls_rain_3d", "ls_rain_3d", "ls_rain_3d", 1, 61344, 2, "wtheta"},
  {"conv_rain_3d", "conv_rain_3d", "conv_rain_3d", 1, 61344, 2, "wtheta"},
  {"conv_snow_3d", "conv_snow_3d", "conv_snow_3d", 1, 61344, 2, "wtheta"},
  {"lit_fraction_cosp", "lit_fraction_cosp", "lit_fraction_cosp", 1, 864, 1, "any_discontinuous_space_1"},
  {"rand_seed", "rand_seed", "rand_seed", 3, 864, 1, "any_discontinuous_space_1"},
  {"n_cloud_layer", "n_cloud_layer", "n_cloud_layer", 3, 864, 1, "any_discontinuous_space_1"},
  {"sunlit_mask", "sunlit_mask", "cosp__sunlit_mask", 1, 864, 1, "any_discontinuous_space_1"},
  {"isccp_ctp_tau", "isccp_ctp_tau", "cosp__isccp_ctp_tau", 1, 42336, 1, "any_discontinuous_space_2"},
  {"calipso_low_cloud", "calipso_low_cloud", "cosp__calipso_low_cloud", 1, 864, 1, "any_discontinuous_space_1"},
  {"calipso_low_cloud_mask", "calipso_low_cloud_mask", "cosp__calipso_low_cloud_mask", 1, 864, 1, "any_discontinuous_space_1"},
  {"calipso_mid_cloud", "calipso_mid_cloud", "cosp__calipso_mid_cloud", 1, 864, 1, "any_discontinuous_space_1"},
  {"calipso_mid_cloud_mask", "calipso_mid_cloud_mask", "cosp__calipso_mid_cloud_mask", 1, 864, 1, "any_discontinuous_space_1"},
  {"calipso_high_cloud", "calipso_high_cloud", "cosp__calipso_high_cloud", 1, 864, 1, "any_discontinuous_space_1"},
  {"calipso_high_cloud_mask", "calipso_high_cloud_mask", "cosp__calipso_high_cloud_mask", 1, 864, 1, "any_discontinuous_space_1"},
  {"calipso_cf_40_lvls_liq", "calipso_cf_40_lvls_liq", "cosp__calipso_cf_40_lvls_liq", 1, 34560, 1, "any_discontinuous_space_3"},
  {"calipso_cf_40_lvls_ice", "calipso_cf_40_lvls_ice", "cosp__calipso_cf_40_lvls_ice", 1, 34560, 1, "any_discontinuous_space_3"},
  {"calipso_cf_40_lvls_undet", "calipso_cf_40_lvls_undet", "cosp__calipso_cf_40_lvls_undet", 1, 34560, 1, "any_discontinuous_space_3"},
  {"calipso_cf_40_lvls_mask", "calipso_cf_40_lvls_mask", "cosp__calipso_cf_40_lvls_mask", 1, 34560, 1, "any_discontinuous_space_3"},
  {"calipso_total_backscatter", "calipso_total_backscatter", "cosp__calipso_total_backscatter", 1, 3926016, 2, "any_discontinuous_space_4"},
  {"calipso_cfad_sr_40_lvls", "calipso_cfad_sr_40_lvls", "cosp__calipso_cfad_sr_40_lvls", 1, 518400, 1, "any_discontinuous_space_5"},
  {"cloud_thermal_absorptivity", "cloud_thermal_absorptivity", "cosp__cloud_thermal_absorptivity", 1, 61344, 2, "wtheta"},
  {"cloud_solar_extinction", "cloud_solar_extinction", "cosp__cloud_solar_extinction", 1, 61344, 2, "wtheta"},
 }},
 {"interp_edge.1", {
  {"sw_on", "sw_on", "", 0, 0, 0, ""},
  {"n_surf_interp", "n_surf_interp", "", 0, 0, 0, ""},
  {"surf_interp", "surf_interp", "surf_interp", 1, 44, 1, "any_discontinuous_space_1"},
  {"surf_interp_w2", "surf_interp_w2", "surf_interp_w2", 1, 176, 6, "any_space_1"},
  {"w2_rmultiplicity", "w2_rmultiplicity", "w2_rmultiplicity", 1, 1024, 6, "w2"},
 }},
};
#include "applications/gungho_model/atm_field_axes.inc"

constexpr int ncells_reference = 4;  // the 2x2 mesh the layout was recorded on
}  // namespace

double real_unset() {
  double x;
  std::memcpy(&x, &snan_bits, 8);
  return x;
}

Fld& Store::create(const std::string& name) {
  // (the row of the capture with this run's number of surface tiles, else the first)
  const LayoutInfo* li = nullptr;
  // (a row whose dofs per cell the capture could not settle, ndf < 0, is the last resort)
  auto rank = [&](const LayoutInfo& l) {
    const int n5 = l.nst % 5000;
    const int a = allocated ? allocated(name) : -1;
    return (a >= 0 && (l.count != 1) == (a == 1) ? 8 : 0) + (l.ndf > 0 ? 4 : 0) + ((n5 >= 1000) == rad ? 2 : 0) + (n5 % 1000 == nst ? 1 : 0);
  };
  for (const auto& l : layout_table) {
    if (name != l.field) continue;
    if (!li || rank(l) > rank(*li)) li = &l;
  }
  if (!li) throw std::runtime_error("atm physics: no layout recorded for field " + name);
  Fld f;
  f.name = name;
  f.is_int = li->type == 3;
  std::size_t n = 1;
  // (a negative space count of an empty field is values per level and one more)
  const int c = li->count < 0 ? -li->count * (nlayers + 1) : li->count == 1 ? (li->space_count < 0 ? -li->space_count * (nlayers + 1) : li->space_count) : li->count;
  // (a field the run allocates that the layouts hold only empty, the StratTrop chemistry: its empty row says which space it is in)
  if (li->count == 1 && !(allocated && allocated(name) == 1)) f.empty = true;
  if (c > 0) {
    // The space and its multidata size from the number of dofs per cell and of values the Fortran held
    // (the 2x2 mesh of the reference: 4 cells).
    lfric::FsKind kind;
    bool twod = false;
    int per = 0;  // values of one component of the field on this mesh
    // (count c of a row with ndf dofs per cell: the space, and the values of one component)
    const auto layout = [&name](const int cnt, const int ndf, lfric::FsKind& k, bool& td, int& p) {
      td = false;
      switch (ndf) {
        case 12: k = lfric::FsKind::W1; p = 1028; break;
        case 6: k = lfric::FsKind::W2; if (cnt % 1024 == 0) p = 1024; else { td = true; p = 16; } break;
        case 2: k = lfric::FsKind::Wtheta; p = 344; break;
        case 1: k = lfric::FsKind::W3; if (cnt % 340 == 0) p = 340; else { td = true; p = 4; } break;
        default: throw std::runtime_error("atm physics: field " + name + " is in a space that is not ported");
      }
      if (cnt % p != 0) throw std::runtime_error("atm physics: odd layout for field " + name);
    };
    layout(c, li->ndf, kind, twod, per);
    f.ndata = c / per;
    // The multidata size: the run's size of the field's axis (make_spec takes it from the metadata), where the
    // metadata gives one. Otherwise the captured size, which is the run's only if it was recorded for the run's
    // number of surface tiles or does not depend on it.
    // (only the axes sized by the surface tiles and plant types: the band and level axes stay as captured)
    static const std::set<std::string> tile_axes = {"surface_tiles", "sea_ice_categories", "land_tiles", "plant_func_types",
                                                    "snow_layers_and_tiles", "soil_levels_and_tiles", "land_tile_rad_band"};
    // (the RADAER modes: l_radaer gives the aerosol-mode radiation fields 6 modes; the captures hold one)
    // (photol_species: the photolysis reactions of StratTrop, one value for the other chemistry schemes)
    static const std::set<std::string> mode_axes = {"aero_modes", "sw_bands_aero_modes", "lw_bands_aero_modes", "aod_wavel", "horizon_angles", "horizon_aspects",
                                                    "photol_species"};
    // (photol_rates has its axis through its grid, full_level_face_grid_photol_species, which the table does not follow)
    const std::string axis_name = name == "photol_rates" ? "photol_species"
                                  : field_axis_table.count(name) ? field_axis_table.at(name) : std::string();
    if (!axis_name.empty() && mode_axes.count(axis_name) && axis_size) {
      const int nd = axis_size(axis_name);
      if (nd > 0) f.ndata = nd;
    } else if (!axis_name.empty() && tile_axes.count(axis_name) && axis_size) {
      const int nd = axis_size(axis_name);
      if (nd > 0) {
        if (li->nst % 5000 % 1000 == nst && nd != f.ndata)
          throw std::runtime_error("atm physics: field " + name + " has " + std::to_string(nd) + " values per point on axis " +
                                   axis_name + " but the capture recorded " + std::to_string(f.ndata));
        f.ndata = nd;
      }
    } else if (li->nst % 5000 % 1000 != nst && li->count != 1) {
      for (const auto& l : layout_table) {
        if (name != l.field || l.count <= 1 || l.ndf <= 0 || ((l.nst % 5000 >= 1000) != rad)) continue;
        lfric::FsKind k2;
        bool td2;
        int p2 = 0;
        layout(l.count, l.ndf, k2, td2, p2);
        if (l.count / p2 != f.ndata)
          throw std::runtime_error("atm physics: the size of field " + name + " with " + std::to_string(nst) +
                                   " surface tiles is not ported");
      }
    }
    f.fs = get_space(kind, twod);
    f.ndf = f.fs->ndf();
    f.nlay = f.fs->nlayers();
    n = std::size_t(f.fs->undf()) * f.ndata;
    // (the table holds the counts of the 85-level BOMEX capture, so `per` above is that case's values per component;
    // a case with other levels has the same ndata and its own undf)
    if (f.empty) n = 1;
  }
  // (a size gone wrong would take the machine's memory before anything else failed)
  if (n > std::size_t(1) << 28)
    throw std::runtime_error("atm physics: field " + name + " would hold " + std::to_string(n) + " values (" +
                             std::to_string(f.ndata) + " per dof): its layout is not ported");
  if (f.is_int)
    f.i.assign(n, f.empty ? 0 : imdi);
  else
    f.r.assign(n, f.empty ? 0.0 : real_unset());
  f.r.set_name(name);
  return f_[name] = std::move(f);
}

Fld& Store::create_2d(const std::string& name, int ndata) {
  Fld f;
  f.name = name;
  f.ndata = ndata;
  f.fs = get_space(lfric::FsKind::W3, true);
  f.ndf = f.fs->ndf();
  f.nlay = f.fs->nlayers();
  f.r.assign(std::size_t(f.fs->undf()) * ndata, real_unset());
  f.r.set_name(name);
  return f_[name] = std::move(f);
}

Fld& Store::add(Fld f) {
  const std::string name = f.name;
  f.r.set_name(name);
  return f_[name] = std::move(f);
}

Fld& Store::create_like(const std::string& name, const Fld& like) {
  if (resident::active() && !like.is_int) {
    // The same without reading `like`'s values, and with the memory of the field that had the name (which may be `like`), so that a
    // field made again each step stays on the device if that is where it is used.
    Fld f;
    f.name = name;
    f.empty = like.empty;
    f.fs = like.fs;
    f.ndata = like.ndata;
    f.ndf = like.ndf;
    f.nlay = like.nlay;
    const std::size_t n = like.r.size();
    const auto old = f_.find(name);
    if (old != f_.end() && !old->second.is_int && old->second.r.size() == n) f.r = std::move(old->second.r);
    else f.r.assign(n, 0.0);
    f.r.set_name(name);
    setval(f, f.empty ? 0.0 : real_unset());
    return f_[name] = std::move(f);
  }
  Fld f = like;
  f.name = name;
  if (f.is_int)
    f.i.assign(f.i.size(), f.empty ? 0 : imdi);
  else
    f.r.assign(f.r.size(), f.empty ? 0.0 : real_unset());
  f.r.set_name(name);
  return f_[name] = std::move(f);
}

const Store::CellMap& Store::cell_map(const Fld& f) {
  CellMap& m = cell_maps_[{f.fs.get(), f.ndf, f.ndata, ncells, false}];
  if (!m.fs) {
    std::vector<std::int32_t> map(std::size_t(f.ndf) * ncells);
    for (int c = 0; c < ncells; ++c)
      for (int df = 0; df < f.ndf; ++df) map[std::size_t(c) * f.ndf + df] = fortran_map(f, c, df);
    m.map = std::move(map);
    m.fs = f.fs;  // (last: the entry counts as made from here on)
  }
  return m;
}

const Store::CellMap& Store::stencil_map(const Fld& f) {
  CellMap& m = cell_maps_[{f.fs.get(), f.ndf, f.ndata, ncells, true}];
  if (!m.fs) {
    const auto& st = f.fs->stencil_region(1);
    const auto ls = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), st.local_size);
    const auto dm = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), st.dofmap);
    int maxsize = 1;
    for (int c = 0; c < ncells; ++c) maxsize = std::max(maxsize, ls(c));
    std::vector<std::int32_t> map(std::size_t(f.ndf) * maxsize * ncells, 0);
    for (int c = 0; c < ncells; ++c)
      for (int k = 0; k < ls(c); ++k)
        for (int df = 0; df < f.ndf; ++df) {
          const int b = dm(c, k, df);
          int v = b + 1;
          if (f.ndata != 1) {
            int ref = df;
            if (f.ndf == 2 && df == 1) ref = 0;
            if (f.ndf == 6 && df == 5) ref = 4;
            if (f.ndf == 12 && df >= 8) ref = df - 8;
            const int bb = dm(c, k, ref);
            v = bb * f.ndata + 1 + (b - bb);
          }
          map[std::size_t(df) + std::size_t(f.ndf) * (k + std::size_t(maxsize) * c)] = v;
        }
    m.map = std::move(map);
    m.stencil_size = maxsize;
    m.fs = f.fs;
  }
  return m;
}

Fld& Store::operator[](const std::string& name) {
  auto it = f_.find(name);
  if (it == f_.end()) throw std::runtime_error("atm physics: no field " + name + " in the store");
  return it->second;
}

namespace {
// Where a loop over whole fields runs (LFRIC_RESIDENT; else always on the host): on the device when a kernel there uses the field it
// writes, or when one of its fields has its current values there.
bool on_device(const Fld& written, std::initializer_list<const Fld*> read) {
  if (!resident::active()) return false;
  if (written.r.used_by_device() || written.r.latest_on_device()) return true;
  for (const Fld* f : read)
    if (f->r.latest_on_device()) return true;
  return false;
}

// Names what runs, for the check's messages and the count of bytes.
struct Running {
  explicit Running(const std::string& what) { resident::running(what); }
  ~Running() { resident::running(""); }
  Running(const Running&) = delete;
  Running& operator=(const Running&) = delete;
};

// f(k) for k = 0 .. n - 1 on the device, finished on return. (With LFRIC_RESIDENT=check in a CPU build: on the host's threads.)
template <class F>
void device_values(const char* what, const std::size_t n, const F& f) {
  Kokkos::parallel_for(what, Kokkos::RangePolicy<>(0, n), f);
  Kokkos::fence();
}
namespace hn = lfric::physics::hostnan;
}  // namespace

void Store::setval(Fld& f, double v) {
  if (f.is_int) throw std::runtime_error("atm physics: setval of a real into integer field " + f.name);
  const std::size_t n = f.r.size();
  if (on_device(f, {})) {
    const Running run("setval_c");
    double* p = f.r.device_overwrite();
    device_values("setval_c", n, KOKKOS_LAMBDA(const std::size_t k) { p[k] = v; });
    return;
  }
  double* p = f.r.host_overwrite();
  std::fill(p, p + n, v);
}
void Store::setval(Fld& f, std::int32_t v) {
  if (!f.is_int) throw std::runtime_error("atm physics: setval of an integer into real field " + f.name);
  std::fill(f.i.begin(), f.i.end(), v);
}

namespace {
void check_like(const Fld& a, const Fld& b, const char* op) {
  if (a.count() != b.count() || a.is_int != b.is_int)
    throw std::runtime_error(std::string("atm physics: ") + op + " of fields " + a.name + " and " + b.name + " of different layouts");
}
}  // namespace

// (The reads are announced before the write: a field may be both, x = y + x.)
void setval_X(Fld& x, const Fld& y) {
  check_like(x, y, "setval_X");
  if (!x.is_int && &x != &y && on_device(x, {&y})) {
    const Running run("setval_X");
    const double* yv = y.r.device_read();
    double* xv = x.r.device_overwrite();
    device_values("setval_X", x.r.size(), KOKKOS_LAMBDA(const std::size_t k) { xv[k] = yv[k]; });
    return;
  }
  if (x.is_int) x.i = y.i; else x.r = y.r;
}
void inc_X_plus_Y(Fld& x, const Fld& y) {
  check_like(x, y, "inc_X_plus_Y");
  const std::size_t n = x.r.size();
  if (on_device(x, {&y})) {
    const Running run("inc_X_plus_Y");
    const double* yv = y.r.device_read();
    double* xv = x.r.device_write();
    device_values("inc_X_plus_Y", n, KOKKOS_LAMBDA(const std::size_t k) { xv[k] = hn::add(xv[k], yv[k]); });
    return;
  }
  const double* yv = y.r.data();
  double* xv = x.r.data();
  for (std::size_t k = 0; k < n; ++k) xv[k] = xv[k] + yv[k];
}
void X_plus_Y(Fld& z, const Fld& x, const Fld& y) {
  check_like(z, x, "X_plus_Y"); check_like(x, y, "X_plus_Y");
  const std::size_t n = z.r.size();
  if (on_device(z, {&x, &y})) {
    const Running run("X_plus_Y");
    const double* xv = x.r.device_read();
    const double* yv = y.r.device_read();
    double* zv = &z == &x || &z == &y ? z.r.device_write() : z.r.device_overwrite();
    device_values("X_plus_Y", n, KOKKOS_LAMBDA(const std::size_t k) { zv[k] = hn::add(xv[k], yv[k]); });
    return;
  }
  const double* xv = x.r.data();
  const double* yv = y.r.data();
  double* zv = &z == &x || &z == &y ? z.r.data() : z.r.host_overwrite();
  for (std::size_t k = 0; k < n; ++k) zv[k] = xv[k] + yv[k];
}
void X_minus_Y(Fld& z, const Fld& x, const Fld& y) {
  check_like(z, x, "X_minus_Y"); check_like(x, y, "X_minus_Y");
  const std::size_t n = z.r.size();
  if (on_device(z, {&x, &y})) {
    const Running run("X_minus_Y");
    const double* xv = x.r.device_read();
    const double* yv = y.r.device_read();
    double* zv = &z == &x || &z == &y ? z.r.device_write() : z.r.device_overwrite();
    device_values("X_minus_Y", n, KOKKOS_LAMBDA(const std::size_t k) { zv[k] = hn::subtract(xv[k], yv[k]); });
    return;
  }
  const double* xv = x.r.data();
  const double* yv = y.r.data();
  double* zv = &z == &x || &z == &y ? z.r.data() : z.r.host_overwrite();
  for (std::size_t k = 0; k < n; ++k) zv[k] = xv[k] - yv[k];
}
void X_times_Y(Fld& z, const Fld& x, const Fld& y) {
  check_like(z, x, "X_times_Y"); check_like(x, y, "X_times_Y");
  const std::size_t n = z.r.size();
  if (on_device(z, {&x, &y})) {
    const Running run("X_times_Y");
    const double* xv = x.r.device_read();
    const double* yv = y.r.device_read();
    double* zv = &z == &x || &z == &y ? z.r.device_write() : z.r.device_overwrite();
    device_values("X_times_Y", n, KOKKOS_LAMBDA(const std::size_t k) { zv[k] = hn::multiply(xv[k], yv[k]); });
    return;
  }
  const double* xv = x.r.data();
  const double* yv = y.r.data();
  double* zv = &z == &x || &z == &y ? z.r.data() : z.r.host_overwrite();
  for (std::size_t k = 0; k < n; ++k) zv[k] = xv[k] * yv[k];
}
void X_divideby_Y(Fld& z, const Fld& x, const Fld& y) {
  check_like(z, x, "X_divideby_Y"); check_like(x, y, "X_divideby_Y");
  const std::size_t n = z.r.size();
  if (on_device(z, {&x, &y})) {
    const Running run("X_divideby_Y");
    const double* xv = x.r.device_read();
    const double* yv = y.r.device_read();
    double* zv = &z == &x || &z == &y ? z.r.device_write() : z.r.device_overwrite();
    device_values("X_divideby_Y", n, KOKKOS_LAMBDA(const std::size_t k) { zv[k] = hn::divide(xv[k], yv[k]); });
    return;
  }
  const double* xv = x.r.data();
  const double* yv = y.r.data();
  double* zv = &z == &x || &z == &y ? z.r.data() : z.r.host_overwrite();
  for (std::size_t k = 0; k < n; ++k) zv[k] = xv[k] / yv[k];
}
void inc_X_minus_bY(Fld& x, double b, const Fld& y) {
  check_like(x, y, "inc_X_minus_bY");
  const std::size_t n = x.r.size();
  if (on_device(x, {&y})) {
    const Running run("inc_X_minus_bY");
    const double* yv = y.r.device_read();
    double* xv = x.r.device_write();
    device_values("inc_X_minus_bY", n, KOKKOS_LAMBDA(const std::size_t k) { xv[k] = hn::subtract(xv[k], hn::multiply(b, yv[k])); });
    return;
  }
  const double* yv = y.r.data();
  double* xv = x.r.data();
  for (std::size_t k = 0; k < n; ++k) xv[k] = xv[k] - b * yv[k];
}
void inc_a_times_X(double a, Fld& x) {
  const std::size_t n = x.r.size();
  if (on_device(x, {})) {
    const Running run("inc_a_times_X");
    double* xv = x.r.device_write();
    device_values("inc_a_times_X", n, KOKKOS_LAMBDA(const std::size_t k) { xv[k] = hn::multiply(a, xv[k]); });
    return;
  }
  double* xv = x.r.data();
  for (std::size_t k = 0; k < n; ++k) xv[k] = a * xv[k];
}
void inc_X_divideby_Y(Fld& x, const Fld& y) {
  check_like(x, y, "inc_X_divideby_Y");
  const std::size_t n = x.r.size();
  if (on_device(x, {&y})) {
    const Running run("inc_X_divideby_Y");
    const double* yv = y.r.device_read();
    double* xv = x.r.device_write();
    device_values("inc_X_divideby_Y", n, KOKKOS_LAMBDA(const std::size_t k) { xv[k] = hn::divide(xv[k], yv[k]); });
    return;
  }
  const double* yv = y.r.data();
  double* xv = x.r.data();
  for (std::size_t k = 0; k < n; ++k) xv[k] = xv[k] / yv[k];
}

void clip_negative(Fld& f, const int nowned) {
  if (f.empty || f.is_int || !f.fs || f.ndata != 1) throw std::runtime_error("atm physics: clip_negative of " + f.name + ": not a single-valued real field");
  const int levels = f.fs->kind() == lfric::FsKind::Wtheta ? f.nlay + 1 : f.nlay;
  for (int c = 0; c < nowned; ++c) {
    double* column = &f.r[std::size_t(f.fs->dofmap_host(c, 0))];
    for (int k = 0; k < levels; ++k)
      if (column[k] < 0.0) column[k] = 0.0;
  }
}

void import_field(Fld& f, const lfric::Field& p, int /*ncells*/) {
  const auto d = p.data();
  if (f.fs.get() != &p.fs() && f.fs->undf() != p.fs().undf())
    throw std::runtime_error("atm physics: field " + f.name + " is in another space than the model's");
  const std::size_t n = f.r.size();
  if (on_device(f, {})) {
    const Running run("import_field");
    double* v = f.r.device_overwrite();
    device_values("import_field", n, KOKKOS_LAMBDA(const std::size_t k) { v[k] = d(k); });
    return;
  }
  double* v = f.r.host_overwrite();
  for (std::size_t k = 0; k < n; ++k) v[k] = d(k);
}

void export_field(const Fld& f, const lfric::Field& p, int /*ncells*/) {
  const auto d = p.data();
  if (f.fs->undf() != p.fs().undf()) throw std::runtime_error("atm physics: field " + f.name + " is in another space than the model's");
  const std::size_t n = f.r.size();
  if (on_device(f, {})) {
    const Running run("export_field");
    const double* v = f.r.device_read();
    device_values("export_field", n, KOKKOS_LAMBDA(const std::size_t k) { d(k) = v[k]; });
    p.set_dirty();
    return;
  }
  const double* v = f.r.data();
  for (std::size_t k = 0; k < n; ++k) d(k) = v[k];
  p.set_dirty();
}


void Store::check_residency() const {
  if (resident::mode() != resident::Mode::check) return;
  for (const auto& [name, f] : f_)
    if (!f.is_int) f.r.check();
}

void Store::halo_exchange(const std::string& name) {
  Fld& f = (*this)[name];
  if (f.empty || !f.fs || f.is_int) throw std::runtime_error("atm physics: halo exchange of " + name + ": not a real field");
  if (nhalo1 == nowned) return;  // (one process: no halo)
  const std::size_t undf = std::size_t(f.fs->undf());
  if (f.ndata > 1 && f.nlay != 1)
    throw std::runtime_error("atm physics: halo exchange of the multidata field " + name + " with levels is not ported");
  // one exchange per value of a dof (a 2D multidata field holds value j of dof b at b * ndata + j)
  double* v = f.r.data();
  lfric::Field tmp(f.fs, name);
  auto d = tmp.data();
  for (int j = 0; j < f.ndata; ++j) {
    for (std::size_t b = 0; b < undf; ++b) d(b) = v[b * f.ndata + j];
    tmp.halo_exchange(1);
    for (std::size_t b = 0; b < undf; ++b) v[b * f.ndata + j] = d(b);
  }
}

namespace {
// LFRIC_PHYS_TIMING=1: the wall time of each call site (argument set-up and kernel), printed at exit.
struct PhysTiming {
  struct Site {
    double total = 0.0;   // the whole call site
    double kernel = 0.0;  // of which the kernel (kcap::call); the rest builds the argument record and copies back
    long calls = 0;
  };
  std::map<std::string, Site> t;
  ~PhysTiming() {
    if (t.empty()) return;
    std::vector<std::pair<double, std::string>> v;
    double total = 0.0, kernel = 0.0;
    for (const auto& [k, x] : t) {
      v.emplace_back(x.total, k);
      total += x.total;
      kernel += x.kernel;
    }
    std::sort(v.rbegin(), v.rend());
    std::fprintf(stderr, "physics call sites: %.3f s in all, %.3f s in the kernels\n", total, kernel);
    for (const auto& [sec, k] : v)
      std::fprintf(stderr, "  %-32s %9.3f s %6ld calls  (kernel %.3f s)\n", k.c_str(), sec, t[k].calls, t[k].kernel);
  }
};
PhysTiming& phys_timing() {
  static PhysTiming pt;
  return pt;
}
const bool phys_timing_on = std::getenv("LFRIC_PHYS_TIMING") != nullptr;

// The kernels that have a device version, and the switch that turns it on where the kernel does not say so itself by registering as a
// device kernel (LFRIC_KCAP_DEVICE_KERNEL and the like).
const std::map<std::string, const char*>& device_versions() {
  static const std::map<std::string, const char*> v = {
      {"mphys", "LFRIC_MPHYS_DEVICE"},           {"jules_exp", "LFRIC_SURFACE_DEVICE"},
      {"jules_imp", "LFRIC_SURFACE_IMP_DEVICE"}, {"jules_extra", "LFRIC_SURFACE_EXTRA_DEVICE"},
      {"spectral_gwd", "LFRIC_SPECTRAL_DEVICE"}, {"orographic_drag", "LFRIC_OROGRAPHIC_DEVICE"},
      {"bl_exp", nullptr},      {"bl_imp", nullptr},      {"bl_exp_du", nullptr},         {"bl_imp_du", nullptr}, {"bl_imp2", nullptr},
      {"sw_rad_tile", nullptr}, {"pc2_checks", nullptr},  {"pc2_conv_coupling", nullptr}, {"conv_gr", nullptr}};
  return v;
}

// With LFRIC_RESIDENT: whether a call gets its fields where the device has them. A kernel that then decides to run on the host all the
// same works on the same memory. In a CPU build (LFRIC_RESIDENT=check) every kernel that has a device version does.
bool resident_call(const std::string& key) {
  const std::string kernel = key.substr(0, key.find('.'));
  const auto v = device_versions().find(kernel);
  if (!lfric::physics::devphys::enabled()) return resident::mode() == resident::Mode::check && v != device_versions().end();
  if (v == device_versions().end() || !v->second) return kcap::is_device_kernel(key);
  const char* e = std::getenv(v->second);
  return e && e[0] == '1';
}
}  // namespace

void Store::call(const std::string& key, const std::map<std::string, Sc>& sc, const Alias& alias, int loop_stop) {
  const auto t0 = std::chrono::steady_clock::now();
  struct Stop {
    const std::string& key;
    std::chrono::steady_clock::time_point t0;
    double kernel = 0.0;
    ~Stop() {
      if (!phys_timing_on) return;
      auto& x = phys_timing().t[key];
      x.total += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      x.kernel += kernel;
      ++x.calls;
    }
  } timer{key, t0};
  const SiteInfo* site = nullptr;
  for (const auto& s : site_table)
    if (key == s.key) site = &s;
  for (const auto& s : hand_site_table)
    if (key == s.key) site = &s;
  if (!site) throw std::runtime_error("atm physics: call site " + key + " has no argument table");

  // The fields of the call, by their PSy-layer variable; and the distinct
  // function spaces of the kernel's arguments (a fixed space or one of the
  // metadata's ANY_SPACE_n) in order of first appearance: the (ndf, undf,
  // map) triples of the call follow them.
  std::map<std::string, Fld*> by_psy;
  // Which of them the kernel only reads (atm_access.inc; without a row none: each counts as written)
  std::map<std::string, bool> read_only;
  const auto access_row = access_table.find(key);
  const std::string* access = access_row == access_table.end() ? nullptr : &access_row->second;
  if (access && access->size() != site->args.size())
    throw std::runtime_error("atm physics: " + key + ": atm_access.inc is out of date (tools/gen_atm_access.py)");
  struct Space {
    std::string label;
    const Fld* f = nullptr;
    int empty_ndf = 0;  // dofs of a space whose fields are all empty, when it has several
  };
  std::vector<Space> spaces;
  for (const auto& a : site->args) {
    if (std::string(a.field).empty()) continue;
    std::string name = a.field;
    auto al = alias.find(a.expr);
    if (al != alias.end()) name = al->second;
    Fld* f = &(*this)[name];
    by_psy[a.psy] = f;
    if (access) read_only[a.psy] = access->at(std::size_t(&a - site->args.data())) == 'r';
    Space* sp = nullptr;
    for (auto& s : spaces)
      if (s.label == a.space) sp = &s;
    if (!sp) {
      spaces.push_back({a.space, nullptr});
      sp = &spaces.back();
    }
    if (!sp->f && f->fs) sp->f = f;
    if (a.ndf > 1 && sp->empty_ndf == 0) sp->empty_ndf = a.ndf;
  }
  {
    std::size_t n_ndf = 0;
    for (const auto& a : kcap::site_args(key))
      if (a.name.rfind("ndf_", 0) == 0) ++n_ndf;
    if (n_ndf != spaces.size())
      throw std::runtime_error("atm physics: " + key + ": the call has " + std::to_string(n_ndf) + " spaces but its fields are in " +
                               std::to_string(spaces.size()));
  }
  kcap::Record rec;
  // A kernel with a device runner gets the fields by reference (they are in managed memory), unless two of its
  // arguments are the same field: copies would keep them apart, references would not.
  const bool track = resident::active();
  bool zero_copy = track ? resident_call(key) : kcap::is_device_kernel(key) && lfric::physics::devphys::enabled();
  bool distinct = true;
  if (zero_copy || track) {
    std::set<const Fld*> seen;
    for (const auto& kv : by_psy) distinct = distinct && seen.insert(kv.second).second;
    zero_copy = zero_copy && distinct;
  }
  const Running run(zero_copy ? "kernel " + key : "host kernel " + key);
  if (resident::counting() && device_versions().count(key.substr(0, key.find('.')))) {
    for (const auto& [psy, f] : by_psy)
      if (!f->is_int && !f->empty) resident::count_arguments(f->name, f->r.size() * 8, !read_only[psy]);
  }
  const int stop = loop_stop < 0 ? nowned : loop_stop;
  std::size_t triple = 0;
  rec.put_i4("kcap_loop_start", 1);
  rec.put_i4("kcap_loop_stop", stop);
  const auto& margs = kcap::site_args(key);
  for (std::size_t ia = 0; ia < margs.size(); ++ia) {
    const kcap::Arg& a = margs[ia];
    if (a.literal || a.name.empty()) continue;
    const std::string& n = a.name;
    auto starts = [&](const char* p) { return n.rfind(p, 0) == 0; };
    auto buddy_sea = [&] {
      std::string b = config ? config->get_string("jules_sea_seaice", "buddy_sea", "off") : "off";
      for (char& ch : b) ch = char(std::tolower(static_cast<unsigned char>(ch)));
      return b == "on";
    };
    // depth-0 region stencils (each cell its own) on a mesh of one cell, and in jules_exp without buddy_sea
    // (jules_exp_alg's stencil_depth); else depth 1
    const bool depth0 = ncells <= 1 || (key.rfind("jules_exp", 0) == 0 && !buddy_sea());
    if (n == "kcap_loop_start") {
      rec.put_i4(n, 1);
    } else if (n == "kcap_loop_stop") {
      rec.put_i4(n, stop);
    } else if (n == "ncell_2d_no_halos" || n == "ncells") {
      rec.put_i4(n, nowned);
    } else if (n == "ncells_halo") {
      // jules_exp: last_halo_cell(stencil_depth), the depth 1 with buddy_sea on
      rec.put_i4(n, buddy_sea() ? nhalo1 : nowned);
    } else if (n == "nlayers") {
      rec.put_i4(n, nlayers);
    } else if (starts("nlayers_")) {
      auto it = by_psy.find(n.substr(8));
      if (it == by_psy.end()) throw std::runtime_error("atm physics: " + key + ": " + n + " names no field of the call");
      rec.put_i4(n, it->second->nlay);
    } else if (starts("ndf_") || starts("undf_") || starts("map_")) {
      if (starts("ndf_")) ++triple;
      if (triple == 0 || triple > spaces.size())
        throw std::runtime_error("atm physics: " + key + ": " + n + " has no space in the call's fields");
      if (!spaces[triple - 1].f) {
        // every field of the space is empty (a diagnostic that is not sampled): the kernel never reads the space, so
        // it gets a single dof of a single value
        const int en = spaces[triple - 1].empty_ndf;
        if (en > 1) {
          // (dofs without values: the reference's map runs 1, 2, ... in every cell)
          if (starts("ndf_")) rec.put_i4(n, en);
          else if (starts("undf_")) rec.put_i4(n, 0);
          else {
            std::vector<std::int32_t> map(std::size_t(en) * ncells);
            for (int c = 0; c < ncells; ++c)
              for (int df = 0; df < en; ++df) map[std::size_t(c) * en + df] = 1 + df;
            rec.put_i4(n, map.data(), map.size(), {en, ncells, 0});
          }
        } else if (starts("ndf_") || starts("undf_")) {
          rec.put_i4(n, 1);
        } else {
          const std::vector<std::int32_t> map(std::size_t(ncells), 1);
          rec.put_i4(n, map.data(), map.size(), {1, ncells, 0});
        }
        continue;
      }
      const Fld& f = *spaces[triple - 1].f;
      if (starts("ndf_")) {
        rec.put_i4(n, f.ndf);
      } else if (starts("undf_")) {
        rec.put_i4(n, f.fs->undf() * f.ndata);
      } else {
        const std::vector<std::int32_t>& map = cell_map(f).map;
        rec.put_i4(n, map.data(), map.size(), {f.ndf, ncells, 0});  // (a copy: a kernel cannot change the kept map)
      }
    } else if (n.size() > 13 && n.compare(n.size() - 13, 13, "_stencil_size") == 0) {
      // a mesh of one cell: depth-0 stencils (each cell is its own); else the depth-1 region stencil of the field's
      // space (the 3x3 block of cells, less at the corners of the cubed sphere)
      auto it = by_psy.find(n.substr(0, n.size() - 13));
      std::vector<std::int32_t> sizes(ncells, 1);
      if (!depth0 && it != by_psy.end() && it->second->fs) {
        const auto& st = it->second->fs->stencil_region(1);
        const auto ls = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), st.local_size);
        for (int c = 0; c < ncells; ++c) sizes[c] = ls(c);
      }
      rec.put_i4(n, sizes.data(), sizes.size());
    } else if (n.size() > 15 && n.compare(n.size() - 15, 15, "_stencil_dofmap") == 0) {
      auto it = by_psy.find(n.substr(0, n.size() - 15));
      if (it == by_psy.end()) throw std::runtime_error("atm physics: " + key + ": " + n + " names no field of the call");
      const Fld& f = *it->second;
      if (!depth0) {
        const CellMap& m = stencil_map(f);
        rec.put_i4(n, m.map.data(), m.map.size(), {f.ndf, m.stencil_size, ncells});
      } else {
        const std::vector<std::int32_t>& map = cell_map(f).map;
        rec.put_i4(n, map.data(), map.size(), {f.ndf, 1, ncells});
      }
    } else {
      std::string psy = n;
      if (psy.size() > 5 && psy.compare(psy.size() - 5, 5, "_data") == 0) psy.resize(psy.size() - 5);
      auto it = by_psy.find(psy);
      if (it != by_psy.end()) {
        Fld& f = *it->second;
        if (f.is_int)
          rec.put_i4(n, f.i.data(), f.i.size());
        else if (zero_copy && track)  // (LFRIC_RESIDENT: this is the announcement, rule 3 of support/resident.hpp)
          rec.put_r8_ref(n, read_only[psy] ? const_cast<double*>(f.r.device_read()) : f.r.device_write(), f.r.size());
        else if (track)
          rec.put_r8(n, std::as_const(f.r).data(), f.r.size());
        else if (zero_copy)
          rec.put_r8_ref(n, f.r.data(), f.r.size());
        else
          rec.put_r8(n, f.r.data(), f.r.size());
      } else {
        auto s = sc.find(n);
        if (s == sc.end()) throw std::runtime_error("atm physics: " + key + ": no value for scalar argument " + n);
        switch (s->second.kind) {
          case Sc::Real: rec.put_r8(n, s->second.d); break;
          case Sc::Int: rec.put_i4(n, s->second.i); break;
          case Sc::Bool: rec.put_l4(n, s->second.b); break;
        }
      }
    }
  }
  {
    const auto k0 = std::chrono::steady_clock::now();
    kcap::call(key, rec, *config);
    timer.kernel = std::chrono::duration<double>(std::chrono::steady_clock::now() - k0).count();
  }
  for (auto& [psy, f] : by_psy) {
    const std::string n = psy + "_data";
    const std::string rn = rec.has(n) ? n : psy;
    if (!rec.has(rn)) continue;
    if (f->is_int) {
      rec.take_i4(rn, f->i.data());
    } else if (track) {
      if (zero_copy) continue;  // (it worked on the field itself)
      // An argument the kernel left as it was: the field stays current where it is. (Compared, not taken from the access table.)
      const kcap::Array& a = rec.get(rn);
      if (distinct && std::memcmp(a.data(), std::as_const(f->r).data(), a.size_bytes()) == 0) continue;
      rec.take_r8(rn, f->r.data());
    } else {
      rec.take_r8(rn, f->r.data());
    }
  }
}

void Store::orographic_drag(const std::map<std::string, std::string>& names, int gw_segment) {
  const auto t0 = std::chrono::steady_clock::now();
  struct Stop {
    std::chrono::steady_clock::time_point t0;
    ~Stop() {
      if (!phys_timing_on) return;
      auto& x = phys_timing().t["orographic_drag"];
      const double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      x.total += dt;
      x.kernel += dt;
      ++x.calls;
    }
  } timer{t0};
  auto F = [&](const char* arg) -> Fld& { return (*this)[names.at(arg)]; };
  const Fld& sd = F("sd_orog");
  // the columns with orography
  std::vector<std::int32_t> cells;
  for (int c = 0; c < nowned; ++c)
    if (sd.r[std::size_t(fortran_map(sd, c, 0)) - 1] > 0.0) cells.push_back(c + 1);
  const int applicable = int(cells.size());
  if (applicable == 0) return;
  // segments of gw_segment columns (the psykal_lite invoke: 1 when gw_segment is out of range)
  const int seg_target = (gw_segment <= 0 || gw_segment > applicable) ? 1 : gw_segment;
  const char* real_args[] = {"du_blk", "dv_blk", "du_orog_gwd", "dv_orog_gwd", "dtemp_blk", "dtemp_orog_gwd", "u_in_w3", "v_in_w3",
                             "wetrho_in_w3", "theta_in_wth", "exner_in_w3", "sd_orog", "grad_xx_orog", "grad_xy_orog", "grad_yy_orog",
                             "mr_v", "mr_cl", "mr_ci", "height_w3", "height_wth"};
  const bool in_place = resident::active() && resident_call("orographic_drag");
  const Running run(in_place ? "kernel orographic_drag" : "host kernel orographic_drag");
  // One record for all the columns: each column writes only its own dofs (copying every field per column made this
  // cost columns x field size).
  kcap::Record rec;
  {
    rec.put_i4("loop_upper_bound", nowned);
    rec.put_i4("nlayers", nlayers);
    // (the first six are the kernel's outputs; no two arguments are the same field)
    for (std::size_t k = 0; k < std::size(real_args); ++k) {
      const char* a = real_args[k];
      Fld& f = F(a);
      if (resident::counting()) resident::count_arguments(f.name, f.r.size() * 8, k < 6);
      if (in_place) rec.put_r8_ref(a, k < 6 ? f.r.device_write() : const_cast<double*>(f.r.device_read()), f.r.size());
      else rec.put_r8(a, std::as_const(f.r).data(), f.r.size());
    }
    for (const char* a : {"taux_blk", "tauy_blk", "taux_gwd", "tauy_gwd"}) {  // (stresses: diagnostics, empty when not sampled)
      Fld& tau = F(a);
      if (tau.empty) {
        rec.put_r8(a, 0.0);
        continue;
      }
      if (resident::counting()) resident::count_arguments(tau.name, tau.r.size() * 8, true);
      if (in_place) rec.put_r8_ref(a, tau.r.device_write(), tau.r.size());
      else rec.put_r8(a, std::as_const(tau.r).data(), tau.r.size());
    }
    auto triple = [&](const char* suffix, const Fld& f) {
      const std::vector<std::int32_t>& map = cell_map(f).map;
      rec.put_i4(std::string("ndf_") + suffix, f.ndf);
      rec.put_i4(std::string("undf_") + suffix, f.fs->undf() * f.ndata);
      rec.put_i4(std::string("map_") + suffix, map.data(), map.size(), {f.ndf, ncells, 0});
    };
    triple("w3", F("du_blk"));
    triple("wtheta", F("dtemp_blk"));
    triple("adspc1_sd_orog", sd);
    rec.put_i4("seg_len", seg_target);
  }
  // (one call of the kernel per column, as the Fortran: the runner makes them, in parallel)
  rec.put_i4("cell_index", cells.data(), cells.size());
  kcap::Context ctx{*config, "orographic_drag", {}};
  kcap::registry().at("orographic_drag")(rec, ctx);
  if (in_place) return;
  for (const char* a : {"du_blk", "dv_blk", "du_orog_gwd", "dv_orog_gwd", "dtemp_blk", "dtemp_orog_gwd"})
    rec.take_r8(a, F(a).r.data());
  for (const char* a : {"taux_blk", "tauy_blk", "taux_gwd", "tauy_gwd"})
    if (!F(a).empty) rec.take_r8(a, F(a).r.data());
}

}  // namespace gungho_model::atm
