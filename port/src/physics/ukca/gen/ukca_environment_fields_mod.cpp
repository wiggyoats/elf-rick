// ukca_environment_fields_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_environment_fields_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_environment_fields_mod.hpp"

namespace lfric::physics::uk {

// clear_land_only_fields (ukca_environment_fields_mod.f90 lines 552-614)
void clear_land_only_fields() {
  using ukca_environment_fields_mod::soil_moisture_layer1;
  using ukca_environment_fields_mod::fland;
  using ukca_environment_fields_mod::ibvoc_isoprene;
  using ukca_environment_fields_mod::ibvoc_terpene;
  using ukca_environment_fields_mod::ibvoc_methanol;
  using ukca_environment_fields_mod::ibvoc_acetone;
  using ukca_environment_fields_mod::inferno_bc;
  using ukca_environment_fields_mod::inferno_ch4;
  using ukca_environment_fields_mod::inferno_co;
  using ukca_environment_fields_mod::inferno_nox;
  using ukca_environment_fields_mod::inferno_oc;
  using ukca_environment_fields_mod::inferno_so2;
  using ukca_environment_fields_mod::inferno_c2h4;
  using ukca_environment_fields_mod::inferno_c2h6;
  using ukca_environment_fields_mod::inferno_c3h8;
  using ukca_environment_fields_mod::inferno_hcho;
  using ukca_environment_fields_mod::inferno_mecho;
  using ukca_environment_fields_mod::inferno_nh3;
  using ukca_environment_fields_mod::inferno_dms;
  using ukca_environment_fields_mod::frac_types;
  using ukca_environment_fields_mod::laift_lp;
  using ukca_environment_fields_mod::canhtft_lp;
  using ukca_environment_fields_mod::tstar_tile;
  using ukca_environment_fields_mod::z0tile_lp;
  using ukca_environment_fields_mod::l_tile_active;
  using ukca_environment_fields_mod::l_environ_field_available;
  using ukca_environment_fields_mod::environ_field_info;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "CLEAR_LAND_ONLY_FIELDS";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = environ_field_info.size();
  for (i = 1; i <= _e1; ++i) {
    if (environ_field_info(i).l_land_only) {
      l_environ_field_available(i) = false;
    }
  } }
  if (soil_moisture_layer1.allocated()) soil_moisture_layer1 = decltype(soil_moisture_layer1)();
  if (fland.allocated()) fland = decltype(fland)();
  if (l_tile_active.allocated()) l_tile_active = decltype(l_tile_active)();
  if (frac_types.allocated()) frac_types = decltype(frac_types)();
  if (laift_lp.allocated()) laift_lp = decltype(laift_lp)();
  if (canhtft_lp.allocated()) canhtft_lp = decltype(canhtft_lp)();
  if (tstar_tile.allocated()) tstar_tile = decltype(tstar_tile)();
  if (z0tile_lp.allocated()) z0tile_lp = decltype(z0tile_lp)();
  if (inferno_so2.allocated()) inferno_so2 = decltype(inferno_so2)();
  if (inferno_oc.allocated()) inferno_oc = decltype(inferno_oc)();
  if (inferno_nox.allocated()) inferno_nox = decltype(inferno_nox)();
  if (inferno_co.allocated()) inferno_co = decltype(inferno_co)();
  if (inferno_ch4.allocated()) inferno_ch4 = decltype(inferno_ch4)();
  if (inferno_bc.allocated()) inferno_bc = decltype(inferno_bc)();
  if (inferno_c2h4.allocated()) inferno_c2h4 = decltype(inferno_c2h4)();
  if (inferno_c2h6.allocated()) inferno_c2h6 = decltype(inferno_c2h6)();
  if (inferno_c3h8.allocated()) inferno_c3h8 = decltype(inferno_c3h8)();
  if (inferno_hcho.allocated()) inferno_hcho = decltype(inferno_hcho)();
  if (inferno_mecho.allocated()) inferno_mecho = decltype(inferno_mecho)();
  if (inferno_nh3.allocated()) inferno_nh3 = decltype(inferno_nh3)();
  if (inferno_dms.allocated()) inferno_dms = decltype(inferno_dms)();
  if (ibvoc_acetone.allocated()) ibvoc_acetone = decltype(ibvoc_acetone)();
  if (ibvoc_methanol.allocated()) ibvoc_methanol = decltype(ibvoc_methanol)();
  if (ibvoc_terpene.allocated()) ibvoc_terpene = decltype(ibvoc_terpene)();
  if (ibvoc_isoprene.allocated()) ibvoc_isoprene = decltype(ibvoc_isoprene)();
  return;
}

// locate_land_points (ukca_environment_fields_mod.f90 lines 490-548)
void locate_land_points() {
  using ukca_environment_fields_mod::land_sea_mask;
  using ukca_environment_fields_mod::land_points;
  using ukca_environment_fields_mod::land_index;
  using ukca_environment_fields_mod::environ_field_info;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "LOCATE_LAND_POINTS";
  [[maybe_unused]] A1<int> i_land(1, land_sea_mask.size());
  [[maybe_unused]] int row_length = uninit_value<int>();
  [[maybe_unused]] int rows = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  row_length = land_sea_mask.size(1);
  rows = land_sea_mask.size(2);
  land_points = 0;
  { const int _e1 = rows;
  for (j = 1; j <= _e1; ++j) {
    { const int _e2 = row_length;
    for (i = 1; i <= _e2; ++i) {
      if (land_sea_mask(i, j)) {
        land_points = (land_points + 1);
        i_land(land_points) = ((((j - 1)) * row_length) + i);
      }
    } }
  } }
  if (land_index.allocated()) land_index = decltype(land_index)();
  land_index = A1<int>(1, land_points);
  for (int _i3 = land_index.lb(1); _i3 <= land_index.ub(1); ++_i3)
    land_index(_i3) = i_land((_i3 - (land_index.lb(1)) + (1)));
  { const int _e4 = environ_field_info.size();
  for (i = 1; i <= _e4; ++i) {
    if (environ_field_info(i).l_land_only) environ_field_info(i).ubound_dim1 = land_points;
  } }
  return;
}

}  // namespace lfric::physics::uk
