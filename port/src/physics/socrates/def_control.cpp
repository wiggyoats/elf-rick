// def_control (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/def_control.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

// deallocate_control (def_control.f90 lines 617-633)
void deallocate_control(strctrl& control) {
  if (control.l_flux_tile.allocated()) control.l_flux_tile.deallocate();
  if (control.l_clear_band.allocated()) control.l_clear_band.deallocate();
  if (control.weight_diag.allocated()) control.weight_diag.deallocate();
  if (control.weight_band.allocated()) control.weight_band.deallocate();
  if (control.map_channel.allocated()) control.map_channel.deallocate();
  if (control.i_gas_overlap_band.allocated()) control.i_gas_overlap_band.deallocate();
  if (control.i_scatter_method_band.allocated()) control.i_scatter_method_band.deallocate();
}

// allocate_control (def_control.f90 lines 572-615)
void allocate_control(strctrl& control, strspecdata* sp_p, int* n_tile_p) {
  if ((sp_p != nullptr)) {
    if ((!control.i_scatter_method_band.allocated())) control.i_scatter_method_band.allocate(1, (*sp_p).dim.nd_band);
    if ((!control.i_gas_overlap_band.allocated())) control.i_gas_overlap_band.allocate(1, (*sp_p).dim.nd_band);
    if ((!control.map_channel.allocated())) control.map_channel.allocate(1, std::max<int>((*sp_p).dim.nd_sub_band, (*sp_p).dim.nd_band));
    if ((!control.weight_band.allocated())) control.weight_band.allocate(1, (*sp_p).dim.nd_band);
    if ((!control.weight_diag.allocated())) control.weight_diag.allocate(1, (*sp_p).dim.nd_band);
    if ((!control.l_clear_band.allocated())) {
      control.l_clear_band.allocate(1, (*sp_p).dim.nd_band);
      {
        const auto _l8 = fview(control.l_clear_band.sec<1>(RG(1, (*sp_p).dim.nd_band, 1)));
        for (int _i1 = 1; _i1 <= _l8.ext[0]; ++_i1)
          _l8.at(_i1) = false;
      }
    }
  }
  if ((n_tile_p != nullptr)) {
    if ((!control.l_flux_tile.allocated())) {
      control.l_flux_tile.allocate(1, (*n_tile_p));
      {
        const auto _l16 = fview(control.l_flux_tile);
        for (int _i9 = 1; _i9 <= _l16.ext[0]; ++_i9)
          _l16.at(_i9) = false;
      }
    }
  }
}

}  // namespace lfric::physics
