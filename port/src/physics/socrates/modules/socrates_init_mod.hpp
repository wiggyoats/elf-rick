// Mirror of the module variables of socrates_init_mod (lfric_atm algorithm): what socrates_init() reads from
// the spectral files and the radiation namelist, for the radiation kernels. socrates_init itself is translated
// (socrates_init_mod.cpp) and is called by init_socrates() (kernels/socrates_setup.cpp).
#pragma once

#include "physics/socrates/frt.hpp"

namespace lfric::physics::socrates_init_mod {

inline Fa<int, 1> n_band_exclude;
inline Fa<int, 2> index_exclude;
inline Fa<double, 1> wavelength_short, wavelength_long, weight_blue;

inline int n_sw_band = 0, n_lw_band = 0;
inline Fal<int, 1> sw_n_band_exclude, lw_n_band_exclude;
inline Fal<int, 2> sw_index_exclude, lw_index_exclude;
inline Fal<double, 1> sw_wavelength_short, sw_wavelength_long, sw_weight_blue, lw_wavelength_short, lw_wavelength_long;

inline int n_swinc_band = 0, n_lwinc_band = 0;
inline Fal<int, 1> swinc_n_band_exclude, lwinc_n_band_exclude;
inline Fal<int, 2> swinc_index_exclude, lwinc_index_exclude;
inline Fal<double, 1> swinc_wavelength_short, swinc_wavelength_long, swinc_weight_blue, lwinc_wavelength_short,
    lwinc_wavelength_long;

inline int n_pathway = 0, sw_550nm = 0, lw_11um = 0;

inline int i_scatter_method_lw = 0, i_scatter_method_lwinc = 0;
inline int i_cloud_representation = 0, i_overlap = 0, i_inhom = 0, i_inhom_inc = 0;
inline int i_cloud_entrapment = 0;
inline int i_drop_re = 0;
inline bool l_orog = false;

}  // namespace lfric::physics::socrates_init_mod
