// ice_formdrag_lupkes (JULES jules/science/surface/ice_formdrag_lupkes_mod.f90): form drag on sea-ice floes.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void ice_formdrag_lupkes(V2<double> flandg, V2<double> ice_fract, V2<double> z0m_ice, V2<double> z0m_sea,
                         V2<double> cd_int_stb, V2<double> cd_sea_stb, V2<double> z1_tq_sea,
                         V2<double> z1_tq_top_sea, V2<double> cd_frm);

}  // namespace lfric::physics
