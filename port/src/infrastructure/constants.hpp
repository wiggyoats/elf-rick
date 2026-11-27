// Port of the parts of LFRic's constants_mod used by the pilot.
#pragma once

#include <cstdint>
#include <numbers>

namespace lfric {

using r_def = double;        // LFRic r_def at its default 64-bit setting
// LFRic r_solver: the precision the iterative solvers work in. LFRic builds
// default to 32 bits (R_SOLVER_PRECISION ?= 32); define
// LFRIC_R_SOLVER_PRECISION_64 for a 64-bit solver.
#ifdef LFRIC_R_SOLVER_PRECISION_64
using r_solver = double;
#else
using r_solver = float;
#endif
using i_def = std::int32_t;  // LFRic i_def

// LFRic's "real missing data indicator": the value a real namelist variable
// keeps when the namelist does not set it.
inline constexpr r_def RMDI = -32768.0 * 32768.0;

// LFRic defines PI as 4*atan(1); for IEEE doubles that is the same value.
inline constexpr r_def PI = std::numbers::pi_v<r_def>;
inline constexpr r_def degrees_to_radians = PI / 180.0;
inline constexpr r_def radians_to_degrees = 180.0 / PI;

}  // namespace lfric
