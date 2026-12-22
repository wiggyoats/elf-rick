// Port of the parts of LFRic's constants_mod used by the pilot.
#pragma once

#include <cstdint>
#include <numbers>

#include <Kokkos_Core.hpp>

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

// The memory space of every field, operator and mesh array. On a CUDA build it is Kokkos::SharedSpace (managed
// memory): the science kernels run on the device, but the translated physics (UKCA, SOCRATES, CoMorph, HoC, CASIM,
// the hand ports), I/O and the halo exchange read and write the same data on the host. Managed memory needs a
// Kokkos::fence() between a device kernel and host access (the Kokkos parallel_for/reduce calls made by the host
// code use host execution spaces and fence themselves; see psy.hpp). On a host-only build it is the default space.
#ifdef KOKKOS_ENABLE_CUDA
using DataSpace = Kokkos::SharedSpace;
template <class D, class... P>
using View = Kokkos::View<D, P..., DataSpace>;
#else
using DataSpace = Kokkos::DefaultExecutionSpace::memory_space;
template <class D, class... P>
using View = Kokkos::View<D, P...>;
#endif

// The longest column (in layers) the kernels with per-thread column arrays handle. On the GPU every thread of every
// resident warp needs its own local memory for such arrays, and the CUDA runtime reserves the largest kernel's worth
// for the whole device (about 3.5 GB at 49 kB per thread on an RTX 3070, per process, and a kernel launched when that
// reservation fails does not run). 128 layers covers the atm and most gungho cases (the planar tall-column cases have up to 300).
// Configure with -DLFRIC_MAX_COLUMN_LAYERS=n to change it; the regression columns of up to 300 layers (the
// "robert_moist_smagorinsky_300_levels" case) need a separate CUDA build with 320. With LFRIC_DYNAMIC_COLUMN_SCRATCH
// (column_scratch.hpp) those arrays are sized at run time and there is no such limit: the constant is then only what the
// "too many layers" checks compare with, and no array may be declared with it.
#if defined(LFRIC_DYNAMIC_COLUMN_SCRATCH)
inline constexpr int max_column_layers = 1 << 20;
#elif defined(LFRIC_MAX_COLUMN_LAYERS)
inline constexpr int max_column_layers = LFRIC_MAX_COLUMN_LAYERS;
#elif defined(KOKKOS_ENABLE_CUDA)
inline constexpr int max_column_layers = 128;
#else
inline constexpr int max_column_layers = 512;
#endif

// LFRic's "real missing data indicator": the value a real namelist variable
// keeps when the namelist does not set it.
inline constexpr r_def RMDI = -32768.0 * 32768.0;

// LFRic defines PI as 4*atan(1); for IEEE doubles that is the same value.
inline constexpr r_def PI = std::numbers::pi_v<r_def>;
inline constexpr r_def degrees_to_radians = PI / 180.0;
inline constexpr r_def radians_to_degrees = 180.0 / PI;

}  // namespace lfric
