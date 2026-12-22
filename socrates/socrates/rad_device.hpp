// The device path of the radiation (opt-in: LFRIC_RAD_DEVICE=1).
//
// The host radiation runs one segment of columns at a time through runes, and each k-term of each band through the
// two-stream solver. Here all the segments of a call go through the same steps together: the host code prepares a band for
// every segment (rad_device_gen.hpp: the host routines, cut at the k-term loop), the kernels of rad_device_kernels.hpp
// compute that band's k-terms for every column in one go and add them up in the host's order, and the host code does the rest
// of the band. A band, or a segment, that uses an option the kernels do not have is solved by the host's solve_band_k_eqv_scl.
//
// LFRIC_RAD_DEVICE=1          use the device path (a CUDA build runs the kernels on the GPU, any other build on the host)
// LFRIC_RAD_DEVICE=host       the same path with the kernels on the host's threads, also in a CUDA build
// LFRIC_RAD_DEVICE_REQUIRE=1  stop when something falls back to the host code (for the tests)
// LFRIC_RAD_DEVICE_SUMS=host  bring the fluxes of every k-term back and add them up in the host's augment_radiance; by default
//                             the kernels do the sums, and only the running totals come back
// LFRIC_RAD_DEVICE_GAS=host   the host interpolates the gases' k-tables; by default the kernels do, where the spectral file has them
// LFRIC_RAD_DEVICE_COLUMNS=n  columns per batch (default 2048): bounds the memory, on the host and on the device
// LFRIC_RAD_DEVICE_TIMING=1   print where the time of each call goes
#pragma once

#include <functional>
#include <vector>

#include "socrates/fio.hpp"
#include "socrates/rad_device_gen.hpp"

namespace lfric::physics::rad_dev {

// Whether the lw or sw kernel should call run(): the device path is on and has the cloud options asked for
// (i_cloud_representation, i_inhom: the values given to runes).
bool enabled(int i_cloud_representation, int i_inhom);

// Columns with the same number of cloud layers, which one call of runes takes.
struct Segment {
  int n_cloud_layer = 0;
  Fal<int, 1> profile_list;
};

// The segments of the columns l with use(l), grouped by n_cloud_layer(l) = 0 .. n_layer as the kernels group them.
std::vector<Segment> make_segments(const Fa<int, 1>& n_cloud_layer, int n_layer, const std::function<bool(int)>& use);

// Computes all the segments. begin(segment, state) calls state.begin with the arguments of the kernel's call of runes; it is
// called from several host threads.
void run(std::vector<Segment>& segments, const std::function<void(Segment&, RunesDev&)>& begin);

// How the bands of the segments were computed: with the kernels or by the host's solver, and of the first, how many had their
// sums, and all their gases, from the kernels too.
struct RunCounts {
  int on_device = 0, on_host = 0, summed = 0, gases = 0;
};

// What run() does between runes' preparation and its diagnostics, for calculations set up by hand as one batch: the same as
// radiance_calc for each of them. For tests/test_rad_device.cpp.
RunCounts run_tasks(const std::vector<RadianceCalcDev*>& calcs, bool kernels_on_host);

}  // namespace lfric::physics::rad_dev
