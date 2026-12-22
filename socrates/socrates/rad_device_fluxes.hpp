// The fluxes the device path (rad_device.hpp) has computed for the k-terms of one band, as one segment reads them back.
#pragma once

#include "socrates/fio.hpp"

namespace lfric::physics::rad_dev {

struct TermFluxes {
  // host copies, indexed [column + nc * (level + n_level * term)]; the segment's columns start at col0
  const double* total = nullptr;         // levels 1 .. 2 * n_layer + 2 of flux_total_part
  const double* direct = nullptr;        // levels 0 .. n_layer of flux_direct_part (shortwave only)
  const double* total_clear = nullptr;   // null when no segment needs the clear-sky fluxes
  const double* direct_clear = nullptr;
  long nc = 0;
  int col0 = 0, n_profile = 0, n_layer = 0;

  // The fluxes of k-term iex (1-based) into the work arrays of solve_band_k_eqv_scl.
  void load(int iex, Fa<double, 2> flux_direct_part, Fa<double, 2> flux_total_part, Fa<double, 2> flux_direct_clear_part,
            Fa<double, 2> flux_total_clear_part) const {
    const auto copy = [&](const double* from, const Fa<double, 2>& to, const int lo, const int n_level) {
      for (int i = 0; i < n_level; ++i) {
        const double* f = from + col0 + nc * (i + long(n_level) * (iex - 1));
        for (int l = 1; l <= n_profile; ++l) to(l, i + lo) = f[l - 1];
      }
    };
    copy(total, flux_total_part, 1, 2 * n_layer + 2);
    if (total_clear) copy(total_clear, flux_total_clear_part, 1, 2 * n_layer + 2);
    if (direct) {
      copy(direct, flux_direct_part, 0, n_layer + 1);
      if (direct_clear) copy(direct_clear, flux_direct_clear_part, 0, n_layer + 1);
    } else {  // longwave: solve_band_k_eqv_scl sets only the surface value
      for (int l = 1; l <= n_profile; ++l) flux_direct_part(l, n_layer) = 0.0;
      if (total_clear)
        for (int l = 1; l <= n_profile; ++l) flux_direct_clear_part(l, n_layer) = 0.0;
    }
  }
};

}  // namespace lfric::physics::rad_dev
