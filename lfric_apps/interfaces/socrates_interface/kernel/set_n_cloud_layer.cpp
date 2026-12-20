// set_n_cloud_layer_kernel_mod: the number of cloud layers is the highest cloudy layer.
#include "interfaces/socrates_interface/kernel/set_n_cloud_layer.hpp"

#include "support/column_chunks.hpp"
#include "support/kcap.hpp"

namespace lfric::physics {

void set_n_cloud_layer_code(int32_t nlayers, const double* radiative_conv_fraction,
                            const double* radiative_cloud_fraction, int32_t* n_cloud_layers,
                            double cloud_fraction_min, int32_t, int32_t, const int32_t* map_wtheta, int32_t,
                            int32_t, const int32_t* map_n_cloud_layers) {
  n_cloud_layers[map_n_cloud_layers[0] - 1] = 0;
  for (int j = nlayers; j >= 1; --j) {
    const int k = map_wtheta[0] + j;
    if ((radiative_cloud_fraction[k - 1] + radiative_conv_fraction[k - 1]) > cloud_fraction_min) {
      n_cloud_layers[map_n_cloud_layers[0] - 1] = j;
      break;
    }
  }
}

namespace {

void run(kcap::Record& r, const kcap::Context&) {
  const int32_t ndf_w = r.i4s("ndf_wtheta"), ndf_n = r.i4s("ndf_ads1_n_cloud_layer");
  // The cells are independent (each writes only its own column), so they run in parallel.
  host_parallel_for("set_n_cloud_layer_cells", r.i4s("kcap_loop_start"), r.i4s("kcap_loop_stop") + 1, [&](const int32_t cell) {
    set_n_cloud_layer_code(r.i4s("nlayers_radiative_conv_fraction"), r.r8("radiative_conv_fraction_data"),
                           r.r8("radiative_cloud_fraction_data"), r.i4("n_cloud_layer_data"),
                           r.r8s("cloud_fraction_min"), ndf_w, r.i4s("undf_wtheta"),
                           r.i4("map_wtheta") + std::size_t(cell - 1) * ndf_w, ndf_n,
                           r.i4s("undf_ads1_n_cloud_layer"),
                           r.i4("map_ads1_n_cloud_layer") + std::size_t(cell - 1) * ndf_n);
  });
}

}  // namespace

LFRIC_KCAP_KERNEL("set_n_cloud_layer", run);

}  // namespace lfric::physics
