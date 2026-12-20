// set_rad_cloud_kernel_mod: radiative cloud and convective condensate fractions.
#include "interfaces/socrates_interface/kernel/set_rad_cloud.hpp"

#include "support/fortran.hpp"
#include "support/column_chunks.hpp"
#include "support/kcap.hpp"

namespace lfric::physics {

void set_rad_cloud_code(int32_t nlayers, double* radiative_cloud_fraction, double* radiative_conv_fraction,
                        double* conv_liquid_fraction, double* conv_frozen_fraction, double* conv_liquid_mmr,
                        double* conv_frozen_mmr, const double* area_fraction, const double* cca,
                        const double* ccw, const double* temperature_in_wth, double allicetdegc,
                        double starticetkelvin, double zerodegc, int32_t, int32_t, const int32_t* map_wtheta) {
  int k = map_wtheta[0];
  radiative_cloud_fraction[k - 1] = 0.0;
  radiative_conv_fraction[k - 1] = 0.0;
  conv_liquid_fraction[k - 1] = 0.0;
  conv_frozen_fraction[k - 1] = 0.0;
  conv_liquid_mmr[k - 1] = 0.0;
  conv_frozen_mmr[k - 1] = 0.0;

  for (int j = 1; j <= nlayers; ++j) {
    k = map_wtheta[0] + j;
    const int i = k - 1;
    radiative_cloud_fraction[i] = area_fraction[i] * (1.0 - cca[i]);
    radiative_conv_fraction[i] = cca[i];
    conv_liquid_fraction[i] =
        1.0 - ((temperature_in_wth[i] - starticetkelvin) / (allicetdegc - (starticetkelvin - zerodegc)));
    conv_liquid_fraction[i] = fmin2(fmax2(0.0, conv_liquid_fraction[i]), 1.0);
    conv_frozen_fraction[i] = 1.0 - conv_liquid_fraction[i];
    conv_liquid_fraction[i] = conv_liquid_fraction[i] * radiative_conv_fraction[i];
    conv_frozen_fraction[i] = conv_frozen_fraction[i] * radiative_conv_fraction[i];
    conv_liquid_mmr[i] = ccw[i] * conv_liquid_fraction[i];
    conv_frozen_mmr[i] = ccw[i] * conv_frozen_fraction[i];
  }
}

namespace {

void run(kcap::Record& r, const kcap::Context&) {
  const int32_t ndf = r.i4s("ndf_wtheta");
  // The cells are independent (each writes only its own column), so they run in parallel.
  host_parallel_for("set_rad_cloud_cells", r.i4s("kcap_loop_start"), r.i4s("kcap_loop_stop") + 1, [&](const int32_t cell) {
    set_rad_cloud_code(r.i4s("nlayers_radiative_cloud_fraction"), r.r8("radiative_cloud_fraction_data"),
                       r.r8("radiative_conv_fraction_data"), r.r8("conv_liquid_fraction_data"),
                       r.r8("conv_frozen_fraction_data"), r.r8("conv_liquid_mmr_data"),
                       r.r8("conv_frozen_mmr_data"), r.r8("area_fraction_data"), r.r8("cca_data"),
                       r.r8("ccw_data"), r.r8("temperature_in_wth_data"), r.r8s("allicetdegc_def"),
                       r.r8s("starticetkelvin_def"), r.r8s("zero_degrees_celsius"), ndf, r.i4s("undf_wtheta"),
                       r.i4("map_wtheta") + std::size_t(cell - 1) * ndf);
  });
}

}  // namespace

LFRIC_KCAP_KERNEL("set_rad_cloud", run);

}  // namespace lfric::physics
