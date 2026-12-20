// methox_kernel_mod: methane oxidation water-vapour increment, using the ECMWF method
// (Untch et al 1998/99, Simmons pers. comm.). The methane oxidation and hydrogen
// photolysis rate coefficients vary only with pressure; they are computed in the
// algorithm (methox_alg_mod) from the level heights and stored as module state.
#include "interfaces/physics_schemes_interface/kernel/methox.hpp"

#include <cmath>
#include <vector>

#include "support/fortran.hpp"
#include "support/column_chunks.hpp"
#include "support/kcap.hpp"
#include "science/physics_schemes/um/modules/conversions_mod.hpp"
#include "science/physics_schemes/um/modules/level_heights_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

namespace {

constexpr double max_2ch4_h2o = 3.75e-6;
constexpr double seconds_per_day = 86400.0;
constexpr double scale_ht = 7000.0;

// methox_alg_mod module state (allocated there, filled once).
std::vector<double> methox_coeff, photol_coeff;

void init_coeffs(const lfric::NamelistFile& nml, int32_t nlayers) {
  const double domain_height = nml.get_real("extrusion", "domain_height");
  const double p_zero = planet_constants_mod::p_zero;
  const double pi = conversions_mod::pi;

  const double c1_methox = 19.0, c2_methox = 10.0, c3_methox = 20.0, c4_methox = 100.0;
  const double methox_const = 1.0 / (c4_methox * seconds_per_day);
  // alpha_methox is a compile-time PARAMETER in the Fortran; gfortran folds
  // (LOG(c3))**4 with MPFR (correctly rounded), which std::pow matches here but
  // fipow's repeated squaring does not.
  const double alpha_methox = c1_methox * std::log(c2_methox) / frpow(std::log(c3_methox), 4.0);
  const double p1_methox = 50.0, p2_methox = 10000.0;

  const double c1_photol = 0.3333, c2_photol = 0.01, c3_photol = 3.0, c4_photol = 100.0, c5_photol = 0.005,
               c6_photol = 0.01;
  const double photol_const = 1.0 / (c3_photol * seconds_per_day);
  const double alpha_photol = std::log(c1_photol + c2_photol);
  const double p1_photol = 0.1, p2_photol = 20.0;

  methox_coeff.resize(std::size_t(nlayers) + 1);
  photol_coeff.resize(std::size_t(nlayers) + 1);
  for (int32_t k = 0; k <= nlayers; ++k) {
    const double pressure = p_zero * std::exp(((-domain_height) * level_heights_mod::eta_theta_levels[k]) / scale_ht);
    if (pressure <= p1_methox) {
      methox_coeff[k] = methox_const;
    } else if (pressure > p1_methox && pressure < p2_methox) {
      methox_coeff[k] = methox_const /
                        (1.0 + alpha_methox * (fipow(std::log(pressure / p1_methox), 4) / std::log(p2_methox / pressure)));
    } else {
      methox_coeff[k] = 0.0;
    }

    if (pressure <= p1_photol) {
      photol_coeff[k] = photol_const;
    } else if (pressure > p1_photol && pressure < p2_photol) {
      photol_coeff[k] = (std::exp(alpha_photol -
                                 0.5 * (std::log(c4_photol) + alpha_photol) *
                                     (1.0 + std::cos(pi * std::log(pressure / p2_photol) / std::log(c5_photol)))) -
                         c6_photol) /
                        seconds_per_day;
    } else {
      photol_coeff[k] = 0.0;
    }
  }
}

}  // namespace

void methox_code(int32_t nlayers, double* dmv_methox, const double* m_v, double dt, int32_t /*ndf_wth*/,
                 int32_t /*undf_wth*/, const int32_t* map_wth) {
  const int32_t base = map_wth[0] - 1;  // map_wth(1) as a 0-based index
  for (int32_t k = 0; k <= nlayers; ++k) {
    const double mv = m_v[base + k];
    if (mv > 0.0 && mv < max_2ch4_h2o) {
      dmv_methox[base + k] = (methox_coeff[k] * (max_2ch4_h2o - mv) - photol_coeff[k] * mv) * dt;
    } else {
      dmv_methox[base + k] = 0.0;
    }
  }
}

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  planet_constants_mod::init(ctx.config);
  level_heights_mod::init(ctx.config);
  const int32_t nlayers = r.i4s("nlayers_dmv_methox");
  init_coeffs(ctx.config, nlayers);
  const int32_t ndf = r.i4s("ndf_wtheta");
  // The cells are independent (each writes only its own column), so they run in parallel.
  host_parallel_for("methox_cells", r.i4s("kcap_loop_start"), r.i4s("kcap_loop_stop") + 1, [&](const int32_t cell) {
    methox_code(nlayers, r.r8("dmv_methox_data"), r.r8("mr_data"), r.r8s("dt"), ndf,
                r.i4s("undf_wtheta"), r.i4("map_wtheta") + std::size_t(cell - 1) * ndf);
  });
}

}  // namespace

LFRIC_KCAP_KERNEL("methox", run);

}  // namespace lfric::physics
