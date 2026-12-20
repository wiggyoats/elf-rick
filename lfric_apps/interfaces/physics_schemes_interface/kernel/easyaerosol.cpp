// easyaerosol_{aer,sw,lw}_kernel_mod: the EasyAerosol climatology's optical properties as the last aerosol mode of the
// radiation (aerosol mode index n_radaer_mode + 1 of each band).
#include "support/column_chunks.hpp"
#include "support/kcap.hpp"

namespace lfric::physics {
namespace {

// easyaerosol_aer_code: the mixing ratio of the EasyAerosol mode is 0 at the surface level and 1 above
void run_aer(kcap::Record& r, const kcap::Context&) {
  const int32_t ndf = r.i4s("ndf_ads1_aer_mix_ratio"), nlayers = r.i4s("nlayers_aer_mix_ratio"), mode_dimen = r.i4s("mode_dimen");
  double* mix = r.r8("aer_mix_ratio_data");
  const int32_t* map = r.i4("map_ads1_aer_mix_ratio");
  host_parallel_for("easyaerosol_aer_cells", r.i4s("kcap_loop_start"), r.i4s("kcap_loop_stop") + 1, [&](const int32_t cell) {
    const int32_t* m = map + std::size_t(cell - 1) * ndf;
    int32_t i = m[0] + ((mode_dimen - 1) * (nlayers + 1));
    mix[i - 1] = 0.0;
    for (int32_t k = 1; k <= nlayers; ++k) mix[i + k - 1] = 1.0;
  });
}

// easyaerosol_sw_code (lit_fraction > 0 or n_radaer_step > 1: the climatology divided by the density; else zero)
void run_sw(kcap::Record& r, const kcap::Context&) {
  const int32_t nlayers = r.i4s("nlayers_aer_sw_absorption"), n_radaer_mode = r.i4s("n_radaer_mode"),
                n_radaer_step = r.i4s("n_radaer_step"), n_band = r.i4s("n_sw_band");
  const int32_t ndf_a = r.i4s("ndf_a1_ar_sw_an"), ndf_e = r.i4s("ndf_a2_ey_an_sw"), ndf_r = r.i4s("ndf_ads3_rho_in_wth"),
                ndf_2 = r.i4s("ndf_a4_lt_fn_rs");
  double *abs_ = r.r8("aer_sw_absorption_data"), *sca = r.r8("aer_sw_scattering_data"), *asy = r.r8("aer_sw_asymmetry_data");
  const double *eabs = r.r8("easy_absorption_sw_data"), *eext = r.r8("easy_extinction_sw_data"),
               *easy = r.r8("easy_asymmetry_sw_data"), *rho = r.r8("rho_in_wth_data"), *lit = r.r8("lit_fraction_rts_data");
  const int32_t *map_a = r.i4("map_a1_ar_sw_an"), *map_e = r.i4("map_a2_ey_an_sw"), *map_r = r.i4("map_ads3_rho_in_wth"),
                *map_2 = r.i4("map_a4_lt_fn_rs");
  host_parallel_for("easyaerosol_sw_cells", r.i4s("kcap_loop_start"), r.i4s("kcap_loop_stop") + 1, [&](const int32_t cell) {
    const int32_t m_a = map_a[std::size_t(cell - 1) * ndf_a], m_e = map_e[std::size_t(cell - 1) * ndf_e],
                  m_r = map_r[std::size_t(cell - 1) * ndf_r], m_2 = map_2[std::size_t(cell - 1) * ndf_2];
    int32_t i_bnd_mode = 0;
    const bool lit_pt = lit[m_2 - 1] > 0.0 || n_radaer_step > 1;
    for (int32_t i_band = 1; i_band <= n_band; ++i_band) {
      i_bnd_mode = i_bnd_mode + n_radaer_mode + 1;
      int32_t i_aer = m_a + ((i_bnd_mode - 1) * (nlayers + 1));
      abs_[i_aer - 1] = 0.0;
      sca[i_aer - 1] = 0.0;
      asy[i_aer - 1] = 0.0;
      for (int32_t k = 1; k <= nlayers; ++k) {
        i_aer = m_a + ((i_bnd_mode - 1) * (nlayers + 1)) + k;
        if (lit_pt) {
          const int32_t i_easy = m_e + (k * n_band) + i_band - 1, i_rho = m_r + k;
          abs_[i_aer - 1] = eabs[i_easy - 1] / rho[i_rho - 1];
          sca[i_aer - 1] = (eext[i_easy - 1] - eabs[i_easy - 1]) / rho[i_rho - 1];
          asy[i_aer - 1] = easy[i_easy - 1];
        } else {
          abs_[i_aer - 1] = 0.0;
          sca[i_aer - 1] = 0.0;
          asy[i_aer - 1] = 0.0;
        }
      }
    }
  });
}

// easyaerosol_lw_code
void run_lw(kcap::Record& r, const kcap::Context&) {
  const int32_t nlayers = r.i4s("nlayers_aer_lw_absorption"), n_radaer_mode = r.i4s("n_radaer_mode"), n_band = r.i4s("n_lw_band");
  const int32_t ndf_a = r.i4s("ndf_a1_ar_lw_an"), ndf_e = r.i4s("ndf_a2_ey_an_lw"), ndf_r = r.i4s("ndf_ads3_rho_in_wth");
  double *abs_ = r.r8("aer_lw_absorption_data"), *sca = r.r8("aer_lw_scattering_data"), *asy = r.r8("aer_lw_asymmetry_data");
  const double *eabs = r.r8("easy_absorption_lw_data"), *eext = r.r8("easy_extinction_lw_data"),
               *easy = r.r8("easy_asymmetry_lw_data"), *rho = r.r8("rho_in_wth_data");
  const int32_t *map_a = r.i4("map_a1_ar_lw_an"), *map_e = r.i4("map_a2_ey_an_lw"), *map_r = r.i4("map_ads3_rho_in_wth");
  host_parallel_for("easyaerosol_lw_cells", r.i4s("kcap_loop_start"), r.i4s("kcap_loop_stop") + 1, [&](const int32_t cell) {
    const int32_t m_a = map_a[std::size_t(cell - 1) * ndf_a], m_e = map_e[std::size_t(cell - 1) * ndf_e],
                  m_r = map_r[std::size_t(cell - 1) * ndf_r];
    int32_t i_bnd_mode = 0;
    for (int32_t i_band = 1; i_band <= n_band; ++i_band) {
      i_bnd_mode = i_bnd_mode + n_radaer_mode + 1;
      int32_t i_aer = m_a + ((i_bnd_mode - 1) * (nlayers + 1));
      abs_[i_aer - 1] = 0.0;
      sca[i_aer - 1] = 0.0;
      asy[i_aer - 1] = 0.0;
      for (int32_t k = 1; k <= nlayers; ++k) {
        const int32_t i_easy = m_e + (k * n_band) + i_band - 1;
        i_aer = m_a + ((i_bnd_mode - 1) * (nlayers + 1)) + k;
        const int32_t i_rho = m_r + k;
        abs_[i_aer - 1] = eabs[i_easy - 1] / rho[i_rho - 1];
        sca[i_aer - 1] = (eext[i_easy - 1] - eabs[i_easy - 1]) / rho[i_rho - 1];
        asy[i_aer - 1] = easy[i_easy - 1];
      }
    }
  });
}

}  // namespace

LFRIC_KCAP_KERNEL("easyaerosol_aer", run_aer);
LFRIC_KCAP_KERNEL("easyaerosol_sw", run_sw);
LFRIC_KCAP_KERNEL("easyaerosol_lw", run_lw);

}  // namespace lfric::physics
