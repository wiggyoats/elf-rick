// ukca_radaer_compute_aod (UKCA science/radaer/ukca_radaer_compute_aod.F90), ported by hand after ukca_radaer_band_average: the full-column
// extinction and absorption optical depths, and the stratospheric extinction, of the modes of one type at the AOD wavelengths.
#include "ukca/hand/ukca_radaer_compute_aod.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "ukca/gen/ukca_radaer_lut_in.hpp"
#include "ukca/gen/ukca_radaer_ri_calc_mod.hpp"
#include "ukca/host/conversions_mod.hpp"
#include "ukca/host/ukca_option_mod.hpp"
#include "ukca/modules/ukca_mode_setup.hpp"
#include "ukca/modules/ukca_radaer_lut.hpp"
#include "ukca/modules/ukca_radaer_precalc.hpp"
#include "ukca/modules/ukca_radaer_struct_mod.hpp"

namespace lfric::physics::uk {

void ukca_radaer_compute_aod(int n_profile, int n_layer, int n_ukca_mode, int n_ukca_cpnt, int n_aod_wavel, int nmodes, int ncp_max, int ncp_max_x_nmodes,
                             int* i_cpnt_index_p, int* i_cpnt_type_p, int* n_cpnt_in_mode_p, lg l_nitrate, lg* l_soluble_p, lg l_sustrat, int* i_mode_type_p,
                             lg l_cornarrow_ins, double* ukca_dry_p, double* ukca_wet_p, double* d_mass_p, double* ukca_cpnt_volume_p,
                             double* ukca_modal_volume_p, double* ukca_modal_density_p, double* ukca_water_volume_p, double* ukca_modal_mmr_p,
                             double* ukca_modal_number_p, int type_wanted, lg soluble_wanted, int i_ukca_radaer_prescribe_ssa, int* trindxrad_p,
                             double* ukca_modal_aod_p, double* ukca_modal_strat_aod_p, double* ukca_modal_aaod_p, int npd_profile, int npd_layer,
                             int npd_aerosol_mode, int npd_aod_wavel) {
  using conversions_mod::pi;
  using ukca_option_mod::do_not_prescribe;
  using ukca_radaer_lut::ip_ukca_lut_sw;
  using ukca_radaer_lut::ukca_lut;
  using ukca_radaer_precalc::precalc;
  using ukca_radaer_struct_mod::threshold_mmr;
  using ukca_radaer_struct_mod::threshold_nbr;
  using ukca_radaer_struct_mod::threshold_vol;
  namespace ms = ukca_mode_setup;
  namespace lut = ukca_radaer_lut;
  // The Fortran takes the black carbon options of ukca_option_mod and glomap_clim_option_mod here, not the parameters its caller gives
  // ukca_radaer_band_average. LFRic never sets the first (missing data) and sets the second to i_ukca_bc_tuned; ukca_radaer_ri_calc only asks
  // whether one is the Maxwell-Garnett mixing (2), so neither is.
  const int i_ukca_tune_bc = -32768, i_glomap_clim_tune_bc = ms::i_ukca_bc_tuned;
  if (i_ukca_radaer_prescribe_ssa != do_not_prescribe)
    throw std::runtime_error("ukca_radaer_compute_aod: a prescribed single-scattering albedo is not ported");

  V2<int> i_cpnt_index{i_cpnt_index_p, 1, ncp_max, 1, nmodes};
  V1<int> i_cpnt_type{i_cpnt_type_p, 1};
  V1<int> n_cpnt_in_mode{n_cpnt_in_mode_p, 1};
  V1<lg> l_soluble{l_soluble_p, 1};
  V1<int> i_mode_type{i_mode_type_p, 1};
  V3<double> ukca_dry{ukca_dry_p, 1, npd_profile, 1, npd_layer, 1, n_ukca_mode};
  V3<double> ukca_wet{ukca_wet_p, 1, npd_profile, 1, npd_layer, 1, n_ukca_mode};
  V2<double> d_mass{d_mass_p, 1, npd_profile, 1, npd_layer};
  V3<double> ukca_cpnt_volume{ukca_cpnt_volume_p, 1, n_ukca_cpnt, 1, npd_profile, 1, npd_layer};
  V3<double> ukca_modal_volume{ukca_modal_volume_p, 1, npd_profile, 1, npd_layer, 1, n_ukca_mode};
  V3<double> ukca_modal_density{ukca_modal_density_p, 1, npd_profile, 1, npd_layer, 1, n_ukca_mode};
  V3<double> ukca_water_volume{ukca_water_volume_p, 1, npd_profile, 1, npd_layer, 1, n_ukca_mode};
  V3<double> ukca_modal_mmr{ukca_modal_mmr_p, 1, npd_profile, 1, npd_layer, 1, npd_aerosol_mode};
  V3<double> ukca_modal_number{ukca_modal_number_p, 1, npd_profile, 1, npd_layer, 1, n_ukca_mode};
  V1<int> trindxrad{trindxrad_p, 1};
  V2<double> ukca_modal_aod{ukca_modal_aod_p, 1, npd_profile, 1, npd_aod_wavel};
  V2<double> ukca_modal_aaod{ukca_modal_aaod_p, 1, npd_profile, 1, npd_aod_wavel};
  V2<double> ukca_modal_strat_aod{ukca_modal_strat_aod_p, 1, npd_profile, 1, npd_aod_wavel};

  for (int n = 1; n <= npd_aod_wavel; ++n)
    for (int i_prof = 1; i_prof <= npd_profile; ++i_prof) {
      ukca_modal_aod(i_prof, n) = 0.0;
      ukca_modal_aaod(i_prof, n) = 0.0;
      ukca_modal_strat_aod(i_prof, n) = 0.0;
    }

  for (int i_mode = 1; i_mode <= n_ukca_mode; ++i_mode) {
    if (!(i_mode_type(i_mode) == type_wanted && bool(l_soluble(i_mode)) == bool(soluble_wanted))) continue;
    int this_mode_type = 0;
    const int mode_type = i_mode_type(i_mode);
    if (mode_type == ms::ip_ukca_mode_aitken) {
      this_mode_type = lut::ip_ukca_lut_accum;
    } else if (mode_type == ms::ip_ukca_mode_accum) {
      this_mode_type = l_soluble(i_mode) ? lut::ip_ukca_lut_accnarrow : lut::ip_ukca_lut_accum;
    } else if (mode_type == ms::ip_ukca_mode_coarse) {
      this_mode_type = (!l_soluble(i_mode) && l_cornarrow_ins) ? lut::ip_ukca_lut_cornarrow : lut::ip_ukca_lut_coarse;
    } else if (mode_type == ms::ip_ukca_mode_supercoarse) {
      this_mode_type = lut::ip_ukca_lut_supercoarse;
    }
    auto& table = ukca_lut(this_mode_type, ip_ukca_lut_sw);
    const int nx = table.n_x;
    const double logxmin = std::log(table.x_min);
    const double logxmaxmlogxmin = std::log(table.x_max) - logxmin;
    const int nnr = table.n_nr;
    const double nrmin = table.nr_min, incr_nr = table.incr_nr;
    const int nni = table.n_ni;
    const double ni_min = table.ni_min, ni_max = table.ni_max, ni_c = table.ni_c;

    for (int i_layr = 1; i_layr <= n_layer; ++i_layr)
      for (int i_prof = 1; i_prof <= n_profile; ++i_prof) {
        // (levels counted from the top, whatever the caller's l_inverted: UPSTREAM_ISSUES N54)
        const lg l_in_stratosphere = i_layr <= trindxrad(i_prof);
        if (!(ukca_modal_mmr(i_prof, i_layr, i_mode) > threshold_mmr && ukca_modal_number(i_prof, i_layr, i_mode) > threshold_nbr &&
              ukca_modal_volume(i_prof, i_layr, i_mode) > threshold_vol))
          continue;
        for (int n = 1; n <= n_aod_wavel; ++n) {
          const double x = pi * ukca_wet(i_prof, i_layr, i_mode) / precalc.aod_wavel(n);
          int n_x = fnint((std::log(x) - logxmin) / logxmaxmlogxmin * (nx - 1)) + 1;
          n_x = std::min<int>(nx, std::max<int>(1, n_x));
          const double x_dry = pi * ukca_dry(i_prof, i_layr, i_mode) / precalc.aod_wavel(n);
          int n_x_dry = fnint((std::log(x_dry) - logxmin) / logxmaxmlogxmin * (nx - 1)) + 1;
          n_x_dry = std::min<int>(nx, std::max<int>(1, n_x_dry));

          double re_m = 0.0, im_m = 0.0;
          ukca_radaer_ri_calc(nmodes, ncp_max, ncp_max_x_nmodes, ptr(i_cpnt_index), ptr(i_cpnt_type), ptr(n_cpnt_in_mode), l_nitrate, ptr(l_soluble),
                              l_sustrat, &precalc.aod_realrefr(precalc.aod_realrefr.lb(1), n), &precalc.aod_imagrefr(precalc.aod_imagrefr.lb(1), n),
                              &ukca_cpnt_volume(1, i_prof, i_layr), ukca_modal_volume(i_prof, i_layr, i_mode),
                              ukca_water_volume(i_prof, i_layr, i_mode), i_mode, n_ukca_cpnt, l_in_stratosphere, i_ukca_tune_bc,
                              i_glomap_clim_tune_bc, i_ukca_radaer_prescribe_ssa, re_m, im_m);
          int n_nr = fnint((re_m - nrmin) / incr_nr) + 1;
          n_nr = std::min<int>(nnr, std::max<int>(1, n_nr));

          // (ukca_radaer_get_lut_index with a scalar: the array version with one element and no ni_c_power)
          int n_ni = 0;
          ukca_radaer_get_lut_index_array(nni, &im_m, ni_min, ni_max, ni_c, &n_ni, 1, nullptr);
          double loc_abs = table.ukca_absorption(n_x, n_ni, n_nr);
          double loc_sca = table.ukca_scattering(n_x, n_ni, n_nr);
          const double loc_vol = table.volume_fraction(n_x_dry);
          const double factor = ukca_modal_density(i_prof, i_layr, i_mode) * loc_vol * precalc.aod_wavel(n);
          loc_abs = loc_abs / factor;
          loc_sca = loc_sca / factor;

          const double column_mass = ukca_modal_mmr(i_prof, i_layr, i_mode) * d_mass(i_prof, i_layr);
          ukca_modal_aod(i_prof, n) = ukca_modal_aod(i_prof, n) + column_mass * (loc_abs + loc_sca);
          ukca_modal_aaod(i_prof, n) = ukca_modal_aaod(i_prof, n) + column_mass * loc_abs;
          if (l_in_stratosphere) ukca_modal_strat_aod(i_prof, n) = ukca_modal_strat_aod(i_prof, n) + column_mass * (loc_abs + loc_sca);
        }
      }
  }
}

}  // namespace lfric::physics::uk
