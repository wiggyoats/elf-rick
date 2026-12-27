// ukca_radaer_band_average (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "ukca/gen/ukca_radaer_band_average.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"
#include "ukca/host/qsat_mod.hpp"
#include "ukca/host/conversions_mod.hpp"
#include "ukca/modules/ukca_radaer_lut.hpp"
#include "ukca/modules/ukca_radaer_precalc.hpp"
#include "ukca/modules/ukca_mode_setup.hpp"
#include "ukca/modules/ukca_radaer_struct_mod.hpp"
#include "ukca/host/ukca_option_mod.hpp"
#include "ukca/gen/ukca_radaer_ri_calc_mod.hpp"
#include "ukca/gen/ukca_radaer_lut_in.hpp"
#include "ukca/gen/ukca_radaer_lut_in.hpp"

namespace lfric::physics::uk {

// ukca_radaer_band_average (ukca_radaer_band_average.f90 lines 37-923)
void ukca_radaer_band_average(int npd_profile, int npd_layer, int npd_aerosol_mode, int npd_band, int npd_exclude, int n_band, int isolir, lg l_exclude, int* n_band_exclude_p, int* index_exclude_p, int n_profile, int n_layer, int n_ukca_mode, int n_ukca_cpnt, int npd_prof_ssa, int npd_layr_ssa, int npd_band_ssa, int nmodes, int ncp_max, int ncp_max_x_nmodes, int* i_cpnt_index_p, int* i_cpnt_type_p, int* i_mode_type_p, lg l_nitrate, lg* l_soluble_p, lg l_sustrat, lg l_cornarrow_ins, int* n_cpnt_in_mode_p, double* ukca_modal_mmr_p, double* ukca_modal_number_p, double* ukca_dry_diam_p, double* ukca_wet_diam_p, double* ukca_cpnt_volume_p, double* ukca_modal_volume_p, double* ukca_modal_density_p, double* ukca_water_volume_p, lg l_inverted, int i_ukca_radaer_prescribe_ssa, int* trindxrad_p, double* ukca_radaer_presc_ssa_p, int i_ukca_tune_bc, int i_glomap_clim_tune_bc, double* ukca_absorption_p, double* ukca_scattering_p, double* ukca_asymmetry_p) {
  using conversions_mod::pi;
  using ukca_radaer_lut::ip_ukca_lut_accum;
  using ukca_radaer_lut::ip_ukca_lut_coarse;
  using ukca_radaer_lut::ip_ukca_lut_accnarrow;
  using ukca_radaer_lut::ip_ukca_lut_cornarrow;
  using ukca_radaer_lut::ip_ukca_lut_supercoarse;
  using ukca_radaer_lut::ukca_lut;
  using ukca_radaer_precalc::precalc;
  using ukca_mode_setup::ip_ukca_mode_aitken;
  using ukca_mode_setup::ip_ukca_mode_accum;
  using ukca_mode_setup::ip_ukca_mode_coarse;
  using ukca_mode_setup::ip_ukca_mode_supercoarse;
  using ukca_radaer_struct_mod::threshold_mmr;
  using ukca_radaer_struct_mod::threshold_vol;
  using ukca_radaer_struct_mod::threshold_nbr;
  using ukca_option_mod::do_not_prescribe;
  V1<int> n_band_exclude{n_band_exclude_p, 1};
  V2<int> index_exclude{index_exclude_p, 1, (npd_exclude), 1, (npd_band)};
  V2<int> i_cpnt_index{i_cpnt_index_p, 1, (ncp_max), 1, (nmodes)};
  V1<int> i_cpnt_type{i_cpnt_type_p, 1};
  V1<int> i_mode_type{i_mode_type_p, 1};
  V1<lg> l_soluble{l_soluble_p, 1};
  V1<int> n_cpnt_in_mode{n_cpnt_in_mode_p, 1};
  V3<double> ukca_modal_mmr{ukca_modal_mmr_p, 1, (npd_profile), 1, (npd_layer), 1, (npd_aerosol_mode)};
  V3<double> ukca_modal_number{ukca_modal_number_p, 1, (npd_profile), 1, (npd_layer), 1, (n_ukca_mode)};
  V3<double> ukca_dry_diam{ukca_dry_diam_p, 1, (npd_profile), 1, (npd_layer), 1, (n_ukca_mode)};
  V3<double> ukca_wet_diam{ukca_wet_diam_p, 1, (npd_profile), 1, (npd_layer), 1, (n_ukca_mode)};
  V3<double> ukca_cpnt_volume{ukca_cpnt_volume_p, 1, (n_ukca_cpnt), 1, (npd_profile), 1, (npd_layer)};
  V3<double> ukca_modal_volume{ukca_modal_volume_p, 1, (npd_profile), 1, (npd_layer), 1, (n_ukca_mode)};
  V3<double> ukca_modal_density{ukca_modal_density_p, 1, (npd_profile), 1, (npd_layer), 1, (n_ukca_mode)};
  V3<double> ukca_water_volume{ukca_water_volume_p, 1, (npd_profile), 1, (npd_layer), 1, (n_ukca_mode)};
  V1<int> trindxrad{trindxrad_p, 1};
  V3<double> ukca_radaer_presc_ssa{ukca_radaer_presc_ssa_p, 1, (npd_prof_ssa), 1, (npd_layr_ssa), 1, (npd_band_ssa)};
  V4<double> ukca_absorption{ukca_absorption_p, 1, (npd_profile), 1, (npd_layer), 1, (npd_aerosol_mode), 1, (npd_band)};
  V4<double> ukca_scattering{ukca_scattering_p, 1, (npd_profile), 1, (npd_layer), 1, (npd_aerosol_mode), 1, (npd_band)};
  V4<double> ukca_asymmetry{ukca_asymmetry_p, 1, (npd_profile), 1, (npd_layer), 1, (npd_aerosol_mode), 1, (npd_band)};
  const int n_ni_fix = 1;
  const double minus1_plus_epsi1 = ((-1.0) + std::numeric_limits<double>::epsilon());
  const double one_minus_epsi1 = (1.0 - std::numeric_limits<double>::epsilon());
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_RADAER_BAND_AVERAGE";
  [[maybe_unused]] double x = uninit_value<double>();
  [[maybe_unused]] int n_x = uninit_value<int>();
  [[maybe_unused]] double x_dry = uninit_value<double>();
  [[maybe_unused]] int n_x_dry = uninit_value<int>();
  [[maybe_unused]] int n_nr = uninit_value<int>();
  [[maybe_unused]] A1<double> re_m(1, precalc.n_integ_pts);
  [[maybe_unused]] A1<double> im_m(1, precalc.n_integ_pts);
  [[maybe_unused]] A1<int> n_ni(1, precalc.n_integ_pts);
  [[maybe_unused]] A4<double> integrated_abs(1, npd_profile, 1, npd_layer, 1, n_ukca_mode, 1, npd_band);
  [[maybe_unused]] A4<double> integrated_sca(1, npd_profile, 1, npd_layer, 1, n_ukca_mode, 1, npd_band);
  [[maybe_unused]] A4<double> integrated_asy(1, npd_profile, 1, npd_layer, 1, n_ukca_mode, 1, npd_band);
  [[maybe_unused]] A1<double> loc_abs(1, precalc.n_integ_pts);
  [[maybe_unused]] A1<double> loc_sca(1, precalc.n_integ_pts);
  [[maybe_unused]] A1<double> loc_asy(1, precalc.n_integ_pts);
  [[maybe_unused]] double loc_vol = uninit_value<double>();
  [[maybe_unused]] double factor = uninit_value<double>();
  [[maybe_unused]] double exclflux = uninit_value<double>();
  [[maybe_unused]] double this_ssa = uninit_value<double>();
  [[maybe_unused]] int nx = uninit_value<int>();
  [[maybe_unused]] double logxmin = uninit_value<double>();
  [[maybe_unused]] double logxmaxmlogxmin = uninit_value<double>();
  [[maybe_unused]] int nnr = uninit_value<int>();
  [[maybe_unused]] double nrmin = uninit_value<double>();
  [[maybe_unused]] double incr_nr = uninit_value<double>();
  [[maybe_unused]] int nni = uninit_value<int>();
  [[maybe_unused]] double ni_min = uninit_value<double>();
  [[maybe_unused]] double ni_max = uninit_value<double>();
  [[maybe_unused]] double ni_c = uninit_value<double>();
  [[maybe_unused]] double ni_c_power = uninit_value<double>();
  [[maybe_unused]] int this_mode_type = uninit_value<int>();
  [[maybe_unused]] int i_band = uninit_value<int>();
  [[maybe_unused]] int i_mode = uninit_value<int>();
  [[maybe_unused]] int i_layr = uninit_value<int>();
  [[maybe_unused]] int i_prof = uninit_value<int>();
  [[maybe_unused]] int i_intg = uninit_value<int>();
  [[maybe_unused]] int i_band_ssa = uninit_value<int>();
  [[maybe_unused]] lg l_in_stratosphere = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  std::string cmessage;
  [[maybe_unused]] int icode = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ((i_ukca_radaer_prescribe_ssa != do_not_prescribe)) {
    throw std::runtime_error("ukca_radaer_band_average: lines 370-373 not ported (not run in the BOMEX reference)");
  }
  { const int _e1 = n_band;
  for (i_band = 1; i_band <= _e1; ++i_band) {
    { const int _e2 = n_ukca_mode;
    for (i_mode = 1; i_mode <= _e2; ++i_mode) {
      { const auto _c3 = i_mode_type(i_mode);
      if (_c3 == ip_ukca_mode_aitken) {
        this_mode_type = ip_ukca_lut_accum;
      }
      else if (_c3 == ip_ukca_mode_accum) {
        if (l_soluble(i_mode)) {
          this_mode_type = ip_ukca_lut_accnarrow;
        } else {
          this_mode_type = ip_ukca_lut_accum;
        }
      }
      else if (_c3 == ip_ukca_mode_coarse) {
        if ((((!l_soluble(i_mode))) && l_cornarrow_ins)) {
          this_mode_type = ip_ukca_lut_cornarrow;
        } else {
          this_mode_type = ip_ukca_lut_coarse;
        }
      }
      else if (_c3 == ip_ukca_mode_supercoarse) {
        this_mode_type = ip_ukca_lut_supercoarse;
      }
      else {
        icode = 1;
        cmessage = "Mode is not one of aitken , accumulation , coarse";
        throw std::runtime_error("ukca_radaer_band_average: error exit (ereport)");
      }
      }
      nx = ukca_lut(this_mode_type, isolir).n_x;
      logxmin = std::log(ukca_lut(this_mode_type, isolir).x_min);
      logxmaxmlogxmin = (std::log(ukca_lut(this_mode_type, isolir).x_max) - logxmin);
      nnr = ukca_lut(this_mode_type, isolir).n_nr;
      nrmin = ukca_lut(this_mode_type, isolir).nr_min;
      incr_nr = ukca_lut(this_mode_type, isolir).incr_nr;
      nni = ukca_lut(this_mode_type, isolir).n_ni;
      ni_min = ukca_lut(this_mode_type, isolir).ni_min;
      ni_max = ukca_lut(this_mode_type, isolir).ni_max;
      ni_c = ukca_lut(this_mode_type, isolir).ni_c;
      ni_c_power = frpow(10.0, ni_c);
      { const int _e4 = n_layer;
      for (i_layr = 1; i_layr <= _e4; ++i_layr) {
        { const int _e5 = n_profile;
        for (i_prof = 1; i_prof <= _e5; ++i_prof) {
          if (l_inverted) {
            l_in_stratosphere = (i_layr <= trindxrad(i_prof));
          } else {
            l_in_stratosphere = (i_layr >= trindxrad(i_prof));
          }
          if ((((ukca_modal_mmr(i_prof, i_layr, i_mode) > threshold_mmr) && (ukca_modal_number(i_prof, i_layr, i_mode) > threshold_nbr)) && (ukca_modal_volume(i_prof, i_layr, i_mode) > threshold_vol))) {
            { const int _e6 = precalc.n_integ_pts;
            for (i_intg = 1; i_intg <= _e6; ++i_intg) {
              ukca_radaer_ri_calc(nmodes, ncp_max, ncp_max_x_nmodes, ptr(i_cpnt_index), ptr(i_cpnt_type), ptr(n_cpnt_in_mode), l_nitrate, ptr(l_soluble), l_sustrat, &precalc.realrefr(precalc.realrefr.lb(1), i_intg, i_band, isolir), &precalc.imagrefr(precalc.imagrefr.lb(1), i_intg, i_band, isolir), &ukca_cpnt_volume(1, i_prof, i_layr), ukca_modal_volume(i_prof, i_layr, i_mode), ukca_water_volume(i_prof, i_layr, i_mode), i_mode, n_ukca_cpnt, l_in_stratosphere, i_ukca_tune_bc, i_glomap_clim_tune_bc, i_ukca_radaer_prescribe_ssa, re_m(i_intg), im_m(i_intg));
            } }
            if ((i_ukca_radaer_prescribe_ssa == do_not_prescribe)) {
              ukca_radaer_get_lut_index_array(nni, ptr(im_m), ni_min, ni_max, ni_c, ptr(n_ni), precalc.n_integ_pts, &ni_c_power);  // hand
            }
            { const int _e7 = precalc.n_integ_pts;
            for (i_intg = 1; i_intg <= _e7; ++i_intg) {
              x = ((pi * ukca_wet_diam(i_prof, i_layr, i_mode)) / precalc.wavelength(i_intg, i_band, isolir));
              n_x = (fnint(((((std::log(x) - logxmin)) / logxmaxmlogxmin) * ((nx - 1)))) + 1);
              n_x = std::min<int>(nx, std::max<int>(1, n_x));
              x_dry = ((pi * ukca_dry_diam(i_prof, i_layr, i_mode)) / precalc.wavelength(i_intg, i_band, isolir));
              n_x_dry = (fnint(((((std::log(x_dry) - logxmin)) / logxmaxmlogxmin) * ((nx - 1)))) + 1);
              n_x_dry = std::min<int>(nx, std::max<int>(1, n_x_dry));
              n_nr = (fnint((((re_m(i_intg) - nrmin)) / incr_nr)) + 1);
              n_nr = std::min<int>(nnr, std::max<int>(1, n_nr));
              loc_sca(i_intg) = ukca_lut(this_mode_type, isolir).ukca_scattering(n_x, n_ni(i_intg), n_nr);
              loc_asy(i_intg) = ukca_lut(this_mode_type, isolir).ukca_asymmetry(n_x, n_ni(i_intg), n_nr);
              loc_vol = ukca_lut(this_mode_type, isolir).volume_fraction(n_x_dry);
              { const auto _c8 = precalc.n_integ_pts;
              if (_c8 == 1) {
                // hand: lines 569-600, one integration point
                factor = (1.0 / (((ukca_modal_density(i_prof, i_layr, i_mode) * loc_vol) * precalc.wavelength(1, i_band, isolir))));
                if ((i_ukca_radaer_prescribe_ssa != do_not_prescribe)) {
                  i_band_ssa = std::min<int>(npd_band_ssa, i_band);
                  this_ssa = ukca_radaer_presc_ssa(i_prof, i_layr, i_band_ssa);
                  ukca_absorption(i_prof, i_layr, i_mode, i_band) = fmax2(0.0, ((loc_sca(1) * factor) * ((1.0 - this_ssa))));
                  ukca_scattering(i_prof, i_layr, i_mode, i_band) = fmax2(0.0, ((loc_sca(1) * factor) * this_ssa));
                } else {
                  loc_abs(1) = ukca_lut(this_mode_type, isolir).ukca_absorption(n_x, n_ni(1), n_nr);
                  ukca_absorption(i_prof, i_layr, i_mode, i_band) = fmax2(0.0, (loc_abs(1) * factor));
                  ukca_scattering(i_prof, i_layr, i_mode, i_band) = fmax2(0.0, (loc_sca(1) * factor));
                }
                ukca_asymmetry(i_prof, i_layr, i_mode, i_band) = fmax2(minus1_plus_epsi1, fmin2(one_minus_epsi1, loc_asy(1)));
              }
              else if (_c8 == 2) {
                throw std::runtime_error("ukca_radaer_band_average: lines 604-606 not ported (not run in the BOMEX reference)");
              }
              else {
                factor = (precalc.irrad(i_intg, i_band, isolir) / (((ukca_modal_density(i_prof, i_layr, i_mode) * loc_vol) * precalc.wavelength(i_intg, i_band, isolir))));
                if ((i_ukca_radaer_prescribe_ssa != do_not_prescribe)) {
                  i_band_ssa = std::min<int>(npd_band_ssa, i_band);
                  this_ssa = ukca_radaer_presc_ssa(i_prof, i_layr, i_band_ssa);
                  loc_abs(i_intg) = ((loc_sca(i_intg) * factor) * ((1.0 - this_ssa)));
                  loc_sca(i_intg) = ((loc_sca(i_intg) * factor) * this_ssa);
                  loc_asy(i_intg) = (loc_asy(i_intg) * loc_sca(i_intg));
                } else {
                  loc_abs(i_intg) = ukca_lut(this_mode_type, isolir).ukca_absorption(n_x, n_ni(i_intg), n_nr);
                  loc_abs(i_intg) = (loc_abs(i_intg) * factor);
                  loc_sca(i_intg) = (loc_sca(i_intg) * factor);
                  loc_asy(i_intg) = (loc_asy(i_intg) * loc_sca(i_intg));
                }
              }
              }
            } }
            { const auto _c9 = precalc.n_integ_pts;
            if (_c9 == 1) {
            }
            else if (_c9 == 2) {
              throw std::runtime_error("ukca_radaer_band_average: lines 667-669 not ported (not run in the BOMEX reference)");
            }
            else {
              integrated_abs(i_prof, i_layr, i_mode, i_band) = 0.0e+00;
              integrated_sca(i_prof, i_layr, i_mode, i_band) = 0.0e+00;
              integrated_asy(i_prof, i_layr, i_mode, i_band) = 0.0e+00;
              { const int _e10 = (precalc.n_integ_pts - 1);
              for (i_intg = 1; i_intg <= _e10; ++i_intg) {
                integrated_abs(i_prof, i_layr, i_mode, i_band) = (integrated_abs(i_prof, i_layr, i_mode, i_band) + (((precalc.wavelength((i_intg + 1), i_band, isolir) - precalc.wavelength(i_intg, i_band, isolir))) * ((loc_abs((i_intg + 1)) + loc_abs(i_intg)))));
                integrated_sca(i_prof, i_layr, i_mode, i_band) = (integrated_sca(i_prof, i_layr, i_mode, i_band) + (((precalc.wavelength((i_intg + 1), i_band, isolir) - precalc.wavelength(i_intg, i_band, isolir))) * ((loc_sca((i_intg + 1)) + loc_sca(i_intg)))));
                integrated_asy(i_prof, i_layr, i_mode, i_band) = (integrated_asy(i_prof, i_layr, i_mode, i_band) + (((precalc.wavelength((i_intg + 1), i_band, isolir) - precalc.wavelength(i_intg, i_band, isolir))) * ((loc_asy((i_intg + 1)) + loc_asy(i_intg)))));
              } }
              integrated_abs(i_prof, i_layr, i_mode, i_band) = (integrated_abs(i_prof, i_layr, i_mode, i_band) * 0.5);
              integrated_sca(i_prof, i_layr, i_mode, i_band) = (integrated_sca(i_prof, i_layr, i_mode, i_band) * 0.5);
              integrated_asy(i_prof, i_layr, i_mode, i_band) = (integrated_asy(i_prof, i_layr, i_mode, i_band) * 0.5);
            }
            }
          } else {
            { const auto _c11 = precalc.n_integ_pts;
            if (_c11 == 1) {
              ukca_absorption(i_prof, i_layr, i_mode, i_band) = 0.0;
              ukca_scattering(i_prof, i_layr, i_mode, i_band) = 0.0;
              ukca_asymmetry(i_prof, i_layr, i_mode, i_band) = 0.0;
            }
            else if (_c11 == 2) {
              throw std::runtime_error("ukca_radaer_band_average: lines 725-727 not ported (not run in the BOMEX reference)");
            }
            else {
              integrated_abs(i_prof, i_layr, i_mode, i_band) = 0.0e+00;
              integrated_sca(i_prof, i_layr, i_mode, i_band) = 0.0e+00;
              integrated_asy(i_prof, i_layr, i_mode, i_band) = 0.0e+00;
            }
            }
          }
        } }
      } }
    } }
  } }
  { const auto _c12 = precalc.n_integ_pts;
  if (_c12 == 1) {
  }
  else if (_c12 == 2) {
    throw std::runtime_error("ukca_radaer_band_average: lines 756-758 not ported (not run in the BOMEX reference)");
  }
  else {
    { const int _e13 = n_band;
    for (i_band = 1; i_band <= _e13; ++i_band) {
      if (l_exclude) {
        if ((n_band_exclude(i_band) > 0)) {
          { const int _e14 = n_band_exclude(i_band);
          for (i_intg = 1; i_intg <= _e14; ++i_intg) {
            { const int _e15 = n_ukca_mode;
            for (i_mode = 1; i_mode <= _e15; ++i_mode) {
              { const int _e16 = n_layer;
              for (i_layr = 1; i_layr <= _e16; ++i_layr) {
                { const int _e17 = n_profile;
                for (i_prof = 1; i_prof <= _e17; ++i_prof) {
                  integrated_abs(i_prof, i_layr, i_mode, i_band) = (integrated_abs(i_prof, i_layr, i_mode, i_band) - integrated_abs(i_prof, i_layr, i_mode, index_exclude(i_intg, i_band)));
                  integrated_sca(i_prof, i_layr, i_mode, i_band) = (integrated_sca(i_prof, i_layr, i_mode, i_band) - integrated_sca(i_prof, i_layr, i_mode, index_exclude(i_intg, i_band)));
                  integrated_asy(i_prof, i_layr, i_mode, i_band) = (integrated_asy(i_prof, i_layr, i_mode, i_band) - integrated_asy(i_prof, i_layr, i_mode, index_exclude(i_intg, i_band)));
                } }
              } }
            } }
            exclflux = (precalc.flux(i_band, isolir) - precalc.flux(index_exclude(i_intg, i_band), isolir));
          } }
        } else {
          exclflux = precalc.flux(i_band, isolir);
        }
      } else {
        exclflux = precalc.flux(i_band, isolir);
      }
      { const int _e18 = n_ukca_mode;
      for (i_mode = 1; i_mode <= _e18; ++i_mode) {
        { const int _e19 = n_layer;
        for (i_layr = 1; i_layr <= _e19; ++i_layr) {
          { const int _e20 = n_profile;
          for (i_prof = 1; i_prof <= _e20; ++i_prof) {
            if ((integrated_abs(i_prof, i_layr, i_mode, i_band) < 0.0e+00)) {
              integrated_abs(i_prof, i_layr, i_mode, i_band) = 0.0e+00;
            }
            if ((integrated_sca(i_prof, i_layr, i_mode, i_band) < 0.0e+00)) {
              integrated_sca(i_prof, i_layr, i_mode, i_band) = 0.0e+00;
            }
            if ((exclflux > 0.0e+00)) {
              ukca_absorption(i_prof, i_layr, i_mode, i_band) = (integrated_abs(i_prof, i_layr, i_mode, i_band) / exclflux);
              ukca_scattering(i_prof, i_layr, i_mode, i_band) = (integrated_sca(i_prof, i_layr, i_mode, i_band) / exclflux);
            } else {
              ukca_absorption(i_prof, i_layr, i_mode, i_band) = 0.0e+00;
              ukca_scattering(i_prof, i_layr, i_mode, i_band) = 0.0e+00;
            }
            if ((integrated_sca(i_prof, i_layr, i_mode, i_band) > 0.0e+00)) {
              ukca_asymmetry(i_prof, i_layr, i_mode, i_band) = (integrated_asy(i_prof, i_layr, i_mode, i_band) / integrated_sca(i_prof, i_layr, i_mode, i_band));
            } else {
              ukca_asymmetry(i_prof, i_layr, i_mode, i_band) = 0.0e+00;
            }
            if ((ukca_asymmetry(i_prof, i_layr, i_mode, i_band) < minus1_plus_epsi1)) {
              ukca_asymmetry(i_prof, i_layr, i_mode, i_band) = minus1_plus_epsi1;
            } else if ((ukca_asymmetry(i_prof, i_layr, i_mode, i_band) > one_minus_epsi1)) {
              ukca_asymmetry(i_prof, i_layr, i_mode, i_band) = one_minus_epsi1;
            }
          } }
        } }
      } }
    } }
  }
  }
  return;
}

}  // namespace lfric::physics::uk
