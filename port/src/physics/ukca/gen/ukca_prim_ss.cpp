// ukca_prim_ss (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_prim_ss.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/ukca/modules/ukca_config_constants_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/gen/ukca_ingridg.hpp"
#include "physics/ukca/gen/umprintmgr.hpp"

namespace lfric::physics::uk {

// ukca_prim_ss (ukca_prim_ss.f90 lines 50-409)
void ukca_prim_ss(int row_length, int rows, int model_levels, int verbose, int i_primss_method, double* land_fraction_p, double* seaice_frac_p, double* u_scalar_10m_p, double* tstar_p, double* aer_mas_primss_p, double* aer_num_primss_p) {
  const auto& rgas = planet_constants_mod::r;
  using ukca_constants::pi;
  using ukca_config_constants_mod::avogadro;
  using ukca_config_constants_mod::boltzmann;
  using ukca_mode_setup::cp_cl;
  using ukca_mode_setup::nmodes;
  using ukca_config_specification_mod::glomap_config;
  using ukca_config_specification_mod::glomap_variables;
  using ukca_config_specification_mod::i_primss_method_smith;
  using ukca_config_specification_mod::i_primss_method_monahan;
  using ukca_config_specification_mod::i_primss_method_combined;
  using ukca_config_specification_mod::i_primss_method_jaegle;
  V2<double> land_fraction{land_fraction_p, 1, (row_length), 1, (rows)};
  V2<double> seaice_frac{seaice_frac_p, 1, (row_length), 1, (rows)};
  V2<double> u_scalar_10m{u_scalar_10m_p, 1, (row_length), 1, (rows)};
  V2<double> tstar{tstar_p, 1, (row_length), 1, (rows)};
  V4<double> aer_mas_primss{aer_mas_primss_p, 1, (row_length), 1, (rows), 1, (model_levels), 1, (nmodes)};
  V4<double> aer_num_primss{aer_num_primss_p, 1, (row_length), 1, (rows), 1, (model_levels), 1, (nmodes)};
  const int nbins = 20;
  const double mbsmall_original = 156.0;
  const double mblarge_original = 4.6e13;
  const double mbsmall_corr_rho = 211.0;
  const double mblarge_corr_rho = 6.22e13;
  const double cutoff = 0.0175e-6;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_PRIM_SS";
  [[maybe_unused]] V1<double> ddplim0;
  [[maybe_unused]] V1<double> mm;
  [[maybe_unused]] V1<double> rhocomp;
  [[maybe_unused]] int jv = uninit_value<int>();
  [[maybe_unused]] int modemt = uninit_value<int>();
  [[maybe_unused]] A1<double> mbmid(1, nbins);
  [[maybe_unused]] A1<double> mblo(1, nbins);
  [[maybe_unused]] A1<double> mbhi(1, nbins);
  [[maybe_unused]] A1<double> drmid(1, nbins);
  [[maybe_unused]] A1<double> deltar(1, nbins);
  [[maybe_unused]] A1<double> drhi(1, nbins);
  [[maybe_unused]] A1<double> drlo(1, nbins);
  [[maybe_unused]] A2<double> flux(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> boxflux(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> deln_mflux(1, row_length, 1, rows);
  [[maybe_unused]] double bet = uninit_value<double>();
  [[maybe_unused]] double agong = uninit_value<double>();
  [[maybe_unused]] A2<double> sst(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> s98flux(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> m86flux(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> j11flux(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> j11mod(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> combflux(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> dfdr(1, row_length, 1, rows);
  [[maybe_unused]] double dum = uninit_value<double>();
  [[maybe_unused]] double mbsmall = uninit_value<double>();
  [[maybe_unused]] double mblarge = uninit_value<double>();
  [[maybe_unused]] double mm_da = uninit_value<double>();
  [[maybe_unused]] double scale_emiss = uninit_value<double>();
  std::string cmessage;
  [[maybe_unused]] int errcode = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  ddplim0 = glomap_variables.ddplim0.view();
  mm = glomap_variables.mm.view();
  rhocomp = glomap_variables.rhocomp.view();
  mm_da = ((avogadro * boltzmann) / rgas);
  if (glomap_config.l_fix_nacl_density) {
    mbsmall = mbsmall_corr_rho;
    mblarge = mblarge_corr_rho;
  } else {
    mbsmall = mbsmall_original;
    mblarge = mblarge_original;
  }
  dum = ((3.0 * mm(cp_cl)) / ((((avogadro * rhocomp(cp_cl)) * 4.0) * pi)));
  ukca_ingridg(nbins, mbsmall, mblarge, ptr(mbmid), ptr(mblo), ptr(mbhi));
  { const int _e1 = nbins;
  for (jv = 1; jv <= _e1; ++jv) {
    deltar(jv) = (((frpow(((dum * mbhi(jv))), ((1.0 / 3.0))) - frpow(((dum * mblo(jv))), ((1.0 / 3.0))))) * 1.0e6);
    drmid(jv) = frpow(((dum * mbmid(jv))), ((1.0 / 3.0)));
    drlo(jv) = frpow(((dum * mblo(jv))), ((1.0 / 3.0)));
    drhi(jv) = frpow(((dum * mbhi(jv))), ((1.0 / 3.0)));
  } }
  if (glomap_config.l_ukca_scale_sea_salt_ems) {
    scale_emiss = glomap_config.sea_salt_ems_scaling;
  } else {
    scale_emiss = 1.0;
  }
  { const int _e2 = nbins;
  for (jv = 1; jv <= _e2; ++jv) {
    if ((drhi(jv) > cutoff)) {
      modemt = 0;
      if ((drmid(jv) < (0.5 * ddplim0(4)))) modemt = 3;
      if ((drmid(jv) >= (0.5 * ddplim0(4)))) modemt = 4;
      if ((modemt > 0)) {
        if (((i_primss_method == i_primss_method_smith) || (i_primss_method == i_primss_method_combined))) {
          for (int _i4 = 1; _i4 <= rows; ++_i4)
            for (int _i3 = 1; _i3 <= row_length; ++_i3)
              s98flux(_i3, _i4) = 0.0;
          for (int _i6 = 1; _i6 <= rows; ++_i6)
            for (int _i5 = 1; _i5 <= row_length; ++_i5)
              if ((((land_fraction(_i5, _i6) < 0.999) && (seaice_frac(_i5, _i6) < 0.999)))) s98flux(_i5, _i6) = ((((1.4367 * 0.2) * (frpow(u_scalar_10m(_i5, _i6), 3.5))) * std::exp((-(1.5 * fipow((std::log(((2.0 * drmid(jv)) / 2.088e-6))), 2))))) + (((1.4367 * 6.8e-3) * (fipow(u_scalar_10m(_i5, _i6), 3))) * std::exp((-(1.0 * fipow((std::log(((2.0 * drmid(jv)) / 20.88e-6))), 2))))));
        }
        if (((i_primss_method == i_primss_method_monahan) || (i_primss_method == i_primss_method_combined))) {
          for (int _i8 = 1; _i8 <= rows; ++_i8)
            for (int _i7 = 1; _i7 <= row_length; ++_i7)
              m86flux(_i7, _i8) = 0.0;
          bet = (((0.433 - std::log10((drmid(jv) * 2.0e6)))) / 0.433);
          agong = (4.7 * frpow(((1.0 + (30.0 * ((drmid(jv) * 2.0e6))))), ((-(0.017 * frpow(((drmid(jv) * 2.0e6)), ((-1.44))))))));
          for (int _i10 = 1; _i10 <= rows; ++_i10)
            for (int _i9 = 1; _i9 <= row_length; ++_i9)
              if ((((land_fraction(_i9, _i10) < 0.999) && (seaice_frac(_i9, _i10) < 0.999)))) m86flux(_i9, _i10) = (((((2.0 * 1.373) * (frpow(u_scalar_10m(_i9, _i10), 3.41))) * frpow(((drmid(jv) * 2.0e6)), ((-agong)))) * ((1.0 + (0.057 * (frpow(((2.0e6 * drmid(jv))), (3.45))))))) * frpow(10.0, ((1.607 * std::exp((-fipow(bet, 2)))))));
        }
        if ((i_primss_method == i_primss_method_jaegle)) {
          throw std::runtime_error("ukca_prim_ss: lines 327-344 not ported (not run in the BOMEX reference)");
        }
        if ((i_primss_method == i_primss_method_smith)) {
          throw std::runtime_error("ukca_prim_ss: lines 349-352 not ported (not run in the BOMEX reference)");
        } else if ((i_primss_method == i_primss_method_monahan)) {
          for (int _i12 = 1; _i12 <= rows; ++_i12)
            for (int _i11 = 1; _i11 <= row_length; ++_i11)
              dfdr(_i11, _i12) = m86flux(_i11, _i12);
          if ((verbose >= 2)) umprint(std::string("Monahan sea-salt flux scheme selected"), nullptr, nullptr, cm_tmp(std::string("ukca_prim_ss")), nullptr, nullptr, nullptr, nullptr);
        } else if ((i_primss_method == i_primss_method_jaegle)) {
          throw std::runtime_error("ukca_prim_ss: lines 359-362 not ported (not run in the BOMEX reference)");
        } else if ((i_primss_method == i_primss_method_combined)) {
          throw std::runtime_error("ukca_prim_ss: lines 367-375 not ported (not run in the BOMEX reference)");
        } else {
          throw std::runtime_error("ukca_prim_ss: lines 377-379 not ported (not run in the BOMEX reference)");
        }
        if ((drlo(jv) > cutoff)) {
          for (int _i14 = 1; _i14 <= rows; ++_i14)
            for (int _i13 = 1; _i13 <= row_length; ++_i13)
              flux(_i13, _i14) = (dfdr(_i13, _i14) * deltar(jv));
        } else {
          for (int _i16 = 1; _i16 <= rows; ++_i16)
            for (int _i15 = 1; _i15 <= row_length; ++_i15)
              flux(_i15, _i16) = ((dfdr(_i15, _i16) * ((drhi(jv) - cutoff))) * 1.0e6);
        }
        for (int _i18 = 1; _i18 <= rows; ++_i18)
          for (int _i17 = 1; _i17 <= row_length; ++_i17)
            boxflux(_i17, _i18) = (((scale_emiss * flux(_i17, _i18)) * ((1.0 - seaice_frac(_i17, _i18)))) * ((1.0 - land_fraction(_i17, _i18))));
        for (int _i20 = 1; _i20 <= rows; ++_i20)
          for (int _i19 = 1; _i19 <= row_length; ++_i19)
            deln_mflux(_i19, _i20) = ((boxflux(_i19, _i20) * mm_da) / avogadro);
        for (int _i22 = 1; _i22 <= rows; ++_i22)
          for (int _i21 = 1; _i21 <= row_length; ++_i21)
            aer_mas_primss(_i21, _i22, 1, modemt) = (aer_mas_primss(_i21, _i22, 1, modemt) + (deln_mflux(_i21, _i22) * mbmid(jv)));
        for (int _i24 = 1; _i24 <= rows; ++_i24)
          for (int _i23 = 1; _i23 <= row_length; ++_i23)
            aer_num_primss(_i23, _i24, 1, modemt) = (aer_num_primss(_i23, _i24, 1, modemt) + deln_mflux(_i23, _i24));
      }
    }
  } }
  return;
}

}  // namespace lfric::physics::uk
