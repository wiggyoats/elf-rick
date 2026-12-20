// ukca_chemistry_ctl_col_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_chemistry_ctl_col_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/asad_chem_flux_diags.hpp"
#include "physics/ukca/modules/ukca_cspecies.hpp"
#include "physics/ukca/modules/ukca_tropopause.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/ukca/modules/ukca_config_constants_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/um/modules/umprintmgr.hpp"
#include "physics/ukca/modules/ukca_missing_data_mod.hpp"
#include "physics/ukca/gen/ukca_ntp_mod.hpp"
#include "physics/ukca/gen/umprintmgr.hpp"
#include "physics/ukca/gen/asad_cdrive.hpp"
#include "physics/ukca/gen/asad_chem_flux_diags.hpp"

namespace lfric::physics::uk {

// ukca_chemistry_ctl_col (ukca_chemistry_ctl_col_mod.f90 lines 50-712)
void ukca_chemistry_ctl_col(int row_length, int rows, int model_levels, int theta_field_size, int ntracers, int istore_h2so4, double* pres_p, double* temp_p, double* q_p, double* qcf_p, double* qcl_p, double* tracer_p, ntp_type* all_ntp_p, double* cloud_frac_p, double* photol_rates_p, double* shno3_3d_p, double* volume_p, lg* have_nat3d_p, int uph2so4inaer, double* delso2_wet_h2o2_p, double* delso2_wet_o3_p, double* delh2so4_chem_p, double* so4_sa_p, double* atm_ch4_mol_p, double* atm_co_mol_p, double* atm_n2o_mol_p, double* atm_cf2cl2_mol_p, double* atm_cfcl3_mol_p, double* atm_mebr_mol_p, double* atm_h2_mol_p, double* h_plus_3d_arr_p, double* zdryrt_p, double* zwetrt_p, int* nlev_with_ddep_p, A3<double>& co2_interactive) {
  using asad_mod::advt;
  using asad_mod::cdt_diag;
  using asad_mod::ctype;
  using asad_mod::dpd;
  using asad_mod::dpw;
  using asad_mod::fpsc1;
  using asad_mod::fpsc2;
  using asad_mod::ihso3_h2o2;
  using asad_mod::ihso3_o3;
  using asad_mod::ih2so4_hv;
  using asad_mod::iso2_oh;
  using asad_mod::iso3_o3;
  using asad_mod::jpctr;
  using asad_mod::jpcspf;
  using asad_mod::jpdd;
  using asad_mod::jpdw;
  using asad_mod::jpnr;
  using asad_mod::jppj;
  using asad_mod::jpro2;
  using asad_mod::jpspec;
  using asad_mod::nadvt;
  using asad_mod::nlnaro2;
  using asad_mod::o1d_in_ss;
  using asad_mod::o3p_in_ss;
  using asad_mod::prk;
  using asad_mod::rk;
  using asad_mod::specf;
  using asad_mod::speci;
  using asad_mod::sph2o;
  using asad_mod::sphno3;
  using asad_mod::spro2;
  using asad_mod::tnd;
  using asad_mod::y;
  using asad_mod::za;
  using asad_chem_flux_diags::l_asad_use_chem_diags;
  using asad_chem_flux_diags::l_asad_use_drydep;
  using asad_chem_flux_diags::l_asad_use_flux_rxns;
  using asad_chem_flux_diags::l_asad_use_psc_diagnostic;
  using asad_chem_flux_diags::l_asad_use_rxn_rates;
  using asad_chem_flux_diags::l_asad_use_wetdep;
  using ukca_cspecies::c_species;
  using ukca_cspecies::c_na_species;
  using ukca_cspecies::n_cf2cl2;
  using ukca_cspecies::n_cfcl3;
  using ukca_cspecies::n_ch4;
  using ukca_cspecies::n_co;
  using ukca_cspecies::n_h2;
  using ukca_cspecies::n_mebr;
  using ukca_cspecies::n_n2o;
  using ukca_cspecies::nn_h2o2;
  using ukca_cspecies::nn_h2so4;
  using ukca_cspecies::nn_o1d;
  using ukca_cspecies::nn_o3;
  using ukca_cspecies::nn_o3p;
  using ukca_cspecies::nn_oh;
  using ukca_cspecies::nn_so2;
  using ukca_tropopause::l_stratosphere;
  using ukca_constants::c_h2o;
  using ukca_constants::c_hono2;
  using ukca_constants::c_o1d;
  using ukca_constants::c_o3p;
  using ukca_constants::c_co2;
  using ukca_config_constants_mod::avogadro;
  using ukca_config_specification_mod::ukca_config;
  using umprintmgr::ummessage;
  using ukca_missing_data_mod::rmdi;
  V3<double> pres{pres_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> temp{temp_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> q{q_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> qcf{qcf_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> qcl{qcl_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V4<double> tracer{tracer_p, 1, (row_length), 1, (rows), 1, (model_levels), 1, (ntracers)};
  V1<ntp_type> all_ntp{all_ntp_p, 1};
  V3<double> cloud_frac{cloud_frac_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V4<double> photol_rates{photol_rates_p, 1, (row_length), 1, (rows), 1, (model_levels), 1, (jppj)};
  V3<double> shno3_3d{shno3_3d_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> volume{volume_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<lg> have_nat3d{have_nat3d_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> delso2_wet_h2o2{delso2_wet_h2o2_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> delso2_wet_o3{delso2_wet_o3_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> delh2so4_chem{delh2so4_chem_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> so4_sa{so4_sa_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> atm_ch4_mol{atm_ch4_mol_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> atm_co_mol{atm_co_mol_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> atm_n2o_mol{atm_n2o_mol_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> atm_cf2cl2_mol{atm_cf2cl2_mol_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> atm_cfcl3_mol{atm_cfcl3_mol_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> atm_mebr_mol{atm_mebr_mol_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> atm_h2_mol{atm_h2_mol_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> h_plus_3d_arr{h_plus_3d_arr_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> zdryrt{zdryrt_p, 1, (row_length), 1, (rows), 1, (jpdd)};
  V4<double> zwetrt{zwetrt_p, 1, (row_length), 1, (rows), 1, (model_levels), 1, (jpdw)};
  V2<int> nlev_with_ddep{nlev_with_ddep_p, 1, (row_length), 1, (rows)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_CHEMISTRY_CTL_COL";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int js = uninit_value<int>();
  [[maybe_unused]] int jtr = uninit_value<int>();
  [[maybe_unused]] int jro2 = uninit_value<int>();
  [[maybe_unused]] int jna = uninit_value<int>();
  [[maybe_unused]] int jspf = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int klevel = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int kcs = uninit_value<int>();
  [[maybe_unused]] int kce = uninit_value<int>();
  [[maybe_unused]] int chunk_size = uninit_value<int>();
  [[maybe_unused]] int ierr = uninit_value<int>();
  [[maybe_unused]] int errcode = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] A1<std::string> prods(1, 2, std::string());
  [[maybe_unused]] A1<std::string> prods3(1, 3, std::string());
  [[maybe_unused]] A1<double> ystore;
  [[maybe_unused]] A2<double> zftr(1, model_levels, 1, jpcspf);
  [[maybe_unused]] A1<double> zp(1, model_levels);
  [[maybe_unused]] A1<double> zt(1, model_levels);
  [[maybe_unused]] A1<double> zclw(1, model_levels);
  [[maybe_unused]] A1<double> zfcloud(1, model_levels);
  [[maybe_unused]] A1<double> zq(1, model_levels);
  [[maybe_unused]] A1<double> co2_1d(1, model_levels);
  [[maybe_unused]] A2<double> zprt1d(1, model_levels, 1, jppj);
  [[maybe_unused]] A2<double> zdryrt2(1, model_levels, 1, jpdd);
  [[maybe_unused]] A2<double> zwetrt2(1, model_levels, 1, jpdw);
  [[maybe_unused]] A2<double> rc_het(1, model_levels, 1, 2);
  [[maybe_unused]] A2<double> h_plus_2d_arr(1, theta_field_size, 1, model_levels);
  [[maybe_unused]] A1<double> h_plus_1d_arr(1, model_levels);
  [[maybe_unused]] A2<double> dpd_full(1, model_levels, 1, jpspec);
  [[maybe_unused]] A2<double> dpw_full(1, model_levels, 1, jpspec);
  [[maybe_unused]] A1<double> fpsc1_full(1, model_levels);
  [[maybe_unused]] A1<double> fpsc2_full(1, model_levels);
  [[maybe_unused]] A2<double> prk_full(1, model_levels, 1, jpnr);
  [[maybe_unused]] A2<double> y_full(1, model_levels, 1, jpspec);
  [[maybe_unused]] lg l_autotune_local = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] A1<lg> stratflag(1, model_levels);
  [[maybe_unused]] A1<lg> have_nat1d(1, model_levels);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  klevel = 0;
  if (ukca_config.l_ukca_het_psc) {
    for (int _i3 = 1; _i3 <= model_levels; ++_i3)
      for (int _i2 = 1; _i2 <= rows; ++_i2)
        for (int _i1 = 1; _i1 <= row_length; ++_i1)
          shno3_3d(_i1, _i2, _i3) = 0.0;
  }
  l_autotune_local = false;
  if (((!ystore.allocated()) && (uph2so4inaer == 1))) ystore = A1<double>(1, model_levels);
  if (l_autotune_local) {
    ukca_reallocate_asad_arrays(ukca_config.ukca_chem_seg_size);
  }
  { const int _e4 = rows;
  for (i = 1; i <= _e4; ++i) {
    { const int _e5 = row_length;
    for (j = 1; j <= _e5; ++j) {
      for (int _i7 = 1; _i7 <= jpdd; ++_i7)
        for (int _i6 = 1; _i6 <= model_levels; ++_i6)
          zdryrt2(_i6, _i7) = 0.0;
      if (ukca_config.l_ukca_intdd) {
        { const int _e8 = jpdd;
        for (l = 1; l <= _e8; ++l) {
          for (int _i9 = 1; _i9 <= nlev_with_ddep(j, i); ++_i9)
            zdryrt2(_i9, l) = zdryrt(j, i, l);
        } }
      } else {
        for (int _i10 = 1; _i10 <= jpdd; ++_i10)
          zdryrt2(1, _i10) = zdryrt(j, i, _i10);
      }
      for (int _i11 = 1; _i11 <= model_levels; ++_i11)
        zp(_i11) = pres(j, i, _i11);
      for (int _i12 = 1; _i12 <= model_levels; ++_i12)
        zt(_i12) = temp(j, i, _i12);
      for (int _i13 = 1; _i13 <= model_levels; ++_i13)
        zq(_i13) = (q(j, i, _i13) / c_h2o);
      for (int _i14 = 1; _i14 <= model_levels; ++_i14)
        h_plus_1d_arr(_i14) = h_plus_3d_arr(j, i, _i14);
      if ([&]() { for (int _i15 = speci.lb(1); _i15 <= speci.ub(1); ++_i15) if ((fstreq(std::string(speci(_i15)), std::string("CO2       ")))) return true; return false; }()) {
        if (ukca_config.l_chem_environ_co2_fld) {
          if ((!co2_interactive.allocated())) {
            errcode = 1;
            throw std::runtime_error("ukca_chemistry_ctl_col: error exit (ereport)");
          }
          for (int _i16 = 1; _i16 <= model_levels; ++_i16)
            co2_1d(_i16) = (co2_interactive(j, i, (_i16 - (1) + (co2_interactive.lb(3)))) / c_co2);
        } else {
          for (int _i17 = 1; _i17 <= model_levels; ++_i17)
            co2_1d(_i17) = rmdi;
        }
      }
      for (int _i18 = 1; _i18 <= model_levels; ++_i18)
        zclw(_i18) = qcl(j, i, _i18);
      for (int _i19 = 1; _i19 <= model_levels; ++_i19)
        zfcloud(_i19) = cloud_frac(j, i, _i19);
      jspf = 0;
      { const int _e20 = jpspec;
      for (js = 1; js <= _e20; ++js) {
        { const int _e21 = jpctr;
        for (jtr = 1; jtr <= _e21; ++jtr) {
          if ((fstreq(std::string(advt(jtr)), std::string(speci(js))))) {
            jspf = (jspf + 1);
            for (int _i22 = 1; _i22 <= model_levels; ++_i22)
              zftr(_i22, jspf) = (tracer(j, i, _i22, jtr) / c_species(jtr));
          }
        } }
        if (ukca_config.l_ukca_ro2_ntp) {
          { const int _e23 = jpro2;
          for (jro2 = 1; jro2 <= _e23; ++jro2) {
            if (((fstreq(std::string(spro2(jro2)), std::string(speci(js)))) && (fstreq(std::string(ctype(js)), std::string("OO"))))) {
              l = name2ntpindex(std::string(spro2(jro2)));
              jna = nlnaro2(jro2);
              if ((fstreq(std::string(nadvt(jna)), std::string(spro2(jro2))))) {
                jspf = (jspf + 1);
                for (int _i24 = 1; _i24 <= model_levels; ++_i24)
                  zftr(_i24, jspf) = (all_ntp(l).data_3d(j, i, (_i24 - (1) + (all_ntp(l).data_3d.lb(3)))) / c_na_species(jna));
              } else {
                errcode = jro2;
                umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string(routinename)), nullptr, nullptr, nullptr, nullptr);
                cmessage = "ERROR: Indices for RO2 species do not match w/ nadvt";
                throw std::runtime_error("ukca_chemistry_ctl_col: error exit (ereport)");
              }
            }
          } }
        }
      } }
      if (ukca_config.l_ukca_ro2_ntp) {
        if ((jspf != (jpro2 + jpctr))) {
          errcode = jspf;
          umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string(routinename)), nullptr, nullptr, nullptr, nullptr);
          cmessage = "ERROR: Number of chemical active species /= jpro2+jpctr";
          throw std::runtime_error("ukca_chemistry_ctl_col: error exit (ereport)");
        }
      } else {
        if ((jspf != jpctr)) {
          errcode = jspf;
          umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string(routinename)), nullptr, nullptr, nullptr, nullptr);
          cmessage = "ERROR: Number of chemical active species /= jpctr";
          throw std::runtime_error("ukca_chemistry_ctl_col: error exit (ereport)");
        }
      }
      if (ukca_config.l_ukca_offline) {
        for (int _i26 = 1; _i26 <= jppj; ++_i26)
          for (int _i25 = 1; _i25 <= model_levels; ++_i25)
            zprt1d(_i25, _i26) = 0.0;
      } else {
        for (int _i28 = 1; _i28 <= jppj; ++_i28)
          for (int _i27 = 1; _i27 <= model_levels; ++_i27)
            zprt1d(_i27, _i28) = photol_rates(j, i, _i27, _i28);
      }
      if ((!((((ukca_config.l_ukca_trop || ukca_config.l_ukca_aerchem) || ukca_config.l_ukca_raq) || ukca_config.l_ukca_raqaero)))) {
        if (ukca_config.l_ukca_trophet) {
          l = name2ntpindex(std::string("het_n2o5  "));
          for (int _i29 = 1; _i29 <= model_levels; ++_i29)
            rc_het(_i29, 1) = all_ntp(l).data_3d(j, i, (_i29 - (1) + (all_ntp(l).data_3d.lb(3))));
          l = name2ntpindex(std::string("het_ho2   "));
          for (int _i30 = 1; _i30 <= model_levels; ++_i30)
            rc_het(_i30, 2) = all_ntp(l).data_3d(j, i, (_i30 - (1) + (all_ntp(l).data_3d.lb(3))));
        } else {
          for (int _i32 = 1; _i32 <= 2; ++_i32)
            for (int _i31 = 1; _i31 <= model_levels; ++_i31)
              rc_het(_i31, _i32) = 0.0;
        }
        for (int _i33 = 1; _i33 <= model_levels; ++_i33)
          have_nat1d(_i33) = have_nat3d(j, i, _i33);
        for (int _i34 = 1; _i34 <= model_levels; ++_i34)
          stratflag(_i34) = l_stratosphere(j, i, (_i34 - (1) + (l_stratosphere.lb(3))));
        for (int _i36 = 1; _i36 <= jpdw; ++_i36)
          for (int _i35 = 1; _i35 <= model_levels; ++_i35)
            zwetrt2(_i35, _i36) = zwetrt(j, i, _i35, _i36);
        { const int _e37 = model_levels; const int _s38 = ukca_config.ukca_chem_seg_size;
        for (kcs = 1; _s38 > 0 ? kcs <= _e37 : kcs >= _e37; kcs += _s38) {
          kce = std::min<int>((kcs + ((ukca_config.ukca_chem_seg_size - 1))), model_levels);
          chunk_size = (((kce + 1)) - kcs);
          if ((chunk_size != ukca_config.ukca_chem_seg_size)) {
            ukca_reallocate_asad_arrays(chunk_size);
          }
          if ((uph2so4inaer == 1)) {
            if (ukca_config.l_fix_ukca_h2so4_ystore) {
              for (int _i39 = kcs; _i39 <= kce; ++_i39)
                ystore(_i39) = zftr(_i39, istore_h2so4);
            } else {
              for (int _i40 = kcs; _i40 <= kce; ++_i40)
                ystore(_i40) = y((_i40 - (kcs) + (1)), nn_h2so4);
            }
          }
          for (int _i41 = za.lb(1); _i41 <= za.ub(1); ++_i41)
            za(_i41) = 0.0;
          for (int _i42 = 1; _i42 <= chunk_size; ++_i42)
            za(_i42) = so4_sa(j, i, (_i42 - (1) + (kcs)));
          for (int _i43 = sph2o.lb(1); _i43 <= sph2o.ub(1); ++_i43)
            sph2o(_i43) = 0.0;
          if (ukca_config.l_ukca_het_psc) {
            for (int _i44 = 1; _i44 <= chunk_size; ++_i44)
              sph2o(_i44) = (qcf(j, i, (_i44 - (1) + (kcs))) / c_h2o);
          }
          {
            const int _c1l1 = kcs;
            const int _c1n1 = fext(_c1l1, kce);
            const int _c1l2 = 1;
            const int _c1n2 = fext(_c1l2, jpcspf);
            A2<double> _c1(1, _c1n1, 1, _c1n2);
            for (int _c1k2 = 0; _c1k2 < _c1n2; ++_c1k2) for (int _c1k1 = 0; _c1k1 < _c1n1; ++_c1k1) _c1(_c1k1 + 1, _c1k2 + 1) = zftr(_c1l1 + _c1k1, _c1l2 + _c1k2);  // copy-in
            const int _c2l1 = kcs;
            const int _c2n1 = fext(_c2l1, kce);
            const int _c2l2 = 1;
            const int _c2n2 = fext(_c2l2, jpdd);
            A2<double> _c2(1, _c2n1, 1, _c2n2);
            for (int _c2k2 = 0; _c2k2 < _c2n2; ++_c2k2) for (int _c2k1 = 0; _c2k1 < _c2n1; ++_c2k1) _c2(_c2k1 + 1, _c2k2 + 1) = zdryrt2(_c2l1 + _c2k1, _c2l2 + _c2k2);  // copy-in
            const int _c3l1 = kcs;
            const int _c3n1 = fext(_c3l1, kce);
            const int _c3l2 = 1;
            const int _c3n2 = fext(_c3l2, jpdw);
            A2<double> _c3(1, _c3n1, 1, _c3n2);
            for (int _c3k2 = 0; _c3k2 < _c3n2; ++_c3k2) for (int _c3k1 = 0; _c3k1 < _c3n1; ++_c3k1) _c3(_c3k1 + 1, _c3k2 + 1) = zwetrt2(_c3l1 + _c3k1, _c3l2 + _c3k2);  // copy-in
            const int _c4l1 = kcs;
            const int _c4n1 = fext(_c4l1, kce);
            const int _c4l2 = 1;
            const int _c4n2 = fext(_c4l2, 2);
            A2<double> _c4(1, _c4n1, 1, _c4n2);
            for (int _c4k2 = 0; _c4k2 < _c4n2; ++_c4k2) for (int _c4k1 = 0; _c4k1 < _c4n1; ++_c4k1) _c4(_c4k1 + 1, _c4k2 + 1) = rc_het(_c4l1 + _c4k1, _c4l2 + _c4k2);  // copy-in
            const int _c5l1 = kcs;
            const int _c5n1 = fext(_c5l1, kce);
            const int _c5l2 = 1;
            const int _c5n2 = fext(_c5l2, jppj);
            A2<double> _c5(1, _c5n1, 1, _c5n2);
            for (int _c5k2 = 0; _c5k2 < _c5n2; ++_c5k2) for (int _c5k1 = 0; _c5k1 < _c5n1; ++_c5k1) _c5(_c5k1 + 1, _c5k2 + 1) = zprt1d(_c5l1 + _c5k1, _c5l2 + _c5k2);  // copy-in
            asad_cdrive(_c1.v.data(), &zp(kcs), &zt(kcs), &zq(kcs), &co2_1d(kcs), &zfcloud(kcs), &zclw(kcs), j, i, klevel, _c2.v.data(), _c3.v.data(), _c4.v.data(), _c5.v.data(), chunk_size, &have_nat1d(kcs), &stratflag(kcs), &h_plus_1d_arr(kcs));
            for (int _c1k2 = 0; _c1k2 < _c1n2; ++_c1k2) for (int _c1k1 = 0; _c1k1 < _c1n1; ++_c1k1) zftr(_c1l1 + _c1k1, _c1l2 + _c1k2) = _c1(_c1k1 + 1, _c1k2 + 1);  // copy-out
          }
          for (int _i46 = 1; _i46 <= jpspec; ++_i46)
            for (int _i45 = kcs; _i45 <= kce; ++_i45)
              dpd_full(_i45, _i46) = dpd((_i45 - (kcs) + (1)), (_i46 - (1) + (dpd.lb(2))));
          for (int _i48 = 1; _i48 <= jpspec; ++_i48)
            for (int _i47 = kcs; _i47 <= kce; ++_i47)
              dpw_full(_i47, _i48) = dpw((_i47 - (kcs) + (1)), (_i48 - (1) + (dpw.lb(2))));
          for (int _i49 = kcs; _i49 <= kce; ++_i49)
            fpsc1_full(_i49) = fpsc1((_i49 - (kcs) + (1)));
          for (int _i50 = kcs; _i50 <= kce; ++_i50)
            fpsc2_full(_i50) = fpsc2((_i50 - (kcs) + (1)));
          for (int _i52 = 1; _i52 <= jpnr; ++_i52)
            for (int _i51 = kcs; _i51 <= kce; ++_i51)
              prk_full(_i51, _i52) = prk((_i51 - (kcs) + (1)), (_i52 - (1) + (prk.lb(2))));
          for (int _i54 = 1; _i54 <= jpspec; ++_i54)
            for (int _i53 = kcs; _i53 <= kce; ++_i53)
              y_full(_i53, _i54) = y((_i53 - (kcs) + (1)), (_i54 - (1) + (y.lb(2))));
          if (ukca_config.l_ukca_het_psc) {
            if ([&]() { for (int _i55 = sphno3.lb(1); _i55 <= sphno3.ub(1); ++_i55) if ((sphno3(_i55) > 0.0)) return true; return false; }()) {
              for (int _i56 = kcs; _i56 <= kce; ++_i56)
                shno3_3d(j, i, _i56) = (((sphno3((_i56 - (kcs) + (sphno3.lb(1)))) / tnd((_i56 - (kcs) + (tnd.lb(1)))))) * c_hono2);
            } else {
              for (int _i57 = kcs; _i57 <= kce; ++_i57)
                shno3_3d(j, i, _i57) = 0.0;
            }
          }
          if ((ukca_config.l_ukca_chem && ukca_config.l_ukca_nr_aqchem)) {
            if ((ihso3_h2o2 > 0)) {
              for (int _i58 = kcs; _i58 <= kce; ++_i58)
                delso2_wet_h2o2(j, i, _i58) = (delso2_wet_h2o2(j, i, _i58) + ((((rk((_i58 - (kcs) + (rk.lb(1))), ihso3_h2o2) * y((_i58 - (kcs) + (y.lb(1))), nn_so2)) * y((_i58 - (kcs) + (y.lb(1))), nn_h2o2))) * cdt_diag));
            }
            if ((ihso3_o3 > 0)) {
              for (int _i59 = kcs; _i59 <= kce; ++_i59)
                delso2_wet_o3(j, i, _i59) = (delso2_wet_o3(j, i, _i59) + ((((rk((_i59 - (kcs) + (rk.lb(1))), ihso3_o3) * y((_i59 - (kcs) + (y.lb(1))), nn_so2)) * y((_i59 - (kcs) + (y.lb(1))), nn_o3))) * cdt_diag));
            }
            if ((iso3_o3 > 0)) {
              for (int _i60 = kcs; _i60 <= kce; ++_i60)
                delso2_wet_o3(j, i, _i60) = (delso2_wet_o3(j, i, _i60) + ((((rk((_i60 - (kcs) + (rk.lb(1))), iso3_o3) * y((_i60 - (kcs) + (y.lb(1))), nn_so2)) * y((_i60 - (kcs) + (y.lb(1))), nn_o3))) * cdt_diag));
            }
            if (((iso2_oh > 0) && (ih2so4_hv > 0))) {
              for (int _i61 = kcs; _i61 <= kce; ++_i61)
                delh2so4_chem(j, i, _i61) = (delh2so4_chem(j, i, _i61) + ((((((rk((_i61 - (kcs) + (rk.lb(1))), iso2_oh) * y((_i61 - (kcs) + (y.lb(1))), nn_so2)) * y((_i61 - (kcs) + (y.lb(1))), nn_oh))) - ((rk((_i61 - (kcs) + (rk.lb(1))), ih2so4_hv) * y((_i61 - (kcs) + (y.lb(1))), nn_h2so4))))) * cdt_diag));
            } else if ((iso2_oh > 0)) {
              for (int _i62 = kcs; _i62 <= kce; ++_i62)
                delh2so4_chem(j, i, _i62) = (delh2so4_chem(j, i, _i62) + ((((rk((_i62 - (kcs) + (rk.lb(1))), iso2_oh) * y((_i62 - (kcs) + (y.lb(1))), nn_so2)) * y((_i62 - (kcs) + (y.lb(1))), nn_oh))) * cdt_diag));
            }
            if ((uph2so4inaer == 1)) {
              if (ukca_config.l_fix_ukca_h2so4_ystore) {
                for (int _i63 = kcs; _i63 <= kce; ++_i63)
                  delh2so4_chem(j, i, _i63) = (((zftr(_i63, istore_h2so4) - ystore(_i63))) / cdt_diag);
                for (int _i64 = kcs; _i64 <= kce; ++_i64)
                  zftr(_i64, istore_h2so4) = ystore(_i64);
              } else {
                for (int _i65 = y.lb(1); _i65 <= y.ub(1); ++_i65)
                  y(_i65, nn_h2so4) = ystore((_i65 - (y.lb(1)) + (kcs)));
              }
            }
          }
          jspf = 0;
          { const int _e66 = jpspec;
          for (js = 1; js <= _e66; ++js) {
            { const int _e67 = jpctr;
            for (jtr = 1; jtr <= _e67; ++jtr) {
              if ((fstreq(std::string(advt(jtr)), std::string(speci(js))))) {
                jspf = (jspf + 1);
                for (int _i68 = kcs; _i68 <= kce; ++_i68)
                  tracer(j, i, _i68, jtr) = (zftr(_i68, jspf) * c_species(jtr));
              }
            } }
            if (ukca_config.l_ukca_ro2_ntp) {
              { const int _e69 = jpro2;
              for (jro2 = 1; jro2 <= _e69; ++jro2) {
                if (((fstreq(std::string(spro2(jro2)), std::string(speci(js)))) && (fstreq(std::string(ctype(js)), std::string("OO"))))) {
                  jspf = (jspf + 1);
                  l = name2ntpindex(std::string(spro2(jro2)));
                  jna = nlnaro2(jro2);
                  for (int _i70 = kcs; _i70 <= kce; ++_i70)
                    all_ntp(l).data_3d(j, i, _i70) = (zftr(_i70, jspf) * c_na_species(jna));
                }
              } }
            }
          } }
          if (o1d_in_ss) {
            l = name2ntpindex(std::string("O(1D)     "));
            for (int _i71 = kcs; _i71 <= kce; ++_i71)
              all_ntp(l).data_3d(j, i, _i71) = (((y((_i71 - (kcs) + (y.lb(1))), nn_o1d) / tnd((_i71 - (kcs) + (tnd.lb(1)))))) * c_o1d);
          }
          if (o3p_in_ss) {
            l = name2ntpindex(std::string("O(3P)     "));
            for (int _i72 = kcs; _i72 <= kce; ++_i72)
              all_ntp(l).data_3d(j, i, _i72) = (((y((_i72 - (kcs) + (y.lb(1))), nn_o3p) / tnd((_i72 - (kcs) + (tnd.lb(1)))))) * c_o3p);
          }
          { const int _e73 = jpcspf;
          for (jspf = 1; jspf <= _e73; ++jspf) {
            if ((n_ch4 > 0)) {
              if ((fstreq(std::string(specf(jspf)), std::string(advt(n_ch4))))) {
                for (int _i74 = kcs; _i74 <= kce; ++_i74)
                  atm_ch4_mol(j, i, _i74) = ((((zftr(_i74, jspf) * tnd((_i74 - (kcs) + (tnd.lb(1))))) * volume(j, i, _i74)) * 1.0e6) / avogadro);
              }
            }
            if ((n_co > 0)) {
              if ((fstreq(std::string(specf(jspf)), std::string(advt(n_co))))) {
                for (int _i75 = kcs; _i75 <= kce; ++_i75)
                  atm_co_mol(j, i, _i75) = ((((zftr(_i75, jspf) * tnd((_i75 - (kcs) + (tnd.lb(1))))) * volume(j, i, _i75)) * 1.0e6) / avogadro);
              }
            }
            if ((n_n2o > 0)) {
              if ((fstreq(std::string(specf(jspf)), std::string(advt(n_n2o))))) {
                for (int _i76 = kcs; _i76 <= kce; ++_i76)
                  atm_n2o_mol(j, i, _i76) = ((((zftr(_i76, jspf) * tnd((_i76 - (kcs) + (tnd.lb(1))))) * volume(j, i, _i76)) * 1.0e6) / avogadro);
              }
            }
            if ((n_cf2cl2 > 0)) {
              if ((fstreq(std::string(specf(jspf)), std::string(advt(n_cf2cl2))))) {
                for (int _i77 = kcs; _i77 <= kce; ++_i77)
                  atm_cf2cl2_mol(j, i, _i77) = ((((zftr(_i77, jspf) * tnd((_i77 - (kcs) + (tnd.lb(1))))) * volume(j, i, _i77)) * 1.0e6) / avogadro);
              }
            }
            if ((n_cfcl3 > 0)) {
              if ((fstreq(std::string(specf(jspf)), std::string(advt(n_cfcl3))))) {
                for (int _i78 = kcs; _i78 <= kce; ++_i78)
                  atm_cfcl3_mol(j, i, _i78) = ((((zftr(_i78, jspf) * tnd((_i78 - (kcs) + (tnd.lb(1))))) * volume(j, i, _i78)) * 1.0e6) / avogadro);
              }
            }
            if ((n_mebr > 0)) {
              if ((fstreq(std::string(specf(jspf)), std::string(advt(n_mebr))))) {
                for (int _i79 = kcs; _i79 <= kce; ++_i79)
                  atm_mebr_mol(j, i, _i79) = ((((zftr(_i79, jspf) * tnd((_i79 - (kcs) + (tnd.lb(1))))) * volume(j, i, _i79)) * 1.0e6) / avogadro);
              }
            }
            if ((n_h2 > 0)) {
              if ((fstreq(std::string(specf(jspf)), std::string(advt(n_h2))))) {
                for (int _i80 = kcs; _i80 <= kce; ++_i80)
                  atm_h2_mol(j, i, _i80) = ((((zftr(_i80, jspf) * tnd((_i80 - (kcs) + (tnd.lb(1))))) * volume(j, i, _i80)) * 1.0e6) / avogadro);
              }
            }
          } }
        } }
        if ((chunk_size != ukca_config.ukca_chem_seg_size)) {
          ukca_reallocate_asad_arrays(ukca_config.ukca_chem_seg_size);
        }
        if ((l_asad_use_chem_diags && ((((l_asad_use_flux_rxns || l_asad_use_rxn_rates)) || ((l_asad_use_wetdep || l_asad_use_drydep)))))) asad_chemical_diagnostics(row_length, rows, model_levels, model_levels, ptr(dpd_full), ptr(dpw_full), ptr(prk_full), ptr(y_full), j, i, klevel, ptr(volume), ierr);
        if ((l_asad_use_chem_diags && l_asad_use_psc_diagnostic)) asad_psc_diagnostic(row_length, rows, model_levels, model_levels, ptr(fpsc1_full), ptr(fpsc2_full), j, i, klevel, ierr);
      } else {
        cmessage = "Column call is not available for Backward Euler schemes";
        errcode = 5;
        throw std::runtime_error("ukca_chemistry_ctl_col: error exit (ereport)");
      }
    } }
  } }
  if (ystore.allocated()) ystore = decltype(ystore)();
  return;
}

// ukca_reallocate_asad_arrays (ukca_chemistry_ctl_col_mod.f90 lines 714-842)
void ukca_reallocate_asad_arrays(int n_pnts) {
  throw std::runtime_error("ukca_reallocate_asad_arrays: lines 730-841 not ported (not run in the BOMEX reference)");
}

}  // namespace lfric::physics::uk
