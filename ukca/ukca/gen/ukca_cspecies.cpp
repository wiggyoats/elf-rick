// ukca_cspecies (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_cspecies.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/um/modules/umprintmgr.hpp"
#include "physics/ukca/modules/ukca_cspecies.hpp"

namespace lfric::physics::uk {

// ukca_calc_cspecies (ukca_cspecies.f90 lines 161-918)
void ukca_calc_cspecies() {
  using ukca_constants::c_br;
  using ukca_constants::c_brcl;
  using ukca_constants::c_bro;
  using ukca_constants::c_brono2;
  using ukca_constants::c_buoo;
  using ukca_constants::c_buooh;
  using ukca_constants::c_c2h4;
  using ukca_constants::c_c2h6;
  using ukca_constants::c_c3h6;
  using ukca_constants::c_c3h8;
  using ukca_constants::c_c4h10;
  using ukca_constants::c_c5h8;
  using ukca_constants::c_ccl4;
  using ukca_constants::c_cf2cl2;
  using ukca_constants::c_cf2clbr;
  using ukca_constants::c_cf2clcfcl2;
  using ukca_constants::c_cf3br;
  using ukca_constants::c_cfcl3;
  using ukca_constants::c_ch2br2;
  using ukca_constants::c_ch3oh;
  using ukca_constants::c_ch4;
  using ukca_constants::c_chf2cl;
  using ukca_constants::c_cl;
  using ukca_constants::c_cl2o2;
  using ukca_constants::c_clo;
  using ukca_constants::c_clono2;
  using ukca_constants::c_co;
  using ukca_constants::c_cos;
  using ukca_constants::c_cs2;
  using ukca_constants::c_dms;
  using ukca_constants::c_dmso;
  using ukca_constants::c_etcho;
  using ukca_constants::c_etco3;
  using ukca_constants::c_etoo;
  using ukca_constants::c_etooh;
  using ukca_constants::c_gly;
  using ukca_constants::c_h;
  using ukca_constants::c_h2;
  using ukca_constants::c_h2o;
  using ukca_constants::c_h2o2;
  using ukca_constants::c_h2s;
  using ukca_constants::c_h2so4;
  using ukca_constants::c_hacet;
  using ukca_constants::c_hbr;
  using ukca_constants::c_hcho;
  using ukca_constants::c_hcl;
  using ukca_constants::c_hcooh;
  using ukca_constants::c_ho2;
  using ukca_constants::c_ho2no2;
  using ukca_constants::c_hobr;
  using ukca_constants::c_hoc2h4o2;
  using ukca_constants::c_hoc3h6o2;
  using ukca_constants::c_hocl;
  using ukca_constants::c_hoipo2;
  using ukca_constants::c_homvko2;
  using ukca_constants::c_hono;
  using ukca_constants::c_hono2;
  using ukca_constants::c_iso2;
  using ukca_constants::c_ison;
  using ukca_constants::c_isooh;
  using ukca_constants::c_macr;
  using ukca_constants::c_macro2;
  using ukca_constants::c_macrooh;
  using ukca_constants::c_me2co;
  using ukca_constants::c_me2s;
  using ukca_constants::c_mebr;
  using ukca_constants::c_meccl3;
  using ukca_constants::c_mecho;
  using ukca_constants::c_mecl;
  using ukca_constants::c_meco2h;
  using ukca_constants::c_meco3;
  using ukca_constants::c_meco3h;
  using ukca_constants::c_mecoch2oo;
  using ukca_constants::c_mecoch2ooh;
  using ukca_constants::c_mek;
  using ukca_constants::c_meko2;
  using ukca_constants::c_memald;
  using ukca_constants::c_memald1;
  using ukca_constants::c_meoh;
  using ukca_constants::c_meono2;
  using ukca_constants::c_meoo;
  using ukca_constants::c_meooh;
  using ukca_constants::c_mgly;
  using ukca_constants::c_monoterp;
  using ukca_constants::c_mpan;
  using ukca_constants::c_msa;
  using ukca_constants::c_mvk;
  using ukca_constants::c_mvkooh;
  using ukca_constants::c_n;
  using ukca_constants::c_n2o;
  using ukca_constants::c_n2o5;
  using ukca_constants::c_nald;
  using ukca_constants::c_nh3;
  using ukca_constants::c_no;
  using ukca_constants::c_no2;
  using ukca_constants::c_no3;
  using ukca_constants::c_o1d;
  using ukca_constants::c_o3;
  using ukca_constants::c_o3p;
  using ukca_constants::c_oclo;
  using ukca_constants::c_oh;
  using ukca_constants::c_orgnit;
  using ukca_constants::c_oxyl1;
  using ukca_constants::c_oxylene;
  using ukca_constants::c_pan;
  using ukca_constants::c_ppan;
  using ukca_constants::c_proo;
  using ukca_constants::c_prooh;
  using ukca_constants::c_rnc2h4;
  using ukca_constants::c_rnc3h6;
  using ukca_constants::c_sec_org;
  using ukca_constants::c_so2;
  using ukca_constants::c_so3;
  using ukca_constants::c_tolp1;
  using ukca_constants::c_toluene;
  using ukca_constants::c_noa;
  using ukca_constants::c_sec_org_i;
  using ukca_constants::c_meo2no2;
  using ukca_constants::c_etono2;
  using ukca_constants::c_prono2;
  using ukca_constants::c_c2h2;
  using ukca_constants::c_benzene;
  using ukca_constants::c_tbut2ene;
  using ukca_constants::c_proh;
  using ukca_constants::c_etoh;
  using ukca_constants::c_etco3h;
  using ukca_constants::c_hoch2co3;
  using ukca_constants::c_hoch2co3h;
  using ukca_constants::c_hoch2ch2o2;
  using ukca_constants::c_hoch2cho;
  using ukca_constants::c_hoc2h4ooh;
  using ukca_constants::c_hoc2h4no3;
  using ukca_constants::c_phan;
  using ukca_constants::c_ch3sch2oo;
  using ukca_constants::c_ch3s;
  using ukca_constants::c_ch3so;
  using ukca_constants::c_ch3so2;
  using ukca_constants::c_ch3so3;
  using ukca_constants::c_msia;
  using ukca_constants::c_alkaooh;
  using ukca_constants::c_mekooh;
  using ukca_constants::c_rn13no3;
  using ukca_constants::c_rn16no3;
  using ukca_constants::c_rn19no3;
  using ukca_constants::c_ra13no3;
  using ukca_constants::c_ra16no3;
  using ukca_constants::c_ra19no3;
  using ukca_constants::c_rtx24no3;
  using ukca_constants::c_rn9no3;
  using ukca_constants::c_rn12no3;
  using ukca_constants::c_rn15no3;
  using ukca_constants::c_rn18no3;
  using ukca_constants::c_ru14no3;
  using ukca_constants::c_rtn28no3;
  using ukca_constants::c_rtn25no3;
  using ukca_constants::c_rtn23no3;
  using ukca_constants::c_rtx28no3;
  using ukca_constants::c_rtx22no3;
  using ukca_constants::c_rn16ooh;
  using ukca_constants::c_rn19ooh;
  using ukca_constants::c_rn14ooh;
  using ukca_constants::c_rn17ooh;
  using ukca_constants::c_nru14ooh;
  using ukca_constants::c_nru12ooh;
  using ukca_constants::c_rn9ooh;
  using ukca_constants::c_rn12ooh;
  using ukca_constants::c_rn15ooh;
  using ukca_constants::c_rn18ooh;
  using ukca_constants::c_nrn6ooh;
  using ukca_constants::c_nrn9ooh;
  using ukca_constants::c_nrn12ooh;
  using ukca_constants::c_ra13ooh;
  using ukca_constants::c_ra16ooh;
  using ukca_constants::c_ra19ooh;
  using ukca_constants::c_rtn28ooh;
  using ukca_constants::c_nrtn28ooh;
  using ukca_constants::c_rtn26ooh;
  using ukca_constants::c_rtn25ooh;
  using ukca_constants::c_rtn24ooh;
  using ukca_constants::c_rtn23ooh;
  using ukca_constants::c_rtn14ooh;
  using ukca_constants::c_rtn10ooh;
  using ukca_constants::c_rtx28ooh;
  using ukca_constants::c_rtx24ooh;
  using ukca_constants::c_rtx22ooh;
  using ukca_constants::c_nrtx28ooh;
  using ukca_constants::c_carb14;
  using ukca_constants::c_carb17;
  using ukca_constants::c_carb11a;
  using ukca_constants::c_carb10;
  using ukca_constants::c_carb13;
  using ukca_constants::c_carb16;
  using ukca_constants::c_carb9;
  using ukca_constants::c_carb12;
  using ukca_constants::c_carb15;
  using ukca_constants::c_ucarb12;
  using ukca_constants::c_nucarb12;
  using ukca_constants::c_udcarb8;
  using ukca_constants::c_udcarb11;
  using ukca_constants::c_udcarb14;
  using ukca_constants::c_tncarb26;
  using ukca_constants::c_tncarb10;
  using ukca_constants::c_tncarb12;
  using ukca_constants::c_tncarb11;
  using ukca_constants::c_ccarb12;
  using ukca_constants::c_tncarb15;
  using ukca_constants::c_rcooh25;
  using ukca_constants::c_txcarb24;
  using ukca_constants::c_txcarb22;
  using ukca_constants::c_ru12pan;
  using ukca_constants::c_rtn26pan;
  using ukca_constants::c_aroh14;
  using ukca_constants::c_aroh17;
  using ukca_constants::c_arnoh14;
  using ukca_constants::c_arnoh17;
  using ukca_constants::c_anhy;
  using ukca_constants::c_cri;
  using ukca_constants::c_dhpcarb9;
  using ukca_constants::c_hpucarb12;
  using ukca_constants::c_hucarb9;
  using ukca_constants::c_iepox;
  using ukca_constants::c_hmml;
  using ukca_constants::c_dhpr12ooh;
  using ukca_constants::c_dhcarb9;
  using ukca_constants::c_ru12no3;
  using ukca_constants::c_ru10no3;
  using ukca_constants::c_dhpr12o2;
  using ukca_constants::c_ru10ao2;
  using ukca_constants::c_maco3;
  using asad_mod::advt;
  using asad_mod::nadvt;
  using asad_mod::speci;
  using asad_mod::jpctr;
  using asad_mod::jpspec;
  using ukca_config_specification_mod::ukca_config;
  using umprintmgr::printstatus;
  using umprintmgr::prstatus_oper;
  using ukca_cspecies::n_ox;
  using ukca_cspecies::n_o3;
  using ukca_cspecies::n_o3s;
  using ukca_cspecies::n_nox;
  using ukca_cspecies::n_no;
  using ukca_cspecies::n_no2;
  using ukca_cspecies::n_no3;
  using ukca_cspecies::n_n2o5;
  using ukca_cspecies::n_ho2no2;
  using ukca_cspecies::n_hono2;
  using ukca_cspecies::n_pan;
  using ukca_cspecies::n_ison;
  using ukca_cspecies::n_orgnit;
  using ukca_cspecies::n_rnc2h4;
  using ukca_cspecies::n_rnc3h6;
  using ukca_cspecies::n_h2o2;
  using ukca_cspecies::n_ch4;
  using ukca_cspecies::n_sx;
  using ukca_cspecies::n_h2;
  using ukca_cspecies::n_h2o;
  using ukca_cspecies::n_cl;
  using ukca_cspecies::n_ox1;
  using ukca_cspecies::n_sx1;
  using ukca_cspecies::n_dms;
  using ukca_cspecies::n_so2;
  using ukca_cspecies::n_so3;
  using ukca_cspecies::n_h2so4;
  using ukca_cspecies::n_sec_org;
  using ukca_cspecies::n_sec_org_i;
  using ukca_cspecies::n_cfcl3;
  using ukca_cspecies::n_cf2cl2;
  using ukca_cspecies::n_bro;
  using ukca_cspecies::n_hcl;
  using ukca_cspecies::n_o1d;
  using ukca_cspecies::n_passive;
  using ukca_cspecies::n_hcho;
  using ukca_cspecies::n_c2h6;
  using ukca_cspecies::n_mecho;
  using ukca_cspecies::n_c3h8;
  using ukca_cspecies::n_me2co;
  using ukca_cspecies::n_c5h8;
  using ukca_cspecies::n_mgly;
  using ukca_cspecies::n_c4h10;
  using ukca_cspecies::n_mek;
  using ukca_cspecies::n_c2h4;
  using ukca_cspecies::n_c3h6;
  using ukca_cspecies::n_oxylene;
  using ukca_cspecies::n_ch3oh;
  using ukca_cspecies::n_gly;
  using ukca_cspecies::n_mvk;
  using ukca_cspecies::n_toluene;
  using ukca_cspecies::n_co;
  using ukca_cspecies::n_n2o;
  using ukca_cspecies::n_mebr;
  using ukca_cspecies::n_nh3;
  using ukca_cspecies::nn_o3;
  using ukca_cspecies::nn_o3s;
  using ukca_cspecies::nn_oh;
  using ukca_cspecies::nn_ho2;
  using ukca_cspecies::nn_h2o2;
  using ukca_cspecies::nn_no;
  using ukca_cspecies::nn_no2;
  using ukca_cspecies::nn_o1d;
  using ukca_cspecies::nn_o3p;
  using ukca_cspecies::nn_meoo;
  using ukca_cspecies::nn_meco3;
  using ukca_cspecies::nn_etoo;
  using ukca_cspecies::nn_etco3;
  using ukca_cspecies::nn_nproo;
  using ukca_cspecies::nn_nprooh;
  using ukca_cspecies::nn_iproo;
  using ukca_cspecies::nn_iprooh;
  using ukca_cspecies::nn_mecoch2oo;
  using ukca_cspecies::nn_no3;
  using ukca_cspecies::nn_n2o5;
  using ukca_cspecies::nn_ho2no2;
  using ukca_cspecies::nn_hono2;
  using ukca_cspecies::nn_ch4;
  using ukca_cspecies::nn_so2;
  using ukca_cspecies::nn_so3;
  using ukca_cspecies::nn_h2so4;
  using ukca_cspecies::nn_ohs;
  using ukca_cspecies::nn_ho2s;
  using ukca_cspecies::nn_o1ds;
  using ukca_cspecies::nn_o3ps;
  using ukca_cspecies::nn_n;
  using ukca_cspecies::nn_cl;
  using ukca_cspecies::nn_clo;
  using ukca_cspecies::nn_hcl;
  using ukca_cspecies::nn_cl2o2;
  using ukca_cspecies::nn_meo;
  using ukca_cspecies::nn_bro;
  using ukca_cspecies::nn_br;
  using ukca_cspecies::nn_buoo;
  using ukca_cspecies::nn_meko2;
  using ukca_cspecies::nn_hoc2h4o2;
  using ukca_cspecies::nn_hoc3h6o2;
  using ukca_cspecies::nn_oxyl1;
  using ukca_cspecies::nn_memald1;
  using ukca_cspecies::nn_hoipo2;
  using ukca_cspecies::nn_homvko2;
  using ukca_cspecies::nn_tolp1;
  using ukca_cspecies::nn_cfcl3;
  using ukca_cspecies::nn_cf2cl2;
  using ukca_cspecies::nn_nh3;
  using ukca_cspecies::c_species;
  using ukca_cspecies::c_na_species;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_CALC_CSPECIES";
  [[maybe_unused]] int errcode = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int m = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  for (int _i1 = c_species.lb(1); _i1 <= c_species.ub(1); ++_i1)
    c_species(_i1) = 0.0;
  for (int _i2 = c_species.lb(1); _i2 <= c_species.ub(1); ++_i2)
    if (((fstreq(std::string(advt((_i2 - (c_species.lb(1)) + (advt.lb(1))))), std::string("Ox        "))))) c_species(_i2) = c_o3;
  for (int _i3 = c_species.lb(1); _i3 <= c_species.ub(1); ++_i3)
    if (((fstreq(std::string(advt((_i3 - (c_species.lb(1)) + (advt.lb(1))))), std::string("O3        "))))) c_species(_i3) = c_o3;
  for (int _i4 = c_species.lb(1); _i4 <= c_species.ub(1); ++_i4)
    if (((fstreq(std::string(advt((_i4 - (c_species.lb(1)) + (advt.lb(1))))), std::string("NO        "))))) c_species(_i4) = c_no;
  for (int _i5 = c_species.lb(1); _i5 <= c_species.ub(1); ++_i5)
    if (((fstreq(std::string(advt((_i5 - (c_species.lb(1)) + (advt.lb(1))))), std::string("NO2       "))))) c_species(_i5) = c_no2;
  for (int _i6 = c_species.lb(1); _i6 <= c_species.ub(1); ++_i6)
    if (((fstreq(std::string(advt((_i6 - (c_species.lb(1)) + (advt.lb(1))))), std::string("NO3       "))))) c_species(_i6) = c_no3;
  for (int _i7 = c_species.lb(1); _i7 <= c_species.ub(1); ++_i7)
    if (((fstreq(std::string(advt((_i7 - (c_species.lb(1)) + (advt.lb(1))))), std::string("NOx       "))))) c_species(_i7) = c_no2;
  for (int _i8 = c_species.lb(1); _i8 <= c_species.ub(1); ++_i8)
    if (((fstreq(std::string(advt((_i8 - (c_species.lb(1)) + (advt.lb(1))))), std::string("N2O5      "))))) c_species(_i8) = c_n2o5;
  for (int _i9 = c_species.lb(1); _i9 <= c_species.ub(1); ++_i9)
    if (((fstreq(std::string(advt((_i9 - (c_species.lb(1)) + (advt.lb(1))))), std::string("HO2NO2    "))))) c_species(_i9) = c_ho2no2;
  for (int _i10 = c_species.lb(1); _i10 <= c_species.ub(1); ++_i10)
    if (((fstreq(std::string(advt((_i10 - (c_species.lb(1)) + (advt.lb(1))))), std::string("HONO2     "))))) c_species(_i10) = c_hono2;
  for (int _i11 = c_species.lb(1); _i11 <= c_species.ub(1); ++_i11)
    if (((fstreq(std::string(advt((_i11 - (c_species.lb(1)) + (advt.lb(1))))), std::string("H2O2      "))))) c_species(_i11) = c_h2o2;
  for (int _i12 = c_species.lb(1); _i12 <= c_species.ub(1); ++_i12)
    if (((fstreq(std::string(advt((_i12 - (c_species.lb(1)) + (advt.lb(1))))), std::string("CH4       "))))) c_species(_i12) = c_ch4;
  for (int _i13 = c_species.lb(1); _i13 <= c_species.ub(1); ++_i13)
    if (((fstreq(std::string(advt((_i13 - (c_species.lb(1)) + (advt.lb(1))))), std::string("CO        "))))) c_species(_i13) = c_co;
  for (int _i14 = c_species.lb(1); _i14 <= c_species.ub(1); ++_i14)
    if (((fstreq(std::string(advt((_i14 - (c_species.lb(1)) + (advt.lb(1))))), std::string("HCHO      "))))) c_species(_i14) = c_hcho;
  for (int _i15 = c_species.lb(1); _i15 <= c_species.ub(1); ++_i15)
    if (((fstreq(std::string(advt((_i15 - (c_species.lb(1)) + (advt.lb(1))))), std::string("MeOOH     "))))) c_species(_i15) = c_meooh;
  for (int _i16 = c_species.lb(1); _i16 <= c_species.ub(1); ++_i16)
    if (((fstreq(std::string(advt((_i16 - (c_species.lb(1)) + (advt.lb(1))))), std::string("HONO      "))))) c_species(_i16) = c_hono;
  for (int _i17 = c_species.lb(1); _i17 <= c_species.ub(1); ++_i17)
    if (((fstreq(std::string(advt((_i17 - (c_species.lb(1)) + (advt.lb(1))))), std::string("C2H6      "))))) c_species(_i17) = c_c2h6;
  for (int _i18 = c_species.lb(1); _i18 <= c_species.ub(1); ++_i18)
    if (((fstreq(std::string(advt((_i18 - (c_species.lb(1)) + (advt.lb(1))))), std::string("EtOOH     "))))) c_species(_i18) = c_etooh;
  for (int _i19 = c_species.lb(1); _i19 <= c_species.ub(1); ++_i19)
    if (((fstreq(std::string(advt((_i19 - (c_species.lb(1)) + (advt.lb(1))))), std::string("MeCHO     "))))) c_species(_i19) = c_mecho;
  for (int _i20 = c_species.lb(1); _i20 <= c_species.ub(1); ++_i20)
    if (((fstreq(std::string(advt((_i20 - (c_species.lb(1)) + (advt.lb(1))))), std::string("PAN       "))))) c_species(_i20) = c_pan;
  for (int _i21 = c_species.lb(1); _i21 <= c_species.ub(1); ++_i21)
    if (((fstreq(std::string(advt((_i21 - (c_species.lb(1)) + (advt.lb(1))))), std::string("C3H8      "))))) c_species(_i21) = c_c3h8;
  for (int _i22 = c_species.lb(1); _i22 <= c_species.ub(1); ++_i22)
    if (((fstreq(std::string(advt((_i22 - (c_species.lb(1)) + (advt.lb(1))))), std::string("i-PrOOH   "))))) c_species(_i22) = c_prooh;
  for (int _i23 = c_species.lb(1); _i23 <= c_species.ub(1); ++_i23)
    if (((fstreq(std::string(advt((_i23 - (c_species.lb(1)) + (advt.lb(1))))), std::string("n-PrOOH   "))))) c_species(_i23) = c_prooh;
  for (int _i24 = c_species.lb(1); _i24 <= c_species.ub(1); ++_i24)
    if (((fstreq(std::string(advt((_i24 - (c_species.lb(1)) + (advt.lb(1))))), std::string("EtCHO     "))))) c_species(_i24) = c_etcho;
  for (int _i25 = c_species.lb(1); _i25 <= c_species.ub(1); ++_i25)
    if (((fstreq(std::string(advt((_i25 - (c_species.lb(1)) + (advt.lb(1))))), std::string("Me2CO     "))))) c_species(_i25) = c_me2co;
  for (int _i26 = c_species.lb(1); _i26 <= c_species.ub(1); ++_i26)
    if (((fstreq(std::string(advt((_i26 - (c_species.lb(1)) + (advt.lb(1))))), std::string("MeCOCH2OOH"))))) c_species(_i26) = c_mecoch2ooh;
  for (int _i27 = c_species.lb(1); _i27 <= c_species.ub(1); ++_i27)
    if (((fstreq(std::string(advt((_i27 - (c_species.lb(1)) + (advt.lb(1))))), std::string("PPAN      "))))) c_species(_i27) = c_ppan;
  for (int _i28 = c_species.lb(1); _i28 <= c_species.ub(1); ++_i28)
    if (((fstreq(std::string(advt((_i28 - (c_species.lb(1)) + (advt.lb(1))))), std::string("MeONO2    "))))) c_species(_i28) = c_meono2;
  for (int _i29 = c_species.lb(1); _i29 <= c_species.ub(1); ++_i29)
    if (((fstreq(std::string(advt((_i29 - (c_species.lb(1)) + (advt.lb(1))))), std::string("Sx        "))))) c_species(_i29) = c_o3;
  for (int _i30 = c_species.lb(1); _i30 <= c_species.ub(1); ++_i30)
    if (((fstreq(std::string(advt((_i30 - (c_species.lb(1)) + (advt.lb(1))))), std::string("O3S       "))))) c_species(_i30) = c_o3;
  for (int _i31 = c_species.lb(1); _i31 <= c_species.ub(1); ++_i31)
    if (((fstreq(std::string(advt((_i31 - (c_species.lb(1)) + (advt.lb(1))))), std::string("HOx       "))))) c_species(_i31) = c_ho2;
  for (int _i32 = c_species.lb(1); _i32 <= c_species.ub(1); ++_i32)
    if (((fstreq(std::string(advt((_i32 - (c_species.lb(1)) + (advt.lb(1))))), std::string("N2O       "))))) c_species(_i32) = c_n2o;
  for (int _i33 = c_species.lb(1); _i33 <= c_species.ub(1); ++_i33)
    if (((fstreq(std::string(advt((_i33 - (c_species.lb(1)) + (advt.lb(1))))), std::string("CFCl3     "))))) c_species(_i33) = c_cfcl3;
  for (int _i34 = c_species.lb(1); _i34 <= c_species.ub(1); ++_i34)
    if (((fstreq(std::string(advt((_i34 - (c_species.lb(1)) + (advt.lb(1))))), std::string("CF2Cl2    "))))) c_species(_i34) = c_cf2cl2;
  for (int _i35 = c_species.lb(1); _i35 <= c_species.ub(1); ++_i35)
    if (((fstreq(std::string(advt((_i35 - (c_species.lb(1)) + (advt.lb(1))))), std::string("H2O       "))))) c_species(_i35) = c_h2o;
  for (int _i36 = c_species.lb(1); _i36 <= c_species.ub(1); ++_i36)
    if (((fstreq(std::string(advt((_i36 - (c_species.lb(1)) + (advt.lb(1))))), std::string("ClONO2    "))))) c_species(_i36) = c_clono2;
  for (int _i37 = c_species.lb(1); _i37 <= c_species.ub(1); ++_i37)
    if (((fstreq(std::string(advt((_i37 - (c_species.lb(1)) + (advt.lb(1))))), std::string("Clx       "))))) c_species(_i37) = c_clo;
  for (int _i38 = c_species.lb(1); _i38 <= c_species.ub(1); ++_i38)
    if (((fstreq(std::string(advt((_i38 - (c_species.lb(1)) + (advt.lb(1))))), std::string("ClO       "))))) c_species(_i38) = c_clo;
  for (int _i39 = c_species.lb(1); _i39 <= c_species.ub(1); ++_i39)
    if (((fstreq(std::string(advt((_i39 - (c_species.lb(1)) + (advt.lb(1))))), std::string("Cl2O2     "))))) c_species(_i39) = c_cl2o2;
  for (int _i40 = c_species.lb(1); _i40 <= c_species.ub(1); ++_i40)
    if (((fstreq(std::string(advt((_i40 - (c_species.lb(1)) + (advt.lb(1))))), std::string("Cl        "))))) c_species(_i40) = c_cl;
  for (int _i41 = c_species.lb(1); _i41 <= c_species.ub(1); ++_i41)
    if (((fstreq(std::string(advt((_i41 - (c_species.lb(1)) + (advt.lb(1))))), std::string("HCl       "))))) c_species(_i41) = c_hcl;
  for (int _i42 = c_species.lb(1); _i42 <= c_species.ub(1); ++_i42)
    if (((fstreq(std::string(advt((_i42 - (c_species.lb(1)) + (advt.lb(1))))), std::string("HOCl      "))))) c_species(_i42) = c_hocl;
  for (int _i43 = c_species.lb(1); _i43 <= c_species.ub(1); ++_i43)
    if (((fstreq(std::string(advt((_i43 - (c_species.lb(1)) + (advt.lb(1))))), std::string("OClO      "))))) c_species(_i43) = c_oclo;
  for (int _i44 = c_species.lb(1); _i44 <= c_species.ub(1); ++_i44)
    if (((fstreq(std::string(advt((_i44 - (c_species.lb(1)) + (advt.lb(1))))), std::string("Br        "))))) c_species(_i44) = c_br;
  for (int _i45 = c_species.lb(1); _i45 <= c_species.ub(1); ++_i45)
    if (((fstreq(std::string(advt((_i45 - (c_species.lb(1)) + (advt.lb(1))))), std::string("BrO       "))))) c_species(_i45) = c_bro;
  for (int _i46 = c_species.lb(1); _i46 <= c_species.ub(1); ++_i46)
    if (((fstreq(std::string(advt((_i46 - (c_species.lb(1)) + (advt.lb(1))))), std::string("Brx       "))))) c_species(_i46) = c_bro;
  for (int _i47 = c_species.lb(1); _i47 <= c_species.ub(1); ++_i47)
    if (((fstreq(std::string(advt((_i47 - (c_species.lb(1)) + (advt.lb(1))))), std::string("HOBr      "))))) c_species(_i47) = c_hobr;
  for (int _i48 = c_species.lb(1); _i48 <= c_species.ub(1); ++_i48)
    if (((fstreq(std::string(advt((_i48 - (c_species.lb(1)) + (advt.lb(1))))), std::string("BrONO2    "))))) c_species(_i48) = c_brono2;
  for (int _i49 = c_species.lb(1); _i49 <= c_species.ub(1); ++_i49)
    if (((fstreq(std::string(advt((_i49 - (c_species.lb(1)) + (advt.lb(1))))), std::string("BrCl      "))))) c_species(_i49) = c_brcl;
  for (int _i50 = c_species.lb(1); _i50 <= c_species.ub(1); ++_i50)
    if (((fstreq(std::string(advt((_i50 - (c_species.lb(1)) + (advt.lb(1))))), std::string("MeBr      "))))) c_species(_i50) = c_mebr;
  for (int _i51 = c_species.lb(1); _i51 <= c_species.ub(1); ++_i51)
    if (((fstreq(std::string(advt((_i51 - (c_species.lb(1)) + (advt.lb(1))))), std::string("HBr       "))))) c_species(_i51) = c_hbr;
  for (int _i52 = c_species.lb(1); _i52 <= c_species.ub(1); ++_i52)
    if (((fstreq(std::string(advt((_i52 - (c_species.lb(1)) + (advt.lb(1))))), std::string("CF2ClCFCl2"))))) c_species(_i52) = c_cf2clcfcl2;
  for (int _i53 = c_species.lb(1); _i53 <= c_species.ub(1); ++_i53)
    if (((fstreq(std::string(advt((_i53 - (c_species.lb(1)) + (advt.lb(1))))), std::string("CHF2Cl    "))))) c_species(_i53) = c_chf2cl;
  for (int _i54 = c_species.lb(1); _i54 <= c_species.ub(1); ++_i54)
    if (((fstreq(std::string(advt((_i54 - (c_species.lb(1)) + (advt.lb(1))))), std::string("MeCCl3    "))))) c_species(_i54) = c_meccl3;
  for (int _i55 = c_species.lb(1); _i55 <= c_species.ub(1); ++_i55)
    if (((fstreq(std::string(advt((_i55 - (c_species.lb(1)) + (advt.lb(1))))), std::string("CCl4      "))))) c_species(_i55) = c_ccl4;
  for (int _i56 = c_species.lb(1); _i56 <= c_species.ub(1); ++_i56)
    if (((fstreq(std::string(advt((_i56 - (c_species.lb(1)) + (advt.lb(1))))), std::string("MeCl      "))))) c_species(_i56) = c_mecl;
  for (int _i57 = c_species.lb(1); _i57 <= c_species.ub(1); ++_i57)
    if (((fstreq(std::string(advt((_i57 - (c_species.lb(1)) + (advt.lb(1))))), std::string("CF2ClBr   "))))) c_species(_i57) = c_cf2clbr;
  for (int _i58 = c_species.lb(1); _i58 <= c_species.ub(1); ++_i58)
    if (((fstreq(std::string(advt((_i58 - (c_species.lb(1)) + (advt.lb(1))))), std::string("CF3Br     "))))) c_species(_i58) = c_cf3br;
  for (int _i59 = c_species.lb(1); _i59 <= c_species.ub(1); ++_i59)
    if (((fstreq(std::string(advt((_i59 - (c_species.lb(1)) + (advt.lb(1))))), std::string("CH2Br2    "))))) c_species(_i59) = c_ch2br2;
  for (int _i60 = c_species.lb(1); _i60 <= c_species.ub(1); ++_i60)
    if (((fstreq(std::string(advt((_i60 - (c_species.lb(1)) + (advt.lb(1))))), std::string("C5H8      "))))) c_species(_i60) = c_c5h8;
  for (int _i61 = c_species.lb(1); _i61 <= c_species.ub(1); ++_i61)
    if (((fstreq(std::string(advt((_i61 - (c_species.lb(1)) + (advt.lb(1))))), std::string("ISO2      "))))) c_species(_i61) = c_iso2;
  for (int _i62 = c_species.lb(1); _i62 <= c_species.ub(1); ++_i62)
    if (((fstreq(std::string(advt((_i62 - (c_species.lb(1)) + (advt.lb(1))))), std::string("ISOOH     "))))) c_species(_i62) = c_isooh;
  for (int _i63 = c_species.lb(1); _i63 <= c_species.ub(1); ++_i63)
    if (((fstreq(std::string(advt((_i63 - (c_species.lb(1)) + (advt.lb(1))))), std::string("ISON      "))))) c_species(_i63) = c_ison;
  for (int _i64 = c_species.lb(1); _i64 <= c_species.ub(1); ++_i64)
    if (((fstreq(std::string(advt((_i64 - (c_species.lb(1)) + (advt.lb(1))))), std::string("MACR      "))))) c_species(_i64) = c_macr;
  for (int _i65 = c_species.lb(1); _i65 <= c_species.ub(1); ++_i65)
    if (((fstreq(std::string(advt((_i65 - (c_species.lb(1)) + (advt.lb(1))))), std::string("MACRO2    "))))) c_species(_i65) = c_macro2;
  for (int _i66 = c_species.lb(1); _i66 <= c_species.ub(1); ++_i66)
    if (((fstreq(std::string(advt((_i66 - (c_species.lb(1)) + (advt.lb(1))))), std::string("MACROOH   "))))) c_species(_i66) = c_macrooh;
  for (int _i67 = c_species.lb(1); _i67 <= c_species.ub(1); ++_i67)
    if (((fstreq(std::string(advt((_i67 - (c_species.lb(1)) + (advt.lb(1))))), std::string("MPAN      "))))) c_species(_i67) = c_mpan;
  for (int _i68 = c_species.lb(1); _i68 <= c_species.ub(1); ++_i68)
    if (((fstreq(std::string(advt((_i68 - (c_species.lb(1)) + (advt.lb(1))))), std::string("HACET     "))))) c_species(_i68) = c_hacet;
  for (int _i69 = c_species.lb(1); _i69 <= c_species.ub(1); ++_i69)
    if (((fstreq(std::string(advt((_i69 - (c_species.lb(1)) + (advt.lb(1))))), std::string("MGLY      "))))) c_species(_i69) = c_mgly;
  for (int _i70 = c_species.lb(1); _i70 <= c_species.ub(1); ++_i70)
    if (((fstreq(std::string(advt((_i70 - (c_species.lb(1)) + (advt.lb(1))))), std::string("NALD      "))))) c_species(_i70) = c_nald;
  for (int _i71 = c_species.lb(1); _i71 <= c_species.ub(1); ++_i71)
    if (((fstreq(std::string(advt((_i71 - (c_species.lb(1)) + (advt.lb(1))))), std::string("HCOOH     "))))) c_species(_i71) = c_hcooh;
  for (int _i72 = c_species.lb(1); _i72 <= c_species.ub(1); ++_i72)
    if (((fstreq(std::string(advt((_i72 - (c_species.lb(1)) + (advt.lb(1))))), std::string("MeCO3H    "))))) c_species(_i72) = c_meco3h;
  for (int _i73 = c_species.lb(1); _i73 <= c_species.ub(1); ++_i73)
    if (((fstreq(std::string(advt((_i73 - (c_species.lb(1)) + (advt.lb(1))))), std::string("MeCO2H    "))))) c_species(_i73) = c_meco2h;
  for (int _i74 = c_species.lb(1); _i74 <= c_species.ub(1); ++_i74)
    if (((fstreq(std::string(advt((_i74 - (c_species.lb(1)) + (advt.lb(1))))), std::string("SO2       "))))) c_species(_i74) = c_so2;
  for (int _i75 = c_species.lb(1); _i75 <= c_species.ub(1); ++_i75)
    if (((fstreq(std::string(advt((_i75 - (c_species.lb(1)) + (advt.lb(1))))), std::string("SO3       "))))) c_species(_i75) = c_so3;
  for (int _i76 = c_species.lb(1); _i76 <= c_species.ub(1); ++_i76)
    if (((fstreq(std::string(advt((_i76 - (c_species.lb(1)) + (advt.lb(1))))), std::string("DMS       "))))) c_species(_i76) = c_dms;
  for (int _i77 = c_species.lb(1); _i77 <= c_species.ub(1); ++_i77)
    if (((fstreq(std::string(advt((_i77 - (c_species.lb(1)) + (advt.lb(1))))), std::string("DMSO      "))))) c_species(_i77) = c_dmso;
  for (int _i78 = c_species.lb(1); _i78 <= c_species.ub(1); ++_i78)
    if (((fstreq(std::string(advt((_i78 - (c_species.lb(1)) + (advt.lb(1))))), std::string("Me2S      "))))) c_species(_i78) = c_me2s;
  for (int _i79 = c_species.lb(1); _i79 <= c_species.ub(1); ++_i79)
    if (((fstreq(std::string(advt((_i79 - (c_species.lb(1)) + (advt.lb(1))))), std::string("COS       "))))) c_species(_i79) = c_cos;
  for (int _i80 = c_species.lb(1); _i80 <= c_species.ub(1); ++_i80)
    if (((fstreq(std::string(advt((_i80 - (c_species.lb(1)) + (advt.lb(1))))), std::string("H2S       "))))) c_species(_i80) = c_h2s;
  for (int _i81 = c_species.lb(1); _i81 <= c_species.ub(1); ++_i81)
    if (((fstreq(std::string(advt((_i81 - (c_species.lb(1)) + (advt.lb(1))))), std::string("CS2       "))))) c_species(_i81) = c_cs2;
  for (int _i82 = c_species.lb(1); _i82 <= c_species.ub(1); ++_i82)
    if (((fstreq(std::string(advt((_i82 - (c_species.lb(1)) + (advt.lb(1))))), std::string("MSA       "))))) c_species(_i82) = c_msa;
  for (int _i83 = c_species.lb(1); _i83 <= c_species.ub(1); ++_i83)
    if (((fstreq(std::string(advt((_i83 - (c_species.lb(1)) + (advt.lb(1))))), std::string("H2SO4     "))))) c_species(_i83) = c_h2so4;
  for (int _i84 = c_species.lb(1); _i84 <= c_species.ub(1); ++_i84)
    if (((fstreq(std::string(advt((_i84 - (c_species.lb(1)) + (advt.lb(1))))), std::string("NH3       "))))) c_species(_i84) = c_nh3;
  for (int _i85 = c_species.lb(1); _i85 <= c_species.ub(1); ++_i85)
    if (((fstreq(std::string(advt((_i85 - (c_species.lb(1)) + (advt.lb(1))))), std::string("MeOH      "))))) c_species(_i85) = c_meoh;
  for (int _i86 = c_species.lb(1); _i86 <= c_species.ub(1); ++_i86)
    if (((fstreq(std::string(advt((_i86 - (c_species.lb(1)) + (advt.lb(1))))), std::string("Monoterp  "))))) c_species(_i86) = c_monoterp;
  for (int _i87 = c_species.lb(1); _i87 <= c_species.ub(1); ++_i87)
    if (((fstreq(std::string(advt((_i87 - (c_species.lb(1)) + (advt.lb(1))))), std::string("Sec_Org   "))))) c_species(_i87) = c_sec_org;
  for (int _i88 = c_species.lb(1); _i88 <= c_species.ub(1); ++_i88)
    if (((fstreq(std::string(advt((_i88 - (c_species.lb(1)) + (advt.lb(1))))), std::string("SEC_ORG_I "))))) c_species(_i88) = c_sec_org_i;
  for (int _i89 = c_species.lb(1); _i89 <= c_species.ub(1); ++_i89)
    if (((fstreq(std::string(advt((_i89 - (c_species.lb(1)) + (advt.lb(1))))), std::string("O(3P)     "))))) c_species(_i89) = c_o3p;
  for (int _i90 = c_species.lb(1); _i90 <= c_species.ub(1); ++_i90)
    if (((fstreq(std::string(advt((_i90 - (c_species.lb(1)) + (advt.lb(1))))), std::string("OH        "))))) c_species(_i90) = c_oh;
  for (int _i91 = c_species.lb(1); _i91 <= c_species.ub(1); ++_i91)
    if (((fstreq(std::string(advt((_i91 - (c_species.lb(1)) + (advt.lb(1))))), std::string("HO2       "))))) c_species(_i91) = c_ho2;
  for (int _i92 = c_species.lb(1); _i92 <= c_species.ub(1); ++_i92)
    if (((fstreq(std::string(advt((_i92 - (c_species.lb(1)) + (advt.lb(1))))), std::string("MeOO      "))))) c_species(_i92) = c_meoo;
  for (int _i93 = c_species.lb(1); _i93 <= c_species.ub(1); ++_i93)
    if (((fstreq(std::string(advt((_i93 - (c_species.lb(1)) + (advt.lb(1))))), std::string("EtOO      "))))) c_species(_i93) = c_etoo;
  for (int _i94 = c_species.lb(1); _i94 <= c_species.ub(1); ++_i94)
    if (((fstreq(std::string(advt((_i94 - (c_species.lb(1)) + (advt.lb(1))))), std::string("MeCO3     "))))) c_species(_i94) = c_meco3;
  for (int _i95 = c_species.lb(1); _i95 <= c_species.ub(1); ++_i95)
    if (((fstreq(std::string(advt((_i95 - (c_species.lb(1)) + (advt.lb(1))))), std::string("n-PrOO    "))))) c_species(_i95) = c_proo;
  for (int _i96 = c_species.lb(1); _i96 <= c_species.ub(1); ++_i96)
    if (((fstreq(std::string(advt((_i96 - (c_species.lb(1)) + (advt.lb(1))))), std::string("i-PrOO    "))))) c_species(_i96) = c_proo;
  for (int _i97 = c_species.lb(1); _i97 <= c_species.ub(1); ++_i97)
    if (((fstreq(std::string(advt((_i97 - (c_species.lb(1)) + (advt.lb(1))))), std::string("EtCO3     "))))) c_species(_i97) = c_etco3;
  for (int _i98 = c_species.lb(1); _i98 <= c_species.ub(1); ++_i98)
    if (((fstreq(std::string(advt((_i98 - (c_species.lb(1)) + (advt.lb(1))))), std::string("MeCOCH2OO "))))) c_species(_i98) = c_mecoch2oo;
  for (int _i99 = c_species.lb(1); _i99 <= c_species.ub(1); ++_i99)
    if (((fstreq(std::string(advt((_i99 - (c_species.lb(1)) + (advt.lb(1))))), std::string("O(3P)S    "))))) c_species(_i99) = c_o3p;
  for (int _i100 = c_species.lb(1); _i100 <= c_species.ub(1); ++_i100)
    if (((fstreq(std::string(advt((_i100 - (c_species.lb(1)) + (advt.lb(1))))), std::string("O(1D)S    "))))) c_species(_i100) = c_o1d;
  for (int _i101 = c_species.lb(1); _i101 <= c_species.ub(1); ++_i101)
    if (((fstreq(std::string(advt((_i101 - (c_species.lb(1)) + (advt.lb(1))))), std::string("OHS       "))))) c_species(_i101) = c_oh;
  for (int _i102 = c_species.lb(1); _i102 <= c_species.ub(1); ++_i102)
    if (((fstreq(std::string(advt((_i102 - (c_species.lb(1)) + (advt.lb(1))))), std::string("HO2S      "))))) c_species(_i102) = c_ho2;
  for (int _i103 = c_species.lb(1); _i103 <= c_species.ub(1); ++_i103)
    if (((fstreq(std::string(advt((_i103 - (c_species.lb(1)) + (advt.lb(1))))), std::string("N         "))))) c_species(_i103) = c_n;
  for (int _i104 = c_species.lb(1); _i104 <= c_species.ub(1); ++_i104)
    if (((fstreq(std::string(advt((_i104 - (c_species.lb(1)) + (advt.lb(1))))), std::string("H         "))))) c_species(_i104) = c_h;
  for (int _i105 = c_species.lb(1); _i105 <= c_species.ub(1); ++_i105)
    if (((fstreq(std::string(advt((_i105 - (c_species.lb(1)) + (advt.lb(1))))), std::string("H2        "))))) c_species(_i105) = c_h2;
  for (int _i106 = c_species.lb(1); _i106 <= c_species.ub(1); ++_i106)
    if (((fstreq(std::string(advt((_i106 - (c_species.lb(1)) + (advt.lb(1))))), std::string("C4H10     "))))) c_species(_i106) = c_c4h10;
  for (int _i107 = c_species.lb(1); _i107 <= c_species.ub(1); ++_i107)
    if (((fstreq(std::string(advt((_i107 - (c_species.lb(1)) + (advt.lb(1))))), std::string("MEK       "))))) c_species(_i107) = c_mek;
  for (int _i108 = c_species.lb(1); _i108 <= c_species.ub(1); ++_i108)
    if (((fstreq(std::string(advt((_i108 - (c_species.lb(1)) + (advt.lb(1))))), std::string("C2H4      "))))) c_species(_i108) = c_c2h4;
  for (int _i109 = c_species.lb(1); _i109 <= c_species.ub(1); ++_i109)
    if (((fstreq(std::string(advt((_i109 - (c_species.lb(1)) + (advt.lb(1))))), std::string("C3H6      "))))) c_species(_i109) = c_c3h6;
  for (int _i110 = c_species.lb(1); _i110 <= c_species.ub(1); ++_i110)
    if (((fstreq(std::string(advt((_i110 - (c_species.lb(1)) + (advt.lb(1))))), std::string("oXYLENE   "))))) c_species(_i110) = c_oxylene;
  for (int _i111 = c_species.lb(1); _i111 <= c_species.ub(1); ++_i111)
    if (((fstreq(std::string(advt((_i111 - (c_species.lb(1)) + (advt.lb(1))))), std::string("s-BuOOH   "))))) c_species(_i111) = c_buooh;
  for (int _i112 = c_species.lb(1); _i112 <= c_species.ub(1); ++_i112)
    if (((fstreq(std::string(advt((_i112 - (c_species.lb(1)) + (advt.lb(1))))), std::string("CH3OH     "))))) c_species(_i112) = c_ch3oh;
  for (int _i113 = c_species.lb(1); _i113 <= c_species.ub(1); ++_i113)
    if (((fstreq(std::string(advt((_i113 - (c_species.lb(1)) + (advt.lb(1))))), std::string("MeOH      "))))) c_species(_i113) = c_ch3oh;
  for (int _i114 = c_species.lb(1); _i114 <= c_species.ub(1); ++_i114)
    if (((fstreq(std::string(advt((_i114 - (c_species.lb(1)) + (advt.lb(1))))), std::string("GLY       "))))) c_species(_i114) = c_gly;
  for (int _i115 = c_species.lb(1); _i115 <= c_species.ub(1); ++_i115)
    if (((fstreq(std::string(advt((_i115 - (c_species.lb(1)) + (advt.lb(1))))), std::string("MEMALD    "))))) c_species(_i115) = c_memald;
  for (int _i116 = c_species.lb(1); _i116 <= c_species.ub(1); ++_i116)
    if (((fstreq(std::string(advt((_i116 - (c_species.lb(1)) + (advt.lb(1))))), std::string("MVK       "))))) c_species(_i116) = c_mvk;
  for (int _i117 = c_species.lb(1); _i117 <= c_species.ub(1); ++_i117)
    if (((fstreq(std::string(advt((_i117 - (c_species.lb(1)) + (advt.lb(1))))), std::string("MVKOOH    "))))) c_species(_i117) = c_mvkooh;
  for (int _i118 = c_species.lb(1); _i118 <= c_species.ub(1); ++_i118)
    if (((fstreq(std::string(advt((_i118 - (c_species.lb(1)) + (advt.lb(1))))), std::string("TOLUENE   "))))) c_species(_i118) = c_toluene;
  for (int _i119 = c_species.lb(1); _i119 <= c_species.ub(1); ++_i119)
    if (((fstreq(std::string(advt((_i119 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RNC2H4    "))))) c_species(_i119) = c_rnc2h4;
  for (int _i120 = c_species.lb(1); _i120 <= c_species.ub(1); ++_i120)
    if (((fstreq(std::string(advt((_i120 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RNC3H6    "))))) c_species(_i120) = c_rnc3h6;
  for (int _i121 = c_species.lb(1); _i121 <= c_species.ub(1); ++_i121)
    if (((fstreq(std::string(advt((_i121 - (c_species.lb(1)) + (advt.lb(1))))), std::string("ORGNIT    "))))) c_species(_i121) = c_orgnit;
  for (int _i122 = c_species.lb(1); _i122 <= c_species.ub(1); ++_i122)
    if (((fstreq(std::string(advt((_i122 - (c_species.lb(1)) + (advt.lb(1))))), std::string("NOA       "))))) c_species(_i122) = c_noa;
  for (int _i123 = c_species.lb(1); _i123 <= c_species.ub(1); ++_i123)
    if (((fstreq(std::string(advt((_i123 - (c_species.lb(1)) + (advt.lb(1))))), std::string("MeO2NO2   "))))) c_species(_i123) = c_meo2no2;
  for (int _i124 = c_species.lb(1); _i124 <= c_species.ub(1); ++_i124)
    if (((fstreq(std::string(advt((_i124 - (c_species.lb(1)) + (advt.lb(1))))), std::string("EtONO2    "))))) c_species(_i124) = c_etono2;
  for (int _i125 = c_species.lb(1); _i125 <= c_species.ub(1); ++_i125)
    if (((fstreq(std::string(advt((_i125 - (c_species.lb(1)) + (advt.lb(1))))), std::string("i-PrONO2  "))))) c_species(_i125) = c_prono2;
  for (int _i126 = c_species.lb(1); _i126 <= c_species.ub(1); ++_i126)
    if (((fstreq(std::string(advt((_i126 - (c_species.lb(1)) + (advt.lb(1))))), std::string("C2H2      "))))) c_species(_i126) = c_c2h2;
  for (int _i127 = c_species.lb(1); _i127 <= c_species.ub(1); ++_i127)
    if (((fstreq(std::string(advt((_i127 - (c_species.lb(1)) + (advt.lb(1))))), std::string("BENZENE   "))))) c_species(_i127) = c_benzene;
  for (int _i128 = c_species.lb(1); _i128 <= c_species.ub(1); ++_i128)
    if (((fstreq(std::string(advt((_i128 - (c_species.lb(1)) + (advt.lb(1))))), std::string("APINENE   "))))) c_species(_i128) = c_monoterp;
  for (int _i129 = c_species.lb(1); _i129 <= c_species.ub(1); ++_i129)
    if (((fstreq(std::string(advt((_i129 - (c_species.lb(1)) + (advt.lb(1))))), std::string("BPINENE   "))))) c_species(_i129) = c_monoterp;
  for (int _i130 = c_species.lb(1); _i130 <= c_species.ub(1); ++_i130)
    if (((fstreq(std::string(advt((_i130 - (c_species.lb(1)) + (advt.lb(1))))), std::string("TBUT2ENE  "))))) c_species(_i130) = c_tbut2ene;
  for (int _i131 = c_species.lb(1); _i131 <= c_species.ub(1); ++_i131)
    if (((fstreq(std::string(advt((_i131 - (c_species.lb(1)) + (advt.lb(1))))), std::string("n-PrOH    "))))) c_species(_i131) = c_proh;
  for (int _i132 = c_species.lb(1); _i132 <= c_species.ub(1); ++_i132)
    if (((fstreq(std::string(advt((_i132 - (c_species.lb(1)) + (advt.lb(1))))), std::string("i-PrOH    "))))) c_species(_i132) = c_proh;
  for (int _i133 = c_species.lb(1); _i133 <= c_species.ub(1); ++_i133)
    if (((fstreq(std::string(advt((_i133 - (c_species.lb(1)) + (advt.lb(1))))), std::string("EtOH      "))))) c_species(_i133) = c_etoh;
  for (int _i134 = c_species.lb(1); _i134 <= c_species.ub(1); ++_i134)
    if (((fstreq(std::string(advt((_i134 - (c_species.lb(1)) + (advt.lb(1))))), std::string("EtCO3H    "))))) c_species(_i134) = c_etco3h;
  for (int _i135 = c_species.lb(1); _i135 <= c_species.ub(1); ++_i135)
    if (((fstreq(std::string(advt((_i135 - (c_species.lb(1)) + (advt.lb(1))))), std::string("HOCH2CO3  "))))) c_species(_i135) = c_hoch2co3;
  for (int _i136 = c_species.lb(1); _i136 <= c_species.ub(1); ++_i136)
    if (((fstreq(std::string(advt((_i136 - (c_species.lb(1)) + (advt.lb(1))))), std::string("HOCH2CO3H "))))) c_species(_i136) = c_hoch2co3h;
  for (int _i137 = c_species.lb(1); _i137 <= c_species.ub(1); ++_i137)
    if (((fstreq(std::string(advt((_i137 - (c_species.lb(1)) + (advt.lb(1))))), std::string("HOCH2CH2O2"))))) c_species(_i137) = c_hoch2ch2o2;
  for (int _i138 = c_species.lb(1); _i138 <= c_species.ub(1); ++_i138)
    if (((fstreq(std::string(advt((_i138 - (c_species.lb(1)) + (advt.lb(1))))), std::string("HOCH2CHO  "))))) c_species(_i138) = c_hoch2cho;
  for (int _i139 = c_species.lb(1); _i139 <= c_species.ub(1); ++_i139)
    if (((fstreq(std::string(advt((_i139 - (c_species.lb(1)) + (advt.lb(1))))), std::string("HOC2H4OOH "))))) c_species(_i139) = c_hoc2h4ooh;
  for (int _i140 = c_species.lb(1); _i140 <= c_species.ub(1); ++_i140)
    if (((fstreq(std::string(advt((_i140 - (c_species.lb(1)) + (advt.lb(1))))), std::string("HOC2H4NO3 "))))) c_species(_i140) = c_hoc2h4no3;
  for (int _i141 = c_species.lb(1); _i141 <= c_species.ub(1); ++_i141)
    if (((fstreq(std::string(advt((_i141 - (c_species.lb(1)) + (advt.lb(1))))), std::string("PHAN      "))))) c_species(_i141) = c_phan;
  for (int _i142 = c_species.lb(1); _i142 <= c_species.ub(1); ++_i142)
    if (((fstreq(std::string(advt((_i142 - (c_species.lb(1)) + (advt.lb(1))))), std::string("MeSCH2OO "))))) c_species(_i142) = c_ch3sch2oo;
  for (int _i143 = c_species.lb(1); _i143 <= c_species.ub(1); ++_i143)
    if (((fstreq(std::string(advt((_i143 - (c_species.lb(1)) + (advt.lb(1))))), std::string("MeS      "))))) c_species(_i143) = c_ch3s;
  for (int _i144 = c_species.lb(1); _i144 <= c_species.ub(1); ++_i144)
    if (((fstreq(std::string(advt((_i144 - (c_species.lb(1)) + (advt.lb(1))))), std::string("MeSO     "))))) c_species(_i144) = c_ch3so;
  for (int _i145 = c_species.lb(1); _i145 <= c_species.ub(1); ++_i145)
    if (((fstreq(std::string(advt((_i145 - (c_species.lb(1)) + (advt.lb(1))))), std::string("MeSO2    "))))) c_species(_i145) = c_ch3so2;
  for (int _i146 = c_species.lb(1); _i146 <= c_species.ub(1); ++_i146)
    if (((fstreq(std::string(advt((_i146 - (c_species.lb(1)) + (advt.lb(1))))), std::string("MeSO3    "))))) c_species(_i146) = c_ch3so3;
  for (int _i147 = c_species.lb(1); _i147 <= c_species.ub(1); ++_i147)
    if (((fstreq(std::string(advt((_i147 - (c_species.lb(1)) + (advt.lb(1))))), std::string("MSIA      "))))) c_species(_i147) = c_msia;
  for (int _i148 = c_species.lb(1); _i148 <= c_species.ub(1); ++_i148)
    if (((fstreq(std::string(advt((_i148 - (c_species.lb(1)) + (advt.lb(1))))), std::string("CARB7     "))))) c_species(_i148) = c_hacet;
  for (int _i149 = c_species.lb(1); _i149 <= c_species.ub(1); ++_i149)
    if (((fstreq(std::string(advt((_i149 - (c_species.lb(1)) + (advt.lb(1))))), std::string("CARB3     "))))) c_species(_i149) = c_gly;
  for (int _i150 = c_species.lb(1); _i150 <= c_species.ub(1); ++_i150)
    if (((fstreq(std::string(advt((_i150 - (c_species.lb(1)) + (advt.lb(1))))), std::string("CARB6     "))))) c_species(_i150) = c_mgly;
  for (int _i151 = c_species.lb(1); _i151 <= c_species.ub(1); ++_i151)
    if (((fstreq(std::string(advt((_i151 - (c_species.lb(1)) + (advt.lb(1))))), std::string("UCARB10   "))))) c_species(_i151) = c_macr;
  for (int _i152 = c_species.lb(1); _i152 <= c_species.ub(1); ++_i152)
    if (((fstreq(std::string(advt((_i152 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RN10NO3   "))))) c_species(_i152) = c_prono2;
  for (int _i153 = c_species.lb(1); _i153 <= c_species.ub(1); ++_i153)
    if (((fstreq(std::string(advt((_i153 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RN13NO3   "))))) c_species(_i153) = c_rn13no3;
  for (int _i154 = c_species.lb(1); _i154 <= c_species.ub(1); ++_i154)
    if (((fstreq(std::string(advt((_i154 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RN16NO3   "))))) c_species(_i154) = c_rn16no3;
  for (int _i155 = c_species.lb(1); _i155 <= c_species.ub(1); ++_i155)
    if (((fstreq(std::string(advt((_i155 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RN19NO3   "))))) c_species(_i155) = c_rn19no3;
  for (int _i156 = c_species.lb(1); _i156 <= c_species.ub(1); ++_i156)
    if (((fstreq(std::string(advt((_i156 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RA13NO3   "))))) c_species(_i156) = c_ra13no3;
  for (int _i157 = c_species.lb(1); _i157 <= c_species.ub(1); ++_i157)
    if (((fstreq(std::string(advt((_i157 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RA16NO3   "))))) c_species(_i157) = c_ra16no3;
  for (int _i158 = c_species.lb(1); _i158 <= c_species.ub(1); ++_i158)
    if (((fstreq(std::string(advt((_i158 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RA19NO3   "))))) c_species(_i158) = c_ra19no3;
  for (int _i159 = c_species.lb(1); _i159 <= c_species.ub(1); ++_i159)
    if (((fstreq(std::string(advt((_i159 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RTX24NO3  "))))) c_species(_i159) = c_rtx24no3;
  for (int _i160 = c_species.lb(1); _i160 <= c_species.ub(1); ++_i160)
    if (((fstreq(std::string(advt((_i160 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RN9NO3    "))))) c_species(_i160) = c_rn9no3;
  for (int _i161 = c_species.lb(1); _i161 <= c_species.ub(1); ++_i161)
    if (((fstreq(std::string(advt((_i161 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RN12NO3   "))))) c_species(_i161) = c_rn12no3;
  for (int _i162 = c_species.lb(1); _i162 <= c_species.ub(1); ++_i162)
    if (((fstreq(std::string(advt((_i162 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RN15NO3   "))))) c_species(_i162) = c_rn15no3;
  for (int _i163 = c_species.lb(1); _i163 <= c_species.ub(1); ++_i163)
    if (((fstreq(std::string(advt((_i163 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RN18NO3   "))))) c_species(_i163) = c_rn18no3;
  for (int _i164 = c_species.lb(1); _i164 <= c_species.ub(1); ++_i164)
    if (((fstreq(std::string(advt((_i164 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RU14NO3   "))))) c_species(_i164) = c_ru14no3;
  for (int _i165 = c_species.lb(1); _i165 <= c_species.ub(1); ++_i165)
    if (((fstreq(std::string(advt((_i165 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RTN28NO3  "))))) c_species(_i165) = c_rtn28no3;
  for (int _i166 = c_species.lb(1); _i166 <= c_species.ub(1); ++_i166)
    if (((fstreq(std::string(advt((_i166 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RTN25NO3  "))))) c_species(_i166) = c_rtn25no3;
  for (int _i167 = c_species.lb(1); _i167 <= c_species.ub(1); ++_i167)
    if (((fstreq(std::string(advt((_i167 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RTN23NO3  "))))) c_species(_i167) = c_rtn23no3;
  for (int _i168 = c_species.lb(1); _i168 <= c_species.ub(1); ++_i168)
    if (((fstreq(std::string(advt((_i168 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RTX28NO3  "))))) c_species(_i168) = c_rtx28no3;
  for (int _i169 = c_species.lb(1); _i169 <= c_species.ub(1); ++_i169)
    if (((fstreq(std::string(advt((_i169 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RTX22NO3  "))))) c_species(_i169) = c_rtx22no3;
  for (int _i170 = c_species.lb(1); _i170 <= c_species.ub(1); ++_i170)
    if (((fstreq(std::string(advt((_i170 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RN10OOH   "))))) c_species(_i170) = c_prooh;
  for (int _i171 = c_species.lb(1); _i171 <= c_species.ub(1); ++_i171)
    if (((fstreq(std::string(advt((_i171 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RN13OOH   "))))) c_species(_i171) = c_buooh;
  for (int _i172 = c_species.lb(1); _i172 <= c_species.ub(1); ++_i172)
    if (((fstreq(std::string(advt((_i172 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RN16OOH   "))))) c_species(_i172) = c_rn16ooh;
  for (int _i173 = c_species.lb(1); _i173 <= c_species.ub(1); ++_i173)
    if (((fstreq(std::string(advt((_i173 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RN19OOH   "))))) c_species(_i173) = c_rn19ooh;
  for (int _i174 = c_species.lb(1); _i174 <= c_species.ub(1); ++_i174)
    if (((fstreq(std::string(advt((_i174 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RN8OOH    "))))) c_species(_i174) = c_alkaooh;
  for (int _i175 = c_species.lb(1); _i175 <= c_species.ub(1); ++_i175)
    if (((fstreq(std::string(advt((_i175 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RN11OOH   "))))) c_species(_i175) = c_mekooh;
  for (int _i176 = c_species.lb(1); _i176 <= c_species.ub(1); ++_i176)
    if (((fstreq(std::string(advt((_i176 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RN14OOH   "))))) c_species(_i176) = c_rn14ooh;
  for (int _i177 = c_species.lb(1); _i177 <= c_species.ub(1); ++_i177)
    if (((fstreq(std::string(advt((_i177 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RN17OOH   "))))) c_species(_i177) = c_rn17ooh;
  for (int _i178 = c_species.lb(1); _i178 <= c_species.ub(1); ++_i178)
    if (((fstreq(std::string(advt((_i178 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RU14OOH   "))))) c_species(_i178) = c_isooh;
  for (int _i179 = c_species.lb(1); _i179 <= c_species.ub(1); ++_i179)
    if (((fstreq(std::string(advt((_i179 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RU12OOH   "))))) c_species(_i179) = c_cri;
  for (int _i180 = c_species.lb(1); _i180 <= c_species.ub(1); ++_i180)
    if (((fstreq(std::string(advt((_i180 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RU10OOH   "))))) c_species(_i180) = c_macrooh;
  for (int _i181 = c_species.lb(1); _i181 <= c_species.ub(1); ++_i181)
    if (((fstreq(std::string(advt((_i181 - (c_species.lb(1)) + (advt.lb(1))))), std::string("NRU14OOH  "))))) c_species(_i181) = c_nru14ooh;
  for (int _i182 = c_species.lb(1); _i182 <= c_species.ub(1); ++_i182)
    if (((fstreq(std::string(advt((_i182 - (c_species.lb(1)) + (advt.lb(1))))), std::string("NRU12OOH  "))))) c_species(_i182) = c_nru12ooh;
  for (int _i183 = c_species.lb(1); _i183 <= c_species.ub(1); ++_i183)
    if (((fstreq(std::string(advt((_i183 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RN9OOH    "))))) c_species(_i183) = c_rn9ooh;
  for (int _i184 = c_species.lb(1); _i184 <= c_species.ub(1); ++_i184)
    if (((fstreq(std::string(advt((_i184 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RN12OOH   "))))) c_species(_i184) = c_rn12ooh;
  for (int _i185 = c_species.lb(1); _i185 <= c_species.ub(1); ++_i185)
    if (((fstreq(std::string(advt((_i185 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RN15OOH   "))))) c_species(_i185) = c_rn15ooh;
  for (int _i186 = c_species.lb(1); _i186 <= c_species.ub(1); ++_i186)
    if (((fstreq(std::string(advt((_i186 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RN18OOH   "))))) c_species(_i186) = c_rn18ooh;
  for (int _i187 = c_species.lb(1); _i187 <= c_species.ub(1); ++_i187)
    if (((fstreq(std::string(advt((_i187 - (c_species.lb(1)) + (advt.lb(1))))), std::string("NRN6OOH   "))))) c_species(_i187) = c_nrn6ooh;
  for (int _i188 = c_species.lb(1); _i188 <= c_species.ub(1); ++_i188)
    if (((fstreq(std::string(advt((_i188 - (c_species.lb(1)) + (advt.lb(1))))), std::string("NRN9OOH   "))))) c_species(_i188) = c_nrn9ooh;
  for (int _i189 = c_species.lb(1); _i189 <= c_species.ub(1); ++_i189)
    if (((fstreq(std::string(advt((_i189 - (c_species.lb(1)) + (advt.lb(1))))), std::string("NRN12OOH  "))))) c_species(_i189) = c_nrn12ooh;
  for (int _i190 = c_species.lb(1); _i190 <= c_species.ub(1); ++_i190)
    if (((fstreq(std::string(advt((_i190 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RA13OOH   "))))) c_species(_i190) = c_ra13ooh;
  for (int _i191 = c_species.lb(1); _i191 <= c_species.ub(1); ++_i191)
    if (((fstreq(std::string(advt((_i191 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RA16OOH   "))))) c_species(_i191) = c_ra16ooh;
  for (int _i192 = c_species.lb(1); _i192 <= c_species.ub(1); ++_i192)
    if (((fstreq(std::string(advt((_i192 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RA19OOH   "))))) c_species(_i192) = c_ra19ooh;
  for (int _i193 = c_species.lb(1); _i193 <= c_species.ub(1); ++_i193)
    if (((fstreq(std::string(advt((_i193 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RTN28OOH  "))))) c_species(_i193) = c_rtn28ooh;
  for (int _i194 = c_species.lb(1); _i194 <= c_species.ub(1); ++_i194)
    if (((fstreq(std::string(advt((_i194 - (c_species.lb(1)) + (advt.lb(1))))), std::string("NRTN28OOH "))))) c_species(_i194) = c_nrtn28ooh;
  for (int _i195 = c_species.lb(1); _i195 <= c_species.ub(1); ++_i195)
    if (((fstreq(std::string(advt((_i195 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RTN26OOH  "))))) c_species(_i195) = c_rtn26ooh;
  for (int _i196 = c_species.lb(1); _i196 <= c_species.ub(1); ++_i196)
    if (((fstreq(std::string(advt((_i196 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RTN25OOH  "))))) c_species(_i196) = c_rtn25ooh;
  for (int _i197 = c_species.lb(1); _i197 <= c_species.ub(1); ++_i197)
    if (((fstreq(std::string(advt((_i197 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RTN24OOH  "))))) c_species(_i197) = c_rtn24ooh;
  for (int _i198 = c_species.lb(1); _i198 <= c_species.ub(1); ++_i198)
    if (((fstreq(std::string(advt((_i198 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RTN23OOH  "))))) c_species(_i198) = c_rtn23ooh;
  for (int _i199 = c_species.lb(1); _i199 <= c_species.ub(1); ++_i199)
    if (((fstreq(std::string(advt((_i199 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RTN14OOH  "))))) c_species(_i199) = c_rtn14ooh;
  for (int _i200 = c_species.lb(1); _i200 <= c_species.ub(1); ++_i200)
    if (((fstreq(std::string(advt((_i200 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RTN10OOH  "))))) c_species(_i200) = c_rtn10ooh;
  for (int _i201 = c_species.lb(1); _i201 <= c_species.ub(1); ++_i201)
    if (((fstreq(std::string(advt((_i201 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RTX28OOH  "))))) c_species(_i201) = c_rtx28ooh;
  for (int _i202 = c_species.lb(1); _i202 <= c_species.ub(1); ++_i202)
    if (((fstreq(std::string(advt((_i202 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RTX24OOH  "))))) c_species(_i202) = c_rtx24ooh;
  for (int _i203 = c_species.lb(1); _i203 <= c_species.ub(1); ++_i203)
    if (((fstreq(std::string(advt((_i203 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RTX22OOH  "))))) c_species(_i203) = c_rtx22ooh;
  for (int _i204 = c_species.lb(1); _i204 <= c_species.ub(1); ++_i204)
    if (((fstreq(std::string(advt((_i204 - (c_species.lb(1)) + (advt.lb(1))))), std::string("NRTX28OOH "))))) c_species(_i204) = c_nrtx28ooh;
  for (int _i205 = c_species.lb(1); _i205 <= c_species.ub(1); ++_i205)
    if (((fstreq(std::string(advt((_i205 - (c_species.lb(1)) + (advt.lb(1))))), std::string("CARB14    "))))) c_species(_i205) = c_carb14;
  for (int _i206 = c_species.lb(1); _i206 <= c_species.ub(1); ++_i206)
    if (((fstreq(std::string(advt((_i206 - (c_species.lb(1)) + (advt.lb(1))))), std::string("CARB17    "))))) c_species(_i206) = c_carb17;
  for (int _i207 = c_species.lb(1); _i207 <= c_species.ub(1); ++_i207)
    if (((fstreq(std::string(advt((_i207 - (c_species.lb(1)) + (advt.lb(1))))), std::string("CARB11A   "))))) c_species(_i207) = c_carb11a;
  for (int _i208 = c_species.lb(1); _i208 <= c_species.ub(1); ++_i208)
    if (((fstreq(std::string(advt((_i208 - (c_species.lb(1)) + (advt.lb(1))))), std::string("CARB10    "))))) c_species(_i208) = c_carb10;
  for (int _i209 = c_species.lb(1); _i209 <= c_species.ub(1); ++_i209)
    if (((fstreq(std::string(advt((_i209 - (c_species.lb(1)) + (advt.lb(1))))), std::string("CARB13    "))))) c_species(_i209) = c_carb13;
  for (int _i210 = c_species.lb(1); _i210 <= c_species.ub(1); ++_i210)
    if (((fstreq(std::string(advt((_i210 - (c_species.lb(1)) + (advt.lb(1))))), std::string("CARB16    "))))) c_species(_i210) = c_carb16;
  for (int _i211 = c_species.lb(1); _i211 <= c_species.ub(1); ++_i211)
    if (((fstreq(std::string(advt((_i211 - (c_species.lb(1)) + (advt.lb(1))))), std::string("CARB9     "))))) c_species(_i211) = c_carb9;
  for (int _i212 = c_species.lb(1); _i212 <= c_species.ub(1); ++_i212)
    if (((fstreq(std::string(advt((_i212 - (c_species.lb(1)) + (advt.lb(1))))), std::string("CARB12    "))))) c_species(_i212) = c_carb12;
  for (int _i213 = c_species.lb(1); _i213 <= c_species.ub(1); ++_i213)
    if (((fstreq(std::string(advt((_i213 - (c_species.lb(1)) + (advt.lb(1))))), std::string("CARB15    "))))) c_species(_i213) = c_carb15;
  for (int _i214 = c_species.lb(1); _i214 <= c_species.ub(1); ++_i214)
    if (((fstreq(std::string(advt((_i214 - (c_species.lb(1)) + (advt.lb(1))))), std::string("UCARB12   "))))) c_species(_i214) = c_ucarb12;
  for (int _i215 = c_species.lb(1); _i215 <= c_species.ub(1); ++_i215)
    if (((fstreq(std::string(advt((_i215 - (c_species.lb(1)) + (advt.lb(1))))), std::string("NUCARB12  "))))) c_species(_i215) = c_nucarb12;
  for (int _i216 = c_species.lb(1); _i216 <= c_species.ub(1); ++_i216)
    if (((fstreq(std::string(advt((_i216 - (c_species.lb(1)) + (advt.lb(1))))), std::string("UDCARB8   "))))) c_species(_i216) = c_udcarb8;
  for (int _i217 = c_species.lb(1); _i217 <= c_species.ub(1); ++_i217)
    if (((fstreq(std::string(advt((_i217 - (c_species.lb(1)) + (advt.lb(1))))), std::string("UDCARB11  "))))) c_species(_i217) = c_udcarb11;
  for (int _i218 = c_species.lb(1); _i218 <= c_species.ub(1); ++_i218)
    if (((fstreq(std::string(advt((_i218 - (c_species.lb(1)) + (advt.lb(1))))), std::string("UDCARB14  "))))) c_species(_i218) = c_udcarb14;
  for (int _i219 = c_species.lb(1); _i219 <= c_species.ub(1); ++_i219)
    if (((fstreq(std::string(advt((_i219 - (c_species.lb(1)) + (advt.lb(1))))), std::string("TNCARB26  "))))) c_species(_i219) = c_tncarb26;
  for (int _i220 = c_species.lb(1); _i220 <= c_species.ub(1); ++_i220)
    if (((fstreq(std::string(advt((_i220 - (c_species.lb(1)) + (advt.lb(1))))), std::string("TNCARB10  "))))) c_species(_i220) = c_tncarb10;
  for (int _i221 = c_species.lb(1); _i221 <= c_species.ub(1); ++_i221)
    if (((fstreq(std::string(advt((_i221 - (c_species.lb(1)) + (advt.lb(1))))), std::string("TNCARB12  "))))) c_species(_i221) = c_tncarb12;
  for (int _i222 = c_species.lb(1); _i222 <= c_species.ub(1); ++_i222)
    if (((fstreq(std::string(advt((_i222 - (c_species.lb(1)) + (advt.lb(1))))), std::string("TNCARB11  "))))) c_species(_i222) = c_tncarb11;
  for (int _i223 = c_species.lb(1); _i223 <= c_species.ub(1); ++_i223)
    if (((fstreq(std::string(advt((_i223 - (c_species.lb(1)) + (advt.lb(1))))), std::string("CCARB12   "))))) c_species(_i223) = c_ccarb12;
  for (int _i224 = c_species.lb(1); _i224 <= c_species.ub(1); ++_i224)
    if (((fstreq(std::string(advt((_i224 - (c_species.lb(1)) + (advt.lb(1))))), std::string("TNCARB15  "))))) c_species(_i224) = c_tncarb15;
  for (int _i225 = c_species.lb(1); _i225 <= c_species.ub(1); ++_i225)
    if (((fstreq(std::string(advt((_i225 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RCOOH25   "))))) c_species(_i225) = c_rcooh25;
  for (int _i226 = c_species.lb(1); _i226 <= c_species.ub(1); ++_i226)
    if (((fstreq(std::string(advt((_i226 - (c_species.lb(1)) + (advt.lb(1))))), std::string("TXCARB24  "))))) c_species(_i226) = c_txcarb24;
  for (int _i227 = c_species.lb(1); _i227 <= c_species.ub(1); ++_i227)
    if (((fstreq(std::string(advt((_i227 - (c_species.lb(1)) + (advt.lb(1))))), std::string("TXCARB22  "))))) c_species(_i227) = c_txcarb22;
  for (int _i228 = c_species.lb(1); _i228 <= c_species.ub(1); ++_i228)
    if (((fstreq(std::string(advt((_i228 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RU12PAN   "))))) c_species(_i228) = c_ru12pan;
  for (int _i229 = c_species.lb(1); _i229 <= c_species.ub(1); ++_i229)
    if (((fstreq(std::string(advt((_i229 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RTN26PAN  "))))) c_species(_i229) = c_rtn26pan;
  for (int _i230 = c_species.lb(1); _i230 <= c_species.ub(1); ++_i230)
    if (((fstreq(std::string(advt((_i230 - (c_species.lb(1)) + (advt.lb(1))))), std::string("AROH14    "))))) c_species(_i230) = c_aroh14;
  for (int _i231 = c_species.lb(1); _i231 <= c_species.ub(1); ++_i231)
    if (((fstreq(std::string(advt((_i231 - (c_species.lb(1)) + (advt.lb(1))))), std::string("AROH17    "))))) c_species(_i231) = c_aroh17;
  for (int _i232 = c_species.lb(1); _i232 <= c_species.ub(1); ++_i232)
    if (((fstreq(std::string(advt((_i232 - (c_species.lb(1)) + (advt.lb(1))))), std::string("ARNOH14   "))))) c_species(_i232) = c_arnoh14;
  for (int _i233 = c_species.lb(1); _i233 <= c_species.ub(1); ++_i233)
    if (((fstreq(std::string(advt((_i233 - (c_species.lb(1)) + (advt.lb(1))))), std::string("ARNOH17   "))))) c_species(_i233) = c_arnoh17;
  for (int _i234 = c_species.lb(1); _i234 <= c_species.ub(1); ++_i234)
    if (((fstreq(std::string(advt((_i234 - (c_species.lb(1)) + (advt.lb(1))))), std::string("ANHY      "))))) c_species(_i234) = c_anhy;
  for (int _i235 = c_species.lb(1); _i235 <= c_species.ub(1); ++_i235)
    if (((fstreq(std::string(advt((_i235 - (c_species.lb(1)) + (advt.lb(1))))), std::string("DHPCARB9  "))))) c_species(_i235) = c_dhpcarb9;
  for (int _i236 = c_species.lb(1); _i236 <= c_species.ub(1); ++_i236)
    if (((fstreq(std::string(advt((_i236 - (c_species.lb(1)) + (advt.lb(1))))), std::string("HPUCARB12 "))))) c_species(_i236) = c_hpucarb12;
  for (int _i237 = c_species.lb(1); _i237 <= c_species.ub(1); ++_i237)
    if (((fstreq(std::string(advt((_i237 - (c_species.lb(1)) + (advt.lb(1))))), std::string("HUCARB9   "))))) c_species(_i237) = c_hucarb9;
  for (int _i238 = c_species.lb(1); _i238 <= c_species.ub(1); ++_i238)
    if (((fstreq(std::string(advt((_i238 - (c_species.lb(1)) + (advt.lb(1))))), std::string("IEPOX     "))))) c_species(_i238) = c_iepox;
  for (int _i239 = c_species.lb(1); _i239 <= c_species.ub(1); ++_i239)
    if (((fstreq(std::string(advt((_i239 - (c_species.lb(1)) + (advt.lb(1))))), std::string("HMML      "))))) c_species(_i239) = c_hmml;
  for (int _i240 = c_species.lb(1); _i240 <= c_species.ub(1); ++_i240)
    if (((fstreq(std::string(advt((_i240 - (c_species.lb(1)) + (advt.lb(1))))), std::string("DHPR12OOH "))))) c_species(_i240) = c_dhpr12ooh;
  for (int _i241 = c_species.lb(1); _i241 <= c_species.ub(1); ++_i241)
    if (((fstreq(std::string(advt((_i241 - (c_species.lb(1)) + (advt.lb(1))))), std::string("DHCARB9   "))))) c_species(_i241) = c_dhcarb9;
  for (int _i242 = c_species.lb(1); _i242 <= c_species.ub(1); ++_i242)
    if (((fstreq(std::string(advt((_i242 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RU12NO3   "))))) c_species(_i242) = c_ru12no3;
  for (int _i243 = c_species.lb(1); _i243 <= c_species.ub(1); ++_i243)
    if (((fstreq(std::string(advt((_i243 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RU10NO3   "))))) c_species(_i243) = c_ru10no3;
  for (int _i244 = c_species.lb(1); _i244 <= c_species.ub(1); ++_i244)
    if (((fstreq(std::string(advt((_i244 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RAROH14   "))))) c_species(_i244) = c_cri;
  for (int _i245 = c_species.lb(1); _i245 <= c_species.ub(1); ++_i245)
    if (((fstreq(std::string(advt((_i245 - (c_species.lb(1)) + (advt.lb(1))))), std::string("RAROH17   "))))) c_species(_i245) = c_cri;
  for (int _i246 = c_species.lb(1); _i246 <= c_species.ub(1); ++_i246)
    if (((fstreq(std::string(advt((_i246 - (c_species.lb(1)) + (advt.lb(1))))), std::string("PASSIVE O3"))))) c_species(_i246) = 1.0;
  for (int _i247 = c_species.lb(1); _i247 <= c_species.ub(1); ++_i247)
    if (((fstreq(std::string(advt((_i247 - (c_species.lb(1)) + (advt.lb(1))))), std::string("AGE OF AIR"))))) c_species(_i247) = 1.0;
  for (int _i248 = c_na_species.lb(1); _i248 <= c_na_species.ub(1); ++_i248)
    c_na_species(_i248) = 0.0;
  for (int _i249 = c_na_species.lb(1); _i249 <= c_na_species.ub(1); ++_i249)
    if (((fstreq(std::string(nadvt((_i249 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("OH        "))))) c_na_species(_i249) = c_oh;
  for (int _i250 = c_na_species.lb(1); _i250 <= c_na_species.ub(1); ++_i250)
    if (((fstreq(std::string(nadvt((_i250 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("HO2       "))))) c_na_species(_i250) = c_ho2;
  for (int _i251 = c_na_species.lb(1); _i251 <= c_na_species.ub(1); ++_i251)
    if (((fstreq(std::string(nadvt((_i251 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("O(3P)     "))))) c_na_species(_i251) = c_o3p;
  for (int _i252 = c_na_species.lb(1); _i252 <= c_na_species.ub(1); ++_i252)
    if (((fstreq(std::string(nadvt((_i252 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("O3P       "))))) c_na_species(_i252) = c_o3p;
  for (int _i253 = c_na_species.lb(1); _i253 <= c_na_species.ub(1); ++_i253)
    if (((fstreq(std::string(nadvt((_i253 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("O(1D)     "))))) c_na_species(_i253) = c_o1d;
  for (int _i254 = c_na_species.lb(1); _i254 <= c_na_species.ub(1); ++_i254)
    if (((fstreq(std::string(nadvt((_i254 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("O1D       "))))) c_na_species(_i254) = c_o1d;
  for (int _i255 = c_na_species.lb(1); _i255 <= c_na_species.ub(1); ++_i255)
    if (((fstreq(std::string(nadvt((_i255 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("MeOO      "))))) c_na_species(_i255) = c_meoo;
  for (int _i256 = c_na_species.lb(1); _i256 <= c_na_species.ub(1); ++_i256)
    if (((fstreq(std::string(nadvt((_i256 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("EtOO      "))))) c_na_species(_i256) = c_etoo;
  for (int _i257 = c_na_species.lb(1); _i257 <= c_na_species.ub(1); ++_i257)
    if (((fstreq(std::string(nadvt((_i257 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("MeCO3     "))))) c_na_species(_i257) = c_meco3;
  for (int _i258 = c_na_species.lb(1); _i258 <= c_na_species.ub(1); ++_i258)
    if (((fstreq(std::string(nadvt((_i258 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("n-PrOO    "))))) c_na_species(_i258) = c_proo;
  for (int _i259 = c_na_species.lb(1); _i259 <= c_na_species.ub(1); ++_i259)
    if (((fstreq(std::string(nadvt((_i259 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("i-PrOO    "))))) c_na_species(_i259) = c_proo;
  for (int _i260 = c_na_species.lb(1); _i260 <= c_na_species.ub(1); ++_i260)
    if (((fstreq(std::string(nadvt((_i260 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("EtCO3     "))))) c_na_species(_i260) = c_etco3;
  for (int _i261 = c_na_species.lb(1); _i261 <= c_na_species.ub(1); ++_i261)
    if (((fstreq(std::string(nadvt((_i261 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("MeCOCH2OO "))))) c_na_species(_i261) = c_mecoch2oo;
  for (int _i262 = c_na_species.lb(1); _i262 <= c_na_species.ub(1); ++_i262)
    if (((fstreq(std::string(nadvt((_i262 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("O(3P)S    "))))) c_na_species(_i262) = c_o3p;
  for (int _i263 = c_na_species.lb(1); _i263 <= c_na_species.ub(1); ++_i263)
    if (((fstreq(std::string(nadvt((_i263 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("O(1D)S    "))))) c_na_species(_i263) = c_o1d;
  for (int _i264 = c_na_species.lb(1); _i264 <= c_na_species.ub(1); ++_i264)
    if (((fstreq(std::string(nadvt((_i264 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("OHS       "))))) c_na_species(_i264) = c_oh;
  for (int _i265 = c_na_species.lb(1); _i265 <= c_na_species.ub(1); ++_i265)
    if (((fstreq(std::string(nadvt((_i265 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("HO2S      "))))) c_na_species(_i265) = c_ho2;
  for (int _i266 = c_na_species.lb(1); _i266 <= c_na_species.ub(1); ++_i266)
    if (((fstreq(std::string(nadvt((_i266 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("s-BuOO    "))))) c_na_species(_i266) = c_buoo;
  for (int _i267 = c_na_species.lb(1); _i267 <= c_na_species.ub(1); ++_i267)
    if (((fstreq(std::string(nadvt((_i267 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("MEKO2     "))))) c_na_species(_i267) = c_meko2;
  for (int _i268 = c_na_species.lb(1); _i268 <= c_na_species.ub(1); ++_i268)
    if (((fstreq(std::string(nadvt((_i268 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("HOC2H4O2  "))))) c_na_species(_i268) = c_hoc2h4o2;
  for (int _i269 = c_na_species.lb(1); _i269 <= c_na_species.ub(1); ++_i269)
    if (((fstreq(std::string(nadvt((_i269 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("HOC3H6O2  "))))) c_na_species(_i269) = c_hoc3h6o2;
  for (int _i270 = c_na_species.lb(1); _i270 <= c_na_species.ub(1); ++_i270)
    if (((fstreq(std::string(nadvt((_i270 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("OXYL1     "))))) c_na_species(_i270) = c_oxyl1;
  for (int _i271 = c_na_species.lb(1); _i271 <= c_na_species.ub(1); ++_i271)
    if (((fstreq(std::string(nadvt((_i271 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("MEMALD1   "))))) c_na_species(_i271) = c_memald1;
  for (int _i272 = c_na_species.lb(1); _i272 <= c_na_species.ub(1); ++_i272)
    if (((fstreq(std::string(nadvt((_i272 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("HOIPO2    "))))) c_na_species(_i272) = c_hoipo2;
  for (int _i273 = c_na_species.lb(1); _i273 <= c_na_species.ub(1); ++_i273)
    if (((fstreq(std::string(nadvt((_i273 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("HOMVKO2   "))))) c_na_species(_i273) = c_homvko2;
  for (int _i274 = c_na_species.lb(1); _i274 <= c_na_species.ub(1); ++_i274)
    if (((fstreq(std::string(nadvt((_i274 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("TOLP1     "))))) c_na_species(_i274) = c_tolp1;
  for (int _i275 = c_na_species.lb(1); _i275 <= c_na_species.ub(1); ++_i275)
    if (((fstreq(std::string(nadvt((_i275 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("ISO2      "))))) c_na_species(_i275) = c_iso2;
  for (int _i276 = c_na_species.lb(1); _i276 <= c_na_species.ub(1); ++_i276)
    if (((fstreq(std::string(nadvt((_i276 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("MACRO2    "))))) c_na_species(_i276) = c_macro2;
  for (int _i277 = c_na_species.lb(1); _i277 <= c_na_species.ub(1); ++_i277)
    if (((fstreq(std::string(nadvt((_i277 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("HOCH2CO3  "))))) c_na_species(_i277) = c_hoch2co3;
  for (int _i278 = c_na_species.lb(1); _i278 <= c_na_species.ub(1); ++_i278)
    if (((fstreq(std::string(nadvt((_i278 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("HOCH2CH2O2"))))) c_na_species(_i278) = c_hoch2ch2o2;
  for (int _i279 = c_na_species.lb(1); _i279 <= c_na_species.ub(1); ++_i279)
    if (((fstreq(std::string(nadvt((_i279 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("RN10O2    "))))) c_na_species(_i279) = c_cri;
  for (int _i280 = c_na_species.lb(1); _i280 <= c_na_species.ub(1); ++_i280)
    if (((fstreq(std::string(nadvt((_i280 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("RN13O2    "))))) c_na_species(_i280) = c_cri;
  for (int _i281 = c_na_species.lb(1); _i281 <= c_na_species.ub(1); ++_i281)
    if (((fstreq(std::string(nadvt((_i281 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("RN16O2    "))))) c_na_species(_i281) = c_cri;
  for (int _i282 = c_na_species.lb(1); _i282 <= c_na_species.ub(1); ++_i282)
    if (((fstreq(std::string(nadvt((_i282 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("RN19O2    "))))) c_na_species(_i282) = c_cri;
  for (int _i283 = c_na_species.lb(1); _i283 <= c_na_species.ub(1); ++_i283)
    if (((fstreq(std::string(nadvt((_i283 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("RN13AO2   "))))) c_na_species(_i283) = c_cri;
  for (int _i284 = c_na_species.lb(1); _i284 <= c_na_species.ub(1); ++_i284)
    if (((fstreq(std::string(nadvt((_i284 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("RN16AO2   "))))) c_na_species(_i284) = c_cri;
  for (int _i285 = c_na_species.lb(1); _i285 <= c_na_species.ub(1); ++_i285)
    if (((fstreq(std::string(nadvt((_i285 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("RA13O2    "))))) c_na_species(_i285) = c_cri;
  for (int _i286 = c_na_species.lb(1); _i286 <= c_na_species.ub(1); ++_i286)
    if (((fstreq(std::string(nadvt((_i286 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("RA16O2    "))))) c_na_species(_i286) = c_cri;
  for (int _i287 = c_na_species.lb(1); _i287 <= c_na_species.ub(1); ++_i287)
    if (((fstreq(std::string(nadvt((_i287 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("RA19AO2   "))))) c_na_species(_i287) = c_cri;
  for (int _i288 = c_na_species.lb(1); _i288 <= c_na_species.ub(1); ++_i288)
    if (((fstreq(std::string(nadvt((_i288 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("RA19CO2   "))))) c_na_species(_i288) = c_cri;
  for (int _i289 = c_na_species.lb(1); _i289 <= c_na_species.ub(1); ++_i289)
    if (((fstreq(std::string(nadvt((_i289 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("RN9O2     "))))) c_na_species(_i289) = c_cri;
  for (int _i290 = c_na_species.lb(1); _i290 <= c_na_species.ub(1); ++_i290)
    if (((fstreq(std::string(nadvt((_i290 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("RN12O2    "))))) c_na_species(_i290) = c_cri;
  for (int _i291 = c_na_species.lb(1); _i291 <= c_na_species.ub(1); ++_i291)
    if (((fstreq(std::string(nadvt((_i291 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("RN15O2    "))))) c_na_species(_i291) = c_cri;
  for (int _i292 = c_na_species.lb(1); _i292 <= c_na_species.ub(1); ++_i292)
    if (((fstreq(std::string(nadvt((_i292 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("RN18O2    "))))) c_na_species(_i292) = c_cri;
  for (int _i293 = c_na_species.lb(1); _i293 <= c_na_species.ub(1); ++_i293)
    if (((fstreq(std::string(nadvt((_i293 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("RN15AO2   "))))) c_na_species(_i293) = c_cri;
  for (int _i294 = c_na_species.lb(1); _i294 <= c_na_species.ub(1); ++_i294)
    if (((fstreq(std::string(nadvt((_i294 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("RN18AO2   "))))) c_na_species(_i294) = c_cri;
  for (int _i295 = c_na_species.lb(1); _i295 <= c_na_species.ub(1); ++_i295)
    if (((fstreq(std::string(nadvt((_i295 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("RN8O2     "))))) c_na_species(_i295) = c_cri;
  for (int _i296 = c_na_species.lb(1); _i296 <= c_na_species.ub(1); ++_i296)
    if (((fstreq(std::string(nadvt((_i296 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("RN11O2    "))))) c_na_species(_i296) = c_cri;
  for (int _i297 = c_na_species.lb(1); _i297 <= c_na_species.ub(1); ++_i297)
    if (((fstreq(std::string(nadvt((_i297 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("RN14O2    "))))) c_na_species(_i297) = c_cri;
  for (int _i298 = c_na_species.lb(1); _i298 <= c_na_species.ub(1); ++_i298)
    if (((fstreq(std::string(nadvt((_i298 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("RN17O2    "))))) c_na_species(_i298) = c_cri;
  for (int _i299 = c_na_species.lb(1); _i299 <= c_na_species.ub(1); ++_i299)
    if (((fstreq(std::string(nadvt((_i299 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("RU14O2    "))))) c_na_species(_i299) = c_cri;
  for (int _i300 = c_na_species.lb(1); _i300 <= c_na_species.ub(1); ++_i300)
    if (((fstreq(std::string(nadvt((_i300 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("RU12O2    "))))) c_na_species(_i300) = c_cri;
  for (int _i301 = c_na_species.lb(1); _i301 <= c_na_species.ub(1); ++_i301)
    if (((fstreq(std::string(nadvt((_i301 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("RU10O2    "))))) c_na_species(_i301) = c_cri;
  for (int _i302 = c_na_species.lb(1); _i302 <= c_na_species.ub(1); ++_i302)
    if (((fstreq(std::string(nadvt((_i302 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("NRN6O2    "))))) c_na_species(_i302) = c_cri;
  for (int _i303 = c_na_species.lb(1); _i303 <= c_na_species.ub(1); ++_i303)
    if (((fstreq(std::string(nadvt((_i303 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("NRN9O2    "))))) c_na_species(_i303) = c_cri;
  for (int _i304 = c_na_species.lb(1); _i304 <= c_na_species.ub(1); ++_i304)
    if (((fstreq(std::string(nadvt((_i304 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("NRN12O2   "))))) c_na_species(_i304) = c_cri;
  for (int _i305 = c_na_species.lb(1); _i305 <= c_na_species.ub(1); ++_i305)
    if (((fstreq(std::string(nadvt((_i305 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("NRU14O2   "))))) c_na_species(_i305) = c_cri;
  for (int _i306 = c_na_species.lb(1); _i306 <= c_na_species.ub(1); ++_i306)
    if (((fstreq(std::string(nadvt((_i306 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("NRU12O2   "))))) c_na_species(_i306) = c_cri;
  for (int _i307 = c_na_species.lb(1); _i307 <= c_na_species.ub(1); ++_i307)
    if (((fstreq(std::string(nadvt((_i307 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("RTN28O2   "))))) c_na_species(_i307) = c_cri;
  for (int _i308 = c_na_species.lb(1); _i308 <= c_na_species.ub(1); ++_i308)
    if (((fstreq(std::string(nadvt((_i308 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("NRTN28O2  "))))) c_na_species(_i308) = c_cri;
  for (int _i309 = c_na_species.lb(1); _i309 <= c_na_species.ub(1); ++_i309)
    if (((fstreq(std::string(nadvt((_i309 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("RTN26O2   "))))) c_na_species(_i309) = c_cri;
  for (int _i310 = c_na_species.lb(1); _i310 <= c_na_species.ub(1); ++_i310)
    if (((fstreq(std::string(nadvt((_i310 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("RTN25O2   "))))) c_na_species(_i310) = c_cri;
  for (int _i311 = c_na_species.lb(1); _i311 <= c_na_species.ub(1); ++_i311)
    if (((fstreq(std::string(nadvt((_i311 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("RTN24O2   "))))) c_na_species(_i311) = c_cri;
  for (int _i312 = c_na_species.lb(1); _i312 <= c_na_species.ub(1); ++_i312)
    if (((fstreq(std::string(nadvt((_i312 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("RTN23O2   "))))) c_na_species(_i312) = c_cri;
  for (int _i313 = c_na_species.lb(1); _i313 <= c_na_species.ub(1); ++_i313)
    if (((fstreq(std::string(nadvt((_i313 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("RTN14O2   "))))) c_na_species(_i313) = c_cri;
  for (int _i314 = c_na_species.lb(1); _i314 <= c_na_species.ub(1); ++_i314)
    if (((fstreq(std::string(nadvt((_i314 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("RTN10O2   "))))) c_na_species(_i314) = c_cri;
  for (int _i315 = c_na_species.lb(1); _i315 <= c_na_species.ub(1); ++_i315)
    if (((fstreq(std::string(nadvt((_i315 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("RTX28O2   "))))) c_na_species(_i315) = c_cri;
  for (int _i316 = c_na_species.lb(1); _i316 <= c_na_species.ub(1); ++_i316)
    if (((fstreq(std::string(nadvt((_i316 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("NRTX28O2  "))))) c_na_species(_i316) = c_cri;
  for (int _i317 = c_na_species.lb(1); _i317 <= c_na_species.ub(1); ++_i317)
    if (((fstreq(std::string(nadvt((_i317 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("RTX24O2   "))))) c_na_species(_i317) = c_cri;
  for (int _i318 = c_na_species.lb(1); _i318 <= c_na_species.ub(1); ++_i318)
    if (((fstreq(std::string(nadvt((_i318 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("RTX22O2   "))))) c_na_species(_i318) = c_cri;
  for (int _i319 = c_na_species.lb(1); _i319 <= c_na_species.ub(1); ++_i319)
    if (((fstreq(std::string(nadvt((_i319 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("RO2       "))))) c_na_species(_i319) = c_cri;
  for (int _i320 = c_na_species.lb(1); _i320 <= c_na_species.ub(1); ++_i320)
    if (((fstreq(std::string(nadvt((_i320 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("DHPR12O2  "))))) c_na_species(_i320) = c_dhpr12o2;
  for (int _i321 = c_na_species.lb(1); _i321 <= c_na_species.ub(1); ++_i321)
    if (((fstreq(std::string(nadvt((_i321 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("RU10AO2   "))))) c_na_species(_i321) = c_ru10ao2;
  for (int _i322 = c_na_species.lb(1); _i322 <= c_na_species.ub(1); ++_i322)
    if (((fstreq(std::string(nadvt((_i322 - (c_na_species.lb(1)) + (nadvt.lb(1))))), std::string("MACO3     "))))) c_na_species(_i322) = c_maco3;
  n_h2o = 0;
  n_cl = 0;
  n_sx = 0;
  n_n2o5 = 0;
  n_ox = 0;
  n_o3 = 0;
  n_o3s = 0;
  n_nox = 0;
  n_no = 0;
  n_no2 = 0;
  n_no3 = 0;
  n_ho2no2 = 0;
  n_hono2 = 0;
  n_pan = 0;
  n_ison = 0;
  n_orgnit = 0;
  n_rnc2h4 = 0;
  n_rnc3h6 = 0;
  n_h2o2 = 0;
  n_ch4 = 0;
  n_h2 = 0;
  n_dms = 0;
  n_so2 = 0;
  n_so3 = 0;
  n_h2so4 = 0;
  n_sec_org = 0;
  n_sec_org_i = 0;
  n_passive = 0;
  n_hcho = 0;
  n_c2h6 = 0;
  n_mecho = 0;
  n_c3h8 = 0;
  n_me2co = 0;
  n_c5h8 = 0;
  n_mgly = 0;
  n_c4h10 = 0;
  n_mek = 0;
  n_c2h4 = 0;
  n_c3h6 = 0;
  n_oxylene = 0;
  n_ch3oh = 0;
  n_gly = 0;
  n_mvk = 0;
  n_toluene = 0;
  n_co = 0;
  n_n2o = 0;
  n_cf2cl2 = 0;
  n_cfcl3 = 0;
  n_mebr = 0;
  n_nh3 = 0;
  { const int _e323 = jpctr;
  for (m = 1; m <= _e323; ++m) {
    { const auto _c324 = advt(m);
    if (fstreq(std::string(_c324), std::string("Ox        "))) {
      n_ox = m;
      n_ox1 = m;
    }
    else if (fstreq(std::string(_c324), std::string("O3        "))) {
      n_o3 = m;
    }
    else if (fstreq(std::string(_c324), std::string("O3S       "))) {
      n_o3s = m;
    }
    else if (fstreq(std::string(_c324), std::string("Sx        "))) {
      n_sx = m;
      n_sx1 = m;
    }
    else if (fstreq(std::string(_c324), std::string("NOx       "))) {
      n_nox = m;
    }
    else if (fstreq(std::string(_c324), std::string("NO        "))) {
      n_no = m;
    }
    else if (fstreq(std::string(_c324), std::string("NO2       "))) {
      n_no2 = m;
    }
    else if (fstreq(std::string(_c324), std::string("NO3       "))) {
      n_no3 = m;
    }
    else if (fstreq(std::string(_c324), std::string("N2O5      "))) {
      n_n2o5 = m;
    }
    else if (fstreq(std::string(_c324), std::string("HO2NO2    "))) {
      n_ho2no2 = m;
    }
    else if (fstreq(std::string(_c324), std::string("HONO2     "))) {
      n_hono2 = m;
    }
    else if (fstreq(std::string(_c324), std::string("PAN       "))) {
      n_pan = m;
    }
    else if (fstreq(std::string(_c324), std::string("ISON      "))) {
      n_ison = m;
    }
    else if (fstreq(std::string(_c324), std::string("ORGNIT    "))) {
      n_orgnit = m;
    }
    else if (fstreq(std::string(_c324), std::string("RNC2H4    "))) {
      n_rnc2h4 = m;
    }
    else if (fstreq(std::string(_c324), std::string("RNC3H6    "))) {
      n_rnc3h6 = m;
    }
    else if (fstreq(std::string(_c324), std::string("H2O2      "))) {
      n_h2o2 = m;
    }
    else if (fstreq(std::string(_c324), std::string("CH4       "))) {
      n_ch4 = m;
    }
    else if (fstreq(std::string(_c324), std::string("H2O       "))) {
      n_h2o = m;
    }
    else if (fstreq(std::string(_c324), std::string("Cl        "))) {
      n_cl = m;
    }
    else if (fstreq(std::string(_c324), std::string("H2        "))) {
      n_h2 = m;
    }
    else if (fstreq(std::string(_c324), std::string("DMS       "))) {
      n_dms = m;
    }
    else if (fstreq(std::string(_c324), std::string("SO2       "))) {
      n_so2 = m;
    }
    else if (fstreq(std::string(_c324), std::string("SO3       "))) {
      n_so3 = m;
    }
    else if (fstreq(std::string(_c324), std::string("H2SO4     "))) {
      n_h2so4 = m;
    }
    else if (fstreq(std::string(_c324), std::string("Sec_Org   "))) {
      n_sec_org = m;
    }
    else if (fstreq(std::string(_c324), std::string("SEC_ORG_I "))) {
      n_sec_org_i = m;
    }
    else if (fstreq(std::string(_c324), std::string("BrO       "))) {
      n_bro = m;
    }
    else if (fstreq(std::string(_c324), std::string("HCl       "))) {
      n_hcl = m;
    }
    else if (fstreq(std::string(_c324), std::string("CFCl3     "))) {
      n_cfcl3 = m;
    }
    else if (fstreq(std::string(_c324), std::string("CF2Cl2    "))) {
      n_cf2cl2 = m;
    }
    else if (fstreq(std::string(_c324), std::string("O(1D)     "))) {
      n_o1d = m;
    }
    else if (fstreq(std::string(_c324), std::string("HCHO      "))) {
      n_hcho = m;
    }
    else if (fstreq(std::string(_c324), std::string("C2H6      "))) {
      n_c2h6 = m;
    }
    else if (fstreq(std::string(_c324), std::string("MeCHO     "))) {
      n_mecho = m;
    }
    else if (fstreq(std::string(_c324), std::string("C3H8      "))) {
      n_c3h8 = m;
    }
    else if (fstreq(std::string(_c324), std::string("Me2CO     "))) {
      n_me2co = m;
    }
    else if (fstreq(std::string(_c324), std::string("C5H8      "))) {
      n_c5h8 = m;
    }
    else if (fstreq(std::string(_c324), std::string("MGLY      "))) {
      n_mgly = m;
    }
    else if (fstreq(std::string(_c324), std::string("C4H10     "))) {
      n_c4h10 = m;
    }
    else if (fstreq(std::string(_c324), std::string("MEK       "))) {
      n_mek = m;
    }
    else if (fstreq(std::string(_c324), std::string("C2H4      "))) {
      n_c2h4 = m;
    }
    else if (fstreq(std::string(_c324), std::string("C3H6      "))) {
      n_c3h6 = m;
    }
    else if (fstreq(std::string(_c324), std::string("oXYLENE   "))) {
      n_oxylene = m;
    }
    else if (fstreq(std::string(_c324), std::string("CH3OH     "))) {
      n_ch3oh = m;
    }
    else if (fstreq(std::string(_c324), std::string("GLY       "))) {
      n_gly = m;
    }
    else if (fstreq(std::string(_c324), std::string("MVK       "))) {
      n_mvk = m;
    }
    else if (fstreq(std::string(_c324), std::string("TOLUENE   "))) {
      n_toluene = m;
    }
    else if (fstreq(std::string(_c324), std::string("CO        "))) {
      n_co = m;
    }
    else if (fstreq(std::string(_c324), std::string("MeBr      "))) {
      n_mebr = m;
    }
    else if (fstreq(std::string(_c324), std::string("N2O       "))) {
      n_n2o = m;
    }
    else if (fstreq(std::string(_c324), std::string("NH3       "))) {
      n_nh3 = m;
    }
    }
  } }
  { const int _e325 = jpctr;
  for (i = 1; i <= _e325; ++i) {
    if ((((fstreq(std::string(advt(i)), std::string("Ox        ")))) || ((fstreq(std::string(advt(i)), std::string("O3        ")))))) n_o3 = i;
  } }
  if (((n_o3 == 0) && (!((ukca_config.l_ukca_offline || ukca_config.l_ukca_offline_be))))) {
    throw std::runtime_error("ukca_calc_cspecies: lines 733-735 not ported (not run in the BOMEX reference)");
  }
  nn_o3 = 0;
  nn_o3s = 0;
  nn_oh = 0;
  nn_ho2 = 0;
  nn_h2o2 = 0;
  nn_no = 0;
  nn_no2 = 0;
  nn_o1d = 0;
  nn_o3p = 0;
  nn_meoo = 0;
  nn_meco3 = 0;
  nn_etoo = 0;
  nn_etco3 = 0;
  nn_nproo = 0;
  nn_nprooh = 0;
  nn_iproo = 0;
  nn_iprooh = 0;
  nn_mecoch2oo = 0;
  nn_so2 = 0;
  nn_so3 = 0;
  nn_h2so4 = 0;
  nn_ohs = 0;
  nn_ho2s = 0;
  nn_o1ds = 0;
  nn_o3ps = 0;
  nn_n = 0;
  nn_meo = 0;
  nn_cl = 0;
  nn_clo = 0;
  nn_cl2o2 = 0;
  nn_hcl = 0;
  nn_br = 0;
  nn_bro = 0;
  nn_buoo = 0;
  nn_meko2 = 0;
  nn_hoc2h4o2 = 0;
  nn_hoc3h6o2 = 0;
  nn_oxyl1 = 0;
  nn_memald1 = 0;
  nn_hoipo2 = 0;
  nn_homvko2 = 0;
  nn_tolp1 = 0;
  nn_nh3 = 0;
  { const int _e326 = jpspec;
  for (m = 1; m <= _e326; ++m) {
    { const auto _c327 = speci(m);
    if (fstreq(std::string(_c327), std::string("O3        "))) {
      nn_o3 = m;
    }
    else if (fstreq(std::string(_c327), std::string("O3S       "))) {
      nn_o3s = m;
    }
    else if (fstreq(std::string(_c327), std::string("OH        "))) {
      nn_oh = m;
    }
    else if (fstreq(std::string(_c327), std::string("HO2       "))) {
      nn_ho2 = m;
    }
    else if (fstreq(std::string(_c327), std::string("H2O2      "))) {
      nn_h2o2 = m;
    }
    else if (fstreq(std::string(_c327), std::string("NO        "))) {
      nn_no = m;
    }
    else if (fstreq(std::string(_c327), std::string("NO2       "))) {
      nn_no2 = m;
    }
    else if (fstreq(std::string(_c327), std::string("O(1D)     "))) {
      nn_o1d = m;
    }
    else if (fstreq(std::string(_c327), std::string("O(3P)     "))) {
      nn_o3p = m;
    }
    else if (fstreq(std::string(_c327), std::string("MeOO      "))) {
      nn_meoo = m;
    }
    else if (fstreq(std::string(_c327), std::string("MeCO3     "))) {
      nn_meco3 = m;
    }
    else if (fstreq(std::string(_c327), std::string("EtOO      "))) {
      nn_etoo = m;
    }
    else if (fstreq(std::string(_c327), std::string("EtCO3     "))) {
      nn_etco3 = m;
    }
    else if (fstreq(std::string(_c327), std::string("n-PrOO    "))) {
      nn_nproo = m;
    }
    else if (fstreq(std::string(_c327), std::string("n-PrOOH   "))) {
      nn_nprooh = m;
    }
    else if (fstreq(std::string(_c327), std::string("i-PrOO    "))) {
      nn_iproo = m;
    }
    else if (fstreq(std::string(_c327), std::string("i-PrOOH   "))) {
      nn_iprooh = m;
    }
    else if (fstreq(std::string(_c327), std::string("MeCOCH2OO "))) {
      nn_mecoch2oo = m;
    }
    else if (fstreq(std::string(_c327), std::string("NO3       "))) {
      nn_no3 = m;
    }
    else if (fstreq(std::string(_c327), std::string("N2O5      "))) {
      nn_n2o5 = m;
    }
    else if (fstreq(std::string(_c327), std::string("HO2NO2    "))) {
      nn_ho2no2 = m;
    }
    else if (fstreq(std::string(_c327), std::string("HONO2     "))) {
      nn_hono2 = m;
    }
    else if (fstreq(std::string(_c327), std::string("CH4       "))) {
      nn_ch4 = m;
    }
    else if (fstreq(std::string(_c327), std::string("SO2       "))) {
      nn_so2 = m;
    }
    else if (fstreq(std::string(_c327), std::string("SO3       "))) {
      nn_so3 = m;
    }
    else if (fstreq(std::string(_c327), std::string("H2SO4     "))) {
      nn_h2so4 = m;
    }
    else if (fstreq(std::string(_c327), std::string("O(1D)S    "))) {
      nn_o1ds = m;
    }
    else if (fstreq(std::string(_c327), std::string("O(3P)S    "))) {
      nn_o3ps = m;
    }
    else if (fstreq(std::string(_c327), std::string("OHS       "))) {
      nn_ohs = m;
    }
    else if (fstreq(std::string(_c327), std::string("HO2S      "))) {
      nn_ho2s = m;
    }
    else if (fstreq(std::string(_c327), std::string("N         "))) {
      nn_n = m;
    }
    else if (fstreq(std::string(_c327), std::string("MeO       "))) {
      nn_meo = m;
    }
    else if (fstreq(std::string(_c327), std::string("Cl        "))) {
      nn_cl = m;
    }
    else if (fstreq(std::string(_c327), std::string("ClO       "))) {
      nn_clo = m;
    }
    else if (fstreq(std::string(_c327), std::string("Cl2O2     "))) {
      nn_cl2o2 = m;
    }
    else if (fstreq(std::string(_c327), std::string("HCl       "))) {
      nn_hcl = m;
    }
    else if (fstreq(std::string(_c327), std::string("Br        "))) {
      nn_br = m;
    }
    else if (fstreq(std::string(_c327), std::string("BrO       "))) {
      nn_bro = m;
    }
    else if (fstreq(std::string(_c327), std::string("s-BuOO    "))) {
      nn_buoo = m;
    }
    else if (fstreq(std::string(_c327), std::string("MEKO2     "))) {
      nn_meko2 = m;
    }
    else if (fstreq(std::string(_c327), std::string("HOC2H4O2  "))) {
      nn_hoc2h4o2 = m;
    }
    else if (fstreq(std::string(_c327), std::string("HOC3H6O2  "))) {
      nn_hoc3h6o2 = m;
    }
    else if (fstreq(std::string(_c327), std::string("OXYL1     "))) {
      nn_oxyl1 = m;
    }
    else if (fstreq(std::string(_c327), std::string("MEMALD1   "))) {
      nn_memald1 = m;
    }
    else if (fstreq(std::string(_c327), std::string("HOIPO2    "))) {
      nn_hoipo2 = m;
    }
    else if (fstreq(std::string(_c327), std::string("HOMVKO2   "))) {
      nn_homvko2 = m;
    }
    else if (fstreq(std::string(_c327), std::string("TOLP1     "))) {
      nn_tolp1 = m;
    }
    else if (fstreq(std::string(_c327), std::string("CFCl3     "))) {
      nn_cfcl3 = m;
    }
    else if (fstreq(std::string(_c327), std::string("CF2Cl2    "))) {
      nn_cf2cl2 = m;
    }
    else if (fstreq(std::string(_c327), std::string("NH3       "))) {
      nn_nh3 = m;
    }
    }
  } }
  if ((printstatus > prstatus_oper)) {
    throw std::runtime_error("ukca_calc_cspecies: lines 891-913 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics::uk
