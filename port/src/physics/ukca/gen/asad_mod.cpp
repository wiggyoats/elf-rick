// asad_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/asad_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"

namespace lfric::physics::uk {

// asad_mod_pre_setup_init (asad_mod.f90 lines 382-417)
void asad_mod_pre_setup_init() {
  using asad_mod::jpctr;
  using asad_mod::jpspec;
  using asad_mod::jpro2;
  using asad_mod::jpcspf;
  using asad_mod::nodd;
  using asad_mod::nltrf;
  using asad_mod::nltr3;
  using asad_mod::nlnaro2;
  using asad_mod::nlfro2;
  using asad_mod::advt;
  using asad_mod::nadvt;
  using asad_mod::family;
  using asad_mod::speci;
  using asad_mod::spro2;
  using asad_mod::specf;
  using asad_mod::ctype;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_MOD_PRE_SETUP_INIT";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ((!nodd.allocated())) nodd = A1<int>(1, jpspec);
  if ((!nltrf.allocated())) nltrf = A1<int>(1, jpcspf);
  if ((!nltr3.allocated())) nltr3 = A1<int>(1, jpcspf);
  if ((!nlnaro2.allocated())) nlnaro2 = A1<int>(1, jpro2);
  if ((!nlfro2.allocated())) nlfro2 = A1<int>(1, jpro2);
  if ((!advt.allocated())) advt = A1<std::string>(1, jpctr);
  if ((!nadvt.allocated())) nadvt = A1<std::string>(1, (jpspec - jpctr));
  if ((!spro2.allocated())) spro2 = A1<std::string>(1, jpro2);
  if ((!specf.allocated())) specf = A1<std::string>(1, jpcspf);
  if ((!family.allocated())) family = A1<std::string>(1, jpspec);
  if ((!speci.allocated())) speci = A1<std::string>(1, jpspec);
  if ((!ctype.allocated())) ctype = A1<std::string>(1, jpspec);
  return;
}

// asad_mod_init (asad_mod.f90 lines 421-644)
void asad_mod_init(int n_points) {
  using ukca_config_specification_mod::ukca_config;
  using ukca_config_specification_mod::int_method_nr;
  using asad_mod::jpctr;
  using asad_mod::jpspec;
  using asad_mod::jpcspf;
  using asad_mod::jpbk;
  using asad_mod::jptk;
  using asad_mod::jppj;
  using asad_mod::jphk;
  using asad_mod::jpnr;
  using asad_mod::jpdd;
  using asad_mod::jpdw;
  using asad_mod::wp;
  using asad_mod::co2;
  using asad_mod::dpd;
  using asad_mod::dpw;
  using asad_mod::emr;
  using asad_mod::fj;
  using asad_mod::qa;
  using asad_mod::ratio;
  using asad_mod::p;
  using asad_mod::t;
  using asad_mod::t300;
  using asad_mod::tnd;
  using asad_mod::pmintnd;
  using asad_mod::f;
  using asad_mod::fdot;
  using asad_mod::pd;
  using asad_mod::prod;
  using asad_mod::slos;
  using asad_mod::y;
  using asad_mod::ydot;
  using asad_mod::ftilde;
  using asad_mod::ej;
  using asad_mod::rk;
  using asad_mod::prk;
  using asad_mod::deriv;
  using asad_mod::za;
  using asad_mod::co3;
  using asad_mod::lati;
  using asad_mod::sphno3;
  using asad_mod::sph2o;
  using asad_mod::depvel;
  using asad_mod::k298;
  using asad_mod::dhr;
  using asad_mod::kd298;
  using asad_mod::ddhr;
  using asad_mod::ab;
  using asad_mod::at;
  using asad_mod::aj;
  using asad_mod::ah;
  using asad_mod::ztabpd;
  using asad_mod::shno3;
  using asad_mod::sh2o;
  using asad_mod::fpsc1;
  using asad_mod::fpsc2;
  using asad_mod::spfj;
  using asad_mod::madvtr;
  using asad_mod::majors;
  using asad_mod::moffam;
  using asad_mod::ipa;
  using asad_mod::ipa2;
  using asad_mod::nltrim;
  using asad_mod::nlpdv;
  using asad_mod::nfrpx;
  using asad_mod::ntabfp;
  using asad_mod::ntabpd;
  using asad_mod::npdfr;
  using asad_mod::ngrp;
  using asad_mod::njcgrp;
  using asad_mod::nprdx3;
  using asad_mod::nprdx2;
  using asad_mod::nprdx1;
  using asad_mod::njacx3;
  using asad_mod::njacx2;
  using asad_mod::njacx1;
  using asad_mod::nmpjac;
  using asad_mod::npjac1;
  using asad_mod::nbrkx;
  using asad_mod::ntrkx;
  using asad_mod::nprkx;
  using asad_mod::nhrkx;
  using asad_mod::nlall;
  using asad_mod::nlstst;
  using asad_mod::nlf;
  using asad_mod::nlmajmin;
  using asad_mod::nldepd;
  using asad_mod::nldepw;
  using asad_mod::nldepx;
  using asad_mod::njcoth;
  using asad_mod::nmzjac;
  using asad_mod::nzjac1;
  using asad_mod::njcoss;
  using asad_mod::nmsjac;
  using asad_mod::nsjac1;
  using asad_mod::nsspt;
  using asad_mod::nspi;
  using asad_mod::nsspi;
  using asad_mod::nssi;
  using asad_mod::nssrt;
  using asad_mod::nssri;
  using asad_mod::nssrx;
  using asad_mod::frpb;
  using asad_mod::frpt;
  using asad_mod::frpj;
  using asad_mod::frph;
  using asad_mod::frpx;
  using asad_mod::nonzero_map_unordered;
  using asad_mod::modified_map;
  using asad_mod::nonzero_map;
  using asad_mod::reorder;
  using asad_mod::ilcf;
  using asad_mod::ilss;
  using asad_mod::ilct;
  using asad_mod::ilftr;
  using asad_mod::ilft;
  using asad_mod::ilstmin;
  using asad_mod::linfam;
  using asad_mod::ldepd;
  using asad_mod::ldepw;
  using asad_mod::spb;
  using asad_mod::spt;
  using asad_mod::spj;
  using asad_mod::sph;
  using asad_mod::jpss;
  using asad_mod::jpssr;
  using asad_mod::jpeq;
  using asad_mod::jddept;
  using asad_mod::jddepc;
  using asad_mod::jpfrpd;
  using asad_mod::jpab;
  using asad_mod::jpat;
  using asad_mod::jpaj;
  using asad_mod::jpah;
  using asad_mod::jpspb;
  using asad_mod::jpspt;
  using asad_mod::jpspj;
  using asad_mod::jpsph;
  using asad_mod::jpmsp;
  using asad_mod::jppjac;
  using asad_mod::jpfrpb;
  using asad_mod::jpfrpt;
  using asad_mod::jpfrpj;
  using asad_mod::jpfrph;
  using asad_mod::jpfrpx;
  using asad_mod::spfjsize_max;
  using asad_mod::maxterms;
  using asad_mod::maxfterms;
  using asad_mod::nposterms;
  using asad_mod::nnegterms;
  using asad_mod::nfracterms;
  using asad_mod::posterms;
  using asad_mod::negterms;
  using asad_mod::fracterms;
  using asad_mod::base_tracer;
  using asad_mod::ffrac;
  using asad_mod::nitnr;
  using asad_mod::nitfg;
  using asad_mod::method;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_MOD_INIT";
  static lg firstcall = true;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if (firstcall) {
    firstcall = false;
  }
  jpfrpb = (((jpspb - 2)) * jpbk);
  jpfrpt = (((jpspt - 2)) * jptk);
  jpfrpj = (((jpspj - 2)) * jppj);
  jpfrph = (((jpsph - 2)) * jphk);
  jpfrpx = (((jpfrpb + jpfrpt) + jpfrpj) + jpfrph);
  if ((!madvtr.allocated())) madvtr = A1<int>(1, jpspec);
  if ((!majors.allocated())) majors = A1<int>(1, jpcspf);
  if ((!moffam.allocated())) moffam = A1<int>(1, jpspec);
  if ((!ipa2.allocated())) ipa2 = A1<int>(1, jpctr);
  if ((!nspi.allocated())) nspi = A2<int>(1, jpnr, 1, jpmsp);
  if ((!nsspt.allocated())) nsspt = A1<int>(1, jpss);
  if ((!nsspi.allocated())) nsspi = A2<int>(1, jpss, 1, jpssr);
  if ((!nssi.allocated())) nssi = A1<int>(1, jpss);
  if ((!nssrt.allocated())) nssrt = A1<int>(1, jpss);
  if ((!nssri.allocated())) nssri = A2<int>(1, jpss, 1, jpssr);
  if ((!nssrx.allocated())) nssrx = A2<int>(1, jpss, 1, jpssr);
  if ((!depvel.allocated())) depvel = A3<double>(1, jddept, 1, jddepc, 1, jpdd);
  if ((!k298.allocated())) k298 = A1<double>(1, jpdw);
  if ((!dhr.allocated())) dhr = A1<double>(1, jpdw);
  if ((!kd298.allocated())) kd298 = A2<double>(1, jpdw, 1, jpeq);
  if ((!ddhr.allocated())) ddhr = A2<double>(1, jpdw, 1, jpeq);
  if ((!ldepd.allocated())) ldepd = A1<lg>(1, jpspec);
  if ((!ldepw.allocated())) ldepw = A1<lg>(1, jpspec);
  if ((!nltrim.allocated())) nltrim = A2<int>(0, jpcspf, 1, 3);
  if ((!nlpdv.allocated())) nlpdv = A2<int>(1, (((jpspj - 2)) * jppj), 1, 2);
  if ((!ab.allocated())) ab = A2<double>(1, jpbk, 1, jpab);
  if ((!at.allocated())) at = A2<double>(1, jptk, 1, jpat);
  if ((!aj.allocated())) aj = A2<double>(1, jppj, 1, jpaj);
  if ((!ah.allocated())) ah = A2<double>(1, jphk, 1, jpah);
  if ((!spb.allocated())) spb = A2<std::string>(1, (jpbk + 1), 1, jpspb);
  if ((!spt.allocated())) spt = A2<std::string>(1, (jptk + 1), 1, jpspt);
  if ((!spj.allocated())) spj = A2<std::string>(1, (jppj + 1), 1, jpspj);
  if ((!sph.allocated())) sph = A2<std::string>(1, (jphk + 1), 1, jpsph);
  if ((!frpb.allocated())) frpb = A1<double>(1, jpfrpb);
  if ((!frpt.allocated())) frpt = A1<double>(1, jpfrpt);
  if ((!frpj.allocated())) frpj = A1<double>(1, jpfrpj);
  if ((!frph.allocated())) frph = A1<double>(1, jpfrph);
  if ((!frpx.allocated())) frpx = A1<double>(1, jpfrpx);
  if ((!ztabpd.allocated())) ztabpd = A2<double>(1, jpfrpd, 1, 2);
  if ((!nfrpx.allocated())) nfrpx = A1<int>(1, jpnr);
  if ((!ntabfp.allocated())) ntabfp = A2<int>(1, jpfrpx, 1, 3);
  if ((!ntabpd.allocated())) ntabpd = A2<int>(1, jpfrpd, 1, 3);
  if ((!npdfr.allocated())) npdfr = A2<int>(1, jpnr, 1, 2);
  if ((!ngrp.allocated())) ngrp = A2<int>(1, (2 * jpspec), 1, 3);
  if ((!njcgrp.allocated())) njcgrp = A2<int>(1, jpcspf, 1, 3);
  if ((!nprdx3.allocated())) nprdx3 = A3<int>(1, 3, 1, (((jpnr / ((3 * 3)))) + (3 * 3)), 1, (2 * jpspec));
  if ((!nprdx2.allocated())) nprdx2 = A2<int>(1, 2, 1, (2 * jpspec));
  if ((!nprdx1.allocated())) nprdx1 = A1<int>(1, (2 * jpspec));
  if ((!njacx3.allocated())) njacx3 = A3<int>(1, 3, 1, (((jpnr / ((3 * 3)))) + (3 * 3)), 1, jpcspf);
  if ((!njacx2.allocated())) njacx2 = A2<int>(1, 2, 1, jpcspf);
  if ((!njacx1.allocated())) njacx1 = A1<int>(1, jpcspf);
  if ((!nmpjac.allocated())) nmpjac = A1<int>(1, jpcspf);
  if ((!npjac1.allocated())) npjac1 = A2<int>(1, jppjac, 1, jpcspf);
  if ((!nbrkx.allocated())) nbrkx = A1<int>(1, (jpbk + 1));
  if ((!ntrkx.allocated())) ntrkx = A1<int>(1, (jptk + 1));
  if ((!nprkx.allocated())) nprkx = A1<int>(1, (jppj + 1));
  if ((!nhrkx.allocated())) nhrkx = A1<int>(1, (jphk + 1));
  if ((!nlall.allocated())) nlall = A1<int>(1, jpspec);
  if ((!nlstst.allocated())) nlstst = A1<int>(1, jpspec);
  if ((!nlf.allocated())) nlf = A1<int>(1, jpspec);
  if ((!nlmajmin.allocated())) nlmajmin = A1<int>(1, jpspec);
  if ((!nldepd.allocated())) nldepd = A1<int>(1, jpspec);
  if ((!nldepw.allocated())) nldepw = A1<int>(1, jpspec);
  if ((!nldepx.allocated())) nldepx = A1<int>(1, (jpspec + 6));
  if ((!njcoth.allocated())) njcoth = A2<int>(1, jpnr, 1, jpmsp);
  if ((!nmzjac.allocated())) nmzjac = A1<int>(1, jpcspf);
  if ((!nzjac1.allocated())) nzjac1 = A2<int>(1, jpnr, 1, jpcspf);
  if ((!njcoss.allocated())) njcoss = A2<int>(1, jpnr, 1, jpmsp);
  if ((!nmsjac.allocated())) nmsjac = A1<int>(1, jpcspf);
  if ((!nsjac1.allocated())) nsjac1 = A2<int>(1, jpnr, 1, jpcspf);
  if ((!shno3.allocated())) shno3 = A1<double>(1, n_points);
  if ((!sh2o.allocated())) sh2o = A1<double>(1, n_points);
  if ((!fpsc1.allocated())) fpsc1 = A1<double>(1, n_points);
  if ((!fpsc2.allocated())) fpsc2 = A1<double>(1, n_points);
  if ((!ilcf.allocated())) ilcf = A1<int>(1, jpspec);
  if ((!ilss.allocated())) ilss = A1<int>(1, jpspec);
  if ((!ilct.allocated())) ilct = A1<int>(1, jpspec);
  if ((!ilftr.allocated())) ilftr = A1<int>(1, jpspec);
  if ((!ilft.allocated())) ilft = A1<int>(1, jpspec);
  if ((!ilstmin.allocated())) ilstmin = A1<int>(1, jpspec);
  method = ukca_config.ukca_int_method;
  nitnr = 10;
  nitfg = 10;
  for (int _i2 = njcoth.lb(2); _i2 <= njcoth.ub(2); ++_i2)
    for (int _i1 = njcoth.lb(1); _i1 <= njcoth.ub(1); ++_i1)
      njcoth(_i1, _i2) = 0;
  if ((method == int_method_nr)) {
    if ((!nonzero_map_unordered.allocated())) nonzero_map_unordered = A2<int>(1, jpcspf, 1, jpcspf);
    if ((!modified_map.allocated())) modified_map = A2<int>(1, jpcspf, 1, jpcspf);
    if ((!nonzero_map.allocated())) nonzero_map = A2<int>(1, jpcspf, 1, jpcspf);
    if ((!reorder.allocated())) reorder = A1<int>(1, jpcspf);
    if (ukca_config.l_ukca_cristrat) {
      spfjsize_max = 3000;
      maxterms = 345;
      maxfterms = 300;
    } else {
      spfjsize_max = 1000;
      maxterms = 160;
      maxfterms = 100;
    }
    if ((!nposterms.allocated())) nposterms = A1<int>(1, spfjsize_max);
    if ((!nnegterms.allocated())) nnegterms = A1<int>(1, spfjsize_max);
    if ((!nfracterms.allocated())) nfracterms = A1<int>(1, spfjsize_max);
    if ((!posterms.allocated())) posterms = A2<int>(1, spfjsize_max, 1, maxterms);
    if ((!negterms.allocated())) negterms = A2<int>(1, spfjsize_max, 1, maxterms);
    if ((!fracterms.allocated())) fracterms = A2<int>(1, spfjsize_max, 1, maxfterms);
    if ((!base_tracer.allocated())) base_tracer = A1<int>(1, spfjsize_max);
    if ((!ffrac.allocated())) ffrac = A2<double>(1, spfjsize_max, 1, maxfterms);
  }
  if ((!pd.allocated())) pd = A2<double>(1, n_points, 1, (2 * jpspec));
  if ((!co3.allocated())) co3 = A1<double>(1, n_points);
  if ((!deriv.allocated())) deriv = A3<double>(1, n_points, 1, 4, 1, 4);
  if ((!dpd.allocated())) dpd = A2<double>(1, n_points, 1, jpspec);
  if ((!dpw.allocated())) dpw = A2<double>(1, n_points, 1, jpspec);
  if ((!ej.allocated())) ej = A2<double>(1, n_points, 1, jpcspf);
  if ((!emr.allocated())) emr = A2<double>(1, n_points, 1, jpspec);
  if ((!f.allocated())) f = A2<double>(1, n_points, 1, jpcspf);
  if ((!fdot.allocated())) fdot = A2<double>(1, n_points, 1, jpcspf);
  if ((!fj.allocated())) fj = A3<double>(1, n_points, 1, jpcspf, 1, jpcspf);
  if ((!fpsc1.allocated())) fpsc1 = A1<double>(1, n_points);
  if ((!fpsc2.allocated())) fpsc2 = A1<double>(1, n_points);
  if ((!ftilde.allocated())) ftilde = A2<double>(1, n_points, 1, jpcspf);
  if ((!ipa.allocated())) ipa = A2<int>(1, n_points, 1, jpcspf);
  if ((!lati.allocated())) lati = A1<double>(1, n_points);
  if ((!linfam.allocated())) linfam = A2<lg>(1, n_points, 0, jpcspf);
  if ((!p.allocated())) p = A1<double>(1, n_points);
  if ((!pmintnd.allocated())) pmintnd = A1<double>(1, n_points);
  if ((!prk.allocated())) prk = A2<double>(1, n_points, 1, jpnr);
  if ((!qa.allocated())) qa = A2<double>(1, n_points, 1, jpspec);
  if ((!ratio.allocated())) ratio = A2<double>(1, n_points, 1, jpspec);
  if ((!rk.allocated())) rk = A2<double>(1, n_points, 1, jpnr);
  if ((!sh2o.allocated())) sh2o = A1<double>(1, n_points);
  if ((!shno3.allocated())) shno3 = A1<double>(1, n_points);
  if ((!sph2o.allocated())) sph2o = A1<double>(1, n_points);
  if ((!sphno3.allocated())) sphno3 = A1<double>(1, n_points);
  if ((!t.allocated())) t = A1<double>(1, n_points);
  if ((!t300.allocated())) t300 = A1<double>(1, n_points);
  if ((!tnd.allocated())) tnd = A1<double>(1, n_points);
  if ((!wp.allocated())) wp = A1<double>(1, n_points);
  if ((!co2.allocated())) co2 = A1<double>(1, n_points);
  if ((!y.allocated())) y = A2<double>(1, n_points, 1, jpspec);
  if ((!ydot.allocated())) ydot = A2<double>(1, n_points, 1, jpspec);
  if ((!za.allocated())) za = A1<double>(1, n_points);
  if ((method == int_method_nr)) {
    if ((!modified_map.allocated())) modified_map = A2<int>(1, jpcspf, 1, jpcspf);
    if ((!spfj.allocated())) spfj = A2<double>(1, n_points, 1, spfjsize_max);
  }
  prod = V2<double>{&pd(pd.lb(1), 1), 1, (pd.ub(1)) - (pd.lb(1)) + 1, 1, (jpspec) - (1) + 1};
  slos = V2<double>{&pd(pd.lb(1), (jpspec + 1)), 1, (pd.ub(1)) - (pd.lb(1)) + 1, 1, ((2 * jpspec)) - ((jpspec + 1)) + 1};
  for (int _i5 = deriv.lb(3); _i5 <= deriv.ub(3); ++_i5)
    for (int _i4 = deriv.lb(2); _i4 <= deriv.ub(2); ++_i4)
      for (int _i3 = deriv.lb(1); _i3 <= deriv.ub(1); ++_i3)
        deriv(_i3, _i4, _i5) = 1.0;
  return;
}

// asad_mod_init_spatial_vars (asad_mod.f90 lines 648-762)
void asad_mod_init_spatial_vars(int n_points) {
  using ukca_config_specification_mod::ukca_config;
  using ukca_config_specification_mod::int_method_nr;
  using asad_mod::jpspec;
  using asad_mod::jpcspf;
  using asad_mod::jpnr;
  using asad_mod::wp;
  using asad_mod::co2;
  using asad_mod::dpd;
  using asad_mod::dpw;
  using asad_mod::emr;
  using asad_mod::fj;
  using asad_mod::qa;
  using asad_mod::ratio;
  using asad_mod::p;
  using asad_mod::t;
  using asad_mod::t300;
  using asad_mod::tnd;
  using asad_mod::pmintnd;
  using asad_mod::f;
  using asad_mod::fdot;
  using asad_mod::pd;
  using asad_mod::prod;
  using asad_mod::slos;
  using asad_mod::y;
  using asad_mod::ydot;
  using asad_mod::ftilde;
  using asad_mod::ej;
  using asad_mod::rk;
  using asad_mod::prk;
  using asad_mod::deriv;
  using asad_mod::za;
  using asad_mod::co3;
  using asad_mod::lati;
  using asad_mod::sphno3;
  using asad_mod::sph2o;
  using asad_mod::shno3;
  using asad_mod::sh2o;
  using asad_mod::fpsc1;
  using asad_mod::fpsc2;
  using asad_mod::spfj;
  using asad_mod::ipa;
  using asad_mod::linfam;
  using asad_mod::spfjsize_max;
  using asad_mod::method;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_MOD_INIT_SPATIAL_VARS";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  method = ukca_config.ukca_int_method;
  if ((prod.p != nullptr)) {
  }
  if ((slos.p != nullptr)) {
  }
  if ((!pd.allocated())) pd = A2<double>(1, n_points, 1, (2 * jpspec));
  if ((!co3.allocated())) co3 = A1<double>(1, n_points);
  if ((!deriv.allocated())) deriv = A3<double>(1, n_points, 1, 4, 1, 4);
  if ((!dpd.allocated())) dpd = A2<double>(1, n_points, 1, jpspec);
  if ((!dpw.allocated())) dpw = A2<double>(1, n_points, 1, jpspec);
  if ((!ej.allocated())) ej = A2<double>(1, n_points, 1, jpcspf);
  if ((!emr.allocated())) emr = A2<double>(1, n_points, 1, jpspec);
  if ((!f.allocated())) f = A2<double>(1, n_points, 1, jpcspf);
  if ((!fdot.allocated())) fdot = A2<double>(1, n_points, 1, jpcspf);
  if ((!fj.allocated())) fj = A3<double>(1, n_points, 1, jpcspf, 1, jpcspf);
  if ((!fpsc1.allocated())) fpsc1 = A1<double>(1, n_points);
  if ((!fpsc2.allocated())) fpsc2 = A1<double>(1, n_points);
  if ((!ftilde.allocated())) ftilde = A2<double>(1, n_points, 1, jpcspf);
  if ((!ipa.allocated())) ipa = A2<int>(1, n_points, 1, jpcspf);
  if ((!lati.allocated())) lati = A1<double>(1, n_points);
  if ((!linfam.allocated())) linfam = A2<lg>(1, n_points, 0, jpcspf);
  if ((!p.allocated())) p = A1<double>(1, n_points);
  if ((!pmintnd.allocated())) pmintnd = A1<double>(1, n_points);
  if ((!prk.allocated())) prk = A2<double>(1, n_points, 1, jpnr);
  if ((!qa.allocated())) qa = A2<double>(1, n_points, 1, jpspec);
  if ((!ratio.allocated())) ratio = A2<double>(1, n_points, 1, jpspec);
  if ((!rk.allocated())) rk = A2<double>(1, n_points, 1, jpnr);
  if ((!sh2o.allocated())) sh2o = A1<double>(1, n_points);
  if ((!shno3.allocated())) shno3 = A1<double>(1, n_points);
  if ((!sph2o.allocated())) sph2o = A1<double>(1, n_points);
  if ((!sphno3.allocated())) sphno3 = A1<double>(1, n_points);
  if ((!t.allocated())) t = A1<double>(1, n_points);
  if ((!t300.allocated())) t300 = A1<double>(1, n_points);
  if ((!tnd.allocated())) tnd = A1<double>(1, n_points);
  if ((!wp.allocated())) wp = A1<double>(1, n_points);
  if ((!co2.allocated())) co2 = A1<double>(1, n_points);
  if ((!y.allocated())) y = A2<double>(1, n_points, 1, jpspec);
  if ((!ydot.allocated())) ydot = A2<double>(1, n_points, 1, jpspec);
  if ((!za.allocated())) za = A1<double>(1, n_points);
  if ((method == int_method_nr)) {
    if ((!spfj.allocated())) spfj = A2<double>(1, n_points, 1, spfjsize_max);
    for (int _i2 = spfj.lb(2); _i2 <= spfj.ub(2); ++_i2)
      for (int _i1 = spfj.lb(1); _i1 <= spfj.ub(1); ++_i1)
        spfj(_i1, _i2) = 0.0;
  }
  prod = V2<double>{&pd(pd.lb(1), 1), 1, (pd.ub(1)) - (pd.lb(1)) + 1, 1, (jpspec) - (1) + 1};
  slos = V2<double>{&pd(pd.lb(1), (jpspec + 1)), 1, (pd.ub(1)) - (pd.lb(1)) + 1, 1, ((2 * jpspec)) - ((jpspec + 1)) + 1};
  for (int _i5 = deriv.lb(3); _i5 <= deriv.ub(3); ++_i5)
    for (int _i4 = deriv.lb(2); _i4 <= deriv.ub(2); ++_i4)
      for (int _i3 = deriv.lb(1); _i3 <= deriv.ub(1); ++_i3)
        deriv(_i3, _i4, _i5) = 1.0;
  for (int _i7 = linfam.lb(2); _i7 <= linfam.ub(2); ++_i7)
    for (int _i6 = linfam.lb(1); _i6 <= linfam.ub(1); ++_i6)
      linfam(_i6, _i7) = false;
  for (int _i8 = co2.lb(1); _i8 <= co2.ub(1); ++_i8)
    co2(_i8) = 0.0;
  for (int _i9 = co3.lb(1); _i9 <= co3.ub(1); ++_i9)
    co3(_i9) = 0.0;
  for (int _i11 = dpd.lb(2); _i11 <= dpd.ub(2); ++_i11)
    for (int _i10 = dpd.lb(1); _i10 <= dpd.ub(1); ++_i10)
      dpd(_i10, _i11) = 0.0;
  for (int _i13 = dpw.lb(2); _i13 <= dpw.ub(2); ++_i13)
    for (int _i12 = dpw.lb(1); _i12 <= dpw.ub(1); ++_i12)
      dpw(_i12, _i13) = 0.0;
  for (int _i15 = ej.lb(2); _i15 <= ej.ub(2); ++_i15)
    for (int _i14 = ej.lb(1); _i14 <= ej.ub(1); ++_i14)
      ej(_i14, _i15) = 0.0;
  for (int _i17 = emr.lb(2); _i17 <= emr.ub(2); ++_i17)
    for (int _i16 = emr.lb(1); _i16 <= emr.ub(1); ++_i16)
      emr(_i16, _i17) = 0.0;
  for (int _i19 = f.lb(2); _i19 <= f.ub(2); ++_i19)
    for (int _i18 = f.lb(1); _i18 <= f.ub(1); ++_i18)
      f(_i18, _i19) = 0.0;
  for (int _i21 = fdot.lb(2); _i21 <= fdot.ub(2); ++_i21)
    for (int _i20 = fdot.lb(1); _i20 <= fdot.ub(1); ++_i20)
      fdot(_i20, _i21) = 0.0;
  for (int _i24 = fj.lb(3); _i24 <= fj.ub(3); ++_i24)
    for (int _i23 = fj.lb(2); _i23 <= fj.ub(2); ++_i23)
      for (int _i22 = fj.lb(1); _i22 <= fj.ub(1); ++_i22)
        fj(_i22, _i23, _i24) = 0.0;
  for (int _i25 = fpsc1.lb(1); _i25 <= fpsc1.ub(1); ++_i25)
    fpsc1(_i25) = 0.0;
  for (int _i26 = fpsc2.lb(1); _i26 <= fpsc2.ub(1); ++_i26)
    fpsc2(_i26) = 0.0;
  for (int _i28 = ftilde.lb(2); _i28 <= ftilde.ub(2); ++_i28)
    for (int _i27 = ftilde.lb(1); _i27 <= ftilde.ub(1); ++_i27)
      ftilde(_i27, _i28) = 0.0;
  for (int _i30 = ipa.lb(2); _i30 <= ipa.ub(2); ++_i30)
    for (int _i29 = ipa.lb(1); _i29 <= ipa.ub(1); ++_i29)
      ipa(_i29, _i30) = 0;
  for (int _i31 = lati.lb(1); _i31 <= lati.ub(1); ++_i31)
    lati(_i31) = 0.0;
  for (int _i32 = p.lb(1); _i32 <= p.ub(1); ++_i32)
    p(_i32) = 0.0;
  for (int _i34 = pd.lb(2); _i34 <= pd.ub(2); ++_i34)
    for (int _i33 = pd.lb(1); _i33 <= pd.ub(1); ++_i33)
      pd(_i33, _i34) = 0.0;
  for (int _i35 = pmintnd.lb(1); _i35 <= pmintnd.ub(1); ++_i35)
    pmintnd(_i35) = 0.0;
  for (int _i37 = prod.lb(2); _i37 <= prod.ub(2); ++_i37)
    for (int _i36 = prod.lb(1); _i36 <= prod.ub(1); ++_i36)
      prod(_i36, _i37) = 0.0;
  for (int _i39 = qa.lb(2); _i39 <= qa.ub(2); ++_i39)
    for (int _i38 = qa.lb(1); _i38 <= qa.ub(1); ++_i38)
      qa(_i38, _i39) = 0.0;
  for (int _i41 = ratio.lb(2); _i41 <= ratio.ub(2); ++_i41)
    for (int _i40 = ratio.lb(1); _i40 <= ratio.ub(1); ++_i40)
      ratio(_i40, _i41) = 0.0;
  for (int _i42 = sh2o.lb(1); _i42 <= sh2o.ub(1); ++_i42)
    sh2o(_i42) = 0.0;
  for (int _i43 = shno3.lb(1); _i43 <= shno3.ub(1); ++_i43)
    shno3(_i43) = 0.0;
  for (int _i45 = slos.lb(2); _i45 <= slos.ub(2); ++_i45)
    for (int _i44 = slos.lb(1); _i44 <= slos.ub(1); ++_i44)
      slos(_i44, _i45) = 0.0;
  for (int _i46 = sph2o.lb(1); _i46 <= sph2o.ub(1); ++_i46)
    sph2o(_i46) = 0.0;
  for (int _i47 = sphno3.lb(1); _i47 <= sphno3.ub(1); ++_i47)
    sphno3(_i47) = 0.0;
  for (int _i48 = t.lb(1); _i48 <= t.ub(1); ++_i48)
    t(_i48) = 0.0;
  for (int _i49 = t300.lb(1); _i49 <= t300.ub(1); ++_i49)
    t300(_i49) = 0.0;
  for (int _i50 = tnd.lb(1); _i50 <= tnd.ub(1); ++_i50)
    tnd(_i50) = 0.0;
  for (int _i51 = wp.lb(1); _i51 <= wp.ub(1); ++_i51)
    wp(_i51) = 0.0;
  for (int _i53 = y.lb(2); _i53 <= y.ub(2); ++_i53)
    for (int _i52 = y.lb(1); _i52 <= y.ub(1); ++_i52)
      y(_i52, _i53) = 0.0;
  for (int _i55 = ydot.lb(2); _i55 <= ydot.ub(2); ++_i55)
    for (int _i54 = ydot.lb(1); _i54 <= ydot.ub(1); ++_i54)
      ydot(_i54, _i55) = 0.0;
  for (int _i56 = za.lb(1); _i56 <= za.ub(1); ++_i56)
    za(_i56) = 0.0;
  for (int _i58 = rk.lb(2); _i58 <= rk.ub(2); ++_i58)
    for (int _i57 = rk.lb(1); _i57 <= rk.ub(1); ++_i57)
      rk(_i57, _i58) = 0.0;
  for (int _i60 = prk.lb(2); _i60 <= prk.ub(2); ++_i60)
    for (int _i59 = prk.lb(1); _i59 <= prk.ub(1); ++_i59)
      prk(_i59, _i60) = 0.0;
  return;
}

// asad_mod_dealloc_spatial_vars (asad_mod.f90 lines 766-829)
void asad_mod_dealloc_spatial_vars() {
  using ukca_config_specification_mod::ukca_config;
  using ukca_config_specification_mod::int_method_nr;
  using asad_mod::wp;
  using asad_mod::co2;
  using asad_mod::dpd;
  using asad_mod::dpw;
  using asad_mod::emr;
  using asad_mod::fj;
  using asad_mod::qa;
  using asad_mod::ratio;
  using asad_mod::p;
  using asad_mod::t;
  using asad_mod::t300;
  using asad_mod::tnd;
  using asad_mod::pmintnd;
  using asad_mod::f;
  using asad_mod::fdot;
  using asad_mod::pd;
  using asad_mod::y;
  using asad_mod::ydot;
  using asad_mod::ftilde;
  using asad_mod::ej;
  using asad_mod::rk;
  using asad_mod::prk;
  using asad_mod::deriv;
  using asad_mod::za;
  using asad_mod::co3;
  using asad_mod::lati;
  using asad_mod::sphno3;
  using asad_mod::sph2o;
  using asad_mod::shno3;
  using asad_mod::sh2o;
  using asad_mod::fpsc1;
  using asad_mod::fpsc2;
  using asad_mod::spfj;
  using asad_mod::ipa;
  using asad_mod::linfam;
  using asad_mod::method;
  const std::string routinename = "ASAD_MOD_DEALLOC_SPATIAL_VARS";
  const int zhook_in = 0;
  const int zhook_out = 1;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  method = ukca_config.ukca_int_method;
  if ((method == int_method_nr)) {
    if (spfj.allocated()) spfj = decltype(spfj)();
  }
  if (za.allocated()) za = decltype(za)();
  if (ydot.allocated()) ydot = decltype(ydot)();
  if (y.allocated()) y = decltype(y)();
  if (co2.allocated()) co2 = decltype(co2)();
  if (wp.allocated()) wp = decltype(wp)();
  if (tnd.allocated()) tnd = decltype(tnd)();
  if (t300.allocated()) t300 = decltype(t300)();
  if (t.allocated()) t = decltype(t)();
  if (sphno3.allocated()) sphno3 = decltype(sphno3)();
  if (sph2o.allocated()) sph2o = decltype(sph2o)();
  if (shno3.allocated()) shno3 = decltype(shno3)();
  if (sh2o.allocated()) sh2o = decltype(sh2o)();
  if (rk.allocated()) rk = decltype(rk)();
  if (ratio.allocated()) ratio = decltype(ratio)();
  if (qa.allocated()) qa = decltype(qa)();
  if (prk.allocated()) prk = decltype(prk)();
  if (pmintnd.allocated()) pmintnd = decltype(pmintnd)();
  if (p.allocated()) p = decltype(p)();
  if (linfam.allocated()) linfam = decltype(linfam)();
  if (lati.allocated()) lati = decltype(lati)();
  if (ipa.allocated()) ipa = decltype(ipa)();
  if (ftilde.allocated()) ftilde = decltype(ftilde)();
  if (fpsc2.allocated()) fpsc2 = decltype(fpsc2)();
  if (fpsc1.allocated()) fpsc1 = decltype(fpsc1)();
  if (fj.allocated()) fj = decltype(fj)();
  if (fdot.allocated()) fdot = decltype(fdot)();
  if (f.allocated()) f = decltype(f)();
  if (emr.allocated()) emr = decltype(emr)();
  if (ej.allocated()) ej = decltype(ej)();
  if (dpw.allocated()) dpw = decltype(dpw)();
  if (dpd.allocated()) dpd = decltype(dpd)();
  if (deriv.allocated()) deriv = decltype(deriv)();
  if (co3.allocated()) co3 = decltype(co3)();
  if (pd.allocated()) pd = decltype(pd)();
}

}  // namespace lfric::physics::uk
