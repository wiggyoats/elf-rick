// bl_diags_mod (HoC boundary layer and Smith cloud), ported from the preprocessed Fortran by hoc/f2c/f2c.py
#include "science/physics_schemes/hoc/gen/bl_diags_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/model_domain_mod.hpp"

namespace lfric::physics::hoc {

// alloc_bl_expl (bl_diags_mod.f90 lines 274-1065)
void alloc_bl_expl(strnewbldiag& bl_diag, lg l_apply_diag) {
  using model_domain_mod::model_type;
  using model_domain_mod::mt_single_column;
  using model_domain_mod::mt_lfric;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ALLOC_BL_EXPL";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  { const auto _c1 = model_type;
   if (_c1 != mt_single_column && _c1 != mt_lfric) {  // hand: case default
    throw std::runtime_error("alloc_bl_expl: lines 305-409 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == mt_single_column) {
    bl_diag.l_zht = true;
    bl_diag.l_tke_shr_prod = true;
    bl_diag.l_tke_boy_prod = true;
    bl_diag.l_tke_dissp = true;
    bl_diag.l_slvar = true;
    bl_diag.l_qwvar = true;
    bl_diag.l_slqw = true;
  }
  else if (_c1 == mt_lfric) {
  }
  }
  if (bl_diag.l_rhogamu) {
    throw std::runtime_error("alloc_bl_expl: lines 431-440 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.rhogamu = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_rhogamv) {
    throw std::runtime_error("alloc_bl_expl: lines 447-456 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.rhogamv = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_rhogamt) {
    throw std::runtime_error("alloc_bl_expl: lines 463-472 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.rhogamt = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_rhogamq) {
    throw std::runtime_error("alloc_bl_expl: lines 479-488 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.rhogamq = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_elm) {
    throw std::runtime_error("alloc_bl_expl: lines 495-504 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.elm = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_tke_shr_prod) {
    throw std::runtime_error("alloc_bl_expl: lines 511-520 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.tke_shr_prod = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_tke_boy_prod) {
    throw std::runtime_error("alloc_bl_expl: lines 527-536 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.tke_boy_prod = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_tke_dissp) {
    throw std::runtime_error("alloc_bl_expl: lines 543-552 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.tke_dissp = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_sm) {
    throw std::runtime_error("alloc_bl_expl: lines 559-568 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.sm = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_sh) {
    throw std::runtime_error("alloc_bl_expl: lines 575-584 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.sh = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_wb_ng) {
    throw std::runtime_error("alloc_bl_expl: lines 591-600 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.wb_ng = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_cf_trb) {
    throw std::runtime_error("alloc_bl_expl: lines 607-616 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.cf_trb = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_ql_trb) {
    throw std::runtime_error("alloc_bl_expl: lines 623-632 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.ql_trb = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_sgm_trb) {
    throw std::runtime_error("alloc_bl_expl: lines 639-648 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.sgm_trb = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_smltop) {
    throw std::runtime_error("alloc_bl_expl: lines 655-656 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.smltop = A1<double>(1, 1);
  }
  if (bl_diag.l_dsctop) {
    throw std::runtime_error("alloc_bl_expl: lines 661-662 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.dsctop = A1<double>(1, 1);
  }
  if (bl_diag.l_zhlocal) {
    throw std::runtime_error("alloc_bl_expl: lines 667-668 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.zhlocal = A1<double>(1, 1);
  }
  if (bl_diag.l_zhpar) {
    throw std::runtime_error("alloc_bl_expl: lines 673-674 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.zhpar = A1<double>(1, 1);
  }
  if (bl_diag.l_zht) {
    throw std::runtime_error("alloc_bl_expl: lines 679-680 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.zht = A1<double>(1, 1);
  }
  if (bl_diag.l_dscbase) {
    throw std::runtime_error("alloc_bl_expl: lines 685-686 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.dscbase = A1<double>(1, 1);
  }
  if (bl_diag.l_cldbase) {
    throw std::runtime_error("alloc_bl_expl: lines 691-692 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.cldbase = A1<double>(1, 1);
  }
  if (bl_diag.l_weparm) {
    throw std::runtime_error("alloc_bl_expl: lines 697-698 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.weparm = A1<double>(1, 1);
  }
  if (bl_diag.l_weparm_dsc) {
    throw std::runtime_error("alloc_bl_expl: lines 703-704 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.weparm_dsc = A1<double>(1, 1);
  }
  if (bl_diag.l_dzh) {
    throw std::runtime_error("alloc_bl_expl: lines 709-710 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.dzh = A1<double>(1, 1);
  }
  if (bl_diag.l_oblen) {
    throw std::runtime_error("alloc_bl_expl: lines 716-717 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.oblen = A1<double>(1, 1);
  }
  if (bl_diag.l_ustar) {
    throw std::runtime_error("alloc_bl_expl: lines 722-723 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.ustar = A1<double>(1, 1);
  }
  if (bl_diag.l_wstar) {
    throw std::runtime_error("alloc_bl_expl: lines 728-730 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.wstar = A1<double>(1, 1);
  }
  if (bl_diag.l_wbsurf) {
    throw std::runtime_error("alloc_bl_expl: lines 735-736 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.wbsurf = A1<double>(1, 1);
  }
  if (bl_diag.l_dbdz) {
    throw std::runtime_error("alloc_bl_expl: lines 741-750 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.dbdz = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_dvdzm) {
    throw std::runtime_error("alloc_bl_expl: lines 756-765 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.dvdzm = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_rhokm) {
    throw std::runtime_error("alloc_bl_expl: lines 771-772 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.rhokm = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_rhokh) {
    throw std::runtime_error("alloc_bl_expl: lines 777-778 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.rhokh = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_ostressx) {
    throw std::runtime_error("alloc_bl_expl: lines 783-784 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.ostressx = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_ostressy) {
    throw std::runtime_error("alloc_bl_expl: lines 789-790 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.ostressy = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_elh3d) {
    throw std::runtime_error("alloc_bl_expl: lines 795-804 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.elh3d = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_rhokmloc) {
    throw std::runtime_error("alloc_bl_expl: lines 810-811 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.rhokmloc = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_rhokhloc) {
    throw std::runtime_error("alloc_bl_expl: lines 816-817 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.rhokhloc = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_rhokmsurf) {
    throw std::runtime_error("alloc_bl_expl: lines 822-831 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.rhokmsurf = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_rhokhsurf) {
    throw std::runtime_error("alloc_bl_expl: lines 837-846 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.rhokhsurf = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_rhokmsc) {
    throw std::runtime_error("alloc_bl_expl: lines 852-861 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.rhokmsc = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_rhokhsc) {
    throw std::runtime_error("alloc_bl_expl: lines 867-876 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.rhokhsc = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_fh) {
    throw std::runtime_error("alloc_bl_expl: lines 882-891 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.fh = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_fm) {
    throw std::runtime_error("alloc_bl_expl: lines 897-906 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.fm = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_weight1d) {
    throw std::runtime_error("alloc_bl_expl: lines 912-913 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.weight1d = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_dissip) {
    throw std::runtime_error("alloc_bl_expl: lines 918-927 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.dissip = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_slvar) {
    throw std::runtime_error("alloc_bl_expl: lines 933-942 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.slvar = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_qwvar) {
    throw std::runtime_error("alloc_bl_expl: lines 948-957 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.qwvar = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_slqw) {
    throw std::runtime_error("alloc_bl_expl: lines 963-972 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.slqw = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_kblendtq) {
    throw std::runtime_error("alloc_bl_expl: lines 978-979 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.kblendtq = A1<int>(1, 1);
  }
  if (bl_diag.l_kblenduv) {
    throw std::runtime_error("alloc_bl_expl: lines 984-985 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.kblenduv = A1<int>(1, 1);
  }
  if (bl_diag.l_grad_ftl) {
    throw std::runtime_error("alloc_bl_expl: lines 990-999 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.grad_ftl = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_non_grad_ftl) {
    throw std::runtime_error("alloc_bl_expl: lines 1005-1014 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.non_grad_ftl = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_ftl_e) {
    throw std::runtime_error("alloc_bl_expl: lines 1020-1029 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.ftl_e = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_rhokhz_ex) {
    throw std::runtime_error("alloc_bl_expl: lines 1035-1044 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.rhokhz_ex = A2<double>(1, 1, 1, 1);
  }
  if (bl_diag.l_grad_t_adj) {
    throw std::runtime_error("alloc_bl_expl: lines 1050-1056 not ported (not run in the BOMEX reference)");
  } else {
    bl_diag.grad_t_adj = A1<double>(1, 1);
  }
  return;
}

// dealloc_bl_expl (bl_diags_mod.f90 lines 1069-1133)
void dealloc_bl_expl(strnewbldiag& bl_diag) {
  bl_diag.weight1d = decltype(bl_diag.weight1d)();
  bl_diag.fm = decltype(bl_diag.fm)();
  bl_diag.fh = decltype(bl_diag.fh)();
  bl_diag.rhokhsc = decltype(bl_diag.rhokhsc)();
  bl_diag.rhokmsc = decltype(bl_diag.rhokmsc)();
  bl_diag.rhokhsurf = decltype(bl_diag.rhokhsurf)();
  bl_diag.rhokmsurf = decltype(bl_diag.rhokmsurf)();
  bl_diag.rhokhloc = decltype(bl_diag.rhokhloc)();
  bl_diag.rhokmloc = decltype(bl_diag.rhokmloc)();
  bl_diag.elh3d = decltype(bl_diag.elh3d)();
  bl_diag.ostressy = decltype(bl_diag.ostressy)();
  bl_diag.ostressx = decltype(bl_diag.ostressx)();
  bl_diag.rhokh = decltype(bl_diag.rhokh)();
  bl_diag.rhokm = decltype(bl_diag.rhokm)();
  bl_diag.dvdzm = decltype(bl_diag.dvdzm)();
  bl_diag.dbdz = decltype(bl_diag.dbdz)();
  bl_diag.wbsurf = decltype(bl_diag.wbsurf)();
  bl_diag.wstar = decltype(bl_diag.wstar)();
  bl_diag.ustar = decltype(bl_diag.ustar)();
  bl_diag.oblen = decltype(bl_diag.oblen)();
  bl_diag.dzh = decltype(bl_diag.dzh)();
  bl_diag.weparm_dsc = decltype(bl_diag.weparm_dsc)();
  bl_diag.weparm = decltype(bl_diag.weparm)();
  bl_diag.cldbase = decltype(bl_diag.cldbase)();
  bl_diag.dscbase = decltype(bl_diag.dscbase)();
  bl_diag.zht = decltype(bl_diag.zht)();
  bl_diag.zhpar = decltype(bl_diag.zhpar)();
  bl_diag.zhlocal = decltype(bl_diag.zhlocal)();
  bl_diag.dsctop = decltype(bl_diag.dsctop)();
  bl_diag.smltop = decltype(bl_diag.smltop)();
  bl_diag.sgm_trb = decltype(bl_diag.sgm_trb)();
  bl_diag.ql_trb = decltype(bl_diag.ql_trb)();
  bl_diag.cf_trb = decltype(bl_diag.cf_trb)();
  bl_diag.wb_ng = decltype(bl_diag.wb_ng)();
  bl_diag.sh = decltype(bl_diag.sh)();
  bl_diag.sm = decltype(bl_diag.sm)();
  bl_diag.tke_dissp = decltype(bl_diag.tke_dissp)();
  bl_diag.tke_boy_prod = decltype(bl_diag.tke_boy_prod)();
  bl_diag.tke_shr_prod = decltype(bl_diag.tke_shr_prod)();
  bl_diag.elm = decltype(bl_diag.elm)();
  bl_diag.rhogamq = decltype(bl_diag.rhogamq)();
  bl_diag.rhogamt = decltype(bl_diag.rhogamt)();
  bl_diag.rhogamv = decltype(bl_diag.rhogamv)();
  bl_diag.rhogamu = decltype(bl_diag.rhogamu)();
  bl_diag.dissip = decltype(bl_diag.dissip)();
  bl_diag.slvar = decltype(bl_diag.slvar)();
  bl_diag.qwvar = decltype(bl_diag.qwvar)();
  bl_diag.slqw = decltype(bl_diag.slqw)();
  bl_diag.kblendtq = decltype(bl_diag.kblendtq)();
  bl_diag.kblenduv = decltype(bl_diag.kblenduv)();
  bl_diag.grad_ftl = decltype(bl_diag.grad_ftl)();
  bl_diag.non_grad_ftl = decltype(bl_diag.non_grad_ftl)();
  bl_diag.ftl_e = decltype(bl_diag.ftl_e)();
  bl_diag.rhokhz_ex = decltype(bl_diag.rhokhz_ex)();
  bl_diag.grad_t_adj = decltype(bl_diag.grad_t_adj)();
  return;
}

}  // namespace lfric::physics::hoc
