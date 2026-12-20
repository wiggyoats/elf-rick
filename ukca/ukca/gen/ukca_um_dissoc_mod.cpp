// ukca_um_dissoc_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_um_dissoc_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_um_dissoc_mod.hpp"

namespace lfric::physics::uk {

// strat_photol_init (ukca_um_dissoc_mod.f90 lines 110-177)
void strat_photol_init(int theta_field_size) {
  using ukca_um_dissoc_mod::ajhno3;
  using ukca_um_dissoc_mod::ajpna;
  using ukca_um_dissoc_mod::ajh2o2;
  using ukca_um_dissoc_mod::aj2a;
  using ukca_um_dissoc_mod::aj2b;
  using ukca_um_dissoc_mod::aj3;
  using ukca_um_dissoc_mod::aj3a;
  using ukca_um_dissoc_mod::ajcnita;
  using ukca_um_dissoc_mod::ajcnitb;
  using ukca_um_dissoc_mod::ajbrno3;
  using ukca_um_dissoc_mod::ajbrcl;
  using ukca_um_dissoc_mod::ajoclo;
  using ukca_um_dissoc_mod::ajcl2o2;
  using ukca_um_dissoc_mod::ajhocl;
  using ukca_um_dissoc_mod::ajno;
  using ukca_um_dissoc_mod::ajno2;
  using ukca_um_dissoc_mod::ajn2o5;
  using ukca_um_dissoc_mod::ajno31;
  using ukca_um_dissoc_mod::ajno32;
  using ukca_um_dissoc_mod::ajbro;
  using ukca_um_dissoc_mod::ajhcl;
  using ukca_um_dissoc_mod::ajn2o;
  using ukca_um_dissoc_mod::ajhobr;
  using ukca_um_dissoc_mod::ajf11;
  using ukca_um_dissoc_mod::ajf12;
  using ukca_um_dissoc_mod::ajh2o;
  using ukca_um_dissoc_mod::ajccl4;
  using ukca_um_dissoc_mod::ajf113;
  using ukca_um_dissoc_mod::ajf22;
  using ukca_um_dissoc_mod::ajch3cl;
  using ukca_um_dissoc_mod::ajc2oa;
  using ukca_um_dissoc_mod::ajc2ob;
  using ukca_um_dissoc_mod::ajmhp;
  using ukca_um_dissoc_mod::ajch3br;
  using ukca_um_dissoc_mod::ajmcfm;
  using ukca_um_dissoc_mod::ajch4;
  using ukca_um_dissoc_mod::ajf12b1;
  using ukca_um_dissoc_mod::ajf13b1;
  using ukca_um_dissoc_mod::ajcof2;
  using ukca_um_dissoc_mod::ajcofcl;
  using ukca_um_dissoc_mod::ajco2;
  using ukca_um_dissoc_mod::ajcos;
  using ukca_um_dissoc_mod::ajhono;
  using ukca_um_dissoc_mod::ajmena;
  using ukca_um_dissoc_mod::ajchbr3;
  using ukca_um_dissoc_mod::ajdbrm;
  using ukca_um_dissoc_mod::ajcs2;
  using ukca_um_dissoc_mod::ajh2so4;
  using ukca_um_dissoc_mod::ajso3;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "STRAT_PHOTOL_INIT";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ((!ajhno3.allocated())) ajhno3 = A1<double>(1, theta_field_size);
  if ((!ajpna.allocated())) ajpna = A1<double>(1, theta_field_size);
  if ((!ajh2o2.allocated())) ajh2o2 = A1<double>(1, theta_field_size);
  if ((!aj2a.allocated())) aj2a = A1<double>(1, theta_field_size);
  if ((!aj2b.allocated())) aj2b = A1<double>(1, theta_field_size);
  if ((!aj3.allocated())) aj3 = A1<double>(1, theta_field_size);
  if ((!aj3a.allocated())) aj3a = A1<double>(1, theta_field_size);
  if ((!ajcnita.allocated())) ajcnita = A1<double>(1, theta_field_size);
  if ((!ajcnitb.allocated())) ajcnitb = A1<double>(1, theta_field_size);
  if ((!ajbrno3.allocated())) ajbrno3 = A1<double>(1, theta_field_size);
  if ((!ajbrcl.allocated())) ajbrcl = A1<double>(1, theta_field_size);
  if ((!ajoclo.allocated())) ajoclo = A1<double>(1, theta_field_size);
  if ((!ajcl2o2.allocated())) ajcl2o2 = A1<double>(1, theta_field_size);
  if ((!ajhocl.allocated())) ajhocl = A1<double>(1, theta_field_size);
  if ((!ajno.allocated())) ajno = A1<double>(1, theta_field_size);
  if ((!ajno2.allocated())) ajno2 = A1<double>(1, theta_field_size);
  if ((!ajn2o5.allocated())) ajn2o5 = A1<double>(1, theta_field_size);
  if ((!ajno31.allocated())) ajno31 = A1<double>(1, theta_field_size);
  if ((!ajno32.allocated())) ajno32 = A1<double>(1, theta_field_size);
  if ((!ajbro.allocated())) ajbro = A1<double>(1, theta_field_size);
  if ((!ajhcl.allocated())) ajhcl = A1<double>(1, theta_field_size);
  if ((!ajn2o.allocated())) ajn2o = A1<double>(1, theta_field_size);
  if ((!ajhobr.allocated())) ajhobr = A1<double>(1, theta_field_size);
  if ((!ajf11.allocated())) ajf11 = A1<double>(1, theta_field_size);
  if ((!ajf12.allocated())) ajf12 = A1<double>(1, theta_field_size);
  if ((!ajh2o.allocated())) ajh2o = A1<double>(1, theta_field_size);
  if ((!ajccl4.allocated())) ajccl4 = A1<double>(1, theta_field_size);
  if ((!ajf113.allocated())) ajf113 = A1<double>(1, theta_field_size);
  if ((!ajf22.allocated())) ajf22 = A1<double>(1, theta_field_size);
  if ((!ajch3cl.allocated())) ajch3cl = A1<double>(1, theta_field_size);
  if ((!ajc2oa.allocated())) ajc2oa = A1<double>(1, theta_field_size);
  if ((!ajc2ob.allocated())) ajc2ob = A1<double>(1, theta_field_size);
  if ((!ajmhp.allocated())) ajmhp = A1<double>(1, theta_field_size);
  if ((!ajch3br.allocated())) ajch3br = A1<double>(1, theta_field_size);
  if ((!ajmcfm.allocated())) ajmcfm = A1<double>(1, theta_field_size);
  if ((!ajch4.allocated())) ajch4 = A1<double>(1, theta_field_size);
  if ((!ajf12b1.allocated())) ajf12b1 = A1<double>(1, theta_field_size);
  if ((!ajf13b1.allocated())) ajf13b1 = A1<double>(1, theta_field_size);
  if ((!ajcof2.allocated())) ajcof2 = A1<double>(1, theta_field_size);
  if ((!ajcofcl.allocated())) ajcofcl = A1<double>(1, theta_field_size);
  if ((!ajco2.allocated())) ajco2 = A1<double>(1, theta_field_size);
  if ((!ajcos.allocated())) ajcos = A1<double>(1, theta_field_size);
  if ((!ajhono.allocated())) ajhono = A1<double>(1, theta_field_size);
  if ((!ajmena.allocated())) ajmena = A1<double>(1, theta_field_size);
  if ((!ajchbr3.allocated())) ajchbr3 = A1<double>(1, theta_field_size);
  if ((!ajdbrm.allocated())) ajdbrm = A1<double>(1, theta_field_size);
  if ((!ajcs2.allocated())) ajcs2 = A1<double>(1, theta_field_size);
  if ((!ajh2so4.allocated())) ajh2so4 = A1<double>(1, theta_field_size);
  if ((!ajso3.allocated())) ajso3 = A1<double>(1, theta_field_size);
  return;
}

// strat_photol_dealloc (ukca_um_dissoc_mod.f90 lines 185-251)
void strat_photol_dealloc() {
  using ukca_um_dissoc_mod::ajhno3;
  using ukca_um_dissoc_mod::ajpna;
  using ukca_um_dissoc_mod::ajh2o2;
  using ukca_um_dissoc_mod::aj2a;
  using ukca_um_dissoc_mod::aj2b;
  using ukca_um_dissoc_mod::aj3;
  using ukca_um_dissoc_mod::aj3a;
  using ukca_um_dissoc_mod::ajcnita;
  using ukca_um_dissoc_mod::ajcnitb;
  using ukca_um_dissoc_mod::ajbrno3;
  using ukca_um_dissoc_mod::ajbrcl;
  using ukca_um_dissoc_mod::ajoclo;
  using ukca_um_dissoc_mod::ajcl2o2;
  using ukca_um_dissoc_mod::ajhocl;
  using ukca_um_dissoc_mod::ajno;
  using ukca_um_dissoc_mod::ajno2;
  using ukca_um_dissoc_mod::ajn2o5;
  using ukca_um_dissoc_mod::ajno31;
  using ukca_um_dissoc_mod::ajno32;
  using ukca_um_dissoc_mod::ajbro;
  using ukca_um_dissoc_mod::ajhcl;
  using ukca_um_dissoc_mod::ajn2o;
  using ukca_um_dissoc_mod::ajhobr;
  using ukca_um_dissoc_mod::ajf11;
  using ukca_um_dissoc_mod::ajf12;
  using ukca_um_dissoc_mod::ajh2o;
  using ukca_um_dissoc_mod::ajccl4;
  using ukca_um_dissoc_mod::ajf113;
  using ukca_um_dissoc_mod::ajf22;
  using ukca_um_dissoc_mod::ajch3cl;
  using ukca_um_dissoc_mod::ajc2oa;
  using ukca_um_dissoc_mod::ajc2ob;
  using ukca_um_dissoc_mod::ajmhp;
  using ukca_um_dissoc_mod::ajch3br;
  using ukca_um_dissoc_mod::ajmcfm;
  using ukca_um_dissoc_mod::ajch4;
  using ukca_um_dissoc_mod::ajf12b1;
  using ukca_um_dissoc_mod::ajf13b1;
  using ukca_um_dissoc_mod::ajcof2;
  using ukca_um_dissoc_mod::ajcofcl;
  using ukca_um_dissoc_mod::ajco2;
  using ukca_um_dissoc_mod::ajcos;
  using ukca_um_dissoc_mod::ajhono;
  using ukca_um_dissoc_mod::ajmena;
  using ukca_um_dissoc_mod::ajchbr3;
  using ukca_um_dissoc_mod::ajdbrm;
  using ukca_um_dissoc_mod::ajcs2;
  using ukca_um_dissoc_mod::ajh2so4;
  using ukca_um_dissoc_mod::ajso3;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "STRAT_PHOTOL_DEALLOC";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if (ajso3.allocated()) ajso3 = decltype(ajso3)();
  if (ajh2so4.allocated()) ajh2so4 = decltype(ajh2so4)();
  if (ajcs2.allocated()) ajcs2 = decltype(ajcs2)();
  if (ajdbrm.allocated()) ajdbrm = decltype(ajdbrm)();
  if (ajchbr3.allocated()) ajchbr3 = decltype(ajchbr3)();
  if (ajmena.allocated()) ajmena = decltype(ajmena)();
  if (ajhono.allocated()) ajhono = decltype(ajhono)();
  if (ajcos.allocated()) ajcos = decltype(ajcos)();
  if (ajco2.allocated()) ajco2 = decltype(ajco2)();
  if (ajcofcl.allocated()) ajcofcl = decltype(ajcofcl)();
  if (ajcof2.allocated()) ajcof2 = decltype(ajcof2)();
  if (ajf13b1.allocated()) ajf13b1 = decltype(ajf13b1)();
  if (ajf12b1.allocated()) ajf12b1 = decltype(ajf12b1)();
  if (ajch4.allocated()) ajch4 = decltype(ajch4)();
  if (ajmcfm.allocated()) ajmcfm = decltype(ajmcfm)();
  if (ajch3br.allocated()) ajch3br = decltype(ajch3br)();
  if (ajmhp.allocated()) ajmhp = decltype(ajmhp)();
  if (ajc2ob.allocated()) ajc2ob = decltype(ajc2ob)();
  if (ajc2oa.allocated()) ajc2oa = decltype(ajc2oa)();
  if (ajch3cl.allocated()) ajch3cl = decltype(ajch3cl)();
  if (ajf22.allocated()) ajf22 = decltype(ajf22)();
  if (ajf113.allocated()) ajf113 = decltype(ajf113)();
  if (ajccl4.allocated()) ajccl4 = decltype(ajccl4)();
  if (ajh2o.allocated()) ajh2o = decltype(ajh2o)();
  if (ajf12.allocated()) ajf12 = decltype(ajf12)();
  if (ajf11.allocated()) ajf11 = decltype(ajf11)();
  if (ajhobr.allocated()) ajhobr = decltype(ajhobr)();
  if (ajn2o.allocated()) ajn2o = decltype(ajn2o)();
  if (ajhcl.allocated()) ajhcl = decltype(ajhcl)();
  if (ajbro.allocated()) ajbro = decltype(ajbro)();
  if (ajno32.allocated()) ajno32 = decltype(ajno32)();
  if (ajno31.allocated()) ajno31 = decltype(ajno31)();
  if (ajn2o5.allocated()) ajn2o5 = decltype(ajn2o5)();
  if (ajno2.allocated()) ajno2 = decltype(ajno2)();
  if (ajno.allocated()) ajno = decltype(ajno)();
  if (ajhocl.allocated()) ajhocl = decltype(ajhocl)();
  if (ajcl2o2.allocated()) ajcl2o2 = decltype(ajcl2o2)();
  if (ajoclo.allocated()) ajoclo = decltype(ajoclo)();
  if (ajbrcl.allocated()) ajbrcl = decltype(ajbrcl)();
  if (ajbrno3.allocated()) ajbrno3 = decltype(ajbrno3)();
  if (ajcnitb.allocated()) ajcnitb = decltype(ajcnitb)();
  if (ajcnita.allocated()) ajcnita = decltype(ajcnita)();
  if (aj3a.allocated()) aj3a = decltype(aj3a)();
  if (aj3.allocated()) aj3 = decltype(aj3)();
  if (aj2b.allocated()) aj2b = decltype(aj2b)();
  if (aj2a.allocated()) aj2a = decltype(aj2a)();
  if (ajh2o2.allocated()) ajh2o2 = decltype(ajh2o2)();
  if (ajpna.allocated()) ajpna = decltype(ajpna)();
  if (ajhno3.allocated()) ajhno3 = decltype(ajhno3)();
  return;
}

}  // namespace lfric::physics::uk
