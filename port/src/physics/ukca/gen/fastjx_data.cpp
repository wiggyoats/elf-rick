// fastjx_data (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/fastjx_data.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/photol_config_specification_mod.hpp"
#include "physics/ukca/modules/fastjx_data.hpp"

namespace lfric::physics::uk {

// fastjx_set_data_from_config (fastjx_data.f90 lines 567-634)
void fastjx_set_data_from_config() {
  using photol_config_specification_mod::photol_config;
  using fastjx_data::w_;
  using fastjx_data::jfacta;
  using fastjx_data::jind;
  using fastjx_data::jlabel;
  using fastjx_data::titlej;
  using fastjx_data::daa;
  using fastjx_data::fl;
  using fastjx_data::paa;
  using fastjx_data::qaa;
  using fastjx_data::qo2;
  using fastjx_data::qo3;
  using fastjx_data::q1d;
  using fastjx_data::qqq;
  using fastjx_data::qrayl;
  using fastjx_data::raa;
  using fastjx_data::saa;
  using fastjx_data::tqq;
  using fastjx_data::waa;
  using fastjx_data::wl;
  using fastjx_data::atau;
  using fastjx_data::atau0;
  using fastjx_data::jtaumx;
  using fastjx_data::naa;
  using fastjx_data::njval;
  using fastjx_data::nw1;
  using fastjx_data::nw2;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "FASTJX_SET_DATA_FROM_CONFIG";
  [[maybe_unused]] int n_species = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  w_ = photol_config.fastjx_numwl;
  njval = photol_config.njval;
  nw1 = photol_config.nw1;
  nw2 = photol_config.nw2;
  for (int _i1 = 1; _i1 <= (18); ++_i1)
    fl(_i1) = photol_config.fl((_i1 - (1) + (photol_config.fl.lb(1))));
  for (int _i3 = 1; _i3 <= 3; ++_i3)
    for (int _i2 = 1; _i2 <= (18); ++_i2)
      q1d(_i2, _i3) = photol_config.q1d((_i2 - (1) + (photol_config.q1d.lb(1))), (_i3 - (1) + (photol_config.q1d.lb(2))));
  for (int _i5 = 1; _i5 <= 3; ++_i5)
    for (int _i4 = 1; _i4 <= (18); ++_i4)
      qo2(_i4, _i5) = photol_config.qo2((_i4 - (1) + (photol_config.qo2.lb(1))), (_i5 - (1) + (photol_config.qo2.lb(2))));
  for (int _i7 = 1; _i7 <= 3; ++_i7)
    for (int _i6 = 1; _i6 <= (18); ++_i6)
      qo3(_i6, _i7) = photol_config.qo3((_i6 - (1) + (photol_config.qo3.lb(1))), (_i7 - (1) + (photol_config.qo3.lb(2))));
  for (int _i10 = 1; _i10 <= (100); ++_i10)
    for (int _i9 = 1; _i9 <= 2; ++_i9)
      for (int _i8 = 1; _i8 <= (18); ++_i8)
        qqq(_i8, _i9, _i10) = photol_config.qqq((_i8 - (1) + (photol_config.qqq.lb(1))), (_i9 - (1) + (photol_config.qqq.lb(2))), (_i10 - (1) + (photol_config.qqq.lb(3))));
  for (int _i11 = 1; _i11 <= ((18) + 1); ++_i11)
    qrayl(_i11) = photol_config.qrayl((_i11 - (1) + (photol_config.qrayl.lb(1))));
  for (int _i13 = 1; _i13 <= (100); ++_i13)
    for (int _i12 = 1; _i12 <= 3; ++_i12)
      tqq(_i12, _i13) = photol_config.tqq((_i12 - (1) + (photol_config.tqq.lb(1))), (_i13 - (1) + (photol_config.tqq.lb(2))));
  for (int _i14 = 1; _i14 <= (18); ++_i14)
    wl(_i14) = photol_config.wl((_i14 - (1) + (photol_config.wl.lb(1))));
  jtaumx = photol_config.jtaumx;
  naa = photol_config.naa;
  atau = photol_config.atau;
  atau0 = photol_config.atau0;
  for (int _i15 = 1; _i15 <= (40); ++_i15)
    daa(_i15) = photol_config.daa((_i15 - (1) + (photol_config.daa.lb(1))));
  for (int _i18 = 1; _i18 <= (40); ++_i18)
    for (int _i17 = 1; _i17 <= (5); ++_i17)
      for (int _i16 = 1; _i16 <= (8); ++_i16)
        paa(_i16, _i17, _i18) = photol_config.paa((_i16 - (1) + (photol_config.paa.lb(1))), (_i17 - (1) + (photol_config.paa.lb(2))), (_i18 - (1) + (photol_config.paa.lb(3))));
  for (int _i20 = 1; _i20 <= (40); ++_i20)
    for (int _i19 = 1; _i19 <= (5); ++_i19)
      qaa(_i19, _i20) = photol_config.qaa((_i19 - (1) + (photol_config.qaa.lb(1))), (_i20 - (1) + (photol_config.qaa.lb(2))));
  for (int _i21 = 1; _i21 <= (40); ++_i21)
    raa(_i21) = photol_config.raa((_i21 - (1) + (photol_config.raa.lb(1))));
  for (int _i23 = 1; _i23 <= (40); ++_i23)
    for (int _i22 = 1; _i22 <= (5); ++_i22)
      saa(_i22, _i23) = photol_config.saa((_i22 - (1) + (photol_config.saa.lb(1))), (_i23 - (1) + (photol_config.saa.lb(2))));
  for (int _i25 = 1; _i25 <= (40); ++_i25)
    for (int _i24 = 1; _i24 <= (5); ++_i24)
      waa(_i24, _i25) = photol_config.waa((_i24 - (1) + (photol_config.waa.lb(1))), (_i25 - (1) + (photol_config.waa.lb(2))));
  if ((photol_config.i_solcylc_type > 0)) {
    throw std::runtime_error("fastjx_set_data_from_config: lines 612-617 not ported (not run in the BOMEX reference)");
  }
  for (int _i26 = 1; _i26 <= (100); ++_i26)
    titlej(_i26) = photol_config.titlej((_i26 - (1) + (photol_config.titlej.lb(1))));
  n_species = photol_config.jfacta.size();
  if ((!jfacta.allocated())) jfacta = A1<double>(1, n_species);
  for (int _i27 = jfacta.lb(1); _i27 <= jfacta.ub(1); ++_i27)
    jfacta(_i27) = photol_config.jfacta((_i27 - (jfacta.lb(1)) + (photol_config.jfacta.lb(1))));
  if ((!jlabel.allocated())) jlabel = A1<std::string>(1, n_species);
  for (int _i28 = jlabel.lb(1); _i28 <= jlabel.ub(1); ++_i28)
    jlabel(_i28) = photol_config.jlabel((_i28 - (jlabel.lb(1)) + (photol_config.jlabel.lb(1))));
  if ((!jind.allocated())) jind = A1<int>(1, n_species);
  for (int _i29 = jind.lb(1); _i29 <= jind.ub(1); ++_i29)
    jind(_i29) = photol_config.jind((_i29 - (jind.lb(1)) + (photol_config.jind.lb(1))));
  return;
}

}  // namespace lfric::physics::uk
